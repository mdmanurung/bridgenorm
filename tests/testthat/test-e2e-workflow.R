test_that("end-to-end 2.1.0 lifecycle: check -> fit -> apply -> extend -> evaluate -> autoplot", {
  skip_if_not_installed("kohonen")
  skip_if_not_installed("ggplot2")
  set.seed(2026)

  # 4 early batches (b1..b4) + 1 late batch (b5, partial donor overlap D1 only)
  shifts <- c(b1 = 0, b2 = 1.1, b3 = -0.9, b4 = 0.7, b5 = 1.4)
  mk_cells <- function(batch, sid, ref, al, don, cond, n, lam = 1.0) {
    sh <- shifts[[batch]]
    pop <- sample(c(0, 1), n, replace = TRUE)
    lin <- rnorm(n, 1 + 3 * pop, 0.35) + sh * 0.2
    m1_true <- rnorm(
      n,
      2 + 1.5 * pop + if (!is.na(cond) && cond == "treat") 0.4 else 0,
      0.4
    )
    m2_true <- rnorm(n, 1.5 + pop, 0.4)
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      aliquot = al,
      donor = don,
      condition = cond,
      Lin = lin,
      M1 = m1_true + lam * sh,
      M2 = m2_true + lam * (0.8 * sh),
      M1_true = m1_true,
      stringsAsFactors = FALSE
    )
  }

  rows <- list()
  for (b in c("b1", "b2", "b3", "b4")) {
    rows[[length(rows) + 1L]] <- mk_cells(
      b,
      paste0(b, "_D1"),
      "D1",
      "w1",
      NA,
      NA,
      160,
      1.0
    )
    rows[[length(rows) + 1L]] <- mk_cells(
      b,
      paste0(b, "_D2"),
      "D2",
      "w2",
      NA,
      NA,
      160,
      1.0
    )
    rows[[length(rows) + 1L]] <- mk_cells(
      b,
      paste0(b, "_s1"),
      NA,
      NA,
      "P1",
      "ctrl",
      120,
      0.5
    )
    rows[[length(rows) + 1L]] <- mk_cells(
      b,
      paste0(b, "_s2"),
      NA,
      NA,
      "P2",
      "treat",
      120,
      0.5
    )
  }
  early <- do.call(rbind, rows)
  late <- rbind(
    mk_cells("b5", "b5_D1", "D1", "w1", NA, NA, 160, 1.0), # partial donor overlap
    mk_cells("b5", "b5_s1", NA, NA, "P1", "ctrl", 120, 0.5),
    mk_cells("b5", "b5_s2", NA, NA, "P2", "treat", 120, 0.5)
  )
  all_df <- rbind(early, late)

  cols <- bn_columns(aliquot = "aliquot")
  tf <- list(name = "asinh", cofactor = c(Lin = 150, M1 = 6000, M2 = 3000))

  # 1. bn_check()
  chk <- bn_check(
    early,
    anchor = "b1",
    markers = c("Lin", "M1", "M2"),
    columns = cols
  )
  expect_s3_class(chk, "bn_check")
  expect_true(all(chk$bridges$quantile_eligible))

  # 2. bn_fit() with per-marker cofactors + 4x4 grid
  model <- bn_fit(
    early,
    markers = c("Lin", "M1", "M2"),
    anchor = "b1",
    transform = tf,
    cluster_markers = "Lin",
    grid = c(2, 2),
    seed = 11,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  expect_s3_class(model, "bn_node_quantile_model")

  # 3. Default bn_apply() MUST be align = "none" (harmonized API contract)
  res_default <- suppressMessages(bn_apply(model, early))
  expect_identical(res_default$transfer$align, "none")
  expect_true(all(res_default$lambda$lambda_used == 1))
  expect_true(all(res_default$residual$gamma_used == 0))
  expect_true(is.data.frame(res_default$tail_extrapolation))
  expect_identical(attr(res_default$x, "bn_corrected"), model$digest)

  # Double-application warning
  expect_warning(
    suppressMessages(bn_apply(model, res_default$x)),
    "already corrected"
  )

  # 4. Opt-in align = "auto" recovers lambda ~ 0.5 on M1/M2, locks Lin = 1, keeps bridges bitwise identical
  res_auto <- suppressMessages(bn_apply(
    model,
    early,
    covariates = "condition",
    donor = "donor",
    align = "auto"
  ))
  expect_identical(res_auto$transfer$align, "auto")
  lin_row <- res_auto$lambda[res_auto$lambda$marker == "Lin", ]
  m1_row <- res_auto$lambda[res_auto$lambda$marker == "M1", ]
  expect_equal(lin_row$lambda_used, 1)
  expect_match(lin_row$reason, "cluster marker")
  expect_lt(abs(m1_row$lambda_hat - 0.5), 0.15)
  br <- !is.na(early$reference_id)
  expect_identical(res_auto$x$M1[br], res_default$x$M1[br])

  # 5. bn_extend() on late batch with partial donor overlap keeps early batches bitwise identical
  ext_model <- bn_extend(model, all_df)
  expect_true("b5" %in% ext_model$settings$extended_batches)
  expect_true(any(startsWith(names(ext_model$quantiles), "b5\r")))
  res_ext <- suppressMessages(bn_apply(ext_model, all_df, align = "none"))
  early_rows <- seq_len(nrow(early))
  expect_identical(res_ext$x$M1[early_rows], res_default$x$M1)

  # 6. bn_evaluate() with donor concordance, OOD, tail extrapolation, and holdout
  ev <- suppressWarnings(suppressMessages(bn_evaluate(
    early,
    res_auto,
    covariates = "condition",
    donor = "donor",
    holdout = "D2"
  )))
  expect_s3_class(ev, "bn_evaluation")
  expect_true(is.data.frame(ev$donor_concordance))
  expect_true(is.data.frame(ev$ood))
  expect_true(is.data.frame(ev$tail_extrapolation))
  expect_true(is.data.frame(ev$holdout))
  expect_lt(
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "bridgenorm" &
        ev$donor_concordance$marker == "M1"
    ],
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "uncorrected" &
        ev$donor_concordance$marker == "M1"
    ]
  )

  # 7. autoplot() & print() across all S3 classes
  expect_s3_class(ggplot2::autoplot(chk), "ggplot")
  expect_s3_class(ggplot2::autoplot(res_auto, type = "coverage"), "ggplot")
  expect_s3_class(ggplot2::autoplot(res_auto, type = "alignment"), "ggplot")
  expect_s3_class(
    ggplot2::autoplot(res_auto, type = "density", raw = early),
    "ggplot"
  )
  expect_s3_class(ggplot2::autoplot(ev, type = "emd"), "ggplot")
  expect_s3_class(ggplot2::autoplot(ev, type = "study"), "ggplot")
  expect_output(print(chk))
  expect_output(print(model))
  expect_output(print(res_auto))
  expect_output(print(ev))
})

test_that("harmonized API guards: named cofactor coverage and partial batch-covariate confounding", {
  source(system.file("examples/bn-toy.R", package = "bridgenorm"), local = TRUE)
  cols <- bn_columns(aliquot = "aliquot")
  expect_error(
    bn_fit(
      cells,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = c(Lin = 150)),
      cluster_markers = "Lin",
      grid = c(2, 1),
      seed = 1,
      columns = cols,
      control = bn_control(rlen = 20)
    ),
    "missing marker\\(s\\): M"
  )
})
