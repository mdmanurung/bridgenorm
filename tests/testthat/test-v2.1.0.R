test_that("bn_quantile_interp matches stats::approx with ties and constant-shift tails", {
  qb <- c(-1, 0, 0, 1, 2)
  qa <- c(-0.5, 0.2, 0.6, 1.5, 2.5)
  v <- c(-3, -1, -0.5, 0, 0.5, 1, 1.5, 2, 4, NA_real_)
  got <- bridgenorm:::bn_quantile_interp(v, qb, qa)
  want <- stats::approx(qb, qa, xout = v, ties = mean, rule = 2)$y
  low <- !is.na(v) & v < qb[1]
  high <- !is.na(v) & v > qb[length(qb)]
  want[low] <- v[low] + qa[1] - qb[1]
  want[high] <- v[high] + qa[length(qa)] - qb[length(qb)]
  expect_equal(got$y, want, tolerance = 1e-12)
  expect_equal(got$n_tail, 2)
  expect_equal(got$n_valid, 9)
})

test_that("per-marker named transform cofactors validate and format cleanly", {
  tf <- bridgenorm:::.bn_check_transform(list(
    name = "asinh",
    cofactor = c(Lin = 150, M = 6000)
  ))
  expect_equal(tf$cofactor, c(Lin = 150, M = 6000))
  expect_match(bridgenorm:::.bn_transform_label(tf), "150\\.\\.6000")
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = c(150, 6000)
    )),
    "cofactor"
  )
})

test_that("shared-donor intersection gives quantile maps to partial-overlap batches", {
  set.seed(101)
  mk_donor <- function(batch, ref, n, shift) {
    data.frame(
      sample_id = paste(batch, ref, sep = "_"),
      batch = batch,
      reference_id = ref,
      aliquot = "a1",
      Lin = rnorm(n, 0, 1) + shift * 0.2,
      M = rnorm(n, 0, 1) + shift,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(
    mk_donor("b1", "D1", 120, 0),
    mk_donor("b1", "D2", 120, 0),
    mk_donor("b2", "D1", 120, 1.5), # partial overlap: D1 only
    mk_donor("b2", NA_character_, 120, 1.5)
  )
  cols <- bn_columns(aliquot = "aliquot")
  chk <- bn_check(df, anchor = "b1", markers = c("Lin", "M"), columns = cols)
  expect_true("quantile_eligible" %in% names(chk$bridges))
  expect_true(all(chk$bridges$quantile_eligible))

  model <- bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = c(Lin = 150, M = 6000)),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  expect_true(any(startsWith(names(model$quantiles), "b2\r")))
  expect_true(length(model$target_quantiles) > 0)
  res <- bn_apply(model, df, align = "none")
  expect_true(any(
    res$actions$reason_code == "node_quantile" & res$actions$batch == "b2"
  ))
  expect_true(is.data.frame(res$tail_extrapolation))
})

test_that("bn_evaluate reports repeat-donor concordance, OOD distances, and tail extrapolation", {
  set.seed(202)
  mk <- function(batch, sid, ref, don, shift) {
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      donor = don,
      aliquot = "a1",
      Lin = rnorm(100, 0, 1),
      M = rnorm(100, 0, 1) + shift,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(
    mk("b1", "b1_r", "R1", NA_character_, 0),
    mk("b2", "b2_r", "R1", NA_character_, 2),
    mk("b1", "b1_s1", NA_character_, "P1", 0),
    mk("b2", "b2_s1", NA_character_, "P1", 2)
  )
  cols <- bn_columns(aliquot = "aliquot")
  model <- bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  res <- bn_apply(model, df, align = "none")
  ev <- bn_evaluate(df, res, donor = "donor")
  expect_true(is.data.frame(ev$donor_concordance))
  expect_lt(
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "bridgenorm" &
        ev$donor_concordance$marker == "M"
    ],
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "uncorrected" &
        ev$donor_concordance$marker == "M"
    ]
  )
  expect_true(is.data.frame(ev$ood))
  expect_true(all(c("median_dist", "p95_dist") %in% names(ev$ood)))
  expect_true(is.data.frame(ev$tail_extrapolation))
})
