# bn_apply() study alignment (lambda + EB residual): recovered from simulated truth (helper-transfer.R),
# and the edge cases fall back to pure bridge correction or stop.

transfer_run <- function(...) {
  sim <- transfer_sim(...)
  list(sim = sim, model = transfer_model(sim$cells))
}

study_rmse <- function(values, run) {
  study <- is.na(run$sim$cells$reference_id)
  sqrt(mean((values[study] - run$sim$truth[study])^2))
}

test_that("lambda_true = 1 gives lambda near 1 and low study RMSE", {
  run <- transfer_run(lambda_true = 1)
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    align = "auto"
  ))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_equal(m$lambda_hat, 1, tolerance = 0.1)
  expect_s3_class(res, "bn_result")
  expect_lt(study_rmse(res$x$M, run), 0.1)
  expect_lt(study_rmse(res$x$M, run), study_rmse(run$sim$cells$M, run))
})

test_that("lambda_true = 0.5 is recovered and beats bridge-only on study cells while keeping bridges aligned", {
  run <- transfer_run(lambda_true = 0.5)
  bridge_only <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    min_batches = 99
  ))
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    align = "auto"
  ))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
  want_w <- max(0, 1 - (m$se^2) / ((m$lambda_hat - 1)^2))
  expect_equal(
    m$lambda_used,
    1 + want_w * (m$lambda_hat - 1),
    tolerance = 1e-12
  )
  expect_lt(study_rmse(res$x$M, run), study_rmse(bridge_only$x$M, run))
  # Bridge cells keep their exact frozen bridge correction.
  bridge <- !is.na(run$sim$cells$reference_id)
  expect_identical(res$x$M[bridge], bridge_only$x$M[bridge])
  expect_identical(res$x$Lin[bridge], bridge_only$x$Lin[bridge])
})

test_that("a condition aliased with batch falls back to lambda = 1 and gamma = 0", {
  run <- transfer_run(lambda_true = 0.5, aliased_condition = TRUE)
  bridge_only <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    min_batches = 99
  ))
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    align = "auto"
  ))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_equal(m$lambda_used, 1)
  expect_match(m$reason, "nearly constant", fixed = TRUE)
  expect_true(all(res$residual$gamma_used == 0))
  expect_true(all(grepl("aliased", res$residual$reason, fixed = TRUE)))
  expect_identical(res$x$M, bridge_only$x$M)
})

test_that("fewer than min_batches batches falls back to lambda = 1 and gamma = 0", {
  run <- transfer_run(lambda_true = 0.5)
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    min_batches = 7,
    align = "auto"
  ))
  expect_true(all(res$lambda$lambda_used == 1))
  expect_match(
    res$lambda$reason[res$lambda$marker == "M"],
    "min_batches",
    fixed = TRUE
  )
  expect_true(all(res$residual$gamma_used == 0))
  expect_match(res$residual$reason, "min_batches", fixed = TRUE)
})

test_that("repeated donors use donor fixed effects and recover lambda", {
  run <- transfer_run(lambda_true = 0.5, repeated_donors = TRUE)
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    donor = "donor",
    align = "auto"
  ))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
  expect_equal(res$transfer$donor, "donor")
})

test_that("bad transfer arguments stop clearly", {
  run <- transfer_run(lambda_true = 1)
  expect_error(
    bn_apply(run$model, run$sim$cells, covariates = "nope"),
    "not in 'x'"
  )
  expect_error(
    bn_apply(run$model, run$sim$cells, donor = c("a", "b")),
    "donor"
  )
  expect_error(
    bn_apply(run$model, run$sim$cells, min_d_ratio = -1),
    "min_d_ratio"
  )
  expect_error(
    bn_apply(run$model, run$sim$cells, max_se = 0),
    "max_se"
  )
})

test_that("covariates = NULL and donor only run and return a lambda", {
  run <- transfer_run(lambda_true = 0.5)
  res <- suppressMessages(bn_apply(run$model, run$sim$cells, align = "auto"))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_true(is.finite(m$lambda_hat))
  expect_true(m$se < 0.25)
  run_d <- transfer_run(lambda_true = 0.5, repeated_donors = TRUE)
  res_d <- suppressMessages(bn_apply(
    run_d$model,
    run_d$sim$cells,
    donor = "donor",
    align = "auto"
  ))
  expect_true(is.finite(res_d$lambda$lambda_hat[res_d$lambda$marker == "M"]))
})

test_that("a marker with no study drift falls back even when its se is small", {
  run <- transfer_run(lambda_true = 0.5)
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = "condition",
    align = "auto"
  ))
  lin <- res$lambda[res$lambda$marker == "Lin", ]
  expect_equal(lin$lambda_used, 1)
  expect_match(lin$reason, "cluster marker", fixed = TRUE)
})

test_that("a fit with no residual degrees of freedom gets its own reason", {
  sn <- tibble::tibble(
    pop = "all",
    sample = paste0("s", 1:4),
    node = as.character(1:4),
    batch = c("a", "b", "c", "a"),
    y = c(1, 2, 3, 4.5),
    d = c(0.1, 0.5, 0.2, 0.9),
    n = 20L,
    donor = NA_character_
  )
  one <- bridgenorm:::.bn_transfer_one(sn, "all", "M", 0, FALSE, 3, 0.25, 0.05)
  expect_equal(one$lambda_used, 1)
  expect_match(one$reason, "degrees of freedom", fixed = TRUE)
})

test_that("two populations get their own lambda in the applied table", {
  corrected <- tibble::tibble(M = c(1, 2, 3, 4))
  raw <- tibble::tibble(M = c(2, 4, 6, 8))
  table <- tibble::tibble(
    population = c("a", "b"),
    marker = "M",
    lambda_used = c(0.5, 0)
  )
  out <- bridgenorm:::.bn_transfer_apply(
    corrected,
    raw,
    "M",
    c("a", "b", "a", "b"),
    table
  )
  expect_equal(out$M, c(1.5, 4, 4.5, 8))
})

test_that("bn_apply() study alignment works when x omits the reference column (study-only table)", {
  run <- transfer_run(lambda_true = 0.5)
  study_only <- run$sim$cells[is.na(run$sim$cells$reference_id), ]
  study_only$reference_id <- NULL
  res <- suppressMessages(bn_apply(
    run$model,
    study_only,
    covariates = "condition",
    align = "auto"
  ))
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
  want_w <- max(0, 1 - (m$se^2) / ((m$lambda_hat - 1)^2))
  expect_equal(
    m$lambda_used,
    1 + want_w * (m$lambda_hat - 1),
    tolerance = 1e-12
  )
})

test_that("EB residual alignment removes batch-specific study residuals and keeps bridges fixed", {
  run <- transfer_run(lambda_true = 1, seed = 42)
  # Inject batch-specific residual shift (orthogonal to bridge shift) into study cells only.
  study <- is.na(run$sim$cells$reference_id)
  extra <- c(b1 = 0, b2 = -0.6, b3 = -0.5, b4 = 0.4, b5 = 0.6, b6 = 0.1)
  cells_noisy <- run$sim$cells
  cells_noisy$M[study] <- cells_noisy$M[study] + extra[cells_noisy$batch[study]]
  model_noisy <- transfer_model(cells_noisy)

  bridge_only <- suppressMessages(bn_apply(
    model_noisy,
    cells_noisy,
    covariates = "condition",
    min_batches = 99
  ))
  res_eb <- suppressMessages(bn_apply(
    model_noisy,
    cells_noisy,
    covariates = "condition",
    align = "auto"
  ))

  rmse_none <- sqrt(mean((bridge_only$x$M[study] - run$sim$truth[study])^2))
  rmse_eb <- sqrt(mean((res_eb$x$M[study] - run$sim$truth[study])^2))
  expect_lt(rmse_eb, rmse_none * 0.5)
  expect_true(is.data.frame(res_eb$residual))
  expect_true(any(
    abs(res_eb$residual$gamma_used[res_eb$residual$marker == "M"]) > 0.1
  ))

  # Bridge cells are untouched by study alignment.
  bridge <- !study
  expect_identical(res_eb$x$M[bridge], bridge_only$x$M[bridge])
})

test_that("bn_apply() handles 0-row input cleanly with study alignment fields", {
  run <- transfer_run(lambda_true = 1)
  x0 <- run$sim$cells[0, ]
  res0 <- bn_apply(run$model, x0, covariates = "condition")
  expect_equal(nrow(res0$x), 0L)
  expect_equal(nrow(res0$lambda), 0L)
  expect_equal(nrow(res0$residual), 0L)
  expect_no_warning(capture.output(print(res0)))
})

test_that("bn_apply() deduplicates donor when also listed in covariates", {
  run <- transfer_run(lambda_true = 0.5, repeated_donors = TRUE)
  res <- suppressMessages(bn_apply(
    run$model,
    run$sim$cells,
    covariates = c("condition", "donor"),
    donor = "donor",
    align = "auto"
  ))
  expect_equal(res$transfer$covariates, "condition")
  expect_equal(res$transfer$donor, "donor")
  m <- res$lambda[res$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
})

test_that("bn_apply() handles bridge-only tables cleanly", {
  run <- transfer_run(lambda_true = 0.5)
  br_only <- run$sim$cells[!is.na(run$sim$cells$reference_id), ]
  res_br <- suppressMessages(bn_apply(run$model, br_only))
  expect_true(all(res_br$lambda$lambda_used == 1))
  expect_true(all(res_br$residual$gamma_used == 0))
})
