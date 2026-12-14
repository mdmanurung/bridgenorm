# bn_transfer(): lambda is recovered from simulated truth (helper-transfer.R), and the edge cases fall back or stop.

transfer_run <- function(...) {
  sim <- transfer_sim(...)
  list(sim = sim, res = transfer_fit(sim$cells))
}

study_rmse <- function(values, run) {
  study <- is.na(run$sim$cells$reference_id)
  sqrt(mean((values[study] - run$sim$truth[study])^2))
}

test_that("lambda_true = 1 gives lambda near 1 and bridgenorm's values", {
  run <- transfer_run(lambda_true = 1)
  expect_message(
    tr <- bn_transfer(run$res, run$sim$cells, covariates = "condition"),
    "fell back"
  )
  m <- tr$lambda[tr$lambda$marker == "M", ]
  expect_equal(m$lambda_hat, 1, tolerance = 0.1)
  expect_s3_class(tr, "bn_transfer")
  expect_lt(max(abs(tr$x$M - run$res$x$M)), 0.15)
})

test_that("lambda_true = 0.5 is recovered and beats bridgenorm on study cells", {
  run <- transfer_run(lambda_true = 0.5)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition"
  ))
  m <- tr$lambda[tr$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
  expect_equal(m$lambda_used, m$lambda_hat)
  expect_lt(study_rmse(tr$x$M, run), study_rmse(run$res$x$M, run))
})

test_that("a numeric lambda of 1 or 0 returns the stored values exactly", {
  run <- transfer_run(lambda_true = 0.5)
  one <- bn_transfer(run$res, run$sim$cells, lambda = 1)
  expect_identical(one$x, run$res$x)
  zero <- bn_transfer(run$res, run$sim$cells, lambda = 0)
  expect_identical(zero$x$M, run$sim$cells$M)
  expect_identical(zero$x$Lin, run$sim$cells$Lin)
  half <- bn_transfer(run$res, run$sim$cells, lambda = 0.5)
  expect_equal(half$x$M, (run$sim$cells$M + run$res$x$M) / 2)
})

test_that("a condition aliased with batch falls back to 1 with a reason", {
  run <- transfer_run(lambda_true = 0.5, aliased_condition = TRUE)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition"
  ))
  m <- tr$lambda[tr$lambda$marker == "M", ]
  expect_equal(m$lambda_used, 1)
  expect_false(is.na(m$reason))
  expect_identical(tr$x$M, run$res$x$M)
})

test_that("fewer than min_batches batches falls back to 1", {
  run <- transfer_run(lambda_true = 0.5)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition",
    min_batches = 7
  ))
  expect_true(all(tr$lambda$lambda_used == 1))
  expect_match(tr$lambda$reason, "min_batches", fixed = TRUE)
  expect_identical(tr$x, run$res$x)
})

test_that("rows reordered in x but not in result stop", {
  run <- transfer_run(lambda_true = 1)
  x <- run$sim$cells[rev(seq_len(nrow(run$sim$cells))), ]
  expect_error(bn_transfer(run$res, x), "same order")
})

test_that("repeated donors use donor fixed effects and recover lambda", {
  run <- transfer_run(lambda_true = 0.5, repeated_donors = TRUE)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition",
    donor = "donor"
  ))
  m <- tr$lambda[tr$lambda$marker == "M", ]
  expect_lt(abs(m$lambda_hat - 0.5), 0.15)
  expect_equal(tr$settings$donor, "donor")
})

test_that("a paired model and bad arguments stop", {
  run <- transfer_run(lambda_true = 1)
  expect_error(bn_transfer(list(), run$sim$cells), "bn_result")
  expect_error(
    bn_transfer(run$res, run$sim$cells, lambda = c(1, 2)),
    "lambda"
  )
  expect_error(
    bn_transfer(run$res, run$sim$cells, covariates = "nope"),
    "not in 'x'"
  )
})

test_that("covariates = NULL and donor only run and return a lambda", {
  run <- transfer_run(lambda_true = 0.5)
  tr <- suppressMessages(bn_transfer(run$res, run$sim$cells))
  m <- tr$lambda[tr$lambda$marker == "M", ]
  expect_true(is.finite(m$lambda_hat))
  expect_true(m$se < 0.25)
  run_d <- transfer_run(lambda_true = 0.5, repeated_donors = TRUE)
  tr_d <- suppressMessages(bn_transfer(
    run_d$res,
    run_d$sim$cells,
    donor = "donor"
  ))
  expect_true(is.finite(tr_d$lambda$lambda_hat[tr_d$lambda$marker == "M"]))
})

test_that("a user lambda of 1 prints no fallback and leaves reason empty", {
  run <- transfer_run(lambda_true = 0.5)
  tr <- bn_transfer(run$res, run$sim$cells, lambda = 1)
  expect_true(all(is.na(tr$lambda$reason)))
  out <- capture.output(print(tr))
  expect_false(any(grepl("fell back", out, fixed = TRUE)))
})

test_that("aliased condition falls back for lack of residual variation in d", {
  run <- transfer_run(lambda_true = 0.5, aliased_condition = TRUE)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition"
  ))
  expect_true(all(tr$lambda$lambda_used == 1))
  expect_match(tr$lambda$reason, "nearly constant", fixed = TRUE)
})

test_that("a marker with no study drift falls back even when its se is small", {
  run <- transfer_run(lambda_true = 0.5)
  tr <- suppressMessages(bn_transfer(
    run$res,
    run$sim$cells,
    covariates = "condition"
  ))
  lin <- tr$lambda[tr$lambda$marker == "Lin", ]
  expect_equal(lin$lambda_used, 1)
  expect_match(lin$reason, "nearly constant", fixed = TRUE)
})

test_that("min_d_ratio must be one positive number", {
  run <- transfer_run(lambda_true = 1)
  expect_error(
    bn_transfer(run$res, run$sim$cells, min_d_ratio = -1),
    "min_d_ratio"
  )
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
