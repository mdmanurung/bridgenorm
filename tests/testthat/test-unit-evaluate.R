# bn_evaluate(): bridge EMD, batch variance, action coverage and the holdout refit, on the shifted toy.

test_that("a shift of +1 on M is about 10 bins before and near 0 after the correction", {
  tt <- eval_toy()
  m_emd <- tt$ev$emd[tt$ev$emd$marker == "M", ]
  before <- m_emd$emd[m_emd$arm == "uncorrected"]
  after <- m_emd$emd[m_emd$arm == "bridgenorm"]
  expect_length(before, 3) # one batch pair for each of the three reference ids
  expect_true(all(before > 9 & before < 11))
  expect_true(all(after < 2))
  expect_named(
    tt$ev$emd,
    c("arm", "reference_id", "marker", "batch_1", "batch_2", "emd")
  )
  expect_setequal(tt$ev$emd$reference_id, c("R1", "R2", "R3"))
})

test_that("M1 is the median over markers of the worst pair, per reference id and overall", {
  tt <- eval_toy()
  # By hand from the emd table: worst pair per marker, median over the two markers = their mean.
  worst <- tapply(
    tt$ev$emd$emd,
    list(tt$ev$emd$arm, tt$ev$emd$reference_id, tt$ev$emd$marker),
    max
  )
  want <- apply(worst, c(1, 2), mean)
  m1 <- tt$ev$m1
  got <- m1[m1$level == "reference_id", ]
  expect_equal(
    got$m1,
    mapply(\(a, r) want[a, r], got$arm, got$reference_id),
    ignore_attr = TRUE
  )
  overall <- m1[m1$level == "overall", ]
  expect_setequal(overall$arm, c("uncorrected", "bridgenorm"))
  expect_true(all(is.na(overall$reference_id)))
  expect_equal(
    overall$m1[overall$arm == "uncorrected"],
    median(got$m1[got$arm == "uncorrected"]),
    ignore_attr = TRUE
  )
  expect_lt(
    overall$m1[overall$arm == "bridgenorm"],
    overall$m1[overall$arm == "uncorrected"]
  )
})

test_that("coverage shares sum to 1 per batch and name the final action", {
  tt <- eval_toy()
  cov <- tt$ev$coverage
  expect_named(cov, c("batch", "action", "n_cells", "share"))
  expect_setequal(cov$action, c("quantile map", "node shift", "raw"))
  sums <- tapply(cov$share, cov$batch, sum)
  expect_equal(as.vector(sums), rep(1, length(sums)))
  # Pass-2 rows only: cell x marker pairs of a batch are its cells times the two markers.
  n_b1 <- sum(tt$cells$batch == "b1")
  expect_equal(sum(cov$n_cells[cov$batch == "b1"]), 2 * n_b1)
  # The anchor's cells map to themselves, so the toy gives b2 quantile maps for every node.
  expect_gt(cov$share[cov$batch == "b2" & cov$action == "quantile map"], 0.9)
})

test_that("variance has the three feature sets, arms and components", {
  tt <- eval_toy()
  v <- tt$ev$variance
  expect_named(
    v,
    c("feature_set", "arm", "component", "percent", "delta")
  )
  expect_setequal(v$feature_set, c("pop_median", "node_median", "node_freq"))
  expect_setequal(v$arm, c("uncorrected", "bridgenorm"))
  expect_setequal(
    v$component,
    c("batch", "timepoint", "shared", "residual")
  )
  sums <- tapply(v$percent, list(v$feature_set, v$arm), sum)
  expect_equal(as.vector(sums), rep(100, 6), tolerance = 1e-8)
  # Delta against uncorrected: zero for the baseline, percent difference for the other arm.
  base <- v[v$arm == "uncorrected", ]
  expect_true(all(base$delta == 0))
  one <- v[v$feature_set == "pop_median" & v$component == "batch", ]
  expect_equal(
    one$delta[one$arm == "bridgenorm"],
    one$percent[one$arm == "bridgenorm"] - one$percent[one$arm == "uncorrected"]
  )
  # The +1 shift is a batch effect: it explains more of the uncorrected medians than of the corrected ones.
  expect_gt(
    one$percent[one$arm == "uncorrected"],
    one$percent[one$arm == "bridgenorm"]
  )
})

test_that("features reports how many features each set kept", {
  tt <- eval_toy()
  f <- tt$ev$features
  expect_named(f, c("feature_set", "n_features_total", "n_features_kept"))
  expect_setequal(f$feature_set, c("pop_median", "node_median", "node_freq"))
  # One population ("all") and two markers: two median features. The evaluation map has 5 x 5 = 25 nodes.
  expect_equal(f$n_features_kept[f$feature_set == "pop_median"], 2)
  expect_lte(f$n_features_total[f$feature_set == "node_freq"], 25)
  expect_lte(f$n_features_total[f$feature_set == "node_median"], 50)
  expect_true(all(f$n_features_kept <= f$n_features_total))
})

test_that("the variance does not depend on the row order of x", {
  tt <- eval_toy()
  ord <- sample(nrow(tt$cells))
  shuffled <- tt$cells[ord, ]
  res2 <- bn_apply(tt$model, shuffled)
  ev2 <- bn_evaluate(shuffled, res2, covariates = "timepoint")
  a <- tt$ev$variance[tt$ev$variance$feature_set == "pop_median", ]
  b <- ev2$variance[ev2$variance$feature_set == "pop_median", ]
  expect_equal(a$percent, b$percent, tolerance = 1e-6)
})

test_that("holdout refits without every sample of the held-out reference ids", {
  tt <- eval_toy()
  ev <- bn_evaluate(tt$cells, tt$res, holdout = "R3")
  expect_named(
    ev$holdout,
    c("reference_id", "n_cells", "m1_uncorrected", "m1_refit")
  )
  expect_identical(ev$holdout$reference_id, "R3")
  expect_equal(
    ev$holdout$n_cells,
    sum(tt$cells$reference_id %in% "R3")
  )
  # The refit never saw R3 in any batch.
  used <- unique(ev$holdout_model$pass1$global_paired$targets$reference_id)
  expect_setequal(used, c("R1", "R2"))
  expect_false(
    "R3" %in% ev$holdout_model$pass1$global_paired$bridges$shared_ids
  )
  # M1 of the held-out cells before is the in-sample uncorrected M1 of R3.
  m1 <- ev$m1[ev$m1$arm == "uncorrected" & ev$m1$reference_id %in% "R3", ]
  expect_equal(ev$holdout$m1_uncorrected, m1$m1)
  expect_lt(ev$holdout$m1_refit, ev$holdout$m1_uncorrected)
  # The refit uses the model's own settings.
  expect_identical(ev$holdout_model$refit, tt$model$refit)
})

test_that("holdout takes two reference ids, one row each", {
  tt <- eval_toy()
  ev <- bn_evaluate(tt$cells, tt$res, holdout = c("R1", "R2"))
  expect_setequal(ev$holdout$reference_id, c("R1", "R2"))
  expect_equal(nrow(ev$holdout), 2)
})

test_that("holdout needs a bn_result and known reference ids", {
  tt <- eval_toy()
  expect_error(
    bn_evaluate(
      tt$cells,
      list(other = tt$res$x),
      holdout = "R1",
      columns = bn_columns(aliquot = "aliquot")
    ),
    "holdout needs a bn_result",
    fixed = TRUE
  )
  expect_error(
    bn_evaluate(tt$cells, tt$res, holdout = "R9"),
    "not a reference id in 'x': R9",
    fixed = TRUE
  )
})

test_that("a named list of corrected tables gives one arm per name", {
  tt <- eval_toy()
  other <- tt$res$x
  other$M <- other$M + 0.5
  ev <- bn_evaluate(
    tt$cells,
    list(bridgenorm = tt$res$x, shifted = other),
    markers = c("Lin", "M"),
    columns = bn_columns(aliquot = "aliquot")
  )
  expect_setequal(unique(ev$emd$arm), c("uncorrected", "bridgenorm", "shifted"))
  expect_setequal(unique(ev$m1$arm), c("uncorrected", "bridgenorm", "shifted"))
  expect_null(ev$coverage)
  expect_null(ev$holdout)
  # Arms equal to the bn_result arm give the same numbers.
  a <- tt$ev$emd[tt$ev$emd$arm == "bridgenorm", "emd"]
  b <- ev$emd[ev$emd$arm == "bridgenorm", "emd"]
  expect_equal(a, b)
})

test_that("a list needs names, columns and tables shaped like x", {
  tt <- eval_toy()
  cols <- bn_columns(aliquot = "aliquot")
  expect_error(
    bn_evaluate(tt$cells, list(tt$res$x), columns = cols, markers = "M"),
    "named",
    fixed = TRUE
  )
  expect_error(
    bn_evaluate(
      tt$cells,
      list(uncorrected = tt$res$x),
      columns = cols,
      markers = "M"
    ),
    "'uncorrected' is the name of the baseline",
    fixed = TRUE
  )
  expect_error(
    bn_evaluate(tt$cells, list(a = tt$res$x), markers = "M"),
    "needs columns = bn_columns(...)",
    fixed = TRUE
  )
  expect_error(
    bn_evaluate(
      tt$cells,
      list(a = tt$res$x[-1, ]),
      columns = cols,
      markers = "M"
    ),
    "same rows as 'x'",
    fixed = TRUE
  )
})

test_that("print gives a compact summary", {
  tt <- eval_toy()
  expect_output(print(tt$ev), "<bn_evaluation>", fixed = TRUE)
  expect_output(print(tt$ev), "M1", fixed = TRUE)
  expect_output(print(tt$ev), "bridgenorm", fixed = TRUE)
})

test_that("cycombine holds the EMD reduction and MAD score per corrected arm", {
  tt <- eval_toy()
  cy <- tt$ev$cycombine
  expect_named(cy, c("arm", "emd_reduction", "mad_score"))
  expect_identical(cy$arm, "bridgenorm")
  # The toy's +1 shift is removed in b2: the pairs' EMD drops, so the reduction is large and below 1.
  expect_gt(cy$emd_reduction, 0.5)
  expect_lt(cy$emd_reduction, 1)
  expect_gte(cy$mad_score, 0)
  expect_named(
    tt$ev$mad,
    c("arm", "label", "batch", "marker", "uncorrected", "corrected")
  )
  # Same numbers from the internal pieces on all cells.
  m <- as.matrix(tt$cells[c("Lin", "M")])
  mc <- as.matrix(tt$res$x[c("Lin", "M")])
  want <- .bn_emd_reduction(
    .bn_emd(m, tt$cells$batch),
    .bn_emd(mc, tt$cells$batch)
  )
  expect_equal(cy$emd_reduction, want)
})

test_that("emd_limit changes which pairs enter the reduction", {
  tt <- eval_toy()
  a <- bn_evaluate(tt$cells, tt$res, emd_limit = 0)
  b <- bn_evaluate(tt$cells, tt$res, emd_limit = 100)
  expect_false(isTRUE(all.equal(
    a$cycombine$emd_reduction,
    b$cycombine$emd_reduction
  )))
  expect_true(
    is.nan(b$cycombine$emd_reduction) || is.na(b$cycombine$emd_reduction)
  )
})

test_that("holdout stops for an id measured in one batch, and when no bridge would remain", {
  tt <- eval_toy()
  one_batch <- tt$cells
  one_batch$reference_id[
    one_batch$reference_id %in% "R3" & one_batch$batch == "b2"
  ] <- "R4"
  expect_error(
    bn_evaluate(one_batch, tt$res, holdout = "R4"),
    "measured in one batch only"
  )
  expect_error(
    bn_evaluate(tt$cells, tt$res, holdout = c("R1", "R2", "R3")),
    "no bridge is left"
  )
})
