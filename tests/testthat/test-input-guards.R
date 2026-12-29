# Input mistakes that used to pass without a word and change values.

toy <- function() {
  e <- new.env()
  source(system.file("examples/bn-toy.R", package = "bridgenorm"), local = e)
  e$cells
}
toy_fit <- function(x, ..., columns = bn_columns(aliquot = "aliquot")) {
  bn_fit(
    x,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = columns,
    control = bn_control(rlen = 20, ...)
  )
}

test_that("a repeated marker column name stops", {
  cells <- toy()
  model <- toy_fit(cells)
  twice <- cbind(cells, M = cells$M + 100)
  expect_error(bn_apply(model, twice), "used more than once in 'x': M")
})

test_that("a reference id written as text NA stops the fit", {
  cells <- toy()
  cells$reference_id[is.na(cells$reference_id)] <- "N/A"
  expect_error(
    toy_fit(cells, columns = bn_columns()),
    "Use a real missing value"
  )
})

test_that("bn_control() stops on values the fit cannot use", {
  expect_error(bn_control(shrink_k = -1), "'shrink_k'")
  expect_error(bn_control(min_cells = "50"), "'min_cells'")
  expect_error(bn_control(fallback = "glob"), "bn_control needs fallback")
  expect_error(bn_control(interp = "cubic"), "bn_control needs interp")
  expect_error(bn_control(rlen = 0), "'rlen'")
  expect_identical(bn_control(shrink_k = "eb")$shrink_k, "eb")
})

test_that("bn_apply() names a batch the model has not seen", {
  cells <- toy()
  model <- toy_fit(cells)
  cells$batch[cells$batch == "b2"] <- "B2"
  expect_message(
    bn_apply(model, cells),
    "not in the model: B2 \\(model batches: b1, b2\\)"
  )
})

test_that("bn_apply() warns on untransformed values", {
  cells <- toy()
  model <- toy_fit(cells)
  cells$M <- cells$M * 100 # raw-scale values
  expect_warning(bn_apply(model, cells), "already transformed")
})

test_that("shrink_k = \"eb\" fits when no node has a table to shrink", {
  k <- .bn_eb_shrink_k(
    quantiles = list(),
    groups = list(),
    x1m = matrix(0, 1, 2, dimnames = list(NULL, c("Lin", "M"))),
    todo = character(0),
    anchor = "b1",
    batch_q = list(),
    quantile_probs = c(0.25, 0.5, 0.75)
  )
  expect_identical(k, c(Lin = 300, M = 300))
})

test_that("bn_check() says which batches lose their bridge at min_cells", {
  cells <- toy()
  chk <- bn_check(
    cells,
    anchor = "b1",
    columns = bn_columns(aliquot = "aliquot")
  )
  expect_true(chk$bridges$bridged_after_min_cells)
  strict <- bn_check(
    cells,
    anchor = "b1",
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 1e5)
  )
  expect_true(strict$bridges$bridged)
  expect_false(strict$bridges$bridged_after_min_cells)
  expect_output(print(strict), "treats them as unbridged: b2")
})

test_that("aliquot labels shared by two donors do not pool their cell counts", {
  ref_cells <- data.frame(
    batch = "b2",
    reference_id = rep(c("D1", "D2"), c(60, 10)),
    aliquot = "a1"
  )
  expect_identical(
    .bn_big_aliquot(ref_cells, 50),
    rep(c(TRUE, FALSE), c(60, 10))
  )
})

test_that("bn_fit() warns when many bridge cells get no quantile map", {
  set.seed(1)
  well <- function(id, batch, ref, n_a, n_b) {
    data.frame(
      sample_id = id,
      batch = batch,
      reference_id = ref,
      aliquot = ref,
      Lin = c(rnorm(n_a, 1, 0.2), rnorm(n_b, 4, 0.2)),
      M = rnorm(n_a + n_b, 2, 0.3)
    )
  }
  cells <- rbind(
    well("r1", "b1", "D", 400, 400),
    well("r2", "b2", "D", 100, 45),
    well("s2", "b2", NA, 50, 50)
  )
  expect_warning(toy_fit(cells), "too small for a quantile map: b2 31%")
  cells <- rbind(
    well("r1", "b1", "D", 400, 400),
    well("r2", "b2", "D", 400, 400)
  )
  expect_no_warning(toy_fit(cells))
})

test_that("an arm with missing values warns", {
  cells <- toy()
  broken <- cells
  broken$M[broken$batch == "b2"][1:5] <- NA
  expect_warning(
    try(
      bn_evaluate(
        cells,
        list(broken = broken),
        markers = c("Lin", "M"),
        columns = bn_columns(aliquot = "aliquot")
      ),
      silent = TRUE
    ),
    "'broken' has 5 missing"
  )
})

test_that("a numeric covariate that differs in every sample warns through bn_evaluate()", {
  cells <- toy()
  study <- cells[is.na(cells$reference_id), ]
  again <- study
  again$sample_id <- paste0(again$sample_id, "_again")
  cells <- rbind(cells, again)
  cells$age <- 30 + match(cells$sample_id, unique(cells$sample_id))
  res <- bn_apply(toy_fit(cells), cells)
  expect_warning(
    bn_evaluate(cells, res, covariates = "age"),
    "age differ in every sample"
  )
})

test_that("bn_check() counts an aliquot over all populations", {
  cells <- toy()
  cells$pop <- "all"
  cells$pop[cells$batch == "b2"] <- paste0(
    "p",
    seq_len(sum(cells$batch == "b2")) %% 40
  )
  chk <- bn_check(
    cells,
    anchor = "b1",
    columns = bn_columns(aliquot = "aliquot", population = "pop")
  )
  expect_true(chk$bridges$bridged_after_min_cells)
})

test_that("bn_evaluate() on a list names the columns it scores", {
  cells <- toy()
  expect_message(
    bn_evaluate(
      cells,
      list(copy = cells),
      columns = bn_columns(aliquot = "aliquot")
    ),
    "every numeric column is scored: Lin, M"
  )
})

test_that("a model changed after freezing still fails inside bn_apply()", {
  cells <- toy()
  model <- toy_fit(cells)
  model$pass2$local$effects$estimate[1] <- 99
  expect_error(bn_apply(model, cells), "Digest mismatch")
  expect_null(.bn_state$ok)
})
