# The API: one cell table, column names as arguments, bn_check().

toy_cells <- function() {
  d <- guard_sim()
  build_cells(d$x, d$samples, rep("T", nrow(d$x)))
}

toy_fit <- function(cells, aliquot = "aliquot", ...) {
  bn_fit(
    cells,
    markers = c("S", "M"),
    anchor = "b1",
    cluster_markers = "S",
    grid = c(2, 1),
    seed = 1,
    aliquot = aliquot,
    ...
  )
}

test_that("bn_apply() returns the input table with corrected markers only", {
  cells <- toy_cells()
  model <- toy_fit(cells)
  res <- bn_apply(model, cells)
  expect_identical(names(res$x), names(cells))
  expect_identical(res$x$sample_id, cells$sample_id)
  expect_identical(res$x$Lin, cells$Lin)
  expect_false(isTRUE(all.equal(res$x$M, cells$M)))
  expect_identical(model$columns$sample, "sample_id")
})

test_that("other column names give the same correction", {
  cells <- toy_cells()
  renamed <- dplyr::rename(
    cells,
    cell_sample = sample_id,
    run = batch,
    donor = reference_id,
    well = aliquot
  )
  a <- toy_fit(cells)
  b <- bn_fit(
    renamed,
    markers = c("S", "M"),
    anchor = "b1",
    cluster_markers = "S",
    grid = c(2, 1),
    seed = 1,
    sample = "cell_sample",
    batch = "run",
    reference = "donor",
    aliquot = "well"
  )
  expect_identical(b$columns$batch, "run")
  expect_identical(bn_apply(b, renamed)$x$M, bn_apply(a, cells)$x$M)
})

test_that("population = NULL is one population", {
  cells <- toy_cells()
  one <- toy_fit(cells)
  labelled <- toy_fit(
    cells,
    aliquot = "aliquot",
    population = "population"
  )
  expect_identical(bn_apply(one, cells)$x$M, bn_apply(labelled, cells)$x$M)
  expect_identical(one$pass1$global_paired$population_levels, "all")
})

test_that("input errors name the problem", {
  cells <- toy_cells()
  expect_error(toy_fit(as.matrix(cells[c("S", "M")])), "must be a data frame")
  expect_error(
    toy_fit(cells, batch = "run"),
    "not in 'x': run"
  )
  split <- cells
  split$batch[split$sample_id == "s1_b2"][1] <- "b3"
  expect_error(toy_fit(split), "more than one batch.*s1_b2")
  expect_error(
    toy_fit(cells, population = "M"),
    "both as marker and as sample information"
  )
  expect_error(
    bn_fit(cells, markers = "M"),
    "Required argument"
  )
})

test_that("a model without column names or with a broken digest is refused", {
  cells <- toy_cells()
  model <- toy_fit(cells)
  old <- model
  old$columns <- NULL
  old$digest <- .bn_digest(old)
  expect_error(bn_apply(old, cells), "no column names")
  bad <- model
  bad$quantiles[[1]][1, 1] <- bad$quantiles[[1]][1, 1] + 1
  expect_error(bn_apply(bad, cells), "Digest mismatch")
  expect_error(bn_apply(list(), cells), "must come from bn_fit")
})

test_that("bn_check() reports bridges, and noise when markers are given", {
  cells <- toy_cells()
  chk <- bn_check(
    cells,
    anchor = "b1",
    markers = "M",
    aliquot = "aliquot"
  )
  expect_s3_class(chk, "bn_check")
  expect_identical(chk$bridges$batch, c("b2", "b3"))
  expect_true(all(chk$bridges$bridged))
  expect_setequal(unique(chk$noise$batch), c("b1", "b2", "b3"))
  expect_null(bn_check(cells, anchor = "b1")$noise)
  expect_output(print(chk), "<bn_check> 2 non-anchor batch")
})

test_that("bn_extend() refuses anchor cells that change the batch-wide curve only", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  cells <- build_cells(e$x, e$samples, e$pop)
  ext <- bn_extend(e$model, cells)
  expect_identical(ext$settings$extended_batches, "b3")
  expect_false(is.null(e$model$target_curve))
  tampered <- e$model
  tampered$target_curve[1, 1] <- tampered$target_curve[1, 1] + 1
  tampered$digest <- .bn_digest(tampered)
  expect_error(
    bn_extend(tampered, cells),
    "frozen anchor tables"
  )
})

test_that("bn_apply() takes new data without aliquot or reference columns", {
  cells <- toy_cells()
  model <- toy_fit(cells)
  study <- cells[is.na(cells$reference_id), ]
  full <- bn_apply(model, study)$x$M
  bare <- dplyr::select(study, -aliquot, -reference_id)
  expect_identical(bn_apply(model, bare)$x$M, full)
  expect_error(
    bn_apply(model, dplyr::select(study, -batch)),
    "not in 'x': batch.*model\\$columns"
  )
})

test_that("bn_fit() works with just 3 arguments using defaults", {
  cells <- toy_cells()
  model <- suppressWarnings(bn_fit(cells, markers = c("S", "M"), anchor = "b1"))
  expect_s3_class(model, "bn_node_quantile_model")
  expect_identical(model$refit$cluster_markers, c("S", "M"))
  expect_identical(model$refit$grid, c(4L, 4L))
  expect_identical(model$refit$seed, 473L)
  res <- bn_apply(model, cells)
  expect_s3_class(res, "bn_result")
})

test_that("bn_apply() rejects unknown ... arguments", {
  cells <- toy_cells()
  model <- toy_fit(cells)
  expect_error(
    bn_apply(model, cells, foo = 1),
    "Unused argument\\(s\\) in bn_apply\\(\\): foo"
  )
  expect_error(
    bn_apply(model, cells, "none", NULL, NULL, 123),
    "Unused argument\\(s\\) in bn_apply\\(\\): \\(unnamed\\)"
  )
})

test_that("NAMESPACE exports only the 5 v3.0.0 API functions", {
  exports <- getNamespaceExports("bridgenorm")
  expect_setequal(
    exports,
    c("bn_fit", "bn_apply", "bn_extend", "bn_check", "bn_evaluate")
  )
})
