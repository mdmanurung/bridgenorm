# autoplot() methods: every type returns a ggplot that builds.

skip_if_not_installed("ggplot2")

expect_builds <- function(p) {
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_s3_class(built, "ggplot_built")
  expect_gt(length(built$data), 0)
  invisible(built)
}

test_that("autoplot.bn_check draws bridges, noise and cells", {
  tt <- eval_toy()
  chk <- bn_check(
    tt$cells,
    anchor = "b1",
    markers = c("Lin", "M"),
    columns = bn_columns(aliquot = "aliquot")
  )
  for (type in c("bridges", "noise", "cells")) {
    expect_builds(ggplot2::autoplot(chk, type = type))
  }
  # The default type is the first: bridges.
  expect_s3_class(ggplot2::autoplot(chk), "ggplot")
  expect_error(ggplot2::autoplot(chk, type = "other"), "should be one of")
  no_noise <- bn_check(
    tt$cells,
    anchor = "b1",
    columns = bn_columns(aliquot = "aliquot")
  )
  expect_error(
    ggplot2::autoplot(no_noise, type = "noise"),
    "without markers",
    fixed = TRUE
  )
})

test_that("the cells plot draws the min_cells line", {
  tt <- eval_toy()
  chk <- bn_check(
    tt$cells,
    anchor = "b1",
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 123)
  )
  p <- ggplot2::autoplot(chk, type = "cells")
  lines <- Filter(\(l) inherits(l$geom, "GeomHline"), p$layers)
  expect_length(lines, 1)
  expect_equal(lines[[1]]$data$yintercept, 123)
  expect_s3_class(p$theme, "theme")
  expect_true(inherits(p$labels, "ggplot2::labels") || is.list(p$labels))
})

test_that("autoplot.bn_result draws the coverage", {
  tt <- eval_toy()
  expect_builds(ggplot2::autoplot(tt$res, type = "coverage"))
})

test_that("autoplot.bn_evaluation draws emd, variance, coverage and holdout", {
  tt <- eval_toy()
  for (type in c("emd", "variance", "coverage", "mad")) {
    expect_builds(ggplot2::autoplot(tt$ev, type = type))
  }
  expect_error(
    ggplot2::autoplot(tt$ev, type = "holdout"),
    "holdout",
    fixed = TRUE
  )
  ev <- bn_evaluate(tt$cells, tt$res, holdout = "R3")
  expect_builds(ggplot2::autoplot(ev, type = "holdout"))
})

test_that("the plots use theme_bw", {
  tt <- eval_toy()
  p <- ggplot2::autoplot(tt$ev, type = "emd")
  ref <- ggplot2::theme_bw()
  expect_identical(p$theme$panel.border, ref$panel.border)
})

test_that("a list evaluation has no coverage plot", {
  tt <- eval_toy()
  ev <- bn_evaluate(
    tt$cells,
    list(a = tt$res$x),
    columns = bn_columns(aliquot = "aliquot"),
    markers = c("Lin", "M")
  )
  expect_error(
    ggplot2::autoplot(ev, type = "coverage"),
    "bn_result",
    fixed = TRUE
  )
})

test_that("the methods register when ggplot2 loads, without importing it", {
  expect_null(getNamespaceImports("bridgenorm")[["ggplot2"]])
  # Registering twice is harmless.
  expect_silent(.bn_register_autoplot())
  expect_true(is.function(utils::getS3method(
    "autoplot",
    "bn_check",
    envir = asNamespace("ggplot2")
  )))
})

test_that("autoplot mad handles more than 6 batches without shape warnings", {
  tt <- eval_toy()
  ev10 <- tt$ev
  ev10$mad <- tibble::tibble(
    arm = ev10$arms[1],
    batch = sprintf("b%02d", 1:10),
    marker = "M",
    uncorrected = seq(0.5, 1.4, length.out = 10),
    corrected = seq(0.5, 1.4, length.out = 10)
  )
  p <- ggplot2::autoplot(ev10, type = "mad")
  built <- expect_no_warning(expect_builds(p))
  expect_equal(nrow(built$data[[2]]), 10)
  expect_false(anyNA(built$data[[2]]$shape))
})

test_that("autoplot.bn_result draws density with and without raw", {
  tt <- eval_toy()
  expect_builds(ggplot2::autoplot(tt$res, type = "density"))
  expect_builds(ggplot2::autoplot(tt$res, type = "density", raw = tt$cells))
  expect_builds(ggplot2::autoplot(tt$res, type = "density", markers = "M"))
  expect_error(
    ggplot2::autoplot(tt$res, type = "density", markers = "NOPE"),
    "not found",
    fixed = TRUE
  )
  expect_error(
    ggplot2::autoplot(tt$res, type = "density", raw = tt$cells[1:5, ]),
    "same number of rows",
    fixed = TRUE
  )
})

test_that("autoplot.bn_result draws alignment for lambda and residual gamma", {
  tt <- eval_toy()
  res_lam <- tt$res
  res_lam$lambda <- tibble::tibble(
    population = "all",
    marker = c("Lin", "M"),
    lambda_hat = c(1.0, 0.8),
    se = c(0.05, 0.1),
    lambda_used = c(1.0, 0.8),
    n_batches = 2L,
    n_rows = 8L,
    resid_sd_d = 0.1,
    reason = NA_character_
  )
  res_lam$residual <- tibble::tibble(
    population = "all",
    marker = "M",
    batch = c("b1", "b2"),
    gamma_hat = c(0, 0),
    se = c(0.1, 0.1),
    weight = c(1, 1),
    gamma_used = c(0, 0),
    reason = NA_character_
  )
  expect_builds(ggplot2::autoplot(res_lam, type = "alignment"))

  res_gam <- res_lam
  res_gam$residual$gamma_used <- c(-0.05, 0.05)
  expect_builds(ggplot2::autoplot(res_gam, type = "alignment"))

  res_none <- tt$res
  res_none$lambda <- NULL
  expect_error(
    ggplot2::autoplot(res_none, type = "alignment"),
    "study-alignment tables",
    fixed = TRUE
  )
})

test_that("autoplot.bn_evaluation draws study and errors when missing", {
  tt <- eval_toy()
  expect_builds(ggplot2::autoplot(tt$ev, type = "study"))
  ev_no_study <- tt$ev
  ev_no_study$study <- NULL
  expect_error(
    ggplot2::autoplot(ev_no_study, type = "study"),
    "no study report",
    fixed = TRUE
  )
})
