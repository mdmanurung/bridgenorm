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
