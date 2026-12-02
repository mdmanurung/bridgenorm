# bn_explore(): the app object, the subsample and the server logic (shiny::testServer).

explore_args <- function(cells, ...) {
  list(
    x = cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 300, rlen = 20),
    covariates = "timepoint",
    ...
  )
}

test_that("bn_explore returns a shiny app", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  app <- do.call(bn_explore, explore_args(eval_toy()$cells))
  expect_s3_class(app, "shiny.appobj")
})

test_that("the subsample keeps up to cells_per_sample cells per sample, by seed", {
  cells <- eval_toy()$cells
  a <- .bn_subsample(cells, "sample_id", 100, seed = 473)
  b <- .bn_subsample(cells, "sample_id", 100, seed = 473)
  c2 <- .bn_subsample(cells, "sample_id", 100, seed = 1)
  expect_identical(a, b)
  expect_false(identical(a, c2))
  expect_true(all(table(a$sample_id) == 100))
  # Row order is kept, and a sample under the limit stays whole.
  expect_identical(
    a$sample_id,
    cells$sample_id[match(a$sample_id, cells$sample_id)][seq_len(nrow(a))]
  )
  small <- .bn_subsample(cells, "sample_id", 10000, seed = 473)
  expect_identical(small, cells)
  # The caller's random stream is left alone.
  set.seed(5)
  want <- stats::runif(1)
  set.seed(5)
  .bn_subsample(cells, "sample_id", 100, seed = 473)
  expect_identical(stats::runif(1), want)
})

test_that("the control call lists every setting", {
  expect_identical(
    .bn_control_call(bn_control()),
    paste0(
      "bn_control(min_cells = 50, unbridged = \"abstain\", train_cells = 500, rlen = 100, ",
      "fallback = \"global\", quantile_probs = seq(0.025, 0.975, length.out = 21), ",
      "shrink_k = 1000, shrink_target = \"value\")"
    )
  )
  ctl <- bn_control(shrink_k = 300, quantile_probs = c(0.1, 0.5, 0.9))
  call <- .bn_control_call(ctl)
  expect_match(call, "shrink_k = 300", fixed = TRUE)
  expect_identical(eval(parse(text = call)), ctl)
})

test_that("the server fits at start, and Refit with a new shrink_k changes the model and the call", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")
  args <- explore_args(eval_toy()$cells)
  server <- do.call(.bn_explore_server, args)
  shiny::testServer(server, {
    session$flushReact()
    first <- fit()
    expect_null(first$error)
    expect_s3_class(first$model, "bn_node_quantile_model")
    expect_s3_class(first$evaluation, "bn_evaluation")
    digest1 <- first$model$digest
    call1 <- control_call()
    expect_match(call1, "shrink_k = 1000", fixed = TRUE)
    # Changing an input alone does not refit.
    session$setInputs(shrink_k = 300)
    expect_identical(fit()$model$digest, digest1)
    session$setInputs(refit = 1)
    second <- fit()
    expect_false(identical(second$model$digest, digest1))
    expect_identical(second$model$refit$control$shrink_k, 300)
    expect_match(control_call(), "shrink_k = 300", fixed = TRUE)
    expect_match(output$control_call, "shrink_k = 300", fixed = TRUE)
  })
})

test_that("the server shows a failed fit as a message, not a crash", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")
  server <- do.call(.bn_explore_server, explore_args(eval_toy()$cells))
  shiny::testServer(server, {
    session$setInputs(min_cells = 1e6, refit = 1)
    expect_false(is.null(fit()$error))
  })
})

test_that("bn_explore says which package is missing", {
  expect_error(
    .bn_need_packages(c("notapackage123"), "bn_explore()"),
    "bn_explore() needs the notapackage123 package",
    fixed = TRUE
  )
})

test_that("the server keeps custom quantile_probs, accepts shrink_k = eb and shows fit warnings", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")
  args <- explore_args(eval_toy()$cells)
  args$control <- bn_control(quantile_probs = c(0.1, 0.5, 0.9))
  server <- do.call(.bn_explore_server, args)
  shiny::testServer(server, {
    session$setInputs(n_probs = 3, shrink_k = "eb", refit = 1)
    f <- fit()
    expect_identical(f$control$quantile_probs, c(0.1, 0.5, 0.9))
    expect_identical(f$control$shrink_k, "eb")
    expect_type(f$warnings, "character")
    expect_type(output$fit_warnings, "character")
  })
})

test_that("opt-in settings reach the control call and the refit", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")
  ctl <- bn_control(
    meta_clusters = 2,
    shift_shrink_k = 100,
    table_min_cells = 60
  )
  call <- .bn_control_call(ctl)
  expect_match(
    call,
    "shrink_target = \"value\", meta_clusters = 2, shift_shrink_k = 100, table_min_cells = 60)",
    fixed = TRUE
  )
  expect_identical(eval(parse(text = call)), ctl)
  args <- explore_args(eval_toy()$cells)
  args$control <- bn_control(
    min_cells = args$control$min_cells,
    train_cells = args$control$train_cells,
    rlen = args$control$rlen,
    meta_clusters = 2,
    shift_shrink_k = 100
  )
  server <- do.call(.bn_explore_server, args)
  shiny::testServer(server, {
    session$flushReact()
    expect_null(fit()$error)
    expect_identical(fit()$model$settings$meta_clusters, 2)
    expect_identical(fit()$model$settings$shift_shrink_k, 100)
    expect_match(
      control_call(),
      "meta_clusters = 2, shift_shrink_k = 100",
      fixed = TRUE
    )
  })
})
