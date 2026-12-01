# A toy for bn_evaluate(): batch b2 is batch b1 shifted by +1 on marker M. Three reference donors (R1 to R3), one
# well each per batch, and four study samples per batch (two timepoints). Lin separates two cell states.
eval_toy_cells <- function() {
  set.seed(11)
  samples <- tibble::tibble(
    sample_id = c(
      paste0(c("r1", "r2", "r3"), "_b1"),
      paste0("s", 1:4, "_b1"),
      paste0(c("r1", "r2", "r3"), "_b2"),
      paste0("s", 1:4, "_b2")
    ),
    batch = rep(c("b1", "b2"), each = 7),
    reference_id = rep(c("R1", "R2", "R3", NA, NA, NA, NA), 2),
    aliquot = rep(c("a1", "a1", "a1", NA, NA, NA, NA), 2),
    timepoint = rep(c(NA, NA, NA, "t1", "t1", "t2", "t2"), 2)
  )
  samples |>
    dplyr::reframe(
      Lin = c(stats::rnorm(150, 1, 0.2), stats::rnorm(150, 4, 0.2)),
      M = c(stats::rnorm(150, 2, 0.3), stats::rnorm(150, 1, 0.3)) +
        1 * (batch == "b2") +
        0.2 * (timepoint %in% "t2"),
      .by = c(sample_id, batch, reference_id, aliquot, timepoint)
    )
}

eval_toy_fit <- function(cells, ...) {
  bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 300, rlen = 20),
    ...
  )
}

# Cells, model, result and evaluation, built once per test run.
eval_toy <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cells <- eval_toy_cells()
      model <- suppressWarnings(eval_toy_fit(cells))
      res <- bn_apply(model, cells)
      cache <<- list(
        cells = cells,
        model = model,
        res = res,
        ev = bn_evaluate(cells, res, covariates = "timepoint")
      )
    }
    cache
  }
})
