u_fit_table <- function() {
  f <- u_fit()
  build_cells(f$x, f$samples, f$pop)
}

u_fit_args <- function(...) {
  d <- u_fit_table()
  over <- list(...)
  base <- list(
    x = d,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = TF,
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(population = "population"),
    control = bn_control(min_cells = 40, train_cells = 200, rlen = 20)
  )
  for (nm in names(over)) {
    base[nm] <- list(over[[nm]])
  }
  base
}

test_that("bn_control returns a bn_control list with the eight settings, in order", {
  ctl <- bn_control()
  expect_s3_class(ctl, "bn_control", exact = TRUE)
  expect_named(
    ctl,
    c(
      "min_cells",
      "unbridged",
      "train_cells",
      "rlen",
      "fallback",
      "quantile_probs",
      "shrink_k",
      "shrink_target"
    )
  )
  # Opt-in settings are present only when set.
  expect_named(
    bn_control(meta_clusters = 4, table_min_cells = 20),
    c(names(ctl), "meta_clusters", "table_min_cells")
  )
  over <- bn_control(
    min_cells = 7,
    unbridged = "stop",
    train_cells = 11,
    rlen = 13,
    fallback = "abstain",
    quantile_probs = c(0.1, 0.9),
    shrink_k = "eb",
    shrink_target = "quantile"
  )
  expect_equal(over$min_cells, 7)
  expect_equal(over$unbridged, "stop")
  expect_equal(over$train_cells, 11)
  expect_equal(over$rlen, 13)
  expect_equal(over$fallback, "abstain")
  expect_equal(over$quantile_probs, c(0.1, 0.9))
  expect_equal(over$shrink_k, "eb")
  expect_equal(over$shrink_target, "quantile")
  expect_error(bn_control(nope = 1), "unused argument")
})

test_that("bn_fit names every required argument that is missing", {
  expect_error(
    bn_fit(),
    "Required argument(s) with no default: 'x', 'markers', 'anchor', 'transform'.",
    fixed = TRUE
  )
  d <- u_fit_table()
  expect_error(
    bn_fit(d, markers = "M"),
    "Required argument(s) with no default: 'anchor', 'transform'.",
    fixed = TRUE
  )
})

test_that("bn_fit refuses a method, a control and a data type it does not know", {
  a <- u_fit_args()
  expect_error(
    do.call(
      bn_fit,
      c(a[names(a) != "control"], list(method = "eb", control = a$control))
    ),
    "bn_fit needs method = 'node_quantile' or 'paired'.",
    fixed = TRUE
  )
  expect_error(
    do.call(bn_fit, u_fit_args(control = list(min_cells = 40))),
    "'control' must come from bn_control().",
    fixed = TRUE
  )
  expect_error(
    do.call(bn_fit, u_fit_args(x = as.matrix(u_fit_table()[c("Lin", "M")]))),
    "'x' must be a data frame with one row per cell.",
    fixed = TRUE
  )
})

test_that("bn_fit with node_quantile names the settings it needs", {
  expect_error(
    do.call(
      bn_fit,
      u_fit_args(cluster_markers = NULL, grid = NULL, seed = NULL)
    ),
    "method = \"node_quantile\" needs cluster_markers, grid, seed; there is no default.",
    fixed = TRUE
  )
  expect_error(
    do.call(bn_fit, u_fit_args(seed = NULL)),
    "needs seed; there is no default.",
    fixed = TRUE
  )
})

test_that("bn_fit with paired refuses node-only arguments and control settings", {
  a <- u_fit_args(
    method = "paired",
    cluster_markers = NULL,
    grid = NULL,
    seed = NULL,
    control = bn_control(min_cells = 40)
  )
  expect_s3_class(do.call(bn_fit, a), "bn_paired_model")
  expect_error(
    do.call(
      bn_fit,
      u_fit_args(method = "paired", control = bn_control(min_cells = 40))
    ),
    "method = \"paired\" fits no map; leave out cluster_markers, grid, seed.",
    fixed = TRUE
  )
  a$control <- bn_control(min_cells = 40, rlen = 5, shrink_k = 2)
  expect_error(
    do.call(bn_fit, a),
    "uses only min_cells and unbridged from control; leave out rlen, shrink_k.",
    fixed = TRUE
  )
})

test_that("bn_fit names the columns it cannot find", {
  expect_error(
    do.call(
      bn_fit,
      u_fit_args(
        columns = bn_columns(batch = "plate", population = "population")
      )
    ),
    "Column(s) not in 'x': plate. Name the columns with bn_columns().",
    fixed = TRUE
  )
  expect_error(
    bn_columns(sample = c("a", "b")),
    "bn_columns(): 'sample' must be one column name.",
    fixed = TRUE
  )
  expect_error(
    do.call(bn_fit, u_fit_args(markers = c("Lin", "batch"))),
    "Column(s) used both as marker and as sample information: batch.",
    fixed = TRUE
  )
})

test_that("bn_fit stores the column names, the markers and the transform in the model", {
  m <- u_fit()$model
  expect_equal(m$columns$sample, "sample_id")
  expect_equal(m$columns$batch, "batch")
  expect_equal(m$columns$reference, "reference_id")
  expect_null(m$columns$aliquot)
  expect_equal(m$columns$population, "population")
  other <- u_fit_table()
  names(other)[names(other) == "batch"] <- "plate"
  m2 <- suppressWarnings(do.call(
    bn_fit,
    u_fit_args(
      x = other,
      columns = bn_columns(batch = "plate", population = "population")
    )
  ))
  expect_equal(m2$columns$batch, "plate")
  expect_equal(m2$quantiles, m$quantiles)
})

test_that("bn_fit does not change its input and leaves the random number stream alone", {
  a <- u_fit_args()
  before <- a$x
  set.seed(42)
  want <- stats::runif(3)
  set.seed(42)
  m <- suppressWarnings(do.call(bn_fit, a))
  got <- stats::runif(3)
  expect_identical(got, want)
  expect_identical(a$x, before)
  expect_s3_class(m, "bn_node_quantile_model")
})

test_that("bn_fit gives the same model for the same data and seed, apart from the time stamp", {
  a <- suppressWarnings(do.call(bn_fit, u_fit_args()))
  b <- suppressWarnings(do.call(bn_fit, u_fit_args()))
  expect_identical(a$digest, b$digest)
  expect_identical(a$quantiles, b$quantiles)
  c2 <- suppressWarnings(do.call(bn_fit, u_fit_args(seed = 2)))
  expect_false(identical(a$digest, c2$digest))
})

test_that("bn_apply keeps the class, the columns, the order and the other values of the table", {
  m <- u_fit()$model
  d <- tibble::as_tibble(u_fit_table())
  d$note <- seq_len(nrow(d))
  r <- bn_apply(m, d)
  expect_s3_class(r$x, "tbl_df")
  expect_equal(names(r$x), names(d))
  expect_identical(r$x$note, d$note)
  expect_identical(r$x$sample_id, d$sample_id)
  expect_identical(r$x$batch, d$batch)
  expect_equal(nrow(r$x), nrow(d))
  expect_false(isTRUE(all.equal(r$x$M, d$M)))
  # the two clusters (Lin near 1 and near 4) fall in two different nodes
  expect_length(unique(r$nodes[d$Lin < 2.5]), 1)
  expect_length(unique(r$nodes[d$Lin > 2.5]), 1)
  expect_false(identical(r$nodes[d$Lin < 2.5][1], r$nodes[d$Lin > 2.5][1]))
  expect_named(
    r,
    c("x", "actions", "model", "nodes", "excluded", "aliquot_source")
  )
  expect_equal(
    r$aliquot_source,
    "defaulted to the reference id: the data have no aliquot column, so all cells of one reference in one batch form one summary"
  )
  expect_equal(length(r$nodes), nrow(d))
})

test_that("a cell's correction does not depend on the other cells in the table", {
  m <- u_fit()$model
  d <- u_fit_table()
  whole <- bn_apply(m, d)
  set.seed(7)
  pick <- sort(sample(nrow(d), 150))
  part <- bn_apply(m, d[pick, ])
  expect_equal(part$x$M, whole$x$M[pick], tolerance = 1e-12)
  expect_equal(part$x$Lin, whole$x$Lin[pick], tolerance = 1e-12)
  expect_equal(part$nodes, whole$nodes[pick])
  rev_o <- rev(seq_len(nrow(d)))
  rev_res <- bn_apply(m, d[rev_o, ])
  expect_equal(rev_res$x$M, whole$x$M[rev_o], tolerance = 1e-12)
})

test_that("bn_apply leaves the anchor's reference cells where they are", {
  m <- u_fit()$model
  d <- u_fit_table()
  r <- bn_apply(m, d)
  anchor <- d$batch == "b1"
  expect_equal(r$x$M[anchor], d$M[anchor], tolerance = 1e-10)
  expect_equal(r$x$Lin[anchor], d$Lin[anchor], tolerance = 1e-10)
})

test_that("bn_apply moves the other batches toward the anchor", {
  m <- u_fit()$model
  d <- u_fit_table()
  r <- bn_apply(m, d)
  for (b in c("b2", "b3")) {
    rows <- d$batch == b & !is.na(d$reference_id) & d$population == "T"
    raw_gap <- abs(
      mean(d$M[rows]) - mean(d$M[d$batch == "b1" & !is.na(d$reference_id)])
    )
    new_gap <- abs(
      mean(r$x$M[rows]) - mean(d$M[d$batch == "b1" & !is.na(d$reference_id)])
    )
    expect_lt(new_gap, raw_gap)
  }
})

test_that("bn_apply is monotone in the input value within a batch and node", {
  m <- u_fit()$model
  d <- u_fit_table()
  grid_x <- seq(min(d$M) - 1, max(d$M) + 1, length.out = 200)
  rows <- d[d$batch == "b2" & d$sample_id == "D1_b2", ][1, ]
  probe <- rows[rep(1, 200), ]
  probe$M <- grid_x
  r <- bn_apply(m, probe)
  expect_equal(length(unique(r$nodes)), 1)
  expect_false(is.unsorted(r$x$M))
})

test_that("bn_apply needs a model from bn_fit and the columns it was fitted with", {
  m <- u_fit()$model
  d <- u_fit_table()
  expect_error(
    bn_apply(),
    "Required argument(s) with no default: 'model', 'x'.",
    fixed = TRUE
  )
  expect_error(
    bn_apply(list(), d),
    "'model' must come from bn_fit().",
    fixed = TRUE
  )
  expect_error(
    bn_apply(m, d[names(d) != "batch"]),
    "Column(s) not in 'x': batch. The model was fitted with these columns (model$columns).",
    fixed = TRUE
  )
  expect_error(
    bn_apply(m, d, unsupported = "skip"),
    "bn_apply needs unsupported = 'abstain' or 'error'.",
    fixed = TRUE
  )
  expect_error(
    bn_apply(m, as.matrix(d[c("Lin", "M")])),
    "'x' must be a data frame with one row per cell.",
    fixed = TRUE
  )
})

test_that("bn_apply says which batches were left raw", {
  m <- u_fit()$model
  d <- u_fit_table()
  new <- d[d$batch == "b2", ]
  new$batch <- "b9"
  new$sample_id <- paste0(new$sample_id, "_x")
  new$reference_id <- ifelse(is.na(new$reference_id), NA, "Dx")
  expect_message(
    r <- bn_apply(m, new),
    "bn_apply(): no correction applied to batch(es) b9; their values are unchanged. See result$actions$reason.",
    fixed = TRUE
  )
  expect_identical(r$x$M, new$M)
})

test_that("bn_check reports bridges and noise and prints them", {
  d <- u_fit_table()
  chk <- bn_check(
    d,
    anchor = "b1",
    markers = c("Lin", "M"),
    columns = bn_columns(population = "population"),
    control = bn_control(min_cells = 40)
  )
  expect_s3_class(chk, "bn_check")
  expect_named(chk, c("bridges", "cells", "noise"))
  expect_equal(chk$bridges$batch, c("b2", "b3"))
  expect_equal(chk$bridges$bridged, c(TRUE, TRUE))
  expect_equal(chk$bridges$shared_ids, c("D1, D2", "D1, D2"))
  expect_s3_class(chk$noise, "tbl_df")
  expect_equal(sort(unique(chk$noise$marker)), c("Lin", "M"))
  expect_output(
    print(chk),
    "<bn_check> 2 non-anchor batch(es), 0 unbridged",
    fixed = TRUE
  )
  expect_output(print(chk), "$noise:", fixed = TRUE)
  none <- bn_check(d, anchor = "b1")
  expect_null(none$noise)
  expect_error(
    bn_check(d),
    "Required argument(s) with no default: 'anchor'.",
    fixed = TRUE
  )
  expect_error(
    bn_check(d, anchor = "b9"),
    "Anchor batch 'b9' is not in 'x'.",
    fixed = TRUE
  )
})

test_that("bn_extend takes only a node-quantile model and says what is missing", {
  expect_error(
    bn_extend(),
    "Required argument(s) with no default: 'model', 'x'.",
    fixed = TRUE
  )
  expect_error(
    bn_extend(list(), u_fit_table()),
    "'model' must come from bn_fit().",
    fixed = TRUE
  )
  paired <- do.call(
    bn_fit,
    u_fit_args(
      method = "paired",
      cluster_markers = NULL,
      grid = NULL,
      seed = NULL,
      control = bn_control(min_cells = 40)
    )
  )
  expect_error(
    bn_extend(paired, u_fit_table()),
    "bn_extend() takes a model from bn_fit(method = \"node_quantile\").",
    fixed = TRUE
  )
})

test_that("bn_apply with unsupported = 'error' names the pass, batch, node and marker of the first abstention", {
  m <- u_fit()$model
  d <- u_fit_table()
  new <- d[d$batch == "b2", ]
  new$batch <- "b9"
  new$sample_id <- paste0(new$sample_id, "_x")
  new$reference_id <- NA_character_
  expect_message(
    r <- bn_apply(m, new),
    "no correction applied to batch(es) b9",
    fixed = TRUE
  )
  expect_true(all(r$actions$action == "abstain" & r$actions$batch == "b9"))
  expect_equal(sort(unique(r$actions$pass)), 1:2)
  expect_error(
    bn_apply(m, new, unsupported = "error"),
    "row(s) cannot be corrected, e.g. pass 1 / b9 / SOM",
    fixed = TRUE
  )
})

test_that("a paired fit stops when no reference summary reaches min_cells", {
  d <- u_paired_data()
  expect_error(
    .bn_fit_paired(
      d$x,
      d$samples,
      d$x$population,
      "m",
      TF,
      "b1",
      min_cells = 5,
      sample_ids = d$x$sample_id
    ),
    "No reference summary has at least min_cells cells.",
    fixed = TRUE
  )
})

test_that("bn_check lists the reference samples with their cell counts", {
  d <- u_fit_table()
  chk <- bn_check(
    d,
    anchor = "b1",
    columns = bn_columns(population = "population"),
    control = bn_control(min_cells = 100)
  )
  # Hand count: per sample, rows of `d` with that sample id; study samples are not listed.
  per_sample <- table(d$sample_id)
  ref <- unique(d[
    !is.na(d$reference_id),
    c("sample_id", "batch", "reference_id")
  ])
  expect_setequal(chk$cells$sample_id, ref$sample_id)
  expect_identical(
    chk$cells$n_cells,
    as.integer(per_sample[chk$cells$sample_id])
  )
  expect_identical(chk$cells$meets_min_cells, chk$cells$n_cells >= 100L)
  expect_named(
    chk$cells,
    c(
      "sample_id",
      "batch",
      "reference_id",
      "aliquot",
      "n_cells",
      "meets_min_cells"
    )
  )
  expect_true(all(is.na(chk$cells$aliquot)))
})

test_that("the old min_cells and *_col arguments stop with a hint", {
  d <- u_fit_table()
  expect_error(
    bn_check(d, anchor = "b1", min_cells = 40),
    "control = bn_control(min_cells = ...)",
    fixed = TRUE
  )
  expect_error(
    bn_check(d, anchor = "b1", aliquot_col = "aliquot"),
    "columns = bn_columns(...)",
    fixed = TRUE
  )
  expect_error(
    do.call(bn_fit, c(u_fit_args(), list(aliquot_col = "aliquot"))),
    "columns = bn_columns(...)",
    fixed = TRUE
  )
})

test_that("a model keeps the arguments a refit needs", {
  m <- u_fit()$model
  expect_equal(m$refit$method, "node_quantile")
  expect_equal(m$refit$cluster_markers, "Lin")
  expect_equal(m$refit$grid, c(2, 1))
  expect_equal(m$refit$seed, 1)
  expect_equal(m$refit$target, "anchor")
  expect_s3_class(m$refit$control, "bn_control")
  expect_equal(m$refit$control$min_cells, 40)
  expect_identical(m$digest, .bn_digest(m))
})

test_that("bn_apply on a table with no rows returns it unchanged with empty actions", {
  m <- u_fit()$model
  d <- u_fit_table()
  full <- bn_apply(m, d)
  none <- bn_apply(m, d[0, ])
  expect_s3_class(none, "bn_result")
  expect_identical(none$x, d[0, ])
  expect_equal(nrow(none$actions), 0)
  expect_identical(names(none$actions), names(full$actions))
  expect_identical(
    vapply(none$actions, class, ""),
    vapply(full$actions, class, "")
  )
  expect_length(none$nodes, 0)
  expect_identical(none$model$digest, m$digest)
  expect_equal(nrow(none$excluded), 0)
  # A paired model gives empty actions with its own columns.
  p <- do.call(
    bn_fit,
    u_fit_args(
      method = "paired",
      cluster_markers = NULL,
      grid = NULL,
      seed = NULL,
      control = bn_control(min_cells = 40)
    )
  )
  pn <- bn_apply(p, d[0, ])
  expect_identical(names(pn$actions), names(bn_apply(p, d)$actions))
  expect_equal(nrow(pn$actions), 0)
})
