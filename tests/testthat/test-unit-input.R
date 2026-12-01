test_that(".bn_stop_missing names every argument left out", {
  expect_null(.bn_stop_missing(c(a = FALSE, b = FALSE)))
  expect_error(
    .bn_stop_missing(c(x = TRUE, y = FALSE, z = TRUE)),
    "Required argument(s) with no default: 'x', 'z'.",
    fixed = TRUE
  )
})

test_that(".bn_check_choice returns the value or lists the allowed ones", {
  expect_equal(.bn_check_choice("b", "arg", c("a", "b")), "b")
  expect_error(
    .bn_check_choice("c", "arg", c("a", "b"), what = "bn_fit"),
    "bn_fit needs arg = 'a' or 'b'.",
    fixed = TRUE
  )
  expect_error(.bn_check_choice(c("a", "b"), "arg", c("a", "b")), "needs arg")
  expect_error(.bn_check_choice(NA_character_, "arg", c("a", "b")), "needs arg")
  expect_error(.bn_check_choice(1, "arg", c("a", "b")), "needs arg")
})

test_that(".bn_check_target takes anchor or virtual only", {
  expect_equal(.bn_check_target("anchor"), "anchor")
  expect_equal(.bn_check_target("virtual"), "virtual")
  expect_error(
    .bn_check_target("mean"),
    "'target' must be \"anchor\" or \"virtual\".",
    fixed = TRUE
  )
  expect_error(.bn_check_target(NULL), "'target' must be")
  expect_error(.bn_check_target(c("anchor", "virtual")), "'target' must be")
})

test_that(".bn_check_transform keeps the name and a double cofactor", {
  expect_identical(
    .bn_check_transform(list(name = "asinh", cofactor = 5L)),
    list(name = "asinh", cofactor = 5)
  )
  expect_identical(
    .bn_check_transform(list(name = "none")),
    list(name = "none")
  )
  expect_identical(
    .bn_check_transform(list(name = "log", cofactor = 2L)),
    list(name = "log", cofactor = 2)
  )
  expect_identical(
    .bn_check_transform(list(name = "asinh", cofactor = 5, note = "x")),
    list(name = "asinh", cofactor = 5)
  )
})

test_that(".bn_check_transform refuses a transform without a name or an asinh cofactor", {
  expect_error(
    .bn_check_transform("asinh"),
    "must be a list with a 'name' string"
  )
  expect_error(
    .bn_check_transform(list(cofactor = 5)),
    "must be a list with a 'name' string"
  )
  expect_error(.bn_check_transform(list(name = NA_character_)), "'name' string")
  expect_error(.bn_check_transform(list(name = c("a", "b"))), "'name' string")
  for (bad in list(NULL, 0, -1, NA_real_, c(1, 2), "5")) {
    expect_error(
      .bn_check_transform(list(name = "asinh", cofactor = bad)),
      "needs a positive 'cofactor'"
    )
  }
})

test_that(".bn_transform_label writes the name and the cofactor", {
  expect_equal(
    .bn_transform_label(list(name = "asinh", cofactor = 5)),
    "asinh (cofactor 5)"
  )
  expect_equal(
    .bn_transform_label(list(name = "asinh", cofactor = 6000)),
    "asinh (cofactor 6000)"
  )
  expect_equal(.bn_transform_label(list(name = "none")), "none")
})

test_that(".bn_check_min_cells takes one whole number of at least 1", {
  expect_silent(.bn_check_min_cells(1))
  expect_silent(.bn_check_min_cells(50L))
  for (bad in list(0, -3, 2.5, NA_real_, c(1, 2), "5", NULL)) {
    expect_error(
      .bn_check_min_cells(bad),
      "'min_cells' must be one whole number of at least 1.",
      fixed = TRUE
    )
  }
})

test_that(".bn_check_goal_batches returns the sorted goal or stops", {
  s <- u_samples()
  expect_null(.bn_check_goal_batches(NULL, "anchor", s))
  expect_equal(
    .bn_check_goal_batches(c("b2", "b1"), "virtual", s),
    c("b1", "b2")
  )
  expect_error(
    .bn_check_goal_batches(c("b1", "b2"), "anchor", s),
    "'goal_batches' needs target = \"virtual\".",
    fixed = TRUE
  )
  expect_error(
    .bn_check_goal_batches("b1", "virtual", s),
    "two or more distinct batch names"
  )
  expect_error(
    .bn_check_goal_batches(c("b1", "b1"), "virtual", s),
    "two or more distinct"
  )
  expect_error(
    .bn_check_goal_batches(c("b1", NA), "virtual", s),
    "two or more distinct"
  )
  expect_error(
    .bn_check_goal_batches(1:2, "virtual", s),
    "two or more distinct"
  )
  expect_error(
    .bn_check_goal_batches(c("b1", "b9"), "virtual", s),
    "not among the batches in 'x': b9.",
    fixed = TRUE
  )
})

test_that(".bn_warn_linear names the markers whose 99th percentile exceeds 100", {
  x <- cbind(
    a = rep(1, 200),
    b = c(rep(1, 150), rep(500, 50)),
    c = rep(-300, 200)
  )
  expect_warning(
    .bn_warn_linear(x, c("a", "b", "c")),
    "Marker(s) b, c have values above 100",
    fixed = TRUE
  )
  expect_no_warning(.bn_warn_linear(x, "a"))
  # a data frame is read the same way
  expect_warning(
    .bn_warn_linear(as.data.frame(x), "b"),
    "Marker(s) b have",
    fixed = TRUE
  )
  # one cell in a hundred is not enough
  y <- cbind(a = c(rep(1, 199), 500))
  expect_no_warning(.bn_warn_linear(y, "a"))
})

test_that(".bn_warn_linear names at most five markers", {
  x <- matrix(1000, nrow = 3, ncol = 7, dimnames = list(NULL, paste0("m", 1:7)))
  expect_warning(
    .bn_warn_linear(x, colnames(x)),
    "Marker(s) m1, m2, m3, m4, m5 have",
    fixed = TRUE
  )
})

test_that(".bn_check_samples refuses bad sample tables with the reason", {
  s <- u_samples()
  expect_identical(.bn_check_samples(s), s)
  expect_error(
    .bn_check_samples(s[c("sample_id", "batch")]),
    "'samples' must be a data frame with columns"
  )
  expect_error(
    .bn_check_samples(as.matrix(s)),
    "'samples' must be a data frame"
  )
  dup <- s
  dup$sample_id[2] <- "s1"
  expect_error(.bn_check_samples(dup), "one row per sample_id, none missing")
  na_id <- s
  na_id$sample_id[2] <- NA
  expect_error(.bn_check_samples(na_id), "one row per sample_id, none missing")
  na_batch <- s
  na_batch$batch[3] <- NA
  expect_error(
    .bn_check_samples(na_batch),
    "A sample has a missing batch.",
    fixed = TRUE
  )
})

test_that(".bn_check_samples names the column and the samples that are blank", {
  s <- u_samples()
  s$reference_id[2] <- " "
  s$reference_id[3] <- ""
  expect_error(
    .bn_check_samples(s),
    "The reference id column is empty or blank for sample(s): s2, s3.",
    fixed = TRUE
  )
  a <- u_samples()
  a$aliquot[1] <- ""
  expect_error(
    .bn_check_samples(a),
    "The aliquot column is empty or blank for sample(s): s1.",
    fixed = TRUE
  )
  cr <- u_samples()
  cr$batch[2] <- "b1\r"
  expect_error(
    .bn_check_samples(cr),
    "The batch column contains a carriage return.",
    fixed = TRUE
  )
})

test_that(".bn_cells builds the per-cell table", {
  u <- u_toy()
  cells <- u$d$cells
  expect_named(
    cells,
    c(
      "row",
      "sample_id",
      "batch",
      "population",
      "is_reference",
      "reference_id",
      "aliquot"
    )
  )
  expect_equal(cells$row, 1:15)
  expect_equal(cells$batch, rep(c("b1", "b1", "b2", "b2"), c(4, 4, 4, 3)))
  expect_equal(cells$is_reference, rep(c(TRUE, FALSE), c(12, 3)))
  expect_equal(cells$reference_id, c(rep("D1", 12), rep(NA, 3)))
  expect_equal(cells$aliquot, c(rep(c("a1", "a2", "a3"), each = 4), rep(NA, 3)))
  expect_equal(u$d$aliquot_source, "aliquot column")
  expect_identical(u$d$xm, u$xm)
})

test_that(".bn_cells takes the aliquot from the reference id when the table has no aliquot column", {
  u <- u_toy()
  d <- .bn_cells(
    u$xm,
    u$samples[c("sample_id", "batch", "reference_id")],
    rep("T", 15),
    "m",
    u$ids
  )
  expect_equal(d$cells$aliquot, c(rep("D1", 12), rep(NA, 3)))
  expect_match(
    d$aliquot_source,
    "^defaulted to the reference id: the data have no aliquot column"
  )
})

test_that(".bn_cells reads the sample ids from a matrix argument or a sample_id column", {
  u <- u_toy()
  expect_error(
    .bn_cells(u$xm, u$samples, rep("T", 15), "m", NULL),
    "needs 'sample_ids', one per row"
  )
  df <- data.frame(sample_id = u$ids, m = u$xm[, "m"])
  d <- .bn_cells(df, u$samples, rep("T", 15), "m", NULL)
  expect_equal(d$cells$sample_id, u$ids)
  expect_equal(unname(d$xm[, "m"]), unname(u$xm[, "m"]))
  expect_error(
    .bn_cells(df[c("m")], u$samples, rep("T", 15), "m", NULL),
    "'x' needs a 'sample_id' column, or pass 'sample_ids'.",
    fixed = TRUE
  )
  expect_error(
    .bn_cells(list(1), u$samples, "T", "m", "s1"),
    "'x' must be a numeric matrix or a data frame.",
    fixed = TRUE
  )
  # explicit sample ids win over the column
  d2 <- .bn_cells(df, u$samples, rep("T", 15), "m", rev(u$ids))
  expect_equal(d2$cells$sample_id, rev(u$ids))
})

test_that(".bn_cells refuses unusable cell data", {
  u <- u_toy()
  pop <- rep("T", 15)
  chr <- matrix(as.character(u$xm), ncol = 1, dimnames = list(NULL, "m"))
  expect_error(
    .bn_cells(chr, u$samples, pop, "m", u$ids),
    "A matrix 'x' must be numeric.",
    fixed = TRUE
  )
  expect_error(
    .bn_cells(u$xm, u$samples, pop, "zz", u$ids),
    "Marker(s) not in 'x': zz.",
    fixed = TRUE
  )
  for (bad in c(NA, NaN, Inf, -Inf)) {
    xb <- u$xm
    xb[3, 1] <- bad
    expect_error(
      .bn_cells(xb, u$samples, pop, "m", u$ids),
      "Marker values must be finite; found NA, NaN or Inf.",
      fixed = TRUE
    )
  }
  expect_error(
    .bn_cells(u$xm, u$samples, pop[-1], "m", u$ids),
    "population column must have one non-missing label per cell"
  )
  pop_na <- pop
  pop_na[2] <- NA
  expect_error(
    .bn_cells(u$xm, u$samples, pop_na, "m", u$ids),
    "population column must have one non-missing label"
  )
  expect_error(
    .bn_cells(u$xm, u$samples, rep("T\r", 15), "m", u$ids),
    "population column contains a carriage return",
    fixed = TRUE
  )
  expect_error(
    .bn_cells(u$xm, u$samples, pop, "m", u$ids[-1]),
    "one non-missing value per row of 'x'"
  )
  ids_na <- u$ids
  ids_na[1] <- NA
  expect_error(
    .bn_cells(u$xm, u$samples, pop, "m", ids_na),
    "one non-missing value per row of 'x'"
  )
  expect_error(
    .bn_cells(u$xm, u$samples[1:2, ], pop, "m", u$ids),
    "Sample(s) in 'x' missing from 'samples': s3, s4.",
    fixed = TRUE
  )
  no_aliquot <- u$samples
  no_aliquot$aliquot[1] <- NA
  expect_error(
    .bn_cells(u$xm, no_aliquot, pop, "m", u$ids),
    "Reference sample(s) have a missing 'aliquot': s1.",
    fixed = TRUE
  )
})

test_that(".bn_cells keeps the marker order it is given, and doubles", {
  xi <- matrix(1:6, ncol = 2, dimnames = list(NULL, c("a", "b")))
  samples <- data.frame(sample_id = "s", batch = "b1", reference_id = "D")
  d <- .bn_cells(xi, samples, rep("T", 3), c("b", "a"), rep("s", 3))
  expect_equal(colnames(d$xm), c("b", "a"))
  expect_equal(storage.mode(d$xm), "double")
  expect_equal(unname(d$xm[, "b"]), c(4, 5, 6))
})

test_that(".bn_bridge_table lists each non-anchor batch with its shared references", {
  tb <- .bn_bridge_table(
    c("b1", "b1", "b2", "b2", "b3", "b3", "b4"),
    c("D2", "D1", "D1", "D2", "D1", NA, NA),
    "b1"
  )
  expect_equal(tb$batch, c("b2", "b3", "b4"))
  expect_equal(tb$n_shared_with_anchor, c(2L, 1L, 0L))
  expect_equal(tb$shared_ids, c("D1, D2", "D1", ""))
  expect_equal(tb$bridged, c(TRUE, TRUE, FALSE))
})

test_that(".bn_bridges refuses an anchor that is not in the samples", {
  s <- u_samples()
  expect_equal(.bn_bridges(s, "b1")$batch, "b2")
  expect_error(
    .bn_bridges(s, "b9"),
    "Anchor batch 'b9' is not in 'x'.",
    fixed = TRUE
  )
  expect_error(
    .bn_bridges(anchor = "b1"),
    "Required argument(s) with no default: 'samples'.",
    fixed = TRUE
  )
})

test_that("bn_columns() keeps the names and allows no aliquot or population column", {
  cols <- bn_columns("sid", "bt", "ref", NULL, NULL)
  expect_equal(cols$sample, "sid")
  expect_equal(cols$batch, "bt")
  expect_equal(cols$reference, "ref")
  expect_null(cols$aliquot)
  expect_null(cols$population)
  expect_equal(
    names(cols),
    c("sample", "batch", "reference", "aliquot", "population")
  )
  expect_equal(bn_columns("a", "b", "c", "d", "e")$population, "e")
})

test_that("bn_columns() names the argument that is not one column name", {
  expect_error(
    bn_columns(NULL, "b", "c", NULL, NULL),
    "bn_columns(): \'sample\' must be one column name.",
    fixed = TRUE
  )
  expect_error(
    bn_columns("a", c("b", "c"), "c", NULL, NULL),
    "bn_columns(): \'batch\' must be one column name.",
    fixed = TRUE
  )
  expect_error(
    bn_columns("a", "b", NA_character_, NULL, NULL),
    "bn_columns(): \'reference\' must be one column name.",
    fixed = TRUE
  )
  expect_error(
    bn_columns("a", "b", "c", "", NULL),
    "bn_columns(): \'aliquot\' must be one column name.",
    fixed = TRUE
  )
  expect_error(
    bn_columns("a", "b", "c", NULL, 3),
    "bn_columns(): \'population\' must be one column name.",
    fixed = TRUE
  )
})

u_cols <- function() {
  bn_columns("sample_id", "batch", "reference_id", "aliquot", "population")
}

u_table <- function() {
  s <- u_samples()
  data.frame(
    sample_id = rep(s$sample_id, each = 2),
    batch = rep(s$batch, each = 2),
    reference_id = rep(s$reference_id, each = 2),
    aliquot = rep(s$aliquot, each = 2),
    population = rep(c("T", "B"), 4),
    m = 1:8
  )
}

test_that(".bn_input returns one sample row per sample, the populations and the cell ids", {
  inp <- .bn_input(u_table(), u_cols(), "m")
  expect_s3_class(inp$samples, "data.frame")
  expect_false(tibble::is_tibble(inp$samples))
  expect_equal(nrow(inp$samples), 4)
  expect_equal(inp$samples$sample_id, c("s1", "s2", "s3", "s4"))
  expect_equal(inp$samples$aliquot, c("a1", "a2", "a3", NA))
  expect_equal(inp$population, rep(c("T", "B"), 4))
  expect_equal(inp$sample_ids, rep(c("s1", "s2", "s3", "s4"), each = 2))
})

test_that(".bn_input gives one population when there is no population column", {
  cols <- bn_columns("sample_id", "batch", "reference_id", NULL, NULL)
  inp <- .bn_input(u_table(), cols, "m")
  expect_equal(inp$population, rep("all", 8))
  expect_false("aliquot" %in% names(inp$samples))
})

test_that(".bn_input names the problem in the table", {
  x <- u_table()
  expect_error(
    .bn_input(as.matrix(x[, "m", drop = FALSE]), u_cols(), "m"),
    "'x' must be a data frame with one row per cell.",
    fixed = TRUE
  )
  expect_error(
    .bn_input(x[names(x) != "batch"], u_cols(), "m"),
    "Column(s) not in 'x': batch. Name the columns with bn_columns().",
    fixed = TRUE
  )
  expect_error(
    .bn_input(x, u_cols(), c("m", "batch")),
    "Column(s) used both as marker and as sample information: batch.",
    fixed = TRUE
  )
  na_id <- x
  na_id$sample_id[1] <- NA
  expect_error(
    .bn_input(na_id, u_cols(), "m"),
    "'x$sample_id' has a missing sample id.",
    fixed = TRUE
  )
  two <- x
  two$batch[1] <- "b2"
  expect_error(
    .bn_input(two, u_cols(), "m"),
    "Sample(s) with more than one batch, reference id or aliquot in 'x': s1.",
    fixed = TRUE
  )
  two <- x
  two$aliquot[1] <- "a9"
  expect_error(
    .bn_input(two, u_cols(), "m"),
    "more than one batch, reference id or aliquot"
  )
})

test_that(".bn_input for a fitted model tolerates a missing aliquot or reference column", {
  x <- u_table()
  no_aliquot <- .bn_input(
    x[names(x) != "aliquot"],
    u_cols(),
    "m",
    fitted = TRUE
  )
  expect_false("aliquot" %in% names(no_aliquot$samples))
  no_ref <- .bn_input(
    x[names(x) != "reference_id"],
    u_cols(),
    "m",
    fitted = TRUE
  )
  expect_true(all(is.na(no_ref$samples$reference_id)))
  expect_error(
    .bn_input(x[names(x) != "batch"], u_cols(), "m", fitted = TRUE),
    "The model was fitted with these columns (model$columns).",
    fixed = TRUE
  )
})

test_that(".bn_gate returns unbridged batches or stops", {
  br <- tibble::tibble(
    batch = c("b2", "b3"),
    n_shared_with_anchor = c(1L, 0L),
    shared_ids = c("D", ""),
    bridged = c(TRUE, FALSE)
  )
  expect_equal(.bn_gate(br, "abstain"), "b3")
  expect_error(
    .bn_gate(br, "stop"),
    "Batch(es) share no reference with the anchor batch: b3.",
    fixed = TRUE
  )
  expect_equal(.bn_gate(br[1, ], "stop"), character(0))
})

test_that(".bn_bridges_after_min_cells counts only the summaries that passed min_cells", {
  summ <- tibble::tibble(batch = c("b1", "b2"), reference_id = c("D1", "D1"))
  br <- .bn_bridges_after_min_cells(c("b1", "b2", "b3"), summ, "b1")
  expect_equal(br$batch, c("b2", "b3"))
  expect_equal(br$bridged, c(TRUE, FALSE))
  expect_equal(br$shared_ids, c("D1", ""))
  # a batch with no summary left is unbridged
  summ2 <- summ[1, ]
  expect_equal(
    .bn_bridges_after_min_cells(c("b1", "b2"), summ2, "b1")$bridged,
    FALSE
  )
})

test_that(".bn_fit_common refuses markers, anchors and batches it cannot use", {
  u <- u_toy()
  h <- data.frame(batch = c("b1", "b2"), study = "all")
  run <- function(
    markers = "m",
    anchor = "b1",
    hierarchy = h,
    min_cells = 2,
    transform = TF
  ) {
    .bn_fit_common(
      u$xm,
      u$samples,
      rep("T", 15),
      markers,
      transform,
      anchor,
      hierarchy,
      min_cells,
      u$ids,
      "bn_fit"
    )
  }
  ok <- run()
  expect_named(ok, c("d", "transform", "batches", "bridges"))
  expect_equal(ok$batches, c("b1", "b2"))
  expect_equal(ok$transform, TF)
  expect_error(
    run(markers = c("m", "m")),
    "'markers' must be unique, non-missing strings.",
    fixed = TRUE
  )
  expect_error(run(markers = character()), "'markers' must be unique")
  expect_error(run(markers = NA_character_), "'markers' must be unique")
  expect_error(
    run(anchor = c("b1", "b2")),
    "'anchor' must be one batch name.",
    fixed = TRUE
  )
  expect_error(
    run(anchor = "b9"),
    "Anchor batch 'b9' is not in 'x'. Batches: b1, b2.",
    fixed = TRUE
  )
  expect_error(run(min_cells = 0), "'min_cells' must be one whole number")
  expect_error(
    run(hierarchy = h["batch"]),
    "bn_fit needs hierarchy = data frame with columns 'batch' and 'study'.",
    fixed = TRUE
  )
  h_na <- h
  h_na$study[1] <- NA
  expect_error(
    run(hierarchy = h_na),
    "'hierarchy' has a missing batch or study label"
  )
  expect_error(
    run(hierarchy = h[1, ]),
    "'hierarchy' needs one row per batch in 'x'; missing: b2.",
    fixed = TRUE
  )
  expect_error(
    run(hierarchy = rbind(h, h[1, ])),
    "'hierarchy' needs one row per batch"
  )
})

test_that(".bn_fit_common refuses data with one batch", {
  u <- u_toy()
  one <- u$samples[1:2, ]
  expect_error(
    .bn_fit_common(
      u$xm[1:8, , drop = FALSE],
      one,
      rep("T", 8),
      "m",
      TF,
      "b1",
      data.frame(batch = "b1", study = "all"),
      2,
      u$ids[1:8],
      "bn_fit"
    ),
    "'x' has one batch; there is nothing to correct.",
    fixed = TRUE
  )
})

test_that(".bn_fit_common bridges come from the samples present in x", {
  u <- u_toy()
  # b2's only reference sample has no cells in x, so b2 shares nothing with the anchor
  keep <- u$ids != "s3"
  com <- .bn_fit_common(
    u$xm[keep, , drop = FALSE],
    u$samples,
    rep("T", sum(keep)),
    "m",
    TF,
    "b1",
    data.frame(batch = c("b1", "b2"), study = "all"),
    2,
    u$ids[keep],
    "bn_fit"
  )
  expect_equal(com$bridges$bridged, FALSE)
})
