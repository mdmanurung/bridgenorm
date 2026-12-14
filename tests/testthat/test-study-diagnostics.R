# bn_evaluate(): study-cell diagnostics (spread_ratio, shift, study coverage), with expected values worked by hand.

# Batches b1 and b2 each hold a bridge donor R1 and study samples of 10 cells; s1 and s3 are in b1, s2 in b2.
# Values 1 to 10 have median 5.5 and MAD 1.4826 * 2.5; study sample s2 is 10 to 100 (MAD 10 times larger).
study_cells <- function() {
  v <- 1:10
  tibble::tibble(
    sample_id = rep(c("r1_b1", "s1", "s3", "r1_b2", "s2"), each = 10),
    batch = rep(c("b1", "b1", "b1", "b2", "b2"), each = 10),
    reference_id = rep(c("R1", NA, NA, "R1", NA), each = 10),
    M = c(v, v, v, v + 1, 10 * v)
  )
}

study_ev <- function(arms, x = study_cells()) {
  suppressMessages(bn_evaluate(
    x,
    arms,
    markers = "M",
    columns = bn_columns()
  ))
}

# Scale a sample's values around its median by `ratio`, then add `shift`; other samples stay as they are.
rescale <- function(cells, ratio = c(), shift = 0) {
  for (s in names(ratio)) {
    i <- cells$sample_id == s
    m <- stats::median(cells$M[i])
    cells$M[i] <- m + ratio[[s]] * (cells$M[i] - m) + shift
  }
  cells
}

test_that("an arm that halves the spread of the study samples has spread_ratio 0.5 and shift 0", {
  cells <- study_cells()
  ev <- study_ev(list(half = rescale(cells, c(s1 = 0.5, s2 = 0.5, s3 = 0.5))))
  expect_named(
    ev$study,
    c(
      "arm",
      "batch",
      "population",
      "marker",
      "spread_ratio",
      "shift",
      "n_samples"
    )
  )
  expect_equal(ev$study$arm, c("half", "half"))
  expect_equal(ev$study$batch, c("b1", "b2"))
  expect_equal(ev$study$population, c("all", "all"))
  expect_equal(ev$study$spread_ratio, c(0.5, 0.5))
  expect_equal(ev$study$shift, c(0, 0))
  # b1 has two study samples (s1, s3), b2 has one (s2); the bridge donor is not a study sample.
  expect_equal(ev$study$n_samples, c(2L, 1L))
})

test_that("an identity arm has ratio 1 and shift 0, and a collapse arm has ratio 0", {
  cells <- study_cells()
  collapse <- cells
  # Every cell goes to the marker median of its sample: MAD 0 after, so ratio 0.
  collapse$M <- stats::ave(cells$M, cells$sample_id, FUN = stats::median)
  ev <- study_ev(list(same = cells, flat = collapse))
  same <- ev$study[ev$study$arm == "same", ]
  flat <- ev$study[ev$study$arm == "flat", ]
  expect_equal(same$spread_ratio, c(1, 1))
  expect_equal(same$shift, c(0, 0))
  expect_equal(flat$spread_ratio, c(0, 0))
  expect_equal(flat$shift, c(0, 0))
})

test_that("the ratio and the shift are medians over the study samples of a batch", {
  cells <- study_cells()
  # b1: s1 halved and moved by +2, s3 unchanged. Median of (0.5, 1) is 0.75; median of (2, 0) is 1.
  arm <- rescale(cells, c(s1 = 0.5), shift = 0)
  arm$M[arm$sample_id == "s1"] <- arm$M[arm$sample_id == "s1"] + 2
  ev <- study_ev(list(mixed = arm))
  b1 <- ev$study[ev$study$batch == "b1", ]
  expect_equal(b1$spread_ratio, 0.75)
  expect_equal(b1$shift, 1)
  expect_equal(b1$n_samples, 2L)
  # b2 has s2 alone, unchanged.
  b2 <- ev$study[ev$study$batch == "b2", ]
  expect_equal(b2$spread_ratio, 1)
  expect_equal(b2$shift, 0)
})

test_that("a sample with uncorrected MAD 0 gives NA, and the study table has one row per arm", {
  cells <- study_cells()
  cells$M[cells$sample_id == "s2"] <- 3
  arm <- cells
  arm$M[arm$sample_id == "s2"] <- 4
  ev <- study_ev(list(a = arm, b = cells), x = cells)
  expect_equal(nrow(ev$study), 4L)
  expect_true(is.na(ev$study$spread_ratio[
    ev$study$arm == "a" & ev$study$batch == "b2"
  ]))
  expect_equal(ev$study$shift[ev$study$arm == "a" & ev$study$batch == "b2"], 1)
  expect_equal(
    ev$study$n_samples[ev$study$arm == "a" & ev$study$batch == "b2"],
    1L
  )
})

test_that("population labels split the rows, and cells without a label are left out", {
  cells <- study_cells()
  cells$pop <- rep(c("A", "B"), 25)
  cells$pop[cells$sample_id == "s3"] <- NA
  half <- rescale(cells, c(s1 = 0.5, s2 = 0.5, s3 = 0.5))
  ev <- suppressMessages(bn_evaluate(
    cells,
    list(half = half),
    markers = "M",
    columns = bn_columns(population = "pop")
  ))
  expect_setequal(ev$study$population, c("A", "B"))
  # s3 has no label, so b1 has one sample (s1) per population.
  expect_true(all(ev$study$n_samples[ev$study$batch == "b1"] == 1L))
  expect_equal(nrow(ev$study), 4L)
})

test_that("without study samples the study table is NULL", {
  cells <- study_cells()
  cells$reference_id[is.na(cells$reference_id)] <- "R1"
  ev <- suppressMessages(bn_evaluate(
    cells,
    list(same = cells),
    markers = "M",
    columns = bn_columns()
  ))
  expect_null(ev$study)
})

test_that("a bn_result of a node-quantile model reports where study cells got a map, a shift or stayed raw", {
  tt <- eval_toy()
  sc <- tt$ev$study_coverage
  expect_named(sc, c("batch", "action", "n_cells", "share"))
  expect_equal(sc$action, rep(c("quantile map", "node shift", "raw"), 2))
  # Four study samples of 300 cells per batch, two markers: 2400 cell-marker pairs per batch.
  expect_equal(
    tapply(sc$n_cells, sc$batch, sum),
    c(b1 = 2400, b2 = 2400),
    ignore_attr = TRUE
  )
  expect_equal(
    tapply(sc$share, sc$batch, sum),
    c(b1 = 1, b2 = 1),
    ignore_attr = TRUE
  )
  # Every node has a quantile map in the toy, so no study cell is raw.
  expect_equal(sc$share[sc$action == "quantile map"], c(1, 1))
  expect_equal(sc$share[sc$action == "raw"], c(0, 0))
  expect_s3_class(tt$ev$study, "tbl_df")
  expect_setequal(tt$ev$study$arm, "bridgenorm")
  expect_equal(tt$ev$study$n_samples, rep(4L, 4))
  # Batch b2 sits 1 above b1 on M, so the correction moves its study cells down by about 1.
  m <- tt$ev$study[tt$ev$study$marker == "M", ]
  expect_equal(m$shift[m$batch == "b2"], -1, tolerance = 0.1)
  expect_equal(m$shift[m$batch == "b1"], 0, tolerance = 0.05)
})

test_that("a list of corrected tables has no study coverage", {
  expect_null(study_ev(list(same = study_cells()))$study_coverage)
})

test_that("print shows the spread range per arm and the raw share", {
  out <- paste(utils::capture.output(print(eval_toy()$ev)), collapse = "\n")
  expect_match(out, "Study cells", fixed = TRUE)
  expect_match(out, "spread_ratio", fixed = TRUE)
  expect_match(out, "raw", fixed = TRUE)
})

test_that("study coverage on a fine grid counts node-shift pairs from the final nodes of study cells", {
  cells <- eval_toy_cells()
  model <- suppressWarnings(bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(4, 4),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 10, train_cells = 300, rlen = 20)
  ))
  res <- bn_apply(model, cells)
  sc <- suppressMessages(bn_evaluate(cells, res))$study_coverage
  # Expected by hand: study cells per batch and node, times the markers of each pass-2 row of that node.
  a <- res$actions[res$actions$pass == 2L, ]
  study <- is.na(cells$reference_id)
  seen <- table(batch = cells$batch[study], node = res$nodes[study])
  pairs <- function(b, kind) {
    rows <- a[a$batch == b, ]
    rows <- rows[
      switch(
        kind,
        quantile = rows$reason_code == "node_quantile",
        shift = rows$reason_code != "node_quantile" & rows$action == "apply",
        raw = rows$reason_code != "node_quantile" & rows$action != "apply"
      ),
    ]
    sum(seen[b, as.character(rows$node)])
  }
  want <- vapply(
    c("quantile", "shift", "raw"),
    function(k) vapply(c("b1", "b2"), pairs, numeric(1), kind = k),
    numeric(2)
  )
  expect_gt(want["b1", "shift"], 0)
  expect_equal(sc$n_cells[sc$action == "node shift"], unname(want[, "shift"]))
  expect_equal(
    sc$n_cells[sc$action == "quantile map"],
    unname(want[, "quantile"])
  )
  expect_equal(sc$n_cells[sc$action == "raw"], unname(want[, "raw"]))
  expect_equal(
    tapply(sc$n_cells, sc$batch, sum),
    c(b1 = 2400, b2 = 2400),
    ignore_attr = TRUE
  )
})

test_that("a batch without study cells has NA shares, not NaN", {
  tt <- eval_toy()
  cells <- is.na(tt$cells$reference_id) & tt$cells$batch == "b1"
  sc <- .bn_coverage(tt$res, cells = cells)
  expect_equal(sc$n_cells[sc$batch == "b2"], c(0L, 0L, 0L))
  expect_true(all(
    is.na(sc$share[sc$batch == "b2"]) & !is.nan(sc$share[sc$batch == "b2"])
  ))
  expect_equal(sum(sc$share[sc$batch == "b1"]), 1)
})

test_that("the printed raw share is pooled over batches and NA when there are no study pairs", {
  tt <- eval_toy()
  expect_equal(.bn_study_summary(tt$ev)$raw, 0)
  ev <- tt$ev
  ev$study_coverage$n_cells <- 0L
  expect_identical(.bn_study_summary(ev)$raw, NA_real_)
})

test_that("study cells without a population label are left out, and study is NULL when none remain", {
  cells <- study_cells()
  cells$pop <- "A"
  cells$pop[is.na(cells$reference_id)] <- NA
  # The variance step cannot run without labelled study cells, so call the study step directly.
  arms <- list(uncorrected = cells, same = cells)
  study <- is.na(cells$reference_id)
  expect_null(.bn_study_diagnostics(
    arms,
    cells,
    bn_columns(population = "pop"),
    "M",
    study
  ))
})
