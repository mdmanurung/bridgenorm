test_that(".bn_q_table is stats::quantile type 7 of every column", {
  set.seed(2)
  xm <- cbind(
    a = stats::rnorm(37),
    b = stats::rexp(37),
    c = stats::runif(37, -3, 3)
  )
  probs <- c(0.025, 0.1, 0.5, 0.9, 0.975)
  q <- .bn_q_table(xm, probs)
  expect_equal(dim(q), c(5, 3))
  expect_equal(colnames(q), c("a", "b", "c"))
  expect_null(rownames(q))
  expect_equal(q, u_quantile_table(xm, probs))
})

test_that(".bn_q_table of a few values is the linear interpolation between order statistics", {
  xm <- cbind(m = c(4, 1, 3, 2))
  # type 7: h = (n - 1) p + 1; p = 0.5 -> h = 2.5 -> 2.5; p = 0.25 -> h = 1.75 -> 1.75; p = 1/3 -> h = 2 -> 2
  q <- .bn_q_table(xm, c(0.25, 0.5, 1 / 3))
  expect_equal(unname(q[, 1]), c(1.75, 2.5, 2))
  one_row <- .bn_q_table(cbind(m = 7), c(0.2, 0.8))
  expect_equal(unname(one_row[, 1]), c(7, 7))
  one_col <- .bn_q_table(cbind(m = 1:5 * 1), c(0.5, 0.75))
  expect_equal(dim(one_col), c(2, 1))
})

test_that(".bn_marker_matrix returns the marker columns as a double matrix in the given order", {
  df <- tibble::tibble(id = c("x", "y"), a = 1:2, b = c(2.5, 3.5))
  out <- .bn_marker_matrix(df, c("b", "a"))
  expect_true(is.matrix(out))
  expect_equal(colnames(out), c("b", "a"))
  expect_equal(storage.mode(out), "double")
  expect_equal(unname(out[, "a"]), c(1, 2))
  m <- matrix(1:6, ncol = 3, dimnames = list(NULL, c("p", "q", "r")))
  out_m <- .bn_marker_matrix(m, c("r", "p"))
  expect_equal(storage.mode(out_m), "double")
  expect_equal(unname(out_m[, "r"]), c(5, 6))
  expect_equal(dim(out_m), c(2, 2))
  expect_equal(dim(.bn_marker_matrix(df, "a")), c(2, 1))
})

u_ref_cells <- function() {
  tibble::tibble(
    batch = c(rep("b1", 6), rep("b2", 6)),
    reference_id = c(
      "D1",
      "D1",
      "D1",
      "D2",
      "D2",
      "D2",
      "D1",
      "D1",
      "D2",
      "D2",
      "D2",
      "D2"
    ),
    aliquot = c(
      "a1",
      "a1",
      "a1",
      "a2",
      "a2",
      "a2",
      "a3",
      "a3",
      "a4",
      "a4",
      "a4",
      "a4"
    )
  )
}

test_that(".bn_big_aliquot flags cells of aliquots with at least min_cells cells in their batch", {
  rc <- u_ref_cells()
  expect_equal(
    .bn_big_aliquot(rc, 3),
    c(rep(TRUE, 6), FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)
  )
  expect_equal(
    .bn_big_aliquot(rc, 4),
    c(rep(FALSE, 6), FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)
  )
  expect_equal(.bn_big_aliquot(rc, 2), rep(TRUE, 12))
  expect_equal(.bn_big_aliquot(rc, 7), rep(FALSE, 12))
  # the same aliquot name in two batches is two aliquots
  rc$aliquot <- "a"
  rc$reference_id <- "D1"
  expect_equal(.bn_big_aliquot(rc, 6), rep(TRUE, 12))
  expect_equal(.bn_big_aliquot(rc, 7), rep(FALSE, 12))
})

test_that(".bn_batch_donors lists the sorted donors per batch from big aliquots only", {
  rc <- u_ref_cells()
  big <- .bn_big_aliquot(rc, 3)
  expect_equal(.bn_batch_donors(rc, big), list(b1 = c("D1", "D2"), b2 = "D2"))
  all_big <- rep(TRUE, 12)
  expect_equal(
    .bn_batch_donors(rc, all_big),
    list(b1 = c("D1", "D2"), b2 = c("D1", "D2"))
  )
  none <- .bn_batch_donors(rc, rep(FALSE, 12))
  expect_equal(names(none), c("b1", "b2"))
  expect_equal(lengths(none, use.names = FALSE), c(0L, 0L))
  rc$reference_id[1:3] <- "D0"
  expect_equal(.bn_batch_donors(rc, all_big)$b1, c("D0", "D2"))
})

test_that(".bn_warn_donor_share warns for batches whose donor shares differ by more than 10 points", {
  rc <- tibble::tibble(
    batch = rep(c("b1", "b2", "b3"), each = 10),
    reference_id = c(
      rep(c("D1", "D2"), each = 5),
      rep(c("D1", "D2"), c(8, 2)),
      rep(c("D1", "D2"), c(6, 4))
    )
  )
  big <- rep(TRUE, 30)
  donors <- .bn_batch_donors(rc, big)
  # b2 is 80/20 against the anchor's 50/50; b3 is 60/40
  expect_warning(
    off <- .bn_warn_donor_share(rc, big, donors, c("b2", "b3"), "b1"),
    "differ from the anchor's by more than 10 percentage points in batch(es) b2.",
    fixed = TRUE
  )
  expect_equal(off, "b2")
  expect_no_warning(out <- .bn_warn_donor_share(rc, big, donors, "b3", "b1"))
  expect_equal(out, character(0))
})

test_that(".bn_warn_donor_share has nothing to compare when the anchor has one donor", {
  rc <- tibble::tibble(
    batch = rep(c("b1", "b2"), each = 4),
    reference_id = c(rep("D1", 4), "D1", "D1", "D1", "D2")
  )
  big <- rep(TRUE, 8)
  donors <- .bn_batch_donors(rc, big)
  expect_no_warning(out <- .bn_warn_donor_share(rc, big, donors, "b2", "b1"))
  expect_equal(out, character(0))
})

test_that(".bn_shrink_table by quantile is qa + w (q - qa) + (1 - w) (curve_batch - curve_target), sorted", {
  qa <- cbind(m = c(0, 1, 2))
  q <- cbind(m = c(1, 2, 4))
  curve_target <- cbind(m = c(0, 1, 2))
  curve_batch <- cbind(m = c(2, 3, 4))
  # n = 100, k = 100: w = 1/2
  out <- .bn_shrink_table(
    q,
    100,
    c(m = 100),
    qa,
    "quantile",
    curve_target,
    curve_batch
  )
  expect_equal(unname(out[, "m"]), c(0, 1, 2) + 0.5 * c(1, 1, 2) + 0.5 * 2)
  expect_equal(unname(out[, "m"]), c(1.5, 2.5, 4))
  # k = 0: the node's own table
  expect_equal(
    unname(.bn_shrink_table(
      q,
      100,
      c(m = 0),
      qa,
      "quantile",
      curve_target,
      curve_batch
    )[, "m"]),
    c(1, 2, 4)
  )
  # n = 0: the target shifted by the batch-wide offset
  expect_equal(
    unname(.bn_shrink_table(
      q,
      0,
      c(m = 5),
      qa,
      "quantile",
      curve_target,
      curve_batch
    )[, "m"]),
    c(2, 3, 4)
  )
})

test_that(".bn_shrink_table by value is w q + (1 - w) the value target of qa", {
  qa <- cbind(m = c(0.5, 1.5, 2))
  q <- cbind(m = c(1, 2, 3))
  curve_target <- cbind(m = c(0, 1, 2))
  curve_batch <- cbind(m = c(0, 1, 5))
  # the batch-wide map sends 0.5 -> 0.5, 1.5 -> 3, 2 -> 5
  out <- .bn_shrink_table(
    q,
    300,
    c(m = 100),
    qa,
    "value",
    curve_target,
    curve_batch
  )
  expect_equal(unname(out[, "m"]), 0.75 * c(1, 2, 3) + 0.25 * c(0.5, 3, 5))
})

test_that(".bn_shrink_table weights each marker with its own k and sorts every column", {
  qa <- cbind(a = c(0, 1, 2), b = c(0, 1, 2))
  curve <- cbind(a = c(0, 1, 2), b = c(0, 1, 2))
  q <- cbind(a = c(3, 1, 2), b = c(3, 1, 2))
  out <- .bn_shrink_table(
    q,
    10,
    c(a = 0, b = 1e12),
    qa,
    "quantile",
    curve,
    curve
  )
  # a keeps q (k = 0), then sorts; b is the target (weight ~ 0)
  expect_equal(unname(out[, "a"]), c(1, 2, 3))
  expect_equal(unname(out[, "b"]), c(0, 1, 2), tolerance = 1e-9)
  expect_false(is.unsorted(out[, "a"]))
  expect_false(is.unsorted(out[, "b"]))
})

test_that(".bn_value_target interpolates inside the knots and moves by the outer difference beyond them", {
  curve_target <- cbind(m = c(0, 1, 2))
  curve_batch <- cbind(m = c(10, 12, 20))
  qa <- cbind(m = c(-1, 0.5, 1.5, 3))
  out <- .bn_value_target(qa, curve_target, curve_batch)
  # below: -1 + (10 - 0); inside: 11 and 16; above: 3 + (20 - 2)
  expect_equal(unname(out[, "m"]), c(9, 11, 16, 21))
  expect_equal(colnames(out), "m")
})

test_that(".bn_value_target falls back to the median offset when the target has one distinct knot", {
  curve_target <- cbind(m = c(1, 1, 1))
  curve_batch <- cbind(m = c(5, 6, 7))
  qa <- cbind(m = c(0, 1, 2))
  expect_equal(
    unname(.bn_value_target(qa, curve_target, curve_batch)[, "m"]),
    c(5, 6, 7)
  )
  # the middle row of an even-length table is the one above the half: ceiling(4 / 2) = 2
  curve_target4 <- cbind(m = rep(1, 4))
  curve_batch4 <- cbind(m = c(2, 4, 9, 16))
  expect_equal(
    unname(.bn_value_target(
      cbind(m = c(0, 1, 2, 3)),
      curve_target4,
      curve_batch4
    )[, "m"]),
    c(3, 4, 5, 6)
  )
})

test_that(".bn_value_target treats markers one at a time", {
  curve_target <- cbind(a = c(0, 1, 2), b = c(1, 1, 1))
  curve_batch <- cbind(a = c(0, 2, 4), b = c(3, 3, 3))
  qa <- cbind(a = c(0.5, 1.5, 3), b = c(0, 1, 2))
  out <- .bn_value_target(qa, curve_target, curve_batch)
  expect_equal(unname(out[, "a"]), c(1, 3, 3 + 4 - 2))
  expect_equal(unname(out[, "b"]), c(2, 3, 4))
})

u_eb_fixture <- function(shift = c(0, 0), n = 100) {
  set.seed(8)
  probs <- seq(0.1, 0.9, length.out = 5)
  keys <- c("A\r1", "A\r2", "B\r1", "B\r2")
  x1m <- do.call(
    rbind,
    lapply(seq_along(keys), function(i) {
      off <- if (i == 3) {
        shift[1]
      } else if (i == 4) {
        shift[2]
      } else {
        0
      }
      cbind(
        u = stats::rnorm(n, 0, 1 + i / 10) + off,
        v = stats::rnorm(n, 2, 0.5 + i / 10) + off
      )
    })
  )
  groups <- stats::setNames(
    split(seq_len(nrow(x1m)), rep(keys, each = n)),
    keys
  )
  quantiles <- lapply(groups, \(i) .bn_q_table(x1m[i, , drop = FALSE], probs))
  batch <- rep(c("A", "A", "B", "B"), each = n)
  batch_q <- lapply(split(seq_len(nrow(x1m)), batch), \(i) {
    .bn_q_table(x1m[i, , drop = FALSE], probs)
  })
  list(
    quantiles = quantiles,
    groups = groups,
    x1m = x1m,
    todo = c("B\r1", "B\r2"),
    batch_q = batch_q,
    probs = probs,
    n = n
  )
}

# The same formula written out with loops over nodes and markers.
u_eb_reference <- function(f, floor = 300) {
  mid <- which.min(abs(f$probs - 0.5))
  k <- numeric(2)
  for (j in 1:2) {
    d2 <- v <- s2 <- numeric(0)
    for (g in f$todo) {
      node <- sub(".*\r", "", g)
      a <- paste0("A\r", node)
      off <- f$batch_q[["B"]][mid, j] - f$batch_q[["A"]][mid, j]
      d <- f$quantiles[[g]][mid, j] - f$quantiles[[a]][mid, j] - off
      s_g <- stats::var(f$x1m[f$groups[[g]], j])
      s_a <- stats::var(f$x1m[f$groups[[a]], j])
      d2 <- c(d2, d^2)
      v <- c(v, (pi / 2) * (s_g / f$n + s_a / f$n))
      s2 <- c(s2, s_g)
    }
    tau2 <- max(mean(d2) - mean(v), 1e-6)
    k[j] <- max((pi / 2) * stats::median(s2) / tau2, floor)
  }
  stats::setNames(k, c("u", "v"))
}

test_that(".bn_eb_shrink_k is (pi / 2) median(s2) / tau2, floored at 300", {
  f <- u_eb_fixture(shift = c(0.4, -0.5))
  got <- .bn_eb_shrink_k(
    f$quantiles,
    f$groups,
    f$x1m,
    f$todo,
    "A",
    f$batch_q,
    f$probs
  )
  expect_equal(got, u_eb_reference(f))
  expect_named(got, c("u", "v"))
})

test_that(".bn_eb_shrink_k never goes below the floor and caps tau2 from below at 1e-6", {
  big <- u_eb_fixture(shift = c(30, -30))
  expect_equal(
    .bn_eb_shrink_k(
      big$quantiles,
      big$groups,
      big$x1m,
      big$todo,
      "A",
      big$batch_q,
      big$probs
    ),
    c(u = 300, v = 300)
  )
  # no node deviation beyond the offset: tau2 is floored and k is huge
  f <- u_eb_fixture()
  f$quantiles[["B\r1"]] <- f$quantiles[["A\r1"]]
  f$quantiles[["B\r2"]] <- f$quantiles[["A\r2"]]
  f$batch_q$B <- f$batch_q$A
  got <- .bn_eb_shrink_k(
    f$quantiles,
    f$groups,
    f$x1m,
    f$todo,
    "A",
    f$batch_q,
    f$probs
  )
  expect_true(all(got > 1e4))
  expect_equal(got, u_eb_reference(f))
  expect_equal(
    .bn_eb_shrink_k(
      f$quantiles,
      f$groups,
      f$x1m,
      f$todo,
      "A",
      f$batch_q,
      f$probs,
      floor = 1e9
    ),
    c(u = 1e9, v = 1e9)
  )
})

test_that("the fitted model has the fields, settings and class of a node-quantile model", {
  f <- u_fit()
  m <- f$model
  expect_s3_class(m, c("bn_node_quantile_model", "bn_model"), exact = TRUE)
  expect_equal(
    names(m),
    c(
      "schema_version",
      "settings",
      "target_curve",
      "markers",
      "transform",
      "anchor",
      "pass1",
      "pass2",
      "quantiles",
      "software",
      "created",
      "parent_digest",
      "digest",
      "refit",
      "columns"
    )
  )
  expect_equal(m$schema_version, "bn_node_quantile_model/4")
  expect_equal(m$markers, c("Lin", "M"))
  expect_equal(m$anchor, "b1")
  expect_equal(m$transform, TF)
  expect_equal(m$settings$quantile_probs, seq(0.025, 0.975, length.out = 21))
  expect_equal(m$settings$tail, "shift")
  expect_equal(m$settings$quantile_type, 7L)
  expect_equal(m$settings$min_cells, 40)
  expect_equal(m$settings$shrink_k, 1000)
  expect_equal(m$settings$shrink_k_marker, c(Lin = 1000, M = 1000))
  expect_equal(m$settings$shrink_target, "value")
  expect_true(is.na(m$parent_digest))
  expect_match(m$digest, "^[0-9a-f]{32}$")
  expect_equal(m$columns$population, "population")
  expect_s3_class(m$pass1, "bn_node_model")
  expect_equal(m$pass1$settings$grid, c(2L, 1L))
  expect_equal(m$pass1$settings$seed, 1)
  expect_equal(m$pass1$map$labels, c("SOM1", "SOM2"))
  expect_equal(dim(m$pass1$map$nodes), c(2, 1))
  expect_equal(m$pass1$map$cluster_markers, "Lin")
})

test_that("a fitted model keeps a table for each batch and node with the anchor's donors", {
  m <- u_fit()$model
  expect_equal(
    sort(names(m$quantiles)),
    c("b1\rSOM1", "b1\rSOM2", "b2\rSOM1", "b2\rSOM2", "b3\rSOM1", "b3\rSOM2")
  )
  for (tb in m$quantiles) {
    expect_equal(dim(tb), c(21, 2))
    expect_equal(colnames(tb), c("Lin", "M"))
    expect_false(any(apply(tb, 2, is.unsorted)))
  }
  expect_equal(dim(m$target_curve), c(21, 2))
})

# Corrected reference cells after pass 1 and the pass-2 nodes, from the model's own passes.
u_pass_values <- function(f) {
  m <- f$model
  d <- build_cells(f$x, f$samples, f$pop)
  ref <- !is.na(d$reference_id)
  x <- f$x[ref, ]
  ids <- x$sample_id
  pop <- f$pop[ref]
  r1 <- .bn_apply(m$pass1, x, f$samples, pop, TF, "abstain", ids)
  r2 <- .bn_apply(m$pass2, r1$x, f$samples, pop, TF, "abstain", ids)
  list(
    x1 = as.matrix(r1$x[c("Lin", "M")]),
    nodes = r2$nodes,
    batch = d$batch[ref],
    donor = d$reference_id[ref]
  )
}

test_that("with shrink_k = 0 every table is equal-weighted quantile of the pass-1 cells of its batch and node", {
  f <- u_fit_sim(shrink_k = 0)
  v <- u_pass_values(f)
  key <- paste(v$batch, v$nodes, sep = "\r")
  probs <- seq(0.025, 0.975, length.out = 21)
  expect_equal(sort(names(f$model$quantiles)), sort(unique(key)))
  for (g in names(f$model$quantiles)) {
    i <- key == g
    expect_equal(
      f$model$quantiles[[g]],
      bridgenorm:::.bn_q_table(v$x1[i, , drop = FALSE], probs, v$donor[i]),
      info = g
    )
  }
  ib1 <- v$batch == "b1"
  expect_equal(
    f$model$target_curve,
    bridgenorm:::.bn_q_table(v$x1[ib1, , drop = FALSE], probs, v$donor[ib1])
  )
})

test_that("a fitted table is its raw table shrunk toward the anchor, and the anchor's tables stay raw", {
  f <- u_fit()
  v <- u_pass_values(f)
  key <- paste(v$batch, v$nodes, sep = "\r")
  probs <- seq(0.025, 0.975, length.out = 21)
  raw <- function(g) {
    i <- key == g
    bridgenorm:::.bn_q_table(v$x1[i, , drop = FALSE], probs, v$donor[i])
  }
  batch_raw <- function(b) {
    i <- v$batch == b
    bridgenorm:::.bn_q_table(v$x1[i, , drop = FALSE], probs, v$donor[i])
  }
  k <- c(Lin = 1000, M = 1000)
  expect_equal(f$model$quantiles[["b1\rSOM1"]], raw("b1\rSOM1"))
  expect_equal(f$model$quantiles[["b1\rSOM2"]], raw("b1\rSOM2"))
  for (b in c("b2", "b3")) {
    for (node in c("SOM1", "SOM2")) {
      g <- paste(b, node, sep = "\r")
      want <- .bn_shrink_table(
        raw(g),
        sum(key == g),
        k,
        raw(paste("b1", node, sep = "\r")),
        "value",
        batch_raw("b1"),
        batch_raw(b)
      )
      expect_equal(f$model$quantiles[[g]], want, info = g)
    }
  }
})

test_that("bn_apply equals a cell-by-cell reading of the model's effects, maps and tables", {
  f <- u_fit()
  d <- build_cells(f$x, f$samples, f$pop)
  res <- bn_apply(f$model, d)
  ora <- u_oracle_apply(f$model, d)
  expect_equal(
    as.matrix(res$x[c("Lin", "M")]),
    ora$x,
    ignore_attr = TRUE,
    tolerance = 1e-10
  )
  expect_equal(res$nodes, ora$nodes)
})

test_that("the oracle also holds for a fit with other settings and a study-sample batch", {
  f <- u_fit_sim(
    grid = c(3, 1),
    shrink_k = 200,
    shrink_target = "quantile",
    quantile_probs = c(0.1, 0.3, 0.5, 0.7, 0.9),
    seed = 4
  )
  d <- build_cells(f$x, f$samples, f$pop)
  res <- bn_apply(f$model, d)
  ora <- u_oracle_apply(f$model, d)
  expect_equal(
    as.matrix(res$x[c("Lin", "M")]),
    ora$x,
    ignore_attr = TRUE,
    tolerance = 1e-10
  )
  expect_equal(res$nodes, ora$nodes)
})

test_that("bn_validate refuses a quantile model with a changed table or schema", {
  m <- u_fit()$model
  expect_invisible(.bn_validate_node_quantile(m))
  bad <- m
  bad$quantiles[[1]][1, 1] <- bad$quantiles[[1]][1, 1] + 1e-9
  expect_error(
    .bn_validate_node_quantile(bad),
    "Digest mismatch: the model changed after it was frozen.",
    fixed = TRUE
  )
  old <- m
  old$schema_version <- "bn_node_quantile_model/0"
  expect_error(
    .bn_validate_node_quantile(old),
    "Unsupported schema_version 'bn_node_quantile_model/0'; this package reads 'bn_node_quantile_model/4'.",
    fixed = TRUE
  )
  inner <- m
  inner$pass2$map$nodes[1, 1] <- inner$pass2$map$nodes[1, 1] + 1
  inner$digest <- .bn_digest(inner)
  expect_error(.bn_validate_node_quantile(inner), "Digest mismatch")
})

test_that("print shows the anchor, the nodes per pass and the number of tables", {
  m <- u_fit()$model
  expect_output(
    print(m),
    "<bn_node_quantile_model> | anchor: b1 | nodes per pass: 2 | quantile tables: 6 | digest:",
    fixed = TRUE
  )
  # print returns its argument without printing it twice
  capture.output(res <- withVisible(print(m)))
  expect_false(res$visible)
  expect_identical(res$value, m)
  expect_output(
    print(m$pass1),
    "<bn_node_model> paired | anchor: b1 | nodes: 2 (2 x 1) | fallback: global | digest:",
    fixed = TRUE
  )
})

test_that("bn_extend's table for a late batch is its raw table shrunk toward the frozen anchor table", {
  e <- extend_setup()
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  d <- build_cells(e$x, e$samples, e$pop)
  ref <- !is.na(d$reference_id)
  # pass-1 values and pass-2 nodes of the reference cells, with the effects bn_apply() estimates for b3
  upd <- apply_cells(e$model, e$x, e$samples, e$pop)$model
  ids <- e$x$sample_id[ref]
  r1 <- .bn_apply(
    upd$pass1,
    e$x[ref, ],
    e$samples,
    e$pop[ref],
    TF,
    "abstain",
    ids
  )
  r2 <- .bn_apply(upd$pass2, r1$x, e$samples, e$pop[ref], TF, "abstain", ids)
  x1 <- as.matrix(r1$x[c("Lin", "M")])
  probs <- e$model$settings$quantile_probs
  k <- e$model$settings$shrink_k_marker
  b3 <- d$batch[ref] == "b3"
  expect_equal(
    sort(setdiff(names(ext$quantiles), names(e$model$quantiles))),
    c("b3\rSOM1", "b3\rSOM2")
  )
  for (node in c("SOM1", "SOM2")) {
    rows <- b3 & r2$nodes == node
    want <- .bn_shrink_table(
      bridgenorm:::.bn_q_table(
        x1[rows, , drop = FALSE],
        probs,
        d$reference_id[ref][rows]
      ),
      sum(rows),
      k,
      e$model$quantiles[[paste("b1", node, sep = "\r")]],
      "value",
      e$model$target_curve,
      bridgenorm:::.bn_q_table(
        x1[b3, , drop = FALSE],
        probs,
        d$reference_id[ref][b3]
      )
    )
    expect_equal(
      ext$quantiles[[paste("b3", node, sep = "\r")]],
      want,
      info = node
    )
  }
  # the earlier tables are untouched, and the model records the extension
  expect_identical(ext$quantiles[names(e$model$quantiles)], e$model$quantiles)
  expect_equal(ext$settings$extended_batches, "b3")
  expect_equal(ext$parent_digest, e$model$digest)
})

test_that("bn_extend with shrink_k = 0 stores the raw table of the late batch", {
  e <- extend_setup(shrink_k = 0)
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  d <- build_cells(e$x, e$samples, e$pop)
  ref <- !is.na(d$reference_id)
  upd <- apply_cells(e$model, e$x, e$samples, e$pop)$model
  ids <- e$x$sample_id[ref]
  r1 <- .bn_apply(
    upd$pass1,
    e$x[ref, ],
    e$samples,
    e$pop[ref],
    TF,
    "abstain",
    ids
  )
  r2 <- .bn_apply(upd$pass2, r1$x, e$samples, e$pop[ref], TF, "abstain", ids)
  x1 <- as.matrix(r1$x[c("Lin", "M")])
  rows <- d$batch[ref] == "b3" & r2$nodes == "SOM1"
  expect_equal(
    ext$quantiles[["b3\rSOM1"]],
    bridgenorm:::.bn_q_table(
      x1[rows, , drop = FALSE],
      e$model$settings$quantile_probs,
      d$reference_id[ref][rows]
    )
  )
})
