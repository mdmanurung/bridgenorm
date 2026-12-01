test_that("the paired fit gives each batch and population the mean donor difference to the anchor", {
  f <- u_paired_fit()
  e <- f$model$effects
  get <- function(b, p, col = "estimate") {
    e[[col]][e$batch == b & e$population == p]
  }
  expect_equal(get("b2", "T"), 2)
  expect_equal(get("b2", "B"), 5)
  expect_equal(get("b3", "T"), -1)
  expect_equal(get("b3", "B"), 1)
  expect_equal(get("b1", "T"), 0)
  expect_equal(get("b2", "T", "n_donors"), 2L)
  expect_equal(get("b3", "T", "n_donors"), 1L)
  expect_equal(get("b2", "T", "se_donor"), stats::sd(c(1, 3)) / sqrt(2))
  expect_true(is.na(get("b3", "T", "se_donor")))
  expect_equal(get("b1", "T", "support"), "anchor")
  expect_equal(get("b2", "T", "support"), "paired_reference")
  expect_false("b4" %in% e$batch)
  expect_equal(f$model$bridges$bridged, c(TRUE, TRUE, FALSE))
  expect_equal(f$model$bridges$batch, c("b2", "b3", "b4"))
})

test_that(".bn_apply subtracts each (batch, population, marker) effect from its cells", {
  f <- u_paired_fit()
  res <- .bn_apply(
    f$model,
    f$d$x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  eff <- c(b1_T = 0, b2_T = 2, b3_T = -1, b1_B = 0, b2_B = 5, b3_B = 1)
  batch <- f$d$samples$batch[match(f$d$x$sample_id, f$d$samples$sample_id)]
  key <- paste(batch, f$d$x$population, sep = "_")
  expected <- ifelse(key %in% names(eff), f$d$x$m - eff[key], f$d$x$m)
  expect_equal(unname(res$x$m), unname(expected))
  # b4 is unbridged: its cells are exactly the input values
  b4 <- batch == "b4"
  expect_identical(res$x$m[b4], f$d$x$m[b4])
  # other columns come back unchanged and in place
  expect_identical(res$x$sample_id, f$d$x$sample_id)
  expect_identical(res$x$population, f$d$x$population)
  expect_s3_class(res, "bn_result")
  expect_named(res, c("x", "actions", "model", "excluded", "aliquot_source"))
})

test_that("the action table says why each (batch, population, marker) was or was not corrected", {
  f <- u_paired_fit()
  res <- .bn_apply(
    f$model,
    f$d$x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  a <- res$actions
  expect_named(
    a,
    c(
      "batch",
      "population",
      "marker",
      "action",
      "reason_code",
      "reason",
      "estimate",
      "se_donor",
      "n_donors",
      "n_aliquots",
      "n_aliquots_anchor",
      "support",
      "n_cells"
    )
  )
  expect_equal(nrow(a), 8)
  row <- function(b, p) a[a$batch == b & a$population == p, ]
  expect_equal(row("b2", "T")$action, "apply")
  expect_equal(row("b2", "T")$reason_code, "frozen_effect")
  expect_equal(
    row("b2", "T")$reason,
    "Frozen effect from 2 reference donor(s) (paired_reference)."
  )
  expect_equal(row("b2", "T")$n_cells, 8L)
  expect_equal(row("b4", "T")$action, "abstain")
  expect_equal(row("b4", "T")$reason_code, "unbridged_at_fit")
  expect_true(is.na(row("b4", "T")$estimate))
  expect_match(
    row("b4", "B")$reason,
    "Batch shared no reference with the anchor at fit time"
  )
  # rows are ordered by batch, then population, one per marker
  expect_equal(a$batch, rep(c("b1", "b2", "b3", "b4"), each = 2))
  expect_equal(a$population, rep(c("B", "T"), 4))
})

test_that("a population the model never saw is left raw and named as unknown", {
  f <- u_paired_fit()
  d <- u_paired_data(list(list(
    id = "z",
    batch = "b2",
    ref = NA,
    pop = "Z",
    values = c(1, 2, 3)
  )))
  res <- .bn_apply(
    f$model,
    d$x,
    d$samples,
    d$x$population,
    TF,
    "abstain",
    d$x$sample_id
  )
  z <- d$x$population == "Z"
  expect_identical(res$x$m[z], d$x$m[z])
  a <- res$actions
  expect_equal(a$reason_code[a$population == "Z"], "population_unknown")
  expect_equal(
    a$reason[a$population == "Z"],
    "Population label is not in the frozen model."
  )
})

test_that("a known batch without an effect for a population keeps its values", {
  # b3 had no population C at fit time: add C for the anchor and b2 only
  d <- u_paired_data(list(
    list(
      id = "b1_D1_c",
      batch = "b1",
      ref = "D1",
      pop = "C",
      values = c(1, 1, 1, 1)
    ),
    list(
      id = "b2_D1_c",
      batch = "b2",
      ref = "D1",
      pop = "C",
      values = c(3, 3, 3, 3)
    )
  ))
  m <- .bn_fit_paired(
    d$x,
    d$samples,
    d$x$population,
    "m",
    TF,
    "b1",
    min_cells = 4,
    sample_ids = d$x$sample_id
  )
  expect_true("C" %in% m$population_levels)
  d2 <- u_paired_data(list(list(
    id = "b3_study",
    batch = "b3",
    ref = NA,
    pop = "C",
    values = c(7, 8)
  )))
  res <- .bn_apply(
    m,
    d2$x,
    d2$samples,
    d2$x$population,
    TF,
    "abstain",
    d2$x$sample_id
  )
  a <- res$actions
  expect_equal(
    a$reason_code[a$batch == "b3" & a$population == "C"],
    "known_batch_no_effect"
  )
  expect_identical(res$x$m[d2$x$sample_id == "b3_study"], c(7, 8))
})

test_that("a batch the model has not seen gets an effect from its shared references only", {
  f <- u_paired_fit()
  extra <- list(
    list(
      id = "b5_D1",
      batch = "b5",
      ref = "D1",
      pop = "T",
      values = rep(12, 4)
    ),
    list(
      id = "b5_D1B",
      batch = "b5",
      ref = "D1",
      pop = "B",
      values = rep(7, 4)
    ),
    list(id = "b5_s", batch = "b5", ref = NA, pop = "T", values = c(30, 31)),
    list(id = "b6_D7", batch = "b6", ref = "D7", pop = "T", values = rep(9, 4))
  )
  d <- u_paired_data(extra)
  res <- .bn_apply(
    f$model,
    d$x,
    d$samples,
    d$x$population,
    TF,
    "abstain",
    d$x$sample_id
  )
  e <- res$model$effects
  b5 <- e[e$batch == "b5", ]
  expect_equal(b5$estimate[b5$population == "T"], 2)
  expect_equal(b5$estimate[b5$population == "B"], 7)
  expect_equal(unique(b5$source), "integrate")
  expect_false("b6" %in% e$batch)
  expect_equal(res$model$known_batches, c("b1", "b2", "b3", "b4", "b5"))
  # b5's study cells move by the new effect; b6 has no bridge and stays raw
  s5 <- d$x$sample_id == "b5_s"
  expect_equal(res$x$m[s5], c(28, 29))
  b6 <- d$x$sample_id == "b6_D7"
  expect_identical(res$x$m[b6], d$x$m[b6])
  a <- res$actions
  expect_equal(unique(a$reason_code[a$batch == "b5"]), "estimated_new_batch")
  expect_equal(a$reason_code[a$batch == "b6"], "no_bridging_reference")
  # the input model is left as it was, and the updated model points back to it
  expect_false("b5" %in% f$model$effects$batch)
  expect_equal(res$model$parent_digest, f$model$digest)
  expect_identical(res$model$digest, .bn_digest(res$model))
  expect_false(identical(res$model$digest, f$model$digest))
})

test_that("applying to the batches the model knows does not change the model", {
  f <- u_paired_fit()
  res <- .bn_apply(
    f$model,
    f$d$x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  expect_identical(res$model, f$model)
})

test_that("unsupported = 'error' names the first combination that cannot be corrected", {
  f <- u_paired_fit()
  expect_error(
    .bn_apply(
      f$model,
      f$d$x,
      f$d$samples,
      f$d$x$population,
      TF,
      "error",
      f$d$x$sample_id
    ),
    "2 (batch, population, marker) combination(s) cannot be corrected, e.g. b4 / B / m: Batch shared no reference with the anchor at fit time",
    fixed = TRUE
  )
  expect_error(
    .bn_apply(
      f$model,
      f$d$x,
      f$d$samples,
      f$d$x$population,
      TF,
      "skip",
      f$d$x$sample_id
    ),
    "bn_apply needs unsupported = 'abstain' or 'error'.",
    fixed = TRUE
  )
})

test_that(".bn_apply refuses another transform or missing markers", {
  f <- u_paired_fit()
  args <- list(f$model, f$d$x, f$d$samples, f$d$x$population)
  expect_error(
    do.call(
      .bn_apply,
      c(args, list(transform = list(name = "asinh", cofactor = 6)))
    ),
    "Transform mismatch: the model was fitted on asinh (cofactor 5) but 'x' is declared as asinh (cofactor 6).",
    fixed = TRUE
  )
  x <- f$d$x
  names(x)[names(x) == "m"] <- "other"
  expect_error(
    .bn_apply(f$model, x, f$d$samples, x$population, sample_ids = x$sample_id),
    "Marker set mismatch: model marker(s) not in 'x': m.",
    fixed = TRUE
  )
  expect_error(
    .bn_apply(f$model, f$d$x),
    "Required argument(s) with no default: 'samples', 'population'.",
    fixed = TRUE
  )
})

test_that(".bn_apply takes a matrix and returns a matrix with only the marker columns changed", {
  f <- u_paired_fit()
  x <- cbind(m = f$d$x$m, other = seq_along(f$d$x$m))
  res <- .bn_apply(
    f$model,
    x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  expect_true(is.matrix(res$x))
  expect_equal(colnames(res$x), c("m", "other"))
  expect_identical(res$x[, "other"], x[, "other"])
  df <- .bn_apply(
    f$model,
    f$d$x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  expect_equal(unname(res$x[, "m"]), df$x$m)
})

test_that(".bn_restore writes the marker columns back into the shape of the input", {
  df <- tibble::tibble(
    id = c("a", "b"),
    p = c(1, 2),
    q = c(3, 4),
    keep = c("x", "y")
  )
  out <- .bn_restore(df, cbind(p = c(10, 20), q = c(30, 40)), c("p", "q"))
  expect_s3_class(out, "tbl_df")
  expect_equal(out$p, c(10, 20))
  expect_equal(out$q, c(30, 40))
  expect_identical(out$keep, df$keep)
  expect_equal(names(out), names(df))
  # a data frame stays a data frame, and the input is not modified
  plain <- as.data.frame(df)
  out2 <- .bn_restore(plain, cbind(p = c(1, 1), q = c(2, 2)), c("p", "q"))
  expect_false(tibble::is_tibble(out2))
  expect_equal(plain$p, c(1, 2))
  m <- cbind(p = c(1, 2), q = c(3, 4), z = c(5, 6))
  out3 <- .bn_restore(m, cbind(p = c(9, 9), q = c(8, 8)), c("p", "q"))
  expect_equal(out3[, "z"], c(z1 = 5, z2 = 6), ignore_attr = TRUE)
  expect_equal(unname(out3[, "p"]), c(9, 9))
})

test_that("print of a result and of a paired model", {
  f <- u_paired_fit()
  res <- .bn_apply(
    f$model,
    f$d$x,
    f$d$samples,
    f$d$x$population,
    TF,
    "abstain",
    f$d$x$sample_id
  )
  expect_output(
    print(res),
    "<bn_result> 6 applied, 2 abstained (batch x population x marker) | model digest:",
    fixed = TRUE
  )
  expect_output(
    print(f$model),
    "<bn_paired_model> paired_shift | anchor: b1 | batches: 4 | markers: 1 | populations: 2",
    fixed = TRUE
  )
  expect_output(
    print(f$model),
    "Transform: asinh (cofactor 5) | min_cells: 4 | digest:",
    fixed = TRUE
  )
  expect_output(
    print(f$model),
    "6 effect(s); 0 reference summary(ies) excluded; 1 unbridged batch(es)",
    fixed = TRUE
  )
})

test_that("a paired fit with target virtual shifts every batch to the mean of the donor summaries", {
  d <- u_paired_data()
  m <- .bn_fit_paired(
    d$x,
    d$samples,
    d$x$population,
    "m",
    TF,
    "b1",
    min_cells = 4,
    target = "virtual",
    sample_ids = d$x$sample_id
  )
  e <- m$effects
  # D1 T: b1 10, b2 11, b3 9 -> 10; D2 T: b1 20, b2 23 -> 21.5 (b4 is unbridged and out of the goal)
  expect_equal(
    unname(m$targets$target[
      m$targets$reference_id == "D1" & m$targets$population == "T"
    ]),
    10
  )
  expect_equal(
    unname(m$targets$target[
      m$targets$reference_id == "D2" & m$targets$population == "T"
    ]),
    21.5
  )
  expect_equal(
    e$estimate[e$batch == "b1" & e$population == "T"],
    mean(c(0, -1.5))
  )
  expect_equal(
    e$estimate[e$batch == "b2" & e$population == "T"],
    mean(c(1, 1.5))
  )
  expect_equal(m$settings$target, "virtual")
})
