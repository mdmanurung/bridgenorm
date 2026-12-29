test_that("bn_quantile_interp matches stats::approx with ties and constant-shift tails", {
  qb <- c(-1, 0, 0, 1, 2)
  qa <- c(-0.5, 0.2, 0.6, 1.5, 2.5)
  v <- c(-3, -1, -0.5, 0, 0.5, 1, 1.5, 2, 4, NA_real_)
  got <- bridgenorm:::bn_quantile_interp(v, qb, qa)
  want <- stats::approx(qb, qa, xout = v, ties = mean, rule = 2)$y
  low <- !is.na(v) & v < qb[1]
  high <- !is.na(v) & v > qb[length(qb)]
  want[low] <- v[low] + qa[1] - qb[1]
  want[high] <- v[high] + qa[length(qa)] - qb[length(qb)]
  expect_equal(got$y, want, tolerance = 1e-12)
  expect_equal(got$n_tail, 2)
  expect_equal(got$n_valid, 9)

  # PCHIP monotonic spline preserves monotonicity, exact knots, and constant-shift tails
  sp <- bridgenorm:::bn_quantile_interp(v, qb, qa, spline = TRUE)
  expect_equal(sp$n_tail, 2)
  expect_equal(sp$n_valid, 9)
  expect_equal(
    sp$y[c(1, 2, 4, 6, 8, 9)],
    want[c(1, 2, 4, 6, 8, 9)],
    tolerance = 1e-12
  )
  expect_true(all(diff(sp$y[!is.na(sp$y)]) >= 0))
  expect_true(is.na(sp$y[10]))
})

test_that("per-marker named transform cofactors validate and format cleanly", {
  tf <- bridgenorm:::.bn_check_transform(list(
    name = "asinh",
    cofactor = c(Lin = 150, M = 6000)
  ))
  expect_equal(tf$cofactor, c(Lin = 150, M = 6000))
  expect_match(bridgenorm:::.bn_transform_label(tf), "150\\.\\.6000")
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = c(150, 6000)
    )),
    "cofactor"
  )
})

test_that("shared-donor intersection gives quantile maps to partial-overlap batches", {
  set.seed(101)
  mk_donor <- function(batch, ref, n, shift) {
    data.frame(
      sample_id = paste(batch, ref, sep = "_"),
      batch = batch,
      reference_id = ref,
      aliquot = "a1",
      Lin = rnorm(n, 0, 1) + shift * 0.2,
      M = rnorm(n, 0, 1) + shift,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(
    mk_donor("b1", "D1", 120, 0),
    mk_donor("b1", "D2", 120, 0),
    mk_donor("b2", "D1", 120, 1.5), # partial overlap: D1 only
    mk_donor("b2", NA_character_, 120, 1.5)
  )
  cols <- bn_columns(aliquot = "aliquot")
  chk <- bn_check(df, anchor = "b1", markers = c("Lin", "M"), columns = cols)
  expect_true("quantile_eligible" %in% names(chk$bridges))
  expect_true(all(chk$bridges$quantile_eligible))

  model <- bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = c(Lin = 150, M = 6000)),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  expect_true(any(startsWith(names(model$quantiles), "b2\r")))
  expect_true(length(model$target_quantiles) > 0)
  res <- bn_apply(model, df, align = "none")
  expect_true(any(
    res$actions$reason_code == "node_quantile" & res$actions$batch == "b2"
  ))
  expect_true(is.data.frame(res$tail_extrapolation))
})

test_that("bn_evaluate reports repeat-donor concordance, OOD distances, and tail extrapolation", {
  set.seed(202)
  mk <- function(batch, sid, ref, don, shift) {
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      donor = don,
      aliquot = "a1",
      Lin = rnorm(100, 0, 1),
      M = rnorm(100, 0, 1) + shift,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(
    mk("b1", "b1_r", "R1", NA_character_, 0),
    mk("b2", "b2_r", "R1", NA_character_, 2),
    mk("b1", "b1_s1", NA_character_, "P1", 0),
    mk("b2", "b2_s1", NA_character_, "P1", 2)
  )
  cols <- bn_columns(aliquot = "aliquot")
  model <- bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  res <- bn_apply(model, df, align = "none")
  ev <- bn_evaluate(df, res, donor = "donor")
  expect_true(is.data.frame(ev$donor_concordance))
  expect_lt(
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "bridgenorm" &
        ev$donor_concordance$marker == "M"
    ],
    ev$donor_concordance$median_abs_diff[
      ev$donor_concordance$arm == "uncorrected" &
        ev$donor_concordance$marker == "M"
    ]
  )
  expect_true(is.data.frame(ev$ood))
  expect_true(all(c("median_dist", "p95_dist") %in% names(ev$ood)))
  expect_true(is.data.frame(ev$tail_extrapolation))
})

test_that("H5: bn_quantile_interp rejects non-finite qb/qa and decreasing qb", {
  v <- c(0, 0.5, 1)
  expect_error(
    bridgenorm:::bn_quantile_interp(v, c(0, NA_real_, 2), c(0, 1, 2)),
    "finite"
  )
  expect_error(
    bridgenorm:::bn_quantile_interp(v, c(0, 1, Inf), c(0, 1, 2)),
    "finite"
  )
  expect_error(
    bridgenorm:::bn_quantile_interp(v, c(0, 1, 2), c(0, NA_real_, 2)),
    "finite"
  )
  expect_error(
    bridgenorm:::bn_quantile_interp(v, c(0, 1, 2), c(-Inf, 1, 2)),
    "finite"
  )
  expect_error(
    bridgenorm:::bn_quantile_interp(v, c(0, 2, 1), c(0, 1, 2)),
    "non-decreasing"
  )
})

test_that("M4: .bn_check_transform rejects Inf and unnamed/NA-named cofactors", {
  expect_error(
    bridgenorm:::.bn_check_transform(list(name = "asinh", cofactor = Inf)),
    "cofactor"
  )
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = stats::setNames(5, "")
    )),
    "cofactor"
  )
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = stats::setNames(5, NA_character_)
    )),
    "cofactor"
  )
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = stats::setNames(c(150, 6000), c("Lin", NA_character_))
    )),
    "cofactor"
  )
  expect_error(
    bridgenorm:::.bn_check_transform(list(
      name = "asinh",
      cofactor = c(Lin = 150, M = Inf)
    )),
    "cofactor"
  )
  # Single named marker cofactor is still accepted.
  tf1 <- bridgenorm:::.bn_check_transform(list(
    name = "asinh",
    cofactor = c(M = 6000)
  ))
  expect_identical(tf1$cofactor, c(M = 6000))
})

test_that("H2: .bn_study_ood maps study cells into pass-2 SOM coordinate space", {
  set.seed(303)
  mk_state <- function(batch, sid, ref, shift_lin, extra_ood = 0) {
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      aliquot = if (is.na(ref)) NA_character_ else "a1",
      Lin = c(rnorm(80, 1, 0.2), rnorm(80, 4, 0.2)) + shift_lin + extra_ood,
      M = rnorm(160, 2, 0.3) + shift_lin * 0.5,
      stringsAsFactors = FALSE
    )
  }
  df <- rbind(
    mk_state("b1", "b1_r", "R1", 0),
    mk_state("b1", "b1_s", NA_character_, 0),
    # b2 has a large +5.0 technical batch shift on Lin in both bridge and study cells (in-distribution).
    mk_state("b2", "b2_r", "R1", 5.0),
    mk_state("b2", "b2_s", NA_character_, 5.0),
    # b3 has study cells genuinely shifted +8.0 away from its own bridge cells (OOD).
    mk_state("b3", "b3_r", "R1", 0),
    mk_state("b3", "b3_s", NA_character_, 0, extra_ood = 8.0)
  )
  cols <- bn_columns(aliquot = "aliquot")
  model <- bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20)
  )
  res <- bn_apply(model, df, align = "none")
  ev <- bn_evaluate(df, res)
  d_b1 <- ev$ood$median_dist[ev$ood$batch == "b1"]
  d_b2 <- ev$ood$median_dist[ev$ood$batch == "b2"]
  d_b3 <- ev$ood$median_dist[ev$ood$batch == "b3"]
  expect_lt(abs(d_b2 - d_b1), 0.3)
  expect_gt(d_b3, d_b1 + 3.0)
})

test_that("H3: superset batches with extra unshared donors do not pollute shrinkage in bn_fit or bn_extend", {
  set.seed(404)
  mk_d <- function(batch, ref, n = 100, shift_m = 0) {
    data.frame(
      sample_id = paste(batch, ref, sep = "_"),
      batch = batch,
      reference_id = ref,
      aliquot = "a1",
      Lin = c(rnorm(n / 2, 1, 0.15), rnorm(n / 2, 4, 0.15)),
      M = rnorm(n, 2, 0.25) + shift_m,
      stringsAsFactors = FALSE
    )
  }
  base <- rbind(
    mk_d("b1", "D1", 120, 0),
    mk_d("b2", "D1", 120, 0.8)
  )
  # Add extreme unshared donor D_extra (+50 on M) to superset batch b2.
  with_extra <- rbind(base, mk_d("b2", "D_extra", 120, 50))
  cols <- bn_columns(aliquot = "aliquot")
  ctl <- bn_control(
    rlen = 20,
    min_cells = 20,
    shrink_k = 1000,
    shrink_target = "value"
  )
  m_clean <- bn_fit(
    base,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = ctl
  )
  m_extra <- suppressWarnings(bn_fit(
    with_extra,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = ctl
  ))
  # Verify m_extra's b2 tables match the exact D1-only shrunk table (D_extra +50 never polluted batch_q).
  r1_ex <- bridgenorm:::.bn_apply(
    m_extra$pass1,
    with_extra,
    bridgenorm:::.bn_input(with_extra, cols, c("Lin", "M"))$samples,
    rep("all", nrow(with_extra)),
    m_extra$transform,
    "abstain",
    with_extra$sample_id
  )
  r2_ex <- bridgenorm:::.bn_apply(
    m_extra$pass2,
    r1_ex$x,
    bridgenorm:::.bn_input(with_extra, cols, c("Lin", "M"))$samples,
    rep("all", nrow(with_extra)),
    m_extra$transform,
    "abstain",
    with_extra$sample_id
  )
  x1_ex <- as.matrix(r1_ex$x[, c("Lin", "M")])
  probs <- m_extra$settings$quantile_probs
  d1_b1 <- with_extra$batch == "b1" & with_extra$reference_id == "D1"
  d1_b2 <- with_extra$batch == "b2" & with_extra$reference_id == "D1"
  bq_b1 <- bridgenorm:::.bn_q_table(x1_ex[d1_b1, , drop = FALSE], probs)
  bq_b2 <- bridgenorm:::.bn_q_table(x1_ex[d1_b2, , drop = FALSE], probs)
  for (nd in c("SOM1", "SOM2")) {
    ia <- d1_b1 & r2_ex$nodes == nd
    ib <- d1_b2 & r2_ex$nodes == nd
    want_q <- bridgenorm:::.bn_shrink_table(
      bridgenorm:::.bn_q_table(x1_ex[ib, , drop = FALSE], probs),
      sum(ib),
      c(Lin = 1000, M = 1000),
      bridgenorm:::.bn_q_table(x1_ex[ia, , drop = FALSE], probs),
      "value",
      bq_b1,
      bq_b2
    )
    expect_equal(
      m_extra$quantiles[[paste("b2", nd, sep = "\r")]],
      want_q,
      tolerance = 1e-12
    )
  }

  # Same check in bn_extend() where late batch b3 has shared D1 plus extreme unshared D_extra (+50 on M).
  b3_clean <- mk_d("b3", "D1", 120, -0.5)
  b3_extra <- rbind(b3_clean, mk_d("b3", "D_extra", 120, 50))
  ext_clean <- bn_extend(m_clean, rbind(base, b3_clean))
  ext_extra <- bn_extend(m_clean, rbind(base, b3_extra))
  expect_equal(
    ext_extra$quantiles[["b3\rSOM1"]],
    ext_clean$quantiles[["b3\rSOM1"]],
    tolerance = 1e-12
  )
  expect_equal(
    ext_extra$quantiles[["b3\rSOM2"]],
    ext_clean$quantiles[["b3\rSOM2"]],
    tolerance = 1e-12
  )
})

test_that("H4: shrink_k = 'eb' uses matched partial-donor targets and handles min_cells = 1", {
  set.seed(505)
  mk_p <- function(batch, ref, n = 80, shift_m = 0) {
    data.frame(
      sample_id = paste(batch, ref, sep = "_"),
      batch = batch,
      reference_id = ref,
      aliquot = "a1",
      Lin = c(rnorm(n / 2, 1, 0.15), rnorm(n / 2, 4, 0.15)),
      M = rnorm(n, 2, 0.25) + shift_m,
      stringsAsFactors = FALSE
    )
  }
  df_base <- rbind(
    mk_p("b1", "D1", 80, 0),
    mk_p("b1", "D2", 80, 0),
    mk_p("b2", "D1", 80, 0.6)
  )
  df_shifted_d2 <- df_base
  df_shifted_d2$M[df_shifted_d2$reference_id == "D2"] <-
    df_shifted_d2$M[df_shifted_d2$reference_id == "D2"] + 15
  cols <- bn_columns(aliquot = "aliquot")
  m_eb1 <- bn_fit(
    df_base,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20, shrink_k = "eb")
  )
  m_eb2 <- bn_fit(
    df_shifted_d2,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20, shrink_k = "eb")
  )
  expect_true(all(is.finite(m_eb1$settings$shrink_k_marker)))
  expect_true(all(m_eb1$settings$shrink_k_marker >= 300))
  # Shifting unshared donor D2 in anchor must not alter D1-matched EB k_marker for M.
  expect_equal(
    m_eb2$settings$shrink_k_marker[["M"]],
    m_eb1$settings$shrink_k_marker[["M"]],
    tolerance = 1e-12
  )

  # min_cells = 1 with a 1-cell node never yields NA k_marker.
  one_cell <- rbind(
    data.frame(
      sample_id = "r1",
      batch = "b1",
      reference_id = "D1",
      aliquot = "a1",
      Lin = c(rep(1, 20), 4),
      M = c(rnorm(20, 2, 0.2), 2.5),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sample_id = "r2",
      batch = "b2",
      reference_id = "D1",
      aliquot = "a1",
      Lin = c(rep(1, 20), 4),
      M = c(rnorm(20, 2.5, 0.2), 3.0),
      stringsAsFactors = FALSE
    )
  )
  m_min1 <- suppressWarnings(bn_fit(
    one_cell,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 1, shrink_k = "eb")
  ))
  expect_true(all(is.finite(m_min1$settings$shrink_k_marker)))
  expect_true(all(m_min1$settings$shrink_k_marker >= 300))
})

test_that("M1 & L3: node-level donor intersection skips disjoint nodes, subsets targets, and filters extended_batches", {
  set.seed(606)
  mk_node_d <- function(batch, ref, lin_vals, shift_m = 0) {
    data.frame(
      sample_id = paste(batch, ref, sep = "_"),
      batch = batch,
      reference_id = ref,
      aliquot = "a1",
      Lin = lin_vals,
      M = rnorm(length(lin_vals), 2, 0.2) + shift_m,
      stringsAsFactors = FALSE
    )
  }
  # Both b1 and b2 have D1 and D2 at batch level, but in high-Lin state:
  # - b1 has D1 (60) and D2 (60, shifted +10 on M)
  # - b2 has ONLY D1 (60) -> proper subset in high-Lin node!
  # - b3 (disjoint in high-Lin): has D1 only in low-Lin, D2 only in high-Lin, while b1_disj has D1 only in high-Lin
  df_sub <- rbind(
    mk_node_d("b1", "D1", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 0),
    mk_node_d("b1", "D2", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 10),
    mk_node_d("b2", "D1", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 0.5),
    mk_node_d("b2", "D2", rnorm(60, 1, 0.1), 10.5)
  )
  cols <- bn_columns(aliquot = "aliquot")
  m_sub <- suppressWarnings(bn_fit(
    df_sub,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20, shrink_k = 0)
  ))
  # Identify which SOM node holds high Lin (~4).
  r_sub <- bn_apply(m_sub, df_sub, align = "none")
  hi_node <- names(which.max(tapply(df_sub$Lin, r_sub$nodes, mean)))
  hi_key <- paste("b2", hi_node, sep = "\r")
  expect_true(hi_key %in% names(m_sub$target_quantiles))
  # Target median for b2 in hi_node must reflect D1 (~2), NOT D1+D2 (~7).
  expect_lt(stats::median(m_sub$target_quantiles[[hi_key]][, "M"]), 3.5)

  # Disjoint donors in a node skip to node-shift fallback, and L3 omits 0-table batches from extended_batches.
  df_disj <- rbind(
    mk_node_d("b1", "D1", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 0),
    mk_node_d("b1", "D2", rnorm(60, 1, 0.1), 0),
    mk_node_d("b2", "D1", rnorm(60, 1, 0.1), 0.5),
    mk_node_d("b2", "D2", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 0.5)
  )
  m_disj <- suppressWarnings(bn_fit(
    df_disj,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 20, shrink_k = 0)
  ))
  r_disj <- bn_apply(m_disj, df_disj, align = "none")
  hi_nd2 <- names(which.max(tapply(df_disj$Lin, r_disj$nodes, mean)))
  expect_false(paste("b2", hi_nd2, sep = "\r") %in% names(m_disj$quantiles))

  # Late batch b3 gets tables; late batch b4 passes aliquot min_cells (20) across both states (10+10),
  # so neither node reaches min_cells = 20 -> 0 tables -> excluded from extended_batches (L3).
  b3_ok <- mk_node_d("b3", "D1", c(rnorm(60, 1, 0.1), rnorm(60, 4, 0.1)), 0.3)
  b4_small_nodes <- mk_node_d(
    "b4",
    "D1",
    c(rnorm(12, 1, 0.1), rnorm(12, 4, 0.1)),
    0.3
  )
  ext_l3 <- suppressWarnings(bn_extend(
    m_sub,
    rbind(df_sub, b3_ok, b4_small_nodes)
  ))
  expect_true("b3" %in% ext_l3$settings$extended_batches)
  expect_false("b4" %in% ext_l3$settings$extended_batches)
})

test_that("M2 & M3: residual guard for min_batches = 1 and sample-level collinearity deduplication", {
  # M2: min_batches = 1 with 1 batch must not crash stats::contr.sum(1).
  sn1 <- tibble::tibble(
    pop = "all",
    sample = c("s1", "s1", "s2", "s2"),
    node = c("SOM1", "SOM2", "SOM1", "SOM2"),
    batch = "b1",
    y1 = c(1.0, 2.0, 1.1, 2.1),
    n = c(20L, 20L, 20L, 20L),
    donor = NA_character_
  )
  res1 <- bridgenorm:::.bn_transfer_residual_one(
    sn1,
    "all",
    "M",
    0L,
    FALSE,
    min_batches = 1L,
    anchor = "b1"
  )
  expect_equal(res1$gamma_used, 0)
  expect_match(res1$reason, "fewer than 2 batches")

  # M3: balanced 4-sample design duplicated unequally across SOM nodes has sample-level R^2 = 0 (no warning).
  meta_dup <- rbind(
    data.frame(
      sample = "s1",
      batch = "b1",
      cv1 = "A",
      node = paste0("N", 1:20),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sample = "s2",
      batch = "b1",
      cv1 = "B",
      node = "N1",
      stringsAsFactors = FALSE
    ),
    data.frame(
      sample = "s3",
      batch = "b2",
      cv1 = "A",
      node = "N1",
      stringsAsFactors = FALSE
    ),
    data.frame(
      sample = "s4",
      batch = "b2",
      cv1 = "B",
      node = paste0("N", 1:20),
      stringsAsFactors = FALSE
    )
  )
  expect_no_warning(
    r2_bal <- bridgenorm:::.bn_warn_batch_collinearity(meta_dup, 1L)
  )
  expect_lt(r2_bal, 1e-8)

  # Partially confounded at sample level warns (7/7 vs 6/7 => R^2 = 0.75 > 0.70).
  meta_conf <- data.frame(
    sample = paste0("s", 1:14),
    batch = rep(c("b1", "b2"), each = 7),
    cv1 = c(rep("A", 7), rep("B", 6), "A"),
    stringsAsFactors = FALSE
  )
  expect_warning(
    bridgenorm:::.bn_warn_batch_collinearity(meta_conf, 1L),
    "partially confounded"
  )
})

test_that("M5: bn_evaluate validates donor unconditionally and filters non-finite batch medians", {
  set.seed(707)
  mk_b <- function(batch, sid, ref, don, m_vals) {
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      donor = don,
      aliquot = if (is.na(ref)) NA_character_ else "a1",
      Lin = rnorm(length(m_vals), 1, 0.2),
      M = m_vals,
      stringsAsFactors = FALSE
    )
  }
  # Bridge-only table: invalid donor must error even when no study cells exist.
  br_only <- rbind(
    mk_b("b1", "r1", "R1", NA_character_, rnorm(60, 2, 0.2)),
    mk_b("b2", "r2", "R1", NA_character_, rnorm(60, 2.5, 0.2))
  )
  cols <- bn_columns(aliquot = "aliquot")
  m_br <- bn_fit(
    br_only,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 10)
  )
  r_br <- bn_apply(m_br, br_only, align = "none")
  expect_error(bn_evaluate(br_only, r_br, donor = "missing_col"), "not in 'x'")
  expect_error(
    bn_evaluate(br_only, r_br, donor = c("a", "b")),
    "one column name"
  )
  expect_error(
    bn_evaluate(br_only, r_br, donor = NA_character_),
    "one column name"
  )

  # Donor varying within a sample must error.
  vary <- br_only
  vary$donor[1:2] <- c("P1", "P2")
  expect_error(bn_evaluate(vary, r_br, donor = "donor"), "varies within sample")

  # Non-finite batch in one of 3 batches for a repeated donor still scores the remaining finite pair.
  df3 <- rbind(
    mk_b("b1", "s1", NA_character_, "P1", rnorm(30, 1.0, 0.1)),
    mk_b("b2", "s2", NA_character_, "P1", rnorm(30, 2.0, 0.1)),
    mk_b("b3", "s3", NA_character_, "P1", rnorm(30, 3.0, 0.1))
  )
  arm_na <- df3
  arm_na$M[arm_na$batch == "b3"] <- NA_real_
  dc <- bridgenorm:::.bn_donor_concordance(
    list(uncorrected = df3, partial_na = arm_na),
    df3,
    cols,
    "M",
    study = rep(TRUE, nrow(df3)),
    donor = "donor"
  )
  row_na <- dc[dc$arm == "partial_na", ]
  expect_equal(row_na$n_pairs, 1L)
  expect_true(is.finite(row_na$median_abs_diff))
  expect_gt(row_na$median_abs_diff, 0.5)
})

test_that("M6 & L2: explore fallback aligns with none, empty result has tail_extrapolation, lambda warns under align = 'none'", {
  source(system.file("examples/bn-toy.R", package = "bridgenorm"), local = TRUE)
  cols <- bn_columns(aliquot = "aliquot")
  model <- bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20)
  )

  # L2: empty result has tail_extrapolation and default align = "none"
  empty_res <- bn_apply(model, cells[0, ])
  expect_true(is.data.frame(empty_res$tail_extrapolation))
  expect_named(
    empty_res$tail_extrapolation,
    c("batch", "marker", "n_tail", "n_valid", "share")
  )
  expect_equal(nrow(empty_res$tail_extrapolation), 0L)
  expect_identical(empty_res$transfer$align, "none")
  expect_false(empty_res$transfer$frozen_lambda)

  # L2: supplying lambda with align = "none" warns and sets frozen_lambda = FALSE.
  lam_df <- data.frame(population = "all", marker = "M", lambda_used = 0.5)
  expect_warning(
    res_ign <- bn_apply(model, cells, lambda = lam_df, align = "none"),
    "ignored when align = \"none\""
  )
  expect_false(res_ign$transfer$frozen_lambda)
  expect_warning(
    res_ign0 <- bn_apply(model, cells[0, ], lambda = lam_df, align = "none"),
    "ignored when align = \"none\""
  )
  expect_false(res_ign0$transfer$frozen_lambda)
  res_use <- bn_apply(model, cells, lambda = lam_df, align = "lambda")
  expect_true(res_use$transfer$frozen_lambda)

  # M6: bn_explore server uses "none" fallback when input$align is NULL.
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("ggplot2")
  srv <- bridgenorm:::.bn_explore_server(
    x = cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    columns = cols,
    control = bn_control(rlen = 20)
  )
  shiny::testServer(srv, {
    session$flushReact()
    expect_identical(fit()$result$transfer$align, "none")
  })
})

test_that("M8: bn_apply_fcs and bn_apply_sce enforce missing-package and input guards", {
  source(system.file("examples/bn-toy.R", package = "bridgenorm"), local = TRUE)
  cols <- bn_columns(aliquot = "aliquot")
  model <- bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = cols,
    control = bn_control(rlen = 20)
  )

  # Missing-package guards via mocked .bn_has_pkg
  withr_fcs <- function() {
    testthat::local_mocked_bindings(
      .bn_has_pkg = function(pkg) FALSE,
      .package = "bridgenorm"
    )
    expect_error(
      bn_apply_fcs(model, "a.fcs", "b1", tempdir()),
      "requires the 'flowCore'"
    )
    expect_error(
      bn_apply_sce(model, list()),
      "requires 'SingleCellExperiment', 'SummarizedExperiment', and 'S4Vectors'"
    )
  }
  withr_fcs()

  # Specifically missing S4Vectors alone must stop in bn_apply_sce()
  withr_s4 <- function() {
    testthat::local_mocked_bindings(
      .bn_has_pkg = function(pkg) pkg != "S4Vectors",
      .package = "bridgenorm"
    )
    expect_error(
      bn_apply_sce(model, list()),
      "S4Vectors"
    )
  }
  withr_s4()

  # Input guards for bn_apply_fcs()
  skip_if_not_installed("flowCore")
  cells_pop <- cells
  cells_pop$pop <- "T"
  m_pop <- bn_fit(
    cells_pop,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot", population = "pop"),
    control = bn_control(rlen = 20)
  )
  f1 <- tempfile(fileext = ".fcs")
  file.create(f1)
  on.exit(unlink(f1), add = TRUE)
  expect_error(
    bn_apply_fcs(m_pop, f1, "b1", tempdir()),
    "population column"
  )
  expect_error(
    bn_apply_fcs(model, character(0), character(0), tempdir()),
    "non-empty character vector"
  )
  # Duplicate basename across two directories must stop
  d1 <- tempfile("dir1_")
  d2 <- tempfile("dir2_")
  dir.create(d1)
  dir.create(d2)
  on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
  dup1 <- file.path(d1, "same.fcs")
  dup2 <- file.path(d2, "same.fcs")
  file.create(dup1, dup2)
  expect_error(
    bn_apply_fcs(model, c(dup1, dup2), c("b1", "b2"), tempdir()),
    "unique basenames"
  )
  expect_error(
    bn_apply_fcs(model, f1, c("b1", "b2"), tempdir()),
    "same length as 'files'"
  )
  expect_error(
    bn_apply_fcs(model, f1, "b1", tempdir(), reference_id = c("R1", "R2")),
    "same length as 'files'"
  )
  expect_error(
    bn_apply_fcs(model, f1, "b1", tempdir(), donor = c("D1", "D2")),
    "same length as 'files'"
  )
  expect_error(
    bn_apply_fcs(
      model,
      f1,
      "b1",
      tempdir(),
      covariates = data.frame(c = c("a", "b"))
    ),
    "one row per file"
  )

  # Input guards for bn_apply_sce()
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("S4Vectors")
  expect_error(bn_apply_sce(model, list()), "SingleCellExperiment")
  sce_bad <- SingleCellExperiment::SingleCellExperiment(
    assays = list(exprs = rbind(Lin = cells$Lin)),
    colData = S4Vectors::DataFrame(cells[, c(
      "sample_id",
      "batch",
      "reference_id",
      "aliquot"
    )])
  )
  expect_error(
    bn_apply_sce(model, sce_bad, assay = "nope"),
    "not found in 'sce'"
  )
  expect_error(
    bn_apply_sce(model, sce_bad, assay = "exprs"),
    "missing marker\\(s\\): M"
  )
})

test_that("H1 & M8: bn_apply_fcs matches in-memory bn_apply (including unseen batch & study alignment) and bn_apply_sce works end-to-end", {
  skip_if_not_installed("flowCore")
  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("SummarizedExperiment")
  skip_if_not_installed("S4Vectors")

  set.seed(808)
  shifts <- c(b1 = 0, b2 = 1.0, b3 = -0.8, b4 = 0.7, b5 = 1.2)
  mk_f <- function(batch, sid, ref, don, cond, n = 120, lam = 0.5) {
    sh <- shifts[[batch]]
    st <- rep(c(0, 1), length.out = n)
    data.frame(
      sample_id = sid,
      batch = batch,
      reference_id = ref,
      donor = don,
      condition = cond,
      Lin = rnorm(n, 1 + 3 * st, 0.25) + 0.15 * sh,
      M = rnorm(
        n,
        2 + st + if (!is.na(cond) && cond == "treat") 0.4 else 0,
        0.3
      ) +
        if (is.na(ref)) lam * sh else sh,
      Extra = rnorm(n, 5, 0.5),
      stringsAsFactors = FALSE
    )
  }

  # 4 fitted batches (b1..b4) + 1 unseen late batch (b5)
  rows <- list()
  for (b in c("b1", "b2", "b3", "b4", "b5")) {
    rows[[length(rows) + 1L]] <- mk_f(b, paste0(b, "_r.fcs"), "R1", NA, NA, 120)
    rows[[length(rows) + 1L]] <- mk_f(
      b,
      paste0(b, "_s1.fcs"),
      NA,
      "P1",
      "ctrl",
      100
    )
    rows[[length(rows) + 1L]] <- mk_f(
      b,
      paste0(b, "_s2.fcs"),
      NA,
      "P2",
      "treat",
      100
    )
  }
  full_df <- do.call(rbind, rows)
  early_df <- full_df[full_df$batch != "b5", ]

  model <- bn_fit(
    early_df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 7,
    columns = bn_columns(),
    control = bn_control(rlen = 20, min_cells = 20)
  )

  # Write FCS files with b5 study files deliberately ordered BEFORE b5's bridge file!
  in_dir <- tempfile("fcs_in_")
  out_auto <- tempfile("fcs_auto_")
  out_none <- tempfile("fcs_none_")
  out_lam <- tempfile("fcs_lam_")
  dir.create(in_dir)
  on.exit(
    unlink(c(in_dir, out_auto, out_none, out_lam), recursive = TRUE),
    add = TRUE
  )

  sample_meta <- unique(full_df[, c(
    "sample_id",
    "batch",
    "reference_id",
    "donor",
    "condition"
  )])
  # Move b5_r.fcs to the very end so b5 study files appear BEFORE b5 bridge file in `files`.
  ord <- c(
    which(sample_meta$sample_id != "b5_r.fcs"),
    which(sample_meta$sample_id == "b5_r.fcs")
  )
  sample_meta <- sample_meta[ord, ]
  fcs_paths <- file.path(in_dir, sample_meta$sample_id)
  for (i in seq_len(nrow(sample_meta))) {
    sub_df <- full_df[full_df$sample_id == sample_meta$sample_id[i], ]
    mat <- as.matrix(sub_df[, c("Lin", "M", "Extra")])
    storage.mode(mat) <- "double"
    ff <- flowCore::flowFrame(mat)
    suppressWarnings(flowCore::write.FCS(ff, fcs_paths[i]))
  }

  # Read back exact float32 input from FCS so in-memory comparison uses identical input precision.
  fcs_in_df <- do.call(
    rbind,
    lapply(seq_len(nrow(sample_meta)), function(i) {
      ff <- flowCore::read.FCS(
        fcs_paths[i],
        transformation = FALSE,
        truncate_max_range = FALSE
      )
      d <- as.data.frame(flowCore::exprs(ff))
      d$sample_id <- sample_meta$sample_id[i]
      d$batch <- sample_meta$batch[i]
      d$reference_id <- sample_meta$reference_id[i]
      d$donor <- sample_meta$donor[i]
      d$condition <- sample_meta$condition[i]
      d
    })
  )

  # Compare align = "auto" (with covariates + donor + unseen batch b5)
  ref_auto <- suppressMessages(bn_apply(
    model,
    fcs_in_df,
    covariates = "condition",
    donor = "donor",
    align = "auto"
  ))
  fcs_auto <- suppressMessages(bn_apply_fcs(
    model,
    files = fcs_paths,
    batch = sample_meta$batch,
    output_dir = out_auto,
    reference_id = sample_meta$reference_id,
    covariates = sample_meta["condition"],
    donor = sample_meta$donor,
    align = "auto"
  ))
  expect_equal(fcs_auto$lambda, ref_auto$lambda, tolerance = 1e-12)
  expect_equal(fcs_auto$residual, ref_auto$residual, tolerance = 1e-12)
  expect_equal(
    fcs_auto$lambda$lambda_used[fcs_auto$lambda$marker == "Lin"],
    1
  )

  # Check every written FCS file (including unseen batch b5 study files!) matches in-memory bn_apply()
  for (i in seq_len(nrow(sample_meta))) {
    ff_out <- flowCore::read.FCS(
      fcs_auto$files[i],
      transformation = FALSE,
      truncate_max_range = FALSE
    )
    mat_out <- flowCore::exprs(ff_out)
    want_rows <- fcs_in_df$sample_id == sample_meta$sample_id[i]
    expect_equal(
      unname(mat_out[, "M"]),
      ref_auto$x$M[want_rows],
      tolerance = 1e-5
    )
    expect_equal(
      unname(mat_out[, "Lin"]),
      ref_auto$x$Lin[want_rows],
      tolerance = 1e-5
    )
    # Untouched marker column Extra is preserved
    expect_equal(
      unname(mat_out[, "Extra"]),
      fcs_in_df$Extra[want_rows],
      tolerance = 1e-5
    )
  }

  # Also test align = "none" (unseen b5 study file must still be corrected!) and align = "lambda"
  ref_none <- suppressMessages(bn_apply(model, fcs_in_df, align = "none"))
  fcs_none <- suppressMessages(bn_apply_fcs(
    model,
    files = fcs_paths,
    batch = sample_meta$batch,
    output_dir = out_none,
    reference_id = sample_meta$reference_id,
    align = "none"
  ))
  b5_s1_i <- which(sample_meta$sample_id == "b5_s1.fcs")
  b5_out <- flowCore::exprs(flowCore::read.FCS(
    fcs_none$files[b5_s1_i],
    transformation = FALSE,
    truncate_max_range = FALSE
  ))
  expect_equal(
    unname(b5_out[, "M"]),
    ref_none$x$M[fcs_in_df$sample_id == "b5_s1.fcs"],
    tolerance = 1e-5
  )

  fcs_lam <- suppressMessages(bn_apply_fcs(
    model,
    files = fcs_paths,
    batch = sample_meta$batch,
    output_dir = out_lam,
    reference_id = sample_meta$reference_id,
    covariates = sample_meta["condition"],
    align = "lambda"
  ))
  expect_true(all(fcs_lam$residual$gamma_used == 0))

  # align = "full" without covariates/donor matches in-memory bn_apply(align = "full")
  out_full <- tempfile("fcs_full_")
  on.exit(unlink(out_full, recursive = TRUE), add = TRUE)
  ref_full <- suppressMessages(bn_apply(model, fcs_in_df, align = "full"))
  fcs_full <- suppressMessages(bn_apply_fcs(
    model,
    files = fcs_paths,
    batch = sample_meta$batch,
    output_dir = out_full,
    reference_id = sample_meta$reference_id,
    align = "full"
  ))
  expect_equal(fcs_full$lambda, ref_full$lambda, tolerance = 1e-12)
  expect_equal(fcs_full$residual, ref_full$residual, tolerance = 1e-12)

  # Functional test for bn_apply_sce()
  sce_mat <- t(as.matrix(early_df[, c("Lin", "M", "Extra")]))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(exprs = sce_mat),
    colData = S4Vectors::DataFrame(early_df[, c(
      "sample_id",
      "batch",
      "reference_id",
      "donor",
      "condition"
    )]),
    reducedDims = list(PCA = matrix(0, nrow = nrow(early_df), ncol = 2))
  )
  sce_out <- suppressMessages(bn_apply_sce(
    model,
    sce,
    assay = "exprs",
    output_assay = "bridgenorm",
    covariates = "condition",
    donor = "donor",
    align = "auto"
  ))
  ref_sce <- suppressMessages(bn_apply(
    model,
    early_df,
    covariates = "condition",
    donor = "donor",
    align = "auto"
  ))
  expect_true("bridgenorm" %in% SummarizedExperiment::assayNames(sce_out))
  out_expr <- SummarizedExperiment::assay(sce_out, "bridgenorm")
  expect_equal(unname(out_expr["M", ]), ref_sce$x$M, tolerance = 1e-12)
  expect_equal(unname(out_expr["Lin", ]), ref_sce$x$Lin, tolerance = 1e-12)
  expect_identical(unname(out_expr["Extra", ]), early_df$Extra)
  expect_true("PCA" %in% SingleCellExperiment::reducedDimNames(sce_out))
  meta_bn <- S4Vectors::metadata(sce_out)$bridgenorm
  expect_equal(meta_bn$lambda, ref_sce$lambda)
  expect_equal(meta_bn$residual, ref_sce$residual)
})

test_that("bn_control(interp = 'spline') threads through bn_fit, bn_apply, and bn_extend", {
  set.seed(2026)
  mk_batch <- function(b, shift, stretch) {
    n <- 160
    lin <- rnorm(n, 0, 1)
    m <- shift + stretch * (0.6 * lin + rnorm(n, 0, 0.5))
    data.frame(
      sample_id = paste0(b, "_r"),
      batch = b,
      reference_id = "D1",
      Lin = lin,
      M = m,
      stringsAsFactors = FALSE
    )
  }
  df_early <- rbind(
    mk_batch("b1", 0, 1),
    mk_batch("b2", 0.5, 1.3)
  )
  df_late <- rbind(df_early, mk_batch("b3", -0.4, 0.8))

  m_lin <- bn_fit(
    df_early,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 11,
    control = bn_control(rlen = 20, min_cells = 20, interp = "linear")
  )
  m_spl <- bn_fit(
    df_early,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 11,
    control = bn_control(rlen = 20, min_cells = 20, interp = "spline")
  )

  expect_identical(m_lin$settings$interp, "linear")
  expect_identical(m_spl$settings$interp, "spline")
  expect_false(identical(m_lin$digest, m_spl$digest))

  res_lin <- bn_apply(m_lin, df_early)
  res_spl <- bn_apply(m_spl, df_early)
  expect_true(all(is.finite(res_spl$x$M)))
  expect_false(isTRUE(all.equal(res_lin$x$M, res_spl$x$M, tolerance = 1e-12)))

  # Digest tamper check catches mutating settings$interp
  m_bad <- m_spl
  m_bad$settings$interp <- "linear"
  expect_error(bn_apply(m_bad, df_early), "Digest mismatch")

  # bn_extend preserves interp = "spline"
  m_ext <- bn_extend(m_spl, df_late)
  expect_identical(m_ext$settings$interp, "spline")
  res_ext <- bn_apply(m_ext, df_late)
  expect_true(all(is.finite(res_ext$x$M)))
})
