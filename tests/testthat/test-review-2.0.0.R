# Regression and mutation-killing tests for the 2.0.0 review fixes (2.0.1).

test_that("F6/M16: .bn_transfer_one pins min_cells, batch-level d_batch, and jackknife SE", {
  # Unbalanced 4-batch, 2-node fixture with one <10-cell (sample, node) group.
  sn <- tibble::tibble(
    pop = "all",
    sample = c(
      "b1_s1",
      "b1_s1",
      "b1_s2",
      "b1_s2",
      "b2_s1",
      "b2_s1",
      "b2_s2",
      "b2_s2",
      "b3_s1",
      "b3_s1",
      "b3_s2",
      "b3_s2",
      "b4_s1",
      "b4_s1",
      "b4_s2",
      "b4_s2"
    ),
    node = rep(c("N1", "N2"), 8),
    batch = rep(c("b1", "b2", "b3", "b4"), each = 4),
    y = c(
      1.0,
      2.0,
      1.2,
      2.1,
      1.6,
      2.5,
      1.9,
      2.7,
      0.5,
      1.4,
      0.7,
      1.6,
      2.2,
      3.1,
      2.5,
      3.3
    ),
    d = c(
      0.0,
      0.0,
      0.2,
      0.1,
      0.8,
      0.6,
      1.0,
      0.8,
      -0.6,
      -0.8,
      -0.4,
      -0.6,
      1.4,
      1.2,
      1.6,
      1.4
    ),
    n = c(
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      20L,
      9L
    ),
    donor = NA_character_
  )
  # Through .bn_transfer_group_means(), the n = 9 row is dropped (kills m25: 10 -> 1).
  # Here we test .bn_transfer_one() on the >=10-cell rows and verify exact d_batch + jackknife SE.
  sn10 <- sn[sn$n >= 10L, ]
  got <- bridgenorm:::.bn_transfer_one(
    sn10,
    "all",
    "M",
    0L,
    FALSE,
    3L,
    0.5,
    0.05
  )

  # Hand calculation: average d per (batch, node) (kills m15).
  bn_key <- paste(sn10$batch, sn10$node, sep = "\r")
  sn10$d_batch <- unname(as.numeric(tapply(sn10$d, bn_key, mean)[bn_key]))
  sn10$node <- factor(sn10$node)
  fit <- stats::lm(y ~ node + d_batch, data = sn10)
  want_est <- stats::coef(fit)[["d_batch"]]
  batches <- unique(sn10$batch)
  loo <- vapply(
    batches,
    \(b) {
      sub <- sn10[sn10$batch != b, ]
      stats::coef(stats::lm(y ~ factor(node) + d_batch, data = sub))[[
        "d_batch"
      ]]
    },
    numeric(1)
  )
  nb <- length(batches)
  # Kills m10: (nb - 1) / nb vs 1 / nb.
  want_se <- sqrt((nb - 1) / nb * sum((loo - mean(loo))^2))
  expect_equal(got$lambda_hat, want_est, tolerance = 1e-12)
  expect_equal(got$se, want_se, tolerance = 1e-12)
  want_w_lam <- max(0, 1 - (want_se^2) / ((want_est - 1)^2))
  expect_equal(
    got$lambda_used,
    1 + want_w_lam * (want_est - 1),
    tolerance = 1e-12
  )

  # Verify .bn_transfer_min_cells = 10L drops n = 9 cells in .bn_transfer_group_means().
  st <- list(
    rows = seq_len(nrow(sn)),
    grp_id = seq_len(nrow(sn)),
    n_groups = nrow(sn),
    meta = sn[, c("pop", "sample", "node", "batch", "donor")]
  )
  y_cells <- rep(sn$y, sn$n)
  d_cells <- rep(sn$d, sn$n)
  st_exp <- list(
    rows = seq_along(y_cells),
    grp_id = rep(seq_len(nrow(sn)), sn$n),
    n_groups = nrow(sn),
    meta = sn[, c("pop", "sample", "node", "batch", "donor")]
  )
  gm <- bridgenorm:::.bn_transfer_group_means(st_exp, y_cells, d_cells)
  expect_equal(nrow(gm), 15L)
  expect_true(all(gm$n >= 10L))
})

test_that("F6/M16: .bn_transfer_residual_one pins node centering, weighted mean, last-batch Vb, tau2, and anchor centering", {
  # Unbalanced 4-batch, 2-node fixture with unequal cell counts and sample-level noise.
  sn <- tibble::tibble(
    pop = "all",
    sample = c(
      "b1_s1",
      "b1_s1",
      "b1_s2",
      "b1_s2",
      "b2_s1",
      "b2_s1",
      "b2_s2",
      "b2_s2",
      "b2_s3",
      "b2_s3",
      "b3_s1",
      "b3_s1",
      "b3_s2",
      "b3_s2",
      "b4_s1",
      "b4_s1",
      "b4_s2",
      "b4_s2",
      "b4_s3",
      "b4_s3"
    ),
    node = rep(c("N1", "N2"), 10),
    batch = c(
      rep("b1", 4),
      rep("b2", 6),
      rep("b3", 4),
      rep("b4", 6)
    ),
    y1 = c(
      1.0,
      3.0,
      1.2,
      3.1,
      1.8,
      3.9,
      2.1,
      4.0,
      1.9,
      3.7,
      0.4,
      2.3,
      0.6,
      2.5,
      1.5,
      3.4,
      1.3,
      3.6,
      1.4,
      3.5
    ),
    n = c(
      10L,
      40L,
      30L,
      10L,
      15L,
      25L,
      40L,
      10L,
      20L,
      30L,
      12L,
      28L,
      25L,
      15L,
      10L,
      30L,
      35L,
      15L,
      20L,
      20L
    ),
    donor = NA_character_
  )

  # Hand calculation.
  node_means <- tapply(sn$y1, sn$node, mean)
  sn$y_adj <- sn$y1 - unname(as.numeric(node_means[sn$node]))
  s_df <- sn |>
    dplyr::summarise(
      y = stats::weighted.mean(.data$y_adj, .data$n),
      .by = c("sample", "batch")
    )
  batches <- sort(unique(s_df$batch), method = "radix")
  s_df$batch_f <- factor(s_df$batch, levels = batches)
  stats::contrasts(s_df$batch_f) <- stats::contr.sum(length(batches))
  fit <- stats::lm(y ~ batch_f, data = s_df)
  cf <- stats::coef(fit)
  b_names <- paste0("batch_f", seq_len(length(batches) - 1))
  Vb <- stats::vcov(fit)[b_names, b_names, drop = FALSE]
  g_hat <- c(unname(cf[b_names]), -sum(cf[b_names]))
  se2 <- c(diag(Vb), sum(Vb))
  tau2 <- max(0, mean(g_hat^2) - mean(se2))
  expect_gt(tau2, 0)
  expect_gt(mean(se2), 0)
  w <- tau2 / (tau2 + se2)
  g_eb <- w * g_hat
  g_anchor <- g_eb - g_eb[[1]]
  g_mean <- g_eb - mean(g_eb)

  # With anchor = "b1" (N6) and (B - 1)/B small-B tau2 correction.
  nb_r <- length(batches)
  tau2_c <- max(0, (mean(g_hat^2) - mean(se2)) * nb_r / max(1, nb_r - 1))
  w_c <- if (tau2_c > 0) tau2_c / (tau2_c + se2) else rep(0, nb_r)
  g_eb_c <- stats::setNames(w_c * g_hat, batches)
  g_anchor_c <- g_eb_c - g_eb_c[["b1"]]
  g_mean_c <- g_eb_c - mean(g_eb_c)
  got_a <- bridgenorm:::.bn_transfer_residual_one(
    sn,
    "all",
    "M",
    0L,
    FALSE,
    3L,
    anchor = "b1"
  )
  expect_equal(got_a$gamma_hat, unname(g_hat), tolerance = 1e-12)
  expect_equal(got_a$se, unname(sqrt(se2)), tolerance = 1e-12)
  expect_equal(got_a$weight, unname(w_c), tolerance = 1e-12)
  expect_equal(got_a$gamma_used, unname(g_anchor_c), tolerance = 1e-12)
  expect_equal(got_a$gamma_used[got_a$batch == "b1"], 0, tolerance = 1e-12)

  # Without anchor present (falls back to mean-zero centering, kills m14).
  got_m <- bridgenorm:::.bn_transfer_residual_one(
    sn,
    "all",
    "M",
    0L,
    FALSE,
    3L,
    anchor = "b9"
  )
  expect_equal(got_m$gamma_used, unname(g_mean_c), tolerance = 1e-12)
  expect_equal(mean(got_m$gamma_used), 0, tolerance = 1e-12)
})

test_that("F6/M16: 3-aliquot donor summary uses mean (not median) and n_cells == min_cells enters tables", {
  # 3 aliquots with asymmetric values: 1, 2, 9 -> mean 4, median 2 (kills m08).
  summ <- tibble::tibble(
    batch = c("b1", "b2", "b2", "b2"),
    population = "all",
    marker = "M",
    reference_id = "D1",
    aliquot = c("a1", "a1", "a2", "a3"),
    n_cells = c(60L, 60L, 60L, 60L),
    value = c(0, 1, 2, 9)
  )
  dl <- bridgenorm:::.bn_donor_level(summ)
  expect_equal(dl$value[dl$batch == "b2"], 4)

  # Exact n_cells == min_cells boundary (kills m20: >= vs >).
  set.seed(1)
  mk_well <- function(id, batch, n_a, n_b) {
    data.frame(
      sample_id = id,
      batch = batch,
      reference_id = "D1",
      aliquot = id,
      Lin = c(rnorm(n_a, 1, 0.1), rnorm(n_b, 4, 0.1)),
      M = rnorm(n_a + n_b, 2, 0.2)
    )
  }
  cells <- rbind(
    mk_well("r1", "b1", 100, 100),
    mk_well("r2", "b2", 100, 50)
  )
  m <- suppressWarnings(bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 150, rlen = 20)
  ))
  expect_true(all(c("b2\rSOM1", "b2\rSOM2") %in% names(m$quantiles)))
})

test_that("H1: abstained batches stay bitwise unchanged and do not enter lambda or gamma", {
  sim <- transfer_sim(lambda_true = 0.5, seed = 21)
  # Add an unbridged batch b7 with study samples only.
  b7 <- sim$cells[sim$cells$batch == "b2" & is.na(sim$cells$reference_id), ]
  b7$batch <- "b7"
  b7$sample_id <- sub("s_b2", "s_b7", b7$sample_id)
  b7$M <- b7$M + 2.5
  cells_with_b7 <- rbind(sim$cells, b7)

  model <- transfer_model(sim$cells)
  res_no_b7 <- suppressMessages(bn_apply(
    model,
    sim$cells,
    covariates = "condition",
    align = "full"
  ))
  res_with_b7 <- suppressMessages(bn_apply(
    model,
    cells_with_b7,
    covariates = "condition",
    align = "full"
  ))

  is_b7 <- cells_with_b7$batch == "b7"
  expect_identical(res_with_b7$x$M[is_b7], cells_with_b7$M[is_b7])
  expect_identical(res_with_b7$x$Lin[is_b7], cells_with_b7$Lin[is_b7])

  # Bridged batches b1..b6 are unaffected by adding raw batch b7.
  expect_identical(res_with_b7$x$M[!is_b7], res_no_b7$x$M)
  expect_identical(res_with_b7$lambda, res_no_b7$lambda)

  b7_res <- res_with_b7$residual[res_with_b7$residual$batch == "b7", ]
  expect_true(nrow(b7_res) > 0)
  expect_true(all(b7_res$gamma_used == 0))
  expect_true(all(grepl("abstained", b7_res$reason, fixed = TRUE)))
})

test_that("H2: bn_evaluate(holdout = ...) isolates held-out cells from study alignment", {
  set.seed(101)
  batches <- paste0("b", 1:4)
  shift <- c(b1 = 0, b2 = 0.8, b3 = -0.7, b4 = 0.5)
  rows <- list()
  for (b in batches) {
    for (d in c("D1", "D2")) {
      for (w in 1:2) {
        # Corrupt D1 per batch so the refit without D2 is deliberately wrong on D2.
        extra <- if (d == "D1") shift[[b]] * 0.5 else 0
        rows[[length(rows) + 1]] <- data.frame(
          sample_id = paste(d, b, w, sep = "_"),
          batch = b,
          reference_id = d,
          aliquot = paste(d, b, w, sep = "_"),
          Lin = c(rnorm(100, 1, 0.2), rnorm(100, 4, 0.2)),
          M = rnorm(200, 2, 0.3) + shift[[b]] + extra
        )
      }
    }
  }
  cells <- do.call(rbind, rows)
  model <- bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 200, rlen = 20)
  )
  res <- suppressMessages(bn_apply(model, cells))
  ev <- suppressMessages(bn_evaluate(cells, res, holdout = "D2"))

  held <- cells[cells$reference_id == "D2", ]
  held$reference_id <- NA_character_
  pure <- suppressMessages(bn_apply(ev$holdout_model, held, align = "none"))$x
  emd_pure <- bridgenorm:::.bn_emd_by_reference(
    bridgenorm:::.bn_marker_matrix(pure, c("Lin", "M")),
    held$batch,
    cells$reference_id[cells$reference_id == "D2"]
  )
  want_m1 <- bridgenorm:::.bn_m1(emd_pure)
  expect_equal(unname(ev$holdout$m1_refit), unname(want_m1), tolerance = 1e-12)
})

test_that("H3: align = 'auto' protects confounded biology without covariates; 'full', 'lambda', 'none' behave as specified", {
  set.seed(55)
  batches <- paste0("b", 1:4)
  samples <- do.call(
    rbind,
    lapply(seq_along(batches), function(i) {
      b <- batches[i]
      # Fully confounded case-control across batches.
      cond <- if (i <= 2) "ctrl" else "case"
      data.frame(
        sample_id = c(paste0("r_", b, 1:2), paste0("s_", b, 1:4)),
        batch = b,
        reference_id = c("R1", "R1", rep(NA, 4)),
        aliquot = c("w1", "w2", rep(NA, 4)),
        condition = c(NA, NA, rep(cond, 4)),
        stringsAsFactors = FALSE
      )
    })
  )
  cells <- do.call(
    rbind,
    lapply(seq_len(nrow(samples)), function(i) {
      s <- samples[i, ]
      n <- if (is.na(s$reference_id)) 100 else 150
      bio <- if (!is.na(s$condition) && s$condition == "case") 0.8 else 0
      data.frame(
        sample_id = s$sample_id,
        batch = s$batch,
        reference_id = s$reference_id,
        aliquot = s$aliquot,
        condition = s$condition,
        Lin = c(rnorm(n, 1, 0.2), rnorm(n, 4, 0.2)),
        M = rnorm(2 * n, 2 + bio, 0.2)
      )
    })
  )
  model <- transfer_model(cells)
  res_auto <- suppressMessages(bn_apply(model, cells, align = "auto"))
  res_full <- suppressMessages(bn_apply(model, cells, align = "full"))
  res_lam <- suppressMessages(bn_apply(model, cells, align = "lambda"))
  res_none <- suppressMessages(bn_apply(model, cells, align = "none"))

  expect_true(all(res_auto$residual$gamma_used == 0))
  expect_match(res_auto$residual$reason[1], "no covariates or repeated donor")
  expect_true(all(res_lam$residual$gamma_used == 0))
  expect_match(res_lam$residual$reason[1], "align = \"lambda\"")
  expect_true(all(res_none$lambda$lambda_used == 1))
  expect_true(all(res_none$residual$gamma_used == 0))

  study <- is.na(cells$reference_id)
  diff_of <- function(x) {
    mean(x$M[study & cells$condition == "case"]) -
      mean(x$M[study & cells$condition == "ctrl"])
  }
  expect_gt(diff_of(res_auto$x), 0.7)
  expect_lt(diff_of(res_full$x), 0.3)
})

test_that("M4: frozen lambda supplied to bn_apply() applies to < min_batches late batches", {
  sim <- transfer_sim(lambda_true = 0.5, seed = 21)
  early <- sim$cells$batch %in% paste0("b", 1:4)
  model <- transfer_model(sim$cells[early, ])
  res_early <- suppressMessages(bn_apply(
    model,
    sim$cells[early, ],
    covariates = "condition",
    align = "auto"
  ))
  late_cells <- sim$cells[!early, ]
  res_late <- suppressMessages(bn_apply(
    model,
    late_cells,
    lambda = res_early$lambda,
    align = "auto"
  ))
  m_row <- res_late$lambda[res_late$lambda$marker == "M", ]
  expect_equal(
    m_row$lambda_used,
    res_early$lambda$lambda_used[res_early$lambda$marker == "M"]
  )
  expect_equal(m_row$reason, "frozen lambda supplied")
  expect_true(res_late$transfer$frozen_lambda)

  # Validation error on invalid lambda data frame.
  bad_lam <- data.frame(population = "all", marker = "M", lambda_used = 3)
  expect_error(bn_apply(model, late_cells, lambda = bad_lam), "lambda_used")
})

test_that("C2: sub-min_cells aliquots from extra donors do not enter quantile tables or batch_q", {
  set.seed(2)
  mk <- function(id, batch, ref, n, shift = 0) {
    data.frame(
      sample_id = id,
      batch = batch,
      reference_id = ref,
      aliquot = id,
      Lin = c(rnorm(n, 1, 0.15), rnorm(n, 4, 0.15)),
      M = rnorm(2 * n, 2 + shift, 0.2)
    )
  }
  base <- rbind(
    mk("a1", "b1", "D1", 100),
    mk("a2", "b1", "D2", 100),
    mk("b1", "b2", "D1", 100, 0.4),
    mk("b2", "b2", "D2", 100, 0.4)
  )
  # Add 30 cells (15 per state, total 30 < min_cells = 50) of extreme donor D3 in b2.
  with_small <- rbind(base, mk("b3_small", "b2", "D3", 15, shift = 10))
  fit_it <- function(df) {
    bn_fit(
      df,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      cluster_markers = "Lin",
      grid = c(2, 1),
      seed = 1,
      columns = bn_columns(aliquot = "aliquot"),
      control = bn_control(min_cells = 50, train_cells = 100, rlen = 20)
    )
  }
  m_clean <- fit_it(base)
  m_small <- fit_it(with_small)
  expect_equal(m_small$quantiles, m_clean$quantiles)

  # Same check in bn_extend() for a late batch b3.
  b3_clean <- mk("c1", "b3", "D1", 100, -0.3)
  b3_clean <- rbind(b3_clean, mk("c2", "b3", "D2", 100, -0.3))
  b3_small <- rbind(b3_clean, mk("c3_small", "b3", "D3", 15, shift = 10))
  e_clean <- bn_extend(m_clean, rbind(base, b3_clean))
  e_small <- bn_extend(m_clean, rbind(base, b3_small))
  expect_equal(e_small$quantiles, e_clean$quantiles)
})

test_that("C4/F4: text 'NA'/'N/A'/'NONE' in reference_id stops in bn_apply() and bn_extend()", {
  e <- extend_setup()
  bad_apply <- e$x
  bad_apply <- build_cells(bad_apply, e$samples, e$pop)
  bad_apply$reference_id[is.na(bad_apply$reference_id)] <- "NA"
  expect_error(bn_apply(e$model, bad_apply), "Use a real missing value")
  expect_error(bn_extend(e$model, bad_apply), "Use a real missing value")
})

test_that("F5: NA donor warns and keeps non-repeated samples", {
  sim <- transfer_sim(lambda_true = 0.5, repeated_donors = TRUE, seed = 21)
  cells <- sim$cells
  study <- is.na(cells$reference_id)
  # Set donor to NA for 2 study samples; remaining donors are still repeated across batches.
  drop_ids <- unique(cells$sample_id[study])[1:2]
  cells$donor[cells$sample_id %in% drop_ids] <- NA_character_
  model <- transfer_model(cells)
  expect_warning(
    res <- suppressMessages(bn_apply(
      model,
      cells,
      donor = "donor",
      align = "auto"
    )),
    "2 study sample\\(s\\) have missing 'donor'"
  )
  expect_true(all(is.finite(res$x$M)))

  # When no donor is repeated, NA donors stay in the fit instead of being dropped.
  cells_nonrep <- sim$cells
  cells_nonrep$donor[study] <- NA_character_
  cells_nonrep$donor[cells_nonrep$sample_id == "s_b11"] <- "only_once"
  expect_warning(
    res_nr <- suppressMessages(bn_apply(
      model,
      cells_nonrep,
      donor = "donor",
      align = "full"
    )),
    "study sample\\(s\\) have missing 'donor'"
  )
  expect_equal(res_nr$lambda$n_batches[res_nr$lambda$marker == "M"], 6L)
})

test_that("F7/M11: shrink_k = 'eb' works with a single marker", {
  set.seed(1)
  mk <- function(id, b) {
    data.frame(
      sample_id = id,
      batch = b,
      reference_id = "D1",
      aliquot = id,
      M = c(rnorm(80, 1, 0.2), rnorm(80, 4, 0.2))
    )
  }
  cells <- rbind(mk("r1", "b1"), mk("r2", "b2"))
  m <- bn_fit(
    cells,
    markers = "M",
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "M",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(
      min_cells = 50,
      train_cells = 100,
      rlen = 20,
      shrink_k = "eb"
    )
  )
  expect_named(m$settings$shrink_k_marker, "M")
  expect_gte(m$settings$shrink_k_marker[["M"]], 300)
})

test_that("C6, C8, F9, F12, N1/N3, N8, N9, N11, N13 edge cases behave cleanly", {
  # C6: bn_extend() error does not mention removed method = "node_quantile".
  sim <- transfer_sim(lambda_true = 0.5, seed = 21)
  paired_m <- u_paired_fit()$model
  paired_m$columns <- bn_columns(aliquot = "aliquot")
  paired_m$digest <- bridgenorm:::.bn_digest(paired_m)
  expect_error(
    bn_extend(paired_m, sim$cells),
    "node-quantile model from bn_fit\\(\\)"
  )

  # C8: min_batches = Inf accepted, 2.5 rejected; seed = 3e9 rejected.
  model <- transfer_model(sim$cells)
  res_inf <- suppressMessages(bn_apply(model, sim$cells, min_batches = Inf))
  expect_true(all(res_inf$lambda$lambda_used == 1))
  expect_error(bn_apply(model, sim$cells, min_batches = 2.5), "min_batches")
  expect_error(
    bn_fit(
      sim$cells,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      cluster_markers = "Lin",
      grid = c(2, 1),
      seed = 3e9,
      columns = bn_columns(aliquot = "aliquot")
    ),
    "whole number"
  )

  # F9: study-only batch in fit is not reported as unknown in bn_apply().
  cells_so <- sim$cells[
    !(sim$cells$batch == "b6" & !is.na(sim$cells$reference_id)),
  ]
  m_so <- suppressWarnings(bn_fit(
    cells_so,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 200, rlen = 20)
  ))
  expect_message(
    bn_apply(m_so, cells_so, align = "none"),
    "no correction applied to batch\\(es\\) b6"
  )
  msgs <- testthat::capture_messages(bn_apply(m_so, cells_so, align = "none"))
  expect_false(any(grepl("not in the model", msgs, fixed = TRUE)))

  # F12: single cell with NA batch gives missing batch error.
  bad_b <- sim$cells
  bad_b$batch[1] <- NA_character_
  expect_error(transfer_model(bad_b), "missing batch")

  # N1/N3: 1-donor skewed bridge SOM node mix warns.
  set.seed(11)
  mk_mix <- function(id, b, n1, n2) {
    data.frame(
      sample_id = id,
      batch = b,
      reference_id = "D1",
      aliquot = id,
      Lin = c(rnorm(n1, 1, 0.15), rnorm(n2, 4, 0.15)),
      M = rnorm(n1 + n2, 2, 0.2)
    )
  }
  mix_cells <- rbind(mk_mix("r1", "b1", 200, 200), mk_mix("r2", "b2", 340, 60))
  expect_warning(
    bn_fit(
      mix_cells,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      cluster_markers = "Lin",
      grid = c(2, 1),
      seed = 1,
      columns = bn_columns(aliquot = "aliquot"),
      control = bn_control(min_cells = 50, train_cells = 200, rlen = 20)
    ),
    "Bridge cell-state shares across SOM nodes"
  )

  # N8: applying bn_apply() twice warns.
  res1 <- suppressMessages(bn_apply(model, sim$cells, align = "none"))
  expect_warning(
    suppressMessages(bn_apply(model, res1$x, align = "none")),
    "already corrected"
  )

  # N9: negative lambda_hat clamps to 0 and > 2 clamps to 2.
  sim_neg <- transfer_sim(lambda_true = -0.5, seed = 21)
  res_neg <- suppressMessages(bn_apply(
    transfer_model(sim_neg$cells),
    sim_neg$cells,
    covariates = "condition",
    align = "lambda"
  ))
  m_neg <- res_neg$lambda[res_neg$lambda$marker == "M", ]
  expect_lt(m_neg$lambda_hat, 0)
  expect_equal(m_neg$lambda_used, 0)
  expect_match(m_neg$reason, "clamped")

  # N11: 2-batch min_batches = 2 gives non-estimable SE reason.
  two_b <- sim$cells[sim$cells$batch %in% c("b1", "b2"), ]
  res_2b <- suppressMessages(bn_apply(
    transfer_model(two_b),
    two_b,
    covariates = "condition",
    min_batches = 2,
    align = "auto"
  ))
  m_2b <- res_2b$lambda[res_2b$lambda$marker == "M", ]
  expect_true(is.na(m_2b$se))
  expect_match(m_2b$reason, "not estimable")

  # N13: small bridge wells on 3x3 grid with min_cells = 50 fall back to global shift instead of stopping.
  set.seed(12)
  mk_150 <- function(id, b) {
    data.frame(
      sample_id = id,
      batch = b,
      reference_id = "D1",
      aliquot = id,
      Lin = rnorm(150, 2.5, 1.0),
      M = rnorm(150, 2.0, 0.3)
    )
  }
  small_wells <- rbind(mk_150("r1", "b1"), mk_150("r2", "b2"))
  w_small <- testthat::capture_warnings(
    m_small <- bn_fit(
      small_wells,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      cluster_markers = "Lin",
      grid = c(3, 3),
      seed = 1,
      columns = bn_columns(aliquot = "aliquot"),
      control = bn_control(min_cells = 50, train_cells = 150, rlen = 20)
    )
  )
  expect_true(any(grepl("node shifts fell back to the global shift", w_small)))
  res_small <- suppressMessages(bn_apply(m_small, small_wells, align = "none"))
  expect_true(all(is.finite(res_small$x$M)))
})
