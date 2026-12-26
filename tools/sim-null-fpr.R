# Purpose: S2.2 donor-level null FPR audit and S2.3 lambda LOBO jackknife coverage audit for bridgenorm 2.1.0.
# Run:     Rscript tools/sim-null-fpr.R   (from the repository root)
# Inputs:  bridgenorm package source (loaded via pkgload::load_all() or installed package)
# Outputs: tools/sim-v2.1/null_fpr.csv          per-seed downstream donor-level p-values and RMSE
#          tools/sim-v2.1/null_fpr_summary.csv  Type I error rates and mean RMSE by design and align mode
#          tools/sim-v2.1/lambda_coverage.csv   per-seed lambda_hat, se, lambda_used, and 95% CI coverage
#          tools/sim-v2.1/lambda_summary.csv    bias, RMSE, and LOBO CI coverage by true lambda

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# Knobs ------------------------------------------------------------------------
N_SEEDS_NULL <- 30L # independent simulation replicates for S2.2 null FPR
N_SEEDS_COV <- 30L # independent simulation replicates for S2.3 LOBO coverage
N_CELLS_BRIDGE <- 300L # cells per bridge aliquot (2 aliquots per batch)
N_CELLS_STUDY <- 200L # cells per study sample
OUT_DIR <- "tools/sim-v2.1" # committed CSV output folder

if (requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
} else {
  library(bridgenorm)
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Helpers ----------------------------------------------------------------------

sim_cohort <- function(
  seed,
  n_batches,
  batch_sd,
  lambda_true,
  design = "balanced"
) {
  set.seed(seed)
  batches <- paste0("b", seq_len(n_batches))
  b_shift <- if (batch_sd > 0) {
    c(0, stats::rnorm(n_batches - 1L, 0, batch_sd))
  } else {
    rep(0, n_batches)
  }
  names(b_shift) <- batches
  b_scale <- if (batch_sd > 0) {
    c(1, stats::runif(n_batches - 1L, 0.85, 1.15))
  } else {
    rep(1, n_batches)
  }
  names(b_scale) <- batches

  rows <- list()
  # Bridge cells: 2 aliquots per batch
  for (b in batches) {
    for (al in c("a1", "a2")) {
      pop <- sample(c(0, 1), N_CELLS_BRIDGE, replace = TRUE)
      lin <- stats::rnorm(N_CELLS_BRIDGE, mean = pop * 3, sd = 0.6) +
        b_shift[[b]] * 0.25
      m_true <- stats::rnorm(N_CELLS_BRIDGE, mean = 1 + pop * 2, sd = 0.7)
      m_obs <- m_true * b_scale[[b]] + b_shift[[b]]
      rows[[length(rows) + 1L]] <- tibble(
        sample_id = paste0(b, "_ref_", al),
        batch = b,
        reference_id = "R1",
        aliquot = al,
        donor = NA_character_,
        condition = NA_character_,
        Lin = lin,
        M = m_obs,
        M_true = m_true
      )
    }
  }

  # Study cells: 4 samples per batch (zero true condition effect)
  donor_idx <- 0L
  for (bi in seq_along(batches)) {
    b <- batches[bi]
    conds <- if (design == "confounded") {
      if (bi <= n_batches / 2) {
        c("ctrl", "ctrl", "ctrl", "treat")
      } else {
        c("ctrl", "treat", "treat", "treat")
      }
    } else {
      c("ctrl", "ctrl", "treat", "treat")
    }
    for (si in seq_along(conds)) {
      if (design == "unlabelled_repeats") {
        d_id <- paste0("D", si)
      } else {
        donor_idx <- donor_idx + 1L
        d_id <- paste0("D", donor_idx)
      }
      d_eff <- stats::rnorm(1L, 0, 0.25)
      pop <- sample(c(0, 1), N_CELLS_STUDY, replace = TRUE)
      lin <- stats::rnorm(N_CELLS_STUDY, mean = pop * 3, sd = 0.6) +
        b_shift[[b]] * 0.25
      m_true <- stats::rnorm(
        N_CELLS_STUDY,
        mean = 1 + pop * 2 + d_eff,
        sd = 0.7
      )
      bridge_eff <- (m_true * b_scale[[b]] + b_shift[[b]]) - m_true
      m_obs <- m_true + lambda_true * bridge_eff
      rows[[length(rows) + 1L]] <- tibble(
        sample_id = paste0(b, "_s", si),
        batch = b,
        reference_id = NA_character_,
        aliquot = NA_character_,
        donor = d_id,
        condition = conds[si],
        Lin = lin,
        M = m_obs,
        M_true = m_true
      )
    }
  }
  bind_rows(rows)
}

# S2.2 Null FPR ----------------------------------------------------------------

null_grid <- expand.grid(
  seed = 700L + seq_len(N_SEEDS_NULL),
  batch_sd = c(0, 0.8),
  design = c("balanced", "confounded", "unlabelled_repeats"),
  stringsAsFactors = FALSE
)

cols <- bn_columns(aliquot = "aliquot")
null_rows <- list()

for (i in seq_len(nrow(null_grid))) {
  g <- null_grid[i, ]
  df <- sim_cohort(
    g$seed,
    n_batches = 4L,
    batch_sd = g$batch_sd,
    lambda_true = 1.0,
    design = g$design
  )
  model <- suppressWarnings(bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(4, 4),
    seed = g$seed,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 15)
  ))
  study_idx <- is.na(df$reference_id)
  for (al_mode in c("none", "auto", "full")) {
    res <- suppressWarnings(suppressMessages(bn_apply(
      model,
      df,
      covariates = "condition",
      align = al_mode
    )))
    st_df <- res$x[study_idx, , drop = FALSE]
    st_df$M_true <- df$M_true[study_idx]
    rmse <- sqrt(mean((st_df$M - st_df$M_true)^2))
    # Donor-level summary (one row per donor x condition)
    don_df <- st_df |>
      summarise(M_med = stats::median(.data$M), .by = c("donor", "condition"))
    fit <- stats::lm(M_med ~ condition, data = don_df)
    pval <- summary(fit)$coefficients["conditiontreat", "Pr(>|t|)"]
    null_rows[[length(null_rows) + 1L]] <- tibble(
      seed = g$seed,
      batch_sd = g$batch_sd,
      design = g$design,
      align = al_mode,
      p_value = pval,
      reject_05 = as.integer(is.finite(pval) && pval < 0.05),
      rmse_truth = rmse
    )
  }
}

null_df <- bind_rows(null_rows)
null_summary <- null_df |>
  summarise(
    n_seeds = n(),
    fpr_05 = mean(.data$reject_05, na.rm = TRUE),
    mean_rmse = mean(.data$rmse_truth, na.rm = TRUE),
    .by = c("design", "batch_sd", "align")
  ) |>
  arrange(.data$design, .data$batch_sd, .data$align)

utils::write.csv(null_df, file.path(OUT_DIR, "null_fpr.csv"), row.names = FALSE)
utils::write.csv(
  null_summary,
  file.path(OUT_DIR, "null_fpr_summary.csv"),
  row.names = FALSE
)

# S2.3 Lambda LOBO Coverage ----------------------------------------------------

cov_grid <- expand.grid(
  seed = 800L + seq_len(N_SEEDS_COV),
  lambda_true = c(0.5, 1.0, 1.5),
  stringsAsFactors = FALSE
)

cov_rows <- list()
for (i in seq_len(nrow(cov_grid))) {
  g <- cov_grid[i, ]
  df <- sim_cohort(
    g$seed,
    n_batches = 5L,
    batch_sd = 1.0,
    lambda_true = g$lambda_true,
    design = "balanced"
  )
  model <- suppressWarnings(bn_fit(
    df,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(4, 4),
    seed = g$seed,
    columns = cols,
    control = bn_control(rlen = 20, min_cells = 15)
  ))
  res <- suppressWarnings(suppressMessages(bn_apply(
    model,
    df,
    covariates = "condition",
    align = "auto"
  )))
  row_m <- res$lambda[res$lambda$marker == "M", , drop = FALSE]
  lh <- row_m$lambda_hat[1]
  se <- row_m$se[1]
  lu <- row_m$lambda_used[1]
  t_crit <- stats::qt(0.975, df = 4L)
  cov_rows[[length(cov_rows) + 1L]] <- tibble(
    seed = g$seed,
    lambda_true = g$lambda_true,
    lambda_hat = lh,
    se = se,
    lambda_used = lu,
    covered_t = as.integer(
      is.finite(lh) && is.finite(se) && abs(lh - g$lambda_true) <= t_crit * se
    ),
    covered_norm = as.integer(
      is.finite(lh) && is.finite(se) && abs(lh - g$lambda_true) <= 1.96 * se
    )
  )
}

cov_df <- bind_rows(cov_rows)
cov_summary <- cov_df |>
  summarise(
    n_seeds = n(),
    bias_hat = mean(.data$lambda_hat - .data$lambda_true, na.rm = TRUE),
    rmse_hat = sqrt(mean(
      (.data$lambda_hat - .data$lambda_true)^2,
      na.rm = TRUE
    )),
    rmse_used = sqrt(mean(
      (.data$lambda_used - .data$lambda_true)^2,
      na.rm = TRUE
    )),
    cov_95_t = mean(.data$covered_t, na.rm = TRUE),
    cov_95_norm = mean(.data$covered_norm, na.rm = TRUE),
    .by = "lambda_true"
  )

utils::write.csv(
  cov_df,
  file.path(OUT_DIR, "lambda_coverage.csv"),
  row.names = FALSE
)
utils::write.csv(
  cov_summary,
  file.path(OUT_DIR, "lambda_summary.csv"),
  row.names = FALSE
)

cat("\n=== S2.2 NULL FPR SUMMARY ===\n")
print(as.data.frame(null_summary), row.names = FALSE)
cat("\n=== S2.3 LAMBDA LOBO COVERAGE SUMMARY ===\n")
print(as.data.frame(cov_summary), row.names = FALSE)
