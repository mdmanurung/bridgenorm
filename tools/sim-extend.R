# Purpose: Benchmark bn_extend() on a 6-batch simulation with 4 early batches (b1-b4, anchor b1) and 2 late
#          batches (b5-b6). Each batch has 2 bridge donors and 6 study samples balanced across condition A/B
#          (+0.5 effect on M), with per-batch/state shift and stretch and study sensitivity lambda_true in
#          c(1, 0.5). Compares 6 arms on late-batch (b5-b6) study RMSE to truth, condition-effect error, and
#          bitwise invariance of early-batch (b1-b4) corrections after bn_extend().
# Run:     Rscript tools/sim-extend.R [--quick] [--out=<dir>]
#          Env vars: BN_EXTEND_SEEDS (e.g. "601:620" or "601,602"), BN_EXTEND_OUT (default tools/sim-extend-out)
# Inputs:  none (simulated; default seeds 601:620, --quick uses 601:602)
# Outputs (OUT_DIR, default tools/sim-extend-out/):
#   scores.csv         one row per seed, lambda_true, and arm: rmse_M, effect_error, early_bitwise_identical
#   sessionInfo.txt    R and package versions

suppressPackageStartupMessages({
  library(tidyverse)
  library(parallel)
})
if (
  file.exists("DESCRIPTION") && requireNamespace("devtools", quietly = TRUE)
) {
  suppressMessages(devtools::load_all(quiet = TRUE))
} else {
  suppressPackageStartupMessages(library(bridgenorm))
}

# Parameters -------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
QUICK <- "--quick" %in% args

parse_seeds <- function(spec) {
  if (grepl("^[0-9]+:[0-9]+$", spec)) {
    bounds <- as.integer(strsplit(spec, ":", fixed = TRUE)[[1]])
    return(seq(bounds[[1]], bounds[[2]]))
  }
  as.integer(strsplit(spec, ",", fixed = TRUE)[[1]])
}

env_seeds <- Sys.getenv("BN_EXTEND_SEEDS", unset = "")
SEEDS <- if (nzchar(env_seeds)) {
  parse_seeds(env_seeds)
} else if (QUICK) {
  601:602
} else {
  601:620
}

out_arg <- args[startsWith(args, "--out=")]
env_out <- Sys.getenv("BN_EXTEND_OUT", unset = "")
OUT_DIR <- if (length(out_arg) > 0) {
  sub("^--out=", "", out_arg[[1]])
} else if (nzchar(env_out)) {
  env_out
} else {
  "tools/sim-extend-out"
}

FIT_SEED <- 1L # SOM seed for bn_fit()
LAMBDA_TRUE <- c(1, 0.5) # how strongly study cells feel the batch distortion
EARLY_BATCHES <- c("b1", "b2", "b3", "b4")
LATE_BATCHES <- c("b5", "b6")
BATCHES <- c(EARLY_BATCHES, LATE_BATCHES) # b1 is the anchor
N_BRIDGE <- 2L # bridge donors per batch
N_STUDY <- 6L # study samples per batch (3 A, 3 B)
N_STUDY_CELLS <- if (QUICK) 400L else 2000L # cells per study sample (half per state)
N_BRIDGE_CELLS <- if (QUICK) 800L else 4000L # cells per bridge sample (half per state)
TRAIN_CELLS <- if (QUICK) 300L else 2000L # SOM training cells per fit well
COND_EFFECT <- 0.5 # condition B minus A on M
DONOR_SD <- 0.15 # study donor SD on M
SHIFT <- c(
  b1 = 0,
  b2 = 0.7,
  b3 = -0.6,
  b4 = 0.9,
  b5 = -0.8,
  b6 = 0.8
) # state-1 shift; state 2 gets -0.5 * SHIFT
STRETCH <- c(
  b1 = 1,
  b2 = 1.25,
  b3 = 0.8,
  b4 = 1.3,
  b5 = 0.75,
  b6 = 1.35
) # state-1 scale; state 2 gets 1 / STRETCH
N_CORES <- if (QUICK) 1L else 4L

# Simulator --------------------------------------------------------------------
simulate_extend <- function(seed, lambda_true) {
  set.seed(seed)
  samples <- tibble(
    batch = rep(BATCHES, each = N_BRIDGE + N_STUDY),
    slot = rep(seq_len(N_BRIDGE + N_STUDY), times = length(BATCHES))
  ) |>
    mutate(
      is_study = slot > N_BRIDGE,
      sample_id = if_else(
        is_study,
        str_c("s_", batch, "_", slot - N_BRIDGE),
        str_c("r_", batch, "_", slot)
      ),
      reference_id = if_else(is_study, NA_character_, str_c("R", slot)),
      condition = if_else(
        is_study,
        if_else((slot - N_BRIDGE) <= (N_STUDY / 2L), "A", "B"),
        NA_character_
      ),
      bio = if_else(
        is_study,
        rnorm(n(), 0, DONOR_SD) + if_else(condition %in% "B", COND_EFFECT, 0),
        0
      ),
      n_state = if_else(is_study, N_STUDY_CELLS, N_BRIDGE_CELLS) / 2L
    )

  cells <- samples |>
    mutate(row = row_number()) |>
    reframe(
      state = c(rep(1L, n_state), rep(2L, n_state)),
      Lin = c(rnorm(n_state, 1, 0.2), rnorm(n_state, 4, 0.2)),
      state_mean = if_else(state == 1L, 2, 1),
      M_true = rnorm(2L * n_state, state_mean, 0.3) + bio,
      .by = row
    ) |>
    left_join(
      samples |> mutate(row = row_number()),
      by = join_by(row),
      relationship = "many-to-one"
    ) |>
    mutate(
      shift_val = SHIFT[batch] * if_else(state == 1L, 1, -0.5),
      scale_val = if_else(state == 1L, STRETCH[batch], 1 / STRETCH[batch]),
      M_bridge_obs = state_mean + scale_val * (M_true - state_mean) + shift_val,
      sens = if_else(is_study, lambda_true, 1),
      M = M_true + sens * (M_bridge_obs - M_true)
    ) |>
    select(sample_id, batch, reference_id, condition, Lin, M, M_true)

  cells
}

# Scoring ----------------------------------------------------------------------
condition_effect <- function(values, cells) {
  tibble(
    sample_id = cells$sample_id,
    condition = cells$condition,
    v = values
  ) |>
    summarise(med = median(v), .by = c(sample_id, condition)) |>
    summarise(mean_med = mean(med), .by = condition) |>
    pivot_wider(names_from = condition, values_from = mean_med) |>
    mutate(effect = B - A) |>
    pull(effect)
}

score_late <- function(values, late_cells) {
  study <- is.na(late_cells$reference_id)
  tibble(
    rmse_M = sqrt(mean((values[study] - late_cells$M_true[study])^2)),
    effect_error = condition_effect(values[study], late_cells[study, ]) -
      condition_effect(late_cells$M_true[study], late_cells[study, ])
  )
}

run_task <- function(task) {
  cells <- simulate_extend(task$seed, task$lambda_true)
  early_cells <- cells[cells$batch %in% EARLY_BATCHES, ]
  late_cells <- cells[cells$batch %in% LATE_BATCHES, ]
  early_ref <- early_cells[!is.na(early_cells$reference_id), ]
  all_ref <- cells[!is.na(cells$reference_id), ]

  fit_one <- function(ref_data) {
    suppressWarnings(bn_fit(
      ref_data,
      markers = c("Lin", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      cluster_markers = "Lin",
      grid = c(2, 1),
      seed = FIT_SEED,
      control = bn_control(
        min_cells = 50,
        train_cells = TRAIN_CELLS,
        rlen = 20
      )
    ))
  }

  model_early <- fit_one(early_ref)
  early_res <- suppressMessages(
    bn_apply(model_early, early_cells, covariates = "condition")
  )
  ext_model <- suppressMessages(bn_extend(model_early, all_ref))

  # Early-batch bitwise invariance after bn_extend().
  early_before <- suppressMessages(
    bn_apply(model_early, early_cells, align = "none")
  )$x[c("Lin", "M")]
  early_after <- suppressMessages(
    bn_apply(ext_model, early_cells, align = "none")
  )$x[c("Lin", "M")]
  bitwise_ok <- identical(early_before$Lin, early_after$Lin) &&
    identical(early_before$M, early_after$M)

  # 1. uncorrected
  val_uncorrected <- late_cells$M
  # 2. frozen_shift (no bn_extend)
  val_frozen_shift <- suppressMessages(
    bn_apply(model_early, late_cells, align = "none")
  )$x$M
  # 3. extend_bridge (bn_extend + align = "none")
  val_extend_bridge <- suppressMessages(
    bn_apply(ext_model, late_cells, align = "none")
  )$x$M
  # 4. extend_naive_late (< 3 late batches falls back without frozen lambda)
  val_extend_naive <- suppressMessages(
    bn_apply(ext_model, late_cells, covariates = "condition")
  )$x$M
  # 5. extend_frozen_lambda (bn_extend + frozen lambda from early_res)
  val_extend_frozen <- suppressMessages(
    bn_apply(
      ext_model,
      late_cells,
      covariates = "condition",
      lambda = early_res$lambda
    )
  )$x$M
  # 6. full_refit (refit on all 6 batches + covariates = "condition")
  full_model <- fit_one(all_ref)
  full_res <- suppressMessages(
    bn_apply(full_model, cells, covariates = "condition")
  )$x$M
  val_full_refit <- full_res[cells$batch %in% LATE_BATCHES]

  bind_rows(
    uncorrected = score_late(val_uncorrected, late_cells),
    frozen_shift = score_late(val_frozen_shift, late_cells),
    extend_bridge = score_late(val_extend_bridge, late_cells),
    extend_naive_late = score_late(val_extend_naive, late_cells),
    extend_frozen_lambda = score_late(val_extend_frozen, late_cells),
    full_refit = score_late(val_full_refit, late_cells),
    .id = "arm"
  ) |>
    mutate(
      seed = task$seed,
      lambda_true = task$lambda_true,
      early_bitwise_identical = bitwise_ok,
      .before = 1
    )
}

# Run --------------------------------------------------------------------------
tasks <- expand_grid(seed = SEEDS, lambda_true = LAMBDA_TRUE)
task_list <- pmap(tasks, \(seed, lambda_true) {
  list(seed = seed, lambda_true = lambda_true)
})
scores <- mclapply(
  task_list,
  run_task,
  mc.cores = N_CORES,
  mc.preschedule = FALSE
)
failed <- map_lgl(scores, \(x) inherits(x, "try-error") || is.null(x))
if (any(failed)) {
  stop(
    sprintf("%d of %d tasks failed", sum(failed), length(failed)),
    call. = FALSE
  )
}
scores <- list_rbind(scores)

# Write ------------------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
write_csv(scores, file.path(OUT_DIR, "scores.csv"))

summary_tbl <- scores |>
  summarise(
    mean_rmse_M = mean(rmse_M),
    mean_abs_effect_error = mean(abs(effect_error)),
    .by = c(lambda_true, arm)
  ) |>
  arrange(lambda_true, mean_rmse_M)

print(summary_tbl, n = Inf)
cat(
  "Early-batch bitwise identical:",
  all(scores$early_bitwise_identical),
  "\n"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "sessionInfo.txt")
)
