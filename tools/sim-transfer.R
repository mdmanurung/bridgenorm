# Purpose: Compare the experimental bn_transfer() with bridgenorm (bn_apply()) and uncorrected data on the cell-level
#          simulator of tests/testthat/helper-transfer.R, scaled up. Two cell states (marker Lin separates them),
#          marker M carries a batch shift that bridge cells feel fully and study cells feel as lambda_true times the
#          shift. Study M also has a condition effect of 0.6 and a donor effect. Truth is M without the shift.
#          Designs: "balanced" (4 of 8 study samples per batch in condition B) and "confounded" (1 to 7 of 8 in B,
#          rising with the batch shift, so condition is partly confounded with batch). Condition is given to
#          bn_transfer() as the covariate in both designs. Scores per seed, lambda_true and design:
#            rmse_M        RMSE of study-cell M against the simulated truth
#            effect_error  (mean B - mean A of study sample medians of M) minus the same contrast on the true M
#            lambda_hat    bn_transfer() estimate for marker M, averaged over the two populations (cell
#                          states); lambda_used is the value applied after the identification fallbacks
# Run:     Rscript tools/sim-transfer.R        (package root; needs the installed or loaded bridgenorm on branch
#                                               v2-transfer, tidyverse, ggplot2; 4 cores)
# Inputs:  none (simulated; seeds 601-620)
# Outputs (tools/sim-transfer-v2/):
#   scores.csv         one row per seed, design, lambda_true and method: rmse_M, effect_error, lambda_hat,
#                      lambda_used (bn_transfer rows only)
#   settings.csv       the knobs of this script, one row each
#   sessionInfo.txt    R and package versions
#   transfer.png       study RMSE, absolute effect error and lambda_hat, one point per seed over the mean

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
SEEDS <- 601:620 # simulation seeds of this study; also set the donor draws
FIT_SEED <- 1L # SOM seed of bn_fit(), the same as in the tests
LAMBDA_TRUE <- c(0, 0.5, 1, 1.5) # how strongly study cells feel the shift; 1 is bridgenorm's assumption
N_BATCH <- 12 # batches
N_STUDY <- 8 # study samples per batch
N_STUDY_CELLS <- 2000 # cells per study sample (half per state)
N_BRIDGE_CELLS <- 5000 # cells per bridge well (half per state); two wells per batch
COND_EFFECT <- 0.6 # condition B minus A on M, as in the test simulator
DONOR_SD <- 0.15 # donor SD on M; 0.4 left the lambda standard error near 0.07 in the tests
SHIFT <- c(0, 0.8, -0.6, 1.2, -1, 0.5, -0.3, 0.9, -0.8, 0.4, 1, -0.5) # per-batch shift of M; batch 1 is the anchor
TRAIN_CELLS <- 2000 # cells per fit well in the SOM; 300 in the tests, raised with the cell count
N_CORES <- 4 # one task is one seed x design x lambda_true
OUT_DIR <- "tools/sim-transfer-v2"

stopifnot("one shift per batch" = length(SHIFT) == N_BATCH)

# Simulator --------------------------------------------------------------------

# Number of study samples in condition B per batch: 4 everywhere, or 1 to 7 ordered by the batch shift.
n_b_by_design <- list(
  balanced = rep(N_STUDY / 2, N_BATCH),
  confounded = round(seq(1, N_STUDY - 1, length.out = N_BATCH))[rank(
    SHIFT,
    ties.method = "first"
  )]
)

simulate <- function(seed, design, lambda_true) {
  set.seed(seed)
  batches <- paste0("b", seq_len(N_BATCH))
  samples <- tibble(
    batch = rep(batches, each = N_STUDY + 2),
    slot = rep(seq_len(N_STUDY + 2), times = N_BATCH)
  ) |>
    mutate(
      is_study = slot > 2,
      sample_id = if_else(
        is_study,
        str_c("s_", batch, "_", slot - 2),
        str_c("r_", batch, "_", slot)
      ),
      reference_id = if_else(is_study, NA_character_, "R1"),
      aliquot = if_else(is_study, NA_character_, str_c("w", slot)),
      shift = SHIFT[match(batch, batches)],
      n_b = n_b_by_design[[design]][match(batch, batches)],
      condition = if_else(
        is_study,
        if_else(slot - 2 <= n_b, "B", "A"),
        NA_character_
      ),
      tech = shift * if_else(is_study, lambda_true, 1),
      bio = if_else(
        is_study,
        rnorm(n(), 0, DONOR_SD) + if_else(condition %in% "B", COND_EFFECT, 0),
        0
      ),
      n_state = if_else(is_study, N_STUDY_CELLS, N_BRIDGE_CELLS) / 2
    )
  cells <- samples |>
    mutate(row = row_number()) |>
    reframe(
      Lin = c(rnorm(n_state, 1, 0.2), rnorm(n_state, 4, 0.2)),
      M_true = c(rnorm(n_state, 2, 0.3), rnorm(n_state, 1, 0.3)) + bio,
      .by = row
    ) |>
    left_join(
      samples |> mutate(row = row_number()),
      by = join_by(row),
      relationship = "many-to-one"
    ) |>
    mutate(M = M_true + tech)
  cells
}

# Scoring ----------------------------------------------------------------------

# Study-cell RMSE of M to the truth and the condition effect error, for one corrected value vector.
score_one <- function(values, cells) {
  study <- is.na(cells$reference_id)
  tibble(
    rmse_M = sqrt(mean((values[study] - cells$M_true[study])^2)),
    effect_error = condition_effect(values[study], cells[study, ]) -
      condition_effect(cells$M_true[study], cells[study, ])
  )
}

# Difference of condition means of study sample medians (B minus A).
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

run_task <- function(task) {
  cells <- simulate(task$seed, task$design, task$lambda_true)
  model <- suppressWarnings(bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = FIT_SEED,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = TRAIN_CELLS, rlen = 20)
  ))
  res <- suppressMessages(bn_apply(model, cells, min_batches = 99))
  tr <- suppressMessages(bn_apply(model, cells, covariates = "condition"))
  lam <- tr$lambda[tr$lambda$marker == "M", ]
  bind_rows(
    uncorrected = score_one(cells$M, cells),
    bridgenorm = score_one(res$x$M, cells),
    bn_transfer = score_one(tr$x$M, cells) |>
      mutate(
        lambda_hat = mean(lam$lambda_hat),
        lambda_used = mean(lam$lambda_used)
      ),
    .id = "method"
  ) |>
    mutate(
      seed = task$seed,
      design = task$design,
      lambda_true = task$lambda_true,
      .before = 1
    )
}

# Run --------------------------------------------------------------------------

tasks <- expand_grid(
  seed = SEEDS,
  design = names(n_b_by_design),
  lambda_true = LAMBDA_TRUE
)
task_list <- pmap(tasks, \(seed, design, lambda_true) {
  list(seed = seed, design = design, lambda_true = lambda_true)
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

dir.create(OUT_DIR, showWarnings = FALSE)
write_csv(scores, file.path(OUT_DIR, "scores.csv"))
settings <- tibble(
  knob = c(
    "SEEDS",
    "FIT_SEED",
    "LAMBDA_TRUE",
    "N_BATCH",
    "N_STUDY",
    "N_STUDY_CELLS",
    "N_BRIDGE_CELLS",
    "COND_EFFECT",
    "DONOR_SD",
    "SHIFT",
    "TRAIN_CELLS",
    "n_B per batch, confounded"
  ),
  value = c(
    "601:620",
    FIT_SEED,
    str_c(LAMBDA_TRUE, collapse = " "),
    N_BATCH,
    N_STUDY,
    N_STUDY_CELLS,
    N_BRIDGE_CELLS,
    COND_EFFECT,
    DONOR_SD,
    str_c(SHIFT, collapse = " "),
    TRAIN_CELLS,
    str_c(n_b_by_design$confounded, collapse = " ")
  )
)
write_csv(settings, file.path(OUT_DIR, "settings.csv"))

# Figure -----------------------------------------------------------------------

theme_set(theme_bw(base_size = 7))
method_levels <- c("uncorrected", "bridgenorm", "bn_transfer")
panel_levels <- c(
  "Study RMSE (M)",
  "Effect error (abs)",
  "lambda_hat"
)
plot_data <- scores |>
  mutate(abs_effect_error = abs(effect_error)) |>
  select(
    seed,
    design,
    lambda_true,
    method,
    `Study RMSE (M)` = rmse_M,
    `Effect error (abs)` = abs_effect_error,
    lambda_hat
  ) |>
  pivot_longer(
    all_of(panel_levels),
    names_to = "metric",
    values_to = "value"
  ) |>
  drop_na(value) |>
  mutate(
    method = fct(method, levels = method_levels),
    metric = fct(metric, levels = panel_levels),
    lambda_label = fct(
      as.character(lambda_true),
      levels = as.character(LAMBDA_TRUE)
    )
  )
p <- ggplot(plot_data, aes(x = method, y = value, colour = method)) +
  geom_point(
    position = position_jitter(width = 0.15, height = 0, seed = 1),
    size = 0.4,
    alpha = 0.5
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.6,
    linewidth = 0.25,
    colour = "black"
  ) +
  facet_grid(metric ~ design + lambda_label, scales = "free_y") +
  scale_colour_brewer(palette = "Dark2") +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(
    x = "Strips: design, then lambda_true. Points are seeds, bar is the mean.",
    y = NULL,
    colour = "Method"
  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom"
  )
ggsave(
  file.path(OUT_DIR, "transfer.png"),
  p,
  width = 183,
  height = 105,
  units = "mm",
  dpi = 300
)

# Summary printed for the report ------------------------------------------------

summary_counts <- scores |>
  select(seed, design, lambda_true, method, rmse_M, effect_error, lambda_hat) |>
  mutate(abs_effect = abs(effect_error)) |>
  pivot_wider(
    id_cols = c(seed, design, lambda_true),
    names_from = method,
    values_from = c(rmse_M, abs_effect, lambda_hat)
  ) |>
  summarise(
    n_seeds = n(),
    transfer_lower_rmse = sum(rmse_M_bn_transfer < rmse_M_bridgenorm),
    transfer_lower_effect = sum(abs_effect_bn_transfer < abs_effect_bridgenorm),
    mean_lambda_hat = mean(lambda_hat_bn_transfer),
    mean_rmse_transfer = mean(rmse_M_bn_transfer),
    mean_rmse_bridgenorm = mean(rmse_M_bridgenorm),
    mean_rmse_uncorrected = mean(rmse_M_uncorrected),
    .by = c(design, lambda_true)
  )
print(summary_counts, n = Inf, width = Inf)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
