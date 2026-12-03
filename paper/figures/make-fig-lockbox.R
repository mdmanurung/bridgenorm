# Purpose: draw the lockbox figure of the methods article: seeds, out of 30, in which each candidate or
#          CytoNorm at its defaults is lower (held-out EMD) or higher (error to truth) than bridgenorm defaults.
# Run:     from the paper/ folder: Rscript figures/make-fig-lockbox.R   (the article sources it)
# Inputs:  ../tools/sim-v3/lockbox/w2_paired_counts.csv   arm, scenario, metric, n_pairs, n_lower, n_tie, n_higher
# Outputs: figures/fig7_lockbox.png

# Knobs ------------------------------------------------------------------------
LOCKBOX_DIR <- "../tools/sim-v3/lockbox"
OUT_FILE <- "figures/fig7_lockbox.png"
FIG_DPI <- 200
BASE_SIZE <- 9
ARMS <- c("bridgenorm_A1", "bridgenorm_A2", "bridgenorm_A3", "CytoNorm_default")
ARM_LABELS <- c(
  bridgenorm_A1 = "A1: meta_clusters 10",
  bridgenorm_A2 = "A2: grid 5x5",
  bridgenorm_A3 = "A3: min_cells 15, table_min_cells 50,\nshift_shrink_k 100",
  CytoNorm_default = "CytoNorm 15x15"
)
SCENARIOS <- c(
  "global_balanced_8",
  "global_confounded_8",
  "calibrated_balanced_8",
  "calibrated_confounded_8",
  "calibrated_balanced_24"
)
SCENARIO_LABELS <- c(
  "global,\nbalanced",
  "global,\nconfounded",
  "calibrated,\nbalanced",
  "calibrated,\nconfounded",
  "calibrated,\nbalanced, 24 pop."
)
METRIC_LABELS <- c(
  heldout_emd = "Held-out EMD:\nseeds lower",
  rmse_truth = "Error to truth:\nseeds higher"
)
ARM_COLOURS <- c(
  bridgenorm_A1 = "#D55E00",
  bridgenorm_A2 = "#E69F00",
  bridgenorm_A3 = "#F0B27A",
  CytoNorm_default = "#1F4E79"
)

# Setup ------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

d <- read_csv(
  file.path(LOCKBOX_DIR, "w2_paired_counts.csv"),
  show_col_types = FALSE
) |>
  filter(arm %in% ARMS, metric %in% names(METRIC_LABELS)) |>
  mutate(
    # one bar per cell: seeds lower for the EMD, seeds higher for the error to truth
    k = if_else(metric == "heldout_emd", n_lower, n_higher),
    # the EMD rule applies to the two calibrated 8-population scenarios only; the error rule to every scenario
    rule_line = case_when(
      metric == "rmse_truth" ~ 0,
      scenario %in% c("calibrated_balanced_8", "calibrated_confounded_8") ~ 30,
      .default = NA_real_
    ),
    arm = factor(arm, levels = rev(ARMS)),
    scenario = factor(scenario, levels = SCENARIOS, labels = SCENARIO_LABELS),
    metric = factor(
      metric,
      levels = names(METRIC_LABELS),
      labels = METRIC_LABELS
    )
  )

# Plot -------------------------------------------------------------------------
p <- d |>
  ggplot(aes(x = k, y = arm, fill = arm)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = k), hjust = -0.25, size = 2.6) +
  geom_vline(
    data = filter(d, !is.na(rule_line)),
    aes(xintercept = rule_line),
    linetype = "dashed",
    colour = "grey30"
  ) +
  facet_grid(metric ~ scenario) +
  scale_fill_manual(values = ARM_COLOURS, guide = "none") +
  scale_y_discrete(labels = ARM_LABELS) +
  scale_x_continuous(limits = c(0, 36), breaks = c(0, 10, 20, 30)) +
  labs(
    x = "Seeds out of 30 (dashed line: the value the accept rule asks for)",
    y = NULL
  ) +
  theme_bw(base_size = BASE_SIZE) +
  theme(strip.text.y = element_text(size = BASE_SIZE - 1))
ggsave(OUT_FILE, p, width = 9, height = 4.2, units = "in", dpi = FIG_DPI)
