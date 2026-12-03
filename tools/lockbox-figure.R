# Purpose: Draw the lockbox figure of vignettes/compare.Rmd (section 8.11): held-out EMD and error to truth of the
#          bridgenorm options and CytoNorm at its defaults against bridgenorm at its defaults, in the two
#          calibrated 8-population scenarios and the calibrated 24-population one, one line per simulation seed.
# Run:     Rscript tools/lockbox-figure.R          (package root; needs tidyverse)
# Inputs:  vignettes/compare-data/lockbox_scores.csv   [tools/sim-compare.R combine; simulation seeds 501-530]
# Outputs: vignettes/compare-data/lockbox.png   rows heldout_emd and rmse_truth, columns the three scenarios

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(forcats)
  library(ggplot2)
})
theme_set(theme_bw(base_size = 9))

# Arms in the order of the accept rule ------------------------------------------------------------
ARMS <- c(
  bridgenorm = "bridgenorm",
  bridgenorm_A1 = "bridgenorm, meta_clusters 10",
  bridgenorm_A2 = "bridgenorm, grid 5x5",
  bridgenorm_A3 = "bridgenorm, min_cells 15",
  CytoNorm_default = "CytoNorm default"
)
SCENARIOS <- c(
  calibrated_balanced_8 = "calibrated, balanced",
  calibrated_confounded_8 = "calibrated, confounded",
  calibrated_balanced_24 = "calibrated, balanced, 24 populations"
)
METRICS <- c(
  heldout_emd = "Held-out EMD",
  rmse_truth = "RMSE to truth"
)

# One row per seed, arm, scenario and metric ------------------------------------------------------
scores <- read.csv("vignettes/compare-data/lockbox_scores.csv") |>
  mutate(scenario = paste(batch_effect, design, populations, sep = "_")) |>
  filter(method %in% names(ARMS), scenario %in% names(SCENARIOS)) |>
  pivot_longer(
    all_of(names(METRICS)),
    names_to = "metric",
    values_to = "value"
  ) |>
  mutate(
    arm = factor(ARMS[method], levels = rev(ARMS)),
    scenario = fct_relevel(SCENARIOS[scenario], SCENARIOS),
    metric = fct_relevel(METRICS[metric], METRICS)
  )
stopifnot(
  "30 seeds per arm and scenario" = all(
    count(scores, arm, scenario, metric)$n == 30
  )
)
means <- summarise(scores, value = mean(value), .by = c(arm, scenario, metric))

# Plot ------------------------------------------------------------------------------------------
p <- ggplot(scores, aes(value, arm)) +
  geom_path(
    aes(group = sim_seed),
    colour = "grey55",
    linewidth = 0.25,
    alpha = 0.6
  ) +
  geom_point(size = 0.7, alpha = 0.6) +
  geom_point(data = means, shape = 124, size = 5) +
  facet_grid(metric ~ scenario, scales = "free_x") +
  scale_x_log10() +
  labs(x = "Score, log scale (lower is better)", y = NULL)
ggsave(
  "vignettes/compare-data/lockbox.png",
  p,
  width = 9,
  height = 4.2,
  dpi = 150
)
