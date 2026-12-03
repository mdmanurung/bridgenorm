# Purpose: Draw the external real data figure of vignettes/compare.Rmd (section 8.10): mean held-out EMD per arm and
#          held-out control, for the primary run (cofactor 2400) and the cofactor 6000 sensitivity run.
# Run:     Rscript tools/ext-figure.R          (package root; needs tidyverse)
# Inputs:  vignettes/compare-data/external_scores.csv, external_cof6000_scores.csv   [tools/ext-spectral-eval.R]
#          vignettes/compare-data/external_settings.csv, external_cof6000_settings.csv
# Outputs: vignettes/compare-data/external.png   one panel per cofactor; a point per held-out control, a bar at the mean

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(forcats)
  library(ggplot2)
})
theme_set(theme_bw(base_size = 9))

# Arms in the order of the evaluation script ------------------------------------------------------
ARMS <- c(
  uncorrected = "uncorrected",
  bridgenorm = "bridgenorm",
  bridgenorm_meta10 = "bridgenorm, meta_clusters 10",
  bridgenorm_grid5 = "bridgenorm, grid 5x5",
  bridgenorm_c043 = "bridgenorm, min_cells 15",
  CytoNorm_default = "CytoNorm default",
  CytoNorm_8x8 = "CytoNorm 8x8",
  cyCombine = "cyCombine (in-sample)"
)
RUNS <- c(external = "primary run", external_cof6000 = "sensitivity run")

# Mean EMD per arm and held-out control (over folds and batches) ---------------------------------
read_run <- \(prefix) {
  cofactor <- read.csv(file.path(
    "vignettes/compare-data",
    paste0(prefix, "_settings.csv")
  )) |>
    filter(setting == "cofactor") |>
    pull(value)
  read.csv(file.path(
    "vignettes/compare-data",
    paste0(prefix, "_scores.csv")
  )) |>
    summarise(emd = mean(emd), .by = c(arm, heldout_control, in_sample)) |>
    mutate(panel = paste0(RUNS[[prefix]], ", cofactor ", cofactor))
}
runs <- names(RUNS) |>
  map(read_run) |>
  list_rbind()
stopifnot("every arm is in the plot" = setequal(runs$arm, names(ARMS)))
runs <- runs |>
  mutate(
    arm = factor(ARMS[arm], levels = rev(ARMS)),
    panel = fct_inorder(panel)
  )
means <- runs |>
  summarise(emd = mean(emd), .by = c(arm, panel))

# Plot ------------------------------------------------------------------------------------------
p <- ggplot(runs, aes(emd, arm)) +
  geom_errorbar(
    data = means,
    aes(xmin = emd, xmax = emd),
    width = 0.6,
    linewidth = 0.7,
    orientation = "y"
  ) +
  geom_point(aes(shape = in_sample), size = 1.8, alpha = 0.8) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  facet_wrap(vars(panel)) +
  scale_x_continuous(limits = c(0, NA)) +
  labs(x = "Held-out EMD (mean over markers, batches and folds)", y = NULL)
ggsave(
  "vignettes/compare-data/external.png",
  p,
  width = 7.5,
  height = 3.6,
  dpi = 150
)
