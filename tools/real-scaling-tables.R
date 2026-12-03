# Purpose: Make the public tables and the figure of section 8.12 of the compare article from the saved
#          results of two runs on each of two private real data sets: a scaling and virtual-target run, and an
#          all-wells run. Wells are renamed to "well 1" to "well 3" and the data sets to "real set 1" and
#          "real set 2", so no private name enters the package.
# Run:     Rscript tools/real-scaling-tables.R <scaling_1> <scaling_2> <allwells_1> <allwells_2> <out_dir>
#          (package root; needs dplyr, tidyr, readr, stringr, ggplot2; set 1 and set 2 are the first and
#          second data set in the same order for all four directories)
# Inputs:  <scaling_k>/per_well.csv   arm, ref, fold, n, lower, higher, equal, mean_diff (fold "all" = 9 replicates)
#          <scaling_k>/m1.csv         fold, som_seed, arm, m1 (one row per replicate and arm)
#          <allwells_k>/m1.csv        protocol, fold, som_seed, arm, m1 (rotation_held_out, final_fit_in_sample)
# Outputs (<out_dir>):
#   real_scaling_paired.csv   set, arm, versus, k_lower, n, mean_diff, k_over_n: each arm against bridgenorm defaults
#   real_scaling_m1.csv       set, arm, well, som_seed, m1: the replicates behind the figure
#   real_allwells_paired.csv  set, arm, versus, k_lower, n, mean_diff, k_over_n: in-sample against held-out M1
#   real_scaling.png          M1 of the 11 arms, one line per replicate

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(forcats)
  library(ggplot2)
})
theme_set(theme_bw(base_size = 9))

args <- commandArgs(trailingOnly = TRUE)
scaling_dirs <- args[1:2]
allwells_dirs <- args[3:4]
out_dir <- args[5]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

SETS <- c("real set 1", "real set 2")
# Arm code in the run files, label in the article, in plotting order.
ARMS <- c(
  uncorrected = "uncorrected",
  bridgenorm_defaults = "bridgenorm defaults",
  z1 = "mean centring",
  z2 = "z-score",
  z3 = "median/MAD",
  z1_bridgenorm = "mean centring, then bridgenorm",
  z2_bridgenorm = "z-score, then bridgenorm",
  z3_bridgenorm = "median/MAD, then bridgenorm",
  virtual = "bridgenorm, virtual target",
  z2_virtual = "z-score, then virtual target",
  cytonorm_default = "CytoNorm defaults"
)
# Wells are numbered in the sorted order of their run-file names.
well_label <- \(fold) paste("well", match(fold, sort(unique(fold))))
kn <- \(k, n) paste0(k, "/", n)

# Scaling and virtual target ------------------------------------------------------------------------------------
paired <- list()
m1 <- list()
for (i in 1:2) {
  paired[[i]] <- read_csv(
    file.path(scaling_dirs[i], "per_well.csv"),
    show_col_types = FALSE
  ) |>
    filter(
      fold == "all",
      ref == "bridgenorm_defaults",
      arm != "bridgenorm_defaults"
    ) |>
    transmute(
      set = SETS[i],
      arm = ARMS[arm],
      versus = "bridgenorm defaults",
      k_lower = lower,
      n = n,
      mean_diff = mean_diff,
      k_over_n = kn(lower, n)
    ) |>
    arrange(match(arm, ARMS))
  m1[[i]] <- read_csv(
    file.path(scaling_dirs[i], "m1.csv"),
    show_col_types = FALSE
  ) |>
    filter(arm %in% names(ARMS)) |>
    transmute(
      set = SETS[i],
      arm = ARMS[arm],
      well = well_label(fold),
      som_seed,
      m1
    )
}
paired <- bind_rows(paired)
m1 <- bind_rows(m1)
write_csv(paired, file.path(out_dir, "real_scaling_paired.csv"))
write_csv(m1, file.path(out_dir, "real_scaling_m1.csv"))

# All wells -------------------------------------------------------------------------------------------------------
allwells <- bind_rows(lapply(1:2, \(i) {
  read_csv(file.path(allwells_dirs[i], "m1.csv"), show_col_types = FALSE) |>
    filter(
      arm %in% c("bridgenorm_defaults", "cytonorm_default"),
      protocol != "cycombine_all_cells_in_sample"
    ) |>
    mutate(set = SETS[i], arm = ARMS[arm], well = well_label(fold)) |>
    select(set, arm, well, som_seed, protocol, m1) |>
    pivot_wider(names_from = protocol, values_from = m1) |>
    summarise(
      versus = "each well held out of its fit",
      k_lower = sum(final_fit_in_sample < rotation_held_out),
      n = n(),
      mean_diff = mean(final_fit_in_sample - rotation_held_out),
      k_over_n = kn(k_lower, n),
      .by = c(set, arm)
    )
}))
allwells <- mutate(allwells, arm = paste0(arm, ", fit on all wells"))
write_csv(allwells, file.path(out_dir, "real_allwells_paired.csv"))

# Figure ----------------------------------------------------------------------------------------------------------
plot_m1 <- m1 |>
  mutate(arm = fct(arm, levels = unname(ARMS)))
plot_mean <- plot_m1 |>
  summarise(m1 = mean(m1), .by = c(set, arm))

p <- ggplot(plot_m1, aes(arm, m1)) +
  geom_line(
    aes(group = interaction(well, som_seed), colour = well),
    alpha = 0.5,
    linewidth = 0.3
  ) +
  geom_point(aes(colour = well), size = 1) +
  geom_errorbar(
    data = plot_mean,
    aes(ymin = m1, ymax = m1),
    width = 0.6,
    linewidth = 0.6,
    colour = "black"
  ) +
  facet_wrap(vars(set), ncol = 1, scales = "free_y") +
  expand_limits(y = 0) +
  scale_x_discrete(labels = \(x) str_wrap(x, 12)) +
  scale_colour_manual(
    values = c("well 1" = "#D55E00", "well 2" = "#009E73", "well 3" = "#0072B2")
  ) +
  labs(
    x = NULL,
    y = "M1 (worst-pair EMD, median over markers)",
    colour = "Held-out well"
  ) +
  theme(axis.text.x = element_text(size = 6), legend.position = "bottom")
ggsave(
  file.path(out_dir, "real_scaling.png"),
  p,
  width = 7,
  height = 6.4,
  dpi = 150
)
