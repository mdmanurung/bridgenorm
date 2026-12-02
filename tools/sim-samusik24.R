# Purpose: Build the population table of the 24-population simulation scenario (benchmark v3). Means and
#          proportions come from the manual gates of Samusik_01 (Samusik 2016, doi:10.1038/nmeth.3863), read
#          through HDCytoData (Weber and Soneson 2019, doi:10.12688/f1000research.20210.2). Cells the authors left
#          "unassigned" are dropped; the 24 gated populations remain.
# Run:     Rscript tools/sim-samusik24.R     (package root; needs HDCytoData with its ExperimentHub cache)
# Inputs:  HDCytoData::Samusik_01_SE() raw counts (cached by ExperimentHub)
# Outputs: tools/sim-v3/samusik24.csv  one row per population: population (P01-P24, by falling proportion),
#                                      proportion, then the mean asinh(x / 5) of 24 markers (M01-M24)
# Markers are generic names so the table carries no panel; the 24 are the "type" markers with the largest SD of
# population means (the most discriminating), kept in channel order.

suppressPackageStartupMessages({
  library(HDCytoData)
  library(SummarizedExperiment)
  library(tidyverse)
})

# Parameters -------------------------------------------------------------------
COFACTOR <- 5 # asinh cofactor for mass cytometry, as in the simulation's transform
N_MARKERS <- 24 # markers kept, as in the simulation
OUT <- "tools/sim-v3/samusik24.csv"

# Read the gates ----------------------------------------------------------------
se <- Samusik_01_SE(metadata = FALSE)
type_markers <- colData(se) |>
  as_tibble() |>
  filter(marker_class == "type") |>
  pull(marker_name)
cells <- asinh(assay(se, "exprs")[, type_markers] / COFACTOR) |>
  as_tibble() |>
  mutate(population = as.character(rowData(se)$population_id)) |>
  filter(population != "unassigned")

# Population means and proportions ---------------------------------------------
pop_means <- cells |>
  summarise(n = n(), across(all_of(type_markers), mean), .by = population)
kept <- pop_means |>
  select(all_of(type_markers)) |>
  summarise(across(everything(), sd)) |>
  pivot_longer(everything(), names_to = "marker", values_to = "sd_means") |>
  slice_max(sd_means, n = N_MARKERS, with_ties = FALSE) |>
  pull(marker)
kept <- type_markers[type_markers %in% kept] # channel order

table_out <- pop_means |>
  arrange(desc(n)) |>
  mutate(
    population = sprintf("P%02d", row_number()),
    proportion = n / sum(n),
    .keep = "unused",
    .before = 1
  ) |>
  select(population, proportion, all_of(kept)) |>
  mutate(across(-population, \(x) signif(x, 8))) |>
  rename_with(\(x) sprintf("M%02d", seq_along(x)), all_of(kept))

stopifnot("24 populations" = nrow(table_out) == 24)
write_csv(table_out, OUT)
