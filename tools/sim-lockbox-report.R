# Purpose: Apply the pre-registered W2 accept rule to the benchmark v3 scores and print, per arm,
#          scenario and metric, how many simulation seeds the arm is lower than, tied with and higher than
#          bridgenorm defaults (strict comparison, ties counted separately).
#          Accept rule: an option ships only if (a) its held-out EMD is lower than bridgenorm defaults in EVERY
#          seed of BOTH calibrated 8-population scenarios (calibrated_balanced_8, calibrated_confounded_8), and
#          (b) its error to truth (rmse_truth) is higher than defaults in NO seed of ANY of the 5 scenarios.
#          A default change would also need the external set (W3); this script does not judge that.
#          Reading of (b): "not higher in every seed of any scenario" is taken as "no seed, in any scenario, is
#          higher". Effect error is reported, not gated, as in the pre-registration.
# Run:     Rscript tools/sim-lockbox-report.R <scores_dir> [out_dir] [candidates] [first_seed-last_seed]
#          The 4th argument replaces the expected seeds 501-530 (only to test on dev data, e.g. 401-410).
#          scores_dir  folder with scores.csv, e.g. tools/sim-v3/lockbox (default candidates: bridgenorm_A1,
#                      bridgenorm_A2, bridgenorm_A3); out_dir defaults to scores_dir; candidates is a comma list
#                      of arms, to test the script on data that has no A arms (tools/sim-v3/dev)
# Inputs:  <scores_dir>/scores.csv  (tools/sim-compare.R combine)
# Outputs: <out_dir>/w2_paired_counts.csv  arm, scenario, metric, n_pairs, n_lower, n_tie, n_higher
#          <out_dir>/w2_accept.csv         arm, rule parts and the verdict
#          <out_dir>/w2_na_scores.csv      method, n_na: arms with NA scores (the base arm included); empty if none

suppressPackageStartupMessages({
  library(tidyverse)
})

# Parameters -------------------------------------------------------------------
BASE_ARM <- "bridgenorm" # bridgenorm defaults, the comparison for every arm
CALIBRATED_SCENARIOS <- c("calibrated_balanced_8", "calibrated_confounded_8") # "both calibrated scenarios"
METRICS <- c("heldout_emd", "emd_excess", "rmse_truth", "effect_error")
TIE_TOL <- 1e-13 # relative; the tolerance of the legacy rerun check, so float noise is a tie
EXPECTED_SEEDS <- 501:530 # lockbox simulation seeds; a candidate must have all of them in every scenario
N_SCENARIOS <- 5 # 4 old scenarios + the 24-population one
DEFAULT_CANDIDATES <- c("bridgenorm_A1", "bridgenorm_A2", "bridgenorm_A3")

args <- commandArgs(trailingOnly = TRUE)
scores_dir <- args[[1]]
out_dir <- if (length(args) >= 2) args[[2]] else scores_dir
candidates <- if (length(args) >= 3) {
  str_split_1(args[[3]], ",")
} else {
  DEFAULT_CANDIDATES
}

if (length(args) >= 4) {
  EXPECTED_SEEDS <- seq(
    as.integer(str_split_1(args[[4]], "-")[[1]]),
    as.integer(str_split_1(args[[4]], "-")[[2]])
  )
}

# Scores -----------------------------------------------------------------------
# One row per scenario x simulation seed x arm; effect_error is the absolute error of the estimated effect.
scores <- read_csv(
  file.path(scores_dir, "scores.csv"),
  show_col_types = FALSE
) |>
  mutate(
    scenario = str_c(batch_effect, design, populations, sep = "_"),
    effect_error = abs(effect - effect_true)
  )
stopifnot(
  "every candidate is in scores.csv" = all(candidates %in% scores$method)
)

# Paired counts ----------------------------------------------------------------
# Each arm against bridgenorm defaults in the same scenario and simulation seed (one SOM seed in v3 sets).
base <- scores |>
  filter(method == BASE_ARM) |>
  select(scenario, sim_seed, som_seed, all_of(METRICS)) |>
  pivot_longer(all_of(METRICS), names_to = "metric", values_to = "base_value")

paired <- scores |>
  filter(method != BASE_ARM) |>
  select(scenario, sim_seed, som_seed, method, all_of(METRICS)) |>
  pivot_longer(all_of(METRICS), names_to = "metric", values_to = "value") |>
  inner_join(
    base,
    by = join_by(scenario, sim_seed, som_seed, metric),
    relationship = "many-to-one",
    unmatched = "error"
  ) |>
  mutate(
    # an NA score (a CytoNorm arm that was not clean) is neither lower nor a tie: it counts as higher
    is_tie = coalesce(
      abs(value - base_value) <= TIE_TOL * pmax(abs(value), abs(base_value)),
      FALSE
    ),
    is_lower = coalesce(value < base_value & !is_tie, FALSE)
  )
# NA scores per arm, and NA in the base arm: a base NA makes the arm count as higher, which favours bridgenorm
na_scores <- bind_rows(
  paired |> summarise(n_na = sum(is.na(value)), .by = method),
  tibble(method = BASE_ARM, n_na = sum(is.na(base$base_value)))
) |>
  filter(n_na > 0)
n_na_scores <- sum(na_scores$n_na[na_scores$method != BASE_ARM])
n_na_base <- sum(na_scores$n_na[na_scores$method == BASE_ARM])
if (n_na_base > 0) {
  warning(
    n_na_base,
    " NA score(s) in the base arm ",
    BASE_ARM,
    ": its comparisons count as higher, which favours the base arm",
    call. = FALSE,
    immediate. = TRUE
  )
}

counts <- paired |>
  summarise(
    n_pairs = n(),
    seeds_ok = setequal(sim_seed, EXPECTED_SEEDS) & n_distinct(sim_seed) == n(),
    n_lower = sum(is_lower),
    n_tie = sum(is_tie),
    n_higher = sum(!is_lower & !is_tie),
    .by = c(method, scenario, metric)
  ) |>
  rename(arm = method) |>
  arrange(arm, metric, scenario)
stopifnot("no missing values in the counts" = !anyNA(counts))

# Accept rule ------------------------------------------------------------------
# A candidate missing any seed in any scenario is INCOMPLETE and gets no verdict (the rule fails closed).
# A pair needs the arm and bridgenorm defaults; a seed missing from either lowers n_pairs.
accept <- counts |>
  filter(arm %in% candidates) |>
  mutate(pairs_complete = n_pairs == length(EXPECTED_SEEDS) & seeds_ok) |>
  summarise(
    emd_calibrated_scenarios = sum(
      metric == "heldout_emd" & scenario %in% CALIBRATED_SCENARIOS
    ),
    emd_lower_every_seed = all(
      n_lower[
        metric == "heldout_emd" & scenario %in% CALIBRATED_SCENARIOS
      ] ==
        n_pairs[metric == "heldout_emd" & scenario %in% CALIBRATED_SCENARIOS]
    ),
    rmse_scenarios = sum(metric == "rmse_truth"),
    all_pairs_complete = all(pairs_complete),
    rmse_higher_seeds = sum(n_higher[metric == "rmse_truth"]),
    .by = arm
  ) |>
  mutate(
    rule_a_emd = emd_calibrated_scenarios == length(CALIBRATED_SCENARIOS) &
      emd_lower_every_seed,
    rule_b_rmse = rmse_higher_seeds == 0,
    complete = all_pairs_complete &
      rmse_scenarios == N_SCENARIOS,
    verdict = case_when(
      !complete ~ "INCOMPLETE",
      rule_a_emd & rule_b_rmse ~ "ships as option",
      .default = "does not ship"
    )
  ) |>
  select(arm, complete, rule_a_emd, rule_b_rmse, rmse_higher_seeds, verdict)

write_csv(counts, file.path(out_dir, "w2_paired_counts.csv"))
write_csv(accept, file.path(out_dir, "w2_accept.csv"))
write_csv(na_scores, file.path(out_dir, "w2_na_scores.csv"))

# Print ------------------------------------------------------------------------
cat(
  "Paired counts against",
  BASE_ARM,
  "over simulation seeds (strict lower; ties within",
  TIE_TOL,
  "relative)\n"
)
counts |>
  mutate(
    cell = str_c(n_lower, "/", n_tie, "/", n_higher),
    .keep = "unused"
  ) |>
  select(-n_pairs, -seeds_ok) |>
  pivot_wider(names_from = scenario, values_from = cell) |>
  print(n = Inf, width = Inf)
cat(
  "\ncells are lower/tie/higher; n_pairs per scenario:",
  str_c(unique(counts$n_pairs), collapse = ", "),
  "\n"
)
cat(
  "emd_excess differs from heldout_emd by the oracle term only, so both give the same counts up to ties.\n\n"
)
cat("NA scores counted as not lower:", n_na_scores, "\n")
cat("NA scores in the base arm", BASE_ARM, ":", n_na_base, "\n")
cat("Accept rule (PB5), candidates:", str_c(candidates, collapse = ", "), "\n")
print(accept, width = Inf)
cat("A default change would also need W3 (external set); not judged here.\n")
