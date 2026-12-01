# Purpose: make cycombine_scores.rds, the reference values for the EMD reduction and the MAD score (R/emd.R).
# Run:     Rscript tests/testthat/fixtures/make-cycombine-fixture.R   (needs cyCombine, emdist, plyr, tidyr)
# Inputs:  none; a seeded toy of three batches, two labels and three markers is drawn here.
# Outputs: tests/testthat/fixtures/cycombine_scores.rds
#          uncorrected, corrected (id, batch, label, m1..m3), emd (cyCombine::evaluate_emd with one label,
#          binSize = 0.1, filter_limit = 2: reduction, rounded to 2 digits, and the pair table),
#          mad (cyCombine::evaluate_mad with two labels, no filter: score, rounded to 2 digits, and the table),
#          cycombine_version

suppressPackageStartupMessages(library(dplyr))

set.seed(20261202)
n <- 600
uncorrected <- tibble(
  id = seq_len(n),
  batch = rep(c("b1", "b2", "b3"), each = n / 3),
  label = rep(c("A", "B"), length.out = n),
  m1 = rnorm(n, rep(c(2, 2.6, 1.7), each = n / 3), 0.6),
  m2 = rnorm(n, rep(c(0, 0.3, -0.5), each = n / 3), 1),
  m3 = rnorm(
    n,
    rep(c(1, 1.1, 0.9), each = n / 3),
    rep(c(0.5, 0.8, 0.4), each = n / 3)
  )
)
markers <- c("m1", "m2", "m3")
# A partial correction: remove 70 percent of the batch shift of m1 and m2 and shrink the spread of all three.
corrected <- uncorrected |>
  mutate(
    m1 = 2 + (m1 - 0.7 * (rep(c(2, 2.6, 1.7), each = n / 3) - 2) - 2) * 0.7,
    m2 = (m2 - 0.7 * (rep(c(0, 0.3, -0.5), each = n / 3))) * 0.9,
    m3 = 1 + (m3 - rep(c(1, 1.1, 0.9), each = n / 3)) * 0.8
  )

# EMD reduction on one label, as the benchmark scripts call it.
one_label <- \(d) mutate(d, label = "1")
emd <- cyCombine::evaluate_emd(
  one_label(uncorrected),
  one_label(corrected),
  binSize = 0.1,
  markers = markers,
  plots = FALSE,
  filter_limit = 2
)
# cyCombine names a pair by its place in the batch x batch matrix: 4 = b1/b2, 7 = b1/b3, 8 = b2/b3.
pairs <- c(`4` = "b1|b2", `7` = "b1|b3", `8` = "b2|b3")
emd$emd <- emd$emd |>
  mutate(
    marker = sub("^1\\.(m\\d)\\d$", "\\1", Name),
    pair = pairs[sub("^1\\.m\\d(\\d)$", "\\1", Name)],
    batch_1 = sub("\\|.*", "", pair),
    batch_2 = sub(".*\\|", "", pair)
  )
mad <- cyCombine::evaluate_mad(
  uncorrected,
  corrected,
  markers = markers,
  filter_limit = NULL
)

saveRDS(
  list(
    uncorrected = uncorrected,
    corrected = corrected,
    markers = markers,
    emd = emd,
    mad = mad,
    cycombine_version = as.character(packageVersion("cyCombine"))
  ),
  file.path("tests/testthat/fixtures", "cycombine_scores.rds")
)
