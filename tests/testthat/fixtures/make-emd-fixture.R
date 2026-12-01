# Purpose: make emd_cycombine.rds, the reference values for the internal EMD (R/emd.R).
# Run:     Rscript tests/testthat/fixtures/make-emd-fixture.R   (needs cyCombine and emdist)
# Inputs:  none; a seeded toy of three batches and three markers is drawn here.
# Outputs: tests/testthat/fixtures/emd_cycombine.rds
#          cells (batch, m1..m3), emd (marker, batch_1, batch_2, emd from cyCombine::compute_emd with
#          binSize = 0.1 and one label, emd_exact in double precision), cycombine_version, emdist_version

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
})

set.seed(20261201)
cells <- tibble(
  batch = rep(c("b1", "b2", "b3"), times = c(150, 200, 120)),
  m1 = rnorm(470, mean = rep(c(2, 2.6, 1.7), c(150, 200, 120)), sd = 0.6),
  m2 = rnorm(470, mean = rep(c(0, 0.3, -0.5), c(150, 200, 120)), sd = 1),
  m3 = rexp(470, rate = rep(c(1, 0.8, 1.5), c(150, 200, 120)))
)
markers <- c("m1", "m2", "m3")

raw <- cyCombine::compute_emd(
  mutate(cells, label = 1),
  binSize = 0.1,
  batch_col = "batch",
  markers = markers
)[[1]]

emd <- imap(raw, \(m, marker) {
  as.data.frame(as.table(as.matrix(m))) |>
    rename(batch_1 = Var1, batch_2 = Var2, emd = Freq) |>
    filter(!is.na(emd)) |>
    mutate(marker = marker, across(c(batch_1, batch_2), as.character))
}) |>
  list_rbind() |>
  select(marker, batch_1, batch_2, emd)

# The same distance in double precision, written out from graphics::hist densities (no package code): emdist
# computes in single precision, so cyCombine's values carry rounding noise of about 1e-6.
lower <- floor(min(cells[markers])) - 0.1
upper <- ceiling(max(cells[markers])) + 0.1
breaks <- seq(lower, upper, by = 0.1)
cdf <- \(v) {
  cumsum(prop.table(graphics::hist(v, breaks = breaks, plot = FALSE)$density))
}
emd$emd_exact <- pmap_dbl(emd, \(marker, batch_1, batch_2, emd) {
  a <- cdf(cells[[marker]][cells$batch == batch_1])
  b <- cdf(cells[[marker]][cells$batch == batch_2])
  sum(abs(a - b))
})

saveRDS(
  list(
    cells = cells,
    markers = markers,
    emd = emd,
    cycombine_version = as.character(packageVersion("cyCombine")),
    emdist_version = as.character(packageVersion("emdist"))
  ),
  file.path("tests/testthat/fixtures", "emd_cycombine.rds")
)
