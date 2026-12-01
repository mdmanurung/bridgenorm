# Purpose: make variance_batchvaria.rds, the reference values for the internal variance table (R/variance.R).
# Run:     in an R environment with BatchVaria (it is not a dependency of bridgenorm):
#          Rscript tests/testthat/fixtures/make-variance-fixture.R
# Inputs:  none; an unbalanced toy of 3 batches x 2 timepoints, 14 samples and 8 features is drawn here.
# Outputs: tests/testthat/fixtures/variance_batchvaria.rds
#          mat (features x samples), data (batch, timepoint per sample), percent (component, percent from
#          BatchVaria's anova engine, formula ~ batch + timepoint, unrounded), percent_rounded (varianceTable()
#          output, two digits), batchvaria_version

suppressPackageStartupMessages({
  library(BatchVaria)
  library(SummarizedExperiment)
  library(dplyr)
})

set.seed(20261201)
data <- tibble(
  sample_id = sprintf("s%02d", 1:14),
  batch = c(rep("b1", 5), rep("b2", 4), rep("b3", 5)),
  timepoint = c(
    "t1",
    "t1",
    "t2",
    "t2",
    "t2",
    "t1",
    "t1",
    "t1",
    "t2",
    "t1",
    "t2",
    "t2",
    "t2",
    "t2"
  )
)
effect <- \(v) as.numeric(factor(v)) - 2
mat <- t(sapply(1:8, \(i) {
  1 +
    0.8 * i * effect(data$batch) +
    1.5 * (i %% 3) * effect(data$timepoint) +
    rnorm(nrow(data), sd = 0.7)
}))
dimnames(mat) <- list(sprintf("f%d", 1:8), data$sample_id)
col_data <- data.frame(
  batch = factor(data$batch, levels = sort(unique(data$batch))),
  timepoint = factor(data$timepoint, levels = sort(unique(data$timepoint))),
  row.names = data$sample_id
)

se <- SummarizedExperiment(
  assays = list(x = mat),
  colData = S4Vectors::DataFrame(col_data)
)
se <- profileVariance(se, ~ batch + timepoint, methods = "anova", assays = "x")
vt <- varianceTable(se, assays = "x", method = "anova", baseline = "x")

# varianceTable() rounds to two digits; the engine's own fractions are not rounded.
engine <- get(".computeAnovaVariance", asNamespace("BatchVaria"))
res <- as.data.frame(engine(mat, ~ batch + timepoint, col_data))

saveRDS(
  list(
    mat = mat,
    data = col_data,
    percent = tibble(
      component = res$term,
      percent = 100 * res$variance_fraction
    ),
    percent_rounded = tibble(
      component = vt$percent$component,
      percent = vt$percent$x
    ),
    batchvaria_version = as.character(packageVersion("BatchVaria"))
  ),
  file.path("tests/testthat/fixtures", "variance_batchvaria.rds")
)
