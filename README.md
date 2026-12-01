# bridgenorm

bridgenorm corrects batch effects in cytometry with bridge samples: reference material from the same donor, measured in every batch. Differences between the bridge samples measure the technical batch effect. The fit uses bridge cells only, so study samples never enter it and a condition confounded with batch cannot shape the correction. Each batch is corrected toward one anchor batch, or toward the mean of a chosen set of batches. A fitted model is frozen with a digest, so applying it to new data leaves earlier corrections unchanged.

Site and articles: <https://mdmanurung.github.io/bridgenorm/>

![bridgenorm workflow: bridge samples in every batch, a model fitted on bridge cells only, then applied to every cell](man/figures/schematic-workflow.svg)

## Install

```r
remotes::install_github("mdmanurung/bridgenorm")
```

## Use

`x` is one data frame with one row per cell. It holds the marker values (already transformed) and, per cell, `sample_id`, `batch` and `reference_id` (the bridge donor; `NA` for study cells). `aliquot` and a population column are optional. Name other columns with `columns = bn_columns(sample =, batch =, reference =, aliquot =, population =)`.

```r
library(bridgenorm)

check <- bn_check(cells, anchor = "b1", markers = markers)
check$bridges
check$noise

model <- bn_fit(
  cells,
  markers = markers,
  anchor = "b1",
  transform = list(name = "asinh", cofactor = 6000),
  cluster_markers = cluster_markers,
  grid = c(6, 6),
  seed = 1
)
res <- bn_apply(model, cells)
saveRDS(model, "bn_model.rds")

# Score the correction, and refit without some reference ids to test it on held-out bridges.
ev <- bn_evaluate(cells, res, covariates = "timepoint", holdout = "R3")
ev
ggplot2::autoplot(ev, type = "emd")

# Try other settings on a subsample in an app.
shiny::runApp(bn_explore(
  cells,
  markers = markers,
  anchor = "b1",
  transform = list(name = "asinh", cofactor = 6000),
  cluster_markers = cluster_markers,
  grid = c(6, 6)
))
```

The eight functions are `bn_columns()`, `bn_control()`, `bn_check()`, `bn_fit()`, `bn_apply()`, `bn_extend()`, `bn_evaluate()` and `bn_explore()`. Results have `print()` and `autoplot()` methods.

Worked examples on simulated data with known truth:

- [Use case 1: Correct batches with bridge samples](https://mdmanurung.github.io/bridgenorm/vignettes/bridgenorm.html)
- [Use case 2: Normalize toward a goal distribution](https://mdmanurung.github.io/bridgenorm/vignettes/goal-distribution.html)
- [Use case 3: Correct later batches with a frozen model](https://mdmanurung.github.io/bridgenorm/vignettes/frozen-model.html)
- [Use case 4: Check, fit, apply, evaluate and explore](https://mdmanurung.github.io/bridgenorm/vignettes/evaluate.html)
- [Compare with CytoNorm and cyCombine on simulated data](https://mdmanurung.github.io/bridgenorm/vignettes/compare.html)

## Method

`bn_fit()` works on bridge cells only, in two passes.

1. A global paired shift places the bridge cells. A self-organising map (SOM) on the cluster markers splits them into nodes (cell states). Each batch gets a paired shift per node: the mean over shared bridge donors of the batch-minus-anchor donor means.
2. The global shift, map and node shifts are refitted on the pass-1 cells. In each (batch, node), the batch's marker quantiles are mapped onto the anchor's, which corrects the shape of a distribution as well as its location. Cells without a map take the pass-2 node shift.

Each node's map is shrunk toward the batch-wide map and keeps weight n / (n + `shrink_k`) on its own, so small nodes borrow most. The batch-wide map is read at the node's own values (`shrink_target = "value"`, `shrink_k = 1000`), which keeps a stretch shared by all nodes. Set both in `bn_control()`.

![The two passes inside bn_fit(): SOM nodes and paired shifts, a refitted map, per-node quantile maps, and shrinkage of small nodes](man/figures/schematic-method.svg)

Only batches whose bridge donors equal the anchor's get quantile maps. Other bridged batches get node shifts only, and `bn_fit()` warns which. A batch with no bridge donor in common with the anchor stays raw, and `bn_apply()` says so.

`bn_fit(method = "paired")` fits the baseline: one paired shift per population and marker, with no nodes and no quantile maps. It is the baseline the other models are compared with.

The anchor, SOM grid, cluster markers, seed and transform depend on the data and have no default. The other defaults are set in `bn_control()`. The compare article tests the shrinkage settings on simulated data.

Options that are off by default:

- `target = "virtual"` corrects every batch, the anchor included, toward a virtual reference: per node, the equal-weight mean of the batches' quantile curves. Benchmarks showed no consistent gain over `target = "anchor"`. It does not combine with `shrink_k = "eb"`.
- `goal_batches` (with `target = "virtual"`) limits that mean to a chosen set of batches, such as one study's. No benchmark benefit is claimed.
- `shrink_k = "eb"` estimates one pseudo-count per marker by empirical Bayes, never below 300. It did not beat the scalar default in benchmarks.

## Before you fit

- `x` must already be on the transformed scale, for example asinh with your cofactor. `transform` only records the scale. `bn_fit()` warns when values look untransformed.
- `bn_columns(population = )` sets the strata of the global pre-shift and the fallback for cells whose node has no effect. Leave it out for one population. Coarse lineage gates made before correction also work.
- Pick the batch with the least noisy bridge samples as anchor. `bn_check()` reports bridges and noise per batch.
- `res$actions` has one row per batch, node (or population) and marker, with what was done and why. `dplyr::count(res$actions, batch, reason_code)` is a quick check.
- `bn_apply()` reads its columns from `model$columns` and checks the model digest. Save with `saveRDS()` and load with `readRDS()`.
- `bn_apply()` holds a few copies of the data: peak memory is 3.7 GB for 2 million cells with 10 markers and an 8x8 grid. For larger data, apply batch by batch.

## Longitudinal studies

- Keep the fitted model. `bn_apply()` gives later batches node shifts estimated against the frozen anchor. `bn_extend()` adds their quantile maps from their bridge cells and the anchor's. Earlier corrections do not move.
- Use one bridge lot. Drift in the bridge material reads as batch effect, and its opposite appears as a change over time in every study sample.
- Spread each subject's visits over batches and mix visits within batches where the design allows. Keep a batch term in downstream models: correction lowers between-batch noise but does not remove it.

## Limits

- Benchmarked on spectral and conventional flow cytometry. Mass cytometry, with many zero values, is untested.
- Bridge samples should come from one donor, or from the same donors in the same cell shares in every batch, because quantile maps pool the donors' cells.
- Within a node, the batch effect is assumed to be a monotone change of each marker's distribution. Cells far from every node take the nearest node's correction.
