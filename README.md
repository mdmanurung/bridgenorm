# bridgenorm

bridgenorm removes batch effects from cytometry data with bridge samples. A bridge sample is reference material from one donor, measured in every batch. The model learns each batch's effect from bridge cells only, then maps every batch onto an anchor batch. Study cells are corrected but never enter the fit, and a fitted model is frozen, so late batches never change earlier results.

![bridgenorm workflow: bridge samples in every batch, a model fitted on bridge cells only, then applied to every cell](man/figures/schematic-workflow.svg)

## When to use it

Use it when every batch holds the same bridge donor. Because only bridge cells set the correction, a study condition that overlaps with batch cannot shape it.

Do not use it when:

- a batch has no bridge sample, or shares no bridge donor with the anchor. That batch stays raw. A method that learns from study samples, such as cyCombine, can correct it, but it can mistake biology for batch effect.
- the bridge material drifts over time. bridgenorm reads the drift as batch effect and subtracts it from every study sample.
- you work with mass cytometry. It has many zero values and is untested.

## Install

```r
remotes::install_github("mdmanurung/bridgenorm")
```

## Quick start

The toy data hold two batches. Each has two bridge wells of one donor and one study sample.

```r
library(bridgenorm)
source(system.file("examples/bn-toy.R", package = "bridgenorm")) # creates `cells`
cols <- bn_columns(aliquot = "aliquot")

bn_check(cells, anchor = "b1", markers = "M", columns = cols) # 1. check the bridges
model <- bn_fit( # 2. fit on bridge cells
  cells, markers = c("Lin", "M"), anchor = "b1",
  transform = list(name = "asinh", cofactor = 5),
  cluster_markers = "Lin", grid = c(2, 1), seed = 1,
  columns = cols, control = bn_control(rlen = 20)
)
res <- bn_apply(model, cells) # 3. correct every cell
bn_evaluate(cells, res) # 4. score before and after
```

`res$x` holds the corrected cells in the input's row order. `res$actions` records what was done to each batch and node.

## Functions

The eight exports follow one lifecycle.

| Step | Function | What it does |
|---|---|---|
| Set up | `bn_columns()`, `bn_control()` | Name the columns of your table; hold the tuning settings |
| Check | `bn_check()` | Report bridges, reference cells and bridge noise, to choose the anchor |
| Fit | `bn_fit()` | Fit a frozen model from bridge cells |
| Apply | `bn_apply()` | Correct cells with the frozen model |
| Extend | `bn_extend()` | Add quantile maps for batches measured later |
| Evaluate | `bn_evaluate()` | Score the correction, optionally on held-out bridge samples |
| Explore | `bn_explore()` | Try settings on a subsample in a Shiny app |

`autoplot()` draws the results of `bn_check()`, `bn_apply()` and `bn_evaluate()`.

## Articles

| Article | After it you can |
|---|---|
| [Get started](https://mdmanurung.github.io/bridgenorm/vignettes/bridgenorm.html) | Shape your data, fit, apply, read the actions and save a model |
| [Check your bridges](https://mdmanurung.github.io/bridgenorm/vignettes/check.html) | Read `bn_check()` and choose an anchor |
| [Evaluate a correction](https://mdmanurung.github.io/bridgenorm/vignettes/evaluate.html) | Read every score of `bn_evaluate()` and test on held-out bridges |
| [Frozen models and late batches](https://mdmanurung.github.io/bridgenorm/vignettes/frozen-model.html) | Correct batches that arrive after the fit |
| [Map to a goal distribution](https://mdmanurung.github.io/bridgenorm/vignettes/goal-distribution.html) | Correct toward the mean of chosen batches |
| [Compare with CytoNorm and cyCombine](https://mdmanurung.github.io/bridgenorm/vignettes/compare.html) | See how the tools score on simulated data with a known truth |

## Cite

No method paper exists yet. Cite the software with `citation("bridgenorm")`.

`bn_evaluate()` scores held-out bridge samples as CytoNorm does (Van Gassen et al. 2020, Cytometry A, doi:10.1002/cyto.a.23904). Its `cycombine` scores are those of cyCombine (Pedersen et al. 2022, Nat Commun, doi:10.1038/s41467-022-29383-5).

## Limits

- The defaults were tuned on held-out bridge wells of two real data sets, each with one bridge donor. Those wells were reused in six or more tuning rounds, so their scores are optimistic.
- In simulations, CytoNorm leaves a lower held-out bridge EMD than bridgenorm in most replicates. bridgenorm is closer to the simulated truth in 15 to 21 of 30. The compare article gives the numbers.
- On one real spectral data set, the batch share of node-level medians is not reduced at 5,000 reference cells. Population medians and node frequencies are.
- Quantile maps need a batch whose bridge donors equal the anchor's. Other bridged batches get node shifts only, and `bn_fit()` warns which.
- Within a node, the model assumes the batch effect is a monotone change of each marker's distribution.
- Benchmarks covered spectral and conventional flow cytometry only.
- `bn_apply()` peaks at 3.2 GB for 2 million cells with 10 markers and an 8 by 8 grid (`tools/bench-memory.R`). For larger data, apply batch by batch.
