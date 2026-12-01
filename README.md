# bridgenorm

bridgenorm removes batch effects from cytometry data with bridge samples. A bridge sample is reference material from one donor, measured in every batch. The differences between a batch's bridge cells and the anchor batch's bridge cells give the correction, and study samples never enter the fit. A fitted model is frozen, so new batches can be corrected without changing earlier results.

![bridgenorm workflow: bridge samples in every batch, a model fitted on bridge cells only, then applied to every cell](man/figures/schematic-workflow.svg)

## When to use it

Use bridgenorm when every batch contains the same bridge donor, and you want a correction that does not depend on the study design. Because only bridge cells set the correction, a condition that is confounded with batch cannot shape it.

Do not use it in these cases:

- Batches have no bridge sample, or a batch shares no bridge donor with the anchor. That batch stays raw. Use a method that learns from study samples, such as cyCombine, and accept that biology can then be mistaken for batch effect.
- The bridge material drifts over time. The drift reads as batch effect and is subtracted from every study sample.
- You work with mass cytometry. It has many zero values and is untested.

## Install

```r
remotes::install_github("mdmanurung/bridgenorm")
```

## Quick start

The toy data have two batches, two bridge wells of one donor per batch and one study sample per batch.

```r
library(bridgenorm)
source(system.file("examples/bn-toy.R", package = "bridgenorm")) # creates `cells`

cols <- bn_columns(aliquot = "aliquot")
bn_check(cells, anchor = "b1", markers = "M", columns = cols)

model <- bn_fit(
  cells,
  markers = c("Lin", "M"), anchor = "b1", transform = list(name = "asinh", cofactor = 5),
  cluster_markers = "Lin", grid = c(2, 1), seed = 1, columns = cols,
  control = bn_control(rlen = 20)
)
res <- bn_apply(model, cells)
bn_evaluate(cells, res)
```

`bn_check()` shows whether each batch is bridged to the anchor. `res$x` holds the corrected cells in the input's row order, and `res$actions` records what was done to each batch and node. `bn_evaluate()` compares the bridge samples before and after the correction.

## Functions

The eight exports follow one lifecycle.

| Step | Function | Does |
|---|---|---|
| Set up | `bn_columns()`, `bn_control()` | Name the columns of your table; hold the tuning settings |
| Check | `bn_check()` | Report bridges, reference cells and bridge noise to help you choose the anchor |
| Fit | `bn_fit()` | Fit a frozen model from bridge cells |
| Apply | `bn_apply()` | Correct cells with the frozen model |
| Extend | `bn_extend()` | Add quantile maps for batches measured later |
| Evaluate | `bn_evaluate()` | Score the correction before and after, optionally on held-out bridge samples |
| Explore | `bn_explore()` | Shiny app that refits on a subsample, to try settings |

`autoplot()` draws the results of `bn_check()`, `bn_apply()` and `bn_evaluate()`.

## Articles

| Article | You learn to |
|---|---|
| [Get started](https://mdmanurung.github.io/bridgenorm/vignettes/bridgenorm.html) | Shape your data, choose an anchor, fit, apply and save a model |
| [Goal distribution](https://mdmanurung.github.io/bridgenorm/vignettes/goal-distribution.html) | Correct toward the mean of chosen batches instead of one anchor |
| [Frozen models and late batches](https://mdmanurung.github.io/bridgenorm/vignettes/frozen-model.html) | Correct batches that arrive after the fit without changing earlier results |
| [Evaluate a correction](https://mdmanurung.github.io/bridgenorm/vignettes/evaluate.html) | Read every score of `bn_evaluate()`, test on held-out bridges, compare other tools |
| [Compare with CytoNorm and cyCombine](https://mdmanurung.github.io/bridgenorm/vignettes/compare.html) | See how the methods score on simulated data with a known truth |

## Cite

No method paper exists yet. Cite the software:

```r
citation("bridgenorm")
```

`bn_evaluate()` follows the held-out bridge scoring of CytoNorm (Van Gassen et al. 2020, Cytometry A, doi:10.1002/cyto.a.23904). Its `cycombine` scores are those of cyCombine (Pedersen et al. 2022, Nat Commun, doi:10.1038/s41467-022-29383-5).

## Limits

- The settings were tuned on held-out bridge wells of two real data sets, each with one bridge donor. Those wells were reused in six or more tuning rounds, so their scores are optimistic.
- In simulations, CytoNorm leaves a lower held-out bridge EMD than bridgenorm in most replicates. bridgenorm is closer to the simulated truth in most. See the compare article for the numbers.
- On one real spectral data set, the batch share of node-level medians is not reduced at 5,000 reference cells. Population medians and node frequencies are.
- Quantile maps need a batch whose bridge donors equal the anchor's. Other bridged batches get node shifts only, and `bn_fit()` warns which.
- Within a node, the batch effect is assumed to be a monotone change of each marker's distribution.
- Benchmarks covered spectral and conventional flow cytometry only.
- Peak memory of `bn_apply()` is 3.2 GB for 2 million cells with 10 markers and an 8 by 8 grid (`tools/bench-memory.R`). For larger data, apply batch by batch.
