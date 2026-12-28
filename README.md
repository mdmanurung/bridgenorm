# bridgenorm

[![R-CMD-check](https://github.com/mdmanurung/bridgenorm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mdmanurung/bridgenorm/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/mdmanurung/bridgenorm/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/mdmanurung/bridgenorm/actions/workflows/test-coverage.yaml)

bridgenorm removes batch effects from cytometry data with bridge samples: reference material from one donor, measured in every batch. `bn_fit()` learns each batch's effect from bridge cells only and maps every batch onto an anchor batch, freezing the bridge model so late batches never change earlier bridge effects. `bn_apply()` applies those frozen bridge maps to every cell (`align = "none"` by default for pure frozen bridge correction) and can optionally adapt study-cell corrections via `align = c("none", "auto", "full", "lambda")` when at least `min_batches` (default 3) bridged study batches are present while keeping bridge cells at their exact frozen values. Under opt-in `align = "auto"`, positive-part Empirical Bayes sensitivity rescaling (`lambda`, locked to 1 on `cluster_markers`) runs automatically and Empirical Bayes residual alignment (`gamma`) runs only when `covariates` or repeated `donor`s protect biology (pass `align = "full"` to override).

![bridgenorm workflow: the same bridge donor in every batch; bn_check() reports the bridges, bn_fit() learns a frozen model from bridge cells only, bn_apply() applies frozen bridge maps and Empirical Bayes study alignment, bn_evaluate() scores the correction; bn_extend() adds late batches and bn_explore() tries settings on a subsample](man/figures/schematic-workflow.svg)

## When to use it

Use it when every batch holds the same bridge donor. Only bridge cells enter `bn_fit()`; when `bn_apply()` runs Empirical Bayes study alignment across 3 or more study batches, pass every biological column that can vary with batch to `covariates` (or `donor`) so biology is not mistaken for technical variation. Fit on the transformed values without scaling first, and fit the final model on all bridge wells; hold a well out only to score it (section 7.12 of the comparison chapter).

Choose a bridge that resembles the study samples, for example in stimulation state. On a public spectral set, bridgenorm's mean held-out EMD was 0.231 against 0.514 uncorrected when the bridge and the scored control shared a state, and 0.525 when they did not (section 7.10). Use at least 2,500 bridge cells per fit aliquot; this minimum comes from one simulation (section 7.9). Start with `grid = c(4, 4)`: in internal 2.0.1 validation benchmarks (not bundled in `paper/paper.Rmd`), `c(4, 4)` lowered error versus `c(8, 8)` on human split samples by 23% (FORT) and 32% (BAD), was not measurably worse on any split-sample set or rare-cell check (14 checks), and had lower mean error than `c(8, 8)` and CytoNorm across all 20 settings of a simulation built on the cyCombine vignette (with no batch effect, every method adds error). With 30,000 bridge cells per well, however, `c(4, 4)` was 2.6% worse than `c(8, 8)` on one private spectral cohort's repeat donors (interval 0.0001 to 0.0035), so compare both grids if you have many bridge cells per well.

Do not use it when:

- a batch has no bridge sample or shares no donor with the anchor. It stays raw. Methods that learn from study samples, such as cyCombine, can correct it but may remove biology.
- the bridge material drifts over time. bridgenorm reads the drift as batch effect and subtracts it from every study sample.
- you work with mass cytometry, which is tested only as a smoke test on three plates of 1,000 cells per file (section 7.8), where bridgenorm lowered the EMD least of the tools tested; not validated.

## Install

```r
remotes::install_github("mdmanurung/bridgenorm")
```

## Quick start

The toy data hold two batches, each with two bridge wells of one donor and one study sample.

```r
library(bridgenorm)
source(system.file("examples/bn-toy.R", package = "bridgenorm")) # makes `cells`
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

`res$x` holds the corrected cells in the input's order. `res$actions` records what was done per batch and node, while `res$lambda` and `res$residual` record the study-alignment tables (at the default `align = "none"`, `lambda_used = 1` and `gamma_used = 0`).

## Functions

| Step | Function | What it does |
|---|---|---|
| Set up | `bn_columns()`, `bn_control()` | Name your columns; hold the tuning settings |
| Check | `bn_check()` | Report bridges (`quantile_eligible`), reference cells and bridge noise |
| Fit | `bn_fit()` | Fit a frozen model from bridge cells (equal-weighted shared-donor quantile maps) |
| Apply | `bn_apply()` | Correct cells with the frozen bridge model (`align = "none"` default) and optional EB study alignment |
| Adapters | `bn_apply_fcs()`, `bn_apply_sce()` | Optional `Enhances`-gated streaming FCS (`flowCore`) and `SingleCellExperiment` adapters |
| Extend | `bn_extend()` | Add quantile maps for late batches |
| Evaluate | `bn_evaluate()` | Score the correction (held-out bridges, donor concordance, OOD, tail extrapolation) |
| Explore | `bn_explore()` | Try settings on a subsample in a Shiny app |

`autoplot()` draws `bn_check()`, `bn_apply()` and `bn_evaluate()` results.

## The guide

Short on time? [bridgenorm in one page](https://mdmanurung.github.io/bridgenorm/vignettes/quickstart.html) runs the whole workflow on one screen. The numbered guide below explains each step; read it in this order.

1. [bridgenorm guide](https://mdmanurung.github.io/bridgenorm/vignettes/bridgenorm.html): the preamble, the input data, the methods, and a quick start of the whole lifecycle (chapters 1 and 2).
2. [Checking the bridges](https://mdmanurung.github.io/bridgenorm/vignettes/check.html): read `bn_check()` and choose an anchor (chapter 3).
3. [Fitting and applying a correction](https://mdmanurung.github.io/bridgenorm/vignettes/fit.html): choose the settings on a held-out bridge, fit, apply, read the actions (chapter 4).
4. [Evaluating a correction](https://mdmanurung.github.io/bridgenorm/vignettes/evaluate.html): the scores of `bn_evaluate()`, held-out bridges and EMD caveats (chapter 5).
5. [Frozen models and late batches](https://mdmanurung.github.io/bridgenorm/vignettes/frozen-model.html): correct batches that arrive later (chapter 6).
6. [Comparison with CytoNorm and cyCombine](https://mdmanurung.github.io/bridgenorm/vignettes/compare.html): scores against a known truth, a public data set and two private ones (chapter 7).
7. [Session information and references](https://mdmanurung.github.io/bridgenorm/vignettes/session.html) (chapter 8).

## Study-sample alignment in `bn_apply()`

If bridges look corrected but study samples keep a batch effect (for example because study cells respond differently to the technical change than bridges, or because single-well bridges carry well-level noise), `bn_apply()` adapts the correction to study samples in two steps per population and marker, controlled by `align = c("none", "auto", "full", "lambda")`:

```r
res <- bn_apply(model, cells, covariates = "condition", align = "auto") # name every biological column that can vary with batch
res$lambda   # Step 1: study sensitivity per population and marker (1 means "as the bridges")
res$residual # Step 2: EB-shrunk residual per-batch shift (centred on anchor) applied to study cells only
```

1. **Sensitivity rescale (`lambda`):** Fits study sample-by-node means on between-batch bridge drift (`d_batch`), controlling for `node`, `covariates` and repeated `donor`s, with leave-one-batch-out (LOBO) jackknife standard errors, positive-part Empirical Bayes shrinkage toward 1, and `cluster_markers` locked to 1. Rescales the study-cell correction as `raw - lambda_used * (raw - corrected)`.
2. **Empirical Bayes residual alignment (`gamma`):** Regresses node-centered study sample means on `covariates (+ donor) + batch` (samples as replicates), centres the batch effect on the anchor batch when present in `x`, shrinks residual batch shifts toward 0 by Empirical Bayes (`tau^2 / (tau^2 + se^2)` with small-`B` `(B - 1)/B` bias correction), and subtracts them from study cells only (bridge cells stay aligned).

`bn_apply()` defaults to `align = "none"` (pure frozen bridge correction: `lambda = 1`, `gamma = 0`). Under opt-in `align = "auto"`, positive-part Empirical Bayes `lambda` (locked to 1 on `cluster_markers`) runs when `>= min_batches` (default 3) bridged study batches exist, while `gamma` runs only when `covariates` or repeated `donor`s separate biology from batch; pass `align = "full"` to force `gamma` without covariates or repeated donors, or `align = "lambda"` to skip `gamma`. `bn_apply()` also falls back to `lambda = 1` and `gamma = 0` when fewer than `min_batches` bridged study batches exist, or when a covariate is aliased with batch or drift is unidentifiable; a frozen `lambda` table from an earlier call can be passed via `lambda = interim$lambda` for late batches. On `sim-transfer-v2`, when `lambda_true = 1` (study cells match the bridge), estimating `lambda` and `gamma` carries a slight RMSE cost (`0.024–0.026` vs `0.011` for `align = "none"`). Simulation results are in `tools/sim-transfer-v2/transfer.png`.

Held-out reference wells alone cannot judge whether study alignment helps. In our private spectral flow cohorts, `align = "auto"` raised held-out reference-well error in every tested dataset, yet brought repeat-donor study wells closer in two cohorts with 2.0.1; the cause is not established. Evaluate study alignment on study samples (for example, repeat donors or independent controls) as well.

## Cite

No method paper exists yet; cite the software with `citation("bridgenorm")`. `bn_evaluate()` follows CytoNorm's held-out bridge scoring (Van Gassen et al. 2020, doi:10.1002/cyto.a.23904) and reports the cyCombine scores (Pedersen et al. 2022, doi:10.1038/s41467-022-29383-5).

## Limits

- The defaults were tuned on held-out wells of two real data sets, one bridge donor each. The wells were reused in six or more rounds, so their scores are optimistic.
- On two real data sets, scaling before bridgenorm gave no gain, and `target = "virtual"` (removed in 2.0.0) had a small effect that did not justify keeping it. We claim no paired advantage for either (section 7.12 of the comparison chapter).
- In simulations, CytoNorm leaves a lower held-out bridge EMD in most replicates. Against CytoNorm with its default goal, the mean of the batches, bridgenorm is closer to the simulated truth in 15 to 21 of 30 replicates. With the anchor as CytoNorm's goal, which is what bridgenorm does, CytoNorm is closer in 30 of 30 replicates in each of the four scenarios of chapter 7. With 24 populations bridgenorm was closer (`paper/paper.Rmd`).
- On the public spectral set, CytoNorm at its defaults had a lower held-out EMD than bridgenorm in 121 of 204 comparisons.
- At 1 and 5 million cells bridgenorm needs 2.3 to 3.4 times the peak memory of CytoNorm.
- On one real spectral data set, the batch share of node medians is not reduced at 5,000 reference cells.
- Quantile maps use each batch's shared bridge donor intersection with the anchor (equal-weighted across shared donors in 2.1.0, storing shared-donor anchor targets in `model$target_quantiles` for partial-overlap batches/nodes). A batch that shares zero `reference_id`s passing `min_cells` with the anchor still gets node shifts only or stays raw.
- Within a node, the batch effect is assumed monotone per marker.
- Keep the bridge wells alike in cell mix across batches. Two mechanisms make the bridge fit sensitive to composition: (1) pass-1 global pre-shift (`N1`), where a shifted cluster mix moves the batch-wide pre-shift even when marker intensities are unchanged, and (2) the batch-wide shrinkage target (`N4`), where small nodes borrow from a batch-wide curve that depends on the mix. When the mix differs, values can move although there is no batch effect. `bn_fit()` warns when node proportions differ sharply across batches.
- Single-well bridges (1 reference well per batch) have no replicate wells to guard against well-level noise or quantile overfitting in small nodes.
- Benchmarks covered spectral and conventional flow cytometry only.
- `bn_apply()` peaks at 3.2 GB for 2 million cells, 10 markers and an 8 by 8 grid (`tools/bench-apply-memory.R`). For more cells, apply batch by batch.
