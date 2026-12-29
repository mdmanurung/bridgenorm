# bridgenorm 3.0.0

## Streamlined 5-function API (breaking changes)

* **Five exported functions only:** `bn_check()`, `bn_fit()`, `bn_apply()`, `bn_extend()`, and `bn_evaluate()` (plus S3 `print()` and `autoplot()` methods).
* **Removed `bn_columns()` and `bn_control()`:** Pass column names (`batch = "batch"`, `sample = "sample_id"`, `reference = "reference_id"`, `aliquot = NULL`, `population = NULL`) and `min_cells = 50L` directly to `bn_fit()` and `bn_check()`. `bn_fit()` now defaults to `cluster_markers = markers`, `grid = c(4L, 4L)`, and `seed = 473L`; `transform` has been removed (cells are expected on a transformed scale, and `bn_fit()` still warns if values look untransformed). Internal tuning knobs (`shrink_k = 1000`, `quantile_probs`, `rlen = 100L`, `train_cells = 500L`, `min_batches = 3`, `max_se = 0.25`, `min_d_ratio = 0.05`, `emd_limit = 2`) are locked to their validated defaults.
* **Generic `bn_apply()` dispatch (S3):** `bn_apply()` now dispatches on `data.frame` (`bn_apply.default`) and `SingleCellExperiment` (`bn_apply.SingleCellExperiment`, with `assay = "exprs"` and `output_assay = "bridgenorm"`).
* **Removed `bn_explore()`, `bn_apply_fcs()`, and `bn_apply_sce()`.**

# bridgenorm 2.1.1

## Performance & quantile interpolation

* **Monotone PCHIP spline option (`bn_control(interp = "spline")`):** Added Fritsch–Carlson monotone cubic Hermite (PCHIP) spline interpolation in `src/quantile_interp.cpp` alongside the default piecewise linear mode (`interp = "linear"`). Stored in `model$settings$interp`, covered by the frozen digest, preserved by `bn_extend()`, and exposed in `bn_explore()`.
* **Apply-time peak memory reduction:** `.bn_apply_node_quantile()` and `.bn_apply_nodes()` now pass numeric marker matrices through both SOM passes and free intermediate copies early, cutting R heap peak memory by 22.4% (`834 MB -> 647 MB`) and process RSS by 17.1% (`956 MB -> 792 MB`) on 500,000 cells with bitwise-identical outputs (`tools/bench-apply-memory.R`).

## Benchmarks & documentation

* Added head-to-head `4x4` vs `8x8` benchmarks against `CytoNorm` and `cyCombine` (`tools/bench-vs-competitors.R`, `tools/sim-v2.1/vs_competitors_{sim,zenodo}.csv`) and updated `paper/paper.Rmd` Section 4.8 and Discussion.

# bridgenorm 2.1.0

## Statistical & default updates

* **Default `align` changed to `"none"`** (`align = c("none", "auto", "full", "lambda")`): S2.2/S2.3 validation (`tools/sim-null-fpr.R`, 30 seeds) showed `align = "auto"` had balanced pure-null FPR `0.067` (vs `0.033` for `"none"`) and LOBO 95% coverage `0.867` at `lambda_true = 0.5, 1.5` (below the `0.90` gate). Pure frozen bridge correction is now the default; pass `align = "auto"`, `"lambda"`, or `"full"` to opt into study alignment.
* **Shared-donor equal-weighted quantile maps:** `bn_fit()` and `bn_extend()` now build equal-weighted multi-donor quantile maps on each batch's shared donor intersection with the anchor (storing shared-donor anchor targets in `model$target_quantiles` for partial-overlap batches). Only batches sharing zero donors with the anchor fall back to pass-2 node shifts.
* **Smooth EB `lambda` shrinkage, cluster-marker guard & small-B `gamma`:** `bn_apply()` now applies positive-part Empirical Bayes shrinkage toward `1` for `lambda`, locks `lambda_used = 1` on `cluster_markers` to avoid SOM attenuation, corrects the `(B - 1)/B` sum-to-zero downward bias on `gamma` `tau2`, and warns when `batch` is partially confounded with supplied `covariates` (max `R^2 > 0.70`).
* **Per-marker `transform$cofactor`:** `transform = list(name = "asinh", cofactor = c(M1 = 150, M2 = 6000))` now accepts named positive numeric vectors per marker alongside scalar cofactors.

## Performance, diagnostics & ecosystem adapters

* Added C++ linear quantile interpolation (`src/quantile_interp.cpp`) matching `stats::approx(..., ties = mean)` with constant-shift tail extrapolation and exact tail-extrapolation tracking (`result$tail_extrapolation`).
* Added optional `donor` repeat-donor concordance (`ev$donor_concordance`), study OOD distance quantiles (`ev$ood`), and `ev$tail_extrapolation` to `bn_evaluate()`; added `quantile_eligible` to `bn_check()$bridges`; upgraded `autoplot(..., type = "alignment")` to a heatmap for `> 12` markers; exposed `grid` and `align` in `bn_explore()`.
* Added `Enhances`-gated `bn_apply_fcs()` (two-pass streaming FCS apply preserving `lambda`/`gamma` study alignment via `flowCore`) and `bn_apply_sce()` (`SingleCellExperiment` adapter).

# bridgenorm 2.0.1

## Bug fixes

* Abstained batches and abstained `(batch, node)` pairs in the bridge step are now excluded from study alignment (`lambda`, `gamma`, and subtraction) so raw batches stay bitwise unchanged and do not shift bridged batches (`H1`).
* `bn_evaluate(..., holdout = ...)` now applies the refit with `align = "none"`, isolating held-out bridge scores from in-sample study alignment (`H2`).
* Sub-`min_cells` aliquots and non-anchor donors no longer enter quantile tables or batch-wide shrinkage curves in `bn_fit()` or `bn_extend()` (`C2`).
* Text `"NA"`, `"N/A"`, and `"NONE"` in the reference column now stop in `bn_apply()` and `bn_extend()` as well (`C4`).
* `bn_apply(..., donor = ...)` warns when study samples have `NA` donor and retains samples when no donor is repeated across batches (`F5`).
* `shrink_k = "eb"` now works with a single marker (`F7`).
* Fixed `min_batches = Inf` (now accepted; non-integers like `2.5` rejected), `seed` range check (`<= .Machine$integer.max`), `bn_extend()` error message (`C6`), study-only fit batches not reported as unknown in `bn_apply()` (`F9`), `NA` batch error message (`F12`), non-estimable jackknife SE reason (`N11`), and fallback to global shift when all SOM node aliquots fall below `min_cells` (`N13`).

## Study-alignment & safety updates

* Added `align = c("auto", "full", "lambda", "none")` to `bn_apply()`. Default `"auto"` runs `lambda` when `>= min_batches` bridged study batches exist, and runs `gamma` only when `covariates` or repeated `donor`s protect biology (pass `align = "full"` to override) (`H3`).
* Added `lambda = NULL` to `bn_apply()` so a frozen `lambda` table from an earlier call can be reused on late batches (`M4`).
* `gamma` now centres on the anchor batch when present in `x` (`N6`), and `lambda_used` is clamped to `[0, 2]` (`N9`).
* Added a SOM node-mix warning for both 1-donor and multi-donor bridges (`N1/N3`) and a double-application warning on `bn_apply()` (`N8`).

## Diagnostics, performance & benchmarks

* `autoplot()` adds `type = "density"` and `"alignment"` for `bn_result`, `type = "study"` for `bn_evaluation`, and supports `> 6` batches in `type = "mad"`.
* Reduced peak copies inside `bn_apply()`; ported `tools/sim-compare.R`, `tools/sim-longitudinal.R`, and `tools/ext-spectral-eval.R` to 2.0.1 and added `tools/sim-extend.R`.

# bridgenorm 2.0.0

* `bn_apply()` now adapts the frozen bridge correction to study samples automatically in two covariate-protected steps per population and marker: (1) estimates a study sensitivity `lambda` from between-batch drift (`d_batch`, using sample-by-node means and leave-one-batch-out jackknife standard errors) and rescales the correction on study cells (`raw - lambda * (raw - corrected)`), and (2) estimates any remaining per-batch shift `gamma` in node-centered study sample means (controlling for `covariates` and repeated `donor`s), shrinks it toward 0 by Empirical Bayes using sample-level standard errors, and subtracts it from study cells only. Bridge cells keep their exact frozen bridge correction.

* `bn_apply()` falls back to pure bridge correction (`lambda_used = 1`, `gamma_used = 0`) when fewer than `min_batches` (default 3) batches have study rows, when `d_batch` has insufficient residual variation (`min_d_ratio`, default 0.05), when the leave-one-batch-out jackknife SE exceeds `max_se` (default 0.25), or when `batch` is aliased with `covariates` or `donor`. Also works on study-only tables that omit the reference column.

* **Breaking simplifications:** Removed `bn_transfer()` as a separate step (now built into `bn_apply()`), removed `method = "paired"`, `target = "virtual"`, and `goal_batches` from `bn_fit()` (`cluster_markers`, `grid`, and `seed` are now required arguments), and removed the unvalidated experimental `bn_control()` options (`meta_clusters`, `shift_shrink_k`, `table_min_cells`).

# bridgenorm 1.1.0

Corrected values are bitwise identical to 1.0.3 on the stored default-fit test.

## New

* `bn_evaluate()` returns `study` (spread ratio and shift of study cells per arm, batch, population and marker) and, for node-quantile models, `study_coverage`. `print()` summarises them. Existing scores do not change; `print()` adds a study block.

## Speed and internals

* `bn_apply()` checks each model digest once per call and splits cell rows once. On 550,000 cells, 20 markers and an 8 by 8 grid, apply fell from a median 14.7 s to 12.1 s in 4 of 4 alternating runs, with no rise in peak memory.
* Internal fit functions are split into smaller steps, and arguments that took a single value are removed. No exported function changed.

# bridgenorm 1.0.3

* `bn_fit()` warns when more than 10% of a batch's bridge cells are in nodes that get no quantile map. Corrected values do not change.
* The guide says what the anchor choice costs, and reports a 5 by 5 against an 8 by 8 grid in simulation.
* The fitting chapter notes that cells beyond the outer quantiles get a constant shift, and that exact zeros can move slightly.

# bridgenorm 1.0.2

## Fix

* The `min_cells` gate for quantile tables now counts an aliquot per batch, donor and aliquot label. Two donors with the same label pooled their counts before, so a well below `min_cells` could count. Results change only where donors share an aliquot label within a batch. Refit such models.

## Documentation

* Bridge wells should be alike in cell mix across batches. Small nodes borrow from a batch-wide curve that depends on the mix. This was seen on toy data only, and no default changed.

# bridgenorm 1.0.1

Guards against input mistakes that passed without a word. For input that was already valid, fits and corrected values are bitwise identical to 1.0.0 on the stored default-fit test.

## Now stops

* A marker or sample-information column name used twice in `x`. Only the first column was read before.
* A reference id written as the text `"NA"`, `"N/A"` or `"NONE"` in `bn_fit()`, `bn_check()` and `bn_evaluate()`. These cells became one bridge donor before. Use a real missing value.
* A bad value in `bn_control()`, at the call and no longer at the fit. `min_cells = "50"` compared as text in `bn_check()` before.

## Now says so

* `bn_apply()` names every batch that the model has not seen. A misspelt label looks like a late batch.
* `bn_apply()` warns when marker values look untransformed. It does not detect a model applied twice.
* `bn_check()` has a new column, `bridged_after_min_cells`, and `noise` has `loo_n_batches`.
* A node-quantile model prints the transform of its fit data.
* `bn_evaluate()` warns when an arm has missing or non-finite marker values, when a holdout refit leaves a batch uncorrected, and when a numeric covariate differs in every sample. With a list of tables and no `markers`, it names the columns it scores.

## Fixes

* `shrink_k = "eb"` no longer crashes when no node has a quantile table.
* The FCS recipe in "bridgenorm in one page" lists the `file` column that it joins on.

## Documentation

* The comparison with CytoNorm now states both goals. CytoNorm mapped to the anchor, as bridgenorm is, has a lower mean error to the simulated truth in four of five scenarios.
* The bridge should resemble the study samples. On the external spectral set, bridgenorm did not lower the mean held-out EMD when the bridge and the scored control had different stimulation states.
* The minimum of 2,500 bridge cells per fit aliquot moved out of the experimental options.

# bridgenorm 1.0.0

First release. bridgenorm corrects cytometry batch effects with bridge samples. Eight functions follow one lifecycle: set up, check, fit, apply, extend, evaluate, explore.

## Functions

* `bn_columns()` names the columns of the cell table once. A model stores them, so `bn_apply()` and `bn_extend()` need no columns argument.
* `bn_control()` holds the tuning settings of `bn_fit()`. `bn_check()` reads `min_cells` from it.
* `bn_check()` reports bridges, reference cells and bridge noise per batch, to help you choose the anchor before the fit.
* `bn_fit()` fits a SOM-node paired shift and per-node quantile maps from bridge cells only. `method = "paired"` fits a paired-shift baseline. `target = "virtual"` maps to the mean of all batches or of chosen `goal_batches`. The model keeps the arguments of its fit, so it can be refit.
* `bn_apply()` corrects cells with a frozen model and reports every action. A new batch with a bridge sample gets node shifts.
* `bn_extend()` adds quantile maps for batches measured after the fit. Earlier corrections do not change.
* `bn_evaluate()` scores a correction before and after: bridge EMD and M1 per reference id, the cyCombine EMD reduction and MAD score, variance shares of batch and covariates in three feature sets, and action coverage. `holdout` refits without chosen reference ids and scores them as held-out bridge samples, the primary success metric. A named list of corrected tables compares other tools.
* `bn_explore()` opens a Shiny app that refits on a subsample and shows the check, coverage, EMD and variance plots, with the `bn_control()` call to copy.
* `autoplot()` methods for `bn_check`, `bn_result` and `bn_evaluation` draw ggplot2 plots. ggplot2, shiny and bslib are suggested packages.

## Opt-in options (experimental)

Three settings of `bn_control()` are opt-in and experimental until they are validated on public data. Fits without them are unchanged, and a test pins that against a stored result.

* `meta_clusters` groups the nodes of the SOM into metaclusters by average-linkage clustering of the codebook vectors (one plain hclust, not the consensus clustering of FlowSOM), and fits the node shifts and quantile tables per metacluster. Cells keep their nearest node. Default `NULL` (off). `bn_apply()` and `bn_extend()` use the stored labels.
* `shift_shrink_k` pulls each node shift toward the batch's global shift with weight `n / (n + shift_shrink_k)` on the node's own shift. Default `NULL` (off). It needs one population. It acts at fit time: node shifts that `bn_apply()` estimates later for a new batch are not shrunk.
* `table_min_cells` sets the gate of the quantile tables apart from `min_cells`, which keeps the gate of the shifts and of the donor rule. Default `NULL` (tables use `min_cells`). With `min_cells = 15`, `table_min_cells = 50` and `shift_shrink_k = 100`, small aliquots and nodes feed shrunk shifts, and tables still need 50 cells.
* A model fitted with any of them has the schema tag `bn_node_quantile_model/5` (and `bn_node_model/5` for its passes), so an older bridgenorm refuses to read it. Models without them keep `/4` and stay readable.

## Documentation

* The articles form one numbered guide in nine chapters: the guide itself (introduction and quick start), Checking the bridges, Fitting and applying a correction, Evaluating a correction, Frozen models and late batches, Mapping to a goal distribution, Comparison with CytoNorm and cyCombine, and Session information and references. Each chapter opens with what you will learn.
* "bridgenorm in one page" runs the whole workflow on a toy data set and explains the input table, with the messages for common table errors and a recipe to build the table from FCS files. The toy data ship as `inst/extdata/bn-toy.csv`.
* The compare article states the measured trade-off. On simulated data CytoNorm leaves a lower held-out bridge EMD in most replicates, and bridgenorm is closer to the simulated truth in 15 to 21 of 30.
* New section 8.12 of the compare article reports three tests on two real data sets: scaling before bridgenorm gives no gain (mean centring then bridgenorm gives identical M1, because the fit already applies the same shift to the cluster markers), `target = "virtual"` has a small effect that stays exploratory, and the final model should use all bridge wells while a rotated held-out well scores it. The article lists what the tests do not show. The Limits and FAQ sections are now 8.13 and 8.14.
* Short notes in chapters 4, 5 and 7, two rows in the common questions of "bridgenorm in one page" and two lines in the README repeat the three findings.
* `tools/real-scaling-tables.R` builds the public scores and the figure of section 8.12.

## Benchmarks, tests and tools

* Scale and memory benchmark (`tools/bench-scale.sh`, `tools/bench-memory.R`): see section 8.7.1 of the compare article.
* A mass-cytometry smoke test (`tools/mass-check.R`, section 8.8).
* A sensitivity study of the bridge design, with the documented minimum of 2,500 bridge cells per fit aliquot (section 8.9, `tools/sim-sensitivity.R`).
* Tools for the simulation benchmark: `tools/sim-compare.R`, `tools/sim-longitudinal.R`, `tools/sim-samusik24.R` and the lockbox scripts `tools/sim-lockbox.sh` and `tools/sim-lockbox-report.R`.
* External evaluation tooling on a public spectral data set: `tools/ext-spectral-prep.R` and `tools/ext-spectral-eval.R`.

## Speed

* `bn_fit()` and `bn_apply()` are 2.47 times faster. On a real data set with 5.4 million reference cells and 2.9 million cells to correct, fit plus apply take 266.7 s instead of 658.4 s (median of 5 runs), and peak memory falls from 31.4 GB to 27.5 GB. In a paired test on a 5-batch subset of that data set, the new build was faster in 9 of 9 pairs (89.0 s against 226.3 s per call, median; p = 0.004). Every corrected value is bitwise identical to the earlier build.

## Fixes

* `bn_apply()` on a table with zero rows returns the table unchanged, with empty `actions` and no nodes.

## Limits

* In simulations, CytoNorm has a lower held-out bridge EMD at its defaults.
* Each real data set has one bridge donor.
* Two of the real data sets are private, so their results cannot be checked outside the project.
* Mass cytometry is only smoke-tested.
* At 1 million and 5 million cells, bridgenorm needs 2.3 to 3.4 times the memory of CytoNorm.
* The opt-in options have no accepted evidence yet.

## Evidence for the opt-in options

* Lockbox: the three options (`meta_clusters = 10`, a 5 by 5 grid, and `min_cells = 15` with `table_min_cells = 50` and `shift_shrink_k = 100`) were tested on 30 fresh simulation seeds in five scenarios against a pre-registered accept rule. The rule needs a lower held-out EMD than the defaults in every seed of both calibrated 8-population scenarios, and no seed with a higher error to truth in any scenario. No option met it, so all three stay experimental and no default changed. The held-out EMD is identical in the two calibrated 8-population scenarios, so their counts are one result shown twice. Seeds with a lower held-out EMD than the defaults in those scenarios: `meta_clusters = 10` 29/30 and 29/30; 5 by 5 grid 28/30 and 28/30; `min_cells = 15` combination 15/30 and 15/30. `meta_clusters = 10` also had a higher error to truth than the defaults in 30/30 seeds of the 24-population scenario.
* External evaluation: on a public Cytek spectral set (Zenodo 10.5281/zenodo.15388817; 18 batches, four controls; four-fold control rotation, run once) bridgenorm defaults had a lower held-out EMD than uncorrected data in 135/204 batch-pair comparisons (8/12 fold-control means). CytoNorm at its defaults was lower than bridgenorm in 121/204 (7/12). No option was lower than the defaults in every replicate. Limits: controls only, the record does not state the donor lot, one control is the sole bridge in each fold, and stimulation differs between the controls (tcu1 and tcu2 unstimulated, tcs3 and tcs4 stimulated for 7 days with stimulating beads), so a bridge of one state is scored partly on controls of the other.
* The compare article reports the sensitivity study (section 8.9), the external evaluation (8.10) and the lockbox test (8.11).
* A draft of a methods article is in `paper/`. It is not part of the built package.
