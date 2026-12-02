# bridgenorm (development version)

Three new settings of `bn_control()` are opt-in and experimental until they are validated on public data. Fits without them are bitwise identical to 1.0.0, and a test pins that against a stored result.

* `meta_clusters` groups the nodes of the SOM into metaclusters by average-linkage clustering of the codebook vectors (one plain hclust, not the consensus clustering of FlowSOM), and fits the node shifts and quantile tables per metacluster. Cells keep their nearest node. Default `NULL` (off). `bn_apply()` and `bn_extend()` use the stored labels.
* `shift_shrink_k` pulls each node shift toward the batch's global shift with weight `n / (n + shift_shrink_k)` on the node's own shift. Default `NULL` (off). It needs one population. It acts at fit time: node shifts that `bn_apply()` estimates later for a new batch are not shrunk.
* `table_min_cells` sets the gate of the quantile tables apart from `min_cells`, which keeps the gate of the shifts and of the donor rule. Default `NULL` (tables use `min_cells`). With `min_cells = 15`, `table_min_cells = 50` and `shift_shrink_k = 100`, small aliquots and nodes feed shrunk shifts, and tables still need 50 cells.
* A model fitted with any of them has the schema tag `bn_node_quantile_model/5` (and `bn_node_model/5` for its passes), so an older bridgenorm refuses to read it. Models without them keep `/4` and stay readable.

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

## Documentation

* The articles form one numbered guide in nine chapters: the guide itself (introduction and quick start), Checking the bridges, Fitting and applying a correction, Evaluating a correction, Frozen models and late batches, Mapping to a goal distribution, Comparison with CytoNorm and cyCombine, and Session information and references. Each chapter opens with what you will learn.
* "bridgenorm in one page" runs the whole workflow on a toy data set and explains the input table, with the messages for common table errors and a recipe to build the table from FCS files. The toy data ship as `inst/extdata/bn-toy.csv`.
* The compare article states the measured trade-off. On simulated data CytoNorm leaves a lower held-out bridge EMD in most replicates, and bridgenorm is closer to the simulated truth in 15 to 21 of 30.

## Speed

* `bn_fit()` and `bn_apply()` are 2.47 times faster. On a real data set with 5.4 million reference cells and 2.9 million cells to correct, fit plus apply take 266.7 s instead of 658.4 s (median of 5 runs), and peak memory falls from 31.4 GB to 27.5 GB. In a paired test on a 5-batch subset of that data set, the new build was faster in 9 of 9 pairs (89.0 s against 226.3 s per call, median; p = 0.004). Every corrected value is bitwise identical to the earlier build.

## Fixes

* `bn_apply()` on a table with zero rows returns the table unchanged, with empty `actions` and no nodes.
