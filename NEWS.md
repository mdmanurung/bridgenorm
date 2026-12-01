# bridgenorm 1.0.0

First release. Eight functions follow one lifecycle: set up, check, fit, apply, extend, evaluate, explore.

## Functions

* `bn_columns()` names the columns of the cell table once (`sample`, `batch`, `reference`, `aliquot`, `population`). A model stores them, so `bn_apply()` and `bn_extend()` need no columns argument.
* `bn_control()` holds the tuning settings of `bn_fit()`. `bn_check()` reads `min_cells` from it.
* `bn_check()` reports the bridges, the cells of every reference sample and the bridge noise per batch, to help you choose the anchor before the fit.
* `bn_fit()` fits a SOM-node paired shift and per-node quantile maps from bridge cells only. `method = "paired"` fits a paired-shift baseline. The model keeps the arguments of its fit, so it can be refit.
* `bn_apply()` corrects cells with a frozen model and reports every action. New batches with a bridge sample get node shifts.
* `bn_extend()` adds quantile maps for batches measured after the fit. Earlier corrections do not change.
* `bn_evaluate()` scores a correction before and after. It reports the bridge EMD and M1 per reference id, the cyCombine EMD reduction and MAD score, the variance shares of batch and covariates in three feature sets, and the action coverage. `holdout` refits without chosen reference ids and scores them as held-out bridge samples, the primary success metric. A named list of corrected tables compares other tools.
* `bn_explore()` opens a Shiny app that refits on a subsample and shows the check, coverage, EMD and variance plots, with the `bn_control()` call to copy.
* `autoplot()` methods for `bn_check`, `bn_result` and `bn_evaluation` draw ggplot2 plots with `theme_bw()`. ggplot2, shiny and bslib are suggested packages.

## Speed

* `bn_fit()` and `bn_apply()` are 2.47 times faster. On the EXV data, fit plus apply take 266.7 s instead of 658.4 s (median of 5 runs), and peak memory falls from 31.4 GB to 27.5 GB. Every corrected value is bitwise identical to the earlier build.

## Fixes

* `bn_apply()` on a table with zero rows returns the table unchanged, with empty `actions` and no nodes.
