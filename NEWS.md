# bridgenorm 1.0.0

First release. Eight functions follow one lifecycle.

* `bn_columns()` names the columns of the cell table once (`sample`, `batch`, `reference`, `aliquot`, `population`). `bn_fit()`, `bn_check()` and `bn_evaluate()` take it as `columns`, and a model stores it, so `bn_apply()` and `bn_extend()` need no columns argument.
* `bn_control()` holds the tuning settings of `bn_fit()`. `bn_check()` reads `min_cells` from it.
* `bn_check()` reports bridge donors, the cells of every reference sample and bridge noise per batch.
* `bn_fit()` fits a SOM-node paired shift and quantile maps from bridge cells, or a paired-shift baseline with `method = "paired"`. The model stores the arguments of its fit, so it can be refit.
* `bn_apply()` corrects cells with a frozen model. `bn_extend()` adds quantile maps for batches measured later.
* `bn_evaluate()` scores a correction: bridge EMD and M1 per reference id, the cyCombine EMD reduction and MAD score, batch variance of study samples in three feature sets, action coverage, and an optional holdout refit. A named list of corrected tables compares other tools.
* `bn_explore()` opens a Shiny app that refits on a subsample and shows the check, coverage, EMD and variance plots, with the `bn_control()` call to copy.
* `autoplot()` methods for `bn_check`, `bn_result` and `bn_evaluation` draw ggplot2 plots (`theme_bw()`). ggplot2, shiny and bslib are suggested packages.
