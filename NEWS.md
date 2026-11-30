# bridgenorm 1.0.0

First release.

* `bn_check()` reports bridge donors and bridge noise per batch.
* `bn_fit()` fits a SOM-node paired shift and quantile maps from bridge cells, or a paired-shift baseline with `method = "paired"`. Settings go in `bn_control()`.
* `bn_apply()` corrects cells with a frozen model. `bn_extend()` adds quantile maps for batches measured later.
