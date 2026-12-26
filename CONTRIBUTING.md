# Contributing to bridgenorm

Thank you for reporting issues or proposing improvements.

## Reporting a bug

Open an issue using the bug report template and include:

1. The output of `bn_check()` on your input table (no raw donor identifiers).
2. A minimal reproducible example (using `system.file("extdata", "bn-toy.csv", package = "bridgenorm")` or `source(system.file("examples/bn-toy.R", package = "bridgenorm"))` if your data cannot be shared).
3. Your `sessionInfo()` output and the `bridgenorm` version.

## Pull requests

1. Keep changes focused and covered by `testthat` tests under `tests/testthat/`.
2. Format R code with `air format R tests tools` before pushing.
3. Run `R CMD check --no-manual` and confirm all tests pass.
4. Never commit private paths, raw data, or study identifiers (checked by `tools/build-site.R`).

## Deprecation and saved-model policy

- **Semantic versioning:** Patch releases (`x.y.Z`) fix bugs without breaking the public API. Minor releases (`x.Y.0`) add backward-compatible features. Major releases (`X.0.0`) may remove deprecated arguments or change model internals.
- **Deprecation:** Exported functions or arguments scheduled for removal warn for at least one minor release before removal, unless a major release explicitly documents a breaking simplification in `NEWS.md`.
- **Saved models (`bn_model`):** Frozen models record their `bridgenorm` version and a digest checked by `bn_apply()` and `bn_extend()`. Models saved within the same major version (`2.x`) remain compatible; across major versions, refit from the bridge data with `bn_fit()`.
