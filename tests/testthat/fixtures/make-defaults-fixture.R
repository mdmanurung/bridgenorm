# Purpose: store the output of bn_fit(), bn_apply() and bn_extend() with default settings, so a test can check
#          that later changes leave the defaults bitwise identical.
# Run:     Rscript tests/testthat/fixtures/make-defaults-fixture.R   (from the package root, with bridgenorm
#          installed from the commit to be pinned; the stored file was made from main at 4de9dd2)
# Inputs:  inst/extdata/bn-toy.csv; the test helpers helper-cells.R, helper-guards.R, helper-sim.R
# Outputs: tests/testthat/fixtures/defaults_main.rds
#          toy and guard: corrected cells (x), actions, nodes and the fitted parts of the model;
#          extended: the quantile tables of bn_extend() and the corrected cells of the late batch.

suppressPackageStartupMessages(library(bridgenorm))
# Test helpers call internal functions, so source them into an environment that sees the package.
env <- new.env(parent = asNamespace("bridgenorm"))
for (f in c("helper-cells.R", "helper-guards.R", "helper-sim.R")) {
  sys.source(file.path("tests/testthat", f), envir = env)
}

# Parts of a model that carry the estimates. The test ignores the time stamps and the software versions.
MODEL_PARTS <- c(
  "settings",
  "markers",
  "transform",
  "anchor",
  "pass1",
  "pass2",
  "quantiles",
  "target_curve"
)
keep <- \(res) list(x = res$x, actions = res$actions, nodes = res$nodes)

# Toy data of the one-page vignette, default control.
toy <- tibble::as_tibble(utils::read.csv("inst/extdata/bn-toy.csv"))
toy_model <- bn_fit(
  toy,
  markers = c("Lin", "M"),
  anchor = "b1",
  transform = list(name = "asinh", cofactor = 5),
  cluster_markers = "Lin",
  grid = c(2, 2),
  seed = 1,
  columns = bn_columns(aliquot = "aliquot")
)
toy_res <- bn_apply(toy_model, toy)

# Three batches with a study sample each, default control except the small grid and training draw.
guard <- env$guard_sim()
guard_model <- env$guard_fit(guard)
guard_res <- suppressMessages(env$apply_cells(
  guard_model,
  guard$x,
  guard$samples,
  rep("T", nrow(guard$x))
))

# A late batch: fit on b1 and b2, extend with b3, correct b3.
e <- env$extend_setup()
ext <- env$extend_cells(e$model, e$x, e$samples, e$pop)
ext_res <- suppressMessages(env$apply_cells(ext, e$x, e$samples, e$pop))

saveRDS(
  list(
    toy = c(keep(toy_res), list(model = toy_model[MODEL_PARTS])),
    guard = c(keep(guard_res), list(model = guard_model[MODEL_PARTS])),
    extended = c(keep(ext_res), list(model = ext[MODEL_PARTS])),
    bridgenorm = as.character(packageVersion("bridgenorm"))
  ),
  "tests/testthat/fixtures/defaults_main.rds",
  version = 3
)
