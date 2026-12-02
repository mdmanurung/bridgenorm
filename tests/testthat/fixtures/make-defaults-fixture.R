# Purpose: store the output of bn_fit(), bn_apply() and bn_extend() with default settings, so a test can check
#          that later changes leave the defaults bitwise identical.
# Run:     Rscript tests/testthat/fixtures/make-defaults-fixture.R   (from the package root, with bridgenorm
#          installed from the commit to be pinned; the stored file was made from main at 4de9dd2)
# Inputs:  inst/extdata/bn-toy.csv; the test helpers helper-cells.R, helper-guards.R, helper-sim.R
# Outputs: tests/testthat/fixtures/defaults_main.rds
#          toy, guard, extended: corrected cells (x), actions, nodes, the whole model and its print line;
#          paired: a default paired fit of the toy data, its corrected cells, the whole model and print line.

suppressPackageStartupMessages(library(bridgenorm))
# Test helpers call internal functions, so source them into an environment that sees the package.
env <- new.env(parent = asNamespace("bridgenorm"))
for (f in c("helper-cells.R", "helper-guards.R", "helper-sim.R")) {
  sys.source(file.path("tests/testthat", f), envir = env)
}

# Everything of a model is stored, the digest and the refit settings included. The test drops only the fit time
# stamps. The digest holds the R and package version, so a version bump needs this file made again, from the
# commit that holds the reference behaviour.
keep <- \(res) list(x = res$x, actions = res$actions, nodes = res$nodes)
show <- \(m) capture.output(print(m))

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

# Paired baseline on the toy data.
paired_model <- bn_fit(
  toy,
  markers = c("Lin", "M"),
  anchor = "b1",
  transform = list(name = "asinh", cofactor = 5),
  method = "paired",
  columns = bn_columns(aliquot = "aliquot")
)
paired_res <- bn_apply(paired_model, toy)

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
    toy = c(keep(toy_res), list(model = toy_model, print = show(toy_model))),
    guard = c(
      keep(guard_res),
      list(model = guard_model, print = show(guard_model))
    ),
    extended = c(keep(ext_res), list(model = ext, print = show(ext))),
    paired = c(
      keep(paired_res),
      list(model = paired_model, print = show(paired_model))
    ),
    bridgenorm = as.character(packageVersion("bridgenorm"))
  ),
  "tests/testthat/fixtures/defaults_main.rds",
  version = 3
)
