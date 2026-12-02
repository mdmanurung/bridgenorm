# Purpose: Time and peak memory of one correction run on simulated cells, for the scale table in the
#          compare article. 15 batches, 24 markers, four cell states, one bridge sample per batch
#          (5,000 cells) and one study sample per batch (n_cells / 15). The cells go straight into
#          preallocated columns, one sample at a time, so the generator adds no copy of the table.
#          bridgenorm: bn_fit() on the bridge cells, then bn_apply() on study + bridge cells (study + 75,000);
#                      the script passes transform asinh, cofactor 5. seconds = bn_fit() + bn_apply().
#          CytoNorm:   CytoNorm.train() on the bridge cells, then CytoNorm.normalize() on the study cells; no
#                      transform. seconds also includes building the flowSets from the table.
#          cyCombine:  batch_correct() on study + bridge cells together (no apply step); no transform.
#                      seconds also includes copying the table into the data.frame it needs.
#          For all tools t0 starts before those conversions, and they are not subtracted.
# Run:     tools/bench-scale.sh <tool> <n_cells> <runs> <outfile.csv>   (wraps this file in /usr/bin/time -v)
#          or: Rscript tools/bench-memory.R <bridgenorm|CytoNorm|cyCombine> <n_cells> <run> [dev]
#          "dev" loads this source tree; otherwise the installed bridgenorm is used.
# Outputs: one RESULT line on stdout: tool, cells, run, seconds of the correction, the process peak after the
#          input table exists (VmHWM, GB), and a checksum of the corrected values.

args <- commandArgs(trailingOnly = TRUE)
TOOL <- args[[1]]
N_CELLS <- as.numeric(args[[2]])
RUN <- as.integer(args[[3]])
N_BATCHES <- 15
N_MARKERS <- 24 # the cluster markers are all of them
BRIDGE_CELLS <- 5000
GRID <- c(8, 8) # as in vignettes/compare-data/settings.csv; CytoNorm and cyCombine get the same map
MARKERS <- paste0("M", 1:N_MARKERS)
SEED <- 1000 + RUN # one seed per run; the three runs differ in cell values and SOM seed

if (length(args) >= 4 && args[[4]] == "dev") {
  pkgload::load_all(".", quiet = TRUE)
} else if (TOOL == "bridgenorm") {
  library(bridgenorm)
}

# Cells ------------------------------------------------------------------------
# A column is a numeric vector of length n; each sample fills its own rows in place.
set.seed(SEED)
batches <- paste0("b", 1:N_BATCHES)
n_study <- round(N_CELLS / N_BATCHES)
sample_ids <- c(paste0("r", 1:N_BATCHES), paste0("s", 1:N_BATCHES))
sample_batch <- rep(batches, 2)
sample_n <- rep(c(BRIDGE_CELLS, n_study), each = N_BATCHES)
n_total <- sum(sample_n)
cols <- replicate(N_MARKERS, numeric(n_total), simplify = FALSE) |>
  setNames(MARKERS)
last <- cumsum(sample_n)
first <- last - sample_n + 1
for (i in seq_along(sample_ids)) {
  rows <- first[[i]]:last[[i]]
  state <- sample.int(4, sample_n[[i]], replace = TRUE)
  shift <- match(sample_batch[[i]], batches) * 0.1
  for (m in MARKERS) {
    cols[[m]][rows] <- rnorm(sample_n[[i]], state, 0.4) + shift
  }
}
cells <- c(
  list(
    sample_id = rep(sample_ids, sample_n),
    batch = rep(sample_batch, sample_n),
    reference_id = rep(c(rep("donor", N_BATCHES), rep(NA, N_BATCHES)), sample_n)
  ),
  cols
)
rm(cols)
cells <- structure(cells, class = "data.frame", row.names = c(NA, -n_total))
is_bridge <- startsWith(cells$sample_id, "r")
peak_gb <- function() {
  status <- readLines("/proc/self/status")
  kb <- as.numeric(gsub("[^0-9]", "", status[startsWith(status, "VmHWM")]))
  kb / 1024^2
}
input_gb <- peak_gb()

# Correction -------------------------------------------------------------------
t0 <- Sys.time()
if (TOOL == "bridgenorm") {
  # bn_control() at its defaults
  model <- bn_fit(
    cells[is_bridge, ],
    markers = MARKERS,
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = MARKERS,
    grid = GRID,
    seed = SEED
  )
  res <- suppressMessages(bn_apply(model, cells))
  check <- sum(res$x$M3)
} else if (TOOL == "CytoNorm") {
  to_fs <- function(rows) {
    ids <- unique(cells$sample_id[rows])
    flowCore::flowSet(lapply(setNames(ids, ids), \(id) {
      flowCore::flowFrame(as.matrix(cells[cells$sample_id == id, MARKERS]))
    }))
  }
  out_dir <- tempfile("cytonorm_")
  # defaults of CytoNorm.train() except the grid (as in tools/sim-compare.R)
  cyn <- CytoNorm::CytoNorm.train(
    files = to_fs(is_bridge),
    labels = unique(cells$batch),
    channels = MARKERS,
    transformList = NULL,
    outputDir = out_dir,
    FlowSOM.params = list(
      xdim = GRID[[1]],
      ydim = GRID[[2]],
      nCells = 1e6,
      nClus = 10,
      scale = FALSE
    ),
    normParams = list(nQ = 99, goal = "mean"),
    seed = SEED
  )
  study_ids <- unique(cells$sample_id[!is_bridge])
  normed <- CytoNorm::CytoNorm.normalize(
    cyn,
    files = to_fs(!is_bridge),
    labels = batches,
    transformList = NULL,
    transformList.reverse = NULL,
    outputDir = out_dir,
    write = FALSE
  )
  check <- sum(flowCore::exprs(normed[[1]])[, "M3"])
} else if (TOOL == "cyCombine") {
  cyc <- cyCombine::batch_correct(
    data.frame(
      cells[MARKERS],
      batch = cells$batch,
      sample = cells$sample_id,
      id = seq_len(n_total)
    ),
    markers = MARKERS,
    xdim = GRID[[1]],
    ydim = GRID[[2]],
    seed = SEED
  )
  check <- sum(cyc$M3, na.rm = TRUE)
} else {
  stop("tool must be bridgenorm, CytoNorm or cyCombine", call. = FALSE)
}
seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf(
  "RESULT tool=%s cells=%d run=%d seconds=%.1f input_peak_gb=%.2f checksum=%.6f\n",
  TOOL,
  n_total - N_BATCHES * BRIDGE_CELLS,
  RUN,
  seconds,
  input_gb,
  check
))
