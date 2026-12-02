# Purpose: Peak memory and run time of bn_apply() on simulated cells, for the memory number in README.md.
#          4 batches with one bridge sample each (5,000 cells) and one study sample each (n_cells / 4), 10 markers,
#          four cell states, an 8x8 grid on all markers.
# Run:     /usr/bin/time -v Rscript tools/bench-apply-memory.R <installed|dev> <n_cells>
#          "installed" uses the installed bridgenorm; "dev" loads this source tree. Peak memory is the
#          "Maximum resident set size" line of /usr/bin/time.
# Outputs: one RESULT line on stdout: max_used_Mb (R's gc), seconds, and a checksum of the corrected M3.

args <- commandArgs(trailingOnly = TRUE)
if (args[[1]] == "dev") {
  pkgload::load_all(".", quiet = TRUE)
} else {
  library(bridgenorm)
}
n <- as.integer(args[[2]])
set.seed(1)
batches <- paste0("b", 1:4)
samples <- data.frame(
  sample_id = c(paste0("r", 1:4), paste0("s", 1:4)),
  batch = rep(batches, 2),
  reference_id = c(rep("donor", 4), rep(NA, 4))
)
make <- function(ids, n_each) {
  do.call(
    rbind,
    lapply(ids, \(id) {
      b <- samples$batch[samples$sample_id == id]
      k <- sample(1:4, n_each, replace = TRUE)
      m <- matrix(
        rnorm(n_each * 10, rep(k, 10), 0.4),
        n_each,
        10,
        dimnames = list(NULL, paste0("M", 1:10))
      )
      m <- m + match(b, batches) * 0.1
      data.frame(
        sample_id = id,
        batch = b,
        reference_id = samples$reference_id[samples$sample_id == id],
        m
      )
    })
  )
}
ref <- make(paste0("r", 1:4), 5000)
model <- bn_fit(
  ref,
  markers = paste0("M", 1:10),
  anchor = "b1",
  transform = list(name = "asinh", cofactor = 5),
  cluster_markers = paste0("M", 1:10),
  grid = c(8, 8),
  seed = 1
)
x <- make(paste0("s", 1:4), n %/% 4)
gc(reset = TRUE)
t0 <- Sys.time()
res <- suppressMessages(bn_apply(model, x))
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
g <- gc()
cat(sprintf(
  "RESULT %s n=%d max_used_Mb=%.0f seconds=%.1f checksum=%.10f\n",
  args[[1]],
  nrow(x),
  sum(g[, ncol(g)]),
  el,
  sum(res$x$M3)
))
