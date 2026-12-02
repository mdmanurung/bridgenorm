# Purpose: Prepare the public spectral flow data set (Zenodo 10.5281/zenodo.15388817, CC-BY-4.0) as one
#          bridgenorm cell table. 72 unmixed FCS files = 18 batches x 4 technical controls (tcu1, tcu2,
#          tcs3, tcs4). Each control is a bridge sample (reference_id = control id); there are no study
#          samples. The prep reads every file, keeps the markers present in all files, applies asinh,
#          caps the cells per file and saves one table. It runs no evaluation.
# Run:     srun -n1 -c4 --mem=32G -t 60 Rscript tools/ext-spectral-prep.R
#          Download first (see tools/README.md). Needs flowCore, tidyverse.
# Inputs:  RAW_DIR/*.fcs    the 72 FCS files from the Zenodo record
#          RAW_DIR/Table_2.csv    file, batch, control, sample_id (used to check the file list)
# Outputs: OUT_FILE    tibble: sample_id, batch, reference_id, aliquot (NA), one asinh column per shared
#                      marker. Attributes: cofactor, cap, file_counts (events per file before the cap).

# Knobs ---------------------------------------------------------------------
RAW_DIR <- "/exports/para-lipg-hpc/mdmanurung/tmp_bn/ext_zenodo/raw"
OUT_FILE <- "/exports/para-lipg-hpc/mdmanurung/tmp_bn/ext_zenodo/prepared/ext_spectral_cells.rds"
# The audit example (6000) squeezes the negative populations of these files into one spike. The
# detector range is 22 bit (4,194,304), 16 times the 262,144 range of conventional cytometers, whose
# usual cofactor is 150 (CATALYST, Nowicka et al. 2017, doi:10.12688/f1000research.11622.2): 150 * 16 = 2400.
# The raw negative spread is 450-1500 per marker, so 2400 keeps it near 0.3 asinh units.
COFACTOR <- 2400
CAP_FRACTION <- 0.75 # cap = the largest value that keeps this share of files at or above it (decision RC1 rule)
SEED <- 473 # per-file seed = SEED + file index (RC1 precedent)
# Two spellings of one marker in different batches; the file's own marker label is used otherwise.
MARKER_ALIASES <- c(PFN = "Perforin", HLADR = "HLA-DR")

# Setup ---------------------------------------------------------------------
suppressPackageStartupMessages({
  library(flowCore)
  library(tidyverse)
})
stopifnot("output file already exists" = !file.exists(OUT_FILE))
dir.create(dirname(OUT_FILE), recursive = TRUE, showWarnings = FALSE)

# Sample sheet --------------------------------------------------------------
# File name is B<nn>_<control>_<gate>.fcs; batch and control come from Table_2.csv
sheet <- read_csv(file.path(RAW_DIR, "Table_2.csv"), show_col_types = FALSE) |>
  mutate(
    batch = str_replace(file, "^(B\\d+)_.*$", "\\1"),
    sample_id = str_c(batch, "_", control)
  ) |>
  arrange(file)
fcs_files <- sort(list.files(RAW_DIR, pattern = "\\.fcs$"))
stopifnot("FCS files match Table_2 files" = identical(fcs_files, sheet$file))

# Events per file and the cap -----------------------------------------------
sheet <- sheet |>
  mutate(
    n_events = map_int(file, \(f) {
      as.integer(keyword(
        read.FCS(file.path(RAW_DIR, f), which.lines = 1),
        "$TOT"
      )[[1]])
    })
  )
# Files below the cap keep all their events
CAP <- sort(sheet$n_events, decreasing = TRUE)[ceiling(
  CAP_FRACTION * nrow(sheet)
)]

# Read, name markers, transform, subsample ----------------------------------
# truncate_max_range = FALSE: the fluorescence $PnR is 1e5 but the data reach 5e5
read_one <- function(i) {
  ff <- read.FCS(
    file.path(RAW_DIR, sheet$file[[i]]),
    truncate_max_range = FALSE
  )
  par <- pData(parameters(ff))
  x <- exprs(ff)[, !is.na(par$desc), drop = FALSE] # channels with a marker label; scatter, AF and time have none
  lab <- par$desc[!is.na(par$desc)]
  colnames(x) <- coalesce(unname(MARKER_ALIASES[lab]), lab)
  set.seed(SEED + i)
  keep <- sort(sample.int(nrow(x), min(nrow(x), CAP)))
  tibble(
    sample_id = sheet$sample_id[[i]],
    batch = sheet$batch[[i]],
    reference_id = sheet$control[[i]],
    aliquot = NA_character_,
    as_tibble(asinh(x[keep, , drop = FALSE] / COFACTOR))
  )
}
cells <- map(seq_len(nrow(sheet)), read_one)

# Markers present in every file ---------------------------------------------
shared <- reduce(
  map(cells, \(d) {
    setdiff(names(d), c("sample_id", "batch", "reference_id", "aliquot"))
  }),
  intersect
)
cells <- cells |>
  map(\(d) {
    select(d, sample_id, batch, reference_id, aliquot, all_of(sort(shared)))
  }) |>
  list_rbind()
attr(cells, "cofactor") <- COFACTOR
attr(cells, "cap") <- CAP
attr(cells, "file_counts") <- select(sheet, file, n_events)
saveRDS(cells, OUT_FILE)

# Report --------------------------------------------------------------------
cat(
  "cells:",
  nrow(cells),
  " columns:",
  ncol(cells),
  " files:",
  n_distinct(cells$sample_id),
  "\n"
)
cat(
  "cap:",
  CAP,
  " files below cap (kept whole):",
  sum(sheet$n_events < CAP),
  " files dropped: 0\n"
)
cat("shared markers (", length(shared), "):", sort(shared), "\n", sep = " ")
print(
  count(cells, sample_id) |>
    summarise(min = min(n), median = median(n), max = max(n))
)
writeLines(
  capture.output(sessionInfo()),
  str_replace(OUT_FILE, "\\.rds$", "_sessionInfo.txt")
)
