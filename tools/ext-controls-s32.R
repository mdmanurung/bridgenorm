# Purpose: S3.2 real-data negative control (within-batch pseudo-batch split) and positive control
#          (stimulated vs unstimulated contrast survival) on Zenodo 10.5281/zenodo.15388817.
# Run:     EXT_CELLS_FILE=<path/to/ext_spectral_cells.rds> Rscript tools/ext-controls-s32.R
# Inputs:  EXT_CELLS_FILE  prepared tibble from tools/ext-spectral-prep.R
# Outputs: tools/sim-v2.1/ext_s32_negative.csv  per-marker median abs shift on pseudo-batches (null)
#          tools/sim-v2.1/ext_s32_positive.csv  per-marker stim-vs-unstim contrast before and after correction

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# Knobs ------------------------------------------------------------------------
CELLS_FILE <- Sys.getenv(
  "EXT_CELLS_FILE",
  "prepared/ext_spectral_cells.rds"
)
OUT_DIR <- "tools/sim-v2.1"
MAX_CELLS_FILE <- 3000L
SEED <- 2026L

if (requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
} else {
  library(bridgenorm)
}

stopifnot("prepared Zenodo RDS exists" = file.exists(CELLS_FILE))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cells <- readRDS(CELLS_FILE)
meta_cols <- c("sample_id", "batch", "reference_id", "aliquot")
markers <- setdiff(names(cells), meta_cols)
cof <- attr(cells, "cofactor")
if (is.null(cof) || !is.numeric(cof)) {
  cof <- 2400
}

set.seed(SEED)

# Negative control: split one real batch into 4 pseudo-batches -----------------
b0 <- sort(unique(cells$batch))[1]
sub_neg <- cells |>
  filter(.data$batch == b0, .data$reference_id %in% c("tcu1", "tcu2")) |>
  mutate(
    pseudo_batch = paste0("pseudo", sample(1:4, n(), replace = TRUE)),
    is_bridge = .data$reference_id == "tcu1",
    sample_id = paste0(
      .data$pseudo_batch,
      "_",
      ifelse(.data$is_bridge, "ref", "study")
    ),
    batch = .data$pseudo_batch,
    reference_id = ifelse(.data$is_bridge, "R1", NA_character_),
    aliquot = ifelse(.data$is_bridge, "a1", NA_character_)
  ) |>
  select(all_of(c(meta_cols, markers)))

# Cap cells per pseudo-sample for deterministic speed
sub_neg <- sub_neg |>
  group_by(.data$sample_id) |>
  slice_sample(n = MAX_CELLS_FILE) |>
  ungroup()

cols <- bn_columns(aliquot = "aliquot")
m_neg <- suppressWarnings(bn_fit(
  sub_neg,
  markers = markers,
  anchor = "pseudo1",
  transform = list(name = "asinh", cofactor = cof),
  cluster_markers = markers,
  grid = c(4, 4),
  seed = SEED,
  columns = cols,
  control = bn_control(rlen = 40)
))
r_neg <- suppressWarnings(suppressMessages(bn_apply(
  m_neg,
  sub_neg,
  align = "none"
)))
st_neg <- is.na(sub_neg$reference_id)
neg_tbl <- tibble(
  marker = sprintf("M%02d", seq_along(markers)),
  median_abs_shift = vapply(
    markers,
    \(mk) {
      stats::median(
        abs(r_neg$x[[mk]][st_neg] - sub_neg[[mk]][st_neg]),
        na.rm = TRUE
      )
    },
    numeric(1)
  ),
  p95_abs_shift = vapply(
    markers,
    \(mk) {
      unname(stats::quantile(
        abs(r_neg$x[[mk]][st_neg] - sub_neg[[mk]][st_neg]),
        0.95,
        na.rm = TRUE
      ))
    },
    numeric(1)
  )
)
utils::write.csv(
  neg_tbl,
  file.path(OUT_DIR, "ext_s32_negative.csv"),
  row.names = FALSE
)

# Positive control: stim (tcs3/tcs4) vs unstim (tcu2) across 6 real batches ----
b6 <- sort(unique(cells$batch))[seq_len(min(6L, length(unique(cells$batch))))]
sub_pos <- cells |>
  filter(.data$batch %in% b6) |>
  group_by(.data$sample_id) |>
  slice_sample(n = MAX_CELLS_FILE) |>
  ungroup() |>
  mutate(
    condition = ifelse(
      .data$reference_id %in% c("tcs3", "tcs4"),
      "stim",
      "unstim"
    ),
    is_bridge = .data$reference_id == "tcu1",
    reference_id = ifelse(.data$is_bridge, "R1", NA_character_),
    aliquot = ifelse(.data$is_bridge, "a1", NA_character_)
  )

m_pos <- suppressWarnings(bn_fit(
  sub_pos,
  markers = markers,
  anchor = b6[1],
  transform = list(name = "asinh", cofactor = cof),
  cluster_markers = markers,
  grid = c(4, 4),
  seed = SEED,
  columns = cols,
  control = bn_control(rlen = 40)
))
r_pos <- suppressWarnings(suppressMessages(bn_apply(
  m_pos,
  sub_pos,
  align = "none"
)))
st_pos <- is.na(sub_pos$reference_id)
stim_i <- st_pos & sub_pos$condition == "stim"
unstim_i <- st_pos & sub_pos$condition == "unstim"
pos_tbl <- tibble(
  marker = sprintf("M%02d", seq_along(markers)),
  delta_raw = vapply(
    markers,
    \(mk) {
      stats::median(sub_pos[[mk]][stim_i], na.rm = TRUE) -
        stats::median(sub_pos[[mk]][unstim_i], na.rm = TRUE)
    },
    numeric(1)
  ),
  delta_corrected = vapply(
    markers,
    \(mk) {
      stats::median(r_pos$x[[mk]][stim_i], na.rm = TRUE) -
        stats::median(r_pos$x[[mk]][unstim_i], na.rm = TRUE)
    },
    numeric(1)
  )
) |>
  mutate(abs_diff = abs(.data$delta_corrected - .data$delta_raw))
utils::write.csv(
  pos_tbl,
  file.path(OUT_DIR, "ext_s32_positive.csv"),
  row.names = FALSE
)

cat(sprintf(
  "S3.2 Negative control (median across markers): median_abs_shift = %.4f, p95 = %.4f\n",
  stats::median(neg_tbl$median_abs_shift),
  stats::median(neg_tbl$p95_abs_shift)
))
cat(sprintf(
  "S3.2 Positive control (stim vs unstim): r = %.4f, median abs diff = %.4f\n",
  stats::cor(pos_tbl$delta_raw, pos_tbl$delta_corrected),
  stats::median(pos_tbl$abs_diff)
))
