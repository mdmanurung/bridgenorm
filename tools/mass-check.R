# Purpose: Mass cytometry check of bridgenorm against CytoNorm and cyCombine on control samples measured on several
#          plates. Train on one control replicate per plate (the bridge, Control_1), score the other control
#          (Control_2, held out of every fit) by the earth mover's distance (EMD) between plates. Arms:
#          uncorrected, bridgenorm defaults, CytoNorm defaults (15x15 grid), CytoNorm 8x8, cyCombine defaults, and the
#          sensitivity arm bridgenorm_min_cells5 (bn_control(min_cells = 5)).
#          Run on the six control files shipped with CytoNorm (3 plates, 1000 cells each) this is a SMOKE TEST,
#          not a validation: Control_1 and Control_2 are two volunteers, and n is 3 plates.
#          The planned validation set, FlowRepository FR-FCM-Z247 (10 plates), was not reachable unattended:
#          the site needs a reCAPTCHA and its certificate had expired. Point DATA_DIR at those files to run it.
# Run:     srun -n1 -c4 --mem=16G -t 60 Rscript tools/mass-check.R <data_dir> <out_dir>
#          (package root; needs bridgenorm, CytoNorm, cyCombine, flowCore, ggplot2; out_dir must not exist)
# Inputs:  <data_dir>/*_Control_1.fcs, *_Control_2.fcs: one pair per plate, plate id = "PTLG" + digits in the file
#          name. Source: github.com/saeyslab/CytoNorm, inst/extdata (GPL >= 2); original data FR-FCM-Z247.
# Outputs (<out_dir>):
#   scores.csv       seed, arm, plate, emd (held-out Control_2 of that plate: mean EMD to the other plates'
#                    Control_2, 99 quantiles, median over channels), emd_worst (worst plate pair, same recipe as
#                    tools/sim-compare.R), n_cells
#   paired.csv       arm, n_lower, n_pairs: pairs (seed x plate) where the arm has lower emd than uncorrected
#   mass-smoke.png   emd per plate and arm, seeds as points
#   settings.csv     setting, value (package versions; no sessionInfo, which would carry local paths)

suppressPackageStartupMessages({
  library(bridgenorm)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(forcats)
  library(ggplot2)
})

# Parameters -------------------------------------------------------------------
COFACTOR <- 5 # asinh cofactor for mass cytometry (CytoNorm's cytofTransform; common for CyTOF)
SEEDS <- 473:475 # SOM seeds (bridgenorm, CytoNorm FlowSOM, cyCombine); 473 is the bridgenorm evaluation default
# Channels to correct and to cluster on: the 37 channels of the CytoNorm README example (column positions in the
# FCS files), the precedent for this data. Kept as positions so no marker names appear in this file.
CHANNEL_COLUMNS <- c(
  48,
  46,
  43,
  45,
  20,
  16,
  21,
  19,
  22,
  50,
  47,
  40,
  44,
  33,
  17,
  11,
  18,
  51,
  14,
  23,
  32,
  10,
  49,
  27,
  24,
  31,
  42,
  37,
  39,
  34,
  41,
  26,
  30,
  28,
  29,
  25,
  35
)
GRID_BN <- c(8, 8) # bridgenorm and cyCombine map (8 x 8 is the shared grid of tools/sim-compare.R)
GRID_CYN <- list(CytoNorm_default = c(15, 15), CytoNorm_8x8 = c(8, 8)) # package default, and the shared grid
CYN_RETRIES <- 6 # CytoNorm.normalize sometimes returns uninitialised rows (see tools/sim-compare.R); repeat
QUANTILES <- seq(0.01, 0.99, by = 0.01) # 99 quantiles, as tools/sim-compare.R

args <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- args[[1]]
OUT_DIR <- args[[2]]
stopifnot("out_dir is new" = !dir.exists(OUT_DIR))
dir.create(OUT_DIR, recursive = TRUE)

# Read the files ---------------------------------------------------------------
# One row per cell on the asinh scale; replicate 1 is the bridge (reference_id "ctrl1"), replicate 2 is held out.
files <- tibble(
  path = list.files(
    DATA_DIR,
    pattern = "_Control_[12]\\.fcs$",
    full.names = TRUE
  )
) |>
  mutate(
    batch = sub(".*(PTLG[0-9]+).*", "\\1", basename(path)),
    replicate = sub(".*_Control_([12])\\.fcs$", "\\1", path),
    sample_id = paste0(batch, "_ctrl", replicate)
  )
first <- flowCore::read.FCS(files$path[[1]], truncate_max_range = FALSE)
CHANNELS <- flowCore::colnames(first)[CHANNEL_COLUMNS]

cells <- files |>
  mutate(
    # asinh scale: bridgenorm, CytoNorm and cyCombine all get this table
    fcs = map(path, \(p) {
      as_tibble(asinh(
        flowCore::exprs(flowCore::read.FCS(p, truncate_max_range = FALSE))[,
          CHANNELS
        ] /
          COFACTOR
      ))
    })
  ) |>
  select(-path) |>
  unnest(fcs) |>
  mutate(reference_id = if_else(replicate == "1", "ctrl1", NA_character_))
cells$cell_id <- seq_len(nrow(cells))
stopifnot("every plate has both replicates" = all(table(files$batch) == 2))
plates <- sort(unique(files$batch))
x_asinh <- as.matrix(cells[CHANNELS])
is_bridge <- cells$replicate == "1"
is_held <- !is_bridge

# Arms -------------------------------------------------------------------------
# Every arm returns a cell x channel matrix on the asinh scale in the row order of `cells`.
# bridgenorm and CytoNorm fit on the bridge cells only; cyCombine corrects all cells together (no apply step).
run_arms <- function(seed) {
  fit_cells <- cells[
    is_bridge,
    c("sample_id", "batch", "reference_id", CHANNELS)
  ]
  model <- bn_fit(
    fit_cells,
    markers = CHANNELS,
    anchor = plates[[1]],
    transform = list(name = "asinh", cofactor = COFACTOR),
    cluster_markers = CHANNELS,
    grid = GRID_BN,
    seed = seed
  )
  out <- list(
    uncorrected = x_asinh,
    bridgenorm = as.matrix(bn_apply(
      model,
      cells[c("sample_id", "batch", "reference_id", CHANNELS)]
    )$x[CHANNELS])
  )
  # Sensitivity arm, not a recommendation: min_cells 5 (default 50) lets nodes with about 16 bridge cells keep
  # their own correction at 1000 cells per file; real designs have far more cells.
  model_min5 <- bn_fit(
    fit_cells,
    markers = CHANNELS,
    anchor = plates[[1]],
    transform = list(name = "asinh", cofactor = COFACTOR),
    cluster_markers = CHANNELS,
    grid = GRID_BN,
    seed = seed,
    control = bn_control(min_cells = 5)
  )
  out$bridgenorm_min_cells5 <- as.matrix(bn_apply(
    model_min5,
    cells[c("sample_id", "batch", "reference_id", CHANNELS)]
  )$x[CHANNELS])

  # CytoNorm: one flowFrame per file; a fresh folder per run (CytoNorm.train() reuses a model in outputDir).
  to_fs <- function(ids) {
    flowCore::flowSet(lapply(setNames(ids, ids), \(id) {
      flowCore::flowFrame(x_asinh[cells$sample_id == id, ])
    }))
  }
  fit_ids <- unique(cells$sample_id[is_bridge])
  all_ids <- unique(cells$sample_id)
  batch_of <- \(ids) files$batch[match(ids, files$sample_id)]
  for (arm in names(GRID_CYN)) {
    out_dir <- tempfile("cytonorm_")
    cyn <- CytoNorm::CytoNorm.train(
      files = to_fs(fit_ids),
      labels = batch_of(fit_ids),
      channels = CHANNELS,
      transformList = NULL,
      outputDir = out_dir,
      FlowSOM.params = list(
        nCells = 1e6,
        xdim = GRID_CYN[[arm]][[1]],
        ydim = GRID_CYN[[arm]][[2]],
        nClus = 10,
        scale = FALSE
      ),
      normParams = list(nQ = 99, goal = "mean"),
      seed = seed
    )
    apply_once <- function() {
      normed <- CytoNorm::CytoNorm.normalize(
        cyn,
        files = to_fs(all_ids),
        labels = batch_of(all_ids),
        transformList = NULL,
        transformList.reverse = NULL,
        outputDir = out_dir,
        write = FALSE
      )
      res <- x_asinh
      for (k in seq_along(all_ids)) {
        res[cells$sample_id == all_ids[[k]], ] <- flowCore::exprs(normed[[k]])[,
          CHANNELS
        ]
      }
      res
    }
    # A result is clean if it is finite, under 1e3 and identical to a second apply; else repeat.
    for (attempt in 0:CYN_RETRIES) {
      res <- apply_once()
      if (
        all(is.finite(res)) &&
          max(abs(res)) < 1e3 &&
          identical(res, apply_once())
      ) {
        break
      }
    }
    stopifnot(
      "CytoNorm apply is clean within the retries" = all(is.finite(res)) &&
        max(abs(res)) < 1e3
    )
    out[[arm]] <- res
  }

  # cyCombine defaults (no covariate, no anchor): all cells of all plates, 8 x 8 map.
  cyc_input <- data.frame(
    x_asinh,
    batch = cells$batch,
    sample = cells$sample_id,
    id = cells$cell_id
  )
  colnames(cyc_input)[seq_along(CHANNELS)] <- CHANNELS
  cyc <- cyCombine::batch_correct(
    cyc_input,
    markers = CHANNELS,
    xdim = GRID_BN[[1]],
    ydim = GRID_BN[[2]],
    seed = seed
  )
  out$cyCombine <- as.matrix(cyc[match(cells$cell_id, cyc$id), CHANNELS])
  out
}

# Score ------------------------------------------------------------------------
# EMD of two cell sets for one channel: mean absolute difference of 99 quantiles (NA cells dropped).
emd_one <- \(a, b) {
  mean(abs(
    quantile(a, QUANTILES, names = FALSE, na.rm = TRUE) -
      quantile(b, QUANTILES, names = FALSE, na.rm = TRUE)
  ))
}
# Held-out table: for each pair of plates, median over channels of the EMD between their Control_2 cells.
score_arm <- function(m) {
  held <- split(seq_len(nrow(m))[is_held], cells$batch[is_held])
  pair_emd <- combn(plates, 2, simplify = FALSE) |>
    map(\(pr) {
      per_channel <- map_dbl(CHANNELS, \(ch) {
        emd_one(m[held[[pr[[1]]]], ch], m[held[[pr[[2]]]], ch])
      })
      tibble(a = pr[[1]], b = pr[[2]], emd = median(per_channel))
    }) |>
    list_rbind()
  per_plate <- map(plates, \(p) {
    tibble(
      plate = p,
      emd = mean(pair_emd$emd[pair_emd$a == p | pair_emd$b == p])
    )
  }) |>
    list_rbind()
  per_plate |>
    mutate(emd_worst = max(pair_emd$emd), n_cells = lengths(held[plate]))
}

set.seed(473)
scores <- map(SEEDS, \(s) {
  arms <- run_arms(s)
  map(arms, score_arm) |>
    list_rbind(names_to = "arm") |>
    mutate(seed = s, .before = 1)
}) |>
  list_rbind()
arm_levels <- c(
  "uncorrected",
  "bridgenorm",
  "bridgenorm_min_cells5",
  "CytoNorm_default",
  "CytoNorm_8x8",
  "cyCombine"
)
scores <- scores |>
  mutate(arm = fct(arm, levels = arm_levels))
write.csv(scores, file.path(OUT_DIR, "scores.csv"), row.names = FALSE)

# Paired counts ----------------------------------------------------------------
# Pairs are seed x plate; "lower" means a lower emd than uncorrected on the same plate and seed.
paired <- scores |>
  pivot_wider(names_from = arm, values_from = emd, id_cols = c(seed, plate)) |>
  pivot_longer(
    -c(seed, plate, uncorrected),
    names_to = "arm",
    values_to = "emd"
  ) |>
  summarise(n_lower = sum(emd < uncorrected), n_pairs = n(), .by = arm)
write.csv(paired, file.path(OUT_DIR, "paired.csv"), row.names = FALSE)

# Figure -----------------------------------------------------------------------
# Plates are the replicates; the three seeds are points per plate, the tick is their mean.
plot_data <- scores |>
  mutate(arm = fct(as.character(arm), levels = arm_levels))
p <- ggplot(plot_data, aes(arm, emd)) +
  geom_point(
    aes(colour = plate),
    position = position_jitter(width = 0.12, height = 0, seed = 473),
    size = 1.6
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.5,
    linewidth = 0.3,
    colour = "black"
  ) +
  scale_x_discrete(
    labels = c(bridgenorm_min_cells5 = "bridgenorm,\nmin_cells 5 (sensitivity)")
  ) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(
    x = NULL,
    y = "Held-out EMD between plates",
    colour = "Plate",
    title = "Smoke test: 3 plates, 1000 cells per file, 3 SOM seeds"
  ) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(
  file.path(OUT_DIR, "mass-smoke.png"),
  p,
  width = 5.5,
  height = 3.6,
  dpi = 150
)

# Settings ---------------------------------------------------------------------
settings <- tibble(
  setting = c(
    "cofactor",
    "seeds",
    "n_plates",
    "n_channels",
    "bridgenorm",
    "CytoNorm",
    "cyCombine"
  ),
  value = c(
    COFACTOR,
    paste(SEEDS, collapse = " "),
    length(plates),
    length(CHANNELS),
    as.character(packageVersion("bridgenorm")),
    as.character(packageVersion("CytoNorm")),
    as.character(packageVersion("cyCombine"))
  )
)
write.csv(settings, file.path(OUT_DIR, "settings.csv"), row.names = FALSE)
