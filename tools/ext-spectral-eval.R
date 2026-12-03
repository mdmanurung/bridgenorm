# Purpose: Evaluate batch correction on the prepared public spectral flow table (Zenodo
#          10.5281/zenodo.15388817; 18 batches x 4 technical controls tcu1, tcu2, tcs3, tcs4; made by
#          tools/ext-spectral-prep.R). Design, fixed before any run: 4-fold control rotation. In each fold
#          one control is the only bridge: every fit sees that control's files and nothing else, and it is the
#          reference donor. The other 3 controls are held out of every fit and scored. The anchor batch is the
#          first batch in the sorted batch labels. Score: held-out EMD, in the 99-quantile form of
#          tools/sim-compare.R (its function w1, read from that file, not copied), per marker, averaged over
#          the shared markers, for each held-out control and batch against the anchor batch's same control
#          (the anchor batch itself is not a pair). Lower is better; a win means lower in EVERY paired
#          replicate, so counts are written as k/n.
#          Arms (all pre-specified): uncorrected; bridgenorm (grid 8x8, SOM seed 473); bridgenorm_meta10
#          (meta_clusters = 10); bridgenorm_grid5 (5x5); bridgenorm_c043 (min_cells = 15, table_min_cells = 50,
#          shift_shrink_k = 100; no population labels); CytoNorm_default (15x15, nClus 10, nQ 99, goal mean);
#          CytoNorm_8x8; cyCombine. cyCombine has no fit and apply step: it corrects all cells once, so its
#          scores are in-sample (flag in_sample) and the same correction is scored in every fold.
#          A failed arm is recorded as NA with its message and counts as "not lower" in the paired counts; so
#          does an arm compared with a comparator that failed on that replicate (NA is never "lower").
#          Memory: the fit sees bridge rows only; correction and scoring run one batch at a time.
# Run:     From the package root, with the build under test installed (R_LIBS first):
#            sbatch tools/ext-spectral-eval.sh          (the full run; see tools/README.md)
#            Rscript tools/ext-spectral-eval.R
#          Needs bridgenorm, CytoNorm, cyCombine, tidyverse. Environment variables (no paths in this file):
#            EXT_CELLS_FILE  prepared table (default prepared/ext_spectral_cells.rds; the cofactor 6000
#                            sensitivity table is the same name with the suffix _cof6000)
#            EXT_OUT_DIR     fresh output folder (default tools/ext-v3, or tools/ext-v3-cof6000 for the _cof6000 table); must not exist
#            EXT_BATCHES     comma-separated batch labels to keep, whole batches only (default: all)
#            EXT_CELLS_PER_FILE  extra cap per file, for a smoke test (default 0: keep the prep's cap)
#            EXT_ARMS        comma-separated arm names to run (default: all)
# Inputs:  EXT_CELLS_FILE   tibble from tools/ext-spectral-prep.R: sample_id, batch, reference_id (the control),
#                           aliquot (NA), one asinh column per shared marker; attribute cofactor
# Outputs (EXT_OUT_DIR):
#   scores.csv          fold (the bridge control), arm, heldout_control, batch, emd, in_sample, message
#   paired_counts.csv   arm vs bridgenorm, CytoNorm_default and uncorrected: k lower of n, at the level
#                       "batch" (fold x held-out control x batch) and "fold_control" (EMD averaged over batches)
#   summary.csv         per arm and fold: n, failed, mean and median EMD
#   settings.csv        setting, value (seed, anchor, cofactor, package versions)
#   sessionInfo.txt

# Knobs ---------------------------------------------------------------------
CELLS_FILE <- Sys.getenv("EXT_CELLS_FILE", "prepared/ext_spectral_cells.rds")
# The cofactor 6000 table (name ending _cof6000.rds) gets its own sibling folder, so two runs cannot share one
OUT_DIR <- Sys.getenv(
  "EXT_OUT_DIR",
  paste0(
    "tools/ext-v3",
    sub(
      "_",
      "-",
      regmatches(
        CELLS_FILE,
        regexpr("_cof[0-9]+(?=\\.rds$)", CELLS_FILE, perl = TRUE)
      )
    )
  )
)
BATCHES_USE <- Sys.getenv("EXT_BATCHES", "")
CELLS_PER_FILE <- as.integer(Sys.getenv("EXT_CELLS_PER_FILE", "0"))
ARMS_USE <- Sys.getenv("EXT_ARMS", "")
SEED <- 473 # SOM seed of every arm; the package evaluation default
CONTROLS <- c("tcu1", "tcu2", "tcs3", "tcs4") # each is the bridge in one fold
GRID <- c(8, 8) # bridgenorm and CytoNorm_8x8 (the shared grid of tools/sim-compare.R)
GRID_COARSE <- c(5, 5) # bridgenorm_grid5
GRID_CYN_DEFAULT <- c(15, 15) # CytoNorm 2.0.10 default
CYN_RETRIES <- 6 # CytoNorm.normalize sometimes returns uninitialised rows (see tools/sim-compare.R)
SIM_COMPARE <- "tools/sim-compare.R" # source of the scoring function w1
REFERENCE_ARMS <- c("bridgenorm", "CytoNorm_default", "uncorrected") # paired-count comparators

# Setup ---------------------------------------------------------------------
suppressPackageStartupMessages({
  library(bridgenorm)
  library(tidyverse)
})
stopifnot("EXT_OUT_DIR must not exist" = !dir.exists(OUT_DIR))
dir.create(OUT_DIR, recursive = TRUE)
set.seed(SEED)

# w1: mean absolute difference of 99 quantiles, from the scoring code of tools/sim-compare.R. That file runs
# its own tasks when sourced, so only its w1 definition is evaluated.
sim_exprs <- parse(SIM_COMPARE)
is_w1 <- map_lgl(as.list(sim_exprs), \(e) {
  is.call(e) && identical(e[[1]], quote(`<-`)) && identical(e[[2]], quote(w1))
})
eval(sim_exprs[is_w1][[1]])

# Cells ---------------------------------------------------------------------
cells <- readRDS(CELLS_FILE)
COFACTOR <- attr(cells, "cofactor")
cells <- cells |>
  select(-aliquot) |>
  filter(
    batch %in% (if (BATCHES_USE == "") batch else str_split_1(BATCHES_USE, ","))
  )
if (CELLS_PER_FILE > 0) {
  cells <- filter(cells, sample.int(n()) <= CELLS_PER_FILE, .by = sample_id)
}
MARKERS <- setdiff(names(cells), c("sample_id", "batch", "reference_id"))
stopifnot(
  "every batch has each control once" = identical(
    distinct(cells, sample_id, batch, reference_id) |>
      count(batch, reference_id) |>
      pull(n) |>
      unique(),
    1L
  ) &&
    setequal(cells$reference_id, CONTROLS)
)
ANCHOR <- min(cells$batch) # first of the sorted batch labels
BATCHES <- setdiff(sort(unique(cells$batch)), ANCHOR)
rows_of <- split(seq_len(nrow(cells)), cells$sample_id) # row numbers per file
meta_cols <- c("sample_id", "batch", "reference_id")

# Arms ----------------------------------------------------------------------
# An arm is a function(fold, bridge_rows) that fits on the bridge rows and returns function(rows), which
# gives the corrected marker matrix for those rows of `cells` in the same order.
bn_arm <- function(grid, control = bn_control()) {
  function(fold, bridge_rows) {
    model <- bn_fit(
      cells[bridge_rows, c(meta_cols, MARKERS)],
      markers = MARKERS,
      anchor = ANCHOR,
      transform = list(name = "asinh", cofactor = COFACTOR),
      cluster_markers = MARKERS,
      grid = grid,
      seed = SEED,
      control = control
    )
    function(rows) {
      held <- cells[rows, c(meta_cols, MARKERS)] |>
        mutate(reference_id = NA_character_)
      as.matrix(bn_apply(model, held)$x[MARKERS])
    }
  }
}

# CytoNorm: one flowFrame per file; a fresh folder per fit (CytoNorm.train() reuses a model in outputDir).
to_fs <- function(rows_by_file) {
  flowCore::flowSet(map(rows_by_file, \(r) {
    flowCore::flowFrame(as.matrix(cells[r, MARKERS]))
  }))
}
cyn_arm <- function(grid) {
  function(fold, bridge_rows) {
    files <- split(bridge_rows, cells$sample_id[bridge_rows])
    out_dir <- tempfile("cytonorm_")
    cyn <- CytoNorm::CytoNorm.train(
      files = to_fs(files),
      labels = cells$batch[map_int(files, 1)],
      channels = MARKERS,
      transformList = NULL,
      outputDir = out_dir,
      FlowSOM.params = list(
        nCells = 1e6,
        xdim = grid[[1]],
        ydim = grid[[2]],
        nClus = 10,
        scale = FALSE
      ),
      normParams = list(nQ = 99, goal = "mean"),
      seed = SEED
    )
    function(rows) {
      by_file <- split(seq_along(rows), cells$sample_id[rows])
      files <- map(by_file, \(i) rows[i])
      apply_once <- function() {
        normed <- CytoNorm::CytoNorm.normalize(
          cyn,
          files = to_fs(files),
          labels = cells$batch[map_int(files, 1)],
          transformList = NULL,
          transformList.reverse = NULL,
          outputDir = out_dir,
          write = FALSE
        )
        res <- as.matrix(cells[rows, MARKERS])
        for (k in seq_along(files)) {
          res[by_file[[k]], ] <- flowCore::exprs(normed[[k]])[, MARKERS]
        }
        res
      }
      # A result is clean if it is finite, under 1e3 and identical to a second apply; else repeat.
      clean <- FALSE
      for (attempt in 0:CYN_RETRIES) {
        res <- apply_once()
        clean <- all(is.finite(res)) &&
          max(abs(res)) < 1e3 &&
          identical(res, apply_once())
        if (clean) break
      }
      stopifnot("CytoNorm apply is clean within the retries" = clean)
      res
    }
  }
}

# cyCombine corrects every cell at once, with defaults (no covariate, no anchor), an 8 x 8 map and the SOM
# seed. The correction is computed on first use and shared by all folds.
cyc_cache <- new.env()
cyc_arm <- function(fold, bridge_rows) {
  # A failure is cached too, so the later folds do not repeat a run that already failed
  if (is.null(cyc_cache$x)) {
    cyc_cache$x <- tryCatch(
      {
        cyc <- cyCombine::batch_correct(
          data.frame(
            cells[MARKERS],
            batch = cells$batch,
            sample = cells$sample_id,
            id = seq_len(nrow(cells)),
            check.names = FALSE # marker names such as HLA-DR stay as they are
          ),
          markers = MARKERS,
          xdim = GRID[[1]],
          ydim = GRID[[2]],
          seed = SEED
        )
        as.matrix(cyc[match(seq_len(nrow(cells)), cyc$id), MARKERS])
      },
      error = identity
    )
  }
  if (inherits(cyc_cache$x, "error")) {
    stop(conditionMessage(cyc_cache$x), call. = FALSE)
  }
  function(rows) cyc_cache$x[rows, , drop = FALSE]
}

arms <- list(
  uncorrected = \(fold, bridge_rows) \(rows) as.matrix(cells[rows, MARKERS]),
  bridgenorm = bn_arm(GRID),
  bridgenorm_meta10 = bn_arm(GRID, bn_control(meta_clusters = 10)),
  bridgenorm_grid5 = bn_arm(GRID_COARSE),
  bridgenorm_c043 = bn_arm(
    GRID,
    bn_control(min_cells = 15, table_min_cells = 50, shift_shrink_k = 100)
  ),
  CytoNorm_default = cyn_arm(GRID_CYN_DEFAULT),
  CytoNorm_8x8 = cyn_arm(GRID),
  cyCombine = cyc_arm
)
if (ARMS_USE != "") {
  stopifnot(
    "unknown name in EXT_ARMS" = all(
      str_split_1(ARMS_USE, ",") %in% names(arms)
    )
  )
  arms <- arms[str_split_1(ARMS_USE, ",")]
}

# Score one arm in one fold --------------------------------------------------
# Held-out files of a batch are corrected together; the anchor batch goes first and its corrected cells are
# kept as the reference. Each batch is scored and dropped, so only one batch of corrected cells is in memory.
held_controls <- \(which_fold) setdiff(CONTROLS, which_fold)
held_rows <- \(which_batch, which_fold) {
  rows_of[str_c(which_batch, "_", held_controls(which_fold))]
}
score_fold <- function(which_arm, which_fold) {
  tbl <- expand_grid(
    fold = which_fold,
    arm = which_arm,
    heldout_control = held_controls(which_fold),
    batch = BATCHES
  ) |>
    mutate(
      emd = NA_real_,
      in_sample = which_arm == "cyCombine",
      message = NA_character_
    )
  fail <- \(msg) mutate(tbl, message = msg)
  bridge_rows <- unlist(
    rows_of[str_c(unique(cells$batch), "_", which_fold)],
    use.names = FALSE
  )
  correct <- tryCatch(arms[[which_arm]](which_fold, bridge_rows), error = \(e) {
    conditionMessage(e)
  })
  if (is.character(correct)) {
    return(fail(str_c("fit failed: ", correct)))
  }
  corrected_by_control <- \(rows_list) {
    m <- correct(unlist(rows_list, use.names = FALSE))
    split(
      seq_len(nrow(m)),
      rep(held_controls(which_fold), lengths(rows_list))
    ) |>
      map(\(i) m[i, , drop = FALSE])
  }
  ref <- tryCatch(
    corrected_by_control(held_rows(ANCHOR, which_fold)),
    error = \(e) {
      conditionMessage(e)
    }
  )
  if (is.character(ref)) {
    return(fail(str_c("anchor apply failed: ", ref)))
  }
  for (b in BATCHES) {
    got <- tryCatch(
      corrected_by_control(held_rows(b, which_fold)),
      error = \(e) {
        conditionMessage(e)
      }
    )
    for (ctl in held_controls(which_fold)) {
      at <- tbl$batch == b & tbl$heldout_control == ctl
      if (is.character(got)) {
        tbl$message[at] <- str_c("apply failed: ", got)
      } else {
        tbl$emd[at] <- mean(map_dbl(MARKERS, \(m) {
          w1(got[[ctl]][, m], ref[[ctl]][, m])
        }))
      }
    }
  }
  tbl
}

# Run: one pass over folds for the fit and apply arms, cyCombine last (the heaviest; an out-of-memory kill
# there leaves the other scores on disk) ------------------------------------
run_arms <- \(arm_names) {
  expand_grid(which_fold = CONTROLS, which_arm = arm_names) |>
    pmap(\(which_fold, which_arm) {
      t0 <- Sys.time()
      res <- score_fold(which_arm, which_fold)
      cat(
        format(Sys.time()),
        which_fold,
        which_arm,
        "mean emd",
        mean(res$emd),
        "NA",
        sum(is.na(res$emd)),
        "of",
        nrow(res),
        "took",
        format(round(Sys.time() - t0, 1)),
        "\n"
      )
      res
    }) |>
    list_rbind()
}
scores <- run_arms(setdiff(names(arms), "cyCombine"))
scores <- mutate(scores, arm = fct(arm, levels = names(arms)))
write_csv(scores, file.path(OUT_DIR, "scores.csv"))
# Tables ----------------------------------------------------------------------
# Written once from the fit and apply arms and again with cyCombine, so a kill during cyCombine keeps them.
write_tables <- function(scores) {
  # Paired counts: k of n replicates in which an arm's EMD is lower than the comparator's. NA (a failed arm) is not lower.
  # The join is many-to-many on purpose: every arm meets every comparator on the same replicate.
  replicates <- list(
    batch = scores |> select(fold, heldout_control, batch, arm, emd, in_sample),
    fold_control = scores |>
      summarise(emd = mean(emd), .by = c(fold, heldout_control, arm, in_sample)) # NA if any batch failed
  )
  paired_counts <- imap(replicates, \(d, which_level) {
    keys <- intersect(c("fold", "heldout_control", "batch"), names(d))
    d |>
      filter(arm != "uncorrected") |>
      inner_join(
        d |>
          filter(arm %in% REFERENCE_ARMS) |>
          select(all_of(keys), versus = arm, emd_versus = emd),
        by = keys,
        relationship = "many-to-many"
      ) |>
      filter(arm != versus) |>
      summarise(
        k_lower = sum(emd < emd_versus, na.rm = TRUE),
        n = n(),
        n_unique = n_distinct(across(any_of(c("heldout_control", "batch")))),
        .by = c(arm, versus, in_sample)
      ) |>
      mutate(
        level = which_level,
        k_over_n = str_c(k_lower, "/", n),
        all_lower = k_lower == n,
        # uncorrected and cyCombine do not depend on the fold: their same (control, batch) value recurs in
        # every fold, so n counts it more than once; n_unique counts each (control, batch) once
        note = if_else(
          arm == "cyCombine" | versus == "uncorrected",
          "fold-independent arm in the pair: n repeats each (control, batch) across folds; see n_unique",
          NA_character_
        )
      )
  }) |>
    list_rbind() |>
    select(
      level,
      arm,
      versus,
      in_sample,
      k_lower,
      n,
      k_over_n,
      all_lower,
      n_unique,
      note
    ) |>
    arrange(level, arm, versus)
  write_csv(paired_counts, file.path(OUT_DIR, "paired_counts.csv"))

  # Summary --------------------------------------------------------------------
  summary_tbl <- bind_rows(scores, mutate(scores, fold = "all")) |>
    summarise(
      n = n(),
      n_failed = sum(is.na(emd)),
      mean_emd = mean(emd, na.rm = TRUE),
      median_emd = median(emd, na.rm = TRUE),
      .by = c(arm, fold, in_sample)
    ) |>
    arrange(arm, fold)
  write_csv(summary_tbl, file.path(OUT_DIR, "summary.csv"))

  # Settings and session -------------------------------------------------------
  settings <- tibble(
    setting = c(
      "cells_file",
      "cofactor",
      "seed",
      "anchor",
      "n_batches",
      "n_markers",
      "n_cells",
      "cells_per_file_extra_cap",
      "bridgenorm",
      "CytoNorm",
      "cyCombine"
    ),
    value = c(
      basename(CELLS_FILE),
      COFACTOR,
      SEED,
      ANCHOR,
      n_distinct(cells$batch),
      length(MARKERS),
      nrow(cells),
      CELLS_PER_FILE,
      as.character(packageVersion("bridgenorm")),
      as.character(packageVersion("CytoNorm")),
      as.character(packageVersion("cyCombine"))
    )
  )
  write_csv(settings, file.path(OUT_DIR, "settings.csv"))
  writeLines(
    capture.output(sessionInfo()),
    file.path(OUT_DIR, "sessionInfo.txt")
  )
}

write_tables(scores)
if ("cyCombine" %in% names(arms)) {
  scores <- bind_rows(
    mutate(scores, arm = as.character(arm)),
    run_arms("cyCombine")
  ) |>
    mutate(arm = fct(arm, levels = names(arms)))
  write_csv(scores, file.path(OUT_DIR, "scores.csv"))
  write_tables(scores)
}
