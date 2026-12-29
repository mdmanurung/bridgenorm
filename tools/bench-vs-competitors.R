# Purpose: Head-to-head benchmark of bridgenorm 2.1.0 settings (grid 4x4 vs 8x8, 21 linear vs 99 PCHIP spline,
#          shrink_k = 1000 vs "eb" vs 0) against CytoNorm (default + anchor goal) and cyCombine on:
#          (A) 8-population calibrated nonlinear batch-effect simulation (10 seeds)
#          (B) Public Zenodo 15388817 spectral cytometry 4-fold control rotation (6 real batches)
# Run:     Rscript tools/bench-vs-competitors.R
# Outputs: tools/sim-v2.1/vs_competitors_sim.csv
#          tools/sim-v2.1/vs_competitors_zenodo.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(flowCore)
  library(CytoNorm)
  library(cyCombine)
})

if (requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", compile = TRUE, quiet = TRUE)
} else {
  library(bridgenorm)
}

OUT_DIR <- "tools/sim-v2.1"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 99-quantile W1 EMD (matches tools/sim-compare.R and tools/ext-spectral-eval.R)
w1_emd <- function(a, b) {
  probs <- seq(0.01, 0.99, length.out = 99L)
  qa <- stats::quantile(a, probs = probs, names = FALSE, na.rm = TRUE)
  qb <- stats::quantile(b, probs = probs, names = FALSE, na.rm = TRUE)
  mean(abs(qa - qb))
}

run_cytonorm_df <- function(
  df,
  markers,
  anchor,
  goal = "mean",
  xdim = 15,
  ydim = 15,
  nClus = 10,
  seed = 473
) {
  td <- tempfile("cn_")
  dir.create(td, recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  sids <- unique(df$sample_id)
  fpaths <- character(length(sids))
  names(fpaths) <- sids
  for (s in sids) {
    sub <- df[df$sample_id == s, markers, drop = FALSE]
    mat <- as.matrix(sub)
    storage.mode(mat) <- "double"
    ff <- flowCore::flowFrame(mat)
    fp <- file.path(td, paste0(s, ".fcs"))
    flowCore::write.FCS(ff, fp)
    fpaths[[s]] <- fp
  }
  meta <- unique(df[, c("sample_id", "batch", "reference_id")])
  ref_meta <- meta[!is.na(meta$reference_id), , drop = FALSE]
  goal_arg <- if (identical(goal, "anchor")) {
    ref_meta$batch[ref_meta$batch == anchor][1]
  } else {
    "mean"
  }
  set.seed(seed)
  model_cn <- suppressMessages(suppressWarnings(CytoNorm::CytoNorm.train(
    files = unname(fpaths[ref_meta$sample_id]),
    labels = ref_meta$batch,
    channels = markers,
    transformList = NULL,
    FlowSOM.params = list(
      nCells = 6000,
      xdim = xdim,
      ydim = ydim,
      nClus = nClus,
      scale = FALSE
    ),
    normMethod.train = CytoNorm::QuantileNorm.train,
    normParams = list(nQ = 99, goal = goal_arg),
    seed = seed,
    verbose = FALSE
  )))
  out_dir <- file.path(td, "norm")
  dir.create(out_dir)
  suppressMessages(suppressWarnings(CytoNorm::CytoNorm.normalize(
    model = model_cn,
    files = unname(fpaths[meta$sample_id]),
    labels = meta$batch,
    transformList = NULL,
    transformList.reverse = NULL,
    normMethod.normalize = CytoNorm::QuantileNorm.normalize,
    outputDir = out_dir,
    prefix = "Norm_",
    clean = TRUE,
    verbose = FALSE
  )))
  out_df <- df
  for (s in sids) {
    nfp <- file.path(out_dir, paste0("Norm_", basename(fpaths[[s]])))
    ff <- flowCore::read.FCS(
      nfp,
      transformation = FALSE,
      truncate_max_range = FALSE
    )
    out_df[df$sample_id == s, markers] <- flowCore::exprs(ff)[,
      markers,
      drop = FALSE
    ]
  }
  out_df
}

run_cycombine_df <- function(df, markers, seed = 473) {
  uncorr <- as_tibble(df) |>
    mutate(
      batch = as.character(.data$batch),
      sample = as.character(.data$sample_id)
    )
  set.seed(seed)
  labels <- suppressMessages(suppressWarnings(cyCombine::create_som(
    uncorr,
    markers = markers,
    seed = seed,
    xdim = 8,
    ydim = 8
  )))
  corr <- suppressMessages(suppressWarnings(cyCombine::correct_data(
    df = uncorr,
    label = labels,
    markers = markers,
    parametric = TRUE
  )))
  out_df <- df
  out_df[, markers] <- as.data.frame(corr[, markers, drop = FALSE])
  out_df
}

run_bn_variant <- function(
  df,
  markers,
  anchor,
  grid,
  n_q,
  shrink_k,
  spline,
  seed = 473
) {
  cols <- bn_columns(aliquot = "aliquot")
  probs <- seq(0.01, 0.99, length.out = n_q)
  model <- suppressWarnings(bn_fit(
    df,
    markers = markers,
    anchor = anchor,
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = markers,
    grid = grid,
    seed = seed,
    columns = cols,
    control = bn_control(quantile_probs = probs, shrink_k = shrink_k, rlen = 40)
  ))
  if (spline) {
    model$settings$interp <- "spline"
    model$digest <- bridgenorm:::.bn_digest(model)
  }
  suppressWarnings(suppressMessages(bn_apply(model, df, align = "none")))$x
}

# Part A: 8-population calibrated nonlinear simulation (10 seeds) --------------
sim_8pop <- function(seed) {
  set.seed(seed)
  markers <- paste0("M", 1:8)
  batches <- paste0("b", 1:4)
  # 8 distinct population centroids in 8D
  centers <- matrix(stats::rnorm(64, 0, 1.5), nrow = 8, ncol = 8)
  # Per-batch nonlinear shift + scale + pop-specific warp
  b_shift <- matrix(
    c(rep(0, 8), stats::rnorm(24, 0, 0.5)),
    nrow = 4,
    byrow = TRUE
  )
  b_scale <- matrix(
    c(rep(1, 8), stats::runif(24, 0.8, 1.25)),
    nrow = 4,
    byrow = TRUE
  )
  b_quad <- matrix(
    c(rep(0, 8), stats::rnorm(24, 0, 0.06)),
    nrow = 4,
    byrow = TRUE
  )

  gen_sample <- function(bi, sid, ref, al, cond, n) {
    pops <- sample(1:8, n, replace = TRUE)
    truth <- centers[pops, , drop = FALSE] +
      matrix(stats::rnorm(n * 8, 0, 0.45), nrow = n, ncol = 8)
    if (!is.na(cond) && cond == "treat") {
      truth[pops <= 2, 7:8] <- truth[pops <= 2, 7:8] + 0.6
    }
    obs <- sweep(truth, 2, b_scale[bi, ], "*")
    obs <- sweep(obs, 2, b_shift[bi, ], "+")
    obs <- obs + sweep(truth^2, 2, b_quad[bi, ], "*")
    colnames(obs) <- markers
    colnames(truth) <- paste0("T_", markers)
    bind_cols(
      tibble(
        sample_id = sid,
        batch = batches[bi],
        reference_id = ref,
        aliquot = al,
        condition = cond
      ),
      as_tibble(obs),
      as_tibble(truth)
    )
  }

  rows <- list()
  for (bi in 1:4) {
    rows[[length(rows) + 1L]] <- gen_sample(
      bi,
      paste0(batches[bi], "_r1"),
      "R1",
      "a1",
      NA,
      2500L
    )
    rows[[length(rows) + 1L]] <- gen_sample(
      bi,
      paste0(batches[bi], "_r2"),
      "R1",
      "a2",
      NA,
      2500L
    )
    rows[[length(rows) + 1L]] <- gen_sample(
      bi,
      paste0(batches[bi], "_ho"),
      NA,
      NA,
      "holdout",
      2500L
    )
    rows[[length(rows) + 1L]] <- gen_sample(
      bi,
      paste0(batches[bi], "_s1"),
      NA,
      NA,
      "ctrl",
      1500L
    )
    rows[[length(rows) + 1L]] <- gen_sample(
      bi,
      paste0(batches[bi], "_s2"),
      NA,
      NA,
      "treat",
      1500L
    )
  }
  bind_rows(rows)
}

markers_sim <- paste0("M", 1:8)
truth_cols <- paste0("T_", markers_sim)
sim_rows <- list()

for (s in 901:908) {
  df <- sim_8pop(s)
  df_in <- df[, c("sample_id", "batch", "reference_id", "aliquot", markers_sim)]
  st_idx <- df$condition %in% c("ctrl", "treat")
  ho_idx <- df$condition == "holdout"
  truth_mat <- as.matrix(df[st_idx, truth_cols])

  arms <- list(
    uncorrected = df_in,
    CytoNorm_default = run_cytonorm_df(
      df_in,
      markers_sim,
      "b1",
      goal = "mean",
      xdim = 15,
      ydim = 15,
      seed = 473
    ),
    CytoNorm_anchor = run_cytonorm_df(
      df_in,
      markers_sim,
      "b1",
      goal = "anchor",
      xdim = 8,
      ydim = 8,
      seed = 473
    ),
    cyCombine = run_cycombine_df(df_in, markers_sim, seed = 473),
    bn_4x4_q21_lin_k1000 = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(4, 4),
      21L,
      1000,
      FALSE,
      seed = 473
    ),
    bn_4x4_q99_spl_k1000 = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(4, 4),
      99L,
      1000,
      TRUE,
      seed = 473
    ),
    bn_4x4_q99_spl_keb = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(4, 4),
      99L,
      "eb",
      TRUE,
      seed = 473
    ),
    bn_4x4_q99_spl_k0 = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(4, 4),
      99L,
      0,
      TRUE,
      seed = 473
    ),
    bn_8x8_q99_spl_keb = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(8, 8),
      99L,
      "eb",
      TRUE,
      seed = 473
    ),
    bn_8x8_q99_spl_k0 = run_bn_variant(
      df_in,
      markers_sim,
      "b1",
      c(8, 8),
      99L,
      0,
      TRUE,
      seed = 473
    )
  )

  for (nm in names(arms)) {
    cor_df <- arms[[nm]]
    obs_mat <- as.matrix(cor_df[st_idx, markers_sim])
    rmse <- sqrt(mean((obs_mat - truth_mat)^2))
    # Held-out bridge EMD against b1 holdout
    ho_emds <- unlist(lapply(c("b2", "b3", "b4"), \(b) {
      vapply(
        markers_sim,
        \(mk) {
          w1_emd(
            cor_df[[mk]][ho_idx & df$batch == b],
            cor_df[[mk]][ho_idx & df$batch == "b1"]
          )
        },
        numeric(1)
      )
    }))
    sim_rows[[length(sim_rows) + 1L]] <- tibble(
      seed = s,
      arm = nm,
      rmse_truth = rmse,
      heldout_emd = mean(ho_emds)
    )
  }
}

sim_res <- bind_rows(sim_rows)
utils::write.csv(
  sim_res,
  file.path(OUT_DIR, "vs_competitors_sim.csv"),
  row.names = FALSE
)
cat("\n=== PART A: 8-POP NONLINEAR SIMULATION (8 seeds) ===\n")
print(
  as.data.frame(
    sim_res |>
      summarise(
        mean_rmse = mean(rmse_truth),
        mean_ho_emd = mean(heldout_emd),
        .by = "arm"
      ) |>
      arrange(mean_rmse)
  ),
  row.names = FALSE
)

# Part B: Public Zenodo 15388817 spectral cytometry (6 batches, 4-fold) --------
zen_file <- Sys.getenv("EXT_CELLS_FILE", "prepared/ext_spectral_cells.rds")
if (file.exists(zen_file)) {
  cells <- readRDS(zen_file)
  meta_cols <- c("sample_id", "batch", "reference_id", "aliquot")
  mk_z <- setdiff(names(cells), meta_cols)
  b6 <- sort(unique(cells$batch))[1:6]
  set.seed(2026)
  sub <- cells |>
    dplyr::filter(.data$batch %in% b6) |>
    dplyr::group_by(.data$sample_id) |>
    dplyr::slice_sample(n = 2500L) |>
    dplyr::ungroup()

  controls <- c("tcu1", "tcu2", "tcs3", "tcs4")
  z_rows <- list()
  for (fold_ctrl in controls) {
    df_f <- sub |>
      mutate(
        orig_ctrl = .data$reference_id,
        reference_id = ifelse(
          .data$orig_ctrl == fold_ctrl,
          "R1",
          NA_character_
        ),
        aliquot = ifelse(.data$orig_ctrl == fold_ctrl, "a1", NA_character_)
      )
    df_in <- as.data.frame(df_f[, c(meta_cols, mk_z)])
    arms_z <- list(
      uncorrected = df_in,
      CytoNorm_default = run_cytonorm_df(
        df_in,
        mk_z,
        b6[1],
        goal = "mean",
        xdim = 15,
        ydim = 15,
        seed = 473
      ),
      CytoNorm_anchor = run_cytonorm_df(
        df_in,
        mk_z,
        b6[1],
        goal = "anchor",
        xdim = 8,
        ydim = 8,
        seed = 473
      ),
      bn_4x4_q21_lin_k1000 = run_bn_variant(
        df_in,
        mk_z,
        b6[1],
        c(4, 4),
        21L,
        1000,
        FALSE,
        seed = 473
      ),
      bn_4x4_q99_spl_k1000 = run_bn_variant(
        df_in,
        mk_z,
        b6[1],
        c(4, 4),
        99L,
        1000,
        TRUE,
        seed = 473
      ),
      bn_4x4_q99_spl_keb = run_bn_variant(
        df_in,
        mk_z,
        b6[1],
        c(4, 4),
        99L,
        "eb",
        TRUE,
        seed = 473
      ),
      bn_4x4_q99_spl_k0 = run_bn_variant(
        df_in,
        mk_z,
        b6[1],
        c(4, 4),
        99L,
        0,
        TRUE,
        seed = 473
      ),
      bn_8x8_q99_spl_keb = run_bn_variant(
        df_in,
        mk_z,
        b6[1],
        c(8, 8),
        99L,
        "eb",
        TRUE,
        seed = 473
      )
    )
    same_state_set <- if (fold_ctrl %in% c("tcu1", "tcu2")) {
      c("tcu1", "tcu2")
    } else {
      c("tcs3", "tcs4")
    }
    for (nm in names(arms_z)) {
      cd <- arms_z[[nm]]
      for (hc in setdiff(controls, fold_ctrl)) {
        st_type <- if (hc %in% same_state_set) "same_state" else "other_state"
        for (b in b6[-1]) {
          emds <- vapply(
            mk_z,
            \(mk) {
              w1_emd(
                cd[[mk]][df_f$orig_ctrl == hc & df_f$batch == b],
                cd[[mk]][df_f$orig_ctrl == hc & df_f$batch == b6[1]]
              )
            },
            numeric(1)
          )
          z_rows[[length(z_rows) + 1L]] <- tibble(
            fold = fold_ctrl,
            heldout = hc,
            state_match = st_type,
            batch = b,
            arm = nm,
            emd = mean(emds)
          )
        }
      }
    }
  }
  z_res <- bind_rows(z_rows)
  utils::write.csv(
    z_res,
    file.path(OUT_DIR, "vs_competitors_zenodo.csv"),
    row.names = FALSE
  )
  cat("\n=== PART B: ZENODO 15388817 SPECTRAL (6 batches, 4-fold) ===\n")
  print(
    as.data.frame(
      z_res |>
        summarise(mean_emd = mean(emd), .by = c("state_match", "arm")) |>
        arrange(state_match, mean_emd)
    ),
    row.names = FALSE
  )
}
