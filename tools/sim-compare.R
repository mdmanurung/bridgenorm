# Purpose: Simulated comparison of bridgenorm with CytoNorm and cyCombine for the "Compare with CytoNorm and
#          cyCombine" article. The design and the batch-effect sizes are set to realistic values (numbers below);
#          no data are used (the v3 24-population scenario reads Samusik_01 population means, see below). Four scenarios (batch effect global only, or
#          global plus cell-state-specific shift and scale) x (condition balanced within batch, or confounded with
#          batch), 10 simulation seeds x 3 SOM seeds each. A task is one scenario x simulation seed x SOM seed
#          (120 tasks); the data depend on the simulation seed only, the methods on the SOM seed.
#          Benchmark v3 (seed sets "dev", "sensitivity", "lockbox") adds a fifth scenario with 24 populations
#          (calibrated, balanced; tools/sim-v3/samusik24.csv from tools/sim-samusik24.R), the arm CytoNorm_default
#          (CytoNorm 2.0.10 defaults: 15x15 grid, 10 metaclusters, 99 quantiles) and the column emd_excess (held-out
#          EMD minus the oracle arm of the same task). Seeds are frozen in SEED_SETS; the old set "legacy" runs the
#          old four scenarios and old arms only and must reproduce vignettes/compare-data/scores.csv.
# Run:     Rscript tools/sim-compare.R run <task> <tmp_dir> [set]   task 1-120 (legacy, the default set), 1-50
#          (dev, sensitivity), 1-150 (lockbox, one read only), e.g. as a job array
#          Rscript tools/sim-compare.R run <task> <tmp_dir> repro   task 1-12: simulation seed 1-3 with SOM seed
#                                                                   equal to it
#          Rscript tools/sim-compare.R combine <tmp_dir> <out_dir> [set]   merge the task results into a new folder
#          Rscript tools/sim-compare.R check <out_dir>        legacy scores against vignettes/compare-data/
#          Rscript tools/sim-compare.R summarise <out_dir>    summary.csv: means and paired counts per scenario
#          (package root; needs bridgenorm, kohonen, CytoNorm, flowCore, cyCombine)
# Note:    A CytoNorm arm whose apply is still not clean after CYN_RETRIES repeats gets NA values and apply_retries NA
#          with a warning, so the task and its bridgenorm arms are kept. summarise counts an NA
#          comparison as not lower.
# Inputs:  tools/sim-v3/samusik24.csv (24-population scenario only)
# Outputs (OUT, default vignettes/compare-data/):
#   scores.csv        batch_effect, design, sim_seed, som_seed, method, heldout_emd (held-out bridge aliquot: worst
#                     batch pair, median over markers), effect (estimated condition effect), effect_true,
#                     rmse_truth (study cells, all markers, to the simulated values without batch effect); the
#                     v3 sets add populations (8 or 24), emd_excess and apply_retries (CytoNorm apply repeats)
#   densities.csv     batch_effect, design, method, batch, value: the effect marker in effect-population cells of
#                     the held-out bridge aliquot, simulation seed 1, first SOM seed, 300 cells for 4 batches
#   settings.csv      setting, value
#   (package versions are recorded in settings.csv; no sessionInfo, which would carry local paths)

suppressPackageStartupMessages({
  library(bridgenorm)
})

# Parameters -------------------------------------------------------------------
# Seed sets. legacy: the published comparison (4 scenarios, 10 x 3 seeds). v3 sets, frozen 2026-12-02;
# the SOM seed 473 is the package evaluation default; dev 401-410 is for building, sensitivity 411-420
# for the bridge-size and noise sweeps, lockbox 501-530 is read once per candidate, never for tuning.
SEED_SETS <- list(
  legacy = list(sim = 1:10, som = 473:475, v3 = FALSE),
  dev = list(sim = 401:410, som = 473L, v3 = TRUE),
  sensitivity = list(sim = 411:420, som = 473L, v3 = TRUE),
  lockbox = list(sim = 501:530, som = 473L, v3 = TRUE)
)
CYN_RETRIES <- 6 # CytoNorm.normalize sometimes returns uninitialised rows; repeat the apply up to this often
N_BATCHES <- 15
BATCHES <- sprintf("b%02d", seq_len(N_BATCHES)) # b01 = anchor, no batch effect
N_REF <- 3 # bridge aliquots per batch; ref1 and ref2 fit, ref3 held out
N_STUDY <- 12 # study samples (donors) per batch
N_CELLS <- 5000 # per sample
N_MARKERS <- 24
MARKERS <- sprintf("M%02d", seq_len(N_MARKERS))
POP_PROPS <- c(
  P1 = 0.25,
  P2 = 0.18,
  P3 = 0.15,
  P4 = 0.12,
  P5 = 0.10,
  P6 = 0.08,
  P7 = 0.07,
  P8 = 0.05
)
POPS <- names(POP_PROPS)
POP_SD <- 0.3 # within-population SD per marker
DONOR_SD <- 0.1 # donor offset per population and marker
# Batch-effect spreads: quantiles (25%, 50%, 75%) over markers of the SD of the global shift (sd_a), of the
# cell-state-specific shift on top (sd_c) and of the log within-state scale ratio (sd_s). Each marker draws its
# own SDs from a log-normal fitted to these quantiles.
CALIBRATION <- list(
  sd_a = c(q25 = 0.044, q50 = 0.084, q75 = 0.163),
  sd_c = c(q25 = 0.090, q50 = 0.100, q75 = 0.137),
  sd_s = c(q25 = 0.218, q50 = 0.236, q75 = 0.326) # includes node sampling noise: an upper estimate
)
EFFECT_POP <- "P3" # 8-population scenario; the 24-population scenario uses its third population, "P03"
EFFECT_MARKER <- "M05"
EFFECT_SIZE <- 0.4 # cases minus controls
CASES <- list(
  balanced = rep(6, N_BATCHES),
  confounded = round(seq(1, 11, length.out = N_BATCHES))
) # cases per batch, of N_STUDY
GRID <- c(8, 8) # all three methods
GRID_A2 <- c(5, 5) # bridgenorm_A2: coarser SOM, default control (W2)
GRID_CYN_DEFAULT <- c(15, 15) # CytoNorm_default: the package default grid
POP24_FILE <- "tools/sim-v3/samusik24.csv"
# CytoNorm.train defaults (CytoNorm 2.0.10) except the grid: nCells 1e6, nClus 10, scale FALSE.
CYN_FLOWSOM <- list(
  nCells = 1e6,
  xdim = GRID[[1]],
  ydim = GRID[[2]],
  nClus = 10,
  scale = FALSE
)
OUT <- "vignettes/compare-data"

args <- commandArgs(trailingOnly = TRUE)
stopifnot("calibration filled" = !anyNA(CALIBRATION$sd_s))
# The set is the 4th argument of run, the 4th of combine; "repro" is the legacy set with one SOM seed per simulation seed
set_name <- if (args[[1]] == "run") {
  if (length(args) >= 4) args[[4]] else "legacy"
} else if (args[[1]] == "combine") {
  if (length(args) >= 4) args[[4]] else "legacy"
} else {
  "legacy"
}
seeds <- SEED_SETS[[sub("^repro$", "legacy", set_name)]]
stopifnot("unknown seed set" = !is.null(seeds))
if (set_name == "lockbox") {
  stopifnot(
    "the lockbox is read once per candidate: set BN_LOCKBOX=read-once to run it" = identical(
      Sys.getenv("BN_LOCKBOX"),
      "read-once"
    )
  )
}
SIM_SEEDS <- seeds$sim
SOM_SEEDS <- seeds$som
scenarios <- expand.grid(
  som_seed = SOM_SEEDS,
  sim_seed = SIM_SEEDS,
  design = c("balanced", "confounded"),
  batch_effect = c("global", "calibrated"),
  stringsAsFactors = FALSE
)
scenarios$populations <- 8L
if (seeds$v3) {
  # v3: the four old scenarios plus the 24-population scenario (calibrated, balanced), one SOM seed
  many <- scenarios[
    scenarios$batch_effect == "calibrated" & scenarios$design == "balanced",
  ]
  many$populations <- 24L
  scenarios <- rbind(scenarios, many)
}
# One seed for the simulation and the methods (repro mode)
if (set_name == "repro") {
  scenarios <- unique(transform(
    scenarios[scenarios$sim_seed %in% 1:3, ],
    som_seed = sim_seed
  ))
}

# Simulation -------------------------------------------------------------------
# Population means are drawn per seed. Each study donor has its own population mix and small marker offsets;
# cases add EFFECT_SIZE to EFFECT_MARKER in EFFECT_POP. Bridge aliquots come from one reference donor. Batch
# effect: "global" = one shift per batch and marker; "calibrated" = that shift plus a shift and a log-scale change
# per batch, population and marker. The anchor has no batch effect.

# Population set: names, proportions, means (NULL = drawn per seed as before) and the effect population.
pop_set <- function(populations) {
  if (populations == 8) {
    return(list(
      names = POPS,
      props = POP_PROPS,
      means = NULL,
      effect_pop = EFFECT_POP
    ))
  }
  tab <- read.csv(POP24_FILE, check.names = FALSE)
  means <- as.matrix(tab[MARKERS])
  dimnames(means) <- list(tab$population, MARKERS)
  list(
    names = tab$population,
    props = setNames(tab$proportion, tab$population),
    means = means,
    effect_pop = tab$population[[3]]
  )
}
draw_sd <- function(q, n) {
  exp(rnorm(n, log(q[["q50"]]), (log(q[["q75"]]) - log(q[["q25"]])) / 1.349))
}
simulate <- function(seed, batch_effect, design, pops = pop_set(8)) {
  set.seed(seed)
  POPS <- pops$names
  POP_PROPS <- pops$props
  n_pop <- length(POPS)
  means <- if (is.null(pops$means)) {
    matrix(
      runif(n_pop * N_MARKERS, 0.5, 4),
      n_pop,
      N_MARKERS,
      dimnames = list(POPS, MARKERS)
    )
  } else {
    pops$means
  }
  sd_a <- draw_sd(CALIBRATION$sd_a, N_MARKERS)
  sd_c <- draw_sd(CALIBRATION$sd_c, N_MARKERS)
  sd_s <- draw_sd(CALIBRATION$sd_s, N_MARKERS)
  effect <- lapply(setNames(BATCHES, BATCHES), function(b) {
    shift <- matrix(rnorm(N_MARKERS, 0, sd_a), n_pop, N_MARKERS, byrow = TRUE)
    log_scale <- matrix(0, n_pop, N_MARKERS)
    if (batch_effect == "calibrated") {
      shift <- shift +
        matrix(
          rnorm(n_pop * N_MARKERS, 0, rep(sd_c, each = n_pop)),
          n_pop,
          N_MARKERS
        )
      log_scale <- matrix(
        rnorm(n_pop * N_MARKERS, 0, rep(sd_s, each = n_pop)),
        n_pop,
        N_MARKERS
      )
    }
    if (b == BATCHES[[1]]) {
      shift[] <- 0
      log_scale[] <- 0
    }
    list(shift = shift, scale = exp(log_scale))
  })
  ref_offset <- matrix(rnorm(n_pop * N_MARKERS, 0, DONOR_SD), n_pop, N_MARKERS)
  samples <- list()
  cells <- list()
  truths <- list() # simulated values without batch effect, same row order as cells
  for (bi in seq_along(BATCHES)) {
    b <- BATCHES[[bi]]
    n_case <- CASES[[design]][[bi]]
    ids <- c(
      sprintf("%s_ref%d", b, seq_len(N_REF)),
      sprintf("%s_s%02d", b, seq_len(N_STUDY))
    )
    samples[[b]] <- data.frame(
      sample_id = ids,
      batch = b,
      reference_id = c(rep("R", N_REF), rep(NA, N_STUDY)),
      aliquot = c(sprintf("ref%d", seq_len(N_REF)), rep(NA, N_STUDY)),
      condition = c(
        rep(NA, N_REF),
        rep(c("case", "control"), c(n_case, N_STUDY - n_case))
      )
    )
    for (i in seq_along(ids)) {
      is_ref <- i <= N_REF
      props <- if (is_ref) {
        POP_PROPS
      } else {
        p <- POP_PROPS * exp(rnorm(n_pop, 0, 0.2))
        p / sum(p)
      }
      offset <- if (is_ref) {
        ref_offset
      } else {
        matrix(rnorm(n_pop * N_MARKERS, 0, DONOR_SD), n_pop, N_MARKERS)
      }
      k <- sample.int(n_pop, N_CELLS, replace = TRUE, prob = props)
      centre <- means[k, ] + offset[k, ]
      truth <- centre +
        matrix(rnorm(N_CELLS * N_MARKERS, 0, POP_SD), N_CELLS, N_MARKERS)
      if (identical(samples[[b]]$condition[[i]], "case")) {
        hit <- k == match(pops$effect_pop, POPS)
        truth[hit, EFFECT_MARKER] <- truth[hit, EFFECT_MARKER] + EFFECT_SIZE
      }
      observed <- centre +
        effect[[b]]$scale[k, ] * (truth - centre) +
        effect[[b]]$shift[k, ]
      colnames(observed) <- MARKERS
      cells[[length(cells) + 1]] <- data.frame(
        sample_id = ids[[i]],
        batch = b,
        pop = POPS[k],
        observed
      )
      truths[[length(truths) + 1]] <- truth
    }
  }
  cells <- do.call(rbind, cells)
  cells$cell_id <- seq_len(nrow(cells))
  list(
    samples = do.call(rbind, samples),
    cells = cells,
    truth = do.call(rbind, truths),
    effect_pop = pops$effect_pop
  )
}

# Methods ----------------------------------------------------------------------
# Every method returns a cell x marker matrix in input row order. bridgenorm and CytoNorm fit on ref1 and ref2
# (ref3 held out); cyCombine has no apply step and corrects all cells in sample, as designed.

run_methods <- function(sim, som_seed, v3 = FALSE) {
  s <- sim$samples
  x <- sim$cells
  fit_samples <- s[c("sample_id", "batch", "reference_id", "aliquot")]
  held_ids <- s$sample_id[s$aliquot %in% "ref3"]
  fit_samples$reference_id[fit_samples$sample_id %in% held_ids] <- NA
  fit_ids <- s$sample_id[s$aliquot %in% c("ref1", "ref2")]
  is_fit_ref <- x$sample_id %in% fit_ids
  transform <- list(name = "asinh", cofactor = 5)
  all_x <- x[c("sample_id", MARKERS)]
  out <- list(uncorrected = as.matrix(x[MARKERS]))

  # One cell table per call: fit cells (ref1, ref2) and all cells, each with batch, reference id and aliquot.
  meta <- fit_samples[
    match(x$sample_id, fit_samples$sample_id),
    c("batch", "reference_id", "aliquot")
  ]
  if ("condition" %in% names(s)) {
    meta$condition <- s$condition[match(x$sample_id, s$sample_id)]
  }
  all_cells <- dplyr::bind_cols(all_x, meta)
  fit_cells <- all_cells[is_fit_ref, ]
  fit_bn <- function(...) {
    bn_fit(
      fit_cells,
      markers = MARKERS,
      anchor = BATCHES[[1]],
      transform = transform,
      columns = bn_columns(aliquot = "aliquot"),
      ...
    )
  }
  correct <- function(model, ...) {
    as.matrix(bn_apply(model, all_cells, align = "none", ...)$x[MARKERS])
  }

  fit_paired_arm <- function() {
    fit_meta <- fit_samples[fit_samples$sample_id %in% fit_ids, , drop = FALSE]
    m <- bridgenorm:::.bn_fit_paired(
      fit_cells,
      samples = fit_meta,
      population = rep("all", nrow(fit_cells)),
      markers = MARKERS,
      transform = transform,
      anchor = BATCHES[[1]],
      min_cells = 50,
      unbridged = "abstain",
      sample_ids = fit_cells$sample_id
    )
    res <- bridgenorm:::.bn_apply(
      m,
      all_cells,
      samples = fit_samples,
      population = rep("all", nrow(all_cells)),
      transform = transform,
      unsupported = "abstain",
      sample_ids = all_cells$sample_id
    )
    as.matrix(res$x[MARKERS])
  }
  out$paired <- fit_paired_arm()
  node_fit <- function(control = bn_control()) {
    fit_bn(
      cluster_markers = MARKERS,
      grid = GRID,
      seed = som_seed,
      control = control
    )
  }
  base_model <- node_fit()
  out$bridgenorm <- correct(base_model)
  out$bridgenorm_aligned <- as.matrix(
    bn_apply(
      base_model,
      all_cells,
      covariates = if ("condition" %in% names(all_cells)) "condition" else NULL
    )$x[MARKERS]
  )
  # bridgenorm_k300_quantile: shrink_k 300 with shrink_target "quantile", the comparison arm for the defaults.
  out$bridgenorm_k300_quantile <- correct(node_fit(bn_control(
    shrink_k = 300,
    shrink_target = "quantile"
  )))
  # shrink_k = 0: the article's shrinkage sentence reads this arm.
  out$bridgenorm_k0 <- correct(node_fit(bn_control(shrink_k = 0)))

  to_fs <- function(ids) {
    flowCore::flowSet(lapply(setNames(ids, ids), function(id) {
      flowCore::flowFrame(as.matrix(x[x$sample_id == id, MARKERS]))
    }))
  }
  # CytoNorm: the package default goal ("mean" of the batches) is the main arm; CytoNorm_anchor sets goal to the
  # anchor batch label, so every cluster maps to the anchor's quantiles, like bridgenorm. A fresh folder per
  # run: CytoNorm.train() reuses a FlowSOM model it finds in outputDir (recompute = FALSE).
  # v3 adds CytoNorm_default: every CytoNorm.train default (15x15 grid, nClus 10, nQ 99, goal "mean", nCells 1e6).
  ids <- unique(x$sample_id)
  cyn_goal <- c(CytoNorm = "mean", CytoNorm_anchor = BATCHES[[1]])
  cyn_flowsom <- list(CytoNorm = CYN_FLOWSOM, CytoNorm_anchor = CYN_FLOWSOM)
  if (v3) {
    cyn_goal[["CytoNorm_default"]] <- "mean"
    cyn_flowsom[["CytoNorm_default"]] <- modifyList(
      CYN_FLOWSOM,
      list(xdim = GRID_CYN_DEFAULT[[1]], ydim = GRID_CYN_DEFAULT[[2]])
    )
  }
  retries <- setNames(integer(0), character(0))
  for (arm in names(cyn_goal)) {
    out_dir <- tempfile("cytonorm_")
    cyn <- CytoNorm::CytoNorm.train(
      files = to_fs(fit_ids),
      labels = s$batch[match(fit_ids, s$sample_id)],
      channels = MARKERS,
      transformList = NULL,
      outputDir = out_dir,
      FlowSOM.params = cyn_flowsom[[arm]],
      normParams = list(nQ = 99, goal = cyn_goal[[arm]]),
      seed = som_seed
    )
    # The apply sometimes returns uninitialised rows (1e23, NaN). A garbage row can also be small, so a
    # result counts as clean only if it is finite, under 1e3 and identical to a second apply; else repeat.
    apply_once <- function() {
      normed <- CytoNorm::CytoNorm.normalize(
        cyn,
        files = to_fs(ids),
        labels = s$batch[match(ids, s$sample_id)],
        transformList = NULL,
        transformList.reverse = NULL,
        outputDir = out_dir,
        write = FALSE
      )
      cyn_x <- out$uncorrected
      for (k in seq_along(ids)) {
        rows <- x$sample_id == ids[[k]]
        stopifnot("CytoNorm keeps cell counts" = nrow(normed[[k]]) == sum(rows))
        cyn_x[rows, ] <- flowCore::exprs(normed[[k]])[, MARKERS]
      }
      cyn_x
    }
    clean <- FALSE
    for (attempt in 0:CYN_RETRIES) {
      cyn_x <- apply_once()
      clean <- all(is.finite(cyn_x)) &&
        max(abs(cyn_x)) < 1e3 &&
        identical(cyn_x, apply_once())
      if (clean) {
        break
      }
    }
    if (clean) {
      retries[[arm]] <- attempt
    } else {
      # An apply still not clean after the retries gives this CytoNorm arm NA values (NA scores,
      # apply_retries NA) instead of stopping the task, so the bridgenorm arms of the task are still scored.
      warning(
        "CytoNorm apply is not clean within the retries: ",
        arm,
        " gets NA values",
        call. = FALSE,
        immediate. = TRUE
      )
      retries[[arm]] <- NA_integer_
      cyn_x[] <- NA_real_
    }
    out[[arm]] <- cyn_x
  }

  # cyCombine (SC3): its default (no covariate); with the true condition as covariate, which gives it labels the
  # bridge-based methods never see (bridge aliquots take the placeholder level "ref"). Its bridge options
  # (ref.batch with anchor) were tried and dropped: ComBat stops when a SOM node has no anchor-batch cells.
  cond <- s$condition[match(x$sample_id, s$sample_id)]
  cyc_input <- data.frame(
    x[MARKERS],
    batch = x$batch,
    sample = x$sample_id,
    id = x$cell_id,
    cond = ifelse(is.na(cond), "ref", cond)
  )
  cyc_args <- list(
    cyCombine = list(),
    cyCombine_covar = list(covar = "cond")
  )
  for (arm in names(cyc_args)) {
    cyc <- do.call(
      cyCombine::batch_correct,
      c(
        list(
          cyc_input,
          markers = MARKERS,
          xdim = GRID[[1]],
          ydim = GRID[[2]],
          seed = som_seed
        ),
        cyc_args[[arm]]
      )
    )
    out[[arm]] <- as.matrix(cyc[match(x$cell_id, cyc$id), MARKERS])
  }
  # Obsolete 1.x candidate block: meta_clusters, table_min_cells, and shift_shrink_k were removed in 2.0.0.
  if (FALSE && v3) {
    out$bridgenorm_A1 <- correct(node_fit(bn_control(meta_clusters = 10)))
    out$bridgenorm_A2 <- correct(fit_bn(
      cluster_markers = MARKERS,
      grid = GRID_A2,
      seed = som_seed,
      control = bn_control()
    ))
    out$bridgenorm_A3 <- correct(node_fit(bn_control(
      min_cells = 15,
      table_min_cells = 50,
      shift_shrink_k = 100
    )))
  }
  # oracle: the simulated values without batch effect, the floor of every metric
  out$oracle <- sim$truth
  attr(out, "apply_retries") <- retries
  out
}

# Metrics ----------------------------------------------------------------------
# Held-out EMD: 1D Wasserstein distance (mean absolute quantile difference, 99 probabilities) of the ref3
# aliquot between every batch pair, per marker; worst pair, then median over markers. Effect: per-sample median
# of EFFECT_MARKER in the effect population (true labels), mean of cases minus mean of controls, no batch term.
# rmse_truth: root mean squared difference to the simulated values without batch effect, over all study cells
# and markers (0 for the oracle; it also counts a shift of the whole scale, such as CytoNorm's mean goal).

w1 <- function(a, b) {
  p <- seq(0.01, 0.99, by = 0.01)
  mean(abs(
    quantile(a, p, names = FALSE, na.rm = TRUE) -
      quantile(b, p, names = FALSE, na.rm = TRUE)
  ))
}
score <- function(sim, corrected) {
  if (all(is.na(corrected))) {
    return(c(heldout_emd = NA_real_, effect = NA_real_, rmse_truth = NA_real_))
  }
  s <- sim$samples
  x <- sim$cells
  held <- x$sample_id %in% s$sample_id[s$aliquot %in% "ref3"]
  pairs <- combn(BATCHES, 2)
  emd <- sapply(MARKERS, function(m) {
    by_batch <- split(corrected[held, m], x$batch[held])
    max(apply(pairs, 2, function(pr) {
      w1(by_batch[[pr[[1]]]], by_batch[[pr[[2]]]])
    }))
  })
  study <- s[!is.na(s$condition), ]
  in_pop <- x$pop == sim$effect_pop
  # na.rm: cyCombine returns NA for a few cells per run (3 of 1,125,000 in one checked run)
  med <- sapply(study$sample_id, function(id) {
    median(corrected[in_pop & x$sample_id == id, EFFECT_MARKER], na.rm = TRUE)
  })
  effect <- mean(med[study$condition == "case"]) -
    mean(med[study$condition == "control"])
  study_rows <- x$sample_id %in% study$sample_id
  rmse <- sqrt(mean(
    (corrected[study_rows, ] - sim$truth[study_rows, ])^2,
    na.rm = TRUE
  ))
  c(heldout_emd = median(emd), effect = effect, rmse_truth = rmse)
}

# Run one task -----------------------------------------------------------------

if (args[[1]] == "run") {
  task <- as.integer(args[[2]])
  tmp <- args[[3]]
  sc <- scenarios[task, ]
  sim <- simulate(
    sc$sim_seed,
    sc$batch_effect,
    sc$design,
    pop_set(sc$populations)
  )
  corrected <- run_methods(sim, sc$som_seed, v3 = seeds$v3)
  retries <- attr(corrected, "apply_retries")
  scores <- do.call(
    rbind,
    lapply(names(corrected), function(m) {
      message(m, ": ", sum(is.na(corrected[[m]])), " NA values")
      v <- score(sim, corrected[[m]])
      data.frame(
        batch_effect = sc$batch_effect,
        design = sc$design,
        sim_seed = sc$sim_seed,
        som_seed = sc$som_seed,
        method = m,
        heldout_emd = v[["heldout_emd"]],
        effect = v[["effect"]],
        effect_true = EFFECT_SIZE,
        rmse_truth = v[["rmse_truth"]],
        populations = sc$populations,
        apply_retries = if (m %in% names(retries)) retries[[m]] else 0L
      )
    })
  )
  # Oracle floor: held-out EMD as excess over the oracle arm of the same task
  scores$emd_excess <- scores$heldout_emd -
    scores$heldout_emd[scores$method == "oracle"]
  densities <- NULL
  if (!seeds$v3 && sc$sim_seed == 1 && sc$som_seed == SOM_SEEDS[[1]]) {
    x <- sim$cells
    shown <- BATCHES[c(1, 5, 10, 15)]
    rows <- which(
      x$sample_id %in%
        sim$samples$sample_id[sim$samples$aliquot %in% "ref3"] &
        x$pop == EFFECT_POP &
        x$batch %in% shown
    )
    rows <- unlist(lapply(split(rows, x$batch[rows]), function(i) {
      i[seq_len(min(300, length(i)))]
    }))
    densities <- do.call(
      rbind,
      lapply(names(corrected), function(m) {
        data.frame(
          batch_effect = sc$batch_effect,
          design = sc$design,
          method = m,
          batch = x$batch[rows],
          value = round(corrected[[m]][rows, EFFECT_MARKER], 3)
        )
      })
    )
  }
  dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
  saveRDS(
    list(scores = scores, densities = densities),
    file.path(tmp, sprintf("task_%02d.rds", task))
  )
  quit(save = "no")
}

# Combine ----------------------------------------------------------------------

if (args[[1]] == "combine") {
  tmp <- args[[2]]
  if (length(args) >= 3) {
    OUT <- args[[3]]
  }
  task_files <- sprintf("task_%02d.rds", seq_len(nrow(scenarios)))
  missing_tasks <- which(!file.exists(file.path(tmp, task_files)))
  if (length(missing_tasks) > 0) {
    # list every missing task, keep the partial results, fail
    writeLines(as.character(missing_tasks), file.path(tmp, "missing.txt"))
    stop(
      length(missing_tasks),
      " task result(s) missing, listed in ",
      file.path(tmp, "missing.txt"),
      ": ",
      paste(missing_tasks, collapse = ","),
      call. = FALSE
    )
  }
  parts <- lapply(task_files, function(f) readRDS(file.path(tmp, f)))
  stopifnot("output folder is new" = !dir.exists(OUT))
  dir.create(OUT, recursive = TRUE)
  write.csv(
    do.call(rbind, lapply(parts, `[[`, "scores")),
    file.path(OUT, "scores.csv"),
    row.names = FALSE
  )
  if (!seeds$v3) {
    write.csv(
      do.call(rbind, lapply(parts, `[[`, "densities")),
      file.path(OUT, "densities.csv"),
      row.names = FALSE
    )
  }
  settings <- data.frame(
    setting = c(
      "simulation seeds",
      "SOM seeds",
      "batches",
      "bridge aliquots per batch",
      "study samples per batch",
      "cells per sample",
      "markers",
      "populations",
      "effect",
      "cases per batch (balanced)",
      "cases per batch (confounded)",
      "global shift SD per marker (median)",
      "state-specific shift SD per marker (median)",
      "log scale SD per marker (median)",
      "SOM grid (all methods)",
      "bridgenorm",
      "CytoNorm",
      "cyCombine"
    ),
    value = c(
      paste(SIM_SEEDS, collapse = ", "),
      paste(SOM_SEEDS, collapse = ", "),
      N_BATCHES,
      sprintf("%d (2 fit, 1 held out)", N_REF),
      N_STUDY,
      N_CELLS,
      N_MARKERS,
      length(POPS),
      sprintf(
        "+%.1f on %s in population %s",
        EFFECT_SIZE,
        EFFECT_MARKER,
        EFFECT_POP
      ),
      paste(CASES$balanced, collapse = ", "),
      paste(CASES$confounded, collapse = ", "),
      CALIBRATION$sd_a[["q50"]],
      CALIBRATION$sd_c[["q50"]],
      CALIBRATION$sd_s[["q50"]],
      paste(GRID, collapse = "x"),
      sprintf(
        "bridgenorm %s, defaults, all markers used for clustering",
        packageVersion("bridgenorm")
      ),
      sprintf(
        "CytoNorm %s, FlowSOM %s; defaults except the grid; CytoNorm_anchor sets normParams goal to %s",
        packageVersion("CytoNorm"),
        paste(
          names(CYN_FLOWSOM),
          vapply(CYN_FLOWSOM, format, ""),
          sep = " = ",
          collapse = ", "
        ),
        BATCHES[[1]]
      ),
      sprintf(
        paste(
          "cyCombine %s, defaults (8x8); run twice: no covariate, and the true condition as covariate"
        ),
        packageVersion("cyCombine")
      )
    )
  )
  if (seeds$v3) {
    # each row names the scenarios it holds for
    settings$setting[
      settings$setting == "populations"
    ] <- "populations (scenarios 1-4)"
    settings$setting[settings$setting == "effect"] <- "effect (scenarios 1-4)"
    settings$setting[
      settings$setting == "SOM grid (all methods)"
    ] <- "SOM grid (all arms except CytoNorm_default, all scenarios)"
    settings <- rbind(
      settings,
      data.frame(
        setting = c(
          "seed set",
          "scenarios",
          "24-population scenario",
          "CytoNorm_default",
          "oracle floor",
          "W2 candidate arms",
          "populations (scenario 5)",
          "effect (scenario 5)"
        ),
        value = c(
          sprintf(
            "%s: simulation seeds %s, SOM seed %s",
            set_name,
            paste(range(SIM_SEEDS), collapse = "-"),
            paste(SOM_SEEDS, collapse = ", ")
          ),
          "global/calibrated x balanced/confounded with 8 populations, plus calibrated/balanced with 24 populations",
          sprintf(
            "means and proportions of the 24 gated populations of Samusik_01 (%s, built by tools/sim-samusik24.R); effect in the third",
            POP24_FILE
          ),
          sprintf(
            "CytoNorm %s defaults: FlowSOM %s, nClus 10, nQ 99, goal mean, nCells 1e+06, scale FALSE",
            packageVersion("CytoNorm"),
            paste(GRID_CYN_DEFAULT, collapse = "x")
          ),
          "emd_excess = held-out EMD minus the oracle arm of the same task",
          "bridgenorm_A1 = bn_control(meta_clusters = 10), 8x8; bridgenorm_A2 = default control, 5x5; bridgenorm_A3 = bn_control(min_cells = 15, table_min_cells = 50, shift_shrink_k = 100), 8x8",
          "24",
          "+0.4 on M05 in population P03"
        )
      )
    )
  }
  if (seeds$v3) {
    # the build under test: tools/sim-lockbox.sh writes BUILD_COMMIT into the library at install time
    build_file <- file.path(dirname(find.package("bridgenorm")), "BUILD_COMMIT")
    settings <- rbind(
      settings,
      data.frame(
        setting = c("bridgenorm library", "bridgenorm build commit"),
        value = c(
          dirname(find.package("bridgenorm")),
          if (file.exists(build_file)) {
            readLines(build_file)[[1]]
          } else {
            "NA (no BUILD_COMMIT file)"
          }
        )
      )
    )
  }
  write.csv(settings, file.path(OUT, "settings.csv"), row.names = FALSE)
}

# Check ------------------------------------------------------------------------
# Legacy rerun against the stored comparison, for the 3 scores of every old arm. Tolerance: relative 1e-13. The first
# rerun (2026-12-02, 120 tasks) differed from the stored scores by at most 1.23e-15 absolute and 2.1e-14 relative
# (16 of 3600 values above 5e-16 absolute, 14 tasks, cyCombine arms and one bridgenorm_k300_quantile row). Not the
# code: the 2026-11-30 build and the current build give bitwise equal scores for task 94. Not CPU alone: task 94 is
# bitwise equal on Xeon E5-2690 v4 (twice) and EPYC 7713, but task 33 differs by 4.4e-16 between those two CPUs and
# a Xeon Gold 6252. The stored run's CPU and libraries are unknown, so the gap is read as floating-point noise of the
# environment. The check prints the observed maxima so a larger drift shows.

if (args[[1]] == "check") {
  suppressPackageStartupMessages(library(tidyverse))
  keys <- c("batch_effect", "design", "sim_seed", "som_seed", "method")
  values <- c("heldout_emd", "effect", "rmse_truth")
  rel_tol <- 1e-13
  stored <- read_csv(
    "vignettes/compare-data/scores.csv",
    show_col_types = FALSE
  )
  rerun <- read_csv(file.path(args[[2]], "scores.csv"), show_col_types = FALSE)
  both <- inner_join(
    stored,
    rerun,
    by = keys,
    suffix = c("_stored", "_rerun"),
    relationship = "one-to-one"
  )
  diffs <- map(values, \(v) {
    a <- both[[paste0(v, "_stored")]]
    b <- both[[paste0(v, "_rerun")]]
    tibble(
      score = v,
      rows = length(a),
      max_abs_diff = max(abs(a - b), na.rm = TRUE),
      max_rel_diff = max(if_else(a == b, 0, abs(a - b) / abs(a)), na.rm = TRUE),
      rows_above_5e16 = sum(abs(a - b) > 5e-16, na.rm = TRUE),
      na_mismatch = sum(is.na(a) != is.na(b))
    )
  }) |>
    list_rbind()
  print(diffs)
  stopifnot(
    "all stored rows matched" = nrow(both) == nrow(stored),
    "NA pattern equal" = all(diffs$na_mismatch == 0),
    "relative differences within 1e-13" = all(diffs$max_rel_diff <= rel_tol)
  )
}

# Summarise --------------------------------------------------------------------
# summary.csv: per scenario and arm, means of the three scores and emd_excess; and paired counts of
# CytoNorm_default against bridgenorm (replicates in which CytoNorm_default is lower, out of the simulation seeds).

if (args[[1]] == "summarise") {
  suppressPackageStartupMessages(library(tidyverse))
  scores <- read_csv(
    file.path(args[[2]], "scores.csv"),
    show_col_types = FALSE
  ) |>
    mutate(
      scenario = str_c(batch_effect, design, populations, sep = "_"),
      effect_error = abs(effect - effect_true)
    )
  means <- scores |>
    summarise(
      n = n(),
      across(c(heldout_emd, emd_excess, rmse_truth, effect_error), \(x) {
        mean(x, na.rm = TRUE)
      }),
      .by = c(scenario, method)
    )
  # CytoNorm_default vs bridgenorm: pair by simulation seed (one SOM seed in v3 sets)
  wide <- scores |>
    filter(method %in% c("CytoNorm_default", "bridgenorm")) |>
    pivot_wider(
      id_cols = c(scenario, sim_seed, som_seed),
      names_from = method,
      values_from = c(heldout_emd, rmse_truth, effect_error)
    )
  counts <- wide |>
    summarise(
      n_pairs = n(),
      n_bridgenorm_na = sum(is.na(heldout_emd_bridgenorm)), # an NA here favours bridgenorm in the counts below
      # na.rm: a CytoNorm arm with NA scores counts as not lower; n_pairs still counts it
      emd_cytonorm_lower = sum(
        heldout_emd_CytoNorm_default < heldout_emd_bridgenorm,
        na.rm = TRUE
      ),
      rmse_cytonorm_lower = sum(
        rmse_truth_CytoNorm_default < rmse_truth_bridgenorm,
        na.rm = TRUE
      ),
      effect_error_cytonorm_lower = sum(
        effect_error_CytoNorm_default < effect_error_bridgenorm,
        na.rm = TRUE
      ),
      .by = scenario
    )
  write_csv(means, file.path(args[[2]], "summary.csv"))
  write_csv(counts, file.path(args[[2]], "paired_counts.csv"))
  print(counts)
}
