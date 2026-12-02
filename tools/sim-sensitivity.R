# Purpose: Sensitivity of bridgenorm to the bridge design in the simulated comparison (benchmark v3). One factor at a
#          time, all others at the default, in the calibrated balanced scenario with 8 populations (the first
#          scenario of tools/sim-compare.R) and the seed set "sensitivity" (simulation seeds 411-420, SOM seed 473):
#            cells    bridge cells per fit aliquot: 500, 1000, 2500, 5000 (default), 20000
#            aliquots fit aliquots per batch: 1 or 2 (default); ref3 is always held out
#            noise    SD of an aliquot-level shift (one draw per fit aliquot and marker, added to its cells): 0
#                     (default), 0.018 (replicate SD on real wells, decision Q9), 0.05, 0.1. ref3 stays clean, so the
#                     held-out EMD measures what noisy bridges do to the correction.
#            anchor   anchor batch: the batch with no batch effect (b01, default) and the batches at ranks 4, 8, 12
#                     and 15 of 15 by uncorrected RMSE to truth in that simulation seed
#          Arms: bridgenorm defaults (8x8 grid), CytoNorm_default (CytoNorm 2.0.10 defaults, 15x15), uncorrected, and
#          the oracle (no batch effect) as the floor. CytoNorm's goal is the batch mean, so its anchor is moot; its
#          scores are repeated across the anchor levels as flat references.
#          The simulator and the metrics are sourced from tools/sim-compare.R, not copied. Every simulation seed is
#          simulated once with 20,000 cells per sample; study samples and ref3 keep their first 5,000 cells (the
#          default design) and a fit aliquot keeps its first n cells, so all levels see the same study cells.
#          Anchor levels are scored on anchor-free metrics: held-out EMD, effect error and centred RMSE (study-cell
#          mean error per marker removed, decision RV1). Error to truth (rmse_truth) is only meaningful for anchor b01.
# Run:     Rscript tools/sim-sensitivity.R run <task> <tmp_dir>       task 1-40: group (cells, aliquots, noise,
#                                                                     anchor) x 10 simulation seeds, one core, 16 GB
#          Rscript tools/sim-sensitivity.R combine <tmp_dir> <out_dir>  scores.csv, summary.csv, paired_counts.csv,
#                                                                     paired_vs_default.csv
#          Rscript tools/sim-sensitivity.R plot <out_dir> <fig_dir>     one PNG per factor
#          (package root; needs bridgenorm, kohonen, CytoNorm, flowCore, tidyverse)
# Inputs:  tools/sim-compare.R (sourced)
# Outputs (combine, out_dir):
#   scores.csv          factor, level, method, sim_seed, heldout_emd, emd_excess, effect_error, rmse_truth,
#                       rmse_centred, anchor_error (RMSE to truth of the anchor batch before correction); defaults and reference arms are repeated in every factor
#   summary.csv         means per factor, level and method
#   paired_counts.csv   seeds in which bridgenorm is lower than uncorrected and than CytoNorm_default, per metric
#   paired_vs_default.csv  seeds in which bridgenorm at a level is lower than bridgenorm at the default level
# Outputs (plot, fig_dir): fig_cells.png, fig_aliquots.png, fig_noise.png, fig_anchor.png

suppressPackageStartupMessages({
  library(bridgenorm)
  library(tidyverse)
})

# Parameters -------------------------------------------------------------------
GROUPS <- c("cells", "aliquots", "noise", "anchor") # one task group per factor
SIM_SEEDS <- 411:420 # seed set "sensitivity" (decision PB2)
SOM_SEED <- 473L # package evaluation default (D RP7)
N_BRIDGE_DEFAULT <- 5000 # cells per bridge aliquot in tools/sim-compare.R
N_CELLS_SIM <- 20000 # simulated per sample, the largest bridge level
ANCHOR_RANKS <- c(1, 4, 8, 12, 15) # of 15 batches by uncorrected RMSE; rank 1 is b01 (no batch effect)
ANCHOR_LABELS <- c("smallest", "25%", "50%", "75%", "largest")
NOISE_LEVELS <- c(0.018, 0.05, 0.1)
# Level labels per factor in plot order; the default level is the one marked in DEFAULT_LEVEL
LEVELS <- list(
  cells = c("500", "1000", "2500", "5000", "20000"),
  aliquots = c("1", "2"),
  noise = c("0", as.character(NOISE_LEVELS)),
  anchor = ANCHOR_LABELS
)
DEFAULT_LEVEL <- c(
  cells = "5000",
  aliquots = "2",
  noise = "0",
  anchor = "smallest"
)
CYN_RETRIES <- 6 # CytoNorm.normalize sometimes returns uninitialised rows (D OP18), as in tools/sim-compare.R
METHOD_COLOURS <- c(
  bridgenorm = "#D55E00",
  CytoNorm_default = "#56B4E9",
  uncorrected = "grey55"
)

args <- commandArgs(trailingOnly = TRUE)

# Simulator --------------------------------------------------------------------
# Source tools/sim-compare.R into its own environment. Its command-line branches stay off because its commandArgs()
# sees no mode; what is left is simulate(), score(), pop_set() and the design constants.
sim_env <- new.env()
sim_env$commandArgs <- \(...) "none"
sys.source("tools/sim-compare.R", envir = sim_env)
sim_env$N_CELLS <- N_CELLS_SIM
MARKERS <- sim_env$MARKERS
BATCHES <- sim_env$BATCHES
EFFECT_SIZE <- sim_env$EFFECT_SIZE

# Conditions per task group: the default design is in group "cells" only, the other groups hold the other levels.
conditions <- function(group) {
  base <- tibble(
    level = "default",
    n_bridge = N_BRIDGE_DEFAULT,
    n_fit = 2,
    noise_sd = 0,
    anchor_rank = 1,
    cytonorm = TRUE
  )
  switch(
    group,
    cells = base |>
      bind_rows(
        base |> mutate(level = "500", n_bridge = 500),
        base |> mutate(level = "1000", n_bridge = 1000),
        base |> mutate(level = "2500", n_bridge = 2500),
        base |> mutate(level = "20000", n_bridge = 20000)
      ),
    aliquots = base |> mutate(level = "1", n_fit = 1),
    noise = base |>
      select(-noise_sd) |>
      cross_join(tibble(noise_sd = NOISE_LEVELS)) |>
      mutate(level = as.character(noise_sd)),
    anchor = base |>
      select(-anchor_rank, -cytonorm) |>
      cross_join(tibble(anchor_rank = ANCHOR_RANKS[-1], cytonorm = FALSE)) |>
      mutate(level = ANCHOR_LABELS[-1])
  )
}

# The design for one condition: bridge aliquots cut to n_bridge cells, fit aliquots shifted by the noise draw.
build_design <- function(sim, n_bridge, n_fit, noise_sd, noise_z) {
  s <- sim$samples
  x <- sim$cells
  fit_ids <- s$sample_id[s$aliquot %in% c("ref1", "ref2")[seq_len(n_fit)]]
  position <- ave(seq_len(nrow(x)), x$sample_id, FUN = seq_along)
  keep <- position <=
    if_else(x$sample_id %in% fit_ids, n_bridge, N_BRIDGE_DEFAULT)
  x <- x[keep, ]
  fit_rows <- x$sample_id %in% fit_ids
  x[fit_rows, MARKERS] <- x[fit_rows, MARKERS] +
    noise_sd * noise_z[match(x$sample_id[fit_rows], rownames(noise_z)), ]
  list(
    samples = s,
    cells = x,
    truth = sim$truth[keep, ],
    effect_pop = sim$effect_pop,
    fit_ids = fit_ids
  )
}

# Methods ----------------------------------------------------------------------
# Every arm returns a cell x marker matrix in the row order of design$cells; the fit uses ref1 (and ref2) only.
fit_bridgenorm <- function(design, anchor) {
  x <- design$cells
  s <- design$samples
  meta <- s[
    match(x$sample_id, s$sample_id),
    c("batch", "reference_id", "aliquot")
  ]
  meta$reference_id[!x$sample_id %in% design$fit_ids] <- NA
  all_cells <- bind_cols(x[c("sample_id", MARKERS)], meta)
  model <- bn_fit(
    all_cells[x$sample_id %in% design$fit_ids, ],
    markers = MARKERS,
    anchor = anchor,
    transform = list(name = "asinh", cofactor = 5),
    columns = bn_columns(aliquot = "aliquot"),
    cluster_markers = MARKERS,
    grid = sim_env$GRID,
    seed = SOM_SEED
  )
  as.matrix(bn_apply(model, all_cells)$x[MARKERS])
}

# CytoNorm with every CytoNorm.train default (15x15, nClus 10, nQ 99, goal mean), as the arm CytoNorm_default of
# tools/sim-compare.R, including its retry for uninitialised rows (a result is clean if finite, under 1e3 and equal
# to a second apply).
fit_cytonorm <- function(design) {
  x <- design$cells
  s <- design$samples
  ids <- unique(x$sample_id)
  to_fs <- \(sample_ids) {
    flowCore::flowSet(map(set_names(sample_ids), \(id) {
      flowCore::flowFrame(as.matrix(x[x$sample_id == id, MARKERS]))
    }))
  }
  out_dir <- tempfile("cytonorm_")
  cyn <- CytoNorm::CytoNorm.train(
    files = to_fs(design$fit_ids),
    labels = s$batch[match(design$fit_ids, s$sample_id)],
    channels = MARKERS,
    transformList = NULL,
    outputDir = out_dir,
    FlowSOM.params = modifyList(
      sim_env$CYN_FLOWSOM,
      list(
        xdim = sim_env$GRID_CYN_DEFAULT[[1]],
        ydim = sim_env$GRID_CYN_DEFAULT[[2]]
      )
    ),
    normParams = list(nQ = 99, goal = "mean"),
    seed = SOM_SEED
  )
  apply_once <- \() {
    normed <- CytoNorm::CytoNorm.normalize(
      cyn,
      files = to_fs(ids),
      labels = s$batch[match(ids, s$sample_id)],
      transformList = NULL,
      transformList.reverse = NULL,
      outputDir = out_dir,
      write = FALSE
    )
    out <- as.matrix(x[MARKERS])
    for (k in seq_along(ids)) {
      rows <- x$sample_id == ids[[k]]
      stopifnot("CytoNorm keeps cell counts" = nrow(normed[[k]]) == sum(rows))
      out[rows, ] <- flowCore::exprs(normed[[k]])[, MARKERS]
    }
    out
  }
  for (attempt in 0:CYN_RETRIES) {
    out <- apply_once()
    if (
      all(is.finite(out)) && max(abs(out)) < 1e3 && identical(out, apply_once())
    ) {
      return(out)
    }
  }
  stop("CytoNorm apply is not clean within the retries", call. = FALSE)
}

# Metrics ----------------------------------------------------------------------
# score() of tools/sim-compare.R (held-out EMD, effect, rmse_truth) plus the centred RMSE: the mean error per marker
# over all study cells is removed before the RMSE, so an arm that maps to another batch's scale is not penalised.
score_arm <- function(design, corrected) {
  v <- sim_env$score(design, corrected)
  study_rows <- design$cells$sample_id %in%
    design$samples$sample_id[!is.na(design$samples$condition)]
  err <- corrected[study_rows, ] - design$truth[study_rows, ]
  err <- sweep(err, 2, colMeans(err, na.rm = TRUE))
  tibble(
    heldout_emd = v[["heldout_emd"]],
    effect_error = abs(v[["effect"]] - EFFECT_SIZE),
    rmse_truth = v[["rmse_truth"]],
    rmse_centred = if_else(anyNA(err), NA_real_, sqrt(mean(err^2)))
  )
}

# Run one task -----------------------------------------------------------------

if (args[[1]] == "run") {
  task <- as.integer(args[[2]])
  group <- GROUPS[[(task - 1) %/% length(SIM_SEEDS) + 1]]
  seed <- SIM_SEEDS[[(task - 1) %% length(SIM_SEEDS) + 1]]
  sim <- sim_env$simulate(seed, "calibrated", "balanced", sim_env$pop_set(8))

  # Anchor batches by uncorrected error to truth in this seed; rank 1 must be b01
  study_rows <- sim$cells$sample_id %in%
    sim$samples$sample_id[!is.na(sim$samples$condition)]
  batch_size <- sqrt(rowMeans(
    rowsum(
      (as.matrix(sim$cells[study_rows, MARKERS]) - sim$truth[study_rows, ])^2,
      sim$cells$batch[study_rows]
    ) /
      as.vector(table(sim$cells$batch[study_rows]))
  ))
  anchors <- names(sort(batch_size))
  stopifnot(
    "rank 1 is the anchor without batch effect" = anchors[[1]] == BATCHES[[1]]
  )

  # One standard-normal draw per fit aliquot and marker, scaled by each noise level (paired across levels)
  set.seed(seed + 1e5)
  fit_all <- sim$samples$sample_id[sim$samples$aliquot %in% c("ref1", "ref2")]
  noise_z <- matrix(
    rnorm(length(fit_all) * length(MARKERS)),
    length(fit_all),
    length(MARKERS),
    dimnames = list(fit_all, MARKERS)
  )

  results <- list()
  if (group == "cells") {
    # Anchor-independent reference arms, scored once on the default design
    base <- build_design(sim, N_BRIDGE_DEFAULT, 2, 0, noise_z)
    results[["uncorrected"]] <- bind_cols(
      tibble(
        level = "reference",
        method = "uncorrected",
        anchor = NA_character_
      ),
      score_arm(base, as.matrix(base$cells[MARKERS]))
    )
    results[["oracle"]] <- bind_cols(
      tibble(level = "reference", method = "oracle", anchor = NA_character_),
      score_arm(base, base$truth)
    )
  }
  for (cond in split(conditions(group), seq_len(nrow(conditions(group))))) {
    design <- build_design(
      sim,
      cond$n_bridge,
      cond$n_fit,
      cond$noise_sd,
      noise_z
    )
    anchor <- anchors[[cond$anchor_rank]]
    # A fit that stops (an anchor with no cells in a map node, or CytoNorm's apply not clean within the retries) is
    # a result: its scores are NA and the message is kept in status
    scored_arm <- function(method, arm_anchor, fit) {
      fitted <- tryCatch(fit(), error = \(e) conditionMessage(e))
      failed <- is.character(fitted)
      bind_cols(
        tibble(level = cond$level, method = method, anchor = arm_anchor),
        score_arm(
          design,
          if (failed) {
            matrix(NA_real_, nrow(design$cells), length(MARKERS))
          } else {
            fitted
          }
        ),
        tibble(status = if (failed) fitted else "ok")
      )
    }
    results[[paste(cond$level, "bridgenorm")]] <- scored_arm(
      "bridgenorm",
      anchor,
      \() fit_bridgenorm(design, anchor)
    )
    if (cond$cytonorm) {
      results[[paste(cond$level, "CytoNorm_default")]] <- scored_arm(
        "CytoNorm_default",
        NA_character_,
        \() fit_cytonorm(design)
      )
    }
  }
  scores <- list_rbind(results) |>
    mutate(
      task = task,
      group = group,
      sim_seed = seed,
      anchor_error = batch_size[anchor],
      .before = 1
    )
  dir.create(args[[3]], showWarnings = FALSE, recursive = TRUE)
  saveRDS(scores, file.path(args[[3]], sprintf("task_%02d.rds", task)))
  quit(save = "no")
}

# Combine ----------------------------------------------------------------------
# One row per factor, level, method and seed. The default level and the reference arms are repeated in every factor,
# and CytoNorm_default (anchor-free) is repeated across the anchor levels.

if (args[[1]] == "combine") {
  stopifnot("output folder is new" = !dir.exists(args[[3]]))
  raw <- map(
    sprintf("task_%02d.rds", seq_len(length(GROUPS) * length(SIM_SEEDS))),
    \(f) readRDS(file.path(args[[2]], f))
  ) |>
    list_rbind()
  default <- raw |>
    filter(level == "default")
  reference <- raw |>
    filter(level == "reference", method == "uncorrected" | method == "oracle")
  level_rows <- raw |>
    filter(!level %in% c("default", "reference"))
  # task levels: "default" stands for DEFAULT_LEVEL
  factor_levels <- map2(LEVELS, DEFAULT_LEVEL, \(levels, default_level) {
    if_else(levels == default_level, "default", levels)
  })
  scores <- imap(factor_levels, \(levels, factor_name) {
    own <- level_rows |>
      filter(group == factor_name)
    tibble(level = levels) |>
      cross_join(distinct(raw, sim_seed)) |>
      left_join(
        bind_rows(default, own) |> select(-task, -group),
        by = c("level", "sim_seed"),
        relationship = "one-to-many"
      ) |>
      bind_rows(
        reference |>
          select(-task, -group, -level) |>
          cross_join(tibble(level = levels)) |>
          relocate(level)
      ) |>
      mutate(factor = factor_name, .before = 1)
  }) |>
    list_rbind()
  # CytoNorm_default does not depend on the anchor: repeat its default-level scores over the anchor levels
  cyn_anchor <- scores |>
    filter(
      factor == "cells",
      method == "CytoNorm_default",
      level == "default"
    ) |>
    select(-level, -factor) |>
    cross_join(tibble(level = factor_levels$anchor)) |>
    mutate(factor = "anchor", .before = 1)
  scores <- bind_rows(
    scores |> filter(!(factor == "anchor" & method == "CytoNorm_default")),
    cyn_anchor
  ) |>
    group_by(factor, level, sim_seed) |>
    mutate(emd_excess = heldout_emd - heldout_emd[method == "oracle"]) |>
    ungroup() |>
    mutate(
      level = if_else(level == "default", unname(DEFAULT_LEVEL[factor]), level)
    ) |>
    select(
      factor,
      level,
      method,
      sim_seed,
      heldout_emd,
      emd_excess,
      effect_error,
      rmse_truth,
      rmse_centred,
      anchor_error,
      status
    ) |>
    mutate(status = replace_na(status, "ok"))
  dir.create(args[[3]], recursive = TRUE)
  write_csv(scores, file.path(args[[3]], "scores.csv"))
  metrics <- c(
    "heldout_emd",
    "emd_excess",
    "effect_error",
    "rmse_truth",
    "rmse_centred"
  )
  write_csv(
    scores |>
      summarise(
        n_seeds = n(),
        n_failed = sum(status != "ok"),
        across(all_of(metrics), \(x) mean(x, na.rm = TRUE)),
        .by = c(factor, level, method)
      ),
    file.path(args[[3]], "summary.csv")
  )
  write_csv(
    scores |>
      filter(method %in% c("bridgenorm", "uncorrected", "CytoNorm_default")) |>
      select(-status, -anchor_error) |>
      pivot_longer(all_of(metrics), names_to = "metric") |>
      pivot_wider(names_from = method) |>
      summarise(
        n_seeds = n(),
        n_bridgenorm_failed = sum(is.na(bridgenorm)),
        lower_than_uncorrected = sum(bridgenorm < uncorrected, na.rm = TRUE),
        lower_than_CytoNorm_default = sum(
          bridgenorm < CytoNorm_default,
          na.rm = TRUE
        ),
        .by = c(factor, level, metric)
      ),
    file.path(args[[3]], "paired_counts.csv")
  )
  # bridgenorm at each level against bridgenorm at the default level of its factor, same seed
  bn_long <- scores |>
    filter(method == "bridgenorm") |>
    select(-status, -anchor_error) |>
    pivot_longer(all_of(metrics), names_to = "metric")
  bn_default <- bn_long |>
    filter(level == unname(DEFAULT_LEVEL[factor])) |>
    select(factor, sim_seed, metric, value_default = value)
  write_csv(
    bn_long |>
      left_join(
        bn_default,
        by = join_by(factor, sim_seed, metric),
        relationship = "many-to-one"
      ) |>
      summarise(
        n_pairs = sum(!is.na(value) & !is.na(value_default)),
        lower_than_default_level = sum(value < value_default, na.rm = TRUE),
        .by = c(factor, level, metric)
      ),
    file.path(args[[3]], "paired_vs_default.csv")
  )
}

# Plot -------------------------------------------------------------------------
# Thin lines join the arms' scores of one seed across the levels; the bar is the mean over seeds. Distances start at 0.

if (args[[1]] == "plot") {
  scores <- read_csv(
    file.path(args[[2]], "scores.csv"),
    col_types = cols(level = col_character(), .default = col_guess())
  )
  metric_labels <- c(
    heldout_emd = "Held-out EMD",
    emd_excess = "EMD above no batch effect",
    rmse_truth = "Error to truth (RMSE)",
    rmse_centred = "Centred RMSE",
    effect_error = "Effect error"
  )
  panels <- list(
    cells = c("heldout_emd", "emd_excess", "rmse_truth", "effect_error"),
    aliquots = c("heldout_emd", "emd_excess", "rmse_truth", "effect_error"),
    noise = c("heldout_emd", "emd_excess", "rmse_truth", "effect_error"),
    anchor = c("heldout_emd", "emd_excess", "rmse_centred", "effect_error")
  )
  x_titles <- c(
    cells = "Bridge cells per aliquot",
    aliquots = "Fit aliquots per batch",
    noise = "Aliquot-level noise SD",
    anchor = "Anchor batch by size of its batch effect"
  )
  dodge <- position_dodge(width = 0.6)
  for (factor_name in names(panels)) {
    plot_data <- scores |>
      filter(factor == factor_name, method %in% names(METHOD_COLOURS)) |>
      pivot_longer(all_of(panels[[factor_name]]), names_to = "metric") |>
      mutate(
        level = fct(level, levels = LEVELS[[factor_name]]),
        method = fct(method, levels = names(METHOD_COLOURS)),
        metric = fct(
          unname(metric_labels[metric]),
          levels = unname(metric_labels[panels[[factor_name]]])
        )
      )
    # Seeds in which an arm stopped have no score; they are counted at the foot of the first panel
    failures <- plot_data |>
      filter(metric == first(levels(metric)), status != "ok") |>
      summarise(label = str_c(n(), " failed"), .by = c(level, method))
    p <- ggplot(
      plot_data,
      aes(level, value, colour = method, group = interaction(method, sim_seed))
    ) +
      geom_line(linewidth = 0.25, alpha = 0.5, position = dodge) +
      geom_point(size = 0.6, alpha = 0.6, position = dodge) +
      stat_summary(
        aes(group = method),
        fun = mean,
        geom = "point",
        shape = "-",
        size = 9,
        colour = "black",
        position = dodge
      ) +
      geom_text(
        data = failures,
        aes(level, 0, label = label, colour = method),
        position = dodge,
        angle = 90,
        hjust = 0,
        vjust = 0.5,
        size = 2.5,
        inherit.aes = FALSE,
        show.legend = FALSE
      ) +
      facet_wrap(vars(metric), nrow = 1, scales = "free_y") +
      scale_colour_manual(values = METHOD_COLOURS) +
      expand_limits(y = 0) +
      labs(
        x = x_titles[[factor_name]],
        y = NULL,
        colour = NULL,
        caption = "Thin lines: one simulation seed (411-420). Black bar: mean over seeds with a score."
      ) +
      theme_bw(base_size = 9) +
      theme(legend.position = "bottom")
    ggsave(
      file.path(args[[3]], sprintf("fig_%s.png", factor_name)),
      p,
      width = 10,
      height = 3.4,
      dpi = 150
    )
  }
}
