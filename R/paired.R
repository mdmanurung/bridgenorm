# Paired-shift fit: the baseline every bridgenorm model must beat.

# bn_fit(method = "paired") on the internal input form, with the rule for goal summaries the anchor has and the
# goal lacks: "stop" for user fits, "drop" for the node fits inside the node-quantile fit, whose dropped nodes take
# the global fallback.
.bn_fit_paired <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  min_cells = 50,
  unbridged = "abstain",
  target = "anchor",
  goal_batches = NULL,
  sample_ids = NULL,
  goal_lacking = "stop"
) {
  .bn_stop_missing(c(
    x = missing(x),
    samples = missing(samples),
    population = missing(population),
    markers = missing(markers),
    transform = missing(transform),
    anchor = missing(anchor)
  ))
  .bn_check_choice(
    unbridged,
    "unbridged",
    c("stop", "abstain"),
    what = "bn_fit"
  )
  .bn_check_target(target)
  samples <- .bn_check_samples(samples)
  goal_batches <- .bn_check_goal_batches(goal_batches, target, samples)
  # Paired shift has no hierarchy; every batch sits in one study.
  hierarchy <- data.frame(
    batch = sort(unique(as.character(samples$batch))),
    study = "all"
  )
  com <- .bn_fit_common(
    x,
    samples,
    population,
    markers,
    transform,
    anchor,
    hierarchy,
    min_cells,
    sample_ids,
    "bn_fit"
  )
  s <- .bn_summaries(
    com$d$xm,
    com$d$cells,
    as.integer(min_cells),
    with_var = FALSE
  )
  if (nrow(s$summ) == 0) {
    stop("No reference summary has at least min_cells cells.", call. = FALSE)
  }
  com$bridges <- .bn_bridges_after_min_cells(com$batches, s$summ, anchor)
  unbridged_batches <- .bn_gate(com$bridges, unbridged)
  donor <- .bn_donor_level(s$summ)
  # Unbridged batches never shape a virtual target; goal batches that are unbridged are dropped.
  targets <- .bn_targets(
    donor[!donor$batch %in% unbridged_batches, , drop = FALSE],
    anchor,
    target,
    goal = goal_batches,
    lacking = goal_lacking
  )
  effects <- .bn_paired_effects(donor, targets, "fit")
  if (target == "anchor") {
    effects$support[effects$batch == anchor] <- "anchor"
  }
  effects <- effects[!effects$batch %in% unbridged_batches, , drop = FALSE]
  .bn_freeze(
    "paired_shift",
    c(
      list(unbridged = unbridged, target = target),
      if (!is.null(goal_batches)) list(goal_batches = goal_batches)
    ),
    com,
    anchor,
    min_cells,
    effects,
    targets,
    s$excluded
  )
}
