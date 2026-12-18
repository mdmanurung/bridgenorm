# Internal paired-shift fit used for pass 1 and pass 2 node shifts.
.bn_fit_paired <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  min_cells = 50,
  unbridged = "abstain",
  sample_ids = NULL,
  allow_empty = FALSE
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
  samples <- .bn_check_samples(samples)
  com <- .bn_fit_common(
    x,
    samples,
    population,
    markers,
    transform,
    anchor,
    min_cells,
    sample_ids
  )
  s <- .bn_summaries(
    com$d$xm,
    com$d$cells,
    as.integer(min_cells),
    with_var = FALSE
  )
  if (nrow(s$summ) == 0) {
    if (!allow_empty) {
      stop("No reference summary has at least min_cells cells.", call. = FALSE)
    }
    com$bridges <- .bn_bridges_after_min_cells(com$batches, s$summ, anchor)
    targets <- tibble::tibble(
      population = character(),
      marker = character(),
      reference_id = character(),
      target = numeric(),
      n_aliquots_anchor = integer()
    )
    effects <- .bn_empty_effects()
    return(.bn_freeze(
      "paired_shift",
      list(unbridged = unbridged),
      com,
      anchor,
      min_cells,
      effects,
      targets,
      s$excluded
    ))
  }
  com$bridges <- .bn_bridges_after_min_cells(com$batches, s$summ, anchor)
  unbridged_batches <- .bn_gate(com$bridges, unbridged)
  donor <- .bn_donor_level(s$summ)
  targets <- .bn_targets(
    donor[!donor$batch %in% unbridged_batches, , drop = FALSE],
    anchor
  )
  effects <- .bn_paired_effects(donor, targets, "fit")
  effects$support[effects$batch == anchor] <- "anchor"
  effects <- effects[!effects$batch %in% unbridged_batches, , drop = FALSE]
  .bn_freeze(
    "paired_shift",
    list(unbridged = unbridged),
    com,
    anchor,
    min_cells,
    effects,
    targets,
    s$excluded
  )
}
