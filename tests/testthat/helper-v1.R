# 1.x call forms over the 2.0.0 API, so the behaviour tests keep their inputs: a cell table plus a sample table
# and a population vector become one cell table with batch, reference_id, aliquot and population columns.

v1_cells <- function(x, samples, population, sample_ids = NULL) {
  df <- as.data.frame(x)
  if (!is.null(sample_ids)) {
    df$sample_id <- sample_ids
  }
  m <- match(df$sample_id, samples$sample_id)
  df$batch <- samples$batch[m]
  df$reference_id <- samples$reference_id[m]
  if ("aliquot" %in% names(samples)) {
    df$aliquot <- samples$aliquot[m]
  }
  df$population <- population
  df
}

v1_aliquot <- function(samples) if ("aliquot" %in% names(samples)) "aliquot"

bn_fit_v1 <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  grid,
  mapping_markers,
  seed,
  min_cells = 50,
  unbridged = "abstain",
  train_cells = 500,
  rlen = 100,
  fallback = "global",
  quantile_probs = seq(0.025, 0.975, length.out = 21),
  shrink_k = 1000,
  target = "anchor",
  goal_batches = NULL,
  sample_ids = NULL,
  shrink_target = "value"
) {
  bn_fit(
    v1_cells(x, samples, population, sample_ids),
    markers = markers,
    anchor = anchor,
    transform = transform,
    cluster_markers = mapping_markers,
    grid = grid,
    seed = seed,
    target = target,
    goal_batches = goal_batches,
    aliquot_col = v1_aliquot(samples),
    population_col = "population",
    control = bn_control(
      min_cells = min_cells,
      unbridged = unbridged,
      train_cells = train_cells,
      rlen = rlen,
      fallback = fallback,
      quantile_probs = quantile_probs,
      shrink_k = shrink_k,
      shrink_target = shrink_target
    )
  )
}

bn_fit_paired_v1 <- function(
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
  sample_ids = NULL
) {
  bn_fit(
    v1_cells(x, samples, population, sample_ids),
    markers = markers,
    anchor = anchor,
    transform = transform,
    method = "paired",
    target = target,
    goal_batches = goal_batches,
    aliquot_col = v1_aliquot(samples),
    population_col = "population",
    control = bn_control(min_cells = min_cells, unbridged = unbridged)
  )
}

# Corrected values in the input's own shape and columns. 'transform' is accepted and ignored: 2.0.0 reads the
# model's.
bn_apply_v1 <- function(
  model,
  x,
  samples,
  population,
  transform = NULL,
  unsupported = "abstain",
  sample_ids = NULL
) {
  # Internal component models (.bn_fit_nodes()) carry no column names: apply them on the internal form.
  if (is.null(model$columns)) {
    ids <- if (is.null(sample_ids)) x$sample_id else sample_ids
    return(.bn_apply(
      model,
      x,
      samples,
      population,
      model$transform,
      unsupported,
      ids
    ))
  }
  res <- bn_apply(
    model,
    v1_cells(x, samples, population, sample_ids),
    unsupported = unsupported
  )
  out <- res$x[colnames(x)]
  res$x <- if (is.matrix(x)) as.matrix(out) else tibble::as_tibble(out)
  if (is.data.frame(x) && !tibble::is_tibble(x)) {
    res$x <- as.data.frame(res$x)
  }
  res
}

bn_extend_v1 <- function(model, x, samples, population, sample_ids = NULL) {
  bn_extend(model, v1_cells(x, samples, population, sample_ids))
}

bn_reference_noise_v1 <- function(
  x,
  samples,
  population,
  markers,
  transform = NULL,
  min_cells = 50,
  sample_ids = NULL
) {
  bn_check(
    v1_cells(x, samples, population, sample_ids),
    anchor = samples$batch[[1]],
    markers = markers,
    aliquot_col = v1_aliquot(samples),
    population_col = "population",
    min_cells = min_cells
  )$noise
}
