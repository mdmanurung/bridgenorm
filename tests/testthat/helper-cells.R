# Adapters for tests: each takes a cell matrix x, a sample table and a population vector, builds one cell table
# (batch, reference_id, aliquot and population columns) and calls the cell-table API.

build_cells <- function(x, samples, population, sample_ids = NULL) {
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

aliquot_name <- function(samples) if ("aliquot" %in% names(samples)) "aliquot"

fit_cells <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  grid,
  cluster_markers,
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
  shrink_target = "value",
  meta_clusters = NULL,
  shift_shrink_k = NULL,
  table_min_cells = NULL
) {
  bn_fit(
    build_cells(x, samples, population, sample_ids),
    markers = markers,
    anchor = anchor,
    transform = transform,
    cluster_markers = cluster_markers,
    grid = grid,
    seed = seed,
    target = target,
    goal_batches = goal_batches,
    columns = bn_columns(
      aliquot = aliquot_name(samples),
      population = "population"
    ),
    control = bn_control(
      min_cells = min_cells,
      unbridged = unbridged,
      train_cells = train_cells,
      rlen = rlen,
      fallback = fallback,
      quantile_probs = quantile_probs,
      shrink_k = shrink_k,
      shrink_target = shrink_target,
      meta_clusters = meta_clusters,
      shift_shrink_k = shift_shrink_k,
      table_min_cells = table_min_cells
    )
  )
}

fit_paired_cells <- function(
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
    build_cells(x, samples, population, sample_ids),
    markers = markers,
    anchor = anchor,
    transform = transform,
    method = "paired",
    target = target,
    goal_batches = goal_batches,
    columns = bn_columns(
      aliquot = aliquot_name(samples),
      population = "population"
    ),
    control = bn_control(min_cells = min_cells, unbridged = unbridged)
  )
}

# Corrected values in the input's own shape and columns. 'transform' is accepted and ignored: the API reads the
# model's.
apply_cells <- function(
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
    build_cells(x, samples, population, sample_ids),
    unsupported = unsupported
  )
  out <- res$x[colnames(x)]
  res$x <- if (is.matrix(x)) as.matrix(out) else tibble::as_tibble(out)
  if (is.data.frame(x) && !tibble::is_tibble(x)) {
    res$x <- as.data.frame(res$x)
  }
  res
}

extend_cells <- function(model, x, samples, population, sample_ids = NULL) {
  bn_extend(model, build_cells(x, samples, population, sample_ids))
}

reference_noise_cells <- function(
  x,
  samples,
  population,
  markers,
  transform = NULL,
  min_cells = 50,
  sample_ids = NULL
) {
  bn_check(
    build_cells(x, samples, population, sample_ids),
    anchor = samples$batch[[1]],
    markers = markers,
    columns = bn_columns(
      aliquot = aliquot_name(samples),
      population = "population"
    ),
    control = bn_control(min_cells = min_cells)
  )$noise
}
