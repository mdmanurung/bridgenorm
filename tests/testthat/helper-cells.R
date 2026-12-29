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
  sample_ids = NULL,
  shrink_target = "value"
) {
  cells <- build_cells(x, samples, population, sample_ids)
  cols <- .bn_columns(
    aliquot = aliquot_name(samples),
    population = "population"
  )
  inp <- .bn_input(cells, cols, markers)
  model <- .bn_fit_quantile(
    cells,
    inp$samples,
    inp$population,
    markers,
    transform = transform,
    anchor = anchor,
    grid = grid,
    cluster_markers = cluster_markers,
    seed = seed,
    min_cells = min_cells,
    unbridged = unbridged,
    train_cells = train_cells,
    rlen = rlen,
    fallback = fallback,
    quantile_probs = quantile_probs,
    shrink_k = shrink_k,
    sample_ids = inp$sample_ids,
    shrink_target = shrink_target,
    interp = "linear"
  )
  model$refit <- list(
    cluster_markers = cluster_markers,
    grid = grid,
    seed = seed,
    min_cells = min_cells
  )
  .bn_set_columns(model, cols)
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
  sample_ids = NULL
) {
  bridgenorm:::.bn_fit_paired(
    x,
    samples,
    population,
    markers,
    transform,
    anchor,
    min_cells = min_cells,
    unbridged = unbridged,
    sample_ids = if (is.null(sample_ids)) x$sample_id else sample_ids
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
  # Internal component models (.bn_fit_nodes()) carry no column names, and bn_apply() no longer takes
  # unsupported = "error"; apply those on the internal form.
  if (is.null(model$columns) || !identical(unsupported, "abstain")) {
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
    build_cells(x, samples, population, sample_ids)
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
    aliquot = aliquot_name(samples),
    population = "population",
    min_cells = min_cells
  )$noise
}
