# Internal column-name mapping stored in model$columns.
.bn_columns <- function(
  sample = "sample_id",
  batch = "batch",
  reference = "reference_id",
  aliquot = NULL,
  population = NULL
) {
  cols <- list(
    sample = sample,
    batch = batch,
    reference = reference,
    aliquot = aliquot,
    population = population
  )
  for (nm in names(cols)) {
    v <- cols[[nm]]
    if (is.null(v) && nm %in% c("aliquot", "population")) {
      next
    }
    if (!is.character(v) || length(v) != 1 || is.na(v) || !nzchar(v)) {
      stop(
        sprintf("'%s' must be one column name.", nm),
        call. = FALSE
      )
    }
  }
  structure(cols, class = "bn_columns")
}

.bn_check_columns <- function(columns) {
  if (!inherits(columns, "bn_columns")) {
    stop("'columns' must be a valid column specification.", call. = FALSE)
  }
  columns
}
