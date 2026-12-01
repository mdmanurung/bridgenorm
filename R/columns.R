#' Name the columns of the cell table
#'
#' Say once which columns of your cell table hold the sample id, the batch, the
#' reference id and, optionally, the aliquot and the population.
#' \code{\link{bn_check}}, \code{\link{bn_fit}} and \code{\link{bn_evaluate}}
#' take the result as \code{columns}. A model stores it
#' (\code{model$columns}), so \code{\link{bn_apply}} and \code{\link{bn_extend}}
#' need no columns argument.
#'
#' @param sample Column with the sample id.
#' @param batch Column with the batch.
#' @param reference Column with the reference id, the bridge donor (\code{NA}
#'   for study cells).
#' @param aliquot \code{NULL}, or the column with the aliquot (bridge well) of
#'   each reference sample. Without it all cells of one reference in one batch
#'   form one summary.
#' @param population \code{NULL} (one population), or the column with
#'   population labels frozen before correction. With \code{"paired"}, effects
#'   are fitted per population. With \code{"node_quantile"}, effects are fitted
#'   per SOM node, and population labels set the batch-wide shift that a node
#'   without its own effect falls back to.
#'
#' @return A list of class \code{bn_columns} with one element per argument.
#' @examples
#' bn_columns(aliquot = "aliquot")
#' @seealso \code{\link{bn_control}}, \code{\link{bn_check}},
#'   \code{\link{bn_fit}}, \code{\link{bn_evaluate}}
#' @export
bn_columns <- function(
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
        sprintf("bn_columns(): '%s' must be one column name.", nm),
        call. = FALSE
      )
    }
  }
  structure(cols, class = "bn_columns")
}

#' @export
print.bn_columns <- function(x, ...) {
  cat("<bn_columns>\n")
  shown <- vapply(
    x,
    function(v) if (is.null(v)) "(none)" else v,
    character(1)
  )
  cat(paste0("  ", format(names(shown)), " : ", shown), sep = "\n")
  invisible(x)
}

# The columns argument of an exported function: a bn_columns list, or stop.
.bn_check_columns <- function(columns) {
  if (!inherits(columns, "bn_columns")) {
    stop("'columns' must come from bn_columns().", call. = FALSE)
  }
  columns
}
