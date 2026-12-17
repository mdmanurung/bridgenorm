#' Name the columns of the cell table
#'
#' Say once which columns of your cell table hold the sample id, the batch, the
#' reference id and, optionally, the aliquot and the population. Pass the result
#' as \code{columns} to \code{\link{bn_check}}, \code{\link{bn_fit}},
#' \code{\link{bn_evaluate}} and \code{\link{bn_explore}}. A fitted model stores
#' it as \code{model$columns}, so \code{\link{bn_apply}} and
#' \code{\link{bn_extend}} need no columns argument.
#'
#' @param sample Column with the sample id. Default \code{"sample_id"}.
#' @param batch Column with the batch. Default \code{"batch"}.
#' @param reference Column with the reference id, the bridge donor; \code{NA} for
#'   study cells. Default \code{"reference_id"}.
#' @param aliquot \code{NULL} (default), or the column with the aliquot, the
#'   bridge well. Without it, all cells of one reference id in one batch form one
#'   summary.
#' @param population \code{NULL} (default, one population), or the column with
#'   population labels that were fixed before correction. \code{\link{bn_fit}}
#'   fits effects per SOM node, and the labels set the batch-wide fallback shift
#'   when a node has no effect of its own. \code{\link{bn_apply}} and
#'   \code{\link{bn_evaluate}} group study-alignment estimates and study
#'   diagnostics by \code{population}.
#'
#' @return A list of class \code{bn_columns} with the elements \code{sample},
#'   \code{batch}, \code{reference}, \code{aliquot} and \code{population}. The
#'   last two are \code{NULL} when unused.
#' @examples
#' bn_columns(aliquot = "aliquot")
#' @seealso \code{\link{bn_control}} for the tuning settings,
#'   \code{\link{bn_check}} to look at the bridges next, \code{\link{bn_fit}}.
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
