#' bridgenorm: cytometry batch correction from bridge samples
#'
#' Check the design with \code{\link{bn_check}}, fit a frozen model with
#' \code{\link{bn_fit}} and correct cells with \code{\link{bn_apply}}. Add
#' quantile maps for batches measured later with \code{\link{bn_extend}}.
#' Store a model with \code{saveRDS()}; \code{bn_apply()} checks its digest.
#'
#' Settings that depend on the data (anchor, SOM grid, cluster markers, seed,
#' transform) have no default. The other settings have benchmarked defaults
#' in \code{\link{bn_control}}; check them on new data.
#'
#' @keywords internal
#' @importFrom dplyr .data
#' @importFrom Rcpp sourceCpp
#' @useDynLib bridgenorm, .registration = TRUE
"_PACKAGE"
