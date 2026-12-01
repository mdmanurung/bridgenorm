#' bridgenorm: cytometry batch correction from bridge samples
#'
#' bridgenorm corrects batch effects in cytometry data with bridge samples:
#' reference material from one donor, measured in every batch. It learns each
#' batch's effect from bridge cells only and maps every batch onto an anchor
#' batch. Study cells are corrected but never enter a fit.
#'
#' The eight exports follow one lifecycle:
#' \enumerate{
#'   \item \code{\link{bn_columns}} and \code{\link{bn_control}} name the
#'     columns of your cell table and hold the tuning settings.
#'   \item \code{\link{bn_check}} reports bridges, reference cells and bridge
#'     noise, so you can choose the anchor batch.
#'   \item \code{\link{bn_fit}} fits a frozen model from bridge cells.
#'   \item \code{\link{bn_apply}} corrects cells with the frozen model.
#'   \item \code{\link{bn_extend}} adds quantile maps for batches measured
#'     later.
#'   \item \code{\link{bn_evaluate}} scores the correction before and after,
#'     on held-out bridge samples if you ask.
#'   \item \code{\link{bn_explore}} opens a Shiny app that refits on a
#'     subsample to try settings.
#' }
#' \code{\link[ggplot2]{autoplot}} draws the results of \code{bn_check()},
#' \code{bn_apply()} and \code{bn_evaluate()}; see
#' \code{\link{bridgenorm-autoplot}}. Store a model with \code{saveRDS()};
#' \code{bn_apply()} checks its digest.
#'
#' Settings that depend on the data (anchor, SOM grid, cluster markers, seed,
#' transform) have no default. The other settings have benchmarked defaults in
#' \code{\link{bn_control}}; check them on new data.
#'
#' The articles at \url{https://mdmanurung.github.io/bridgenorm/} walk through
#' the lifecycle on simulated data.
#'
#' @keywords internal
#' @importFrom dplyr .data
#' @importFrom Rcpp sourceCpp
#' @useDynLib bridgenorm, .registration = TRUE
"_PACKAGE"
