#' bridgenorm: batch correction for cytometry from bridge samples
#'
#' bridgenorm removes batch effects from cytometry data with bridge samples,
#' reference material from one donor that is measured in every batch. It learns
#' each batch's effect from bridge cells only and maps every batch onto an anchor
#' batch. Study cells are corrected but never enter a fit. A fitted model is
#' frozen, so late batches never change earlier corrections.
#'
#' @details
#' The eight exports follow one lifecycle.
#' \enumerate{
#'   \item \code{\link{bn_columns}} names the columns of your cell table, and
#'     \code{\link{bn_control}} holds the tuning settings.
#'   \item \code{\link{bn_check}} reports bridges, reference cells and bridge
#'     noise, so you can choose the anchor.
#'   \item \code{\link{bn_fit}} fits a frozen model from bridge cells.
#'   \item \code{\link{bn_apply}} corrects cells with the model.
#'   \item \code{\link{bn_extend}} adds quantile maps for batches measured later.
#'   \item \code{\link{bn_evaluate}} scores the correction, on held-out bridge
#'     samples if you ask.
#'   \item \code{\link{bn_explore}} opens a Shiny app that refits on a subsample,
#'     to try settings.
#'   \item \code{\link{bn_transfer}} (experimental) adapts an applied correction
#'     to study samples via between-batch sensitivity rescaling (\code{lambda})
#'     and Empirical Bayes residual batch alignment (\code{residual = "eb"}).
#' }
#' \code{\link[ggplot2]{autoplot}} draws the results of \code{bn_check()},
#' \code{bn_apply()} and \code{bn_evaluate()}; see
#' \code{\link{bridgenorm-autoplot}}. Store a model with \code{saveRDS()};
#' \code{bn_apply()} checks its digest.
#'
#' Settings that depend on your data (anchor, transform, cluster markers, SOM
#' grid, seed) have no default. The other settings have benchmarked defaults in
#' \code{\link{bn_control}}; check them on new data.
#'
#' The guide at \url{https://mdmanurung.github.io/bridgenorm/} walks through
#' the lifecycle chapter by chapter, on simulated data.
#'
#' @references
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A. \doi{10.1002/cyto.a.23904}
#'
#' Pedersen CB et al. 2022. cyCombine allows for robust integration of
#' single-cell cytometry datasets within and across technologies. Nat Commun.
#' \doi{10.1038/s41467-022-29383-5}
#' @seealso \code{\link{bn_check}} to start with your bridge design,
#'   \code{\link{bn_fit}} for the method.
#' @importFrom dplyr .data
#' @importFrom Rcpp sourceCpp
#' @useDynLib bridgenorm, .registration = TRUE
"_PACKAGE"
