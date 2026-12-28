#' bridgenorm: batch correction for cytometry from bridge samples
#'
#' bridgenorm removes batch effects from cytometry data with bridge samples,
#' reference material from one donor that is measured in every batch.
#' \code{\link{bn_fit}} learns a frozen bridge model from bridge cells only and
#' maps every batch onto an anchor batch; study cells never enter the fit, and
#' frozen bridge effects never change when late batches arrive.
#' \code{\link{bn_apply}} applies the frozen bridge maps to every cell
#' (\code{align = "none"} by default) and can optionally adapt study-cell
#' corrections (\code{align = "auto"}, \code{"lambda"}, or \code{"full"}) via
#' covariate-protected Empirical Bayes study alignment while keeping bridge
#' cells at their exact frozen values.
#'
#' @details
#' Ten exported functions cover one lifecycle plus optional ecosystem adapters.
#' \enumerate{
#'   \item \code{\link{bn_columns}} names the columns of your cell table, and
#'     \code{\link{bn_control}} holds the tuning settings.
#'   \item \code{\link{bn_check}} reports bridges, reference cells and bridge
#'     noise, so you can choose the anchor.
#'   \item \code{\link{bn_fit}} fits a frozen anchor node-quantile model from
#'     bridge cells using equal-weighted shared-donor quantile maps.
#'   \item \code{\link{bn_apply}} applies the frozen bridge model to all cells
#'     (\code{align = "none"} by default) and optionally adapts study-cell
#'     corrections via positive-part Empirical Bayes sensitivity rescaling
#'     (\code{lambda}, locked to 1 on \code{cluster_markers}) and Empirical
#'     Bayes residual batch alignment (\code{gamma}). For large cohorts or
#'     Bioconductor workflows, \code{\link{bn_apply_fcs}} streams FCS files in
#'     two passes (\pkg{flowCore}) and \code{\link{bn_apply_sce}} applies a
#'     model to a \code{SingleCellExperiment}.
#'   \item \code{\link{bn_extend}} adds quantile maps for batches measured later.
#'   \item \code{\link{bn_evaluate}} scores the correction, including held-out
#'     bridge samples, repeat-donor concordance, OOD distances and tail
#'     extrapolation.
#'   \item \code{\link{bn_explore}} opens a Shiny app that refits on a subsample,
#'     to try settings.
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
