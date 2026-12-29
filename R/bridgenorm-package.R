#' bridgenorm: batch correction for cytometry from bridge samples
#'
#' bridgenorm removes batch effects from cytometry data with bridge samples,
#' reference material from one donor that is measured in every batch.
#' \code{\link{bn_fit}} learns a frozen bridge model from bridge cells only and
#' maps every batch onto an anchor batch; study cells never enter the fit, and
#' frozen bridge effects never change when late batches arrive.
#' \code{\link{bn_apply}} applies the frozen bridge maps to data frames or
#' \code{SingleCellExperiment} objects (\code{align = "none"} by default) and
#' optionally adapts study-cell corrections (\code{align = "auto"},
#' \code{"lambda"}, or \code{"full"}) via covariate-protected Empirical Bayes
#' study alignment while keeping bridge cells at their exact frozen values.
#'
#' @details
#' Five exported functions cover the entire lifecycle:
#' \enumerate{
#'   \item \code{\link{bn_check}} reports bridges, reference cells and bridge
#'     noise so you can verify your design and choose the anchor.
#'   \item \code{\link{bn_fit}} fits a frozen anchor node-quantile model from
#'     bridge cells using equal-weighted shared-donor quantile maps.
#'   \item \code{\link{bn_apply}} applies the frozen bridge model to a cell
#'     table or \code{SingleCellExperiment}.
#'   \item \code{\link{bn_extend}} adds quantile maps for batches measured later
#'     without altering earlier batches.
#'   \item \code{\link{bn_evaluate}} scores the correction, including held-out
#'     bridge samples, repeat-donor concordance, OOD distances and tail
#'     extrapolation.
#' }
#' \code{\link[ggplot2]{autoplot}} draws the results of \code{bn_check()},
#' \code{bn_apply()} and \code{bn_evaluate()}; see
#' \code{\link{bridgenorm-autoplot}}. Store a model with \code{saveRDS()};
#' \code{bn_apply()} checks its digest.
#'
#' @references
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A. \doi{10.1002/cyto.a.23904}
#'
#' Pedersen CB et al. 2022. cyCombine allows for robust integration of
#' single-cell cytometry datasets within and across technologies. Nat Commun.
#' \doi{10.1038/s41467-022-29383-5}
#' @seealso \code{\link{bn_check}}, \code{\link{bn_fit}},
#'   \code{\link{bn_apply}}, \code{\link{bn_extend}},
#'   \code{\link{bn_evaluate}}.
#' @importFrom dplyr .data
#' @importFrom Rcpp sourceCpp
#' @useDynLib bridgenorm, .registration = TRUE
"_PACKAGE"
