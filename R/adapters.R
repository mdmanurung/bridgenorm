# S3 method for applying a frozen model to a SingleCellExperiment.

.bn_has_pkg <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

#' @rdname bn_apply
#' @param assay For \code{SingleCellExperiment} input, name of the input assay
#'   holding transformed marker values. Default \code{"exprs"}.
#' @param output_assay For \code{SingleCellExperiment} input, name of the output
#'   assay to write corrected values into. Default \code{"bridgenorm"}.
#' @export
bn_apply.SingleCellExperiment <- function(
  model,
  x,
  align = c("none", "auto", "full", "lambda"),
  covariates = NULL,
  donor = NULL,
  assay = "exprs",
  output_assay = "bridgenorm",
  ...
) {
  if (
    !.bn_has_pkg("SingleCellExperiment") ||
      !.bn_has_pkg("SummarizedExperiment") ||
      !.bn_has_pkg("S4Vectors")
  ) {
    stop(
      "bn_apply() on a SingleCellExperiment requires 'SingleCellExperiment', 'SummarizedExperiment', and 'S4Vectors'.",
      call. = FALSE
    )
  }
  # nocov start
  .bn_check_model(model)
  if (
    !is.character(assay) ||
      length(assay) != 1 ||
      is.na(assay) ||
      !(assay %in% SummarizedExperiment::assayNames(x))
  ) {
    stop(
      sprintf("Assay '%s' not found in 'x'.", as.character(assay)[1]),
      call. = FALSE
    )
  }
  if (
    !is.character(output_assay) ||
      length(output_assay) != 1 ||
      is.na(output_assay) ||
      !nzchar(output_assay)
  ) {
    stop("'output_assay' must be a single non-empty string.", call. = FALSE)
  }
  mat <- t(as.matrix(SummarizedExperiment::assay(x, assay)))
  cd <- as.data.frame(SummarizedExperiment::colData(x))
  miss <- setdiff(model$markers, colnames(mat))
  if (length(miss) > 0) {
    stop(
      sprintf(
        "Assay '%s' is missing marker(s): %s.",
        assay,
        paste(miss, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  df <- cbind(
    cd,
    as.data.frame(mat[, model$markers, drop = FALSE], check.names = FALSE)
  )
  res <- bn_apply.default(
    model = model,
    x = df,
    align = if (missing(align)) "none" else align,
    covariates = covariates,
    donor = donor,
    ...
  )
  out_mat <- t(as.matrix(res$x[, model$markers, drop = FALSE]))
  full_out <- as.matrix(SummarizedExperiment::assay(x, assay))
  full_out[model$markers, ] <- out_mat
  SummarizedExperiment::assay(x, output_assay) <- full_out
  S4Vectors::metadata(x)$bridgenorm <- list(
    actions = res$actions,
    lambda = res$lambda,
    residual = res$residual
  )
  x
  # nocov end
}
