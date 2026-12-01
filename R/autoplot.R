# autoplot() methods for bn_check, bn_result and bn_evaluation. ggplot2 is in Suggests: the methods are registered
# when its namespace loads (see .onLoad()), and every call into it is qualified.

.bn_need_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("autoplot() needs the ggplot2 package.", call. = FALSE)
  }
}

# Register the autoplot methods with ggplot2's generic; a no-op until its namespace is loaded.
.bn_register_autoplot <- function() {
  if (!isNamespaceLoaded("ggplot2")) {
    return(invisible(FALSE))
  }
  env <- asNamespace("ggplot2")
  ns <- asNamespace("bridgenorm")
  for (cls in c("bn_check", "bn_result", "bn_evaluation")) {
    registerS3method(
      "autoplot",
      cls,
      get(paste0("autoplot.", cls), envir = ns),
      envir = env
    )
  }
  invisible(TRUE)
}

.onLoad <- function(libname, pkgname) {
  if (isNamespaceLoaded("ggplot2")) {
    .bn_register_autoplot()
  } else {
    setHook(
      packageEvent("ggplot2", "onLoad"),
      function(...) .bn_register_autoplot()
    )
  }
}

#' Plot a check, a result or an evaluation
#'
#' \code{\link[ggplot2]{autoplot}} methods for the three result objects of the
#' lifecycle. Each takes \code{type} and returns a ggplot built with
#' \code{ggplot2::theme_bw()}, so you can add layers and scales. They need the
#' ggplot2 package.
#'
#' @details
#' Plot types by object:
#' \describe{
#'   \item{\code{bn_check}}{\code{"bridges"} (default): a tile per batch and
#'     reference id, filled by the cells measured; grey means not measured.
#'     \code{"noise"}: \code{loo_z} per batch and marker. \code{"cells"}: cells per
#'     reference sample, with the \code{min_cells} line.}
#'   \item{\code{bn_result}}{\code{"coverage"} (default): the share of each batch's
#'     cells by final action; see \code{\link{bn_evaluate}}.}
#'   \item{\code{bn_evaluation}}{\code{"emd"} (default): bridge EMD per marker,
#'     batch pair and arm, one panel per reference id. \code{"variance"}: percent
#'     of variance per component, arm and feature set. \code{"coverage"}: as for a
#'     \code{bn_result}. \code{"holdout"}: M1 of the held-out reference ids,
#'     uncorrected and refit. \code{"mad"}: the MAD of each label, batch and marker
#'     before and after the correction, with the identity line.}
#' }
#'
#' @name bridgenorm-autoplot
#' @aliases autoplot.bn_check autoplot.bn_result autoplot.bn_evaluation
#' @usage
#' \method{autoplot}{bn_check}(object, type = c("bridges", "noise", "cells"), ...)
#'
#' \method{autoplot}{bn_result}(object, type = "coverage", ...)
#'
#' \method{autoplot}{bn_evaluation}(object, type = c("emd", "variance", "coverage", "holdout", "mad"), ...)
#' @param object A \code{bn_check} from \code{\link{bn_check}}, a \code{bn_result}
#'   from \code{\link{bn_apply}} or a \code{bn_evaluation} from
#'   \code{\link{bn_evaluate}}.
#' @param type The plot to draw; see Details. The first value is the default.
#' @param ... Not used.
#' @return A ggplot object.
#' @example inst/examples/bn-toy.R
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   chk <- bn_check(cells, anchor = "b1", columns = bn_columns(aliquot = "aliquot"))
#'   ggplot2::autoplot(chk, type = "bridges")
#' }
#' @seealso \code{\link{bn_check}}, \code{\link{bn_apply}} and
#'   \code{\link{bn_evaluate}} make the objects. \code{\link{bridgenorm-print}}
#'   prints them.
NULL

#' Print a bridgenorm object
#'
#' Every object of the lifecycle prints a short summary: \code{bn_columns}, the
#' \code{bn_check} of \code{\link{bn_check}}, the frozen models of
#' \code{\link{bn_fit}}, the \code{bn_result} of \code{\link{bn_apply}} and the
#' \code{bn_evaluation} of \code{\link{bn_evaluate}}. Printing changes nothing. Use
#' \code{$} to reach the tables; each function's help page lists them under Value.
#'
#' @name bridgenorm-print
#' @aliases print.bn_columns print.bn_check print.bn_node_quantile_model print.bn_paired_model print.bn_result print.bn_evaluation
#' @usage
#' \method{print}{bn_columns}(x, ...)
#'
#' \method{print}{bn_check}(x, ...)
#'
#' \method{print}{bn_node_quantile_model}(x, ...)
#'
#' \method{print}{bn_paired_model}(x, ...)
#'
#' \method{print}{bn_result}(x, ...)
#'
#' \method{print}{bn_evaluation}(x, ...)
#' @param x The object to print.
#' @param ... Passed to the printing of the tables inside a \code{bn_check} or
#'   \code{bn_evaluation}; otherwise not used.
#' @return \code{x}, invisibly.
#' @example inst/examples/bn-toy.R
#' @examples
#' chk <- bn_check(cells, anchor = "b1", columns = bn_columns(aliquot = "aliquot"))
#' print(chk)
#' @seealso \code{\link{bridgenorm-autoplot}} for the plots.
NULL

autoplot.bn_check <- function(
  object,
  type = c("bridges", "noise", "cells"),
  ...
) {
  .bn_need_ggplot2()
  type <- match.arg(type)
  p <- switch(
    type,
    bridges = .bn_plot_bridges(object),
    noise = .bn_plot_noise(object),
    cells = .bn_plot_cells(object)
  )
  p + ggplot2::theme_bw()
}

.bn_plot_bridges <- function(object) {
  cells <- object$cells
  anchor <- attr(object, "anchor")
  batches <- unique(c(anchor, object$bridges$batch, cells$batch))
  by <- stats::aggregate(
    n_cells ~ batch + reference_id,
    data = cells,
    FUN = sum
  )
  grid <- expand.grid(
    batch = batches,
    reference_id = sort(unique(cells$reference_id)),
    stringsAsFactors = FALSE
  )
  grid$n_cells <- by$n_cells[match(
    paste(grid$batch, grid$reference_id),
    paste(by$batch, by$reference_id)
  )]
  grid$batch <- factor(grid$batch, levels = batches)
  ggplot2::ggplot(
    grid,
    ggplot2::aes(.data$batch, .data$reference_id, fill = .data$n_cells)
  ) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$n_cells),
      size = 3,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_gradient(
      low = "#deebf7",
      high = "#3182bd",
      na.value = "grey90"
    ) +
    ggplot2::labs(
      x = "Batch",
      y = "Reference id",
      fill = "Cells",
      title = "Bridge samples per batch",
      subtitle = sprintf("Anchor: %s; grey: reference id not measured", anchor)
    )
}

.bn_plot_noise <- function(object) {
  if (is.null(object$noise)) {
    stop(
      "This bn_check was made without markers; there is no noise report. Run bn_check(markers = ...).",
      call. = FALSE
    )
  }
  noise <- object$noise
  lim <- if (all(is.na(noise$loo_z))) {
    NA_real_
  } else {
    max(abs(noise$loo_z), na.rm = TRUE)
  }
  p <- ggplot2::ggplot(
    noise,
    ggplot2::aes(.data$batch, .data$marker, fill = .data$loo_z)
  ) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = if (is.finite(lim)) c(-lim, lim),
      na.value = "grey90"
    ) +
    ggplot2::labs(
      x = "Batch",
      y = "Marker",
      fill = "Leave-one-batch-out z",
      title = "Bridge donor mean against the other batches"
    )
  if (length(unique(noise$population)) > 1) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$population))
  }
  p
}

.bn_plot_cells <- function(object) {
  cells <- object$cells
  cells <- cells[order(cells$batch, cells$reference_id, cells$sample_id), ]
  cells$sample_id <- factor(cells$sample_id, levels = cells$sample_id)
  ggplot2::ggplot(
    cells,
    ggplot2::aes(.data$sample_id, .data$n_cells, fill = .data$reference_id)
  ) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(
      yintercept = attr(object, "min_cells"),
      linetype = "dashed"
    ) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(.data$batch),
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::labs(
      x = "Reference sample",
      y = "Cells",
      fill = "Reference id",
      title = "Cells per reference sample",
      subtitle = sprintf(
        "Dashed line: min_cells = %s",
        attr(object, "min_cells")
      )
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
}

autoplot.bn_result <- function(object, type = "coverage", ...) {
  .bn_need_ggplot2()
  type <- match.arg(type)
  .bn_plot_coverage(.bn_coverage(object)) + ggplot2::theme_bw()
}

.bn_plot_coverage <- function(cov) {
  if (is.null(cov)) {
    stop(
      "Coverage needs a bn_result from a node-quantile model.",
      call. = FALSE
    )
  }
  cov$action <- factor(
    cov$action,
    levels = c("quantile map", "node shift", "raw")
  )
  ggplot2::ggplot(
    cov,
    ggplot2::aes(.data$batch, .data$share, fill = .data$action)
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(
      values = c(
        "quantile map" = "#1b9e77",
        "node shift" = "#d95f02",
        raw = "grey60"
      )
    ) +
    ggplot2::labs(
      x = "Batch",
      y = "Share of cell-marker pairs",
      fill = "Final action",
      title = "How each batch's cells were corrected"
    )
}

autoplot.bn_evaluation <- function(
  object,
  type = c("emd", "variance", "coverage", "holdout", "mad"),
  ...
) {
  .bn_need_ggplot2()
  type <- match.arg(type)
  p <- switch(
    type,
    emd = .bn_plot_emd(object),
    variance = .bn_plot_variance(object),
    coverage = .bn_plot_coverage(object$coverage),
    holdout = .bn_plot_holdout(object),
    mad = .bn_plot_mad(object)
  )
  p + ggplot2::theme_bw()
}

.bn_plot_emd <- function(object) {
  emd <- object$emd
  emd$arm <- factor(emd$arm, levels = object$arms)
  ggplot2::ggplot(
    emd,
    ggplot2::aes(.data$marker, .data$emd, colour = .data$arm)
  ) +
    ggplot2::geom_point(
      alpha = 0.7,
      position = ggplot2::position_dodge(width = 0.6)
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data$reference_id)) +
    ggplot2::labs(
      x = "Marker",
      y = "EMD between batches (bins of 0.1)",
      colour = "Arm",
      title = "Bridge EMD per batch pair",
      subtitle = "One panel per reference id; one point per batch pair"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

.bn_plot_variance <- function(object) {
  v <- object$variance
  if (is.null(v)) {
    stop(
      "This evaluation has no variance report (no study samples with a batch and complete covariates).",
      call. = FALSE
    )
  }
  v$arm <- factor(v$arm, levels = object$arms)
  v$component <- factor(
    v$component,
    levels = c(
      setdiff(unique(v$component), c("shared", "residual")),
      "shared",
      "residual"
    )
  )
  ggplot2::ggplot(
    v,
    ggplot2::aes(.data$arm, .data$percent, fill = .data$component)
  ) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(ggplot2::vars(.data$feature_set)) +
    ggplot2::labs(
      x = "Arm",
      y = "Percent of variance",
      fill = "Component",
      title = "Variance in study samples"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

.bn_plot_holdout <- function(object) {
  h <- object$holdout
  if (is.null(h)) {
    stop(
      "This evaluation has no holdout; run bn_evaluate(holdout = <reference ids>).",
      call. = FALSE
    )
  }
  long <- data.frame(
    reference_id = rep(h$reference_id, 2),
    arm = factor(
      rep(c("uncorrected", "refit"), each = nrow(h)),
      levels = c("uncorrected", "refit")
    ),
    m1 = c(h$m1_uncorrected, h$m1_refit)
  )
  ggplot2::ggplot(
    long,
    ggplot2::aes(.data$arm, .data$m1, group = .data$reference_id)
  ) +
    ggplot2::geom_line(colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$reference_id), size = 2.5) +
    ggplot2::labs(
      x = NULL,
      y = "M1 (bins)",
      colour = "Held-out reference id",
      title = "Held-out bridge samples",
      subtitle = "The refit never saw these reference ids"
    )
}

.bn_plot_mad <- function(object) {
  ggplot2::ggplot(
    object$mad,
    ggplot2::aes(.data$uncorrected, .data$corrected, colour = .data$marker)
  ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$batch), size = 2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$arm)) +
    ggplot2::labs(
      x = "MAD before correction",
      y = "MAD after correction",
      colour = "Marker",
      shape = "Batch",
      title = "Spread per label, batch and marker",
      subtitle = "Dashed line: no change"
    )
}
