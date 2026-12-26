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
#'     cells by final action; see \code{\link{bn_evaluate}}. \code{"density"}:
#'     per-batch marker density, optionally comparing against \code{raw} and
#'     subsetting \code{markers}. \code{"alignment"}: study-alignment
#'     \code{lambda_used} scale factors or residual \code{gamma_used} shifts.}
#'   \item{\code{bn_evaluation}}{\code{"emd"} (default): bridge EMD per marker,
#'     batch pair and arm, one panel per reference id. \code{"variance"}: percent
#'     of variance per component, arm and feature set. \code{"coverage"}: as for a
#'     \code{bn_result}. \code{"holdout"}: M1 of the held-out reference ids,
#'     uncorrected and refit. \code{"mad"}: the MAD of each label, batch and marker
#'     before and after the correction, with the identity line. \code{"study"}:
#'     spread ratio of study cells per arm, batch, population and marker.}
#' }
#'
#' @name bridgenorm-autoplot
#' @aliases autoplot.bn_check autoplot.bn_result autoplot.bn_evaluation
#' @usage
#' \method{autoplot}{bn_check}(object, type = c("bridges", "noise", "cells"), ...)
#'
#' \method{autoplot}{bn_result}(
#'   object,
#'   type = c("coverage", "density", "alignment"),
#'   raw = NULL,
#'   markers = NULL,
#'   ...
#' )
#'
#' \method{autoplot}{bn_evaluation}(
#'   object,
#'   type = c("emd", "variance", "coverage", "holdout", "mad", "study"),
#'   ...
#' )
#' @param object A \code{bn_check} from \code{\link{bn_check}}, a \code{bn_result}
#'   from \code{\link{bn_apply}} or a \code{bn_evaluation} from
#'   \code{\link{bn_evaluate}}.
#' @param type The plot to draw; see Details. The first value is the default.
#' @param raw Optional data frame of uncorrected cells for
#'   \code{autoplot.bn_result(..., type = "density")}, with the same number of
#'   rows as \code{object$x}.
#' @param markers Optional character vector of marker names to plot in
#'   \code{autoplot.bn_result(..., type = "density")}; defaults to the first 6
#'   model markers.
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

autoplot.bn_result <- function(
  object,
  type = c("coverage", "density", "alignment"),
  raw = NULL,
  markers = NULL,
  ...
) {
  .bn_need_ggplot2()
  type <- match.arg(type)
  p <- switch(
    type,
    coverage = .bn_plot_coverage(.bn_coverage(object)),
    density = .bn_plot_density(object, raw = raw, markers = markers),
    alignment = .bn_plot_alignment(object)
  )
  p + ggplot2::theme_bw()
}

.bn_plot_density <- function(object, raw = NULL, markers = NULL) {
  if (is.null(markers)) {
    markers <- utils::head(object$model$markers, 6)
  }
  if (
    !is.character(markers) ||
      length(markers) == 0 ||
      anyNA(markers) ||
      !all(nzchar(markers))
  ) {
    stop(
      "`markers` must be a non-empty character vector of marker names.",
      call. = FALSE
    )
  }
  missing_x <- setdiff(markers, names(object$x))
  if (length(missing_x) > 0) {
    stop(
      sprintf(
        "Marker(s) not found in result: %s",
        paste(missing_x, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  batch_col <- object$model$columns$batch
  if (is.null(batch_col) || !batch_col %in% names(object$x)) {
    stop("Batch column not found in result.", call. = FALSE)
  }
  if (!is.null(raw)) {
    if (!is.data.frame(raw) || nrow(raw) != nrow(object$x)) {
      stop(
        "`raw` must be a data frame with the same number of rows as `object$x`.",
        call. = FALSE
      )
    }
    if (!batch_col %in% names(raw) || !all(markers %in% names(raw))) {
      stop(
        "`raw` must contain the batch column and all requested `markers`.",
        call. = FALSE
      )
    }
  }

  ref_col <- object$model$columns$reference
  has_role <- !is.null(ref_col) && ref_col %in% names(object$x)
  role <- if (has_role) {
    ifelse(is.na(object$x[[ref_col]]), "study", "bridge")
  } else {
    NULL
  }
  has_both_roles <- has_role && length(unique(role)) > 1

  make_long <- function(df, stage_label = NULL) {
    parts <- lapply(markers, function(m) {
      out <- data.frame(
        batch = as.character(df[[batch_col]]),
        marker = m,
        value = as.numeric(df[[m]]),
        stringsAsFactors = FALSE
      )
      if (!is.null(stage_label)) {
        out$stage <- stage_label
      }
      if (has_role) {
        out$role <- role
      }
      out
    })
    do.call(rbind, parts)
  }

  if (is.null(raw)) {
    long <- make_long(object$x)
  } else {
    long <- rbind(
      make_long(raw, "uncorrected"),
      make_long(object$x, "corrected")
    )
    long$stage <- factor(long$stage, levels = c("uncorrected", "corrected"))
  }
  long$marker <- factor(long$marker, levels = markers)

  mapping <- if (has_both_roles) {
    ggplot2::aes(.data$value, colour = .data$batch, linetype = .data$role)
  } else {
    ggplot2::aes(.data$value, colour = .data$batch)
  }

  p <- ggplot2::ggplot(long, mapping) +
    ggplot2::geom_density(linewidth = 0.6, na.rm = TRUE) +
    ggplot2::labs(
      x = "Intensity",
      y = "Density",
      colour = "Batch",
      linetype = if (has_both_roles) "Role",
      title = "Marker density by batch"
    )
  if (!is.null(raw)) {
    p +
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$stage),
        cols = ggplot2::vars(.data$marker),
        scales = "free"
      )
  } else {
    p + ggplot2::facet_wrap(ggplot2::vars(.data$marker), scales = "free")
  }
}

.bn_plot_alignment <- function(object) {
  if (is.null(object$lambda) || nrow(object$lambda) == 0) {
    stop("This bn_result has no study-alignment tables.", call. = FALSE)
  }
  has_gamma <- !is.null(object$residual) &&
    nrow(object$residual) > 0 &&
    any(object$residual$gamma_used != 0, na.rm = TRUE)

  if (has_gamma) {
    res <- object$residual
    lam_range <- range(object$lambda$lambda_used, na.rm = TRUE)
    sub_txt <- if (all(is.finite(lam_range))) {
      sprintf("lambda_used range: %.3g to %.3g", lam_range[1], lam_range[2])
    } else {
      NULL
    }
    if (length(unique(res$marker)) > 12L) {
      lim <- max(abs(res$gamma_used), na.rm = TRUE)
      if (!is.finite(lim) || lim == 0) {
        lim <- 1
      }
      p <- ggplot2::ggplot(
        res,
        ggplot2::aes(.data$batch, .data$marker, fill = .data$gamma_used)
      ) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(
          low = "#2166AC",
          mid = "#F7F7F7",
          high = "#B2182B",
          midpoint = 0,
          limits = c(-lim, lim)
        ) +
        ggplot2::labs(
          x = "Batch",
          y = "Marker",
          fill = "gamma_used",
          title = "Study-alignment residual shifts",
          subtitle = sub_txt
        )
    } else {
      p <- ggplot2::ggplot(
        res,
        ggplot2::aes(.data$batch, .data$gamma_used, colour = .data$marker)
      ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
        ggplot2::geom_point(size = 2, na.rm = TRUE) +
        ggplot2::labs(
          x = "Batch",
          y = "Residual shift (gamma_used)",
          colour = "Marker",
          title = "Study-alignment residual shifts",
          subtitle = sub_txt
        )
    }
    if (length(unique(res$population)) > 1) {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$population))
    }
    return(p)
  }

  lam <- object$lambda
  err_df <- lam[
    is.finite(lam$lambda_hat) & is.finite(lam$se),
    ,
    drop = FALSE
  ]
  p <- ggplot2::ggplot(
    lam,
    ggplot2::aes(.data$marker, .data$lambda_used)
  ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed")
  if (nrow(err_df) > 0) {
    p <- p +
      ggplot2::geom_errorbar(
        data = err_df,
        ggplot2::aes(
          ymin = .data$lambda_hat - .data$se,
          ymax = .data$lambda_hat + .data$se
        ),
        width = 0.2
      )
  }
  p <- p +
    ggplot2::geom_point(size = 2, na.rm = TRUE) +
    ggplot2::labs(
      x = "Marker",
      y = "Scale factor (lambda_used)",
      title = "Study-alignment scale factors",
      subtitle = "Dashed line: lambda = 1; error bars: lambda_hat +/- SE"
    )
  if (length(unique(lam$population)) > 1) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$population))
  }
  p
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
  type = c("emd", "variance", "coverage", "holdout", "mad", "study"),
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
    mad = .bn_plot_mad(object),
    study = .bn_plot_study(object)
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
  p <- ggplot2::ggplot(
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
  n_b <- length(unique(object$mad$batch))
  if (n_b > 6) {
    p <- p +
      ggplot2::scale_shape_manual(
        values = rep(
          c(16L, 17L, 15L, 18L, 3L, 4L, 8L, 1L, 2L, 0L),
          length.out = n_b
        )
      )
  }
  p
}

.bn_plot_study <- function(object) {
  st <- object[["study"]]
  if (is.null(st)) {
    stop(
      "This evaluation has no study report (no study cells with a population label).",
      call. = FALSE
    )
  }
  st$arm <- factor(st$arm, levels = object$arms)
  p <- ggplot2::ggplot(
    st,
    ggplot2::aes(.data$marker, .data$spread_ratio, colour = .data$batch)
  ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed") +
    ggplot2::geom_point(
      position = ggplot2::position_dodge(width = 0.4),
      na.rm = TRUE
    ) +
    ggplot2::labs(
      x = "Marker",
      y = "Spread ratio (corrected / uncorrected MAD)",
      colour = "Batch",
      title = "Study-cell spread ratio",
      subtitle = "Dashed line: no change (ratio = 1)"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  if (length(unique(st$population)) > 1) {
    p +
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$population),
        cols = ggplot2::vars(.data$arm)
      )
  } else {
    p + ggplot2::facet_wrap(ggplot2::vars(.data$arm))
  }
}
