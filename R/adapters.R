# Optional ecosystem adapters: two-pass streaming FCS apply (flowCore) and SingleCellExperiment apply.
# Both are guarded by requireNamespace() so Bioconductor packages stay out of Imports (CRAN-clean).

#' Apply a frozen model to FCS files with two-pass streaming
#'
#' Streams FCS files batch by batch so large spectral cohorts (10M+ cells) do
#' not need all cells in memory at once. When \code{align != "none"}, Pass 1
#' applies the frozen bridge model per file and accumulates sample-by-node
#' sufficient statistics; \code{lambda} and \code{gamma} are estimated from
#' those summaries, and Pass 2 writes the study-aligned FCS files into
#' \code{output_dir}. Requires the \pkg{flowCore} package.
#'
#' @param model A frozen \code{bn_node_quantile_model} from \code{\link{bn_fit}}.
#' @param files Character vector of input FCS file paths (one per sample).
#' @param batch Character vector of batch labels, same length as \code{files}.
#' @param output_dir Directory where corrected FCS files are written (created if needed).
#' @param reference_id Optional character vector of bridge donor IDs (\code{NA} for study files),
#'   same length as \code{files}.
#' @param covariates Optional data frame of per-file biological covariates (same rows as \code{files}).
#' @param donor Optional character vector of study donor IDs (same length as \code{files}).
#' @param align Study-alignment mode passed to \code{\link{bn_apply}}.
#' @param transform_fn Optional function taking a numeric matrix of \code{model$markers} and
#'   returning transformed values before applying \code{model}.
#' @param inverse_fn Optional function inverting \code{transform_fn} before writing FCS files.
#' @param ... Additional arguments forwarded to \code{\link{bn_apply}}.
#' @return A list with \code{files} (written output paths), \code{lambda}, and \code{residual}.
#' @export
bn_apply_fcs <- function(
  model,
  files,
  batch,
  output_dir,
  reference_id = NULL,
  covariates = NULL,
  donor = NULL,
  align = c("none", "auto", "full", "lambda"),
  transform_fn = NULL,
  inverse_fn = NULL,
  ...
) {
  if (!requireNamespace("flowCore", quietly = TRUE)) {
    stop(
      "bn_apply_fcs() requires the 'flowCore' package (install via BiocManager::install('flowCore')).",
      call. = FALSE
    )
  }
  # nocov start
  .bn_check_model(model)
  align <- .bn_check_choice(
    if (missing(align)) "none" else align,
    "align",
    c("none", "auto", "full", "lambda"),
    what = "bn_apply_fcs"
  )
  if (!is.character(files) || length(files) == 0 || !all(file.exists(files))) {
    stop(
      "'files' must be a non-empty character vector of existing FCS paths.",
      call. = FALSE
    )
  }
  n_files <- length(files)
  if (length(batch) != n_files) {
    stop("'batch' must have the same length as 'files'.", call. = FALSE)
  }
  if (is.null(reference_id)) {
    reference_id <- rep(NA_character_, n_files)
  }
  if (length(reference_id) != n_files) {
    stop("'reference_id' must have the same length as 'files'.", call. = FALSE)
  }
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  cols <- model$columns
  markers <- model$markers
  out_files <- file.path(output_dir, basename(files))

  # Helper to read one FCS file into a bridgenorm data.frame
  read_one <- function(k) {
    ff <- flowCore::read.FCS(
      files[k],
      transformation = FALSE,
      truncate_max_range = FALSE
    )
    mat <- flowCore::exprs(ff)
    miss <- setdiff(markers, colnames(mat))
    if (length(miss) > 0) {
      stop(
        sprintf(
          "FCS file '%s' is missing marker(s): %s.",
          files[k],
          paste(miss, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    m_mat <- mat[, markers, drop = FALSE]
    if (!is.null(transform_fn)) {
      m_mat <- transform_fn(m_mat)
    }
    df <- as.data.frame(m_mat, check.names = FALSE)
    df[[cols$sample]] <- basename(files[k])
    df[[cols$batch]] <- as.character(batch[k])
    df[[cols$reference]] <- as.character(reference_id[k])
    if (!is.null(covariates)) {
      for (cn in names(covariates)) {
        df[[cn]] <- covariates[[cn]][k]
      }
    }
    if (!is.null(donor)) {
      df[[".bn_donor"]] <- as.character(donor[k])
    }
    list(ff = ff, df = df)
  }

  write_one <- function(ff, corr_df, path) {
    mat <- flowCore::exprs(ff)
    m_out <- as.matrix(corr_df[, markers, drop = FALSE])
    if (!is.null(inverse_fn)) {
      m_out <- inverse_fn(m_out)
    }
    mat[, markers] <- m_out
    flowCore::exprs(ff) <- mat
    flowCore::write.FCS(ff, path)
  }

  if (align == "none") {
    for (k in seq_len(n_files)) {
      obj <- read_one(k)
      res <- bn_apply(model, obj$df, align = "none", ...)
      write_one(obj$ff, res$x, out_files[k])
    }
    return(list(files = out_files, lambda = NULL, residual = NULL))
  }

  # Pass 1: apply frozen bridge per file and collect compact per-(sample, node) summaries for study files
  sum_rows <- list()
  for (k in seq_len(n_files)) {
    obj <- read_one(k)
    res <- bn_apply(model, obj$df, align = "none", ...)
    if (!is.na(reference_id[k])) {
      write_one(obj$ff, res$x, out_files[k])
      next
    }
    nodes <- res$nodes
    u_nodes <- unique(nodes)
    for (nd in u_nodes) {
      idx <- which(nodes == nd)
      row_k <- list(
        sample = basename(files[k]),
        batch = as.character(batch[k]),
        node = as.character(nd),
        n = length(idx)
      )
      for (m in markers) {
        row_k[[paste0("raw_", m)]] <- mean(obj$df[[m]][idx], na.rm = TRUE)
        row_k[[paste0("cor_", m)]] <- mean(res$x[[m]][idx], na.rm = TRUE)
      }
      if (!is.null(covariates)) {
        for (cn in names(covariates)) {
          row_k[[cn]] <- covariates[[cn]][k]
        }
      }
      if (!is.null(donor)) {
        row_k[[".bn_donor"]] <- as.character(donor[k])
      }
      sum_rows[[length(sum_rows) + 1L]] <- as.data.frame(
        row_k,
        stringsAsFactors = FALSE
      )
    }
  }

  # Fit study alignment on the compact synthetic cell table (one row per sample x node, weighted by n)
  cov_names <- if (is.null(covariates)) NULL else names(covariates)
  donor_col <- if (is.null(donor)) NULL else ".bn_donor"
  sum_df <- dplyr::bind_rows(sum_rows)
  if (nrow(sum_df) == 0) {
    return(list(files = out_files, lambda = NULL, residual = NULL))
  }
  raw_sum <- sum_df
  for (m in markers) {
    raw_sum[[m]] <- sum_df[[paste0("raw_", m)]]
  }
  raw_sum[[cols$sample]] <- sum_df$sample
  raw_sum[[cols$batch]] <- sum_df$batch
  raw_sum[[cols$reference]] <- NA_character_
  fit_res <- bn_apply(
    model,
    raw_sum,
    covariates = cov_names,
    donor = donor_col,
    align = align,
    ...
  )

  # Pass 2: stream study files and apply estimated lambda and gamma
  lam <- fit_res$lambda
  gam <- fit_res$residual
  for (k in seq_len(n_files)) {
    if (!is.na(reference_id[k])) {
      next
    }
    obj <- read_one(k)
    res <- bn_apply(model, obj$df, align = "none", ...)
    b_k <- as.character(batch[k])
    for (m in markers) {
      lv <- lam$lambda_used[lam$marker == m]
      lv <- if (length(lv) >= 1 && is.finite(lv[1])) lv[1] else 1
      gv <- gam$gamma_used[gam$marker == m & gam$batch == b_k]
      gv <- if (length(gv) >= 1 && is.finite(gv[1])) gv[1] else 0
      raw_m <- obj$df[[m]]
      cor_m <- res$x[[m]]
      res$x[[m]] <- (raw_m - lv * (raw_m - cor_m)) - gv
    }
    write_one(obj$ff, res$x, out_files[k])
  }

  list(files = out_files, lambda = lam, residual = gam)
  # nocov end
}

#' Apply a frozen model to a SingleCellExperiment
#'
#' Extracts an expression assay and \code{colData} from a
#' \code{SingleCellExperiment}, runs \code{\link{bn_apply}}, and stores the
#' corrected marker matrix in \code{assays(sce)[[output_assay]]} while keeping
#' all metadata and reduced dimensions intact. Requires
#' \pkg{SingleCellExperiment} and \pkg{SummarizedExperiment}.
#'
#' @param model A frozen \code{bn_node_quantile_model} from \code{\link{bn_fit}}.
#' @param sce A \code{SingleCellExperiment} object (rows = markers, cols = cells).
#' @param assay Name of the input assay containing transformed marker values.
#' @param output_assay Name of the output assay to write corrected values into.
#' @param ... Additional arguments forwarded to \code{\link{bn_apply}}.
#' @return The input \code{SingleCellExperiment} with \code{output_assay} added
#'   and \code{metadata(sce)$bridgenorm} storing \code{actions}, \code{lambda},
#'   and \code{residual}.
#' @export
bn_apply_sce <- function(
  model,
  sce,
  assay = "exprs",
  output_assay = "bridgenorm",
  ...
) {
  if (
    !requireNamespace("SingleCellExperiment", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)
  ) {
    stop(
      "bn_apply_sce() requires 'SingleCellExperiment' and 'SummarizedExperiment'.",
      call. = FALSE
    )
  }
  # nocov start
  .bn_check_model(model)
  mat <- t(as.matrix(SummarizedExperiment::assay(sce, assay)))
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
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
  res <- bn_apply(model, df, ...)
  out_mat <- t(as.matrix(res$x[, model$markers, drop = FALSE]))
  full_out <- as.matrix(SummarizedExperiment::assay(sce, assay))
  full_out[model$markers, ] <- out_mat
  SummarizedExperiment::assay(sce, output_assay) <- full_out
  S4Vectors::metadata(sce)$bridgenorm <- list(
    actions = res$actions,
    lambda = res$lambda,
    residual = res$residual
  )
  sce
  # nocov end
}
