# Optional ecosystem adapters: two-pass streaming FCS apply (flowCore) and SingleCellExperiment apply.
# Both are guarded by requireNamespace() so Bioconductor packages stay in Enhances (CRAN-clean).

.bn_has_pkg <- function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}

#' Apply a frozen model to FCS files with two-pass streaming
#'
#' Streams FCS files batch by batch so large spectral cohorts (10M+ cells) do
#' not need all cells in memory at once. Bridge files are processed first so
#' unseen batches update the working model before study files are transformed.
#' When \code{align != "none"}, Pass 1 applies the frozen bridge model per study
#' file and accumulates sample-by-node sufficient statistics; \code{lambda} and
#' \code{gamma} are estimated directly from those summaries, and Pass 2 writes
#' the study-aligned FCS files into \code{output_dir}. Requires the
#' \pkg{flowCore} package. Models fitted with a non-\code{NULL} population
#' column are not supported.
#'
#' @param model A frozen \code{bn_node_quantile_model} from \code{\link{bn_fit}}
#'   with \code{model$columns$population == NULL}.
#' @param files Character vector of input FCS file paths (one per sample) with
#'   unique basenames.
#' @param batch Character vector of batch labels, same length as \code{files}.
#' @param output_dir Directory where corrected FCS files are written (created if needed).
#' @param reference_id Optional character vector of bridge donor IDs (\code{NA} for study files),
#'   same length as \code{files}.
#' @param covariates Optional data frame of per-file biological covariates (same rows as \code{files}).
#' @param donor Optional character vector of study donor IDs (same length as \code{files}).
#' @param align Study-alignment mode passed to \code{\link{bn_apply}} (default \code{"none"}).
#' @param transform_fn Optional function taking a numeric matrix of \code{model$markers} and
#'   returning transformed values before applying \code{model}.
#' @param inverse_fn Optional function inverting \code{transform_fn} before writing FCS files.
#' @param ... Additional arguments forwarded to study alignment or \code{\link{bn_apply}}
#'   (\code{unsupported}, \code{lambda}, \code{min_batches}, \code{max_se}, \code{min_d_ratio}).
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
  if (!.bn_has_pkg("flowCore")) {
    stop(
      "bn_apply_fcs() requires the 'flowCore' package (install via BiocManager::install('flowCore')).",
      call. = FALSE
    )
  }
  # nocov start
  .bn_check_model(model)
  if (!is.null(model$columns$population)) {
    stop(
      "bn_apply_fcs() does not support models with a population column (model$columns$population must be NULL).",
      call. = FALSE
    )
  }
  align <- .bn_check_choice(
    if (missing(align)) "none" else align,
    "align",
    c("none", "auto", "full", "lambda"),
    what = "bn_apply_fcs"
  )
  if (
    !is.character(files) ||
      length(files) == 0 ||
      anyNA(files) ||
      !all(file.exists(files))
  ) {
    stop(
      "'files' must be a non-empty character vector of existing FCS paths.",
      call. = FALSE
    )
  }
  if (anyDuplicated(basename(files)) > 0) {
    stop(
      "'files' must have unique basenames (duplicate output filenames in 'output_dir').",
      call. = FALSE
    )
  }
  n_files <- length(files)
  if (length(batch) != n_files || anyNA(batch)) {
    stop(
      "'batch' must have the same length as 'files' with no missing values.",
      call. = FALSE
    )
  }
  if (is.null(reference_id)) {
    reference_id <- rep(NA_character_, n_files)
  }
  if (length(reference_id) != n_files) {
    stop("'reference_id' must have the same length as 'files'.", call. = FALSE)
  }
  if (!is.null(covariates)) {
    if (!is.data.frame(covariates) || nrow(covariates) != n_files) {
      stop(
        "'covariates' must be a data frame with one row per file.",
        call. = FALSE
      )
    }
  }
  if (!is.null(donor) && length(donor) != n_files) {
    stop("'donor' must have the same length as 'files'.", call. = FALSE)
  }

  dots <- list(...)
  allowed_dots <- c(
    "unsupported",
    "lambda",
    "min_batches",
    "max_se",
    "min_d_ratio"
  )
  if (length(dots) > 0L) {
    dot_names <- names(dots)
    if (
      is.null(dot_names) ||
        any(!nzchar(dot_names)) ||
        any(!dot_names %in% allowed_dots)
    ) {
      bad <- if (is.null(dot_names)) {
        "(unnamed)"
      } else {
        setdiff(dot_names, allowed_dots)
      }
      stop(
        sprintf(
          "Unused argument(s) in bn_apply_fcs(): %s.",
          paste(bad, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  unsupported <- if ("unsupported" %in% names(dots)) {
    dots$unsupported
  } else {
    "abstain"
  }
  .bn_check_choice(
    unsupported,
    "unsupported",
    c("abstain", "error"),
    what = "bn_apply_fcs"
  )
  frozen_lam <- if ("lambda" %in% names(dots)) dots$lambda else NULL
  min_batches <- if ("min_batches" %in% names(dots)) dots$min_batches else 3
  max_se <- if ("max_se" %in% names(dots)) dots$max_se else 0.25
  min_d_ratio <- if ("min_d_ratio" %in% names(dots)) dots$min_d_ratio else 0.05

  if (
    !is.numeric(min_batches) ||
      length(min_batches) != 1 ||
      is.na(min_batches) ||
      min_batches < 1 ||
      (!is.infinite(min_batches) && min_batches != round(min_batches))
  ) {
    stop(
      "'min_batches' must be one positive whole number, or Inf.",
      call. = FALSE
    )
  }
  for (arg in c("max_se", "min_d_ratio")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0) {
      stop(sprintf("'%s' must be one positive number.", arg), call. = FALSE)
    }
  }
  if (!is.null(frozen_lam)) {
    req_cols <- c("population", "marker", "lambda_used")
    ok_lam <- is.data.frame(frozen_lam) &&
      all(req_cols %in% names(frozen_lam)) &&
      (is.character(frozen_lam$population) ||
        is.factor(frozen_lam$population)) &&
      (is.character(frozen_lam$marker) || is.factor(frozen_lam$marker)) &&
      !anyNA(frozen_lam$population) &&
      !anyNA(frozen_lam$marker) &&
      is.numeric(frozen_lam$lambda_used) &&
      all(
        is.finite(frozen_lam$lambda_used) &
          frozen_lam$lambda_used >= 0 &
          frozen_lam$lambda_used <= 2
      ) &&
      !anyDuplicated(data.frame(
        population = as.character(frozen_lam$population),
        marker = as.character(frozen_lam$marker)
      ))
    if (!ok_lam) {
      stop(
        "'lambda' must be NULL or a data frame with unique (population, marker) rows and finite 'lambda_used' in [0, 2].",
        call. = FALSE
      )
    }
    if (align == "none") {
      warning(
        "bn_apply_fcs(): 'lambda' is ignored when align = \"none\"; pass align = \"lambda\", \"auto\", or \"full\" to apply a frozen lambda.",
        call. = FALSE
      )
    }
  }

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  cols <- model$columns
  markers <- model$markers
  out_files <- file.path(output_dir, basename(files))
  batch_chr <- as.character(batch)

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
    df[[cols$batch]] <- batch_chr[k]
    df[[cols$reference]] <- as.character(reference_id[k])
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

  # Process bridge files first so unseen batches update the working model before study files run.
  bridge_idx <- which(!is.na(reference_id))
  study_idx <- which(is.na(reference_id))
  known_b <- if (inherits(model, "bn_node_quantile_model")) {
    model$pass1$global_paired$known_batches
  } else {
    model$known_batches
  }
  seen_unseen <- character(0)
  for (k in bridge_idx) {
    b_k <- batch_chr[k]
    if (b_k %in% known_b) {
      obj <- read_one(k)
      res <- bn_apply(model, obj$df, align = "none", unsupported = unsupported)
      write_one(obj$ff, res$x, out_files[k])
    } else if (!(b_k %in% seen_unseen)) {
      seen_unseen <- c(seen_unseen, b_k)
      ks <- bridge_idx[batch_chr[bridge_idx] == b_k]
      if (length(ks) == 1L) {
        obj <- read_one(ks)
        res <- bn_apply(
          model,
          obj$df,
          align = "none",
          unsupported = unsupported
        )
        model <- res$model
        write_one(obj$ff, res$x, out_files[ks])
      } else {
        objs <- lapply(ks, read_one)
        n_rows <- vapply(objs, \(o) nrow(o$df), integer(1))
        comb_df <- dplyr::bind_rows(lapply(objs, `[[`, "df"))
        res <- bn_apply(
          model,
          comb_df,
          align = "none",
          unsupported = unsupported
        )
        model <- res$model
        ends <- cumsum(n_rows)
        starts <- ends - n_rows + 1L
        for (j in seq_along(ks)) {
          write_one(
            objs[[j]]$ff,
            res$x[starts[j]:ends[j], , drop = FALSE],
            out_files[ks[j]]
          )
        }
      }
    }
  }

  if (align == "none" || !inherits(model, "bn_node_quantile_model")) {
    for (k in study_idx) {
      obj <- read_one(k)
      res <- bn_apply(model, obj$df, align = "none", unsupported = unsupported)
      write_one(obj$ff, res$x, out_files[k])
    }
    return(list(files = out_files, lambda = NULL, residual = NULL))
  }

  if (length(study_idx) == 0L) {
    return(list(files = out_files, lambda = NULL, residual = NULL))
  }

  # Pass 1: apply frozen bridge per study file and accumulate (sample, node) sufficient statistics.
  n_cov <- if (is.null(covariates)) 0L else ncol(covariates)
  use_donor <- !is.null(donor)
  sum_rows <- list()
  abstained_batches <- character(0)
  abstained_bnm <- character(0)
  for (k in study_idx) {
    obj <- read_one(k)
    res <- bn_apply(model, obj$df, align = "none", unsupported = unsupported)
    b_k <- batch_chr[k]
    if (nrow(res$actions) > 0L && all(res$actions$action == "abstain")) {
      abstained_batches <- union(abstained_batches, b_k)
      next
    }
    if (nrow(res$actions) > 0L) {
      bnm_act <- paste(
        res$actions$batch,
        res$actions$node,
        res$actions$marker,
        sep = "\r"
      )
      ab_bnm <- tapply(res$actions$action == "abstain", bnm_act, all)
      ab_keys <- names(ab_bnm)[!is.na(ab_bnm) & ab_bnm]
      if (length(ab_keys) > 0L) {
        abstained_bnm <- union(abstained_bnm, ab_keys)
      }
    }
    nodes <- res$nodes
    u_nodes <- unique(nodes[!is.na(nodes)])
    for (nd in u_nodes) {
      idx <- which(nodes == nd)
      row_k <- list(
        pop = "all",
        sample = basename(files[k]),
        batch = b_k,
        node = as.character(nd),
        n = length(idx)
      )
      for (m in markers) {
        row_k[[paste0("raw_", m)]] <- mean(obj$df[[m]][idx], na.rm = TRUE)
        row_k[[paste0("cor_", m)]] <- mean(res$x[[m]][idx], na.rm = TRUE)
      }
      if (n_cov > 0L) {
        for (ci in seq_len(n_cov)) {
          row_k[[paste0("cv", ci)]] <- covariates[[ci]][k]
        }
      }
      row_k$donor <- if (use_donor) as.character(donor[k]) else NA_character_
      sum_rows[[length(sum_rows) + 1L]] <- as.data.frame(
        row_k,
        stringsAsFactors = FALSE
      )
    }
  }

  sum_df <- if (length(sum_rows) > 0L) {
    dplyr::bind_rows(sum_rows)
  } else {
    empty_df <- tibble::tibble(
      pop = character(),
      sample = character(),
      batch = character(),
      node = character(),
      n = integer(),
      donor = character()
    )
    for (m in markers) {
      empty_df[[paste0("raw_", m)]] <- numeric()
      empty_df[[paste0("cor_", m)]] <- numeric()
    }
    for (ci in seq_len(n_cov)) {
      empty_df[[paste0("cv", ci)]] <- covariates[[ci]][0]
    }
    empty_df
  }
  sum_df <- sum_df[sum_df$n >= .bn_transfer_min_cells, , drop = FALSE]

  # Step 1: lambda per marker directly on (sample, node) sufficient statistics.
  cluster_markers <- colnames(model$pass1$map$nodes)
  if (!is.null(frozen_lam)) {
    lam <- .bn_transfer_grid("all", markers)
    grid_key <- paste(lam$population, lam$marker, sep = "\r")
    lam_key <- paste(
      as.character(frozen_lam$population),
      as.character(frozen_lam$marker),
      sep = "\r"
    )
    m_idx <- match(grid_key, lam_key)
    matched <- !is.na(m_idx)
    lam$lambda_used <- ifelse(matched, frozen_lam$lambda_used[m_idx], 1)
    lam$reason <- ifelse(
      matched,
      "frozen lambda supplied",
      "population or marker not in supplied lambda"
    )
  } else {
    lam_parts <- lapply(markers, function(m) {
      if (m %in% cluster_markers) {
        return(tibble::tibble(
          population = "all",
          marker = m,
          lambda_hat = NA_real_,
          se = NA_real_,
          lambda_used = 1,
          n_batches = NA_integer_,
          n_rows = NA_integer_,
          resid_sd_d = NA_real_,
          reason = "cluster marker (lambda locked to 1 to avoid SOM attenuation)"
        ))
      }
      sn <- sum_df
      raw_col <- sn[[paste0("raw_", m)]]
      cor_col <- sn[[paste0("cor_", m)]]
      sn$y <- raw_col
      sn$d <- raw_col - cor_col
      if (length(abstained_bnm) > 0L && nrow(sn) > 0L) {
        bnm_key <- paste(sn$batch, sn$node, m, sep = "\r")
        sn$y[bnm_key %in% abstained_bnm] <- NA_real_
      }
      .bn_transfer_one(
        sn,
        pop = "all",
        marker = m,
        n_cov = n_cov,
        use_donor = use_donor,
        min_batches = min_batches,
        max_se = max_se,
        min_d_ratio = min_d_ratio
      )
    })
    lam <- dplyr::bind_rows(lam_parts)
  }

  # Step 2: Empirical Bayes residual batch shifts (gamma) directly on node summaries.
  has_cov <- n_cov > 0L
  has_rep_donor <- FALSE
  if (use_donor && nrow(sum_df) > 0L) {
    d_meta <- sum_df[!is.na(sum_df$donor), , drop = FALSE]
    if (nrow(d_meta) > 0L) {
      n_b <- tapply(d_meta$batch, d_meta$donor, function(b) length(unique(b)))
      has_rep_donor <- any(n_b >= 2L)
    }
  }
  run_resid <- align == "full" ||
    (align == "auto" && is.null(frozen_lam) && (has_cov || has_rep_donor))

  if (run_resid) {
    .bn_warn_batch_collinearity(sum_df, n_cov)
    gam_parts <- lapply(markers, function(m) {
      lv <- lam$lambda_used[lam$marker == m]
      lv <- if (length(lv) >= 1L && is.finite(lv[1])) lv[1] else 1
      sn_res <- sum_df
      raw_col <- sn_res[[paste0("raw_", m)]]
      cor_col <- sn_res[[paste0("cor_", m)]]
      sn_res$y1 <- if (lv == 1) {
        cor_col
      } else if (lv == 0) {
        raw_col
      } else {
        raw_col - lv * (raw_col - cor_col)
      }
      .bn_transfer_residual_one(
        sn_res,
        pop = "all",
        marker = m,
        n_cov = n_cov,
        use_donor = use_donor,
        min_batches = min_batches,
        anchor = model$anchor
      )
    })
    gam <- dplyr::bind_rows(gam_parts)
  } else {
    bridged_study_batches <- sort(
      unique(setdiff(batch_chr[study_idx], abstained_batches)),
      method = "radix"
    )
    skip_reason <- if (align == "lambda") {
      "residual alignment switched off (align = \"lambda\")"
    } else if (!is.null(frozen_lam)) {
      "frozen lambda supplied (pass align = \"full\" to also fit residual shifts)"
    } else {
      "no covariates or repeated donor supplied (pass covariates, donor, or align = \"full\")"
    }
    gam <- .bn_transfer_zero_residual(
      "all",
      markers,
      bridged_study_batches,
      skip_reason
    )
  }

  ab_study_batches <- sort(
    intersect(unique(batch_chr[study_idx]), abstained_batches),
    method = "radix"
  )
  if (length(ab_study_batches) > 0L) {
    ab_rows <- .bn_transfer_zero_residual(
      "all",
      markers,
      ab_study_batches,
      "batch abstained in the bridge step"
    )
    gam <- dplyr::bind_rows(gam, ab_rows)
  }

  # Pass 2: stream study files and apply estimated lambda and gamma (exact at lambda 0 and 1).
  for (k in study_idx) {
    obj <- read_one(k)
    res <- bn_apply(model, obj$df, align = "none", unsupported = unsupported)
    b_k <- batch_chr[k]
    if (!(b_k %in% abstained_batches)) {
      for (m in markers) {
        lv <- lam$lambda_used[lam$marker == m]
        lv <- if (length(lv) >= 1L && is.finite(lv[1])) lv[1] else 1
        gv <- gam$gamma_used[gam$marker == m & gam$batch == b_k]
        gv <- if (length(gv) >= 1L && is.finite(gv[1])) gv[1] else 0
        raw_m <- obj$df[[m]]
        cor_m <- res$x[[m]]
        v <- if (lv == 1) {
          cor_m
        } else if (lv == 0) {
          raw_m
        } else {
          out_v <- cor_m
          fin <- is.finite(raw_m) & is.finite(cor_m)
          out_v[fin] <- raw_m[fin] - lv * (raw_m[fin] - cor_m[fin])
          out_v
        }
        if (gv != 0) {
          fin <- is.finite(v)
          v[fin] <- v[fin] - gv
        }
        res$x[[m]] <- v
      }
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
#' \pkg{SingleCellExperiment}, \pkg{SummarizedExperiment}, and \pkg{S4Vectors}.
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
    !.bn_has_pkg("SingleCellExperiment") ||
      !.bn_has_pkg("SummarizedExperiment") ||
      !.bn_has_pkg("S4Vectors")
  ) {
    stop(
      "bn_apply_sce() requires 'SingleCellExperiment', 'SummarizedExperiment', and 'S4Vectors'.",
      call. = FALSE
    )
  }
  # nocov start
  .bn_check_model(model)
  if (!inherits(sce, "SingleCellExperiment")) {
    stop("'sce' must be a SingleCellExperiment object.", call. = FALSE)
  }
  if (
    !is.character(assay) ||
      length(assay) != 1 ||
      is.na(assay) ||
      !(assay %in% SummarizedExperiment::assayNames(sce))
  ) {
    stop(
      sprintf("Assay '%s' not found in 'sce'.", as.character(assay)[1]),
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
