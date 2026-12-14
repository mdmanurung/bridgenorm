# EXPERIMENTAL: a study-sensitivity rescale of bridgenorm's per-cell correction.

# Fewest cells for a (study sample, node) row to enter the lambda fit. Medians of fewer cells are too noisy to weigh.
.bn_transfer_min_cells <- 10L

#' Rescale the correction of study cells (experimental)
#'
#' bridgenorm learns each batch's technical effect from bridge cells.
#' \code{bn_transfer()} lets study cells respond to the same technical change
#' with a different sensitivity \code{lambda}. It estimates one \code{lambda} per
#' population and marker from the study samples, then rescales the correction
#' that \code{\link{bn_apply}} already made:
#' \code{corrected = raw - lambda * (raw - bridgenorm corrected)}.
#' \code{lambda = 1} returns the \code{bn_apply()} values unchanged,
#' \code{lambda = 0} returns the raw values, and the per-node structure of the
#' correction stays.
#'
#' @section Experimental:
#' This function is experimental and may change without notice.
#' \itemize{
#'   \item Study samples enter this estimate. \code{\link{bn_fit}} never uses
#'     them.
#'   \item \code{lambda} is confounded with any biology that varies with batch,
#'     unless \code{covariates} or repeated \code{donor}s separate the two
#'     (Nygaard et al. 2016, doi:10.1093/biostatistics/kxv027).
#'   \item It was validated on simulated data only.
#' }
#'
#' @details
#' The correction applies to every cell of \code{x}, bridge cells included, so
#' that \code{lambda = 0} returns \code{x} exactly.
#'
#' Estimation uses study samples only (cells with a missing reference id) and
#' needs a node-quantile model. For each population (the population column of
#' the model, or \code{"all"}) and marker it builds one row per study sample and
#' node with at least 10 cells. \code{y} is the median raw marker value of that
#' row. \code{d} is the median over the same cells of the raw value minus the
#' \code{bn_apply()} value. It then fits
#' \code{y ~ node + covariates (+ donor) + d} with \code{\link[stats]{lm}}. The
#' coefficient of \code{d} is \code{lambda_hat}. A donor measured in two or more
#' batches adds donor fixed effects, so the fit uses within-donor differences.
#'
#' \code{lambda_used} is \code{lambda_hat}, with no clamping, unless one of
#' these identification checks fails. Then \code{lambda_used} is 1 and
#' \code{reason} says which check failed.
#' \itemize{
#'   \item Fewer than \code{min_batches} batches have study rows.
#'   \item \code{d} is nearly constant after the other terms. The residual SD
#'     of \code{d} divided by the SD of the sample-by-node medians of \code{y}
#'     is below \code{min_d_ratio}. A covariate aliased with batch, or a
#'     marker the correction hardly moves, fails here.
#'   \item The standard error of \code{lambda_hat} exceeds \code{max_se}.
#' }
#' A population with too few rows, or no residual degrees of freedom, also gets
#' 1.
#'
#' @param result A \code{bn_result} from \code{\link{bn_apply}} on \code{x}.
#' @param x The uncorrected cell table given to \code{bn_apply()}: the same
#'   rows in the same order, with the columns of \code{result$model$columns}.
#' @param covariates \code{NULL} (default) or names of protected biological
#'   columns of \code{x} that are constant within a sample. They enter the fit
#'   as fixed effects.
#' @param donor \code{NULL} (default) or the column of \code{x} with the study
#'   donor. It is constant within a sample.
#' @param lambda \code{"estimate"} (default), or one number used for every
#'   population and marker, for sensitivity runs.
#' @param min_batches Fewest batches with study rows that a fit needs. Default 3.
#' @param max_se Largest standard error of \code{lambda_hat} that is still
#'   used. Default 0.25.
#' @param min_d_ratio Smallest residual SD of \code{d}, as a fraction of the SD
#'   of \code{y}, that a fit needs. Default 0.05. In the test simulator the
#'   usable marker is near 1 and the aliased or undrifted cases are below 0.03.
#'
#' @return A list of class \code{bn_transfer} with these parts.
#'   \describe{
#'     \item{\code{x}}{The corrected cell table, in the rows and order of
#'       \code{x}.}
#'     \item{\code{lambda}}{A tibble with one row per population and marker:
#'       \code{lambda_hat}, \code{se}, \code{lambda_used}, \code{n_batches},
#'       \code{n_rows}, \code{resid_sd_d} and \code{reason}.}
#'     \item{\code{settings}}{The arguments of the call.}
#'   }
#'   One message names how many population and marker pairs fell back to 1.
#'
#' @seealso \code{\link{bn_apply}} for the correction that is rescaled,
#'   \code{\link{bn_evaluate}} to score it.
#' @examples
#' \dontrun{
#' res <- bn_apply(model, cells)
#' tr <- bn_transfer(res, cells, covariates = "condition")
#' tr$lambda
#' }
#' @export
bn_transfer <- function(
  result,
  x,
  covariates = NULL,
  donor = NULL,
  lambda = "estimate",
  min_batches = 3,
  max_se = 0.25,
  min_d_ratio = 0.05
) {
  .bn_stop_missing(c(result = missing(result), x = missing(x)))
  if (!inherits(result, "bn_result")) {
    stop("'result' must be a bn_result from bn_apply().", call. = FALSE)
  }
  model <- result$model
  cols <- model$columns
  if (!inherits(model, "bn_node_quantile_model") || is.null(result$nodes)) {
    stop(
      "bn_transfer() needs a node-quantile model; a paired model has no nodes to fit lambda within.",
      call. = FALSE
    )
  }
  if (!is.data.frame(x) || nrow(x) != nrow(result$x)) {
    stop("'x' must have the same rows as 'result$x'.", call. = FALSE)
  }
  inp <- .bn_input(x, cols, model$markers, fitted = TRUE)
  if (!identical(inp$sample_ids, as.character(result$x[[cols$sample]]))) {
    stop(
      "'x' must have the same rows as 'result$x', in the same order (its sample ids differ).",
      call. = FALSE
    )
  }
  .bn_check_covariates(covariates, x, cols)
  if (!is.null(donor)) {
    if (!is.character(donor) || length(donor) != 1 || is.na(donor)) {
      stop("'donor' must be one column name of 'x'.", call. = FALSE)
    }
    .bn_check_covariates(donor, x, cols)
  }
  estimate <- identical(lambda, "estimate")
  if (
    !estimate &&
      !(is.numeric(lambda) && length(lambda) == 1 && is.finite(lambda))
  ) {
    stop("'lambda' must be \"estimate\" or one finite number.", call. = FALSE)
  }
  for (arg in c("min_batches", "max_se", "min_d_ratio")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0) {
      stop(sprintf("'%s' must be one positive number.", arg), call. = FALSE)
    }
  }

  markers <- model$markers
  label <- as.character(inp$population)
  pops <- sort(unique(label[!is.na(label)]), method = "radix")
  if (estimate) {
    table <- .bn_transfer_table(
      result,
      x,
      cols,
      markers,
      label,
      pops,
      covariates,
      donor,
      min_batches,
      max_se,
      min_d_ratio
    )
    n_back <- sum(!is.na(table$reason))
    message(
      sprintf(
        "bn_transfer(): %d of %d population x marker pairs fell back to lambda = 1 (see $lambda$reason).",
        n_back,
        nrow(table)
      )
    )
  } else {
    table <- .bn_transfer_grid(pops, markers)
    table$lambda_used <- lambda
  }

  out <- .bn_transfer_apply(result$x, x, markers, label, table)
  structure(
    list(
      x = out,
      lambda = table,
      settings = list(
        covariates = covariates,
        donor = donor,
        lambda = lambda,
        min_batches = min_batches,
        max_se = max_se,
        min_d_ratio = min_d_ratio,
        min_cells = .bn_transfer_min_cells
      )
    ),
    class = "bn_transfer"
  )
}

# One row per population and marker, the estimate columns empty.
.bn_transfer_grid <- function(pops, markers) {
  grid <- expand.grid(
    marker = markers,
    population = pops,
    stringsAsFactors = FALSE
  )
  tibble::tibble(
    population = grid$population,
    marker = grid$marker,
    lambda_hat = NA_real_,
    se = NA_real_,
    lambda_used = NA_real_,
    n_batches = NA_integer_,
    n_rows = NA_integer_,
    resid_sd_d = NA_real_,
    reason = NA_character_
  )
}

# corrected = raw - lambda * (raw - bridgenorm corrected); lambda 1 and 0 return the stored values exactly.
.bn_transfer_apply <- function(corrected, raw, markers, label, table) {
  out <- corrected
  for (m in markers) {
    lam <- rep(1, length(label))
    rows <- table[table$marker == m, , drop = FALSE]
    lam_pop <- rows$lambda_used[match(label, rows$population)]
    lam[!is.na(lam_pop)] <- lam_pop[!is.na(lam_pop)]
    r <- raw[[m]]
    cc <- corrected[[m]]
    # raw - 1 * (raw - cc) is not cc in floating point, so lambda 1 keeps cc itself.
    v <- cc
    mix <- lam != 1 & lam != 0 & is.finite(r) & is.finite(cc)
    v[mix] <- r[mix] - lam[mix] * (r[mix] - cc[mix])
    zero <- lam == 0
    v[zero] <- r[zero]
    out[[m]] <- v
  }
  out
}

# Fit lambda for every population and marker on the study samples.
.bn_transfer_table <- function(
  result,
  x,
  cols,
  markers,
  label,
  pops,
  covariates,
  donor,
  min_batches,
  max_se,
  min_d_ratio
) {
  study <- is.na(x[[cols$reference]]) & !is.na(result$nodes) & !is.na(label)
  rows <- which(study)
  # Sample-level terms are constant within a sample, so the first row of each sample carries them.
  sample_id <- as.character(x[[cols$sample]])
  info <- tibble::tibble(
    sample = sample_id[rows],
    batch = as.character(x[[cols$batch]])[rows],
    pop = label[rows],
    node = as.character(result$nodes)[rows]
  )
  for (i in seq_along(covariates)) {
    info[[paste0("cv", i)]] <- x[[covariates[i]]][rows]
  }
  info$donor <- if (is.null(donor)) {
    NA_character_
  } else {
    as.character(x[[donor]])[rows]
  }
  out <- list()
  for (m in markers) {
    r <- x[[m]][rows]
    cc <- result$x[[m]][rows]
    cells <- info
    cells$y <- r
    cells$d <- r - cc
    cells <- cells[is.finite(cells$y) & is.finite(cells$d), , drop = FALSE]
    # Median per study sample and node; rows with fewer than 10 cells are left out.
    sn <- cells |>
      dplyr::summarise(
        y = stats::median(.data$y),
        d = stats::median(.data$d),
        n = dplyr::n(),
        .by = c(
          "pop",
          "sample",
          "node",
          "batch",
          dplyr::starts_with("cv"),
          "donor"
        )
      ) |>
      dplyr::filter(.data$n >= .bn_transfer_min_cells)
    for (p in pops) {
      out[[length(out) + 1]] <- .bn_transfer_one(
        sn[sn$pop == p, , drop = FALSE],
        p,
        m,
        length(covariates),
        !is.null(donor),
        min_batches,
        max_se,
        min_d_ratio
      )
    }
  }
  dplyr::bind_rows(out)
}

# One population and marker: the lm of y on node, covariates, donor and d, then the identification checks.
.bn_transfer_one <- function(
  sn,
  pop,
  marker,
  n_cov,
  use_donor,
  min_batches,
  max_se,
  min_d_ratio
) {
  blank <- tibble::tibble(
    population = pop,
    marker = marker,
    lambda_hat = NA_real_,
    se = NA_real_,
    lambda_used = 1,
    n_batches = NA_integer_,
    n_rows = NA_integer_,
    resid_sd_d = NA_real_,
    reason = NA_character_
  )
  cv <- if (n_cov > 0) paste0("cv", seq_len(n_cov)) else character(0)
  # Drop rows with a missing term, then the terms with a single level, which lm cannot use.
  sn <- sn[stats::complete.cases(sn[c("y", "d", cv)]), , drop = FALSE]
  repeated <- FALSE
  if (use_donor) {
    sn <- sn[!is.na(sn$donor), , drop = FALSE]
    n_b <- tapply(sn$batch, sn$donor, function(b) length(unique(b)))
    repeated <- any(n_b >= 2)
  }
  blank$n_rows <- nrow(sn)
  blank$n_batches <- length(unique(sn$batch))
  if (blank$n_batches < min_batches) {
    blank$reason <- sprintf(
      "fewer than min_batches (%g) batches with study rows",
      min_batches
    )
    return(blank)
  }
  terms <- c("node", cv, if (repeated) "donor")
  terms <- terms[vapply(
    terms,
    function(t) length(unique(sn[[t]])) > 1,
    logical(1)
  )]
  if (nrow(sn) < 3) {
    blank$reason <- "too few rows for the fit"
    return(blank)
  }
  for (t in terms) {
    if (is.character(sn[[t]])) {
      sn[[t]] <- factor(sn[[t]])
    }
  }
  rhs <- if (length(terms) > 0) paste(terms, collapse = " + ") else "1"
  # Residual SD of d after the other terms: how much variation identifies lambda.
  d_fit <- stats::lm(stats::as.formula(paste("d ~", rhs)), data = sn)
  blank$resid_sd_d <- stats::sd(stats::residuals(d_fit))
  fit <- stats::lm(stats::as.formula(paste("y ~", rhs, "+ d")), data = sn)
  if (stats::df.residual(fit) < 1) {
    blank$reason <- "no residual degrees of freedom for the fit"
    return(blank)
  }
  est <- stats::coef(fit)[["d"]]
  # Residual SD of d against the spread of y: a ratio near 0 means the other terms (a covariate aliased with batch)
  # explain d, or d has no drift to estimate from.
  ratio <- blank$resid_sd_d / stats::sd(sn$y)
  if (is.na(est) || !is.finite(ratio) || ratio < min_d_ratio) {
    blank$reason <- sprintf(
      "d is nearly constant after the other terms (residual SD / SD of y below min_d_ratio %g)",
      min_d_ratio
    )
    return(blank)
  }
  se <- suppressWarnings(summary(fit)$coefficients["d", "Std. Error"])
  blank$lambda_hat <- est
  blank$se <- se
  if (!is.finite(se) || se > max_se) {
    blank$reason <- sprintf("standard error above max_se (%g)", max_se)
    return(blank)
  }
  blank$lambda_used <- est
  blank
}

#' @export
print.bn_transfer <- function(x, ...) {
  l <- x$lambda
  cat("<bn_transfer> (experimental)\n")
  cat(
    sprintf(
      "%d population x marker pair(s); lambda_used from %.3g to %.3g.\n",
      nrow(l),
      min(l$lambda_used),
      max(l$lambda_used)
    )
  )
  back <- !is.na(l$reason)
  if (any(back)) {
    cat(sprintf("%d pair(s) fell back to lambda = 1.\n", sum(back)))
  }
  print(
    l[c("population", "marker", "lambda_hat", "se", "lambda_used", "reason")],
    ...
  )
  invisible(x)
}
