# EXPERIMENTAL: study-sensitivity rescale and Empirical Bayes residual batch alignment of bridgenorm's correction.

# Fewest cells for a (study sample, node) row to enter the transfer fit.
.bn_transfer_min_cells <- 10L

#' Rescale and align the correction of study cells (experimental)
#'
#' bridgenorm learns each batch's technical effect from bridge cells.
#' \code{bn_transfer()} adapts that correction to study samples in two
#' covariate-protected steps per population and marker:
#' \enumerate{
#'   \item It estimates a study sensitivity \code{lambda} from between-batch
#'     drift and rescales the \code{\link{bn_apply}} correction:
#'     \code{y1 = raw - lambda * (raw - bridgenorm corrected)}.
#'     \code{lambda = 1} keeps the \code{bn_apply()} values unchanged, and
#'     \code{lambda = 0} returns the raw values.
#'   \item When \code{residual = "eb"} (default, with \code{lambda = "estimate"}),
#'     it estimates any remaining per-batch shift \code{gamma} in the study
#'     samples (controlling for \code{node}, \code{covariates} and repeated
#'     \code{donor}s), shrinks it toward 0 by Empirical Bayes using sample-level
#'     standard errors, and subtracts the shrunk shift from study cells only.
#' }
#'
#' @section Experimental:
#' This function is experimental and may change without notice.
#' \itemize{
#'   \item Study samples enter this estimate. \code{\link{bn_fit}} never uses
#'     them.
#'   \item Both \code{lambda} and \code{gamma} are confounded with any biology
#'     that varies with batch, unless \code{covariates} or repeated \code{donor}s
#'     separate the two (Nygaard et al. 2016,
#'     doi:10.1093/biostatistics/kxv027).
#' }
#'
#' @details
#' Step 1 (\code{lambda}) applies to every cell of \code{x}, bridge cells
#' included, so that a numeric \code{lambda = 0} returns \code{x} exactly and
#' \code{lambda = 1} returns \code{result$x} exactly. Step 2 (\code{residual})
#' runs only when \code{lambda = "estimate"} and applies to study cells only,
#' leaving bridge cells aligned as in Step 1.
#'
#' Estimation uses study samples only (cells with a missing reference id, or all
#' cells when \code{x} omits the reference column) and needs a node-quantile
#' model. For each population (the population column of the model, or
#' \code{"all"}) and marker it builds one row per study sample and node with at
#' least 10 cells. \code{y} is the mean raw marker value of that row, and
#' \code{d_batch} is the batch mean (within each node) of the raw value minus
#' the \code{bn_apply()} value, so \code{lambda} is identified by between-batch
#' drift rather than within-batch quantile stretching. It fits
#' \code{y ~ node + covariates (+ donor) + d_batch} with
#' \code{\link[stats]{lm}}. A donor measured in two or more batches adds donor
#' fixed effects. Standard errors are computed by leave-one-batch-out jackknife
#' so that batch-level correlation is accounted for.
#'
#' \code{lambda_used} is \code{lambda_hat}, with no clamping, unless one of
#' these identification checks fails. Then \code{lambda_used} is 1 and
#' \code{reason} says which check failed.
#' \itemize{
#'   \item Fewer than \code{min_batches} batches have study rows.
#'   \item \code{d_batch} is nearly constant after the other terms. The residual
#'     SD of \code{d_batch} divided by the SD of the sample-by-node means of
#'     \code{y} is below \code{min_d_ratio}. A covariate aliased with batch, or
#'     a marker the correction hardly moves, fails here.
#'   \item The leave-one-batch-out jackknife standard error of \code{lambda_hat}
#'     is non-finite (e.g., one batch solely identifies the slope) or exceeds
#'     \code{max_se}.
#' }
#' A population with too few rows, or no residual degrees of freedom, also gets
#' 1.
#'
#' In Step 2 (\code{residual = "eb"}), each study sample's node-centered mean of
#' \code{y1} (weighted by cell counts over nodes with at least 10 cells) is
#' regressed on \code{covariates (+ donor) + batch} using sum-to-zero contrasts
#' for \code{batch}. Samples are the replicates. If \code{batch} is rank
#' deficient (for example aliased with a covariate), fewer than
#' \code{min_batches} batches have study samples, or no residual degrees of
#' freedom remain, every \code{gamma_used} is 0. Otherwise, between-batch
#' residual variance \code{tau^2} is estimated by method of moments
#' \code{max(0, mean(gamma_hat^2) - mean(se^2))}, and each batch shift is shrunk
#' toward 0 with weight \code{tau^2 / (tau^2 + se^2)} and recentered to mean 0.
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
#'   population and marker, for sensitivity runs. When numeric, no residual
#'   batch alignment is applied.
#' @param residual \code{"eb"} (default) removes Empirical Bayes shrunk residual
#'   per-batch shifts from study cells after \code{lambda} rescaling;
#'   \code{"none"} applies \code{lambda} rescaling only.
#' @param min_batches Fewest batches with study rows that a fit needs. Default 3.
#' @param max_se Largest leave-one-batch-out jackknife standard error of
#'   \code{lambda_hat} that is still used. Default 0.25.
#' @param min_d_ratio Smallest residual SD of \code{d_batch}, as a fraction of
#'   the SD of \code{y}, that a fit needs. Default 0.05.
#'
#' @return A list of class \code{bn_transfer} with these parts.
#'   \describe{
#'     \item{\code{x}}{The corrected cell table, in the rows and order of
#'       \code{x}.}
#'     \item{\code{lambda}}{A tibble with one row per population and marker:
#'       \code{lambda_hat}, \code{se}, \code{lambda_used}, \code{n_batches},
#'       \code{n_rows}, \code{resid_sd_d} and \code{reason}.}
#'     \item{\code{residual}}{A tibble with one row per population, marker and
#'       batch: \code{gamma_hat}, \code{se}, \code{weight}, \code{gamma_used}
#'       and \code{reason}, or \code{NULL} when \code{residual = "none"} or
#'       \code{lambda} is numeric.}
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
#' tr$residual
#' }
#' @export
bn_transfer <- function(
  result,
  x,
  covariates = NULL,
  donor = NULL,
  lambda = "estimate",
  residual = c("eb", "none"),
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
    # Avoid adding the same column twice if the caller also listed donor in covariates.
    covariates <- setdiff(covariates, donor)
    if (length(covariates) == 0) {
      covariates <- NULL
    }
  }
  estimate <- identical(lambda, "estimate")
  if (
    !estimate &&
      !(is.numeric(lambda) && length(lambda) == 1 && is.finite(lambda))
  ) {
    stop("'lambda' must be \"estimate\" or one finite number.", call. = FALSE)
  }
  residual <- match.arg(residual)
  for (arg in c("min_batches", "max_se", "min_d_ratio")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0) {
      stop(sprintf("'%s' must be one positive number.", arg), call. = FALSE)
    }
  }

  markers <- model$markers
  label <- as.character(inp$population)
  pops <- sort(unique(label[!is.na(label)]), method = "radix")
  is_study <- if (cols$reference %in% names(x)) {
    is.na(x[[cols$reference]])
  } else {
    rep(TRUE, nrow(x))
  }
  batch_vec <- as.character(x[[cols$batch]])

  st <- NULL
  if (estimate) {
    st <- .bn_transfer_study_info(
      x,
      result$nodes,
      cols,
      label,
      is_study,
      covariates,
      donor
    )
    table <- .bn_transfer_table(
      result,
      x,
      st,
      markers,
      pops,
      length(covariates),
      !is.null(donor),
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

  resid_table <- NULL
  if (estimate && residual == "eb") {
    resid_table <- .bn_transfer_residual_table(
      out,
      st,
      markers,
      pops,
      length(covariates),
      !is.null(donor),
      min_batches
    )
    out <- .bn_transfer_apply_residual(
      out,
      markers,
      label,
      batch_vec,
      is_study,
      resid_table
    )
  }

  structure(
    list(
      x = out,
      lambda = table,
      residual = resid_table,
      settings = list(
        covariates = covariates,
        donor = donor,
        lambda = lambda,
        residual = if (estimate) residual else "none",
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

# Subtract EB-shrunk residual batch shifts from study cells only.
.bn_transfer_apply_residual <- function(
  corrected,
  markers,
  label,
  batch,
  is_study,
  resid_table
) {
  if (is.null(resid_table) || nrow(resid_table) == 0) {
    return(corrected)
  }
  active <- resid_table[
    is.finite(resid_table$gamma_used) & resid_table$gamma_used != 0,
    ,
    drop = FALSE
  ]
  if (nrow(active) == 0) {
    return(corrected)
  }
  study_idx <- which(is_study & !is.na(label) & !is.na(batch))
  if (length(study_idx) == 0) {
    return(corrected)
  }
  # Map each study cell once to an integer (population, batch) id so the marker loop does O(1) indexing.
  u_pop <- unique(active$population)
  u_bat <- unique(active$batch)
  n_bat <- length(u_bat)
  p_id <- match(label[study_idx], u_pop)
  b_id <- match(batch[study_idx], u_bat)
  in_scope <- !is.na(p_id) & !is.na(b_id)
  if (!any(in_scope)) {
    return(corrected)
  }
  idx_scope <- study_idx[in_scope]
  pb_id <- (p_id[in_scope] - 1L) * n_bat + b_id[in_scope]
  n_pb <- length(u_pop) * n_bat

  out <- corrected
  for (m in unique(active$marker)) {
    rt <- active[active$marker == m, , drop = FALSE]
    gamma_map <- numeric(n_pb)
    rt_pb <- (match(rt$population, u_pop) - 1L) *
      n_bat +
      match(rt$batch, u_bat)
    gamma_map[rt_pb] <- rt$gamma_used
    g <- gamma_map[pb_id]
    nz <- which(g != 0)
    if (length(nz) > 0) {
      v <- out[[m]]
      idx <- idx_scope[nz]
      fin <- is.finite(v[idx])
      v[idx[fin]] <- v[idx[fin]] - g[nz[fin]]
      out[[m]] <- v
    }
  }
  out
}

# Build study-cell metadata and precomputed (pop, sample, node) group index shared by lambda and residual fits.
.bn_transfer_study_info <- function(
  x,
  nodes,
  cols,
  label,
  is_study,
  covariates,
  donor
) {
  study <- is_study & !is.na(nodes) & !is.na(label)
  rows <- which(study)
  sample_id <- as.character(x[[cols$sample]])[rows]
  batch <- as.character(x[[cols$batch]])[rows]
  pop <- label[rows]
  node <- as.character(nodes)[rows]
  key <- paste(pop, sample_id, node, sep = "\r")
  first <- !duplicated(key)
  u_keys <- key[first]
  grp_id <- match(key, u_keys)
  meta <- tibble::tibble(
    pop = pop[first],
    sample = sample_id[first],
    node = node[first],
    batch = batch[first]
  )
  for (i in seq_along(covariates)) {
    meta[[paste0("cv", i)]] <- x[[covariates[i]]][rows[first]]
  }
  meta$donor <- if (is.null(donor)) {
    rep(NA_character_, nrow(meta))
  } else {
    as.character(x[[donor]])[rows[first]]
  }
  list(rows = rows, grp_id = grp_id, n_groups = nrow(meta), meta = meta)
}

# Fast C-level group means for one or two numeric vectors over precomputed integer group ids.
.bn_transfer_group_means <- function(st, y, d = NULL) {
  if (st$n_groups == 0L || length(st$rows) == 0L) {
    out <- st$meta
    out$y <- numeric(0)
    if (!is.null(d)) {
      out$d <- numeric(0)
    }
    out$n <- integer(0)
    return(out)
  }
  ok <- if (is.null(d)) is.finite(y) else is.finite(y) & is.finite(d)
  g <- st$grp_id[ok]
  if (length(g) == 0L) {
    out <- st$meta[0, , drop = FALSE]
    out$y <- numeric(0)
    if (!is.null(d)) {
      out$d <- numeric(0)
    }
    out$n <- integer(0)
    return(out)
  }
  n_all <- tabulate(g, nbins = st$n_groups)
  keep_g <- which(n_all >= .bn_transfer_min_cells)
  if (length(keep_g) == 0L) {
    out <- st$meta[0, , drop = FALSE]
    out$y <- numeric(0)
    if (!is.null(d)) {
      out$d <- numeric(0)
    }
    out$n <- integer(0)
    return(out)
  }
  mat <- if (is.null(d)) {
    matrix(y[ok], ncol = 1L)
  } else {
    cbind(y[ok], d[ok])
  }
  sums <- rowsum(mat, g, reorder = TRUE)
  pos <- match(keep_g, as.integer(rownames(sums)))
  n_keep <- n_all[keep_g]
  out <- st$meta[keep_g, , drop = FALSE]
  out$y <- sums[pos, 1L] / n_keep
  if (!is.null(d)) {
    out$d <- sums[pos, 2L] / n_keep
  }
  out$n <- n_keep
  out
}

# Fit lambda for every population and marker on the study samples.
.bn_transfer_table <- function(
  result,
  x,
  st,
  markers,
  pops,
  n_cov,
  use_donor,
  min_batches,
  max_se,
  min_d_ratio
) {
  if (length(pops) == 0 || length(markers) == 0) {
    return(.bn_transfer_grid(character(), character()))
  }
  rows <- st$rows
  out <- list()
  for (m in markers) {
    r <- x[[m]][rows]
    cc <- result$x[[m]][rows]
    sn <- .bn_transfer_group_means(st, r, r - cc)
    for (p in pops) {
      out[[length(out) + 1]] <- .bn_transfer_one(
        sn[sn$pop == p, , drop = FALSE],
        p,
        m,
        n_cov,
        use_donor,
        min_batches,
        max_se,
        min_d_ratio
      )
    }
  }
  dplyr::bind_rows(out)
}

# One population and marker: lm of y on node, covariates, donor and batch-level d, with LOBO jackknife SE.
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
  sn <- sn[stats::complete.cases(sn[c("y", "d", cv)]), , drop = FALSE]
  repeated <- FALSE
  if (use_donor) {
    sn <- sn[!is.na(sn$donor), , drop = FALSE]
    n_b <- tapply(sn$batch, sn$donor, function(b) length(unique(b)))
    repeated <- any(n_b >= 2)
  }
  blank$n_rows <- nrow(sn)
  batches <- unique(sn$batch)
  blank$n_batches <- length(batches)
  if (blank$n_batches < min_batches) {
    blank$reason <- sprintf(
      "fewer than min_batches (%g) batches with study rows",
      min_batches
    )
    return(blank)
  }
  # Average d within each (batch, node) so lambda is identified by between-batch drift, not within-batch stretch.
  bn_key <- paste(sn$batch, sn$node, sep = "\r")
  d_batch_mean <- tapply(sn$d, bn_key, mean)
  sn$d_batch <- unname(as.numeric(d_batch_mean[bn_key]))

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
  d_fit <- stats::lm(stats::as.formula(paste("d_batch ~", rhs)), data = sn)
  blank$resid_sd_d <- stats::sd(stats::residuals(d_fit))
  fml <- stats::as.formula(paste("y ~", rhs, "+ d_batch"))
  fit <- stats::lm(fml, data = sn)
  if (stats::df.residual(fit) < 1) {
    blank$reason <- "no residual degrees of freedom for the fit"
    return(blank)
  }
  est <- stats::coef(fit)[["d_batch"]]
  ratio <- blank$resid_sd_d / stats::sd(sn$y)
  if (is.na(est) || !is.finite(ratio) || ratio < min_d_ratio) {
    blank$reason <- sprintf(
      "d is nearly constant after the other terms (residual SD / SD of y below min_d_ratio %g)",
      min_d_ratio
    )
    return(blank)
  }
  # Leave-one-batch-out jackknife SE accounts for batch-level clustering of d and within-sample correlation.
  loo <- vapply(
    batches,
    function(b) {
      sub <- sn[sn$batch != b, , drop = FALSE]
      sub_terms <- terms[vapply(
        terms,
        function(t) length(unique(sub[[t]])) > 1,
        logical(1)
      )]
      sub_rhs <- if (length(sub_terms) > 0) {
        paste(sub_terms, collapse = " + ")
      } else {
        "1"
      }
      sub_fit <- stats::lm(
        stats::as.formula(paste("y ~", sub_rhs, "+ d_batch")),
        data = sub
      )
      if (stats::df.residual(sub_fit) < 1) {
        return(NA_real_)
      }
      unname(stats::coef(sub_fit)[["d_batch"]])
    },
    numeric(1)
  )
  nb <- length(batches)
  se <- if (all(is.finite(loo)) && nb >= 2) {
    sqrt((nb - 1) / nb * sum((loo - mean(loo))^2))
  } else {
    NA_real_
  }
  blank$lambda_hat <- est
  blank$se <- se
  if (!is.finite(se) || se > max_se) {
    blank$reason <- sprintf("standard error above max_se (%g)", max_se)
    return(blank)
  }
  blank$lambda_used <- est
  blank
}

# Empty residual table with the standard columns.
.bn_transfer_empty_residual <- function() {
  tibble::tibble(
    population = character(),
    marker = character(),
    batch = character(),
    gamma_hat = numeric(),
    se = numeric(),
    weight = numeric(),
    gamma_used = numeric(),
    reason = character()
  )
}

# Fit EB-shrunk residual batch shifts on study samples after lambda rescaling.
.bn_transfer_residual_table <- function(
  y1_df,
  st,
  markers,
  pops,
  n_cov,
  use_donor,
  min_batches
) {
  if (length(pops) == 0 || length(markers) == 0) {
    return(.bn_transfer_empty_residual())
  }
  rows <- st$rows
  out <- list()
  for (m in markers) {
    sn <- .bn_transfer_group_means(st, y1_df[[m]][rows])
    names(sn)[names(sn) == "y"] <- "y1"
    for (p in pops) {
      out[[length(out) + 1]] <- .bn_transfer_residual_one(
        sn[sn$pop == p, , drop = FALSE],
        p,
        m,
        n_cov,
        use_donor,
        min_batches
      )
    }
  }
  if (length(out) == 0) {
    return(.bn_transfer_empty_residual())
  }
  dplyr::bind_rows(out)
}

# One population and marker: node-centered sample means regressed on covariates (+ donor) + batch, EB shrunk to 0.
.bn_transfer_residual_one <- function(
  sn,
  pop,
  marker,
  n_cov,
  use_donor,
  min_batches
) {
  cv <- if (n_cov > 0) paste0("cv", seq_len(n_cov)) else character(0)
  sn <- sn[stats::complete.cases(sn[c("y1", cv)]), , drop = FALSE]
  if (use_donor) {
    sn <- sn[!is.na(sn$donor), , drop = FALSE]
  }
  batches <- sort(unique(sn$batch), method = "radix")
  make_zero <- function(reason) {
    if (length(batches) == 0) {
      return(tibble::tibble(
        population = character(),
        marker = character(),
        batch = character(),
        gamma_hat = numeric(),
        se = numeric(),
        weight = numeric(),
        gamma_used = numeric(),
        reason = character()
      ))
    }
    tibble::tibble(
      population = pop,
      marker = marker,
      batch = batches,
      gamma_hat = NA_real_,
      se = NA_real_,
      weight = 0,
      gamma_used = 0,
      reason = reason
    )
  }
  if (length(batches) < min_batches) {
    return(make_zero(sprintf(
      "fewer than min_batches (%g) batches with study rows",
      min_batches
    )))
  }

  # Center each node across study samples, then average per sample weighted by cell count.
  # This removes cell-composition differences while keeping samples as the independent replicates.
  node_means <- tapply(sn$y1, sn$node, mean)
  sn$y_adj <- sn$y1 - unname(as.numeric(node_means[sn$node]))
  s_df <- sn |>
    dplyr::summarise(
      y = stats::weighted.mean(.data$y_adj, .data$n),
      .by = c("sample", "batch", dplyr::all_of(cv), "donor")
    )

  repeated <- FALSE
  if (use_donor) {
    n_b <- tapply(s_df$batch, s_df$donor, function(b) length(unique(b)))
    repeated <- any(n_b >= 2)
  }
  terms <- c(cv, if (repeated) "donor")
  terms <- terms[vapply(
    terms,
    function(t) length(unique(s_df[[t]])) > 1,
    logical(1)
  )]
  for (t in terms) {
    if (is.character(s_df[[t]])) {
      s_df[[t]] <- factor(s_df[[t]])
    }
  }
  s_df$batch_f <- factor(s_df$batch, levels = batches)
  stats::contrasts(s_df$batch_f) <- stats::contr.sum(length(batches))

  rhs <- paste(c(terms, "batch_f"), collapse = " + ")
  fit <- stats::lm(stats::as.formula(paste("y ~", rhs)), data = s_df)
  if (stats::df.residual(fit) < 1) {
    return(make_zero("no residual degrees of freedom for residual batch fit"))
  }

  cf <- stats::coef(fit)
  b_names <- paste0("batch_f", seq_len(length(batches) - 1))
  if (!all(b_names %in% names(cf)) || anyNA(cf[b_names])) {
    return(make_zero("batch is aliased with covariates or donor"))
  }
  V <- stats::vcov(fit)
  if (!all(b_names %in% rownames(V))) {
    return(make_zero("batch variance-covariance is not estimable"))
  }
  Vb <- V[b_names, b_names, drop = FALSE]
  if (any(!is.finite(Vb))) {
    return(make_zero("non-finite standard error in residual batch fit"))
  }

  g_hat <- numeric(length(batches))
  names(g_hat) <- batches
  g_hat[seq_len(length(batches) - 1)] <- unname(cf[b_names])
  g_hat[length(batches)] <- -sum(g_hat[seq_len(length(batches) - 1)])

  se2 <- numeric(length(batches))
  names(se2) <- batches
  se2[seq_len(length(batches) - 1)] <- diag(Vb)
  se2[length(batches)] <- sum(Vb)
  if (any(!is.finite(se2)) || any(se2 < 0)) {
    return(make_zero("non-finite standard error in residual batch fit"))
  }

  tau2 <- max(0, mean(g_hat^2) - mean(se2))
  w <- if (tau2 > 0) tau2 / (tau2 + se2) else rep(0, length(batches))
  g_eb <- w * g_hat
  # Recenter shrunk shifts to mean 0 so they introduce no global offset.
  if (any(g_eb != 0)) {
    g_eb <- g_eb - mean(g_eb)
  }

  tibble::tibble(
    population = pop,
    marker = marker,
    batch = batches,
    gamma_hat = unname(g_hat),
    se = unname(sqrt(se2)),
    weight = unname(w),
    gamma_used = unname(g_eb),
    reason = NA_character_
  )
}

#' @export
print.bn_transfer <- function(x, ...) {
  l <- x$lambda
  cat("<bn_transfer> (experimental)\n")
  if (nrow(l) == 0) {
    cat("0 population x marker pairs.\n")
  } else {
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
  }
  if (!is.null(x$residual) && nrow(x$residual) > 0) {
    nz <- sum(is.finite(x$residual$gamma_used) & x$residual$gamma_used != 0)
    cat(sprintf(
      "Residual batch alignment (%s): %d of %d batch shift(s) non-zero (max |gamma| = %.3g).\n",
      x$settings$residual,
      nz,
      nrow(x$residual),
      max(abs(x$residual$gamma_used), na.rm = TRUE)
    ))
  }
  print(
    l[c("population", "marker", "lambda_hat", "se", "lambda_used", "reason")],
    ...
  )
  invisible(x)
}
