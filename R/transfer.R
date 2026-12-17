# Internal study-sensitivity rescale (lambda) and Empirical Bayes residual batch alignment (gamma)
# applied to study cells inside bn_apply().

# Fewest cells for a (study sample, node) row to enter the transfer fit.
.bn_transfer_min_cells <- 10L

# Validate study-transfer arguments for bn_apply(); deduplicates donor from covariates.
.bn_check_transfer_args <- function(
  covariates,
  donor,
  min_batches,
  max_se,
  min_d_ratio,
  x,
  cols
) {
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
  for (arg in c("min_batches", "max_se", "min_d_ratio")) {
    v <- get(arg)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0) {
      stop(sprintf("'%s' must be one positive number.", arg), call. = FALSE)
    }
  }
  list(covariates = covariates, donor = donor)
}

# Adapt bn_apply()'s bridge correction to study samples in two covariate-protected steps
# (between-batch sensitivity lambda + Empirical Bayes residual batch shifts gamma).
# Study cells only are adjusted; bridge cells keep their exact bridge-corrected values.
.bn_study_transfer <- function(
  res,
  x,
  inp,
  covariates = NULL,
  donor = NULL,
  min_batches = 3,
  max_se = 0.25,
  min_d_ratio = 0.05
) {
  model <- res$model
  if (!inherits(model, "bn_node_quantile_model") || is.null(res$nodes)) {
    return(res)
  }
  cols <- model$columns
  markers <- model$markers
  label <- as.character(inp$population)
  pops <- sort(unique(label[!is.na(label)]), method = "radix")
  is_study <- if (cols$reference %in% names(x)) {
    is.na(x[[cols$reference]])
  } else {
    rep(TRUE, nrow(x))
  }
  batch_vec <- as.character(x[[cols$batch]])

  st <- .bn_transfer_study_info(
    x,
    res$nodes,
    cols,
    label,
    is_study,
    covariates,
    donor
  )
  table <- .bn_transfer_table(
    res,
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
  out <- .bn_transfer_apply(
    res$x,
    x,
    markers,
    label,
    table,
    is_study = is_study
  )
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

  res$x <- out
  res$lambda <- table
  res$residual <- resid_table
  res$transfer <- list(
    covariates = covariates,
    donor = donor,
    min_batches = min_batches,
    max_se = max_se,
    min_d_ratio = min_d_ratio,
    min_cells = .bn_transfer_min_cells
  )
  res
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
.bn_transfer_apply <- function(
  corrected,
  raw,
  markers,
  label,
  table,
  is_study = NULL
) {
  if (is.null(is_study)) {
    is_study <- rep(TRUE, length(label))
  }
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
    mix <- is_study & lam != 1 & lam != 0 & is.finite(r) & is.finite(cc)
    v[mix] <- r[mix] - lam[mix] * (r[mix] - cc[mix])
    zero <- is_study & lam == 0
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
