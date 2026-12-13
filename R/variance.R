# Batch variance of per-sample features: Type II sums of squares per term, shared variance and residual. Internal.
#
# Matches the "anova" engine of BatchVaria (feature weighting): per feature, the fraction of the total sum of
# squares that each term explains; then the mean over usable features.

# Percent of variance per component for a feature matrix.
# mat: features x samples; data: one row per sample, in the column order of mat, one column per term (batch first).
# Every column of `data` enters as a factor with sorted levels, in the formula ~ batch + covariates.
# Returns component (the terms, "shared", "residual") and percent, with n_features (the usable features) attached.
.bn_variance <- function(mat, data) {
  terms <- names(data)
  data[] <- lapply(data, function(v) {
    v <- as.character(v)
    factor(v, levels = sort(unique(v), method = "radix"))
  })
  y <- t(mat)
  rss <- function(cols) {
    if (length(cols) == 0) {
      return(colSums(sweep(y, 2, colMeans(y), "-")^2))
    }
    design <- stats::model.matrix(~., data = data[cols])
    res <- matrix(stats::lm.fit(design, y)$residuals, nrow = nrow(y))
    colSums(res^2)
  }
  tss <- rss(character(0))
  full <- rss(terms)
  ss <- vapply(
    terms,
    function(term) rss(setdiff(terms, term)) - full,
    numeric(ncol(y))
  )
  ss <- matrix(ss, nrow = ncol(y), dimnames = list(NULL, terms))
  usable <- is.finite(tss) & tss > 0
  frac <- cbind(
    ss,
    shared = tss - rowSums(ss) - full,
    residual = full
  )
  frac <- frac[usable, , drop = FALSE] / tss[usable]
  fraction <- colMeans(frac)
  fraction[abs(fraction) < sqrt(.Machine$double.eps)] <- 0
  percent <- 100 * fraction
  out <- tibble::tibble(
    component = colnames(frac),
    percent = unname(percent)
  )
  attr(out, "n_features") <- sum(usable)
  out
}

# The three feature sets of bn_evaluate() for every arm, and the variance table of each.
# arms: list of cell tables (the first is "uncorrected"); inp: .bn_input() of x; covariates: column names or NULL.
# Returns variance (feature_set, arm, component, percent, delta) and features (kept per set); both NULL when x has
# fewer than two study samples with a batch and complete covariates.
.bn_variance_sets <- function(
  arms,
  x,
  inp,
  cols,
  markers,
  covariates,
  seed,
  per_sample = 500,
  grid = 5,
  rlen = 100
) {
  ids <- inp$sample_ids
  samples <- inp$samples
  info <- data.frame(
    sample_id = samples$sample_id,
    batch = samples$batch,
    reference_id = samples$reference_id,
    stringsAsFactors = FALSE
  )
  first <- match(info$sample_id, ids)
  for (v in covariates) {
    info[[v]] <- as.character(x[[v]])[first]
  }
  need <- c("batch", covariates)
  study <- is.na(info$reference_id) &
    stats::complete.cases(info[need]) &
    !is.na(info$batch)
  study_ids <- sort(info$sample_id[study], method = "radix")
  if (length(study_ids) < 2) {
    message(
      "bn_evaluate(): fewer than two study samples with a batch and complete covariates; no variance report."
    )
    return(list(variance = NULL, features = NULL))
  }
  covdata <- info[match(study_ids, info$sample_id), need, drop = FALSE]
  rownames(covdata) <- study_ids
  # A number that differs in every sample becomes one level per sample and absorbs all the variance.
  study_rows_first <- first[match(study_ids, info$sample_id)]
  saturating <- covariates[vapply(
    covariates,
    function(v) {
      value <- x[[v]][study_rows_first]
      is.numeric(value) && length(value) > 2 && !anyDuplicated(value)
    },
    logical(1)
  )]
  if (length(saturating) > 0) {
    warning(
      "Numeric covariate(s) ",
      paste(saturating, collapse = ", "),
      " differ in every sample and are treated as factors, so their variance share means nothing. Cut them into groups first.",
      call. = FALSE
    )
  }
  nlev <- vapply(covdata, function(v) length(unique(v)), integer(1))
  if (any(nlev < 2)) {
    stop(
      sprintf(
        "The variance model needs two or more levels in: %s.",
        paste(names(nlev)[nlev < 2], collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # One map on the uncorrected cells of all samples, bridges included.
  base <- .bn_marker_matrix(arms[[1]], markers)
  complete <- stats::complete.cases(base)
  map <- .bn_variance_map(base, ids, complete, seed, per_sample, grid, rlen)

  study_rows <- which(ids %in% study_ids)
  sample_of <- ids[study_rows]
  group <- if (is.null(cols$population)) {
    rep("all", nrow(x))
  } else {
    as.character(x[[cols$population]])
  }
  pop_of <- group[study_rows]
  tables <- lapply(arms, function(arm) {
    m <- .bn_marker_matrix(arm, markers)[study_rows, , drop = FALSE]
    node <- rep(NA_character_, nrow(m))
    ok <- stats::complete.cases(m)
    node[ok] <- map$labels[.bn_node_nearest(m[ok, , drop = FALSE], map)]
    list(
      pop_median = .bn_group_medians(m, pop_of, sample_of, study_ids),
      node_median = .bn_group_medians(m, node, sample_of, study_ids),
      node_freq = .bn_node_freq(node, sample_of, study_ids)
    )
  })

  variance <- list()
  features <- list()
  for (set in .bn_feature_sets) {
    mats <- lapply(tables, `[[`, set)
    all_rows <- Reduce(union, lapply(mats, rownames))
    fill <- if (set == "node_freq") 0 else NA_real_
    mats <- lapply(mats, function(m) {
      padded <- matrix(
        fill,
        length(all_rows),
        ncol(m),
        dimnames = list(all_rows, colnames(m))
      )
      padded[rownames(m), ] <- m
      padded
    })
    keep <- Reduce(`&`, lapply(mats, function(m) rowSums(is.na(m)) == 0))
    features[[set]] <- tibble::tibble(
      feature_set = set,
      n_features_total = length(keep),
      n_features_kept = sum(keep)
    )
    if (!any(keep)) {
      next
    }
    variance[[set]] <- dplyr::bind_rows(
      lapply(mats, function(m) {
        .bn_variance(m[keep, , drop = FALSE], covdata)
      }),
      .id = "arm"
    )
  }
  variance <- dplyr::bind_rows(variance, .id = "feature_set")
  variance$delta <- variance$percent -
    variance$percent[match(
      paste(variance$feature_set, "uncorrected", variance$component),
      paste(variance$feature_set, variance$arm, variance$component)
    )]
  list(
    variance = variance[c(
      "feature_set",
      "arm",
      "component",
      "percent",
      "delta"
    )],
    features = dplyr::bind_rows(features)
  )
}

# The shared self-organising map: up to `per_sample` cells per sample, drawn after set.seed(seed), standardised,
# a grid x grid map trained after set.seed(seed) again. The caller's random number stream is restored.
.bn_variance_map <- function(
  base,
  ids,
  complete,
  seed,
  per_sample,
  grid,
  rlen
) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit(
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    },
    add = TRUE
  )
  set.seed(
    seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  rows <- which(complete)
  by_sample <- split(
    rows,
    factor(ids[rows], levels = sort(unique(ids[rows]), method = "radix"))
  )
  train <- unlist(
    lapply(by_sample, function(i) {
      i[sample.int(length(i), min(per_sample, length(i)))]
    }),
    use.names = FALSE
  )
  scaled <- scale(base[train, , drop = FALSE])
  if (!all(is.finite(scaled))) {
    stop(
      "A marker has zero variance in the map's training cells.",
      call. = FALSE
    )
  }
  set.seed(
    seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  som <- kohonen::som(
    scaled,
    grid = kohonen::somgrid(grid, grid),
    rlen = rlen,
    keep.data = FALSE
  )
  list(
    centre = attr(scaled, "scaled:center"),
    scale = attr(scaled, "scaled:scale"),
    nodes = som$codes[[1]],
    labels = sprintf("SOM%02d", seq_len(nrow(som$codes[[1]])))
  )
}

# Median of every marker per group and sample: rows "group|marker", one column per study sample, NA where a
# sample has no cell in the group. Cells without a group are dropped.
.bn_group_medians <- function(m, group, sample_of, study_ids) {
  keep <- !is.na(group)
  group <- factor(
    group[keep],
    levels = sort(unique(group[keep]), method = "radix")
  )
  smp <- factor(sample_of[keep], levels = study_ids)
  per_marker <- lapply(colnames(m), function(marker) {
    tab <- tapply(
      m[keep, marker],
      list(group, smp),
      stats::median,
      na.rm = TRUE
    )
    rownames(tab) <- paste(rownames(tab), marker, sep = "|")
    tab
  })
  out <- do.call(rbind, per_marker)
  storage.mode(out) <- "double"
  out
}

# Share of each sample's cells per node: rows nodes, columns study samples. A node a sample does not reach is 0.
.bn_node_freq <- function(node, sample_of, study_ids) {
  keep <- !is.na(node)
  tab <- table(
    node[keep],
    factor(sample_of[keep], levels = study_ids)
  )
  out <- unclass(tab)
  out <- sweep(out, 2, colSums(out), "/")
  storage.mode(out) <- "double"
  out
}
