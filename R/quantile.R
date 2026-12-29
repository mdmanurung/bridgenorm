# Two-pass node correction with per-node quantile maps: bn_fit() and its apply path.
#

.bn_node_quantile_schema_version <- "bn_node_quantile_model/4"
# The node-quantile fit on the internal input form; bn_fit() documents it.
.bn_fit_quantile <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  grid,
  cluster_markers,
  seed,
  min_cells = 50,
  unbridged = "abstain",
  train_cells = 500,
  rlen = 100,
  fallback = "global",
  quantile_probs = seq(0.025, 0.975, length.out = 21),
  shrink_k = 1000,
  sample_ids = NULL,
  shrink_target = "value",
  interp = "linear"
) {
  .bn_stop_missing(c(
    x = missing(x),
    samples = missing(samples),
    population = missing(population),
    markers = missing(markers),
    transform = missing(transform),
    anchor = missing(anchor),
    grid = missing(grid),
    cluster_markers = missing(cluster_markers),
    seed = missing(seed)
  ))
  .bn_check_quantile_args(
    quantile_probs,
    shrink_k,
    unbridged,
    fallback,
    shrink_target,
    interp
  )
  samples <- .bn_check_samples(samples)

  # Reference rows only, as .bn_fit_nodes() uses.
  d <- .bn_cells(x, samples, population, markers, sample_ids)
  .bn_warn_linear(x, markers)
  ref_rows <- which(d$cells$is_reference)
  x_ref <- x[ref_rows, , drop = FALSE]
  ids_ref <- d$cells$sample_id[ref_rows]
  pop_ref <- population[ref_rows]
  fit_pass <- function(xp, keep) {
    .bn_fit_nodes(
      x = xp,
      samples = samples,
      population = pop_ref,
      markers = markers,
      transform = transform,
      anchor = anchor,
      min_cells = min_cells,
      unbridged = unbridged,
      grid = grid,
      cluster_markers = cluster_markers,
      train_cells = train_cells,
      rlen = rlen,
      seed = seed,
      fallback = fallback,
      sample_ids = ids_ref,
      keep = keep
    )
  }
  integrate_pass <- function(m, xp, keep) {
    .bn_apply_nodes(
      m,
      xp,
      samples,
      pop_ref,
      transform = transform,
      unsupported = "abstain",
      sample_ids = ids_ref,
      keep = keep
    )
  }

  # Pass 1 node shift, then pass 2 on the shifted reference cells. A fit has already applied its global model to
  # its cells and assigned their nodes, so the integrate step takes those over (keep); pass 2 only needs its nodes.
  keep1 <- new.env()
  pass1 <- fit_pass(x_ref, keep1)
  x1 <- integrate_pass(pass1, x_ref, keep1)$x
  rm(keep1)
  keep2 <- new.env()
  pass2 <- fit_pass(x1, keep2)
  nodes <- keep2$nodes
  rm(keep2)

  # Quantiles per (batch, pass-2 node) with enough pooled reference cells.
  x1m <- .bn_marker_matrix(x1, markers)
  tabs <- .bn_node_tables(
    d$cells,
    ref_rows,
    nodes,
    x1m,
    anchor,
    min_cells,
    quantile_probs
  )
  ref_batch <- d$cells$batch[ref_rows]
  big_idx <- which(tabs$big)
  ref_donor <- d$cells$reference_id[ref_rows]
  batch_q <- lapply(
    split(big_idx, ref_batch[big_idx]),
    \(i) .bn_q_table(x1m[i, , drop = FALSE], quantile_probs, ref_donor[i])
  )
  goal <- .bn_quantile_goal(
    tabs$quantiles,
    batch_q,
    anchor,
    tabs$target_quantiles
  )
  .bn_warn_unmapped(
    ref_batch[big_idx],
    nodes[big_idx],
    goal$todo,
    setdiff(tabs$same_donors, anchor)
  )
  .bn_warn_node_mix(
    ref_batch,
    nodes,
    tabs$big,
    setdiff(tabs$same_donors, anchor),
    anchor
  )

  shrunk <- .bn_shrink_node_tables(
    tabs,
    goal,
    batch_q,
    x1m,
    anchor,
    markers,
    quantile_probs,
    shrink_k,
    shrink_target
  )

  present_batches <- sort(
    unique(as.character(
      samples$batch[as.character(samples$sample_id) %in% d$cells$sample_id]
    )),
    method = "radix"
  )
  study_only <- setdiff(present_batches, pass1$global_paired$known_batches)

  .bn_assemble_quantile_model(
    markers = markers,
    anchor = anchor,
    pass1 = pass1,
    pass2 = pass2,
    quantiles = shrunk$quantiles,
    target_quantiles = tabs$target_quantiles,
    target_curve = goal$target_batch_q,
    k_marker = shrunk$k_marker,
    quantile_probs = quantile_probs,
    min_cells = min_cells,
    shrink_k = shrink_k,
    shrink_target = shrink_target,
    interp = interp,
    study_only_batches = study_only
  )
}

# Argument checks of .bn_fit_quantile(), in the order the fit reports them.
.bn_check_quantile_args <- function(
  quantile_probs,
  shrink_k,
  unbridged,
  fallback,
  shrink_target,
  interp = "linear"
) {
  .bn_check_quantile_probs(quantile_probs)
  .bn_check_shrink_k(shrink_k)
  .bn_check_choice(
    unbridged,
    "unbridged",
    c("stop", "abstain"),
    what = "bn_fit"
  )
  .bn_check_choice(
    fallback,
    "fallback",
    c("global", "abstain"),
    what = "bn_fit"
  )
  .bn_check_choice(
    shrink_target,
    "shrink_target",
    c("quantile", "value"),
    what = "bn_fit"
  )
  .bn_check_choice(
    interp,
    "interp",
    c("linear", "spline"),
    what = "bn_fit"
  )
}

# Quantile tables per (batch, pass-2 node) with enough pooled reference cells. Returns the tables, their cell
# counts and row groups, and the batches whose reference donors are the anchor's.
.bn_node_tables <- function(
  cells,
  ref_rows,
  nodes,
  x1m,
  anchor,
  min_cells,
  quantile_probs
) {
  # Build equal-weighted multi-donor quantile maps on each batch's shared donor intersection with the anchor.
  # Only batches sharing zero donors with the anchor (passing min_cells) fall back to pass-2 node shifts.
  ref_cells <- cells[ref_rows, ]
  big <- .bn_big_aliquot(ref_cells, min_cells)
  big_idx <- which(big)
  donors <- .bn_batch_donors(ref_cells, big)
  anchor_donors <- donors[[anchor]]
  shared_by_batch <- lapply(donors, \(d) intersect(d, anchor_donors))
  has_shared <- names(shared_by_batch)[lengths(shared_by_batch) > 0]
  no_tables <- setdiff(unique(cells$batch), c(has_shared, anchor))
  if (length(no_tables) > 0) {
    warning(
      sprintf(
        "No quantile maps for batch(es) %s: they share no reference donor passing min_cells with the anchor (%s). They get node shifts only, or stay raw if unbridged; see the fit's actions.",
        paste(no_tables, collapse = ", "),
        paste(anchor_donors, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  quantiles <- list()
  target_quantiles <- list()
  target_groups <- list()
  groups <- list()
  n_cells <- integer(0)
  batch_q_override <- list()
  anchor_batch_q_override <- list()

  anchor_big <- big_idx[ref_cells$batch[big_idx] == anchor]
  anchor_groups <- split(anchor_big, nodes[anchor_big])
  for (b in has_shared) {
    sh <- shared_by_batch[[b]]
    b_idx <- big_idx[
      ref_cells$batch[big_idx] == b & ref_cells$reference_id[big_idx] %in% sh
    ]
    b_groups <- split(b_idx, nodes[b_idx])
    if (b == anchor) {
      for (nd in names(b_groups)) {
        idx <- b_groups[[nd]]
        g <- paste(b, nd, sep = "\r")
        n_cells[[g]] <- length(idx)
        if (length(idx) < min_cells) {
          next
        }
        groups[[g]] <- idx
        quantiles[[g]] <- .bn_q_table(
          x1m[idx, , drop = FALSE],
          quantile_probs,
          ref_cells$reference_id[idx]
        )
      }
      next
    }
    is_partial <- !setequal(sh, anchor_donors)
    is_superset <- !setequal(sh, donors[[b]])
    a_sh_idx <- if (is_partial) {
      anchor_big[ref_cells$reference_id[anchor_big] %in% sh]
    } else {
      integer(0)
    }
    if ((is_partial || is_superset) && length(b_idx) > 0) {
      batch_q_override[[b]] <- .bn_q_table(
        x1m[b_idx, , drop = FALSE],
        quantile_probs,
        ref_cells$reference_id[b_idx]
      )
    }
    if (is_partial && length(a_sh_idx) > 0) {
      anchor_batch_q_override[[b]] <- .bn_q_table(
        x1m[a_sh_idx, , drop = FALSE],
        quantile_probs,
        ref_cells$reference_id[a_sh_idx]
      )
    }
    for (nd in names(b_groups)) {
      idx <- b_groups[[nd]]
      g <- paste(b, nd, sep = "\r")
      a_nd_idx <- anchor_groups[[nd]]
      if (is.null(a_nd_idx) || length(a_nd_idx) == 0L) {
        n_cells[[g]] <- length(idx)
        next
      }
      b_nd_donors <- unique(ref_cells$reference_id[idx])
      a_nd_donors <- unique(ref_cells$reference_id[a_nd_idx])
      nd_shared <- intersect(b_nd_donors, a_nd_donors)
      if (length(nd_shared) == 0L) {
        n_cells[[g]] <- length(idx)
        next
      }
      idx_use <- idx[ref_cells$reference_id[idx] %in% nd_shared]
      a_idx_use <- a_nd_idx[ref_cells$reference_id[a_nd_idx] %in% nd_shared]
      n_cells[[g]] <- length(idx_use)
      if (length(idx_use) < min_cells || length(a_idx_use) < min_cells) {
        next
      }
      if (!setequal(nd_shared, a_nd_donors)) {
        target_quantiles[[g]] <- .bn_q_table(
          x1m[a_idx_use, , drop = FALSE],
          quantile_probs,
          ref_cells$reference_id[a_idx_use]
        )
        target_groups[[g]] <- a_idx_use
      }
      groups[[g]] <- idx_use
      quantiles[[g]] <- .bn_q_table(
        x1m[idx_use, , drop = FALSE],
        quantile_probs,
        ref_cells$reference_id[idx_use]
      )
    }
  }

  list(
    quantiles = quantiles,
    target_quantiles = target_quantiles,
    target_groups = target_groups,
    batch_q_override = batch_q_override,
    anchor_batch_q_override = anchor_batch_q_override,
    groups = groups,
    n_cells = n_cells,
    same_donors = has_shared,
    big = big
  )
}

# Target curves per node and batch-wide: the anchor's (or shared-donor anchor subset for partial batches).
.bn_quantile_goal <- function(
  quantiles,
  batch_q,
  anchor,
  target_quantiles = list()
) {
  node_of <- \(g) sub(".*\r", "", g)
  has_target <- \(g) {
    !is.null(target_quantiles[[g]]) ||
      !is.null(quantiles[[paste(anchor, node_of(g), sep = "\r")]])
  }
  covered <- Filter(has_target, names(quantiles))
  target_q <- quantiles
  target_batch_q <- batch_q[[anchor]]
  target_key <- \(g) paste(anchor, node_of(g), sep = "\r")
  todo <- covered[sub("\r.*", "", covered) != anchor]
  list(
    target_q = target_q,
    target_quantiles = target_quantiles,
    target_batch_q = target_batch_q,
    target_key = target_key,
    todo = todo
  )
}

# Shrinks each node offset curve toward its batch-wide offset curve; the anchor's own curves stay as fitted when
# it is the target. Returns the tables and the per-marker shrinkage constants.
.bn_shrink_node_tables <- function(
  tabs,
  goal,
  batch_q,
  x1m,
  anchor,
  markers,
  quantile_probs,
  shrink_k,
  shrink_target
) {
  quantiles <- tabs$quantiles
  k_marker <- if (identical(shrink_k, "eb")) {
    .bn_eb_shrink_k(
      quantiles,
      tabs$groups,
      x1m,
      goal$todo,
      anchor,
      batch_q,
      quantile_probs,
      tabs = tabs
    )
  } else {
    stats::setNames(rep(shrink_k, length(markers)), markers)
  }
  if (any(k_marker > 0)) {
    shrunk <- quantiles
    for (g in goal$todo) {
      b <- sub("\r.*", "", g)
      tq <- if (!is.null(goal$target_quantiles[[g]])) {
        goal$target_quantiles[[g]]
      } else {
        goal$target_q[[goal$target_key(g)]]
      }
      tbq <- if (!is.null(tabs$anchor_batch_q_override[[b]])) {
        tabs$anchor_batch_q_override[[b]]
      } else {
        goal$target_batch_q
      }
      bq <- if (!is.null(tabs$batch_q_override[[b]])) {
        tabs$batch_q_override[[b]]
      } else {
        batch_q[[b]]
      }
      shrunk[[g]] <- .bn_shrink_table(
        quantiles[[g]],
        tabs$n_cells[[g]],
        k_marker,
        tq,
        shrink_target,
        tbq,
        bq
      )
    }
    quantiles <- shrunk
  }
  list(quantiles = quantiles, k_marker = k_marker)
}

# Puts the fitted pieces into a bn_node_quantile_model and stamps its digest.
.bn_assemble_quantile_model <- function(
  markers,
  anchor,
  pass1,
  pass2,
  quantiles,
  target_curve,
  k_marker,
  quantile_probs,
  min_cells,
  shrink_k,
  shrink_target,
  interp = "linear",
  study_only_batches = character(0),
  target_quantiles = list()
) {
  model <- structure(
    list(
      schema_version = .bn_node_quantile_schema_version,
      settings = list(
        quantile_probs = quantile_probs,
        tail = "shift",
        min_cells = min_cells,
        quantile_type = 7L,
        shrink_k = shrink_k,
        shrink_k_marker = k_marker,
        shrink_target = shrink_target,
        interp = interp
      ),
      # The anchor's batch-wide reference curve, which every node table is shrunk toward; bn_extend() checks it.
      target_curve = target_curve,
      markers = markers,
      transform = pass1$transform,
      anchor = anchor,
      pass1 = pass1,
      pass2 = pass2,
      quantiles = quantiles,
      software = list(R = R.version.string, bridgenorm = .bn_pkg_version()),
      created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      parent_digest = NA_character_,
      digest = NA_character_
    ),
    class = c("bn_node_quantile_model", "bn_model")
  )
  if (length(target_quantiles) > 0) {
    model$target_quantiles <- target_quantiles
  }
  if (length(study_only_batches) > 0) {
    model$settings$study_only_batches <- study_only_batches
  }
  model$digest <- .bn_digest(model)
  model
}

# Quantile table (probs x markers) of the rows of xm; type 7, equal-weighted across donors when multiple donors exist.
.bn_q_table <- function(xm, probs, donor_ids = NULL) {
  if (!is.null(donor_ids)) {
    u <- unique(donor_ids)
    if (length(u) >= 2L) {
      per_d <- lapply(u, \(d) {
        sub <- xm[donor_ids == d, , drop = FALSE]
        q <- apply(
          sub,
          2,
          stats::quantile,
          probs = probs,
          names = FALSE,
          type = 7
        )
        matrix(q, nrow = length(probs), dimnames = list(NULL, colnames(xm)))
      })
      return(Reduce("+", per_d) / length(per_d))
    }
  }
  q <- apply(xm, 2, stats::quantile, probs = probs, names = FALSE, type = 7)
  matrix(q, nrow = length(probs), dimnames = list(NULL, colnames(xm)))
}


# Warn when bridge cell-state shares across SOM nodes differ from the anchor's by > max_diff.
.bn_warn_node_mix <- function(
  ref_batch,
  nodes,
  big,
  batches,
  anchor,
  max_diff = 0.25
) {
  big_idx <- which(big)
  if (length(batches) == 0 || length(big_idx) == 0) {
    return(invisible(character(0)))
  }
  tab <- table(
    factor(ref_batch[big_idx], levels = c(anchor, batches)),
    factor(nodes[big_idx])
  )
  if (ncol(tab) < 2 || sum(tab[anchor, ]) == 0) {
    return(invisible(character(0)))
  }
  share <- prop.table(tab, 1)
  off <- batches[vapply(
    batches,
    \(b) sum(tab[b, ]) > 0 && max(abs(share[b, ] - share[anchor, ])) > max_diff,
    logical(1)
  )]
  if (length(off) > 0) {
    warning(
      sprintf(
        "Bridge cell-state shares across SOM nodes differ from the anchor's by more than %d percentage points in batch(es) %s. Unequal bridge cell mix can bias the global pre-shift and shrinkage curve.",
        round(100 * max_diff),
        paste(off, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(off)
}

# Reference cells in aliquots with at least min_cells cells: the gate the shift passes use.
# The donor is part of the key, because two donors may use the same aliquot label.
.bn_big_aliquot <- function(ref_cells, min_cells) {
  aliquot_key <- paste(
    ref_cells$batch,
    ref_cells$reference_id,
    ref_cells$aliquot,
    sep = "\r"
  )
  aliquot_key %in% names(which(table(aliquot_key) >= min_cells))
}

# Say when bridge wells are too small for the grid: more than `share` of a batch's bridge cells sit in nodes that
# get no quantile map. A message only; no estimate depends on it.
.bn_warn_unmapped <- function(batch, nodes, mapped, batches, share = 0.1) {
  lost <- vapply(
    batches,
    \(b) mean(!paste(b, nodes[batch == b], sep = "\r") %in% mapped),
    numeric(1)
  )
  lost <- lost[lost > share]
  if (length(lost) > 0) {
    warning(
      sprintf(
        "Many bridge cells are in nodes too small for a quantile map: %s. Cells there get a node or global shift only. Try a coarser grid or more bridge cells.",
        paste0(names(lost), " ", round(100 * lost), "%", collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

# Sorted reference donors per batch, counting only cells flagged in `big`.
.bn_batch_donors <- function(ref_cells, big) {
  lapply(
    split(
      ref_cells$reference_id[big],
      factor(ref_cells$batch[big], levels = unique(ref_cells$batch))
    ),
    \(r) {
      sort(unique(r), method = "radix")
    }
  )
}

# Shrink one (batch, node) table q with n cells toward its target: weight n / (n + k) per marker on the
# node's own table, the rest on the batch-wide curve (value-matched or same-quantile, shrink_target). qa is the
# target's table in that node; curve_target and curve_batch are the batch-wide tables.
.bn_shrink_table <- function(
  q,
  n,
  k_marker,
  qa,
  shrink_target,
  curve_target,
  curve_batch
) {
  # One weight per marker column; with a number shrink_k every column has the same weight.
  w <- matrix(n / (n + k_marker), nrow(qa), ncol(qa), byrow = TRUE)
  out <- if (shrink_target == "value") {
    w * q + (1 - w) * .bn_value_target(qa, curve_target, curve_batch)
  } else {
    qa + w * (q - qa) + (1 - w) * (curve_batch - curve_target)
  }
  # Sort each column (rearrangement): the mix of three monotone curves can cross itself, and a non-monotone
  # table would swap the order of cells.
  apply(out, 2, sort)
}


# Value-matched shrinkage target: the batch-wide map from the target's scale to the batch's scale (knots: the
# target's batch-wide quantiles and the batch's), evaluated at the node's target quantiles qa. Beyond the outer
# knots it moves by the outer difference; a marker with one distinct target knot falls back to the median offset.
.bn_value_target <- function(qa, curve_target, curve_batch) {
  out <- qa
  mid <- ceiling(nrow(qa) / 2)
  for (m in seq_len(ncol(qa))) {
    x <- curve_target[, m]
    y <- curve_batch[, m]
    if (length(unique(x)) < 2) {
      out[, m] <- qa[, m] + y[[mid]] - x[[mid]]
      next
    }
    n <- length(x)
    v <- stats::approx(x, y, xout = qa[, m], ties = mean, rule = 2)$y
    low <- qa[, m] < min(x)
    high <- qa[, m] > max(x)
    v[low] <- qa[low, m] + y[[1]] - x[[1]]
    v[high] <- qa[high, m] + y[[n]] - x[[n]]
    out[, m] <- v
  }
  out
}

# Marker columns of x as a double matrix.
.bn_marker_matrix <- function(x, markers) {
  out <- if (is.matrix(x)) {
    x[, markers, drop = FALSE]
  } else {
    as.matrix(as.data.frame(x)[markers])
  }
  storage.mode(out) <- "double"
  out
}

# Stop unless `model` is an intact bn_node_quantile_model with intact passes.
.bn_validate_node_quantile <- function(model) {
  if (!identical(model$schema_version, .bn_node_quantile_schema_version)) {
    stop(
      sprintf(
        "Unsupported schema_version '%s'; this package reads '%s'.",
        as.character(model$schema_version),
        .bn_node_quantile_schema_version
      ),
      call. = FALSE
    )
  }
  if (!.bn_digest_ok(model)) {
    stop(
      "Digest mismatch: the model changed after it was frozen. Refit, or read the original file.",
      call. = FALSE
    )
  }
  .bn_validate_node(model$pass1)
  .bn_validate_node(model$pass2)
  invisible(model)
}

# bn_apply() for a bn_node_quantile_model: pass 1, then per-node quantile maps or the pass-2 shift.
.bn_apply_node_quantile <- function(
  model,
  x,
  samples,
  population,
  transform,
  unsupported,
  sample_ids
) {
  .bn_validate_node_quantile(model)
  d <- .bn_cells(x, samples, population, model$markers, sample_ids)
  ids <- d$cells$sample_id
  batch_vec <- d$cells$batch
  aliquot_src <- d$aliquot_source
  rm(d)

  # Work on a numeric marker matrix through pass 1 and pass 2 to avoid duplicating
  # non-marker columns and extra matrix copies (keeps peak RAM minimal).
  xm <- .bn_marker_matrix(x, model$markers)
  r1 <- .bn_apply(
    model$pass1,
    xm,
    samples,
    population,
    transform,
    "abstain",
    sample_ids = ids
  )
  rm(xm)
  v <- r1$x
  a1 <- r1$actions
  m1 <- r1$model
  rm(r1)

  r2 <- .bn_apply(
    model$pass2,
    v,
    samples,
    population,
    transform,
    "abstain",
    sample_ids = ids
  )
  out <- r2$x
  a2 <- r2$actions
  m2 <- r2$model
  r2_nodes <- r2$nodes
  r2_exc <- r2$excluded
  rm(r2)

  # Quantile map where the cell's batch and the anchor both have quantiles in its pass-2 node.
  target <- model$anchor
  use_spline <- identical(model$settings$interp, "spline")
  key <- paste(batch_vec, r2_nodes, sep = "\r")
  mapped_keys <- character(0)
  tied <- list()
  tail_rows <- list()
  rows_of <- split(seq_along(key), key)
  rm(key)
  for (g in intersect(names(rows_of), names(model$quantiles))) {
    qa <- if (!is.null(model$target_quantiles[[g]])) {
      model$target_quantiles[[g]]
    } else {
      model$quantiles[[paste(target, sub(".*\r", "", g), sep = "\r")]]
    }
    if (is.null(qa)) {
      next
    }
    qb <- model$quantiles[[g]]
    i <- rows_of[[g]]
    b_g <- sub("\r.*", "", g)
    for (m in model$markers) {
      # A marker with one value in the batch's quantile table has no map; it keeps the pass-2 node shift.
      if (length(unique(qb[, m])) < 2) {
        tied[[g]] <- c(tied[[g]], m)
        next
      }
      interp <- bn_quantile_interp(
        v[i, m],
        qb[, m],
        qa[, m],
        spline = use_spline
      )
      out[i, m] <- interp$y
      tail_rows[[length(tail_rows) + 1L]] <- list(
        batch = b_g,
        marker = m,
        n_tail = interp$n_tail,
        n_valid = interp$n_valid
      )
    }
    mapped_keys <- c(mapped_keys, g)
  }
  rm(v, rows_of)

  # Actions: pass 1 and pass 2 rows; pass-2 rows of quantile-mapped (batch, node) read node_quantile.
  a1$pass <- 1L
  a2$pass <- 2L
  a2_key <- paste(a2$batch, a2$node, sep = "\r")
  # Tied rows (one quantile value) keep the pass-2 node shift and its action.
  t_row <- vapply(
    seq_along(a2_key),
    function(r) a2$marker[[r]] %in% tied[[a2_key[[r]]]],
    logical(1)
  )
  q_row <- a2_key %in% mapped_keys & !t_row
  a2$action[q_row] <- "apply"
  a2$reason_code[q_row] <- "node_quantile"
  a2$reason[
    q_row
  ] <- "Batch and anchor quantiles in this node; the quantile map was applied."
  a2$reason_code[t_row] <- "node_quantile_tied"
  a2$reason[
    t_row
  ] <- "One value in this batch's quantiles for this node and marker; the node shift was kept."
  actions <- rbind(a1, a2)

  # Keep the pass models as bn_apply() returned them: they carry effects of new batches.
  updated <- model
  updated$pass1 <- m1
  updated$pass2 <- m2
  if (!identical(updated, model)) {
    updated$parent_digest <- model$digest
    updated$digest <- .bn_digest(updated)
  }

  if (unsupported == "error" && any(actions$action == "abstain")) {
    ab <- actions[actions$action == "abstain", ]
    stop(
      sprintf(
        "%d (pass, batch, node, marker) row(s) cannot be corrected, e.g. pass %d / %s / %s / %s: %s",
        nrow(ab),
        ab$pass[1],
        ab$batch[1],
        ab$node[1],
        ab$marker[1],
        ab$reason[1]
      ),
      call. = FALSE
    )
  }

  tail_extrapolation <- if (length(tail_rows) > 0L) {
    td <- dplyr::bind_rows(tail_rows)
    dplyr::summarise(
      td,
      n_tail = sum(.data$n_tail),
      n_valid = sum(.data$n_valid),
      share = ifelse(
        sum(.data$n_valid) > 0,
        sum(.data$n_tail) / sum(.data$n_valid),
        NA_real_
      ),
      .by = c("batch", "marker")
    )
  } else {
    tibble::tibble(
      batch = character(),
      marker = character(),
      n_tail = numeric(),
      n_valid = numeric(),
      share = numeric()
    )
  }

  structure(
    list(
      x = .bn_restore(x, out, model$markers),
      actions = actions,
      model = updated,
      nodes = r2_nodes,
      excluded = r2_exc,
      aliquot_source = aliquot_src,
      tail_extrapolation = tail_extrapolation
    ),
    class = "bn_result"
  )
}

#' @export
print.bn_node_quantile_model <- function(x, ...) {
  cat(
    "<bn_node_quantile_model>",
    "| anchor:",
    x$anchor,
    "| nodes per pass:",
    nrow(x$pass1$map$nodes),
    "| quantile tables:",
    length(x$quantiles),
    "| digest:",
    x$digest,
    "\n"
  )
  cat("Transform of the fitted data:", .bn_transform_label(x$transform), "\n")
  invisible(x)
}

# Empirical-Bayes shrink_k per marker (shrink_k = "eb"). The median offset
# of a (batch, node) from its batch-wide target, d, has variance tau^2 (true node deviation) plus sampling noise
# v = (pi/2) (s2_g / n_g + s2_a / n_a). tau^2 = mean(d^2) - mean(v), floored at 1e-6; k = (pi/2) median(s2_g) / tau^2,
# the normal-means shrinkage weight n / (n + k). k never goes below 300, the tested floor.
.bn_eb_shrink_k <- function(
  quantiles,
  groups,
  x1m,
  todo,
  anchor,
  batch_q,
  quantile_probs,
  floor = 300,
  tabs = NULL
) {
  # No (batch, node) table to shrink: nothing to estimate from.
  if (length(todo) == 0) {
    return(stats::setNames(rep(floor, ncol(x1m)), colnames(x1m)))
  }
  mid <- which.min(abs(quantile_probs - 0.5))
  var_of <- function(i) {
    if (length(i) < 2L) {
      rep(0, ncol(x1m))
    } else {
      v <- apply(x1m[i, , drop = FALSE], 2, stats::var, na.rm = TRUE)
      v[!is.finite(v)] <- 0
      v
    }
  }
  s2_vals <- vapply(groups, var_of, numeric(ncol(x1m)))
  s2 <- matrix(
    s2_vals,
    nrow = length(groups),
    ncol = ncol(x1m),
    byrow = TRUE,
    dimnames = list(names(groups), colnames(x1m))
  )
  n <- lengths(groups)
  parts <- lapply(todo, \(g) {
    b <- sub("\r.*", "", g)
    a <- paste(anchor, sub(".*\r", "", g), sep = "\r")
    tq <- if (!is.null(tabs) && !is.null(tabs$target_quantiles[[g]])) {
      tabs$target_quantiles[[g]]
    } else {
      quantiles[[a]]
    }
    bq <- if (!is.null(tabs) && !is.null(tabs$batch_q_override[[b]])) {
      tabs$batch_q_override[[b]]
    } else {
      batch_q[[b]]
    }
    tbq <- if (!is.null(tabs) && !is.null(tabs$anchor_batch_q_override[[b]])) {
      tabs$anchor_batch_q_override[[b]]
    } else {
      batch_q[[anchor]]
    }
    if (!is.null(tabs) && !is.null(tabs$target_groups[[g]])) {
      a_idx <- tabs$target_groups[[g]]
      s2_a <- var_of(a_idx)
      n_a <- length(a_idx)
    } else {
      s2_a <- s2[a, ]
      n_a <- n[[a]]
    }
    target <- bq - tbq
    d <- quantiles[[g]][mid, ] - tq[mid, ] - target[mid, ]
    v <- (pi / 2) * (s2[g, ] / n[[g]] + s2_a / n_a)
    rbind(d2 = d^2, v = v)
  })
  tau2 <- pmax(
    Reduce("+", lapply(parts, \(p) as.numeric(p["d2", ]))) /
      length(todo) -
      Reduce("+", lapply(parts, \(p) as.numeric(p["v", ]))) / length(todo),
    1e-6
  )
  k <- (pi / 2) * apply(s2[todo, , drop = FALSE], 2, stats::median) / tau2
  stats::setNames(pmax(k, floor), colnames(x1m))
}
