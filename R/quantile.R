# Two-pass node correction with per-node quantile maps: bn_fit() and its apply path.
#

.bn_node_quantile_schema_version <- "bn_node_quantile_model/4"
# Models fitted with meta_clusters, shift_shrink_k or table_min_cells take this tag (see .bn_node_schema_version_opt).
.bn_node_quantile_schema_version_opt <- "bn_node_quantile_model/5"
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
  target = "anchor",
  goal_batches = NULL,
  sample_ids = NULL,
  shrink_target = "value",
  meta_clusters = NULL,
  shift_shrink_k = NULL,
  table_min_cells = NULL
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
    samples,
    quantile_probs,
    shrink_k,
    unbridged,
    fallback,
    target,
    shrink_target,
    meta_clusters,
    shift_shrink_k,
    table_min_cells
  )
  samples <- .bn_check_samples(samples)
  goal_batches <- .bn_check_goal_batches(goal_batches, target, samples)
  .bn_check_virtual_target(target, shrink_k, samples)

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
      target = target,
      goal_batches = goal_batches,
      keep = keep,
      meta_clusters = meta_clusters,
      shift_shrink_k = shift_shrink_k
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
    table_min_cells,
    quantile_probs
  )
  ref_batch <- d$cells$batch[ref_rows]
  batch_q <- lapply(
    split(seq_along(ref_batch), ref_batch),
    \(i) .bn_q_table(x1m[i, , drop = FALSE], quantile_probs)
  )
  goal <- .bn_quantile_goal(
    tabs$quantiles,
    batch_q,
    anchor,
    target,
    goal_batches,
    tabs$same_donors
  )
  .bn_warn_unmapped(
    ref_batch,
    nodes,
    goal$todo,
    setdiff(tabs$same_donors, anchor)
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
  quantiles <- shrunk$quantiles
  if (target == "virtual") {
    quantiles <- c(quantiles, goal$target_q)
  }

  .bn_assemble_quantile_model(
    markers = markers,
    anchor = anchor,
    pass1 = pass1,
    pass2 = pass2,
    quantiles = quantiles,
    target_curve = goal$target_batch_q,
    k_marker = shrunk$k_marker,
    quantile_probs = quantile_probs,
    min_cells = min_cells,
    shrink_k = shrink_k,
    shrink_target = shrink_target,
    target = target,
    goal_batches = goal_batches,
    meta_clusters = meta_clusters,
    shift_shrink_k = shift_shrink_k,
    table_min_cells = table_min_cells
  )
}

# Argument checks of .bn_fit_quantile(), in the order the fit reports them.
.bn_check_quantile_args <- function(
  samples,
  quantile_probs,
  shrink_k,
  unbridged,
  fallback,
  target,
  shrink_target,
  meta_clusters,
  shift_shrink_k,
  table_min_cells
) {
  .bn_check_quantile_probs(quantile_probs)
  .bn_check_shrink_k(shrink_k)
  .bn_check_meta_clusters(meta_clusters)
  .bn_check_shift_shrink_k(shift_shrink_k)
  .bn_check_table_min_cells(table_min_cells)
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
  .bn_check_target(target)
  .bn_check_choice(
    shrink_target,
    "shrink_target",
    c("quantile", "value"),
    what = "bn_fit"
  )
}

# The checks that need the checked samples: a virtual target takes no "eb" and no batch with the reserved key.
.bn_check_virtual_target <- function(target, shrink_k, samples) {
  if (target == "virtual" && identical(shrink_k, "eb")) {
    stop("target = \"virtual\" does not take shrink_k = \"eb\".", call. = FALSE)
  }
  if (target == "virtual" && .bn_virtual %in% samples$batch) {
    stop(
      sprintf(
        "A batch is named '%s', the virtual reference's key.",
        .bn_virtual
      ),
      call. = FALSE
    )
  }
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
  table_min_cells,
  quantile_probs
) {
  groups <- split(
    seq_along(nodes),
    paste(cells$batch[ref_rows], nodes, sep = "\r")
  )
  n_cells <- lengths(groups)
  # A quantile map matches pooled reference distributions, so only batches whose reference donors are exactly
  # the anchor's get tables; an unbridged or partly bridged batch keeps the pass-2 shift.
  # Donors count only through aliquots with at least min_cells cells, the gate the shift passes use.
  ref_cells <- cells[ref_rows, ]
  big <- .bn_big_aliquot(ref_cells, min_cells)
  donors <- .bn_batch_donors(ref_cells, big)
  same_donors <- names(donors)[vapply(
    donors,
    identical,
    logical(1),
    donors[[anchor]]
  )]
  # The tables have their own gate when table_min_cells is set; the donors above and the shifts keep min_cells.
  table_gate <- if (is.null(table_min_cells)) min_cells else table_min_cells
  groups <- groups[
    n_cells >= table_gate &
      sub("\r.*", "", names(groups)) %in% same_donors
  ]
  no_tables <- setdiff(unique(cells$batch), c(same_donors, anchor))
  if (length(no_tables) > 0) {
    warning(
      sprintf(
        "No quantile maps for batch(es) %s: their reference donors passing min_cells differ from the anchor's (%s). They get node shifts only, or stay raw if unbridged; see the fit's actions.",
        paste(no_tables, collapse = ", "),
        paste(donors[[anchor]], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  .bn_warn_donor_share(ref_cells, big, donors, same_donors, anchor)
  quantiles <- lapply(
    groups,
    \(i) .bn_q_table(x1m[i, , drop = FALSE], quantile_probs)
  )
  list(
    quantiles = quantiles,
    groups = groups,
    n_cells = n_cells,
    same_donors = same_donors
  )
}

# Target curves per node and batch-wide: the anchor's, or with target = "virtual" the equal-weight mean of the
# batches' curves in each node the anchor has a table for. Returns the curves, the key of a table's target, and
# `todo`, the tables that get mapped.
.bn_quantile_goal <- function(
  quantiles,
  batch_q,
  anchor,
  target,
  goal_batches,
  same_donors
) {
  node_of <- \(g) sub(".*\r", "", g)
  covered <- Filter(
    \(g) !is.null(quantiles[[paste(anchor, node_of(g), sep = "\r")]]),
    names(quantiles)
  )
  if (target == "virtual") {
    # The goal: all batches with the anchor's donors, or the given goal batches among them (others dropped).
    goal_used <- if (is.null(goal_batches)) {
      same_donors
    } else {
      intersect(goal_batches, same_donors)
    }
    if (length(goal_used) == 0) {
      stop(
        "No goal batch has the anchor's reference donors after min_cells, so there is no goal to map to.",
        call. = FALSE
      )
    }
    goal_tables <- covered[sub("\r.*", "", covered) %in% goal_used]
    by_node <- split(goal_tables, node_of(goal_tables))
    target_q <- lapply(by_node, \(gs) Reduce(`+`, quantiles[gs]) / length(gs))
    if (length(by_node) > 0) {
      names(target_q) <- paste(.bn_virtual, names(by_node), sep = "\r")
    }
    target_batch_q <- Reduce(`+`, batch_q[goal_used]) / length(goal_used)
    target_key <- \(g) paste(.bn_virtual, node_of(g), sep = "\r")
    # Nodes without a goal table take the pass-2 node shift.
    todo <- covered[node_of(covered) %in% names(by_node)]
  } else {
    target_q <- quantiles
    target_batch_q <- batch_q[[anchor]]
    target_key <- \(g) paste(anchor, node_of(g), sep = "\r")
    todo <- covered[sub("\r.*", "", covered) != anchor]
  }
  list(
    target_q = target_q,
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
      quantile_probs
    )
  } else {
    stats::setNames(rep(shrink_k, length(markers)), markers)
  }
  if (any(k_marker > 0)) {
    shrunk <- quantiles
    for (g in goal$todo) {
      b <- sub("\r.*", "", g)
      shrunk[[g]] <- .bn_shrink_table(
        quantiles[[g]],
        tabs$n_cells[[g]],
        k_marker,
        goal$target_q[[goal$target_key(g)]],
        shrink_target,
        goal$target_batch_q,
        batch_q[[b]]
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
  target,
  goal_batches,
  meta_clusters,
  shift_shrink_k,
  table_min_cells
) {
  opt <- !is.null(meta_clusters) ||
    !is.null(shift_shrink_k) ||
    !is.null(table_min_cells)
  model <- structure(
    list(
      schema_version = if (opt) {
        .bn_node_quantile_schema_version_opt
      } else {
        .bn_node_quantile_schema_version
      },
      settings = list(
        quantile_probs = quantile_probs,
        tail = "shift",
        min_cells = min_cells,
        quantile_type = 7L,
        shrink_k = shrink_k,
        shrink_k_marker = k_marker,
        shrink_target = shrink_target,
        target = target,
        goal_batches = goal_batches
      ),
      # The target's batch-wide reference curve, which every node table is shrunk toward; bn_extend() checks it.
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
  # Stored only when set, so default fits have no field for them.
  model$settings$meta_clusters <- meta_clusters
  model$settings$shift_shrink_k <- shift_shrink_k
  model$settings$table_min_cells <- table_min_cells
  model$digest <- .bn_digest(model)
  model
}

# Quantile table (probs x markers) of the rows of xm; type 7, as every bridgenorm table.
.bn_q_table <- function(xm, probs) {
  q <- apply(xm, 2, stats::quantile, probs = probs, names = FALSE, type = 7)
  matrix(q, nrow = length(probs), dimnames = list(NULL, colnames(xm)))
}


# Pooled tables weight donors by their cell counts; unequal shares between a batch and the anchor bias the
# map (documented limit). Warn for batches whose donor shares differ from the anchor's by > 10 points.
.bn_warn_donor_share <- function(ref_cells, big, donors, batches, anchor) {
  if (length(donors[[anchor]]) < 2) {
    return(invisible(character(0)))
  }
  share <- prop.table(
    table(ref_cells$batch[big], ref_cells$reference_id[big]),
    1
  )
  off <- batches[vapply(
    batches,
    \(b) max(abs(share[b, ] - share[anchor, ])) > 0.1,
    logical(1)
  )]
  if (length(off) > 0) {
    warning(
      sprintf(
        "Bridge donors' cell shares differ from the anchor's by more than 10 percentage points in batch(es) %s. Quantile maps pool donors, so unequal shares bias the correction.",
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
  if (
    !isTRUE(
      model$schema_version %in%
        c(
          .bn_node_quantile_schema_version,
          .bn_node_quantile_schema_version_opt
        )
    )
  ) {
    stop(
      sprintf(
        "Unsupported schema_version '%s'; this package reads '%s'. It also reads '%s', the tag of models fitted with meta_clusters, shift_shrink_k or table_min_cells.",
        as.character(model$schema_version),
        .bn_node_quantile_schema_version,
        .bn_node_quantile_schema_version_opt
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
  r1 <- .bn_apply(
    model$pass1,
    x,
    samples,
    population,
    transform,
    "abstain",
    sample_ids = ids
  )
  r2 <- .bn_apply(
    model$pass2,
    r1$x,
    samples,
    population,
    transform,
    "abstain",
    sample_ids = ids
  )
  v <- .bn_marker_matrix(r1$x, model$markers)
  out <- .bn_marker_matrix(r2$x, model$markers)

  # Quantile map where the cell's batch and the target both have quantiles in its pass-2 node. A model
  # without settings$target maps to the anchor.
  target <- if (identical(model$settings$target, "virtual")) {
    .bn_virtual
  } else {
    model$anchor
  }
  key <- paste(d$cells$batch, r2$nodes, sep = "\r")
  mapped_keys <- character(0)
  tied <- list()
  rows_of <- split(seq_along(key), key)
  for (g in intersect(unique(key), names(model$quantiles))) {
    qa <- model$quantiles[[paste(target, sub(".*\r", "", g), sep = "\r")]]
    if (is.null(qa)) {
      next
    }
    qb <- model$quantiles[[g]]
    i <- rows_of[[g]]
    for (m in model$markers) {
      # A marker with one value in the batch's quantile table has no map; it keeps the pass-2 node shift.
      if (length(unique(qb[, m])) < 2) {
        tied[[g]] <- c(tied[[g]], m)
        next
      }
      vi <- v[i, m]
      res <- stats::approx(qb[, m], qa[, m], xout = vi, ties = mean, rule = 2)$y
      low <- vi < qb[1, m]
      high <- vi > qb[nrow(qb), m]
      res[low] <- vi[low] + qa[1, m] - qb[1, m]
      res[high] <- vi[high] + qa[nrow(qa), m] - qb[nrow(qb), m]
      out[i, m] <- res
    }
    mapped_keys <- c(mapped_keys, g)
  }

  # Actions: pass 1 and pass 2 rows; pass-2 rows of quantile-mapped (batch, node) read node_quantile.
  a1 <- r1$actions
  a1$pass <- 1L
  a2 <- r2$actions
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
  updated$pass1 <- r1$model
  updated$pass2 <- r2$model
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

  structure(
    list(
      x = .bn_restore(x, out, model$markers),
      actions = actions,
      model = updated,
      nodes = r2$nodes,
      excluded = r2$excluded,
      aliquot_source = d$aliquot_source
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
    if (is.null(x$settings$meta_clusters)) {
      "| nodes per pass:"
    } else {
      "| metaclusters per pass:"
    },
    if (is.null(x$settings$meta_clusters)) {
      nrow(x$pass1$map$nodes)
    } else {
      x$settings$meta_clusters
    },
    "| quantile tables:",
    length(x$quantiles),
    "| digest:",
    x$digest,
    "\n"
  )
  cat("Transform of the fitted data:", .bn_transform_label(x$transform), "\n")
  invisible(x)
}

# Key of the virtual reference's quantile tables in model$quantiles ("(virtual)\rnode"); no batch may take it.
.bn_virtual <- "(virtual)"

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
  floor = 300
) {
  # No (batch, node) table to shrink: nothing to estimate from.
  if (length(todo) == 0) {
    return(stats::setNames(rep(floor, ncol(x1m)), colnames(x1m)))
  }
  mid <- which.min(abs(quantile_probs - 0.5))
  s2 <- t(vapply(
    groups,
    \(i) apply(x1m[i, , drop = FALSE], 2, stats::var),
    numeric(ncol(x1m))
  ))
  n <- lengths(groups)
  parts <- lapply(todo, \(g) {
    a <- paste(anchor, sub(".*\r", "", g), sep = "\r")
    target <- batch_q[[sub("\r.*", "", g)]] - batch_q[[anchor]]
    d <- quantiles[[g]][mid, ] - quantiles[[a]][mid, ] - target[mid, ]
    v <- (pi / 2) * (s2[g, ] / n[[g]] + s2[a, ] / n[[a]])
    rbind(d2 = d^2, v = v)
  })
  tau2 <- pmax(
    Reduce(`+`, lapply(parts, \(p) p["d2", ])) /
      length(todo) -
      Reduce(`+`, lapply(parts, \(p) p["v", ])) / length(todo),
    1e-6
  )
  k <- (pi / 2) * apply(s2[todo, , drop = FALSE], 2, stats::median) / tau2
  stats::setNames(pmax(k, floor), colnames(x1m))
}
