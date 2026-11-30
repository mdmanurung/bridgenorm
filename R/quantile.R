# Two-pass node correction with per-node quantile maps: bn_fit() and its apply path.
#

.bn_node_quantile_schema_version <- "bn_node_quantile_model/2"

#' Fit a two-pass node model with per-node quantile maps
#'
#' Batch effects can change the shape of a marker's distribution within a
#' cell state, not only its location. \code{bn_fit()} runs a
#' node shift (\code{.bn_fit_nodes()}), then refits a second map on the
#' shifted cells and, in each second-pass node, maps every batch's marker
#' quantiles onto the anchor's.
#'
#' @details
#' Steps, all on reference cells only:
#' \enumerate{
#'   \item Pass 1: \code{.bn_fit_nodes()} with the given settings; its
#'     correction is applied to the reference cells.
#'   \item Pass 2: \code{.bn_fit_nodes()} again, with the same settings,
#'     on the pass-1 cells. Its node shifts cover the cells pass 2 cannot
#'     map by quantiles.
#'   \item For each (batch, pass-2 node) with at least \code{min_cells}
#'     reference cells pooled over its reference samples, in a batch whose
#'     reference donors (\code{reference_id}) are exactly the anchor's, the
#'     quantiles at
#'     \code{quantile_probs} of every marker (\code{stats::quantile()},
#'     type 7) are stored.
#'   \item Shrinkage: in each such (batch, node) of a non-anchor batch whose
#'     node also has anchor quantiles, the node's batch quantiles are pulled
#'     toward what the batch-wide map (built from all the batch's pass-1
#'     reference cells and the anchor's) predicts for the node, with weight
#'     \eqn{n / (n + shrink_k)} on the node's own quantiles, \eqn{n} being the
#'     batch's reference cells in the node. With \code{shrink_target =
#'     "value"} (default) the batch-wide map is read at the node's anchor
#'     quantiles; with \code{"quantile"} the batch-wide offset at the same
#'     probability is added to them. Each column of a shrunk table is
#'     then sorted (rearrangement; Chernozhukov, Fernandez-Val and Galichon
#'     2010), because the mix can cross itself. \code{shrink_k = 0} keeps the
#'     fitted tables.
#' }
#' At integrate time, pass 1 is applied, then each cell is assigned to its
#' nearest pass-2 node. If its batch and the anchor both have quantiles in
#' that node, each marker value is mapped by linear interpolation from the
#' batch's quantiles to the anchor's; beyond the outer quantiles it moves by
#' the difference of the outer quantiles (\code{tail = "shift"}). Other cells
#' take the pass-2 node shift. Anchor cells are mapped onto their own
#' quantiles, which leaves values between the outer quantiles unchanged.
#'
#' A batch with other reference donors than the anchor has no quantiles:
#' pooled distributions of different donors differ by biology, not only by
#' batch. Such a batch takes the pass-2 node shift if it is bridged, and is
#' left raw if it is not.
#'
#' The quantile rule pools wells, while the node shifts count cells per
#' reference sample; a (batch, node) can therefore have quantiles without a
#' node shift.
#'
#' @param x A numeric matrix (cells by markers) or a data frame with one row
#'   per cell, already transformed. A data frame needs a \code{sample_id}
#'   column unless \code{sample_ids} is given.
#' @param samples Data frame, one row per sample: \code{sample_id},
#'   \code{batch}, \code{reference_id} (the bridge donor; \code{NA} for study
#'   samples) and optionally \code{aliquot}.
#' @param population Per-cell population labels, one per row of \code{x},
#'   frozen before correction.
#' @param markers Marker columns to correct.
#' @param transform \code{list(name = "asinh", cofactor = <number>)}: the
#'   scale \code{x} is on. It is recorded, never applied.
#' @param anchor The batch that defines the target scale.
#' @param grid SOM grid as \code{c(xdim, ydim)}.
#' @param mapping_markers Markers that define cell state for the map; each
#'   must be one of \code{markers}.
#' @param seed Seed for the training-cell draw and the SOM.
#' @param min_cells Minimum cells per reference aliquot summary and per
#'   (batch, node) quantile table.
#' @param unbridged \code{"abstain"} leaves a batch that shares no bridge
#'   donor with the anchor raw and flags it; \code{"stop"} refuses the fit.
#' @param train_cells Maximum training cells per reference sample for the SOM.
#' @param rlen Number of SOM training passes (\code{kohonen::som}).
#' @param fallback For a (batch, node, marker) without a node effect:
#'   \code{"global"} takes the batch's global shift, \code{"abstain"} keeps
#'   the raw value.
#' @param quantile_probs Increasing probabilities in (0, 1), at least two,
#'   at which batch and anchor quantiles are matched.
#' @param shrink_k Non-negative pseudo-count of cells for the shrinkage toward
#'   the batch-wide offset curve. Larger values borrow more; \code{0} turns
#'   shrinkage off. \code{"eb"} estimates one pseudo-count per marker by
#'   empirical Bayes from how much node offsets vary beyond their sampling
#'   noise, never below 300; the values are stored in
#'   \code{settings$shrink_k_marker}. It is kept for study; in benchmarks
#'   it did not beat the scalar default.
#' @param target \code{"anchor"} corrects every batch to the anchor batch.
#'   \code{"virtual"} corrects every batch, the anchor included, to a virtual
#'   reference: per reference summary and per SOM node, the equal-weight mean
#'   over batches (for quantiles, the mean of the batches' quantile curves).
#'   It covers the same summaries and nodes as the anchor, which still sets
#'   the bridges and the map. Not combined with \code{shrink_k = "eb"}.
#' @param goal_batches \code{NULL}, or with \code{target = "virtual"} two
#'   or more batches whose equal-weight mean is the goal (for example the
#'   batches of one study), as CytoNorm's goal distribution. Goal batches that
#'   are unbridged or whose reference donors differ from the anchor's are
#'   dropped. The anchor still sets the bridges and the map and may lie outside
#'   the goal; the fit stops when the goal lacks a reference summary the anchor
#'   has. Nodes without a goal quantile table take the pass-2 node shift.
#' @param shrink_target What each node's offset curve is shrunk toward.
#'   \code{"value"} (default since 1.1.0) evaluates the batch-wide map (the
#'   batch's quantile function composed with the target's distribution
#'   function) at the node's own target quantiles, so an intensity-dependent
#'   effect that is the same in every node is not shrunk toward a wrong curve.
#'   Beyond the outer batch-wide quantiles the map moves by their difference.
#'   \code{"quantile"} (the 1.0.0 behaviour) adds the batch-wide offset at the
#'   same probability, which equals the node's offset only under a pure
#'   location shift. The value is stored in \code{settings$shrink_target}.
#' @param shrink_reweight \code{FALSE} (default), or \code{TRUE} to compute the
#'   batch-wide curve with cell weights that give the batch the target's
#'   share of reference cells in every second-pass node (the anchor's, or with
#'   \code{target = "virtual"} the mean over the goal batches). It matters when
#'   a batch's bridge samples have a different cell-state mix than the target's.
#'   Experimental: in benchmarking it gave a higher held-out batch distance
#'   than the defaults on both real data sets tested, and
#'   \code{\link{bn_extend}} does not support it.
#' @param quantile_maps \code{TRUE} (default), or \code{FALSE} to keep no
#'   quantile tables, so every cell takes the pass-2 node shift. For ablations
#'   only; it is not a recommended setting.
#' @param sample_ids Optional sample id per row; required for a matrix
#'   \code{x}.
#'
#' @section Defaults:
#' The defaults come from benchmarking: \code{min_cells = 50},
#' \code{train_cells = 500}, \code{rlen = 100}, 21 quantiles from 0.025 to
#' 0.975, \code{shrink_k = 1000} with \code{shrink_target = "value"} (since
#' 1.1.0; 1.0.0 used 300 and \code{"quantile"}). Check them on new data. \code{grid},
#' \code{mapping_markers}, \code{anchor} and \code{seed} have no default.
#'
#' @return A \code{bn_node_quantile_model}: a list with
#'   \code{schema_version}, \code{settings}, \code{markers},
#'   \code{transform}, \code{anchor}, \code{pass1} and \code{pass2} (frozen
#'   node models), \code{quantiles} (one probabilities-by-markers matrix per
#'   batch and node; the list names are internal keys), \code{software},
#'   \code{created},
#'   \code{parent_digest} and \code{digest}.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   x, samples, population = rep("T", nrow(x)), markers = c("Lin", "M"),
#'   transform = list(name = "asinh", cofactor = 5), anchor = "b1",
#'   grid = c(2, 1), mapping_markers = "Lin", seed = 1, rlen = 20
#' )
#' model
#' @seealso \code{\link{bn_apply}}, \code{\link{bn_fit_paired}}
#' @export
bn_fit <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  grid,
  mapping_markers,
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
  shrink_reweight = FALSE,
  quantile_maps = TRUE
) {
  .bn_stop_missing(c(
    x = missing(x),
    samples = missing(samples),
    population = missing(population),
    markers = missing(markers),
    transform = missing(transform),
    anchor = missing(anchor),
    grid = missing(grid),
    mapping_markers = missing(mapping_markers),
    seed = missing(seed)
  ))
  if (
    !is.numeric(quantile_probs) ||
      length(quantile_probs) < 2 ||
      any(!is.finite(quantile_probs)) ||
      any(quantile_probs <= 0 | quantile_probs >= 1) ||
      any(diff(quantile_probs) <= 0)
  ) {
    stop(
      "'quantile_probs' must be at least two increasing probabilities in (0, 1).",
      call. = FALSE
    )
  }
  if (
    !identical(shrink_k, "eb") &&
      (!is.numeric(shrink_k) ||
        length(shrink_k) != 1 ||
        !is.finite(shrink_k) ||
        shrink_k < 0)
  ) {
    stop("'shrink_k' must be one finite number >= 0, or \"eb\".", call. = FALSE)
  }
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
  if (!isTRUE(shrink_reweight) && !isFALSE(shrink_reweight)) {
    stop("'shrink_reweight' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!isTRUE(quantile_maps) && !isFALSE(quantile_maps)) {
    stop("'quantile_maps' must be TRUE or FALSE.", call. = FALSE)
  }
  samples <- .bn_check_samples(samples)
  goal_batches <- .bn_check_goal_batches(goal_batches, target, samples)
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

  # Reference rows only, as .bn_fit_nodes() uses.
  d <- .bn_cells(x, samples, population, markers, sample_ids)
  .bn_warn_linear(x, markers)
  ref_rows <- which(d$cells$is_reference)
  x_ref <- x[ref_rows, , drop = FALSE]
  ids_ref <- d$cells$sample_id[ref_rows]
  pop_ref <- population[ref_rows]
  fit_pass <- function(xp) {
    .bn_fit_nodes(
      x = xp,
      samples = samples,
      population = pop_ref,
      markers = markers,
      transform = transform,
      anchor = anchor,
      min_cells = min_cells,
      unbridged = unbridged,
      method = "paired",
      eb_settings = NULL,
      grid = grid,
      mapping_markers = mapping_markers,
      train_cells = train_cells,
      rlen = rlen,
      seed = seed,
      assignment = "nearest",
      fallback = fallback,
      sample_ids = ids_ref,
      target = target,
      goal_batches = goal_batches
    )
  }
  integrate_pass <- function(m, xp) {
    .bn_apply(
      m,
      xp,
      samples,
      pop_ref,
      transform = transform,
      unsupported = "abstain",
      sample_ids = ids_ref
    )
  }

  # Pass 1 node shift, then pass 2 on the shifted reference cells.
  pass1 <- fit_pass(x_ref)
  x1 <- integrate_pass(pass1, x_ref)$x
  pass2 <- fit_pass(x1)
  nodes <- integrate_pass(pass2, x1)$nodes

  # Quantiles per (batch, pass-2 node) with enough pooled reference cells.
  x1m <- .bn_marker_matrix(x1, markers)
  groups <- split(
    seq_along(nodes),
    paste(d$cells$batch[ref_rows], nodes, sep = "\r")
  )
  n_cells <- lengths(groups)
  # A quantile map matches pooled reference distributions, so only batches whose reference donors are exactly
  # the anchor's get tables; an unbridged or partly bridged batch keeps the pass-2 shift (heb 0.7.2).
  # Donors count only through aliquots with at least min_cells cells, the gate the shift passes use.
  ref_cells <- d$cells[ref_rows, ]
  big <- .bn_big_aliquot(ref_cells, min_cells)
  donors <- .bn_batch_donors(ref_cells, big)
  same_donors <- names(donors)[vapply(
    donors,
    identical,
    logical(1),
    donors[[anchor]]
  )]
  groups <- groups[
    n_cells >= min_cells &
      quantile_maps &
      sub("\r.*", "", names(groups)) %in% same_donors
  ]
  no_tables <- setdiff(unique(d$cells$batch), c(same_donors, anchor))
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
  q_table <- \(i) .bn_q_table(x1m[i, , drop = FALSE], quantile_probs)
  quantiles <- lapply(groups, q_table)

  # Target curves per node and batch-wide: the anchor's, or with target = "virtual" the equal-weight mean of the
  # batches' curves (VR3) in each node the anchor has a table for.
  ref_batch <- d$cells$batch[ref_rows]
  batch_q <- lapply(split(seq_along(ref_batch), ref_batch), q_table)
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
    target_share_of <- goal_used
    target_key <- \(g) paste(.bn_virtual, node_of(g), sep = "\r")
    # Nodes without a goal table take the pass-2 node shift.
    todo <- covered[node_of(covered) %in% names(by_node)]
  } else {
    target_q <- quantiles
    target_batch_q <- batch_q[[anchor]]
    target_share_of <- anchor
    target_key <- \(g) paste(anchor, node_of(g), sep = "\r")
    todo <- covered[sub("\r.*", "", covered) != anchor]
  }

  # Shrink each node offset curve toward its batch-wide offset curve (TR3k); the anchor's own curves stay as
  # fitted when it is the target.
  k_marker <- if (identical(shrink_k, "eb")) {
    .bn_eb_shrink_k(
      quantiles,
      groups,
      x1m,
      todo,
      anchor,
      batch_q,
      quantile_probs
    )
  } else {
    stats::setNames(rep(shrink_k, length(markers)), markers)
  }
  if (any(k_marker > 0)) {
    # Batch-wide curve per batch, optionally reweighted to the target's node shares (shrink_reweight).
    batch_curve <- batch_q
    if (shrink_reweight) {
      share <- prop.table(table(ref_batch, nodes), 1)
      share_target <- colMeans(share[target_share_of, , drop = FALSE])
      # Only the batches the shrinkage reads: those with tables to shrink and those that make the target.
      need <- unique(c(sub("\r.*", "", todo), target_share_of))
      batch_curve[need] <- lapply(need, \(b) {
        i <- which(ref_batch == b)
        w <- share_target[as.character(nodes[i])] /
          share[b, as.character(nodes[i])]
        .bn_weighted_table(
          x1m[i, , drop = FALSE],
          w,
          quantile_probs,
          batch_q[[b]]
        )
      })
      # The target's batch-wide curve from the same reweighted curves, so both sides share one cell-state mix.
      target_batch_q <- Reduce(`+`, batch_curve[target_share_of]) /
        length(target_share_of)
    }
    shrunk <- quantiles
    for (g in todo) {
      b <- sub("\r.*", "", g)
      shrunk[[g]] <- .bn_shrink_table(
        quantiles[[g]],
        n_cells[[g]],
        k_marker,
        target_q[[target_key(g)]],
        shrink_target,
        target_batch_q,
        batch_curve[[b]]
      )
    }
    quantiles <- shrunk
  }
  if (target == "virtual") {
    quantiles <- c(quantiles, target_q)
  }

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
        target = target
      ),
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
  # Stored only when given, so fits without a goal keep their 1.0.0 layout and digest.
  model$settings$goal_batches <- goal_batches
  # The shrink target is always recorded since its default changed in 1.1.0; a model without it used "quantile".
  model$settings$shrink_target <- shrink_target
  # The other shrinkage options only when they differ from the 1.0.0 behaviour.
  if (shrink_reweight) {
    model$settings$shrink_reweight <- TRUE
  }
  if (!quantile_maps) {
    model$settings$quantile_maps <- FALSE
  }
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
.bn_big_aliquot <- function(ref_cells, min_cells) {
  aliquot_key <- paste(ref_cells$batch, ref_cells$aliquot, sep = "\r")
  aliquot_key %in% names(which(table(aliquot_key) >= min_cells))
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

# Shrink one (batch, node) table q with n cells toward its target (TR3k): weight n / (n + k) per marker on the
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
  # table would swap the order of cells (heb 0.7.1).
  apply(out, 2, sort)
}

# Quantile table of the rows of xm with cell weights w (weighted empirical quantile function, linear between the
# midpoints of the cumulative weight); same shape as q_table() in bn_fit().
.bn_weighted_table <- function(xm, w, probs, fallback = NULL) {
  w <- as.numeric(w)
  keep <- is.finite(w) & w > 0
  # Fewer than two cells with weight (a batch only in nodes the target lacks): return the fallback table.
  if (sum(keep) < 2) {
    if (is.null(fallback)) {
      stop("Fewer than two cells with positive weight.", call. = FALSE)
    }
    return(fallback)
  }
  xm <- xm[keep, , drop = FALSE]
  w <- w[keep]
  q <- apply(xm, 2, \(v) {
    o <- order(v)
    cw <- cumsum(w[o])
    pos <- (cw - w[o] / 2) / cw[[length(cw)]]
    stats::approx(pos, v[o], xout = probs, ties = mean, rule = 2)$y
  })
  matrix(q, nrow = length(probs), dimnames = list(NULL, colnames(xm)))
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
  if (!identical(model$digest, .bn_digest(model))) {
    stop(
      "Digest mismatch: the model changed after it was frozen. Refit, or load the original file.",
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

  # Quantile map where the cell's batch and the target both have quantiles in its pass-2 node. Models from
  # 0.9.0 have no settings$target and map to the anchor.
  target <- if (identical(model$settings$target, "virtual")) {
    .bn_virtual
  } else {
    model$anchor
  }
  key <- paste(d$cells$batch, r2$nodes, sep = "\r")
  mapped_keys <- character(0)
  tied <- list()
  for (g in intersect(unique(key), names(model$quantiles))) {
    qa <- model$quantiles[[paste(target, sub(".*\r", "", g), sep = "\r")]]
    if (is.null(qa)) {
      next
    }
    qb <- model$quantiles[[g]]
    i <- which(key == g)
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
    "| nodes per pass:",
    nrow(x$pass1$map$nodes),
    "| quantile tables:",
    length(x$quantiles),
    "| digest:",
    x$digest,
    "\n"
  )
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
