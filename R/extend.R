# Extend a frozen model with quantile maps for batches measured after the fit: bn_extend().
# bn_extend() on the internal input form.
.bn_extend <- function(model, x, samples, population, sample_ids = NULL) {
  .bn_stop_missing(c(
    model = missing(model),
    x = missing(x),
    samples = missing(samples),
    population = missing(population)
  ))
  if (!inherits(model, "bn_node_quantile_model")) {
    stop(
      "bn_extend() takes a node-quantile model from bn_fit().",
      call. = FALSE
    )
  }
  .bn_validate_node_quantile(model)
  st <- model$settings
  samples <- .bn_check_samples(samples)
  markers <- model$markers
  anchor <- model$anchor
  probs <- st$quantile_probs
  min_cells <- st$min_cells
  table_gate <- min_cells
  shrink_target <- st$shrink_target

  # Reference rows only, as in the fit.
  d <- .bn_cells(x, samples, population, markers, sample_ids)
  ref_rows <- which(d$cells$is_reference)
  ref_cells <- d$cells[ref_rows, ]
  # Batches of the original fit (bn_apply() never changes `bridges`), and batches already extended. A batch that
  # bn_apply() has seen since the fit still counts as new: it has node shifts but no tables.
  fitted <- model$pass1$global_paired$bridges$batch
  with_tables <- unique(sub("\r.*", "", names(model$quantiles)))
  new_batches <- setdiff(unique(ref_cells$batch), c(fitted, with_tables))
  if (length(new_batches) == 0) {
    stop(
      "No new batch with reference cells in 'x': every batch was in the fit or already has quantile maps.",
      call. = FALSE
    )
  }
  if (!anchor %in% ref_cells$batch) {
    stop(
      sprintf("'x' has no reference cells of the anchor batch '%s'.", anchor),
      call. = FALSE
    )
  }
  # The anchor and the new batches; other known batches play no part.
  keep <- ref_cells$batch %in% c(anchor, new_batches)
  rows <- ref_rows[keep]
  ref_cells <- ref_cells[keep, ]
  x_ref <- x[rows, , drop = FALSE]
  ids_ref <- ref_cells$sample_id
  pop_ref <- population[rows]

  # Pass 1, then pass 2 on the shifted cells, as in the fit; new batches get node shifts in copies of the passes.
  r1 <- .bn_apply(
    model$pass1,
    x_ref,
    samples,
    pop_ref,
    model$transform,
    "abstain",
    sample_ids = ids_ref
  )
  r2 <- .bn_apply(
    model$pass2,
    r1$x,
    samples,
    pop_ref,
    model$transform,
    "abstain",
    sample_ids = ids_ref
  )
  x1m <- .bn_marker_matrix(r1$x, markers)
  nodes <- r2$nodes
  big <- .bn_big_aliquot(ref_cells, min_cells)
  big_idx <- which(big)
  groups <- split(
    big_idx,
    paste(ref_cells$batch[big_idx], nodes[big_idx], sep = "\r")
  )
  n_cells <- lengths(groups)

  # The anchor's tables from 'x' must equal the frozen ones: same cells, same pass 1, same nodes.
  anchor_frozen <- names(model$quantiles)[startsWith(
    names(model$quantiles),
    paste0(anchor, "\r")
  )]
  anchor_now <- names(groups)[
    startsWith(names(groups), paste0(anchor, "\r")) & n_cells >= table_gate
  ]
  batch_q <- lapply(split(big_idx, ref_cells$batch[big_idx]), \(i) {
    .bn_q_table(x1m[i, , drop = FALSE], probs, ref_cells$reference_id[i])
  })
  same_anchor <- setequal(anchor_frozen, anchor_now) &&
    !is.null(batch_q[[anchor]]) &&
    isTRUE(all.equal(batch_q[[anchor]], model$target_curve)) &&
    all(vapply(
      anchor_frozen,
      \(g) {
        idx <- groups[[g]]
        isTRUE(all.equal(
          .bn_q_table(
            x1m[idx, , drop = FALSE],
            probs,
            ref_cells$reference_id[idx]
          ),
          model$quantiles[[g]]
        ))
      },
      logical(1)
    ))
  if (!same_anchor) {
    stop(
      "The anchor's reference cells in 'x' do not reproduce the frozen anchor tables. Pass the anchor bridge cells used in the fit.",
      call. = FALSE
    )
  }

  # Equal-weighted quantile maps on the shared donor intersection with the anchor.
  donors <- .bn_batch_donors(ref_cells, big)
  anchor_donors <- donors[[anchor]]
  shared_by_batch <- lapply(donors, \(d) intersect(d, anchor_donors))
  has_shared <- names(shared_by_batch)[lengths(shared_by_batch) > 0]
  no_tables <- setdiff(new_batches, has_shared)
  if (length(no_tables) > 0) {
    warning(
      sprintf(
        "No quantile maps for new batch(es) %s: they share no reference donor passing min_cells with the anchor (%s). They keep node shifts from bn_apply().",
        paste(no_tables, collapse = ", "),
        paste(anchor_donors, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  added <- setdiff(new_batches, no_tables)
  if (length(added) == 0) {
    stop(
      "No new batch can get quantile maps: none shares a reference donor with the anchor. They keep node shifts from bn_apply().",
      call. = FALSE
    )
  }
  .bn_warn_node_mix(ref_cells$batch, nodes, big, added, anchor)

  k_marker <- st$shrink_k_marker
  new_tables <- list()
  new_target_quantiles <- list()
  anchor_big <- big_idx[ref_cells$batch[big_idx] == anchor]
  anchor_groups <- split(anchor_big, nodes[anchor_big])
  for (b in added) {
    sh <- shared_by_batch[[b]]
    b_idx <- big_idx[
      ref_cells$batch[big_idx] == b & ref_cells$reference_id[big_idx] %in% sh
    ]
    b_groups <- split(b_idx, nodes[b_idx])
    is_partial <- !setequal(sh, anchor_donors)
    a_sh_idx <- if (is_partial) {
      anchor_big[ref_cells$reference_id[anchor_big] %in% sh]
    } else {
      integer(0)
    }
    bq_b <- .bn_q_table(
      x1m[b_idx, , drop = FALSE],
      probs,
      ref_cells$reference_id[b_idx]
    )
    tbq <- if (is_partial) {
      .bn_q_table(
        x1m[a_sh_idx, , drop = FALSE],
        probs,
        ref_cells$reference_id[a_sh_idx]
      )
    } else {
      batch_q[[anchor]]
    }
    for (nd in names(b_groups)) {
      idx <- b_groups[[nd]]
      a_nd_idx <- anchor_groups[[nd]]
      if (is.null(a_nd_idx) || length(a_nd_idx) == 0L) {
        next
      }
      b_nd_donors <- unique(ref_cells$reference_id[idx])
      a_nd_donors <- unique(ref_cells$reference_id[a_nd_idx])
      nd_shared <- intersect(b_nd_donors, a_nd_donors)
      if (length(nd_shared) == 0L) {
        next
      }
      idx_use <- idx[ref_cells$reference_id[idx] %in% nd_shared]
      a_idx_use <- a_nd_idx[ref_cells$reference_id[a_nd_idx] %in% nd_shared]
      if (length(idx_use) < table_gate || length(a_idx_use) < table_gate) {
        next
      }
      g <- paste(b, nd, sep = "\r")
      a_key <- paste(anchor, nd, sep = "\r")
      use_node_target <- !setequal(nd_shared, a_nd_donors)
      if (!use_node_target && !(a_key %in% anchor_frozen)) {
        next
      }
      if (use_node_target) {
        tq <- .bn_q_table(
          x1m[a_idx_use, , drop = FALSE],
          probs,
          ref_cells$reference_id[a_idx_use]
        )
        new_target_quantiles[[g]] <- tq
      } else {
        tq <- model$quantiles[[a_key]]
      }
      q <- .bn_q_table(
        x1m[idx_use, , drop = FALSE],
        probs,
        ref_cells$reference_id[idx_use]
      )
      if (any(k_marker > 0)) {
        q <- .bn_shrink_table(
          q,
          length(idx_use),
          k_marker,
          tq,
          shrink_target,
          tbq,
          bq_b
        )
      }
      new_tables[[g]] <- q
    }
  }

  updated <- model
  updated$pass1 <- r1$model
  updated$pass2 <- r2$model
  updated$quantiles <- c(model$quantiles, new_tables)
  if (length(new_target_quantiles) > 0) {
    updated$target_quantiles <- c(model$target_quantiles, new_target_quantiles)
  }
  extended_now <- intersect(
    added,
    unique(sub("\r.*", "", names(new_tables)))
  )
  updated$settings$extended_batches <- sort(
    c(st$extended_batches, extended_now),
    method = "radix"
  )
  updated$parent_digest <- model$digest
  updated$digest <- .bn_digest(updated)
  updated
}
