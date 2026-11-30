# Extend a frozen model with quantile maps for batches measured after the fit: bn_extend().

#' Add quantile maps for late batches to a frozen model
#'
#' A batch that arrives after \code{\link{bn_fit}} gets node shifts only from
#' \code{\link{bn_apply}}: its quantile maps need its bridge cells.
#' \code{bn_extend()} builds those maps from the new batch's bridge cells and
#' the anchor's, with the model's own settings, and returns an extended copy
#' of the model. Tables, effects and corrections of the batches in the
#' original fit do not change.
#'
#' The model can come from \code{\link{bn_fit}}, \code{\link{bn_load}} or
#' \code{bn_apply()$model} after new batches were applied.
#'
#' \code{x} must hold the bridge cells of the anchor batch as used in the fit,
#' and of each new batch. Study cells in \code{x} are ignored. The anchor's
#' quantile tables are rebuilt from \code{x} and must equal the frozen ones,
#' so a different anchor file is caught. Only the anchor's node tables are
#' compared: extra or changed anchor cells in nodes below \code{min_cells}
#' are not caught, yet they change the anchor's batch-wide curve that new
#' tables are shrunk toward. A new batch gets tables only if its
#' reference donors (aliquots with at least \code{min_cells} cells) equal the
#' anchor's; otherwise it keeps node shifts and a warning names it. If no
#' new batch qualifies, \code{bn_extend()} stops. As in the fit, a warning
#' names batches whose donor cell shares differ from the anchor's by more
#' than 10 percentage points.
#'
#' Supported models: \code{target = "anchor"}, quantile maps on, and
#' \code{shrink_reweight = FALSE}. Other models stop with an error; refit on
#' all batches instead.
#'
#' @param model A model from \code{\link{bn_fit}}, \code{\link{bn_load}} or
#'   \code{bn_apply()$model}.
#' @param x,samples,population,sample_ids As for \code{\link{bn_fit}}; only
#'   reference rows are used.
#'
#' @return The extended \code{bn_node_quantile_model}, with a new digest,
#'   \code{parent_digest} set to the input's digest, and
#'   \code{settings$extended_batches} listing every batch added by
#'   \code{bn_extend()}. Apply it with \code{\link{bn_apply}}.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   x, samples, population = rep("T", nrow(x)), markers = c("Lin", "M"),
#'   transform = list(name = "asinh", cofactor = 5), anchor = "b1",
#'   grid = c(2, 1), mapping_markers = "Lin", seed = 1, rlen = 20
#' )
#' # Batch b3 arrives later: here a copy of b2 with M shifted by 0.3 more.
#' samples_b3 <- samples[samples$batch == "b2", ]
#' x_b3 <- x[x$sample_id %in% samples_b3$sample_id, ]
#' x_b3$sample_id <- sub("b2", "b3", x_b3$sample_id)
#' x_b3$M <- x_b3$M + 0.3
#' samples_b3$sample_id <- sub("b2", "b3", samples_b3$sample_id)
#' samples_b3$batch <- "b3"
#' x_all <- rbind(x, x_b3)
#' samples_all <- rbind(samples, samples_b3)
#' extended <- bn_extend(model, x_all, samples_all, rep("T", nrow(x_all)))
#' extended$settings$extended_batches
#' res <- bn_apply(extended, x_all, samples_all, rep("T", nrow(x_all)))
#' table(res$actions$batch, res$actions$reason_code)
#' @seealso \code{\link{bn_fit}}, \code{\link{bn_apply}}
#' @export
bn_extend <- function(model, x, samples, population, sample_ids = NULL) {
  .bn_stop_missing(c(
    model = missing(model),
    x = missing(x),
    samples = missing(samples),
    population = missing(population)
  ))
  if (!inherits(model, "bn_node_quantile_model")) {
    stop("bn_extend() takes a model from bn_fit().", call. = FALSE)
  }
  .bn_validate_node_quantile(model)
  st <- model$settings
  if (identical(st$target, "virtual")) {
    stop(
      "bn_extend() supports target = \"anchor\" only; refit on all batches.",
      call. = FALSE
    )
  }
  if (isFALSE(st$quantile_maps) || isTRUE(st$shrink_reweight)) {
    stop(
      "bn_extend() supports models with quantile maps and shrink_reweight = FALSE only; refit on all batches.",
      call. = FALSE
    )
  }
  samples <- .bn_check_samples(samples)
  markers <- model$markers
  anchor <- model$anchor
  probs <- st$quantile_probs
  min_cells <- st$min_cells
  # Models from 1.0.0 have no settings$shrink_target and used "quantile".
  shrink_target <- if (is.null(st$shrink_target)) {
    "quantile"
  } else {
    st$shrink_target
  }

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
  groups <- split(seq_along(nodes), paste(ref_cells$batch, nodes, sep = "\r"))
  n_cells <- lengths(groups)

  # The anchor's tables from 'x' must equal the frozen ones: same cells, same pass 1, same nodes.
  anchor_frozen <- names(model$quantiles)[startsWith(
    names(model$quantiles),
    paste0(anchor, "\r")
  )]
  anchor_now <- names(groups)[
    startsWith(names(groups), paste0(anchor, "\r")) & n_cells >= min_cells
  ]
  same_anchor <- setequal(anchor_frozen, anchor_now) &&
    all(vapply(
      anchor_frozen,
      \(g) {
        isTRUE(all.equal(
          .bn_q_table(x1m[groups[[g]], , drop = FALSE], probs),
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

  # Tables only for new batches whose reference donors after min_cells are the anchor's (as in the fit).
  big <- .bn_big_aliquot(ref_cells, min_cells)
  donors <- .bn_batch_donors(ref_cells, big)
  same_donors <- names(donors)[vapply(
    donors,
    identical,
    logical(1),
    donors[[anchor]]
  )]
  no_tables <- setdiff(new_batches, same_donors)
  if (length(no_tables) > 0) {
    warning(
      sprintf(
        "No quantile maps for new batch(es) %s: their reference donors passing min_cells differ from the anchor's (%s). They keep node shifts from bn_apply().",
        paste(no_tables, collapse = ", "),
        paste(donors[[anchor]], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  added <- setdiff(new_batches, no_tables)
  if (length(added) == 0) {
    stop(
      "No new batch can get quantile maps: none has the anchor's reference donors. They keep node shifts from bn_apply().",
      call. = FALSE
    )
  }
  .bn_warn_donor_share(ref_cells, big, donors, added, anchor)
  todo <- names(groups)[
    n_cells >= min_cells &
      sub("\r.*", "", names(groups)) %in% added &
      paste(anchor, sub(".*\r", "", names(groups)), sep = "\r") %in%
        anchor_frozen
  ]

  # Shrink each new table toward the anchor with the fit's per-marker k and shrink target.
  batch_q <- lapply(split(seq_along(ref_cells$batch), ref_cells$batch), \(i) {
    .bn_q_table(x1m[i, , drop = FALSE], probs)
  })
  k_marker <- st$shrink_k_marker
  new_tables <- lapply(stats::setNames(todo, todo), \(g) {
    q <- .bn_q_table(x1m[groups[[g]], , drop = FALSE], probs)
    if (!any(k_marker > 0)) {
      return(q)
    }
    .bn_shrink_table(
      q,
      n_cells[[g]],
      k_marker,
      model$quantiles[[paste(anchor, sub(".*\r", "", g), sep = "\r")]],
      shrink_target,
      batch_q[[anchor]],
      batch_q[[sub("\r.*", "", g)]]
    )
  })

  updated <- model
  updated$pass1 <- r1$model
  updated$pass2 <- r2$model
  updated$quantiles <- c(model$quantiles, new_tables)
  updated$settings$extended_batches <- sort(
    c(st$extended_batches, added),
    method = "radix"
  )
  updated$parent_digest <- model$digest
  updated$digest <- .bn_digest(updated)
  updated
}
