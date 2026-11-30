# The exported API (2.0.0): one cell table in, column names as arguments.
#
# Internals keep the 1.x form (x, samples, population, sample_ids); .bn_input() builds it from the cell table.

# Column names a model reads, with the 2.0.0 defaults.
.bn_columns <- function(
  sample_col,
  batch_col,
  reference_col,
  aliquot_col,
  population_col
) {
  cols <- list(
    sample = sample_col,
    batch = batch_col,
    reference = reference_col,
    aliquot = aliquot_col,
    population = population_col
  )
  for (nm in names(cols)) {
    v <- cols[[nm]]
    if (is.null(v) && nm %in% c("aliquot", "population")) {
      next
    }
    if (!is.character(v) || length(v) != 1 || is.na(v) || !nzchar(v)) {
      stop(sprintf("'%s_col' must be one column name.", nm), call. = FALSE)
    }
  }
  cols
}

# Split the cell table into the internal form: per-sample table, population labels and sample ids per row.
# fitted = TRUE (bn_apply(), bn_extend()): the columns come from the model, and new data may lack the aliquot
# column (then one summary per reference and batch) or the reference column (then every cell is a study cell).
.bn_input <- function(x, cols, markers = character(0), fitted = FALSE) {
  if (!is.data.frame(x)) {
    stop(
      "'x' must be a data frame with one row per cell.",
      call. = FALSE
    )
  }
  if (fitted) {
    if (!is.null(cols$aliquot) && !cols$aliquot %in% names(x)) {
      cols$aliquot <- NULL
    }
    if (!cols$reference %in% names(x)) {
      x[[cols$reference]] <- NA_character_
    }
  }
  meta <- unlist(cols, use.names = FALSE)
  absent <- setdiff(meta, names(x))
  if (length(absent) > 0) {
    hint <- if (fitted) {
      " The model was fitted with these columns (model$columns)."
    } else {
      " Name the columns with the *_col arguments."
    }
    stop(
      "Column(s) not in 'x': ",
      paste(absent, collapse = ", "),
      ".",
      hint,
      call. = FALSE
    )
  }
  clash <- intersect(markers, meta)
  if (length(clash) > 0) {
    stop(
      "Column(s) used both as marker and as sample information: ",
      paste(clash, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  ids <- as.character(x[[cols$sample]])
  if (anyNA(ids)) {
    stop(
      sprintf("'x$%s' has a missing sample id.", cols$sample),
      call. = FALSE
    )
  }
  per_cell <- tibble::tibble(
    sample_id = ids,
    batch = as.character(x[[cols$batch]]),
    reference_id = as.character(x[[cols$reference]])
  )
  if (!is.null(cols$aliquot)) {
    per_cell$aliquot <- as.character(x[[cols$aliquot]])
  }
  # One row per sample; a sample whose batch, reference or aliquot varies over its cells is an input error.
  samples <- dplyr::distinct(per_cell)
  split_ids <- unique(samples$sample_id[duplicated(samples$sample_id)])
  if (length(split_ids) > 0) {
    stop(
      sprintf(
        "Sample(s) with more than one batch, reference id or aliquot in 'x': %s. These columns must be constant within a sample.",
        paste(utils::head(split_ids, 10), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  population <- if (is.null(cols$population)) {
    rep("all", nrow(x))
  } else {
    x[[cols$population]]
  }
  list(
    samples = as.data.frame(samples),
    population = population,
    sample_ids = ids
  )
}

# Store the column names in a frozen model and refreeze it.
.bn_set_columns <- function(model, cols) {
  model$columns <- cols
  model$digest <- .bn_digest(model)
  model
}

#' Tuning settings for bn_fit()
#'
#' Collects the settings of \code{\link{bn_fit}} that rarely need changing.
#' The defaults come from benchmarking; check them on new data.
#'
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
#'   the batch-wide map. Larger values borrow more; \code{0} turns shrinkage
#'   off. \code{"eb"} estimates one pseudo-count per marker by empirical
#'   Bayes from how much node offsets vary beyond their sampling noise, never
#'   below 300; the values are stored in \code{settings$shrink_k_marker}. In
#'   benchmarks \code{"eb"} did not beat the scalar default.
#' @param shrink_target What each node's offset curve is shrunk toward.
#'   \code{"value"} evaluates the batch-wide map (the batch's quantile
#'   function composed with the target's distribution function) at the node's
#'   own target quantiles, so an intensity-dependent effect that is the same in
#'   every node is not shrunk toward a wrong curve. \code{"quantile"} (the
#'   1.0.0 behaviour) adds the batch-wide offset at the same probability,
#'   which equals the node's offset only under a pure location shift.
#'
#' @return A list of class \code{bn_control}.
#' @examples
#' bn_control(shrink_k = 300)
#' @seealso \code{\link{bn_fit}}
#' @export
bn_control <- function(
  min_cells = 50,
  unbridged = "abstain",
  train_cells = 500,
  rlen = 100,
  fallback = "global",
  quantile_probs = seq(0.025, 0.975, length.out = 21),
  shrink_k = 1000,
  shrink_target = "value"
) {
  structure(
    list(
      min_cells = min_cells,
      unbridged = unbridged,
      train_cells = train_cells,
      rlen = rlen,
      fallback = fallback,
      quantile_probs = quantile_probs,
      shrink_k = shrink_k,
      shrink_target = shrink_target
    ),
    class = "bn_control"
  )
}

#' Fit a frozen batch-correction model from bridge samples
#'
#' Bridge samples are reference material from the same donor measured in
#' every batch. \code{bn_fit()} estimates each batch's technical effect from
#' its bridge cells only and returns a frozen model; \code{\link{bn_apply}}
#' then corrects any cells with it. Study cells in \code{x} never enter the
#' fit.
#'
#' @details
#' \strong{\code{method = "node_quantile"}} (default). Batch effects can change
#' the shape of a marker's distribution within a cell state, not only its
#' location. Steps, all on reference cells only:
#' \enumerate{
#'   \item Pass 1: cells are assigned to the nodes of a self-organising map
#'     (SOM) trained on \code{cluster_markers}, and a paired shift is fitted
#'     per batch and node; it is applied to the reference cells.
#'   \item Pass 2: the same on the pass-1 cells. Its node shifts cover the
#'     cells pass 2 cannot map by quantiles.
#'   \item For each (batch, pass-2 node) with at least \code{min_cells}
#'     reference cells pooled over its reference samples, in a batch whose
#'     reference donors are exactly the anchor's, the quantiles at
#'     \code{quantile_probs} of every marker (\code{stats::quantile()}, type
#'     7) are stored.
#'   \item Shrinkage: each non-anchor node table is pulled toward what the
#'     batch-wide map (built from all the batch's pass-1 reference cells and
#'     the anchor's) predicts for the node, with weight
#'     \eqn{n / (n + shrink_k)} on the node's own quantiles, \eqn{n} being the
#'     batch's reference cells in the node (see \code{\link{bn_control}}).
#'     Each column of a shrunk table is then sorted (rearrangement;
#'     Chernozhukov, Fernandez-Val and Galichon 2010).
#' }
#' At apply time, pass 1 is applied, then each cell is assigned to its
#' nearest pass-2 node. If its batch and the anchor both have quantiles in
#' that node, each marker value is mapped by linear interpolation from the
#' batch's quantiles to the anchor's; beyond the outer quantiles it moves by
#' the difference of the outer quantiles. Other cells take the pass-2 node
#' shift. A batch with other reference donors than the anchor has no
#' quantiles, because pooled distributions of different donors differ by
#' biology; it takes the pass-2 node shift if it is bridged, and stays raw if
#' not.
#'
#' \strong{\code{method = "paired"}}. The baseline every bridgenorm model must
#' beat: for each batch, population and marker, the effect is the mean over
#' the references shared with the anchor of (reference summary in the batch
#' minus the same reference's summary in the anchor). Reference summaries are
#' equal-weight means of aliquot means; nothing is shrunk. \code{se_donor} is
#' the SD of the paired differences over references divided by the square
#' root of their number. It takes no map, so \code{cluster_markers},
#' \code{grid} and \code{seed} must be left out.
#'
#' A batch is bridged when one of its reference samples with at least
#' \code{min_cells} cells has a reference id that is also measured in the
#' anchor batch (see \code{\link{bn_check}}, which does not apply
#' \code{min_cells}).
#'
#' @param x Data frame, one row per cell, marker values already transformed.
#'   Besides the markers it holds, per cell, the sample id, the batch and the
#'   reference id (the bridge donor; \code{NA} for study cells), and
#'   optionally the aliquot and the population. Batch, reference id and
#'   aliquot must be constant within a sample.
#' @param markers Marker columns to correct.
#' @param anchor The batch that defines the target scale.
#' @param transform \code{list(name = "asinh", cofactor = <number>)}: the
#'   scale \code{x} is on. It is recorded, never applied.
#' @param method \code{"node_quantile"} (default) or \code{"paired"}; see
#'   Details.
#' @param cluster_markers Markers that define cell state for the SOM; each
#'   must be one of \code{markers}, so the map sees shifted values. Required
#'   for \code{"node_quantile"}.
#' @param grid SOM grid as \code{c(xdim, ydim)}. Required for
#'   \code{"node_quantile"}.
#' @param seed Seed for the training-cell draw and the SOM. Required for
#'   \code{"node_quantile"}.
#' @param target \code{"anchor"} corrects every batch to the anchor batch.
#'   \code{"virtual"} corrects every batch, the anchor included, to a virtual
#'   reference: per reference summary and per SOM node, the equal-weight mean
#'   over batches. The anchor still sets the bridges and the map. Not
#'   combined with \code{shrink_k = "eb"}.
#' @param goal_batches \code{NULL}, or with \code{target = "virtual"} two
#'   or more batches whose equal-weight mean is the goal, as CytoNorm's goal
#'   distribution. Goal batches that are unbridged or whose reference donors
#'   differ from the anchor's are dropped.
#' @param sample_col,batch_col,reference_col Columns of \code{x} with the
#'   sample id, the batch and the reference id.
#' @param aliquot_col \code{NULL}, or the column with the aliquot (bridge
#'   well) of each reference sample. Without it all cells of one reference in
#'   one batch form one summary.
#' @param population_col \code{NULL} (one population), or the column with
#'   population labels frozen before correction. With \code{"paired"},
#'   effects are fitted per population. With \code{"node_quantile"}, effects
#'   are fitted per SOM node; population labels set the batch-wide shift that
#'   a node without its own effect falls back to.
#' @param control Tuning settings from \code{\link{bn_control}}.
#'
#' @return A frozen model: a \code{bn_node_quantile_model} or, with
#'   \code{method = "paired"}, a \code{bn_paired_model}. Both carry
#'   \code{columns} (the column names, which \code{\link{bn_apply}} reuses),
#'   \code{settings}, \code{markers}, \code{transform}, \code{anchor},
#'   \code{software}, \code{created}, \code{parent_digest} and \code{digest}.
#'   Save it with \code{saveRDS()}; \code{\link{bn_apply}} checks the digest
#'   on use.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   cells,
#'   markers = c("Lin", "M"),
#'   anchor = "b1",
#'   transform = list(name = "asinh", cofactor = 5),
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   seed = 1,
#'   aliquot_col = "aliquot",
#'   control = bn_control(rlen = 20)
#' )
#' model
#' @seealso \code{\link{bn_apply}}, \code{\link{bn_extend}},
#'   \code{\link{bn_check}}, \code{\link{bn_control}}
#' @export
bn_fit <- function(
  x,
  markers,
  anchor,
  transform,
  method = "node_quantile",
  cluster_markers = NULL,
  grid = NULL,
  seed = NULL,
  target = "anchor",
  goal_batches = NULL,
  sample_col = "sample_id",
  batch_col = "batch",
  reference_col = "reference_id",
  aliquot_col = NULL,
  population_col = NULL,
  control = bn_control()
) {
  .bn_stop_missing(c(
    x = missing(x),
    markers = missing(markers),
    anchor = missing(anchor),
    transform = missing(transform)
  ))
  .bn_check_choice(
    method,
    "method",
    c("node_quantile", "paired"),
    what = "bn_fit"
  )
  if (!inherits(control, "bn_control")) {
    stop("'control' must come from bn_control().", call. = FALSE)
  }
  cols <- .bn_columns(
    sample_col,
    batch_col,
    reference_col,
    aliquot_col,
    population_col
  )
  inp <- .bn_input(x, cols, markers)
  if (method == "paired") {
    given <- c(
      cluster_markers = !is.null(cluster_markers),
      grid = !is.null(grid),
      seed = !is.null(seed)
    )
    if (any(given)) {
      stop(
        sprintf(
          "method = \"paired\" fits no map; leave out %s.",
          paste(names(given)[given], collapse = ", ")
        ),
        call. = FALSE
      )
    }
    # Only min_cells and unbridged apply to the paired fit; refuse other settings instead of ignoring them.
    node_only <- c(
      "train_cells",
      "rlen",
      "fallback",
      "quantile_probs",
      "shrink_k",
      "shrink_target"
    )
    changed <- node_only[
      !vapply(
        node_only,
        \(k) identical(control[[k]], bn_control()[[k]]),
        logical(1)
      )
    ]
    if (length(changed) > 0) {
      stop(
        sprintf(
          "method = \"paired\" uses only min_cells and unbridged from control; leave out %s.",
          paste(changed, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    model <- .bn_fit_paired(
      x,
      inp$samples,
      inp$population,
      markers,
      transform,
      anchor,
      min_cells = control$min_cells,
      unbridged = control$unbridged,
      target = target,
      goal_batches = goal_batches,
      sample_ids = inp$sample_ids
    )
    .bn_warn_linear(x, markers)
  } else {
    need <- c(
      cluster_markers = is.null(cluster_markers),
      grid = is.null(grid),
      seed = is.null(seed)
    )
    if (any(need)) {
      stop(
        sprintf(
          "method = \"node_quantile\" needs %s; there is no default.",
          paste(names(need)[need], collapse = ", ")
        ),
        call. = FALSE
      )
    }
    model <- .bn_fit_quantile(
      x,
      inp$samples,
      inp$population,
      markers,
      transform,
      anchor,
      grid,
      cluster_markers,
      seed,
      min_cells = control$min_cells,
      unbridged = control$unbridged,
      train_cells = control$train_cells,
      rlen = control$rlen,
      fallback = control$fallback,
      quantile_probs = control$quantile_probs,
      shrink_k = control$shrink_k,
      target = target,
      goal_batches = goal_batches,
      sample_ids = inp$sample_ids,
      shrink_target = control$shrink_target
    )
  }
  .bn_set_columns(model, cols)
}

#' Correct cells with a frozen bridgenorm model
#'
#' Corrects \code{x} with the frozen effects and reports each action in
#' \code{actions}. Earlier effects never change, so values
#' corrected before stay the same when new batches arrive. \code{x} must be
#' on the model's scale (\code{model$transform}) and have the columns named
#' in \code{model$columns}. New data may lack the aliquot column (then all
#' cells of one reference in one batch form one summary) and the reference
#' column (then every cell is a study cell).
#'
#' Arrival cases:
#' \describe{
#'   \item{Known batch}{Use the frozen effect. Reference cells in \code{x} are
#'     not used again.}
#'   \item{New batch with a bridging reference}{A reference in the new batch
#'     also has a frozen summary in the anchor batch. Its effect is the mean
#'     paired difference of its own reference cells to the frozen anchor
#'     summaries, without shrinkage. With a node-quantile model this gives
#'     node shifts; \code{\link{bn_extend}} adds quantile maps. The effect is
#'     added to a copy of the model (returned as \code{model}); old effects
#'     are untouched.}
#'   \item{New batch without a bridging reference}{Abstain.}
#'   \item{Known batch or population without an effect}{Abstain.}
#' }
#' Abstain keeps the original value exactly.
#'
#' @param model A model from \code{\link{bn_fit}}, \code{\link{bn_extend}} or
#'   an earlier \code{bn_apply()}.
#' @param x Data frame of cells with the model's columns.
#' @param unsupported \code{"abstain"} keeps uncorrectable values and
#'   reports them; \code{"error"} stops when any action is an abstention.
#'
#' @return A \code{bn_result}: a list with \code{x} (\code{x} with corrected
#'   marker columns; same rows, order and columns), \code{actions} (for a
#'   paired model one row per batch, population and marker; for a
#'   node-quantile model one row per pass, batch, node and marker; each with
#'   \code{action}, \code{reason_code}, \code{reason} and \code{n_cells}),
#'   \code{nodes} (node-quantile models: each cell's pass-2 node),
#'   \code{model} (the input model, or a copy extended with new-batch
#'   effects, with a new digest and \code{parent_digest}), \code{excluded}
#'   and \code{aliquot_source}.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   cells,
#'   markers = c("Lin", "M"),
#'   anchor = "b1",
#'   transform = list(name = "asinh", cofactor = 5),
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   seed = 1,
#'   aliquot_col = "aliquot",
#'   control = bn_control(rlen = 20)
#' )
#' res <- bn_apply(model, cells)
#' res
#' # Mean of M in the study samples per batch, before and after.
#' study <- is.na(cells$reference_id)
#' tapply(cells$M[study], cells$batch[study], mean)
#' tapply(res$x$M[study], cells$batch[study], mean)
#' @seealso \code{\link{bn_fit}}, \code{\link{bn_extend}}
#' @export
bn_apply <- function(model, x, unsupported = "abstain") {
  .bn_stop_missing(c(model = missing(model), x = missing(x)))
  .bn_check_model(model)
  inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
  res <- .bn_apply(
    model,
    x,
    inp$samples,
    inp$population,
    model$transform,
    unsupported,
    inp$sample_ids
  )
  # Say once which batches were left entirely raw: actions and print() alone are easy to miss.
  raw <- tapply(res$actions$action == "abstain", res$actions$batch, all)
  raw <- names(raw)[raw]
  if (length(raw) > 0) {
    message(
      "bn_apply(): no correction applied to batch(es) ",
      paste(raw, collapse = ", "),
      "; their values are unchanged. See result$actions$reason."
    )
  }
  res
}

#' Add quantile maps for late batches to a frozen model
#'
#' A batch that arrives after \code{\link{bn_fit}} gets node shifts only from
#' \code{\link{bn_apply}}: its quantile maps need its bridge cells.
#' \code{bn_extend()} builds those maps from the new batch's bridge cells and
#' the anchor's, with the model's own settings, and returns an extended copy
#' of the model. Tables, effects and corrections of the batches in the
#' original fit do not change.
#'
#' \code{x} must hold the bridge cells of the anchor batch as used in the fit,
#' and of each new batch. Study cells in \code{x} are ignored. The anchor's
#' node tables and its batch-wide curve are rebuilt from \code{x} and must
#' equal the frozen ones, so a different anchor file is caught. A new batch
#' gets tables only if its reference donors (aliquots with at least
#' \code{min_cells} cells) equal the anchor's; otherwise it keeps node shifts
#' and a warning names it. If no new batch qualifies, \code{bn_extend()}
#' stops. As in the fit, a warning names batches whose donor cell shares
#' differ from the anchor's by more than 10 percentage points.
#'
#' Supported models: \code{method = "node_quantile"} with
#' \code{target = "anchor"}. Other models stop with an error; refit on all
#' batches instead.
#'
#' @param model A node-quantile model from \code{\link{bn_fit}}, or the
#'   \code{model} returned by \code{\link{bn_apply}}.
#' @param x Data frame of cells with the model's columns; only reference
#'   cells are used.
#'
#' @return The extended model, with a new digest, \code{parent_digest} set to
#'   the input's digest, and \code{settings$extended_batches} listing every
#'   batch that got tables from \code{bn_extend()}. Apply it with
#'   \code{\link{bn_apply}}.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   cells,
#'   markers = c("Lin", "M"),
#'   anchor = "b1",
#'   transform = list(name = "asinh", cofactor = 5),
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   seed = 1,
#'   aliquot_col = "aliquot",
#'   control = bn_control(rlen = 20)
#' )
#' # Batch b3 arrives later: here a copy of b2 with M shifted by 0.3 more.
#' cells_b3 <- cells[cells$batch == "b2", ]
#' cells_b3$sample_id <- sub("b2", "b3", cells_b3$sample_id)
#' cells_b3$batch <- "b3"
#' cells_b3$M <- cells_b3$M + 0.3
#' cells_all <- rbind(cells, cells_b3)
#' extended <- bn_extend(model, cells_all)
#' extended$settings$extended_batches
#' res <- bn_apply(extended, cells_all)
#' table(res$actions$batch, res$actions$reason_code)
#' @seealso \code{\link{bn_fit}}, \code{\link{bn_apply}}
#' @export
bn_extend <- function(model, x) {
  .bn_stop_missing(c(model = missing(model), x = missing(x)))
  .bn_check_model(model)
  inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
  .bn_extend(model, x, inp$samples, inp$population, sample_ids = inp$sample_ids)
}

#' Check bridges and reference noise before a fit
#'
#' Two reports to choose the anchor batch and spot bad bridge samples. It
#' never chooses the anchor itself.
#'
#' \code{bridges}: one row per non-anchor batch with
#' \code{n_shared_with_anchor}, \code{shared_ids} (comma-separated) and
#' \code{bridged}. A batch is bridged when one of its reference samples has a
#' reference id that is also measured in the anchor batch; connection through
#' other batches does not count. \code{\link{bn_fit}} uses the same rule but
#' counts only reference samples with at least \code{min_cells} cells, so a
#' batch bridged here can still be unbridged in the fit.
#'
#' \code{noise}: one row per batch, population and marker:
#' \describe{
#'   \item{\code{n_references}, \code{n_aliquots}}{Reference donors and
#'     aliquots with at least \code{min_cells} cells.}
#'   \item{\code{replicate_sd}}{Pooled within-donor SD of aliquot means:
#'     \eqn{\sqrt{\sum (m_a - \bar m_r)^2 / (n_{aliquots} - n_{references})}}.
#'     \code{NA} when no donor has two aliquots in the batch.}
#'   \item{\code{cell_sd}}{Mean over aliquots of the SD of their cells.}
#'   \item{\code{loo_z}}{Leave-one-batch-out z of the batch's donor mean,
#'     averaged over donors: (donor mean in the batch - its mean over the other
#'     batches) / its SD over the other batches. A donor needs two other
#'     batches; \code{NA} when none has.}
#' }
#' A donor mean is the equal-weight mean of its aliquot means.
#'
#' @inheritParams bn_fit
#' @param anchor The anchor batch to check bridges against.
#' @param markers \code{NULL} (bridges only), or marker columns for the noise
#'   report.
#' @param min_cells Minimum cells per aliquot in the noise report.
#'
#' @return A list of class \code{bn_check} with \code{bridges} and
#'   \code{noise} (\code{NULL} without \code{markers}), both tibbles.
#' @example inst/examples/bn-toy.R
#' @examples
#' bn_check(cells, anchor = "b1", markers = "M", aliquot_col = "aliquot")
#' @seealso \code{\link{bn_fit}}
#' @export
bn_check <- function(
  x,
  anchor,
  markers = NULL,
  sample_col = "sample_id",
  batch_col = "batch",
  reference_col = "reference_id",
  aliquot_col = NULL,
  population_col = NULL,
  min_cells = 50
) {
  .bn_stop_missing(c(x = missing(x), anchor = missing(anchor)))
  cols <- .bn_columns(
    sample_col,
    batch_col,
    reference_col,
    aliquot_col,
    population_col
  )
  inp <- .bn_input(x, cols, markers)
  noise <- if (is.null(markers)) {
    NULL
  } else {
    .bn_reference_noise(
      x,
      inp$samples,
      inp$population,
      markers,
      min_cells = min_cells,
      sample_ids = inp$sample_ids
    )
  }
  structure(
    list(bridges = .bn_bridges(inp$samples, anchor), noise = noise),
    class = "bn_check"
  )
}

#' @export
print.bn_check <- function(x, ...) {
  n_raw <- sum(!x$bridges$bridged)
  cat(
    "<bn_check>",
    nrow(x$bridges),
    "non-anchor batch(es),",
    n_raw,
    "unbridged\n"
  )
  print(x$bridges, ...)
  if (!is.null(x$noise)) {
    cat("\n$noise:\n")
    print(x$noise, ...)
  }
  invisible(x)
}

# Every exported entry point takes only 2.0.0 models: intact, with stored column names.
.bn_check_model <- function(model) {
  if (!inherits(model, "bn_model")) {
    stop("'model' must come from bn_fit().", call. = FALSE)
  }
  .bn_validate_any(model)
  if (is.null(model$columns)) {
    stop("'model' has no column names; refit with bn_fit().", call. = FALSE)
  }
  invisible(model)
}
