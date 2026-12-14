# The exported API: one cell table in, column names as arguments.
#
# Internals take the form (x, samples, population, sample_ids); .bn_input() builds it from the cell table.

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
      " Name the columns with bn_columns()."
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
  # x[[name]] reads only the first column of a repeated name, so the second would pass through uncorrected.
  repeated <- intersect(names(x)[duplicated(names(x))], c(markers, meta))
  if (length(repeated) > 0) {
    stop(
      "Column name(s) used more than once in 'x': ",
      paste(repeated, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  # "NA" written as text would turn study cells into one shared bridge donor.
  if (!fitted) {
    ref <- as.character(x[[cols$reference]])
    placeholder <- unique(ref[toupper(trimws(ref)) %in% c("NA", "N/A", "NONE")])
    if (length(placeholder) > 0) {
      stop(
        sprintf(
          "The reference id column holds the text %s. Use a real missing value (NA) for cells that are not references.",
          paste0('"', placeholder, '"', collapse = ", ")
        ),
        call. = FALSE
      )
    }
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

# Store the column names (and the refit arguments set before) in a frozen model and refreeze it.
.bn_set_columns <- function(model, cols) {
  model$columns <- cols
  model$digest <- .bn_digest(model)
  model
}

#' Tuning settings for bn_fit()
#'
#' Holds the settings of \code{\link{bn_fit}} that rarely change. The defaults
#' come from benchmarks on real data; check them on yours.
#' \code{\link{bn_check}} reads \code{min_cells} from it, and
#' \code{\link{bn_explore}} starts its sidebar from it.
#'
#' @param min_cells Smallest number of cells for a reference aliquot summary and
#'   for a (batch, node) quantile table. Default 50.
#' @param unbridged What to do with a batch that shares no bridge donor with the
#'   anchor. \code{"abstain"} (default) leaves it raw and flags it. \code{"stop"}
#'   refuses the fit.
#' @param train_cells Most training cells per reference sample for the SOM.
#'   Default 500.
#' @param rlen Number of SOM training passes (\code{kohonen::som}). Default 100.
#' @param fallback What a (batch, node, marker) without a node effect gets.
#'   \code{"global"} (default) takes the batch's global shift. \code{"abstain"}
#'   keeps the raw value.
#' @param quantile_probs Increasing probabilities in (0, 1), at least two, at
#'   which batch and anchor quantiles are matched. Default 21 evenly spaced values
#'   from 0.025 to 0.975. Beyond the outer ones every cell moves by one constant
#'   shift.
#' @param shrink_k Pseudo-count of cells for shrinkage toward the batch-wide map,
#'   at least 0. Default 1000. Larger values borrow more strength, and 0 turns
#'   shrinkage off. The batch-wide map depends on the cell mix of the bridge
#'   wells, so keep that mix alike across batches. \code{"eb"} estimates one pseudo-count per marker by empirical
#'   Bayes from the spread of node offsets beyond their sampling noise, never below
#'   300, and stores them in \code{settings$shrink_k_marker}. In benchmarks
#'   \code{"eb"} did not beat the scalar default.
#' @param shrink_target What each node's offset curve is shrunk toward.
#'   \code{"value"} (default) evaluates the batch-wide map at the node's own target
#'   quantiles, so an intensity-dependent effect shared by all nodes is not shrunk
#'   toward a wrong curve. \code{"quantile"} adds the batch-wide offset at the same
#'   probability, which matches the node's offset only under a pure location shift.
#' @param meta_clusters Experimental. \code{NULL} (default) fits per SOM node. A
#'   whole number from 2 up to the number of nodes groups the nodes into that many
#'   metaclusters and fits the node shifts and quantile tables per metacluster.
#'   See the section Experimental options.
#' @param shift_shrink_k Experimental. \code{NULL} (default) leaves the node shifts
#'   as fitted. A number above 0 pulls each (batch, node, marker) shift toward the
#'   batch's global shift for that marker. See the section Experimental options.
#' @param table_min_cells Experimental. \code{NULL} (default) uses \code{min_cells}
#'   for the quantile tables. A whole number of at least 1 sets a separate gate for
#'   the tables only. See the section Experimental options.
#'
#' @section Experimental options:
#' \code{meta_clusters}, \code{shift_shrink_k} and \code{table_min_cells} are
#' experimental until they are validated on public data. They are off by default,
#' and a fit without them gives the same result as before they existed. A model
#' fitted with any of them has a newer schema tag, so an older bridgenorm refuses
#' to read it.
#'
#' \strong{\code{meta_clusters}.} After the SOM is trained, average-linkage
#' hierarchical clustering of the node codebook vectors (Euclidean distance, on the
#' standardised cluster markers) cuts the nodes into \code{meta_clusters} groups,
#' labelled \code{MC1}, \code{MC2} and so on. Cells are still assigned to their
#' nearest node, and a cell then takes its node's metacluster. Both passes fit the
#' node shifts and the quantile tables per metacluster, with the same
#' \code{min_cells}, \code{shrink_k} and \code{fallback} rules as for nodes. The
#' \code{node} column of \code{actions} and the names of the quantile tables hold
#' metacluster labels. \code{\link{bn_apply}} and \code{\link{bn_extend}} use the
#' stored labels. FlowSOM groups SOM nodes into metaclusters
#' (Van Gassen et al. 2015, \doi{10.1002/cyto.a.22625}), and CytoNorm fits one
#' correction per metacluster (Van Gassen et al. 2020,
#' \doi{10.1002/cyto.a.23904}). FlowSOM uses consensus clustering on resampled
#' data; this option runs one plain hierarchical clustering, so it is not the same
#' grouping.
#'
#' \strong{\code{shift_shrink_k}.} A node shift rests on the reference cells in
#' that node and can be noisy for small nodes. With \code{shift_shrink_k = k}, the
#' shift becomes \eqn{g + w (s - g)}, where \eqn{s} is the node shift, \eqn{g} is
#' the batch's global shift for the marker and \eqn{w = n / (n + k)}, with
#' \eqn{n} the batch's reference cells in the node. This is the partial pooling
#' weight of a normal-means model (Efron and Morris 1973,
#' \doi{10.1080/01621459.1973.10481350}) with \code{k} fixed, not estimated. It
#' acts in both passes. A shift that has no global shift to pull toward stays as
#' fitted, and \code{se_donor} stays the unshrunk standard error. The option
#' needs one population, so it refuses a fit with a population column that has
#' more than one label. It acts at fit time: node shifts that \code{\link{bn_apply}}
#' estimates later for a batch the model has not seen are not shrunk, while
#' \code{\link{bn_extend}} still shrinks the new quantile tables with
#' \code{shrink_k}.
#'
#' \strong{\code{min_cells} and \code{table_min_cells}.} \code{min_cells} gates
#' the reference aliquot summaries behind every shift, the bridged-batch rule and
#' the donor rule that decides which batches get quantile tables. By default it
#' also gates the (batch, node) quantile tables. \code{table_min_cells} replaces
#' the table gate only: a table needs at least that many pooled reference cells in
#' the (batch, node), and \code{min_cells} keeps its other jobs. A lower
#' \code{min_cells} lets small aliquots and small nodes contribute shifts, and
#' \code{table_min_cells} keeps the tables, which need more cells, to a stricter
#' gate. \code{bn_control(min_cells = 15, table_min_cells = 50, shift_shrink_k = 100)}
#' combines the three as one setting; the values come from one tuning round on
#' simulated data, not from public data.
#'
#' @return A list of class \code{bn_control} with one element per argument.
#' @references
#' Van Gassen S et al. 2015. FlowSOM: using self-organizing maps for visualization
#' and interpretation of cytometry data. Cytometry A 87:636-645.
#' \doi{10.1002/cyto.a.22625}
#'
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A 97:268-278. \doi{10.1002/cyto.a.23904}
#'
#' Efron B, Morris C. 1973. Stein's estimation rule and its competitors: an
#' empirical Bayes approach. J Am Stat Assoc 68:117-130.
#' @examples
#' bn_control(shrink_k = 300)
#' # Experimental options, off by default.
#' bn_control(meta_clusters = 10)
#' bn_control(min_cells = 15, table_min_cells = 50, shift_shrink_k = 100)
#' @seealso \code{\link{bn_columns}} for the other setup step,
#'   \code{\link{bn_check}}, \code{\link{bn_fit}}, \code{\link{bn_explore}}.
#' @export
bn_control <- function(
  min_cells = 50,
  unbridged = "abstain",
  train_cells = 500,
  rlen = 100,
  fallback = "global",
  quantile_probs = seq(0.025, 0.975, length.out = 21),
  shrink_k = 1000,
  shrink_target = "value",
  meta_clusters = NULL,
  shift_shrink_k = NULL,
  table_min_cells = NULL
) {
  .bn_check_control(
    min_cells,
    unbridged,
    train_cells,
    rlen,
    fallback,
    quantile_probs,
    shrink_k,
    shrink_target
  )
  .bn_check_meta_clusters(meta_clusters)
  .bn_check_shift_shrink_k(shift_shrink_k)
  .bn_check_table_min_cells(table_min_cells)
  ctl <- list(
    min_cells = min_cells,
    unbridged = unbridged,
    train_cells = train_cells,
    rlen = rlen,
    fallback = fallback,
    quantile_probs = quantile_probs,
    shrink_k = shrink_k,
    shrink_target = shrink_target
  )
  # Opt-in settings are present only when set, so a default control (and the model that stores it) is unchanged.
  opt <- list(
    meta_clusters = meta_clusters,
    shift_shrink_k = shift_shrink_k,
    table_min_cells = table_min_cells
  )
  structure(c(ctl, opt[lengths(opt) > 0]), class = "bn_control")
}

#' Fit a frozen correction model from bridge cells
#'
#' \code{bn_fit()} estimates each batch's technical effect from its bridge cells
#' and maps every batch onto an anchor batch. A bridge sample is reference
#' material from one donor, measured in every batch. Study cells in \code{x}
#' never enter the fit. The returned model is frozen: \code{\link{bn_apply}}
#' corrects cells with it and checks its digest.
#'
#' @details
#' \strong{\code{method = "node_quantile"}} (default). A batch effect can change
#' the shape of a marker's distribution within a cell state, not only its
#' location. The fit uses reference cells only and works in four steps.
#' \enumerate{
#'   \item Pass 1 assigns cells to the nodes of a self-organising map (SOM)
#'     trained on \code{cluster_markers}. It fits a paired shift per batch and
#'     node and applies it to the reference cells.
#'   \item Pass 2 repeats this on the pass-1 cells. Its node shifts cover cells
#'     that cannot be mapped by quantiles.
#'   \item For each (batch, pass-2 node) with at least \code{min_cells} reference
#'     cells pooled over its reference samples, in a batch whose reference donors
#'     are exactly the anchor's, the fit stores the quantiles of every marker at
#'     \code{quantile_probs} (\code{stats::quantile()}, type 7).
#'   \item Each non-anchor node table is pulled toward what the batch-wide map
#'     predicts for the node. The map comes from all the batch's pass-1 reference
#'     cells and the anchor's. The weight on the node's own quantiles is
#'     \eqn{n / (n + shrink_k)}, with \eqn{n} the batch's reference cells in the
#'     node (see \code{\link{bn_control}}). Each column of a shrunk table is then
#'     sorted, which is the rearrangement of Chernozhukov, Fernandez-Val and
#'     Galichon (2010).
#' }
#' At apply time, pass 1 is applied and each cell goes to its nearest pass-2 node.
#' If the cell's batch and the anchor both have quantiles there, each marker value
#' is mapped by linear interpolation from the batch's quantiles to the anchor's.
#' Beyond the outer quantiles it moves by the difference of the outer quantiles.
#' Other cells take the pass-2 node shift. A batch whose reference donors differ
#' from the anchor's has no quantiles, because pooled distributions of different
#' donors differ by biology. It takes the node shift if it is bridged and stays
#' raw if not.
#'
#' \strong{\code{method = "paired"}} is the baseline every bridgenorm model should
#' beat. For each batch, population and marker, the effect is the mean over the
#' references shared with the anchor of the reference's summary in the batch minus
#' its summary in the anchor. A reference summary is the equal-weight mean of its
#' aliquot means, and nothing is shrunk. \code{se_donor} is the SD of the paired
#' differences over references divided by the square root of their number. This
#' method fits no map, so leave out \code{cluster_markers}, \code{grid} and
#' \code{seed}, and leave the node-only settings of \code{\link{bn_control}} at
#' their defaults.
#'
#' \strong{Bridged batch.} A batch is bridged when one of its reference samples
#' with at least \code{min_cells} cells has a reference id that the anchor batch
#' also measures. \code{\link{bn_check}} applies the same rule without
#' \code{min_cells}. A bridged batch whose donors are not exactly the anchor's
#' gets node shifts only, and \code{bn_fit()} warns which batch.
#'
#' \strong{Targets.} \code{target = "anchor"} maps every batch onto the anchor.
#' \code{target = "virtual"} maps every batch, the anchor included, onto a virtual
#' reference: per reference summary and per SOM node, the equal-weight mean over
#' batches. \code{goal_batches} restricts that mean to chosen batches, as the goal
#' distribution of CytoNorm does.
#'
#' Run \code{\link{bn_check}} before the fit. After it, \code{\link{bn_evaluate}}
#' scores the correction and \code{\link{bn_explore}} lets you try settings on a
#' subsample.
#'
#' @param x Data frame with one row per cell. It holds the transformed marker
#'   values, the sample id, the batch, the reference id (the bridge donor;
#'   \code{NA} for study cells) and optionally the aliquot and the population.
#'   Batch, reference id and aliquot must be constant within a sample.
#' @param markers Marker columns to correct.
#' @param anchor The batch that sets the target scale and the bridges. Its own
#'   batch effect stays in the corrected data, so choose a batch from a typical
#'   run.
#' @param transform \code{list(name = "asinh", cofactor = <number>)}: the scale
#'   that \code{x} is on. It is recorded and never applied.
#' @param method \code{"node_quantile"} (default) or \code{"paired"}; see Details.
#' @param cluster_markers Markers that define cell states on the SOM. Each must be
#'   one of \code{markers}, so the map sees shifted values. Required for
#'   \code{"node_quantile"}, with no default.
#' @param grid SOM size as \code{c(xdim, ydim)}. Required for
#'   \code{"node_quantile"}, with no default.
#' @param seed Whole number that seeds the training-cell draw and the SOM.
#'   Required for \code{"node_quantile"}, with no default.
#' @param target \code{"anchor"} (default) or \code{"virtual"}; see Details. The
#'   anchor still sets the bridges and the map. \code{"virtual"} does not combine
#'   with \code{shrink_k = "eb"}.
#' @param goal_batches \code{NULL} (default), or with \code{target = "virtual"} two
#'   or more batches whose equal-weight mean is the goal. A goal batch that is
#'   unbridged or whose reference donors differ from the anchor's is dropped.
#' @param columns Names of the columns of \code{x}, from \code{\link{bn_columns}}.
#' @param control Tuning settings from \code{\link{bn_control}}.
#' @param ... Not used. It catches the old \code{*_col} arguments and stops with a
#'   hint.
#'
#' @return A frozen model of class \code{bn_node_quantile_model}, or with
#'   \code{method = "paired"} of class \code{bn_paired_model}. Both also have class
#'   \code{bn_model}. Parts both share:
#'   \describe{
#'     \item{\code{columns}}{The column names. \code{\link{bn_apply}} reuses them.}
#'     \item{\code{refit}}{The arguments of the fit. \code{\link{bn_evaluate}}
#'       reuses them for a holdout refit.}
#'     \item{\code{settings}, \code{markers}, \code{transform}, \code{anchor}}{What
#'       the fit used.}
#'     \item{\code{software}, \code{created}}{Package versions and time of the fit.}
#'     \item{\code{parent_digest}, \code{digest}}{The digest of the model this one
#'       extends (\code{NA} for a new fit) and its own digest.}
#'   }
#'   A node-quantile model also holds \code{pass1}, \code{pass2},
#'   \code{quantiles} and \code{target_curve}. A paired model holds \code{bridges},
#'   \code{effects}, \code{targets} and \code{excluded}. Save a model with
#'   \code{saveRDS()}.
#'
#' @references
#' Chernozhukov V, Fernandez-Val I, Galichon A. 2010. Quantile and probability
#' curves without crossing. Econometrica 78:1093-1125.
#'
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A. \doi{10.1002/cyto.a.23904}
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
#'   columns = bn_columns(aliquot = "aliquot"),
#'   control = bn_control(rlen = 20)
#' )
#' model
#' @seealso \code{\link{bn_columns}} and \code{\link{bn_control}} to set up,
#'   \code{\link{bn_check}} before the fit, \code{\link{bn_apply}} to correct
#'   cells, \code{\link{bn_extend}} for late batches and
#'   \code{\link{bn_evaluate}} to score the result.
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
  columns = bn_columns(),
  control = bn_control(),
  ...
) {
  .bn_old_args(...)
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
  cols <- .bn_check_columns(columns)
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
      "shrink_target",
      "meta_clusters",
      "shift_shrink_k",
      "table_min_cells"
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
      shrink_target = control$shrink_target,
      meta_clusters = control$meta_clusters,
      shift_shrink_k = control$shift_shrink_k,
      table_min_cells = control$table_min_cells
    )
  }
  # What a refit needs beyond markers, anchor, transform and columns, which the model holds already.
  model$refit <- list(
    method = method,
    cluster_markers = cluster_markers,
    grid = grid,
    seed = seed,
    target = target,
    goal_batches = if (!is.null(goal_batches)) {
      sort(goal_batches, method = "radix")
    },
    control = control
  )
  .bn_set_columns(model, cols)
}

#' Correct cells with a frozen model
#'
#' \code{bn_apply()} corrects the marker values of \code{x} with the effects
#' stored in \code{model} and records every decision in \code{actions}. Frozen
#' effects never change, so values corrected earlier stay the same when new
#' batches arrive. \code{x} must be on the model's scale
#' (\code{model$transform}) and have the columns named in \code{model$columns}.
#'
#' @details
#' New data may lack the aliquot column (all cells of one reference id in one
#' batch then form one summary) and the reference column (every cell is then a
#' study cell).
#'
#' Each batch falls in one of these cases.
#' \describe{
#'   \item{Known batch}{The frozen effect is used. Reference cells in \code{x} are
#'     not used again.}
#'   \item{New batch with a bridging reference}{A reference in the new batch also
#'     has a frozen summary in the anchor batch. The effect is the mean paired
#'     difference between the new reference cells and the frozen anchor summaries,
#'     without shrinkage. A node-quantile model gets node shifts;
#'     \code{\link{bn_extend}} adds quantile maps. The effect goes into a copy of
#'     the model, returned as \code{model}.}
#'   \item{New batch without a bridging reference}{The batch abstains.}
#'   \item{Known batch or population without an effect}{The batch abstains.}
#' }
#' Abstaining keeps the original value exactly. \code{bn_apply()} prints a message
#' naming each batch that stayed entirely raw.
#'
#' @param model A model from \code{\link{bn_fit}}, \code{\link{bn_extend}} or an
#'   earlier \code{bn_apply()}.
#' @param x Data frame of cells with the model's columns.
#' @param unsupported \code{"abstain"} (default) keeps values that cannot be
#'   corrected and reports them. \code{"error"} stops when any action is an
#'   abstention.
#'
#' @return A \code{bn_result}, a list with these parts.
#'   \describe{
#'     \item{\code{x}}{\code{x} with corrected marker columns, in the same rows,
#'       order and columns.}
#'     \item{\code{actions}}{A tibble with one row per batch, population and marker
#'       for a paired model, or per pass, batch, node and marker for a
#'       node-quantile model. It has \code{action}, \code{reason_code},
#'       \code{reason} and \code{n_cells}.}
#'     \item{\code{nodes}}{Node-quantile models only: each cell's pass-2 node.}
#'     \item{\code{model}}{The input model, or a copy extended with new-batch
#'       effects under a new digest and a \code{parent_digest}.}
#'     \item{\code{excluded}}{Reference summaries left out because they have
#'       fewer than \code{min_cells} cells, with the reason.}
#'     \item{\code{aliquot_source}}{Where the aliquot came from: the aliquot
#'       column, or the reference id when \code{x} has no aliquot column.}
#'   }
#'   A \code{bn_result} from a node-quantile model plots with
#'   \code{\link[ggplot2]{autoplot}}; see \code{\link{bridgenorm-autoplot}}.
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
#'   columns = bn_columns(aliquot = "aliquot"),
#'   control = bn_control(rlen = 20)
#' )
#' res <- bn_apply(model, cells)
#' res
#' # Mean of M in the study samples per batch, before and after.
#' study <- is.na(cells$reference_id)
#' tapply(cells$M[study], cells$batch[study], mean)
#' tapply(res$x$M[study], cells$batch[study], mean)
#' @seealso \code{\link{bn_fit}} for the model, \code{\link{bn_extend}} for
#'   late batches, \code{\link{bn_evaluate}} to score the result,
#'   \code{\link{bridgenorm-autoplot}} to plot it.
#' @export
bn_apply <- function(model, x, unsupported = "abstain") {
  .bn_with_digest_memory({
    .bn_stop_missing(c(model = missing(model), x = missing(x)))
    .bn_check_model(model)
    inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
    if (nrow(x) == 0) {
      .bn_check_choice(
        unsupported,
        "unsupported",
        c("abstain", "error"),
        what = "bn_apply"
      )
      return(.bn_empty_result(model, x))
    }
    # A node-quantile model keeps its batches in the global paired model of pass 1.
    known <- if (inherits(model, "bn_node_quantile_model")) {
      model$pass1$global_paired$known_batches
    } else {
      model$known_batches
    }
    unknown <- setdiff(
      sort(unique(inp$samples$batch), method = "radix"),
      known
    )
    res <- .bn_apply(
      model,
      x,
      inp$samples,
      inp$population,
      model$transform,
      unsupported,
      inp$sample_ids
    )
    .bn_warn_linear(x, model$markers)
    # A misspelt label looks like a late batch, so name every batch the model has not seen.
    if (length(unknown) > 0) {
      message(
        "bn_apply(): batch(es) not in the model: ",
        paste(unknown, collapse = ", "),
        " (model batches: ",
        paste(known, collapse = ", "),
        "). They get node or global shifts from their own bridge cells, or stay raw without them; they get no quantile maps. Check the spelling."
      )
    }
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
  })
}

# bn_apply() on a table with no rows: the table back, with empty actions of the usual columns and no nodes.
.bn_empty_result <- function(model, x) {
  node_quantile <- inherits(model, "bn_node_quantile_model")
  actions <- tibble::tibble(
    batch = character(),
    population = character(),
    marker = character(),
    action = character(),
    reason_code = character(),
    reason = character(),
    estimate = numeric(),
    se_donor = numeric(),
    n_donors = integer(),
    n_aliquots = integer(),
    n_aliquots_anchor = integer(),
    support = character(),
    n_cells = integer()
  )
  if (node_quantile) {
    names(actions)[names(actions) == "population"] <- "node"
    actions$pass <- integer()
  }
  out <- list(x = x, actions = actions, model = model)
  if (node_quantile) {
    out$nodes <- character()
  }
  out$excluded <- .bn_empty_excluded()
  out$aliquot_source <- NA_character_
  structure(out, class = "bn_result")
}

#' Add quantile maps for late batches to a frozen model
#'
#' \code{\link{bn_apply}} gives a batch that arrives after the fit node shifts
#' only, because quantile maps need its bridge cells. \code{bn_extend()} builds
#' those maps from the new batch's bridge cells and the anchor's, with the model's
#' own settings. It returns an extended copy of the model. Tables, effects and
#' corrections of the batches in the original fit do not change.
#'
#' @details
#' \code{x} must hold the anchor's bridge cells as used in the fit, plus the
#' bridge cells of each new batch. Study cells in \code{x} are ignored. The
#' function rebuilds the anchor's node tables and batch-wide curve from \code{x}
#' and stops if they differ from the frozen ones, so a wrong anchor file is
#' caught.
#'
#' A new batch gets tables only if its reference donors (aliquots with at least
#' \code{min_cells} cells) equal the anchor's. Otherwise it keeps node shifts and a
#' warning names it. If no new batch qualifies, \code{bn_extend()} stops. As in the
#' fit, a warning names batches whose donor cell shares differ from the anchor's
#' by more than 10 percentage points.
#'
#' It supports \code{method = "node_quantile"} with \code{target = "anchor"}. For
#' other models, refit on all batches.
#'
#' @param model A node-quantile model from \code{\link{bn_fit}}, or the
#'   \code{model} part of a \code{\link{bn_apply}} result.
#' @param x Data frame of cells with the model's columns. Only reference cells are
#'   used.
#'
#' @return The extended model. It has a new \code{digest}, a \code{parent_digest}
#'   equal to the input's digest, and \code{settings$extended_batches} listing
#'   every batch that got tables from \code{bn_extend()}. Pass it to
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
#'   columns = bn_columns(aliquot = "aliquot"),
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
#' @seealso \code{\link{bn_fit}} for the model, \code{\link{bn_apply}} to correct
#'   cells with the extended model, \code{\link{bn_evaluate}} to score them.
#' @export
bn_extend <- function(model, x) {
  .bn_with_digest_memory({
    .bn_stop_missing(c(model = missing(model), x = missing(x)))
    .bn_check_model(model)
    inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
    .bn_extend(
      model,
      x,
      inp$samples,
      inp$population,
      sample_ids = inp$sample_ids
    )
  })
}

#' Check bridges, reference cells and bridge noise before a fit
#'
#' Run this before \code{\link{bn_fit}}. It reports which batches share a bridge
#' donor with the anchor, how many cells each reference sample has and how much
#' the bridge samples vary. Use it to choose the anchor and to spot bad bridge
#' samples. It never chooses the anchor.
#'
#' @details
#' \code{bridges}: one row per non-anchor batch, with
#' \code{n_shared_with_anchor}, \code{shared_ids} (comma-separated) and
#' \code{bridged}. A batch is bridged when one of its reference samples has a
#' reference id that the anchor batch also measures. A link through other batches
#' does not count. \code{\link{bn_fit}} counts only reference samples with at least
#' \code{control$min_cells} cells, so a batch bridged here can be unbridged in the
#' fit.
#'
#' \code{cells}: one row per reference sample, with its \code{sample_id},
#' \code{batch}, \code{reference_id}, \code{aliquot} (\code{NA} without an aliquot
#' column), \code{n_cells} and \code{meets_min_cells}. The last says whether
#' \code{n_cells} reaches \code{control$min_cells}. It states a fact and sets no
#' threshold.
#'
#' \code{noise}: one row per batch, population and marker. A donor mean is the
#' equal-weight mean of its aliquot means. Only reference samples with at least
#' \code{control$min_cells} cells count.
#' \describe{
#'   \item{\code{n_references}, \code{n_aliquots}}{Reference donors and aliquots
#'     behind the row.}
#'   \item{\code{replicate_sd}}{Pooled within-donor SD of aliquot means,
#'     \eqn{\sqrt{\sum (m_a - \bar m_r)^2 / (n_{aliquots} - n_{references})}}.
#'     \code{NA} when no donor has two aliquots in the batch.}
#'   \item{\code{cell_sd}}{Mean over aliquots of the SD of their cells.}
#'   \item{\code{loo_z}}{Leave-one-batch-out z of the batch's donor mean, averaged
#'     over donors: (donor mean in the batch minus its mean over the other
#'     batches) divided by its SD over the other batches. A donor needs two other
#'     batches. \code{NA} if no donor has them.}
#'   \item{\code{loo_n_batches}}{Batches behind \code{loo_z}. With three batches
#'     the SD rests on two values, so \code{loo_z} is often large by chance.}
#' }
#'
#' @inheritParams bn_fit
#' @param x Data frame with one row per cell, as for \code{\link{bn_fit}}.
#' @param anchor The anchor batch to check bridges against.
#' @param markers \code{NULL} (default: bridges and cells only), or the marker
#'   columns for the noise report.
#' @param control Settings from \code{\link{bn_control}}. Only \code{min_cells} is
#'   used here.
#' @param ... Not used. It catches the old \code{min_cells} argument and stops with
#'   a hint.
#'
#' @return A list of class \code{bn_check} with three tibbles: \code{bridges},
#'   \code{cells} and \code{noise} (\code{NULL} without \code{markers}). In
#'   \code{bridges}, \code{bridged} counts every reference sample, and
#'   \code{bridged_after_min_cells} only those with at least \code{min_cells}
#'   cells per aliquot, counted over all populations as the default
#'   node-quantile fit does. \code{method = "paired"} counts each population
#'   apart, so it can drop more.
#'   Plot it
#'   with \code{\link[ggplot2]{autoplot}}; see \code{\link{bridgenorm-autoplot}}.
#' @example inst/examples/bn-toy.R
#' @examples
#' chk <- bn_check(
#'   cells,
#'   anchor = "b1",
#'   markers = "M",
#'   columns = bn_columns(aliquot = "aliquot")
#' )
#' chk
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::autoplot(chk, type = "cells")
#' }
#' @seealso \code{\link{bn_columns}} and \code{\link{bn_control}} to set up,
#'   \code{\link{bn_fit}} for the next step, \code{\link{bridgenorm-autoplot}} for
#'   the plots.
#' @export
bn_check <- function(
  x,
  anchor,
  markers = NULL,
  columns = bn_columns(),
  control = bn_control(),
  ...
) {
  .bn_stop_missing(c(x = missing(x), anchor = missing(anchor)))
  .bn_old_args(...)
  cols <- .bn_check_columns(columns)
  if (!inherits(control, "bn_control")) {
    stop("'control' must come from bn_control().", call. = FALSE)
  }
  inp <- .bn_input(x, cols, markers)
  noise <- if (is.null(markers)) {
    NULL
  } else {
    .bn_reference_noise(
      x,
      inp$samples,
      inp$population,
      markers,
      min_cells = control$min_cells,
      sample_ids = inp$sample_ids
    )
  }
  bridges <- .bn_bridges(inp$samples, anchor)
  bridges$bridged_after_min_cells <- .bn_check_bridges_min_cells(
    inp,
    bridges$batch,
    anchor,
    control$min_cells
  )
  structure(
    list(
      bridges = bridges,
      cells = .bn_reference_cells(inp$samples, inp$sample_ids, control),
      noise = noise
    ),
    anchor = anchor,
    min_cells = control$min_cells,
    class = "bn_check"
  )
}

# Stop on arguments that older versions took, and say where they went.
.bn_old_args <- function(...) {
  if (...length() == 0) {
    return(invisible(NULL))
  }
  given <- names(list(...))
  if (is.null(given)) {
    given <- character(...length())
  }
  old_cols <- c(
    "sample_col",
    "batch_col",
    "reference_col",
    "aliquot_col",
    "population_col"
  )
  hint <- if ("min_cells" %in% given) {
    "'min_cells' moved into the control argument: control = bn_control(min_cells = ...)."
  } else if (any(given %in% old_cols)) {
    "the *_col arguments moved into one argument: columns = bn_columns(...)."
  } else {
    "unused argument(s) in '...'."
  }
  stop(
    sprintf(
      "Unused argument(s): %s; %s",
      paste(ifelse(nzchar(given), given, "(unnamed)"), collapse = ", "),
      hint
    ),
    call. = FALSE
  )
}

# The fit drops reference aliquots below min_cells before it looks for bridges; say which batches stay bridged.
# Cells are counted over all populations, as the node-quantile fit does.
.bn_check_bridges_min_cells <- function(inp, batches, anchor, min_cells) {
  m <- match(inp$sample_ids, inp$samples$sample_id)
  per_cell <- inp$samples[m, , drop = FALSE]
  summ <- per_cell[!is.na(per_cell$reference_id), , drop = FALSE] |>
    dplyr::count(dplyr::across(dplyr::any_of(c(
      "batch",
      "reference_id",
      "aliquot"
    ))))
  summ <- summ[summ$n >= min_cells, , drop = FALSE]
  after <- .bn_bridges_after_min_cells(
    c(anchor, batches),
    summ,
    anchor
  )
  after$bridged[match(batches, after$batch)]
}

# One row per reference sample: its batch, reference id, aliquot, cell count and whether it reaches min_cells.
.bn_reference_cells <- function(samples, sample_ids, control) {
  n_cells <- table(factor(sample_ids, levels = samples$sample_id))
  out <- tibble::as_tibble(samples)
  out$n_cells <- as.integer(n_cells[out$sample_id])
  if (!"aliquot" %in% names(out)) {
    out$aliquot <- NA_character_
  }
  out <- out[!is.na(out$reference_id), , drop = FALSE]
  out$meets_min_cells <- out$n_cells >= control$min_cells
  out[
    order(out$batch, out$reference_id, out$sample_id),
    c(
      "sample_id",
      "batch",
      "reference_id",
      "aliquot",
      "n_cells",
      "meets_min_cells"
    )
  ]
}

#' @export
print.bn_check <- function(x, ...) {
  n_raw <- sum(!x$bridges$bridged)
  cat(
    "<bn_check>",
    nrow(x$bridges),
    "non-anchor batch(es),",
    n_raw,
    "unbridged;",
    nrow(x$cells),
    "reference sample(s),",
    sum(!x$cells$meets_min_cells),
    "below min_cells\n"
  )
  lost <- x$bridges$batch[
    x$bridges$bridged & !x$bridges$bridged_after_min_cells
  ]
  if (length(lost) > 0) {
    cat(
      "Bridged only by samples below min_cells, so the fit treats them as unbridged:",
      paste(lost, collapse = ", "),
      "\n"
    )
  }
  print(x$bridges, ...)
  if (!is.null(x$noise)) {
    cat("\n$noise:\n")
    print(x$noise, ...)
  }
  invisible(x)
}

# Every exported entry point takes only models that are intact, with stored column names.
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
