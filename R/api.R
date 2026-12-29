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
  if (cols$reference %in% names(x)) {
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
  if (anyNA(per_cell$batch)) {
    stop("A sample has a missing batch.", call. = FALSE)
  }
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
#' @param interp How per-node quantile maps interpolate between knots at apply
#'   time. \code{"linear"} (default) uses piecewise linear interpolation;
#'   \code{"spline"} uses monotone Fritsch-Carlson cubic Hermite (PCHIP)
#'   interpolation, which is smooth while preserving monotonicity. Beyond the
#'   outer knots both modes shift by the outer difference.
#'
#' @return A list of class \code{bn_control} with one element per argument.
#' @references
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A 97:268-278. \doi{10.1002/cyto.a.23904}
#' @examples
#' bn_control(shrink_k = 300)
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
  interp = "linear"
) {
  .bn_check_control(
    min_cells,
    unbridged,
    train_cells,
    rlen,
    fallback,
    quantile_probs,
    shrink_k,
    shrink_target,
    interp
  )
  ctl <- list(
    min_cells = min_cells,
    unbridged = unbridged,
    train_cells = train_cells,
    rlen = rlen,
    fallback = fallback,
    quantile_probs = quantile_probs,
    shrink_k = shrink_k,
    shrink_target = shrink_target,
    interp = interp
  )
  structure(ctl, class = "bn_control")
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
#' A batch effect can change the shape of a marker's distribution within a cell
#' state, not only its location. The fit uses reference cells only and works in
#' four steps:
#' \enumerate{
#'   \item Pass 1 assigns cells to the nodes of a self-organising map (SOM)
#'     trained on \code{cluster_markers}. It fits a paired shift per batch and
#'     node and applies it to the reference cells. Pass 1 first fits a global
#'     paired shift across all reference cells before node assignment, which
#'     assumes the cell-state composition of the bridge samples is similar
#'     across batches; large differences in bridge cell-state shares across SOM
#'     nodes trigger a warning.
#'   \item Pass 2 repeats this on the pass-1 cells. Its node shifts cover cells
#'     that cannot be mapped by quantiles.
#'   \item For each (batch, pass-2 node) with at least \code{min_cells}
#'     shared-donor reference cells, in any batch sharing at least one reference
#'     donor (passing \code{min_cells}) with the anchor, the fit builds
#'     equal-weighted multi-donor quantile maps at \code{quantile_probs}
#'     (\code{stats::quantile()}, type 7) on the shared donor intersection with
#'     the anchor. Whenever a node's shared donors are a proper subset of the
#'     anchor's donors in that node, the corresponding shared-donor anchor table
#'     is stored in \code{target_quantiles}.
#'   \item Each non-anchor node table is pulled toward what the batch-wide map
#'     predicts for the node. The map comes from the batch's shared-donor pass-1
#'     reference cells and the anchor's matching shared-donor reference cells. The
#'     weight on the node's own quantiles is \eqn{n / (n + shrink_k)}, with
#'     \eqn{n} the batch's shared-donor reference cells in the node (see
#'     \code{\link{bn_control}}). Each column of a shrunk table is then sorted,
#'     which is the rearrangement of Chernozhukov, Fernandez-Val and Galichon
#'     (2010).
#' }
#' When a reference sample has more than \code{control$train_cells} cells,
#' \code{bn_fit()} draws a seeded subsample of \code{train_cells} cells per
#' sample, so the SOM training set depends on the within-sample row order of
#' \code{x}.
#' At apply time, pass 1 is applied and each cell goes to its nearest pass-2 node.
#' If the cell's batch and the anchor both have quantiles there, each marker value
#' is mapped by linear interpolation from the batch's quantiles to the anchor's
#' (or to the node's shared-donor \code{target_quantiles} entry when present).
#' Beyond the outer quantiles it moves by the difference of the outer quantiles.
#' Other cells take the pass-2 node shift. A batch sharing no reference donor
#' passing \code{min_cells} with the anchor has no quantiles; it takes the node
#' shift if bridged and stays raw if unbridged.
#'
#' \strong{Bridged batch.} A batch is bridged when one of its reference samples
#' with at least \code{min_cells} cells has a reference id that the anchor batch
#' also measures. \code{\link{bn_check}} applies the same rule without
#' \code{min_cells} (and reports \code{bridged_after_min_cells} and
#' \code{quantile_eligible}). Any batch sharing at least one reference donor
#' passing \code{min_cells} with the anchor gets equal-weighted quantile maps on
#' its shared donor intersection; batches sharing zero donors with the anchor
#' get no quantile maps, and \code{bn_fit()} warns which batches.
#'
#' Run \code{\link{bn_check}} before the fit. After it, \code{\link{bn_apply}}
#' applies the bridge model and adapts it to study samples,
#' \code{\link{bn_evaluate}} scores the correction and \code{\link{bn_explore}}
#' lets you try settings on a subsample.
#'
#' @param x Data frame with one row per cell. It holds the transformed marker
#'   values, the sample id, the batch, the reference id (the bridge donor;
#'   \code{NA} for study cells) and optionally the aliquot and the population.
#'   Batch, reference id and aliquot must be constant within a sample.
#' @param markers Marker columns to correct.
#' @param anchor The batch that sets the target scale and the bridges. Its own
#'   batch effect stays in the corrected data, so choose a batch from a typical
#'   run.
#' @param transform \code{list(name = "asinh", cofactor = <number>)} or a named
#'   positive numeric vector per marker (for example,
#'   \code{list(name = "asinh", cofactor = c(Lin = 150, M = 6000))}): the scale
#'   that \code{x} is on. It is recorded and never applied.
#' @param cluster_markers Markers that define cell states on the SOM. Each must be
#'   one of \code{markers}, so the map sees shifted values. Required, with no
#'   default.
#' @param grid SOM size as \code{c(xdim, ydim)}. Required, with no default.
#' @param seed Whole number that seeds the training-cell draw and the SOM.
#'   Required, with no default.
#' @param columns Names of the columns of \code{x}, from \code{\link{bn_columns}}.
#' @param control Tuning settings from \code{\link{bn_control}}.
#' @param ... Not used. It catches removed or old arguments (such as
#'   \code{*_col}, \code{method}, \code{target}, \code{goal_batches}) and stops
#'   with a hint.
#'
#' @return A frozen model of class \code{bn_node_quantile_model} and
#'   \code{bn_model} with \code{columns}, \code{refit}, \code{settings},
#'   \code{markers}, \code{transform}, \code{anchor}, \code{pass1}, \code{pass2},
#'   \code{quantiles}, \code{target_curve}, optional \code{target_quantiles}
#'   (shared-donor anchor targets for partial-overlap batches or nodes),
#'   \code{software}, \code{created}, \code{parent_digest} and \code{digest}.
#'   Save a model with \code{saveRDS()}.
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
  cluster_markers,
  grid,
  seed,
  columns = bn_columns(),
  control = bn_control(),
  ...
) {
  .bn_old_args(...)
  .bn_stop_missing(c(
    x = missing(x),
    markers = missing(markers),
    anchor = missing(anchor),
    transform = missing(transform),
    cluster_markers = missing(cluster_markers),
    grid = missing(grid),
    seed = missing(seed)
  ))
  if (!inherits(control, "bn_control")) {
    stop("'control' must come from bn_control().", call. = FALSE)
  }
  cols <- .bn_check_columns(columns)
  tf_chk <- .bn_check_transform(transform)
  if (!is.null(names(tf_chk$cofactor))) {
    miss_cf <- setdiff(markers, names(tf_chk$cofactor))
    if (length(miss_cf) > 0) {
      stop(
        sprintf(
          "Per-marker 'transform$cofactor' is missing marker(s): %s.",
          paste(miss_cf, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  inp <- .bn_input(x, cols, markers)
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
    sample_ids = inp$sample_ids,
    shrink_target = control$shrink_target,
    interp = control$interp
  )
  # What a refit needs beyond markers, anchor, transform and columns, which the model holds already.
  model$refit <- list(
    cluster_markers = cluster_markers,
    grid = grid,
    seed = seed,
    control = control
  )
  .bn_set_columns(model, cols)
}

#' Correct cells with a frozen model and optional Empirical Bayes study alignment
#'
#' \code{bn_apply()} corrects the marker values of \code{x} with the frozen
#' bridge effects stored in \code{model}. By default (\code{align = "none"}), it
#' returns the pure frozen bridge correction. When opted in via
#' \code{align = "auto"}, \code{"lambda"}, or \code{"full"}, it adapts the
#' correction on study cells in up to two covariate-protected steps per
#' population and marker:
#' \enumerate{
#'   \item It estimates a study sensitivity \code{lambda} from between-batch
#'     bridge drift (\code{d_batch}, using sample-by-node means and
#'     leave-one-batch-out jackknife standard errors), applies positive-part
#'     Empirical Bayes shrinkage toward 1 (locking \code{lambda_used = 1} on
#'     \code{cluster_markers}), and rescales the bridge correction on study
#'     cells: \code{y1 = raw - lambda_used * (raw - bridge corrected)}.
#'   \item It estimates any remaining per-batch shift \code{gamma} in
#'     node-centered study sample means (controlling for \code{covariates} and
#'     repeated \code{donor}s), shrinks it toward 0 by Empirical Bayes using
#'     sample-level standard errors (with small-\eqn{B} \eqn{(B - 1)/B} bias
#'     correction on \eqn{\tau^2}), and subtracts it from study cells only.
#' }
#' Bridge cells keep their exact frozen bridge correction, so frozen bridge
#' effects stay unchanged when new batches arrive. Under opt-in study alignment
#' with at least \code{min_batches} bridged study batches, \code{lambda} and
#' \code{gamma} are estimated across the study batches in \code{x}; to keep
#' earlier study-cell values bitwise unchanged when late batches arrive, apply
#' the model with the default \code{align = "none"}, apply to the new batches
#' alone, or pass \code{min_batches = Inf}. \code{x} must be on the model's
#' scale (\code{model$transform}) and have the columns named in
#' \code{model$columns}.
#'
#' @details
#' New data may lack the aliquot column (all cells of one reference id in one
#' batch then form one summary) and the reference column (every cell is then a
#' study cell).
#'
#' Each batch falls in one of these cases for the bridge step:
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
#' For the opt-in study-alignment steps (\code{align != "none"}), study samples
#' (cells with a missing reference id, or all cells when \code{x} omits the
#' reference column) are used per population and marker. In Step 1, rows with at
#' least 10 study cells per (sample, node) give \code{y} (raw mean) and
#' \code{d_batch} (batch-by-node mean of \code{raw - bridge corrected}), fitting
#' \code{y ~ node + covariates (+ donor) + d_batch}. Numeric covariates enter as
#' linear terms; character or factor covariates enter as categorical factors.
#' \code{lambda_hat} is shrunk toward 1 by positive-part Empirical Bayes
#' (\code{1 + max(0, 1 - se^2 / (lambda_hat - 1)^2) * (lambda_hat - 1)}),
#' clamped to \code{[0, 2]}, and falls back to 1 (pure bridge correction) when
#' fewer than \code{min_batches} batches have study rows, when the residual SD
#' of \code{d_batch} over the SD of \code{y} is below \code{min_d_ratio}, or
#' when the leave-one-batch-out jackknife SE is non-finite or above
#' \code{max_se}. For \code{cluster_markers}, \code{lambda_used} is locked to 1
#' to avoid SOM-assignment attenuation. In Step 2, node-centered study sample
#' means are regressed on \code{covariates (+ donor) + batch} with sum-to-zero
#' contrasts, the Empirical Bayes variance component \code{tau^2} applies the
#' small-\eqn{B} \eqn{B / (B - 1)} correction, and the shrunk \code{gamma}
#' shifts are anchor-centered. When \code{batch} is partially confounded with
#' supplied \code{covariates} (sample-level max \eqn{R^2 > 0.70}),
#' \code{bn_apply()} warns. \code{gamma_used} falls back to 0 when fewer than
#' \code{max(2, min_batches)} batches have study rows, no residual degrees of
#' freedom remain, or \code{batch} is aliased with \code{covariates} or
#' \code{donor}. Both \code{lambda} and \code{gamma} are confounded with biology
#' that varies with batch unless \code{covariates} or repeated \code{donor}s
#' separate the two.
#'
#' To guard against accidental double-correction, \code{bn_apply()} records
#' \code{attr(res$x, "bn_corrected")} with the model digest and warns if called
#' on data that already carry that attribute.
#'
#' @param model A model from \code{\link{bn_fit}}, \code{\link{bn_extend}} or an
#'   earlier \code{bn_apply()}.
#' @param x Data frame of cells with the model's columns.
#' @param covariates \code{NULL} (default) or names of protected biological
#'   columns of \code{x} that are constant within a sample. They enter the study
#'   alignment fits as fixed effects (numeric columns as linear terms; character
#'   or factor columns as factors).
#' @param donor \code{NULL} (default) or the column of \code{x} with the study
#'   donor (constant within a sample). Repeated donors measured across batches
#'   add donor fixed effects.
#' @param unsupported \code{"abstain"} (default) keeps values that cannot be
#'   corrected and reports them. \code{"error"} stops when any action is an
#'   abstention.
#' @param align Study-alignment mode: \code{"none"} (default) skips study
#'   alignment and returns the frozen bridge correction only; \code{"auto"} runs
#'   Step 1 (\code{lambda}, positive-part EB shrunk toward 1 and locked to 1 on
#'   \code{cluster_markers}) and runs Step 2 (\code{gamma}) only when
#'   \code{covariates} or repeated \code{donor}s protect biology; \code{"full"}
#'   runs both steps; \code{"lambda"} runs Step 1 only.
#' @param lambda \code{NULL} (default) or a frozen \code{lambda} data frame (for
#'   example, from an earlier \code{bn_apply()$lambda} table, with unique
#'   \code{(population, marker)} rows and finite \code{lambda_used} in
#'   \code{[0, 2]}) to reuse instead of re-estimating \code{lambda} from
#'   \code{x}. Ignored with a warning when \code{align = "none"}.
#' @param min_batches Fewest batches with study rows needed by the study
#'   alignment steps (pass \code{Inf} to disable estimation). Default 3.
#' @param max_se Largest leave-one-batch-out jackknife standard error of
#'   \code{lambda_hat} that is still used. Default 0.25.
#' @param min_d_ratio Smallest residual SD of \code{d_batch}, as a fraction of
#'   the SD of \code{y}, needed to estimate \code{lambda}. Default 0.05.
#'
#' @return A \code{bn_result}, a list with these parts.
#'   \describe{
#'     \item{\code{x}}{\code{x} with corrected marker columns, in the same rows,
#'       order and columns.}
#'     \item{\code{actions}}{A tibble with one row per pass, batch, node and
#'       marker, recording \code{action}, \code{reason_code}, \code{reason} and
#'       \code{n_cells} for the bridge step.}
#'     \item{\code{nodes}}{Each cell's pass-2 node.}
#'     \item{\code{model}}{The input model, or a copy extended with new-batch
#'       effects under a new digest and a \code{parent_digest}.}
#'     \item{\code{excluded}}{Reference summaries left out because they have
#'       fewer than \code{min_cells} cells, with the reason.}
#'     \item{\code{aliquot_source}}{Where the aliquot came from: the aliquot
#'       column, or the reference id when \code{x} has no aliquot column.}
#'     \item{\code{tail_extrapolation}}{A tibble with one row per quantile-mapped
#'       \code{(batch, marker)} recording \code{n_tail}, \code{n_valid} and
#'       \code{share} of cells outside the outer quantile knots.}
#'     \item{\code{lambda}}{A tibble with one row per population and marker:
#'       \code{lambda_hat}, \code{se}, \code{lambda_used}, \code{n_batches},
#'       \code{n_rows}, \code{resid_sd_d} and \code{reason}.}
#'     \item{\code{residual}}{A tibble with one row per population, marker and
#'       batch: \code{gamma_hat}, \code{se}, \code{weight}, \code{gamma_used}
#'       and \code{reason}.}
#'     \item{\code{transfer}}{The study-alignment settings used.}
#'   }
#'   A \code{bn_result} plots with \code{\link[ggplot2]{autoplot}}; see
#'   \code{\link{bridgenorm-autoplot}}.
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
bn_apply <- function(
  model,
  x,
  covariates = NULL,
  donor = NULL,
  unsupported = "abstain",
  align = c("none", "auto", "full", "lambda"),
  lambda = NULL,
  min_batches = 3,
  max_se = 0.25,
  min_d_ratio = 0.05
) {
  .bn_with_digest_memory({
    .bn_stop_missing(c(model = missing(model), x = missing(x)))
    .bn_check_model(model)
    inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
    align <- .bn_check_choice(
      if (missing(align)) "none" else align,
      "align",
      c("none", "auto", "full", "lambda"),
      what = "bn_apply"
    )
    tr_args <- .bn_check_transfer_args(
      covariates,
      donor,
      min_batches,
      max_se,
      min_d_ratio,
      x,
      model$columns,
      align = align,
      lambda = lambda
    )
    if (nrow(x) == 0) {
      .bn_check_choice(
        unsupported,
        "unsupported",
        c("abstain", "error"),
        what = "bn_apply"
      )
      return(.bn_empty_result(
        model,
        x,
        tr_args$covariates,
        tr_args$donor,
        min_batches,
        max_se,
        min_d_ratio,
        align = align,
        lambda = lambda
      ))
    }
    # A node-quantile model keeps its batches in the global paired model of pass 1.
    known <- if (inherits(model, "bn_node_quantile_model")) {
      union(
        model$pass1$global_paired$known_batches,
        model$settings$study_only_batches
      )
    } else {
      model$known_batches
    }
    unknown <- setdiff(
      sort(unique(inp$samples$batch), method = "radix"),
      known
    )
    prev_dg <- attr(x, "bn_corrected")
    if (!is.null(prev_dg)) {
      warning(
        sprintf(
          "bn_apply(): 'x' was already corrected by bridgenorm (model digest %s); applying a model twice double-corrects bridge cells.",
          as.character(prev_dg)[[1]]
        ),
        call. = FALSE
      )
    }
    res <- .bn_apply(
      model,
      x,
      inp$samples,
      inp$population,
      model$transform,
      unsupported,
      inp$sample_ids
    )
    res <- .bn_study_transfer(
      res,
      x,
      inp,
      tr_args$covariates,
      tr_args$donor,
      min_batches,
      max_se,
      min_d_ratio,
      align = align,
      lambda = lambda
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
    attr(res$x, "bn_corrected") <- res$model$digest
    res
  })
}

# bn_apply() on a table with no rows: the table back, with empty actions and empty transfer tables.
.bn_empty_result <- function(
  model,
  x,
  covariates = NULL,
  donor = NULL,
  min_batches = 3,
  max_se = 0.25,
  min_d_ratio = 0.05,
  align = "none",
  lambda = NULL
) {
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
  if (node_quantile) {
    out$tail_extrapolation <- tibble::tibble(
      batch = character(),
      marker = character(),
      n_tail = numeric(),
      n_valid = numeric(),
      share = numeric()
    )
    out$lambda <- .bn_transfer_grid(character(), character())
    out$residual <- .bn_transfer_empty_residual()
    out$transfer <- list(
      covariates = covariates,
      donor = donor,
      align = align,
      frozen_lambda = align != "none" && !is.null(lambda),
      min_batches = min_batches,
      max_se = max_se,
      min_d_ratio = min_d_ratio,
      min_cells = .bn_transfer_min_cells
    )
  }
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
#' A new batch gets equal-weighted quantile maps on its shared reference donor
#' intersection with the anchor (aliquots and nodes with at least
#' \code{min_cells} cells), storing shared-donor anchor targets in
#' \code{target_quantiles} whenever a node's shared donors are a proper subset of
#' the anchor's donors in that node. Only new batches sharing no reference donor
#' passing \code{min_cells} with the anchor get no quantile maps (they keep node
#' shifts and a warning names them). If no new batch shares a donor with the
#' anchor, \code{bn_extend()} stops. Only batches that receive at least one
#' quantile table are recorded in \code{settings$extended_batches}.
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
#' \code{n_shared_with_anchor}, \code{shared_ids} (comma-separated),
#' \code{bridged}, \code{bridged_after_min_cells} and \code{quantile_eligible}.
#' A batch is bridged when one of its reference samples has a reference id that
#' the anchor batch also measures. A link through other batches does not count.
#' \code{\link{bn_fit}} counts only reference samples with at least
#' \code{control$min_cells} cells, so a batch bridged here can be unbridged in
#' the fit. \code{quantile_eligible} marks batches that are bridged after
#' \code{min_cells} (or equal the anchor) and therefore qualify for shared-donor
#' quantile maps.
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
#'   \code{bridges}, \code{bridged} counts every reference sample,
#'   \code{bridged_after_min_cells} counts only those with at least
#'   \code{min_cells} cells per aliquot (over all populations as the fit does),
#'   and \code{quantile_eligible} indicates eligibility for shared-donor
#'   quantile maps. Plot it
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
  bridges$quantile_eligible <- bridges$bridged_after_min_cells |
    bridges$batch == anchor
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
  } else if (any(given %in% c("method", "target", "goal_batches"))) {
    "method, target and goal_batches were removed in 2.0.0; bn_fit() fits the anchor node-quantile model."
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
