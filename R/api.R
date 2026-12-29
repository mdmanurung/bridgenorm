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
      " Pass the matching column names via batch, sample, reference, aliquot, or population."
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
  repeated <- intersect(names(x)[duplicated(names(x))], c(markers, meta))
  if (length(repeated) > 0) {
    stop(
      "Column name(s) used more than once in 'x': ",
      paste(repeated, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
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

#' Fit a frozen correction model from bridge cells
#'
#' \code{bn_fit()} estimates each batch's technical effect from its bridge cells
#' and maps every batch onto an anchor batch. A bridge sample is reference
#' material from one donor, measured in every batch. Study cells in \code{x}
#' never enter the fit. The returned model is frozen: \code{\link{bn_apply}}
#' corrects cells with it and checks its digest.
#'
#' @details
#' The fit uses reference cells only and works in four steps:
#' \enumerate{
#'   \item Pass 1 assigns cells to the nodes of a self-organising map (SOM)
#'     trained on \code{cluster_markers}, fits a paired shift per batch and
#'     node, and applies it to the reference cells.
#'   \item Pass 2 repeats this on the pass-1 cells. Its node shifts cover cells
#'     that cannot be mapped by quantiles.
#'   \item For each (batch, pass-2 node) with at least \code{min_cells}
#'     shared-donor reference cells, the fit builds equal-weighted multi-donor
#'     quantile maps on the shared donor intersection with the anchor.
#'   \item Each non-anchor node table is shrunk toward the batch-wide curve and
#'     sorted to preserve monotonicity.
#' }
#'
#' @param x Data frame with one row per cell, on a transformed (e.g. asinh)
#'   scale. Reference cells have a non-\code{NA} \code{reference} id; study
#'   cells have \code{NA}.
#' @param markers Marker columns to correct.
#' @param anchor Anchor batch name. Every other batch is mapped onto its scale.
#' @param cluster_markers Marker columns used to train the SOM. Defaults to
#'   \code{markers}.
#' @param grid Two positive integers \code{c(rows, cols)} for the SOM grid.
#'   Default \code{c(4L, 4L)}.
#' @param seed Random seed for SOM training. Default \code{473L}.
#' @param batch Column name holding the batch label. Default \code{"batch"}.
#' @param sample Column name holding the sample id. Default \code{"sample_id"}.
#' @param reference Column name holding the bridge donor id (\code{NA} for
#'   study cells). Default \code{"reference_id"}.
#' @param aliquot Optional column name holding the bridge aliquot/well label.
#'   Default \code{NULL}.
#' @param population Optional column name holding fixed pre-correction
#'   population labels. Default \code{NULL}.
#' @param min_cells Minimum number of cells required for a reference aliquot
#'   summary and for a (batch, node) quantile map. Default \code{50L}.
#'
#' @return A frozen \code{bn_node_quantile_model} object with a \code{digest}.
#'   Pass it to \code{\link{bn_apply}} or \code{\link{bn_extend}}.
#' @references
#' Chernozhukov V, Fernandez-Val I, Galichon A. 2010. Quantile and probability
#' curves without crossing. Econometrica 78:1093-1125.
#' \doi{10.3982/ECTA7880}
#'
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A 97:268-278. \doi{10.1002/cyto.a.23904}
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   cells,
#'   markers = c("Lin", "M"),
#'   anchor = "b1",
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   aliquot = "aliquot"
#' )
#' model
#' @seealso \code{\link{bn_check}}, \code{\link{bn_apply}},
#'   \code{\link{bn_extend}}, \code{\link{bn_evaluate}}.
#' @export
bn_fit <- function(
  x,
  markers,
  anchor,
  cluster_markers = markers,
  grid = c(4L, 4L),
  seed = 473L,
  batch = "batch",
  sample = "sample_id",
  reference = "reference_id",
  aliquot = NULL,
  population = NULL,
  min_cells = 50L
) {
  .bn_stop_missing(c(
    x = missing(x),
    markers = missing(markers),
    anchor = missing(anchor)
  ))
  .bn_check_min_cells(min_cells)
  cols <- .bn_columns(
    sample = sample,
    batch = batch,
    reference = reference,
    aliquot = aliquot,
    population = population
  )
  inp <- .bn_input(x, cols, markers)
  model <- .bn_fit_quantile(
    x,
    inp$samples,
    inp$population,
    markers,
    transform = list(name = "none"),
    anchor = anchor,
    grid = grid,
    cluster_markers = cluster_markers,
    seed = seed,
    min_cells = min_cells,
    unbridged = "abstain",
    train_cells = 500L,
    rlen = 100L,
    fallback = "global",
    quantile_probs = seq(0.025, 0.975, length.out = 21),
    shrink_k = 1000,
    sample_ids = inp$sample_ids,
    shrink_target = "value",
    interp = "linear"
  )
  model$refit <- list(
    cluster_markers = cluster_markers,
    grid = grid,
    seed = seed,
    min_cells = min_cells
  )
  .bn_set_columns(model, cols)
}

#' Correct cells with a frozen model and optional Empirical Bayes study alignment
#'
#' \code{bn_apply()} corrects the marker values of \code{x} (a cell data frame
#' or a \code{SingleCellExperiment}) with the frozen bridge effects stored in
#' \code{model}. By default (\code{align = "none"}), it returns the pure frozen
#' bridge correction. When opted in via \code{align = "auto"}, \code{"lambda"},
#' or \code{"full"}, it adapts study-cell corrections via covariate-protected
#' Empirical Bayes sensitivity rescaling (\code{lambda}) and residual batch
#' alignment (\code{gamma}) while keeping bridge cells at their exact frozen
#' values.
#'
#' @param model A frozen model from \code{\link{bn_fit}} or
#'   \code{\link{bn_extend}}.
#' @param x A data frame of cells (with the columns stored in
#'   \code{model$columns}) or a \code{SingleCellExperiment} object.
#' @param align Study-alignment mode: \code{"none"} (default, pure frozen
#'   bridge correction), \code{"auto"} (\code{lambda}, plus \code{gamma} when
#'   \code{covariates} or repeated \code{donor}s protect biology),
#'   \code{"lambda"} (\code{lambda} only), or \code{"full"} (both \code{lambda}
#'   and \code{gamma}).
#' @param covariates Optional character vector of sample-level biological
#'   covariate column names to protect during study alignment.
#' @param donor Optional column name holding study-donor ids for repeated-donor
#'   protection during study alignment.
#' @param ... Additional arguments passed to S3 methods (for example
#'   \code{assay} and \code{output_assay} for \code{SingleCellExperiment}).
#'
#' @return For data frame input, a \code{bn_result} list with \code{x},
#'   \code{actions}, \code{model}, \code{nodes}, \code{tail_extrapolation},
#'   \code{lambda}, \code{residual}, and \code{transfer}. For
#'   \code{SingleCellExperiment} input, the input object with
#'   \code{output_assay} added and \code{metadata(x)$bridgenorm} populated.
#' @example inst/examples/bn-toy.R
#' @examples
#' model <- bn_fit(
#'   cells,
#'   markers = c("Lin", "M"),
#'   anchor = "b1",
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   aliquot = "aliquot"
#' )
#' res <- bn_apply(model, cells)
#' res
#' @seealso \code{\link{bn_fit}}, \code{\link{bn_extend}},
#'   \code{\link{bn_evaluate}}, \code{\link{bridgenorm-autoplot}}.
#' @export
bn_apply <- function(
  model,
  x,
  align = c("none", "auto", "full", "lambda"),
  covariates = NULL,
  donor = NULL,
  ...
) {
  .bn_stop_missing(c(model = missing(model), x = missing(x)))
  UseMethod("bn_apply", x)
}

#' @rdname bn_apply
#' @export
bn_apply.default <- function(
  model,
  x,
  align = c("none", "auto", "full", "lambda"),
  covariates = NULL,
  donor = NULL,
  ...
) {
  if (...length() > 0) {
    extra <- names(list(...))
    if (is.null(extra)) {
      extra <- character(...length())
    }
    stop(
      sprintf(
        "Unused argument(s) in bn_apply(): %s.",
        paste(ifelse(nzchar(extra), extra, "(unnamed)"), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  .bn_with_digest_memory({
    .bn_check_model(model)
    inp <- .bn_input(x, model$columns, model$markers, fitted = TRUE)
    align <- .bn_check_choice(
      if (missing(align)) "none" else align,
      "align",
      c("none", "auto", "full", "lambda"),
      what = "bn_apply"
    )
    unsupported <- "abstain"
    lambda <- NULL
    min_batches <- 3
    max_se <- 0.25
    min_d_ratio <- 0.05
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
    if (length(unknown) > 0) {
      message(
        "bn_apply(): batch(es) not in the model: ",
        paste(unknown, collapse = ", "),
        " (model batches: ",
        paste(known, collapse = ", "),
        "). They get node or global shifts from their own bridge cells, or stay raw without them; they get no quantile maps. Check the spelling."
      )
    }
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
#'   cluster_markers = "Lin",
#'   grid = c(2, 1),
#'   aliquot = "aliquot"
#' )
#' cells_b3 <- cells[cells$batch == "b2", ]
#' cells_b3$sample_id <- sub("b2", "b3", cells_b3$sample_id)
#' cells_b3$batch <- "b3"
#' cells_b3$M <- cells_b3$M + 0.3
#' cells_all <- rbind(cells, cells_b3)
#' extended <- bn_extend(model, cells_all)
#' extended$settings$extended_batches
#' res <- bn_apply(extended, cells_all)
#' table(res$actions$batch, res$actions$reason_code)
#' @seealso \code{\link{bn_fit}}, \code{\link{bn_apply}},
#'   \code{\link{bn_evaluate}}.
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
#' @inheritParams bn_fit
#' @param x Data frame with one row per cell, as for \code{\link{bn_fit}}.
#' @param anchor The anchor batch to check bridges against.
#' @param markers \code{NULL} (default: bridges and cells only), or the marker
#'   columns for the noise report.
#'
#' @return A list of class \code{bn_check} with three tibbles: \code{bridges},
#'   \code{cells} and \code{noise} (\code{NULL} without \code{markers}).
#' @example inst/examples/bn-toy.R
#' @examples
#' chk <- bn_check(
#'   cells,
#'   anchor = "b1",
#'   markers = "M",
#'   aliquot = "aliquot"
#' )
#' chk
#' @seealso \code{\link{bn_fit}}, \code{\link{bridgenorm-autoplot}}.
#' @export
bn_check <- function(
  x,
  anchor,
  markers = NULL,
  batch = "batch",
  sample = "sample_id",
  reference = "reference_id",
  aliquot = NULL,
  population = NULL,
  min_cells = 50L
) {
  .bn_stop_missing(c(x = missing(x), anchor = missing(anchor)))
  .bn_check_min_cells(min_cells)
  cols <- .bn_columns(
    sample = sample,
    batch = batch,
    reference = reference,
    aliquot = aliquot,
    population = population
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
  bridges <- .bn_bridges(inp$samples, anchor)
  bridges$bridged_after_min_cells <- .bn_check_bridges_min_cells(
    inp,
    bridges$batch,
    anchor,
    min_cells
  )
  bridges$quantile_eligible <- bridges$bridged_after_min_cells |
    bridges$batch == anchor
  structure(
    list(
      bridges = bridges,
      cells = .bn_reference_cells(inp$samples, inp$sample_ids, min_cells),
      noise = noise
    ),
    anchor = anchor,
    min_cells = min_cells,
    class = "bn_check"
  )
}

# The fit drops reference aliquots below min_cells before it looks for bridges; say which batches stay bridged.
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
.bn_reference_cells <- function(samples, sample_ids, min_cells) {
  n_cells <- table(factor(sample_ids, levels = samples$sample_id))
  out <- tibble::as_tibble(samples)
  out$n_cells <- as.integer(n_cells[out$sample_id])
  if (!"aliquot" %in% names(out)) {
    out$aliquot <- NA_character_
  }
  out <- out[!is.na(out$reference_id), , drop = FALSE]
  out$meets_min_cells <- out$n_cells >= min_cells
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
