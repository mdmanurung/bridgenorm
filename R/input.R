# Input checks, the per-cell table and the anchor bridge.
#
# A sample is a reference when its reference_id is not NA.

# Stop naming every required argument the caller left out.
.bn_stop_missing <- function(flags) {
  absent <- names(flags)[flags]
  if (length(absent) > 0) {
    stop(
      "Required argument(s) with no default: ",
      paste0("'", absent, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# One string out of a fixed set, or stop with the allowed values.
.bn_check_choice <- function(value, name, choices, what = "bridgenorm") {
  if (!is.character(value) || length(value) != 1 || !value %in% choices) {
    stop(
      sprintf(
        "%s needs %s = %s.",
        what,
        name,
        paste0("'", choices, "'", collapse = " or ")
      ),
      call. = FALSE
    )
  }
  value
}

# Warn when marker values look untransformed: asinh-scale cytometry data rarely exceed about 20.
.bn_warn_linear <- function(x, markers) {
  xm <- if (is.matrix(x)) {
    x[, markers, drop = FALSE]
  } else {
    as.matrix(as.data.frame(x)[markers])
  }
  big <- markers[
    apply(
      abs(xm),
      2,
      stats::quantile,
      probs = 0.99,
      names = FALSE,
      na.rm = TRUE
    ) >
      100
  ]
  if (length(big) > 0) {
    warning(
      "Marker(s) ",
      paste(utils::head(big, 5), collapse = ", "),
      " have values above 100 in 1% of cells: is 'x' already transformed? bridgenorm does not transform it.",
      call. = FALSE
    )
  }
}

# Normalise and check list(name = "asinh", cofactor = <number>).
.bn_check_transform <- function(transform) {
  if (
    !is.list(transform) ||
      !is.character(transform[["name"]]) ||
      length(transform[["name"]]) != 1 ||
      is.na(transform[["name"]])
  ) {
    stop(
      "'transform' must be a list with a 'name' string, ",
      "for example list(name = \"asinh\", cofactor = 6000).",
      call. = FALSE
    )
  }
  out <- list(name = transform[["name"]])
  if (transform[["name"]] == "asinh") {
    cf <- transform[["cofactor"]]
    ok_scalar <- is.numeric(cf) &&
      length(cf) == 1 &&
      is.null(names(cf)) &&
      is.finite(cf) &&
      cf > 0
    ok_named <- is.numeric(cf) &&
      length(cf) >= 1 &&
      !is.null(names(cf)) &&
      !anyNA(names(cf)) &&
      all(nzchar(names(cf))) &&
      !anyDuplicated(names(cf)) &&
      all(is.finite(cf) & cf > 0)
    if (!ok_scalar && !ok_named) {
      stop(
        "An asinh 'transform' needs a positive 'cofactor' (scalar or named numeric vector per marker); it has no default.",
        call. = FALSE
      )
    }
    out$cofactor <- if (ok_named) {
      stats::setNames(as.double(cf), names(cf))
    } else {
      as.double(cf)
    }
  } else if (!is.null(transform[["cofactor"]])) {
    cf <- transform[["cofactor"]]
    out$cofactor <- if (!is.null(names(cf))) {
      stats::setNames(as.double(cf), names(cf))
    } else {
      as.double(cf)
    }
  }
  out
}

# Short text for a transform, used in messages.
.bn_transform_label <- function(transform) {
  cf <- transform[["cofactor"]]
  if (is.null(cf)) {
    transform[["name"]]
  } else if (length(cf) == 1) {
    sprintf("%s (cofactor %s)", transform[["name"]], format(cf))
  } else {
    rng <- range(cf)
    sprintf(
      "%s (per-marker cofactors %s..%s)",
      transform[["name"]],
      format(rng[1]),
      format(rng[2])
    )
  }
}

# How messages name the per-sample columns; the user's own column names are in model$columns.
.bn_column_label <- c(
  sample_id = "sample id",
  batch = "batch",
  reference_id = "reference id",
  aliquot = "aliquot"
)

# Check the sample table: one row per sample, the columns the model reads.
.bn_check_samples <- function(samples) {
  need <- c("sample_id", "batch", "reference_id")
  if (!is.data.frame(samples) || !all(need %in% names(samples))) {
    stop(
      "'samples' must be a data frame with columns sample_id, batch and ",
      "reference_id (NA for samples that are not references).",
      call. = FALSE
    )
  }
  ids <- as.character(samples$sample_id)
  if (anyNA(ids) || anyDuplicated(ids) > 0) {
    stop(
      "'samples' must have one row per sample_id, none missing.",
      call. = FALSE
    )
  }
  if (anyNA(samples$batch)) {
    stop("A sample has a missing batch.", call. = FALSE)
  }
  # An empty or blank id would silently turn its samples into one shared reference donor or aliquot.
  for (col in intersect(
    c("sample_id", "batch", "reference_id", "aliquot"),
    names(samples)
  )) {
    v <- as.character(samples[[col]])
    blank <- !is.na(v) & !nzchar(trimws(v))
    if (any(blank)) {
      stop(
        sprintf(
          "The %s column is empty or blank for sample(s): %s. Use NA for cells that are not references.",
          .bn_column_label[[col]],
          paste(utils::head(ids[blank], 10), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (any(grepl("\r", v, fixed = TRUE))) {
      stop(
        sprintf(
          "The %s column contains a carriage return.",
          .bn_column_label[[col]]
        ),
        call. = FALSE
      )
    }
  }
  samples
}

# Marker matrix and per-cell table from x, the sample table and the labels.
.bn_cells <- function(x, samples, population, markers, sample_ids) {
  if (is.matrix(x)) {
    if (!is.numeric(x)) {
      stop("A matrix 'x' must be numeric.", call. = FALSE)
    }
    if (is.null(sample_ids)) {
      stop("A matrix 'x' needs 'sample_ids', one per row.", call. = FALSE)
    }
    ids <- as.character(sample_ids)
  } else if (is.data.frame(x)) {
    if (!is.null(sample_ids)) {
      ids <- as.character(sample_ids)
    } else if ("sample_id" %in% names(x)) {
      ids <- as.character(x[["sample_id"]])
    } else {
      stop(
        "'x' needs a 'sample_id' column, or pass 'sample_ids'.",
        call. = FALSE
      )
    }
  } else {
    stop("'x' must be a numeric matrix or a data frame.", call. = FALSE)
  }
  if (length(ids) != nrow(x) || anyNA(ids)) {
    stop(
      "Sample ids must be one non-missing value per row of 'x'.",
      call. = FALSE
    )
  }
  absent <- setdiff(markers, colnames(x))
  if (length(absent) > 0) {
    stop(
      "Marker(s) not in 'x': ",
      paste(absent, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  xm <- if (is.matrix(x)) {
    x[, markers, drop = FALSE]
  } else {
    as.matrix(as.data.frame(x)[markers])
  }
  if (!is.numeric(xm)) {
    stop("Marker columns of 'x' must be numeric.", call. = FALSE)
  }
  storage.mode(xm) <- "double"
  if (any(!is.finite(xm))) {
    stop("Marker values must be finite; found NA, NaN or Inf.", call. = FALSE)
  }
  if (
    !is.atomic(population) || length(population) != nrow(x) || anyNA(population)
  ) {
    stop(
      "The population column must have one non-missing label per cell.",
      call. = FALSE
    )
  }
  if (any(grepl("\r", population, fixed = TRUE))) {
    stop("The population column contains a carriage return.", call. = FALSE)
  }

  samples <- .bn_check_samples(samples)
  uncovered <- setdiff(unique(ids), as.character(samples$sample_id))
  if (length(uncovered) > 0) {
    stop(
      "Sample(s) in 'x' missing from 'samples': ",
      paste(utils::head(uncovered, 10), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  m <- match(ids, as.character(samples$sample_id))
  ref <- as.character(samples$reference_id[m])
  is_ref <- !is.na(ref)

  has_aliquot <- "aliquot" %in% names(samples)
  aliquot <- if (has_aliquot) as.character(samples$aliquot[m]) else ref
  if (has_aliquot && any(is_ref & is.na(aliquot))) {
    stop(
      "Reference sample(s) have a missing 'aliquot': ",
      paste(unique(ids[is_ref & is.na(aliquot)]), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  aliquot_source <- if (has_aliquot) {
    "aliquot column"
  } else {
    paste0(
      "defaulted to the reference id: the data have no aliquot column, so all ",
      "cells of one reference in one batch form one summary"
    )
  }

  cells <- tibble::tibble(
    row = seq_len(nrow(x)),
    sample_id = ids,
    batch = as.character(samples$batch[m]),
    population = as.character(population),
    is_reference = is_ref,
    reference_id = ifelse(is_ref, ref, NA_character_),
    aliquot = ifelse(is_ref, aliquot, NA_character_)
  )
  list(xm = xm, cells = cells, aliquot_source = aliquot_source)
}
# The bridges report of bn_check(): one row per non-anchor batch.
.bn_bridges <- function(samples, anchor) {
  .bn_stop_missing(c(samples = missing(samples), anchor = missing(anchor)))
  samples <- .bn_check_samples(samples)
  batch <- as.character(samples$batch)
  ref <- as.character(samples$reference_id)
  if (!anchor %in% batch) {
    stop(
      sprintf("Anchor batch '%s' is not in 'x'.", anchor),
      call. = FALSE
    )
  }
  .bn_bridge_table(batch, ref, anchor)
}

# Bridge table from per-row batch and reference ids (NA = not a reference).
.bn_bridge_table <- function(batch, ref, anchor) {
  anchor_ids <- unique(ref[batch == anchor & !is.na(ref)])
  others <- sort(setdiff(unique(batch), anchor), method = "radix")
  shared <- lapply(others, function(b) {
    sort(
      intersect(unique(ref[batch == b & !is.na(ref)]), anchor_ids),
      method = "radix"
    )
  })
  tibble::tibble(
    batch = others,
    n_shared_with_anchor = lengths(shared),
    shared_ids = vapply(shared, paste, character(1), collapse = ", "),
    bridged = lengths(shared) > 0
  )
}
