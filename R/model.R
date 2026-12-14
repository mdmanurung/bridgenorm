# Frozen model: fields, digest, validation and print.

# Version tag of the frozen model layout; bump when fields change.
.bn_schema_version <- "bn_paired_model/4"

# Fields every frozen model carries.
.bn_model_fields <- c(
  "schema_version",
  "method",
  "settings",
  "markers",
  "transform",
  "population_levels",
  "anchor",
  "min_cells",
  "known_batches",
  "bridges",
  "effects",
  "targets",
  "excluded",
  "aliquot_source",
  "software",
  "created",
  "parent_digest",
  "digest"
)

# Package version, or NA when the code is sourced rather than installed.
.bn_pkg_version <- function() {
  tryCatch(
    as.character(utils::packageVersion("bridgenorm")),
    error = function(e) {
      NA_character_
    }
  )
}

# Canonical form for the digest: plain lists and vectors with names, dim and dimnames only, no 'created'
# timestamps, so a refit on the same data gives the same digest and package classes cannot move it.
.bn_canonical <- function(x) {
  if (is.data.frame(x)) {
    x <- as.list(x)
  }
  if (is.list(x)) {
    x <- unclass(x)
    if (!is.null(names(x))) {
      x <- x[names(x) != "created"]
    }
    return(lapply(x, .bn_canonical))
  }
  keep <- attributes(x)[intersect(
    names(attributes(x)),
    c("names", "dim", "dimnames")
  )]
  attributes(x) <- keep
  x
}

# Digests checked during one exported call. A nested model is validated by its parent and again by every inner
# step; inside one call the second check of the same digest is skipped. NULL outside a call.
.bn_state <- new.env(parent = emptyenv())

# Run `expr` with digest checks remembered for its duration; an inner call reuses the outer memory.
.bn_with_digest_memory <- function(expr) {
  if (is.null(.bn_state$ok)) {
    .bn_state$ok <- character()
    on.exit(.bn_state$ok <- NULL)
  }
  force(expr)
}

# TRUE when the stored digest matches the model, from memory when this call already checked it.
.bn_digest_ok <- function(model) {
  if (!is.null(.bn_state$ok) && model$digest %in% .bn_state$ok) {
    return(TRUE)
  }
  ok <- identical(model$digest, .bn_digest(model))
  if (ok && !is.null(.bn_state$ok)) {
    .bn_state$ok <- c(.bn_state$ok, model$digest)
  }
  ok
}

# MD5 of the canonical form of every field except the digest itself; hexNumeric keeps doubles exact.
.bn_digest <- function(model) {
  body <- unclass(model)
  body$digest <- NULL
  txt <- deparse(
    .bn_canonical(body),
    control = c("keepNA", "keepInteger", "niceNames", "hexNumeric")
  )
  # A binary connection writes "\n" line ends on every platform; text mode would write "\r\n" on Windows.
  f <- tempfile(fileext = ".txt")
  on.exit(unlink(f))
  con <- file(f, open = "wb")
  writeLines(txt, con, sep = "\n", useBytes = TRUE)
  close(con)
  unname(tools::md5sum(f))
}

# Build and digest the frozen model.
.bn_freeze <- function(
  method,
  settings,
  com,
  anchor,
  min_cells,
  effects,
  targets,
  excluded
) {
  model <- structure(
    list(
      schema_version = .bn_schema_version,
      method = method,
      settings = settings,
      markers = colnames(com$d$xm),
      transform = com$transform,
      population_levels = sort(
        unique(com$d$cells$population),
        method = "radix"
      ),
      anchor = anchor,
      min_cells = as.integer(min_cells),
      known_batches = com$batches,
      bridges = com$bridges,
      effects = effects,
      targets = targets,
      excluded = excluded,
      aliquot_source = com$d$aliquot_source,
      software = list(R = R.version.string, bridgenorm = .bn_pkg_version()),
      created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      parent_digest = NA_character_,
      digest = NA_character_
    ),
    class = c("bn_paired_model", "bn_model")
  )
  model$digest <- .bn_digest(model)
  model
}

# Stop unless `model` has the current schema and an intact digest.
.bn_validate <- function(model) {
  if (!inherits(model, "bn_paired_model")) {
    stop("'model' must be a bn_paired_model.", call. = FALSE)
  }
  absent <- setdiff(.bn_model_fields, names(model))
  if (length(absent) > 0) {
    stop(
      "Model is missing field(s): ",
      paste(absent, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!identical(model$schema_version, .bn_schema_version)) {
    stop(
      sprintf(
        "Unsupported schema_version '%s'; this package reads '%s'.",
        as.character(model$schema_version),
        .bn_schema_version
      ),
      call. = FALSE
    )
  }
  if (!all(.bn_effect_cols %in% names(model$effects))) {
    stop("Model 'effects' lacks required columns.", call. = FALSE)
  }
  if (!.bn_digest_ok(model)) {
    stop(
      "Digest mismatch: the model changed after it was frozen. ",
      "Refit, or read the original file.",
      call. = FALSE
    )
  }
  invisible(model)
}

# Validate either model type.
.bn_validate_any <- function(model) {
  if (inherits(model, "bn_node_quantile_model")) {
    .bn_validate_node_quantile(model)
  } else if (inherits(model, "bn_node_model")) {
    .bn_validate_node(model)
  } else {
    .bn_validate(model)
  }
}

#' @export
print.bn_paired_model <- function(x, ...) {
  cat(
    "<bn_paired_model>",
    x$method,
    "| anchor:",
    x$anchor,
    "| batches:",
    length(x$known_batches),
    "| markers:",
    length(x$markers),
    "| populations:",
    length(x$population_levels),
    "\n"
  )
  cat(
    "Transform:",
    .bn_transform_label(x$transform),
    "| min_cells:",
    x$min_cells,
    "| digest:",
    x$digest,
    "\n"
  )
  n_unb <- sum(!x$bridges$bridged)
  cat(
    nrow(x$effects),
    "effect(s);",
    nrow(x$excluded),
    "reference summary(ies) excluded;",
    n_unb,
    "unbridged batch(es)\n"
  )
  invisible(x)
}
