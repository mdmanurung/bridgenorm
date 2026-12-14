# Node-level correction (internal): .bn_fit_nodes(), the pass-1 and pass-2 model of bn_fit(), and its apply path.
#

.bn_node_schema_version <- "bn_node_model/4"
# Models fitted with meta_clusters or shift_shrink_k carry extra settings and take this tag; fits without them keep
# the tag above, so earlier models stay readable and default fits do not change.
.bn_node_schema_version_opt <- "bn_node_model/5"

#' Fit a node-level batch-correction model
#'
#' Batch effects often differ between cell states. \code{.bn_fit_nodes()}
#' learns a self-organising map (SOM) on the reference cells and fits the
#' paired shift separately in each
#' map node, with the node as the population. \code{\link{bn_apply}} then
#' assigns every cell to its nearest node and subtracts that node's effect.
#'
#' @details
#' Steps, all on reference cells only:
#' \enumerate{
#'   \item A global paired-shift model is fitted with the given
#'     \code{population} labels (for the map and the fallback).
#'   \item Cluster markers are pre-shifted by the global paired shift, so the
#'     map learns cell states rather than batches.
#'   \item Up to \code{train_cells} cells per reference sample, drawn with
#'     \code{seed}, train a \code{kohonen::som()} on the standardised cluster
#'     markers (\code{grid}, \code{rlen}).
#'   \item Every reference cell is assigned to its nearest node, and the paired
#'     shift is fitted with the node labels as populations.
#' }
#' At integrate time a (batch, node, marker) without an effect, for example a
#' node with fewer than \code{min_cells} reference cells in that batch, takes
#' the global effect (\code{fallback = "global"}) or keeps the raw value
#' (\code{"abstain"}). Both are reported in \code{actions}.
#'
#' The global pre-shift assumes the reference donor has the same cell-state
#' mix in every batch. If a batch's references miss a cell state, the global
#' shift absorbs that mix difference and can move cells to the wrong node.
#'
#' The training cells are drawn by position within each reference sample, so
#' for a given \code{seed} the map depends on the row order of \code{x}
#' within a sample. \code{.bn_fit_nodes()} restores the caller's random
#' number stream on exit.
#'
#' Every argument that changes an estimate is required, with no default; the
#' \pkg{kohonen} settings left at their defaults (topology, learning rate,
#' radius, distance) and the \pkg{kohonen} version are stored in
#' \code{settings$som}.
#' Needs the \pkg{kohonen} package.
#'
#' @inheritParams bn_fit
#' @param grid SOM grid as \code{c(xdim, ydim)}.
#' @param cluster_markers Markers that define cell state for the map; each
#'   must be one of \code{markers}, so it is pre-shifted.
#' @param train_cells Maximum training cells per reference sample.
#' @param rlen Number of SOM training passes (\code{kohonen::som}).
#' @param seed Seed for the training-cell draw and the SOM.
#' @param fallback \code{"global"} or \code{"abstain"}; see Details.
#' @return A \code{bn_node_model}: a list with \code{schema_version},
#'   \code{method}, \code{settings}, \code{markers}, \code{transform},
#'   \code{anchor}, \code{map} (\code{centre}, \code{scale}, \code{nodes},
#'   \code{labels}, \code{cluster_markers}), \code{global_paired},
#'   \code{global} and \code{local} (frozen \code{bn_model}s),
#'   \code{software}, \code{created} and \code{digest}.
#' @noRd
.bn_fit_nodes <- function(
  x,
  samples,
  population,
  markers,
  transform,
  anchor,
  min_cells,
  unbridged,
  grid,
  cluster_markers,
  train_cells,
  rlen,
  seed,
  fallback,
  sample_ids = NULL,
  target = "anchor",
  goal_batches = NULL,
  keep = NULL,
  meta_clusters = NULL,
  shift_shrink_k = NULL
) {
  .bn_stop_missing(c(
    x = missing(x),
    samples = missing(samples),
    population = missing(population),
    markers = missing(markers),
    transform = missing(transform),
    anchor = missing(anchor),
    min_cells = missing(min_cells),
    unbridged = missing(unbridged),
    grid = missing(grid),
    cluster_markers = missing(cluster_markers),
    train_cells = missing(train_cells),
    rlen = missing(rlen),
    seed = missing(seed),
    fallback = missing(fallback)
  ))
  .bn_check_node_args(
    x,
    markers,
    grid,
    cluster_markers,
    train_cells,
    rlen,
    seed,
    fallback,
    meta_clusters,
    shift_shrink_k
  )

  # Reference rows only: every fit and the map use them.
  d <- .bn_cells(x, samples, population, markers, sample_ids)
  ref_rows <- which(d$cells$is_reference)
  x_ref <- x[ref_rows, , drop = FALSE]
  ids_ref <- d$cells$sample_id[ref_rows]
  pop_ref <- population[ref_rows]
  # A node mixes the populations, so the batch's global shift is one number per marker only with one population.
  if (!is.null(shift_shrink_k) && length(unique(pop_ref)) > 1) {
    stop(
      "'shift_shrink_k' needs one population: the node shifts are pulled toward one global shift per batch and marker. Leave 'population' out of bn_columns() or set shift_shrink_k = NULL.",
      call. = FALSE
    )
  }
  # Paired fit on the reference cells with the given populations.
  fit_one <- function(pop, unbridged_rule, lacking) {
    .bn_fit_paired(
      x = x_ref,
      samples = samples,
      population = pop,
      markers = markers,
      transform = transform,
      anchor = anchor,
      min_cells = min_cells,
      unbridged = unbridged_rule,
      target = target,
      goal_batches = goal_batches,
      sample_ids = ids_ref,
      goal_lacking = lacking
    )
  }
  global_paired <- fit_one(pop_ref, unbridged, "stop")

  # Map: trained on reference cells after the global paired shift.
  mapping_ref <- .bn_node_mapping_data(
    global_paired,
    x_ref,
    samples,
    pop_ref,
    cluster_markers,
    transform,
    ids_ref
  )
  mapped_ref <- mapping_ref$x
  # A caller that applies this model to the same cells next (keep, an environment) takes the global result over.
  if (!is.null(keep)) {
    keep$global <- mapping_ref$global
  }
  rm(mapping_ref)
  trained <- .bn_train_node_map(
    mapped_ref,
    ids_ref,
    cluster_markers,
    grid,
    train_cells,
    rlen,
    seed,
    meta_clusters
  )
  map <- trained$map

  # Node fits: every reference cell labelled by its nearest node.
  node_ref <- map$labels[.bn_node_nearest(mapped_ref, map)]
  if (!is.null(keep)) {
    keep$nodes <- node_ref
  }
  # Node fits abstain on batches without node summaries; the fallback covers them.
  local <- fit_one(node_ref, "abstain", "drop")
  if (!is.null(shift_shrink_k)) {
    local <- .bn_shrink_node_shifts(
      local,
      global_paired,
      d$cells$batch[ref_rows],
      node_ref,
      shift_shrink_k
    )
  }

  .bn_assemble_node_model(
    markers = markers,
    anchor = anchor,
    map = map,
    som = trained$som,
    global_paired = global_paired,
    local = local,
    grid = grid,
    train_cells = train_cells,
    rlen = rlen,
    seed = seed,
    fallback = fallback,
    target = target,
    goal_batches = goal_batches,
    meta_clusters = meta_clusters,
    shift_shrink_k = shift_shrink_k
  )
}

# Argument checks of .bn_fit_nodes(), in the order the fit reports them.
.bn_check_node_args <- function(
  x,
  markers,
  grid,
  cluster_markers,
  train_cells,
  rlen,
  seed,
  fallback,
  meta_clusters,
  shift_shrink_k
) {
  if (!requireNamespace("kohonen", quietly = TRUE)) {
    stop(
      ".bn_fit_nodes() needs the 'kohonen' package: install.packages(\"kohonen\").",
      call. = FALSE
    )
  }
  .bn_check_choice(
    fallback,
    "fallback",
    c("global", "abstain"),
    what = "bn_fit"
  )
  .bn_check_node_grid(grid, meta_clusters)
  .bn_check_shift_shrink_k(shift_shrink_k)
  .bn_check_node_training(train_cells, rlen, seed)
  .bn_check_cluster_markers(cluster_markers, x, markers)
}

# The grid and the metaclusters it has to hold.
.bn_check_node_grid <- function(grid, meta_clusters) {
  if (
    !is.numeric(grid) ||
      length(grid) != 2 ||
      anyNA(grid) ||
      any(grid < 1) ||
      any(grid != round(grid))
  ) {
    stop(
      "'grid' must be two positive whole numbers, c(xdim, ydim).",
      call. = FALSE
    )
  }
  if (prod(grid) < 2) {
    stop("'grid' must have at least two nodes.", call. = FALSE)
  }
  .bn_check_meta_clusters(meta_clusters)
  if (!is.null(meta_clusters) && meta_clusters > prod(grid)) {
    stop(
      sprintf(
        "'meta_clusters' is %d but the grid has %d nodes; it cannot exceed the number of nodes.",
        as.integer(meta_clusters),
        as.integer(prod(grid))
      ),
      call. = FALSE
    )
  }
}

# The SOM training settings: training cells, passes and seed.
.bn_check_node_training <- function(train_cells, rlen, seed) {
  for (arg in c("train_cells", "rlen")) {
    v <- list(train_cells = train_cells, rlen = rlen)[[arg]]
    if (
      !is.numeric(v) || length(v) != 1 || is.na(v) || v < 1 || v != round(v)
    ) {
      stop(
        sprintf("'%s' must be one positive whole number.", arg),
        call. = FALSE
      )
    }
  }
  .bn_check_node_seed(seed)
}

# The seed must be one whole number.
.bn_check_node_seed <- function(seed) {
  if (
    !is.numeric(seed) ||
      length(seed) != 1 ||
      !is.finite(seed) ||
      seed != round(seed)
  ) {
    stop("'seed' must be one whole number.", call. = FALSE)
  }
}

# Cluster markers must be columns of x and among the corrected markers.
.bn_check_cluster_markers <- function(cluster_markers, x, markers) {
  absent <- setdiff(cluster_markers, colnames(x))
  if (length(absent) > 0) {
    stop(
      "Cluster marker(s) not in 'x': ",
      paste(absent, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  # The pre-shift corrects `markers` only, so a cluster marker outside them would be mapped raw.
  uncorrected <- setdiff(cluster_markers, markers)
  if (length(uncorrected) > 0) {
    stop(
      "Every one of 'cluster_markers' must be in 'markers', so the map sees pre-shifted values; not in 'markers': ",
      paste(uncorrected, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
}

# Trains the SOM on up to train_cells mapped cells per reference sample and returns the map and the kohonen fit.
# The seed sets the draw and the SOM; the caller's random number stream is restored on exit.
.bn_train_node_map <- function(
  mapped_ref,
  ids_ref,
  cluster_markers,
  grid,
  train_cells,
  rlen,
  seed,
  meta_clusters
) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit(
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    },
    add = TRUE
  )
  set.seed(
    seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  train_rows <- unlist(
    lapply(
      split(
        seq_along(ids_ref),
        factor(ids_ref, levels = sort(unique(ids_ref), method = "radix"))
      ),
      function(i) {
        i[sample.int(length(i), min(as.integer(train_cells), length(i)))]
      }
    ),
    use.names = FALSE
  )
  scaled <- scale(mapped_ref[train_rows, , drop = FALSE])
  if (!all(is.finite(scaled))) {
    stop(
      "A cluster marker has zero variance in the training cells.",
      call. = FALSE
    )
  }
  som <- kohonen::som(
    scaled,
    grid = kohonen::somgrid(grid[[1]], grid[[2]]),
    rlen = rlen,
    keep.data = FALSE
  )
  map <- list(
    centre = attr(scaled, "scaled:center"),
    scale = attr(scaled, "scaled:scale"),
    nodes = som$codes[[1]],
    labels = paste0("SOM", seq_len(nrow(som$codes[[1]]))),
    cluster_markers = cluster_markers
  )

  # Optional metaclusters: the node labels become the labels of the clusters that average-linkage hierarchical
  # clustering of the codebook vectors cuts into meta_clusters groups (plain hclust, not FlowSOM's consensus clustering). Cells keep their nearest
  # node; only the label, and so the unit of every fit below, changes.
  if (!is.null(meta_clusters)) {
    tree <- stats::hclust(stats::dist(map$nodes), method = "average")
    map$labels <- paste0("MC", stats::cutree(tree, k = meta_clusters))
  }
  list(map = map, som = som)
}

# Optional shift shrinkage: each (batch, node, marker) shift moves toward the batch's global shift for the marker,
# with weight n / (n + shift_shrink_k) on the node's own shift; n is the batch's reference cells in the node. A
# shift without a global shift to pull toward stays as fitted; se_donor stays the unshrunk standard error.
.bn_shrink_node_shifts <- function(
  local,
  global_paired,
  batch_ref,
  node_ref,
  shift_shrink_k
) {
  n_node <- table(batch = batch_ref, node = node_ref)
  ef <- local$effects
  n_ef <- n_node[cbind(
    match(ef$batch, rownames(n_node)),
    match(ef$population, colnames(n_node))
  )]
  ge <- global_paired$effects
  g_est <- ge$estimate[match(
    paste(ef$batch, ef$marker),
    paste(ge$batch, ge$marker)
  )]
  w <- ifelse(is.na(g_est) | is.na(n_ef), 1, n_ef / (n_ef + shift_shrink_k))
  local$effects$estimate <- ifelse(
    is.na(g_est),
    ef$estimate,
    g_est + w * (ef$estimate - g_est)
  )
  local$digest <- .bn_digest(local)
  local
}

# Puts the fitted pieces into a bn_node_model and stamps its digest.
.bn_assemble_node_model <- function(
  markers,
  anchor,
  map,
  som,
  global_paired,
  local,
  grid,
  train_cells,
  rlen,
  seed,
  fallback,
  target,
  goal_batches,
  meta_clusters,
  shift_shrink_k
) {
  opt <- !is.null(meta_clusters) || !is.null(shift_shrink_k)

  model <- structure(
    list(
      schema_version = if (opt) {
        .bn_node_schema_version_opt
      } else {
        .bn_node_schema_version
      },
      method = "paired",
      settings = list(
        grid = as.integer(grid),
        train_cells = as.integer(train_cells),
        rlen = as.integer(rlen),
        seed = seed,
        fallback = fallback,
        target = target,
        # kohonen settings left at their defaults, recorded so the map can be rebuilt.
        som = list(
          kohonen = as.character(utils::packageVersion("kohonen")),
          topo = som$grid$topo,
          alpha = som$alpha,
          radius = som$radius,
          dist_fcts = som$dist.fcts
        )
      ),
      markers = markers,
      transform = global_paired$transform,
      anchor = anchor,
      map = map,
      global_paired = global_paired,
      local = local,
      software = list(R = R.version.string, bridgenorm = .bn_pkg_version()),
      created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      parent_digest = NA_character_,
      digest = NA_character_
    ),
    class = c("bn_node_model", "bn_model")
  )
  # Stored only when given, so fits without a goal have no goal field.
  model$settings$goal_batches <- goal_batches
  # Likewise the opt-in settings.
  model$settings$meta_clusters <- meta_clusters
  model$settings$shift_shrink_k <- shift_shrink_k
  model$digest <- .bn_digest(model)
  model
}

# Cluster markers after the global paired shift; cells the global model abstains on stay raw.
# Returns the mapped matrix (x), the global paired model as bn_apply() returned it (model) and the whole global
# result (global).
.bn_node_mapping_data <- function(
  global_paired,
  x,
  samples,
  population,
  cluster_markers,
  transform,
  sample_ids
) {
  res <- .bn_apply(
    global_paired,
    x,
    samples,
    population,
    transform = transform,
    unsupported = "abstain",
    sample_ids = sample_ids
  )
  out <- if (is.matrix(res$x)) {
    res$x[, cluster_markers, drop = FALSE]
  } else {
    as.matrix(as.data.frame(res$x)[cluster_markers])
  }
  storage.mode(out) <- "double"
  # The global model comes back too: it may carry effects of a batch estimated just now.
  list(x = out, model = res$model, global = res)
}

# Index of the nearest node for each row of `mapped` (squared Euclidean distance, ties to the first node).
# Rows go in chunks of `chunk`, so the cells x nodes distance matrix stays small (8e6 cells ran out of 16 GB in one
# block); the result does not depend on the chunk size.
.bn_node_nearest <- function(mapped, map, chunk = 50000L) {
  if (nrow(mapped) == 0) {
    return(integer(0))
  }
  node_sq <- rowSums(map$nodes^2)
  out <- integer(nrow(mapped))
  for (start in seq(1L, nrow(mapped), by = chunk)) {
    i <- start:min(start + chunk - 1L, nrow(mapped))
    z <- sweep(
      sweep(mapped[i, , drop = FALSE], 2, map$centre, "-"),
      2,
      map$scale,
      "/"
    )
    d <- outer(rowSums(z^2), node_sq, "+") - 2 * tcrossprod(z, map$nodes)
    d[d < 0] <- 0
    out[i] <- max.col(-d, ties.method = "first")
  }
  out
}

# Stop unless `model` is an intact bn_node_model with intact component models.
.bn_validate_node <- function(model) {
  if (
    !isTRUE(
      model$schema_version %in%
        c(.bn_node_schema_version, .bn_node_schema_version_opt)
    )
  ) {
    stop(
      sprintf(
        "Unsupported schema_version '%s'; this package reads '%s'. It also reads '%s', the tag of models fitted with meta_clusters or shift_shrink_k.",
        as.character(model$schema_version),
        .bn_node_schema_version,
        .bn_node_schema_version_opt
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
  .bn_validate(model$global_paired)
  .bn_validate(model$local)
  invisible(model)
}

# bn_apply() for a bn_node_model: nearest-node effects, with the global model as fallback.
.bn_apply_nodes <- function(
  model,
  x,
  samples,
  population,
  transform,
  unsupported,
  sample_ids,
  keep = NULL
) {
  .bn_validate_node(model)
  d <- .bn_cells(x, samples, population, model$markers, sample_ids)
  ids <- d$cells$sample_id
  if (is.null(keep)) {
    mapping <- .bn_node_mapping_data(
      model$global_paired,
      x,
      samples,
      population,
      model$map$cluster_markers,
      transform,
      ids
    )
    nodes <- model$map$labels[.bn_node_nearest(mapping$x, model$map)]
    # The mapping applied the global model to these same cells with the same arguments: keep that result.
    global <- mapping$global
  } else {
    # The fit of this model on these same cells already applied the global model and found the nodes.
    stopifnot("kept nodes match the rows of x" = length(keep$nodes) == nrow(x))
    mapping <- list(model = keep$global$model)
    nodes <- keep$nodes
    global <- keep$global
  }

  local <- .bn_apply(
    model$local,
    x,
    samples,
    nodes,
    transform,
    "abstain",
    sample_ids = ids
  )
  get_xm <- function(r) {
    if (is.matrix(r$x)) {
      r$x[, model$markers, drop = FALSE]
    } else {
      as.matrix(as.data.frame(r$x)[model$markers])
    }
  }
  out <- get_xm(local)
  global_xm <- get_xm(global)

  # Cells whose (batch, node, marker) has no local effect take the global value (fallback "global").
  actions <- local$actions
  abstained <- actions$action == "abstain"
  n_markers <- length(model$markers)
  if (model$settings$fallback == "global") {
    # Action rows are grouped by (batch, population) with markers in model order (see .bn_apply_effects), so one
    # integer group index per cell gives the row of every marker.
    stopifnot(
      "action rows hold the markers in model order" = identical(
        actions$marker,
        rep(model$markers, length.out = nrow(actions))
      ) &&
        identical(
          global$actions$marker,
          rep(model$markers, length.out = nrow(global$actions))
        )
    )
    first_row <- \(a) (seq_len(nrow(a) %/% n_markers) - 1L) * n_markers + 1L
    local_first <- first_row(actions)
    global_first <- first_row(global$actions)
    local_group <- match(
      paste(d$cells$batch, nodes, sep = "\r"),
      paste(
        actions$batch[local_first],
        actions$population[local_first],
        sep = "\r"
      )
    )
    global_group <- match(
      paste(d$cells$batch, d$cells$population, sep = "\r"),
      paste(
        global$actions$batch[global_first],
        global$actions$population[global_first],
        sep = "\r"
      )
    )
    # Count, per action row, its cells and those that took the global effect (decided per cell population).
    n_row <- integer(nrow(actions))
    n_global <- integer(nrow(actions))
    for (j in seq_len(n_markers)) {
      m <- model$markers[[j]]
      i <- (local_group - 1L) * n_markers + j
      g <- (global_group - 1L) * n_markers + j
      use_global <- abstained[i] &
        !is.na(g) &
        global$actions$action[g] == "apply"
      use_global[is.na(use_global)] <- FALSE
      out[use_global, m] <- global_xm[use_global, m]
      n_row <- n_row + tabulate(i[!is.na(i)], nbins = nrow(actions))
      n_global <- n_global + tabulate(i[use_global], nbins = nrow(actions))
    }
    # A row with no cells is a fallback when its batch has a global effect for that marker.
    has_global <- paste(actions$batch, actions$marker) %in%
      paste(
        global$actions$batch[global$actions$action == "apply"],
        global$actions$marker[global$actions$action == "apply"]
      )
    fb <- abstained &
      ((n_row > 0 & n_global == n_row) | (n_row == 0 & has_global))
    partial <- abstained & n_global > 0 & n_global < n_row
    actions$action[fb] <- "apply"
    actions$reason_code[fb] <- "node_fallback_global"
    actions$reason[
      fb
    ] <- "Node has no effect in this batch; the global effect was applied."
    actions$reason_code[partial] <- "node_fallback_partial"
    actions$reason[partial] <- sprintf(
      "Node has no effect in this batch; %d of %d cells took the global effect, the rest (populations without a global effect) kept raw values.",
      n_global[partial],
      n_row[partial]
    )
  }

  # Rows of a node result are SOM nodes, not the caller's populations.
  names(actions)[names(actions) == "population"] <- "node"

  # Keep the component models as bn_apply() returned them: they carry effects of new batches.
  updated <- model
  updated$global_paired <- mapping$model
  updated$local <- local$model
  if (!identical(updated, model)) {
    updated$parent_digest <- model$digest
    updated$digest <- .bn_digest(updated)
  }

  if (unsupported == "error" && any(actions$action == "abstain")) {
    ab <- actions[actions$action == "abstain", ]
    stop(
      sprintf(
        "%d (batch, node, marker) combination(s) cannot be corrected, e.g. %s / %s / %s: %s",
        nrow(ab),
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
      nodes = nodes,
      excluded = local$excluded,
      aliquot_source = d$aliquot_source
    ),
    class = "bn_result"
  )
}

#' @export
print.bn_node_model <- function(x, ...) {
  cat(
    "<bn_node_model>",
    x$method,
    "| anchor:",
    x$anchor,
    "| nodes:",
    nrow(x$map$nodes),
    sprintf("(%d x %d)", x$settings$grid[[1]], x$settings$grid[[2]]),
    "| fallback:",
    x$settings$fallback,
    "| digest:",
    x$digest,
    "\n"
  )
  invisible(x)
}
