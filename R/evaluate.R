# bn_evaluate(): score a correction with bridge EMD, batch variance, action coverage and a holdout refit.

# The three feature sets of the batch-variance report; see .bn_variance_sets().
.bn_feature_sets <- c("pop_median", "node_median", "node_freq")

#' Score a correction on bridge and study samples
#'
#' \code{bn_evaluate()} compares the corrected cells with the uncorrected ones.
#' Bridge scores say how well bridge samples of the same donor line up across
#' batches. Variance scores say how much of the variation between study samples
#' batch still explains. The held-out bridge EMD, from \code{holdout}, is the
#' primary success metric. The function reports numbers and sets no threshold or
#' flag. Plot the parts with \code{\link[ggplot2]{autoplot}}; see
#' \code{\link{bridgenorm-autoplot}}. Chapter 5 of the guide, "Evaluating a
#' correction", walks through each part.
#'
#' @details
#' \strong{Arms.} \code{"uncorrected"} is \code{x} itself. With a
#' \code{bn_result}, the other arm is \code{"bridgenorm"}. With a named list of
#' corrected cell tables, for example from CytoNorm, each list name is an arm. A
#' corrected table has the rows and columns of \code{x}, so arms compare cell by
#' cell.
#'
#' \strong{Bridge EMD} (\code{emd}, \code{m1}). The earth mover's distance (EMD)
#' between two batches is the distance between their distributions of a marker,
#' counted in bins. The cells being compared set the range: bins of width 0.1 run
#' from \code{floor(min) - 0.1} to \code{ceiling(max) + 0.1} over all markers.
#' Each batch's cells are binned per marker with the rule of
#' \code{graphics::hist} (right-closed, lowest value included). The distance is
#' the sum over bins of the absolute difference of the cumulative bin masses. It
#' equals \code{cyCombine::compute_emd(binSize = 0.1)} with one cell label, up to
#' that function's single-precision rounding (about 1e-6). A batch without cells
#' gives \code{NA}. The in-sample bridge EMD uses reference cells only. For each
#' reference id measured in two or more batches, all its cells in a batch form one
#' distribution, and every pair of those batches is compared per marker. The range
#' comes from that arm's cells of that reference id. \code{m1} is the median over
#' markers of the largest pair distance, the held-out scoring of the benchmark
#' experiments. It is given per reference id and as \code{overall}, the median over
#' reference ids. Lower is better for both.
#' This binned EMD is the one that \code{bn_evaluate()} reports. The simulation
#' chapter of the vignettes uses another form for its held-out bridge EMD: the
#' mean absolute difference between the marker quantiles of two batches at 99
#' probabilities (0.01 to 0.99). Its values do not compare with the binned EMD.
#'
#' \strong{cyCombine scores} (\code{cycombine}, \code{mad}). These follow Pedersen
#' et al. (2022) and use all cells of \code{x}, so you can compare with other
#' reports. \code{emd_reduction} is
#' \code{sum(uncorrected - corrected) / sum(uncorrected)} of the EMD over batch
#' pairs and markers, with all cells of a batch as one label, after dropping pairs
#' whose EMD is below \code{emd_limit} both before and after. Higher is better.
#' \code{cyCombine::evaluate_emd()} rounds it to two digits; this function does
#' not. \code{mad_score} is the median over label, batch and marker of
#' \code{abs(mad(uncorrected) - mad(corrected))} (\code{stats::mad}), with no
#' filter, as \code{cyCombine::evaluate_mad()}. The label is the population column,
#' or \code{"all"}. A value near 0 means the spread was kept. Both scores are
#' checked against cyCombine 0.3.0 in the test suite. \code{mad} holds the MAD per
#' arm, label, batch and marker.
#'
#' \strong{Batch variance} (\code{variance}, \code{features}). Study samples (no
#' reference id) with a batch and complete \code{covariates} give one row per
#' sample and one column per feature, in three feature sets: marker medians per
#' sample and population label (\code{pop_median}; the label is \code{"all"}
#' without a population column), marker medians per sample and node of one shared
#' 5 x 5 SOM (\code{node_median}), and the share of each sample's cells in each
#' node (\code{node_freq}). The map is trained on the uncorrected cells of all
#' samples, bridges included, on up to 500 cells per sample, standardised, with
#' \code{rlen = 100} and \code{set.seed(seed)} before the cell draw and before
#' \code{kohonen::som()}. Every arm's study cells go to the nearest node of that
#' map, using the uncorrected scaling. \code{node_freq} pads a node an arm does not
#' reach with 0. The other sets drop every feature that is missing in any arm, and
#' \code{features} counts the features kept. Per feature, the model
#' \code{~ batch + covariates} (every term a factor with sorted levels) splits the
#' total sum of squares (TSS) into Type II sums of squares per term, the
#' \code{shared} part (TSS minus the terms minus the residual) and the
#' \code{residual}. \code{percent} is the mean over features with a finite TSS
#' above 0 of a component's share of TSS. \code{delta} is \code{percent} minus that
#' of \code{"uncorrected"}. A good correction lowers the batch share and keeps the
#' covariate shares. This reproduces the \code{"anova"} engine of BatchVaria with
#' feature weighting. When \code{\link{bn_apply}} runs Empirical Bayes residual
#' alignment (\code{gamma}), \code{pop_median} batch variance decreases by
#' construction even if unmeasured batch-confounded biology was removed.
#'
#' \strong{Action coverage} (\code{coverage}; \code{bn_result} from a
#' node-quantile model only). The pass-2 rows of \code{result$actions} decide each
#' cell's final correction. A cell in a (batch, node) whose pass-2 reason code is
#' \code{node_quantile} took the \emph{quantile map}. A cell with another applied
#' pass-2 action (\code{frozen_effect}, \code{estimated_new_batch},
#' \code{node_fallback_global} or \code{node_quantile_tied}, which keeps the node
#' shift for that marker) took the \emph{node shift}. A cell with an abstained
#' pass-2 action (including \code{node_fallback_partial}) is \emph{raw}. Rows of
#' \code{result$actions} count cells per marker, so \code{n_cells} counts
#' cell-marker pairs and \code{share} is the fraction of a batch's pairs with that
#' action. The shares of a batch sum to 1.
#'
#' \strong{Study cells} (\code{study}, \code{study_coverage}). A correction fitted on
#' bridge samples can look good on bridge scores and still squash or ignore study
#' samples; setting every value to the marker median would score well. Study
#' cells are those with a missing reference id. For each corrected arm, study
#' sample, population label (or \code{"all"}) and marker, the function takes the
#' MAD of the corrected values over the MAD of the uncorrected values, and the
#' median corrected minus the median uncorrected. \code{spread_ratio} and
#' \code{shift} are the medians of these over the study samples of a batch. A
#' ratio near 1 means the spread was kept, near 0 means it collapsed, and a shift
#' is in the units of the marker. A sample with an uncorrected MAD of 0 has no
#' ratio and is skipped in the median; the row is \code{NA} when no sample has
#' one. Only finite values count. \code{n_samples} counts the study samples
#' behind the row, with or without a ratio or a finite value. Study cells
#' without a population label are left out; \code{study} is \code{NULL} when
#' none remain. For a \code{bn_result} of a
#' node-quantile model, \code{study_coverage} has the shares of
#' \code{coverage}, counted over study cells only. These are descriptions; no
#' threshold is set.
#'
#' \strong{Holdout} (\code{holdout}). Without it, the correction is scored on the
#' bridge cells it was fitted on, which flatters it. With
#' \code{holdout = <reference ids>}, \code{bn_evaluate()} refits the model without
#' every sample of those reference ids (all batches), with the model's own
#' settings (\code{model$refit}). It applies the refit to those samples as study
#' cells with \code{align = "none"} so held-out bridge samples measure the frozen
#' bridge model without fitting study alignment on the scored cells, and scores
#' them with the same EMD and M1. The refit model is returned as
#' \code{holdout_model}. The fit needs at least one other reference id, so a
#' holdout fails with one bridge donor.
#'
#' @param x The cell table that was corrected, with the model's columns.
#' @param result A \code{bn_result} from \code{\link{bn_apply}}, or a named list of
#'   corrected cell tables with the same rows and columns as \code{x}.
#' @param markers \code{NULL} (default), or marker columns to score. \code{NULL}
#'   means the model's markers for a \code{bn_result}, and the numeric columns of
#'   \code{x} not named in \code{columns} for a list.
#' @param covariates \code{NULL} (default), or columns of \code{x}, constant within
#'   a sample, that enter the variance model next to the batch. Each is treated as
#'   a factor. Without covariates the model is \code{~ batch}. Note that
#'   \code{bn_evaluate()} converts every covariate to a factor for Type II ANOVA,
#'   whereas \code{\link{bn_apply}} treats numeric covariates as linear slopes.
#' @param holdout \code{NULL} (default), or the reference ids to hold out; see
#'   Details. Only with a \code{bn_result}.
#' @param columns \code{\link{bn_columns}} for the columns of \code{x}. Required
#'   when \code{result} is a list. A \code{bn_result} brings its model's columns,
#'   and \code{columns} is ignored.
#' @param seed Seed of the shared SOM of the variance report. Default 473.
#' @param emd_limit Batch pairs with an EMD below this limit, both before and after
#'   the correction, are left out of \code{emd_reduction}. Default 2, the
#'   \code{filter_limit} of \code{cyCombine::evaluate_emd()}.
#' @param donor \code{NULL} (default), or the name of a study-donor column in
#'   \code{x}. When supplied, \code{donor_concordance} reports the median
#'   absolute difference of study-sample marker medians across between-batch
#'   pairs of repeated study donors.
#'
#' @return A \code{bn_evaluation}, a list of tibbles.
#'   \describe{
#'     \item{\code{emd}}{\code{arm}, \code{reference_id}, \code{marker},
#'       \code{batch_1}, \code{batch_2}, \code{emd} (in bins).}
#'     \item{\code{m1}}{\code{arm}, \code{reference_id}, \code{level}
#'       (\code{"reference_id"} or \code{"overall"}; \code{reference_id} is
#'       \code{NA} for the overall row) and \code{m1}.}
#'     \item{\code{cycombine}}{\code{arm}, \code{emd_reduction} and
#'       \code{mad_score}, one row per corrected arm.}
#'     \item{\code{mad}}{\code{arm}, \code{label}, \code{batch}, \code{marker},
#'       \code{uncorrected}, \code{corrected}.}
#'     \item{\code{variance}}{\code{feature_set}, \code{arm}, \code{component},
#'       \code{percent}, \code{delta}. \code{NULL} when there are no study
#'       samples.}
#'     \item{\code{features}}{\code{feature_set}, \code{n_features_total},
#'       \code{n_features_kept}.}
#'     \item{\code{coverage}}{\code{batch}, \code{action}, \code{n_cells},
#'       \code{share}. \code{NULL} unless \code{result} is a \code{bn_result} of a
#'       node-quantile model.}
#'     \item{\code{study}}{\code{arm}, \code{batch}, \code{population},
#'       \code{marker}, \code{spread_ratio}, \code{shift}, \code{n_samples}, one
#'       row per corrected arm, batch, population (\code{"all"} without a
#'       population column) and marker. \code{NULL} when no cell has a missing
#'       reference id, or when no such cell has a population label (study cells
#'       without a label are left out).}
#'     \item{\code{study_coverage}}{\code{batch}, \code{action}, \code{n_cells},
#'       \code{share}, as \code{coverage} but for study cells only. \code{NULL}
#'       unless \code{result} is a \code{bn_result} of a node-quantile model with
#'       study cells. A batch without study cells has \code{n_cells} 0 and
#'       \code{share} \code{NA}.}
#'     \item{\code{donor_concordance}}{With \code{donor} and study cells only:
#'       \code{arm}, \code{marker}, \code{n_donors}, \code{n_pairs},
#'       \code{median_abs_diff} (median absolute difference of study-sample marker
#'       medians across between-batch pairs of repeated study donors). \code{NULL}
#'       otherwise.}
#'     \item{\code{ood}}{For a \code{bn_result} of a node-quantile model with
#'       study cells: \code{batch}, \code{n_cells}, \code{median_dist},
#'       \code{p95_dist} (standardized Euclidean distance of study cells, mapped
#'       through pass 1 and pass 2's global pre-shift into
#'       \code{model$pass2$map}'s coordinate space, to their nearest pass-2 SOM
#'       node). \code{NULL} otherwise.}
#'     \item{\code{tail_extrapolation}}{For a \code{bn_result} with
#'       tail-extrapolation counts: \code{result$tail_extrapolation}
#'       (\code{batch}, \code{marker}, \code{n_tail}, \code{n_valid},
#'       \code{share}). \code{NULL} otherwise.}
#'     \item{\code{holdout}}{With \code{holdout} only: \code{reference_id},
#'       \code{n_cells}, \code{m1_uncorrected}, \code{m1_refit}.}
#'   }
#'   With \code{holdout}, the list also holds \code{holdout_model}, the refit.
#' @references
#' Van Gassen S et al. 2020. CytoNorm: a normalization algorithm for cytometry
#' data. Cytometry A. \doi{10.1002/cyto.a.23904}
#'
#' Pedersen CB et al. 2022. cyCombine allows for robust integration of
#' single-cell cytometry datasets within and across technologies. Nat Commun.
#' \doi{10.1038/s41467-022-29383-5}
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
#' ev <- bn_evaluate(cells, res)
#' ev
#' ev$m1
#' ev$cycombine
#'
#' # Compare tools: a named list of corrected tables with the rows of `cells`.
#' bridge_only <- bn_apply(model, cells, min_batches = 99)$x
#' bn_evaluate(
#'   cells,
#'   list(bridgenorm = res$x, bridge_only = bridge_only),
#'   columns = bn_columns(aliquot = "aliquot")
#' )$m1
#' @seealso \code{\link{bn_apply}} for the result to score,
#'   \code{\link{bn_fit}} for the model, \code{\link{bn_explore}} to try settings,
#'   \code{\link{bridgenorm-autoplot}} to plot the parts.
#' @export
bn_evaluate <- function(
  x,
  result,
  markers = NULL,
  covariates = NULL,
  holdout = NULL,
  columns = NULL,
  seed = 473,
  emd_limit = 2,
  donor = NULL
) {
  .bn_stop_missing(c(x = missing(x), result = missing(result)))
  from_result <- inherits(result, "bn_result")
  if (from_result) {
    cols <- result$model$columns
    if (is.null(cols)) {
      stop("'result' has no column names; refit with bn_fit().", call. = FALSE)
    }
    if (is.null(markers)) {
      markers <- result$model$markers
    }
    arms <- list(uncorrected = x, result$x) |>
      stats::setNames(c("uncorrected", .bn_result_arm))
  } else {
    if (!is.list(result) || is.data.frame(result)) {
      stop(
        "'result' must be a bn_result or a named list of corrected cell tables.",
        call. = FALSE
      )
    }
    if (is.null(columns)) {
      stop(
        "A list 'result' needs columns = bn_columns(...), the columns of 'x'.",
        call. = FALSE
      )
    }
    cols <- .bn_check_columns(columns)
    if (!is.data.frame(x)) {
      stop("'x' must be a data frame with one row per cell.", call. = FALSE)
    }
    arm_names <- names(result)
    if (is.null(arm_names) || anyNA(arm_names) || any(!nzchar(arm_names))) {
      stop("'result' must be a named list: one name per arm.", call. = FALSE)
    }
    if (anyDuplicated(arm_names) > 0) {
      stop("The names of 'result' must be unique.", call. = FALSE)
    }
    if ("uncorrected" %in% arm_names) {
      stop(
        "'uncorrected' is the name of the baseline arm (x); rename that element of 'result'.",
        call. = FALSE
      )
    }
    if (!is.null(holdout)) {
      stop(
        "holdout needs a bn_result: the refit uses the model's settings.",
        call. = FALSE
      )
    }
    if (is.null(markers)) {
      meta <- unlist(cols, use.names = FALSE)
      is_num <- vapply(x, is.numeric, logical(1))
      markers <- setdiff(names(x)[is_num], meta)
      message(
        "bn_evaluate(): no 'markers' given, so every numeric column is scored: ",
        paste(markers, collapse = ", "),
        "."
      )
    }
    arms <- c(list(uncorrected = x), result)
  }
  inp <- .bn_input(x, cols, markers)
  for (nm in names(arms)[-1]) {
    a <- arms[[nm]]
    if (!is.data.frame(a) || nrow(a) != nrow(x)) {
      stop(
        sprintf(
          "Arm '%s' must be a data frame with the same rows as 'x'.",
          nm
        ),
        call. = FALSE
      )
    }
    absent <- setdiff(c(markers, cols$sample), names(a))
    if (length(absent) > 0) {
      stop(
        sprintf(
          "Arm '%s' lacks column(s) of 'x': %s.",
          nm,
          paste(absent, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    if (!identical(as.character(a[[cols$sample]]), inp$sample_ids)) {
      stop(
        sprintf(
          "Arm '%s' must have the same rows as 'x', in the same order (its sample ids differ).",
          nm
        ),
        call. = FALSE
      )
    }
    # EMD drops non-finite values, so an arm that lost cells can look better.
    lost <- sum(!is.finite(as.matrix(as.data.frame(a)[markers])))
    if (lost > 0) {
      warning(
        sprintf(
          "Arm '%s' has %d missing or non-finite marker value(s). The scores leave them out, so do not compare it with the other arms.",
          nm,
          lost
        ),
        call. = FALSE
      )
    }
  }
  if (!is.null(holdout)) {
    holdout <- .bn_check_holdout(holdout, x, cols)
  }
  .bn_check_covariates(covariates, x, cols)
  if (!is.null(donor)) {
    if (!is.character(donor) || length(donor) != 1 || is.na(donor)) {
      stop("'donor' must be one column name of 'x'.", call. = FALSE)
    }
    .bn_check_covariates(donor, x, cols)
  }

  emd <- .bn_bridge_emd(arms, x, cols, markers)
  out <- list(
    emd = emd,
    m1 = .bn_m1_table(emd),
    variance = NULL,
    features = NULL,
    coverage = if (from_result) .bn_coverage(result) else NULL
  )
  cy <- .bn_cycombine_scores(arms, x, cols, markers, emd_limit)
  out$cycombine <- cy$scores
  out$mad <- cy$mad
  vs <- .bn_variance_sets(arms, x, inp, cols, markers, covariates, seed)
  out["variance"] <- list(vs$variance)
  out["features"] <- list(vs$features)
  # Study-cell diagnostics: spread and shift per arm, and where study cells got a map.
  study <- is.na(x[[cols$reference]])
  out["study"] <- list(.bn_study_diagnostics(arms, x, cols, markers, study))
  out["study_coverage"] <- list(
    if (from_result && any(study)) .bn_coverage(result, cells = study) else NULL
  )
  out["donor_concordance"] <- list(
    if (!is.null(donor) && any(study)) {
      .bn_donor_concordance(arms, x, cols, markers, study, donor)
    } else {
      NULL
    }
  )
  out["ood"] <- list(
    if (
      from_result &&
        inherits(result$model, "bn_node_quantile_model") &&
        any(study)
    ) {
      .bn_study_ood(result$model, x, cols, study)
    } else {
      NULL
    }
  )
  out["tail_extrapolation"] <- list(
    if (from_result && !is.null(result$tail_extrapolation)) {
      result$tail_extrapolation
    } else {
      NULL
    }
  )
  if (!is.null(holdout)) {
    refit <- .bn_holdout(x, result$model, holdout, cols, markers)
    out$holdout <- refit$table
    out$holdout_model <- refit$model
  }
  out$arms <- names(arms)
  out$markers <- markers
  out$covariates <- covariates
  structure(out, class = "bn_evaluation")
}

# cyCombine's EMD reduction and MAD score for every corrected arm, on all cells of x.
.bn_cycombine_scores <- function(arms, x, cols, markers, emd_limit) {
  batch <- as.character(x[[cols$batch]])
  label <- if (is.null(cols$population)) {
    rep("all", nrow(x))
  } else {
    as.character(x[[cols$population]])
  }
  keep <- !is.na(label)
  mats <- lapply(arms, function(a) {
    .bn_marker_matrix(a, markers)[keep, , drop = FALSE]
  })
  emd <- lapply(mats, function(m) .bn_emd(m, batch[keep]))
  mad <- lapply(mats, function(m) .bn_mad_table(m, batch[keep], label[keep]))
  corrected <- names(arms)[-1]
  scores <- tibble::tibble(
    arm = corrected,
    emd_reduction = vapply(
      corrected,
      function(a) .bn_emd_reduction(emd[[1]], emd[[a]], emd_limit),
      numeric(1),
      USE.NAMES = FALSE
    ),
    mad_score = vapply(
      corrected,
      function(a) .bn_mad_score(mad[[1]], mad[[a]]),
      numeric(1),
      USE.NAMES = FALSE
    )
  )
  key <- function(d) paste(d$label, d$batch, d$marker, sep = "\r")
  table <- dplyr::bind_rows(
    lapply(corrected, function(a) {
      tibble::tibble(
        arm = a,
        mad[[1]][c("label", "batch", "marker")],
        uncorrected = mad[[1]]$mad,
        corrected = mad[[a]]$mad[match(key(mad[[1]]), key(mad[[a]]))]
      )
    })
  )
  list(scores = scores, mad = table)
}

# Spread ratio and shift of every corrected arm on the study cells (no reference id), per batch, population and marker.
# Each statistic is taken per study sample first, then its median over the samples of the batch; NULL without study cells.
.bn_study_diagnostics <- function(arms, x, cols, markers, study) {
  label <- if (is.null(cols$population)) {
    rep("all", nrow(x))
  } else {
    as.character(x[[cols$population]])
  }
  use <- which(study & !is.na(label))
  if (length(use) == 0) {
    return(NULL)
  }
  sample <- as.character(x[[cols$sample]])
  batch <- as.character(x[[cols$batch]])
  groups <- split(use, paste(sample[use], label[use], sep = "\r"))
  # MAD and median of every marker in every (sample, population) group, for one arm.
  per_group <- function(arm) {
    m <- .bn_marker_matrix(arm, markers)
    rows <- lapply(groups, function(i) {
      v <- m[i, , drop = FALSE]
      tibble::tibble(
        sample = sample[[i[[1]]]],
        batch = batch[[i[[1]]]],
        population = label[[i[[1]]]],
        marker = markers,
        mad = apply(v, 2, \(z) .bn_finite_stat(z, stats::mad)),
        median = apply(v, 2, \(z) .bn_finite_stat(z, stats::median))
      )
    })
    dplyr::bind_rows(rows)
  }
  base <- per_group(arms[[1]])
  key <- c("sample", "batch", "population", "marker")
  corrected <- names(arms)[-1]
  # One table per corrected arm: per-sample ratio and shift against the uncorrected arm, then the batch medians.
  tables <- lapply(corrected, function(a) {
    per_group(arms[[a]]) |>
      dplyr::inner_join(
        base,
        by = key,
        suffix = c("_corrected", "_uncorrected"),
        relationship = "one-to-one"
      ) |>
      dplyr::mutate(
        ratio = dplyr::if_else(
          .data$mad_uncorrected > 0,
          .data$mad_corrected / .data$mad_uncorrected,
          NA_real_
        ),
        change = .data$median_corrected - .data$median_uncorrected
      ) |>
      dplyr::summarise(
        spread_ratio = .bn_median_or_na(.data$ratio),
        shift = .bn_median_or_na(.data$change),
        n_samples = dplyr::n_distinct(.data$sample),
        .by = c("batch", "population", "marker")
      ) |>
      dplyr::mutate(arm = a, .before = 1)
  })
  out <- dplyr::bind_rows(tables)
  # Same order as the markers and batches of x.
  out <- out[
    order(
      match(out$arm, corrected),
      match(out$batch, unique(batch)),
      out$population,
      match(out$marker, markers)
    ),
  ]
  tibble::as_tibble(out)
}

# A statistic of the finite values; NA when there are none.
.bn_finite_stat <- function(z, f) {
  z <- z[is.finite(z)]
  if (length(z) == 0) NA_real_ else f(z)
}

# Median of the non-missing values; NA when all are missing.
.bn_median_or_na <- function(z) {
  if (all(is.na(z))) NA_real_ else stats::median(z, na.rm = TRUE)
}

# Stop unless the holdout ids are reference ids of x.
.bn_check_holdout <- function(holdout, x, cols) {
  if (!is.character(holdout) || length(holdout) == 0 || anyNA(holdout)) {
    stop("'holdout' must be reference ids (strings).", call. = FALSE)
  }
  holdout <- unique(holdout)
  ref <- as.character(x[[cols$reference]])
  known <- unique(ref)
  unknown <- setdiff(holdout, known)
  if (length(unknown) > 0) {
    stop(
      sprintf(
        "holdout has a value that is not a reference id in 'x': %s. Reference ids: %s.",
        paste(unknown, collapse = ", "),
        paste(sort(stats::na.omit(known)), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  n_batches <- tapply(
    as.character(x[[cols$batch]]),
    ref,
    function(b) length(unique(b))
  )
  single <- holdout[n_batches[holdout] < 2]
  if (length(single) > 0) {
    stop(
      sprintf(
        "holdout reference id(s) measured in one batch only, so no batch pair can be scored: %s.",
        paste(single, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (length(setdiff(stats::na.omit(known), holdout)) == 0) {
    stop(
      "holdout removes every reference id, so no bridge is left to fit on. Hold out fewer reference ids.",
      call. = FALSE
    )
  }
  holdout
}

# Stop unless the covariates are columns of x that are constant within a sample.
.bn_check_covariates <- function(covariates, x, cols) {
  if (is.null(covariates)) {
    return(invisible(NULL))
  }
  if (!is.character(covariates) || anyNA(covariates)) {
    stop("'covariates' must be column names of 'x'.", call. = FALSE)
  }
  absent <- setdiff(covariates, names(x))
  if (length(absent) > 0) {
    stop(
      "covariates not in 'x': ",
      paste(absent, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  clash <- intersect(covariates, c(cols$batch, cols$sample, cols$reference))
  if (length(clash) > 0) {
    stop(
      "covariates must not be the batch, sample or reference column: ",
      paste(clash, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  for (v in covariates) {
    n <- tapply(as.character(x[[v]]), x[[cols$sample]], function(u) {
      length(unique(u))
    })
    if (any(n > 1)) {
      stop(
        sprintf(
          "covariate '%s' varies within sample(s): %s.",
          v,
          paste(utils::head(names(n)[n > 1], 5), collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

# In-sample bridge EMD: reference cells only; per arm and reference id, the batches that measure that id.
.bn_bridge_emd <- function(arms, x, cols, markers) {
  ref <- as.character(x[[cols$reference]])
  batch <- as.character(x[[cols$batch]])
  parts <- list()
  for (arm in names(arms)) {
    m <- .bn_marker_matrix(arms[[arm]], markers)
    parts[[arm]] <- .bn_emd_by_reference(m, batch, ref)
  }
  out <- dplyr::bind_rows(parts, .id = "arm")
  if (nrow(out) == 0) {
    stop(
      "No reference id is measured in two or more batches, so there is no bridge EMD.",
      call. = FALSE
    )
  }
  out
}

# EMD of the cells of each reference id between the batches that measure it. Returns reference_id first.
.bn_emd_by_reference <- function(m, batch, ref) {
  rows <- split(which(!is.na(ref)), ref[!is.na(ref)])
  parts <- lapply(rows, function(i) {
    if (length(unique(batch[i])) < 2) {
      return(NULL)
    }
    .bn_emd(m[i, , drop = FALSE], batch[i])
  })
  parts <- parts[!vapply(parts, is.null, logical(1))]
  out <- dplyr::bind_rows(parts, .id = "reference_id")
  if (nrow(out) == 0) {
    return(tibble::tibble(
      reference_id = character(),
      marker = character(),
      batch_1 = character(),
      batch_2 = character(),
      emd = numeric()
    ))
  }
  out
}

# M1 per arm and reference id, then the median over reference ids per arm.
.bn_m1_table <- function(emd) {
  keys <- unique(emd[c("arm", "reference_id")])
  per_ref <- dplyr::bind_cols(
    keys,
    m1 = vapply(
      seq_len(nrow(keys)),
      function(k) {
        i <- emd$arm == keys$arm[[k]] &
          emd$reference_id == keys$reference_id[[k]]
        .bn_m1(emd[i, ])
      },
      numeric(1)
    )
  )
  per_ref$level <- "reference_id"
  arms <- unique(per_ref$arm)
  overall <- tibble::tibble(
    arm = arms,
    reference_id = NA_character_,
    m1 = vapply(
      arms,
      function(a) stats::median(per_ref$m1[per_ref$arm == a], na.rm = TRUE),
      numeric(1)
    ),
    level = "overall"
  )
  dplyr::bind_rows(per_ref, overall)[c("arm", "reference_id", "level", "m1")]
}

# Share of a batch's cell-marker pairs by the final action of the pass-2 rows; NULL for a model without passes.
# With a logical `cells` (one per row of the corrected table), the pairs are those of the flagged cells, counted
# from their final nodes in result$nodes; cells without a node are left out, as in the action rows.
.bn_coverage <- function(result, cells = NULL) {
  a <- result$actions
  if (!"pass" %in% names(a)) {
    return(NULL)
  }
  a <- a[a$pass == 2L, , drop = FALSE]
  if (!is.null(cells)) {
    a <- .bn_actions_for_cells(a, result, cells)
  }
  a$final <- dplyr::case_when(
    a$reason_code == "node_quantile" ~ "quantile map",
    a$action == "apply" ~ "node shift",
    .default = "raw"
  )
  levels <- c("quantile map", "node shift", "raw")
  out <- a |>
    dplyr::summarise(
      n_cells = sum(.data$n_cells),
      .by = c("batch", "final")
    ) |>
    .bn_complete_actions(levels)
  out <- out[order(out$batch, match(out$action, levels)), ]
  total <- stats::ave(out$n_cells, out$batch, FUN = sum)
  # A batch with no pairs has no shares: NA, not 0/0.
  out$share <- ifelse(total > 0, out$n_cells / total, NA_real_)
  tibble::as_tibble(out[c("batch", "action", "n_cells", "share")])
}

# The pass-2 action rows with n_cells recounted for the flagged cells only: one pair per cell and marker.
.bn_actions_for_cells <- function(a, result, cells) {
  cols <- result$model$columns
  seen <- tibble::tibble(
    batch = as.character(result$x[[cols$batch]])[cells],
    node = result$nodes[cells]
  ) |>
    dplyr::filter(!is.na(.data$node)) |>
    dplyr::count(.data$batch, .data$node, name = "n_study")
  a$n_cells <- NULL
  a |>
    dplyr::left_join(
      seen,
      by = c("batch", "node"),
      relationship = "many-to-one"
    ) |>
    dplyr::mutate(n_cells = dplyr::coalesce(.data$n_study, 0L)) |>
    dplyr::select(-"n_study")
}

# Every batch gets all three actions; absent ones have 0 cells. Base R, so tidyr stays out of Imports.
.bn_complete_actions <- function(counts, levels) {
  grid <- expand.grid(
    batch = unique(counts$batch),
    action = levels,
    stringsAsFactors = FALSE
  )
  m <- match(
    paste(grid$batch, grid$action, sep = "\r"),
    paste(counts$batch, counts$final, sep = "\r")
  )
  grid$n_cells <- ifelse(is.na(m), 0L, counts$n_cells[m])
  grid
}

# Refit without the held-out reference ids, apply to those samples as study cells and score them.
.bn_holdout <- function(x, model, holdout, cols, markers) {
  fit <- model$refit
  if (is.null(fit)) {
    stop(
      "The model does not store its fit arguments; refit with bn_fit() to use holdout.",
      call. = FALSE
    )
  }
  ref <- as.character(x[[cols$reference]])
  held <- ref %in% holdout
  refit <- bn_fit(
    x[!held, , drop = FALSE],
    markers = model$markers,
    anchor = model$anchor,
    transform = model$transform,
    cluster_markers = fit$cluster_markers,
    grid = fit$grid,
    seed = fit$seed,
    columns = model$columns,
    control = fit$control
  )
  held_cells <- x[held, , drop = FALSE]
  held_cells[[cols$reference]] <- NA_character_
  applied <- suppressMessages(bn_apply(refit, held_cells, align = "none"))
  corrected <- applied$x
  raw <- tapply(
    applied$actions$action == "abstain",
    applied$actions$batch,
    all
  )
  if (any(raw)) {
    warning(
      "holdout: the refit left batch(es) ",
      paste(names(raw)[raw], collapse = ", "),
      " uncorrected, because no bridge is left there. m1_refit includes their raw cells.",
      call. = FALSE
    )
  }
  held_ref <- ref[held]
  batch <- as.character(held_cells[[cols$batch]])
  emd <- dplyr::bind_rows(
    uncorrected = .bn_emd_by_reference(
      .bn_marker_matrix(held_cells, markers),
      batch,
      held_ref
    ),
    refit = .bn_emd_by_reference(
      .bn_marker_matrix(corrected, markers),
      batch,
      held_ref
    ),
    .id = "arm"
  )
  m1 <- .bn_m1_table(emd)
  m1 <- m1[m1$level == "reference_id", ]
  table <- tibble::tibble(
    reference_id = holdout,
    n_cells = as.integer(table(factor(held_ref, levels = holdout))),
    m1_uncorrected = m1$m1[
      match(paste("uncorrected", holdout), paste(m1$arm, m1$reference_id))
    ],
    m1_refit = m1$m1[match(
      paste("refit", holdout),
      paste(m1$arm, m1$reference_id)
    )]
  )
  list(table = table, model = refit)
}

#' @export
print.bn_evaluation <- function(x, ...) {
  cat(
    "<bn_evaluation>",
    length(x$arms),
    "arm(s):",
    paste(x$arms, collapse = ", "),
    "|",
    length(x$markers),
    "marker(s)\n"
  )
  cat(
    "\nBridge M1 (bins; median over markers of the worst batch pair), median over reference ids:\n"
  )
  print(x$m1[x$m1$level == "overall", c("arm", "m1")], ...)
  cat(
    "\ncyCombine scores (all cells; EMD reduction: higher is better, MAD score: change in spread):\n"
  )
  print(x$cycombine, ...)
  if (!is.null(x$variance)) {
    cat("\nBatch variance (percent of variance, feature set pop_median):\n")
    v <- x$variance[x$variance$feature_set == "pop_median", ]
    print(
      .bn_wide(v[c("arm", "component", "percent")]),
      ...
    )
  }
  if (!is.null(x$coverage)) {
    cat("\nAction coverage (share of cell-marker pairs per batch):\n")
    print(
      .bn_wide(
        x$coverage[c("batch", "action", "share")],
        id = "batch",
        names = "action",
        values = "share"
      ),
      ...
    )
  }
  if (!is.null(x$study)) {
    cat(
      "\nStudy cells (spread_ratio: corrected over uncorrected MAD, range over batches and markers; raw: share of study cell-marker pairs left raw, pooled over batches):\n"
    )
    print(.bn_study_summary(x), ...)
  }
  if (!is.null(x$holdout)) {
    cat("\nHoldout (M1 of the held-out reference ids):\n")
    print(x$holdout, ...)
  }
  invisible(x)
}

# The arm name of a bn_result in bn_evaluate().
.bn_result_arm <- "bridgenorm"

# Per arm: range of spread_ratio over the study rows, and the share of study pairs left raw (NA without a node-quantile model).
.bn_study_summary <- function(x) {
  arms <- unique(x$study$arm)
  ranges <- vapply(
    arms,
    function(a) {
      r <- x$study$spread_ratio[x$study$arm == a]
      if (all(is.na(r))) c(NA_real_, NA_real_) else range(r, na.rm = TRUE)
    },
    numeric(2)
  )
  raw <- x$study_coverage
  tibble::tibble(
    arm = arms,
    spread_min = ranges[1, ],
    spread_max = ranges[2, ],
    raw = if (is.null(raw)) {
      rep(NA_real_, length(arms))
    } else {
      # Pooled over batches: raw pairs over all study pairs; NA when there are none.
      total <- sum(raw$n_cells)
      pooled <- if (total > 0) {
        sum(raw$n_cells[raw$action == "raw"]) / total
      } else {
        NA_real_
      }
      ifelse(arms == .bn_result_arm, pooled, NA_real_)
    }
  )
}

# One row per id, one column per name: a small base-R pivot for printing.
.bn_wide <- function(
  d,
  id = "arm",
  names = "component",
  values = "percent"
) {
  ids <- unique(d[[id]])
  cols <- unique(d[[names]])
  m <- vapply(
    cols,
    function(cn) {
      d[[values]][match(paste(ids, cn), paste(d[[id]], d[[names]]))]
    },
    numeric(length(ids))
  )
  out <- tibble::tibble(ids)
  names(out) <- id
  dplyr::bind_cols(
    out,
    tibble::as_tibble(matrix(
      m,
      nrow = length(ids),
      dimnames = list(NULL, cols)
    ))
  )
}

# Repeat-donor study concordance: median absolute difference across between-batch pairs of the same study donor.
.bn_donor_concordance <- function(arms, x, cols, markers, study, donor) {
  if (
    !is.character(donor) ||
      length(donor) != 1 ||
      is.na(donor) ||
      !(donor %in% names(x))
  ) {
    stop("'donor' must be the name of a column in 'x'.", call. = FALSE)
  }
  idx <- which(study & !is.na(x[[donor]]))
  if (length(idx) == 0) {
    return(NULL)
  }
  samp <- as.character(x[[cols$sample]][idx])
  batch <- as.character(x[[cols$batch]][idx])
  don <- as.character(x[[donor]][idx])
  meta <- unique(data.frame(
    sample = samp,
    batch = batch,
    donor = don,
    stringsAsFactors = FALSE
  ))
  n_b <- tapply(meta$batch, meta$donor, function(b) length(unique(b)))
  rep_donors <- names(n_b)[n_b >= 2]
  if (length(rep_donors) == 0) {
    return(NULL)
  }
  rows_out <- list()
  for (nm in names(arms)) {
    mat <- .bn_marker_matrix(arms[[nm]], markers)[idx, , drop = FALSE]
    by_s <- split(seq_along(idx), samp)
    meds <- vapply(
      by_s,
      function(ii) {
        apply(mat[ii, , drop = FALSE], 2, stats::median, na.rm = TRUE)
      },
      numeric(length(markers))
    )
    meds <- if (length(markers) == 1) {
      matrix(meds, nrow = 1, dimnames = list(markers, names(by_s)))
    } else {
      meds
    }
    for (mk in markers) {
      diffs <- numeric(0)
      for (d_id in rep_donors) {
        dm <- meta[meta$donor == d_id, , drop = FALSE]
        ub <- unique(dm$batch)
        vals <- vapply(
          ub,
          function(b) mean(meds[mk, dm$sample[dm$batch == b]], na.rm = TRUE),
          numeric(1)
        )
        vals <- vals[is.finite(vals)]
        if (length(vals) >= 2) {
          cb <- utils::combn(vals, 2)
          diffs <- c(diffs, abs(cb[1, ] - cb[2, ]))
        }
      }
      rows_out[[length(rows_out) + 1L]] <- tibble::tibble(
        arm = nm,
        marker = mk,
        n_donors = length(rep_donors),
        n_pairs = length(diffs),
        median_abs_diff = if (length(diffs) > 0) {
          stats::median(diffs)
        } else {
          NA_real_
        }
      )
    }
  }
  dplyr::bind_rows(rows_out)
}

# Standardized Euclidean distance of study cells to their nearest pass-2 SOM node (per batch quantiles).
.bn_study_ood <- function(model, x, cols, study, chunk = 50000L) {
  idx <- which(study)
  if (length(idx) == 0) {
    return(NULL)
  }
  map <- model$pass2$map
  cm <- colnames(map$nodes)
  if (is.null(cm) || !all(model$markers %in% names(x))) {
    return(NULL)
  }
  x_st <- x[idx, , drop = FALSE]
  inp_st <- .bn_input(x_st, cols, model$markers, fitted = TRUE)
  mat <- .bn_with_digest_memory({
    r1 <- .bn_apply(
      model$pass1,
      x_st,
      inp_st$samples,
      inp_st$population,
      model$transform,
      "abstain",
      sample_ids = inp_st$sample_ids
    )
    .bn_node_mapping_data(
      model$pass2$global_paired,
      r1$x,
      inp_st$samples,
      inp_st$population,
      cm,
      model$transform,
      inp_st$sample_ids
    )$x
  })
  batch <- as.character(x[[cols$batch]][idx])
  node_sq <- rowSums(map$nodes^2)
  dists <- numeric(length(idx))
  for (start in seq(1L, length(idx), by = chunk)) {
    ii <- start:min(start + chunk - 1L, length(idx))
    z <- sweep(
      sweep(mat[ii, , drop = FALSE], 2, map$centre, "-"),
      2,
      map$scale,
      "/"
    )
    d2 <- outer(rowSums(z^2), node_sq, "+") - 2 * tcrossprod(z, map$nodes)
    d2[d2 < 0] <- 0
    dists[ii] <- sqrt(apply(d2, 1, min))
  }
  batches <- sort(unique(batch), method = "radix")
  dplyr::bind_rows(lapply(batches, function(b) {
    db <- dists[batch == b]
    tibble::tibble(
      batch = b,
      n_cells = length(db),
      median_dist = stats::median(db, na.rm = TRUE),
      p95_dist = unname(stats::quantile(
        db,
        probs = 0.95,
        names = FALSE,
        na.rm = TRUE
      ))
    )
  }))
}
