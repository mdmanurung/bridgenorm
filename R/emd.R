# Earth mover's distance between batches, in bins of 0.1, and the M1 summary. Internal.
#
# The definition reproduces cyCombine::compute_emd(binSize = 0.1) with one label: bins span
# floor(min) - bin to ceiling(max) + bin over every marker of the cells compared; each batch's cells are binned per
# marker with graphics::hist's rule; the distance of two batches is the sum over bins of the absolute difference of
# the cumulative bin masses, so it is in bins, not in data units.

# Counts per bin of (b_i, b_i+1], first bin closed on the left; the fuzz of graphics::hist keeps values that sit on a
# break (up to rounding) in the bin hist puts them in.
.bn_bin_counts <- function(x, breaks) {
  x <- x[is.finite(x)]
  fuzz <- 1e-7 * stats::median(diff(breaks))
  fuzzy <- breaks + c(-fuzz, rep(fuzz, length(breaks) - 1))
  idx <- findInterval(x, fuzzy, left.open = TRUE)
  tabulate(idx[idx >= 1 & idx < length(breaks)], nbins = length(breaks) - 1)
}

# EMD between every pair of batches, per marker. `x` is a cells x markers matrix and `batch` the batch of each row.
# `batches` lists the batches to compare (default: those in `batch`); a batch without cells gives NA.
# Returns marker, batch_1, batch_2 (batch_1 sorts before batch_2) and emd.
.bn_emd <- function(
  x,
  batch,
  batches = NULL,
  bin_size = 0.1
) {
  batch <- as.character(batch)
  if (is.null(batches)) {
    batches <- batch
  }
  batches <- sort(unique(as.character(batches)), method = "radix")
  lower <- floor(min(x, na.rm = TRUE)) - bin_size
  upper <- ceiling(max(x, na.rm = TRUE)) + bin_size
  breaks <- seq(lower, upper, by = bin_size)
  pairs <- utils::combn(batches, 2, simplify = FALSE)
  rows <- lapply(colnames(x), function(marker) {
    mass <- lapply(batches, function(b) {
      v <- x[batch == b, marker]
      n <- sum(is.finite(v))
      if (n == 0) {
        return(NULL)
      }
      cumsum(.bn_bin_counts(v, breaks) / n)
    })
    names(mass) <- batches
    tibble::tibble(
      marker = marker,
      batch_1 = vapply(pairs, `[[`, "", 1),
      batch_2 = vapply(pairs, `[[`, "", 2),
      emd = vapply(
        pairs,
        function(p) {
          a <- mass[[p[[1]]]]
          b <- mass[[p[[2]]]]
          if (is.null(a) || is.null(b)) NA_real_ else sum(abs(a - b))
        },
        numeric(1)
      )
    )
  })
  dplyr::bind_rows(rows)
}

# M1: the median over markers of the largest EMD over batch pairs. A marker with no finite EMD is left out.
.bn_m1 <- function(emd) {
  worst <- tapply(emd$emd, emd$marker, function(v) {
    if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
  })
  if (all(is.na(worst))) {
    return(NA_real_)
  }
  stats::median(worst, na.rm = TRUE)
}

# EMD reduction of cyCombine::evaluate_emd(): sum(uncorrected - corrected) / sum(uncorrected) over batch pairs x
# markers, after dropping the pairs whose EMD is below `limit` both before and after. Unrounded.
.bn_emd_reduction <- function(uncorrected, corrected, limit = 2) {
  key <- function(d) paste(d$marker, d$batch_1, d$batch_2, sep = "\r")
  m <- match(key(uncorrected), key(corrected))
  unc <- uncorrected$emd
  cor <- corrected$emd[m]
  ok <- !is.na(unc) & !is.na(cor)
  unc <- unc[ok]
  cor <- cor[ok]
  keep <- !(cor < limit & unc < limit)
  # Nothing left to reduce (every pair below `limit` before and after, or no uncorrected distance): NA, not NaN.
  if (!any(keep) || sum(unc[keep]) == 0) {
    message(sprintf(
      "EMD reduction is NA: no batch pair has an EMD of %s or more before or after correction.",
      limit
    ))
    return(NA_real_)
  }
  sum(unc[keep] - cor[keep]) / sum(unc[keep])
}

# MAD (stats::mad) per label, batch and marker, as cyCombine::compute_mad(); `label` has one value per row.
.bn_mad_table <- function(x, batch, label) {
  batch <- as.character(batch)
  label <- as.character(label)
  groups <- split(
    seq_along(batch),
    list(label = label, batch = batch),
    drop = TRUE,
    sep = "\r"
  )
  rows <- lapply(names(groups), function(g) {
    i <- groups[[g]]
    parts <- strsplit(g, "\r", fixed = TRUE)[[1]]
    tibble::tibble(
      label = parts[[1]],
      batch = parts[[2]],
      marker = colnames(x),
      mad = unname(apply(x[i, , drop = FALSE], 2, stats::mad))
    )
  })
  dplyr::bind_rows(rows)
}

# MAD score of cyCombine::evaluate_mad() (no filter): the median over label x batch x marker of the absolute change.
.bn_mad_score <- function(uncorrected, corrected) {
  key <- function(d) paste(d$label, d$batch, d$marker, sep = "\r")
  cor <- corrected$mad[match(key(uncorrected), key(corrected))]
  stats::median(abs(uncorrected$mad - cor), na.rm = TRUE)
}
