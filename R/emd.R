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
