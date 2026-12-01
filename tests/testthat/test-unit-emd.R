# The internal EMD in bin units: worked by hand, then against cyCombine::compute_emd (fixture).

test_that("two point masses one bin apart are 1 bin apart", {
  # 0.05 sits in the bin (0, 0.1] and 0.15 in (0.1, 0.2]; every mass is 1, so the cumulative sums differ by 1 once.
  x <- matrix(c(0.05, 0.05, 0.15, 0.15), ncol = 1, dimnames = list(NULL, "m"))
  out <- .bn_emd(x, c("A", "A", "B", "B"))
  expect_equal(out$emd, 1, tolerance = 1e-12)
  expect_equal(out$batch_1, "A")
  expect_equal(out$batch_2, "B")
  expect_equal(out$marker, "m")
})

test_that("masses three bins apart give 3, and identical batches give 0", {
  x <- matrix(c(0.05, 0.35, 0.05), ncol = 1, dimnames = list(NULL, "m"))
  expect_equal(.bn_emd(x, c("A", "B", "C"))$emd, c(3, 0, 3), tolerance = 1e-12)
})

test_that("a half-and-half batch is half the distance", {
  # A: all mass in the bin of 0.05. B: half there, half in the bin of 0.25, two bins on. Half a unit of mass moves two bins: 1.
  x <- matrix(c(0.05, 0.05, 0.05, 0.25), ncol = 1, dimnames = list(NULL, "m"))
  out <- .bn_emd(x, c("A", "A", "B", "B"))
  expect_equal(out$emd, 1, tolerance = 1e-12)
})

test_that("a batch with no cells gives NA", {
  x <- matrix(c(0.05, 0.15), ncol = 1, dimnames = list(NULL, "m"))
  out <- .bn_emd(x, c("A", "B"), batches = c("A", "B", "C"))
  expect_equal(nrow(out), 3 * 1)
  expect_true(all(is.na(out$emd[out$batch_2 == "C"])))
  expect_equal(out$emd[out$batch_2 == "B"], 1, tolerance = 1e-12)
})

test_that("the bins follow graphics::hist, right-closed with the lowest value included", {
  # 0.1 is the right edge of the first bin (0, 0.1]; with the fuzz hist applies it stays there.
  x <- c(0.1, 0.2, 0.3, 1.0)
  breaks <- seq(-0.1, 1.1, by = 0.1)
  want <- graphics::hist(x, breaks = breaks, plot = FALSE)$counts
  expect_identical(.bn_bin_counts(x, breaks), want)
  y <- c(-0.1, 0, 0.1, 1.1)
  expect_identical(
    .bn_bin_counts(y, breaks),
    graphics::hist(y, breaks = breaks, plot = FALSE)$counts
  )
})

test_that("the internal EMD matches cyCombine::compute_emd", {
  fx <- readRDS(test_path("fixtures", "emd_cycombine.rds"))
  expect_true(is.character(fx$cycombine_version))
  got <- .bn_emd(as.matrix(fx$cells[fx$markers]), fx$cells$batch)
  both <- merge(
    as.data.frame(got),
    as.data.frame(fx$emd),
    by = c("marker", "batch_1", "batch_2"),
    suffixes = c("_got", "_want")
  )
  expect_equal(nrow(both), nrow(fx$emd))
  # The independent double-precision restatement from graphics::hist: equal to 1e-8.
  expect_equal(both$emd_got, both$emd_exact, tolerance = 1e-8)
  # cyCombine goes through emdist, which computes in single precision: equal to its rounding noise (about 1e-6).
  expect_lt(max(abs(both$emd_got - both$emd_want)), 5e-6)
})

test_that("M1 is the median over markers of the worst batch pair", {
  emd <- data.frame(
    marker = rep(c("a", "b", "c"), each = 3),
    batch_1 = rep(c("x", "x", "y"), 3),
    batch_2 = rep(c("y", "z", "z"), 3),
    emd = c(1, 5, 2, 4, 1, 1, 9, 9, 0)
  )
  # worst per marker: 5, 4, 9; median 5
  expect_equal(.bn_m1(emd), 5)
  emd$emd[1:3] <- NA
  # a is all NA and drops: worst 4 and 9, median 6.5
  expect_equal(.bn_m1(emd), 6.5)
})
