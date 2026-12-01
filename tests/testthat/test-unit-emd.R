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

test_that("the EMD reduction is worked by hand", {
  unc <- data.frame(
    marker = "m",
    batch_1 = c("a", "a", "b"),
    batch_2 = c("b", "c", "c"),
    emd = c(10, 1, 4)
  )
  cor <- unc
  cor$emd <- c(2, 1.5, 4)
  # Pair a/c is below 2 before and after: dropped. Left: reductions 8 and 0 of 14: 8 / 14.
  expect_equal(.bn_emd_reduction(unc, cor, limit = 2), 8 / 14)
  # Without the filter: (8 - 0.5 + 0) / 15.
  expect_equal(.bn_emd_reduction(unc, cor, limit = 0), 7.5 / 15)
})

test_that("the MAD score is the median absolute change of the MAD", {
  # One label, two batches, one marker. MAD of 1,2,3,4,5 is 1.4826 * 1; of 10,20,30,40,50 it is 14.826.
  m <- matrix(
    c(1:5, 10 * (1:5), 1:5, 1:5),
    ncol = 1,
    dimnames = list(NULL, "m")
  )
  batch <- rep(c("a", "b"), each = 10)
  label <- rep("all", 20)
  unc <- .bn_mad_table(m, batch, label)
  m2 <- m
  m2[6:10] <- m2[6:10] / 10
  cor <- .bn_mad_table(m2, batch, label)
  # batch a: cells 1:5 and 6:10 together; hand value instead from stats::mad on the pooled cells.
  expect_equal(unc$mad[unc$batch == "b"], stats::mad(c(1:5, 1:5)))
  expect_equal(
    .bn_mad_score(unc, cor),
    abs(stats::mad(c(1:5, 10 * (1:5))) - stats::mad(c(1:5, 1:5))) / 2
  )
})

test_that("the EMD reduction and MAD score match cyCombine's evaluate_emd and evaluate_mad", {
  fx <- readRDS(test_path("fixtures", "cycombine_scores.rds"))
  expect_true(is.character(fx$cycombine_version))
  mk <- fx$markers
  # cyCombine arranges by id; the fixture is already in id order.
  one <- function(d) as.matrix(d[mk])
  e_unc <- .bn_emd(one(fx$uncorrected), fx$uncorrected$batch)
  e_cor <- .bn_emd(one(fx$corrected), fx$corrected$batch)
  got <- .bn_emd_reduction(e_unc, e_cor, limit = 2)
  # cyCombine returns the value rounded to 2 digits; the pair table carries its single-precision EMD.
  expect_equal(round(got, 2), fx$emd$reduction)
  ref <- fx$emd$emd
  want <- sum(ref$Reduction[!(ref$Corrected < 2 & ref$Uncorrected < 2)]) /
    sum(ref$Uncorrected[!(ref$Corrected < 2 & ref$Uncorrected < 2)])
  expect_equal(got, want, tolerance = 1e-5)
  # Pair by pair, the corrected and uncorrected EMD equal cyCombine's.
  j <- merge(e_unc, ref, by = c("marker", "batch_1", "batch_2"))
  expect_equal(j$emd, j$Uncorrected, tolerance = 1e-5)

  m_unc <- .bn_mad_table(
    one(fx$uncorrected),
    fx$uncorrected$batch,
    fx$uncorrected$label
  )
  m_cor <- .bn_mad_table(
    one(fx$corrected),
    fx$corrected$batch,
    fx$corrected$label
  )
  expect_equal(round(.bn_mad_score(m_unc, m_cor), 2), fx$mad$score)
  nm <- paste(m_unc$label, m_unc$batch, m_unc$marker, sep = ".")
  expect_equal(
    m_unc$mad,
    unname(fx$mad$mad$Uncorrected[match(nm, fx$mad$mad$Name)]),
    tolerance = 1e-12
  )
})

test_that("the EMD reduction is NA with a message when every pair is below the limit", {
  unc <- data.frame(marker = "m", batch_1 = "a", batch_2 = "b", emd = 1)
  cor <- unc
  cor$emd <- 0.5
  expect_message(
    got <- .bn_emd_reduction(unc, cor, limit = 2),
    "EMD reduction is NA"
  )
  expect_identical(got, NA_real_)
})
