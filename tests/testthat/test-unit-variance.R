# The internal batch-variance table: a hand-computed toy, then BatchVaria's anova engine (fixture).

# Two batches x two timepoints x two samples each, two features. Sums of squares worked by hand:
# feature 1: values 1,3 | 5,7 | 2,4 | 10,12 (batch1/t1, batch1/t2, batch2/t1, batch2/t2).
#   grand mean 5.5, TSS 106; batch means 4 and 7, SS_batch 18; time means 2.5 and 8.5, SS_time 72;
#   the design is balanced, so shared 0 and residual 106 - 18 - 72 = 16 (interaction 8 + pure error 8).
# feature 2: values 0,2 | 0,2 | 4,6 | 4,6: TSS 40, SS_batch 32, SS_time 0, residual 8.
toy_variance <- function() {
  data <- data.frame(
    batch = rep(c("b1", "b1", "b2", "b2"), each = 2),
    timepoint = rep(c("t1", "t2", "t1", "t2"), each = 2)
  )
  # columns in the order of `data`: b1/t1 (x2), b1/t2 (x2), b2/t1 (x2), b2/t2 (x2)
  mat <- rbind(
    f1 = c(1, 3, 5, 7, 2, 4, 10, 12),
    f2 = c(0, 2, 0, 2, 4, 6, 4, 6)
  )
  colnames(mat) <- paste0("s", 1:8)
  rownames(data) <- colnames(mat)
  list(mat = mat, data = data)
}

test_that("the variance table equals the hand-computed Type II fractions", {
  v <- toy_variance()
  got <- .bn_variance(v$mat, v$data)
  want <- c(
    batch = 100 * (18 / 106 + 32 / 40) / 2,
    timepoint = 100 * (72 / 106 + 0) / 2,
    shared = 0,
    residual = 100 * (16 / 106 + 8 / 40) / 2
  )
  expect_identical(got$component, names(want))
  expect_equal(got$percent, unname(want), tolerance = 1e-10)
  expect_equal(sum(got$percent), 100, tolerance = 1e-10)
  expect_identical(attr(got, "n_features"), 2L)
})

test_that("shuffling the sample order does not change the table", {
  v <- toy_variance()
  ord <- c(7, 2, 5, 1, 8, 3, 6, 4)
  a <- .bn_variance(v$mat, v$data)
  b <- .bn_variance(v$mat[, ord], v$data[ord, , drop = FALSE])
  expect_equal(a$percent, b$percent, tolerance = 1e-10)
})

test_that("a feature with no variance is left out of the mean", {
  v <- toy_variance()
  v$mat <- rbind(v$mat, flat = rep(3, 8))
  got <- .bn_variance(v$mat, v$data)
  expect_identical(attr(got, "n_features"), 2L)
  expect_equal(
    got$percent[got$component == "batch"],
    100 * (18 / 106 + 0.8) / 2
  )
})

test_that("an unbalanced design puts the overlap in shared", {
  # batch and timepoint overlap here: Type II SS of each term is its drop in RSS given the other, so
  # shared = TSS - SS_batch - SS_time - RSS_full is not 0. Values worked with lm(): see the fixture for the engine check.
  data <- data.frame(
    batch = c("b1", "b1", "b1", "b2", "b2", "b2"),
    timepoint = c("t1", "t1", "t2", "t1", "t2", "t2")
  )
  mat <- matrix(
    c(1, 2, 6, 3, 9, 10),
    nrow = 1,
    dimnames = list("f", paste0("s", 1:6))
  )
  rownames(data) <- colnames(mat)
  got <- .bn_variance(mat, data)
  y <- mat[1, ]
  rss <- function(f) {
    sum(stats::residuals(stats::lm(f, data = cbind(y = y, data)))^2)
  }
  tss <- rss(y ~ 1)
  ss_b <- rss(y ~ timepoint) - rss(y ~ batch + timepoint)
  ss_t <- rss(y ~ batch) - rss(y ~ batch + timepoint)
  res <- rss(y ~ batch + timepoint)
  expect_equal(
    got$percent,
    100 * c(ss_b, ss_t, tss - ss_b - ss_t - res, res) / tss,
    tolerance = 1e-10
  )
  expect_gt(got$percent[got$component == "shared"], 0)
})

test_that("the variance table matches BatchVaria's anova engine to 1e-8", {
  fx <- readRDS(test_path("fixtures", "variance_batchvaria.rds"))
  expect_true(is.character(fx$batchvaria_version))
  got <- .bn_variance(fx$mat, fx$data)
  want <- fx$percent
  expect_identical(got$component, want$component)
  expect_equal(got$percent, want$percent, tolerance = 1e-8)
  # varianceTable() rounds to two digits.
  expect_equal(round(got$percent, 2), fx$percent_rounded$percent)
})
