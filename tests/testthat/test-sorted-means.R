test_that("bn_sorted_means matches R mean(sort(v)) on small and radix-sorted (>= 1024) groups", {
  set.seed(42)
  n <- 1600L
  x <- cbind(
    a = c(rnorm(n - 4L, mean = 0, sd = 5), -0.0, 0.0, NA_real_, NaN),
    b = c(
      rep(c(-1e6, 0, 1e6, 3.14159), length.out = n - 2L),
      NA_real_,
      -3.14159
    )
  )
  groups <- list(
    small = 1:50,
    radix = seq_len(n),
    all_na = c(n - 1L, n)
  )
  got <- bridgenorm:::bn_sorted_means(x, groups)
  expect_equal(dim(got), c(3L, 2L))

  for (g in seq_along(groups)) {
    idx <- groups[[g]]
    for (j in seq_len(ncol(x))) {
      v <- x[idx, j]
      v <- v[!is.na(v)]
      if (length(v) == 0L) {
        expect_true(is.nan(got[g, j]))
      } else {
        expect_equal(got[g, j], mean(sort(v)), tolerance = 1e-12)
      }
    }
  }
})

test_that("bn_sorted_means rejects out-of-bounds and NA row indices", {
  x <- matrix(as.numeric(1:6), nrow = 3L, ncol = 2L)
  expect_error(bridgenorm:::bn_sorted_means(x, list(0L)), "out of bounds")
  expect_error(bridgenorm:::bn_sorted_means(x, list(4L)), "out of bounds")
  expect_error(
    bridgenorm:::bn_sorted_means(x, list(NA_integer_)),
    "out of bounds"
  )
})
