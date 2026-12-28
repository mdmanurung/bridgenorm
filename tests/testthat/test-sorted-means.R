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

test_that("bn_sorted_means handles 0-row, 1-row, and +/-Inf inputs on small and radix paths", {
  # 0-row matrix with empty group
  x0 <- matrix(numeric(0), nrow = 0L, ncol = 2L)
  got0 <- bridgenorm:::bn_sorted_means(x0, list(integer(0)))
  expect_equal(dim(got0), c(1L, 2L))
  expect_true(all(is.nan(got0)))

  # 0-group list on non-empty matrix
  x1 <- matrix(c(3.5, -2.25), nrow = 1L, ncol = 2L)
  got_empty_g <- bridgenorm:::bn_sorted_means(x1, list())
  expect_equal(dim(got_empty_g), c(0L, 2L))

  # 1-row matrix
  got1 <- bridgenorm:::bn_sorted_means(x1, list(1L))
  expect_equal(got1, matrix(c(3.5, -2.25), nrow = 1L, ncol = 2L))

  # +/-Inf on small (< 1024) and radix (>= 1024) groups
  n_big <- 1100L
  x_inf <- cbind(
    pos = c(rep(1.0, n_big - 1L), Inf),
    neg = c(-Inf, rep(2.0, n_big - 1L)),
    both = c(-Inf, rep(0.0, n_big - 2L), Inf)
  )
  got_inf <- bridgenorm:::bn_sorted_means(
    x_inf,
    list(small = c(1L, 2L, n_big), radix = seq_len(n_big))
  )
  expect_equal(got_inf[1, 1], Inf)
  expect_equal(got_inf[2, 1], Inf)
  expect_equal(got_inf[1, 2], -Inf)
  expect_equal(got_inf[2, 2], -Inf)
  expect_true(is.nan(got_inf[1, 3]))
  expect_true(is.nan(got_inf[2, 3]))
})
