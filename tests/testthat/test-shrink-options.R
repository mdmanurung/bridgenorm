# Shrinkage options of bn_fit(): shrink_target.

test_that("the defaults are shrink_target = \"value\" and shrink_k = 1000, and are recorded", {
  d <- guard_sim()
  base <- guard_fit(d)
  same <- guard_fit(
    d,
    shrink_k = 1000,
    shrink_target = "value"
  )
  expect_identical(base$settings$shrink_target, "value")
  expect_identical(base$settings$shrink_k, 1000)
  expect_identical(same$digest, base$digest)
  expect_identical(same$quantiles, base$quantiles)
})

test_that("the value target gives finite, monotone tables for anchor and virtual targets", {
  d <- guard_sim()
  for (target in c("anchor", "virtual")) {
    m <- guard_fit(
      d,
      target = target,
      shrink_k = 1e6,
      shrink_target = "value"
    )
    for (q in m$quantiles) {
      expect_true(all(is.finite(q)))
      expect_false(any(apply(q, 2, is.unsorted)))
    }
    out <- apply_cells(m, d$x, d$samples, rep("T", nrow(d$x)))$x
    expect_true(all(is.finite(out$M)))
  }
})

test_that("the value target of a pure scale map is that scale map", {
  probs <- seq(0.1, 0.9, length.out = 9)
  target <- cbind(M = qnorm(probs, 2, 0.5))
  batch <- 0.3 + 1.4 * target # the batch-wide map is x -> 0.3 + 1.4 x
  node_q <- cbind(M = qnorm(probs, 2.2, 0.1)) # a node inside the batch-wide range
  got <- bridgenorm:::.bn_value_target(node_q, target, batch)
  expect_equal(got[, "M"], 0.3 + 1.4 * node_q[, "M"], tolerance = 0.02)
  # the quantile target adds the offset at the same probability instead
  expect_gt(
    max(abs(got[, "M"] - (node_q[, "M"] + (batch - target)[, "M"]))),
    0.05
  )
})
