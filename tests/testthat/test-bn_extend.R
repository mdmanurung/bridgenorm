# bn_extend(): quantile maps for batches that arrive after the fit.

# Fit on b1 and b2 of nodes_sim(); b3 arrives later.
extend_setup <- function(...) {
  s <- nodes_sim()
  x <- s$x[, c("sample_id", "Lin", "M")]
  early <- s$samples$batch != "b3"
  x_early <- x[x$sample_id %in% s$samples$sample_id[early], ]
  args <- utils::modifyList(
    list(
      x = x_early,
      samples = s$samples[early, ],
      population = rep("T", nrow(x_early)),
      markers = c("Lin", "M"),
      transform = TF,
      anchor = "b1",
      min_cells = 40,
      grid = c(2, 1),
      mapping_markers = "Lin",
      train_cells = 200,
      rlen = 20,
      seed = 1
    ),
    list(...)
  )
  list(
    model = suppressWarnings(do.call(bn_fit, args)),
    x = x,
    x_early = x_early,
    samples = s$samples,
    pop = rep("T", nrow(x))
  )
}

test_that("bn_extend adds quantile maps for the late batch only", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  ext <- bn_extend(e$model, e$x, e$samples, e$pop)
  expect_s3_class(ext, "bn_node_quantile_model")
  expect_identical(ext$parent_digest, e$model$digest)
  expect_identical(ext$settings$extended_batches, "b3")
  added <- setdiff(names(ext$quantiles), names(e$model$quantiles))
  expect_true(length(added) > 0)
  expect_true(all(startsWith(added, "b3\r")))
  # Frozen tables are untouched.
  expect_identical(ext$quantiles[names(e$model$quantiles)], e$model$quantiles)
})

test_that("extending leaves earlier corrections exactly unchanged", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  ext <- bn_extend(e$model, e$x, e$samples, e$pop)
  pop_early <- rep("T", nrow(e$x_early))
  before <- bn_apply(e$model, e$x_early, e$samples, pop_early)$x
  after <- bn_apply(ext, e$x_early, e$samples, pop_early)$x
  expect_identical(after, before)
})

test_that("the late batch moves from node shifts to quantile maps", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  ext <- bn_extend(e$model, e$x, e$samples, e$pop)
  frozen <- suppressMessages(bn_apply(e$model, e$x, e$samples, e$pop))$actions
  extended <- suppressMessages(bn_apply(ext, e$x, e$samples, e$pop))$actions
  b3 <- \(a) a$reason_code[a$batch == "b3" & a$pass == 2L]
  expect_false(any(b3(frozen) == "node_quantile"))
  expect_true(any(b3(extended) == "node_quantile"))
})

test_that("bn_extend refuses other anchor cells, no new batch and unsupported models", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  # Anchor cells shifted: the rebuilt anchor tables no longer match.
  x_bad <- e$x
  b1 <- x_bad$sample_id %in% e$samples$sample_id[e$samples$batch == "b1"]
  x_bad$M[b1] <- x_bad$M[b1] + 0.2
  expect_error(
    bn_extend(e$model, x_bad, e$samples, e$pop),
    "frozen anchor tables"
  )
  # No anchor cells at all.
  no_anchor <- !b1
  expect_error(
    bn_extend(e$model, e$x[no_anchor, ], e$samples, e$pop[no_anchor]),
    "no reference cells of the anchor"
  )
  # Nothing new.
  expect_error(
    bn_extend(e$model, e$x_early, e$samples, rep("T", nrow(e$x_early))),
    "No new batch"
  )
  # Virtual target and no-quantile-map models are refused.
  expect_error(
    bn_extend(extend_setup(target = "virtual")$model, e$x, e$samples, e$pop),
    "target = \"anchor\""
  )
  expect_error(
    bn_extend(extend_setup(quantile_maps = FALSE)$model, e$x, e$samples, e$pop),
    "quantile maps"
  )
})

test_that("bn_extend takes the model bn_apply() returned after new batches", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  applied <- suppressMessages(bn_apply(e$model, e$x, e$samples, e$pop))$model
  ext_applied <- bn_extend(applied, e$x, e$samples, e$pop)
  ext_fit <- bn_extend(e$model, e$x, e$samples, e$pop)
  expect_identical(ext_applied$settings$extended_batches, "b3")
  expect_identical(ext_applied$quantiles, ext_fit$quantiles)
  # A second extension finds nothing new.
  expect_error(bn_extend(ext_fit, e$x, e$samples, e$pop), "No new batch")
})

test_that("node assignment of zero rows returns zero nodes", {
  map <- list(nodes = matrix(0, 2, 2), centre = c(0, 0), scale = c(1, 1))
  expect_identical(
    bridgenorm:::.bn_node_nearest(matrix(numeric(0), 0, 2), map),
    integer(0)
  )
})

test_that("an extended model survives save and load", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  ext <- bn_extend(e$model, e$x, e$samples, e$pop)
  f <- tempfile(fileext = ".rds")
  bn_save(ext, f)
  expect_identical(bn_load(f)$digest, ext$digest)
})

test_that("chunked node assignment equals one block", {
  set.seed(2)
  map <- list(
    nodes = matrix(rnorm(12), 6, 2),
    centre = c(0.1, -0.2),
    scale = c(1.5, 0.7)
  )
  mapped <- matrix(rnorm(2000), 1000, 2)
  expect_identical(
    bridgenorm:::.bn_node_nearest(mapped, map, chunk = 7L),
    bridgenorm:::.bn_node_nearest(mapped, map, chunk = 1e6L)
  )
})

test_that("an anchor name with regex characters is matched literally", {
  skip_if_not_installed("kohonen")
  s <- nodes_sim()
  s$samples$batch[s$samples$batch == "b1"] <- "run.1"
  x <- s$x[, c("sample_id", "Lin", "M")]
  early <- s$samples$batch != "b3"
  x_early <- x[x$sample_id %in% s$samples$sample_id[early], ]
  model <- suppressWarnings(bn_fit(
    x_early,
    s$samples[early, ],
    rep("T", nrow(x_early)),
    markers = c("Lin", "M"),
    transform = TF,
    anchor = "run.1",
    min_cells = 40,
    grid = c(2, 1),
    mapping_markers = "Lin",
    train_cells = 200,
    rlen = 20,
    seed = 1
  ))
  ext <- bn_extend(model, x, s$samples, rep("T", nrow(x)))
  expect_identical(ext$settings$extended_batches, "b3")
})

# b4: a copy of b3 with bridge donor D1 only, so its donors differ from the anchor's.
add_b4 <- function(e) {
  b3 <- e$samples[e$samples$batch == "b3" & e$samples$reference_id %in% "D1", ]
  b4 <- transform(b3, sample_id = sub("b3", "b4", sample_id), batch = "b4")
  x4 <- e$x[e$x$sample_id %in% b3$sample_id, ]
  x4$sample_id <- sub("b3", "b4", x4$sample_id)
  list(x = rbind(e$x, x4), samples = rbind(e$samples, b4))
}

test_that("a new batch without tables is not recorded as extended", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  d <- add_b4(e)
  expect_warning(
    ext <- bn_extend(e$model, d$x, d$samples, rep("T", nrow(d$x))),
    "No quantile maps.*b4"
  )
  expect_identical(ext$settings$extended_batches, "b3")
  expect_false(any(startsWith(names(ext$quantiles), "b4\r")))
  # Only b4 new: nothing can be added, so it stops.
  only_b4 <- !d$x$sample_id %in% e$samples$sample_id[e$samples$batch == "b3"]
  expect_error(
    suppressWarnings(bn_extend(
      e$model,
      d$x[only_b4, ],
      d$samples,
      rep("T", sum(only_b4))
    )),
    "No new batch can get quantile maps"
  )
})

test_that("bn_extend warns on unequal donor shares, as the fit does", {
  skip_if_not_installed("kohonen")
  e <- extend_setup()
  # Keep 100 of D2_b3's 300 cells: D2's share in b3 drops from 0.5 to 0.25.
  d2 <- which(e$x$sample_id == "D2_b3")
  x <- e$x[-d2[-seq(1, length(d2), by = 3)], ]
  expect_warning(
    bn_extend(e$model, x, e$samples, rep("T", nrow(x))),
    "cell shares differ.*b3"
  )
})
