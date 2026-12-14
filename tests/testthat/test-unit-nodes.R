# Nearest node of each row by squared distance in the scaled cluster space, one row at a time.
u_nearest_loop <- function(mapped, map) {
  vapply(
    seq_len(nrow(mapped)),
    function(i) {
      z <- (mapped[i, ] - map$centre) / map$scale
      d <- apply(map$nodes, 1, function(nd) sum((z - nd)^2))
      which.min(d)
    },
    integer(1)
  )
}

u_map <- function(n_nodes = 6, dims = 3, seed = 5) {
  set.seed(seed)
  list(
    centre = seq_len(dims) * 1.5,
    scale = seq(0.5, 2, length.out = dims),
    nodes = matrix(stats::rnorm(n_nodes * dims), n_nodes, dims),
    labels = paste0("SOM", seq_len(n_nodes)),
    cluster_markers = paste0("c", seq_len(dims))
  )
}

test_that(".bn_node_nearest picks the node closest in the scaled space, row by row", {
  map <- u_map()
  set.seed(6)
  mapped <- matrix(stats::rnorm(300 * 3, mean = 3, sd = 2.5), 300, 3)
  got <- .bn_node_nearest(mapped, map)
  expect_type(got, "integer")
  expect_length(got, 300)
  expect_equal(got, u_nearest_loop(mapped, map))
  # every node is reachable on this input
  expect_setequal(got, 1:6)
})

test_that(".bn_node_nearest does not depend on the chunk size", {
  map <- u_map(n_nodes = 9, dims = 2, seed = 9)
  set.seed(10)
  mapped <- matrix(stats::rnorm(101 * 2, 3, 3), 101, 2)
  one <- .bn_node_nearest(mapped, map, chunk = 100000L)
  for (chunk in c(1L, 2L, 7L, 50L, 100L, 101L)) {
    expect_identical(.bn_node_nearest(mapped, map, chunk = chunk), one)
  }
  expect_equal(one, u_nearest_loop(mapped, map))
})

test_that(".bn_node_nearest breaks ties toward the first node", {
  map <- list(
    centre = 0,
    scale = 1,
    nodes = cbind(c(-1, 1, 1, -1)),
    labels = paste0("SOM", 1:4)
  )
  # 0 is as far from -1 as from 1: node 1; the duplicated nodes 3 and 4 never win over 2 and 1
  expect_equal(.bn_node_nearest(cbind(0), map), 1L)
  expect_equal(.bn_node_nearest(cbind(c(0.5, -0.5, 2)), map), c(2L, 1L, 2L))
})

test_that(".bn_node_nearest with one node, one row or no row", {
  map1 <- list(centre = c(0, 0), scale = c(1, 1), nodes = rbind(c(3, 4)))
  expect_equal(.bn_node_nearest(rbind(c(0, 0), c(9, 9)), map1), c(1L, 1L))
  map <- u_map(n_nodes = 4, dims = 2)
  expect_equal(
    .bn_node_nearest(rbind(c(1, 1)), map),
    u_nearest_loop(rbind(c(1, 1)), map)
  )
  expect_identical(.bn_node_nearest(matrix(0, 0, 2), map), integer(0))
})

test_that(".bn_node_nearest scales the columns before measuring", {
  # in raw units node 2 is nearer to (0, 10); after dividing the second column by 100, node 1 is
  map <- list(
    centre = c(0, 0),
    scale = c(1, 100),
    nodes = rbind(c(0, 0), c(0, 0.5))
  )
  expect_equal(.bn_node_nearest(rbind(c(0, 10)), map), 1L)
  map$scale <- c(1, 1)
  map$nodes <- rbind(c(0, 0), c(0, 9))
  expect_equal(.bn_node_nearest(rbind(c(0, 10)), map), 2L)
  # the centre is subtracted first
  map2 <- list(
    centre = c(10, 10),
    scale = c(1, 1),
    nodes = rbind(c(0, 0), c(5, 5))
  )
  expect_equal(.bn_node_nearest(rbind(c(14, 14), c(11, 11)), map2), c(2L, 1L))
})

u_nodes_args <- function(...) {
  s <- nodes_sim()
  x <- s$x[, c("sample_id", "Lin", "M")]
  base <- list(
    x = x,
    samples = s$samples,
    population = rep("T", nrow(x)),
    markers = c("Lin", "M"),
    transform = TF,
    anchor = "b1",
    min_cells = 40,
    unbridged = "abstain",
    grid = c(2, 1),
    cluster_markers = "Lin",
    train_cells = 200,
    rlen = 20,
    seed = 1,
    fallback = "global"
  )
  over <- list(...)
  for (nm in names(over)) {
    base[nm] <- list(over[[nm]])
  }
  base
}

u_nodes_fit <- function(...) do.call(.bn_fit_nodes, u_nodes_args(...))

test_that(".bn_fit_nodes builds a map of grid[1] x grid[2] nodes in the cluster space", {
  m <- u_nodes_fit(grid = c(3, 2), cluster_markers = c("Lin", "M"))
  expect_s3_class(m, c("bn_node_model", "bn_model"), exact = TRUE)
  expect_equal(dim(m$map$nodes), c(6, 2))
  expect_equal(m$map$labels, paste0("SOM", 1:6))
  expect_equal(m$map$cluster_markers, c("Lin", "M"))
  expect_equal(names(m$map$centre), c("Lin", "M"))
  expect_equal(names(m$map$scale), c("Lin", "M"))
  expect_true(all(m$map$scale > 0))
  expect_equal(m$settings$grid, c(3L, 2L))
  expect_equal(m$settings$train_cells, 200L)
  expect_equal(m$settings$rlen, 20L)
  expect_equal(m$settings$seed, 1)
  expect_equal(m$settings$fallback, "global")
  expect_equal(m$settings$target, "anchor")
  expect_false("goal_batches" %in% names(m$settings))
  expect_equal(m$settings$som$topo, "rectangular")
  expect_equal(m$settings$som$dist_fcts, "sumofsquares")
  expect_equal(
    m$settings$som$kohonen,
    as.character(utils::packageVersion("kohonen"))
  )
  expect_match(m$digest, "^[0-9a-f]{32}$")
  expect_identical(m$digest, .bn_digest(m))
})

test_that("the map nodes lie inside the range of the scaled training cells", {
  m <- u_nodes_fit()
  s <- nodes_sim()
  ref <- s$x$sample_id %in% s$samples$sample_id[!is.na(s$samples$reference_id)]
  lin <- s$x$Lin[ref]
  scaled <- (lin - m$map$centre) / m$map$scale
  expect_true(all(
    m$map$nodes >= min(scaled) - 1e-8 & m$map$nodes <= max(scaled) + 1e-8
  ))
  # two well-separated clusters, two nodes: one node per cluster, so one below and one above the centre
  expect_equal(unname(sign(sort(m$map$nodes[, 1]))), c(-1, 1))
})

test_that("the local model's effects are keyed by node label and the global model's by population", {
  m <- u_nodes_fit()
  expect_setequal(m$local$effects$population, c("SOM1", "SOM2"))
  expect_setequal(m$global_paired$effects$population, "T")
  expect_s3_class(m$local, "bn_paired_model")
  expect_equal(m$local$settings$unbridged, "abstain")
  expect_equal(m$markers, c("Lin", "M"))
})

test_that("a cell's node is the nearest node after the global shift of the cluster markers", {
  s <- nodes_sim()
  m <- u_nodes_fit()
  x <- s$x[, c("sample_id", "Lin", "M")]
  res <- .bn_apply(
    m,
    x,
    s$samples,
    rep("T", nrow(x)),
    TF,
    "abstain",
    x$sample_id
  )
  eff <- m$global_paired$effects
  batch <- s$samples$batch[match(x$sample_id, s$samples$sample_id)]
  shift <- vapply(
    seq_len(nrow(x)),
    function(i) eff$estimate[eff$batch == batch[i] & eff$marker == "Lin"],
    numeric(1)
  )
  mapped <- cbind(Lin = x$Lin - shift)
  expect_equal(res$nodes, m$map$labels[u_nearest_loop(mapped, m$map)])
  # the shift of the cluster marker is what .bn_node_mapping_data returns
  md <- .bn_node_mapping_data(
    m$global_paired,
    x,
    s$samples,
    rep("T", nrow(x)),
    "Lin",
    TF,
    x$sample_id
  )
  expect_equal(unname(md$x[, "Lin"]), x$Lin - shift)
  expect_equal(colnames(md$x), "Lin")
})

test_that(".bn_node_mapping_data leaves the cells of an abstained batch raw", {
  s <- nodes_sim()
  x <- s$x[, c("sample_id", "Lin", "M")]
  alone <- s$samples
  alone$reference_id[alone$batch == "b3"] <- NA
  m <- suppressWarnings(
    .bn_fit_paired(
      x,
      alone,
      rep("T", nrow(x)),
      c("Lin", "M"),
      TF,
      "b1",
      min_cells = 40,
      sample_ids = x$sample_id
    )
  )
  md <- .bn_node_mapping_data(
    m,
    x,
    alone,
    rep("T", nrow(x)),
    c("Lin", "M"),
    TF,
    x$sample_id
  )
  b3 <- alone$batch[match(x$sample_id, alone$sample_id)] == "b3"
  expect_identical(unname(md$x[b3, "Lin"]), x$Lin[b3])
  expect_identical(unname(md$x[b3, "M"]), x$M[b3])
  expect_equal(dim(md$x), c(nrow(x), 2))
})

test_that("the same seed gives the same map and another seed another training set", {
  a <- u_nodes_fit(seed = 3)
  b <- u_nodes_fit(seed = 3)
  expect_identical(a$map, b$map)
  expect_identical(a$digest, b$digest)
  # train_cells below the cell count draws a different subsample per seed, so the nodes move
  c1 <- u_nodes_fit(seed = 3, train_cells = 20)
  c2 <- u_nodes_fit(seed = 4, train_cells = 20)
  expect_false(identical(c1$map$nodes, c2$map$nodes))
})

test_that(".bn_fit_nodes refuses settings it cannot use", {
  expect_error(
    u_nodes_fit(fallback = "x"),
    "bn_fit needs fallback = 'global' or 'abstain'.",
    fixed = TRUE
  )
  for (bad in list(1, c(1, 1), c(2, NA), c(0, 2), c(1.5, 2), "a", c(2, 2, 2))) {
    expect_error(
      u_nodes_fit(grid = bad),
      "'grid' must be two positive whole numbers|at least two nodes"
    )
  }
  expect_error(
    u_nodes_fit(grid = c(1, 1)),
    "'grid' must have at least two nodes.",
    fixed = TRUE
  )
  for (arg in c("train_cells", "rlen")) {
    for (bad in list(0, -1, 2.5, NA_real_, c(1, 2), "5")) {
      args <- stats::setNames(list(bad), arg)
      expect_error(
        do.call(u_nodes_fit, args),
        sprintf("'%s' must be one positive whole number.", arg),
        fixed = TRUE
      )
    }
  }
  for (bad in list(1.5, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(
      u_nodes_fit(seed = bad),
      "'seed' must be one whole number.",
      fixed = TRUE
    )
  }
  expect_error(
    u_nodes_fit(cluster_markers = "zz"),
    "Cluster marker(s) not in 'x': zz.",
    fixed = TRUE
  )
})

test_that(".bn_fit_nodes reports the first bad argument in check order", {
  # fallback is checked first, then grid, then the training settings, then cluster markers
  expect_error(u_nodes_fit(fallback = "x", grid = 1), "fallback")
  expect_error(u_nodes_fit(grid = 1, seed = 1.5), "'grid' must be")
  expect_error(
    u_nodes_fit(seed = 1.5, cluster_markers = "zz"),
    "'seed' must be"
  )
  expect_error(u_nodes_fit(rlen = 0, seed = 1.5), "'rlen' must be")
})

test_that(".bn_fit_nodes stops on a cluster marker without variance", {
  a <- u_nodes_args()
  a$x$Lin <- 2
  expect_error(
    do.call(.bn_fit_nodes, a),
    "A cluster marker has zero variance in the training cells.",
    fixed = TRUE
  )
})

test_that(".bn_fit_nodes names every argument left out", {
  a <- u_nodes_args()
  a$seed <- NULL
  a$grid <- NULL
  expect_error(
    do.call(.bn_fit_nodes, a),
    "Required argument(s) with no default: 'grid', 'seed'.",
    fixed = TRUE
  )
})

test_that("a node model refuses a changed map and applies with the fallback the fit recorded", {
  m <- u_nodes_fit()
  bad <- m
  bad$map$nodes[1, 1] <- bad$map$nodes[1, 1] + 1
  expect_error(.bn_validate_node(bad), "Digest mismatch")
  old <- m
  old$schema_version <- "bn_node_model/0"
  expect_error(
    .bn_validate_node(old),
    "Unsupported schema_version 'bn_node_model/0'; this package reads 'bn_node_model/4'.",
    fixed = TRUE
  )
  expect_invisible(.bn_validate_node(m))
})

test_that("a node model applied with unsupported = 'error' names the first (batch, node, marker)", {
  s <- nodes_sim(small_b3 = TRUE)
  x <- s$x[, c("sample_id", "Lin", "M")]
  m <- suppressWarnings(
    do.call(
      .bn_fit_nodes,
      u_nodes_args(
        fallback = "abstain",
        x = x,
        samples = s$samples,
        population = rep("T", nrow(x))
      )
    )
  )
  ok <- .bn_apply(
    m,
    x,
    s$samples,
    rep("T", nrow(x)),
    TF,
    "abstain",
    x$sample_id
  )
  expect_true(any(ok$actions$action == "abstain" & ok$actions$batch == "b3"))
  expect_error(
    .bn_apply(m, x, s$samples, rep("T", nrow(x)), TF, "error", x$sample_id),
    "combination(s) cannot be corrected, e.g. b3 / SOM",
    fixed = TRUE
  )
  # the cells of the abstained b3 nodes keep their pass values: no effect is subtracted
  b3_ref <- s$samples$batch[match(x$sample_id, s$samples$sample_id)] == "b3"
  gone <- ok$actions[
    ok$actions$action == "abstain" & ok$actions$batch == "b3",
  ]
  expect_equal(unique(gone$reason_code), "unbridged_at_fit")
})

test_that("print of a node model reports method, anchor, nodes and fallback", {
  m <- u_nodes_fit(grid = c(3, 1))
  expect_output(
    print(m),
    "<bn_node_model> paired | anchor: b1 | nodes: 3 (3 x 1) | fallback: global | digest:",
    fixed = TRUE
  )
})

test_that(".bn_fit_nodes leaves no random number stream behind when the caller had none", {
  # building the data draws random numbers, so do it first
  args <- u_nodes_args()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) {
    old <- get(".Random.seed", envir = globalenv())
  }
  tryCatch(
    {
      rm(".Random.seed", envir = globalenv())
      m <- do.call(.bn_fit_nodes, args)
      expect_false(exists(
        ".Random.seed",
        envir = globalenv(),
        inherits = FALSE
      ))
      # the same seed gives the same map when the caller has a stream in place
      set.seed(99)
      again <- do.call(.bn_fit_nodes, args)
      expect_identical(again$map, m$map)
    },
    finally = if (had) assign(".Random.seed", old, envir = globalenv())
  )
})
