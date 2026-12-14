# Opt-in settings of bn_control(): meta_clusters, shift_shrink_k and table_min_cells. Off, they change nothing.

canon <- bridgenorm:::.bn_canonical
# Drop what depends on the machine: fit stamps, software versions and digests (a digest holds every double).
portable <- function(x) {
  x <- canon(x)
  strip <- function(v) {
    if (!is.list(v)) {
      return(v)
    }
    if (!is.null(names(v))) {
      v <- v[!names(v) %in% c("software", "digest", "parent_digest")]
    }
    lapply(v, strip)
  }
  strip(x)
}
no_digest <- \(txt) gsub("digest: [0-9a-f]+", "digest: <digest>", txt)
# Numbers match to a relative 1e-10, because the last bits of a double depend on the CPU and the BLAS. Strings,
# labels, names and class stay exactly equal.
TOL <- 1e-10
same_result <- function(res, ref, tolerance = TOL) {
  expect_equal(res$x, ref$x, tolerance = tolerance)
  expect_equal(res$actions, ref$actions, tolerance = tolerance)
  expect_identical(res$actions$action, ref$actions$action)
  expect_identical(res$actions$reason_code, ref$actions$reason_code)
  expect_identical(res$nodes, ref$nodes)
}
same_model <- function(m, ref) {
  expect_identical(class(m), class(ref$model))
  expect_identical(m$schema_version, ref$model$schema_version)
  expect_identical(names(m$settings), names(ref$model$settings))
  expect_identical(
    names(unclass(m$refit$control)),
    names(unclass(ref$model$refit$control))
  )
  expect_equal(portable(m), portable(ref$model), tolerance = TOL)
  expect_identical(no_digest(capture.output(print(m))), no_digest(ref$print))
  # The digest is intact: it is the package's digest of the model's own content.
  expect_identical(m$digest, bridgenorm:::.bn_digest(m))
}

# The default fits the fixture covers (see fixtures/make-defaults-fixture.R).
pin_fits <- function() {
  toy <- tibble::as_tibble(utils::read.csv(system.file(
    "extdata",
    "bn-toy.csv",
    package = "bridgenorm"
  )))
  toy_args <- list(
    toy,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    columns = bn_columns(aliquot = "aliquot")
  )
  toy_model <- do.call(
    bn_fit,
    c(toy_args, list(cluster_markers = "Lin", grid = c(2, 2), seed = 1))
  )
  paired <- do.call(bn_fit, c(toy_args, list(method = "paired")))
  d <- guard_sim()
  guard_model <- guard_fit(d)
  e <- extend_setup()
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  list(
    toy = list(res = bn_apply(toy_model, toy), model = toy_model),
    paired = list(res = bn_apply(paired, toy), model = paired),
    guard = list(res = apply_guard(guard_model, d), model = guard_model),
    extended = list(
      res = suppressMessages(apply_cells(ext, e$x, e$samples, e$pop)),
      model = ext
    )
  )
}

# A 3 x 2 grid on the guard data has six nodes for two cell states, so metaclusters can merge nodes.
fit_mc <- function(d, min_cells = 50, ...) {
  fit_cells(
    d$x,
    d$samples,
    rep("T", nrow(d$x)),
    markers = c("S", "M"),
    transform = list(name = "asinh", cofactor = 5),
    anchor = "b1",
    grid = c(3, 2),
    cluster_markers = "S",
    seed = 1,
    train_cells = 300,
    rlen = 50,
    min_cells = min_cells,
    ...
  )
}
apply_guard <- \(m, d) {
  suppressMessages(apply_cells(m, d$x, d$samples, rep("T", nrow(d$x))))
}

test_that("default fits equal the result stored from main", {
  skip_if_not_installed("kohonen")
  ref <- readRDS(test_path("fixtures", "defaults_main.rds"))
  fits <- pin_fits()
  for (nm in names(fits)) {
    same_result(fits[[nm]]$res, ref[[nm]])
    same_model(fits[[nm]]$model, ref[[nm]])
  }
  # Default models keep the schema tag of earlier releases and have no field for the opt-in settings.
  guard_model <- fits$guard$model
  expect_identical(guard_model$schema_version, "bn_node_quantile_model/4")
  expect_identical(guard_model$pass1$schema_version, "bn_node_model/4")
  expect_false(any(
    c("meta_clusters", "shift_shrink_k", "table_min_cells") %in%
      names(guard_model$settings)
  ))
  expect_identical(
    names(unclass(bn_control())),
    names(unclass(ref$toy$model$refit$control))
  )
})

# Bitwise equality with main, digests included. Floating-point results differ in the last bits across CPUs and
# BLAS libraries, so this runs only on the machine that made the fixture. It passed on the build cluster (toy
# default digest ff56209defa534ccf5912afea003d7d9 for 2.0.0.9000, R 4.5.1; the digest holds the package version). Rerun with: BN_PIN_BITWISE=1 Rscript -e
# 'testthat::test_file("tests/testthat/test-optin-options.R")'
test_that("default fits equal the result stored from main, bitwise and by digest", {
  skip_if(
    Sys.getenv("BN_PIN_BITWISE") != "1",
    "set BN_PIN_BITWISE=1 on the build cluster"
  )
  skip_if_not_installed("kohonen")
  ref <- readRDS(test_path("fixtures", "defaults_main.rds"))
  fits <- pin_fits()
  for (nm in names(fits)) {
    r <- fits[[nm]]$res
    expect_identical(r$x, ref[[nm]]$x)
    expect_identical(r$actions, ref[[nm]]$actions)
    expect_identical(r$nodes, ref[[nm]]$nodes)
    m <- fits[[nm]]$model
    expect_identical(m$digest, ref[[nm]]$model$digest)
    expect_identical(canon(m), canon(ref[[nm]]$model))
    expect_identical(capture.output(print(m)), ref[[nm]]$print)
  }
  expect_identical(fits$toy$model$digest, "ff56209defa534ccf5912afea003d7d9")
})

test_that("bn_control has the opt-in settings off by default", {
  ctl <- bn_control()
  expect_false(any(
    c("meta_clusters", "shift_shrink_k", "table_min_cells") %in% names(ctl)
  ))
  expect_null(ctl$meta_clusters)
  expect_null(ctl$shift_shrink_k)
  expect_null(ctl$table_min_cells)
  expect_identical(bn_control(meta_clusters = 10)$meta_clusters, 10)
})

test_that("bad opt-in values stop with a clear message", {
  d <- guard_sim()
  bad <- list(
    list(
      meta_clusters = 1,
      msg = "'meta_clusters' must be NULL (off) or one whole number of at least 2."
    ),
    list(meta_clusters = 2.5, msg = "'meta_clusters' must be NULL (off)"),
    list(meta_clusters = c(2, 3), msg = "'meta_clusters' must be NULL (off)"),
    list(meta_clusters = "ten", msg = "'meta_clusters' must be NULL (off)"),
    list(meta_clusters = NA_real_, msg = "'meta_clusters' must be NULL (off)"),
    list(
      meta_clusters = 7,
      msg = "'meta_clusters' is 7 but the grid has 6 nodes; it cannot exceed the number of nodes."
    ),
    list(
      shift_shrink_k = 0,
      msg = "'shift_shrink_k' must be NULL (off) or one number above 0."
    ),
    list(shift_shrink_k = -5, msg = "'shift_shrink_k' must be NULL (off)"),
    list(shift_shrink_k = "eb", msg = "'shift_shrink_k' must be NULL (off)"),
    list(shift_shrink_k = Inf, msg = "'shift_shrink_k' must be NULL (off)"),
    list(shift_shrink_k = c(1, 2), msg = "'shift_shrink_k' must be NULL (off)"),
    list(
      table_min_cells = 0,
      msg = "'table_min_cells' must be NULL (off) or one whole number of at least 1."
    ),
    list(table_min_cells = 20.5, msg = "'table_min_cells' must be NULL (off)")
  )
  for (b in bad) {
    msg <- b$msg
    b$msg <- NULL
    expect_error(
      do.call(fit_mc, c(list(d), b)),
      msg,
      fixed = TRUE
    )
  }
  # A node shift is pulled toward one global shift, so several populations are refused.
  pop <- rep(c("A", "B"), length.out = nrow(d$x))
  expect_error(
    fit_cells(
      d$x,
      d$samples,
      pop,
      markers = c("S", "M"),
      transform = list(name = "asinh", cofactor = 5),
      anchor = "b1",
      grid = c(2, 1),
      cluster_markers = "S",
      seed = 1,
      shift_shrink_k = 100
    ),
    "'shift_shrink_k' needs one population",
    fixed = TRUE
  )
  # The paired method fits no map and refuses the settings.
  expect_error(
    bn_fit(
      as.data.frame(build_cells(d$x, d$samples, rep("T", nrow(d$x)))),
      markers = c("S", "M"),
      anchor = "b1",
      transform = list(name = "asinh", cofactor = 5),
      method = "paired",
      columns = bn_columns(aliquot = "aliquot", population = "population"),
      control = bn_control(meta_clusters = 3, shift_shrink_k = 100)
    ),
    "leave out meta_clusters, shift_shrink_k",
    fixed = TRUE
  )
})

test_that("meta_clusters fits per metacluster, applies and keeps cell assignment by node", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  base <- fit_mc(d)
  m <- fit_mc(d, meta_clusters = 2)
  expect_identical(m$schema_version, "bn_node_quantile_model/5")
  expect_identical(m$pass1$schema_version, "bn_node_model/5")
  expect_identical(m$settings$meta_clusters, 2)
  expect_identical(m$pass2$settings$meta_clusters, 2)
  expect_identical(m$refit$control$meta_clusters, 2)
  # The SOM is the same; only the labels of its nodes change.
  expect_identical(m$pass1$map$nodes, base$pass1$map$nodes)
  expect_identical(nrow(m$pass1$map$nodes), 6L)
  expect_setequal(m$pass1$map$labels, c("MC1", "MC2"))
  expect_true(all(m$pass1$map$labels %in% c("MC1", "MC2")))

  res <- apply_guard(m, d)
  expect_true(all(res$nodes %in% c("MC1", "MC2")))
  expect_true(all(is.finite(res$x$M)))
  expect_true(all(res$actions$node %in% c("MC1", "MC2")))
  expect_true(all(sub("\r.*", "", names(m$quantiles)) %in% c("b1", "b2", "b3")))
  expect_true(all(sub(".*\r", "", names(m$quantiles)) %in% c("MC1", "MC2")))
  # The two cell states (S near 1 and near 4) end up in different metaclusters.
  state <- d$x$S > 2.5
  expect_identical(nrow(unique(cbind(state, res$nodes))), 2L)
  # Cells go to the same SOM node as without metaclusters: the metacluster is a function of that node.
  base_nodes <- apply_guard(base, d)$nodes
  expect_identical(
    unname(m$pass1$map$labels[match(base_nodes, base$pass1$map$labels)]),
    res$nodes
  )
  expect_output(print(m), "metaclusters per pass: 2")
})

test_that("meta_clusters equal to the number of nodes reproduces the node fit", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  base <- apply_guard(fit_mc(d), d)
  mc <- apply_guard(fit_mc(d, meta_clusters = 6), d)
  expect_equal(mc$x, base$x)
})

test_that("a model with metaclusters round-trips through saveRDS and applies the same", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  m <- fit_mc(d, meta_clusters = 2)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(m, f)
  back <- readRDS(f)
  expect_identical(back$digest, m$digest)
  expect_identical(apply_guard(back, d)$x, apply_guard(m, d)$x)
  expect_no_error(bridgenorm:::.bn_validate_node_quantile(back))
  # A changed setting breaks the digest.
  back$settings$meta_clusters <- 3
  expect_error(bridgenorm:::.bn_validate_node_quantile(back), "Digest mismatch")
})

test_that("bn_extend works with metaclusters and leaves earlier corrections unchanged", {
  skip_if_not_installed("kohonen")
  e <- extend_setup(grid = c(3, 2), meta_clusters = 2)
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  expect_s3_class(ext, "bn_node_quantile_model")
  expect_identical(ext$settings$meta_clusters, 2)
  expect_identical(ext$schema_version, "bn_node_quantile_model/5")
  added <- setdiff(names(ext$quantiles), names(e$model$quantiles))
  expect_true(length(added) > 0)
  expect_true(all(grepl("^b3\rMC[12]$", added)))
  expect_identical(ext$quantiles[names(e$model$quantiles)], e$model$quantiles)
  pop_early <- rep("T", nrow(e$x_early))
  before <- apply_cells(e$model, e$x_early, e$samples, pop_early)$x
  after <- apply_cells(ext, e$x_early, e$samples, pop_early)$x
  expect_identical(after, before)
  late <- suppressMessages(apply_cells(ext, e$x, e$samples, e$pop))
  expect_true(all(is.finite(late$x$M)))
  expect_true(
    "node_quantile" %in%
      late$actions$reason_code[
        late$actions$batch == "b3" & late$actions$pass == 2L
      ]
  )
})

test_that("shift_shrink_k pulls node shifts toward the batch's global shift", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  base <- guard_fit(d)
  # A huge k leaves only the global shift; a tiny k leaves the fitted shifts.
  big <- guard_fit(d, shift_shrink_k = 1e12)
  tiny <- guard_fit(d, shift_shrink_k = 1e-9)
  glob <- base$pass1$global_paired$effects
  loc <- base$pass1$local$effects
  g <- glob$estimate[match(
    paste(loc$batch, loc$marker),
    paste(glob$batch, glob$marker)
  )]
  expect_equal(big$pass1$local$effects$estimate, g, tolerance = 1e-8)
  expect_equal(
    tiny$pass1$local$effects$estimate,
    loc$estimate,
    tolerance = 1e-6
  )
  # In between, each shift lies between the node's own shift and the global one.
  mid <- guard_fit(d, shift_shrink_k = 100)$pass1$local$effects$estimate
  lo <- pmin(loc$estimate, g) - 1e-12
  hi <- pmax(loc$estimate, g) + 1e-12
  expect_true(all(mid >= lo & mid <= hi))
  expect_false(isTRUE(all.equal(mid, loc$estimate)))
  expect_identical(
    mid,
    guard_fit(d, shift_shrink_k = 100)$pass1$local$effects$estimate
  )
  # The weight is n / (n + k) on the node's own shift, n the batch's reference cells in the node.
  m <- guard_fit(d, shift_shrink_k = 100)
  expect_identical(m$settings$shift_shrink_k, 100)
  expect_identical(m$schema_version, "bn_node_quantile_model/5")
  expect_no_error(bridgenorm:::.bn_validate_node_quantile(m))
  # Standard errors stay as fitted.
  expect_identical(m$pass1$local$effects$se_donor, loc$se_donor)
  # Off leaves the default fit.
  expect_identical(
    guard_fit(d, shift_shrink_k = NULL)$digest,
    base$digest
  )
})

test_that("shift_shrink_k applies, round-trips through saveRDS and extends", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  m <- guard_fit(d, shift_shrink_k = 100)
  res <- apply_guard(m, d)
  expect_true(all(is.finite(res$x$M)))
  expect_false(identical(res$x, apply_guard(guard_fit(d), d)$x))
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(m, f)
  back <- readRDS(f)
  expect_identical(back$digest, m$digest)
  expect_identical(apply_guard(back, d)$x, res$x)

  e <- extend_setup(shift_shrink_k = 100)
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  expect_identical(ext$settings$shift_shrink_k, 100)
  expect_identical(ext$settings$extended_batches, "b3")
  pop_early <- rep("T", nrow(e$x_early))
  before <- apply_cells(e$model, e$x_early, e$samples, pop_early)$x
  after <- apply_cells(ext, e$x_early, e$samples, pop_early)$x
  expect_identical(after, before)
  # A late batch still gets node shifts from bn_apply(), not shrunk.
  late <- suppressMessages(apply_cells(e$model, e$x, e$samples, e$pop))
  expect_true(all(is.finite(late$x$M)))
})

test_that("table_min_cells gates the quantile tables only", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  base <- guard_fit(d)
  # The same gate as min_cells changes nothing in the tables.
  same <- guard_fit(d, table_min_cells = 50)
  expect_identical(same$quantiles, base$quantiles)
  expect_identical(same$pass1$local$effects, base$pass1$local$effects)
  # A table gate above every node's cells leaves no table; the shifts still come from min_cells.
  expect_warning(
    none <- guard_fit(d, table_min_cells = 1e6),
    "too small for a quantile map"
  )
  expect_length(none$quantiles, 0)
  expect_identical(none$pass1$local$effects, base$pass1$local$effects)
  expect_identical(none$settings$table_min_cells, 1e6)
  res <- apply_guard(none, d)
  expect_true(all(is.finite(res$x$M)))
  expect_false(any(res$actions$reason_code == "node_quantile"))
  # A lower min_cells with a table gate of 50 keeps the 50 cell tables of the default.
  low <- guard_fit(d, min_cells = 15, table_min_cells = 50)
  expect_identical(low$quantiles, base$quantiles)
  # bn_extend() reads the table gate from the model.
  e <- extend_setup(table_min_cells = 250)
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  expect_identical(ext$settings$table_min_cells, 250)
  expect_true(any(startsWith(names(ext$quantiles), "b3\r")))
  e_none <- extend_setup(table_min_cells = 1e6)
  expect_length(e_none$model$quantiles, 0)
})

test_that("all three options together fit, apply, round-trip and extend", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  m <- fit_mc(
    d,
    min_cells = 15,
    table_min_cells = 50,
    shift_shrink_k = 100,
    meta_clusters = 2
  )
  res <- apply_guard(m, d)
  expect_true(all(is.finite(res$x$M)))
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(m, f)
  expect_identical(apply_guard(readRDS(f), d)$x, res$x)
  e <- extend_setup(
    grid = c(3, 2),
    meta_clusters = 2,
    shift_shrink_k = 100,
    table_min_cells = 50
  )
  ext <- extend_cells(e$model, e$x, e$samples, e$pop)
  expect_true(any(startsWith(names(ext$quantiles), "b3\r")))
})

test_that("the shift weight is n / (n + k) with n the batch's reference cells in the node", {
  skip_if_not_installed("kohonen")
  d <- guard_sim()
  base <- guard_fit(d)
  k <- 100
  m <- guard_fit(d, shift_shrink_k = k)
  loc <- base$pass1$local$effects
  glob <- base$pass1$global_paired$effects
  g <- glob$estimate[match(
    paste(loc$batch, loc$marker),
    paste(glob$batch, glob$marker)
  )]
  shrunk <- m$pass1$local$effects$estimate
  # Reference cells per (batch, pass-1 node), counted from the fitted pass-1 map.
  nodes <- apply_cells(base$pass1, d$x, d$samples, rep("T", nrow(d$x)))$nodes
  ref_id <- d$samples$sample_id[!is.na(d$samples$reference_id)]
  is_ref <- d$x$sample_id %in% ref_id
  batch <- d$samples$batch[match(d$x$sample_id, d$samples$sample_id)]
  n <- table(batch[is_ref], nodes[is_ref])
  n_ef <- n[cbind(
    match(loc$batch, rownames(n)),
    match(loc$population, colnames(n))
  )]
  want <- g + n_ef / (n_ef + k) * (loc$estimate - g)
  expect_equal(shrunk, want, tolerance = 1e-12)
})

test_that("node shifts of a batch the model has not seen are not shrunk", {
  skip_if_not_installed("kohonen")
  shrunk <- extend_setup(shift_shrink_k = 100)
  plain <- extend_setup()
  late_s <- suppressMessages(apply_cells(
    shrunk$model,
    shrunk$x,
    shrunk$samples,
    shrunk$pop
  ))
  late_p <- suppressMessages(apply_cells(
    plain$model,
    plain$x,
    plain$samples,
    plain$pop
  ))
  b3 <- \(r) {
    e <- r$model$pass1$local$effects
    e[e$batch == "b3", ]
  }
  expect_gt(nrow(b3(late_s)), 0)
  expect_identical(b3(late_s), b3(late_p))
})
