# Tests that pin the current output say so in their description. The values come from a run of this
# package on the data built by the helpers; the tolerance covers platform differences in the last digits.

test_that("pins the current output: a small fit's maps, shifts and tables", {
  f <- u_fit()
  m <- f$model
  tol <- 1e-6
  expect_equal(
    unname(m$pass1$map$nodes[, 1]),
    c(1.01338058, -0.97976847),
    tolerance = tol
  )
  expect_equal(
    unname(m$pass2$map$nodes[, 1]),
    c(1.0134959, -0.97984696),
    tolerance = tol
  )
  expect_equal(
    m$pass1$global_paired$effects$estimate,
    c(0, 0, 0.0002014772621, 0.09460566726, 0.01297550239, 0.1982778567),
    tolerance = tol
  )
  expect_equal(
    m$pass1$local$effects$estimate,
    c(
      0,
      0,
      0,
      0,
      0.01100152004,
      -0.3118436995,
      -0.01059856552,
      0.501055034,
      0.01828894679,
      0.1890003877,
      0.007662057993,
      0.2075553256
    ),
    tolerance = tol
  )
  expect_equal(
    unname(m$quantiles[["b2\rSOM1"]][c(1, 6, 11, 16, 21), ]),
    matrix(
      c(
        3.637407,
        3.877987,
        4.005307,
        4.119156,
        4.383580,
        0.8673682,
        0.9990853,
        1.0596006,
        1.1199124,
        1.2486472
      ),
      5
    ),
    tolerance = 1e-5
  )
  expect_equal(
    unname(m$quantiles[["b3\rSOM2"]][c(1, 11, 21), ]),
    matrix(
      c(
        0.581340,
        1.006162,
        1.376153,
        1.885090,
        2.050487,
        2.214811
      ),
      3
    ),
    tolerance = 1e-5
  )
  expect_equal(
    unname(m$target_curve[c(1, 11, 21), ]),
    matrix(
      c(
        0.6827343,
        2.4742248,
        4.3070763,
        0.8808557,
        1.5672454,
        2.2093002
      ),
      3
    ),
    tolerance = 1e-5
  )
})

test_that("pins the current output: a small fit's corrected cells", {
  f <- u_fit()
  d <- build_cells(f$x, f$samples, f$pop)
  r <- bn_apply(f$model, d)
  tol <- 1e-6
  mean_sd <- function(b) {
    i <- d$batch == b
    c(
      colMeans(r$x[i, c("Lin", "M")]),
      vapply(r$x[i, c("Lin", "M")], stats::sd, numeric(1))
    )
  }
  expect_equal(
    unname(mean_sd("b1")),
    c(2.497316, 1.554126, 1.510391, 0.5102642),
    tolerance = tol
  )
  expect_equal(
    unname(mean_sd("b2")),
    c(2.4924709, 1.5410617, 1.5075380, 0.5058840),
    tolerance = tol
  )
  expect_equal(
    unname(mean_sd("b3")),
    c(2.4964411, 1.5359420, 1.5087062, 0.5086413),
    tolerance = tol
  )
  expect_equal(
    r$x$M[c(1, 400, 800, 1200, 2000)],
    c(
      1.840408462,
      2.088823131,
      0.911081684,
      1.185892604,
      1.225408719
    ),
    tolerance = tol
  )
  expect_equal(sum(r$x$M), 3701.7787, tolerance = 1e-4)
  expect_equal(sum(r$x$Lin), 5988.4103, tolerance = 1e-4)
  counts <- table(r$nodes, d$batch)
  expect_equal(
    as.vector(counts),
    c(300, 300, 450, 450, 450, 450),
    ignore_attr = TRUE
  )
})

test_that("pins the current output: a larger fit's bridge-corrected batch means and spreads", {
  b <- u_big_fit()
  res <- bn_apply(b$model, b$d, min_batches = 99)
  mk <- paste0("m", 1:4)
  # a cell on the border of two nodes may fall in the other node on another platform; it moves a batch mean by
  # about 1e-4, so these pins are loose
  tol <- 1e-3
  stat <- function(batch, f) {
    vapply(
      mk,
      \(m) f(res$x[[m]][b$d$batch == batch]),
      numeric(1),
      USE.NAMES = FALSE
    )
  }
  expect_equal(
    stat("b1", mean),
    c(2.214891, 1.624152, 1.915573, 2.32881),
    tolerance = tol
  )
  expect_equal(
    stat("b1", stats::sd),
    c(1.377565, 1.275863, 0.8236721, 0.9011699),
    tolerance = tol
  )
  expect_equal(
    stat("b2", mean),
    c(2.202171, 1.630976, 1.921460, 2.325615),
    tolerance = tol
  )
  expect_equal(
    stat("b2", stats::sd),
    c(1.3873550, 1.2637005, 0.8375173, 0.9061028),
    tolerance = tol
  )
  expect_equal(
    stat("b3", mean),
    c(2.216723, 1.639820, 1.925355, 2.325054),
    tolerance = tol
  )
  expect_equal(
    stat("b3", stats::sd),
    c(1.3655531, 1.2997036, 0.8219430, 0.9095981),
    tolerance = tol
  )
  expect_equal(
    stat("b4", mean),
    c(2.2199, 1.6423, 1.9213, 2.3213),
    tolerance = tol
  )
  expect_equal(
    stat("b4", stats::sd),
    c(1.3861, 1.2714, 0.8446, 0.8955),
    tolerance = tol
  )
  expect_equal(
    vapply(mk, \(m) sum(res$x[[m]]), numeric(1), USE.NAMES = FALSE),
    c(28348.2, 20862.89, 24569.21, 29758.41),
    tolerance = 1e-3
  )
})

test_that("pins the current output: a larger fit's node counts, tables and actions", {
  b <- u_big_fit()
  counts <- table(b$result$nodes, b$d$batch)
  want <- matrix(
    c(
      170,
      305,
      293,
      469,
      374,
      282,
      462,
      489,
      356,
      131,
      273,
      381,
      423,
      384,
      317,
      423,
      552,
      316,
      309,
      314,
      182,
      470,
      328,
      228,
      504,
      428,
      437,
      127,
      338,
      306,
      411,
      432,
      225,
      442,
      529,
      390
    ),
    nrow = 9
  )
  # a cell on the border of two nodes may fall either way on another platform
  expect_lte(max(abs(unclass(counts) - want)), 3)
  expect_equal(sum(counts), 12800)
  expect_length(b$model$quantiles, 36)
  expect_equal(
    unname(b$model$quantiles[["b3\rSOM2"]][c(1, 11, 21), ]),
    matrix(
      c(
        1.284501,
        1.476578,
        1.911732,
        1.0306723,
        1.3022960,
        1.8024560,
        1.280368,
        2.072886,
        2.670110,
        2.406176,
        3.109718,
        3.857628
      ),
      3
    ),
    tolerance = 1e-3
  )
  expect_equal(
    unname(b$model$pass1$global_paired$effects$estimate[5:8]),
    c(0.549, -0.361, 1.06, 0.102),
    tolerance = 0.01
  )
  acts <- table(b$result$actions$action, b$result$actions$reason_code)
  expect_equal(acts[["apply", "frozen_effect"]], 120)
  expect_equal(acts[["apply", "node_fallback_global"]], 24)
  expect_equal(acts[["apply", "node_quantile"]], 144)
})

test_that("the larger fit's bridge corrections equal a cell-by-cell reading of the model on a sample of cells", {
  b <- u_big_fit()
  mk <- paste0("m", 1:4)
  pick <- seq(1, nrow(b$d), by = 23)
  d <- b$d[pick, ]
  ora <- u_oracle_apply(b$model, d, markers = mk)
  bridge_only <- bn_apply(b$model, b$d, min_batches = 99)
  expect_equal(
    as.matrix(bridge_only$x[pick, mk]),
    ora$x,
    ignore_attr = TRUE,
    tolerance = 1e-9
  )
  expect_equal(b$result$nodes[pick], ora$nodes)
  # Reference cells in b$result match the bridge-only oracle exactly.
  ref_pick <- pick[!is.na(d$reference_id)]
  expect_equal(
    as.matrix(b$result$x[ref_pick, mk]),
    ora$x[!is.na(d$reference_id), , drop = FALSE],
    ignore_attr = TRUE,
    tolerance = 1e-9
  )
})

test_that("bn_apply on a subset of the larger table gives the bridge corrections of the full table", {
  b <- u_big_fit()
  mk <- paste0("m", 1:4)
  rows <- which(b$d$sample_id %in% c("b2_D2a", "b4_S1", "b3_D3b"))
  part <- bn_apply(b$model, b$d[rows, ])
  bridge_only <- bn_apply(b$model, b$d, min_batches = 99)
  expect_equal(
    part$x[mk],
    bridge_only$x[rows, mk],
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_equal(part$nodes, b$result$nodes[rows])
})
