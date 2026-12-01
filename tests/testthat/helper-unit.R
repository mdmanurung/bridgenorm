# Small inputs the unit tests can check by hand.

# Four samples in two batches: D1 is a reference in both (aliquots a1, a2 in b1; a3 in b2), s4 is a study sample.
u_samples <- function() {
  data.frame(
    sample_id = c("s1", "s2", "s3", "s4"),
    batch = c("b1", "b1", "b2", "b2"),
    reference_id = c("D1", "D1", "D1", NA),
    aliquot = c("a1", "a2", "a3", NA)
  )
}

# One marker m; 4 cells in each reference sample and 3 in the study sample.
u_toy <- function() {
  samples <- u_samples()
  ids <- rep(samples$sample_id, c(4, 4, 4, 3))
  xm <- matrix(
    c(1, 2, 3, 4, 2, 2, 4, 8, 10, 12, 14, 16, 5, 6, 7),
    ncol = 1,
    dimnames = list(NULL, "m")
  )
  d <- .bn_cells(xm, samples, rep("T", 15), "m", ids)
  list(samples = samples, ids = ids, xm = xm, d = d)
}

# Reference quantile (type 7) of every column of a matrix, one column per marker.
u_quantile_table <- function(xm, probs) {
  out <- vapply(
    seq_len(ncol(xm)),
    function(j) {
      stats::quantile(xm[, j], probs = probs, names = FALSE, type = 7)
    },
    numeric(length(probs))
  )
  matrix(out, nrow = length(probs), dimnames = list(NULL, colnames(xm)))
}

# The node-quantile fit on nodes_sim(): anchor b1, two nodes, markers Lin and M.
u_fit_sim <- function(...) {
  s <- nodes_sim()
  x <- s$x[, c("sample_id", "Lin", "M")]
  args <- utils::modifyList(
    list(
      x = x,
      samples = s$samples,
      population = rep("T", nrow(x)),
      markers = c("Lin", "M"),
      transform = TF,
      anchor = "b1",
      min_cells = 40,
      grid = c(2, 1),
      cluster_markers = "Lin",
      train_cells = 200,
      rlen = 20,
      seed = 1
    ),
    list(...)
  )
  list(
    model = suppressWarnings(do.call(fit_cells, args)),
    x = args$x,
    samples = args$samples,
    pop = args$population
  )
}

# Anchor b1; b2 and b3 share donors with it; b4 shares none. Four cells per sample and population, with
# mean exactly `value`, so the paired effects are differences of the values below.
u_values <- list(
  T = list(
    b1 = c(D1 = 10, D2 = 20),
    b2 = c(D1 = 11, D2 = 23),
    b3 = c(D1 = 9),
    b4 = c(D9 = 40)
  ),
  B = list(
    b1 = c(D1 = 0, D2 = 0),
    b2 = c(D1 = 5, D2 = 5),
    b3 = c(D1 = 1),
    b4 = c(D9 = 3)
  )
)

u_paired_data <- function(extra = NULL) {
  rows <- list()
  samples <- list()
  for (pop in names(u_values)) {
    for (b in names(u_values[[pop]])) {
      for (d in names(u_values[[pop]][[b]])) {
        id <- paste(b, d, sep = "_")
        samples[[id]] <- data.frame(
          sample_id = id,
          batch = b,
          reference_id = d,
          aliquot = id
        )
        rows[[length(rows) + 1]] <- data.frame(
          sample_id = id,
          population = pop,
          m = u_values[[pop]][[b]][[d]] + c(-1, 1, -1, 1) * 0.5
        )
      }
    }
  }
  for (e in extra) {
    samples[[e$id]] <- data.frame(
      sample_id = e$id,
      batch = e$batch,
      reference_id = e$ref,
      aliquot = e$id
    )
    rows[[length(rows) + 1]] <- data.frame(
      sample_id = e$id,
      population = e$pop,
      m = e$values
    )
  }
  x <- do.call(rbind, rows)
  samples <- unique(do.call(rbind, samples))
  rownames(samples) <- NULL
  list(x = x, samples = samples)
}

u_paired_fit <- function() {
  d <- u_paired_data()
  m <- .bn_fit_paired(
    d$x,
    d$samples,
    d$x$population,
    "m",
    TF,
    "b1",
    min_cells = 4,
    unbridged = "abstain",
    sample_ids = d$x$sample_id
  )
  list(model = m, d = d)
}


u_fit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- u_fit_sim()
    }
    cache
  }
})

# A larger simulation for the output pins: 4 batches, 3 bridge donors in 2 aliquots each, 3 cell states,
# 4 markers (m1, m2 separate the states), a batch shift and scale per marker, and 2 study samples per batch.
u_big_sim <- function(n_per = 400) {
  set.seed(2024)
  batches <- paste0("b", 1:4)
  centre <- rbind(A = c(1, 1, 2, 3), B = c(4, 1, 1, 2), C = c(2.5, 4, 3, 1))
  colnames(centre) <- paste0("m", 1:4)
  shift <- rbind(
    b1 = c(0, 0, 0, 0),
    b2 = c(0.3, -0.2, 0.5, 0.1),
    b3 = c(-0.2, 0.4, -0.3, 0.2),
    b4 = c(0.1, 0.1, 0.6, -0.4)
  )
  scale <- rbind(
    b1 = c(1, 1, 1, 1),
    b2 = c(1.1, 0.9, 1.3, 1),
    b3 = c(0.9, 1.2, 0.8, 1.1),
    b4 = c(1, 1, 1.5, 0.7)
  )
  samples <- expand.grid(
    batch = batches,
    kind = c("D1a", "D1b", "D2a", "D2b", "D3a", "D3b", "S1", "S2"),
    stringsAsFactors = FALSE
  )
  samples$sample_id <- paste(samples$batch, samples$kind, sep = "_")
  samples$reference_id <- ifelse(
    grepl("^D", samples$kind),
    substr(samples$kind, 1, 2),
    NA_character_
  )
  samples$aliquot <- ifelse(is.na(samples$reference_id), NA, samples$sample_id)
  samples <- samples[order(samples$batch, samples$kind), ]
  samples <- samples[, c("sample_id", "batch", "reference_id", "aliquot")]
  rownames(samples) <- NULL
  donor_off <- c(D1 = 0, D2 = 0.25, D3 = -0.25)
  cells <- do.call(
    rbind,
    lapply(seq_len(nrow(samples)), function(i) {
      b <- samples$batch[i]
      state <- sample(
        rownames(centre),
        n_per,
        replace = TRUE,
        prob = c(0.5, 0.3, 0.2)
      )
      off <- if (is.na(samples$reference_id[i])) {
        0.1
      } else {
        donor_off[[samples$reference_id[i]]]
      }
      truth <- centre[state, , drop = FALSE] +
        off +
        matrix(stats::rnorm(n_per * 4, 0, 0.4), n_per, 4)
      obs <- sweep(sweep(truth, 2, scale[b, ], "*"), 2, shift[b, ], "+")
      data.frame(sample_id = samples$sample_id[i], obs)
    })
  )
  list(x = cells, samples = samples)
}

# bn_apply() for known batches, written cell by cell from the model's stored effects, maps and tables.
u_oracle_apply <- function(model, d, markers = c("Lin", "M")) {
  effect <- function(m, batch, pop, marker) {
    e <- m$effects
    v <- e$estimate[e$batch == batch & e$population == pop & e$marker == marker]
    if (length(v) == 1 && !is.na(v)) v else NA_real_
  }
  nearest <- function(mapped, map) {
    z <- sweep(sweep(mapped, 2, map$centre), 2, map$scale, "/")
    apply(z, 1, function(r) which.min(colSums((t(map$nodes) - r)^2)))
  }
  one_pass <- function(p, v, batch) {
    g <- p$global_paired
    cm <- p$map$cluster_markers
    mapped <- v[, cm, drop = FALSE]
    for (i in seq_len(nrow(v))) {
      for (m in cm) {
        e <- effect(g, batch[i], "T", m)
        if (!is.na(e)) mapped[i, m] <- v[i, m] - e
      }
    }
    node <- p$map$labels[nearest(mapped, p$map)]
    out <- v
    for (i in seq_len(nrow(v))) {
      for (m in markers) {
        e <- effect(p$local, batch[i], node[i], m)
        if (is.na(e) && p$settings$fallback == "global") {
          e <- effect(g, batch[i], "T", m)
        }
        if (!is.na(e)) out[i, m] <- v[i, m] - e
      }
    }
    list(x = out, nodes = node)
  }
  batch <- d$batch
  v0 <- as.matrix(d[markers])
  p1 <- one_pass(model$pass1, v0, batch)
  p2 <- one_pass(model$pass2, p1$x, batch)
  out <- p2$x
  anchor <- model$anchor
  for (i in seq_len(nrow(v0))) {
    qb <- model$quantiles[[paste(batch[i], p2$nodes[i], sep = "\r")]]
    qa <- model$quantiles[[paste(anchor, p2$nodes[i], sep = "\r")]]
    if (is.null(qb) || is.null(qa)) {
      next
    }
    for (m in markers) {
      xs <- qb[, m]
      ys <- qa[, m]
      if (length(unique(xs)) < 2) {
        next
      }
      val <- p1$x[i, m]
      n <- length(xs)
      out[i, m] <- if (val < xs[1]) {
        val + ys[1] - xs[1]
      } else if (val > xs[n]) {
        val + ys[n] - xs[n]
      } else {
        j <- min(findInterval(val, xs), n - 1)
        ys[j] + (val - xs[j]) * (ys[j + 1] - ys[j]) / (xs[j + 1] - xs[j])
      }
    }
  }
  list(x = out, nodes = p2$nodes)
}


u_big_fit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      s <- u_big_sim()
      d <- build_cells(s$x, s$samples, rep("T", nrow(s$x)))
      m <- bn_fit(
        d,
        markers = paste0("m", 1:4),
        anchor = "b1",
        transform = TF,
        cluster_markers = c("m1", "m2"),
        grid = c(3, 3),
        seed = 7,
        columns = bn_columns(aliquot = "aliquot", population = "population"),
        control = bn_control(min_cells = 50, train_cells = 400, rlen = 30)
      )
      cache <<- list(model = m, d = d, result = bn_apply(m, d))
    }
    cache
  }
})
