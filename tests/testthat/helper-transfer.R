# A simulator for bn_transfer(): 6 batches, one bridge donor (2 wells) and 6 study samples per batch, two cell states.
# Marker Lin separates the states; marker M carries the technical shift s_b, which bridges feel fully and study cells
# feel as lambda_true * s_b. Study M also has a condition effect and a donor effect. Truth is M without the shift.
transfer_shift <- c(b1 = 0, b2 = 0.8, b3 = -0.6, b4 = 1.2, b5 = -1, b6 = 0.5)

transfer_sim <- function(
  lambda_true = 1,
  repeated_donors = FALSE,
  aliased_condition = FALSE,
  batches = names(transfer_shift),
  seed = 21
) {
  set.seed(seed)
  donor_effect <- stats::rnorm(8 * length(batches), 0, 0.15)
  samples <- do.call(
    rbind,
    lapply(seq_along(batches), function(i) {
      b <- batches[i]
      data.frame(
        sample_id = c(paste0("r_", b, 1:2), paste0("s_", b, 1:6)),
        batch = b,
        reference_id = c("R1", "R1", rep(NA, 6)),
        aliquot = c("w1", "w2", rep(NA, 6)),
        # Two conditions, balanced in every batch; a per-batch label when aliased with batch.
        condition = c(NA, NA, rep(c("A", "B"), 3)),
        donor = c(
          NA,
          NA,
          if (repeated_donors) paste0("D", 1:6) else paste0("D", b, 1:6)
        ),
        shift = unname(transfer_shift[b]),
        stringsAsFactors = FALSE
      )
    })
  )
  if (aliased_condition) {
    study <- is.na(samples$reference_id)
    samples$condition[study] <- paste0("c_", samples$batch[study])
  }
  samples$donor_effect <- ifelse(
    is.na(samples$donor),
    0,
    if (repeated_donors) {
      stats::rnorm(6, 0, 0.15)[match(samples$donor, paste0("D", 1:6))]
    } else {
      donor_effect[seq_len(nrow(samples))]
    }
  )
  is_study <- is.na(samples$reference_id)
  samples$cond_effect <- ifelse(samples$condition %in% "B", 0.6, 0)
  # Bridges feel the whole shift, study cells lambda_true of it.
  samples$tech <- samples$shift * ifelse(is_study, lambda_true, 1)
  samples$bio <- ifelse(is_study, samples$donor_effect + samples$cond_effect, 0)
  n_state <- ifelse(is_study, 100, 150)
  cells <- do.call(
    rbind,
    lapply(seq_len(nrow(samples)), function(i) {
      s <- samples[i, ]
      n <- n_state[i]
      data.frame(
        sample_id = s$sample_id,
        batch = s$batch,
        reference_id = s$reference_id,
        aliquot = s$aliquot,
        condition = s$condition,
        donor = s$donor,
        Lin = c(stats::rnorm(n, 1, 0.2), stats::rnorm(n, 4, 0.2)),
        M_true = c(stats::rnorm(n, 2, 0.3), stats::rnorm(n, 1, 0.3)) + s$bio,
        tech = s$tech,
        stringsAsFactors = FALSE
      )
    })
  )
  cells$M <- cells$M_true + cells$tech
  truth <- cells$M_true
  cells <- tibble::as_tibble(cells[c(
    "sample_id",
    "batch",
    "reference_id",
    "aliquot",
    "condition",
    "donor",
    "Lin",
    "M"
  )])
  list(cells = cells, truth = truth)
}

# Fit on the bridges (anchor b1) and apply to every cell.
transfer_fit <- function(cells) {
  model <- suppressWarnings(bn_fit(
    cells,
    markers = c("Lin", "M"),
    anchor = "b1",
    transform = list(name = "asinh", cofactor = 5),
    cluster_markers = "Lin",
    grid = c(2, 1),
    seed = 1,
    columns = bn_columns(aliquot = "aliquot"),
    control = bn_control(min_cells = 50, train_cells = 300, rlen = 20)
  ))
  suppressMessages(bn_apply(model, cells))
}
