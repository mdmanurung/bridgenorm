test_that(".bn_summaries gives the aliquot mean and var(cells) / n", {
  u <- u_toy()
  s <- .bn_summaries(u$d$xm, u$d$cells, 4L)$summ
  expect_equal(nrow(s), 3)
  expect_named(
    s,
    c(
      "reference_id",
      "aliquot",
      "batch",
      "population",
      "marker",
      "value",
      "n_cells",
      "var_mean"
    )
  )
  by_aliquot <- function(a) s[s$aliquot == a, ]
  # a1: cells 1 2 3 4; a2: 2 2 4 8; a3: 10 12 14 16
  expect_equal(by_aliquot("a1")$value, 2.5)
  expect_equal(by_aliquot("a2")$value, 4)
  expect_equal(by_aliquot("a3")$value, 13)
  expect_equal(by_aliquot("a1")$var_mean, 5 / 3 / 4)
  expect_equal(by_aliquot("a2")$var_mean, 8 / 4)
  expect_equal(by_aliquot("a3")$var_mean, 20 / 3 / 4)
  expect_equal(s$n_cells, c(4L, 4L, 4L))
  expect_type(s$n_cells, "integer")
  expect_equal(by_aliquot("a3")$batch, "b2")
})

test_that(".bn_summaries leaves study cells out", {
  u <- u_toy()
  s <- .bn_summaries(u$d$xm, u$d$cells, 1L)
  expect_setequal(s$summ$aliquot, c("a1", "a2", "a3"))
  expect_equal(nrow(s$excluded), 0)
})

test_that(".bn_summaries excludes an aliquot below min_cells and says why", {
  u <- u_toy()
  keep <- u$ids != "s2" | seq_along(u$ids) %in% 5:7
  xm <- u$xm[keep, , drop = FALSE]
  d <- .bn_cells(xm, u$samples, rep("T", nrow(xm)), "m", u$ids[keep])
  out <- .bn_summaries(d$xm, d$cells, 4L)
  expect_setequal(out$summ$aliquot, c("a1", "a3"))
  expect_equal(out$excluded$aliquot, "a2")
  expect_equal(out$excluded$n_cells, 3L)
  expect_equal(
    out$excluded$reason,
    "3 cell(s), below min_cells = 4; excluded from the effect estimate."
  )
  expect_named(
    out$excluded,
    c("reference_id", "aliquot", "batch", "population", "n_cells", "reason")
  )
})

test_that(".bn_summaries with every aliquot below min_cells returns no summary", {
  u <- u_toy()
  out <- .bn_summaries(u$d$xm, u$d$cells, 5L)
  expect_equal(nrow(out$summ), 0)
  expect_equal(nrow(out$excluded), 3)
  expect_setequal(out$excluded$aliquot, c("a1", "a2", "a3"))
  expect_equal(out$excluded$n_cells, c(4L, 4L, 4L))
})

test_that(".bn_summaries without a reference cell returns empty tables", {
  u <- u_toy()
  samples <- u$samples
  samples$reference_id <- NA_character_
  d <- .bn_cells(u$xm, samples, rep("T", 15), "m", u$ids)
  out <- .bn_summaries(d$xm, d$cells, 1L)
  expect_equal(nrow(out$summ), 0)
  expect_equal(nrow(out$excluded), 0)
  expect_equal(
    names(out$summ),
    names(.bn_summaries(u$d$xm, u$d$cells, 1L)$summ)
  )
  expect_equal(names(out$excluded), names(.bn_empty_excluded()))
})

test_that(".bn_summaries lists every marker of every summary, and one population at a time", {
  samples <- u_samples()[1:2, ]
  ids <- rep(c("s1", "s2"), each = 4)
  xm <- cbind(
    p = c(1, 2, 3, 4, 10, 20, 30, 40),
    q = c(0, 0, 0, 0, 1, 1, 1, 1)
  )
  pop <- rep(c("T", "T", "B", "B"), 2)
  d <- .bn_cells(xm, samples, pop, c("p", "q"), ids)
  s <- .bn_summaries(d$xm, d$cells, 2L)$summ
  expect_equal(nrow(s), 2 * 2 * 2)
  pick <- function(a, pp, m) {
    s$value[s$aliquot == a & s$population == pp & s$marker == m]
  }
  expect_equal(pick("a1", "T", "p"), 1.5)
  expect_equal(pick("a1", "B", "p"), 3.5)
  expect_equal(pick("a2", "T", "p"), 15)
  expect_equal(pick("a2", "B", "p"), 35)
  expect_equal(pick("a1", "B", "q"), 0)
  expect_equal(pick("a2", "T", "q"), 1)
  # markers run fastest, in the order of the marker matrix
  expect_equal(s$marker, rep(c("p", "q"), 4))
})

test_that(".bn_summaries does not depend on the order of the cells", {
  u <- u_toy()
  set.seed(3)
  o <- sample(nrow(u$xm))
  d2 <- .bn_cells(
    u$xm[o, , drop = FALSE],
    u$samples,
    rep("T", 15),
    "m",
    u$ids[o]
  )
  a <- .bn_summaries(u$d$xm, u$d$cells, 4L)$summ
  b <- .bn_summaries(d2$xm, d2$cells, 4L)$summ
  a <- a[order(a$aliquot), ]
  b <- b[order(b$aliquot), ]
  expect_equal(a$value, b$value)
  expect_equal(a$var_mean, b$var_mean)
})

test_that(".bn_donor_level averages aliquots with equal weight, not by cells", {
  u <- u_toy()
  s <- .bn_summaries(u$d$xm, u$d$cells, 4L)$summ
  dl <- .bn_donor_level(s)
  expect_equal(nrow(dl), 2)
  expect_named(
    dl,
    c("reference_id", "batch", "population", "marker", "value", "n_aliquots")
  )
  expect_equal(dl$value[dl$batch == "b1"], (2.5 + 4) / 2)
  expect_equal(dl$n_aliquots[dl$batch == "b1"], 2L)
  expect_equal(dl$value[dl$batch == "b2"], 13)
  expect_equal(dl$n_aliquots[dl$batch == "b2"], 1L)
  # unequal cell counts do not change the weight of an aliquot
  s$n_cells <- c(400L, 4L, 4L)
  expect_equal(.bn_donor_level(s)$value, dl$value)
})

test_that(".bn_targets with target anchor are the anchor's donor summaries", {
  u <- u_toy()
  dl <- .bn_donor_level(.bn_summaries(u$d$xm, u$d$cells, 4L)$summ)
  tg <- .bn_targets(dl, "b1")
  expect_equal(nrow(tg), 1)
  expect_named(
    tg,
    c("reference_id", "population", "marker", "target", "n_aliquots_anchor")
  )
  expect_equal(tg$target, 3.25)
  expect_equal(tg$n_aliquots_anchor, 2L)
  expect_error(
    .bn_targets(dl, "zz"),
    "Anchor batch 'zz' has no reference summary.",
    fixed = TRUE
  )
})

u_donors <- function() {
  tibble::tibble(
    reference_id = rep(c("D1", "D2"), 3),
    batch = rep(c("b1", "b2", "b3"), each = 2),
    population = "T",
    marker = "m",
    value = c(2, 10, 5, 15, 8, 12),
    n_aliquots = c(1L, 2L, 3L, 1L, 2L, 2L)
  )
}

test_that(".bn_targets with target virtual average over the goal batches", {
  dl <- u_donors()
  # a virtual target's columns carry names (the grouping keys); only the values count
  col <- function(tg, id, name) unname(tg[[name]][tg$reference_id == id])
  all_b <- .bn_targets(dl, "b1", "virtual")
  expect_equal(col(all_b, "D1", "target"), mean(c(2, 5, 8)))
  expect_equal(col(all_b, "D2", "target"), mean(c(10, 15, 12)))
  expect_equal(col(all_b, "D1", "n_aliquots_anchor"), 6L)
  expect_equal(col(all_b, "D2", "n_aliquots_anchor"), 5L)
  goal <- .bn_targets(dl, "b1", "virtual", goal = c("b2", "b3"))
  expect_equal(col(goal, "D1", "target"), 6.5)
  expect_equal(col(goal, "D2", "target"), 13.5)
  expect_equal(col(goal, "D1", "n_aliquots_anchor"), 5L)
})

test_that(".bn_targets stops when the goal lacks a summary the anchor has, or drops it", {
  dl <- u_donors()
  dl <- dl[!(dl$reference_id == "D2" & dl$batch %in% c("b2", "b3")), ]
  expect_error(
    .bn_targets(dl, "b1", "virtual", goal = c("b2", "b3")),
    "no reference summary for 1",
    fixed = TRUE
  )
  kept <- .bn_targets(
    dl,
    "b1",
    "virtual",
    goal = c("b2", "b3"),
    lacking = "drop"
  )
  expect_equal(kept$reference_id, "D1")
  expect_equal(unname(kept$target), 6.5)
})

test_that(".bn_paired_effects is the mean of donor differences with se = sd / sqrt(n)", {
  dl <- u_donors()
  tg <- .bn_targets(dl, "b1")
  eff <- .bn_paired_effects(dl, tg, "fit")
  b2 <- eff[eff$batch == "b2", ]
  # differences to the anchor: D1 3, D2 5
  expect_equal(b2$estimate, 4)
  expect_equal(b2$se_donor, sqrt(2) / sqrt(2))
  expect_equal(b2$df, 1)
  expect_equal(b2$n_donors, 2L)
  expect_equal(b2$n_aliquots, 4L)
  expect_equal(b2$n_aliquots_anchor, 3L)
  expect_equal(b2$support, "paired_reference")
  expect_equal(b2$source, "fit")
  b3 <- eff[eff$batch == "b3", ]
  # differences: D1 6, D2 2
  expect_equal(b3$estimate, 4)
  expect_equal(b3$se_donor, stats::sd(c(6, 2)) / sqrt(2))
  expect_equal(eff$estimate[eff$batch == "b1"], 0)
  expect_equal(nrow(eff), 3)
})

test_that(".bn_paired_effects has no se with one donor", {
  dl <- u_donors()[c(1, 3, 5), ]
  eff <- .bn_paired_effects(dl, .bn_targets(dl, "b1"), "integrate")
  expect_true(all(is.na(eff$se_donor)))
  expect_true(all(is.na(eff$df)))
  expect_equal(eff$estimate[eff$batch == "b3"], 6)
  expect_equal(unique(eff$source), "integrate")
})

test_that(".bn_paired_effects returns the empty effects table without a shared reference", {
  dl <- u_donors()
  tg <- tibble::tibble(
    reference_id = "D9",
    population = "T",
    marker = "m",
    target = 1,
    n_aliquots_anchor = 1L
  )
  eff <- .bn_paired_effects(dl, tg, "fit")
  expect_equal(nrow(eff), 0)
  expect_equal(names(eff), .bn_effect_cols)
  expect_equal(names(.bn_empty_effects()), .bn_effect_cols)
})
