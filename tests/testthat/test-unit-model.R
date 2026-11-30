test_that(".bn_canonical keeps names, dim and dimnames and drops everything else", {
  x <- structure(
    1:4,
    dim = c(2L, 2L),
    dimnames = list(c("a", "b"), c("c", "d")),
    extra = "gone",
    class = "foo"
  )
  out <- .bn_canonical(x)
  expect_identical(
    attributes(out),
    list(dim = c(2L, 2L), dimnames = list(c("a", "b"), c("c", "d")))
  )
  v <- structure(c(a = 1, b = 2), note = "gone")
  expect_identical(attributes(.bn_canonical(v)), list(names = c("a", "b")))
  f <- factor(c("u", "v", "u"))
  expect_identical(.bn_canonical(f), c(1L, 2L, 1L))
})

test_that(".bn_canonical turns a data frame into a plain list and removes 'created' at every level", {
  df <- tibble::tibble(a = 1:2, b = c("x", "y"))
  out <- .bn_canonical(df)
  expect_identical(out, list(a = 1:2, b = c("x", "y")))
  nested <- list(
    created = "now",
    keep = list(created = "then", v = 1),
    other = df
  )
  out2 <- .bn_canonical(nested)
  expect_identical(names(out2), c("keep", "other"))
  expect_identical(names(out2$keep), "v")
  expect_identical(out2$other, list(a = 1:2, b = c("x", "y")))
  # an unnamed list is kept as it is
  expect_identical(.bn_canonical(list(1, "a")), list(1, "a"))
})

test_that(".bn_digest is a 32-character hash that ignores 'created', the digest field and classes", {
  f <- u_paired_fit()$model
  dg <- .bn_digest(f)
  expect_match(dg, "^[0-9a-f]{32}$")
  expect_identical(dg, f$digest)
  g <- f
  g$created <- "another time"
  g$digest <- "x"
  expect_identical(.bn_digest(g), dg)
  h <- f
  h$effects <- tibble::as_tibble(as.data.frame(h$effects))
  expect_identical(.bn_digest(h), dg)
  attr(h$markers, "note") <- "ignored"
  expect_identical(.bn_digest(h), dg)
})

test_that(".bn_digest changes with any content, down to the last bit of a double", {
  f <- u_paired_fit()$model
  dg <- .bn_digest(f)
  a <- f
  a$effects$estimate[2] <- a$effects$estimate[2] + 1e-12
  expect_false(identical(.bn_digest(a), dg))
  b <- f
  b$anchor <- "b2"
  expect_false(identical(.bn_digest(b), dg))
  c1 <- f
  c1$markers <- "n"
  expect_false(identical(.bn_digest(c1), dg))
  d <- f
  d$min_cells <- 5L
  expect_false(identical(.bn_digest(d), dg))
  e <- f
  e$parent_digest <- "abc"
  expect_false(identical(.bn_digest(e), dg))
  # a value of 0.1 + 0.2 is not 0.3 for the digest either
  g <- f
  g$effects$estimate[2] <- 0.1 + 0.2
  g2 <- g
  g2$effects$estimate[2] <- 0.3
  expect_false(identical(.bn_digest(g), .bn_digest(g2)))
})

test_that(".bn_freeze stores the fixed field list, sorted batches and populations", {
  f <- u_paired_fit()$model
  expect_equal(names(f), .bn_model_fields)
  expect_s3_class(f, c("bn_paired_model", "bn_model"), exact = TRUE)
  expect_equal(f$schema_version, "bn_paired_model/1")
  expect_equal(f$method, "paired_shift")
  expect_equal(f$known_batches, c("b1", "b2", "b3", "b4"))
  expect_equal(f$population_levels, c("B", "T"))
  expect_identical(f$min_cells, 4L)
  expect_equal(f$markers, "m")
  expect_equal(f$settings, list(unbridged = "abstain", target = "anchor"))
  expect_equal(f$aliquot_source, "aliquot column")
  expect_true(is.na(f$parent_digest))
  expect_named(f$software, c("R", "bridgenorm"))
  expect_equal(f$software$R, R.version.string)
  expect_match(
    f$created,
    "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}"
  )
})

test_that(".bn_validate accepts an intact model and names what is wrong with others", {
  f <- u_paired_fit()$model
  expect_invisible(.bn_validate(f))
  expect_error(
    .bn_validate(unclass(f)),
    "'model' must be a bn_paired_model.",
    fixed = TRUE
  )
  fewer <- f
  fewer$effects <- NULL
  fewer$anchor <- NULL
  expect_error(
    .bn_validate(fewer),
    "Model is missing field(s): anchor, effects.",
    fixed = TRUE
  )
  old <- f
  old$schema_version <- "bn_paired_model/0"
  expect_error(
    .bn_validate(old),
    "Unsupported schema_version 'bn_paired_model/0'; this package reads 'bn_paired_model/1'.",
    fixed = TRUE
  )
  cols <- f
  cols$effects$estimate <- NULL
  expect_error(
    .bn_validate(cols),
    "Model 'effects' lacks required columns.",
    fixed = TRUE
  )
  bad <- f
  bad$effects$estimate[2] <- bad$effects$estimate[2] + 1
  expect_error(
    .bn_validate(bad),
    "Digest mismatch: the model changed after it was frozen. Refit, or read the original file.",
    fixed = TRUE
  )
})

test_that(".bn_validate_any sends each model class to its own check", {
  f <- u_paired_fit()$model
  expect_invisible(.bn_validate_any(f))
  m <- u_fit()$model
  expect_invisible(.bn_validate_any(m))
  expect_invisible(.bn_validate_any(m$pass1))
  bad <- m
  bad$pass1$map$nodes[1, 1] <- bad$pass1$map$nodes[1, 1] + 1
  expect_error(.bn_validate_any(bad), "Digest mismatch")
  expect_error(
    .bn_validate_any(structure(list(), class = "bn_model")),
    "'model' must be a bn_paired_model.",
    fixed = TRUE
  )
})

test_that(".bn_set_columns stores the column names and refreezes the digest", {
  f <- u_paired_fit()$model
  cols <- .bn_columns(
    "sample_id",
    "batch",
    "reference_id",
    "aliquot",
    "population"
  )
  g <- .bn_set_columns(f, cols)
  expect_identical(g$columns, cols)
  expect_false(identical(g$digest, f$digest))
  expect_identical(g$digest, .bn_digest(g))
  expect_invisible(.bn_validate(g))
})

test_that(".bn_check_model refuses what bn_fit() did not make", {
  m <- u_fit()$model
  expect_invisible(.bn_check_model(m))
  expect_error(
    .bn_check_model(list()),
    "'model' must come from bn_fit().",
    fixed = TRUE
  )
  expect_error(
    .bn_check_model(u_paired_fit()$model),
    "'model' has no column names; refit with bn_fit().",
    fixed = TRUE
  )
  bad <- m
  bad$settings$min_cells <- 1
  expect_error(.bn_check_model(bad), "Digest mismatch")
})

test_that(".bn_pkg_version is the installed version or NA", {
  v <- .bn_pkg_version()
  expect_true(is.na(v) || grepl("^[0-9]+([.-][0-9]+)+$", v))
})
