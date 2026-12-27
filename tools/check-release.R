# Purpose: Verify release metadata consistency across DESCRIPTION, CITATION.cff, codemeta.json, and NEWS.md.
# Run:     Rscript tools/check-release.R   (from the package root)
# Inputs:  DESCRIPTION, CITATION.cff, codemeta.json, NEWS.md, .Rbuildignore
# Outputs: Prints version summary; stops with non-zero exit on any mismatch.

# Read metadata ----------------------------------------------------------------

desc <- read.dcf("DESCRIPTION")
desc_ver <- unname(desc[1, "Version"])
desc_date <- unname(desc[1, "Date"])

cff_lines <- readLines("CITATION.cff")
cff_ver <- sub(
  "^version:\\s*",
  "",
  grep("^version:", cff_lines, value = TRUE)[1]
)
cff_date <- gsub(
  "[\"']",
  "",
  sub(
    "^date-released:\\s*",
    "",
    grep("^date-released:", cff_lines, value = TRUE)[1]
  )
)

cm_lines <- readLines("codemeta.json")
cm_ver <- sub(
  '.*"version"\\s*:\\s*"([^"]+)".*',
  "\\1",
  grep('"version"', cm_lines, value = TRUE)[1]
)
cm_date <- sub(
  '.*"dateModified"\\s*:\\s*"([^"]+)".*',
  "\\1",
  grep('"dateModified"', cm_lines, value = TRUE)[1]
)

news_lines <- readLines("NEWS.md")
news_head <- grep("^# bridgenorm ", news_lines, value = TRUE)[1]
news_ver <- sub("^# bridgenorm\\s+", "", news_head)

# Check consistency ------------------------------------------------------------

versions <- c(
  DESCRIPTION = desc_ver,
  CITATION.cff = cff_ver,
  codemeta.json = cm_ver,
  NEWS.md = news_ver
)
dates <- c(
  DESCRIPTION = desc_date,
  CITATION.cff = cff_date,
  codemeta.json = cm_date
)

if (length(unique(versions)) != 1L) {
  stop(
    "Version mismatch:\n",
    paste(sprintf("  %s: %s", names(versions), versions), collapse = "\n"),
    call. = FALSE
  )
}
if (length(unique(dates)) != 1L) {
  stop(
    "Date mismatch:\n",
    paste(sprintf("  %s: %s", names(dates), dates), collapse = "\n"),
    call. = FALSE
  )
}

rbuildignore <- readLines(".Rbuildignore")
required_ignores <- c("^RELEASE-PLAN\\.md$", "^HANDOFF\\.md$")
missing_ignores <- setdiff(required_ignores, rbuildignore)
if (length(missing_ignores) > 0L) {
  stop(
    ".Rbuildignore is missing required entries:\n",
    paste(sprintf("  %s", missing_ignores), collapse = "\n"),
    call. = FALSE
  )
}

cat(sprintf(
  "Release metadata aligned: bridgenorm %s (%s)\n",
  desc_ver,
  desc_date
))
