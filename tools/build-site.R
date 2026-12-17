# Purpose: Build the Quarto documentation site with altdoc into docs/, then fail if private material leaked into
#          the site, the public sources, the code, the CI files or the commit messages.
# Run:     Rscript tools/build-site.R   (from the package root; needs quarto on PATH and bridgenorm installed)
# Inputs:
#   DESCRIPTION, README.md, NEWS.md, man/, vignettes/    package sources
#   altdoc/quarto_website.yml                             navbar, theme and sidebar settings
# Outputs:
#   docs/        the site (gitignored on main, deployed from gh-pages); open docs/index.html
#   _quarto/     altdoc's staging copy, removed at the end

# Patterns that must never appear in public files: private notes and folders, local paths, real marker names
# (CD followed by digits), and decision ids of the private log. Extra private terms (data-set names, ID
# formats) live in an untracked file so this script does not publish them.
PRIVATE <- c(
  "experiments/",
  "plans/",
  "/exports/",
  "\\bCD[0-9]+",
  "\\b(LG|ZS|NS|RV|VC|RL|OP|BV|GB|GD)[0-9]+[a-z]?\\b",
  "\\bPB[0-9]+\\b",
  "\\bP2[a-e]\\b"
)
PRIVATE_FILE <- "experiments/leak-patterns.txt" # one extended regex per line; absent on other machines
PUBLIC <- c(
  "docs",
  "README.md",
  "NEWS.md",
  "man",
  "vignettes",
  "tests",
  "DESCRIPTION",
  "R",
  "tools",
  "inst",
  "src",
  ".github"
)
# This file lists the patterns, so it would always match itself.
SELF <- "build-site.R"
# Commit messages that already hit a pattern before the scan covered the log. History is not rewritten, so these
# stay listed here; any other commit with a hit fails the scan.
# The last three messages name internal decision ids only (they removed or mention such ids), no private names.
LOG_ACCEPTED <- c(
  "dba429644a8d0533ebb8208b98e5175d0416e044",
  "2c0c1643f558209be7005af0ddb815c71fddef7b",
  "a806c541dbe1c5cdb5ca91114be5d150b8b1fe80",
  "95d91ebbdb400ccded6ef4358c6fc8e0c1d66550",
  "9f73599f506cea162e44f70f3cb289b4091fa316",
  "94de41e9b381ff6d838a14838986913cf568a794",
  "b0c849e8e58181540cd8981533e176836730bb84",
  "6bbf5c2f5c05b1ede4ceaee5fddb73901aec948b",
  "1c538ab6b1d35373bee00bc61bb5362a039678bf",
  "3df2e819df7a2c89ede614d27e0c707f604dc74e"
)

# Build ------------------------------------------------------------------------

# freeze = FALSE reruns every chunk, so figures always match the code.
altdoc::render_docs(freeze = FALSE, verbose = TRUE)
unlink("_quarto", recursive = TRUE)

# Check for private material ------------------------------------------------

patterns <- c(PRIVATE, if (file.exists(PRIVATE_FILE)) readLines(PRIVATE_FILE))
patterns <- patterns[nzchar(patterns)]
leaks <- unlist(lapply(patterns, function(p) {
  hits <- suppressWarnings(system2(
    "grep",
    c(
      "-rliEI",
      paste0("--exclude=", SELF),
      "--exclude=sessionInfo.txt",
      "-e",
      shQuote(p),
      PUBLIC
    ),
    stdout = TRUE
  )) # exit 1 = no match
  if (length(hits) > 0) paste0(p, ": ", paste(hits, collapse = ", "))
}))

# Commit messages: one grep per commit, so a hit names the commit.
commits <- setdiff(
  system2("git", c("log", "--format=%H"), stdout = TRUE),
  LOG_ACCEPTED
)
log_pattern <- paste(patterns, collapse = "|")
log_leaks <- commits[vapply(
  commits,
  \(h) {
    msg <- system2("git", c("log", "-1", "--format=%B", h), stdout = TRUE)
    any(grepl(log_pattern, msg, ignore.case = TRUE, perl = FALSE))
  },
  logical(1)
)]
if (length(log_leaks) > 0) {
  leaks <- c(leaks, paste0("commit message: ", log_leaks))
}
if (length(leaks) > 0) {
  stop("Private material in public files:\n", paste(leaks, collapse = "\n"))
}
