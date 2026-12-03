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
  "HANDOFF",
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
  "30ab3779b2f4fe499bc3c17d69129e8d10a387e0",
  "a4dab8e4233eefb6e1ce1216f8be0fe910bbf8f7",
  "0605d89bf4ce4a2e5b215614d883df64a50daa49",
  "09bdf2982e1a2385c8afc2efd77dab39a3b6ebd4",
  "0ec6f96b8be930e8abeb640ce39f12e06780855b",
  "501ff16476e2674adc246278dae296e61eed2415",
  "292191d58064b1fde3d243c843c8e11cd9a0085d",
  "ef0abc5966da2cb0b1eaef8d13d3463b7f7e40b1",
  "3880deb192c85ec55955750e350260c0be03a2a3",
  "c75f43a9d1a742c10858c853e42a91324df807f8"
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
    c("-rliEI", paste0("--exclude=", SELF), "-e", shQuote(p), PUBLIC),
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
