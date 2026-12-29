# bn_explore(): a Shiny app that refits on a subsample and shows the check, coverage, EMD and variance.

# Stop with a clear message when a suggested package is missing.
.bn_need_packages <- function(pkgs, what) {
  absent <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent) > 0) {
    stop(
      sprintf(
        "%s needs the %s package%s. Install it with install.packages().",
        what,
        paste(absent, collapse = ", "),
        if (length(absent) > 1) "s" else ""
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Up to n cells per sample, drawn with `seed`; rows keep their order. The caller's random stream is restored.
.bn_subsample <- function(x, sample_col, n, seed) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit(
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    },
    add = TRUE
  )
  set.seed(
    seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  ids <- as.character(x[[sample_col]])
  by_sample <- split(
    seq_along(ids),
    factor(ids, levels = sort(unique(ids), method = "radix"))
  )
  keep <- unlist(
    lapply(by_sample, function(i) i[sample.int(length(i), min(n, length(i)))]),
    use.names = FALSE
  )
  x[sort(keep), , drop = FALSE]
}

# The bn_control() call that gives `control`, every setting spelled out.
.bn_control_call <- function(control) {
  probs <- control$quantile_probs
  even <- length(probs) >= 2 &&
    isTRUE(all.equal(probs, seq(0.025, 0.975, length.out = length(probs))))
  probs_txt <- if (even) {
    sprintf("seq(0.025, 0.975, length.out = %d)", length(probs))
  } else {
    paste(deparse(probs), collapse = "")
  }
  val <- function(v) paste(deparse(v), collapse = "")
  sprintf(
    "bn_control(min_cells = %s, unbridged = %s, train_cells = %s, rlen = %s, fallback = %s, quantile_probs = %s, shrink_k = %s, shrink_target = %s, interp = %s)",
    val(control$min_cells),
    val(control$unbridged),
    val(control$train_cells),
    val(control$rlen),
    val(control$fallback),
    probs_txt,
    val(control$shrink_k),
    val(control$shrink_target),
    val(control$interp)
  )
}

#' Try settings on a subsample in a Shiny app
#'
#' \code{bn_explore()} opens an app that fits, applies and evaluates a model on a
#' subsample of \code{x}, so you can try settings before the full fit. A sidebar
#' holds the \code{\link{bn_control}} settings, and the Refit button refits with
#' them. Tabs show the \code{\link{bn_check}} plots, the action coverage, the
#' bridge EMD and the batch variance, as \code{\link{bn_evaluate}} reports them.
#' The app prints the exact \code{bn_control()} call to copy into your script.
#'
#' @details
#' The app refits on up to \code{cells_per_sample} cells per sample, drawn with
#' \code{seed}, so its numbers differ from a fit on all cells. Use it to see what a
#' setting does, then fit on the full data.
#'
#' @param x Data frame with one row per cell, as for \code{\link{bn_fit}}.
#' @param markers,anchor,transform,cluster_markers,grid As for
#'   \code{\link{bn_fit}}. \code{cluster_markers} and \code{grid} have no default.
#' @param columns Names of the columns of \code{x}, from \code{\link{bn_columns}}.
#' @param control The starting values of the sidebar, from
#'   \code{\link{bn_control}}. In the sidebar, \code{quantile_probs} is a count of
#'   evenly spaced probabilities between 0.025 and 0.975.
#' @param covariates \code{NULL} (default), or sample-level columns for the
#'   variance report; see \code{\link{bn_evaluate}}.
#' @param donor \code{NULL} (default), or study-donor column passed to
#'   \code{\link{bn_apply}} and \code{\link{bn_evaluate}}.
#' @param cells_per_sample Most cells kept per sample. Default 5000.
#' @param seed Seed of the subsample, of the fit's SOM and of the evaluation's SOM.
#'   Default 473.
#'
#' @return A Shiny app object (\code{shiny::shinyApp()}). Print it or pass it to
#'   \code{shiny::runApp()}. It needs the shiny, bslib and ggplot2 packages.
#' @example inst/examples/bn-toy.R
#' @examples
#' if (interactive() && requireNamespace("shiny", quietly = TRUE)) {
#'   shiny::runApp(bn_explore(
#'     cells,
#'     markers = c("Lin", "M"),
#'     anchor = "b1",
#'     transform = list(name = "asinh", cofactor = 5),
#'     cluster_markers = "Lin",
#'     grid = c(2, 1),
#'     columns = bn_columns(aliquot = "aliquot")
#'   ))
#' }
#' @seealso \code{\link{bn_check}} and \code{\link{bn_control}} before it,
#'   \code{\link{bn_fit}} for the full fit, \code{\link{bn_evaluate}} for the
#'   scores the app shows.
#' @export
bn_explore <- function(
  x,
  markers,
  anchor,
  transform,
  cluster_markers,
  grid,
  columns = bn_columns(),
  control = bn_control(),
  covariates = NULL,
  donor = NULL,
  cells_per_sample = 5000,
  seed = 473
) {
  .bn_need_packages(c("shiny", "bslib", "ggplot2"), "bn_explore()")
  .bn_stop_missing(c(
    x = missing(x),
    markers = missing(markers),
    anchor = missing(anchor),
    transform = missing(transform),
    cluster_markers = missing(cluster_markers),
    grid = missing(grid)
  ))
  cols <- .bn_check_columns(columns)
  if (!inherits(control, "bn_control")) {
    stop("'control' must come from bn_control().", call. = FALSE)
  }
  shiny::shinyApp(
    ui = .bn_explore_ui(control, cells_per_sample, seed, grid = grid),
    server = .bn_explore_server(
      x = x,
      markers = markers,
      anchor = anchor,
      transform = transform,
      cluster_markers = cluster_markers,
      grid = grid,
      columns = cols,
      control = control,
      covariates = covariates,
      donor = donor,
      cells_per_sample = cells_per_sample,
      seed = seed
    )
  )
}

.bn_explore_ui <- function(control, cells_per_sample, seed, grid = c(4L, 4L)) {
  n_probs <- length(control$quantile_probs)
  bslib::page_sidebar(
    title = "bridgenorm: explore settings",
    theme = bslib::bs_theme(version = 5),
    sidebar = bslib::sidebar(
      width = 320,
      shiny::numericInput(
        "grid_x",
        "SOM grid rows",
        grid[1],
        min = 1,
        max = 20
      ),
      shiny::numericInput(
        "grid_y",
        "SOM grid cols",
        grid[2],
        min = 1,
        max = 20
      ),
      shiny::selectInput(
        "align",
        "Study alignment (align)",
        c("none", "auto", "lambda", "full"),
        "none"
      ),
      shiny::numericInput("min_cells", "min_cells", control$min_cells, min = 1),
      shiny::textInput(
        "shrink_k",
        "shrink_k (a number, or eb)",
        as.character(control$shrink_k)
      ),
      shiny::selectInput(
        "shrink_target",
        "shrink_target",
        c("value", "quantile"),
        control$shrink_target
      ),
      shiny::selectInput(
        "interp",
        "interp",
        c("linear", "spline"),
        control$interp
      ),
      shiny::numericInput(
        "train_cells",
        "train_cells",
        control$train_cells,
        min = 1
      ),
      shiny::numericInput("rlen", "rlen", control$rlen, min = 1),
      shiny::selectInput(
        "fallback",
        "fallback",
        c("global", "abstain"),
        control$fallback
      ),
      shiny::selectInput(
        "unbridged",
        "unbridged",
        c("abstain", "stop"),
        control$unbridged
      ),
      shiny::numericInput(
        "n_probs",
        "quantile_probs: number of probabilities (0.025 to 0.975)",
        n_probs,
        min = 2
      ),
      shiny::actionButton("refit", "Refit", class = "btn-primary"),
      shiny::hr(),
      shiny::strong("Copy into your script"),
      shiny::verbatimTextOutput("control_call"),
      shiny::p(
        class = "text-muted small",
        sprintf(
          "This app refits on up to %s cells per sample (seed %s). Numbers from the full data differ.",
          format(cells_per_sample, scientific = FALSE),
          seed
        )
      ),
      shiny::textOutput("digest"),
      shiny::verbatimTextOutput("fit_warnings")
    ),
    bslib::navset_card_tab(
      bslib::nav_panel(
        "Check",
        shiny::selectInput(
          "check_type",
          "Plot",
          c("bridges", "noise", "cells")
        ),
        shiny::plotOutput("check_plot")
      ),
      bslib::nav_panel("Coverage", shiny::plotOutput("coverage_plot")),
      bslib::nav_panel("EMD", shiny::plotOutput("emd_plot")),
      bslib::nav_panel("Variance", shiny::plotOutput("variance_plot"))
    )
  )
}

# The server function. Everything it needs is passed in, so shiny::testServer() can run it.
.bn_explore_server <- function(
  x,
  markers,
  anchor,
  transform,
  cluster_markers,
  grid,
  columns,
  control = bn_control(),
  covariates = NULL,
  donor = NULL,
  cells_per_sample = 5000,
  seed = 473
) {
  sub <- .bn_subsample(x, columns$sample, cells_per_sample, seed)
  start <- control
  function(input, output, session) {
    # The control the sidebar describes; an input not yet sent keeps its starting value.
    current_control <- function() {
      pick <- function(name) {
        v <- input[[name]]
        if (is.null(v) || (length(v) == 1 && is.na(v))) start[[name]] else v
      }
      # Custom probabilities stay until the user changes their number.
      n_probs <- input$n_probs
      probs <- if (
        is.null(n_probs) ||
          is.na(n_probs) ||
          n_probs == length(start$quantile_probs)
      ) {
        start$quantile_probs
      } else {
        seq(0.025, 0.975, length.out = n_probs)
      }
      k <- trimws(pick("shrink_k"))
      shrink_k <- if (identical(k, "eb")) "eb" else as.numeric(k)
      bn_control(
        min_cells = pick("min_cells"),
        unbridged = pick("unbridged"),
        train_cells = pick("train_cells"),
        rlen = pick("rlen"),
        fallback = pick("fallback"),
        quantile_probs = probs,
        shrink_k = shrink_k,
        shrink_target = pick("shrink_target"),
        interp = pick("interp")
      )
    }
    # Refit when Refit is pressed, and once at start.
    fit <- shiny::eventReactive(
      input$refit,
      {
        ctl <- NULL
        tryCatch(
          {
            ctl <- current_control()
            chk <- bn_check(
              sub,
              anchor = anchor,
              markers = markers,
              columns = columns,
              control = ctl
            )
            fit_warnings <- character(0)
            cur_grid <- c(
              if (is.null(input$grid_x) || is.na(input$grid_x)) {
                grid[1]
              } else {
                as.integer(input$grid_x)
              },
              if (is.null(input$grid_y) || is.na(input$grid_y)) {
                grid[2]
              } else {
                as.integer(input$grid_y)
              }
            )
            cur_align <- if (is.null(input$align)) "none" else input$align
            model <- withCallingHandlers(
              bn_fit(
                sub,
                markers = markers,
                anchor = anchor,
                transform = transform,
                cluster_markers = cluster_markers,
                grid = cur_grid,
                seed = seed,
                columns = columns,
                control = ctl
              ),
              warning = function(w) {
                fit_warnings <<- c(fit_warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
              }
            )
            res <- suppressMessages(bn_apply(
              model,
              sub,
              covariates = covariates,
              donor = donor,
              align = cur_align
            ))
            ev <- suppressMessages(bn_evaluate(
              sub,
              res,
              covariates = covariates,
              donor = donor,
              seed = seed
            ))
            list(
              control = ctl,
              check = chk,
              model = model,
              result = res,
              evaluation = ev,
              warnings = fit_warnings,
              error = NULL
            )
          },
          error = function(e) {
            list(control = ctl, error = conditionMessage(e))
          }
        )
      },
      ignoreNULL = FALSE
    )
    control_call <- shiny::reactive({
      ctl <- fit()$control
      if (is.null(ctl)) "" else .bn_control_call(ctl)
    })
    ready <- function() {
      f <- fit()
      shiny::validate(shiny::need(is.null(f$error), f$error))
      f
    }
    output$control_call <- shiny::renderText(control_call())
    output$fit_warnings <- shiny::renderText({
      w <- fit()$warnings
      if (length(w) == 0) {
        "No fit warnings."
      } else {
        paste("Fit warning:", w, collapse = "\n")
      }
    })
    output$digest <- shiny::renderText({
      f <- fit()
      if (is.null(f$error)) {
        paste("Model digest:", f$model$digest)
      } else {
        paste("Fit failed:", f$error)
      }
    })
    output$check_plot <- shiny::renderPlot({
      f <- ready()
      type <- input$check_type
      if (is.null(type)) {
        type <- "bridges"
      }
      ggplot2::autoplot(f$check, type = type)
    })
    output$coverage_plot <- shiny::renderPlot(ggplot2::autoplot(
      ready()$evaluation,
      type = "coverage"
    ))
    output$emd_plot <- shiny::renderPlot(ggplot2::autoplot(
      ready()$evaluation,
      type = "emd"
    ))
    output$variance_plot <- shiny::renderPlot(ggplot2::autoplot(
      ready()$evaluation,
      type = "variance"
    ))
  }
}
