## test-upload-qcbc.R
##
## Regression guard for issue #1915: the QC/BC "Batch-effects correction"
## plot failed with "attempt to apply non-function" and left partial plot
## content on screen. The plotting steps of plot_all_methods() are extracted
## and run with realistic inputs (single metadata column, integer/phenotype
## input, samples missing from the PCA positions).

.qcbc_file <- if (file.exists("components/board.upload/R/upload_module_normalization.R")) {
  "components/board.upload/R/upload_module_normalization.R"
} else {
  "../../components/board.upload/R/upload_module_normalization.R"
}

.qcbc_utils_file <- if (file.exists("components/board.upload/R/upload_utils_plot.R")) {
  "components/board.upload/R/upload_utils_plot.R"
} else {
  "../../components/board.upload/R/upload_utils_plot.R"
}

## the module file, sourced to inspect its registered plot outputs
.qcbc_env <- new.env()
sys.source(.qcbc_utils_file, envir = .qcbc_env)
sys.source(.qcbc_file, envir = .qcbc_env, toplevel.env = .qcbc_env)

.qcbc_extract <- function(file = .qcbc_file) {
  src <- readLines(file)
  start <- grep("plot_all_methods <- function", src)
  end <- grep("^      plot_before_after <- function", src)
  body <- src[(start + 1):(end - 2)]
  ## drop the numeric-colour legend (needs fields::image.plot)
  cut <- grep("fields::image.plot", body)[1]
  if (!is.na(cut)) body <- body[1:(cut - 3)]
  body
}

## the QC/BC colour helpers used by the plot functions
source(.qcbc_utils_file, local = FALSE, encoding = "UTF-8")

## run the extracted code with stubbed reactives and shiny. By default the
## corrected positions only contain ComBat (methods that never ran are absent
## from res$pos, e.g. NPM when there are more than 100 samples).
.qcbc_plot_all_methods <- function(props, pos, input = list()) {
  env <- new.env()
  env$results_outlier_methods <- function() list(pos = list(pca = pos))
  env$results_correction_methods <- function() {
    list(pheno = props$Groups, pos = list(ComBat = pos, limma = NULL))
  }
  env$r_samples <- function() props
  input$bec_xpc <- input$bec_xpc %||% "PC1"
  input$bec_ypc <- input$bec_ypc %||% "PC2"
  input$colorby_var <- input$colorby_var %||% "Groups"
  env$input <- input
  env$shiny <- asNamespace("shiny")
  env$qcbc_sample_color <- qcbc_sample_color
  env$qcbc_sample_palette <- qcbc_sample_palette
  body <- .qcbc_extract()
  eval(parse(text = c("plot_all_methods <- function() {", body, "}")), envir = env)
  env$plot_all_methods
}

.qcbc_props <- function(n = 6) {
  data.frame(Groups = rep(c("A", "B"), length.out = n), row.names = paste0("s", seq_len(n)))
}

test_that("plot_all_methods() draws with a single annotate-by variable", {
  props <- .qcbc_props()
  pos <- matrix(rnorm(12), 6, 2, dimnames = list(rownames(props), c("pca_1", "pca_2")))
  fn <- .qcbc_plot_all_methods(props, pos)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(suppressWarnings(do.call(fn, list())))
})

test_that("plot_all_methods() survives missing/unknown annotate-by variable", {
  props <- .qcbc_props()
  pos <- matrix(rnorm(12), 6, 2, dimnames = list(rownames(props), c("pca_1", "pca_2")))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  fn <- .qcbc_plot_all_methods(props, pos, input = list(colorby_var = "unknown"))
  expect_no_error(suppressWarnings(do.call(fn, list())))

  fn <- .qcbc_plot_all_methods(props, pos, input = list(colorby_var = NULL))
  expect_no_error(suppressWarnings(do.call(fn, list())))
})

test_that("plot_all_methods() colours samples after outlier removal", {
  ## r_samples() keeps all samples, PCA positions only the cleaned set
  props <- .qcbc_props()
  pos <- matrix(rnorm(8), 4, 2, dimnames = list(rownames(props)[1:4], c("pca_1", "pca_2")))
  fn <- .qcbc_plot_all_methods(props, pos)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(suppressWarnings(do.call(fn, list())))
})

test_that("colour helpers handle any annotate-by selection", {
  props <- .qcbc_props()
  groups <- as.character(factor(props$Groups))
  expect_equal(as.character(qcbc_sample_color(props, "Groups")), groups)
  ## unknown or absent selection falls back to the first variable
  expect_equal(as.character(qcbc_sample_color(props, "unknown")), groups)
  expect_equal(as.character(qcbc_sample_color(props, NULL)), groups)
  expect_equal(names(qcbc_sample_color(props, "Groups")), rownames(props))

  col1 <- qcbc_sample_color(props, "Groups")
  pal <- qcbc_sample_palette(col1)
  expect_false(pal$is.num)
  expect_equal(names(pal$color), rownames(props))
  ## real colour values, never a factor (factors can silently drop points)
  expect_false(is.factor(pal$color))
  expect_false(anyNA(pal$color))
  ## more levels than the default palette must not index past its end
  many <- data.frame(Site = paste0("S", 1:12), row.names = paste0("s", 1:12))
  pal_many <- qcbc_sample_palette(qcbc_sample_color(many, "Site"))
  expect_equal(length(pal_many$color), 12)
  expect_false(anyNA(pal_many$color))

  props$Batch <- rep(c(0L, 1L), length.out = nrow(props))
  num <- qcbc_sample_palette(qcbc_sample_color(props, "Batch"))
  expect_true(num$is.num)
  expect_equal(length(num$color), nrow(props))
  expect_equal(names(num$color), rownames(props))
  ## colour-bar limits use the numeric values, not factor level codes
  expect_equal(range(num$values), c(0, 1))
  expect_null(pal$values)
})

test_that("plot_bec_biplot() colours samples through the shared helper", {
  src <- paste(readLines(.qcbc_file), collapse = " ")
  ## the biplot views (bec_view loadings/pheno) use the same colour helper
  expect_match(src, "plot_bec_biplot <- function", fixed = TRUE)
  expect_match(
    src,
    "palette <- qcbc_sample_palette\\(qcbc_sample_color\\(samples,",
    perl = TRUE
  )
  ## no raw single-column subsetting of the sample metadata is left
  expect_no_match(src, "samples\\[, colorby_var\\]", perl = TRUE)
})

test_that("plot_all_methods() sizes points when a PC is missing", {
  ## a stored PC5 selection with only 2 computed PCs drops the uncorrected
  ## matrix from pos.list, but the point size must still be numeric
  props <- .qcbc_props()
  pos <- matrix(rnorm(12), 6, 2, dimnames = list(rownames(props), c("pca_1", "pca_2")))
  fn <- .qcbc_plot_all_methods(props, pos, input = list(bec_xpc = "PC5", bec_ypc = "PC2"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(suppressWarnings(do.call(fn, list())))
})

test_that("catch_plot_error() shows an error plot after a partial plot", {
  source(.qcbc_utils_file, local = FALSE, encoding = "UTF-8")

  drawn <- new.env()
  drawn$partial <- FALSE
  failing <- function() {
    plot(1:5, main = "partial")
    drawn$partial <- TRUE
    stop("attempt to apply non-function")
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(catch_plot_error(failing))
  expect_true(drawn$partial)

  ## later renders use the plain plot function again and can recover
  recovered <- new.env()
  recovered$drawn <- FALSE
  working <- function() {
    plot(1:3, main = "working")
    recovered$drawn <- TRUE
  }
  catch_plot_error(working)
  expect_true(recovered$drawn)
})

test_that("catch_plot_error() leaves req()/validate() conditions to shiny", {
  source(.qcbc_utils_file, local = FALSE, encoding = "UTF-8")
  ## req()/validate() signal a silent condition: it must pass through so
  ## shiny shows its own (non-error) state instead of an error plot
  guarded <- function() {
    shiny::req(NULL)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(catch_plot_error(guarded), class = "shiny.silent.error")

  ## a real error still draws the error plot over the partial content
  failing <- function() {
    graphics::layout(matrix(1:4, ncol = 2))
    plot(1:3, main = "partial")
    stop("attempt to apply non-function")
  }
  expect_no_error(catch_plot_error(failing))
})

test_that("the QC/BC plot outputs show an error plot when a plot fails", {
  ## the module file registers the QC/BC plot outputs through PlotModuleServer
  src <- paste(readLines(.qcbc_file), collapse = " ")
  for (plot_name in c(
    "normalization", "missingvalues", "outliers", "correction", "methyl"
  )) {
    wrapper <- paste0(
      "func_\\w+ <- function\\(\\)\\s*\\{\\s*catch_plot_error\\(plot_",
      plot_name, "\\)"
    )
    expect_match(src, wrapper, perl = TRUE)
  }
})
