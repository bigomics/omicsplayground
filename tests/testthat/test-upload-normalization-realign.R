## test-upload-normalization-realign.R
##
## Regression guards for the upload wizard's preprocess parity fixes (PR #1840):
## realign_counts_to_X() must keep every duplicated feature and never return
## counts whose rows differ from the normalized matrix, and the outlier checks
## must not treat a non-finite z-score as an outlier.

.nm_file <- if (file.exists("components/board.upload/R/upload_module_normalization.R")) {
  "components/board.upload/R/upload_module_normalization.R"
} else {
  "../../components/board.upload/R/upload_module_normalization.R"
}

.nm_env <- new.env()
sys.source(.nm_file, envir = .nm_env, toplevel.env = .nm_env)

## extract plot.outlierPCA() and evaluate its outlier logic on the given scores
## (the drawing calls are dropped: the is.outlier logic is what is under test)
.nm_outlier_pca <- function(z, z0, shownames = FALSE) {
  src <- readLines(.nm_file)
  start <- grep("plot.outlierPCA <- function", src)
  end <- start[1] + grep("^      plot_outliers <- function", src[-(1:start[1])])[1] - 1
  body <- src[(start[1] + 1):(end - 1)]
  ## keep only the is.outlier assignment plus the block that uses it
  block <- grep("if \\(any\\(is\\.outlier\\)\\)", body)[1]
  body <- body[grepl("is\\.outlier <-", body) | seq_along(body) %in% seq(block, length(body) - 1)]
  env <- new.env()
  env$pos <- cbind(PC1 = c(0.1, 0.2, 0.3), PC2 = c(0.3, 0.1, 0.2))
  env$z <- z
  env$z0 <- z0
  env$shownames <- shownames
  env$cex1 <- 1
  grDevices::pdf(NULL)
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1))
  on.exit(grDevices::dev.off(), add = TRUE)
  eval(parse(text = body), envir = env)
  env$is.outlier
}

test_that("realign_counts_to_X reorders counts to X", {
  f <- .nm_env$realign_counts_to_X
  X <- matrix(1:6, 3, 2, dimnames = list(c("a", "b", "c"), c("s1", "s2")))
  counts <- matrix(1:6, 3, 2, dimnames = list(c("c", "a", "b"), c("s1", "s2")))
  out <- f(X, counts)
  expect_identical(rownames(out), rownames(X))
  ## values follow their feature, not their original position
  expect_identical(unname(out["a", ]), unname(counts["a", ]))
})

test_that("realign_counts_to_X keeps duplicated features instead of collapsing them", {
  f <- .nm_env$realign_counts_to_X
  ## the duplicated feature ("a" twice) survives normalization; "d" was dropped
  X <- matrix(1:6, 3, 2, dimnames = list(c("a", "a", "b"), c("s1", "s2")))
  counts <- matrix(1:8, 4, 2, dimnames = list(c("a", "a", "b", "d"), c("s1", "s2")))
  out <- f(X, counts)
  expect_identical(rownames(out), c("a", "a", "b"))
  expect_identical(unname(out[, "s1"]), c(1L, 2L, 3L))
})

test_that("realign_counts_to_X stops when the rows cannot be matched", {
  f <- .nm_env$realign_counts_to_X
  ## X has a duplicated name the counts do not: the %in% branch cannot line the
  ## rows up, so this must fail loudly rather than hand misaligned counts on
  X <- matrix(1:6, 3, 2, dimnames = list(c("a", "a", "c"), c("s1", "s2")))
  counts <- matrix(1:8, 4, 2, dimnames = list(c("a", "a", "b", "d"), c("s1", "s2")))
  expect_error(f(X, counts), "cannot realign counts")
})

test_that("realign_counts_to_X is a no-op when rows already match", {
  f <- .nm_env$realign_counts_to_X
  X <- matrix(1:6, 3, 2, dimnames = list(c("a", "a", "b"), c("s1", "s2")))
  expect_identical(f(X, X), X)
})

test_that("cleanX flags only finite z-scores above the threshold", {
  src <- readLines(.nm_file)
  line <- grep("is.outlier <- ", src)
  line <- line[line > grep("cleanX <- reactive", src)[1]][1]
  expr <- trimws(src[line])
  expect_match(expr, "^is\\.outlier <- is\\.finite\\(", perl = TRUE)
  ## the same expression, on scores that must not read as outliers
  env <- list(
    res = list(z.outlier = c(5, NA, NaN, Inf, -Inf, 4)),
    threshold = 4
  )
  is.outlier <- eval(parse(text = sub("^is\\.outlier <- ", "", expr)), envir = env)
  expect_identical(is.outlier, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("the outlier PCA plot does not flag non-finite z-scores", {
  expect_identical(.nm_outlier_pca(z = c(Inf, -Inf, NaN, NA), z0 = -1), rep(FALSE, 4))
  expect_identical(.nm_outlier_pca(z = c(Inf, 2, 0.5), z0 = 1), c(FALSE, TRUE, FALSE))
})

## the batch-correction dropdown block of results_correction_methods(): editable
## so its shiny:: calls can be resolved to the recording fakes below
.nm_dropdown_lines <- function() {
  src <- readLines(.nm_file)
  a <- grep("cur <- shiny::isolate\\(input\\$bec_method\\)", src)
  b <- grep("xlist.init <- list", src)
  keep <- src[a:(b - 1)]
  keep[!grepl("^\\s*##", keep)]
}

test_that("the bec_method dropdown only refreshes choices until the method is bound", {
  lines <- gsub("shiny::", "", .nm_dropdown_lines(), fixed = TRUE)
  ## run the real block against a fake input/session; `seen` records every
  ## updateSelectInput() call as "choices|selected=<method>"
  run <- function(cur, methods = c("ComBat", "limma", "RUV", "SVA")) {
    env <- new.env()
    env$methods <- methods
    env$input <- list(bec_method = cur)
    env$session <- "session"
    env$seen <- character()
    env$isolate <- function(expr) expr
    env$updateSelectInput <- function(session, id, ...) {
      args <- list(...)
      env$seen <- c(env$seen, paste0(
        if (is.null(args$choices)) "" else "choices",
        if (is.null(args$selected)) "" else paste0("|selected=", args$selected)
      ))
      NULL
    }
    eval(parse(text = lines), envir = env)
    env$seen
  }
  ## method not bound: refresh the choices only, so a saved default or the user's
  ## pick cannot be reset to the first method
  expect_identical(run(NULL), "choices")
  ## a bound method is kept, including a saved default such as "SVA"
  expect_identical(run("SVA"), "choices|selected=SVA")
  expect_identical(run("limma"), "choices|selected=limma")
  ## a method no longer offered falls back to the first choice
  expect_identical(run("NPM", methods = c("ComBat", "SVA")), "choices|selected=ComBat")
})
