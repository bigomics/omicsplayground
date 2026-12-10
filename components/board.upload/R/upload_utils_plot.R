##
## This file is part of the Omics Playground project.
## Copyright (c) 2018-2026 BigOmics Analytics SA. All rights reserved.
##


## =============================================================================
## ==================== PLOT OUTPUT ERROR HANDLING =============================
## =============================================================================


## Run a base graphics plot function and draw an error plot when it fails.
## Shiny still serves the partially drawn device of a plot function that
## raised an error, so the user would see a stale or partial plot instead of
## the error. Drawing the error plot overrides that partial content; the plain
## plot function (without catch) is used by later renders to retry.
catch_plot_error <- function(func) {
  tryCatch(
    {
      func()
    },
    error = function(e) {
      ## req()/validate() conditions are normal control flow, not errors
      if (inherits(e, "shiny.silent.error")) {
        stop(e)
      }
      message("plot error: ", conditionMessage(e))
      ## the plot function may have changed the layout (panels, mar); the
      ## error message needs the whole device to be legible
      graphics::layout(1)
      graphics::par(mfrow = c(1, 1), mar = c(4, 4, 2, 0.5), oma = c(0, 0, 0, 0))
      plot.new()
      msg <- strwrap(paste("Error:", conditionMessage(e)), width = 60)
      text(0.5, 0.5, paste(msg, collapse = "\n"))
      invisible(NULL)
    }
  )
}


## =============================================================================
## ==================== QC/BC SAMPLE COLOURS ===================================
## =============================================================================


## Sample metadata used to colour the QC/BC sample plots, as a factor vector.
## Falls back to the first variable when the stored selection no longer exists,
## and uses [[ ]] so a one-column data.frame is never returned.
qcbc_sample_color <- function(samples, colorby_var) {
  colorby_var <- intersect(colorby_var, colnames(samples))
  if (length(colorby_var) == 0) {
    colorby_var <- colnames(samples)[1]
  }
  col1 <- factor(samples[[colorby_var[1]]])
  stats::setNames(col1, rownames(samples))
}

## Colour vector for the sample plots, named by sample. Numeric variables
## (e.g. integer batch codes) use a grey scale, anything else uses the factor
## levels as palette colours. Factors always resolve to real colour values:
## passing a factor to plot() can silently drop points (NA colours below the
## first level). `values` holds the numeric values for the colour-bar limits.
qcbc_sample_palette <- function(col1) {
  col1a <- as.character(unname(col1))
  values <- suppressWarnings(as.numeric(col1a))
  is.num <- all(!is.na(values)) && all(grepl("[0-9]", col1a))
  if (!is.num) {
    ## palette() defaults to 8 colours; size to the number of levels so
    ## a >8-level variable (e.g. batch/site IDs) does not index past the
    ## end and silently produce NA colours again
    pal <- grDevices::palette.colors(max(nlevels(col1), 1), recycle = TRUE)
    cols <- pal[as.integer(col1)]
    if (!is.null(names(col1))) {
      cols <- stats::setNames(cols, names(col1))
    }
    return(list(color = cols, is.num = FALSE, pal = NULL, values = NULL))
  }
  nsteps <- max(length(col1), 1)
  pal <- grDevices::colorRampPalette(c("gray", "black"))(nsteps)
  cols <- unname(pal[cut(values, breaks = nsteps, include.lowest = TRUE)])
  if (!is.null(names(col1))) {
    cols <- stats::setNames(cols, names(col1))
  }
  list(color = cols, is.num = TRUE, pal = pal, values = values)
}
