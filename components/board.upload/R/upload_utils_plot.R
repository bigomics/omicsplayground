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
      ## the plot function may have changed the layout (panels, mar); the
      ## error message needs the whole device to be legible
      graphics::layout(1)
      graphics::par(mfrow = c(1, 1), mar = c(4, 4, 2, 0.5), oma = c(0, 0, 0, 0))
      plot.new()
      text(0.5, 0.5, paste("Error:", conditionMessage(e)))
      invisible(NULL)
    }
  )
}
