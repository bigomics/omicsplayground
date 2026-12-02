## test-pairs-scatter-na.R
##
## Regression guard: in Compare signatures > Pairwise scatter, a protein with a
## missing log2FC is dropped by plotly from x/y but not from marker.color, so
## every later point was painted with its neighbour's colour (e.g. green on a
## point with log2FC ~0 in one contrast).

.ui_dir <- if (dir.exists("components/ui")) "components/ui" else "../../components/ui"
source(file.path(.ui_dir, "ui-EditorHelpers.R"), encoding = "UTF-8", local = TRUE)
source(file.path(.ui_dir, "ui-colors.R"), encoding = "UTF-8", local = TRUE)
source(file.path(.ui_dir, "ui-defaults.R"), encoding = "UTF-8", local = TRUE)
source(file.path(.ui_dir, "ui-PlotModule.R"), encoding = "UTF-8", local = TRUE) # parse_label_features() on master

test_that("pairs scatter colours stay on their own points when a log2FC is missing", {
  source(file.path(.ui_dir, "../board.intersection/R/intersection_plot_scatterplot_pairs.R"), local = TRUE)
  PlotModuleServer <- function(...) NULL # ponytail: only scatterPlotMatrix.PLOT() is under test

  ## P2 has the largest effect but is missing in B, so it sorts first and is dropped.
  ## P3 is significant in A only (orange) and sits at y ~ 0: it must never be green.
  feats <- c("P1", "P2", "P3", "P4", "P5")
  fc <- cbind(
    A = c(3, 5, 2.5, 0.1, -0.2),
    B = c(3, NA, 0.1, 0.1, 0.3),
    C = c(3, 4, 2, 0.2, 0.1)
  )
  rownames(fc) <- feats
  qv <- fc * 0 + 0.01
  pgx <- list(genes = data.frame(gene_name = feats, gene_title = feats, row.names = feats))
  green <- omics_colors("green")

  for (cc in list(c("A", "B"), c("A", "B", "C"))) {
    res <- list(fc = fc[, cc], qv = qv[, cc], fc.full = fc[, cc], qv.full = qv[, cc])
    shiny::testServer(intersection_scatterplot_pairs_server,
      args = list(getActiveFoldChangeMatrix = shiny::reactive(res), level = shiny::reactive("gene"), pgx = pgx),
      {
        session$setInputs(annotate = FALSE, corr_line = FALSE, color_selection = FALSE)
        ## A-vs-B is the first trace in both the single plot and the subplot matrix
        tr <- plotly::plotly_build(scatterPlotMatrix.PLOT())$x$data[[1]]
        expect_equal(length(tr$marker$color), length(tr$x))
        expect_false(tr$marker$color[match("P3", tr$key)] == green)
      }
    )
  }
})
