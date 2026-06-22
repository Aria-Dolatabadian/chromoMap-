###############################################################################
#  chromoMap : FULL ANALYSIS & VISUALISATION SCRIPT  (headered-data edition)
#  -----------------------------------------------------------------------------
#  Every example from the chromoMap (v4.x) vignette, wired to the accompanying
#  data files in ./data/.
#
#  IMPORTANT — why this script reads data.frames instead of file paths
#  -------------------------------------------------------------------
#  chromoMap's file reader assumes NO header row. The data files shipped here
#  DO include a header row (so each column is self-documenting). Passing those
#  files to chromoMap by path would make it treat the header as a data row and
#  fail. So instead we read each file with header = TRUE into a data.frame and
#  hand chromoMap its *data.frame input mode*, which ignores column names and
#  uses column ORDER only. Result: readable files + correct behaviour.
#
#  HOW TO RUN
#  ----------
#  1. Keep this script and the ./data/ folder in the same directory.
#  2. Open in RStudio (plots render in the Viewer), OR set SAVE_HTML <- TRUE to
#     export every plot to ./chromoMap_html/ when run via Rscript.
#  3. Run section by section (each chromoMap call is one widget), or source all.
###############################################################################

## ----------------------------------------------------------------------------
## 0. SETUP
## ----------------------------------------------------------------------------
if (!requireNamespace("chromoMap", quietly = TRUE)) install.packages("chromoMap")
library(chromoMap)

SAVE_HTML <- FALSE                 # TRUE -> write each plot to ./chromoMap_html/
HTML_DIR  <- "chromoMap_html"

render <- function(p, name) {
  if (isTRUE(SAVE_HTML)) {
    if (!dir.exists(HTML_DIR)) dir.create(HTML_DIR)
    if (!requireNamespace("htmlwidgets", quietly = TRUE)) install.packages("htmlwidgets")
    htmlwidgets::saveWidget(
      p, file.path(normalizePath(HTML_DIR), paste0(name, ".html")),
      selfcontained = TRUE)
    message("saved: ", file.path(HTML_DIR, paste0(name, ".html")))
  } else {
    print(p)
  }
  invisible(p)
}

# chromoMap data.frame-input helper: auto-wrap a single data.frame as list(df).
# (Pass an explicit list(df1, df2) for polyploidy; it is left untouched.)
cm <- function(ch, anno, ...) {
  if (is.data.frame(ch))   ch   <- list(ch)
  if (is.data.frame(anno)) anno <- list(anno)
  chromoMap(ch, anno, ...)
}

## ----------------------------------------------------------------------------
## LOAD DATA  (headered files -> data.frames; column names are for humans only)
## ----------------------------------------------------------------------------
data_dir <- "data"
rd <- function(name)
  read.table(file.path(data_dir, name), sep = "\t",
             header = TRUE, stringsAsFactors = FALSE)

# chromosome coordinate tables
chr_1   <- rd("chr_file_without_centromere.txt")  # chrom_name,chrom_start,chrom_end
chr_2   <- rd("chr_file_with_centromere.txt")      # +centromere_start
chr_seg <- rd("chr_file_segment.txt")              # 3 chromosomes (chord demo)

# annotation tables
anno_1     <- rd("annotation_pos.txt")             # data_value 1..100
anno_2     <- rd("annotation_pos_and_neg.txt")     # data_value -150..150
anno_3     <- rd("annotation_secondary_cat.txt")   # data_value + category(A/B/C/D)
anno_cate  <- rd("annotation_categorical.txt")     # group(type1/type2)
seg_anno   <- rd("annotation_segments.txt")        # gene/exon segments
anno_hlink <- rd("annotation_hyperlinks.txt")      # +hyperlink column
anno_links <- rd("annotation_links.txt")           # 205 features (links demo)
seg_feats  <- rd("annotation_segment_features.txt")# 6 large segments (chords)

# link tables (passed straight to loci_links; columns used by position)
link_numeric     <- rd("link_data_numeric.txt")     # feature1,ploidy1,feature2,ploidy2,link_value
link_categorical <- rd("link_data_categorical.txt") # ...,link_category(A/B/C/D)
link_segment     <- rd("link_data_segment.txt")     # ...,link_category(cat1..cat3)


## ----------------------------------------------------------------------------
## 1. INSPECT THE INPUT DATA
## ----------------------------------------------------------------------------
head(chr_1)     # chrom_name chrom_start chrom_end
head(chr_2)     # + centromere_start
head(anno_1)    # positive data_value
head(anno_2)    # positive & negative data_value


## ----------------------------------------------------------------------------
## 2. R OBJECTS AS INPUT  (explicit form, without the cm() helper)
## ----------------------------------------------------------------------------
# single ploidy: wrap each data.frame in list()
render(chromoMap(list(chr_1), list(anno_1)), "02_objects_input")
# polyploidy: one data.frame per ploidy
render(chromoMap(list(chr_1, chr_1), list(anno_1, anno_2), ploidy = 2),
       "02_objects_polyploidy")
# (every call below uses cm(), which wraps single data.frames automatically.)


## ----------------------------------------------------------------------------
## 3. BASIC ANNOTATION PLOTS
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_1), "03_basic")                 # my first chromoMap
render(cm(chr_2, anno_1), "03_basic_centromere")      # with centromeres


## ----------------------------------------------------------------------------
## 4. POLYPLOIDY (sets of chromosomes)
## ----------------------------------------------------------------------------
render(cm(list(chr_1, chr_1), list(anno_1, anno_2), ploidy = 2), "04_polyploidy")


## ----------------------------------------------------------------------------
## 5. POINT vs SEGMENT ANNOTATION
## ----------------------------------------------------------------------------
render(cm(chr_1, seg_anno, segment_annotation = TRUE), "05_segment_annotation")


## ----------------------------------------------------------------------------
## 6. HIGH-RESOLUTION MAPS
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_1, n_win.factor = 1, win.summary.display = TRUE),
       "06_winscale_x1")
render(cm(chr_1, anno_1, n_win.factor = 3, win.summary.display = TRUE),
       "06_winscale_x3")
render(cm(chr_1, anno_1, fixed.window = TRUE, window.size = 5,
          win.summary.display = TRUE), "06_fixed_window")
# keep the last (unequal) window with: remove.last.window = FALSE


## ----------------------------------------------------------------------------
## 7. DATA-BASED ANNOTATION PLOTS
## ----------------------------------------------------------------------------
# 7a. DiscreteColorMaps (categorical groups -> distinct colours)
render(cm(chr_1, anno_cate,
          data_based_color_map = TRUE,
          data_type   = "categorical",
          data_colors = list(c("orange", "yellow"))), "07_discrete_colormap")

# 7b. ...with manual category order + legend
#   NOTE: discrete.domain must be a LIST (one vector per ploidy). The vignette's
#   bare-vector form errors in 4.1.1: "more elements supplied than there are to
#   replace".
render(cm(chr_1, anno_cate,
          data_based_color_map = TRUE,
          data_type   = "categorical",
          data_colors = list(c("orange", "yellow")),
          discrete.domain = list(c("type2", "type1")),
          legend = TRUE), "07_discrete_ordered")

# 7c. HeatMaps (numeric -> heat colours)
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric"), "07_heatmap")

# 7d. per-locus aggregation (avg=default, sum, min, max, median, count)
render(cm(chr_1, anno_1,
          data_based_color_map = TRUE, data_type = "numeric",
          aggregate_func = "sum"), "07_heatmap_sum")

# 7e. manually fix the heatmap numeric domain (min,max)
#   NOTE: numeric.domain is a PLAIN VECTOR c(min,max) in 4.1.1 (not a list);
#   the vignette's list() form errors: 'list' object cannot be coerced to 'double'.
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          numeric.domain = c(-150, 150)), "07_heatmap_domain")


## ----------------------------------------------------------------------------
## 8. BAR / SCATTER / epi-TAG PLOTS
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_1,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "bar"), "08_bar")

render(cm(chr_1, anno_1,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "bar", heat_map = FALSE), "08_bar_no_heatmap")

render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter"), "08_scatter")

render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "tags"), "08_tags")


## ----------------------------------------------------------------------------
## 9. FILTERS  (labels: eq lt gt lte gte gtalt gtolt gtealte gteolte)
## ----------------------------------------------------------------------------
# 9a. tag-filter: tag loci with negative values
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "tags", tag_filter = list(c("lt", 0))), "09_tag_filter")

# 9b. plot-filter on bars: colour bars >= 50 green
render(cm(chr_1, anno_1,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "bar", plot_filter = list(c("gte", 50, "green"))),
       "09_plot_filter_bar")

# 9c. plot-filter on scatter: colour negatives red
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter", plot_filter = list(c("lt", 0, "red"))),
       "09_plot_filter_scatter")

# 9d. multi-factor scatter (secondary categorical column colours points)
render(cm(chr_1, anno_3,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter",
          plot_filter = list(c("col", "byCategory")),
          ch2D.colors = c("pink3", "orange3", "purple", "blue2")),
       "09_multifactor_scatter")


## ----------------------------------------------------------------------------
## 10. 2D-CHROMOSOME PLOTS
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_2, chr.2D.plot = TRUE), "10_2D_plain")

render(cm(chr_1, anno_2,
          chr.2D.plot = TRUE,
          plot_filter = list(c("col", "byNumber"))), "10_2D_numeric")

render(cm(chr_1, anno_cate,
          chr.2D.plot = TRUE,
          plot_filter = list(c("col", "byCategory")),
          ch2D.colors = c("red", "blue")), "10_2D_categorical")


## ----------------------------------------------------------------------------
## 11. chromLinks PLOTS  (loci_links takes a data.frame; columns by position)
## ----------------------------------------------------------------------------
# 11a. links as EDGES (use first 4 columns only)
render(cm(chr_1, anno_links,
          show.links   = TRUE,
          loci_links   = link_numeric[, 1:4],
          links.colors = "red2",
          ch_gap = 50, y_chr_scale = 100, top_margin = 100), "11_links_edges")

# 11b. colour-mapped by NUMERIC link value (5th column)
render(cm(chr_1, anno_links,
          show.links   = TRUE,
          loci_links   = link_numeric,
          links.colors = c("red2", "blue2"),
          ch_gap = 50, y_chr_scale = 100, top_margin = 100,
          links.lg_y = 300), "11_links_numeric")

# 11c. colour-mapped by CATEGORICAL link value (A/B/C/D -> 4 colours)
render(cm(chr_1, anno_links,
          show.links   = TRUE,
          loci_links   = link_categorical,
          links.colors = c("red2", "blue2", "orange3", "purple"),
          ch_gap = 50, y_chr_scale = 100, top_margin = 100),
       "11_links_categorical")

# 11d. directed edges (arrow-heads)
render(cm(chr_1, anno_links,
          show.links   = TRUE,
          loci_links   = link_categorical,
          links.colors = c("red2", "blue2", "orange3", "purple"),
          directed.edges = TRUE,
          ch_gap = 50, y_chr_scale = 100, top_margin = 100),
       "11_links_directed")

# 11e. links as CHORDS (segment annotation; 3-chr demo, cat1/cat2/cat3)
render(cm(chr_seg, seg_feats,
          segment_annotation = TRUE,
          show.links   = TRUE,
          loci_links   = link_segment,
          links.colors = c("orange3", "purple", "green2"),
          ch_gap = 50, y_chr_scale = 100, top_margin = 100),
       "11_links_chords")


## ----------------------------------------------------------------------------
## 12. CUSTOMISING THE CHROMOSOME PLOT
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_1, canvas_width = 600, canvas_height = 700), "12_canvas")
render(cm(chr_1, anno_1, title = "my first chromoMap plot",
          title_font_size = 14), "12_title")
render(cm(chr_1, anno_1, top_margin = 25, left_margin = 50), "12_margins")
render(cm(chr_1, anno_1, chr_color = c("orange")), "12_chr_color")
render(cm(chr_1, anno_1, anno_col = c("orange")), "12_anno_color")
render(cm(chr_1, anno_1, chr_width = 15, chr_length = 5, ch_gap = 10),
       "12_dimensions")
render(cm(chr_2, anno_1, chr_curve = 5), "12_curve")            # 0 = rectangles
render(cm(chr_1, anno_1, chr_text = FALSE), "12_no_text")
render(cm(chr_1, anno_1, interactivity = FALSE), "12_no_interactivity")
render(cm(chr_1, anno_1, scale.suffix = "cM", chr.scale.ticks = 8), "12_scale")
render(cm(chr_1, anno_1, guides = TRUE, guides_color = "grey"), "12_guides")
render(cm(chr_1, anno_1, id = "my_plot_1"), "12_plot_id")


## ----------------------------------------------------------------------------
## 13. CUSTOMISING DATA PLOTS (bar / scatter / tags)
## ----------------------------------------------------------------------------
# 13a. reference line (bar)
render(cm(chr_1, anno_1,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "bar", ref_line = TRUE, refl_pos = 15), "13_refline_bar")

# 13b. reference line (scatter) + colour/stroke
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter", ref_line = TRUE, refl_pos = 20,
          refl_color = "black", refl_stroke_w = 1), "13_refline_scatter")

# 13c. plot height + colour
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter", plot_height = 50, plot_color = "orange"),
       "13_plot_height_color")

# 13d. y-axis domain (LIST per ploidy) + tick count
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter", plot_ticks = 3,
          plot_y_domain = list(c(-150, 150))), "13_y_domain")

# 13e. vertical grid lines + per-line labels (polyploid, mixed plots)
render(cm(list(chr_1, chr_1), list(anno_1, anno_2),
          ploidy = 2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = c("bar", "scatter"),
          plot_height = 40, plot_color = c("green", "red"),
          ref_line = TRUE, refl_pos = 20,
          vertical_grid = TRUE,
          grid_array = c(1, 54, 100, 420, 621),
          grid_text  = c("", "", "mark 1", "region 1", ""),
          grid_text_size = 12), "13_grid_lines")

# 13f. highlight a region with grid lines, then quick zoom-in on it
render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter",
          vertical_grid = TRUE, grid_array = c(550, 754)), "13_region_highlight")

render(cm(chr_1, anno_2,
          data_based_color_map = TRUE, data_type = "numeric",
          plots = "scatter",
          region = c("chr1:1:550:754")), "13_region_zoom")
# multiple regions: region = c("chr1:1:550:754","chr2:1:221:450")


## ----------------------------------------------------------------------------
## 14. LEGENDS
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_cate,
          data_based_color_map = TRUE, data_type = "categorical",
          legend = TRUE, lg_x = 100, lg_y = 250,
          cat.legend.label = "cell type"), "14_legend")


## ----------------------------------------------------------------------------
## 15. LABELS (element names on top of loci)
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_cate,
          labels = TRUE, label_font = 12, label_angle = -65,
          chr_length = 6, chr_width = 25, canvas_width = 800), "15_labels")


## ----------------------------------------------------------------------------
## 16. HYPERLINKS (clickable element labels in the tooltip)
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_hlink, hlinks = TRUE), "16_hyperlinks")


## ----------------------------------------------------------------------------
## 17. IN-BUILT EXPORT BUTTONS (PNG / SVG; best viewed in a browser)
## ----------------------------------------------------------------------------
render(cm(chr_1, anno_1, export.options = TRUE), "17_export_buttons")


## ----------------------------------------------------------------------------
## 18. SHINY INTEGRATION (template - run separately, not inline)
## ----------------------------------------------------------------------------
if (FALSE) {
  library(shiny)
  library(chromoMap)

  ui <- fluidPage(
    titlePanel("An example of chromoMap in Shiny"),
    sidebarLayout(
      sidebarPanel(),
      mainPanel(chromoMapOutput("myChromoMap"))
    )
  )

  server <- function(input, output) {
    output$myChromoMap <- renderChromoMap({
      chromoMap(list(chr_1), list(anno_1))
    })
  }

  shinyApp(ui = ui, server = server)
}

###############################################################################
#  END.  Set SAVE_HTML <- TRUE at the top to export all plots to ./chromoMap_html/
###############################################################################
