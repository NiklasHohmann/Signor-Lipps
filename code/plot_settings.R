#### Shared plotting specifications ##############################################
# source("code/plot_settings.R") at the top of every figure script (run scripts
# from the project root).
#
# Specs
#   font          Arial, embedded in PDFs (cairo_pdf)
#   axis labels   8 pt
#   titles        10 pt (plot titles, panel tags)
#   tick labels   7 pt (never smaller)
#   line width    >= 0.3 pt
#   export        PDF (vector) + PNG at 1000 dpi
#   max width     170 mm
#   file names    figs/fig<N>.pdf and figs/fig<N>.png

library(ggplot2)

#### 1. Constants ################################################################
spec <- list(
  font        = "Arial",
  size_axis   = 8,     # pt, axis titles
  size_title  = 10,    # pt, plot titles and panel tags
  size_tick   = 7,     # pt, tick labels (minimum text size)
  lw_min      = 0.3,   # pt, thinnest allowed line
  lw_default  = 0.5,   # pt, axis lines, ticks, borders
  dpi         = 1000,
  max_width   = 170,   # mm
  out_dir     = "figs"
)

if (requireNamespace("systemfonts", quietly = TRUE) &&
    !spec$font %in% systemfonts::system_fonts()$family) {
  warning("Font '", spec$font, "' not found on this system; output will use a fallback font.")
}

# In non-interactive runs (Rscript), printed plots go to the base pdf() device,
# which does not know Arial ("invalid font type"). Send them to a throwaway
# cairo_pdf instead; figures themselves are written by save_fig().
if (!interactive()) {
  options(device = function(...) grDevices::cairo_pdf(tempfile(fileext = ".pdf"), ...))
}
# Some packages (e.g. ggpubr) measure text with pdf(NULL); let it know Arial
# (same metrics as Helvetica) so it doesn't warn. Output still embeds real Arial.
if (!spec$font %in% names(grDevices::pdfFonts())) {
  do.call(grDevices::pdfFonts, setNames(list(grDevices::pdfFonts()$Helvetica), spec$font))
}

#### 2. Unit converters ##########################################################
# pt -> ggplot linewidth (1 linewidth unit = .pt * 72/96 ~ 2.13 pt)
lw_pt <- function(pt) {
  if (any(pt < spec$lw_min)) {
    warning("Line width ", min(pt), " pt is below the minimum of ", spec$lw_min, " pt.")
  }
  pt / (.pt * 72 / 96)
}
# geom_text()/annotate() size is in mm: convert from pt
fs_text <- function(pt) {
  if (any(pt < spec$size_tick)) {
    warning("Text size ", min(pt), " pt is below the minimum of ", spec$size_tick, " pt.")
  }
  pt / .pt
}

#### 3. Theme ####################################################################
theme_spec <- function(base_theme = theme_classic) {
  base_theme(
    base_size      = spec$size_axis,
    base_family    = spec$font,
    base_line_size = lw_pt(spec$lw_default),
    base_rect_size = lw_pt(spec$lw_default)
  ) +
    theme(
      text         = element_text(family = spec$font, colour = "black"),
      axis.title   = element_text(size = spec$size_axis),
      axis.text    = element_text(size = spec$size_tick, colour = "black"),
      legend.title = element_text(size = spec$size_axis),
      legend.text  = element_text(size = spec$size_tick),
      strip.text   = element_text(size = spec$size_axis),
      plot.title   = element_text(size = spec$size_title),
      plot.subtitle = element_text(size = spec$size_axis),
      plot.caption = element_text(size = spec$size_tick),
      plot.tag     = element_text(size = spec$size_title, face = "bold")
    )
}

# use Arial in geom_text()/geom_label()/annotate() as well
update_geom_defaults("text",  list(family = spec$font, size = fs_text(spec$size_tick)))
update_geom_defaults("label", list(family = spec$font, size = fs_text(spec$size_tick)))

#### 4. Export ###################################################################
# Saves <out_dir>/<name>.pdf (fonts embedded) and <out_dir>/<name>.png (1000 dpi).
# width/height in mm, at final print size; width <= 170 mm.
save_fig <- function(plot, name, width, height, out_dir = spec$out_dir) {
  if (!grepl("^fig[0-9]+[a-z]?$", name)) {
    stop("Figure name '", name, "' must be 'fig<number>', optionally with a letter (e.g. fig2, fig2b).")
  }
  if (width > spec$max_width) {
    stop("Width ", width, " mm exceeds the maximum of ", spec$max_width, " mm.")
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  stem <- file.path(out_dir, name)

  ggsave(paste0(stem, ".pdf"), plot, width = width, height = height,
         units = "mm", device = cairo_pdf)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(paste0(stem, ".png"), plot, width = width, height = height,
           units = "mm", dpi = spec$dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggsave(paste0(stem, ".png"), plot, width = width, height = height,
           units = "mm", dpi = spec$dpi, device = "png", type = "cairo", bg = "white")
  }

  invisible(paste0(stem, c(".pdf", ".png")))
}
