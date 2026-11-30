# Text style, panel sizes and export shared by the figure scripts.
# Panels are drawn at their size on the figure page, so text prints at the
# point sizes below.

library(ggplot2)

fig_font <- "Arial"
# Cell Press asks for 6-8 pt text at final print size
fig_pt <- c(title = 7, text = 6, small = 6)

# Where Arial isn't installed, use Liberation Sans under that name; it has the
# same character widths
if (!fig_font %in% systemfonts::system_fonts()$family) {
  liberation <- function(variant) fontquiver::font("Liberation", "Sans", variant)$ttf
  systemfonts::register_font(fig_font,
                             plain      = liberation("Regular"),
                             bold       = liberation("Bold"),
                             italic     = liberation("Italic"),
                             bolditalic = liberation("Bold Italic"))
}

# geom_text() and annotate() take size in mm, not points
pt_to_mm <- function(pt) pt / .pt

# Panel width and height in inches; the category bars get their height from
# the number of terms
panel_sizes <- list(
  "01_deseq2_pca_corrected"            = c(width = 3.0,  height = 1.8),
  "01_deseq2_12sample_volcano"         = c(width = 3.0,  height = 1.8),
  "01_deseq2_heatmap_top_de_corrected" = c(width = 2.7,  height = 3.2),
  "02_fgsea_GO_bars_top10"             = c(width = 3.85, height = 2.48),
  "02_gsea_overlay_curated"            = c(width = 3.3,  height = 4.14),
  "02_category_bars"                   = c(width = 4.3),
  "03_heatmap_cytoskeleton"            = c(width = 2.7,  height = 4.0),
  "04_wang_nes_lollipop"               = c(width = 2.7,  height = 1.4),
  "05_wang_rock_activation_lollipop"   = c(width = 2.7,  height = 1.55),
  "05_wang_rhoa_lollipop_supp"         = c(width = 7.0,  height = 2.25),
  "06_wang_WAS_vlnplot"                = c(width = 4.0,  height = 2.25)
)

theme_fig <- function() {
  theme(text         = element_text(family = fig_font, size = fig_pt[["title"]]),
        plot.title   = element_text(size = fig_pt[["title"]]),
        axis.title   = element_text(size = fig_pt[["title"]]),
        axis.text    = element_text(size = fig_pt[["text"]]),
        legend.title = element_text(size = fig_pt[["text"]]),
        legend.text  = element_text(size = fig_pt[["text"]]),
        strip.text   = element_text(size = fig_pt[["text"]]))
}

# Rasterise layers with thousands of points so the PDF stays small; axes and
# text stay vector
flatten_layers <- function(plot, layers = "Point") {
  ggrastr::rasterise(plot, layers = layers, dpi = 600)
}

save_panel <- function(plot, name, dir, size = panel_sizes[[name]]) {
  if (is.null(size) || !all(c("width", "height") %in% names(size))) {
    stop("No width and height for ", name, " in panel_sizes or `size`")
  }

  ggsave(file.path(dir, paste0(name, ".png")), plot,
         width = size[["width"]], height = size[["height"]], dpi = 300,
         device = ragg::agg_png, bg = "white")

  # The PDF uses fontconfig's substitute for Arial (e.g. Nimbus Sans), which
  # has the same character widths
  ggsave(file.path(dir, paste0(name, ".pdf")), plot,
         width = size[["width"]], height = size[["height"]],
         device = grDevices::cairo_pdf, bg = "transparent")
  invisible(plot)
}
