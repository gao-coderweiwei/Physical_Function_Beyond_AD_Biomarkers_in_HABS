library(ggplot2)
library(grid)

font_main <- "Arial"

theme_pub <- function(base_size = 6.6, base_family = font_main) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.34, colour = "#111111"),
      axis.ticks = element_line(linewidth = 0.30, colour = "#111111"),
      axis.title = element_text(size = base_size, colour = "#111111"),
      axis.text = element_text(size = base_size - 0.35, colour = "#111111"),
      legend.title = element_text(size = base_size - 0.1, colour = "#111111"),
      legend.text = element_text(size = base_size - 0.45, colour = "#111111"),
      legend.key.height = unit(3.0, "mm"),
      legend.key.width = unit(4.0, "mm"),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.05, face = "bold", colour = "#111111"),
      plot.title = element_text(size = base_size + 0.7, face = "bold", colour = "#111111", hjust = 0),
      plot.subtitle = element_blank(),
      plot.tag = element_text(size = base_size + 2.0, face = "bold", colour = "#111111"),
      panel.grid = element_blank(),
      plot.margin = margin(3.5, 4.5, 3.5, 4.5)
    )
}

theme_set(theme_pub())

save_plot_bundle <- function(plot, base_path, width_mm, height_mm, dpi = 600) {
  dir.create(dirname(base_path), recursive = TRUE, showWarnings = FALSE)
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  svglite::svglite(
    paste0(base_path, ".svg"),
    width = width_in,
    height = height_in,
    system_fonts = list(sans = font_main)
  )
  print(plot)
  grDevices::dev.off()

  grDevices::cairo_pdf(
    paste0(base_path, ".pdf"),
    width = width_in,
    height = height_in,
    family = font_main
  )
  print(plot)
  grDevices::dev.off()

  ragg::agg_tiff(
    paste0(base_path, ".tiff"),
    width = width_in,
    height = height_in,
    units = "in",
    res = dpi,
    compression = "lzw"
  )
  print(plot)
  grDevices::dev.off()

  ragg::agg_png(
    paste0(base_path, ".png"),
    width = width_in,
    height = height_in,
    units = "in",
    res = 220,
    background = "white"
  )
  print(plot)
  grDevices::dev.off()
}

save_panel_preview <- function(plot, base_path, width_mm = 82, height_mm = 62) {
  dir.create(dirname(base_path), recursive = TRUE, showWarnings = FALSE)
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  ragg::agg_png(
    paste0(base_path, ".png"),
    width = width_in,
    height = height_in,
    units = "in",
    res = 220,
    background = "white"
  )
  print(plot)
  grDevices::dev.off()

  svglite::svglite(
    paste0(base_path, ".svg"),
    width = width_in,
    height = height_in,
    system_fonts = list(sans = font_main)
  )
  print(plot)
  grDevices::dev.off()

  grDevices::cairo_pdf(
    paste0(base_path, ".pdf"),
    width = width_in,
    height = height_in,
    family = font_main
  )
  print(plot)
  grDevices::dev.off()
}
