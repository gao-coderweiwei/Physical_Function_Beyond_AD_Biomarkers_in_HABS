#!/usr/bin/env Rscript

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  hit <- args[grepl(file_arg, args, fixed = TRUE)]
  if (length(hit) == 0) return(normalizePath(getwd(), mustWork = FALSE))
  normalizePath(sub(file_arg, "", hit[[1]], fixed = TRUE), mustWork = FALSE)
}

project_root <- normalizePath(file.path(dirname(script_path()), ".."), mustWork = FALSE)
run_args <- commandArgs(trailingOnly = TRUE)
panels_only <- "--panels-only" %in% run_args

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(forcats)
  library(scales)
  library(svglite)
  library(ragg)
  library(grid)
})

source(file.path(project_root, "R", "figure_palettes.R"))
source(file.path(project_root, "R", "figure_theme.R"))
source(file.path(project_root, "R", "figure_data_prep.R"))
source(file.path(project_root, "R", "figure_panels", "figure2_panels.R"))
source(file.path(project_root, "R", "figure_panels", "figure3_panels.R"))
source(file.path(project_root, "R", "figure_panels", "figure3_interaction_panels.R"))

main <- function() {
  rendered_dir <- file.path(project_root, "outputs", "figures")
  panel_dir <- file.path(project_root, "outputs", "figures", "panels")
  report_dir <- file.path(project_root, "outputs", "reports")
  figure_source_dir <- file.path(project_root, "outputs", "figure_source_data")
  dir.create(rendered_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_source_dir, recursive = TRUE, showWarnings = FALSE)

  set.seed(20260619)
  fig_data <- prepare_figure_new_data(project_root, project_root)

  figure2a <- make_figure2a(fig_data$main_effects)
  figure2b <- make_figure2b(fig_data$delta_r2)
  figure2c <- make_figure2c(fig_data$partial_residuals)
  figure2d <- make_figure2d(fig_data$corr_long)
  figure2e <- make_figure2e(fig_data$biomarker_scatter)

  figure2_design <- "
AAAABBB
CCCCCCC
DDDEEEE
"
  figure2 <- figure2a + figure2b + figure2c + figure2d + figure2e +
    plot_layout(design = figure2_design, heights = c(0.90, 0.78, 1.42)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 8.8, face = "bold", family = font_main))

  figure3a <- make_figure3a(fig_data$motor_speed)
  figure3b <- make_figure3b(fig_data$race_effects)
  figure3c <- make_figure3c(fig_data$component_coherence)
  figure3d <- make_figure3d(fig_data$race_distribution)
  figure3e <- make_figure3e(fig_data$cognition_scatter)
  figure3f <- make_figure3f(fig_data$at_distribution)
  figure3g <- make_figure3g(fig_data$boot_distribution, fig_data$boot_summary)
  figure3h <- make_figure3h(fig_data$simple_slopes)
  figure3i <- make_figure3i(fig_data$cdr_floor)
  figure3j <- make_figure3j(fig_data$cdr_decomposition)
  figure3k <- make_figure3k(fig_data$sign_stability)

  figure3_design <- "
AAABBBCC
DDDEEEFF
GGGGHHHH
IIJJJKKK
"
  figure3 <- figure3a + figure3b + figure3c + figure3d + figure3e + figure3f +
    figure3g + figure3h + figure3i + figure3j + figure3k +
    plot_layout(design = figure3_design, heights = c(0.95, 0.95, 1.00, 0.92)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(size = 8.8, face = "bold", family = font_main))

  panel_specs <- list(
    figure2a = list(plot = figure2a, width = 92, height = 70),
    figure2b = list(plot = figure2b, width = 74, height = 70),
    figure2c = list(plot = figure2c, width = 178, height = 58),
    figure2d = list(plot = figure2d, width = 104, height = 98),
    figure2e = list(plot = figure2e, width = 104, height = 78),
    figure3a = list(plot = figure3a, width = 74, height = 68),
    figure3b = list(plot = figure3b, width = 88, height = 68),
    figure3c = list(plot = figure3c, width = 55, height = 68),
    figure3d = list(plot = figure3d, width = 61, height = 68),
    figure3e = list(plot = figure3e, width = 92, height = 68),
    figure3f = list(plot = figure3f, width = 57, height = 68),
    figure3g = list(plot = figure3g, width = 104, height = 72),
    figure3h = list(plot = figure3h, width = 76, height = 72),
    figure3i = list(plot = figure3i, width = 60, height = 62),
    figure3j = list(plot = figure3j, width = 60, height = 62),
    figure3k = list(plot = figure3k, width = 64, height = 62)
  )

  for (panel_name in names(panel_specs)) {
    spec <- panel_specs[[panel_name]]
    save_panel_preview(spec$plot, file.path(panel_dir, panel_name), width_mm = spec$width, height_mm = spec$height)
  }

  expected_panel_files <- as.vector(outer(file.path(panel_dir, names(panel_specs)), c("png", "svg", "pdf"), paste, sep = "."))
  missing_panel_files <- expected_panel_files[!file.exists(expected_panel_files) | file.info(expected_panel_files)$size <= 0]
  if (length(missing_panel_files) > 0) {
    stop("Missing or empty panel export files: ", paste(missing_panel_files, collapse = ", "))
  }

  if (!panels_only) {
    save_plot_bundle(figure2, file.path(rendered_dir, "Figure2_core_biomarker_landscape"), width_mm = 183, height_mm = 174)
    save_plot_bundle(figure3, file.path(rendered_dir, "Figure3_sensitivity_and_exploratory_boundaries"), width_mm = 183, height_mm = 236)

    expected_combined_files <- as.vector(outer(
      file.path(rendered_dir, c("Figure2_core_biomarker_landscape", "Figure3_sensitivity_and_exploratory_boundaries")),
      c("pdf", "svg", "tiff", "png"),
      paste,
      sep = "."
    ))
    missing_combined_files <- expected_combined_files[!file.exists(expected_combined_files) | file.info(expected_combined_files)$size <= 0]
    if (length(missing_combined_files) > 0) {
      stop("Missing or empty combined figure files: ", paste(missing_combined_files, collapse = ", "))
    }
  }

  source_files <- list.files(figure_source_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(source_files) < 17) {
    stop("Expected at least 17 traceable figure source-data CSV files, found ", length(source_files))
  }
  if (any(file.info(source_files)$size <= 0)) {
    stop("At least one figure source-data CSV is empty.")
  }

  package_versions <- sapply(
    c("ggplot2", "patchwork", "dplyr", "tidyr", "readr", "forcats", "scales", "svglite", "ragg"),
    function(pkg) as.character(utils::packageVersion(pkg))
  )

  figure_log <- c(
    "# Manuscript Figure Render Log",
    "",
    paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "## Figure Contract",
    "",
    "- Figure 2: core biomarker landscape with panels A-E.",
    "- Figure 3: robustness, subgroup, and exploratory interaction boundaries with panels A-K.",
    "- Figure 3 combines the previous sensitivity and exploratory-interaction displays into one manuscript figure to match the current manuscript numbering.",
    "- Combined figures are exported as PDF, SVG, TIFF, and PNG; single panels are exported as PDF, SVG, and PNG.",
    "- Figure colors use the manuscript palette and avoid red-green contrasts.",
    "",
    "## Data Checks",
    "",
    paste0("- Core multimodal correlation set: n=", fig_data$core_n, " complete cases."),
    paste0("- Source-data CSV files generated: ", length(source_files), "."),
    paste0("- Panel files verified: ", length(expected_panel_files), "."),
    "",
    "## Package Versions",
    "",
    paste0("- ", names(package_versions), ": ", package_versions),
    "",
    "## Session Information",
    "",
    "```",
    capture.output(sessionInfo()),
    "```"
  )
  writeLines(figure_log, file.path(report_dir, "figure_render_log.md"), useBytes = TRUE)
  message("Rendered reviewer-facing manuscript figure files.")
}

main()
