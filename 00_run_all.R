#!/usr/bin/env Rscript

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  hit <- args[grepl(file_arg, args, fixed = TRUE)]
  if (length(hit) == 0) return(normalizePath(getwd(), mustWork = FALSE))
  normalizePath(sub(file_arg, "", hit[[1]], fixed = TRUE), mustWork = FALSE)
}

project_root <- normalizePath(file.path(dirname(script_path()), ".."), mustWork = FALSE)
scripts_dir <- file.path(project_root, "scripts")

run_script <- function(file_name) {
  message("Running ", file_name)
  rscript <- file.path(R.home("bin"), "Rscript")
  status <- system2(rscript, file.path(scripts_dir, file_name))
  if (!identical(status, 0L)) {
    stop("Script failed: ", file_name, call. = FALSE)
  }
}

run_script("01_run_primary_analysis.R")
run_script("02_run_multiple_imputation.R")
run_script("03_run_cognitively_normal_sensitivity.R")
run_script("04_run_flow_and_at_tables.R")
run_script("05_render_manuscript_figures.R")

message("All reviewer-facing analysis and figure scripts completed.")
