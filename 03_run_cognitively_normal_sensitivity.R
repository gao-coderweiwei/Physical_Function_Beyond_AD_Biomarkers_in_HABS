#!/usr/bin/env Rscript

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  hit <- args[grepl(file_arg, args, fixed = TRUE)]
  if (length(hit) == 0) return(normalizePath(getwd(), mustWork = FALSE))
  normalizePath(sub(file_arg, "", hit[[1]], fixed = TRUE), mustWork = FALSE)
}

project_root <- normalizePath(file.path(dirname(script_path()), ".."), mustWork = FALSE)
source(file.path(project_root, "R", "analysis_functions.R"))

run_subset_models <- function(df, outcomes, covars, label, min_n = 50) {
  bind_rows(lapply(outcomes, function(outcome) {
    res <- fit_effect(df, outcome, "PhysicalFunction_Objective", covars, min_n = min_n)
    if (is.null(res)) return(NULL)
    mutate(res, analysis_set = label, .before = 1)
  })) %>%
    group_by(analysis_set) %>%
    mutate(q_bh = p.adjust(p, method = "BH")) %>%
    ungroup()
}

build_wide_comparison <- function(results) {
  rows <- list()
  for (outcome in unique(results$outcome)) {
    row <- list(outcome = outcome)
    for (set_name in unique(results$analysis_set)) {
      r <- results[results$outcome == outcome & results$analysis_set == set_name, ]
      if (nrow(r) == 1) {
        row[[paste0(set_name, "_n")]] <- r$n
        row[[paste0(set_name, "_beta")]] <- r$beta_std
        row[[paste0(set_name, "_ci_low")]] <- r$ci_low
        row[[paste0(set_name, "_ci_high")]] <- r$ci_high
        row[[paste0(set_name, "_p")]] <- r$p
        row[[paste0(set_name, "_q_bh")]] <- r$q_bh
        row[[paste0(set_name, "_delta_r2")]] <- r$delta_r2
      }
    }
    rows[[length(rows) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
  }
  bind_rows(rows)
}

main <- function() {
  analysis_data <- load_analysis_data()
  core_covars <- c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos", "log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD")
  base_covars <- c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos", "log_pTau217")
  core_vars <- c("PhysicalFunction_Objective", core_covars)
  analysis_data <- analysis_data %>%
    mutate(core_multimodal_complete = if_else(if_all(all_of(core_vars), ~ !is.na(.x)), 1, 0))

  cognitive_outcomes <- c(
    "MemExec_Composite", "ExecSpeed_Composite_Expanded", "Digit_Symbol_Substitution",
    "Trails_B_Time", "NonMotor_Cog_Composite", "Memory_Composite_Expanded",
    "MMSE_Total", "SEVLT_DR_ZScore"
  )

  normal_by_clinical_diagnosis <- analysis_data %>% filter(CDX_Cog == 0)
  normal_by_cdr_global <- analysis_data %>% filter(CDR_Global == 0)

  long_results <- bind_rows(
    run_subset_models(analysis_data, cognitive_outcomes, base_covars, "full_clinical_biomarker"),
    run_subset_models(analysis_data, cognitive_outcomes, core_covars, "full_core_multimodal"),
    run_subset_models(normal_by_clinical_diagnosis, cognitive_outcomes, base_covars, "normal_diagnosis_clinical_biomarker"),
    run_subset_models(normal_by_clinical_diagnosis, cognitive_outcomes, core_covars, "normal_diagnosis_core_multimodal"),
    run_subset_models(normal_by_cdr_global, cognitive_outcomes, base_covars, "cdr_global_zero_clinical_biomarker"),
    run_subset_models(normal_by_cdr_global, cognitive_outcomes, core_covars, "cdr_global_zero_core_multimodal")
  )
  wide_results <- build_wide_comparison(long_results)

  sample_sizes <- tibble::tibble(
    set = c(
      "full_sample",
      "normal_by_clinical_diagnosis",
      "cdr_global_zero",
      "normal_by_clinical_diagnosis_and_cdr_global_zero",
      "normal_by_clinical_diagnosis_core_multimodal",
      "cdr_global_zero_core_multimodal"
    ),
    n = c(
      nrow(analysis_data),
      nrow(normal_by_clinical_diagnosis),
      nrow(normal_by_cdr_global),
      nrow(analysis_data %>% filter(CDX_Cog == 0, CDR_Global == 0)),
      nrow(normal_by_clinical_diagnosis %>% filter(core_multimodal_complete == 1)),
      nrow(normal_by_cdr_global %>% filter(core_multimodal_complete == 1))
    )
  )

  write_csv(wide_results, file.path(tables_dir, "table_cognitively_normal_subset.csv"))
  write_csv(long_results, file.path(tables_dir, "table_cognitively_normal_subset_long.csv"))
  write_csv(sample_sizes, file.path(tables_dir, "table_cognitively_normal_subset_counts.csv"))
  writeLines(capture.output(sessionInfo()), file.path(logs_dir, "session_info_cognitively_normal.txt"))

  writeLines(
    c(
      "# Cognitively Normal Sensitivity Report",
      "",
      paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      "",
      "## Subset Definitions",
      "",
      "- Clinically normal diagnosis: participants classified as cognitively normal in the HABS-HD clinical diagnosis variable.",
      "- CDR Global zero: participants with Clinical Dementia Rating Global score equal to 0.",
      "",
      "## Sample Sizes",
      "",
      paste0("- ", sample_sizes$set, ": ", sample_sizes$n),
      "",
      "The code retains the source-data variable name only inside executable filtering logic; output labels use reader-facing descriptions."
    ),
    file.path(reports_dir, "cognitively_normal_sensitivity_report.md")
  )
  message("Wrote cognitively normal sensitivity outputs.")
}

main()
