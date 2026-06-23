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

write_analysis_report <- function(summary_info, key_main, key_inter) {
  lines <- c(
    "# Primary Analysis Run Report",
    "",
    paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "## Analysis Scope",
    "",
    "- Source data: `../../data/release_7` and `../../data/release_8` relative to `R_for_review`.",
    "- Models use complete cases within each outcome-specific model.",
    "- Continuous outcomes, objective physical function, and continuous covariates are standardized within each model dataset.",
    "- Primary linear models report standardized beta coefficients, 95% confidence intervals, HC3 robust standard errors, R2, and delta R2.",
    "- Interaction analyses use nonparametric bootstrap percentile intervals and are intended as exploratory sensitivity evidence.",
    "",
    "## Dataset Counts",
    "",
    paste0("- Clinical biomarker rows: ", summary_info$clinical_rows, "."),
    paste0("- Objective physical function available: ", summary_info$objective_pf_n, "."),
    paste0("- Core multimodal complete rows: ", summary_info$core_multimodal_n, "."),
    "",
    "## Trace Results",
    "",
    paste0("- Core multimodal MemExec main effect beta: ", sprintf("%.3f", key_main$beta_std),
           "; delta R2: ", sprintf("%.3f", key_main$delta_r2),
           "; P: ", signif(key_main$p, 3), "."),
    paste0("- Core multimodal MemExec p-tau217 by physical-function interaction beta: ",
           sprintf("%.3f", key_inter$beta_int),
           "; bootstrap 95% CI: [", sprintf("%.3f", key_inter$beta_ci_low), ", ",
           sprintf("%.3f", key_inter$beta_ci_high), "]; delta R2: ",
           sprintf("%.3f", key_inter$delta_r2_int), "."),
    "",
    "## Generated Outputs",
    "",
    paste0("- Tables: ", paste(summary_info$tables, collapse = ", ")),
    paste0("- Figures: ", paste(summary_info$figures, collapse = ", ")),
    "",
    "## Session Information",
    "",
    "```",
    capture.output(sessionInfo()),
    "```"
  )
  readr::write_lines(lines, file.path(reports_dir, "primary_analysis_run_report.md"))
}

main <- function() {
  analysis_data <- load_analysis_data()

  base_covars <- c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos", "log_pTau217")
  base_covars_no_race <- c("Age", "Sex_Male", "ID_Education", "APOE_e4_pos", "log_pTau217")
  core_covars <- c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos", "log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD")
  core_covars_no_pf <- core_covars
  core_vars <- c("PhysicalFunction_Objective", core_covars)
  outcomes <- c("CDR_Global", "CDR_Sum", "MemExec_Composite", "ExecSpeed_Composite_Expanded", "Digit_Symbol_Substitution", "Trails_B_Time", "MMSE_Total", "SEVLT_DR_ZScore", "Memory_Composite_Expanded")
  primary_outcomes <- c("CDR_Global", "CDR_Sum", "MemExec_Composite", "ExecSpeed_Composite_Expanded", "Digit_Symbol_Substitution", "Trails_B_Time")

  analysis_data <- analysis_data %>%
    mutate(
      CDR_any_impairment = case_when(CDR_Global > 0 ~ 1, CDR_Global == 0 ~ 0, TRUE ~ NA_real_),
      core_multimodal_complete = if_else(if_all(all_of(core_vars), ~ !is.na(.x)), 1, 0)
    )

  write_rds(analysis_data, file.path(derived_dir, "final_analysis_dataset.rds"))
  write_csv(
    analysis_data %>% select(Med_ID, RaceGroup, Age, Sex_Male, ID_Education, APOE_e4_pos, log_pTau217, log_GFAP, MTL_SUVR, Centiloid, CT_MetaROI, Hippo_Total, ICV_HD, PhysicalFunction_Objective, MemExec_Composite, ExecSpeed_Composite_Expanded, CDR_Global, CDR_Sum, core_multimodal_complete),
    file.path(derived_dir, "final_analysis_dataset_selected.csv")
  )

  write_csv(make_table1(analysis_data), file.path(tables_dir, "table1_analysis_sets.csv"))
  write_csv(make_missingness(analysis_data), file.path(tables_dir, "table_missingness.csv"))
  write_csv(make_selection_table(analysis_data), file.path(tables_dir, "table_core_multimodal_selection.csv"))

  main_effects <- bind_rows(
    map_dfr(outcomes, ~ fit_effect(analysis_data, .x, "PhysicalFunction_Objective", base_covars) %>% mutate(dataset = "clinical_biomarker", .before = 1)),
    map_dfr(outcomes, ~ fit_effect(analysis_data, .x, "PhysicalFunction_Objective", core_covars) %>% mutate(dataset = "core_multimodal_adjusted", .before = 1)),
    map_dfr(outcomes, ~ fit_effect(analysis_data, .x, "PhysicalFunction_Full", base_covars) %>% mutate(dataset = "clinical_biomarker", .before = 1)),
    map_dfr(outcomes, ~ fit_effect(analysis_data, .x, "PhysicalFunction_Full", core_covars) %>% mutate(dataset = "core_multimodal_adjusted", .before = 1))
  ) %>%
    group_by(dataset, predictor) %>%
    mutate(q_bh = p.adjust(p, method = "BH"), q_bh_hc3 = p.adjust(p_hc3, method = "BH")) %>%
    ungroup()
  write_csv(main_effects, file.path(tables_dir, "table_main_effects.csv"))

  interactions <- map_dfr(primary_outcomes, ~ bootstrap_interaction(analysis_data, .x, core_covars_no_pf, b = 2000)) %>%
    mutate(q_bh = p.adjust(p_interaction, method = "BH"))
  write_csv(interactions, file.path(tables_dir, "table_core_multimodal_interactions_bootstrap.csv"))

  cdr_floor <- analysis_data %>%
    filter(!is.na(PhysicalFunction_Objective), !is.na(CDR_Global), !is.na(CDR_Sum)) %>%
    mutate(
      physical_function_tertile = ntile(PhysicalFunction_Objective, 3),
      physical_function_tertile = dplyr::recode(as.character(physical_function_tertile), `1` = "poor_function", `2` = "mid_function", `3` = "good_function")
    ) %>%
    group_by(physical_function_tertile) %>%
    summarise(
      n = n(),
      cdr_global_zero_pct = 100 * mean(CDR_Global == 0),
      cdr_sum_zero_pct = 100 * mean(CDR_Sum == 0),
      cdr_global_mean = mean(CDR_Global),
      cdr_sum_mean = mean(CDR_Sum),
      .groups = "drop"
    )

  cdr_binary <- bootstrap_logistic_interaction(analysis_data, "CDR_any_impairment", c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos"), b = 300)
  cdx_binary <- fit_logistic_interaction(analysis_data, "Impaired", c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos"))
  cdr_nonzero <- bind_rows(
    fit_interaction(analysis_data %>% filter(CDR_Global > 0), "CDR_Global", c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos")) %>% mutate(subset = "CDR_Global>0"),
    fit_interaction(analysis_data %>% filter(CDR_Sum > 0), "CDR_Sum", c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos")) %>% mutate(subset = "CDR_Sum>0")
  )
  cdr_ordinal <- fit_ordinal_cdr(analysis_data, c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos"))
  write_csv(cdr_floor, file.path(tables_dir, "table_cdr_floor_by_physical_function.csv"))
  write_csv(cdr_binary, file.path(tables_dir, "table_cdr_binary_interaction.csv"))
  write_csv(cdx_binary, file.path(tables_dir, "table_cdx_impairment_interaction.csv"))
  write_csv(cdr_nonzero, file.path(tables_dir, "table_cdr_nonzero_severity_interaction.csv"))
  write_csv(cdr_ordinal, file.path(tables_dir, "table_cdr_ordinal_sensitivity.csv"))

  motor_specs <- tribble(
    ~outcome, ~extra_adjustment,
    "Trails_B_Time", "Trails_A_Time",
    "Digit_Symbol_Substitution", "Trails_A_Time",
    "MemExec_Composite", "Trails_A_Time;Digit_Symbol_Substitution",
    "Memory_Composite_Expanded", "Trails_A_Time",
    "SEVLT_DR_ZScore", "Trails_A_Time"
  )
  motor <- bind_rows(
    pmap_dfr(motor_specs, function(outcome, extra_adjustment) {
      extra <- unlist(str_split(extra_adjustment, ";"))
      fit_effect(analysis_data, outcome, "PhysicalFunction_Objective", c(base_covars, extra)) %>%
        mutate(dataset = "clinical_biomarker", extra_motor_speed_adjustment = extra_adjustment, .before = 1)
    }),
    pmap_dfr(motor_specs, function(outcome, extra_adjustment) {
      extra <- unlist(str_split(extra_adjustment, ";"))
      fit_effect(analysis_data, outcome, "PhysicalFunction_Objective", c(core_covars, extra)) %>%
        mutate(dataset = "core_multimodal", extra_motor_speed_adjustment = extra_adjustment, .before = 1)
    })
  ) %>%
    group_by(dataset) %>%
    mutate(q_bh = p.adjust(p, method = "BH")) %>%
    ungroup()
  write_csv(motor, file.path(tables_dir, "table_motor_speed_sensitivity.csv"))

  nonmotor <- bind_rows(
    fit_effect(analysis_data, "NonMotor_Cog_Composite", "PhysicalFunction_Objective", base_covars) %>% mutate(dataset = "clinical_biomarker", outcome = "NonMotor_Cog_Composite", extra_adjustment = "none", .before = 1),
    fit_effect(analysis_data, "NonMotor_Cog_Composite", "PhysicalFunction_Objective", c(base_covars, "Trails_A_Time")) %>% mutate(dataset = "clinical_biomarker", outcome = "NonMotor_Cog_Composite", extra_adjustment = "Trails_A_Time", .before = 1),
    fit_effect(analysis_data, "NonMotor_Cog_Composite", "PhysicalFunction_Objective", core_covars) %>% mutate(dataset = "core_multimodal", outcome = "NonMotor_Cog_Composite", extra_adjustment = "none", .before = 1),
    fit_effect(analysis_data, "NonMotor_Cog_Composite", "PhysicalFunction_Objective", c(core_covars, "Trails_A_Time")) %>% mutate(dataset = "core_multimodal", outcome = "NonMotor_Cog_Composite", extra_adjustment = "Trails_A_Time", .before = 1),
    fit_interaction(analysis_data, "NonMotor_Cog_Composite", c("Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos")) %>% mutate(dataset = "clinical_biomarker", outcome = "NonMotor_Cog_Composite", extra_adjustment = NA_character_, .before = 1),
    fit_interaction(analysis_data, "NonMotor_Cog_Composite", core_covars_no_pf) %>% mutate(dataset = "core_multimodal", outcome = "NonMotor_Cog_Composite", extra_adjustment = NA_character_, .before = 1)
  )
  write_csv(nonmotor, file.path(tables_dir, "table_nonmotor_cognition_sensitivity.csv"))

  race_tab <- race_stratified(analysis_data, primary_outcomes, base_covars_no_race)
  write_csv(race_tab, file.path(tables_dir, "table_race_ethnicity_stratified_effects.csv"))

  vif_diag <- bind_rows(
    map_dfr(primary_outcomes, ~ vif_table(analysis_data, .x, c("PhysicalFunction_Objective", core_covars), "core_main_effect")),
    map_dfr(c("MemExec_Composite", "CDR_Global"), ~ vif_table(analysis_data, .x, c("log_pTau217", "PhysicalFunction_Objective", core_covars_no_pf), "core_interaction_reduced_terms"))
  )
  diagnostics <- bind_rows(
    map_dfr(primary_outcomes, ~ diagnostic_table(analysis_data, .x, c("PhysicalFunction_Objective", core_covars), "core_main_effect")),
    map_dfr(c("MemExec_Composite", "CDR_Global"), ~ diagnostic_table(analysis_data, .x, c("PhysicalFunction_Objective", base_covars), "clinical_main_effect"))
  )
  write_csv(vif_diag, file.path(tables_dir, "table_vif_condition_number.csv"))
  write_csv(diagnostics, file.path(tables_dir, "table_model_diagnostics.csv"))

  plot_main_effects(main_effects)
  plot_interactions(interactions)

  summary_info <- list(
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    r_version = R.version.string,
    clinical_rows = nrow(analysis_data),
    objective_pf_n = sum(!is.na(analysis_data$PhysicalFunction_Objective)),
    core_multimodal_n = sum(analysis_data$core_multimodal_complete == 1, na.rm = TRUE),
    tables = list.files(tables_dir, pattern = "\\.csv$", full.names = FALSE),
    figures = list.files(figures_dir, full.names = FALSE)
  )
  write_json(summary_info, file.path(logs_dir, "analysis_manifest.json"), pretty = TRUE, auto_unbox = TRUE)

  key_main <- main_effects %>%
    filter(dataset == "core_multimodal_adjusted", predictor == "PhysicalFunction_Objective", outcome == "MemExec_Composite") %>%
    slice(1)
  key_inter <- interactions %>%
    filter(outcome == "MemExec_Composite") %>%
    slice(1)
  write_analysis_report(summary_info, key_main, key_inter)
  writeLines(jsonlite::toJSON(summary_info, pretty = TRUE, auto_unbox = TRUE))
}

main()
