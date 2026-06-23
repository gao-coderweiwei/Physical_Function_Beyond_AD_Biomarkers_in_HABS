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

main <- function() {
  analysis_data <- load_analysis_data()
  total_n <- nrow(analysis_data)

  base_vars <- c("PhysicalFunction_Objective", "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education")
  base_ok <- complete.cases(analysis_data[, base_vars])
  base_n <- sum(base_ok)

  core_vars <- c(
    "PhysicalFunction_Objective", "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education",
    "log_pTau217", "APOE_e4_pos", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD"
  )
  core_ok <- complete.cases(analysis_data[, core_vars])
  core_n <- sum(core_ok)
  core_cn_n <- sum(core_ok & analysis_data$CDX_Cog == 0, na.rm = TRUE)

  main_effects_path <- file.path(tables_dir, "table_main_effects.csv")
  clinical_n_min <- NA_integer_
  clinical_n_max <- NA_integer_
  if (file.exists(main_effects_path)) {
    main_effects <- readr::read_csv(main_effects_path, show_col_types = FALSE)
    clinical_n <- main_effects %>%
      filter(dataset == "clinical_biomarker", predictor == "PhysicalFunction_Objective") %>%
      pull(n)
    clinical_n_min <- min(clinical_n, na.rm = TRUE)
    clinical_n_max <- max(clinical_n, na.rm = TRUE)
  }

  flow <- tibble::tibble(
    step = c(
      "Release-linked HABS-HD clinical biomarker file",
      "Race and ethnicity classified as non-Hispanic Black, Hispanic Mexican American, or non-Hispanic White",
      "Objective physical function and demographic covariates complete",
      "Clinical biomarker analysis set across model-specific outcomes",
      "Core multimodal complete-case sample",
      "Core multimodal participants classified as cognitively normal"
    ),
    n = c(total_n, total_n, base_n, NA_integer_, core_n, core_cn_n),
    n_min = c(NA_integer_, NA_integer_, NA_integer_, clinical_n_min, NA_integer_, NA_integer_),
    n_max = c(NA_integer_, NA_integer_, NA_integer_, clinical_n_max, NA_integer_, NA_integer_),
    excluded_from_prior_step = c(NA_integer_, 0L, total_n - base_n, NA_integer_, base_n - core_n, NA_integer_),
    primary_reason = c(
      NA_character_,
      NA_character_,
      "Missing objective physical function or demographic covariates",
      "Model-specific missingness in outcome, plasma p-tau217, APOE e4, or covariates",
      "Missing GFAP, tau PET, amyloid PET, structural MRI, or intracranial-volume covariates",
      NA_character_
    )
  )

  at_data <- analysis_data[core_ok, ] %>%
    mutate(
      A_positive = Centiloid >= 24,
      T_positive = MTL_SUVR >= 1.26,
      classification = dplyr::case_when(
        !A_positive & !T_positive ~ "A-/T-",
        A_positive & !T_positive ~ "A+/T-",
        !A_positive & T_positive ~ "A-/T+",
        A_positive & T_positive ~ "A+/T+",
        TRUE ~ NA_character_
      )
    )
  at_table <- at_data %>%
    count(classification, name = "n") %>%
    mutate(percent = round(100 * n / sum(n), 1)) %>%
    arrange(factor(classification, levels = c("A-/T-", "A+/T-", "A-/T+", "A+/T+")))

  write_csv(flow, file.path(tables_dir, "table_strobe_flow.csv"))
  write_csv(at_table, file.path(tables_dir, "table_at_classification.csv"))
  writeLines(capture.output(sessionInfo()), file.path(logs_dir, "session_info_flow_and_at.txt"))

  writeLines(
    c(
      "# Participant Flow and A/T Classification Report",
      "",
      paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      "",
      "- Participant-flow counts are derived directly from the loaded HABS-HD analysis dataset.",
      "- The clinical biomarker analysis set is reported as a model-specific N range when the primary-analysis table is available.",
      "- A/T classification uses Centiloid >= 24 for amyloid positivity and medial temporal tau PET SUVR >= 1.26 for tau positivity, matching the figure source-data preparation."
    ),
    file.path(reports_dir, "flow_and_at_report.md")
  )
  message("Wrote flow and A/T classification outputs.")
}

main()
