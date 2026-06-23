suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(forcats)
})

z_score <- function(x) {
  x <- as.numeric(x)
  sx <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) return(rep(NA_real_, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 4) return(NA_real_)
  stats::cor(x[ok], y[ok], method = "spearman")
}

prepare_figure_new_data <- function(package_root, figure_root) {
  tables_dir <- file.path(package_root, "outputs", "tables")
  selected_source_dir <- file.path(package_root, "outputs", "figure_source_data_manuscript_selected")
  source_out <- file.path(figure_root, "outputs", "figure_source_data")
  dir.create(source_out, recursive = TRUE, showWarnings = FALSE)

  analysis_data <- readRDS(file.path(package_root, "outputs", "derived_data", "final_analysis_dataset.rds"))

  outcome_map <- c(
    CDR_Global = "CDR Global",
    CDR_Sum = "CDR-SB",
    MemExec_Composite = "MemExec",
    ExecSpeed_Composite_Expanded = "Exec-speed",
    Digit_Symbol_Substitution = "Digit Symbol",
    Trails_B_Time = "Trails B"
  )
  outcome_order <- unname(outcome_map)

  main_raw <- read_csv(file.path(tables_dir, "table_main_effects.csv"), show_col_types = FALSE)
  main_effects <- main_raw %>%
    filter(
      predictor == "PhysicalFunction_Objective",
      dataset %in% c("clinical_biomarker", "core_multimodal_adjusted"),
      outcome %in% names(outcome_map)
    ) %>%
    transmute(
      dataset = recode(
        dataset,
        clinical_biomarker = "Clinical",
        core_multimodal_adjusted = "Core multimodal"
      ),
      outcome,
      outcome_label = unname(outcome_map[outcome]),
      n,
      beta = beta_std,
      lo = ci_low_hc3,
      hi = ci_high_hc3,
      delta_r2 = delta_r2,
      p_hc3,
      q_hc3 = q_bh_hc3
    ) %>%
    mutate(
      dataset = factor(dataset, levels = c("Clinical", "Core multimodal")),
      outcome_label = factor(outcome_label, levels = rev(outcome_order))
    )
  write_csv(main_effects, file.path(source_out, "figure2a_main_effects.csv"))

  delta_r2 <- main_effects %>%
    transmute(dataset, outcome, outcome_label, n, delta_r2_pct = 100 * delta_r2)
  write_csv(delta_r2, file.path(source_out, "figure2b_delta_r2.csv"))

  partial_residuals <- read_csv(
    file.path(selected_source_dir, "figure2c_core_partial_residuals.csv"),
    show_col_types = FALSE
  ) %>%
    group_by(outcome) %>%
    mutate(
      pf_z = z_score(partial_pf),
      outcome_z = z_score(partial_outcome)
    ) %>%
    ungroup() %>%
    select(outcome, RaceGroup, pf_z, outcome_z, density)
  write_csv(partial_residuals, file.path(source_out, "figure2c_partial_residuals.csv"))

  correlation_vars <- c(
    "PhysicalFunction_Objective", "log_pTau217", "log_GFAP", "log_MTL",
    "log_Centiloid", "CT_MetaROI", "Hippo_Total", "MemExec_Composite",
    "ExecSpeed_Composite_Expanded", "Memory_Composite_Expanded"
  )
  correlation_labels <- c(
    PhysicalFunction_Objective = "Objective PF",
    log_pTau217 = "p-tau217",
    log_GFAP = "GFAP",
    log_MTL = "Tau PET",
    log_Centiloid = "Amyloid PET",
    CT_MetaROI = "Cortical thickness",
    Hippo_Total = "Hippocampal volume",
    MemExec_Composite = "MemExec",
    ExecSpeed_Composite_Expanded = "Exec-speed",
    Memory_Composite_Expanded = "Memory"
  )
  core_data <- analysis_data %>%
    filter(core_multimodal_complete == 1) %>%
    select(all_of(correlation_vars)) %>%
    drop_na()

  corr_matrix <- stats::cor(core_data, method = "spearman")
  corr_long <- as.data.frame(as.table(corr_matrix), stringsAsFactors = FALSE) %>%
    transmute(
      x_var = as.character(Var1),
      y_var = as.character(Var2),
      x_label = unname(correlation_labels[x_var]),
      y_label = unname(correlation_labels[y_var]),
      rho = Freq,
      n = nrow(core_data)
    ) %>%
    mutate(
      x_label = factor(x_label, levels = unname(correlation_labels)),
      y_label = factor(y_label, levels = rev(unname(correlation_labels))),
      x_index = as.integer(x_label),
      y_index_original = match(as.character(y_label), unname(correlation_labels))
    ) %>%
    filter(x_index <= y_index_original)
  write_csv(corr_long, file.path(source_out, "figure2d_correlation_matrix.csv"))

  biomarker_map <- c(
    log_pTau217 = "Plasma p-tau217",
    log_GFAP = "Plasma GFAP",
    log_MTL = "Tau PET",
    log_Centiloid = "Amyloid PET",
    CT_MetaROI = "Cortical thickness",
    Hippo_Total = "Hippocampal volume"
  )
  biomarker_scatter <- analysis_data %>%
    filter(core_multimodal_complete == 1) %>%
    select(PhysicalFunction_Objective, all_of(names(biomarker_map))) %>%
    mutate(pf_z = z_score(PhysicalFunction_Objective)) %>%
    pivot_longer(
      cols = all_of(names(biomarker_map)),
      names_to = "biomarker",
      values_to = "value"
    ) %>%
    group_by(biomarker) %>%
    mutate(
      biomarker_z = z_score(value),
      biomarker_label = unname(biomarker_map[biomarker]),
      rho = safe_spearman(pf_z, biomarker_z),
      n = sum(is.finite(pf_z) & is.finite(biomarker_z)),
      facet_label = sprintf("%s\nrho = %.2f", biomarker_label, rho[1])
    ) %>%
    ungroup() %>%
    mutate(
      biomarker_label = factor(biomarker_label, levels = unname(biomarker_map)),
      biomarker_order = as.integer(biomarker_label),
      facet_label = factor(
        facet_label,
        levels = unique(facet_label[order(biomarker_order)])
      )
    ) %>%
    select(biomarker, biomarker_label, facet_label, n, rho, pf_z, biomarker_z)
  write_csv(biomarker_scatter, file.path(source_out, "figure2e_biomarker_scatter.csv"))

  motor_speed <- read_csv(
    file.path(selected_source_dir, "figure3a_motor_speed_sensitivity.csv"),
    show_col_types = FALSE
  ) %>%
    mutate(
      adjustment = factor(adjustment, levels = c("Standard", "+ Trails A", "+ Trails A + Digit")),
      outcome_label = factor(outcome_label, levels = rev(c("MemExec", "Digit Symbol", "Trails B")))
    )
  write_csv(motor_speed, file.path(source_out, "figure3a_motor_speed.csv"))

  race_effects <- read_csv(
    file.path(selected_source_dir, "figure3b_race_stratified.csv"),
    show_col_types = FALSE
  ) %>%
    mutate(
      RaceGroup = factor(RaceGroup, levels = c("Hispanic-MA", "NHB", "NHW")),
      outcome_label_chr = factor(
        outcome_label_chr,
        levels = c("CDR Global", "CDR-SB", "Trails B", "MemExec", "Exec-speed", "Digit Symbol")
      )
    )
  write_csv(race_effects, file.path(source_out, "figure3b_race_effects.csv"))

  component_map <- c(
    Tug_Time = "Faster TUG",
    Gait_Speed_Time_Shorter_Of_Two = "Faster gait",
    Total_Balance_Tests_Score = "Balance score",
    Total_Score_SPPB = "SPPB total",
    Repeated_Chair_Stand_Time = "Faster chair stand",
    Total_Gait_Speed_Score = "Gait score"
  )
  time_components <- c("Tug_Time", "Gait_Speed_Time_Shorter_Of_Two", "Repeated_Chair_Stand_Time")
  component_rows <- lapply(names(component_map), function(v) {
    x <- as.numeric(analysis_data[[v]])
    if (v %in% time_components) x <- -x
    pf <- as.numeric(analysis_data$PhysicalFunction_Objective)
    ok <- is.finite(x) & is.finite(pf)
    data.frame(
      component = unname(component_map[v]),
      variable = v,
      n = sum(ok),
      rho = stats::cor(x[ok], pf[ok], method = "spearman"),
      stringsAsFactors = FALSE
    )
  })
  component_coherence <- bind_rows(component_rows) %>%
    mutate(component = fct_reorder(component, rho))
  write_csv(component_coherence, file.path(source_out, "figure3c_component_coherence.csv"))

  race_distribution <- analysis_data %>%
    transmute(
      RaceGroup = factor(RaceGroup, levels = c("Hispanic-MA", "NHB", "NHW")),
      pf_z = z_score(PhysicalFunction_Objective)
    ) %>%
    filter(!is.na(RaceGroup), is.finite(pf_z))
  write_csv(race_distribution, file.path(source_out, "figure3d_pf_by_race.csv"))

  cognition_map <- c(
    MemExec_Composite = "MemExec",
    ExecSpeed_Composite_Expanded = "Exec-speed",
    Digit_Symbol_Substitution = "Digit Symbol",
    Trails_B_Time = "Trails B"
  )
  cognition_scatter <- analysis_data %>%
    select(PhysicalFunction_Objective, all_of(names(cognition_map))) %>%
    mutate(pf_z = z_score(PhysicalFunction_Objective)) %>%
    pivot_longer(
      cols = all_of(names(cognition_map)),
      names_to = "outcome",
      values_to = "value"
    ) %>%
    mutate(value = if_else(outcome == "Trails_B_Time", -value, value)) %>%
    group_by(outcome) %>%
    mutate(
      outcome_z = z_score(value),
      outcome_label = unname(cognition_map[outcome]),
      rho = safe_spearman(pf_z, outcome_z),
      n = sum(is.finite(pf_z) & is.finite(outcome_z)),
      facet_label = sprintf("%s\nrho = %.2f", outcome_label, rho[1])
    ) %>%
    ungroup() %>%
    filter(is.finite(pf_z), is.finite(outcome_z)) %>%
    select(outcome, outcome_label, facet_label, n, rho, pf_z, outcome_z)
  write_csv(cognition_scatter, file.path(source_out, "figure3e_cognition_scatter.csv"))

  at_distribution <- analysis_data %>%
    filter(core_multimodal_complete == 1) %>%
    mutate(
      A_pos = Centiloid >= 24,
      T_pos = MTL_SUVR >= 1.26,
      AT_group = case_when(
        !A_pos & !T_pos ~ "A-/T-",
        !A_pos & T_pos ~ "A-/T+",
        A_pos & !T_pos ~ "A+/T-",
        A_pos & T_pos ~ "A+/T+",
        TRUE ~ NA_character_
      ),
      AT_group = factor(AT_group, levels = c("A-/T-", "A-/T+", "A+/T-", "A+/T+")),
      pf_z = z_score(PhysicalFunction_Objective)
    ) %>%
    select(AT_group, pf_z) %>%
    drop_na()
  write_csv(at_distribution, file.path(source_out, "figure3f_pf_by_at.csv"))

  boot_summary <- read_csv(
    file.path(selected_source_dir, "figure3g_bootstrap_summary.csv"),
    show_col_types = FALSE
  )
  boot_distribution <- read_csv(
    file.path(selected_source_dir, "figure3g_bootstrap_distribution.csv"),
    show_col_types = FALSE
  ) %>%
    select(-outcome_label) %>%
    left_join(boot_summary %>% select(outcome, outcome_label), by = "outcome")
  write_csv(boot_distribution, file.path(source_out, "figure3g_bootstrap_distribution.csv"))
  write_csv(boot_summary, file.path(source_out, "figure3g_bootstrap_summary.csv"))

  simple_slopes <- read_csv(
    file.path(selected_source_dir, "figure3h_memexec_simple_slopes.csv"),
    show_col_types = FALSE
  )
  write_csv(simple_slopes, file.path(source_out, "figure3h_simple_slopes.csv"))

  cdr_floor <- read_csv(
    file.path(selected_source_dir, "figure3i_cdr_floor.csv"),
    show_col_types = FALSE
  ) %>%
    rename(pf_group = tertile, cdr_group = status)
  write_csv(cdr_floor, file.path(source_out, "figure3i_cdr_floor.csv"))

  cdr_decomposition <- read_csv(
    file.path(selected_source_dir, "figure3j_cdr_decomposition.csv"),
    show_col_types = FALSE
  ) %>%
    rename(component = model)
  write_csv(cdr_decomposition, file.path(source_out, "figure3j_cdr_decomposition.csv"))

  sign_stability <- boot_distribution %>%
    left_join(
      boot_summary %>% select(outcome, beta_int),
      by = "outcome"
    ) %>%
    group_by(outcome, outcome_label, beta_int) %>%
    summarise(
      boot_n = n(),
      same_sign_pct = 100 * mean(sign(beta_int_boot) == sign(beta_int), na.rm = TRUE),
      .groups = "drop"
    )
  write_csv(sign_stability, file.path(source_out, "figure3k_sign_stability.csv"))

  list(
    main_effects = main_effects,
    delta_r2 = delta_r2,
    partial_residuals = partial_residuals,
    corr_long = corr_long,
    biomarker_scatter = biomarker_scatter,
    motor_speed = motor_speed,
    race_effects = race_effects,
    component_coherence = component_coherence,
    race_distribution = race_distribution,
    cognition_scatter = cognition_scatter,
    at_distribution = at_distribution,
    boot_distribution = boot_distribution,
    boot_summary = boot_summary,
    simple_slopes = simple_slopes,
    cdr_floor = cdr_floor,
    cdr_decomposition = cdr_decomposition,
    sign_stability = sign_stability,
    core_n = nrow(core_data)
  )
}
