
suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(broom)
  library(sandwich)
  library(lmtest)
  library(car)
  library(MASS)
  library(jsonlite)
  library(ggplot2)
  library(forcats)
})

options(stringsAsFactors = FALSE)
set.seed(20260617)

select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
summarise <- dplyr::summarise
arrange <- dplyr::arrange
rename <- dplyr::rename

find_review_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_arg <- args[grepl(file_arg, args, fixed = TRUE)]
  if (length(script_arg) > 0) {
    script_path <- normalizePath(sub(file_arg, "", script_arg[[1]], fixed = TRUE), mustWork = FALSE)
    return(normalizePath(file.path(dirname(script_path), ".."), mustWork = FALSE))
  }
  wd <- normalizePath(getwd(), mustWork = FALSE)
  if (basename(wd) == "scripts") return(normalizePath(file.path(wd, ".."), mustWork = FALSE))
  if (basename(wd) == "R" && basename(dirname(wd)) == "R_for_review") {
    return(normalizePath(file.path(wd, ".."), mustWork = FALSE))
  }
  if (file.exists(file.path(wd, "R", "analysis_functions.R")) &&
      file.exists(file.path(wd, "scripts", "00_run_all.R"))) {
    return(wd)
  }
  nested_review_root <- file.path(wd, "codex", "R_for_review")
  if (file.exists(file.path(nested_review_root, "R", "analysis_functions.R")) &&
      file.exists(file.path(nested_review_root, "scripts", "00_run_all.R"))) {
    return(normalizePath(nested_review_root, mustWork = FALSE))
  }
  wd
}

configure_review_paths <- function(project_root = find_review_project_root()) {
  project_root <- normalizePath(project_root, mustWork = FALSE)
  study_root <- normalizePath(file.path(project_root, "..", ".."), mustWork = FALSE)
  paths <- list(
    project_root = project_root,
    study_root = study_root,
    data7 = file.path(study_root, "data", "release_7"),
    data8 = file.path(study_root, "data", "release_8"),
    tables_dir = file.path(project_root, "outputs", "tables"),
    figures_dir = file.path(project_root, "outputs", "figures"),
    reports_dir = file.path(project_root, "outputs", "reports"),
    derived_dir = file.path(project_root, "outputs", "derived_data"),
    logs_dir = file.path(project_root, "logs")
  )
  for (d in c(paths$tables_dir, paths$figures_dir, paths$reports_dir, paths$derived_dir, paths$logs_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  paths
}

review_paths <- configure_review_paths()
base_dir <- review_paths$study_root
data7 <- review_paths$data7
data8 <- review_paths$data8
pkg_dir <- review_paths$project_root
tables_dir <- review_paths$tables_dir
figures_dir <- review_paths$figures_dir
reports_dir <- review_paths$reports_dir
derived_dir <- review_paths$derived_dir
logs_dir <- review_paths$logs_dir

miss_values <- c(-9999, -999999, -888888, -777777)
eth_order <- c("NHB", "Hispanic-MA", "NHW")

normalize_med_id <- function(x) {
  if (is.numeric(x)) {
    x <- format(x, scientific = FALSE, trim = TRUE)
  } else {
    x <- as.character(x)
  }
  str_trim(str_replace(x, "\\.0$", ""))
}

recode_numeric <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  y[y %in% miss_values] <- NA_real_
  y
}

zscore <- function(x) {
  x <- recode_numeric(x)
  sx <- sd(x, na.rm = TRUE)
  if (!is.finite(sx) || sx == 0) return(rep(NA_real_, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sx)
}

clean_binary_01 <- function(x) {
  y <- recode_numeric(x)
  vals <- sort(unique(y[!is.na(y)]))
  if (identical(vals, c(0, 1))) return(y)
  if (identical(vals, c(1, 2))) return(y - 1)
  y
}

safe_log <- function(x) {
  y <- recode_numeric(x)
  out <- rep(NA_real_, length(y))
  ok <- !is.na(y) & is.finite(y) & y > 0
  out[ok] <- log(y[ok])
  out
}

read_excel_silent <- function(path, ...) {
  suppressWarnings(readxl::read_excel(path, ...))
}

row_zmean <- function(df, cols, signs = NULL, min_count = 2) {
  present <- intersect(cols, names(df))
  if (length(present) == 0) return(rep(NA_real_, nrow(df)))
  mats <- lapply(present, function(col) {
    sign <- if (!is.null(signs) && col %in% names(signs)) signs[[col]] else 1
    zscore(df[[col]]) * sign
  })
  mat <- do.call(cbind, mats)
  counts <- rowSums(!is.na(mat))
  out <- rowMeans(mat, na.rm = TRUE)
  out[counts < min_count] <- NA_real_
  out
}

sum_binary_items <- function(df, pattern, min_count) {
  cols <- names(df)[str_detect(names(df), pattern)]
  cols <- cols[!str_detect(str_to_lower(cols), "notes|text|complete|zscore")]
  if (length(cols) == 0) return(rep(NA_real_, nrow(df)))
  mat <- as.data.frame(lapply(df[cols], recode_numeric))
  counts <- rowSums(!is.na(mat))
  out <- rowSums(mat, na.rm = TRUE)
  out[counts < min_count] <- NA_real_
  out
}

ckdepi_2021 <- function(scr, age, sex) {
  scr <- recode_numeric(scr)
  age <- recode_numeric(age)
  female <- str_to_lower(as.character(sex)) == "female"
  k <- ifelse(female, 0.7, 0.9)
  alpha <- ifelse(female, -0.241, -0.302)
  ratio <- scr / k
  egfr <- 142 * pmin(ratio, 1)^alpha * pmax(ratio, 1)^(-1.2) * (0.9938^age)
  egfr * ifelse(female, 1.012, 1.0)
}

read_clinical <- function() {
  path <- file.path(data7, "RP_HD_7_Clinical.csv")
  clinical <- read_csv(path, col_types = cols(.default = col_character()), show_col_types = FALSE)
  clinical <- clinical %>%
    filter(as.character(Visit_ID) == "1") %>%
    mutate(Med_ID = normalize_med_id(Med_ID))
  numeric_exempt <- c("Visit_ID", "Med_ID", "Ethnicity")
  for (nm in setdiff(names(clinical), numeric_exempt)) {
    clinical[[nm]] <- recode_numeric(clinical[[nm]])
  }
  clinical
}

read_biomarkers <- function() {
  read_excel_silent(file.path(data7, "RP_HD_7_Biomarkers.xlsx")) %>%
    filter(Visit_ID == 1) %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      pTau217 = recode_numeric(r7_QTX_Plasma_pTau217_PLUS),
      GFAP = recode_numeric(r7_QTX_Plasma_GFAP_PLUS),
      NfL = recode_numeric(r7_QTX_Plasma_NfL_V2),
      pTau181 = recode_numeric(r7_QTX_Plasma_pTau181_V2_1)
    )
}

read_genomics <- function() {
  read_excel_silent(file.path(data7, "RP_HD_7_Genomics.xlsx")) %>%
    filter(Visit_ID == 1) %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      APOE4_Positivity = recode_numeric(APOE4_Positivity),
      APOE4_Genotype = as.character(APOE4_Genotype)
    )
}

read_pi2620 <- function() {
  read_excel_silent(file.path(data8, "HABS_HD_RP_8_PI2620_PET_Data_BraskieLab_20260501.xlsx")) %>%
    filter(as.character(Time_point_PET_PI2620) == "scan1") %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      MTL_SUVR = recode_numeric(Medial_Temporal_PI2620_SUVR),
      PC_SUVR = recode_numeric(Posterior_Cingulate_PI2620_SUVR),
      LP_SUVR = recode_numeric(Lateral_Parietal_PI2620_SUVR),
      Eroded_LP_SUVR = recode_numeric(Eroded_Lateral_Parietal_PI2620_SUVR)
    ) %>%
    distinct(Med_ID, .keep_all = TRUE)
}

read_fbb <- function() {
  read_excel_silent(file.path(data8, "HABS_HD_RP_8_FBB_PET_data_BraskieLab_20260501.xlsx")) %>%
    filter(as.character(Time_point_PET_FBB) == "scan1") %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      Centiloid = recode_numeric(Centiloid_Units_GlobalAmyloid),
      AB_pos = recode_numeric(AB_pos_FBB),
      Global_FBB_SUVR = recode_numeric(Global_FBB_SUVR)
    ) %>%
    distinct(Med_ID, .keep_all = TRUE)
}

read_ct <- function() {
  read_excel_silent(file.path(data8, "HABS_HD_RP_8_CorticalThickness_ATN_MetaROI_Data_BraskieLab_20260501.xlsx")) %>%
    filter(as.character(Time_point_MRI) == "scan1") %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      CT_MetaROI = recode_numeric(CorticalThickness_MetaROI)
    ) %>%
    distinct(Med_ID, .keep_all = TRUE)
}

read_hippo <- function() {
  read_excel_silent(file.path(data8, "HABS_HD_RP_8_Hippocampal_Volume_HippoDeep_Data_BraskieLab_20260501.xlsx")) %>%
    filter(as.character(Time_point) == "scan1") %>%
    transmute(
      Med_ID = normalize_med_id(Med_ID),
      L_hippo = recode_numeric(L_hippocampus),
      R_hippo = recode_numeric(R_hippocampus),
      Hippo_Total = (recode_numeric(L_hippocampus) + recode_numeric(R_hippocampus)) / 2,
      ICV_HD = recode_numeric(ICV_HD)
    ) %>%
    distinct(Med_ID, .keep_all = TRUE)
}

add_common_derived <- function(df) {
  df %>%
    mutate(
      RaceGroup = dplyr::recode(as.character(Ethnicity), Black = "NHB", Hispanic = "Hispanic-MA", White = "NHW", .default = NA_character_),
      Sex = case_when(ID_Gender == 0 ~ "Male", ID_Gender == 1 ~ "Female", TRUE ~ NA_character_),
      Sex_Male = case_when(Sex == "Male" ~ 1, Sex == "Female" ~ 0, TRUE ~ NA_real_),
      Race_Hisp = if_else(RaceGroup == "Hispanic-MA", 1, 0),
      Race_NHW = if_else(RaceGroup == "NHW", 1, 0),
      APOE_e4 = case_when(APOE4_Positivity == 1 ~ "e4+", APOE4_Positivity == 0 ~ "e4-", TRUE ~ NA_character_),
      APOE_e4_pos = case_when(APOE_e4 == "e4+" ~ 1, APOE_e4 == "e4-" ~ 0, TRUE ~ NA_real_),
      CogStatus = dplyr::recode(as.character(CDX_Cog), `0` = "Normal", `1` = "MCI", `2` = "Dementia", .default = NA_character_),
      Impaired = case_when(CDX_Cog %in% c(1, 2) ~ 1, CDX_Cog == 0 ~ 0, TRUE ~ NA_real_),
      log_pTau217 = safe_log(pTau217),
      log_GFAP = safe_log(GFAP),
      log_NfL = safe_log(NfL),
      log_pTau181 = safe_log(pTau181),
      log_MTL = safe_log(MTL_SUVR),
      log_Centiloid = log(pmax(Centiloid, 0, na.rm = FALSE) + 1),
      eGFR_2021 = ckdepi_2021(BW_Creatinine, Age, Sex)
    )
}

derive_cognitive_outcomes <- function(df) {
  df <- df %>%
    mutate(
      SEVLT_T1_Total_Derived = sum_binary_items(., "^SEVLT_T1_", 10),
      SEVLT_T2_Total_Derived = sum_binary_items(., "^SEVLT_T2_", 10),
      SEVLT_T3_Total_Derived = sum_binary_items(., "^SEVLT_T3_", 10),
      SEVLT_T5_Total_Derived = sum_binary_items(., "^SEVLT_T5_", 10),
      LM1_A_Total_Derived = sum_binary_items(., "^LM1_A[0-9]+$", 15),
      LM1_B1_Total_Derived = sum_binary_items(., "^LM1_B1_[0-9]+$", 15),
      LM1_B2_Total_Derived = sum_binary_items(., "^LM1_B2_[0-9]+$", 15)
    )
  df$SEVLT_Learning_Total_Derived <- rowSums(df[c("SEVLT_T1_Total_Derived", "SEVLT_T2_Total_Derived", "SEVLT_T3_Total_Derived")], na.rm = TRUE)
  df$SEVLT_Learning_Total_Derived[rowSums(!is.na(df[c("SEVLT_T1_Total_Derived", "SEVLT_T2_Total_Derived", "SEVLT_T3_Total_Derived")])) < 2] <- NA_real_
  df$LM1_Total_Derived <- rowSums(df[c("LM1_A_Total_Derived", "LM1_B1_Total_Derived", "LM1_B2_Total_Derived")], na.rm = TRUE)
  df$LM1_Total_Derived[rowSums(!is.na(df[c("LM1_A_Total_Derived", "LM1_B1_Total_Derived", "LM1_B2_Total_Derived")])) < 2] <- NA_real_

  df$MemExec_Composite <- row_zmean(df, c("SEVLT_DR_ZScore", "Trails_B_ZScore", "Digit_Symbol_Substitution_ZScore", "FAS_ZScore", "Animal_ZScore"), min_count = 3)
  df$Memory_Composite_Expanded <- row_zmean(df, c("SEVLT_DR_ZScore", "SEVLT_T5_Total_Derived", "LM2_AB_Total"), min_count = 2)
  df$ExecSpeed_Composite_Expanded <- row_zmean(
    df,
    c("Trails_A_Time", "Trails_B_Time", "Digit_Symbol_Substitution", "FAS_Total", "Animal_Total"),
    signs = c(Trails_A_Time = -1, Trails_B_Time = -1),
    min_count = 3
  )
  df$NonMotor_Cog_Composite <- row_zmean(df, c("SEVLT_DR_ZScore", "LM2_AB_Total", "FAS_Total", "Animal_Total"), min_count = 2)
  df
}

add_physical_composites <- function(df) {
  obj_cols <- c("Total_Gait_Speed_Score", "Total_Balance_Tests_Score", "Gait_Speed_Time_Shorter_Of_Two", "Tug_Time")
  obj_signs <- c(Total_Gait_Speed_Score = 1, Total_Balance_Tests_Score = 1, Gait_Speed_Time_Shorter_Of_Two = -1, Tug_Time = -1)
  full_cols <- c(obj_cols, "RAPA_1_Total", "RAPA_2_Total")
  full_signs <- c(obj_signs, RAPA_1_Total = 1, RAPA_2_Total = 1)
  df$PhysicalFunction_Objective <- row_zmean(df, obj_cols, obj_signs, min_count = 3)
  df$PhysicalFunction_Full <- row_zmean(df, full_cols, full_signs, min_count = 4)
  df
}

load_analysis_data <- function() {
  clinical <- read_clinical()
  biomarkers <- read_biomarkers()
  genomics <- read_genomics()
  imaging <- read_pi2620() %>%
    full_join(read_fbb(), by = "Med_ID") %>%
    full_join(read_ct(), by = "Med_ID") %>%
    full_join(read_hippo(), by = "Med_ID")

  clinical_biomarker <- clinical %>%
    inner_join(biomarkers, by = "Med_ID") %>%
    inner_join(genomics, by = "Med_ID") %>%
    left_join(imaging, by = "Med_ID") %>%
    add_common_derived() %>%
    derive_cognitive_outcomes() %>%
    add_physical_composites()

  clinical_biomarker
}

make_model_data <- function(df, outcome, terms) {
  cols <- unique(c(outcome, terms))
  d0 <- df %>%
    select(any_of(cols)) %>%
    drop_na()
  if (nrow(d0) == 0) return(NULL)
  d <- tibble(.y = zscore(d0[[outcome]]))
  for (term in terms) {
    x <- recode_numeric(d0[[term]])
    if (n_distinct(x[!is.na(x)]) > 2) x <- zscore(x)
    d[[term]] <- x
  }
  d <- d %>% drop_na()
  if (nrow(d) < 50) return(NULL)
  d
}

fit_effect <- function(df, outcome, predictor, covars, min_n = 120) {
  terms <- unique(c(predictor, covars))
  d <- make_model_data(df, outcome, terms)
  if (is.null(d) || nrow(d) < min_n) return(NULL)
  full_formula <- as.formula(paste(".y ~", paste(terms, collapse = " + ")))
  red_formula <- as.formula(paste(".y ~", paste(covars, collapse = " + ")))
  full <- lm(full_formula, data = d)
  red <- lm(red_formula, data = d)
  sm <- summary(full)
  coef_tab <- sm$coefficients
  if (!predictor %in% rownames(coef_tab)) return(NULL)
  hc3 <- coeftest(full, vcov. = vcovHC(full, type = "HC3"))
  p_delta <- anova(red, full)$`Pr(>F)`[2]
  tibble(
    outcome = outcome,
    predictor = predictor,
    n = nobs(full),
    beta_std = unname(coef(full)[[predictor]]),
    se = coef_tab[predictor, "Std. Error"],
    p = coef_tab[predictor, "Pr(>|t|)"],
    ci_low = beta_std - qt(.975, df.residual(full)) * se,
    ci_high = beta_std + qt(.975, df.residual(full)) * se,
    se_hc3 = hc3[predictor, "Std. Error"],
    p_hc3 = hc3[predictor, "Pr(>|t|)"],
    ci_low_hc3 = beta_std - qt(.975, df.residual(full)) * se_hc3,
    ci_high_hc3 = beta_std + qt(.975, df.residual(full)) * se_hc3,
    model_r2 = sm$r.squared,
    adj_r2 = sm$adj.r.squared,
    delta_r2 = sm$r.squared - summary(red)$r.squared,
    f_p_delta = p_delta
  )
}

fit_interaction <- function(df, outcome, covars, min_n = 180) {
  covars <- setdiff(covars, c("log_pTau217", "PhysicalFunction_Objective"))
  terms <- unique(c("log_pTau217", "PhysicalFunction_Objective", covars))
  d0 <- df %>%
    select(any_of(c(outcome, terms))) %>%
    drop_na()
  if (nrow(d0) < min_n) return(NULL)
  d <- tibble(
    .y = zscore(d0[[outcome]]),
    .ptau = zscore(d0$log_pTau217),
    .pf = zscore(d0$PhysicalFunction_Objective)
  )
  d$.int <- zscore(d$.ptau * d$.pf)
  for (term in covars) {
    x <- recode_numeric(d0[[term]])
    if (n_distinct(x[!is.na(x)]) > 2) x <- zscore(x)
    d[[term]] <- x
  }
  d <- d %>% drop_na()
  if (nrow(d) < min_n) return(NULL)
  full_terms <- c(".ptau", ".pf", ".int", covars)
  red_terms <- c(".ptau", ".pf", covars)
  full <- lm(as.formula(paste(".y ~", paste(full_terms, collapse = " + "))), data = d)
  red <- lm(as.formula(paste(".y ~", paste(red_terms, collapse = " + "))), data = d)
  p_int <- anova(red, full)$`Pr(>F)`[2]
  tibble(
    outcome = outcome,
    n = nobs(full),
    beta_int = unname(coef(full)[[".int"]]),
    delta_r2_int = summary(full)$r.squared - summary(red)$r.squared,
    model_r2 = summary(full)$r.squared,
    p_interaction = p_int
  )
}

bootstrap_interaction <- function(df, outcome, covars, b = 2000, seed = 20260617) {
  terms <- unique(c("log_pTau217", "PhysicalFunction_Objective", covars))
  d0 <- df %>%
    select(any_of(c(outcome, terms))) %>%
    drop_na()
  base <- fit_interaction(d0, outcome, covars)
  if (is.null(base)) return(NULL)
  set.seed(seed)
  betas <- c()
  deltas <- c()
  for (i in seq_len(b)) {
    idx <- sample.int(nrow(d0), nrow(d0), replace = TRUE)
    res <- tryCatch(fit_interaction(d0[idx, , drop = FALSE], outcome, covars), error = function(e) NULL)
    if (!is.null(res) && is.finite(res$beta_int) && is.finite(res$delta_r2_int)) {
      betas <- c(betas, res$beta_int)
      deltas <- c(deltas, res$delta_r2_int)
    }
  }
  if (length(betas) < 100) return(NULL)
  base %>%
    mutate(
      beta_ci_low = quantile(betas, .025, names = FALSE),
      beta_ci_high = quantile(betas, .975, names = FALSE),
      delta_r2_ci_low = quantile(deltas, .025, names = FALSE),
      delta_r2_ci_high = quantile(deltas, .975, names = FALSE),
      boot_n = length(betas)
    ) %>%
    select(outcome, n, beta_int, beta_ci_low, beta_ci_high, delta_r2_int, delta_r2_ci_low, delta_r2_ci_high, p_interaction, boot_n)
}

fit_logistic_interaction <- function(df, outcome_binary, covars, min_n = 180) {
  covars <- setdiff(covars, c("log_pTau217", "PhysicalFunction_Objective"))
  terms <- unique(c("log_pTau217", "PhysicalFunction_Objective", covars))
  d0 <- df %>%
    select(any_of(c(outcome_binary, terms))) %>%
    drop_na()
  if (nrow(d0) < min_n || n_distinct(d0[[outcome_binary]]) < 2) return(NULL)
  d <- tibble(
    .y = recode_numeric(d0[[outcome_binary]]),
    .ptau = zscore(d0$log_pTau217),
    .pf = zscore(d0$PhysicalFunction_Objective)
  )
  d$.int <- zscore(d$.ptau * d$.pf)
  for (term in covars) {
    x <- recode_numeric(d0[[term]])
    if (n_distinct(x[!is.na(x)]) > 2) x <- zscore(x)
    d[[term]] <- x
  }
  d <- d %>% drop_na()
  full <- suppressWarnings(glm(as.formula(paste(".y ~", paste(c(".ptau", ".pf", ".int", covars), collapse = " + "))), data = d, family = binomial()))
  red <- suppressWarnings(glm(as.formula(paste(".y ~", paste(c(".ptau", ".pf", covars), collapse = " + "))), data = d, family = binomial()))
  lr <- anova(red, full, test = "Chisq")
  tibble(
    outcome = outcome_binary,
    n = nobs(full),
    events = sum(d$.y == 1),
    beta_int = unname(coef(full)[[".int"]]),
    se_int = summary(full)$coefficients[".int", "Std. Error"],
    p_interaction = lr$`Pr(>Chi)`[2],
    delta_mcfadden_r2 = 1 - as.numeric(logLik(full)) / as.numeric(logLik(red))
  )
}

bootstrap_logistic_interaction <- function(df, outcome_binary, covars, b = 300, seed = 20260618) {
  terms <- unique(c("log_pTau217", "PhysicalFunction_Objective", covars))
  d0 <- df %>%
    select(any_of(c(outcome_binary, terms))) %>%
    drop_na()
  base <- fit_logistic_interaction(d0, outcome_binary, covars)
  if (is.null(base)) return(NULL)
  set.seed(seed)
  betas <- c()
  deltas <- c()
  for (i in seq_len(b)) {
    idx <- sample.int(nrow(d0), nrow(d0), replace = TRUE)
    res <- tryCatch(fit_logistic_interaction(d0[idx, , drop = FALSE], outcome_binary, covars), error = function(e) NULL)
    if (!is.null(res) && is.finite(res$beta_int) && is.finite(res$delta_mcfadden_r2)) {
      betas <- c(betas, res$beta_int)
      deltas <- c(deltas, res$delta_mcfadden_r2)
    }
  }
  base %>%
    mutate(
      beta_ci_low = quantile(betas, .025, names = FALSE),
      beta_ci_high = quantile(betas, .975, names = FALSE),
      delta_ci_low = quantile(deltas, .025, names = FALSE),
      delta_ci_high = quantile(deltas, .975, names = FALSE),
      boot_n = length(betas)
    )
}

fit_ordinal_cdr <- function(df, covars) {
  covars <- setdiff(covars, c("log_pTau217", "PhysicalFunction_Objective"))
  terms <- unique(c("log_pTau217", "PhysicalFunction_Objective", covars))
  d0 <- df %>% select(any_of(c("CDR_Global", terms))) %>% drop_na()
  d <- tibble(
    CDR_Global_ord = ordered(d0$CDR_Global),
    .ptau = zscore(d0$log_pTau217),
    .pf = zscore(d0$PhysicalFunction_Objective)
  )
  d$.int <- zscore(d$.ptau * d$.pf)
  for (term in covars) {
    x <- recode_numeric(d0[[term]])
    if (n_distinct(x[!is.na(x)]) > 2) x <- zscore(x)
    d[[term]] <- x
  }
  d <- d %>% drop_na()
  fit <- tryCatch(suppressWarnings(polr(as.formula(paste("CDR_Global_ord ~", paste(c(".ptau", ".pf", ".int", covars), collapse = " + "))), data = d, Hess = TRUE)), error = function(e) NULL)
  if (is.null(fit)) return(tibble())
  ct <- coef(summary(fit))
  p <- 2 * pnorm(abs(ct[".int", "t value"]), lower.tail = FALSE)
  tibble(outcome = "CDR_Global_ordinal", n = nrow(d), beta_int = unname(coef(fit)[[".int"]]), se_int = ct[".int", "Std. Error"], p_interaction = p)
}

make_table1 <- function(df) {
  core_vars <- c("PhysicalFunction_Objective", "log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD", "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos")
  df <- df %>% mutate(
    analysis_set = "clinical_biomarker",
    core_multimodal_complete = if_else(if_all(all_of(core_vars), ~ !is.na(.x)), "core_multimodal_complete", "not_core_complete")
  )
  set_list <- list(
    clinical_biomarker = df,
    objective_pf_available = df %>% filter(!is.na(PhysicalFunction_Objective)),
    core_multimodal_complete = df %>% filter(core_multimodal_complete == "core_multimodal_complete")
  )
  cont <- c("Age", "ID_Education", "pTau217", "GFAP", "PhysicalFunction_Objective", "MemExec_Composite", "ExecSpeed_Composite_Expanded", "CDR_Global")
  cat_vars <- c("Sex_Male", "APOE_e4_pos")
  rows <- list()
  for (set_name in names(set_list)) {
    de <- set_list[[set_name]]
    rows[[length(rows) + 1]] <- tibble(set = set_name, variable = "N", value = as.character(nrow(de)))
    for (v in cont) {
      if (v %in% names(de)) {
        x <- recode_numeric(de[[v]])
        rows[[length(rows) + 1]] <- tibble(set = set_name, variable = v, value = sprintf("%.3f (%.3f); n=%d", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x))))
      }
    }
    for (v in cat_vars) {
      x <- recode_numeric(de[[v]])
      rows[[length(rows) + 1]] <- tibble(set = set_name, variable = paste0(v, "_pct"), value = sprintf("%d/%d (%.1f%%)", sum(x == 1, na.rm = TRUE), sum(!is.na(x)), 100 * mean(x == 1, na.rm = TRUE)))
    }
    for (race in eth_order) {
      rows[[length(rows) + 1]] <- tibble(set = set_name, variable = paste0("Race_", race), value = sprintf("%d/%d (%.1f%%)", sum(de$RaceGroup == race, na.rm = TRUE), sum(!is.na(de$RaceGroup)), 100 * mean(de$RaceGroup == race, na.rm = TRUE)))
    }
  }
  bind_rows(rows)
}

make_missingness <- function(df) {
  vars <- c(
    "Age", "Sex_Male", "RaceGroup", "ID_Education", "APOE_e4_pos",
    "pTau217", "GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD",
    "PhysicalFunction_Objective", "Total_Gait_Speed_Score", "Total_Balance_Tests_Score", "Gait_Speed_Time_Shorter_Of_Two", "Tug_Time",
    "MemExec_Composite", "ExecSpeed_Composite_Expanded", "Digit_Symbol_Substitution", "Trails_B_Time", "CDR_Global", "CDR_Sum",
    "NonMotor_Cog_Composite", "Trails_A_Time"
  )
  tibble(variable = intersect(vars, names(df))) %>%
    mutate(
      n_total = nrow(df),
      n_missing = map_int(variable, ~ sum(is.na(df[[.x]]))),
      pct_missing = 100 * n_missing / n_total,
      n_available = n_total - n_missing
    )
}

smd_cont <- function(x, group) {
  g1 <- x[group == 1]
  g0 <- x[group == 0]
  pooled <- sqrt((var(g1, na.rm = TRUE) + var(g0, na.rm = TRUE)) / 2)
  if (!is.finite(pooled) || pooled == 0) return(NA_real_)
  (mean(g1, na.rm = TRUE) - mean(g0, na.rm = TRUE)) / pooled
}

make_selection_table <- function(df) {
  core_vars <- c("PhysicalFunction_Objective", "log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD", "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos")
  df <- df %>% mutate(core_complete = as.integer(if_all(all_of(core_vars), ~ !is.na(.x))))
  cont <- c("Age", "ID_Education", "pTau217", "PhysicalFunction_Objective", "MemExec_Composite", "ExecSpeed_Composite_Expanded", "CDR_Global")
  rows <- map_dfr(cont, function(v) {
    x <- recode_numeric(df[[v]])
    tibble(
      variable = v,
      type = "continuous",
      core_complete = sprintf("%.3f (%.3f)", mean(x[df$core_complete == 1], na.rm = TRUE), sd(x[df$core_complete == 1], na.rm = TRUE)),
      not_core_complete = sprintf("%.3f (%.3f)", mean(x[df$core_complete == 0], na.rm = TRUE), sd(x[df$core_complete == 0], na.rm = TRUE)),
      smd = smd_cont(x, df$core_complete)
    )
  })
  cat_rows <- map_dfr(c("Sex_Male", "APOE_e4_pos", "Race_Hisp", "Race_NHW"), function(v) {
    x <- recode_numeric(df[[v]])
    p1 <- mean(x[df$core_complete == 1] == 1, na.rm = TRUE)
    p0 <- mean(x[df$core_complete == 0] == 1, na.rm = TRUE)
    denom <- sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
    tibble(
      variable = v,
      type = "binary",
      core_complete = sprintf("%.1f%%", 100 * p1),
      not_core_complete = sprintf("%.1f%%", 100 * p0),
      smd = ifelse(denom > 0, (p1 - p0) / denom, NA_real_)
    )
  })
  bind_rows(rows, cat_rows)
}

vif_table <- function(df, outcome, terms, label) {
  d <- make_model_data(df, outcome, terms)
  if (is.null(d)) return(tibble())
  fit <- lm(as.formula(paste(".y ~", paste(terms, collapse = " + "))), data = d)
  vif_vals <- tryCatch(car::vif(fit), error = function(e) NA)
  if (length(vif_vals) == 1 && is.na(vif_vals)) {
    vif_df <- tibble(term = terms, vif = NA_real_)
  } else if (is.matrix(vif_vals)) {
    vif_df <- tibble(term = rownames(vif_vals), vif = vif_vals[, 1])
  } else {
    vif_df <- tibble(term = names(vif_vals), vif = as.numeric(vif_vals))
  }
  vif_df %>%
    mutate(outcome = outcome, model = label, n = nobs(fit), condition_number = kappa(model.matrix(fit))) %>%
    select(model, outcome, n, term, vif, condition_number)
}

diagnostic_table <- function(df, outcome, terms, label) {
  d <- make_model_data(df, outcome, terms)
  if (is.null(d)) return(tibble())
  fit <- lm(as.formula(paste(".y ~", paste(terms, collapse = " + "))), data = d)
  bp <- tryCatch(lmtest::bptest(fit), error = function(e) NULL)
  cooks <- cooks.distance(fit)
  tibble(
    model = label,
    outcome = outcome,
    n = nobs(fit),
    max_cooks_d = max(cooks, na.rm = TRUE),
    n_cooks_gt_4_over_n = sum(cooks > 4 / nobs(fit), na.rm = TRUE),
    bp_p = ifelse(is.null(bp), NA_real_, bp$p.value),
    residual_sd = sigma(fit)
  )
}

race_stratified <- function(df, outcomes, covars) {
  map_dfr(eth_order, function(race) {
    de <- df %>% filter(RaceGroup == race)
    map_dfr(outcomes, function(outcome) {
      fit_effect(de, outcome, "PhysicalFunction_Objective", covars) %>%
        mutate(RaceGroup = race, .before = 1)
    })
  }) %>%
    group_by(outcome) %>%
    mutate(q_bh = p.adjust(p, method = "BH")) %>%
    ungroup()
}

plot_main_effects <- function(tab) {
  p <- tab %>%
    filter(dataset == "core_multimodal_adjusted", predictor == "PhysicalFunction_Objective") %>%
    mutate(outcome = fct_reorder(outcome, beta_std)) %>%
    ggplot(aes(beta_std, outcome)) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
    geom_errorbar(aes(xmin = ci_low_hc3, xmax = ci_high_hc3), orientation = "y", width = 0.15, color = "#315c72") +
    geom_point(size = 2.5, color = "#0b3c49") +
    labs(x = "Standardized beta (HC3 95% CI)", y = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(figures_dir, "figure_core_multimodal_main_effects.png"), p, width = 7, height = 4.5, dpi = 300)
}

plot_interactions <- function(tab) {
  p <- tab %>%
    mutate(outcome = fct_reorder(outcome, beta_int)) %>%
    ggplot(aes(beta_int, outcome)) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
    geom_errorbar(aes(xmin = beta_ci_low, xmax = beta_ci_high), orientation = "y", width = 0.15, color = "#725d31") +
    geom_point(size = 2.5, color = "#5a3500") +
    labs(x = "pTau217 by physical function interaction beta (bootstrap 95% CI)", y = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(figures_dir, "figure_core_multimodal_interactions.png"), p, width = 7, height = 4, dpi = 300)
}

