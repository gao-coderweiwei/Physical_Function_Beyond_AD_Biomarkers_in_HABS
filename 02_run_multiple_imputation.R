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

suppressPackageStartupMessages({
  library(mice)
})

set.seed(20260617)

fit_mi_model <- function(df, outcome_var, core_covars) {
  cont_vars <- setdiff(core_covars, c("Sex_Male", "Race_Hisp", "Race_NHW", "APOE_e4_pos"))
  for (v in c(outcome_var, intersect(cont_vars, names(df)), "PhysicalFunction_Objective")) {
    if (v %in% names(df)) df[[v]] <- zscore(df[[v]])
  }
  for (v in c("Sex_Male", "Race_Hisp", "Race_NHW", "APOE_e4_pos")) {
    if (v %in% names(df)) df[[v]] <- as.numeric(as.character(df[[v]]))
  }
  terms <- intersect(c("PhysicalFunction_Objective", core_covars), names(df))
  df <- df[complete.cases(df[, c(outcome_var, terms)]), ]
  if (nrow(df) < 50) return(NULL)
  full <- lm(as.formula(paste(outcome_var, "~", paste(terms, collapse = " + "))), data = df)
  reduced <- lm(
    as.formula(paste(outcome_var, "~", paste(setdiff(terms, "PhysicalFunction_Objective"), collapse = " + "))),
    data = df
  )
  coef_full <- coef(summary(full))
  data.frame(
    outcome = outcome_var,
    n = nobs(full),
    beta_std = coef_full["PhysicalFunction_Objective", "Estimate"],
    se = coef_full["PhysicalFunction_Objective", "Std. Error"],
    r2_full = summary(full)$r.squared,
    r2_reduced = summary(reduced)$r.squared,
    stringsAsFactors = FALSE
  )
}

pool_rubin <- function(beta_df) {
  betas <- beta_df$beta_std
  ses <- beta_df$se
  m <- length(betas)
  beta_bar <- mean(betas)
  within_var <- mean(ses^2)
  between_var <- var(betas)
  total_se <- sqrt(within_var + between_var * (1 + 1 / m))
  df_mi <- (m - 1) * (1 + within_var / (between_var * (1 + 1 / m)))^2
  p_val <- 2 * pt(abs(beta_bar / total_se), df = df_mi, lower.tail = FALSE)
  fraction_missing_info <- (between_var * (1 + 1 / m)) / (within_var + between_var * (1 + 1 / m))
  relative_increase_var <- between_var * (1 + 1 / m) / within_var
  list(
    beta = beta_bar,
    se = total_se,
    df = df_mi,
    p = p_val,
    ci_low = beta_bar - qt(0.975, df_mi) * total_se,
    ci_high = beta_bar + qt(0.975, df_mi) * total_se,
    fmi = fraction_missing_info,
    riv = relative_increase_var,
    delta_r2 = mean(beta_df$r2_full - beta_df$r2_reduced),
    n_avg = mean(beta_df$n)
  )
}

pool_completed_sets <- function(imputation, outcomes, core_covars, suffix) {
  completed_sets <- complete(imputation, "all")
  pooled <- lapply(outcomes, function(outcome) {
    fits <- lapply(seq_along(completed_sets), function(i) {
      res <- fit_mi_model(completed_sets[[i]], outcome, core_covars)
      if (!is.null(res)) res$.imp <- i
      res
    })
    fits <- bind_rows(fits)
    pooled_fit <- pool_rubin(fits)
    data.frame(
      outcome = outcome,
      n = pooled_fit$n_avg,
      beta = pooled_fit$beta,
      ci_low = pooled_fit$ci_low,
      ci_high = pooled_fit$ci_high,
      p = pooled_fit$p,
      delta_r2_approx = pooled_fit$delta_r2,
      fmi = pooled_fit$fmi,
      riv = pooled_fit$riv,
      imputation_method = suffix,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(pooled)
}

main <- function() {
  analysis_data <- load_analysis_data()
  analysis_data <- analysis_data %>%
    mutate(
      ptau217_missing = is.na(log_pTau217),
      gfap_missing = is.na(log_GFAP),
      nfl_missing = is.na(log_NfL),
      ptau181_missing = is.na(log_pTau181)
    )

  use_nfl <- with(analysis_data, sum(ptau217_missing & nfl_missing) / sum(ptau217_missing)) < 0.70
  use_ptau181 <- with(analysis_data, sum(ptau217_missing & ptau181_missing) / sum(ptau217_missing)) < 0.70
  use_abpos <- sum(!is.na(analysis_data$AB_pos)) / nrow(analysis_data) > 0.50

  base_required <- c("PhysicalFunction_Objective", "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education")
  largest_outcome <- "MemExec_Composite"
  base_df <- analysis_data[complete.cases(analysis_data[, c(largest_outcome, base_required)]), ]

  outcomes <- c("MemExec_Composite", "ExecSpeed_Composite_Expanded", "Digit_Symbol_Substitution", "Trails_B_Time", "CDR_Global")
  core_covars <- c(
    "Age", "Sex_Male", "Race_Hisp", "Race_NHW", "ID_Education", "APOE_e4_pos",
    "log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD"
  )

  aux_vars <- c(
    "CDR_Global", "CDR_Sum", "MMSE_Total", "SEVLT_DR_ZScore", "Memory_Composite_Expanded",
    "NonMotor_Cog_Composite", "Trails_A_Time", "Age", "ID_Education", "Sex_Male",
    "Race_Hisp", "Race_NHW", "PhysicalFunction_Objective"
  )
  if (use_nfl) aux_vars <- c(aux_vars, "log_NfL")
  if (use_ptau181) aux_vars <- c(aux_vars, "log_pTau181")
  if (use_abpos) aux_vars <- c(aux_vars, "AB_pos")

  target_vars <- c("log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD", "APOE_e4_pos")
  imputation_vars <- intersect(unique(c(outcomes, target_vars, aux_vars)), names(base_df))

  imputation_data <- base_df %>%
    select(any_of(imputation_vars)) %>%
    mutate(
      APOE_e4_pos = factor(APOE_e4_pos, levels = c("0", "1")),
      Sex_Male = factor(Sex_Male, levels = c("0", "1")),
      Race_Hisp = factor(Race_Hisp, levels = c("0", "1")),
      Race_NHW = factor(Race_NHW, levels = c("0", "1"))
    )
  if ("AB_pos" %in% names(imputation_data)) {
    imputation_data <- imputation_data %>% mutate(AB_pos = factor(AB_pos, levels = c("0", "1")))
  }

  imputation_methods <- make.method(imputation_data)
  for (v in names(imputation_methods)) {
    if (v %in% c("Sex_Male", "Race_Hisp", "Race_NHW", outcomes)) {
      imputation_methods[v] <- ""
    } else if (v %in% c("APOE_e4_pos", "AB_pos")) {
      imputation_methods[v] <- "logreg"
    } else if (v %in% target_vars) {
      imputation_methods[v] <- "pmm"
    }
  }
  predictor_matrix <- make.predictorMatrix(imputation_data)

  imp_pmm <- mice(
    imputation_data,
    m = 50,
    maxit = 20,
    method = imputation_methods,
    predictorMatrix = predictor_matrix,
    seed = 20260617,
    printFlag = FALSE
  )
  png(file.path(figures_dir, "mi_convergence_trace_pmm.png"), width = 1200, height = 900, res = 120)
  plot(imp_pmm, c("log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD"))
  dev.off()

  pooled_pmm <- pool_completed_sets(imp_pmm, outcomes, core_covars, "pmm") %>%
    rename(n_mi = n, beta_mi = beta, ci_low_mi = ci_low, ci_high_mi = ci_high, p_mi = p,
           delta_r2_mi_approx = delta_r2_approx, fmi_mi = fmi, riv_mi = riv)

  d_results <- lapply(outcomes, function(outcome) {
    terms <- intersect(c("PhysicalFunction_Objective", core_covars), names(imputation_data))
    fit_full <- with(imp_pmm, lm(as.formula(paste(outcome, "~", paste(terms, collapse = " + ")))))
    fit_reduced <- with(imp_pmm, lm(as.formula(paste(outcome, "~", paste(setdiff(terms, "PhysicalFunction_Objective"), collapse = " + ")))))
    d1 <- tryCatch(D1(fit_full, fit_reduced), error = function(e) NULL)
    d2 <- tryCatch(D2(fit_full, fit_reduced), error = function(e) NULL)
    if (is.null(d1)) return(NULL)
    data.frame(
      outcome = outcome,
      D1_stat = d1$result[1],
      D1_df2 = d1$result[3],
      D1_P = d1$result[4],
      D2_stat = if (!is.null(d2)) d2$result[1] else NA_real_,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()

  cart_note <- "CART imputation was not run."
  pooled_cart <- NULL
  cart_methods <- imputation_methods
  for (v in target_vars) {
    if (v %in% names(cart_methods)) cart_methods[v] <- "cart"
  }
  imp_cart <- tryCatch(
    mice(imputation_data, m = 50, maxit = 20, method = cart_methods, predictorMatrix = predictor_matrix, seed = 20260617, printFlag = FALSE),
    error = function(e) {
      cart_note <<- paste("CART imputation failed in this run:", e$message)
      NULL
    }
  )
  if (!is.null(imp_cart)) {
    png(file.path(figures_dir, "mi_convergence_trace_cart.png"), width = 1200, height = 900, res = 120)
    plot(imp_cart, c("log_pTau217", "log_GFAP", "MTL_SUVR", "Centiloid", "CT_MetaROI", "Hippo_Total", "ICV_HD"))
    dev.off()
    pooled_cart <- pool_completed_sets(imp_cart, outcomes, core_covars, "cart") %>%
      rename(n_cart = n, beta_cart = beta, ci_low_cart = ci_low, ci_high_cart = ci_high, p_cart = p,
             delta_r2_cart_approx = delta_r2_approx, fmi_cart = fmi, riv_cart = riv)
    cart_note <- "CART imputation completed in this run."
  }

  cc_path <- file.path(tables_dir, "table_main_effects.csv")
  if (!file.exists(cc_path)) {
    stop("Run scripts/01_run_primary_analysis.R before the multiple-imputation sensitivity script.")
  }
  cc_core <- read_csv(cc_path, show_col_types = FALSE) %>%
    filter(dataset == "core_multimodal_adjusted", predictor == "PhysicalFunction_Objective") %>%
    select(outcome, n, beta_std, ci_low, ci_high, p, delta_r2) %>%
    rename(n_cc = n, beta_cc = beta_std, ci_low_cc = ci_low, ci_high_cc = ci_high, p_cc = p, delta_r2_cc = delta_r2)

  comparison <- cc_core %>%
    inner_join(pooled_pmm, by = "outcome") %>%
    inner_join(d_results, by = "outcome") %>%
    mutate(imputation_base_n = nrow(base_df), cart_note = cart_note)
  if (!is.null(pooled_cart)) {
    comparison <- comparison %>%
      left_join(pooled_cart %>% select(-imputation_method), by = "outcome")
  }

  write_csv(comparison, file.path(tables_dir, "table_mi_core_multimodal.csv"))
  writeLines(capture.output(sessionInfo()), file.path(logs_dir, "session_info_mi.txt"))
  writeLines(
    c(
      "# Multiple-Imputation Sensitivity Report",
      "",
      paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      paste0("Imputation base N: ", nrow(base_df)),
      paste0("PMM imputations: m=50, maxit=20."),
      paste0("CART status: ", cart_note),
      "",
      "The reviewer-facing script removes historical beta comparisons and reports only analyses reproducible from the current source data."
    ),
    file.path(reports_dir, "multiple_imputation_report.md")
  )
  message("Wrote multiple-imputation sensitivity outputs.")
}

main()
