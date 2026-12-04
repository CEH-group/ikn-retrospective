# ==============================================================================
# scripts/run_steps_10_11.R
# Execute & cache Steps 10 (RE + Covariates) and 11 (IKN Impact + PPD + CV)
# ==============================================================================

source("R/00_setup_and_prep.R")
source("R/02_inla_gof_helpers.R")
source("R/03_re_selection_helpers.R")
source("R/05_ikn_and_predict_helpers.R")

master     <- readRDS("outputs/data/master_panel.rds")
step02_lik <- readRDS("outputs/data/step02_likelihood.rds")
step05_st  <- readRDS("outputs/data/step05_spatiotemporal_re.rds")
step08_lag <- readRDS("outputs/data/step08_lag_dlnm.rds")
step09_mv  <- readRDS("outputs/data/step09_multivariate.rds")

df_eval <- step08_lag$lag_obj$df_eval

# ------------------------------------------------------------------------------
# STEP 10: Combine Best Spatio-Temporal RE + Selected Covariates
# Note: Use best separable ST-RE (so fixed effects aren't absorbed by Type-I cell IID)
# and ALSO compare against the overall ST-RE with interaction!
# ------------------------------------------------------------------------------
cat("\n[STEP 10] Combining Best Spatio-Temporal RE + Selected Covariates...\n")

step10_comb <- list(
  malaria = combine_re_and_covariates(
    df_eval = df_eval,
    outcome_col = "malaria_cases",
    family = step02_lik$malaria$best_family,
    best_re_term = step05_st$malaria$best_separable_term,
    full_covs = step09_mv$malaria$initial_full_covs,
    parsim_covs = step09_mv$malaria$selected_covs,
    offset_col = "population",
    nthreads = 4
  ),
  dengue = combine_re_and_covariates(
    df_eval = df_eval,
    outcome_col = "dengue_cases",
    family = step02_lik$dengue$best_family,
    best_re_term = step05_st$dengue$best_separable_term,
    full_covs = step09_mv$dengue$initial_full_covs,
    parsim_covs = step09_mv$dengue$selected_covs,
    offset_col = "population",
    nthreads = 4
  )
)

# Also record a sensitivity check pairing Step 9 parsimonious covs with District x Year interaction RE (ST7)
for (nm in c("malaria", "dengue")) {
  outcome_col <- ifelse(nm == "malaria", "malaria_cases", "dengue_cases")
  st7_rows <- step05_st[[nm]]$gof[grepl("^ST7_", step05_st[[nm]]$gof$model_label), , drop = FALSE]
  int_term <- if (nrow(st7_rows) > 0L) st7_rows$re_formula[1] else step05_st[[nm]]$best_overall_term
  if (!identical(int_term, step05_st[[nm]]$best_separable_term)) {
    sens_specs <- list(
      "Separable_RE + Covs" = paste(paste(step10_comb[[nm]]$best_covs, collapse = " + "), "+", step05_st[[nm]]$best_separable_term),
      "District_Year_Interaction_RE + Covs" = paste(paste(step10_comb[[nm]]$best_covs, collapse = " + "), "+", int_term)
    )
    step10_comb[[nm]]$interaction_sensitivity <- fit_candidate_re_formulas(
      df = df_eval,
      outcome_col = outcome_col,
      family = step02_lik[[nm]]$best_family,
      re_specs = sens_specs,
      offset_col = "population",
      name_prefix = paste0(outcome_col, "_sens_"),
      nthreads = 4
    )
  }
}

save_step_artifact(step10_comb, "step10_re_plus_cov")
write.csv(step10_comb$malaria$gof, "outputs/tables/step10_re_cov_malaria.csv", row.names = FALSE)
write.csv(step10_comb$dengue$gof,  "outputs/tables/step10_re_cov_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Step 10 GoF ---\n")
print(step10_comb$malaria$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Selected Malaria covariates for Step 11:", paste(step10_comb$malaria$best_covs, collapse = ", "), "\n")

cat("\n--- Dengue Step 10 GoF ---\n")
print(step10_comb$dengue$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Selected Dengue covariates for Step 11:", paste(step10_comb$dengue$best_covs, collapse = ", "), "\n")

# ------------------------------------------------------------------------------
# STEP 11: IKN Policy Impact Evaluation (With vs Without IKN) + PPD + Rolling CV
# ------------------------------------------------------------------------------
cat("\n[STEP 11] Evaluating With vs Without IKN + PPD + Rolling-Origin CV...\n")

step11_ikn <- list(
  malaria = evaluate_ikn_hypothesis(
    df_eval = df_eval,
    outcome_col = "malaria_cases",
    family = step02_lik$malaria$best_family,
    best_re_term = step10_comb$malaria$best_re_term,
    selected_covs = step10_comb$malaria$best_covs,
    offset_col = "population",
    n_ppd = 500L,
    nthreads = 4
  ),
  dengue = evaluate_ikn_hypothesis(
    df_eval = df_eval,
    outcome_col = "dengue_cases",
    family = step02_lik$dengue$best_family,
    best_re_term = step10_comb$dengue$best_re_term,
    selected_covs = step10_comb$dengue$best_covs,
    offset_col = "population",
    n_ppd = 500L,
    nthreads = 4
  )
)

# Out-of-sample Rolling-Origin Temporal Cross-Validation (2023 & 2024)
# Note: 2022 is the first Post-IKN year (is_post_num = 1), so 2023-2024 are the valid
# expanding-window test folds where the Post-IKN DiD interaction is identifiable in training.
for (nm in c("malaria", "dengue")) {
  outcome_col <- ifelse(nm == "malaria", "malaria_cases", "dengue_cases")
  fam <- step02_lik[[nm]]$best_family
  f_no_ikn <- step11_ikn[[nm]]$formulas_chr[["IKN0_Without_IKN (Step 10 Best)"]]
  f_did    <- step11_ikn[[nm]]$formulas_chr[["IKN3_DiD (is_ikn * is_post)"]]

  cat("Running Rolling-Origin CV (2023-2024) for", nm, "(Without IKN vs With IKN DiD)...\n")
  cv_no_ikn <- run_rolling_origin_cv(
    df_eval, outcome_col, fam, f_no_ikn,
    model_name = "Without IKN", test_years = c(2023L, 2024L),
    offset_col = "population", n_sim = 400L, nthreads = 4
  )
  cv_did <- run_rolling_origin_cv(
    df_eval, outcome_col, fam, f_did,
    model_name = "With IKN (DiD)", test_years = c(2023L, 2024L),
    offset_col = "population", n_sim = 400L, nthreads = 4
  )

  step11_ikn[[nm]]$cv <- list(
    without_ikn = cv_no_ikn,
    with_ikn_did = cv_did,
    overall_table = dplyr::bind_rows(cv_no_ikn$overall, cv_did$overall),
    by_fold_table = dplyr::bind_rows(cv_no_ikn$by_fold, cv_did$by_fold),
    predictions = dplyr::bind_rows(cv_no_ikn$predictions, cv_did$predictions)
  )
}

save_step_artifact(step11_ikn, "step11_ikn_evaluation")
write.csv(step11_ikn$malaria$gof, "outputs/tables/step11_ikn_gof_malaria.csv", row.names = FALSE)
write.csv(step11_ikn$dengue$gof,  "outputs/tables/step11_ikn_gof_dengue.csv",  row.names = FALSE)
write.csv(step11_ikn$malaria$irr_did, "outputs/tables/step11_ikn_did_irr_malaria.csv", row.names = FALSE)
write.csv(step11_ikn$dengue$irr_did,  "outputs/tables/step11_ikn_did_irr_dengue.csv",  row.names = FALSE)
write.csv(step11_ikn$malaria$cv$overall_table, "outputs/tables/step11_cv_malaria.csv", row.names = FALSE)
write.csv(step11_ikn$dengue$cv$overall_table,  "outputs/tables/step11_cv_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Step 11 (IKN With vs Without) ---\n")
print(step11_ikn$malaria$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms", "crps")])
print(step11_ikn$malaria$irr_did)
print(step11_ikn$malaria$cv$overall_table)

cat("\n--- Dengue Step 11 (IKN With vs Without) ---\n")
print(step11_ikn$dengue$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms", "crps")])
print(step11_ikn$dengue$irr_did)
print(step11_ikn$dengue$cv$overall_table)

cat("\n=== STEPS 10-11 COMPLETED SUCCESSFULLY ===\n")
