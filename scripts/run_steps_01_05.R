# ==============================================================================
# scripts/run_steps_01_05.R
# Execute & cache Steps 1 to 5 for both Malaria and Dengue
# ==============================================================================

source("R/00_setup_and_prep.R")
source("R/01_eda_helpers.R")
source("R/02_inla_gof_helpers.R")
source("R/03_re_selection_helpers.R")

cat("\n[STEP 1] Preparing master panel & aligned spatial graph...\n")
master <- prepare_master_data(save_outputs = TRUE)
print(master$nb_summary)

step01_eda <- list(
  malaria = summarize_outcome_stats(master$df, "malaria_cases"),
  dengue  = summarize_outcome_stats(master$df, "dengue_cases")
)
save_step_artifact(step01_eda, "step01_outcome_eda")
cat("Step 1 saved.\n")

cat("\n[STEP 2] Likelihood selection (Poisson, NB, ZIP0/1, ZINB0/1)...\n")
step02_lik <- list(
  malaria = compare_likelihoods(master$df, "malaria_cases", offset_col = "population", nthreads = 4),
  dengue  = compare_likelihoods(master$df, "dengue_cases",  offset_col = "population", nthreads = 4)
)
save_step_artifact(step02_lik, "step02_likelihood")
write.csv(step02_lik$malaria$gof, "outputs/tables/step02_likelihood_malaria.csv", row.names = FALSE)
write.csv(step02_lik$dengue$gof,  "outputs/tables/step02_likelihood_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Likelihood GoF ---\n")
print(step02_lik$malaria$gof)
cat("Selected Malaria family:", step02_lik$malaria$best_family, "\n")

cat("\n--- Dengue Likelihood GoF ---\n")
print(step02_lik$dengue$gof)
cat("Selected Dengue family:", step02_lik$dengue$best_family, "\n")

cat("\n[STEP 3] Temporal RE selection...\n")
step03_temp <- list(
  malaria = fit_temporal_re_candidates(master$df, "malaria_cases", family = step02_lik$malaria$best_family, nthreads = 4),
  dengue  = fit_temporal_re_candidates(master$df, "dengue_cases",  family = step02_lik$dengue$best_family,  nthreads = 4)
)
save_step_artifact(step03_temp, "step03_temporal_re")
write.csv(step03_temp$malaria$gof, "outputs/tables/step03_temporal_re_malaria.csv", row.names = FALSE)
write.csv(step03_temp$dengue$gof,  "outputs/tables/step03_temporal_re_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Temporal RE GoF (Top 6) ---\n")
print(head(step03_temp$malaria$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")], 6))
cat("Best Malaria Temporal RE:", step03_temp$malaria$best_label, "\n")

cat("\n--- Dengue Temporal RE GoF (Top 6) ---\n")
print(head(step03_temp$dengue$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")], 6))
cat("Best Dengue Temporal RE:", step03_temp$dengue$best_label, "\n")

cat("\n[STEP 4] Spatial RE selection...\n")
step04_spat <- list(
  malaria = fit_spatial_re_candidates(master$df, "malaria_cases", family = step02_lik$malaria$best_family, graph_path = master$graph_path, nthreads = 4),
  dengue  = fit_spatial_re_candidates(master$df, "dengue_cases",  family = step02_lik$dengue$best_family,  graph_path = master$graph_path, nthreads = 4)
)
save_step_artifact(step04_spat, "step04_spatial_re")
write.csv(step04_spat$malaria$gof, "outputs/tables/step04_spatial_re_malaria.csv", row.names = FALSE)
write.csv(step04_spat$dengue$gof,  "outputs/tables/step04_spatial_re_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Spatial RE GoF ---\n")
print(step04_spat$malaria$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Best Malaria Spatial RE:", step04_spat$malaria$best_label, "\n")

cat("\n--- Dengue Spatial RE GoF ---\n")
print(step04_spat$dengue$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Best Dengue Spatial RE:", step04_spat$dengue$best_label, "\n")

cat("\n[STEP 5] Combining Best Temporal RE + Spatial RE candidates...\n")
step05_st <- list(
  malaria = fit_spatiotemporal_re_candidates(
    master$df, "malaria_cases",
    family = step02_lik$malaria$best_family,
    best_temp_term = step03_temp$malaria$best_term,
    graph_path = master$graph_path,
    nthreads = 4
  ),
  dengue = fit_spatiotemporal_re_candidates(
    master$df, "dengue_cases",
    family = step02_lik$dengue$best_family,
    best_temp_term = step03_temp$dengue$best_term,
    graph_path = master$graph_path,
    nthreads = 4
  )
)
save_step_artifact(step05_st, "step05_spatiotemporal_re")
write.csv(step05_st$malaria$gof, "outputs/tables/step05_st_re_malaria.csv", row.names = FALSE)
write.csv(step05_st$dengue$gof,  "outputs/tables/step05_st_re_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Combined ST-RE GoF ---\n")
print(step05_st$malaria$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Best Malaria Separable ST-RE:", step05_st$malaria$best_separable_label, "| Overall:", step05_st$malaria$best_overall_label, "\n")

cat("\n--- Dengue Combined ST-RE GoF ---\n")
print(step05_st$dengue$gof[, c("model_id", "model_label", "dic", "delta_dic", "waic", "delta_waic", "lms")])
cat("Best Dengue Separable ST-RE:", step05_st$dengue$best_separable_label, "| Overall:", step05_st$dengue$best_overall_label, "\n")

cat("\n=== STEPS 1-5 COMPLETED SUCCESSFULLY ===\n")
