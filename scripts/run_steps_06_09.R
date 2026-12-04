# ==============================================================================
# scripts/run_steps_06_09.R
# Execute & cache Steps 6 to 9 for both Malaria and Dengue
# ==============================================================================

source("R/00_setup_and_prep.R")
source("R/01_eda_helpers.R")
source("R/02_inla_gof_helpers.R")
source("R/04_cov_lag_dlnm_helpers.R")

master     <- readRDS("outputs/data/master_panel.rds")
step02_lik <- readRDS("outputs/data/step02_likelihood.rds")
df         <- master$df

# ------------------------------------------------------------------------------
# STEP 6: Covariate Exploration, Collinearity & VIF Audit
# ------------------------------------------------------------------------------
cat("\n[STEP 6] Covariate EDA & Collinearity screening...\n")

all_raw_covs <- unique(unlist(master$covariate_domains[c(
  "climate_monthly", "vegetation_wetness", "topography",
  "lulc_mapbiomas", "lulc_tmf", "socio_urban"
)]))
all_raw_covs <- all_raw_covs[all_raw_covs %in% names(df)]

# Ensure _z exists for every candidate raw covariate
for (v in all_raw_covs) {
  vz <- paste0(v, "_z")
  if (!(vz %in% names(df))) {
    df[[vz]] <- as.numeric(scale(df[[v]]))
  }
}
all_z_covs <- paste0(all_raw_covs, "_z")

# Save updated df with complete _z columns back into master_panel
master$df <- df
save_step_artifact(master, "master_panel")

cov_summary  <- summarize_covariates(df, all_raw_covs)
high_cor     <- find_high_cor_pairs(df, all_raw_covs, threshold = 0.75)

# Document Esri 2023 anomaly
esri_audit <- df |>
  dplyr::group_by(district_name, year) |>
  dplyr::summarise(esri_pct_trees = mean(esri_pct_trees, na.rm = TRUE), .groups = "drop") |>
  tidyr::pivot_wider(names_from = year, values_from = esri_pct_trees)

# Core non-redundant exploratory set for correlation plot & VIF demo
core_eda_vars <- c(
  "precip", "temp", "tmax", "tmin", "humidity", "vpd", "PDSI", "ONI", "DMI",
  "ndvi", "ndwi", "elev", "twi",
  "mb_pct_forest_formation", "mb_pct_oilpalm", "mb_pct_urban_area",
  "mb_forest_loss_pos", "mb_oilpalm_exp_pp", "mb_urban_exp_pp",
  "tmf_pct_undisturbed", "tmf_annual_def_pct", "frag_edge_density_mha",
  "pop_density", "hdi", "ntl_log1p"
)
core_eda_vars <- core_eda_vars[core_eda_vars %in% names(df)]
vif_core <- compute_vif_table(df, core_eda_vars)
vif_pruned <- prune_by_vif(df, core_eda_vars, vif_threshold = 10, protected = c("twi", "precip", "temp"))

step06_eda <- list(
  all_raw_covs = all_raw_covs,
  all_z_covs = all_z_covs,
  core_eda_vars = core_eda_vars,
  cov_summary = cov_summary,
  high_cor_pairs = high_cor,
  esri_audit = esri_audit,
  vif_core = vif_core,
  vif_pruned = vif_pruned
)
save_step_artifact(step06_eda, "step06_covariate_eda")
write.csv(cov_summary, "outputs/tables/step06_covariate_summary.csv", row.names = FALSE)
write.csv(high_cor,    "outputs/tables/step06_high_cor_pairs.csv",   row.names = FALSE)
cat("Step 6 saved. Total candidate covariates:", length(all_z_covs), "| High cor pairs (|r|>=0.75):", nrow(high_cor), "\n")

# ------------------------------------------------------------------------------
# STEP 7: Univariate Covariate Screening (WITHOUT Random Effects)
# ------------------------------------------------------------------------------
cat("\n[STEP 7] Univariate covariate screening (no RE)...\n")

step07_uni <- list(
  malaria = screen_univariate_covariates(
    df, "malaria_cases",
    family = step02_lik$malaria$best_family,
    cov_vars_z = all_z_covs,
    offset_col = "population",
    dwaic_cutoff = -2.0,
    nthreads = 4
  ),
  dengue = screen_univariate_covariates(
    df, "dengue_cases",
    family = step02_lik$dengue$best_family,
    cov_vars_z = all_z_covs,
    offset_col = "population",
    dwaic_cutoff = -2.0,
    nthreads = 4
  )
)
save_step_artifact(step07_uni, "step07_univariate_cov")
write.csv(step07_uni$malaria$gof, "outputs/tables/step07_univariate_malaria.csv", row.names = FALSE)
write.csv(step07_uni$dengue$gof,  "outputs/tables/step07_univariate_dengue.csv",  row.names = FALSE)

cat("\n--- Malaria Top 10 Univariate Covariates (No RE) ---\n")
print(head(step07_uni$malaria$gof[, c("covariate", "dic_vs_first", "waic_vs_first", "irr", "irr_lci", "irr_uci", "improves_null")], 10))
cat("Malaria univariate improving null:", length(step07_uni$malaria$selected_raw), "\n")

cat("\n--- Dengue Top 10 Univariate Covariates (No RE) ---\n")
print(head(step07_uni$dengue$gof[, c("covariate", "dic_vs_first", "waic_vs_first", "irr", "irr_lci", "irr_uci", "improves_null")], 10))
cat("Dengue univariate improving null:", length(step07_uni$dengue$selected_raw), "\n")

# ------------------------------------------------------------------------------
# STEP 8: Lagged Climate Covariates (Lag 1-6) & DLNM (WITHOUT Random Effects)
# ------------------------------------------------------------------------------
cat("\n[STEP 8] Lagged climate (lag 0-6) & DLNM screening (no RE)...\n")

climate_lag_vars_z <- c(
  "precip_z", "tmax_z", "tmin_z", "temp_z",
  "humidity_z", "ONI_z", "DMI_z", "PDSI_z",
  "vpd_z", "lst_day_z", "lst_night_z", "ndvi_z"
)

lag_obj <- build_lagged_climate_data(df, climate_vars_z = climate_lag_vars_z, max_lag = 6L)

step08_lag <- list(
  lag_obj = lag_obj,
  malaria = screen_lagged_and_dlnm(
    lag_obj, "malaria_cases",
    family = step02_lik$malaria$best_family,
    dlnm_vars_z = c("precip_z", "temp_z", "tmax_z", "humidity_z", "ONI_z", "DMI_z", "PDSI_z"),
    offset_col = "population",
    nthreads = 4
  ),
  dengue = screen_lagged_and_dlnm(
    lag_obj, "dengue_cases",
    family = step02_lik$dengue$best_family,
    dlnm_vars_z = c("precip_z", "temp_z", "tmax_z", "humidity_z", "ONI_z", "DMI_z", "PDSI_z"),
    offset_col = "population",
    nthreads = 4
  )
)
save_step_artifact(step08_lag, "step08_lag_dlnm")
write.csv(step08_lag$malaria$best_lag_per_var, "outputs/tables/step08_best_lag_malaria.csv", row.names = FALSE)
write.csv(step08_lag$dengue$best_lag_per_var,  "outputs/tables/step08_best_lag_dengue.csv",  row.names = FALSE)
write.csv(step08_lag$malaria$dlnm_gof,         "outputs/tables/step08_dlnm_malaria.csv",     row.names = FALSE)
write.csv(step08_lag$dengue$dlnm_gof,          "outputs/tables/step08_dlnm_dengue.csv",      row.names = FALSE)

cat("\n--- Malaria Step 8 Summary Compare ---\n")
print(step08_lag$malaria$summary_compare)
cat("\n--- Dengue Step 8 Summary Compare ---\n")
print(step08_lag$dengue$summary_compare)

# ------------------------------------------------------------------------------
# STEP 9: Multivariate Full -> Backward Drop-One Selection (WITHOUT RE)
# ------------------------------------------------------------------------------
cat("\n[STEP 9] Multivariate testing (Full -> Backward Drop-One, no RE)...\n")

build_mv_pool <- function(uni_res, lag_res, domains, df_eval, max_nonclim = 10L) {
  # 1) Best lagged climate representatives from Step 8 (only those improving over Null by dWAIC < -2)
  lag_keep <- lag_res$best_lag_per_var |>
    dplyr::filter(waic_vs_first < -2.0)

  # Pick 1 representative per climate sub-axis to prevent immediate rank deficiency
  clim_axes <- list(
    precip  = c("precip_z"),
    temp    = c("temp_z", "tmax_z", "tmin_z", "lst_day_z", "lst_night_z"),
    humid   = c("humidity_z", "vpd_z"),
    oni     = c("ONI_z"),
    dmi     = c("DMI_z"),
    drought = c("PDSI_z")
  )
  clim_selected <- vapply(clim_axes, function(ax) {
    sub <- lag_keep[lag_keep$base_var %in% ax, , drop = FALSE]
    if (nrow(sub) == 0L) return(NA_character_)
    sub$best_term[1]
  }, character(1))
  clim_selected <- unname(clim_selected[!is.na(clim_selected)])

  # 2) Non-climate covariates from Step 7 improving over Null by dWAIC < -2
  non_clim_raw <- unique(unlist(domains[c("vegetation_wetness", "topography", "lulc_mapbiomas", "lulc_tmf", "socio_urban")]))
  non_clim_z <- paste0(non_clim_raw, "_z")

  uni_nonclim <- uni_res$gof |>
    dplyr::filter(covariate %in% non_clim_z, improves_null) |>
    dplyr::arrange(waic)

  # Greedy correlation deduplication (|r| < 0.78) ordered by univariate WAIC
  chosen_nc <- character(0)
  for (v in uni_nonclim$covariate) {
    if (length(chosen_nc) >= max_nonclim) break
    if (length(chosen_nc) == 0L) {
      chosen_nc <- c(chosen_nc, v)
    } else {
      cors <- abs(stats::cor(df_eval[[v]], df_eval[, chosen_nc, drop = FALSE], use = "complete.obs"))
      if (all(cors < 0.78, na.rm = TRUE)) {
        chosen_nc <- c(chosen_nc, v)
      }
    }
  }

  # Always evaluate twi_z if it improved Null and isn't already collinear > 0.85
  if ("twi_z" %in% uni_nonclim$covariate && !("twi_z" %in% chosen_nc)) {
    cors_twi <- abs(stats::cor(df_eval[["twi_z"]], df_eval[, chosen_nc, drop = FALSE], use = "complete.obs"))
    if (all(cors_twi < 0.85, na.rm = TRUE)) {
      chosen_nc <- c(chosen_nc, "twi_z")
    }
  }

  unique(c(clim_selected, chosen_nc))
}

mal_pool <- build_mv_pool(step07_uni$malaria, step08_lag$malaria, master$covariate_domains, lag_obj$df_eval)
den_pool <- build_mv_pool(step07_uni$dengue,  step08_lag$dengue,  master$covariate_domains, lag_obj$df_eval)

cat("Malaria Step 9 initial pool (", length(mal_pool), "):", paste(mal_pool, collapse = ", "), "\n")
cat("Dengue  Step 9 initial pool (", length(den_pool), "):", paste(den_pool, collapse = ", "), "\n")

step09_mv <- list(
  malaria = run_multivariate_drop_one(
    lag_obj$df_eval, "malaria_cases",
    family = step02_lik$malaria$best_family,
    candidate_covs = mal_pool,
    offset_col = "population",
    vif_threshold = 10,
    waic_improve_tol = 1.0,
    nthreads = 4
  ),
  dengue = run_multivariate_drop_one(
    lag_obj$df_eval, "dengue_cases",
    family = step02_lik$dengue$best_family,
    candidate_covs = den_pool,
    offset_col = "population",
    vif_threshold = 10,
    waic_improve_tol = 1.0,
    nthreads = 4
  )
)
save_step_artifact(step09_mv, "step09_multivariate")
write.csv(step09_mv$malaria$summary_gof, "outputs/tables/step09_multivariate_malaria.csv", row.names = FALSE)
write.csv(step09_mv$dengue$summary_gof,  "outputs/tables/step09_multivariate_dengue.csv",  row.names = FALSE)
write.csv(step09_mv$malaria$drop_log,    "outputs/tables/step09_drop_log_malaria.csv",     row.names = FALSE)
write.csv(step09_mv$dengue$drop_log,     "outputs/tables/step09_drop_log_dengue.csv",      row.names = FALSE)

cat("\n--- Malaria Step 9 Final Selected Covariates ---\n")
print(step09_mv$malaria$selected_covs)
print(step09_mv$malaria$summary_gof)

cat("\n--- Dengue Step 9 Final Selected Covariates ---\n")
print(step09_mv$dengue$selected_covs)
print(step09_mv$dengue$summary_gof)

cat("\n=== STEPS 6-9 COMPLETED SUCCESSFULLY ===\n")
