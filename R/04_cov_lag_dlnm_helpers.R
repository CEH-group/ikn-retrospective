# ==============================================================================
# R/04_cov_lag_dlnm_helpers.R
# Steps 7, 8, 9:
#  - Step 7: Univariate covariate screening (NO RE) via GHRmodel
#  - Step 8: Lagged climate covariates (lag 1-6) & DLNM (NO RE) via GHRmodel
#  - Step 9: Multivariate full -> backward drop-one selection (NO RE)
# ==============================================================================

# STEP 7: Univariate covariate screening WITHOUT random effects (outcome ~ 1 vs outcome ~ x)
screen_univariate_covariates <- function(
    df,
    outcome_col,
    family,
    cov_vars_z,
    offset_col = "population",
    dwaic_cutoff = -2.0,
    nthreads = 4
) {
  cov_vars_z <- unique(cov_vars_z[cov_vars_z %in% names(df)])

  # Use GHRmodel::cov_uni + write_inla_formulas (baseline = TRUE adds ~ 1 first)
  uni_list <- GHRmodel::cov_uni(covariates = cov_vars_z, name = cov_vars_z)
  forms_chr <- GHRmodel::write_inla_formulas(
    outcome = outcome_col,
    covariates = uni_list,
    baseline = TRUE
  )
  ghr_forms <- GHRmodel::as_GHRformulas(forms_chr)

  ghr_fit <- GHRmodel::fit_models(
    formulas = ghr_forms,
    data = df,
    family = family,
    name = paste0(outcome_col, "_uni_"),
    offset = offset_col,
    control_compute = list(config = FALSE, vcov = FALSE),
    nthreads = nthreads,
    pb = FALSE
  )

  # Extract IRR & 95% CrI for each univariate model
  mod_ids <- ghr_fit$mod_gof$model_id
  irr_rows <- lapply(seq_along(mod_ids), function(i) {
    mid <- mod_ids[i]
    cov_nm <- ghr_fit$mod_gof$covariate_1[i]
    if (is.na(cov_nm) || !nzchar(cov_nm)) {
      return(data.frame(
        model_id = mid, covariate = "Null (Intercept)",
        irr = NA_real_, irr_lci = NA_real_, irr_uci = NA_real_,
        credible_nonzero = FALSE, stringsAsFactors = FALSE
      ))
    }
    it <- extract_irr_table(ghr_fit, mid, drop_intercept = TRUE)
    if (nrow(it) == 0L) {
      return(data.frame(
        model_id = mid, covariate = cov_nm,
        irr = NA_real_, irr_lci = NA_real_, irr_uci = NA_real_,
        credible_nonzero = FALSE, stringsAsFactors = FALSE
      ))
    }
    data.frame(
      model_id = mid, covariate = cov_nm,
      irr = it$irr[1], irr_lci = it$irr_lci[1], irr_uci = it$irr_uci[1],
      credible_nonzero = it$credible_nonzero[1],
      stringsAsFactors = FALSE
    )
  })
  irr_df <- dplyr::bind_rows(irr_rows)

  gof_df <- ghr_fit$mod_gof |>
    dplyr::left_join(irr_df, by = "model_id") |>
    dplyr::mutate(
      improves_null = (waic_vs_first < dwaic_cutoff) & (dic_vs_first < dwaic_cutoff)
    ) |>
    dplyr::arrange(waic) |>
    dplyr::select(
      model_id, covariate, dic, dic_vs_first, waic, waic_vs_first,
      lms, mae, rmse, r2dev, irr, irr_lci, irr_uci, credible_nonzero, improves_null
    )

  selected_all <- gof_df$covariate[gof_df$improves_null & gof_df$covariate != "Null (Intercept)"]

  list(
    outcome = outcome_col,
    family = family,
    ghr_models = ghr_fit,
    gof = gof_df,
    selected_raw = selected_all
  )
}

# Build lags 1..max_lag via GHRmodel::lag_cov() and return both full & common-window eval data
build_lagged_climate_data <- function(
    df,
    climate_vars_z = c(
      "precip_z", "tmax_z", "tmin_z", "temp_z",
      "humidity_z", "ONI_z", "DMI_z", "PDSI_z",
      "vpd_z", "lst_day_z", "lst_night_z", "ndvi_z"
    ),
    max_lag = 6L
) {
  climate_vars_z <- unique(climate_vars_z[climate_vars_z %in% names(df)])

  df_ordered <- df |>
    dplyr::arrange(district_idx, time_idx)

  # GHRmodel::lag_cov creates {var}.l1 .. {var}.l6 within each district
  df_lag <- GHRmodel::lag_cov(
    data = df_ordered,
    name = climate_vars_z,
    time = "time_idx",
    lag = seq_len(max_lag),
    group = "district_idx",
    add = TRUE
  )

  # Common complete-case evaluation window (time_idx >= max_lag + 1) so DIC/WAIC are strictly comparable!
  df_eval <- df_lag |>
    dplyr::filter(time_idx > max_lag) |>
    dplyr::arrange(district_idx, time_idx)

  list(
    df_lag = df_lag,
    df_eval = df_eval,
    climate_vars_z = climate_vars_z,
    max_lag = max_lag,
    n_eval = nrow(df_eval)
  )
}

# STEP 8: Single-lag (0-6), Multi-lag combinations, and DLNM (crossbasis_inla / crosspred_inla) — NO RE
screen_lagged_and_dlnm <- function(
    lag_obj,
    outcome_col,
    family,
    dlnm_vars_z = c("precip_z", "temp_z", "tmax_z", "humidity_z", "ONI_z", "DMI_z", "PDSI_z"),
    offset_col = "population",
    nthreads = 4
) {
  df_lag  <- lag_obj$df_lag
  df_eval <- lag_obj$df_eval
  climate_vars_z <- lag_obj$climate_vars_z
  max_lag <- lag_obj$max_lag
  dlnm_vars_z <- intersect(dlnm_vars_z, climate_vars_z)

  # ---- 8A. Single-lag screening (lag 0..6 for every climate variable) ----
  single_lag_vars <- unlist(lapply(climate_vars_z, function(v) {
    c(v, paste0(v, ".l", seq_len(max_lag)))
  }))

  uni_lag_list <- GHRmodel::cov_uni(covariates = single_lag_vars, name = single_lag_vars)
  forms_single <- GHRmodel::as_GHRformulas(
    GHRmodel::write_inla_formulas(outcome = outcome_col, covariates = uni_lag_list, baseline = TRUE)
  )
  fit_single <- GHRmodel::fit_models(
    formulas = forms_single,
    data = df_eval,
    family = family,
    name = paste0(outcome_col, "_lag_"),
    offset = offset_col,
    control_compute = list(config = FALSE, vcov = FALSE),
    nthreads = nthreads,
    pb = FALSE
  )

  single_gof <- fit_single$mod_gof |>
    dplyr::mutate(
      term = ifelse(is.na(covariate_1), "Null (Intercept)", covariate_1),
      base_var = ifelse(term == "Null (Intercept)", "Null", sub("\\.l[0-9]+$", "", term)),
      lag = ifelse(
        term == "Null (Intercept)", NA_integer_,
        ifelse(grepl("\\.l[0-9]+$", term), as.integer(sub("^.*\\.l", "", term)), 0L)
      )
    ) |>
    dplyr::arrange(waic)

  # Best lag per climate variable (lowest WAIC)
  best_lag_per_var <- single_gof |>
    dplyr::filter(term != "Null (Intercept)") |>
    dplyr::group_by(base_var) |>
    dplyr::slice_min(order_by = waic, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(waic) |>
    dplyr::select(base_var, best_term = term, best_lag = lag, dic, dic_vs_first, waic, waic_vs_first, lms, r2dev)

  # ---- 8B. Multi-lag combinations across orthogonal climate axes ----
  # Pick top orthogonal representatives: rain/moisture, temperature, humidity/vpd, ENSO/IOD, vegetation
  axis_groups <- list(
    precip = c("precip_z"),
    temp   = c("temp_z", "tmax_z", "tmin_z", "lst_day_z", "lst_night_z"),
    humid  = c("humidity_z", "vpd_z"),
    tele   = c("ONI_z", "DMI_z"),
    drought = c("PDSI_z", "ndvi_z")
  )

  top_axis_terms <- vapply(axis_groups, function(grp) {
    sub <- best_lag_per_var[best_lag_per_var$base_var %in% grp, , drop = FALSE]
    if (nrow(sub) == 0L) return(NA_character_)
    sub$best_term[1]
  }, character(1))
  top_axis_terms <- unname(top_axis_terms[!is.na(top_axis_terms)])

  # Generate all 2-way and 3-way + full combinations of top axis lags
  multi_sets <- list()
  if (length(top_axis_terms) >= 2L) {
    c2 <- utils::combn(top_axis_terms, 2, simplify = FALSE)
    multi_sets <- c(multi_sets, c2)
  }
  if (length(top_axis_terms) >= 3L) {
    c3 <- utils::combn(top_axis_terms, 3, simplify = FALSE)
    multi_sets <- c(multi_sets, c3)
  }
  if (length(top_axis_terms) >= 4L) {
    multi_sets <- c(multi_sets, list(top_axis_terms))
  }

  forms_multi <- GHRmodel::as_GHRformulas(
    GHRmodel::write_inla_formulas(outcome = outcome_col, covariates = multi_sets, baseline = TRUE)
  )
  fit_multi <- GHRmodel::fit_models(
    formulas = forms_multi,
    data = df_eval,
    family = family,
    name = paste0(outcome_col, "_multilag_"),
    offset = offset_col,
    control_compute = list(config = FALSE, vcov = FALSE),
    nthreads = nthreads,
    pb = FALSE
  )

  multi_labels <- c("Null (Intercept)", sapply(multi_sets, paste, collapse = " + "))
  multi_gof <- extract_ghr_gof_table(
    fit_multi,
    label_map = stats::setNames(multi_labels, fit_multi$mod_gof$model_id),
    sort_by = "waic"
  )

  # ---- 8C. DLNM via GHRmodel::crossbasis_inla() + crosspred_inla() ----
  # Build cross-basis matrices for each dlnm_var on df_lag, subset rows to df_eval
  keep_rows <- df_lag$time_idx > max_lag
  cb_list <- list()
  cb_data <- df_eval
  cb_formula_terms <- list()

  for (v in dlnm_vars_z) {
    lag_mat <- GHRmodel::lag_cov(
      data = df_lag,
      name = v,
      time = "time_idx",
      lag = 0:max_lag,
      group = "district_idx",
      add = FALSE
    )
    lag_mat_eval <- lag_mat[keep_rows, , drop = FALSE]
    bname <- paste0("cb_", sub("_z$", "", v))
    cb <- GHRmodel::crossbasis_inla(
      covariate = lag_mat_eval,
      basis_name = bname,
      lag = c(0, max_lag),
      argvar = list(fun = "ns", df = 2),
      arglag = list(fun = "ns", df = 2)
    )
    cb_list[[v]] <- cb
    cb_df <- as.data.frame(cb)
    cb_data <- dplyr::bind_cols(cb_data, cb_df)
    cb_formula_terms[[v]] <- colnames(cb_df)
  }

  # Fit each single-variable DLNM + combined top-2 DLNM (precip + best thermal/tele)
  dlnm_cov_list <- unname(cb_formula_terms)
  dlnm_labels <- c("Null (Intercept)", paste0("DLNM: ", dlnm_vars_z))

  # Add a 2-DLNM joint model combining precip + temp (or first two available)
  if (all(c("precip_z", "temp_z") %in% names(cb_formula_terms))) {
    dlnm_cov_list <- c(dlnm_cov_list, list(c(cb_formula_terms[["precip_z"]], cb_formula_terms[["temp_z"]])))
    dlnm_labels <- c(dlnm_labels, "DLNM: precip_z + temp_z")
  }
  if (all(c("precip_z", "ONI_z") %in% names(cb_formula_terms))) {
    dlnm_cov_list <- c(dlnm_cov_list, list(c(cb_formula_terms[["precip_z"]], cb_formula_terms[["ONI_z"]])))
    dlnm_labels <- c(dlnm_labels, "DLNM: precip_z + ONI_z")
  }

  forms_dlnm <- GHRmodel::as_GHRformulas(
    GHRmodel::write_inla_formulas(outcome = outcome_col, covariates = dlnm_cov_list, baseline = TRUE)
  )
  fit_dlnm <- GHRmodel::fit_models(
    formulas = forms_dlnm,
    data = cb_data,
    family = family,
    name = paste0(outcome_col, "_dlnm_"),
    offset = offset_col,
    control_compute = list(config = FALSE, vcov = TRUE),
    nthreads = nthreads,
    pb = FALSE
  )

  dlnm_label_map <- stats::setNames(dlnm_labels, fit_dlnm$mod_gof$model_id)
  dlnm_gof <- extract_ghr_gof_table(fit_dlnm, label_map = dlnm_label_map, sort_by = "waic")

  # Compute crosspred_inla objects for single-variable DLNMs
  crosspreds <- list()
  for (i in seq_along(dlnm_vars_z)) {
    v <- dlnm_vars_z[i]
    mid <- fit_dlnm$mod_gof$model_id[i + 1L] # +1 because baseline is model 1
    cp <- tryCatch({
      GHRmodel::crosspred_inla(
        models = fit_dlnm,
        basis = cb_list[[v]],
        mod_id = mid,
        cen = 0,
        at = seq(-2, 2, by = 0.25),
        lag = c(0, max_lag),
        bylag = 0.5,
        cumul = TRUE
      )
    }, error = function(e) {
      message("crosspred_inla failed for ", v, ": ", e$message)
      NULL
    })
    crosspreds[[v]] <- cp
  }

  # Unified comparison table: best single lag vs best multi-lag vs best DLNM
  summary_compare <- dplyr::bind_rows(
    single_gof |> dplyr::slice(1) |> dplyr::transmute(
      approach = "Best Single Lag", model = term, dic, waic, lms, mae, rmse, r2dev
    ),
    multi_gof |> dplyr::filter(model_label != "Null (Intercept)") |> dplyr::slice(1) |> dplyr::transmute(
      approach = "Best Multi-Lag Combination", model = model_label, dic, waic, lms, mae, rmse, r2dev
    ),
    dlnm_gof |> dplyr::filter(model_label != "Null (Intercept)") |> dplyr::slice(1) |> dplyr::transmute(
      approach = "Best DLNM Cross-Basis", model = model_label, dic, waic, lms, mae, rmse, r2dev
    )
  ) |>
    dplyr::arrange(waic)

  list(
    outcome = outcome_col,
    family = family,
    fit_single = fit_single,
    single_gof = single_gof,
    best_lag_per_var = best_lag_per_var,
    top_axis_terms = top_axis_terms,
    fit_multi = fit_multi,
    multi_gof = multi_gof,
    cb_list = cb_list,
    cb_formula_terms = cb_formula_terms,
    cb_data = cb_data,
    fit_dlnm = fit_dlnm,
    dlnm_label_map = dlnm_label_map,
    dlnm_gof = dlnm_gof,
    crosspreds = crosspreds,
    summary_compare = summary_compare
  )
}

# STEP 9: Multivariate Full Model -> Iterative Backward Drop-One Selection (NO RE)
run_multivariate_drop_one <- function(
    df_eval,
    outcome_col,
    family,
    candidate_covs,
    offset_col = "population",
    vif_threshold = 10,
    waic_improve_tol = 1.0,
    max_rounds = 15L,
    nthreads = 4
) {
  # 1. Pre-screen VIF so INLA fixed-effect design matrix is numerically stable
  vif_res <- prune_by_vif(df_eval, candidate_covs, vif_threshold = vif_threshold)
  current_covs <- vif_res$kept
  initial_full_covs <- current_covs

  round_history <- list()
  drop_log <- data.frame(
    round = integer(),
    n_covs_before = integer(),
    full_dic = numeric(),
    full_waic = numeric(),
    dropped_var = character(),
    waic_after_drop = numeric(),
    delta_waic = numeric(),
    action = character(),
    stringsAsFactors = FALSE
  )

  final_ghr <- NULL
  final_drop1_tbl <- NULL

  for (r in seq_len(max_rounds)) {
    if (length(current_covs) <= 1L) break

    # Build formula set: Model 1 = Full (current_covs), Models 2..K+1 = drop each variable one by one
    cov_sets <- c(
      list(current_covs),
      lapply(current_covs, function(drop_v) setdiff(current_covs, drop_v))
    )
    labels <- c(
      paste0("Full (p=", length(current_covs), ")"),
      paste0("Drop: ", current_covs)
    )

    forms_r <- GHRmodel::as_GHRformulas(
      GHRmodel::write_inla_formulas(outcome = outcome_col, covariates = cov_sets, baseline = FALSE)
    )
    fit_r <- GHRmodel::fit_models(
      formulas = forms_r,
      data = df_eval,
      family = family,
      name = paste0(outcome_col, "_mv_r", r, "_"),
      offset = offset_col,
      control_compute = list(config = FALSE, vcov = FALSE),
      nthreads = nthreads,
      pb = FALSE
    )

    lmap <- stats::setNames(labels, fit_r$mod_gof$model_id)
    gof_r <- extract_ghr_gof_table(fit_r, label_map = lmap, sort_by = "waic")
    gof_r$dropped_var <- ifelse(
      grepl("^Drop: ", gof_r$model_label),
      sub("^Drop: ", "", gof_r$model_label),
      NA_character_
    )

    full_row <- gof_r[is.na(gof_r$dropped_var), , drop = FALSE]
    full_waic <- full_row$waic[1]
    full_dic  <- full_row$dic[1]

    gof_r$delta_waic_vs_full <- gof_r$waic - full_waic
    gof_r$delta_dic_vs_full  <- gof_r$dic  - full_dic

    round_history[[paste0("round_", r)]] <- list(
      round = r,
      covs = current_covs,
      gof = gof_r
    )

    # Evaluate best candidate drop (lowest WAIC among drop-one models)
    drop_rows <- gof_r[!is.na(gof_r$dropped_var), , drop = FALSE]
    best_drop <- drop_rows[1, , drop = FALSE]

    # Drop if removing the variable lowers WAIC OR increases WAIC by <= waic_improve_tol (parsimony)
    if (best_drop$delta_waic_vs_full <= waic_improve_tol) {
      drop_v <- best_drop$dropped_var[1]
      drop_log <- rbind(drop_log, data.frame(
        round = r,
        n_covs_before = length(current_covs),
        full_dic = full_dic,
        full_waic = full_waic,
        dropped_var = drop_v,
        waic_after_drop = best_drop$waic[1],
        delta_waic = best_drop$delta_waic_vs_full[1],
        action = ifelse(best_drop$delta_waic_vs_full < 0, "Dropped (WAIC improved)", "Dropped (parsimony, dWAIC <= tol)"),
        stringsAsFactors = FALSE
      ))
      current_covs <- setdiff(current_covs, drop_v)
    } else {
      drop_log <- rbind(drop_log, data.frame(
        round = r,
        n_covs_before = length(current_covs),
        full_dic = full_dic,
        full_waic = full_waic,
        dropped_var = best_drop$dropped_var[1],
        waic_after_drop = best_drop$waic[1],
        delta_waic = best_drop$delta_waic_vs_full[1],
        action = "STOP (all remaining covariates worsen WAIC > tol when dropped)",
        stringsAsFactors = FALSE
      ))
      final_ghr <- fit_r
      final_drop1_tbl <- gof_r
      break
    }
  }

  # Fit clean comparison of Null vs Initial Full vs Final Parsimonious (No RE)
  comp_sets <- list(initial_full_covs, current_covs)
  comp_forms <- GHRmodel::as_GHRformulas(
    GHRmodel::write_inla_formulas(outcome = outcome_col, covariates = comp_sets, baseline = TRUE)
  )
  fit_summary <- GHRmodel::fit_models(
    formulas = comp_forms,
    data = df_eval,
    family = family,
    name = paste0(outcome_col, "_mv_sum_"),
    offset = offset_col,
    control_compute = list(config = FALSE, vcov = FALSE),
    nthreads = nthreads,
    pb = FALSE
  )
  sum_labels <- stats::setNames(
    c("M0_Null (No Covariates)", paste0("M1_Full (p=", length(initial_full_covs), ")"), paste0("M2_Parsimonious (p=", length(current_covs), ")")),
    fit_summary$mod_gof$model_id
  )
  summary_gof <- extract_ghr_gof_table(fit_summary, label_map = sum_labels, sort_by = "waic")
  final_irr <- extract_irr_table(fit_summary, fit_summary$mod_gof$model_id[3])

  list(
    outcome = outcome_col,
    family = family,
    vif_screening = vif_res,
    initial_full_covs = initial_full_covs,
    selected_covs = current_covs,
    round_1_gof = round_history[["round_1"]]$gof,
    final_drop1_gof = if (!is.null(final_drop1_tbl)) final_drop1_tbl else round_history[[length(round_history)]]$gof,
    round_history = round_history,
    drop_log = drop_log,
    fit_summary = fit_summary,
    summary_gof = summary_gof,
    final_irr = final_irr
  )
}
