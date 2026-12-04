# ==============================================================================
# R/03_re_selection_helpers.R
# Steps 3, 4, 5: Temporal RE, Spatial RE, and Combined Spatio-Temporal RE
# Uses GHRmodel (as_GHRformulas / fit_models / plot_gof / plot_re) + INLA
# ==============================================================================

# Penalized Complexity (PC) prior strings for reproducible INLA formulas
get_pc_prior_strings <- function() {
  list(
    prec_pc = "list(prec = list(prior = 'pc.prec', param = c(1, 0.01)))",
    ar1_pc  = "list(prec = list(prior = 'pc.prec', param = c(1, 0.01)), rho = list(prior = 'pc.cor1', param = c(0.5, 0.75)))",
    bym2_pc = "list(prec = list(prior = 'pc.prec', param = c(1, 0.01)), phi = list(prior = 'pc', param = c(0.5, 0.5)))"
  )
}

# Helper to fit a named list of candidate INLA formula strings via GHRmodel
# Because GHRmodel::as_GHRformulas requires identical RE structures within a single call,
# each distinct RE candidate is fitted via GHRmodel::fit_models() and stacked via GHRmodel::stack_models().
fit_candidate_re_formulas <- function(
    df,
    outcome_col,
    family,
    re_specs,
    offset_col = "population",
    name_prefix = "re_",
    nthreads = 4
) {
  spec_names <- names(re_specs)
  formulas_chr <- vapply(re_specs, function(rhs) {
    if (is.null(rhs) || !nzchar(trimws(rhs))) {
      paste(outcome_col, "~ 1")
    } else {
      paste(outcome_col, "~ 1 +", rhs)
    }
  }, character(1))

  mod_list <- list()
  kept_names <- character(0)
  kept_specs <- character(0)
  extra_gof_rows <- list()

  off_vec <- log(df[[offset_col]])
  y_vec   <- df[[outcome_col]]

  for (i in seq_along(spec_names)) {
    nm <- spec_names[i]
    f_str <- formulas_chr[i]
    m_i <- tryCatch({
      gf <- GHRmodel::as_GHRformulas(f_str)
      GHRmodel::fit_models(
        formulas = gf,
        data = df,
        family = family,
        name = paste0(name_prefix, "m", i, "_"),
        offset = offset_col,
        control_compute = list(config = FALSE, vcov = FALSE),
        nthreads = nthreads,
        pb = FALSE
      )
    }, error = function(e) {
      message("GHRmodel fit failed for '", nm, "' (", e$message, "); running direct INLA fallback.")
      NULL
    })
    if (!is.null(m_i)) {
      mod_list[[length(mod_list) + 1L]] <- m_i
      kept_names <- c(kept_names, nm)
      kept_specs <- c(kept_specs, re_specs[[nm]])
    } else {
      # Direct INLA fallback (e.g., classic 'bym' has 2 precision rows which GHRmodel 0.1.1 parser skips)
      fit_fb <- tryCatch({
        INLA::inla(
          formula = stats::as.formula(f_str),
          family = family,
          data = df,
          offset = off_vec,
          control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = FALSE),
          control.predictor = list(link = 1, compute = TRUE),
          control.inla = list(strategy = "adaptive"),
          num.threads = nthreads,
          verbose = FALSE
        )
      }, error = function(e2) {
        message("Direct INLA fallback also failed for '", nm, "': ", e2$message)
        NULL
      })
      if (!is.null(fit_fb)) {
        cpo_v <- fit_fb$cpo$cpo
        cpo_v <- cpo_v[!is.na(cpo_v) & cpo_v > 0]
        mu_v  <- fit_fb$summary.fitted.values$mean
        extra_gof_rows[[nm]] <- data.frame(
          model_id = paste0(name_prefix, "inla_", i),
          model_label = nm,
          dic = fit_fb$dic$dic,
          waic = fit_fb$waic$waic,
          lms = -mean(log(cpo_v)),
          mae = mean(abs(y_vec - mu_v), na.rm = TRUE),
          rmse = sqrt(mean((y_vec - mu_v)^2, na.rm = TRUE)),
          re_formula = re_specs[[nm]],
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Stack individual GHRmodels into a single GHRmodels object
  ghr_stacked <- tryCatch({
    if (length(mod_list) == 1L) {
      mod_list[[1]]
    } else if (length(mod_list) > 1L) {
      do.call(GHRmodel::stack_models, c(mod_list, list(new_name = name_prefix, vs_first = TRUE)))
    } else {
      NULL
    }
  }, error = function(e) {
    message("GHRmodel::stack_models failed (", e$message, "); merging mod_gof manually.")
    NULL
  })

  if (!is.null(ghr_stacked)) {
    label_map <- stats::setNames(kept_names, ghr_stacked$mod_gof$model_id)
    gof_tbl <- extract_ghr_gof_table(ghr_stacked, label_map = label_map, sort_by = "waic")
    spec_lookup <- stats::setNames(kept_specs, kept_names)
    gof_tbl$re_formula <- unname(spec_lookup[gof_tbl$model_label])
    if (length(extra_gof_rows) > 0L) {
      fb_df <- dplyr::bind_rows(extra_gof_rows)
      gof_tbl <- dplyr::bind_rows(gof_tbl, fb_df) |>
        dplyr::mutate(
          delta_dic = dic - min(dic, na.rm = TRUE),
          delta_waic = waic - min(waic, na.rm = TRUE)
        ) |>
        dplyr::arrange(waic)
    }
    return(list(
      ghr_models = ghr_stacked,
      indiv_models = stats::setNames(mod_list, kept_names),
      label_map = label_map,
      re_specs = re_specs,
      gof = gof_tbl
    ))
  }

  # Fallback: merge mod_gof from each individually fitted GHRmodel
  gof_rows <- lapply(seq_along(mod_list), function(i) {
    g <- mod_list[[i]]$mod_gof[1, , drop = FALSE]
    g$model_id <- paste0(name_prefix, i)
    g$model_label <- kept_names[i]
    g$re_formula <- kept_specs[i]
    g
  })
  gof_tbl <- dplyr::bind_rows(gof_rows) |>
    dplyr::mutate(
      delta_dic = dic - min(dic, na.rm = TRUE),
      delta_waic = waic - min(waic, na.rm = TRUE)
    ) |>
    dplyr::arrange(waic)

  list(
    ghr_models = NULL,
    indiv_models = stats::setNames(mod_list, kept_names),
    label_map = stats::setNames(kept_names, paste0(name_prefix, seq_along(kept_names))),
    re_specs = re_specs,
    gof = gof_tbl
  )
}

# STEP 3: Candidate temporal random effects (independence, smoothness, AR1, seasonal+year)
fit_temporal_re_candidates <- function(
    df,
    outcome_col,
    family,
    offset_col = "population",
    nthreads = 4
) {
  pr <- get_pc_prior_strings()

  temp_specs <- list(
    "T0_Null (Intercept only)" = "",
    "T1_Time_IID" = sprintf("f(time_idx, model = 'iid', hyper = %s)", pr$prec_pc),
    "T2_Time_RW1" = sprintf("f(time_idx, model = 'rw1', scale.model = TRUE, hyper = %s)", pr$prec_pc),
    "T3_Time_RW2" = sprintf("f(time_idx, model = 'rw2', scale.model = TRUE, hyper = %s)", pr$prec_pc),
    "T4_Time_AR1" = sprintf("f(time_idx, model = 'ar1', hyper = %s)", pr$ar1_pc),
    "T5_Month_IID + Year_IID" = sprintf(
      "f(month_idx, model = 'iid', hyper = %s) + f(year_idx, model = 'iid', hyper = %s)",
      pr$prec_pc, pr$prec_pc
    ),
    "T6_Month_RW1_cyc + Year_IID" = sprintf(
      "f(month_idx, model = 'rw1', cyclic = TRUE, scale.model = TRUE, hyper = %s) + f(year_idx, model = 'iid', hyper = %s)",
      pr$prec_pc, pr$prec_pc
    ),
    "T7_Month_RW2_cyc + Year_IID" = sprintf(
      "f(month_idx, model = 'rw2', cyclic = TRUE, scale.model = TRUE, hyper = %s) + f(year_idx, model = 'iid', hyper = %s)",
      pr$prec_pc, pr$prec_pc
    ),
    "T8_Month_RW1_cyc + Year_RW1" = sprintf(
      "f(month_idx, model = 'rw1', cyclic = TRUE, scale.model = TRUE, hyper = %s) + f(year_idx, model = 'rw1', scale.model = TRUE, hyper = %s)",
      pr$prec_pc, pr$prec_pc
    ),
    "T9_Month_RW2_cyc + Year_RW1" = sprintf(
      "f(month_idx, model = 'rw2', cyclic = TRUE, scale.model = TRUE, hyper = %s) + f(year_idx, model = 'rw1', scale.model = TRUE, hyper = %s)",
      pr$prec_pc, pr$prec_pc
    ),
    "T10_Month_RW2_cyc + Year_AR1" = sprintf(
      "f(month_idx, model = 'rw2', cyclic = TRUE, scale.model = TRUE, hyper = %s) + f(year_idx, model = 'ar1', hyper = %s)",
      pr$prec_pc, pr$ar1_pc
    ),
    "T11_Time_AR1 + Month_RW2_cyc" = sprintf(
      "f(time_idx, model = 'ar1', hyper = %s) + f(month_idx, model = 'rw2', cyclic = TRUE, scale.model = TRUE, hyper = %s)",
      pr$ar1_pc, pr$prec_pc
    )
  )

  res <- fit_candidate_re_formulas(
    df = df,
    outcome_col = outcome_col,
    family = family,
    re_specs = temp_specs,
    offset_col = offset_col,
    name_prefix = paste0(outcome_col, "_temp_"),
    nthreads = nthreads
  )

  # Exclude T0_Null when choosing the best temporal RE
  non_null <- res$gof[res$gof$model_label != "T0_Null (Intercept only)", , drop = FALSE]
  res$best_label <- non_null$model_label[1]
  res$best_model_id <- non_null$model_id[1]
  res$best_term <- non_null$re_formula[1]
  res$outcome <- outcome_col
  res$family <- family
  res
}

# STEP 4: Candidate spatial random effects (IID, Besag, Besagproper, BYM, BYM2)
fit_spatial_re_candidates <- function(
    df,
    outcome_col,
    family,
    graph_path,
    offset_col = "population",
    nthreads = 4
) {
  pr <- get_pc_prior_strings()
  gp <- gsub("\\\\", "/", graph_path)

  spat_specs <- list(
    "S0_Null (Intercept only)" = "",
    "S1_Spatial_IID" = sprintf("f(district_idx, model = 'iid', hyper = %s)", pr$prec_pc),
    "S2_Spatial_Besag (ICAR)" = sprintf(
      "f(district_idx, model = 'besag', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s)",
      gp, pr$prec_pc
    ),
    "S3_Spatial_BesagProper" = sprintf(
      "f(district_idx, model = 'besagproper', graph = '%s')",
      gp
    ),
    "S4_Spatial_BYM" = sprintf(
      "f(district_idx, model = 'bym', graph = '%s', scale.model = TRUE, constr = TRUE)",
      gp
    ),
    "S5_Spatial_BYM2 (PC prior)" = sprintf(
      "f(district_idx, model = 'bym2', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s)",
      gp, pr$bym2_pc
    )
  )

  res <- fit_candidate_re_formulas(
    df = df,
    outcome_col = outcome_col,
    family = family,
    re_specs = spat_specs,
    offset_col = offset_col,
    name_prefix = paste0(outcome_col, "_spat_"),
    nthreads = nthreads
  )

  non_null <- res$gof[res$gof$model_label != "S0_Null (Intercept only)", , drop = FALSE]
  res$best_label <- non_null$model_label[1]
  res$best_model_id <- non_null$model_id[1]
  res$best_term <- non_null$re_formula[1]
  res$spatial_specs <- spat_specs
  res$outcome <- outcome_col
  res$family <- family
  res
}

# STEP 5: Pair best temporal RE (Step 3) with candidate spatial REs (+ Space-Time interaction check)
fit_spatiotemporal_re_candidates <- function(
    df,
    outcome_col,
    family,
    best_temp_term,
    graph_path,
    offset_col = "population",
    nthreads = 4
) {
  pr <- get_pc_prior_strings()
  gp <- gsub("\\\\", "/", graph_path)

  spat_candidates <- list(
    "ST0_TempOnly (No Spatial RE)" = "",
    "ST1_Temp + Spatial_IID" = sprintf("f(district_idx, model = 'iid', hyper = %s)", pr$prec_pc),
    "ST2_Temp + Spatial_Besag" = sprintf(
      "f(district_idx, model = 'besag', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s)",
      gp, pr$prec_pc
    ),
    "ST3_Temp + Spatial_BesagProper" = sprintf(
      "f(district_idx, model = 'besagproper', graph = '%s')",
      gp
    ),
    "ST4_Temp + Spatial_BYM" = sprintf(
      "f(district_idx, model = 'bym', graph = '%s', scale.model = TRUE, constr = TRUE)",
      gp
    ),
    "ST5_Temp + Spatial_BYM2" = sprintf(
      "f(district_idx, model = 'bym2', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s)",
      gp, pr$bym2_pc
    ),
    # Space-time interaction extensions (Knorr-Held Type I & District-specific AR1)
    "ST6_Temp + BYM2 + TypeI_ST_IID" = sprintf(
      "f(district_idx, model = 'bym2', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s) + f(st_idx, model = 'iid', hyper = %s)",
      gp, pr$bym2_pc, pr$prec_pc
    ),
    "ST7_Temp + BYM2 + District_Year_IID" = sprintf(
      "f(district_idx, model = 'bym2', graph = '%s', scale.model = TRUE, constr = TRUE, hyper = %s) + f(year_idx2, model = 'iid', replicate = district_idx2, hyper = %s)",
      gp, pr$bym2_pc, pr$prec_pc
    )
  )

  st_specs <- lapply(spat_candidates, function(s_term) {
    if (!nzchar(s_term)) best_temp_term else paste(best_temp_term, "+", s_term)
  })

  res <- fit_candidate_re_formulas(
    df = df,
    outcome_col = outcome_col,
    family = family,
    re_specs = st_specs,
    offset_col = offset_col,
    name_prefix = paste0(outcome_col, "_st_"),
    nthreads = nthreads
  )

  # Separate separable (ST1..ST5) winner and overall (including interaction ST6/ST7) winner
  sep_tbl <- res$gof[grepl("^ST[1-5]_", res$gof$model_label), , drop = FALSE]
  res$best_separable_label <- sep_tbl$model_label[1]
  res$best_separable_term  <- sep_tbl$re_formula[1]
  res$best_overall_label   <- res$gof$model_label[1]
  res$best_overall_model_id <- res$gof$model_id[1]
  res$best_overall_term    <- res$gof$re_formula[1]
  res$outcome <- outcome_col
  res$family <- family
  res
}
