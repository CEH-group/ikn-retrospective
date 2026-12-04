# ==============================================================================
# R/02_inla_gof_helpers.R
# Likelihood selection (DIC, WAIC, CPO/LMS, PIT) & GHRmodel GoF extractors
# ==============================================================================

# Compare candidate count likelihoods on outcome ~ 1 + offset(log(population))
compare_likelihoods <- function(
    df,
    outcome_col,
    offset_col = "population",
    families = c(
      "poisson",
      "nbinomial",
      "zeroinflatedpoisson0",
      "zeroinflatedpoisson1",
      "zeroinflatednbinomial0",
      "zeroinflatednbinomial1"
    ),
    nthreads = 4
) {
  y <- df[[outcome_col]]
  off <- log(df[[offset_col]])
  form <- stats::as.formula(paste(outcome_col, "~ 1"))

  fits <- list()
  gof_rows <- list()
  pit_list <- list()

  for (fam in families) {
    fit <- tryCatch({
      INLA::inla(
        formula = form,
        family = fam,
        data = df,
        offset = off,
        control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
        control.predictor = list(link = 1, compute = TRUE),
        control.inla = list(strategy = "adaptive"),
        num.threads = nthreads,
        verbose = FALSE
      )
    }, error = function(e) {
      message("Family '", fam, "' failed for ", outcome_col, ": ", e$message)
      NULL
    })

    if (is.null(fit)) next
    fits[[fam]] <- fit

    cpo_vals <- fit$cpo$cpo
    cpo_fail <- fit$cpo$failure
    pit_vals <- fit$cpo$pit
    valid_cpo <- cpo_vals[!is.na(cpo_vals) & cpo_vals > 0]
    valid_pit <- pit_vals[!is.na(pit_vals) & is.finite(pit_vals)]

    # KS test against Uniform(0, 1) for PIT calibration
    ks <- if (length(valid_pit) > 10) {
      suppressWarnings(stats::ks.test(valid_pit, "punif", 0, 1))
    } else {
      list(statistic = NA_real_, p.value = NA_real_)
    }

    fitted_mu <- fit$summary.fitted.values$mean
    mae_val <- mean(abs(y - fitted_mu), na.rm = TRUE)
    rmse_val <- sqrt(mean((y - fitted_mu)^2, na.rm = TRUE))

    gof_rows[[fam]] <- data.frame(
      family = fam,
      dic = fit$dic$dic,
      p_dic = fit$dic$p.eff,
      waic = fit$waic$waic,
      p_waic = fit$waic$p.eff,
      lms = -mean(log(valid_cpo)),
      sum_log_cpo = sum(log(valid_cpo)),
      cpo_fail_pct = 100 * mean(cpo_fail > 0, na.rm = TRUE),
      pit_ks_D = as.numeric(ks$statistic),
      pit_ks_p = as.numeric(ks$p.value),
      mae = mae_val,
      rmse = rmse_val,
      stringsAsFactors = FALSE
    )

    pit_list[[fam]] <- data.frame(
      family = fam,
      pit = valid_pit,
      cpo = cpo_vals[!is.na(pit_vals) & is.finite(pit_vals)],
      stringsAsFactors = FALSE
    )
  }

  gof_df <- dplyr::bind_rows(gof_rows) |>
    dplyr::arrange(waic) |>
    dplyr::mutate(
      delta_dic = dic - min(dic, na.rm = TRUE),
      delta_waic = waic - min(waic, na.rm = TRUE),
      delta_lms = lms - min(lms, na.rm = TRUE)
    ) |>
    dplyr::select(
      family, dic, delta_dic, p_dic, waic, delta_waic, p_waic,
      lms, delta_lms, cpo_fail_pct, pit_ks_D, pit_ks_p, mae, rmse
    )

  # Select best family: lowest WAIC (preferring non-ZI parsimony if ΔWAIC < 2)
  best_fam <- gof_df$family[1]
  if (grepl("^zeroinflated", best_fam) && "nbinomial" %in% gof_df$family) {
    nb_dwaic <- gof_df$delta_waic[gof_df$family == "nbinomial"]
    if (!is.na(nb_dwaic) && nb_dwaic <= 2.0) {
      best_fam <- "nbinomial"
    }
  }

  # Also fit via GHRmodel::fit_models for standardized GHRmodels compatibility
  ghr_base_form <- GHRmodel::as_GHRformulas(paste(outcome_col, "~ 1"))
  ghr_best_null <- GHRmodel::fit_models(
    formulas = ghr_base_form,
    data = df,
    family = best_fam,
    name = paste0(outcome_col, "_null_"),
    offset = offset_col,
    control_compute = list(config = best_fam %in% c("poisson", "nbinomial"), vcov = FALSE),
    nthreads = nthreads
  )

  list(
    outcome = outcome_col,
    gof = gof_df,
    pit_df = dplyr::bind_rows(pit_list),
    best_family = best_fam,
    ghr_null = ghr_best_null
  )
}

# Plot PIT histograms across candidate likelihood families
plot_pit_diagnostics <- function(lik_res, label = lik_res$outcome) {
  pit_df <- lik_res$pit_df
  pit_df$family <- factor(pit_df$family, levels = lik_res$gof$family)

  ggplot2::ggplot(pit_df, ggplot2::aes(x = pit)) +
    ggplot2::geom_histogram(
      ggplot2::aes(y = ggplot2::after_stat(density)),
      bins = 20, fill = "#2b6cb0", color = "white", alpha = 0.85
    ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "#c53030", linewidth = 0.8) +
    ggplot2::facet_wrap(~ family, scales = "free_y", ncol = 3) +
    ggplot2::labs(
      title = paste0(label, " — PIT Histogram Calibration Across Likelihoods"),
      subtitle = "Uniform density (dashed red line = 1.0) indicates well-calibrated predictive distribution",
      x = "Probability Integral Transform (PIT)",
      y = "Density"
    ) +
    theme_kaltim()
}

# Clean GoF table extractor from any GHRmodels object
extract_ghr_gof_table <- function(ghr_mod, label_map = NULL, sort_by = "waic") {
  gof <- ghr_mod$mod_gof
  if (!is.null(label_map)) {
    gof$model_label <- ifelse(
      gof$model_id %in% names(label_map),
      unname(label_map[gof$model_id]),
      gof$model_id
    )
  } else {
    gof$model_label <- gof$model_id
  }

  gof <- gof |>
    dplyr::mutate(
      delta_dic = dic - min(dic, na.rm = TRUE),
      delta_waic = waic - min(waic, na.rm = TRUE)
    )

  keep_cols <- intersect(
    c(
      "model_id", "model_label", "covariate_1", "covariate_2", "covariate_3",
      "dic", "delta_dic", "dic_vs_first",
      "waic", "delta_waic", "waic_vs_first",
      "lms", "mae", "rmse", "crps", "r2dev"
    ),
    names(gof)
  )

  out <- gof[, keep_cols, drop = FALSE]
  if (sort_by %in% names(out)) {
    out <- out[order(out[[sort_by]]), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

# Extract clean fixed-effect IRR table from a GHRmodels object for a given mod_id
extract_irr_table <- function(ghr_mod, mod_id, drop_intercept = TRUE) {
  fx <- ghr_mod$fixed[[mod_id]]
  fx_df <- as.data.frame(fx)
  fx_df$term <- rownames(fx)
  rownames(fx_df) <- NULL
  if (drop_intercept) {
    fx_df <- fx_df[fx_df$term != "(Intercept)", , drop = FALSE]
  }
  q025 <- grep("0\\.025", names(fx_df), value = TRUE)[1]
  q50  <- grep("0\\.5", names(fx_df), value = TRUE)[1]
  q975 <- grep("0\\.975", names(fx_df), value = TRUE)[1]

  data.frame(
    term = fx_df$term,
    log_rr_mean = fx_df$mean,
    log_rr_sd = fx_df$sd,
    irr = exp(fx_df$mean),
    irr_lci = exp(fx_df[[q025]]),
    irr_median = exp(fx_df[[q50]]),
    irr_uci = exp(fx_df[[q975]]),
    credible_nonzero = (fx_df[[q025]] > 0) | (fx_df[[q975]] < 0),
    stringsAsFactors = FALSE
  )
}
