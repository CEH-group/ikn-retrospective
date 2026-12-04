# ==============================================================================
# R/05_ikn_and_predict_helpers.R
# Steps 10, 11 & Prediction / Out-of-Sample Validation (GHRmodel / GHRpredict)
# ==============================================================================

# STEP 10: Fuse Best Spatio-Temporal RE (Step 5) + Selected Covariates (Step 9)
combine_re_and_covariates <- function(
    df_eval,
    outcome_col,
    family,
    best_re_term,
    full_covs,
    parsim_covs,
    offset_col = "population",
    nthreads = 4
) {
  full_rhs   <- paste(full_covs, collapse = " + ")
  parsim_rhs <- paste(parsim_covs, collapse = " + ")

  specs <- list(
    "C0_Null (Intercept only)" = "",
    "C1_FixedOnly_Parsimonious (Step 9)" = parsim_rhs,
    "C2_RE_Only (Step 5 Best ST-RE)" = best_re_term,
    "C3_RE + Full_Covariates (Step 9 Full)" = paste(full_rhs, "+", best_re_term),
    "C4_RE + Parsimonious_Covariates (Step 9 Final)" = paste(parsim_rhs, "+", best_re_term)
  )

  # Also run a drop-one spatial confounding check on C4 (dropping each covariate WITH RE active)
  re_res <- fit_candidate_re_formulas(
    df = df_eval,
    outcome_col = outcome_col,
    family = family,
    re_specs = specs,
    offset_col = offset_col,
    name_prefix = paste0(outcome_col, "_comb_"),
    nthreads = nthreads
  )

  # Check drop-one WITH RE active to produce a parsimonious RE+Cov model (C5) if any covariate becomes redundant
  drop_specs <- c(
    list("RE_Base_Parsim" = paste(parsim_rhs, "+", best_re_term)),
    stats::setNames(
      lapply(parsim_covs, function(v) {
        rem <- setdiff(parsim_covs, v)
        if (length(rem) == 0L) best_re_term else paste(paste(rem, collapse = " + "), "+", best_re_term)
      }),
      paste0("Drop_with_RE: ", parsim_covs)
    )
  )
  drop_re_res <- fit_candidate_re_formulas(
    df = df_eval,
    outcome_col = outcome_col,
    family = family,
    re_specs = drop_specs,
    offset_col = offset_col,
    name_prefix = paste0(outcome_col, "_re_drop1_"),
    nthreads = nthreads
  )

  base_waic <- drop_re_res$gof$waic[drop_re_res$gof$model_label == "RE_Base_Parsim"]
  drop_re_res$gof$delta_waic_vs_base <- drop_re_res$gof$waic - base_waic

  # Keep covariates whose removal worsens WAIC or keep all parsim_covs if all help
  refined_covs <- parsim_covs
  worsening <- drop_re_res$gof |>
    dplyr::filter(grepl("^Drop_with_RE: ", model_label)) |>
    dplyr::mutate(var = sub("^Drop_with_RE: ", "", model_label)) |>
    dplyr::filter(delta_waic_vs_base < -1.0) |>
    dplyr::pull(var)

  if (length(worsening) > 0L && length(setdiff(parsim_covs, worsening)) >= 1L) {
    refined_covs <- setdiff(parsim_covs, worsening)
    specs[["C5_RE + Refined_Covariates (Post-Confounding Check)"]] <- paste(
      paste(refined_covs, collapse = " + "), "+", best_re_term
    )
    re_res <- fit_candidate_re_formulas(
      df = df_eval,
      outcome_col = outcome_col,
      family = family,
      re_specs = specs,
      offset_col = offset_col,
      name_prefix = paste0(outcome_col, "_comb_"),
      nthreads = nthreads
    )
  }

  # Pick best RE + Covariates model (among C3, C4, C5)
  cov_re_rows <- re_res$gof[grepl("^C[3-5]_", re_res$gof$model_label), , drop = FALSE]
  best_label <- cov_re_rows$model_label[1]
  best_mid   <- cov_re_rows$model_id[1]
  best_covs  <- if (grepl("^C3_", best_label)) {
    full_covs
  } else if (grepl("^C5_", best_label)) {
    refined_covs
  } else {
    parsim_covs
  }

  best_irr <- if (!is.null(re_res$ghr_models)) {
    extract_irr_table(re_res$ghr_models, best_mid)
  } else {
    NULL
  }

  list(
    outcome = outcome_col,
    family = family,
    ghr_models = re_res$ghr_models,
    label_map = re_res$label_map,
    gof = re_res$gof,
    drop_with_re_gof = drop_re_res$gof,
    best_label = best_label,
    best_model_id = best_mid,
    best_covs = best_covs,
    best_re_term = best_re_term,
    best_irr = best_irr
  )
}

# Simulate count posterior predictive draws from INLA posterior samples across families
simulate_inla_ppd_counts <- function(fit, obs_idx, family, n_sim = 400L, nthreads = 4) {
  samps <- INLA::inla.posterior.sample(n = n_sim, result = fit, num.threads = nthreads)
  pred_names <- paste0("Predictor:", obs_idx)
  eta_mat <- sapply(samps, function(s) as.numeric(s$latent[pred_names, 1]))
  mu_mat <- exp(eta_mat)
  n_obs <- length(obs_idx)
  y_sim_mat <- matrix(NA_real_, nrow = n_obs, ncol = n_sim)

  get_hyper <- function(s, pattern, default = 1) {
    h <- s$hyperpar
    idx <- grep(pattern, names(h), ignore.case = TRUE)
    if (length(idx) == 0L) default else as.numeric(h[idx[1]])
  }

  for (j in seq_len(n_sim)) {
    mu_j <- pmin(pmax(mu_mat[, j], 1e-8), 1e7)
    if (family == "nbinomial") {
      sz <- get_hyper(samps[[j]], "size", 1)
      y_sim_mat[, j] <- stats::rnbinom(n_obs, size = sz, mu = mu_j)
    } else if (family == "poisson") {
      y_sim_mat[, j] <- stats::rpois(n_obs, lambda = mu_j)
    } else if (family == "zeroinflatednbinomial1") {
      sz <- get_hyper(samps[[j]], "size", 1)
      p0 <- get_hyper(samps[[j]], "zero-probability", 0.05)
      is_struct_zero <- stats::rbinom(n_obs, 1, pmin(pmax(p0, 0), 0.999))
      y_sim_mat[, j] <- ifelse(is_struct_zero == 1L, 0, stats::rnbinom(n_obs, size = sz, mu = mu_j))
    } else if (family == "zeroinflatednbinomial0") {
      # Hurdle NB: P(Y=0) = p0; Y|Y>0 ~ zero-truncated NB(size, mu)
      sz <- get_hyper(samps[[j]], "size", 1)
      p0 <- get_hyper(samps[[j]], "zero-probability", 0.05)
      is_zero <- stats::rbinom(n_obs, 1, pmin(pmax(p0, 0), 0.999))
      # Inverse-CDF draw from zero-truncated NB
      p_nb0 <- stats::dnbinom(0, size = sz, mu = mu_j)
      u <- stats::runif(n_obs, min = pmin(p_nb0, 0.999999), max = 1)
      y_pos <- pmax(1, stats::qnbinom(u, size = sz, mu = mu_j))
      y_sim_mat[, j] <- ifelse(is_zero == 1L, 0, y_pos)
    } else if (family == "zeroinflatedpoisson1") {
      p0 <- get_hyper(samps[[j]], "zero-probability", 0.05)
      is_struct_zero <- stats::rbinom(n_obs, 1, pmin(pmax(p0, 0), 0.999))
      y_sim_mat[, j] <- ifelse(is_struct_zero == 1L, 0, stats::rpois(n_obs, lambda = mu_j))
    } else if (family == "zeroinflatedpoisson0") {
      p0 <- get_hyper(samps[[j]], "zero-probability", 0.05)
      is_zero <- stats::rbinom(n_obs, 1, pmin(pmax(p0, 0), 0.999))
      p_p0 <- stats::dpois(0, lambda = mu_j)
      u <- stats::runif(n_obs, min = pmin(p_p0, 0.999999), max = 1)
      y_pos <- pmax(1, stats::qpois(u, lambda = mu_j))
      y_sim_mat[, j] <- ifelse(is_zero == 1L, 0, y_pos)
    } else {
      y_sim_mat[, j] <- stats::rpois(n_obs, lambda = mu_j)
    }
  }
  y_sim_mat
}

# STEP 11: Evaluate IKN Policy Impact — With vs Without IKN Covariates + PPD
evaluate_ikn_hypothesis <- function(
    df_eval,
    outcome_col,
    family,
    best_re_term,
    selected_covs,
    offset_col = "population",
    n_ppd = 500L,
    nthreads = 4
) {
  base_cov_rhs <- paste(selected_covs, collapse = " + ")

  # Add land-use mediation terms only if not already in selected_covs
  med_extra <- setdiff(c("mb_forest_loss_pos_z", "mb_urban_exp_pp_z"), selected_covs)
  med_rhs <- if (length(med_extra) > 0L) {
    paste(c(selected_covs, med_extra), collapse = " + ")
  } else {
    base_cov_rhs
  }

  ikn_specs <- list(
    "IKN0_Without_IKN (Step 10 Best)" = paste(base_cov_rhs, "+", best_re_term),
    "IKN1_Post2022_Only (is_post_num)" = paste(base_cov_rhs, "+ is_post_num +", best_re_term),
    "IKN2_Additive (is_ikn + is_post)" = paste(base_cov_rhs, "+ is_ikn_num + is_post_num +", best_re_term),
    "IKN3_DiD (is_ikn * is_post)" = paste(base_cov_rhs, "+ is_ikn_num + is_post_num + ikn_post_interaction +", best_re_term),
    "IKN4_DiD_Mediation (+ForestLoss/UrbanExp)" = paste(med_rhs, "+ is_ikn_num + is_post_num + ikn_post_interaction +", best_re_term)
  )

  formulas_chr <- vapply(ikn_specs, function(rhs) paste(outcome_col, "~ 1 +", rhs), character(1))
  ghr_forms <- GHRmodel::as_GHRformulas(unname(formulas_chr))
  can_config <- family %in% c("poisson", "nbinomial")

  ghr_fit <- GHRmodel::fit_models(
    formulas = ghr_forms,
    data = df_eval,
    family = family,
    name = paste0(outcome_col, "_ikn_"),
    offset = offset_col,
    control_compute = list(config = can_config, vcov = TRUE),
    nthreads = nthreads,
    pb = FALSE
  )

  lmap <- stats::setNames(names(ikn_specs), ghr_fit$mod_gof$model_id)
  gof_tbl <- extract_ghr_gof_table(ghr_fit, label_map = lmap, sort_by = "waic")

  # Extract IRR tables for IKN0 (No IKN) and IKN3 (DiD)
  mid_no_ikn <- ghr_fit$mod_gof$model_id[1]
  mid_did    <- ghr_fit$mod_gof$model_id[4]
  mid_best   <- gof_tbl$model_id[1]

  irr_no_ikn <- extract_irr_table(ghr_fit, mid_no_ikn)
  irr_did    <- extract_irr_table(ghr_fit, mid_did)
  irr_best   <- extract_irr_table(ghr_fit, mid_best)

  # Posterior Predictive Distribution: native GHRmodel::sample_ppd for NB/Poisson,
  # or custom INLA posterior count simulator (in exact GHRmodel::plot_ppd format!) for ZI families
  ppd_no_ikn <- NULL
  ppd_did <- NULL
  if (can_config) {
    ppd_no_ikn <- tryCatch(
      GHRmodel::sample_ppd(models = ghr_fit, mod_id = mid_no_ikn, s = n_ppd, nthreads = nthreads),
      error = function(e) NULL
    )
    ppd_did <- tryCatch(
      GHRmodel::sample_ppd(models = ghr_fit, mod_id = mid_did, s = n_ppd, nthreads = nthreads),
      error = function(e) NULL
    )
  } else {
    off <- log(df_eval[[offset_col]])
    y_obs <- df_eval[[outcome_col]]
    make_zi_ppd <- function(f_str) {
      f_inla <- INLA::inla(
        formula = stats::as.formula(f_str), family = family, data = df_eval, offset = off,
        control.compute = list(config = TRUE), control.predictor = list(link = 1, compute = TRUE),
        control.inla = list(strategy = "adaptive"), num.threads = nthreads, verbose = FALSE
      )
      sim_mat <- simulate_inla_ppd_counts(f_inla, seq_len(nrow(df_eval)), family, n_sim = n_ppd, nthreads = nthreads)
      ppd_df <- as.data.frame(sim_mat)
      names(ppd_df) <- paste0("s", seq_len(ncol(ppd_df)))
      ppd_df$observed <- y_obs
      ppd_df
    }
    ppd_no_ikn <- tryCatch(make_zi_ppd(formulas_chr[1]), error = function(e) NULL)
    ppd_did    <- tryCatch(make_zi_ppd(formulas_chr[4]), error = function(e) NULL)
  }

  # Also compute in-sample CRPS for ZI families if NA in mod_gof
  if (!can_config && !is.null(ppd_no_ikn) && !is.null(ppd_did)) {
    sim_cols <- setdiff(names(ppd_no_ikn), "observed")
    crps_no  <- mean(vapply(seq_len(nrow(ppd_no_ikn)), function(i) calc_crps_sample(ppd_no_ikn$observed[i], as.numeric(ppd_no_ikn[i, sim_cols])), numeric(1)), na.rm = TRUE)
    crps_did <- mean(vapply(seq_len(nrow(ppd_did)), function(i) calc_crps_sample(ppd_did$observed[i], as.numeric(ppd_did[i, sim_cols])), numeric(1)), na.rm = TRUE)
    gof_tbl$crps[gof_tbl$model_id == mid_no_ikn] <- crps_no
    gof_tbl$crps[gof_tbl$model_id == mid_did]    <- crps_did
  }

  list(
    outcome = outcome_col,
    family = family,
    ikn_specs = ikn_specs,
    formulas_chr = stats::setNames(formulas_chr, names(ikn_specs)),
    ghr_models = ghr_fit,
    label_map = lmap,
    gof = gof_tbl,
    mid_no_ikn = mid_no_ikn,
    mid_did = mid_did,
    mid_best = mid_best,
    irr_no_ikn = irr_no_ikn,
    irr_did = irr_did,
    irr_best = irr_best,
    ppd_no_ikn = ppd_no_ikn,
    ppd_did = ppd_did
  )
}

# Compute empirical CRPS from predictive samples (y_obs scalar, y_sim vector)
calc_crps_sample <- function(y_obs, y_sim) {
  y_sim <- y_sim[is.finite(y_sim)]
  if (length(y_sim) == 0L || is.na(y_obs)) return(NA_real_)
  term1 <- mean(abs(y_sim - y_obs))
  # Fast exact O(S log S) formula for E|X - X'|
  ys <- sort(y_sim)
  s <- length(ys)
  idx <- seq_len(s)
  term2 <- (2 / (s * s)) * sum((2 * idx - s - 1) * ys)
  term1 - 0.5 * term2
}

# Out-of-Sample Rolling-Origin Temporal Cross-Validation (2022, 2023, 2024)
# GHRpredict-compatible scoring: MAE, RMSE, CRPS, 95% PI Coverage
run_rolling_origin_cv <- function(
    df_eval,
    outcome_col,
    family,
    formula_str,
    model_name = "Model",
    test_years = c(2022L, 2023L, 2024L),
    offset_col = "population",
    n_sim = 400L,
    nthreads = 4
) {
  fold_metrics <- list()
  pred_rows <- list()

  for (ty in test_years) {
    df_cv <- df_eval
    test_idx <- which(df_cv$year == ty)
    y_true <- df_cv[[outcome_col]][test_idx]
    df_cv[[outcome_col]][test_idx] <- NA

    # Restrict strictly to years <= ty (true expanding-window temporal forecast)
    keep_mask <- df_cv$year <= ty
    df_sub <- df_cv[keep_mask, , drop = FALSE]
    test_sub_idx <- which(df_sub$year == ty)
    off_sub <- log(df_sub[[offset_col]])

    fit <- tryCatch({
      INLA::inla(
        formula = stats::as.formula(formula_str),
        family = family,
        data = df_sub,
        offset = off_sub,
        control.compute = list(dic = FALSE, waic = FALSE, cpo = FALSE, config = TRUE),
        control.predictor = list(link = 1, compute = TRUE),
        control.inla = list(strategy = "adaptive"),
        num.threads = nthreads,
        verbose = FALSE
      )
    }, error = function(e) {
      message("CV fold ", ty, " failed for ", model_name, ": ", e$message)
      NULL
    })
    if (is.null(fit)) next

    # Draw posterior predictive count samples for test indices across any supported family
    y_sim_mat <- simulate_inla_ppd_counts(
      fit = fit,
      obs_idx = test_sub_idx,
      family = family,
      n_sim = n_sim,
      nthreads = nthreads
    )

    pred_mean <- rowMeans(y_sim_mat, na.rm = TRUE)
    pred_med  <- apply(y_sim_mat, 1, stats::median, na.rm = TRUE)
    pred_lci  <- apply(y_sim_mat, 1, stats::quantile, probs = 0.025, na.rm = TRUE)
    pred_uci  <- apply(y_sim_mat, 1, stats::quantile, probs = 0.975, na.rm = TRUE)
    crps_vec  <- vapply(seq_along(y_true), function(i) calc_crps_sample(y_true[i], y_sim_mat[i, ]), numeric(1))

    fold_metrics[[as.character(ty)]] <- data.frame(
      model = model_name,
      test_year = ty,
      n_test = length(y_true),
      mae = mean(abs(y_true - pred_mean), na.rm = TRUE),
      rmse = sqrt(mean((y_true - pred_mean)^2, na.rm = TRUE)),
      crps = mean(crps_vec, na.rm = TRUE),
      cov95_pct = 100 * mean(y_true >= pred_lci & y_true <= pred_uci, na.rm = TRUE),
      bias = mean(pred_mean - y_true, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    pred_rows[[as.character(ty)]] <- data.frame(
      model = model_name,
      date = df_sub$date[test_sub_idx],
      year = df_sub$year[test_sub_idx],
      month = df_sub$month[test_sub_idx],
      district_name = df_sub$district_name[test_sub_idx],
      is_ikn = df_sub$is_ikn[test_sub_idx],
      observed = y_true,
      pred_mean = pred_mean,
      pred_median = pred_med,
      pred_lci = pred_lci,
      pred_uci = pred_uci,
      crps = crps_vec,
      stringsAsFactors = FALSE
    )
  }

  by_fold <- dplyr::bind_rows(fold_metrics)
  preds <- dplyr::bind_rows(pred_rows)
  overall <- if (nrow(preds) > 0L) {
    data.frame(
      model = model_name,
      test_years = paste(test_years, collapse = ","),
      n_test = nrow(preds),
      mae = mean(abs(preds$observed - preds$pred_mean), na.rm = TRUE),
      rmse = sqrt(mean((preds$observed - preds$pred_mean)^2, na.rm = TRUE)),
      crps = mean(preds$crps, na.rm = TRUE),
      cov95_pct = 100 * mean(preds$observed >= preds$pred_lci & preds$observed <= preds$pred_uci, na.rm = TRUE),
      bias = mean(preds$pred_mean - preds$observed, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }

  list(overall = overall, by_fold = by_fold, predictions = preds)
}
