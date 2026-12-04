# ==============================================================================
# R/01_eda_helpers.R
# Reusable GHRexplore EDA, collinearity & VIF helpers (Malaria & Dengue)
# ==============================================================================

# Comprehensive outcome summary: overall, by district, and by year
summarize_outcome_stats <- function(df, outcome_col) {
  x <- df[[outcome_col]]
  inc <- (x / df$population) * 1e5

  overall <- data.frame(
    outcome = outcome_col,
    n_obs = length(x),
    total_cases = sum(x, na.rm = TRUE),
    mean_cases = mean(x, na.rm = TRUE),
    sd_cases = sd(x, na.rm = TRUE),
    var_cases = var(x, na.rm = TRUE),
    var_to_mean = var(x, na.rm = TRUE) / mean(x, na.rm = TRUE),
    median_cases = median(x, na.rm = TRUE),
    iqr_cases = IQR(x, na.rm = TRUE),
    max_cases = max(x, na.rm = TRUE),
    n_zeros = sum(x == 0, na.rm = TRUE),
    pct_zeros = 100 * mean(x == 0, na.rm = TRUE),
    mean_inc_100k = mean(inc, na.rm = TRUE),
    median_inc_100k = median(inc, na.rm = TRUE),
    max_inc_100k = max(inc, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  by_district <- df |>
    dplyr::group_by(district_idx, district_name, is_ikn) |>
    dplyr::summarise(
      total_cases = sum(.data[[outcome_col]], na.rm = TRUE),
      pct_of_province = 100 * total_cases / sum(x, na.rm = TRUE),
      mean_monthly = mean(.data[[outcome_col]], na.rm = TRUE),
      var_to_mean = var(.data[[outcome_col]], na.rm = TRUE) /
        pmax(mean(.data[[outcome_col]], na.rm = TRUE), 1e-9),
      median_monthly = median(.data[[outcome_col]], na.rm = TRUE),
      max_monthly = max(.data[[outcome_col]], na.rm = TRUE),
      pct_zeros = 100 * mean(.data[[outcome_col]] == 0, na.rm = TRUE),
      mean_inc_100k = mean((.data[[outcome_col]] / population) * 1e5, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(total_cases))

  by_year <- df |>
    dplyr::group_by(year, period) |>
    dplyr::summarise(
      total_cases = sum(.data[[outcome_col]], na.rm = TRUE),
      total_pop = sum(population, na.rm = TRUE) / 12,
      annual_inc_100k = (total_cases / total_pop) * 1e5,
      ikn_cases = sum(.data[[outcome_col]][is_ikn_num == 1], na.rm = TRUE),
      non_ikn_cases = sum(.data[[outcome_col]][is_ikn_num == 0], na.rm = TRUE),
      .groups = "drop"
    )

  list(overall = overall, by_district = by_district, by_year = by_year)
}

# GHRexplore full visual suite for one outcome
plot_outcome_eda_suite <- function(df, shp, outcome_col, label = outcome_col, palette = "Purp") {
  p_ts_counts <- GHRexplore::plot_timeseries(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    type = "counts",
    facet = TRUE,
    free_y_scale = TRUE,
    title = paste0(label, " — Monthly Case Counts by District (2015–2024)"),
    ylab = "Cases"
  )

  p_ts_inc <- GHRexplore::plot_timeseries(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    pop = "population",
    type = "inc",
    facet = TRUE,
    free_y_scale = TRUE,
    title = paste0(label, " — Monthly Incidence per 100,000 by District"),
    ylab = "Incidence / 100k"
  )

  p_heat <- GHRexplore::plot_heatmap(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    pop = "population",
    type = "inc",
    transform = "log10p1",
    palette = palette,
    title = paste0(label, " — Spatio-Temporal Incidence Heatmap (log10(x+1))")
  )

  p_seas <- GHRexplore::plot_seasonality(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    pop = "population",
    type = "inc",
    free_y_scale = TRUE,
    title = paste0(label, " — Seasonal Profile Across Years (2015–2024)")
  )

  p_map <- GHRexplore::plot_map(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    pop = "population",
    type = "inc",
    map = shp,
    map_area = "district_name",
    aggregate_time = "all",
    palette = palette,
    title = paste0(label, " — Mean Annual Incidence Map (2015–2024)")
  )

  p_map_yr <- GHRexplore::plot_map(
    data = df,
    var = outcome_col,
    time = "date",
    area = "district_name",
    pop = "population",
    type = "inc",
    map = shp,
    map_area = "district_name",
    aggregate_time = "year",
    palette = palette,
    title = paste0(label, " — Annual Incidence Spatial Evolution (2015–2024)")
  )

  list(
    ts_counts = p_ts_counts,
    ts_inc = p_ts_inc,
    heatmap = p_heat,
    seasonality = p_seas,
    map_overall = p_map,
    map_yearly = p_map_yr
  )
}

# Univariate distribution summary for candidate covariates
summarize_covariates <- function(df, cov_vars) {
  rows <- lapply(cov_vars, function(v) {
    x <- df[[v]]
    data.frame(
      variable = v,
      n_na = sum(is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      q25 = quantile(x, 0.25, na.rm = TRUE, names = FALSE),
      median = median(x, na.rm = TRUE),
      q75 = quantile(x, 0.75, na.rm = TRUE, names = FALSE),
      max = max(x, na.rm = TRUE),
      cor_malaria_inc = suppressWarnings(cor(x, df$malaria_inc_100k, method = "spearman", use = "complete.obs")),
      cor_dengue_inc = suppressWarnings(cor(x, df$dengue_inc_100k, method = "spearman", use = "complete.obs")),
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

# Pairwise Spearman correlation pairs above threshold
find_high_cor_pairs <- function(df, cov_vars, threshold = 0.75) {
  cm <- stats::cor(df[, cov_vars, drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
  idx <- which(abs(cm) >= threshold & upper.tri(cm), arr.ind = TRUE)
  if (nrow(idx) == 0L) {
    return(data.frame(var1 = character(), var2 = character(), spearman_r = numeric()))
  }
  out <- data.frame(
    var1 = rownames(cm)[idx[, 1]],
    var2 = colnames(cm)[idx[, 2]],
    spearman_r = round(cm[idx], 3),
    stringsAsFactors = FALSE
  )
  out[order(-abs(out$spearman_r)), , drop = FALSE]
}

# Compute Variance Inflation Factor (VIF) on a numeric covariate matrix
compute_vif_table <- function(df, cov_vars) {
  sub <- df[, cov_vars, drop = FALSE]
  sub <- sub[stats::complete.cases(sub), , drop = FALSE]
  # Drop zero-variance columns if any
  keep <- sapply(sub, function(x) stats::sd(x) > 0)
  sub <- sub[, keep, drop = FALSE]
  vars <- names(sub)
  if (length(vars) < 2L) {
    return(data.frame(variable = vars, vif = 1, stringsAsFactors = FALSE))
  }
  vifs <- sapply(vars, function(v) {
    rhs <- setdiff(vars, v)
    f <- stats::as.formula(paste0("`", v, "` ~ ", paste0("`", rhs, "`", collapse = " + ")))
    fit <- stats::lm(f, data = sub)
    r2 <- summary(fit)$r.squared
    if (is.na(r2) || r2 >= 0.999999) Inf else 1 / (1 - r2)
  })
  out <- data.frame(variable = names(vifs), vif = as.numeric(vifs), stringsAsFactors = FALSE)
  out[order(-out$vif), , drop = FALSE]
}

# Iterative VIF pruning (drops highest VIF > threshold one by one, optionally respecting priority)
prune_by_vif <- function(df, cov_vars, vif_threshold = 10, protected = character(0)) {
  current <- unique(cov_vars[cov_vars %in% names(df)])
  dropped <- data.frame(step = integer(), dropped_var = character(), vif_at_drop = numeric(), stringsAsFactors = FALSE)
  step_i <- 0L

  repeat {
    if (length(current) <= 1L) break
    vt <- compute_vif_table(df, current)
    cand <- vt[!(vt$variable %in% protected), , drop = FALSE]
    if (nrow(cand) == 0L || max(cand$vif, na.rm = TRUE) <= vif_threshold) break
    worst <- cand$variable[1]
    worst_vif <- cand$vif[1]
    step_i <- step_i + 1L
    dropped <- rbind(dropped, data.frame(step = step_i, dropped_var = worst, vif_at_drop = worst_vif, stringsAsFactors = FALSE))
    current <- setdiff(current, worst)
  }

  list(
    kept = current,
    final_vif = compute_vif_table(df, current),
    dropped_log = dropped
  )
}
