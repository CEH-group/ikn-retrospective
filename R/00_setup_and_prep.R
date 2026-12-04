# ==============================================================================
# R/00_setup_and_prep.R
# Master setup, data cleaning, spatial graph alignment, and reusable utilities
# Retrospective Malaria & Dengue Study — East Kalimantan (2015–2024)
# ==============================================================================

suppressPackageStartupMessages({
  library(INLA)
  library(GHRexplore)
  library(GHRmodel)
  library(sf)
  library(spdep)
  library(dlnm)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(knitr)
  library(kableExtra)
  library(patchwork)
  library(Matrix)
})

# Project-wide default ggplot2 theme
theme_kaltim <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(color = "grey35", size = base_size - 1),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank()
    )
}

# Clean HTML/Markdown table helper
fmt_tbl <- function(df, caption = NULL, digits = 3, scroll = FALSE) {
  k <- knitr::kable(
    df,
    caption = caption,
    digits = digits,
    format.args = list(big.mark = ",", scientific = FALSE)
  )
  if (knitr::is_html_output()) {
    k <- kableExtra::kable_styling(
      k,
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center"
    )
    if (scroll) {
      k <- kableExtra::scroll_box(k, width = "100%", height = "420px")
    }
  }
  k
}

# Save step outputs in BOTH .rds and .RData (+ optional CSV tables)
save_step_artifact <- function(obj, step_name, out_dir = "outputs/data") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rds_path <- file.path(out_dir, paste0(step_name, ".rds"))
  rdata_path <- file.path(out_dir, paste0(step_name, ".RData"))
  saveRDS(obj, rds_path)
  env <- new.env(parent = emptyenv())
  env[[step_name]] <- obj
  save(list = step_name, envir = env, file = rdata_path)
  invisible(list(rds = rds_path, rdata = rdata_path))
}

# Prepare master panel, align spatial indices & regenerate verified nb_aligned.graph
prepare_master_data <- function(
    csv_path = "data/csv/all_cases_lagged_2015-2024.csv",
    shp_path = "data/rds/admin_shp.RDS",
    graph_out = "outputs/graphs/nb_aligned.graph",
    save_outputs = TRUE
) {
  dir.create(dirname(graph_out), recursive = TRUE, showWarnings = FALSE)
  dir.create("outputs/data", recursive = TRUE, showWarnings = FALSE)
  dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
  dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

  df <- read.csv(csv_path, stringsAsFactors = FALSE)
  shp_raw <- readRDS(shp_path)

  # Ensure canonical ordering: district_idx (1..10), then time_idx (1..120)
  df <- df |>
    dplyr::mutate(
      date = as.Date(date),
      year_idx = as.integer(year - min(year) + 1L),
      month_idx = as.integer(month),
      time_idx = as.integer(time_idx),
      district_idx = as.integer(district_idx),
      # Duplicate indices for multi-term INLA f() specifications
      district_idx2 = district_idx,
      time_idx2 = time_idx,
      month_idx2 = month_idx,
      year_idx2 = year_idx,
      st_idx = as.integer((district_idx - 1L) * max(time_idx) + time_idx),
      # Positive-signed forest loss (original forest_loss_pp is Forest(t) - Forest(t-1))
      mb_forest_loss_pos = -forest_loss_pp,
      mb_forest_loss_pos_z = as.numeric(scale(-forest_loss_pp)),
      # Standardized socio-urban & environmental additions if not already present
      mb_urban_growth_ha_z = as.numeric(scale(mb_urban_growth_ha)),
      indic_def_pressure_rel_z = as.numeric(scale(indic_def_pressure_rel)),
      indic_forest_integrity_z = as.numeric(scale(indic_forest_integrity)),
      indic_forest_disturbance_z = as.numeric(scale(indic_forest_disturbance)),
      indic_landscape_heterogeneity_z = as.numeric(scale(indic_landscape_heterogeneity)),
      # Clean binary IKN indicators (unstandardized for interpretable DiD IRR)
      is_ikn_num = as.integer(is_ikn_num),
      is_post_num = as.integer(is_post_num),
      ikn_post_interaction = as.integer(ikn_post_interaction),
      # Incidence per 100,000 population (using CSV table population directly)
      malaria_inc_100k = (malaria_cases / population) * 1e5,
      dengue_inc_100k = (dengue_cases / population) * 1e5,
      log_pop = log(population)
    ) |>
    dplyr::arrange(district_idx, time_idx)

  # Align shapefile row order strictly to district_idx (1..10)
  dist_lookup <- df |>
    dplyr::distinct(district_idx, idadmin2, admin2, district_name, nama_kab, is_ikn) |>
    dplyr::arrange(district_idx)

  shp_aligned <- shp_raw |>
    dplyr::left_join(
      dist_lookup |> dplyr::select(idadmin2, district_idx, is_ikn),
      by = "idadmin2"
    ) |>
    dplyr::arrange(district_idx)

  stopifnot(
    nrow(shp_aligned) == 10L,
    identical(shp_aligned$district_idx, 1:10),
    identical(shp_aligned$district_name, dist_lookup$district_name)
  )

  # Regenerate Queen contiguity graph strictly in district_idx order (1..10)
  old_s2 <- sf::sf_use_s2(FALSE)
  on.exit(sf::sf_use_s2(old_s2), add = TRUE)
  nb_aligned <- spdep::poly2nb(shp_aligned, queen = TRUE)
  spdep::nb2INLA(graph_out, nb_aligned)

  # Verify graph connectivity (1 connected component, no islands)
  comp <- spdep::n.comp.nb(nb_aligned)
  if (comp$nc != 1L) {
    warning("Spatial graph has ", comp$nc, " connected components.")
  }

  # Neighbor summary table for audit documentation
  nb_summary <- data.frame(
    district_idx = shp_aligned$district_idx,
    idadmin2 = shp_aligned$idadmin2,
    district_name = shp_aligned$district_name,
    is_ikn = shp_aligned$is_ikn,
    n_neighbors = spdep::card(nb_aligned),
    neighbors = sapply(nb_aligned, function(idx) {
      paste(shp_aligned$district_name[idx], collapse = ", ")
    }),
    stringsAsFactors = FALSE
  )

  # Domain-grouped candidate covariates (excluding corrupted Esri 2023; keeping cleaned TWI)
  covariate_domains <- list(
    climate_monthly = c(
      "precip", "temp", "tmax", "tmin", "dewpoint", "humidity",
      "lst_day", "lst_night", "lst_dtr",
      "PDSI", "soil", "aet", "pet", "vpd", "def", "srad",
      "ONI", "DMI"
    ),
    vegetation_wetness = c("ndvi", "evi", "ndwi", "tc_wetness"),
    topography = c("elev", "twi"),
    lulc_mapbiomas = c(
      "mb_pct_forest_formation", "mb_pct_mangrove", "mb_pct_pulpwood",
      "mb_pct_other_agriculture", "mb_pct_urban_area", "mb_pct_mining_pit",
      "mb_pct_aquaculture", "mb_pct_oilpalm", "mb_pct_rice_paddy",
      "mb_pct_peat_swamp_forest", "mb_forest_loss_pos",
      "mb_oilpalm_exp_pp", "mb_pulpwood_exp_pp", "mb_agric_exp_pp",
      "mb_urban_exp_pp", "mb_forest_edge_density_mha",
      "mb_forest_patch_density_per100ha", "mb_forest_mean_patch_area_ha",
      "mb_forest_mean_core_area_ha"
    ),
    lulc_tmf = c(
      "tmf_pct_undisturbed", "tmf_pct_degraded", "tmf_pct_deforested",
      "tmf_pct_regrowth", "tmf_pct_forest_broad", "tmf_degradation_ratio",
      "tmf_annual_def_pct", "tmf_cumul_def_pct",
      "frag_patch_density_mha", "frag_edge_density_mha",
      "frag_mean_patch_area_ha", "frag_lpi", "frag_aggregation_idx"
    ),
    socio_urban = c("pop_density", "hdi", "ntl_log1p"),
    ikn_policy = c("is_ikn_num", "is_post_num", "ikn_post_interaction")
  )

  master <- list(
    df = df,
    shp = shp_aligned,
    dist_lookup = dist_lookup,
    nb = nb_aligned,
    nb_summary = nb_summary,
    graph_path = normalizePath(graph_out, winslash = "/", mustWork = FALSE),
    graph_rel = graph_out,
    covariate_domains = covariate_domains,
    outcomes = c(malaria = "malaria_cases", dengue = "dengue_cases"),
    offset_col = "population",
    created_at = Sys.time()
  )

  if (save_outputs) {
    save_step_artifact(master, "master_panel")
  }
  master
}
