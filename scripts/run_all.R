# ==============================================================================
# scripts/run_all.R
# Master end-to-end runner for the East Kalimantan Malaria & Dengue R-INLA Book
# ==============================================================================

t0 <- Sys.time()
cat("=== Running Full R-INLA Pipeline (Steps 1-11) ===\n")
source("scripts/run_steps_01_05.R")
source("scripts/run_steps_06_09.R")
source("scripts/run_steps_10_11.R")
cat("\n=== Total Pipeline Elapsed Time:", round(difftime(Sys.time(), t0, units = "mins"), 2), "mins ===\n")
