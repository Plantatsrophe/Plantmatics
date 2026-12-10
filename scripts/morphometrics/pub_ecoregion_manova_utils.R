if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# ==============================================================================
# Script: scripts/morphometrics/pub_ecoregion_manova_utils.R
# Facade for EPA Level III Ecoregion spatial lookup, Track 2 supervised CDA,
# weighted MANOVA/Hotelling T^2 audits, and Fig 04c plotting delegation.
# ==============================================================================

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function") && file.exists("scripts/core/db_r_common_utils.R")) source("scripts/core/db_r_common_utils.R", local = .load_env)
if (!exists(".__PLANTMATICS_ECO_MANOVA_LOADED__", envir = .load_env, inherits = FALSE) ||
    !exists("run_multivariate_manova_audit", envir = .load_env, mode = "function")) {
  .eco_manova_dir <- if (exists(".resolve_self_dir", mode = "function")) .resolve_self_dir("scripts/morphometrics", "ecoregion_epa_spatial.R") else "scripts/morphometrics"
  for (.em_mod in c(
    "ecoregion_epa_spatial.R",
    "ecoregion_supervised_cda.R",
    "ecoregion_manova_stats.R",
    "ecoregion_manova_plot.R"
  )) {
    source(file.path(.eco_manova_dir, .em_mod), local = .load_env)
  }
  assign(".__PLANTMATICS_ECO_MANOVA_LOADED__", TRUE, envir = .load_env)
}
