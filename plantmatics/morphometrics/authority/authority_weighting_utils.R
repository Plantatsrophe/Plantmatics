if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# ==============================================================================
# Script: plantmatics/morphometrics/authority/authority_weighting_utils.R
# Unified Empirical Bayes / Dawid-Skene Authority Weighting & Adaptive Anchor
# Facade (auto-sources bounded sibling modules in deterministic load order).
# ==============================================================================

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R", local = .load_env)
.auth_dir <- if (exists(".resolve_self_dir", mode = "function")) .resolve_self_dir("plantmatics/morphometrics/authority", "auth_concept_type_masks.R") else "plantmatics/morphometrics/authority"
if (!exists("pm_source", mode = "function")) {
  for (.pm_p in unique(c("plantmatics/core/r_bridge/pm_source.R", file.path(.auth_dir, "..", "..", "core", "r_bridge", "pm_source.R")))) {
    if (!is.na(.pm_p) && nzchar(.pm_p) && file.exists(.pm_p)) { source(.pm_p, local = .load_env); break }
  }
}

if (!exists("prune_collinear_dissection_scalars", mode = "function")) {
  if (exists("pm_source", mode = "function")) pm_source("dissected_leaf_utils.R", self_dirs = .auth_dir, local_env = .load_env)
}
if (!exists("plantmatics_par_lapply", mode = "function")) {
  if (exists("pm_source", mode = "function")) pm_source("db_utils.R", self_dirs = .auth_dir, local_env = .load_env)
}
if (!exists("detect_species_adaptive_spatial_outliers", mode = "function")) {
  if (exists("pm_source", mode = "function")) pm_source("step07_spatial_outlier_utils.R", self_dirs = .auth_dir, local_env = .load_env, optional = TRUE)
}

if (!exists(".__PLANTMATICS_AUTH_WEIGHTING_LOADED__", envir = .load_env, inherits = FALSE) ||
    !exists(".compute_oof_cda_and_self_ellipsoid", envir = .load_env, mode = "function")) {
  for (.auth_mod in c(
    "auth_concept_type_masks.R",
    "step04_student_t_weights_utils.R",
    "step04_conformal_osr_utils.R",
    "step04_size_subspace_utils.R",
    "auth_subspace_mcd_cov.R",
    "auth_anchor_pool_helpers.R",
    "auth_adaptive_anchors.R",
    "auth_deme_ledoit_cov.R",
    "auth_shrinkage_cda.R",
    "auth_eb_likelihoods.R",
    "auth_eb_weights_helpers.R",
    "auth_eb_weights.R",
    "auth_gmm_mclust_fit.R",
    "auth_type_basionym_utils.R",
    "auth_type_shared_subspace.R",
    "auth_type_morph_control.R",
    "auth_osr_metrics.R",
    "auth_misid_capture_utils.R",
    "auth_oof_cda_audit.R"
  )) {
    .cand_m <- file.path(.auth_dir, .auth_mod)
    if (file.exists(.cand_m)) source(.cand_m, local = .load_env) else if (exists("pm_source", mode = "function")) pm_source(.auth_mod, self_dirs = .auth_dir, local_env = .load_env)
  }
  assign(".__PLANTMATICS_AUTH_WEIGHTING_LOADED__", TRUE, envir = .load_env)
}
