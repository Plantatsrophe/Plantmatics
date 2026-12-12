if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# ==============================================================================
# Script: scripts/morphometrics/authority_weighting_utils.R
# Unified Empirical Bayes / Dawid-Skene Authority Weighting & Adaptive Anchor
# Facade (auto-sources bounded sibling modules in deterministic load order).
# ==============================================================================

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function") && file.exists("scripts/core/db_r_common_utils.R")) source("scripts/core/db_r_common_utils.R", local = .load_env)
.auth_dir <- if (exists(".resolve_self_dir", mode = "function")) .resolve_self_dir("scripts/morphometrics", "auth_concept_type_masks.R") else "scripts/morphometrics"

if (!exists("prune_collinear_dissection_scalars", mode = "function")) {
  for (.dl_p in unique(c("scripts/morphometrics/dissected_leaf_utils.R", file.path(.auth_dir, "dissected_leaf_utils.R")))) {
    if (!is.na(.dl_p) && nzchar(.dl_p) && file.exists(.dl_p)) {
      source(.dl_p, local = .load_env)
      break
    }
  }
}
if (!exists("plantmatics_par_lapply", mode = "function")) {
  for (.db_p in unique(c("scripts/core/db_utils.R", file.path(.auth_dir, "..", "core", "db_utils.R")))) {
    if (!is.na(.db_p) && nzchar(.db_p) && file.exists(.db_p)) {
      source(.db_p, local = .load_env)
      break
    }
  }
}
if (!exists("detect_species_adaptive_spatial_outliers", mode = "function")) {
  for (.so_p in unique(c("scripts/analysis/step07_spatial_outlier_utils.R", file.path(.auth_dir, "..", "analysis", "step07_spatial_outlier_utils.R")))) {
    if (!is.na(.so_p) && nzchar(.so_p) && file.exists(.so_p)) {
      source(.so_p, local = .load_env)
      break
    }
  }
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
    source(file.path(.auth_dir, .auth_mod), local = .load_env)
  }
  assign(".__PLANTMATICS_AUTH_WEIGHTING_LOADED__", TRUE, envir = .load_env)
}
