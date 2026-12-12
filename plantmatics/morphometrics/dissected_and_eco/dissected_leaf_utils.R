if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# ==============================================================================
# Module: plantmatics/morphometrics/dissected_and_eco/dissected_leaf_utils.R
# Facade for positional zone routing, harmonic calibration, MCD/ECT, cauline
# track aggregation, collinearity pruning, and O(N*P) trace Euclidean PERMANOVA.
# ==============================================================================

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R", local = .load_env)
.dissect_dir <- if (exists(".resolve_self_dir", mode = "function")) .resolve_self_dir("plantmatics/morphometrics/dissected_and_eco", "dissect_zone_and_harmonics.R") else "plantmatics/morphometrics/dissected_and_eco"
.common_r <- normalizePath(file.path(.dissect_dir, "..", "..", "core", "r_bridge", "db_r_common_utils.R"), mustWork = FALSE)
if (!exists("plantmatics_source_once", mode = "function") && file.exists(.common_r)) {
  source(.common_r, local = .load_env)
}
if (!exists(".__PLANTMATICS_DISSECTED_LEAF_LOADED__", envir = .load_env, inherits = FALSE) ||
    !exists("compute_cycle_ect_r", envir = .load_env, mode = "function", inherits = FALSE) ||
    !exists("compute_leaf_ect_features", envir = .load_env, mode = "function", inherits = FALSE) ||
    !exists("assign_leaf_zone_positional", envir = .load_env, mode = "function", inherits = FALSE)) {
  for (.d_mod in c(
    "dissect_zone_and_harmonics.R",
    "dissect_ontogeny_reaction_norm.R",
    "dissect_mcd_and_ect.R",
    "dissect_cauline_track.R",
    "dissect_scalars_permanova.R"
  )) {
    source(file.path(.dissect_dir, .d_mod), local = .load_env)
  }
  assign(".__PLANTMATICS_DISSECTED_LEAF_LOADED__", TRUE, envir = .load_env)
}
