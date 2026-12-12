if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step05_figures.R
# Step 05 Canonical 300-DPI PNG Figures (Spatial Block-CV RF, PCA-env Niche,
# Circular Hopkins Phenology, Equal-Area SDMs & Geochemistry/Substrate Niche):
#   1. fig05a_ecological_niche_and_rf_importance.png
#   2. fig05b_hopkins_circular_phenology.png
#   3. fig05c_sdm_suitability_and_distribution_map.png (via step05_sdm_figures.R)
#   4. fig05d_geochemistry_lithology_and_substrate_niche.png (via step05d_substrate_figures.R)
# ==============================================================================

for (.s05_hlp in c("step05a_overlap_polar_utils.R", "step05a_niche_figures.R", "step05b_phenology_figures.R", "step05c_boyce_inset_utils.R")) {
  for (.cand_h in c(file.path("plantmatics/figures/eco_geno_plates", .s05_hlp), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s05_hlp))) {
    if (!is.na(.cand_h) && nzchar(.cand_h) && file.exists(.cand_h)) { source(.cand_h); break }
  }
}

.classify_env_domain <- function(var_names) {
  vapply(as.character(var_names), function(v) {
    vl <- tolower(v)
    if (grepl("^bio[0-9]+|temp|precip|clim|summer_moisture|maritime_continentality", vl)) return("Climatic (CHELSA / WorldClim)")
    if (grepl("wetland_seepage|nwi_wetland|nwpl_|hydric|seepage", vl)) return("Hydro-Edaphic (NWI/TWI)")
    if (grepl("elev|slope|aspect|tpi|tri|hli|twi|topo|dem", vl)) return("Topographic (3DEP)")
    "Fine-Scale Edaphic & Lithic"
  }, character(1), USE.NAMES = FALSE)
}

.step05_fig_bool01 <- function(x, n) {
  if (exists("coerce_bool_vec_r", mode = "function")) return(coerce_bool_vec_r(x, n = n))
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (length(x) != n) x <- rep_len(x, n)
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & x != 0)
  tolower(trimws(as.character(x))) %in% c("true", "1", "t", "yes")
}

.is_micro_scale_axis <- function(vn) {
  grepl("^(lithic_outcrop_index|wetland_seepage_index|fine_soil_|fine_bedrock_|fine_cfvo|topo_)", as.character(vn)[1L])
}

.is_inbound_reassigned_05 <- function(d) {
  n_d <- if (is.data.frame(d)) nrow(d) else 0L
  if (n_d == 0L) return(logical(0))
  m1 <- if ("is_reassigned_inbound" %in% names(d)) .step05_fig_bool01(d$is_reassigned_inbound, n_d) else rep(FALSE, n_d)
  m2 <- if ("determiner_tier" %in% names(d)) !is.na(d$determiner_tier) & trimws(as.character(d$determiner_tier)) == "Reassigned_Passive" else rep(FALSE, n_d)
  m1 | m2
}

render_step05a_ecological_niche_png <- function(
  df, srf_res = NULL, niche_res = NULL,
  out_plot_path = "outputs/figures/fig05a_ecological_niche_and_rf_importance.png",
  render_fig05d = TRUE
) {
  render_step05a_niche_plate_png(
    df = df, srf_res = srf_res, niche_res = niche_res,
    out_plot_path = out_plot_path, render_fig05d = render_fig05d
  )
}

render_step05b_hopkins_phenology_png <- function(
  df, baseline_info = NULL, out_pheno_path = "outputs/figures/fig05b_hopkins_circular_phenology.png",
  pheno_summary = NULL, bimod_info = NULL
) {
  render_step05b_phenology_plate_png(
    df = df, baseline_info = baseline_info, out_pheno_path = out_pheno_path,
    pheno_summary = pheno_summary, bimod_info = bimod_info
  )
}

if (!exists("render_step05c_sdm_suitability_png", mode = "function") || !exists("render_step05d_substrate_niche_png", mode = "function")) {
  for (.s05_sub in c("step05_ecotype_sdm_fig_utils.R", "step05_sdm_figures.R", "step05d_substrate_figures.R")) {
    for (.cand_p in c(file.path("plantmatics/figures/eco_geno_plates", .s05_sub), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s05_sub))) {
      if (!is.na(.cand_p) && nzchar(.cand_p) && file.exists(.cand_p)) { source(.cand_p); break }
    }
  }
}
