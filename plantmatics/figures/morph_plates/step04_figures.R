if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/morph_plates/step04_figures.R
# Step 04 Canonical 300-DPI PNG Figures (RRPP Allometry, GMM/Student-t, CDA,
# Institutional Batch Quarantine, Multi-Organ Intervals & Sibling Confusion):
#   1. fig04a_foliar_allometry_audit.png
#   2. fig04b_gmm_cda_morphometrics.png (via step04b_gmm_cda_panels.R)
#   3. fig04c_ecoregion_and_batch_audit.png
#   4. fig04d_sibling_complex_confusion_and_organ_blocks.png (via step04d_diagnostic_figures.R)
# ==============================================================================

for (.s04_mod in c("step04a_allometry_figures.R", "step04b_gmm_cda_panels.R", "step04c_batch_ecoregion_figures.R", "step04d_diagnostic_figures.R")) {
  for (.s04_p in c(file.path("plantmatics/figures/morph_plates", .s04_mod), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s04_mod))) {
    if (!is.na(.s04_p) && nzchar(.s04_p) && file.exists(.s04_p)) { source(.s04_p); break }
  }
}

render_step04_allometry_png <- function(sub_df, r2_size = 0.0, p_size = 1.0, r2_int = 0.0,
                                        output_path = "outputs/figures/fig04a_foliar_allometry_audit.png",
                                        p_int = 1.0, pairwise_df = NULL,
                                        r2_within = NA_real_, p_within = NA_real_,
                                        scale_tier = "verified_ruler", corrected = FALSE) {
  render_step04a_allometry_png(
    sub_df = sub_df, r2_size = r2_size, p_size = p_size, r2_int = r2_int,
    output_path = output_path, p_int = p_int, pairwise_df = pairwise_df,
    r2_within = r2_within, p_within = p_within, scale_tier = scale_tier, corrected = corrected
  )
}

render_step04_ecoregion_batch_png <- function(audit_df, eco_cda_res = NULL, gmm_res = NULL, figures_dir = "outputs/figures",
                                              manova_res = NULL, batch_csv = NULL, output_path = NULL) {
  render_step04c_batch_ecoregion_png(
    audit_df = audit_df, eco_cda_res = eco_cda_res, gmm_res = gmm_res, figures_dir = figures_dir,
    manova_res = manova_res, batch_csv = batch_csv, output_path = output_path
  )
}
