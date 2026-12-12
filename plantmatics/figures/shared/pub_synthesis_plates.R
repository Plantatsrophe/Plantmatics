#!/usr/bin/env Rscript
# ==============================================================================
# Script: plantmatics/figures/shared/pub_synthesis_plates.R
# Step 07 synthesis plates facade delegating to `plantmatics/figures/synth_plates/step07_figures.R`
# and `plantmatics/figures/synth_plates/step07b_network_figures.R`. Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("fit_gmm_em_pure", mode = "function")) {
  if (exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/morphometrics/gmm_cda/step04_allometry_merger_utils.R", "fit_gmm_em_pure", local_env = environment())
  } else {
    for (.s04_p in c("plantmatics/morphometrics/gmm_cda/step04_allometry_merger_utils.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step04_allometry_merger_utils.R"))) {
      if (!is.na(.s04_p) && nzchar(.s04_p) && file.exists(.s04_p)) { source(.s04_p); break }
    }
  }
}

.ensure_step07_fig_modules <- function() {
  if (!exists("render_step07a_integrative_synthesis_png", mode = "function")) {
    if (exists("plantmatics_source_once", mode = "function")) {
      plantmatics_source_once("plantmatics/figures/shared/theme_plantmatics_pub.R", "save_packera_png_300", local_env = .GlobalEnv)
      plantmatics_source_once("plantmatics/figures/synth_plates/step07_figures.R", "render_step07a_integrative_synthesis_png", local_env = .GlobalEnv)
    } else {
      for (.f in c("plantmatics/figures/shared/theme_plantmatics_pub.R", "plantmatics/figures/synth_plates/step07_figures.R")) if (file.exists(.f)) source(.f)
    }
  }
}

generate_step07_pub_figures <- function(triage_df, out_fig_pdf = NULL) invisible("")

render_step07_synthesis_plate_png <- function(df, out_path, cda_summary = NULL, focal_taxon = "") {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  .ensure_step07_fig_modules()
  out_png <- if (!is.null(out_path) && nzchar(out_path)) normalize_png_path(out_path) else "outputs/figures/fig07a_integrative_taxonomic_synthesis.png"
  render_step07a_integrative_synthesis_png(df = df, out_plot_path = out_png, cda_summary = cda_summary, focal_taxon = focal_taxon)
}

render_step07_complex_discovery_png <- function(W, part_res, out_path, min_affinity = 0.03) {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  .ensure_step07_fig_modules()
  out_png <- if (!is.null(out_path) && nzchar(out_path)) normalize_png_path(out_path) else "outputs/figures/fig07b_taxon_complex_delimitation_network.png"
  cdf_in <- if (is.list(part_res) && !is.null(part_res$complexes_df)) part_res$complexes_df else as.data.frame(part_res, stringsAsFactors = FALSE)
  render_step07b_complex_network_png(complexes_df = cdf_in, affinity_mat = W, out_complex_path = out_png, min_affinity = min_affinity)
}
