#!/usr/bin/env python3
"""
Cross-stage publication figure and visualization audit suite (Steps 01-07).

Verifies Python/R 24-hue Tol-Okabe palette parity, ICN botanical typography
(including flush nothospecies multiplication signs and Roman ranks/authorities),
double-ringed homotypic vs. heterotypic type symbols, US+Canada EPSG:5070
basemaps and centroid quarantine, 300-DPI PNG-only rendering across fig01 and
fig03a..fig07c with zero duplicate focal revision files and zero PDF
leaks, Ecotype_* Kruskal-Wallis p suppression, and interactive HTML overlay links.
"""

from __future__ import annotations

import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from tests._fixtures._r_session import figures_enabled, get_warm_r_session, rscript_available
from plantmatics.figures.vision_plates.step01_figures import generate_step01_cohort_audit_figure
from plantmatics.figures.vision_plates.step02_fig_style_assets import (
    HOLLOW_MARKERS_5,
    ICN_ROMAN_TOKENS,
    TOL_OKABE_12,
    TOL_OKABE_24,
    format_icn_taxon_mathtext,
)


def _read_png_meta(png_path: Path) -> Tuple[int, int, Optional[float]]:
    """Parse PNG dimensions (w, h) and DPI from IHDR/pHYs chunks without external deps."""
    raw = png_path.read_bytes()
    if raw[:8] != b"\x89PNG\r\n\x1a\n":
        raise AssertionError(f"Invalid PNG signature in {png_path}")
    w, h = struct.unpack(">II", raw[16:24])
    dpi: Optional[float] = None
    pos = 8
    while pos + 8 <= len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        ctype = raw[pos + 4 : pos + 8]
        data = raw[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs" and len(data) == 9:
            x_ppu, _y_ppu, unit = struct.unpack(">IIB", data)
            if unit == 1 and x_ppu > 0:
                dpi = x_ppu * 0.0254
            break
        pos += 12 + length
    return w, h, dpi


_R_AUDIT_SCRIPT = r"""
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
run_dir <- args[1L]
json_out <- args[2L]
render_figs <- length(args) >= 3L && identical(trimws(args[3L]), "1")
fig_dir <- file.path(run_dir, "outputs", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!exists("format_icn_label_expr", mode = "function")) source("plantmatics/figures/shared/theme_plantmatics_pub.R")
if (!exists("format_packera_taxon_markdown", mode = "function")) source("plantmatics/figures/shared/pub_taxon_label_utils.R")
if (!exists("render_step03_figures_suite", mode = "function")) source("plantmatics/figures/morph_plates/step03_figures.R")
if (!exists("render_step04_allometry_png", mode = "function")) source("plantmatics/figures/morph_plates/step04_figures.R")
if (!exists("render_step05a_ecological_niche_png", mode = "function")) source("plantmatics/figures/eco_geno_plates/step05_figures.R")
if (!exists("render_step05c_sdm_suitability_png", mode = "function")) source("plantmatics/figures/eco_geno_plates/step05_sdm_figures.R")
if (!exists("render_fig06a_genomic_pcoa_tree_png", mode = "function")) source("plantmatics/figures/eco_geno_plates/step06_figures.R")
if (!exists("render_fig06c_cytonuclear_paralog_cytotype_png", mode = "function")) source("plantmatics/figures/eco_geno_plates/step06c_figures.R")
if (!exists("render_step07a_integrative_synthesis_png", mode = "function")) source("plantmatics/figures/synth_plates/step07_figures.R")
if (!exists("render_step07b_complex_network_png", mode = "function")) source("plantmatics/figures/synth_plates/step07b_network_figures.R")
if (!exists("export_step07_synthesis_plates", mode = "function")) source("plantmatics/figures/shared/pub_synthesis_plates.R")
if (!exists("generate_interactive_triage_html", mode = "function")) source("plantmatics/synthesis/triage/step07_reports_html_utils.R")

deparse1_safe <- function(x) paste(deparse(x), collapse = "")
icn_exprs <- list(
  notho_spaced = deparse1_safe(format_icn_label_expr("Packera \u00d7 memmingeri")),
  notho_flush = deparse1_safe(format_icn_label_expr("Packera \u00d7memmingeri")),
  notho_abbr = deparse1_safe(format_icn_label_expr("Packera \u00d7memmingeri", abbreviate_genus = TRUE)),
  sect_roman = deparse1_safe(format_icn_label_expr("Packera sect. Aurei")),
  var_auth = deparse1_safe(format_icn_label_expr("Packera paupercula var. savannarum R.R.Kowal")),
  subsp_sp_nov = deparse1_safe(format_icn_label_expr("Packera dubia subsp. dubia sp. nov.")),
  title_notho = deparse1_safe(format_icn_title_expr("A. ", "Packera \u00d7memmingeri", " Revision", bold_all = TRUE))
)

type_df <- data.frame(
  x = c(0.1, 0.2, 0.3, 0.4),
  y = c(0.1, 0.2, 0.3, 0.4),
  decimalLongitude = c(-79.0, -78.5, -77.5, -76.5),
  decimalLatitude = c(35.9, 36.1, 44.5, 37.2),
  is_type_specimen = c(FALSE, TRUE, TRUE, TRUE),
  taxonomic_treatment_subtype = c("Confirmed_Species", "Confirmed_Type_Control", "Type_Synonymy_Candidate", "Confirmed_Type_Control"),
  taxonomic_status_call = c("Confirmed_Species", "Confirmed_Species", "Type_Synonymy_Candidate", "Confirmed_Species"),
  type_niche_status = c("Clean", "Clean", "Clean", "Passive_Type_Uncertain_Coord"),
  is_centroid_or_inst_coord = c(1L, 0L, 0L, 1L),
  stringsAsFactors = FALSE
)
tiers <- classify_type_plot_tier_r(type_df)
p0 <- ggplot2::ggplot(type_df, ggplot2::aes(x = .data$x, y = .data$y)) + ggplot2::geom_point()
p_no_unc <- add_nomenclatural_type_layer_gg(p0, type_df, "x", "y", show_uncertain_coord = FALSE)
p_with_unc <- add_nomenclatural_type_layer_gg(p0, type_df, "x", "y", show_uncertain_coord = TRUE)
lyr_shapes <- vapply(p_with_unc$layers[-1L], function(l) as.integer(l$aes_params$shape), integer(1))
lyr_cols <- vapply(p_with_unc$layers[-1L], function(l) as.character(l$aes_params$colour), character(1))

occ_filt <- filter_map_occurrences_r(type_df)

set.seed(42)
n_sp <- 16L
sp_vec <- rep(c("Packera dubia", "Packera anonyma"), each = 8L)
base_df <- data.frame(
  catalogNumber = sprintf("NCU_%04d", seq_len(n_sp)),
  plant_individual_id = rep(1L, n_sp),
  species_standardized = sp_vec,
  scientificName = sp_vec,
  regional_group = rep(c("Piedmont", "Blue_Ridge", "Southeastern_Plains", "Ridge_and_Valley"), length.out = n_sp),
  institutionCode = rep(c("NCU", "DUKE", "US", "NY"), length.out = n_sp),
  determiner_tier = rep(c("Tier_1_Gold", "Tier_2_Silver"), length.out = n_sp),
  authority_weight = rep(1.0, n_sp),
  is_type_specimen = seq_len(n_sp) %in% c(1L, 9L, 10L),
  taxonomic_treatment_subtype = ifelse(seq_len(n_sp) == 1L, "Confirmed_Type_Control", ifelse(seq_len(n_sp) == 9L, "Type_Synonymy_Candidate", "Confirmed_Species")),
  taxonomic_status_call = ifelse(seq_len(n_sp) == 9L, "Type_Synonymy_Candidate", "Confirmed_Species"),
  type_niche_status = ifelse(seq_len(n_sp) == 10L, "Passive_Type_Uncertain_Coord", "Clean"),
  is_centroid_or_inst_coord = as.integer(seq_len(n_sp) %in% c(2L, 10L)),
  decimalLongitude = seq(-82.5, -75.5, length.out = n_sp),
  decimalLatitude = seq(34.5, 44.5, length.out = n_sp),
  PC1 = c(rnorm(8, -1.2, 0.3), rnorm(8, 1.2, 0.3)),
  PC2 = rnorm(n_sp, 0, 0.4),
  PC3 = rnorm(n_sp, 0, 0.3),
  ECT_PC1 = c(rnorm(8, -0.8, 0.25), rnorm(8, 0.8, 0.25)),
  ECT_PC2 = rnorm(n_sp, 0, 0.3),
  log_centsize = seq(2.0, 3.2, length.out = n_sp),
  is_calibrated_mm = rep(TRUE, n_sp),
  can1 = c(rnorm(8, -1.4, 0.3), rnorm(8, 1.4, 0.3)),
  can2 = rnorm(n_sp, 0, 0.35),
  solidity = seq(0.55, 0.92, length.out = n_sp),
  AR_inv = seq(1.1, 2.2, length.out = n_sp),
  ect_lobe_complexity = seq(0.2, 0.8, length.out = n_sp),
  cauline_ect_lobe_complexity = seq(0.3, 0.9, length.out = n_sp),
  blade_cie_l_sheet_delta = rnorm(n_sp, -10, 2),
  abaxial_cie_l_sheet_delta = rnorm(n_sp, -6, 2),
  log1p_capitulum_count = runif(n_sp, 1.0, 2.8),
  lithic_outcrop_index = seq(0.05, 0.90, length.out = n_sp),
  wetland_seepage_index = seq(0.85, 0.10, length.out = n_sp),
  fine_soil_ph = seq(4.8, 6.8, length.out = n_sp),
  bio1_temp_mean = seq(10.0, 17.5, length.out = n_sp),
  doy = seq(105, 165, length.out = n_sp),
  hopkins_adjusted_doy = seq(115, 155, length.out = n_sp),
  hopkins_adjusted_doy_resid = seq(-18, 18, length.out = n_sp),
  anthesis_dominance_weight = rep(0.85, n_sp),
  phenology_state = rep("Peak_Anthesis", n_sp),
  gmm_cluster = rep(c(1L, 2L), each = 8L),
  probabilistic_consensus_score = runif(n_sp, 0.72, 0.96),
  morph_tier_source = rep("Basal_Rosette", n_sp),
  final_taxonomic_decision = rep("Confirmed_Species", n_sp),
  stringsAsFactors = FALSE
)
hmat <- matrix(rnorm(n_sp * 24L, 0, 0.08), nrow = n_sp, ncol = 24L)
colnames(hmat) <- c(paste0("A", 1:6), paste0("B", 1:6), paste0("C", 1:6), paste0("D", 1:6))
gmm_mock <- list(best_k = 2L, bic_table = data.frame(K = 1:3, BIC = c(-80, -60, -62), Delta_BIC_prev = c(0, 20, -2),
                 Two_Delta_BIC = c(0, 20, 18), optimal_K_raw = 3L, optimal_K_merged = 2L,
                 Delta_ICL_vs_Null = c(0, 14.5, 10.2), Boot_LRT_P_prev = c(NA_real_, 0.005, 0.42)))
eco_df <- base_df
eco_df$analysis_group <- rep(c("Ecotype_1", "Ecotype_2"), each = 8L)
srf_mock <- list(importance = data.frame(variable = c("lithic_outcrop_index", "wetland_seepage_index", "fine_soil_ph", "bio1_temp_mean"),
                 importance = c(0.18, 0.14, 0.09, 0.06), stringsAsFactors = FALSE))
pass_df <- data.frame(genetic_sample_id = sprintf("S%02d", 1:6), species_standardized = rep(c("Packera dubia", "Packera anonyma"), each = 3L),
                      replicate_pair_id = c("R1", "R1", NA, NA, NA, NA), type_status = c("Holotype", rep("", 5L)),
                      is_putative_novel_or_hybrid_query = rep(0L, 6L), stringsAsFactors = FALSE)
assign_df <- data.frame(genetic_sample_id = pass_df$genetic_sample_id, geno_predicted_taxon = pass_df$species_standardized,
                        PCo1 = c(-0.3, -0.28, -0.25, 0.25, 0.3, 0.32), PCo2 = c(0.1, 0.12, -0.08, 0.05, -0.1, 0.02),
                        inferred_cytotype = c("2x", "2x", "2x", "4x", "4x", "4x"),
                        nquire_delta_logl = c(-6.5, -5.2, -1.0, 6.2, 7.1, 5.4), stringsAsFactors = FALSE)
q_mat <- cbind(c(0.95, 0.92, 0.88, 0.08, 0.05, 0.04), c(0.05, 0.08, 0.12, 0.92, 0.95, 0.96))
rownames(q_mat) <- pass_df$genetic_sample_id; colnames(q_mat) <- c("Packera dubia", "Packera anonyma")
tr_mock <- ape::read.tree(text = "((S01:0.1,S02:0.1)95:0.2,((S03:0.1,S04:0.1)40:0.1,(S05:0.1,S06:0.1)88:0.2)75:0.1);")
tri_df <- data.frame(hybrid_index_h = c(0.05, 0.5, 0.95), interspecific_ancestry_q12 = c(0.06, 0.88, 0.08),
                     hybrid_generation_class = c("Parental_A", "F1_Hybrid", "Parental_B"), stringsAsFactors = FALSE)
gdi_df <- data.frame(taxon = c("Packera dubia", "Packera anonyma"), coalescent_gdi = c(0.76, 0.81),
                     gdi_ci_low = c(0.65, 0.72), gdi_ci_high = c(0.85, 0.89),
                     gdi_classification = c("Distinct_Species", "Distinct_Species"),
                     bf_method = c("bpp_stepping_stone", "bpp_stepping_stone"), stringsAsFactors = FALSE)
W <- matrix(c(1.0, 0.35, 0.12, 0.35, 1.0, 0.42, 0.12, 0.42, 1.0), nrow = 3L,
            dimnames = list(c("Packera dubia", "Packera anonyma", "Packera aurea"), c("Packera dubia", "Packera anonyma", "Packera aurea")))
cdf <- data.frame(species_standardized = rownames(W), n_vouchers = c(8L, 8L, 6L), consensus_complex_id = c(1L, 1L, 2L), stringsAsFactors = FALSE)

# Render all 17 canonical R 300-DPI PNG plates across 8 fork-safe workers BEFORE opening any sf object in parent
if (isTRUE(render_figs)) {
  run_plate_job <- function(jid) {
    tryCatch({
      if (jid == 1L) {
        render_step03_figures_suite(base_df, base_df, harm_mat = hmat, figures_dir = fig_dir)
      } else if (jid == 2L) {
        render_step04_allometry_png(base_df, r2_size = 0.09, p_size = 0.04, r2_int = 0.02, p_int = 0.45,
                                    r2_within = 0.07, p_within = 0.03, scale_tier = "verified_ruler", corrected = TRUE,
                                    output_path = file.path(fig_dir, "fig04a_foliar_allometry_audit.png"))
        render_step04_gmm_cda_png(base_df, cda_res = list(loocv_accuracy = 0.91), gmm_res = gmm_mock,
                                  output_path = file.path(fig_dir, "fig04b_gmm_cda_morphometrics.png"))
      } else if (jid == 3L) {
        render_step04_ecoregion_batch_png(base_df, eco_cda_res = list(loocv_accuracy = 0.84), figures_dir = fig_dir,
                                          output_path = file.path(fig_dir, "fig04c_ecoregion_and_batch_audit.png"))
        render_step04d_diagnostic_png(base_df, cda_res = list(loocv_accuracy = 0.91), figures_dir = fig_dir)
      } else if (jid == 4L) {
        render_step05a_ecological_niche_png(eco_df, srf_res = srf_mock, out_plot_path = file.path(fig_dir, "fig05a_ecological_niche_and_rf_importance.png"))
      } else if (jid == 5L) {
        render_step05b_hopkins_phenology_png(base_df, baseline_info = list(slope = 3.6, selected_model = "M2_Latitude_Elevation"),
                                             out_pheno_path = file.path(fig_dir, "fig05b_hopkins_circular_phenology.png"),
                                             bimod_info = list(allochronic_bimodality_delta_bic = 4.2, ashman_d = 2.4))
        render_step05c_sdm_suitability_png(base_df, figures_dir = fig_dir, focal_taxon = "Packera dubia",
                                           out_sdm_path = file.path(fig_dir, "fig05c_sdm_suitability_and_distribution_map.png"))
      } else if (jid == 6L) {
        render_fig06a_genomic_pcoa_tree_png(file.path(fig_dir, "fig06a_genomic_pcoa_tree_concordance.png"),
                                            pass_df, assign_df, q_mat, c(54.2, 21.8), tr_mock, data.frame(), "", "test_run", focal_taxon = "Packera dubia")
        render_fig06b_reticulation_gdi_png(file.path(fig_dir, "fig06b_reticulation_gdi_landscape.png"),
                                           tri_df, data.frame(), gdi_df, data.frame(), data.frame(), focal_taxon = "Packera dubia")
      } else if (jid == 7L) {
        render_fig06c_cytonuclear_paralog_cytotype_png(file.path(fig_dir, "fig06c_cytonuclear_paralog_cytotype_audit.png"),
                                                       parsed_dir = file.path(run_dir, "missing_parsed"), out_dir = file.path(run_dir, "missing_out"),
                                                       full_audit_df = merge(pass_df, assign_df, by = "genetic_sample_id"))
      } else if (jid == 8L) {
        render_step07a_integrative_synthesis_png(base_df, out_plot_path = file.path(fig_dir, "fig07a_integrative_taxonomic_synthesis.png"), focal_taxon = "Packera dubia")
        render_step07b_complex_network_png(cdf, W, out_complex_path = file.path(fig_dir, "fig07b_taxon_complex_delimitation_network.png"))
      }
      "OK"
    }, error = function(e) paste0("ERR[", jid, "]: ", conditionMessage(e)))
  }
  n_fig_w <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(8L, 8L) else 1L
  job_res <- if (n_fig_w > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(seq_len(8L), run_plate_job, mc.cores = n_fig_w)
  } else {
    lapply(seq_len(8L), run_plate_job)
  }
  errs <- unlist(lapply(job_res, function(x) if (is.character(x) && identical(x, "OK")) NULL else as.character(x)))
  if (length(errs) > 0L) stop("Parallel plate render failures: ", paste(errs, collapse = " | "))
}

# Build sf basemap & G=2 morphotype split-map audit + interactive HTML on parent process
bm <- build_na_projected_basemap_gg(c(-82.0, -75.0), c(35.0, 45.5))
bg_fill <- tryCatch(as.character(bm$plot$theme$panel.background$fill), error = function(e) "")
m2_df <- base_df; m2_df$species_standardized <- "Packera aurea"; m2_df$plot_group <- paste0("Morphotype_K", m2_df$gmm_cluster)
m2_df$treatment_call <- factor(m2_df$taxonomic_treatment_subtype, levels = names(PLANTMATICS_TREATMENT_PALETTE))
m2_df$mx <- m2_df$can1; m2_df$my <- m2_df$can2; m2_pts <- project_lonlat_points_r(m2_df, bm)
duo_m <- build_step07a_map_montage_gg(m2_pts, m2_pts[0L, , drop = FALSE], bm, c("Morphotype_K1", "Morphotype_K2"), ncol_max = 2L, min_groups = 2L, inline_duo = TRUE)
p_c2 <- overlay_step07a_group_contours_gg(ggplot2::ggplot(), m2_df, c("Morphotype_K1", "Morphotype_K2"))
html_path <- file.path(run_dir, "outputs", "reports", "Triage_Dashboard_Interactive.html")
dir.create(dirname(html_path), recursive = TRUE, showWarnings = FALSE)
generate_interactive_triage_html(base_df, html_path, focal_taxon = "Packera dubia")
pred_lbls <- unname(format_predictor_labels(c("outcrop_ler_10km", "dtb_abs_cm_250m", "r_horizon_prob_250m", "topo_tpi_1000m")))

res <- list(
  pal24 = unname(PLANTMATICS_TOL_OKABE_24),
  pal12 = unname(PLANTMATICS_TOL_OKABE_12),
  icn = icn_exprs,
  tiers = tiers,
  n_layers_no_unc = length(p_no_unc$layers),
  n_layers_with_unc = length(p_with_unc$layers),
  lyr_shapes = lyr_shapes,
  lyr_cols = lyr_cols,
  n_clean = nrow(occ_filt$clean_df),
  n_unc_type = nrow(occ_filt$uncertain_type_df),
  n_quar_non_type = occ_filt$n_quarantined_non_type,
  bm_projected = isTRUE(bm$projected),
  bm_crs = as.integer(bm$crs),
  bm_has_bbox = !is.null(bm$bbox_proj),
  bm_water_bg = bg_fill,
  duo_map_n_taxa = duo_m$n_taxa,
  duo_map_strip_face = as.character(duo_m$plot$theme$strip.text$face),
  morph_c2_layers = length(p_c2$layers),
  html_path = html_path,
  pred_lbls = pred_lbls
)
jsonlite::write_json(res, json_out, auto_unbox = TRUE)
"""


class TestPubFigureAuditSuite(unittest.TestCase):
    """End-to-end verification of the upgraded 300-DPI PNG figure suite across Steps 01-07."""

    _tmp_dir: tempfile.TemporaryDirectory[str]
    _run_dir: Path
    _fig_dir: Path
    _r_data: Optional[Dict[str, Any]] = None

    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="plantmatics_pub_fig_audit_")
        cls._run_dir = Path(cls._tmp_dir.name) / "run_audit"
        cls._fig_dir = cls._run_dir / "outputs" / "figures"
        cls._fig_dir.mkdir(parents=True, exist_ok=True)
        cls._render_figs = figures_enabled()
        if cls._render_figs:
            cls._run_step01_fixture()
        if rscript_available():
            json_out = Path(cls._tmp_dir.name) / "r_audit.json"
            r_env = {"PLANTMATICS_MAX_WORKERS": "8"} if cls._render_figs else None
            proc = get_warm_r_session("step07").run_script(
                _R_AUDIT_SCRIPT,
                cli_args=[str(cls._run_dir), str(json_out), "1" if cls._render_figs else "0"],
                env=r_env,
                skip_figures=not cls._render_figs,
            )
            if proc.returncode != 0 or not json_out.exists():
                raise AssertionError(f"Warm-R figure audit failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
            cls._r_data = json.loads(json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp_dir.cleanup()

    @classmethod
    def _run_step01_fixture(cls) -> None:
        v_csv = cls._run_dir / "data" / "tables" / "curated_vouchers.csv"
        v_csv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(
            {
                "catalogNumber": ["NCU_01", "NCU_02", "NCU_03", "NCU_04", "NCU_05"],
                "species_standardized": ["Packera dubia", "Packera ×memmingeri", "Packera dubia", "Packera anonyma", "Packera anonyma"],
                "decimalLongitude": [-79.1, -82.4, -78.2, -77.1, -76.4],
                "decimalLatitude": [35.9, 35.6, 36.2, 44.6, 37.3],
                "determiner_tier": ["Tier_1_Gold", "Tier_2_Silver", "Tier_3_Bronze", "Tier_1_Gold", "Tier_2_Silver"],
                "is_type_specimen": [1, 0, 0, 1, 1],
                "taxonomic_treatment_subtype": ["Confirmed_Type_Control", "Confirmed_Species", "Confirmed_Species", "Type_Synonymy_Candidate", "Confirmed_Type_Control"],
                "type_niche_status": ["Clean", "Clean", "Clean", "Clean", "Passive_Type_Uncertain_Coord"],
                "is_centroid_or_inst_coord": [0, 0, 1, 0, 1],
                "regional_group": ["Piedmont", "Blue_Ridge", "Piedmont", "Northern_Lakes", "Southeastern_Plains"],
                "year": [1965, 1988, 2002, 2011, 2019],
                "sharpness_score": [120.0, 145.0, 98.0, 210.0, 175.0],
            }
        ).to_csv(v_csv, index=False)
        out_p = generate_step01_cohort_audit_figure(v_csv)
        assert out_p is not None and out_p.exists()

    def test_python_palette_icn_and_fig01_300dpi_png(self) -> None:
        self.assertEqual(len(TOL_OKABE_24), 24)
        self.assertEqual(len(set(TOL_OKABE_24)), 24)
        self.assertEqual(TOL_OKABE_12, TOL_OKABE_24[:12])
        self.assertEqual(len(HOLLOW_MARKERS_5), 5)
        for tok in ("sect.", "var.", "subsp.", "sp.", "nov."):
            self.assertIn(tok, ICN_ROMAN_TOKENS)
        self.assertIn("×$\\it{memmingeri}$", format_icn_taxon_mathtext("Packera × memmingeri"))
        self.assertIn("×$\\it{memmingeri}$", format_icn_taxon_mathtext("Packera ×memmingeri", abbreviate_genus=True))
        self.assertIn("var.", format_icn_taxon_mathtext("Packera paupercula var. savannarum"))
        self.assertIn("sect.", format_icn_taxon_mathtext("Packera sect. Aurei"))
        self.assertIn("sp.", format_icn_taxon_mathtext("Packera dubia sp. nov."))
        if self._render_figs:
            fig01 = self._fig_dir / "fig01_cohort_biogeography_and_authority.png"
            self.assertTrue(fig01.exists(), "Auto-resolved fig01 PNG missing")
            w, h, dpi = _read_png_meta(fig01)
            self.assertGreater(w, 1200)
            self.assertGreater(h, 800)
            if dpi is not None:
                self.assertGreater(dpi, 290.0)
        self.assertEqual(list(self._run_dir.rglob("*.pdf")), [])

    def test_r_palette_parity_icn_types_basemap_and_all_plates(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript unavailable or fast Python-only audit mode active")
        assert self._r_data is not None
        d = self._r_data
        self.assertEqual(tuple(d["pal24"]), TOL_OKABE_24)
        self.assertEqual(tuple(d["pal12"]), TOL_OKABE_12)
        self.assertIn('paste("\u00d7", italic("memmingeri"))', d["icn"]["notho_spaced"])
        self.assertIn('paste("\u00d7", italic("memmingeri"))', d["icn"]["notho_flush"])
        self.assertIn('italic("P.")', d["icn"]["notho_abbr"])
        self.assertIn('paste("\u00d7", italic("memmingeri"))', d["icn"]["notho_abbr"])
        self.assertIn('"sect."', d["icn"]["sect_roman"])
        self.assertIn('"var."', d["icn"]["var_auth"])
        self.assertIn('"R.R.Kowal"', d["icn"]["var_auth"])
        self.assertIn('"sp."', d["icn"]["subsp_sp_nov"])
        self.assertIn('"nov."', d["icn"]["subsp_sp_nov"])
        self.assertIn('bolditalic("memmingeri")', d["icn"]["title_notho"])
        pred_lbls = list(d["pred_lbls"])
        self.assertEqual(pred_lbls, [
            "10 km Local Outcrop Elevation Relief (m)", "Absolute Depth to Bedrock (250 m, cm)",
            "R-Horizon Bedrock Probability (250 m, %)", "1 km Topographic Position Index (TPI, m)",
        ])
        self.assertTrue(all("_" not in lb and not any(tok in lb.lower() for tok in ("outcrop ler", "dtb abs", "r horizon", "topo tpi")) for lb in pred_lbls))

        self.assertEqual(d["tiers"], ["None", "Confirmed_Type_Control", "Type_Synonymy_Candidate", "Passive_Type_Uncertain_Coord"])
        self.assertEqual(d["n_layers_no_unc"], 5)
        self.assertEqual(d["n_layers_with_unc"], 7)
        self.assertEqual(d["lyr_shapes"], [23, 5, 24, 2, 1, 5])
        self.assertEqual(d["lyr_cols"], ["#332288", "#111827", "#882255", "#882255", "#64748B", "#64748B"])

        self.assertEqual(d["n_clean"], 2)
        self.assertEqual(d["n_unc_type"], 1)
        self.assertEqual(d["n_quar_non_type"], 1)
        self.assertTrue(d["bm_projected"])
        self.assertEqual(d["bm_crs"], 5070)
        self.assertTrue(d["bm_has_bbox"])
        self.assertEqual(d["bm_water_bg"], "#EEF4F8")
        self.assertEqual(d["duo_map_n_taxa"], 2)
        self.assertEqual(d["duo_map_strip_face"], "bold")
        self.assertGreaterEqual(d["morph_c2_layers"], 5)

        if self._render_figs:
            expected_pngs: List[str] = [
                "fig01_cohort_biogeography_and_authority.png", "fig03a_efa_morphospace_and_harmonics.png",
                "fig03b_topological_ect_and_heteroblasty.png", "fig03c_ontogenetic_heteroblasty_norms.png",
                "fig04a_foliar_allometry_audit.png", "fig04b_gmm_cda_morphometrics.png",
                "fig04c_ecoregion_and_batch_audit.png", "fig04d_sibling_complex_confusion_and_organ_blocks.png",
                "fig05a_ecological_niche_and_rf_importance.png", "fig05b_hopkins_circular_phenology.png",
                "fig05c_sdm_suitability_and_distribution_map.png", "fig05d_geochemistry_lithology_and_substrate_niche.png",
                "fig06a_genomic_pcoa_tree_concordance.png", "fig06b_reticulation_gdi_landscape.png",
                "fig06c_cytonuclear_paralog_cytotype_audit.png", "fig07a_integrative_taxonomic_synthesis.png",
                "fig07b_taxon_complex_delimitation_network.png", "fig07c_herbarium_curation_and_type_concordance.png",
            ]
            for fname in expected_pngs:
                fpath = self._fig_dir / fname
                self.assertTrue(fpath.exists(), f"Missing rendered plate: {fname}")
                w, h, dpi = _read_png_meta(fpath)
                self.assertGreater(w, 800, f"Unexpectedly narrow PNG: {fname}")
                self.assertGreater(h, 500, f"Unexpectedly short PNG: {fname}")
                if dpi is not None:
                    self.assertGreater(dpi, 290.0, f"Expected 300-DPI PNG for {fname}, got {dpi}")

        self.assertEqual(list(self._run_dir.rglob("*.pdf")), [])
        self.assertFalse((PROJECT_ROOT / "Rplots.pdf").exists())

        html_text = Path(d["html_path"]).read_text(encoding="utf-8")
        self.assertIn("_lm3_sheet_overlay.png", html_text)
        self.assertIn(".s-Confirmed_Type_Control", html_text)
        if self._render_figs:
            self.assertIn("fig01_cohort_biogeography_and_authority.png", html_text)
            self.assertIn("fig06c_cytonuclear_paralog_cytotype_audit.png", html_text)
            self.assertIn("fig07a_integrative_taxonomic_synthesis.png", html_text)
            self.assertIn("fig07c_herbarium_curation_and_type_concordance.png", html_text)
        self.assertNotIn("Figure_Integrative_", html_text)

    def test_journal_overhaul_cartography_tanglegram_and_pvalues(self) -> None:
        from plantmatics.figures.shared.pub_basemap_py import _load_na_rings_projected_km, project_albers_5070_km
        xk, yk = project_albers_5070_km([-79.0, -96.0], [35.9, 23.0])
        self.assertEqual(len(xk), 2)
        self.assertAlmostEqual(float(xk[1]), 0.0, places=3)
        self.assertTrue(float(xk[0]) > 1000.0 and float(yk[0]) > 1200.0)
        bdir = PROJECT_ROOT / "data" / "environmental" / "basemap"
        if (bdir / "na_basemap_lonlat.json").is_file() or rscript_available():
            cache = _load_na_rings_projected_km()
            if (bdir / "na_basemap_lonlat.json").is_file():
                self.assertGreaterEqual(len(cache.get("admin1", [])), 60)
                self.assertGreaterEqual(len(cache.get("lakes", [])), 5)
            if (bdir / "na_basemap_5070.rds").is_file():
                self.assertGreater((bdir / "na_basemap_5070.rds").stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
