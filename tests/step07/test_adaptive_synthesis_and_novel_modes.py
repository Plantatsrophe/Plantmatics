#!/usr/bin/env python3
"""Unit & Warm-R integration tests for Adaptive Step 07 Synthesis, Global CRS, Guardrails, and 4 Evolutionary Modes."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.synthesis.adaptive.evidence_manifest import (
    build_step07_evidence_manifest,
    resolve_global_projection_spec,
)
from plantmatics.synthesis.adaptive.synthesis_registry import plan_adaptive_figure_slots
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd

_R_ADAPTIVE_NOVEL_PROBE = r"""
if (!exists("evaluate_novel_entity_consensus", mode = "function")) {
  source("plantmatics/synthesis/discovery/step07_novel_entity_consensus.R")
}
if (!exists("resolve_global_crs_spec_r", mode = "function")) {
  source("plantmatics/figures/shared/basemap_global_adaptive.R")
}
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]

# Scenario 1: Australian Eucalyptus (Morph-Only GPA + Scale Calibration Firewall + Zero DNA)
n_ref <- 12L
df_eu <- data.frame(
  catalogNumber = c(paste0("CANB_", seq_len(n_ref)), "CANB_NOV1", "CANB_NOV2"),
  species_standardized = c(rep("Eucalyptus pauciflora", 6L), rep("Eucalyptus delegatensis", 6L), "Eucalyptus sp. nov.", "Eucalyptus sp. nov."),
  concept_synonymy_status = c(rep("Accepted", n_ref), "Putative_Novel_Query", "Putative_Novel_Query"),
  novel_entity_id = c(rep("", n_ref), "EUC_ALPINE_01", "EUC_ALPINE_01"),
  decimalLatitude = c(rep(-35.3, 6L), rep(-36.1, 6L), -35.8, -35.85),
  decimalLongitude = c(rep(149.1, 6L), rep(148.6, 6L), 149.4, 149.42),
  GPA_PC1 = c(rnorm(6L, 0.0, 0.2), rnorm(6L, 2.0, 0.2), 6.5, 6.7),
  GPA_PC2 = c(rnorm(6L, 0.0, 0.2), rnorm(6L, 1.5, 0.2), -5.0, -5.2),
  basal_blade_length_mm = c(rep(85.0, 6L), rep(95.0, 6L), 250.0, 260.0),
  scale_calibration_status = rep("uncalibrated_px", n_ref + 2L),
  stringsAsFactors = FALSE
)
res_eu <- evaluate_novel_entity_consensus(
  df_eu, user_q_csv = "", target_genus = "Eucalyptus",
  bauplan_id = "woody_simple_branch", evolutionary_mode = "homoploid_syngameon"
)
e_eu <- res_eu$entity_summary[1L, , drop = FALSE]

# Scenario 2: Borneo Begonia (Single-Locus Sanger ITS ASAP + Custom Soil PERMANOVA -> Strict Nuclear Cap!)
df_bg <- data.frame(
  catalogNumber = c(paste0("SAN_", seq_len(10L)), "SAN_NOV1", "SAN_NOV2"),
  species_standardized = c(rep("Begonia kinabaluensis", 5L), rep("Begonia burbidgei", 5L), "Begonia sp. nov.", "Begonia sp. nov."),
  concept_synonymy_status = c(rep("Accepted", 10L), "Putative_Novel_Query", "Putative_Novel_Query"),
  novel_entity_id = c(rep("", 10L), "BEG_LIME_01", "BEG_LIME_01"),
  decimalLatitude = c(rep(6.0, 10L), 5.4, 5.42),
  decimalLongitude = c(rep(116.5, 10L), 117.1, 117.12),
  FAMD_1 = c(rnorm(5L, 0, 0.2), rnorm(5L, 1.5, 0.2), 6.2, 6.4),
  FAMD_2 = c(rnorm(5L, 0, 0.2), rnorm(5L, 1.0, 0.2), -4.5, -4.6),
  stringsAsFactors = FALSE
)
soil_bg <- data.frame(novel_entity_id = "BEG_LIME_01", permanova_p = 0.004, permanova_r2 = 0.41, soil_nmds_z = 3.2, stringsAsFactors = FALSE)
sl_bg <- data.frame(novel_entity_id = "BEG_LIME_01", locus = "ITS", asap_partition_distinct = TRUE, ptp_support = 0.94, barcode_gap_k2p = 0.036, stringsAsFactors = FALSE)
res_bg <- evaluate_novel_entity_consensus(
  df_bg, user_q_csv = "", target_genus = "Begonia", bauplan_id = "herb_rosette_cauline",
  evolutionary_mode = "bifurcating_sexual_msc", soil_contrast_df = soil_bg, single_locus_df = sl_bg
)
e_bg <- res_bg$entity_summary[1L, , drop = FALSE]

# Scenario 2b: Uncorroborated single-locus Sanger barcode ONLY (no morph/eco) -> must cap at Provisional!
df_bg_only <- df_bg[, c("catalogNumber", "species_standardized", "concept_synonymy_status", "novel_entity_id", "decimalLatitude", "decimalLongitude")]
res_bg_only <- evaluate_novel_entity_consensus(
  df_bg_only, user_q_csv = "", target_genus = "Begonia", single_locus_df = sl_bg
)
e_bg_only <- res_bg_only$entity_summary[1L, , drop = FALSE]

# Scenario 3: Andean Asplenium (Allopolyploid 4x Subgenome Reticulation + Fern Frond Checklist)
df_as <- data.frame(
  catalogNumber = c(paste0("USM_", seq_len(8L)), "USM_NOV1", "USM_NOV2"),
  species_standardized = c(rep("Asplenium monanthes", 8L), "Asplenium sp. nov.", "Asplenium sp. nov."),
  concept_synonymy_status = c(rep("Accepted", 8L), "Putative_Novel_Query", "Putative_Novel_Query"),
  novel_entity_id = c(rep("", 8L), "ASP_4X_01", "ASP_4X_01"),
  decimalLatitude = c(rep(-12.0, 8L), -13.5, -13.52),
  decimalLongitude = c(rep(-77.0, 8L), -72.0, -72.05),
  voucher_ploidy_level = c(rep(2L, 8L), 4L, 4L),
  cytology_linkage_tier = rep("C1_Direct_Voucher", 10L),
  taxon_reported_cytotypes = c(rep("2x", 8L), NA_character_, NA_character_),
  stringsAsFactors = FALSE
)
soil_as <- data.frame(novel_entity_id = "ASP_4X_01", permanova_p = 0.01, permanova_r2 = 0.35, soil_nmds_z = 2.9, stringsAsFactors = FALSE)
res_as <- evaluate_novel_entity_consensus(
  df_as, user_q_csv = "", target_genus = "Asplenium",
  bauplan_id = "lycophyte_monilophyte_frond", evolutionary_mode = "allopolyploid_subgenome_reticulation",
  soil_contrast_df = soil_as
)
e_as <- res_as$entity_summary[1L, , drop = FALSE]

# Scenario 4: European Quercus (Homoploid Syngameon + PopGen Fst -> Recommended_New_Species)
df_qu <- data.frame(
  catalogNumber = c(paste0("P_", seq_len(10L)), "P_NOV1", "P_NOV2"),
  species_standardized = c(rep("Quercus robur", 5L), rep("Quercus petraea", 5L), "Quercus sp. nov.", "Quercus sp. nov."),
  concept_synonymy_status = c(rep("Accepted", 10L), "Putative_Novel_Query", "Putative_Novel_Query"),
  novel_entity_id = c(rep("", 10L), "QUER_SYNG_01", "QUER_SYNG_01"),
  decimalLatitude = c(rep(48.8, 10L), 44.1, 44.15),
  decimalLongitude = c(rep(2.3, 10L), 6.2, 6.25),
  GPA_PC1 = c(rnorm(5L, 0, 0.2), rnorm(5L, 1.5, 0.2), 5.8, 6.1),
  GPA_PC2 = c(rnorm(5L, 0, 0.2), rnorm(5L, 1.0, 0.2), -4.8, -5.0),
  stringsAsFactors = FALSE
)
soil_qu <- data.frame(novel_entity_id = "QUER_SYNG_01", permanova_p = 0.002, permanova_r2 = 0.38, soil_nmds_z = 3.1, stringsAsFactors = FALSE)
fst_qu <- data.frame(novel_entity_id = "QUER_SYNG_01", fst_vs_sister = 0.26, nei_d_vs_sister = 0.34, stringsAsFactors = FALSE)
res_qu <- evaluate_novel_entity_consensus(
  df_qu, user_q_csv = "", target_genus = "Quercus",
  bauplan_id = "woody_simple_branch", evolutionary_mode = "homoploid_syngameon",
  soil_contrast_df = soil_qu, popgen_fst_df = fst_qu
)
e_qu <- res_qu$entity_summary[1L, , drop = FALSE]

crs_au <- resolve_global_crs_spec_r(c(149.1, 148.6), c(-35.3, -36.1))
crs_eu <- resolve_global_crs_spec_r(c(2.3, 11.5), c(48.8, 48.1))
crs_bo <- resolve_global_crs_spec_r(c(116.5, 117.1), c(6.0, 5.4))

out <- list(
  eu_morph = as.character(e_eu$stream_morphology),
  eu_tier = as.character(e_eu$morph_evidence_tier),
  eu_size_z_is_na = is.na(e_eu$size_z_vs_sister),
  eu_scale_cal = isTRUE(e_eu$scale_calibrated_mm),
  eu_checklist = as.character(e_eu$follow_up_checklist),
  bg_rank = as.character(e_bg$recommended_rank),
  bg_label = as.character(e_bg$recommended_label),
  bg_sl_cap = isTRUE(e_bg$single_locus_capped),
  bg_only_rank = as.character(e_bg_only$recommended_rank),
  as_rank = as.character(e_as$recommended_rank),
  as_checklist = as.character(e_as$follow_up_checklist),
  qu_rank = as.character(e_qu$recommended_rank),
  qu_label = as.character(e_qu$recommended_label),
  crs_au = crs_au$crs_epsg,
  crs_eu = crs_eu$crs_epsg,
  crs_bo_proj = as.character(crs_bo$crs)
)
jsonlite::write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
"""


class TestAdaptiveSynthesisAndNovelModes(unittest.TestCase):
    def test_global_crs_auto_projection_all_continents(self) -> None:
        na = resolve_global_projection_spec([-82.5, -79.1], [35.4, 37.8])
        au = resolve_global_projection_spec([149.1, 150.3], [-35.3, -33.7])
        eu = resolve_global_projection_spec([2.3, 11.5], [48.8, 48.1])
        borneo = resolve_global_projection_spec([116.5, 117.1], [6.0, 5.4])
        glob = resolve_global_projection_spec([-120.0, 145.0], [45.0, -35.0])

        self.assertEqual(na["crs_epsg"], 5070)
        self.assertEqual(au["crs_epsg"], 3577)
        self.assertEqual(eu["crs_epsg"], 3035)
        self.assertIn("+proj=laea", borneo["proj4"])
        self.assertIn("+proj=eqearth", glob["proj4"])

    def test_manifest_and_slot_router_zero_empty_boxes(self) -> None:
        man_unseq = build_step07_evidence_manifest(
            target_genus="Eucalyptus",
            bauplan_id="woody_simple_branch",
            evolutionary_mode="homoploid_syngameon",
            morph_summary={"executed_analyses": ["procrustes_gpa_landmarks", "diagnostic_character_ranking"], "scale_calibrated_mm": False},
            eco_summary={"executed_analyses": ["iucn_eoo_aoo_range"]},
            geno_summary={"executed_analyses": []},
            lons=[149.1, 150.3],
            lats=[-35.3, -33.7],
        )
        self.assertFalse(man_unseq["scale_calibrated_mm"])
        self.assertEqual(man_unseq["molecular_tier"], "none")
        self.assertEqual(man_unseq["map_projection"]["crs_epsg"], 3577)

        plan = plan_adaptive_figure_slots(man_unseq, taxa=["Eucalyptus pauciflora", "Eucalyptus delegatensis"])
        self.assertTrue(plan["zero_empty_panels"])
        slot_kinds = {s["slot_id"]: s["panel_kind"] for s in plan["slots"]}
        self.assertEqual(slot_kinds["slot_morph"], "procrustes_gpa_pca")
        self.assertEqual(slot_kinds["slot_geo_eco"], "iucn_range_map")
        self.assertEqual(slot_kinds["slot_molecular_or_key"], "ranked_diagnostic_keys")

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or fast audit active")
    def test_polymorphic_r_novel_streams_guardrails_and_four_modes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "adaptive_novel_probe.json"
            r_script = Path(td) / "probe_adaptive_novel.R"
            r_script.write_text(_R_ADAPTIVE_NOVEL_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(
                ["Rscript", str(r_script), str(out_json)],
                stage_key="step07",
                cwd=PROJECT_ROOT,
                skip_figures=True,
            )
            self.assertEqual(proc.returncode, 0, f"Warm-R failed:\n{proc.stderr}")
            data = json.loads(out_json.read_text(encoding="utf-8"))

        # 1. Australian Eucalyptus: GPA shape works, Scale Firewall blocks mm size Z, zero basal rosette
        self.assertEqual(data["eu_morph"], "DIVERGENT")
        self.assertEqual(data["eu_tier"], "PROCRUSTES_GPA_SHAPE")
        self.assertTrue(data["eu_size_z_is_na"])
        self.assertFalse(data["eu_scale_cal"])
        self.assertIn("physical mm scale bar", data["eu_checklist"])
        self.assertNotIn("basal rosette", data["eu_checklist"].lower())

        # 2. Borneo Begonia: Single-locus ITS + Soil PERMANOVA -> strictly capped pending nuclear data
        self.assertTrue(data["bg_sl_cap"])
        self.assertEqual(data["bg_rank"], "Candidate_New_Species_Pending_Nuclear_Data")
        self.assertIn("Begonia sp. nov.", data["bg_label"])
        self.assertNotIn("Packera", data["bg_label"])
        self.assertEqual(data["bg_only_rank"], "Provisional_Single_Stream_Pending_Evidence")

        # 3. Andean Asplenium: Allopolyploid 4x + fern frond checklist
        self.assertEqual(data["as_rank"], "Candidate_Allopolyploid_Species")
        self.assertIn("fertile frond", data["as_checklist"].lower())

        # 4. European Quercus: Homoploid Syngameon + PopGen Fst -> Recommended_New_Species
        self.assertEqual(data["qu_rank"], "Recommended_New_Species")
        self.assertIn("Quercus sp. nov.", data["qu_label"])

        # 5. Global CRS R parity
        self.assertEqual(data["crs_au"], 3577)
        self.assertEqual(data["crs_eu"], 3035)
        self.assertIn("+proj=laea", data["crs_bo_proj"])


if __name__ == "__main__":
    unittest.main()
