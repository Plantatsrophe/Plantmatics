#!/usr/bin/env python3
"""Unit & API tests for Adaptive Figures, Per-Taxon Color Overrides, On-Demand SVG/TIFF, and Tidy Plot-Data Export."""

from __future__ import annotations

import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
import zipfile

from fastapi.testclient import TestClient

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.synthesis.adaptive.caption_synthesizer import (
    export_tidy_plot_data_bundle,
    synthesize_adaptive_figure_caption_and_methods,
)
from plantmatics.synthesis.adaptive.evidence_manifest import build_step07_evidence_manifest
from plantmatics.synthesis.adaptive.synthesis_registry import (
    plan_adaptive_figure_slots,
    resolve_taxon_palette,
)
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd

_R_ADAPTIVE_PLATE_PROBE = r"""
if (!exists("render_adaptive_synthesis_plate", mode = "function")) {
  source("plantmatics/figures/synth_plates/step07_adaptive_plate_router.R")
}
args <- commandArgs(trailingOnly = TRUE)
out_png <- args[1L]; out_svg <- args[2L]; out_tif <- args[3L]

ref_df <- data.frame(
  species_standardized = c(rep("Eucalyptus pauciflora", 5L), rep("Eucalyptus delegatensis", 5L)),
  GPA_PC1 = c(rnorm(5L, -1.2, 0.25), rnorm(5L, 1.4, 0.25)),
  GPA_PC2 = c(rnorm(5L, 0.4, 0.25), rnorm(5L, -0.5, 0.25)),
  decimalLongitude = c(rep(149.1, 5L), rep(150.2, 5L)),
  decimalLatitude = c(rep(-35.3, 5L), rep(-33.8, 5L)),
  stringsAsFactors = FALSE
)
ent_df <- data.frame(
  novel_entity_id = "EUC_NOV_01",
  target_parent_or_sister = "Eucalyptus pauciflora",
  consensus_fraction = "2/2",
  stream_morphology = "DIVERGENT",
  stream_ecology = "PARTIAL",
  decimalLongitude = 149.6,
  decimalLatitude = -34.8,
  stringsAsFactors = FALSE
)
kc_df <- data.frame(
  character = c("Lamina aspect ratio", "Margin lobing", "Abaxial trichomes"),
  importance = c(0.91, 0.82, 0.74),
  stringsAsFactors = FALSE
)
man <- list(
  target_genus = "Eucalyptus",
  evolutionary_mode = "homoploid_syngameon",
  primary_morph_source = "procrustes_gpa",
  primary_eco_source = "iucn_eoo_aoo",
  molecular_tier = "none",
  scale_calibrated_mm = FALSE,
  active_streams = c("Morphology", "Ecology")
)
plan <- list(
  palette_id = "okabe_ito",
  taxon_palette = list("Eucalyptus pauciflora" = "#FF00AA", "Eucalyptus delegatensis" = "#009E73"),
  journal_preset = list(width_in = 6.89, height_in = 6.0, base_font_pt = 9.4, dpi = 300L),
  slots = list(
    list(slot_id = "slot_morph"),
    list(slot_id = "slot_geo_eco"),
    list(slot_id = "slot_consensus"),
    list(slot_id = "slot_molecular_or_key")
  )
)
render_adaptive_synthesis_plate(ref_df, ent_df = ent_df, out_path = out_png, manifest = man, figure_plan = plan, format = "png", key_chars_df = kc_df)
render_adaptive_synthesis_plate(ref_df, ent_df = ent_df, out_path = out_svg, manifest = man, figure_plan = plan, format = "svg", key_chars_df = kc_df)
render_adaptive_synthesis_plate(ref_df, ent_df = ent_df, out_path = out_tif, manifest = man, figure_plan = plan, format = "tiff", key_chars_df = kc_df)
"""


class TestAdaptiveFiguresColorsAndDataExport(unittest.TestCase):
    def test_per_taxon_hex_overrides_and_validation(self) -> None:
        pal = resolve_taxon_palette(
            ["Quercus robur", "Quercus petraea"],
            palette_id="okabe_ito",
            taxon_color_overrides={"Quercus robur": "#ff3366", "Quercus petraea": "not-a-hex"},
        )
        self.assertEqual(pal["Quercus robur"], "#FF3366")
        self.assertTrue(pal["Quercus petraea"].startswith("#"))
        self.assertEqual(len(pal["Quercus petraea"]), 7)

    def test_caption_synthesizer_and_tidy_zip_bundle(self) -> None:
        man = build_step07_evidence_manifest(
            target_genus="Begonia",
            bauplan_id="herb_rosette_cauline",
            morph_summary={"executed_analyses": ["mixed_famd_gower_ordination", "diagnostic_character_ranking"]},
            eco_summary={"executed_analyses": ["soil_habitat_contrast_permanova"]},
            geno_summary={"executed_analyses": ["single_locus_asap_abgd_ptp"]},
            lons=[116.5, 117.1],
            lats=[6.0, 5.4],
        )
        plan = plan_adaptive_figure_slots(
            man,
            journal_preset="journal_double_175mm",
            palette_id="paul_tol_muted",
            taxon_color_overrides={"Begonia kinabaluensis": "#AA1199"},
            taxa=["Begonia kinabaluensis", "Begonia burbidgei"],
        )
        cap = synthesize_adaptive_figure_caption_and_methods(man, plan, figure_number=2, n_vouchers=18, n_taxa=2)
        self.assertIn("Figure 2.", cap["figure_caption"])
        self.assertIn("Begonia", cap["figure_caption"])
        self.assertIn("Single-locus", cap["methods_snippet"])
        self.assertEqual(plan["taxon_palette"]["Begonia kinabaluensis"], "#AA1199")

        with tempfile.TemporaryDirectory() as td:
            zpath = Path(td) / "begonia_plot_data.zip"
            res = export_tidy_plot_data_bundle(
                output_zip_path=zpath,
                vouchers=[{"catalogNumber": "SAN1", "species_standardized": "Begonia kinabaluensis", "PC1": 1.2, "PC2": -0.4, "decimalLatitude": 6.0, "decimalLongitude": 116.5}],
                entities=[{"novel_entity_id": "BEG_01", "recommended_rank": "Candidate_New_Species_Pending_Nuclear_Data"}],
                diagnostic_characters=[{"character": "Leaf asymmetry", "importance": 0.88, "type": "continuous"}],
                figure_plan=plan,
                caption_bundle=cap,
            )
            self.assertTrue(zpath.is_file())
            self.assertEqual(res["n_files"], 6)
            with zipfile.ZipFile(zpath, "r") as zf:
                names = set(zf.namelist())
                self.assertIn("morphospace_coords.csv", names)
                self.assertIn("spatial_distribution.csv", names)
                self.assertIn("novel_taxa_consensus.csv", names)
                self.assertIn("diagnostic_key_characters.csv", names)
                self.assertIn("palette_and_caption.json", names)
                meta = json.loads(zf.read("palette_and_caption.json").decode("utf-8"))
                self.assertEqual(meta["taxon_palette"]["Begonia kinabaluensis"], "#AA1199")

    def test_fastapi_synthesis_and_figure_routes_and_pdf_guardrail(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            app = create_plantmatics_app(workspace_root=Path(td), db_path=Path(td) / "test.sqlite")
            client = TestClient(app)

            r_man = client.get("/api/v2/synthesis/manifest?target_genus=Eucalyptus&bauplan_id=woody_simple_branch")
            self.assertEqual(r_man.status_code, 200)
            j_man = r_man.json()
            self.assertEqual(j_man["manifest"]["target_genus"], "Eucalyptus")
            self.assertFalse(j_man["available"])

            # Without empirical triage flags or Step 07 CSVs, backend MUST NOT fabricate a fake _NOV_01 card
            r_ev_empty = client.post("/api/v2/synthesis/evaluate", json={"target_genus": "Begonia", "vouchers": []})
            self.assertEqual(r_ev_empty.status_code, 200)
            self.assertEqual(r_ev_empty.json()["entities"], [])
            self.assertEqual(r_ev_empty.json()["diagnostic_characters"], [])

            # With empirically measured + pipeline-flagged vouchers, synthesis computes real ANOVA rankings & entity card
            emp_vouchers = [
                {"catalogNumber": "BG01", "species_standardized": "Begonia kinabaluensis", "decimalLatitude": 6.01, "decimalLongitude": 116.54, "blade_length_mm": 64.0, "aspect_ratio": 1.4, "PC1": -1.2, "PC2": 0.4, "triage_status": "Confirmed_Species"},
                {"catalogNumber": "BG02", "species_standardized": "Begonia kinabaluensis", "decimalLatitude": 6.05, "decimalLongitude": 116.58, "blade_length_mm": 66.5, "aspect_ratio": 1.45, "PC1": -1.0, "PC2": 0.5, "triage_status": "Confirmed_Species"},
                {"catalogNumber": "BG03", "species_standardized": "Begonia burbidgei", "decimalLatitude": 5.42, "decimalLongitude": 117.11, "blade_length_mm": 112.0, "aspect_ratio": 2.35, "PC1": 1.3, "PC2": -0.6, "triage_status": "Putative_Novel_Species"},
                {"catalogNumber": "BG04", "species_standardized": "Begonia burbidgei", "decimalLatitude": 5.45, "decimalLongitude": 117.15, "blade_length_mm": 118.0, "aspect_ratio": 2.45, "PC1": 1.5, "PC2": -0.5, "triage_status": "Putative_Novel_Species"},
            ]
            r_ev = client.post("/api/v2/synthesis/evaluate", json={"target_genus": "Begonia", "bauplan_id": "herb_rosette_cauline", "vouchers": emp_vouchers})
            self.assertEqual(r_ev.status_code, 200, r_ev.text)
            j_ev = r_ev.json()
            self.assertTrue(j_ev["available"])
            self.assertEqual(len(j_ev["entities"]), 1)
            self.assertEqual(j_ev["entities"][0]["recommended_rank"], "Empirical_Candidate_Lineage")
            self.assertGreaterEqual(len(j_ev["diagnostic_characters"]), 2)

            r_plan = client.post("/api/v2/figures/plan", json={"manifest": j_ev["manifest"], "journal_preset": "journal_double_175mm", "palette_id": "okabe_ito", "taxon_color_overrides": {"Begonia kinabaluensis": "#CC2288"}, "taxa": ["Begonia kinabaluensis", "Begonia burbidgei"], "vouchers": emp_vouchers})
            self.assertEqual(r_plan.status_code, 200)
            plan_j = r_plan.json()
            self.assertEqual(plan_j["figure_plan"]["taxon_palette"]["Begonia kinabaluensis"], "#CC2288")

            # Enforce strict zero-PDF rejection and refusal to render placeholder circles on < 3 vouchers
            self.assertEqual(client.post("/api/v2/figures/render-adaptive", json={"manifest": j_ev["manifest"], "figure_plan": plan_j["figure_plan"], "format": "pdf", "output_dir": td}).status_code, 422)
            self.assertEqual(client.post("/api/v2/figures/render-adaptive", json={"manifest": j_ev["manifest"], "figure_plan": plan_j["figure_plan"], "format": "png", "output_dir": td, "vouchers": []}).status_code, 422)

            if rscript_available() and figures_enabled():
                r_exp = client.post("/api/v2/figures/render-adaptive", json={"manifest": j_ev["manifest"], "figure_plan": plan_j["figure_plan"], "format": "png", "output_dir": td, "vouchers": emp_vouchers, "entities": j_ev["entities"], "diagnostic_characters": j_ev["diagnostic_characters"]})
                self.assertEqual(r_exp.status_code, 200, r_exp.text)
                self.assertEqual(r_exp.json()["rendered_via"], "r_ggplot2_patchwork_300dpi")
                out_p = Path(r_exp.json()["output_path"])
                self.assertTrue(out_p.is_file() and out_p.stat().st_size > 1000)

            r_zip = client.post("/api/v2/figures/export-data", json={"output_dir": td, "manifest": j_ev["manifest"], "figure_plan": plan_j["figure_plan"], "vouchers": emp_vouchers, "entities": j_ev["entities"], "diagnostic_characters": j_ev["diagnostic_characters"]})
            self.assertEqual(r_zip.status_code, 200)
            self.assertTrue(Path(r_zip.json()["bundle_path"]).is_file())

    @unittest.skipUnless(rscript_available() and figures_enabled(), "Rscript unavailable or --skip-figures active")
    def test_r_adaptive_plate_router_png_svg_tiff(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p_png, p_svg, p_tif = Path(td) / "plate.png", Path(td) / "plate.svg", Path(td) / "plate.tiff"
            r_script = Path(td) / "probe_adaptive_plate.R"
            r_script.write_text(_R_ADAPTIVE_PLATE_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(
                ["Rscript", str(r_script), str(p_png), str(p_svg), str(p_tif)],
                stage_key="step07",
                cwd=PROJECT_ROOT,
                skip_figures=False,
            )
            self.assertEqual(proc.returncode, 0, f"Warm-R plate render failed:\n{proc.stderr}")
            self.assertTrue(p_png.is_file() and p_png.stat().st_size > 5000)
            self.assertTrue(p_svg.is_file() and p_svg.stat().st_size > 1000)
            self.assertTrue(p_tif.is_file() and p_tif.stat().st_size > 5000)
            self.assertEqual(list(Path(td).glob("*.pdf")), [])


if __name__ == "__main__":
    unittest.main()
