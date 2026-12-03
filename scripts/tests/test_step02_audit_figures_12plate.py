#!/usr/bin/env python3
"""Step 02 coordinate alignment, config/DB/docstring audit, and 300-DPI PNG-only 12-plate figure tests."""

from __future__ import annotations

import importlib
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("scripts.pipeline.02_segment_and_extract")

from scripts.tests._lm3_native_test_helpers import make_mock_machine3_executor


class TestStep02AuditAndFigures12Plate(unittest.TestCase):
    """Tests for Step 02 coordinate/config/DB/docstring audit and 300-DPI PNG figure architecture."""

    def test_step02_rereview_coordinate_alignment_config_db_and_docstring_audit(self) -> None:
        from PIL import Image as PILImage
        import yaml
        from scripts.core.config import PipelineConfig
        from scripts.core.db import get_db_connection, load_step02_records_from_db
        from scripts.vision.capitulum_phenology_classifier import classify_single_capitulum, classify_voucher_phenology
        from scripts.vision.lm3_data_loader import _parse_calibration_row, normalize_pixels_per_mm, resolve_px_per_cm
        from scripts.vision.organ_crown_metrics import (
            _parse_basal_leaf_pose,
            approximate_petiole_and_scape_metrics,
            estimate_rosette_crown_point,
        )
        from scripts.vision.step02_figures import generate_step02_publication_figures
        from scripts.vision.step02_lm3_native_runner import write_plantmatics_lm3_settings_yaml

        leaf_local_1 = {
            "leaf_id": 1, "plant_individual_id": 0,
            "p_base": (1950.0, 3600.0), "p_apex": (1820.0, 3420.0),
            "p_base_sheet": (1950.0, 3600.0), "p_apex_sheet": (1820.0, 3420.0),
            "mask_origin": (0.0, 0.0), "local_mask_origin": (1750.0, 3350.0),
            "blade_length_px": 222.0, "petiole_width_px": 14.0,
            "keypoints_31": {
                "lamina_tip": (70.0, 70.0, 0.95), "lamina_base": (200.0, 250.0, 0.95),
                "petiole_1": (210.0, 275.0, 0.92), "petiole_6": (245.0, 345.0, 0.90),
            },
        }
        leaf_local_2 = {
            "leaf_id": 2, "plant_individual_id": 0,
            "p_base": (2060.0, 3590.0), "p_apex": (2200.0, 3410.0),
            "p_base_sheet": (2060.0, 3590.0), "p_apex_sheet": (2200.0, 3410.0),
            "mask_origin": (0.0, 0.0), "local_mask_origin": (1960.0, 3340.0),
            "blade_length_px": 228.0, "petiole_width_px": 16.0,
            "keypoints_31": {
                "lamina_tip": (240.0, 70.0, 0.95), "lamina_base": (100.0, 250.0, 0.95),
                "petiole_1": (85.0, 280.0, 0.92), "petiole_6": (45.0, 360.0, 0.90),
            },
        }
        parsed_l1 = _parse_basal_leaf_pose(leaf_local_1)
        self.assertIsNotNone(parsed_l1)
        self.assertAlmostEqual(parsed_l1["p_base"][0], 1950.0, places=2)
        self.assertAlmostEqual(parsed_l1["p_petiole_tip"][0], 1995.0, places=2)
        self.assertAlmostEqual(parsed_l1["p_petiole_tip"][1], 3695.0, places=2)

        crown_xy = estimate_rosette_crown_point([leaf_local_1, leaf_local_2], root_boxes=[(3680, 1960, 3820, 2040)])
        self.assertTrue(1920.0 <= crown_xy[0] <= 2080.0 and 3650.0 <= crown_xy[1] <= 3800.0)

        scape_res = approximate_petiole_and_scape_metrics(
            basal_leaves=[leaf_local_1, leaf_local_2], p_crown={0: crown_xy}, px_per_cm=100.0,
            root_boxes=[(3680, 1960, 3820, 2040)], capitula_detections=[(700, 1980, 760, 2020)],
        )
        self.assertTrue(28.0 <= float(scape_res["plant_height_cm"]) <= 31.5)
        self.assertAlmostEqual(float(scape_res["petiole_width_mm"]), 1.55, delta=0.15)

        self.assertAlmostEqual(normalize_pixels_per_mm(0.7874), 0.7874, places=4)
        self.assertAlmostEqual(resolve_px_per_cm(pixels_per_mm=0.7874), 7.874, places=3)
        self.assertAlmostEqual(normalize_pixels_per_mm(0.08), 12.5, places=3)

        parsed_mp = _parse_calibration_row({"catalogNumber": "NCU_MP_1", "pixels_per_mm": 9.8, "scale_source": "mp_estimated"})
        self.assertFalse(parsed_mp["is_empirical_ruler"])
        self.assertEqual(parsed_mp["scale_source"], "mp_estimated")
        self.assertIsNone(_parse_calibration_row({"catalogNumber": "NCU_UNCAL_1", "pixels_per_mm": 9.8, "scale_source": "uncalibrated"}))

        yellow_patch = np.full((30, 30, 3), 100, dtype=np.uint8)
        yellow_patch[:15, :, :] = (240, 175, 20)
        strict_head = classify_single_capitulum(yellow_patch, min_floret_yellow_ratio=0.80)
        permissive_head = classify_single_capitulum(yellow_patch, min_floret_yellow_ratio=0.20)
        self.assertFalse(strict_head["has_fresh_yellow_corollas"])
        self.assertTrue(permissive_head["has_fresh_yellow_corollas"])
        self.assertNotEqual(classify_voucher_phenology("NCU_PHENO", [permissive_head], min_anthesis_heads_for_flowering=2)["voucher_phenological_state"], "anthesis")

        cfg_loaded = PipelineConfig.from_yaml()
        self.assertFalse(cfg_loaded.segmentation.segment_partial_leaves)
        self.assertAlmostEqual(cfg_loaded.segmentation.rosette_plant_bbox_lower_fraction, 0.60, places=2)

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            y_no_mp = write_plantmatics_lm3_settings_yaml(tmp_p / "lm3_cfg", tmp_p, use_cf_predicted_by_mp=False)
            self.assertFalse(yaml.safe_load(y_no_mp.read_text(encoding="utf-8"))["modules"]["ruler_cf"]["use_CF_predicted_by_MP"])

            raw_dir = tmp_p / "run1" / "data" / "raw_vouchers"
            raw_dir.mkdir(parents=True, exist_ok=True)
            jpg_path = raw_dir / "NCU_RENIFORM.jpg"
            PILImage.fromarray(np.full((600, 600, 3), 240, dtype=np.uint8)).save(jpg_path, format="JPEG", quality=90)
            crash_path = raw_dir / "NCU_CRASH.webp"
            PILImage.fromarray(np.full((400, 400, 3), 240, dtype=np.uint8)).save(crash_path, format="WEBP", quality=90)

            v_csv = tmp_p / "run1" / "data" / "tables" / "curated_vouchers.csv"
            v_csv.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "NCU_RENIFORM", "scientificName": "Packera aurea", "image_path": str(jpg_path)},
                {"catalogNumber": "NCU_CRASH", "scientificName": "Packera aurea", "image_path": str(crash_path)},
            ]).to_csv(v_csv, index=False)

            dummy_w = tmp_p / "dummy.onnx"
            dummy_w.write_bytes(b"0")
            db_file = tmp_p / "run1" / "step02_audit.sqlite"

            pipe = step02.SegmentAndExtractPipeline(
                vouchers_csv=v_csv, model_weights=dummy_w, output_dir=tmp_p / "run1" / "data",
                device="cpu", threads=2, db_path=db_file, wave_size=1,
            )
            try:
                self.assertEqual(pipe.ect_num_dirs, 360)
                self.assertEqual(pipe.ect_num_thetas, 32)
                self.assertFalse(pipe.use_cf_predicted_by_mp)

                ren_mask = np.zeros((160, 240), dtype=np.uint8)
                cv2.ellipse(ren_mask, (120, 80), (110, 70), 0, 0, 360, 255, -1)

                def _ren_builder(_inp: Path, stem_map: dict):
                    st = next(iter(stem_map.keys()))
                    return [{
                        "image_stem": st, "orig_h": 600, "orig_w": 600, "work_scale": 1.0,
                        "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler",
                        "leaves": [{
                            "crop_bbox_sheet": (120, 90, 280, 330), "lamina_mask": ren_mask, "oriented_mask": ren_mask,
                            "landmark_meas": {"blade_length_px": 140.0, "blade_width_px": 220.0}, "petiole_width_px": 12.0,
                        }],
                    }]

                orig_proc = pipe.process_voucher

                def _side_effect_proc(cat_n: str, img_p: Path, *a, **kw):
                    if cat_n == "NCU_CRASH":
                        raise RuntimeError("synthetic corrupt scan")
                    return orig_proc(cat_n, img_p, *a, **kw)

                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(_ren_builder)):
                    with patch.object(pipe, "process_voucher", side_effect=_side_effect_proc):
                        ext_df, fail_df = pipe.run()

                self.assertTrue(jpg_path.exists())
                self.assertEqual(len(fail_df), 1)
                self.assertEqual(str(fail_df.iloc[0]["failure_reason"]), "SEGMENTATION_RUNTIME_ERROR")

                self.assertEqual(len(ext_df), 1)
                self.assertLess(float(ext_df.iloc[0]["aspect_ratio"]), 0.85)
                self.assertTrue(bool(ext_df.iloc[0]["mask_is_upright"]))
                self.assertGreater(float(ext_df.iloc[0]["blade_width_mm"]), float(ext_df.iloc[0]["blade_length_mm"]))

                fig_paths = generate_step02_publication_figures(
                    extracted_df=ext_df, failed_df=fail_df, repro_df=pd.DataFrame(), pheno_df=pd.DataFrame(),
                    figures_dir=tmp_p / "run1" / "outputs" / "figures",
                )
                self.assertTrue(Path(fig_paths["fig02a_png"]).is_file())

                conn = get_db_connection(db_path=db_file, init_schema=True)
                try:
                    loaded_ext, _, _, _ = load_step02_records_from_db(conn, ["NCU_RENIFORM"])
                    rec_db = loaded_ext["NCU_RENIFORM"][0]
                    self.assertTrue(rec_db["mask_is_upright"])
                    self.assertIsNotNone(rec_db["blade_width_px"])
                    self.assertIsNotNone(rec_db["blade_width_mm"])
                    self.assertGreater(float(rec_db["blade_width_mm"]), float(rec_db["blade_length_mm"]))
                finally:
                    conn.close()
            finally:
                pipe.shutdown()

        stale_tokens = (
            "lm3_packera_seg_finetuned", "2-path leaf extraction", "retaining petiole-bridged lateral pinnae",
            "(Class 6 detections)", "Dissected Rachis Bridging", "topological connectivity gatekeeping",
            "Batched FP16 Stage 1 YOLOv5",
        )
        step2_sources = list(dict.fromkeys([
            PROJECT_ROOT / "scripts" / "pipeline" / "02_segment_and_extract.py",
            PROJECT_ROOT / "scripts" / "vision" / "leaf_geometry_utils.py",
            PROJECT_ROOT / "scripts" / "vision" / "organ_crown_metrics.py",
            PROJECT_ROOT / "scripts" / "vision" / "rescore_step02_qc_and_zones.py",
            PROJECT_ROOT / "scripts" / "vision" / "capitulum_phenology_classifier.py",
            PROJECT_ROOT / "scripts" / "vision" / "step02_figures.py",
            *sorted((PROJECT_ROOT / "scripts" / "vision").glob("step02_*.py")),
        ]))
        for src_p in step2_sources:
            src_txt = src_p.read_text(encoding="utf-8")
            for bad_tok in stale_tokens:
                self.assertNotIn(bad_tok, src_txt, f"Stale docstring/comment token {bad_tok!r} found in {src_p.name}")

    def test_300dpi_png_only_12_figure_suite_and_high_richness_scaling(self) -> None:
        from PIL import Image
        from scripts.vision.step02_figures import generate_step02_publication_figures

        taxa_18 = [
            "Packera anonyma", "Packera aurea", "Packera crawfordii", "Packera debilis",
            "Packera dubia", "Packera glabella", "Packera hyperborealis", "Packera indecora",
            "Packera millefolium", "Packera obovata", "Packera paupercula",
            "Packera paupercula var. savannarum", "Packera paupercula subsp. pseudotomentosa",
            "Packera plattensis", "Packera pseudaurea", "Packera schweinitziana",
            "Packera tomentosa", "Packera × memmingeri",
        ]
        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            raw_dir, mask_dir, fig_dir = tmp_p / "raw", tmp_p / "masks", tmp_p / "outputs" / "figures"
            raw_dir.mkdir(parents=True)
            mask_dir.mkdir(parents=True)

            sheet_img = np.full((360, 280, 3), 242, dtype=np.uint8)
            cv2.rectangle(sheet_img, (20, 40), (120, 180), (65, 115, 70), -1)
            cv2.rectangle(sheet_img, (150, 170), (245, 310), (55, 105, 65), -1)
            sheet_file = raw_dir / "NCU_MULTI_RAMET.jpg"
            cv2.imwrite(str(sheet_file), sheet_img)

            rows = []
            for idx, tx in enumerate(taxa_18):
                for l_idx in (1, 2):
                    m_img = np.zeros((140, 110), dtype=np.uint8)
                    cv2.ellipse(m_img, (55, 70), (24 + (idx % 4) * 3, 46), 0, 0, 360, 255, -1)
                    m_p = mask_dir / f"CAT_{idx:02d}_L{l_idx}.png"
                    cv2.imwrite(str(m_p), m_img)
                    cat_id = "NCU_MULTI_RAMET" if idx == 0 else f"CAT_{idx:02d}"
                    rows.append({
                        "catalogNumber": cat_id, "leaf_id": l_idx, "plant_individual_id": l_idx if idx == 0 else 1,
                        "species_standardized": tx, "determiner_tier": "Tier_1_Gold",
                        "is_type_specimen": (idx == 0 and l_idx == 1),
                        "leaf_zone": "cauline" if (idx % 3 == 0 and l_idx == 2) else "basal",
                        "solidity": 0.72 + 0.01 * (idx % 12),
                        "aspect_ratio": 0.78 if idx == 1 else (1.35 + 0.08 * (idx % 10)),
                        "archetype_score": 0.92, "pixels_per_mm": 11.5, "is_calibrated_mm": True,
                        "scale_source": "ruler_ocr", "mask_path": str(m_p),
                        "image_path": str(sheet_file) if idx == 0 else "",
                        "bbox_x1": 20 if l_idx == 1 else 150, "bbox_y1": 40 if l_idx == 1 else 170,
                        "bbox_x2": 120 if l_idx == 1 else 245, "bbox_y2": 180 if l_idx == 1 else 310,
                    })

            saved = generate_step02_publication_figures(
                extracted_df=pd.DataFrame(rows), failed_df=pd.DataFrame(),
                repro_df=pd.DataFrame({"catalogNumber": ["CAT_01", "CAT_02"], "AR_inv": [1.18, 1.42]}),
                pheno_df=pd.DataFrame({"catalogNumber": ["CAT_01", "CAT_02"], "voucher_phenological_state": ["anthesis", "fruiting"]}),
                figures_dir=fig_dir,
            )
            self.assertEqual(list(fig_dir.rglob("*.pdf")), [])
            for key in ("fig02a_png", "fig02b_png", "fig02c_png"):
                p_out = Path(saved[key])
                self.assertTrue(p_out.is_file() and p_out.stat().st_size > 15000)
                with Image.open(p_out) as im:
                    dpi_x, dpi_y = im.info.get("dpi", (0, 0))
                    self.assertAlmostEqual(dpi_x, 300.0, delta=2.0)
                    self.assertAlmostEqual(dpi_y, 300.0, delta=2.0)

            self.assertGreaterEqual(len(list((fig_dir / "ect_overlays").glob("*.png"))), 18)
            self.assertGreaterEqual(len(list((fig_dir / "lm3_sheet_overlays").glob("*.png"))), 1)

        expected_r_pngs = {
            "fig03a_efa_morphospace_and_harmonics.png", "fig03b_topological_ect_and_heteroblasty.png",
            "fig04a_foliar_allometry_audit.png", "fig04b_gmm_cda_morphometrics.png", "fig04c_ecoregion_and_batch_audit.png",
            "fig05a_ecological_niche_and_rf_importance.png", "fig05b_hopkins_circular_phenology.png",
            "fig05c_sdm_suitability_and_distribution_map.png", "fig06a_genomic_pcoa_tree_concordance.png",
            "fig06b_reticulation_gdi_landscape.png", "fig07a_integrative_taxonomic_synthesis.png",
            "fig07b_taxon_complex_delimitation_network.png",
        }
        r_fig_dir = PROJECT_ROOT / "scripts" / "figures"
        combined_r_src = "\n".join(p.read_text(encoding="utf-8") for p in sorted(r_fig_dir.glob("*.R")))
        for png_name in expected_r_pngs:
            self.assertIn(png_name, combined_r_src)
        self.assertNotIn("grDevices::pdf(", re.sub(r"grDevices::pdf\(\s*NULL\s*\)", "", combined_r_src))

    def test_step01_cohort_figure_and_narrow_overlay_headers(self) -> None:
        from PIL import Image
        from scripts.vision.step01_figures import generate_step01_cohort_audit_figure
        from scripts.vision.step02_fig_sheet_overlays import export_lm3_sheet_diagnostic_overlays
        from scripts.vision.step02_fig_style_assets import TOL_OKABE_24, _standardize_packera_species_py, format_icn_taxon_mathtext

        self.assertEqual(len(TOL_OKABE_24), 24)
        self.assertEqual(_standardize_packera_species_py("Packera x memmingeri"), "Packera ×memmingeri")
        self.assertEqual(format_icn_taxon_mathtext("Packera × memmingeri", abbreviate_genus=True), r"$\it{P.}$ ×$\it{memmingeri}$")
        self.assertIn(" × ", format_icn_taxon_mathtext("Packera aurea x Packera anonyma"))

        with tempfile.TemporaryDirectory() as tmp_d:
            run_p = Path(tmp_d) / "run_demo"
            v_csv = run_p / "data" / "tables" / "curated_vouchers.csv"
            v_csv.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "NCU1", "species_standardized": "Packera dubia", "decimalLatitude": 35.9, "decimalLongitude": -79.0, "determiner_tier": "Tier_1_Gold", "is_type_specimen": 1, "is_centroid_or_inst_coord": 0, "regional_group": "Piedmont", "year": 1995, "sharpness_score": 420.0},
                {"catalogNumber": "NCU2", "species_standardized": "Packera anonyma", "decimalLatitude": 35.5, "decimalLongitude": -80.2, "determiner_tier": "Tier_2_Silver", "is_type_specimen": 0, "is_centroid_or_inst_coord": 1, "regional_group": "Piedmont", "year": 2004, "sharpness_score": 310.0},
                {"catalogNumber": "NCU3", "species_standardized": "Packera × memmingeri", "decimalLatitude": 36.1, "decimalLongitude": -81.5, "determiner_tier": "Tier_3_Bronze", "is_type_specimen": 0, "is_centroid_or_inst_coord": 0, "regional_group": "Blue Ridge", "year": 2012, "sharpness_score": 510.0},
            ]).to_csv(v_csv, index=False)
            fig01 = generate_step01_cohort_audit_figure(v_csv)
            self.assertEqual(fig01, run_p / "outputs" / "figures" / "fig01_cohort_biogeography_and_authority.png")
            self.assertEqual(list((run_p / "outputs" / "figures").rglob("*.pdf")), [])
            with Image.open(fig01) as im1:
                self.assertAlmostEqual(im1.info.get("dpi", (0, 0))[0], 300.0, delta=2.0)

            narrow_img = run_p / "narrow.png"
            cv2.imwrite(str(narrow_img), np.full((260, 260, 3), 240, dtype=np.uint8))
            with patch.object(cv2, "putText", wraps=cv2.putText) as mock_put:
                ov_list = export_lm3_sheet_diagnostic_overlays(
                    pd.DataFrame([{"catalogNumber": "NCU_UNBOXED", "leaf_id": 1, "species_standardized": "Packera paupercula subsp. pseudotomentosa", "determiner_tier": "Tier_1_Gold", "pixels_per_mm": 12.0, "is_calibrated_mm": False, "scale_source": "tick_lattice_unboxed", "image_path": str(narrow_img)}]),
                    None, None, run_p / "outputs" / "figures",
                )
            self.assertEqual(len(ov_list), 1)
            self.assertGreater(cv2.imread(str(ov_list[0])).shape[0] - 260, 64)
            joined = " ".join(str(c.args[1]) for c in mock_put.call_args_list if len(c.args) > 1)
            self.assertIn("tick_lattice_unboxed", joined)
            self.assertNotIn("px/mm", joined)


if __name__ == "__main__":
    unittest.main()
