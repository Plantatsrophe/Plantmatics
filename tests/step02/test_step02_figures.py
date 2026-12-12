#!/usr/bin/env python3
"""Canonical Step 02 300-DPI PNG figure suite, overlay wrapping, upright ECT persistence, and Conservative Quality Floor tests."""

from __future__ import annotations

import importlib
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import cv2
import numpy as np
import pandas as pd
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

step02 = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
SegmentAndExtractPipeline = step02.SegmentAndExtractPipeline
compute_lm3_shape_metrics = step02.compute_lm3_shape_metrics

from plantmatics.core.db.store.db import record_voucher_segmentation_transaction
from tests._fixtures._lm3_native_test_helpers import make_mock_machine3_executor
from tests._fixtures._r_session import figures_enabled
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from plantmatics.vision.rescore_and_audit.audit_morphological_traits import _adjudicate_trait_row
from plantmatics.vision.morphology.leaf_geometry_utils import export_standardized_contour
from plantmatics.vision.lm3.lm3_compat import compute_leaf_ect_descriptor
from plantmatics.vision.lm3.lm3_data_loader import load_ruler_calibrations
from plantmatics.vision.morphology.step02_conservative_quality_gate import (
    ConservativeQualityFloor,
    attach_lm3_leaf_quality_attrs,
    compute_sheet_sharpness_10ppm,
    evaluate_conservative_leaf_hard_floor,
)
from plantmatics.figures.vision_plates.step02_fig_sheet_overlays import export_lm3_sheet_diagnostic_overlays
from plantmatics.figures.vision_plates.step02_fig_style_assets import TOL_OKABE_24, _standardize_packera_species_py, format_icn_taxon_mathtext
from plantmatics.figures.vision_plates.step02_figures import generate_step02_publication_figures


class TestStep02FiguresAndQualityFloor(unittest.TestCase):
    """Canonical Step 02 300-DPI PNG plates, overlay styling, upright ECT persistence, and Conservative Quality Floor."""

    def _pristine_kw(self) -> dict:
        return dict(
            is_calibrated_mm=True, pixels_per_mm=12.4, sharpness_10ppm=220.0, is_primary_duplicate=True,
            exsiccatae_taxonomic_conflict=False, type_status="", has_lm3_bsym=True, lm3_gates_pass=True,
            det_conf=0.84, seg_conf=0.90, kpt_conf_min=0.95, is_archetypal=True, archetype_score=0.88,
            bilateral_dice=0.92, si_a=0.09, gi_used_frac=0.99, lamina_curvature=7.5, blade_cie_l_norm=0.58,
            area_px=38000.0, blade_length_mm=34.0, leaf_zone="basal", solidity=0.91, bilateral_lobe_symmetry=False,
        )

    def test_conservative_quality_floor_and_four_gate_trait_audit(self) -> None:
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**self._pristine_kw()), [])
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(self._pristine_kw(), pixels_per_mm=10.3)), [])

        # Gently curved symmetric passes; asymmetric or >35 deg U-bend rejected
        kw_c = dict(self._pristine_kw(), lamina_curvature=28.1, bilateral_dice=0.89, si_a=0.19, archetype_score=0.78)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**kw_c), [])
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_conservative_leaf_hard_floor(**dict(kw_c, bilateral_dice=0.74, si_a=0.27)))
        self.assertIn("FOLDED_MIDVEIN_TRACE", evaluate_conservative_leaf_hard_floor(**dict(kw_c, lamina_curvature=41.0)))

        # Scale-free uncalibrated passes; low-res/blurry rejected; strict mm opt-in catches uncalibrated
        kw_low = dict(self._pristine_kw(), pixels_per_mm=8.2, sharpness_10ppm=48.0, is_calibrated_mm=False)
        fl = evaluate_conservative_leaf_hard_floor(**kw_low)
        self.assertTrue("UNCALIBRATED_RULER" not in fl and "LOW_RESOLUTION_PX_MM" in fl and "LOW_OPTICAL_SHARPNESS" in fl)
        self.assertIn("UNCALIBRATED_RULER", evaluate_conservative_leaf_hard_floor(**kw_low, floor=ConservativeQualityFloor(require_calibrated_mm=True)))
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(self._pristine_kw(), is_calibrated_mm=False)), [])

        # FK1 natural blade, bipinnatisect rescue, sliver rejection, holotype exemption, & dark-purple vs decayed
        fk1 = dict(self._pristine_kw(), is_archetypal=False, archetype_score=0.66, det_conf=0.80, seg_conf=0.78, bilateral_dice=0.76, kpt_conf_min=0.55, kpt_conf_mean=0.79, is_crop_clipped=False)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**fk1), [])
        self.assertIn("NON_ARCHETYPAL_BLADE", evaluate_conservative_leaf_hard_floor(**dict(fk1, is_crop_clipped=True)))
        bip = dict(self._pristine_kw(), solidity=0.18, lateral_lobe_count=6, sinus_indentation_ratio=0.62, bilateral_lobe_symmetry=True, is_archetypal=False, archetype_score=0.22, det_conf=0.52, seg_conf=0.64, bilateral_dice=0.68, gi_used_frac=0.78)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**bip), [])
        self.assertIn("LINEAR_STEM_OR_TAPE_SLIVER", evaluate_conservative_leaf_hard_floor(**dict(self._pristine_kw(), solidity=0.22, aspect_ratio=7.8, lateral_lobe_count=0, bilateral_lobe_symmetry=False)))

        holo = dict(self._pristine_kw(), type_status="HOLOTYPE", is_calibrated_mm=False, pixels_per_mm=7.5, sharpness_10ppm=60.0)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**holo), [])
        self.assertIn("LOW_LM3_DET_CONF", evaluate_conservative_leaf_hard_floor(**dict(holo, det_conf=0.28)))

        bad = dict(self._pristine_kw(), det_conf=0.38, seg_conf=0.45, has_lm3_bsym=False, blade_cie_l_norm=0.12, is_primary_duplicate=False, exsiccatae_taxonomic_conflict=True)
        fb = evaluate_conservative_leaf_hard_floor(**bad)
        for tok in ("LOW_LM3_DET_CONF", "LOW_LM3_SEG_CONF", "MISSING_LM3_SYMMETRY", "DARK_OXIDIZED_BLADE", "NON_PRIMARY_DUPLICATE", "EXSICCATAE_TAXONOMIC_CONFLICT"):
            self.assertIn(tok, fb)

        dis = dict(self._pristine_kw(), solidity=0.52, bilateral_lobe_symmetry=True, is_archetypal=False, archetype_score=0.35, det_conf=0.54, seg_conf=0.68, bilateral_dice=0.71, si_a=0.26, gi_used_frac=0.80, lamina_curvature=17.5)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dis), [])
        self.assertIn("LOW_LM3_DET_CONF", evaluate_conservative_leaf_hard_floor(**dict(dis, det_conf=0.34)))

        dk = dict(self._pristine_kw(), blade_cie_l_norm=0.31, det_conf=0.51, seg_conf=0.57, bilateral_dice=0.95, archetype_score=0.94, sharpness_10ppm=120.0)
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dk), [])
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(dk, det_conf=0.39, seg_conf=0.92, bilateral_dice=0.94, archetype_score=0.92)), [])
        self.assertEqual(evaluate_conservative_leaf_hard_floor(**dict(dk, det_conf=0.90, seg_conf=0.49, bilateral_dice=0.93, archetype_score=0.89)), [])
        self.assertIn("DARK_OXIDIZED_BLADE", evaluate_conservative_leaf_hard_floor(**dict(dk, blade_cie_l_norm=0.25)))
        self.assertIn("LOW_LM3_SEG_CONF", evaluate_conservative_leaf_hard_floor(**dict(dk, archetype_score=0.80, bilateral_dice=0.87, seg_conf=0.72)))

        # 4-gate Trait Validity Audit + attach_lm3_leaf_quality_attrs + sharpness_10ppm
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "abaxial_cie_l_sheet_delta", "eta2_taxon": np.nan, "eta2_tech_total": np.nan, "n_valid": 42}))[0], "QUARANTINE_INSUFFICIENT_COVERAGE")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "blade_cie_l_q85_sheet_delta", "eta2_taxon": 0.028, "eta2_tech_total": 0.035, "n_valid": 400}))[0], "QUARANTINE_TECH_NUISANCE")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "plant_height_cm", "eta2_taxon": 0.14, "eta2_tech_total": 0.03, "n_valid": 380, "fna_expected_sign": 1, "fna_direction_matches": False, "fna_mw_p": 0.0004, "fna_rank_biserial_r": -0.32}))[0], "QUARANTINE_INVERTED_FNA")
        self.assertEqual(_adjudicate_trait_row(pd.Series({"trait_name": "solidity", "eta2_taxon": 0.42, "eta2_tech_total": 0.02, "n_valid": 620, "kw_p_15sp": 1e-18, "fna_bh_q": 1e-12, "fna_direction_matches": True, "fna_mw_p": 1e-12, "fna_rank_biserial_r": 0.68}))[0], "PASS_BIOLOGICAL")

        inst = SimpleNamespace()
        attach_lm3_leaf_quality_attrs(inst, det_conf=0.81, seg_conf=0.88, b_row=None, g_row=None, ori_ok=True)
        self.assertTrue((not inst.has_lm3_bsym) and (not inst.lm3_gates_pass) and inst.bilateral_dice == 0.0 and inst.si_a == 1.0)

        rng = np.random.default_rng(123)
        crisp = np.full((360, 280, 3), 235, dtype=np.uint8)
        for _ in range(140):
            cv2.circle(crisp, (int(rng.integers(30, 250)), int(rng.integers(40, 320))), int(rng.integers(2, 5)), (45, 70, 40), -1)
        _, s_cr = compute_sheet_sharpness_10ppm(crisp, pixels_per_mm=10.0)
        _, s_bl = compute_sheet_sharpness_10ppm(cv2.GaussianBlur(crisp, (15, 15), 4.0), pixels_per_mm=10.0)
        self.assertTrue(s_cr > 120.0 and s_bl < 40.0)

    def test_upright_mask_persistence_reniform_lw_and_32x360_ect(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tp = Path(tmpdir)
            v_csv, img_o, img_r = tp / "v.csv", tp / "NCU_OBLIQUE.png", tp / "NCU_RENIFORM.png"
            for ip in (img_o, img_r):
                cv2.imwrite(str(ip), np.full((600, 500, 3), 235, dtype=np.uint8))
            pd.DataFrame([{"catalogNumber": "NCU_OBLIQUE", "scientificName": "Packera anonyma", "image_path": str(img_o)}, {"catalogNumber": "NCU_RENIFORM", "scientificName": "Packera aurea", "image_path": str(img_r)}]).to_csv(v_csv, index=False)

            r_dir = tp / "lm3_proj" / "Data" / "Ruler"; r_dir.mkdir(parents=True)
            pd.DataFrame([
                {"filename": "NCU_OBLIQUE__R__10-10-100-500", "ruler_success": True, "conversion_mean": 100.0, "ruler_class_confidence": 95.0, "conversion_determination": "measured_from_ruler"},
                {"filename": "NCU_RENIFORM__R__10-10-100-500", "ruler_success": True, "conversion_mean": 105.0, "ruler_class_confidence": 88.0, "conversion_determination": "predicted_from_megapixels"},
            ]).to_csv(r_dir / "ruler_summary.csv", index=False)
            cals = load_ruler_calibrations(tp / "lm3_proj", min_confidence=0.50)
            self.assertEqual((cals.sources["NCU_OBLIQUE"], cals.sources["NCU_RENIFORM"]), ("measured_from_ruler", "predicted_from_megapixels"))

            pipe = SegmentAndExtractPipeline(vouchers_csv=v_csv, model_weights=Path("models/dummy.pth"), output_dir=tp / "out_data", lm3_project_dir=tp / "lm3_proj", device="cpu", force=True)
            try:
                obl_raw = np.zeros((300, 300), dtype=np.uint8); cv2.ellipse(obl_raw, (150, 150), (95, 36), 45.0, 0, 360, 255, -1)
                obl_up = np.zeros((220, 90), dtype=np.uint8); cv2.ellipse(obl_up, (45, 110), (34, 96), 0.0, 0, 360, 255, -1)
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler", "leaves": [{"crop_bbox_sheet": (100, 100, 400, 400), "lamina_mask": obl_raw, "oriented_mask": obl_up, "angle_cw": -135.0, "write_h5_ect": True}]}])):
                    recs_o, fail_o = pipe.process_voucher("NCU_OBLIQUE", img_o)
                ro = recs_o[0]
                self.assertTrue(fail_o is None and bool(ro["is_calibrated_mm"]) and bool(ro["mask_is_upright"]) and ro["scale_source"] == "ruler_calibrated")
                ys_o, xs_o = np.where(cv2.imread(str(ro["mask_path"]), cv2.IMREAD_GRAYSCALE) > 0)
                self.assertTrue(float(ys_o.max() - ys_o.min()) > 1.8 * float(xs_o.max() - xs_o.min()) and np.load(str(ro["ect_path"])).shape == (32, 360))

                ren = np.zeros((180, 220), dtype=np.uint8); cv2.ellipse(ren, (110, 90), (88, 56), 0.0, 0, 360, 255, -1); cv2.ellipse(ren, (110, 144), (30, 22), 0.0, 0, 360, 0, -1)
                with patch.object(step02, "execute_native_machine3", side_effect=make_mock_machine3_executor(lambda _i, sm: [{"image_stem": next(iter(sm)), "orig_h": 600, "orig_w": 500, "work_scale": 1.0, "cf_px_per_cm_predicted_by_mp": 105.0, "cf_source": "predicted_from_megapixels", "leaves": [{"crop_bbox_sheet": (150, 150, 330, 370), "lamina_mask": ren, "oriented_mask": ren, "landmark_meas": {"blade_length_px": 112.0, "blade_width_px": 176.0}}]}])):
                    recs_r, fail_r = pipe.process_voucher("NCU_RENIFORM", img_r)
                rr = recs_r[0]
                self.assertTrue(fail_r is None and float(rr["aspect_ratio"]) < 0.80 and not bool(rr["is_calibrated_mm"]) and rr["scale_source"] == "mp_estimated" and pd.isna(rr["area_mm2"]))

                conn = open_cloned_test_db(tp / "prov.sqlite")
                try:
                    record_voucher_segmentation_transaction(conn, "NCU_RENIFORM", recs_r, image_path=str(img_r), output_dir=pipe.output_dir)
                    v_cal = conn.execute("SELECT is_calibrated_mm FROM vouchers WHERE catalogNumber='NCU_RENIFORM';").fetchone()[0]
                    el_cal, el_ss = conn.execute("SELECT is_calibrated_mm, scale_source FROM extracted_leaves WHERE catalogNumber='NCU_RENIFORM';").fetchone()
                    self.assertEqual((int(v_cal), int(el_cal), str(el_ss)), (0, 0, "mp_estimated"))
                finally:
                    conn.close()

                # Pre-oriented contour & multi-pinna ECT magnitude
                th = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
                df_pre = pd.read_csv(export_standardized_contour(None, catalog_number="PRE_ORI", leaf_id=1, output_dir=tp / "pre", momocs_outline_xy=np.column_stack([200.0 - 35.0 * np.sin(th), 200.0 + 95.0 * np.cos(th)]), keypoints_31={"lamina_base": (120.0, 120.0, 0.95), "lamina_tip": (280.0, 280.0, 0.95)}))
                self.assertGreater(float(df_pre["y"].max() - df_pre["y"].min()), 2.2 * float(df_pre["x"].max() - df_pre["x"].min()))
                p_u8 = np.zeros((320, 240), dtype=np.uint8)
                cv2.ellipse(p_u8, (120, 80), (42, 48), 0, 0, 360, 255, -1)
                cv2.ellipse(p_u8, (82, 168), (24, 14), 0, 0, 360, 255, -1)
                cv2.ellipse(p_u8, (158, 168), (24, 14), 0, 0, 360, 255, -1)
                t_u8 = np.zeros_like(p_u8); t_u8[:135, :] = p_u8[:135, :]
                self.assertGreater(float(np.max(compute_leaf_ect_descriptor(p_u8, num_dirs=360, num_thresh=32, already_oriented=True))), float(np.max(compute_leaf_ect_descriptor(t_u8, num_dirs=360, num_thresh=32, already_oriented=True))))
                self.assertLess(compute_lm3_shape_metrics(p_u8, angle_cw=0.0)["solidity"], 0.82)
            finally:
                pipe.shutdown()

    def test_narrow_unboxed_overlay_headers_wrap_and_omit_mm(self) -> None:
        self.assertEqual(len(TOL_OKABE_24), 24)
        self.assertEqual(_standardize_packera_species_py("Packera x memmingeri"), "Packera ×memmingeri")
        self.assertEqual(format_icn_taxon_mathtext("Packera × memmingeri", abbreviate_genus=True), r"$\it{P.}$ ×$\it{memmingeri}$")
        self.assertIn(" × ", format_icn_taxon_mathtext("Packera aurea x Packera anonyma"))
        with tempfile.TemporaryDirectory() as tmp_d:
            run_p = Path(tmp_d) / "run_demo"; run_p.mkdir(parents=True)
            narrow_img = run_p / "narrow.png"
            cv2.imwrite(str(narrow_img), np.full((260, 260, 3), 240, dtype=np.uint8))
            with patch.object(cv2, "putText", wraps=cv2.putText) as mock_put:
                ov_list = export_lm3_sheet_diagnostic_overlays(
                    pd.DataFrame([{"catalogNumber": "NCU_UNBOXED", "leaf_id": 1, "species_standardized": "Packera paupercula subsp. pseudotomentosa", "determiner_tier": "Tier_1_Gold", "pixels_per_mm": 12.0, "is_calibrated_mm": False, "scale_source": "tick_lattice_unboxed", "image_path": str(narrow_img)}]),
                    None, None, run_p / "outputs" / "figures",
                )
            self.assertTrue(len(ov_list) == 1 and cv2.imread(str(ov_list[0])).shape[0] - 260 > 64)
            joined = " ".join(str(c.args[1]) for c in mock_put.call_args_list if len(c.args) > 1)
            self.assertTrue("tick_lattice_unboxed" in joined and "px/mm" not in joined)

    @unittest.skipUnless(figures_enabled(), "300-DPI figure plates skipped in --fast / --skip-figures mode")
    def test_canonical_300dpi_png_only_step02_figure_suite(self) -> None:
        taxa_18 = [
            "Packera anonyma", "Packera aurea", "Packera crawfordii", "Packera debilis", "Packera dubia", "Packera glabella",
            "Packera hyperborealis", "Packera indecora", "Packera millefolium", "Packera obovata", "Packera paupercula",
            "Packera paupercula var. savannarum", "Packera paupercula subsp. pseudotomentosa", "Packera plattensis",
            "Packera pseudaurea", "Packera schweinitziana", "Packera tomentosa", "Packera × memmingeri",
        ]
        with tempfile.TemporaryDirectory() as tmp_d:
            tp = Path(tmp_d)
            raw_dir, mask_dir, fig_dir = tp / "raw", tp / "masks", tp / "outputs" / "figures"
            raw_dir.mkdir(); mask_dir.mkdir()
            sheet_img = np.full((360, 280, 3), 242, dtype=np.uint8)
            cv2.rectangle(sheet_img, (20, 40), (120, 180), (65, 115, 70), -1)
            cv2.rectangle(sheet_img, (150, 170), (245, 310), (55, 105, 65), -1)
            sheet_file = raw_dir / "NCU_MULTI_RAMET.jpg"
            cv2.imwrite(str(sheet_file), sheet_img)

            rows = []
            for idx, tx in enumerate(taxa_18):
                for l_idx in ((1, 2) if idx == 0 else (1,)):
                    m_img = np.zeros((110, 90), dtype=np.uint8)
                    cv2.ellipse(m_img, (45, 55), (20 + (idx % 4) * 2, 38), 0, 0, 360, 255, -1)
                    m_p = mask_dir / f"CAT_{idx:02d}_L{l_idx}.png"
                    cv2.imwrite(str(m_p), m_img)
                    rows.append({
                        "catalogNumber": "NCU_MULTI_RAMET" if idx == 0 else f"CAT_{idx:02d}", "leaf_id": l_idx, "plant_individual_id": l_idx if idx == 0 else 1,
                        "species_standardized": tx, "determiner_tier": "Tier_1_Gold", "is_type_specimen": (idx == 0 and l_idx == 1),
                        "leaf_zone": "cauline" if (idx % 3 == 0 and l_idx == 2) else "basal", "solidity": 0.72 + 0.01 * (idx % 12),
                        "aspect_ratio": 0.78 if idx == 1 else (1.35 + 0.08 * (idx % 10)), "archetype_score": 0.92, "pixels_per_mm": 11.5,
                        "is_calibrated_mm": True, "scale_source": "ruler_ocr", "mask_path": str(m_p), "image_path": str(sheet_file) if idx == 0 else "",
                        "bbox_x1": 20 if l_idx == 1 else 150, "bbox_y1": 40 if l_idx == 1 else 170, "bbox_x2": 120 if l_idx == 1 else 245, "bbox_y2": 180 if l_idx == 1 else 310,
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
                    self.assertTrue(abs(dpi_x - 300.0) <= 2.0 and abs(dpi_y - 300.0) <= 2.0)
            self.assertGreaterEqual(len(list((fig_dir / "ect_overlays").glob("*.png"))), 18)
            self.assertGreaterEqual(len(list((fig_dir / "lm3_sheet_overlays").glob("*.png"))), 1)


if __name__ == "__main__":
    unittest.main()
