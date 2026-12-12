#!/usr/bin/env python3
"""Step 02 anatomical shoot zonation, organ-pole ray tracing, CPU rescorer, bbox photometry, and bipinnatisect rescue tests."""

from __future__ import annotations

import math
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import load_step02_records_from_db, record_voucher_segmentation_transaction
from plantmatics.core.db.schema.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from plantmatics.vision.sidecars.capitulum_phenology_classifier import VOUCHER_ANTHESIS, VOUCHER_FRUIT
from plantmatics.vision.morphology.organ_crown_metrics import classify_leaf_zone_anatomical
from plantmatics.vision.rescore_and_audit.rescore_step02_qc_and_zones import rescore_tier_a_leaves
from plantmatics.figures.vision_plates.step02_fig_ect_exemplars import filter_canonical_cauline_exemplar_pool


def _make_cordate_mask(shape: tuple[int, int] = (100, 80)) -> np.ndarray:
    h, w = shape
    sx, sy, cx = w / 180.0, h / 220.0, w // 2
    mask = np.zeros(shape, dtype=np.uint8)
    cv2.ellipse(mask, (cx, int(round(92 * sy))), (max(2, int(round(52 * sx))), max(2, int(round(70 * sy)))), 0, 0, 360, 255, -1)
    r_aur = max(2, int(round(28 * min(sx, sy))))
    for dx in (-26, 26):
        cv2.circle(mask, (cx + int(round(dx * sx)), int(round(166 * sy))), r_aur, 255, -1)
    cv2.fillPoly(mask, [np.array([[cx, int(round(152 * sy))], [cx - int(round(18 * sx)), h - 1], [cx + int(round(18 * sx)), h - 1]], dtype=np.int32)], 0)
    return mask


class TestStep02ShootZonationAndRescorer(unittest.TestCase):
    """Organ-pole ray tracing, shape-decoupled anatomical leaf_zone, V-fold/cuneate invariance, and CPU rescorer."""

    def test_organ_poles_shape_decoupled_vfold_and_cuneate_180_invariance(self) -> None:
        # 1. Shape-decoupled rosette (high AR basal leaves) + sessile upper stem
        caps, roots = [(200, 480, 250, 520)], [(2000, 480, 2080, 520)]
        sd_leaves = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_petiole_tip": (495.0, 1995.0), "p_base_sheet": (480.0, 1980.0), "p_apex_sheet": (415.0, 1915.0), "blade_length_px": 92.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 21.0},
            {"leaf_id": 2, "plant_individual_id": 0, "p_petiole_tip": (505.0, 1995.0), "p_base_sheet": (520.0, 1980.0), "p_apex_sheet": (585.0, 1915.0), "blade_length_px": 92.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 21.0},
            {"leaf_id": 3, "plant_individual_id": 0, "p_petiole_tip": (500.0, 2010.0), "p_base_sheet": (500.0, 2030.0), "p_apex_sheet": (500.0, 2120.0), "blade_length_px": 90.0, "aspect_ratio": 4.6, "area_px": 450.0, "has_petiole_mask": True, "petiole_length_px": 20.0},
            {"leaf_id": 4, "plant_individual_id": 0, "p_petiole_tip": (500.0, 1432.0), "p_base_sheet": (518.0, 1420.0), "p_apex_sheet": (590.0, 1365.0), "blade_length_px": 90.0, "aspect_ratio": 3.4, "area_px": 780.0, "has_petiole_mask": True, "petiole_length_px": 22.0},
        ]
        z_sd = classify_leaf_zone_anatomical(sd_leaves, crowns_by_pid={0: (500.0, 2000.0)}, capitula_detections=caps, root_boxes=roots)
        self.assertEqual([z_sd[k]["leaf_zone"] for k in (1, 2, 3, 4)], ["basal", "basal", "basal", "cauline"])

        # 2. Four organ-pole cases: inverted, sterile tuft, clipped stem, multi-plant
        z1 = classify_leaf_zone_anatomical(
            [{"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (723.0, 349.0), "p_apex_sheet": (640.0, 480.0), "p_petiole_tip": (760.0, 245.0), "blade_length_px": 155.0, "has_petiole_mask": True},
             {"leaf_id": 4, "plant_individual_id": 0, "p_base_sheet": (1085.0, 1061.0), "p_apex_sheet": (1165.0, 1185.0), "blade_length_px": 148.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.02}],
            crowns_by_pid={0: (781.0, 206.0)}, rosette_centroids_by_pid={0: (980.0, 920.0)}, root_boxes=[((160, 740, 235, 820), 0.88, 7)], capitula_detections=[(1520, 1280, 1620, 1360)],
        )
        self.assertEqual([z1[2]["leaf_zone"], z1[4]["leaf_zone"]], ["basal", "cauline"])
        z2 = classify_leaf_zone_anatomical(
            [{"leaf_id": 1, "plant_individual_id": 0, "p_base_sheet": (855.0, 1910.0), "p_apex_sheet": (845.0, 1730.0), "p_petiole_tip": (860.0, 1995.0), "ray_dir": (0.04, 0.999), "blade_length_px": 180.0, "has_petiole_mask": True},
             {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (820.0, 1580.0), "p_apex_sheet": (790.0, 1370.0), "p_petiole_tip": (832.0, 1665.0), "ray_dir": (0.09, 0.996), "blade_length_px": 210.0, "has_petiole_mask": True},
             {"leaf_id": 3, "plant_individual_id": 0, "p_base_sheet": (910.0, 1595.0), "p_apex_sheet": (945.0, 1390.0), "p_petiole_tip": (895.0, 1680.0), "ray_dir": (-0.09, 0.996), "blade_length_px": 205.0, "has_petiole_mask": True}],
            crowns_by_pid={0: (863.0, 2027.0)}, root_boxes=[((1980, 810, 2080, 915), 0.91, 7)], capitula_detections=[],
        )
        self.assertEqual([z2[k]["leaf_zone"] for k in (1, 2, 3)], ["basal", "basal", "basal"])
        z3 = classify_leaf_zone_anatomical(
            [{"leaf_id": 10 + i, "plant_individual_id": 0, "p_base_sheet": (400.0, float(y)), "p_apex_sheet": (455.0, float(y - 70)), "blade_length_px": 88.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.0} for i, y in enumerate((1280, 920, 610))],
            crowns_by_pid={}, root_boxes=[], capitula_detections=[(240.0, 380.0, 280.0, 420.0)],
        )
        self.assertEqual([z3[k]["leaf_zone"] for k in (10, 11, 12)], ["cauline", "cauline", "cauline"])
        z4 = classify_leaf_zone_anatomical(
            [{"leaf_id": 1, "plant_individual_id": 0, "p_base_sheet": (1340.0, 1820.0), "p_apex_sheet": (1240.0, 1690.0), "p_petiole_tip": (1365.0, 1870.0), "blade_length_px": 165.0, "has_petiole_mask": True},
             {"leaf_id": 2, "plant_individual_id": 0, "p_base_sheet": (1360.0, 920.0), "p_apex_sheet": (1450.0, 810.0), "blade_length_px": 140.0, "has_petiole_mask": False, "petiole_to_blade_ratio": 0.02},
             {"leaf_id": 3, "plant_individual_id": 1, "p_base_sheet": (380.0, 740.0), "p_apex_sheet": (220.0, 780.0), "p_petiole_tip": (435.0, 728.0), "blade_length_px": 165.0, "has_petiole_mask": True},
             {"leaf_id": 4, "plant_individual_id": 1, "p_base_sheet": (500.0, 755.0), "p_apex_sheet": (650.0, 810.0), "p_petiole_tip": (448.0, 730.0), "blade_length_px": 160.0, "has_petiole_mask": True},
             {"leaf_id": 5, "plant_individual_id": 1, "p_base_sheet": (442.0, 650.0), "p_apex_sheet": (440.0, 480.0), "p_petiole_tip": (442.0, 720.0), "blade_length_px": 170.0, "has_petiole_mask": True}],
            crowns_by_pid={0: (1370.0, 1890.0), 1: (442.0, 725.0)}, root_boxes=[((1870, 1330, 1960, 1420), 0.90, 7)], capitula_detections=[(380, 1310, 470, 1410)],
        )
        self.assertEqual([z4[k]["leaf_zone"] for k in (1, 2, 3, 4, 5)], ["basal", "cauline", "basal", "basal", "basal"])

        # 3. V-folded petiole rescue, s_dev bijection, canonical cauline exemplar filter, & shape-free cuneate 180-deg invariance
        z_vf = classify_leaf_zone_anatomical(
            [{"leaf_id": 1, "plant_individual_id": 0, "p_petiole_tip": (620.0, 420.0), "p_base_sheet": (690.0, 360.0), "p_apex_sheet": (760.0, 290.0), "blade_length_px": 100.0, "blade_width_px": 56.0, "petiole_length_px": 92.0, "petiole_width_px": 4.2, "petiole_to_blade_ratio": 0.92, "basal_cordate_index": 0.04, "has_petiole_mask": True},
             {"leaf_id": 2, "plant_individual_id": 0, "p_petiole_tip": (505.0, 2120.0), "p_base_sheet": (540.0, 2060.0), "p_apex_sheet": (590.0, 1980.0), "blade_length_px": 96.0, "blade_width_px": 54.0, "petiole_length_px": 84.0, "petiole_width_px": 4.0, "petiole_to_blade_ratio": 0.875, "basal_cordate_index": 0.05, "has_petiole_mask": True},
             {"leaf_id": 3, "plant_individual_id": 0, "p_petiole_tip": (498.0, 1880.0), "p_base_sheet": (498.0, 1880.0), "p_apex_sheet": (450.0, 1800.0), "blade_length_px": 82.0, "blade_width_px": 34.0, "petiole_length_px": 3.0, "petiole_width_px": 16.0, "petiole_to_blade_ratio": 0.036, "basal_cordate_index": 0.28, "has_petiole_mask": False}],
            crowns_by_pid={0: (500.0, 2180.0)}, capitula_detections=[(740.0, 350.0, 780.0, 390.0)],
        )
        self.assertEqual([z_vf[k]["leaf_zone"] for k in (1, 2, 3)], ["basal", "basal", "cauline"])
        self.assertTrue((1.0 - z_vf[1]["leaf_zone_confidence"]) < 0.40 and z_vf[3]["leaf_zone_confidence"] > 0.65)
        c_cand = pd.DataFrame([
            {"leaf_id": 1, "leaf_zone_confidence": 0.78, "petiole_to_blade_ratio": 0.34, "dist_from_crown_norm": 0.45, "cy_rel_plant_bbox": 0.40, "capitula_count": 10, "ar_clean": 2.2, "solidity_clean": 0.82},
            {"leaf_id": 2, "leaf_zone_confidence": 0.88, "petiole_to_blade_ratio": 0.08, "dist_from_crown_norm": 0.62, "cy_rel_plant_bbox": 0.28, "capitula_count": 15, "ar_clean": 3.4, "solidity_clean": 0.76},
        ])
        self.assertEqual((list(filter_canonical_cauline_exemplar_pool(c_cand.iloc[:1])["leaf_id"]), list(filter_canonical_cauline_exemplar_pool(c_cand)["leaf_id"])), ([], [2]))

        cun = [
            {"leaf_id": 1, "plant_individual_id": 0, "p_petiole_tip": (495.0, 2010.0), "p_base_sheet": (495.0, 2010.0), "p_apex_sheet": (430.0, 1930.0), "blade_length_px": 100.0, "petiole_width_px": 24.0, "blade_width_px": 32.0, "petiole_to_blade_ratio": 0.0, "basal_cordate_index": -0.35, "has_petiole_mask": False},
            {"leaf_id": 2, "plant_individual_id": 0, "p_petiole_tip": (510.0, 2005.0), "p_base_sheet": (510.0, 2005.0), "p_apex_sheet": (575.0, 1925.0), "blade_length_px": 100.0, "petiole_width_px": 24.0, "blade_width_px": 32.0, "petiole_to_blade_ratio": 0.0, "basal_cordate_index": -0.32, "has_petiole_mask": False},
            {"leaf_id": 3, "plant_individual_id": 0, "p_petiole_tip": (500.0, 1320.0), "p_base_sheet": (500.0, 1320.0), "p_apex_sheet": (555.0, 1250.0), "blade_length_px": 85.0, "petiole_to_blade_ratio": 0.0, "basal_cordate_index": 0.30, "has_petiole_mask": False},
        ]
        z_cun = classify_leaf_zone_anatomical(cun, capitula_detections=[(380.0, 480.0, 420.0, 520.0)])
        z_cor = classify_leaf_zone_anatomical([dict(r, petiole_to_blade_ratio=1.25, petiole_width_px=3.0, basal_cordate_index=0.35) for r in cun], capitula_detections=[(380.0, 480.0, 420.0, 520.0)])
        rot180 = [dict(r, p_petiole_tip=(1000.0 - r["p_petiole_tip"][0], 2400.0 - r["p_petiole_tip"][1]), p_base_sheet=(1000.0 - r["p_base_sheet"][0], 2400.0 - r["p_base_sheet"][1]), p_apex_sheet=(1000.0 - r["p_apex_sheet"][0], 2400.0 - r["p_apex_sheet"][1])) for r in cun]
        z_rot = classify_leaf_zone_anatomical(rot180, capitula_detections=[(1980.0, 480.0, 2020.0, 520.0)])
        self.assertEqual([z_cun[k]["leaf_zone"] for k in (1, 2, 3)], ["basal", "basal", "cauline"])
        for k in (1, 2, 3):
            self.assertEqual(z_cun[k]["s_dev"], z_cor[k]["s_dev"])
            self.assertAlmostEqual(z_cun[k]["s_dev"], z_rot[k]["s_dev"], places=4)

    def test_cpu_rescorer_qc_zones_photometry_dissected_rescue_and_multipid_roundtrip(self) -> None:
        """Single cloned SQLite DB verifies QC/zone rescore, missing-crop preservation, bbox photometry, zero-leaf bipinnatisect rescue, and multi-pid roundtrip."""
        with tempfile.TemporaryDirectory() as tmp_d:
            data_dir = Path(tmp_d) / "data"
            for sub in ("raw_vouchers", "masks", "ect", "contours", "tables"):
                (data_dir / sub).mkdir(parents=True, exist_ok=True)
            db_file = data_dir / "plantmatics.sqlite"
            man_csv = data_dir / "tables" / "extracted_leaf_manifest.csv"

            # Masks & sheets for RESC_1 (QC/zone), PHOT_1 (missing-crop preserve), BBOX_1 (bbox photometry + abaxial), MILLE_1 (dissected rescue)
            m1 = np.zeros((150, 110), dtype=np.uint8); cv2.ellipse(m1, (55, 75), (30, 54), 0, 0, 360, 255, -1)
            m2 = m1.copy(); m2[:, :53] = 0
            m3 = np.zeros((130, 96), dtype=np.uint8); cv2.ellipse(m3, (48, 65), (22, 46), 0, 0, 360, 255, -1)
            p_m1, p_m2, p_m3 = data_dir / "masks" / "R1.png", data_dir / "masks" / "R2.png", data_dir / "masks" / "R3.png"
            cv2.imwrite(str(p_m1), m1); cv2.imwrite(str(p_m2), m2); cv2.imwrite(str(p_m3), m3)

            img_phot = data_dir / "raw_vouchers" / "PHOT_1.png"
            cv2.imwrite(str(img_phot), np.full((200, 300, 3), 240, dtype=np.uint8))
            mp_phot = data_dir / "masks" / "PHOT_1_leaf1.png"
            m_ph = np.zeros((80, 60), dtype=np.uint8); cv2.ellipse(m_ph, (30, 40), (16, 26), 0, 0, 360, 255, -1)
            cv2.imwrite(str(mp_phot), m_ph)

            sh_bb = np.full((300, 400, 3), (234, 238, 240), dtype=np.uint8)
            cord_sm, oval_sm = _make_cordate_mask((100, 80)), np.zeros((100, 80), dtype=np.uint8)
            cv2.ellipse(oval_sm, (40, 50), (24, 38), 0, 0, 360, 255, -1)
            boxes = [(20, 40, 100, 140), (110, 40, 190, 140), (200, 40, 280, 140), (290, 40, 370, 140)]
            bb_mps = []
            for idx, ((x1, y1, x2, y2), mi, bgr_i) in enumerate(zip(boxes, [cord_sm, oval_sm, oval_sm, oval_sm], [(46, 90, 56)] * 3 + [(200, 202, 200)]), start=1):
                sh_bb[y1:y2, x1:x2][mi > 0] = bgr_i
                mp = data_dir / "masks" / f"BBOX_1_leaf{idx}.png"
                cv2.imwrite(str(mp), mi); bb_mps.append(str(mp))
            img_bb = data_dir / "raw_vouchers" / "BBOX_1.png"
            cv2.imwrite(str(img_bb), sh_bb)

            sh_mil = np.full((600, 500, 3), 240, dtype=np.uint8)
            cv2.rectangle(sh_mil, (246, 260), (254, 490), (45, 85, 40), -1)
            for yy in (290, 335, 380, 425, 465):
                cv2.ellipse(sh_mil, (215, yy), (32, 8), 0, 0, 360, (45, 85, 40), -1)
                cv2.ellipse(sh_mil, (285, yy), (32, 8), 0, 0, 360, (45, 85, 40), -1)
            img_mil = data_dir / "raw_vouchers" / "MILLE_1.png"
            cv2.imwrite(str(img_mil), sh_mil)

            conn = open_cloned_test_db(db_file)
            try:
                self.assertEqual(int(conn.execute("PRAGMA user_version;").fetchone()[0]), PLANTMATICS_SCHEMA_USER_VERSION)
                cjson = "[[55.0,129.0],[25.0,75.0],[55.0,21.0],[85.0,75.0]]"
                with conn:
                    conn.executemany(
                        "INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, determiner_tier, qc_status, failure_reason, image_path, pixels_per_mm, is_calibrated_mm) VALUES (?, ?, ?, 'Tier_1_Gold', ?, ?, ?, ?, ?);",
                        [("RESC_1", "Packera dubia", "Packera dubia", "PASS", None, None, None, 0),
                         ("PHOT_1", "Packera dubia", "Packera dubia", "PASS", None, str(img_phot), None, 1),
                         ("BBOX_1", "Packera aurea", "Packera aurea", "PASS", None, str(img_bb), 10.0, 1),
                         ("MILLE_1", "Packera millefolium", "Packera millefolium", "FAILED_QC", "no_leaves_detected", str(img_mil), None, 0)],
                    )
                    conn.executemany("INSERT INTO plant_individuals (catalogNumber, plant_individual_id, crown_x, crown_y, plant_height_px, is_bent_stem) VALUES (?, 0, ?, ?, ?, 0);", [("RESC_1", 500.0, 2200.0, 1600.0), ("PHOT_1", 150.0, 170.0, 140.0), ("BBOX_1", 200.0, 260.0, 500.0)])
                    conn.executemany("INSERT INTO voucher_reproductive_phenology (catalogNumber, plant_individual_id, capitula_count) VALUES (?, 0, ?);", [("RESC_1", 6), ("PHOT_1", 2), ("BBOX_1", 4)])
                    conn.executemany(
                        "INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, leaf_zone, leaf_zone_confidence, dist_from_crown_norm, solidity, circularity, aspect_ratio, blade_length_px, petiole_length_px, petiole_to_blade_ratio, area_px, midrib_angle_deg, pixels_per_mm, is_calibrated_mm, scale_source, bilateral_dice, si_a, lm3_gates_pass, n_lamina_components, cy_rel_plant_bbox, mask_path, mask_is_upright, crop_path, contour_xy_json, blade_cie_l_norm, blade_cie_l_sd, bbox_x1, bbox_y1, bbox_x2, bbox_y2) VALUES (?, 0, ?, 'basal', ?, ?, ?, ?, ?, ?, ?, ?, ?, 0.0, ?, ?, ?, ?, ?, 1, 1, ?, ?, 1, NULL, ?, ?, ?, ?, ?, ?, ?);",
                        [
                            ("RESC_1", 1, 0.92, 0.05, 0.94, 0.85, 1.80, 95.0, 75.0, 0.79, 4500.0, None, 0, None, 0.94, 0.03, 0.95, str(p_m1), cjson, None, None, None, None, None, None),
                            ("RESC_1", 2, 0.90, 0.06, 0.93, 0.80, 3.60, 95.0, 70.0, 0.74, 2250.0, None, 0, None, 0.82, 0.12, 0.93, str(p_m2), cjson, None, None, None, None, None, None),
                            ("RESC_1", 3, 0.70, 0.20, 0.92, 0.82, 2.09, 80.0, 16.0, 0.20, 2800.0, None, 0, None, 0.93, 0.04, 0.62, str(p_m3), cjson, None, None, None, None, None, None),
                            ("PHOT_1", 1, 0.90, 0.05, 0.94, 0.84, 1.62, 52.0, 30.0, 0.58, 1300.0, None, 1, None, 0.95, 0.02, 0.85, str(mp_phot), cjson, 0.712, 0.045, None, None, None, None),
                            *[("BBOX_1", idx, 0.92, 0.05, 0.90, 0.80, 1.50, 80.0, 50.0, 0.62, 2200.0, 10.0, 1, "ruler_calibrated", 0.94, 0.02, 0.95, mp, cjson, None, None, x1, y1, x2, y2) for idx, ((x1, y1, x2, y2), mp) in enumerate(zip(boxes, bb_mps), start=1)],
                        ],
                    )
            finally:
                conn.close()

            pd.DataFrame(
                [{"catalogNumber": "RESC_1", "plant_individual_id": 0, "leaf_id": i, "leaf_zone": "basal"} for i in (1, 2, 3)]
                + [{"catalogNumber": "PHOT_1", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "blade_cie_l_norm": 0.712, "blade_cie_l_sd": 0.045}]
                + [{"catalogNumber": "BBOX_1", "plant_individual_id": 0, "leaf_id": i, "leaf_zone": "basal"} for i in range(1, 5)]
            ).to_csv(man_csv, index=False)

            st = rescore_tier_a_leaves(db_path=db_file, data_dir=data_dir, manifest_csv=man_csv, recompute_photometry=True, workers=1)
            self.assertTrue(st["total"] == 9 and st["photometry_recomputed"] >= 4 and st["rescued_dissected_leaves"] == 1)
            self.assertTrue((data_dir / "masks" / "MILLE_1_dissected_leaf_1.png").is_file() and np.load(str(data_dir / "ect" / "MILLE_1_dissected_leaf_1_ect.npy")).shape == (32, 360) and len(pd.read_csv(data_dir / "contours" / "MILLE_1_dissected_leaf_1.csv")) == 120)

            man = pd.read_csv(man_csv).set_index(["catalogNumber", "leaf_id"])
            self.assertTrue(bool(man.loc[("RESC_1", 1), "efa_qc_pass"]) and not bool(man.loc[("RESC_1", 2), "efa_qc_pass"]) and "LONGITUDINAL_MARGIN_CREASE" in str(man.loc[("RESC_1", 2), "qc_flag_reason"]))
            self.assertEqual((str(man.loc[("RESC_1", 1), "leaf_zone"]), str(man.loc[("RESC_1", 3), "leaf_zone"])), ("basal", "cauline"))
            self.assertAlmostEqual(float(man.loc[("PHOT_1", 1), "blade_cie_l_norm"]), 0.712, places=5)
            self.assertAlmostEqual(float(man.loc[("PHOT_1", 1), "blade_cie_l_sd"]), 0.045, places=5)
            self.assertTrue(float(man.loc[("BBOX_1", 1), "basal_cordate_index"]) > 0.05 and bool(man.loc[("BBOX_1", 4), "is_abaxial_pressed_leaf"]))

            # Multi-pid SQLite roundtrip on same DB
            new16 = {"blade_cie_l_q85_sheet_delta": -18.5, "basal_zone_cie_l_delta": -12.4, "is_abaxial_pressed_leaf": False, "abaxial_cie_l_sheet_delta": None, "base_angle_deg": 108.5, "apex_angle_deg": 74.2, "lamina_curvature": 9.4, "lamina_trace_length_px": 142.6, "basal_cordate_index": 0.19, "margin_serration_index": 0.042, "margin_tooth_acuteness": 1.35, "terminal_lobe_area_frac": 0.62, "bbox_x1": 25, "bbox_y1": 45, "bbox_x2": 185, "bbox_y2": 245}
            with sqlite3.connect(str(db_file)) as c2:
                c2.row_factory = sqlite3.Row
                c2.execute("INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, determiner_tier) VALUES ('MPID_1', 'Packera aurea', 'Packera aurea', 'Tier_1_Gold');")
                ext_r = [
                    {"catalogNumber": "MPID_1", "plant_individual_id": 0, "leaf_id": 1, "solidity": 0.91, "pixels_per_mm": 10.0, "is_calibrated_mm": True, "contour_xy_json": "[[10,20],[20,10],[30,20]]", **new16},
                    {"catalogNumber": "MPID_1", "plant_individual_id": 1, "leaf_id": 2, "solidity": 0.88, "pixels_per_mm": 10.0, "is_calibrated_mm": True, "contour_xy_json": "[[12,22],[22,12],[32,22]]", **{**new16, "is_abaxial_pressed_leaf": True, "abaxial_cie_l_sheet_delta": -19.2, "bbox_x1": 220, "bbox_x2": 360}},
                ]
                r_pid = {0: {"capitula_count": 7, "corymb_head_count_est": 11, "AR_inv": 1.45}, 1: {"capitula_count": 4, "corymb_head_count_est": 6, "AR_inv": 1.18}}
                p_pid = {0: {"total_capitula": 7, "n_anthesis": 5, "n_fruiting": 2, "voucher_phenological_state": VOUCHER_ANTHESIS, "radiate_head_fraction": 0.85}, 1: {"total_capitula": 4, "n_anthesis": 0, "n_fruiting": 4, "voucher_phenological_state": VOUCHER_FRUIT, "radiate_head_fraction": 0.0}}
                record_voucher_segmentation_transaction(c2, "MPID_1", ext_r, repro_record=r_pid[0], pheno_record=p_pid[0], repro_by_pid=r_pid, pheno_by_pid=p_pid, output_dir=data_dir)
                res_p = load_step02_records_from_db(c2, ["MPID_1"], include_by_pid=True)
                ext_ld = {int(r["plant_individual_id"]): r for r in res_p[0]["MPID_1"]}
                self.assertTrue(set(ext_ld.keys()) == {0, 1} and bool(ext_ld[1]["is_abaxial_pressed_leaf"]) and math.isclose(float(ext_ld[1]["abaxial_cie_l_sheet_delta"]), -19.2, abs_tol=1e-3))
                self.assertAlmostEqual(float(ext_ld[0]["terminal_lobe_area_frac"]), 0.62, places=3)


if __name__ == "__main__":
    unittest.main()
