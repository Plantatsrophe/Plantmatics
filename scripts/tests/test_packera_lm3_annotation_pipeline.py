#!/usr/bin/env python3
"""Unit tests for Packera LM3 lower-lobe recovery and YOLO-det/seg/pose dataset writers."""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_lm3_dataset_writer import (
    write_dataset_yamls,
    write_yolo_det_sample,
    write_yolo_seg_and_pose_sample,
)
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import (
    LM3_KPT_NAMES,
    LM3_WHITE_PAD_FRAC,
    recover_lyrate_lower_lobes,
)


class TestPackeraLM3AnnotationPipeline(unittest.TestCase):
    """Verify CIELAB lower-lobe recovery, clutter rejection, and exact LM3 YOLO-det/seg/pose export."""

    def test_recover_lyrate_lower_lobes_and_reject_sibling_clutter(self) -> None:
        """CIELAB-matched lateral pinnae join Leaf, Petiole trims below lowest lobe, and neighboring clutter is excluded."""
        h, w = 360, 260
        crop = np.full((h, w, 3), 235, dtype=np.uint8)
        spec_m = np.zeros((h, w), dtype=np.uint8)
        leaf_orig = np.zeros((h, w), dtype=np.uint8)
        pet_orig = np.zeros((h, w), dtype=np.uint8)
        other_m = np.zeros((h, w), dtype=np.uint8)

        # Terminal lobe (green-olive pressed leaf tissue) centered at (130, 95)
        cv2.ellipse(leaf_orig, (130, 95), (46, 54), 0, 0, 360, 255, -1)
        # Petiole/rachis running downward from y=145 to y=310
        cv2.rectangle(pet_orig, (126, 145), (134, 310), 255, -1)
        # Pair of authentic lower lateral pinnae at y=180..215 flanking rachis
        pinnae = np.zeros((h, w), dtype=np.uint8)
        cv2.ellipse(pinnae, (104, 195), (22, 13), 0, 0, 360, 255, -1)
        cv2.ellipse(pinnae, (156, 198), (22, 13), 0, 0, 360, 255, -1)
        # Neighboring overlapping dark leaf near right edge -> must be rejected!
        cv2.ellipse(other_m, (215, 220), (35, 45), 0, 0, 360, 255, -1)

        spec_m = ((leaf_orig > 0) | (pet_orig > 0) | (pinnae > 0) | (other_m > 0)).astype(np.uint8) * 255
        crop[(leaf_orig > 0) | (pet_orig > 0) | (pinnae > 0)] = (58, 105, 72)
        crop[other_m > 0] = (30, 45, 95)

        kps = {
            "lamina_tip": (130.0, 41.0, 0.96),
            "apex_left": (118.0, 52.0, 0.92),
            "apex_center": (130.0, 41.0, 0.95),
            "apex_right": (142.0, 52.0, 0.92),
            **{f"midvein_{i}": (130.0, 45.0 + i * (100.0 / 14.0), 0.94) for i in range(15)},
            "base_left": (112.0, 142.0, 0.91),
            "base_center": (130.0, 149.0, 0.94),
            "base_right": (148.0, 142.0, 0.91),
            "lamina_base": (130.0, 149.0, 0.96),
            **{f"petiole_{i}": (130.0, 149.0 + i * (161.0 / 4.0), 0.93) for i in range(5)},
            "petiole_tip": (130.0, 310.0, 0.95),
            "width_left": (84.0, 95.0, 0.94),
            "width_right": (176.0, 95.0, 0.94),
        }

        rec = recover_lyrate_lower_lobes(crop, spec_m, leaf_orig, pet_orig, other_m, kps)
        self.assertIsNotNone(rec)
        assert rec is not None
        self.assertGreaterEqual(rec["n_lobes"], 2)
        self.assertGreater(rec["added_area_frac"], 0.10)
        # Single connected component invariant (matches LM3 build_instances)
        n_cc, _, _, _ = cv2.connectedComponentsWithStats((rec["leaf_mask_new"] > 0).astype(np.uint8), 8)
        self.assertEqual(n_cc - 1, 1)
        # Neighboring organ strictly excluded
        self.assertEqual(int(np.count_nonzero((rec["leaf_mask_new"] > 0) & (other_m > 0))), 0)
        # lamina_base shifted down below lower pinnae (~y=205..215) & remaining petiole trimmed shorter
        self.assertGreater(rec["kps_new"]["lamina_base"][1], 195.0)
        self.assertLess(rec["new_petiole_px"], rec["old_petiole_px"] - 40.0)
        self.assertIsNotNone(rec["pet_mask_new"])
        # Left/right handedness preserved
        self.assertLess(rec["kps_new"]["width_left"][0], rec["kps_new"]["width_right"][0])

    def test_yolo_det_seg_pose_writers_match_lm3_specs(self) -> None:
        """Writers must emit exact 9-class det, 3-class seg, and 31-kpt 10%-white-padded pose labels."""
        with tempfile.TemporaryDirectory() as tmp_d:
            out_root = Path(tmp_d) / "ds"
            yamls = write_dataset_yamls(out_root)
            pose_cfg = yaml.safe_load(yamls["pose"].read_text(encoding="utf-8"))
            self.assertEqual(pose_cfg["kpt_shape"], [31, 3])
            self.assertEqual(len(pose_cfg["flip_idx"]), 31)

            sheet = np.full((600, 400, 3), 240, dtype=np.uint8)
            write_yolo_det_sample(out_root, "train", "SHEET1", sheet, [(0, 40, 80, 180, 320), (4, 220, 40, 290, 110)])
            det_lines = (out_root / "yolo_det" / "labels" / "train" / "SHEET1.txt").read_text().strip().splitlines()
            self.assertEqual(len(det_lines), 2)

            crop = np.full((200, 150, 3), 240, dtype=np.uint8)
            leaf_m = np.zeros((200, 150), dtype=np.uint8)
            cv2.ellipse(leaf_m, (75, 100), (40, 70), 0, 0, 360, 255, -1)
            kps_caul = {nm: (75.0, 100.0, 0.9) for nm in LM3_KPT_NAMES}
            for i in range(5):
                kps_caul[f"petiole_{i}"] = (0.0, 0.0, 0.0)
            kps_caul["petiole_tip"] = (0.0, 0.0, 0.0)

            seg_img, pose_img = write_yolo_seg_and_pose_sample(
                out_root, "val", "V1__det1", crop, leaf_m, None, None, kps_caul,
            )
            self.assertIsNotNone(seg_img)
            self.assertIsNotNone(pose_img)
            p_arr = cv2.imread(str(pose_img))
            self.assertEqual(p_arr.shape[0], 200 + 2 * round(200 * LM3_WHITE_PAD_FRAC))
            self.assertEqual(p_arr.shape[1], 150 + 2 * round(150 * LM3_WHITE_PAD_FRAC))

            seg_lines = (out_root / "yolo_seg" / "labels" / "val" / "V1__det1.txt").read_text().strip().splitlines()
            self.assertEqual(len(seg_lines), 1)
            self.assertTrue(seg_lines[0].startswith("0 "))

            pose_toks = (out_root / "yolo_pose" / "labels" / "val" / "V1__det1.txt").read_text().strip().split()
            self.assertEqual(len(pose_toks), 5 + 31 * 3)
            # petiole_0..4 (idx 23..27) and petiole_tip (idx 28) must have visibility 0
            for k_i in range(23, 29):
                self.assertEqual(pose_toks[5 + k_i * 3 + 2], "0")

    def test_dissected_and_unified_r35_edit_application(self) -> None:
        """Dissected expand/drop/promote and lw_to_partial demotions must compose without dropping expanded targets."""
        from scripts.annotation_and_training.build_packera_r35_unified_dataset import apply_unified_r35_edits

        base_dets = [
            {"detection_id": 1, "cid": 0, "cls_name": "Leaf_WHOLE", "box": [10.0, 10.0, 50.0, 50.0]},
            {"detection_id": 2, "cid": 0, "cls_name": "Leaf_WHOLE", "box": [20.0, 60.0, 48.0, 90.0]},
            {"detection_id": 3, "cid": 1, "cls_name": "Leaf_PARTIAL", "box": [100.0, 100.0, 140.0, 150.0]},
            {"detection_id": 4, "cid": 0, "cls_name": "Leaf_WHOLE", "box": [200.0, 200.0, 250.0, 250.0]},
            {"detection_id": 5, "cid": 7, "cls_name": "Roots", "box": [10.0, 300.0, 90.0, 380.0]},
        ]
        dissected_props = [
            {"kind": "lobe_expand", "detection_id": 1, "box": [8.0, 8.0, 60.0, 95.0], "absorbed_dids": [2]},
            {"kind": "frond_promote", "detection_id": 3, "box": [95.0, 95.0, 180.0, 190.0], "absorbed_dids": [3]},
        ]
        partial_props = [
            {"kind": "part_lobe", "detection_id": 4, "box": [200.0, 200.0, 250.0, 250.0]},
        ]
        out = apply_unified_r35_edits(base_dets, dissected_props, partial_props)
        cids = sorted(t[0] for t in out)
        # Expected: det 1 expanded (cid 0), det 2 absorbed, det 3 promoted (cid 0), det 4 flipped (cid 1), det 5 Roots (cid 7)
        self.assertEqual(cids, [0, 0, 1, 7])
        self.assertIn((0, 8.0, 8.0, 60.0, 95.0), out)
        self.assertIn((0, 95.0, 95.0, 180.0, 190.0), out)
        self.assertIn((1, 200.0, 200.0, 250.0, 250.0), out)


if __name__ == "__main__":
    unittest.main()

