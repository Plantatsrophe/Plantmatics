#!/usr/bin/env python3
"""
Unit test suite for `scripts/vision/configure_leafmachine3.py` and
`scripts/vision/step02_lm3_native_runner.py`:
  - Verifies loading native `LeafMachine3/LM3_settings.yaml` via `load_native_lm3_config`
  - Verifies `resolve_lm3_models_dir`, `resolve_lm3_weights`, and `resolve_pcd_weights`
  - Verifies `write_plantmatics_lm3_settings_yaml`, `stage_voucher_inputs_for_lm3`
    (symlink + hard-link deduplication guard), and `build_lm3_subprocess_env`
"""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.configure_leafmachine3 import (
    NATIVE_LM3_SETTINGS_PATH,
    load_native_lm3_config,
    resolve_lm3_models_dir,
    resolve_lm3_weights,
    resolve_pcd_weights,
)
from scripts.vision.step02_lm3_native_runner import (
    build_lm3_subprocess_env,
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)


class TestConfigureLeafMachine3(unittest.TestCase):
    """Test suite for native LeafMachine3 settings synthesis, staging, and model path resolution."""

    def test_resolve_lm3_models_dir(self) -> None:
        models_dir = resolve_lm3_models_dir()
        self.assertIsInstance(models_dir, Path)
        self.assertTrue(models_dir.is_absolute())

        with tempfile.TemporaryDirectory() as tmpdir:
            custom_dir = Path(tmpdir) / "custom_lm3_models"
            custom_dir.mkdir(parents=True, exist_ok=True)
            custom_resolved = resolve_lm3_models_dir(custom_dir)
            self.assertTrue(custom_resolved.is_absolute())

    def test_load_native_lm3_config(self) -> None:
        self.assertTrue(NATIVE_LM3_SETTINGS_PATH.exists())
        cfg = load_native_lm3_config()
        self.assertIsInstance(cfg, dict)
        self.assertEqual(int(cfg["ingest"]["max_working_dim"]), 3200)
        self.assertEqual(int(cfg["ingest"]["jpg_quality"]), 100)
        modules = cfg["modules"]
        self.assertIs(bool(modules["leaf_segmenter"]["retina_masks"]), True)
        self.assertIs(bool(modules["specimen_segmenter"]["paperclean"]), True)
        self.assertIs(bool(cfg["report"]["masks"]["subtract_holes"]), True)
        self.assertEqual(int(modules["ect"]["num_dirs"]), 360)
        self.assertIs(bool(modules["momocs"]["include_petiole"]), False)
        self.assertIs(bool(modules["momocs"]["oriented"]), True)

    def test_resolve_lm3_weights_modelhub_and_flat_layouts(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            stage_onnx = root / "LeafMachine3" / "models" / "leaf_segmenter" / "model.onnx"
            stage_onnx.parent.mkdir(parents=True, exist_ok=True)
            stage_onnx.write_bytes(b"ONNX_LEAF_SEG")

            unet_onnx = (
                root / "LeafMachine3" / "models" / "specimen_segmenter"
                / "unetpp_effb7_1024_dinov3_vith16plus_2048_selftrain" / "model.onnx"
            )
            unet_onnx.parent.mkdir(parents=True, exist_ok=True)
            unet_onnx.write_bytes(b"ONNX_UNETPP")

            pcd_onnx = root / "LeafMachine3" / "models" / "plant_detector" / "model.onnx"
            pcd_onnx.parent.mkdir(parents=True, exist_ok=True)
            pcd_onnx.write_bytes(b"ONNX_PCD")

            resolved_leaf = resolve_lm3_weights(
                "lm3_leaf_segmenter__yolo26x_seg_1024.onnx",
                explicit_path="models/lm3/lm3_leaf_segmenter__yolo26x_seg_1024.onnx",
                project_root=root,
            )
            self.assertEqual(resolved_leaf, stage_onnx.resolve())

            resolved_unet = resolve_lm3_weights(
                "lm3_specimen_segmenter__unetpp_effb7_1024_dinov3_vith16plus_2048_selftrain.onnx",
                project_root=root,
            )
            self.assertEqual(resolved_unet, unet_onnx.resolve())

            pcd_name, pcd_resolved = resolve_pcd_weights(project_root=root)
            self.assertEqual(pcd_name, "lm3_plant_detector__yolo26x_det_1280")
            self.assertEqual(pcd_resolved, pcd_onnx.resolve())

    def test_write_plantmatics_lm3_settings_yaml_and_symlink_stager(self) -> None:
        """Verify native LM3 YAML synthesis (.webp enabled, include_partial=False, UNet++ untouched) and symlink/hard-link staging."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_p = Path(tmpdir)
            shared_img = tmp_p / "shared_scan.webp"
            shared_img.write_bytes(b"RIFF____WEBP_TEST_BYTES")
            rows = [
                {"catalogNumber": "NCU__001", "image_path": str(shared_img), "scientificName": "Packera aurea"},
                {"catalogNumber": "NCU__002", "image_path": str(shared_img), "scientificName": "Packera aurea"},
                {"catalogNumber": "NCU_MISSING", "image_path": str(tmp_p / "missing.webp")},
            ]
            work_root = tmp_p / "lm3_work"
            inp_dir, active_map, pre_fails = stage_voucher_inputs_for_lm3(rows, work_root, project_root=tmp_p)
            self.assertEqual(len(active_map), 2)
            self.assertEqual(len(pre_fails), 1)
            self.assertEqual(pre_fails[0]["failure_reason"], "IMAGE_NOT_FOUND")

            stems = list(active_map.keys())
            self.assertTrue(all("__" not in s for s in stems))
            staged_files = [Path(m["staged_path"]) for m in active_map.values()]
            self.assertTrue(staged_files[0].is_symlink())
            self.assertFalse(staged_files[1].is_symlink(), "Second reference to identical file must use hard link so ImageIngestor.resolve() keeps both.")
            self.assertEqual(os.stat(staged_files[1]).st_ino, os.stat(shared_img).st_ino)

            yaml_path = write_plantmatics_lm3_settings_yaml(
                work_root, inp_dir, run_name="plantmatics", device="cuda",
                overwrite=False, include_partial=False, use_cf_predicted_by_mp=False,
            )
            gen_cfg = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
            self.assertIn(".webp", gen_cfg["project"]["input"]["image_extensions"])
            self.assertFalse(gen_cfg["modules"]["leaf_segmenter"]["include_partial"])
            self.assertFalse(gen_cfg["modules"]["landmark_detector"]["include_partial"])
            self.assertEqual(gen_cfg["modules"]["landmark_detector"]["source_classes"], ["Leaf_WHOLE"])
            self.assertFalse(gen_cfg["modules"]["ruler_cf"]["use_CF_predicted_by_MP"])
            self.assertTrue(gen_cfg["modules"]["specimen_segmenter"]["paperclean"])
            self.assertTrue(gen_cfg["report"]["leaf_products"]["oriented"])
            self.assertTrue(gen_cfg["report"]["leaf_products"]["products"]["lamina_mask"])

            env = build_lm3_subprocess_env()
            self.assertIn(str((PROJECT_ROOT / "LeafMachine3").resolve()), env.get("PYTHONPATH", ""))


if __name__ == "__main__":
    unittest.main()
