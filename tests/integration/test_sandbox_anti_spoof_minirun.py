"""Anti-spoof & real Sandbox Tutorial Mini-Run verification suite."""

from __future__ import annotations

from pathlib import Path
import sqlite3
import tempfile
import unittest

from fastapi.testclient import TestClient

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.sandbox_study_launcher import launch_or_reset_sandbox_study

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestSandboxAntiSpoofMiniRun(unittest.TestCase):
    """Guarantee zero spoofed masks, rasters, scenarios, or demo generators across Sandbox Tutorial Mode."""

    def test_static_anti_spoof_invariants_across_backend_and_gui(self) -> None:
        forbidden_by_file = {
            "gui/src/components/LightboxOverlays.tsx": ["DEFAULT_ORGAN_REGIONS", "defaultRegions"],
            "gui/src/components/DeepZoomCanvas.tsx": ["defaultRegions"],
            "plantmatics/gui_backend/single_sheet_vision.py": ["_classical_sheet_fallback_detections"],
            "plantmatics/gui_backend/routes_maps.py": ["_synthesize_sdm_preview_grid"],
            "plantmatics/gui_backend/routes_harvester.py": ["_build_demo_global_harvest"],
            "plantmatics/gui_backend/routes_morphometrics.py": ["_build_demo_multimodal_files", "/demo-load"],
            "plantmatics/gui_backend/routes_ecology.py": ["_build_demo_multisource_files", "/demo-load"],
            "plantmatics/gui_backend/routes_genomics.py": ["_build_demo_multiformat_files", "/demo-load"],
            "plantmatics/gui_backend/sidecar_plugin_service.py": ["generate_sidecar_benchmark_samples", "Species_A"],
            "plantmatics/synthesis/adaptive/synthesis_service.py": ["SCENARIO_PRESETS", "render_fallback_svg_or_raster", "default_diagnostic_characters"],
            "plantmatics/gui_backend/routes_vision_training.py": ["Taxon alpha", "NCU_HN_"],
            "plantmatics/vision/training/vision_training_engine.py": ["hashlib.sha256("],
            "gui/src/components/NovelTaxaSynthesisTab.tsx": ["synthesis-scenario-select", "single-locus-cap-checkbox"],
        }
        for rel, banned_tokens in forbidden_by_file.items():
            txt = (PROJECT_ROOT / rel).read_text(encoding="utf-8")
            for tok in banned_tokens:
                self.assertNotIn(tok, txt, f"Forbidden spoof token '{tok}' still present in {rel}")

        assets_dir = PROJECT_ROOT / "gui" / "public" / "tutorial_assets"
        self.assertEqual(list(assets_dir.glob("*_detail.webp")), [], "Blind static *_detail.webp crops must stay deleted")

    def test_zero_prebaked_sandbox_launch_isolation_and_reset(self) -> None:
        with tempfile.TemporaryDirectory(prefix="pm_sandbox_test_") as td:
            ws = Path(td)
            res = launch_or_reset_sandbox_study(
                "packera_flatrock",
                studies_root=ws / "studies",
                workspace_root=PROJECT_ROOT,
                reset=True,
                require_models=False,
            )
            study = res["study"]
            self.assertTrue(study["is_sandbox"])
            self.assertEqual(study["study_id"], "_sandbox_packera_flatrock")
            self.assertFalse(res["has_completed_run"])
            self.assertGreaterEqual(len(res["vouchers"]), 15)

            # Verify zero pre-baked vision/morphometrics outputs exist in SQLite prior to live run
            db_p = Path(study["db_path"])
            self.assertTrue(db_p.is_file())
            conn = sqlite3.connect(str(db_p))
            try:
                v_cnt = conn.execute("SELECT COUNT(*) FROM vouchers").fetchone()[0]
                l_cnt = conn.execute("SELECT COUNT(*) FROM extracted_leaves").fetchone()[0]
                self.assertEqual(v_cnt, len(res["vouchers"]))
                self.assertEqual(l_cnt, 0)
            finally:
                conn.close()

            # Verify raw environmental GeoTIFFs, NCBI FASTA/VCF, CCDB CSV, and DwC feed are staged on disk
            st_dir = Path(study["study_dir"])
            self.assertGreaterEqual(len(list((st_dir / "data" / "environmental").rglob("*.tif"))), 10)
            self.assertGreaterEqual(len(list((st_dir / "data" / "genomics").glob("*.fasta"))), 1)
            self.assertGreaterEqual(len(list((st_dir / "data" / "genomics").glob("*.vcf"))), 1)
            self.assertGreaterEqual(len(list((st_dir / "data" / "cytology").glob("*.csv"))), 1)
            self.assertTrue((st_dir / "data" / "portal_harvest_raw.json").is_file())

            # Verify Sandbox study is hidden from default personal Live Studies list
            app = create_plantmatics_app(workspace_root=ws, db_path=db_p)
            client = TestClient(app)
            projects = client.get("/api/v2/projects").json()["projects"]
            self.assertFalse(any(p.get("study_id") == "_sandbox_packera_flatrock" for p in projects))

            # Verify study-rasters discovers real staged WorldClim + SOLUS GeoTIFFs once active
            app.state.active_study = study
            rasters = client.get("/api/v2/maps/study-rasters").json()
            self.assertGreaterEqual(rasters["count"], 10)

            # Verify staged voucher scans resolve strictly inside study_dir and serve HTTP 200 WebP bytes
            v0_uri = str(res["vouchers"][0]["sheet_image_uri"] or "")
            self.assertTrue(v0_uri.startswith("/api/v2/projects/_sandbox_packera_flatrock/media/"))
            r_img = client.get(v0_uri)
            self.assertEqual(r_img.status_code, 200)
            self.assertGreater(len(r_img.content), 20_000)

            # Write a synthetic derived file into runs/latest, then reset & verify clean wipe
            stale_marker = st_dir / "runs" / "latest" / "stale_marker.txt"
            stale_marker.parent.mkdir(parents=True, exist_ok=True)
            stale_marker.write_text("derived", encoding="utf-8")
            launch_or_reset_sandbox_study(
                "packera_flatrock",
                studies_root=ws / "studies",
                workspace_root=PROJECT_ROOT,
                reset=True,
                require_models=False,
            )
            self.assertFalse(stale_marker.exists())


if __name__ == "__main__":
    unittest.main()
