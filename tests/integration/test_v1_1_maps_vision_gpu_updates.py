#!/usr/bin/env python3
"""Integration tests for Plantmatics v1.1.0: MapLibre tile proxy, GIS exports, single-sheet vision, GPU toggle, & full-app updates."""

from __future__ import annotations

import base64
from io import BytesIO
import json
import os
from pathlib import Path
import sqlite3
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient
import numpy as np
from PIL import Image, ImageDraw

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.runtime.gpu_runtime_manager import detect_gpu_acceleration_profile
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.packaging_tools.bundle_packager import package_installer_bundle
from plantmatics.packaging_tools.release_publisher import build_unified_updater_feed


def _make_tiny_png() -> bytes:
    img = Image.new("RGB", (16, 16), color=(24, 96, 72))
    buf = BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def _make_synthetic_herbarium_sheet_png() -> bytes:
    """Create a synthetic herbarium sheet with a dark green leaf silhouette and 10 px/mm bottom metric ruler."""
    w, h = 640, 820
    img = Image.new("RGB", (w, h), color=(238, 232, 214))
    draw = ImageDraw.Draw(img)
    # Leaf blade + petiole in upper/center sheet
    draw.ellipse([190, 170, 410, 440], fill=(38, 86, 46))
    draw.rectangle([292, 430, 308, 560], fill=(54, 78, 42))
    # Horizontal ruler bar at bottom with periodic ticks every 10 px (= 10 px/mm)
    draw.rectangle([80, 680, 560, 748], fill=(248, 248, 248), outline=(30, 30, 30), width=2)
    for x in range(90, 550, 10):
        tick_h = 34 if (x - 90) % 50 == 0 else 20
        draw.line([(x, 682), (x, 682 + tick_h)], fill=(15, 15, 15), width=2)
    buf = BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def _sample_vouchers() -> list[dict]:
    return [
        {"catalogNumber": "NCU001", "species_standardized": "Packera dubia", "recommended_taxon": "Packera dubia", "triage_status": "Confirmed_Species", "institutionCode": "NCU", "stateProvince": "NC", "county": "Orange", "decimalLatitude": 35.91, "decimalLongitude": -79.05, "coordinateUncertaintyInMeters": 1200, "is_type_specimen": True, "determiner_tier": "Tier_1_Gold"},
        {"catalogNumber": "NCU002", "species_standardized": "Packera dubia", "recommended_taxon": "Packera dubia", "triage_status": "Confirmed_Species", "institutionCode": "DUKE", "stateProvince": "NC", "county": "Durham", "decimalLatitude": 36.02, "decimalLongitude": -78.89, "coordinateUncertaintyInMeters": 800, "is_type_specimen": False, "determiner_tier": "Tier_1_Gold"},
        {"catalogNumber": "NCU003", "species_standardized": "Packera dubia", "recommended_taxon": "Packera dubia", "triage_status": "Confirmed_Species", "institutionCode": "US", "stateProvince": "VA", "county": "Patrick", "decimalLatitude": 36.68, "decimalLongitude": -80.28, "coordinateUncertaintyInMeters": 1500, "is_type_specimen": False, "determiner_tier": "Tier_2_Silver"},
        {"catalogNumber": "NCU004", "species_standardized": "Packera anonyma", "recommended_taxon": "Packera anonyma", "triage_status": "Likely_Misidentification", "institutionCode": "NY", "stateProvince": "NC", "county": "Watauga", "decimalLatitude": 36.22, "decimalLongitude": -81.67, "coordinateUncertaintyInMeters": 2500, "is_type_specimen": False, "determiner_tier": "Tier_2_Silver"},
    ]


class TestV11MapsVisionGpuUpdates(unittest.TestCase):
    """End-to-end verification of v1.1.0 map tile proxy, GIS exports, live vision preview, GPU toggle, and UI updates."""

    def test_map_tile_proxy_disk_cache_and_airgap(self) -> None:
        png_bytes = _make_tiny_png()
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "maps.sqlite")
            client = TestClient(app)

            st_res = client.get("/api/v2/maps/styles")
            self.assertEqual(st_res.status_code, 200)
            style_ids = {s["style_id"] for s in st_res.json()["styles"]}
            self.assertEqual(style_ids, {"dark_carto", "light_carto", "satellite", "topo", "offline_vector"})

            with patch("plantmatics.gui_backend.routes_maps._fetch_upstream_tile", return_value=(png_bytes, "image/png")) as m_fetch:
                r1 = client.get("/api/v2/maps/tiles/dark_carto/4/5/6.png")
                self.assertEqual(r1.status_code, 200)
                self.assertEqual(r1.headers.get("X-Plantmatics-Tile-Cache"), "MISS")
                self.assertEqual(r1.content, png_bytes)
                self.assertEqual(m_fetch.call_count, 1)
                self.assertTrue((ws / "tile_cache" / "dark_carto" / "4" / "5" / "6.png").is_file())

                r2 = client.get("/api/v2/maps/tiles/dark_carto/4/5/6.png")
                self.assertEqual(r2.status_code, 200)
                self.assertEqual(r2.headers.get("X-Plantmatics-Tile-Cache"), "HIT")
                self.assertEqual(m_fetch.call_count, 1)

            # Air-gapped mode still serves disk-cached tiles but blocks uncached outbound requests
            with patch.dict(os.environ, {"PLANTMATICS_AIRGAPPED": "1"}):
                r_hit = client.get("/api/v2/maps/tiles/dark_carto/4/5/6.png")
                self.assertEqual(r_hit.status_code, 200)
                self.assertEqual(r_hit.headers.get("X-Plantmatics-Tile-Cache"), "HIT")
                r_blk = client.get("/api/v2/maps/tiles/satellite/4/5/7.png")
                self.assertEqual(r_blk.status_code, 503)

            self.assertEqual(client.get("/api/v2/maps/tiles/unknown_style/1/0/0.png").status_code, 404)
            self.assertEqual(client.get("/api/v2/maps/tiles/topo/1/99/0.png").status_code, 422)

    def test_gis_exports_gpkg_geojson_kml_and_raster_overlay(self) -> None:
        vouchers = _sample_vouchers()
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "gis.sqlite")
            client = TestClient(app)

            # 1. GeoPackage (.gpkg)
            r_gpkg = client.post("/api/v2/maps/export-gis", json={
                "format": "gpkg", "vouchers": vouchers, "include_eoo_hulls": True, "include_aoo_grid": True,
            })
            self.assertEqual(r_gpkg.status_code, 200, r_gpkg.text)
            gpkg_meta = r_gpkg.json()
            self.assertEqual((gpkg_meta["n_vouchers"], gpkg_meta["n_hulls"]), (4, 1))
            self.assertGreaterEqual(gpkg_meta["n_aoo_cells"], 4)
            gpkg_path = Path(gpkg_meta["path"])
            self.assertTrue(gpkg_path.is_file())
            with sqlite3.connect(str(gpkg_path)) as conn:
                app_id = conn.execute("PRAGMA application_id;").fetchone()[0]
                self.assertEqual(app_id, 0x47504B47)
                tables = {r[0] for r in conn.execute("SELECT table_name FROM gpkg_contents;").fetchall()}
                self.assertEqual(tables, {"vouchers", "taxon_eoo_hulls", "taxon_aoo_grid"})
                pt_blob = conn.execute("SELECT geom FROM vouchers LIMIT 1;").fetchone()[0]
                self.assertTrue(bytes(pt_blob).startswith(b"GP"))
                eoo_val = float(conn.execute("SELECT eoo_km2 FROM taxon_eoo_hulls LIMIT 1;").fetchone()[0])
                self.assertGreater(eoo_val, 100.0)

            dl_res = client.get(gpkg_meta["download_url"])
            self.assertEqual(dl_res.status_code, 200)
            self.assertGreater(len(dl_res.content), 4096)

            # 2. GeoJSON (.geojson)
            r_gj = client.post("/api/v2/maps/export-gis", json={
                "format": "geojson", "vouchers": vouchers, "include_eoo_hulls": True, "include_aoo_grid": True, "return_inline": True,
            })
            self.assertEqual(r_gj.status_code, 200)
            fc = json.loads(r_gj.json()["content_text"])
            self.assertEqual(fc["type"], "FeatureCollection")
            layers = {f["properties"]["layer"] for f in fc["features"]}
            self.assertEqual(layers, {"voucher", "taxon_eoo_hull", "taxon_aoo_cell"})

            # 3. KML 2.2 (.kml)
            r_kml = client.post("/api/v2/maps/export-gis", json={
                "format": "kml", "vouchers": vouchers, "include_eoo_hulls": True, "return_inline": True,
            })
            self.assertEqual(r_kml.status_code, 200)
            kml_txt = r_kml.json()["content_text"]
            self.assertIn("<kml", kml_txt)
            self.assertIn("Packera dubia EOO", kml_txt)
            self.assertIn("<Polygon>", kml_txt)

            # 4. Raster overlay (real ASCII grid + SDM preview fallback)
            asc_p = ws / "sdm_suitability.asc"
            asc_p.write_text(
                "ncols 4\nnrows 3\nxllcorner -82.0\nyllcorner 34.0\ncellsize 0.5\nNODATA_value -9999\n"
                "0.1 0.4 0.8 0.9\n0.2 0.7 1.0 0.6\n-9999 0.3 0.5 0.2\n",
                encoding="utf-8",
            )
            r_asc = client.post("/api/v2/maps/raster-overlay", json={"raster_path": str(asc_p), "ramp": "magma"})
            self.assertEqual(r_asc.status_code, 200)
            ov = r_asc.json()
            self.assertEqual(ov["source_kind"], "ascii_grid")
            self.assertEqual(ov["bounds"], [-82.0, 34.0, -80.0, 35.5])
            self.assertTrue(ov["image_data_url"].startswith("data:image/png;base64,"))

            # Without a real GeoTIFF/ASCII raster, backend refuses synthetic Gaussian heatmap spoofing
            r_sdm = client.post("/api/v2/maps/raster-overlay", json={"occurrences": vouchers, "ramp": "viridis"})
            self.assertEqual(r_sdm.status_code, 200)
            self.assertFalse(r_sdm.json()["available"])
            self.assertEqual(r_sdm.json()["source_kind"], "none")

            # Real clipped WorldClim GeoTIFF renders genuine georeferenced RGBA overlay
            wc_tif = Path(__file__).resolve().parents[2] / "data" / "tutorial_raw_inputs" / "shared_env_eastern_na" / "climate" / "wc2.1_2.5m" / "wc2.1_2.5m_bio_1.tif"
            if wc_tif.is_file():
                r_tif = client.post("/api/v2/maps/raster-overlay", json={"raster_path": str(wc_tif), "ramp": "viridis"})
                self.assertEqual(r_tif.status_code, 200)
                t_ov = r_tif.json()
                self.assertTrue(t_ov["available"])
                self.assertEqual(t_ov["source_kind"], "geotiff")
                self.assertTrue(t_ov["image_data_url"].startswith("data:image/png;base64,"))

    def test_single_sheet_vision_preview_endpoint(self) -> None:
        sheet_png = _make_synthetic_herbarium_sheet_png()
        b64 = base64.b64encode(sheet_png).decode("ascii")
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "vis.sqlite")
            client = TestClient(app)

            m_res = client.get("/api/v2/vision/models-ready")
            self.assertEqual(m_res.status_code, 200)
            self.assertEqual(m_res.json()["total_count"], 6)

            # Classical Otsu fallback is strictly disabled -> HTTP 428 PM-VISION-MODELS-REQUIRED
            p_res = client.post("/api/v2/vision/preview-sheet", json={
                "filename": "NCU_DROP_TEST.png", "image_base64": b64, "run_onnx": False,
            })
            self.assertEqual(p_res.status_code, 428, p_res.text)
            self.assertEqual(p_res.json().get("error_code"), "PM-VISION-MODELS-REQUIRED")

            # When real LeafMachine3 ONNX models are installed, live ONNX inference returns genuine polygons
            if m_res.json().get("ready_count", 0) >= 2:
                real_scan = Path(__file__).resolve().parents[2] / "gui" / "public" / "tutorial_assets" / "packera_01_NY00232445.webp"
                if real_scan.is_file():
                    rb64 = base64.b64encode(real_scan.read_bytes()).decode("ascii")
                    p_live = client.post("/api/v2/vision/preview-sheet", json={
                        "filename": real_scan.name, "image_base64": rb64, "run_onnx": True,
                    })
                    self.assertEqual(p_live.status_code, 200, p_live.text)
                    body = p_live.json()
                    self.assertTrue(body["preview_image_uri"].startswith("data:image/jpeg;base64,"))
                    self.assertIn("onnx", body["engine"])
                    self.assertGreaterEqual(len(body["detections"]), 1)

            bad = client.post("/api/v2/vision/preview-sheet", json={"filename": "notes.txt", "image_base64": b64})
            self.assertEqual(bad.status_code, 422)

    def test_gpu_runtime_detection_toggle_and_airgap(self) -> None:
        p_nv = detect_gpu_acceleration_profile(
            os_name="Linux", arch="x86_64", providers=["CPUExecutionProvider"],
            nvidia_info={"vendor": "NVIDIA", "name": "RTX 4090", "vram_gb": 24.0, "backend": "cuda"},
        )
        self.assertEqual((p_nv["recommended_backend"], p_nv["recommended_package"], p_nv["can_enable"]), ("cuda", "onnxruntime-gpu", True))

        p_mac = detect_gpu_acceleration_profile(os_name="Darwin", arch="arm64", providers=["CoreMLExecutionProvider", "CPUExecutionProvider"], probe_nvidia=False)
        self.assertTrue(p_mac["built_in_automatic"] and p_mac["gpu_provider_active"])

        p_win = detect_gpu_acceleration_profile(os_name="Windows", arch="AMD64", providers=["CPUExecutionProvider"], probe_nvidia=False)
        self.assertEqual((p_win["recommended_backend"], p_win["recommended_package"], p_win["can_enable"]), ("directml", "onnxruntime-directml", True))

        p_cpu = detect_gpu_acceleration_profile(os_name="Linux", arch="x86_64", providers=["CPUExecutionProvider"], probe_nvidia=False)
        self.assertFalse(p_cpu["can_enable"])

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "gpu.sqlite")
            client = TestClient(app)
            self.assertEqual(client.get("/api/v2/compute/gpu-runtime").status_code, 200)

            with patch("plantmatics.core.runtime.gpu_runtime_manager.detect_gpu_acceleration_profile", return_value=p_nv):
                with patch.dict(os.environ, {"PLANTMATICS_AIRGAPPED": "1"}):
                    r_air = client.post("/api/v2/compute/gpu-runtime/enable")
                    self.assertEqual(r_air.status_code, 409)
                r_dry = client.post("/api/v2/compute/gpu-runtime/enable?dry_run=true")
                self.assertEqual(r_dry.status_code, 200)
                self.assertEqual(r_dry.json()["job_state"], "active")
            r_dis = client.post("/api/v2/compute/gpu-runtime/disable")
            self.assertEqual(r_dis.status_code, 200)
            self.assertEqual(r_dis.json()["configured_provider"], "cpu")

    def test_frontend_override_packaging_serving_and_ed25519_feed_merge(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fe_dir = tmp / "gui_dist"
            fe_dir.mkdir(parents=True, exist_ok=True)
            (fe_dir / "index.html").write_text("<!doctype html><title>Plantmatics Override UI</title>", encoding="utf-8")

            with patch.dict(os.environ, {"PLANTMATICS_FRONTEND_OVERRIDE_DIR": str(fe_dir)}):
                app = create_plantmatics_app(workspace_root=tmp, db_path=tmp / "fe.sqlite", api_token="secret-tok")
                client = TestClient(app)
                h = client.get("/api/v2/health").json()
                self.assertTrue(h["frontend_override_active"])
                spa = client.get("/")
                self.assertEqual(spa.status_code, 200)
                self.assertIn("Plantmatics Override UI", spa.text)
                self.assertEqual(client.get("/api/v2/jobs").status_code, 401)
                self.assertEqual(client.get("/api/v2/jobs", headers={"Authorization": "Bearer secret-tok"}).status_code, 200)

            # Verify packager embeds gui/dist -> gui_dist when present
            rec = package_installer_bundle(
                flavor="core", target_platform="linux-x86_64", output_dir=tmp / "dist_out",
                version="1.1.0", create_updater_artifacts=False, max_workers=1,
            )
            if (PROJECT_ROOT / "gui" / "dist" / "index.html").is_file():
                self.assertTrue(rec["has_gui_dist"])
                app_tars = list((tmp / "dist_out" / ".tauri_stage").glob("*_app_bundle.tar.gz"))
                with tarfile.open(app_tars[0], "r:gz") as tf:
                    self.assertIn("gui_dist/index.html", set(tf.getnames()))

            # Verify release_publisher keeps latest.json pointing at tarball+SHA-256 and writes signed tauri-latest.json
            sig_dir = tmp / "sigs"
            sig_dir.mkdir(parents=True, exist_ok=True)
            (sig_dir / "Plantmatics_Studio_1.1.0_amd64.AppImage.sig").write_text("dW50cnVzdGVkIGNvbW1lbnQ6IG1pbmlzaWduCg==", encoding="utf-8")
            tauri_feed_p = tmp / "tauri-latest.json"
            feed = build_unified_updater_feed(
                [Path(rec["updater_manifest"])], version="1.1.0", notes="Signed v1.1.0",
                sig_dir=sig_dir, tauri_output_path=tauri_feed_p,
            )
            lin = feed["platforms"]["linux-x86_64"]
            self.assertTrue(lin["url"].endswith(".tar.gz"))
            self.assertEqual(lin["native_signature"], "dW50cnVzdGVkIGNvbW1lbnQ6IG1pbmlzaWduCg==")
            self.assertTrue(tauri_feed_p.is_file())
            tauri_lin = json.loads(tauri_feed_p.read_text(encoding="utf-8"))["platforms"]["linux-x86_64"]
            self.assertTrue(tauri_lin["url"].endswith(".AppImage"))
            self.assertEqual(tauri_lin["signature"], "dW50cnVzdGVkIGNvbW1lbnQ6IG1pbmlzaWduCg==")


if __name__ == "__main__":
    unittest.main()
