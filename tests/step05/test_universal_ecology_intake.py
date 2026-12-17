"""Hermetic unit and FastAPI tests for Universal Ecological Intake & Hygiene (`Plantmatics`)."""

from __future__ import annotations

import json
from pathlib import Path
import struct
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient

from plantmatics.ecology.intake.adapters_spatial import parse_coord_value
from plantmatics.ecology.intake.canonical_eco_bundle import build_ecological_bundle
from plantmatics.ecology.intake.eco_format_sniffer import sniff_ecological_file
from plantmatics.gui_backend.app import create_plantmatics_app
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _write_minimal_geotiff(path: Path, lon0: float, lat0: float, px_deg: float = 0.5, w: int = 4, h: int = 4) -> None:
    """Write a minimal uncompressed Little-Endian GeoTIFF with ModelPixelScale & ModelTiepoint IFD tags."""
    # Header (8 bytes) -> IFD at offset 8 -> 5 entries (2 + 5*12 + 4 = 66 bytes) -> data at offset 74
    data_off = 74
    scale_bytes = struct.pack("<3d", px_deg, px_deg, 0.0)
    tie_bytes = struct.pack("<6d", 0.0, 0.0, 0.0, lon0, lat0, 0.0)
    entries = [
        (256, 4, 1, w),                     # ImageWidth
        (257, 4, 1, h),                     # ImageLength
        (33550, 12, 3, data_off),           # ModelPixelScaleTag (3 doubles)
        (33922, 12, 6, data_off + 24),      # ModelTiepointTag (6 doubles)
    ]
    ifd = struct.pack("<H", len(entries))
    for tag, typ, cnt, val in entries:
        ifd += struct.pack("<HHII", tag, typ, cnt, val)
    ifd += struct.pack("<I", 0)
    # Pad to data_off if needed
    header = b"II" + struct.pack("<HI", 42, 8)
    pad = b"\x00" * (data_off - len(header) - len(ifd))
    path.write_bytes(header + ifd + pad + scale_bytes + tie_bytes)


class TestUniversalEcologyIntake(unittest.TestCase):
    def test_dms_parser_and_multisource_spatial_field_formats(self) -> None:
        self.assertAlmostEqual(parse_coord_value("35°54'36\"N") or 0.0, 35.91, places=3)
        self.assertAlmostEqual(parse_coord_value("79°03'00\"W") or 0.0, -79.05, places=3)

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. GeoJSON occurrences (3 clean + 1 centroid)
            gj = root / "occ.geojson"
            gj.write_text(json.dumps({
                "type": "FeatureCollection",
                "features": [
                    {"type": "Feature", "geometry": {"type": "Point", "coordinates": [-79.15, 35.98]}, "properties": {"catalogNumber": "G1", "species_standardized": "Carex alpha", "eventDate": "2024-04-12", "typeStatus": "Holotype"}},
                    {"type": "Feature", "geometry": {"type": "Point", "coordinates": [-79.25, 35.75]}, "properties": {"catalogNumber": "G2", "species_standardized": "Carex alpha", "eventDate": "2024-04-18"}},
                    {"type": "Feature", "geometry": {"type": "Point", "coordinates": [-79.45, 35.60]}, "properties": {"catalogNumber": "G3", "species_standardized": "Carex alpha", "eventDate": "2024-04-22"}},
                ],
            }), encoding="utf-8")

            # 2. GPX waypoints (Carex beta)
            gpx = root / "field_track.gpx"
            gpx.write_text(
                '<gpx version="1.1">'
                '<wpt lat="35.50" lon="-80.10"><name>Carex beta</name><time>2024-08-05T12:00:00Z</time></wpt>'
                '<wpt lat="35.30" lon="-80.30"><name>Carex beta</name><time>2024-08-12T12:00:00Z</time></wpt>'
                '<wpt lat="35.10" lon="-80.50"><name>Carex beta</name><time>2024-08-20T12:00:00Z</time></wpt>'
                '</gpx>',
                encoding="utf-8",
            )

            # 3. DwC-A ZIP archive with high-uncertainty record
            dwca = root / "sernec_export.zip"
            with zipfile.ZipFile(dwca, "w") as zf:
                zf.writestr("meta.xml", "<archive/>")
                zf.writestr(
                    "occurrence.txt",
                    "catalogNumber\tscientificName\tdecimalLatitude\tdecimalLongitude\tcoordinateUncertaintyInMeters\teventDate\n"
                    "D1\tCarex beta\t35.40\t-80.20\t25000\t2024-08-14\n",
                )

            # 4. Overlapping GeoTIFF + Disjoint (0% overlap) ESRI ASC raster
            tif_ok = root / "local_elev.tif"
            _write_minimal_geotiff(tif_ok, lon0=-82.0, lat0=37.0, px_deg=1.0, w=5, h=4)
            asc_bad = root / "europe_only.asc"
            asc_bad.write_text("ncols 2\nnrows 2\nxllcorner 10.0\nyllcorner 45.0\ncellsize 1.0\n1 2\n3 4\n", encoding="utf-8")

            # 5. All 4 field/lab CSV tables
            soil = root / "lab_soil.csv"
            soil.write_text(
                "catalogNumber,species_standardized,soil_pH,Ca_ppm,Mg_ppm,substrate\n"
                "G1,Carex alpha,7.0,300,900,serpentine\nG2,Carex alpha,7.1,320,950,serpentine\n"
                "B1,Carex beta,5.0,1500,250,granite\nB2,Carex beta,5.1,1400,220,granite\n",
                encoding="utf-8",
            )
            micro = root / "hobo_microclimate.csv"
            micro.write_text("plot_id,species_standardized,soil_temp_c,rh_pct,vpd_kpa,canopy_openness_pct\nP1,Carex alpha,18.2,72,0.58,85\n", encoding="utf-8")
            comm = root / "veg_plots.csv"
            comm.write_text(
                "plot_id,species_standardized,Quercus_alba,Pinus_taeda,Fagus_grandifolia\n"
                "P1,Carex alpha,40,30,0\nP2,Carex alpha,45,25,0\nP3,Carex beta,0,0,60\nP4,Carex beta,0,0,55\n",
                encoding="utf-8",
            )
            pol = root / "pollinators.csv"
            pol.write_text(
                "catalogNumber,species_standardized,eventDate,phenophase,pollinator_guild\n"
                "G1,Carex alpha,2024-04-12,anthesis,Andrena\nB1,Carex beta,2024-08-10,anthesis,Bombus\n",
                encoding="utf-8",
            )

            self.assertEqual(sniff_ecological_file(tif_ok).format_id, "geotiff")
            self.assertEqual(sniff_ecological_file(dwca).format_id, "dwca_zip")
            self.assertEqual(sniff_ecological_file(soil).format_id, "lab_soil_chemistry")
            self.assertEqual(sniff_ecological_file(micro).format_id, "microclimate_logger")
            self.assertEqual(sniff_ecological_file(comm).format_id, "community_matrix")
            self.assertEqual(sniff_ecological_file(pol).format_id, "phenology_pollinator")

            bundle = build_ecological_bundle(
                [gj, gpx, dwca, tif_ok, asc_bad, soil, micro, comm, pol],
                target_genus="Carex",
                max_uncertainty_m=5000.0,
            )
            prof = bundle.profile
            self.assertEqual(prof.n_clean_georef, 6)
            self.assertEqual(prof.n_quarantined, 1)  # D1 quarantined for 25 km uncertainty
            self.assertIn("europe_only.asc", prof.zero_overlap_layers)
            self.assertNotIn("local_elev.tif", prof.zero_overlap_layers)
            self.assertEqual(prof.n_lab_soil_rows, 4)
            self.assertEqual(prof.n_microclimate_rows, 1)
            self.assertEqual(prof.n_community_plots, 4)
            self.assertTrue(bundle.lab_soils[0]["is_serpentine_ultramafic"])
            self.assertFalse(bundle.lab_soils[2]["is_serpentine_ultramafic"])

            # Verify per-point override rescues quarantined record D1 when set to "keep"
            bundle_kept = build_ecological_bundle([gj, gpx, dwca], point_overrides={"D1": "keep"})
            self.assertEqual(bundle_kept.profile.n_clean_georef, 7)

    def test_fastapi_ecology_endpoints_and_hygiene_recomputation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            db_p = ws / "data" / "plantmatics.sqlite"
            db_p.parent.mkdir(parents=True, exist_ok=True)
            open_cloned_test_db(db_p).close()

            app = create_plantmatics_app(workspace_root=ws, db_path=db_p)
            client = TestClient(app)

            cat = client.get("/api/v2/ecology/analyses").json()
            self.assertEqual(len(cat["catalog"]), 20)
            self.assertEqual(len(cat["presets"]), 6)
            self.assertEqual(len(cat["scenario_presets"]), 3)

            # Legacy synthetic /demo-load endpoint must be gone (404)
            self.assertEqual(client.post("/api/v2/ecology/demo-load", json={"target_genus": "Packera"}).status_code, 404)

            # Stage real clipped Eastern NA GeoTIFFs & Packera occurrences in an active study and sync
            import shutil
            st_dir = ws / "studies" / "packera_eco_test"
            env_dst = st_dir / "data" / "environmental"
            shutil.copytree(Path(__file__).resolve().parents[2] / "data" / "tutorial_raw_inputs" / "shared_env_eastern_na", env_dst)
            occ_lines = ["catalogNumber,species_standardized,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters,eventDate"] + [
                line for idx in range(10) for line in (
                    f"NCU_E{idx+1:02d},Packera dubia,{34.6 + idx*0.12:.4f},{-80.7 - idx*0.11:.4f},250,2022-05-10",
                    f"NCU_A{idx+1:02d},Packera anonyma,{35.4 + idx*0.14:.4f},{-81.9 - idx*0.12:.4f},300,2022-05-18",
                )
            ]
            (env_dst / "study_occurrences.csv").write_text("\n".join(occ_lines) + "\n", encoding="utf-8")
            app.state.active_study = {"study_id": "packera_eco_test", "study_dir": str(st_dir), "db_path": str(db_p), "target_genus": "Packera", "bauplan_id": "herb_rosette_cauline"}

            demo = client.post("/api/v2/ecology/sync-active-study", json={"target_genus": "Packera"})
            self.assertEqual(demo.status_code, 200, demo.text)
            body = demo.json()
            self.assertGreaterEqual(body["profile"]["n_clean_georef"], 18)
            self.assertGreaterEqual(len(body["iucn_preview"]), 2)
            self.assertTrue(Path(body["plan_path"]).is_file())

            # Enable CMIP6 SSP5-8.5 scenario via /hygiene -> unlocks climate_shift_paleo_proj!
            hyg = client.post("/api/v2/ecology/hygiene", json={"max_uncertainty_m": 5000.0, "spatial_thin_km": 10.0, "root_depth_override": "0-60cm", "enabled_scenarios": ["chelsa_cmip6_ssp585_2070"]})
            self.assertEqual(hyg.status_code, 200)
            hbody = hyg.json()
            self.assertEqual(hbody["profile"]["root_depth_cm"], "0-60cm")
            self.assertIn("scenario_rasters", hbody["profile"]["capabilities"])
            self.assertTrue({c["analysis_id"]: c for c in hbody["plan"]["compatibility"]}["climate_shift_paleo_proj"]["applicable"])

            pl = client.post("/api/v2/ecology/plan", json={"preset_id": "custom", "selected_analyses": ["iucn_eoo_aoo_metrics", "edaphic_substrate_contingency", "step07_ecology_export_plates"]})
            self.assertEqual(pl.status_code, 200)
            self.assertEqual(pl.json()["plan"]["n_selected"], 3)


if __name__ == "__main__":
    unittest.main()
