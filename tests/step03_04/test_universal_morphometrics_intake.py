"""Hermetic unit and FastAPI tests for 12-Bauplan Morphometric Intake, Scale Firewall, & Key Bridge."""

from __future__ import annotations

import math
from pathlib import Path
import tempfile
import unittest

import cv2
from fastapi.testclient import TestClient
import numpy as np

from plantmatics.core.config.bauplan_registry import CANONICAL_BAUPLAN_IDS, list_bauplan_profiles, resolve_bauplan_profile
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.morphometrics.intake.canonical_morph_bundle import build_morphometric_bundle
from plantmatics.morphometrics.intake.morph_format_sniffer import sniff_morphometric_file
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


class TestUniversalMorphometricsIntake(unittest.TestCase):
    def test_twelve_bauplans_and_multisource_landmarks_masks_mixed_nexus_parsing(self) -> None:
        profs = list_bauplan_profiles()
        self.assertEqual(len(profs), 12)
        self.assertEqual(tuple(p.bauplan_id for p in profs[:12]), CANONICAL_BAUPLAN_IDS)
        self.assertEqual(resolve_bauplan_profile(target_genus="Opuntia").bauplan_id, "succulent_stem_cladode")
        self.assertEqual(resolve_bauplan_profile(target_genus="Vitis").bauplan_id, "vine_liana_twiner")
        self.assertEqual(resolve_bauplan_profile(target_genus="Potamogeton").bauplan_id, "aquatic_macrophyte")
        self.assertEqual(resolve_bauplan_profile(target_genus="Tillandsia").bauplan_id, "epiphyte_parasite_reduced")

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. tpsDig2 2D landmark file with SCALE=
            tps = root / "organs.tps"
            tps.write_text(
                "LM=4\n0 0\n10 5\n0 20\n-10 5\nID=Vitis_alpha_01\nSCALE=0.05\n"
                "LM=4\n0 0\n11 6\n0 21\n-10 6\nID=Vitis_alpha_02\nSCALE=0.05\n"
                "LM=4\n0 0\n20 4\n0 15\n-19 4\nID=Vitis_beta_01\nSCALE=0.05\n",
                encoding="utf-8",
            )
            # 2. NTSYS .nts landmark file
            nts = root / "extra.nts"
            nts.write_text("1 2 8 0 dim=2\nVitis_beta_02 Vitis_beta_03\n0 0 18 5 0 16 -18 5\n0 0 19 4 0 15 -19 4\n", encoding="utf-8")

            # 3. Binary silhouette mask (.png)
            mask_p = root / "Vitis_alpha_01_mask.png"
            mask_img = np.zeros((160, 160), dtype=np.uint8)
            cv2.ellipse(mask_img, (80, 80), (35, 55), 0, 0, 360, 255, -1)
            cv2.imwrite(str(mask_p), mask_img)

            # 4. 2D outline coordinate CSV
            ol_p = root / "Vitis_beta_01_outline.csv"
            ol_rows = ["x,y"] + [f"{25 * math.cos(2 * math.pi * k / 24):.2f},{18 * math.sin(2 * math.pi * k / 24):.2f}" for k in range(24)]
            ol_p.write_text("\n".join(ol_rows) + "\n", encoding="utf-8")

            # 5. Mixed continuous (mm) + discrete/meristic CSV
            mix_p = root / "mixed_flora.csv"
            mix_p.write_text(
                "catalogNumber,species_standardized,institutionCode,organ_zone,typeStatus,blade_length_mm,pubescence_type,n_lobe_pairs\n"
                "Vitis_alpha_01,Vitis alpha,NCU,adult_sun_blade,Holotype,85.2,arachnoid,3\n"
                "Vitis_alpha_02,Vitis alpha,US,juvenile_shade_blade,,79.4,arachnoid,3\n"
                "Vitis_beta_01,Vitis beta,NCU,adult_sun_blade,,52.0,glabrous,0\n"
                "Vitis_beta_02,Vitis beta,US,adult_sun_blade,,54.5,glabrous,0\n"
                "Vitis_beta_03,Vitis beta,US,adult_sun_blade,,51.1,glabrous,0\n",
                encoding="utf-8",
            )

            # 6. Standard Discrete Morphological NEXUS
            nex_p = root / "flora_chars.nex"
            nex_p.write_text(
                "#NEXUS\nBEGIN CHARACTERS;\nDIMENSIONS NCHAR=3;\nFORMAT DATATYPE=STANDARD;\n"
                "CHARLABELS tendril_fork bark_peel pith_diaphragm;\nMATRIX\nVitis_alpha 101\nVitis_beta 010\n;\nEND;\n",
                encoding="utf-8",
            )

            self.assertEqual(sniff_morphometric_file(tps).format_id, "landmarks_tps")
            self.assertEqual(sniff_morphometric_file(nts).format_id, "landmarks_nts")
            self.assertEqual(sniff_morphometric_file(mask_p).format_id, "binary_silhouette_mask")
            self.assertEqual(sniff_morphometric_file(ol_p).format_id, "outline_contour_csv")
            self.assertEqual(sniff_morphometric_file(mix_p).format_id, "mixed_morph_trait_csv")
            self.assertEqual(sniff_morphometric_file(nex_p).format_id, "morph_nexus_matrix")

            bundle = build_morphometric_bundle([tps, nts, mask_p, ol_p, mix_p, nex_p], target_genus="Vitis")
            prof = bundle.profile
            self.assertEqual(prof.bauplan_id, "vine_liana_twiner")
            self.assertEqual(prof.symmetry_mode, "preserve_asymmetry")
            self.assertEqual(prof.n_landmark_specimens, 5)
            self.assertEqual(prof.n_outlines, 2)
            self.assertGreaterEqual(prof.n_continuous_traits, 1)
            self.assertGreaterEqual(prof.n_discrete_traits, 4)
            self.assertTrue(prof.zero_vision_mode)
            self.assertIn("multi_institution", prof.capabilities)
            self.assertIn("multi_zone_heteroblasty", prof.capabilities)
            self.assertIn("type_specimens", prof.capabilities)

    def test_fastapi_morphometrics_endpoints_and_publication_key_enrichment(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            db_p = ws / "data" / "plantmatics.sqlite"
            db_p.parent.mkdir(parents=True, exist_ok=True)
            open_cloned_test_db(db_p).close()

            app = create_plantmatics_app(workspace_root=ws, db_path=db_p)
            client = TestClient(app)

            cat = client.get("/api/v2/morphometrics/analyses").json()
            self.assertEqual(len(cat["catalog"]), 22)
            self.assertEqual(len(cat["presets"]), 6)
            self.assertEqual(len(cat["bauplans"]), 12)

            # Legacy synthetic /demo-load endpoint must be gone (404)
            self.assertEqual(client.post("/api/v2/morphometrics/demo-load", json={"target_genus": "Packera"}).status_code, 404)

            # Stage real study TPS + caliper CSV inside active study and sync via /sync-active-study
            st_dir = ws / "studies" / "packera_morph_test"
            (st_dir / "data" / "morphometrics").mkdir(parents=True, exist_ok=True)
            tps_lines = []
            csv_lines = ["catalogNumber,species_standardized,blade_length_mm,blade_width_mm,petiole_length_mm,abaxial_vestiture,margin_type,pixels_per_mm"]
            for i in range(12):
                sp = "Packera dubia" if i < 6 else "Packera anonyma"
                cat = f"NCU_M{i + 1:03d}"
                tps_lines.extend(["LM=4", f"0.0 0.0", f"{10 + i}.0 2.0", f"{20 + i}.0 0.0", f"{10 + i}.0 -2.0", f"ID={cat}", "SCALE=0.1"])
                bl = 48.0 + i * 2.5 if i < 6 else 74.0 + i * 2.1
                bw = 18.0 + i * 0.9 if i < 6 else 29.0 + i * 1.0
                pl = 31.0 + i * 1.2 if i < 6 else 52.0 + i * 1.1
                vest = "tomentose" if i < 6 else "glabrous"
                marg = "crenate" if i < 6 else "serrate"
                csv_lines.append(f"{cat},{sp},{bl:.2f},{bw:.2f},{pl:.2f},{vest},{marg},12.0")
            (st_dir / "data" / "morphometrics" / "study_landmarks.tps").write_text("\n".join(tps_lines) + "\n", encoding="utf-8")
            (st_dir / "data" / "morphometrics" / "study_traits.csv").write_text("\n".join(csv_lines) + "\n", encoding="utf-8")
            app.state.active_study = {"study_id": "packera_morph_test", "study_dir": str(st_dir), "db_path": str(db_p), "target_genus": "Packera", "bauplan_id": "herb_rosette_cauline"}

            demo = client.post("/api/v2/morphometrics/sync-active-study", json={"target_genus": "Packera"})
            self.assertEqual(demo.status_code, 200, demo.text)
            body = demo.json()
            self.assertGreaterEqual(body["profile"]["n_specimens"], 12)
            self.assertEqual(body["profile"]["calibration_pct"], 100.0)
            self.assertGreaterEqual(len(body["diagnostic_key_preview"]), 4)
            self.assertTrue(Path(body["plan_path"]).is_file())

            # Switch Bauplan to succulent_stem_cladode via /config -> locks closed_efa_harmonics!
            cfg = client.post("/api/v2/morphometrics/config", json={
                "bauplan_id": "succulent_stem_cladode",
                "symmetry_mode": "preserve_asymmetry",
                "use_closed_efa_primary": False,
                "strict_scale_firewall": True,
            })
            self.assertEqual(cfg.status_code, 200)
            cbody = cfg.json()
            self.assertEqual(cbody["profile"]["bauplan_id"], "succulent_stem_cladode")
            compat = {c["analysis_id"]: c for c in cbody["plan"]["compatibility"]}
            self.assertFalse(compat["closed_efa_harmonics"]["applicable"])
            self.assertTrue(compat["procrustes_gpa_landmarks"]["applicable"])

            # Verify Publication Studio keys endpoint automatically receives ranked morph key characters!
            kc = client.get("/api/v2/morphometrics/key-characters").json()
            self.assertGreaterEqual(kc["n_characters"], 4)
            pub_resp = client.post("/api/v2/publication/keys-and-protologue", json={
                "focal_taxon": "Packera alpha",
                "sister_taxa": ["Packera beta"],
                "output_dir": str(ws / "pub_out"),
                "key_style": "fsus",
                "vouchers": [
                    {"catalogNumber": "A1", "species_standardized": "Packera alpha", "blade_length_mm": 64.0},
                    {"catalogNumber": "A2", "species_standardized": "Packera alpha", "blade_length_mm": 67.0},
                    {"catalogNumber": "B1", "species_standardized": "Packera beta", "blade_length_mm": 42.0},
                    {"catalogNumber": "B2", "species_standardized": "Packera beta", "blade_length_mm": 45.0},
                ],
            })
            self.assertEqual(pub_resp.status_code, 200)
            pbody = pub_resp.json()
            self.assertGreaterEqual(len(pbody["ranked_morph_key_characters"]), 4)
            self.assertIn("Diagnostic Morphometric & Discrete Key Characters", pbody["key_markdown"])


if __name__ == "__main__":
    unittest.main()
