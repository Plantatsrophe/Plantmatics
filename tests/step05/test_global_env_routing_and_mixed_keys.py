"""Phase D tests: coordinate-gated global COG routing, dynamic Stage 6B registry, mixed discrete+continuous 8-style keys."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.ecology.layers import download_environmental_layers as dl_env
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.harvest.authority.build_historical_infraspecific_registry import sync_historical_registry_and_csv
from plantmatics.publication.monograph.monograph_keys_and_protologues import (
    SUPPORTED_KEY_STYLES,
    build_empirical_po_character_matrix,
    build_generic_dichotomous_leads,
    export_delta_multiaccess_bundle,
    export_lucid_multiaccess_json,
    render_multistyle_dichotomous_key,
)
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd


class TestGlobalEnvRoutingAndMixedKeys(unittest.TestCase):
    def test_non_conus_australian_bornean_cohort_skips_conus_downloaders_and_stages_global_cog(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            v_csv = root / "australian_vouchers.csv"
            with v_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["catalogNumber", "species_standardized", "decimalLatitude", "decimalLongitude"])
                w.writerow(["MEL001", "Eucalyptus regnans", "-37.72", "145.70"])
                w.writerow(["MEL002", "Eucalyptus obliqua", "-42.88", "147.33"])
                w.writerow(["SAN003", "Nepenthes rajah", "6.05", "116.58"])

            with (
                patch.object(dl_env, "ensure_solus100_layers", side_effect=AssertionError("SOLUS100 must be skipped outside CONUS")),
                patch.object(dl_env, "ensure_sgmc_layer", side_effect=AssertionError("SGMC must be skipped outside CONUS")),
                patch.object(dl_env, "ensure_dem_3dep_layers", side_effect=AssertionError("3DEP must be skipped outside CONUS")),
            ):
                res = dl_env.ensure_environmental_layers(
                    env_dir=root / "env",
                    vouchers_csv=v_csv,
                    workspace_root=root,
                )
            self.assertEqual(res["status"], "global_cog_ready")
            self.assertTrue(res["conus_downloaders_skipped"])
            self.assertTrue(Path(res["global_cog_plan_path"]).is_file())
            self.assertGreaterEqual(len(res["global_cog_plan"]["layers"]), 19)

    def test_dynamic_stage6b_registry_for_non_packera_genus_from_col_backbone_csv(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_p = root / "quercus.sqlite"
            get_db_connection(db_p, init_schema=True).close()
            tax_dir = root / "taxonomy"
            tax_dir.mkdir(parents=True, exist_ok=True)
            bb_csv = tax_dir / "public_taxon_backbone_profiles.csv"
            with bb_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["species_standardized", "heterotypic_synonyms_json"])
                w.writerow([
                    "Quercus alba",
                    json.dumps(["Quercus alba var. latiloba Sarg. 1918", "Quercus alba var. pinnatifida Michx. 1801"]),
                ])
                w.writerow([
                    "Quercus stellata",
                    json.dumps(["Quercus stellata var. paludosa Sarg. 1918"]),
                ])
            stats = sync_historical_registry_and_csv(
                db_path=db_p,
                taxonomy_dir=tax_dir,
                target_genus="Quercus",
                backbone_csv=bb_csv,
            )
            self.assertEqual(stats["n_concepts"], 3)
            out_csv = tax_dir / "historical_infraspecific_concepts.csv"
            with out_csv.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertTrue(all(r["parent_species"].startswith("Quercus ") for r in rows))
            self.assertFalse(any("Packera" in r["nomenclatural_action_needed"] for r in rows))

    def test_mixed_discrete_and_continuous_keys_across_all_8_flora_styles_and_editable_export(self) -> None:
        self.assertEqual(len(SUPPORTED_KEY_STYLES), 8)
        records = [
            {"species_standardized": "Asplenium trichomanes", "indusium_shape": "linear", "blade_length_mm": 120.0, "catalogNumber": "A1"},
            {"species_standardized": "Asplenium trichomanes", "indusium_shape": "linear", "blade_length_mm": 128.0, "catalogNumber": "A2"},
            {"species_standardized": "Polystichum acrostichoides", "indusium_shape": "peltate", "blade_length_mm": 340.0, "catalogNumber": "P1"},
            {"species_standardized": "Polystichum acrostichoides", "indusium_shape": "peltate", "blade_length_mm": 355.0, "catalogNumber": "P2"},
            {"species_standardized": "Dryopteris marginalis", "indusium_shape": "reniform", "blade_length_mm": 410.0, "catalogNumber": "D1"},
            {"species_standardized": "Dryopteris marginalis", "indusium_shape": "reniform", "blade_length_mm": 425.0, "catalogNumber": "D2"},
        ]
        cmat = build_empirical_po_character_matrix(records)
        char_types = {c["trait_key"]: c["trait_type"] for c in cmat["characters"]}
        self.assertEqual(char_types["indusium_shape"], "discrete")
        self.assertEqual(char_types["blade_length_mm"], "continuous")

        leads = build_generic_dichotomous_leads(cmat)
        self.assertGreaterEqual(len(leads), 4)
        self.assertTrue(any("Indusium shape:" in ld["lead_text"] for ld in leads))

        for style in SUPPORTED_KEY_STYLES:
            rendered = render_multistyle_dichotomous_key(leads, style=style, title="Key to Focal Ferns")
            self.assertIn(style.upper(), rendered)
            self.assertIn("Asplenium trichomanes", rendered)

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            delta = export_delta_multiaccess_bundle(cmat, root / "delta")
            self.assertIn(",UM", Path(delta["specs"]).read_text(encoding="utf-8"))
            self.assertIn(",RN", Path(delta["specs"]).read_text(encoding="utf-8"))
            lucid = json.loads(Path(export_lucid_multiaccess_json(cmat, root / "lucid.json")).read_text(encoding="utf-8"))
            ftypes = {f["trait_key"]: f["type"] for f in lucid["features"]}
            self.assertEqual(ftypes["indusium_shape"], "discrete_states")
            self.assertEqual(ftypes["blade_length_mm"], "numeric_interval")

            # Verify inline user edits propagate through API into TaxPub XML, LaTeX, and .docx
            app = create_plantmatics_app(workspace_root=root, db_path=root / "pub.sqlite")
            client = TestClient(app)
            r = client.post("/api/v2/publication/keys-and-protologue", json={
                "focal_taxon": "Asplenium trichomanes",
                "sister_taxa": ["Dryopteris marginalis"],
                "key_style": "phytotaxa",
                "diagnosis": "CUSTOM_EDITED_DIAGNOSIS_TOKEN",
                "description": "CUSTOM_EDITED_DESCRIPTION_TOKEN",
                "custom_key_markdown": "1. Custom edited indusium lead ...... **_Asplenium trichomanes_**",
                "vouchers": records,
                "output_dir": str(root / "pub_out"),
            })
            self.assertEqual(r.status_code, 200)
            body = r.json()
            self.assertIn("Custom edited indusium lead", body["key_markdown"])
            self.assertIn("CUSTOM_EDITED_DIAGNOSIS_TOKEN", Path(body["taxpub_xml_path"]).read_text(encoding="utf-8"))
            self.assertIn("CUSTOM\\_EDITED\\_DESCRIPTION\\_TOKEN", Path(body["latex_path"]).read_text(encoding="utf-8"))
            self.assertTrue(Path(body["docx_path"]).is_file())

    def test_warm_r_global_resolve_ecoregion_and_global_basemap_fallback(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript unavailable under --fast")
        expr = r"""
        source("plantmatics/morphometrics/dissected_and_eco/ecoregion_epa_spatial.R")
        source("plantmatics/figures/shared/basemap_global_adaptive.R")
        ecos <- infer_epa_level3_ecoregion(c(-37.7, 6.05, 48.85), c(145.7, 116.58, 2.35))
        spec_au <- resolve_global_crs_spec_r(c(145.7, 147.3), c(-37.7, -42.8))
        cat(paste(ecos, collapse="|"), "::", spec_au$region_code, "::", spec_au$crs_epsg, "\n", sep="")
        """
        res = run_warm_r_cmd(["Rscript", "-e", expr], stage_key="step05")
        self.assertEqual(res.returncode, 0, res.stderr)
        out = res.stdout.strip()
        self.assertIn("Australasian_Temperate_Forest", out)
        self.assertIn("Indomalayan_Tropical_Rainforest", out)
        self.assertIn("Palearctic_Temperate_Broadleaf", out)
        self.assertIn("::oceania::3577", out)


if __name__ == "__main__":
    unittest.main()
