#!/usr/bin/env python3
"""Phase B tests: universal vascular taxon standardizer, dynamic base-x/holocentric cytology, and R label parity."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from fastapi.testclient import TestClient

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.genomics.download import download_public_cytology as dl_cyto
from plantmatics.genomics.ingest.universal_cytology_engine import (
    classify_universal_cytotype,
    infer_genus_base_x,
    is_asteraceae_context,
    is_holocentric_taxon,
    parse_byo_cytology_csv,
)
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.harvest.intake.universal_taxon_standardizer import standardize_vascular_taxon
from plantmatics.pipeline.campaigns import resolve_genus_monograph as rgm
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd


class TestUniversalTaxonAndCytologyEngine(unittest.TestCase):
    """Verify vascular-plant-wide taxon standardization and dynamic cytology across diverse clades."""

    def test_universal_taxon_standardizer_across_genera_ranks_and_nothospecies(self) -> None:
        self.assertEqual(standardize_vascular_taxon("Quercus alba L.", target_genus="Quercus"), "Quercus alba")
        self.assertEqual(
            standardize_vascular_taxon("Eucalyptus globulus Labill. subsp. bicostata", target_genus="Eucalyptus", preserve_infraspecific=True),
            "Eucalyptus globulus subsp. bicostata",
        )
        self.assertEqual(
            standardize_vascular_taxon("Asplenium x ebenoides R.R. Scott", target_genus="Asplenium"),
            "Asplenium × ebenoides",
        )
        self.assertEqual(
            standardize_vascular_taxon("Carex stricta Lam.", allow_any_genus=True),
            "Carex stricta",
        )
        self.assertEqual(
            standardize_vascular_taxon("Quercus sp. nov.", target_genus="Quercus"),
            "Quercus sp. nov.",
        )
        self.assertIsNone(standardize_vascular_taxon("Quercus cf. alba", target_genus="Quercus"))
        self.assertIsNone(standardize_vascular_taxon("Quercus alba x Quercus stellata", target_genus="Quercus"))

        # Runtime target_genus works dynamically inside resolve_genus_monograph without re-importing
        with mock.patch.dict(os.environ, {"PLANTMATICS_TARGET_GENUS": "Quercus"}):
            self.assertEqual(rgm._clean_binomial("Quercus margaretta (Ashe) Small"), "Quercus margaretta")
            self.assertEqual(rgm._resolve_default_prefix(None, "global"), "quercus")
        with mock.patch.dict(os.environ, {"PLANTMATICS_TARGET_GENUS": "Packera"}):
            self.assertEqual(rgm._resolve_default_prefix(None, "eastern_na"), "eastern_na")

    def test_dynamic_base_x_inference_across_quercus_eucalyptus_asplenium_carex_and_packera(self) -> None:
        # Quercus: x = 12 (2n = 24 -> 2x)
        q_inf = infer_genus_base_x([24, 24, 24], target_genus="Quercus", target_family="Fagaceae")
        self.assertEqual(q_inf["base_x"], 12)
        self.assertFalse(q_inf["holocentric"])
        q_cls = classify_universal_cytotype(12, 24, base_x=q_inf["base_x"], target_genus="Quercus")
        self.assertEqual((q_cls["ploidy_level"], q_cls["cytotype_label"]), (2, "2x"))

        # Eucalyptus: x = 11 (2n = 22 -> 2x)
        e_inf = infer_genus_base_x([22, 22, 44], target_genus="Eucalyptus", target_family="Myrtaceae")
        self.assertEqual(e_inf["base_x"], 11)
        self.assertEqual(classify_universal_cytotype(None, 44, base_x=e_inf["base_x"], target_genus="Eucalyptus")["cytotype_label"], "4x")

        # Asplenium: x = 36 (2n = 72 -> 2x, 2n = 144 -> 4x)
        a_inf = infer_genus_base_x([72, 72, 144], target_genus="Asplenium", target_family="Aspleniaceae")
        self.assertEqual(a_inf["base_x"], 36)
        self.assertEqual(classify_universal_cytotype(None, 72, base_x=36, target_genus="Asplenium")["cytotype_label"], "2x")
        self.assertEqual(classify_universal_cytotype(None, 144, base_x=36, target_genus="Asplenium")["cytotype_label"], "4x")

        # Carex (Cyperaceae): auto holocentric agmatoploid bypass without false 'aneuploid'
        self.assertTrue(is_holocentric_taxon("Carex"))
        self.assertTrue(is_holocentric_taxon("", "Juncaceae"))
        c_inf = infer_genus_base_x([52, 54, 56], target_genus="Carex")
        self.assertTrue(c_inf["holocentric"])
        self.assertTrue(c_inf["dysploid_series_detected"])
        c_cls = classify_universal_cytotype(None, 54, holocentric=True, target_genus="Carex")
        self.assertEqual(c_cls["cytotype_label"], "2n=54 (holocentric)")
        self.assertEqual(c_cls["is_aneuploid_or_odd_ploid"], 0)

        # Packera regression parity (x = 22/23)
        p_cls = classify_universal_cytotype(23, 46, target_genus="Packera")
        self.assertEqual((p_cls["base_x"], p_cls["ploidy_level"], p_cls["cytotype_label"]), (23, 2, "2x"))

    def test_ccdb_dynamic_genus_and_icna_asteraceae_gate_plus_byo_cytology_api(self) -> None:
        self.assertFalse(is_asteraceae_context("Quercus", "Fagaceae"))
        self.assertTrue(is_asteraceae_context("Packera"))

        seen_urls: list[str] = []

        def _fake_http(url: str, timeout: int = 25, retries: int = 3) -> bytes:
            seen_urls.append(url)
            if "genus=Quercus" in url:
                return json.dumps([
                    {"id": "q1", "original_name": "Quercus alba L.", "sporophytic": "24", "gametophytic": "12"},
                ]).encode("utf-8")
            raise AssertionError(f"Unexpected URL queried: {url}")

        with mock.patch.object(dl_cyto, "_http_request", side_effect=_fake_http):
            ccdb_rows = dl_cyto._fetch_ccdb({}, target_genus="Quercus")
            icna_rows = dl_cyto._fetch_icna({}, target_genus="Quercus", target_family="Fagaceae")
        self.assertTrue(any("genus=Quercus" in u for u in seen_urls))
        self.assertEqual(len(ccdb_rows), 1)
        self.assertEqual(ccdb_rows[0]["species_standardized"], "Quercus alba")
        self.assertEqual(icna_rows, [])

        byo_csv = "\n".join([
            "catalogNumber,species,2n,n,2C_pg",
            "NCU_ASP_01,Asplenium platyneuron,72,36,8.4",
            "NCU_ASP_02,Asplenium × ebenoides,144,72,16.9",
        ]) + "\n"
        parsed = parse_byo_cytology_csv(byo_csv, is_raw_text=True, target_genus="Asplenium")
        self.assertEqual(parsed["inference"]["base_x"], 36)
        self.assertEqual(parsed["n_records"], 2)
        self.assertEqual(parsed["records"][1]["cytotype_label"], "4x")

        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            app = create_plantmatics_app(workspace_root=ws, db_path=ws / "byo.sqlite")
            client = TestClient(app)
            resp = client.post("/api/v2/genomics/cytology", json={
                "target_genus": "Asplenium",
                "cytology_csv_text": byo_csv,
            })
            self.assertEqual(resp.status_code, 200)
            body = resp.json()
            self.assertEqual(body["inference"]["base_x"], 36)
            self.assertEqual(body["persisted_db_rows"], 2)

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_r_taxon_label_utils_and_theme_handle_any_vascular_genus(self) -> None:
        r_code = f"""
        source({json.dumps(str(PROJECT_ROOT / "plantmatics/figures/shared/pub_taxon_label_utils.R"))})
        source({json.dumps(str(PROJECT_ROOT / "plantmatics/figures/shared/theme_plantmatics_pub.R"))})
        v <- standardize_taxon_name(c("Quercus alba L.", "Asplenium × ebenoides", "Eucalyptus globulus", "Quercus sp. nov."))
        stopifnot(identical(v[1], "Quercus alba"), identical(v[2], "Asplenium × ebenoides"), identical(v[3], "Eucalyptus globulus"), identical(v[4], "Quercus sp. nov."))
        df <- data.frame(species_standardized = c("Eucalyptus globulus", "Quercus alba"), infraspecific_taxon = c("subsp. bicostata", "var. latiloba"), stringsAsFactors = FALSE)
        lbl <- resolve_taxon_or_rank_vector(df, group_col = "infraspecific_taxon")
        stopifnot(identical(lbl[1], "Eucalyptus globulus subsp. bicostata"), identical(lbl[2], "Quercus alba var. latiloba"))
        cat("R_UNIVERSAL_TAXON_OK\\n")
        """
        proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step07", skip_figures=True)
        self.assertEqual(proc.returncode, 0, msg=f"R universal taxon error:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("R_UNIVERSAL_TAXON_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
