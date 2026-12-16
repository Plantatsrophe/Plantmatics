"""Phase 3 verification suite: FastAPI/WS backend, vouchered curation, keys/TaxPub/Docx, IUCN, and RO-Crate."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock
import xml.etree.ElementTree as ET
import zipfile

from fastapi.testclient import TestClient
from PIL import Image

import main as cli_main
from plantmatics.publication.monograph.iucn_redlist_redaction import (
    compute_iucn_criterion_b_metrics,
    decrypt_sensitive_localities_vault,
    encrypt_sensitive_localities_vault,
)
from plantmatics.publication.monograph.methods_gbif_doi import build_gbif_derived_dataset_payload, mint_gbif_derived_dataset_doi
from plantmatics.publication.monograph.monograph_keys_and_protologues import (
    build_empirical_po_character_matrix,
    build_generic_dichotomous_leads,
    render_multistyle_dichotomous_key,
)
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.runtime.rocrate_packager import inspect_plantmatics_rocrate
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.curation_service import assert_physical_voucher_record
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _v(cat: str, sp: str, inst: str, col: str, num: str, dt: str, st: str, co: str, loc: str, lat: float, lon: float, ds: str, bl: float, bw: float, ld: float, vd: float, cc: float) -> dict:
    return {
        "catalogNumber": cat, "species_standardized": sp, "institutionCode": inst,
        "recordedBy": col, "recordNumber": num, "eventDate": dt, "countryCode": "US",
        "stateProvince": st, "county": co, "locality": loc, "decimalLatitude": lat,
        "decimalLongitude": lon, "datasetKey": ds, "blade_length_cm": bl,
        "blade_width_cm": bw, "lobe_depth_ratio": ld, "vest_density": vd, "capitula_count": cc,
    }


def _sample_cohort_vouchers() -> list[dict]:
    return [
        _v("NCU001001", "Packera dubia", "NCU", "B. Fuller", "101", "2024-04-18", "SC", "Kershaw", "Forty Acre Rock", 34.6712, -80.5254, "ds-ncu-1", 3.4, 1.6, 0.48, 0.12, 11.0),
        _v("NCU001002", "Packera dubia", "NCU", "B. Fuller", "102", "2024-04-19", "SC", "Lancaster", "Flat Creek outcrop", 34.6765, -80.5198, "ds-ncu-1", 3.8, 1.8, 0.52, 0.15, 13.0),
        _v("NCU001003", "Packera dubia", "USCH", "J. Nelson", "4412", "2022-04-12", "SC", "Kershaw", "Granite glade", 34.6688, -80.5311, "ds-usch-2", 3.5, 1.7, 0.50, 0.14, 12.0),
        _v("NCU002001", "Packera anonyma", "NCU", "A. Weakley", "8810", "2021-05-10", "NC", "Orange", "Piedmont woods", 35.9132, -79.0558, "ds-ncu-1", 7.6, 3.2, 0.16, 0.62, 28.0),
        _v("NY002002", "Packera anonyma", "NY", "R. Kral", "71204", "1998-05-22", "GA", "Clarke", "Creek terrace", 33.9519, -83.3576, "ds-ny-3", 8.1, 3.5, 0.14, 0.68, 31.0),
        _v("GH002003", "Packera anonyma", "GH", "M. Fernald", "9921", "1941-05-15", "VA", "Sussex", "Dry pine woods", 36.9196, -77.2602, "ds-gh-4", 7.9, 3.3, 0.18, 0.64, 29.0),
        _v("MO002004", "Packera anonyma", "MO", "G. Yatskievych", "14011", "2010-05-28", "KY", "Rowan", "Sandstone ridge", 38.1840, -83.4327, "ds-mo-5", 8.4, 3.6, 0.15, 0.66, 33.0),
    ]


class TestPhase3BackendCurationMonograph(unittest.TestCase):
    """End-to-end verification for Phase 3 backend, curation, monograph, IUCN, and RO-Crate modules."""

    def test_fastapi_ui_contracts_composer_guardrails_auth_and_websocket_job(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            db_p = Path(tmp) / "plantmatics.sqlite"
            open_cloned_test_db(db_p)

            def _fake_exec(req: dict, emit) -> dict:
                emit({"type": "progress", "step": "03", "pct": 50, "message": "Morphometrics running"})
                return {"run_id": req.get("run_id") or "run_mock", "status": "ok"}

            app = create_plantmatics_app(workspace_root=Path(tmp), db_path=db_p, api_token="ssh-secret-token", job_executor=_fake_exec)
            client = TestClient(app)
            hdr = {"Authorization": "Bearer ssh-secret-token"}

            r_health = client.get("/api/v2/health")
            self.assertEqual(r_health.status_code, 200)
            self.assertTrue(r_health.json()["auth_required"])
            self.assertTrue(r_health.json()["remote_ssh_attach_supported"])

            self.assertEqual(client.get("/api/v2/ui/design-tokens").status_code, 401)
            tokens = client.get("/api/v2/ui/design-tokens", headers=hdr).json()
            self.assertEqual(tokens["palette"]["dark_studio"]["bg_canvas"], "#14171A")
            self.assertEqual(tokens["palette"]["dark_studio"]["bg_reading_sheet"], "#F7F4EE")
            ws_presets = client.get("/api/v2/ui/workspace-presets", headers=hdr).json()["presets"]
            self.assertEqual(len(ws_presets), 10)
            self.assertIn("voucher_harvester", {p["preset_id"] for p in ws_presets})
            self.assertIn("morphometrics_studio", {p["preset_id"] for p in ws_presets})
            self.assertIn("ecology_studio", {p["preset_id"] for p in ws_presets})
            self.assertIn("genomics_studio", {p["preset_id"] for p in ws_presets})
            self.assertGreaterEqual(len(client.get("/api/v2/ui/recipes", headers=hdr).json()["recipes"]), 5)
            self.assertEqual(len(client.get("/api/v2/bauplans", headers=hdr).json()["bauplans"]), 12)

            pp = client.post("/api/v2/composer/plan", headers=hdr, json={"modalities": ["morphometrics"], "target_genus": "Carex"})
            self.assertEqual(pp.status_code, 200)
            self.assertEqual(pp.json()["resolved_bauplan"]["bauplan_id"], "graminoid_cyperoid_culm")
            self.assertFalse(pp.json()["formal_species_split_eligible"])

            pc = client.post(
                "/api/v2/composer/plan",
                headers=hdr,
                json={"modalities": ["morphometrics", "ecology"], "target_genus": "Quercus", "custom_overrides": {"alpha_threshold": 0.01}},
            ).json()
            self.assertTrue(pc["exploratory_custom_threshold"])
            self.assertEqual(pc["resolved_evolutionary_mode"], "homoploid_syngameon")

            bad = client.post("/api/v2/composer/plan", headers=hdr, json={"modalities": ["morphometrics"], "custom_overrides": {"disable_oof_cv": True}})
            self.assertEqual(bad.status_code, 422)

            j_resp = client.post("/api/v2/jobs", headers=hdr, json={"run_id": "run_ws_test", "modalities": ["morphometrics"], "dry_run": True})
            self.assertEqual(j_resp.status_code, 200)
            job_id = j_resp.json()["job_id"]

            events = []
            with client.websocket_connect(f"/ws/v2/jobs/{job_id}?token=ssh-secret-token") as ws:
                for _ in range(10):
                    ev = ws.receive_json()
                    events.append(ev)
                    if ev.get("type") in {"completed", "failed"}:
                        break
            self.assertIn("completed", [e.get("type") for e in events])

    def test_vouchered_local_scan_ocr_import_blocks_inaturalist_and_concurrent_curation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)

            scan1, scan2 = tmp_p / "sheet_01.png", tmp_p / "sheet_02.png"
            Image.new("RGB", (640, 480), color=(238, 232, 218)).save(scan1)
            Image.new("RGB", (640, 480), color=(234, 228, 214)).save(scan2)

            client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))
            imp = client.post(
                "/api/v2/curation/import-local",
                json={
                    "scan_paths": [str(scan1), str(scan2)],
                    "ocr_text_by_file": {
                        "sheet_01.png": "NCU009101\nPackera dubia\nColl: B. Fuller #401\n2024-04-20\nKershaw County\n34.6712, -80.5254",
                        "sheet_02.png": "NCU009102\nPackera anonyma\nColl: A. Weakley #912\n2023-05-14\nOrange County\n35.9132, -79.0558",
                    },
                    "institution_code": "NCU", "curator_name": "Brandon Fuller", "curator_orcid": "0000-0002-1234-5678",
                },
            )
            self.assertEqual(imp.status_code, 200, imp.text)
            self.assertEqual(imp.json()["n_imported"], 2)

            with self.assertRaises(ValueError):
                assert_physical_voucher_record({"basisOfRecord": "HUMAN_OBSERVATION"})
            bad_csv = tmp_p / "bad_inat.csv"
            bad_csv.write_text("filename,catalogNumber,basisOfRecord,datasetName\nsheet_01.png,INAT123,HUMAN_OBSERVATION,iNaturalist\n", encoding="utf-8")
            self.assertEqual(client.post("/api/v2/curation/import-local", json={"scan_paths": [str(scan1)], "metadata_csv": str(bad_csv)}).status_code, 422)

            def _submit(idx: int) -> int:
                if idx % 3 == 0:
                    pay = {"catalogNumber": "NCU009101", "action_type": "CALIBRATE_SCALE_2CLICK", "curator_name": "Brandon Fuller", "curator_orcid": "0000-0002-1234-5678", "new_value": {"p1": [0.0, 0.0], "p2": [240.0, 0.0], "known_mm": 10.0}, "rationale": f"caliper {idx}"}
                elif idx % 3 == 1:
                    pay = {"catalogNumber": "NCU009102", "action_type": "DETERMINATION_REASSIGN", "curator_name": "Brandon Fuller", "curator_orcid": "0000-0002-1234-5678", "previous_value": "Packera anonyma", "new_value": "Packera dubia", "rationale": f"phyllary {idx}"}
                else:
                    pay = {"catalogNumber": "NCU009101", "action_type": "DETERMINATION_APPROVE", "curator_name": "Brandon Fuller", "curator_orcid": "0000-0002-1234-5678", "new_value": {"species_standardized": "Packera dubia"}, "rationale": f"ok {idx}"}
                return client.post("/api/v2/curation/action", json=pay).status_code

            with ThreadPoolExecutor(max_workers=6) as pool:
                self.assertEqual(list(pool.map(_submit, range(12))), [200] * 12)
            self.assertGreaterEqual(client.get("/api/v2/curation/history").json()["n_actions"], 14)

            conn = get_db_connection(db_p)
            try:
                sp = conn.execute("SELECT species_standardized FROM vouchers WHERE catalogNumber = 'NCU009102';").fetchone()[0]
                self.assertEqual(sp, "Packera dubia")
            finally:
                conn.close()

            ev = client.get("/api/v2/runs/run_test/vouchers/NCU009101/evidence").json()
            self.assertEqual([p["stream"] for p in ev["pills"]], ["Morph", "Niche", "Pheno", "DNA", "Type"])
            bm = client.get("/api/v2/runs/run_test/brushing-matrix").json()
            self.assertEqual(bm["n_vouchers"], 2)
            self.assertEqual(len(bm["vouchers"]), 2)

            for portal in ("symbiota", "specify7", "brahms"):
                out_csv = tmp_p / f"writeback_{portal}.csv"
                r_dwc = client.post("/api/v2/curation/export-dwc", json={"target_portal": portal, "output_csv_path": str(out_csv)})
                self.assertEqual(r_dwc.status_code, 200, r_dwc.text)
                with out_csv.open("r", encoding="utf-8") as fh:
                    self.assertGreaterEqual(len(list(csv.DictReader(fh))), 2)

            slip_png, slip_pdf = tmp_p / "slips.png", tmp_p / "slips.pdf"
            r_slips = client.post(
                "/api/v2/curation/annotation-slips",
                json={
                    "entries": [{"catalogNumber": "NCU009101", "scientificName": "Packera dubia", "identifiedBy": "Brandon Fuller", "curator_orcid": "0000-0002-1234-5678", "dateIdentified": "2026-12-12", "identificationRemarks": "Granite topotype"}],
                    "output_png_path": str(slip_png), "output_pdf_path": str(slip_pdf),
                },
            )
            self.assertEqual(r_slips.status_code, 200)
            self.assertTrue(slip_pdf.read_bytes().startswith(b"%PDF"))
            with Image.open(slip_png) as im:
                self.assertGreaterEqual(im.width, 2000)

    def test_multistyle_keys_delta_lucid_taxpub_latex_and_docx_protologue(self) -> None:
        vouchers = _sample_cohort_vouchers()
        cmat = build_empirical_po_character_matrix(vouchers)
        leads = build_generic_dichotomous_leads(cmat)
        for style in ("fsus", "fna", "phytokeys", "systematic_botany"):
            ktxt = render_multistyle_dichotomous_key(leads, style=style, title="Key to Packera")
            self.assertIn("Packera dubia", ktxt)
            self.assertIn("Packera anonyma", ktxt)

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))

            resp = client.post(
                "/api/v2/publication/keys-and-protologue",
                json={
                    "focal_taxon": "Packera dubia", "sister_taxa": ["Packera anonyma"],
                    "authorship": "(Spreng.) Trock & Mabb.", "taxon_status": "sp. reval.",
                    "key_style": "phytokeys", "diagnosis": "Shorter blades and deeper basal sinuses.",
                    "description": "Perennial herb of granitic flatrocks.", "distribution": "South Carolina Piedmont.",
                    "vouchers": vouchers, "verified_catalog_numbers": ["NCU001001", "NCU001002"],
                    "output_dir": str(tmp_p / "monograph_out"),
                },
            )
            self.assertEqual(resp.status_code, 200, resp.text)
            body = resp.json()
            self.assertIn("(NCU!)", body["specimens_examined"])
            for k in ("specs", "chars", "items"):
                self.assertTrue(Path(body["delta_paths"][k]).is_file())
            self.assertEqual(json.loads(Path(body["lucid_json_path"]).read_text(encoding="utf-8"))["schema"], "plantmatics.lucid.multiaccess.v2")
            xml_txt = Path(body["taxpub_xml_path"]).read_text(encoding="utf-8")
            self.assertEqual(ET.fromstring(xml_txt).tag, "article")
            self.assertIn("taxon-treatment", xml_txt)
            self.assertIn(r"\begin{document}", Path(body["latex_path"]).read_text(encoding="utf-8"))
            with zipfile.ZipFile(body["docx_path"], "r") as zf:
                self.assertIn("word/document.xml", zf.namelist())
                self.assertIn("Packera dubia", zf.read("word/document.xml").decode("utf-8"))

    def test_methods_gbif_doi_iucn_eoo_aoo_aes256_redaction_and_rocrate_reader(self) -> None:
        vouchers = _sample_cohort_vouchers()
        widespread = [
            {
                "catalogNumber": f"LC{r:02d}{c:02d}",
                "species_standardized": "Packera aurea",
                "institutionCode": "NCU",
                "datasetKey": "ds-ncu-1",
                "decimalLatitude": round(34.0 + r * 0.15, 4),
                "decimalLongitude": round(-84.0 + c * 0.15, 4),
            }
            for r in range(28)
            for c in range(28)
        ]
        iucn = compute_iucn_criterion_b_metrics(vouchers + widespread)
        self.assertEqual(iucn["Packera dubia"]["iucn_preliminary_category"], "CR")
        self.assertTrue(iucn["Packera dubia"]["requires_locality_redaction"])
        self.assertEqual(iucn["Packera aurea"]["iucn_preliminary_category"], "LC")
        self.assertEqual(iucn["Packera aurea"]["natureserve_g_rank_est"], "G5")
        self.assertFalse(iucn["Packera aurea"]["requires_locality_redaction"])

        vault = encrypt_sensitive_localities_vault(vouchers, passphrase="CustomBotanyVault#2027", sensitive_taxa=["Packera dubia"])
        recovered = decrypt_sensitive_localities_vault(vault, passphrase="CustomBotanyVault#2027")
        self.assertEqual(len(recovered), 3)
        self.assertAlmostEqual(recovered[0]["decimalLatitude"], 34.6712, places=4)
        with self.assertRaises(ValueError):
            decrypt_sensitive_localities_vault(vault, passphrase="wrong-password")

        gbif_pay = build_gbif_derived_dataset_payload(vouchers, title="Packera Study", description="Herbarium vouchers", source_url="https://example.org/p")
        doi_res = mint_gbif_derived_dataset_doi(
            gbif_pay, username="botanist", password="pw", http_post_fn=lambda _u, _b, _h: {"doi": "10.15468/dd.test999"},
        )
        self.assertEqual(doi_res["doi"], "10.15468/dd.test999")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            db_p = tmp_p / "plantmatics.sqlite"
            open_cloned_test_db(db_p)
            client = TestClient(create_plantmatics_app(workspace_root=tmp_p, db_path=db_p))

            r_mi = client.post(
                "/api/v2/publication/methods-and-iucn",
                json={
                    "target_genus": "Packera", "active_modalities": ["vision", "morphometrics", "ecology"],
                    "bauplan_id": "herb_rosette_cauline", "exploratory_custom_threshold": True,
                    "custom_threshold_overrides": {"alpha_threshold": 0.01}, "vouchers": vouchers,
                    "vault_passphrase": "CustomBotanyVault#2027", "output_dir": str(tmp_p / "mi_out"),
                },
            )
            self.assertEqual(r_mi.status_code, 200, r_mi.text)
            mi_body = r_mi.json()
            self.assertIn("Exploratory Custom-Threshold", mi_body["methods"]["methods_markdown"])
            self.assertTrue(mi_body["vault_encrypted"])
            red_dubia = [v for v in mi_body["public_vouchers_redacted"] if v["species_standardized"] == "Packera dubia"]
            self.assertTrue(all(v["locality_redacted"] for v in red_dubia))
            self.assertAlmostEqual(red_dubia[0]["decimalLatitude"], 34.65, places=2)

            fig_p = tmp_p / "fig01_plate.png"
            Image.new("RGB", (300, 200), color=(255, 255, 255)).save(fig_p)
            bundle_p = tmp_p / "packera_study.plantmatics"
            r_ro = client.post(
                "/api/v2/publication/rocrate",
                json={
                    "output_bundle_path": str(bundle_p), "study_title": "Packera dubia Bundle", "run_id": "run_ro_01",
                    "target_genus": "Packera", "gbif_derived_doi": "10.15468/dd.test999",
                    "exploratory_custom_threshold": True, "vouchers": vouchers, "artifact_files": [str(fig_p)],
                    "methods_markdown": mi_body["methods"]["methods_markdown"], "bibtex_text": mi_body["methods"]["bibtex"],
                    "public_reviewer_mode": True, "vault_passphrase": "CustomBotanyVault#2027",
                },
            )
            self.assertEqual(r_ro.status_code, 200, r_ro.text)
            self.assertTrue(r_ro.json()["has_encrypted_vault"])
            insp = client.post("/api/v2/reader/inspect", json={"bundle_path": str(bundle_p)}).json()
            self.assertTrue(insp["valid"])
            self.assertEqual(insp["reader_index"]["gbif_derived_doi"], "10.15468/dd.test999")
            self.assertTrue(insp["reader_index"]["zero_compute_reader_mode"])

            tampered_p = tmp_p / "tampered.plantmatics"
            with zipfile.ZipFile(bundle_p, "r") as src, zipfile.ZipFile(tampered_p, "w") as dst:
                for info in src.infolist():
                    data = src.read(info.filename)
                    if info.filename == "manuscript/methods.md":
                        data = data + b"\nTAMPERED"
                    dst.writestr(info, data)
            insp_bad = inspect_plantmatics_rocrate(tampered_p)
            self.assertFalse(insp_bad["valid"])
            self.assertIn("sha256_mismatch:manuscript/methods.md", insp_bad["integrity_mismatches"])

    def test_cli_serve_gui_parser_wiring(self) -> None:
        parser = cli_main.build_parser()
        args = parser.parse_args(["serve-gui", "--host", "0.0.0.0", "--port", "9090", "--api-token", "tok123"])
        self.assertEqual((args.subcommand, args.host, args.port, args.api_token), ("serve-gui", "0.0.0.0", 9090, "tok123"))
        with mock.patch("plantmatics.gui_backend.app.run_gui_backend_server", return_value=0) as m_srv:
            cli_main.run_serve_gui_cli(args, None)  # type: ignore[arg-type]
            m_srv.assert_called_once()
            self.assertEqual(m_srv.call_args.kwargs["port"], 9090)
            self.assertEqual(m_srv.call_args.kwargs["api_token"], "tok123")


if __name__ == "__main__":
    unittest.main()
