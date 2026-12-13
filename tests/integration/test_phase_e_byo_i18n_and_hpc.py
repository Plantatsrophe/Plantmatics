"""Phase E verification: BYO CSV/TSV/XLSX column-mapper, 5-language i18n parity, and SLURM/PBS HPC export."""

from __future__ import annotations

import base64
import io
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import unittest
import zipfile

from fastapi.testclient import TestClient
from PIL import Image

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.byo_table_importer import preview_voucher_spreadsheet

REPO_ROOT = Path(__file__).resolve().parents[2]


def _make_minimal_xlsx_bytes(headers: list[str], rows: list[list[str]]) -> bytes:
    """Create a valid Office Open XML (.xlsx) workbook using only stdlib zipfile."""
    buf = io.BytesIO()
    all_rows = [headers] + rows
    shared: list[str] = []
    shared_idx: dict[str, int] = {}

    def _sid(text: str) -> int:
        if text not in shared_idx:
            shared_idx[text] = len(shared)
            shared.append(text)
        return shared_idx[text]

    sheet_rows_xml: list[str] = []
    for r_i, vals in enumerate(all_rows, start=1):
        cells_xml: list[str] = []
        for c_i, val in enumerate(vals):
            col_ltr = chr(ord("A") + c_i)
            ref = f"{col_ltr}{r_i}"
            try:
                float(val)
                is_num = bool(val.strip()) and r_i > 1
            except ValueError:
                is_num = False
            if is_num:
                cells_xml.append(f'<c r="{ref}"><v>{val}</v></c>')
            else:
                cells_xml.append(f'<c r="{ref}" t="s"><v>{_sid(val)}</v></c>')
        sheet_rows_xml.append(f'<row r="{r_i}">{"".join(cells_xml)}</row>')

    ss_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        + "".join(f"<si><t>{s}</t></si>" for s in shared)
        + "</sst>"
    )
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f"<sheetData>{''.join(sheet_rows_xml)}</sheetData>"
        "</worksheet>"
    )
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("xl/sharedStrings.xml", ss_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
    return buf.getvalue()


def _extract_locale_keys(ts_path: Path) -> dict[str, dict[str, str]]:
    """Parse per-locale key/value maps from a TypeScript locale dictionary file."""
    text = ts_path.read_text(encoding="utf-8")
    out: dict[str, dict[str, str]] = {}
    for loc in ("en", "es", "pt", "fr", "zh"):
        m = re.search(rf"\b{loc}:\s*\{{(.*?)\n  \}},", text, re.S)
        if not m:
            continue
        pairs = dict(re.findall(r"^\s*([A-Za-z0-9_]+):\s*\"([^\"]+)\"", m.group(1), re.M))
        out[loc] = pairs
    return out


class TestPhaseEByoI18nAndHpc(unittest.TestCase):
    def test_byo_csv_tsv_xlsx_preview_mapping_and_sqlite_import(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            studies_dir = root / "studies"
            scans_src = root / "raw_scans"
            scans_src.mkdir(parents=True, exist_ok=True)
            img_p = scans_src / "BRI-00101.png"
            Image.new("RGB", (64, 64), (30, 120, 60)).save(img_p)

            # 1) TSV preview with arbitrary user headers
            tsv_text = (
                "Specimen_ID\tTaxon_Name\tLat\tLon\tCollected_Date\tIH_Code\tScan_File\n"
                "BRI-00101\tEucalyptus regnans\t-37.75\t145.70\t2024-03-11\tBRI\tBRI-00101.png\n"
            )
            prev_tsv = preview_voucher_spreadsheet(filename="euc.tsv", content_text=tsv_text)
            self.assertEqual(prev_tsv["format"], "tsv")
            self.assertEqual(prev_tsv["suggested_mapping"]["catalogNumber"], "Specimen_ID")
            self.assertEqual(prev_tsv["suggested_mapping"]["taxon"], "Taxon_Name")
            self.assertEqual(prev_tsv["suggested_mapping"]["herbarium"], "IH_Code")

            # 2) Real XLSX preview + API import into a Live Study SQLite DB with citizen-science rejection
            xlsx_b64 = base64.b64encode(
                _make_minimal_xlsx_bytes(
                    ["BarCode", "SpeciesLabel", "LatDeg", "LonDeg", "DateStr", "Herb", "Photo", "basisOfRecord"],
                    [
                        ["BRI-00101", "Eucalyptus regnans", "-37.75", "145.70", "2024-03-11", "BRI", "BRI-00101.png", "PRESERVED_SPECIMEN"],
                        ["BRI-00102", "Eucalyptus delegatensis", "-37.82", "145.88", "2023-11-02", "MEL", "missing.jpg", "PRESERVED_SPECIMEN"],
                        ["INAT-999", "Eucalyptus regnans", "-37.80", "145.72", "2024-04-01", "iNaturalist", "obs.jpg", "HUMAN_OBSERVATION"],
                    ],
                )
            ).decode("ascii")

            old_env = os.environ.get("PLANTMATICS_STUDIES_DIR")
            os.environ["PLANTMATICS_STUDIES_DIR"] = str(studies_dir)
            try:
                app = create_plantmatics_app(workspace_root=root, db_path=root / "base.sqlite")
                client = TestClient(app)

                r_prev = client.post("/api/v2/projects/preview-table", json={"filename": "vic_euc.xlsx", "content_base64": xlsx_b64})
                self.assertEqual(r_prev.status_code, 200, r_prev.text)
                self.assertEqual(r_prev.json()["format"], "xlsx")
                self.assertEqual(r_prev.json()["n_rows"], 3)

                r_create = client.post(
                    "/api/v2/projects/create",
                    json={"name": "Victoria Eucalyptus BYO", "target_genus": "Eucalyptus", "intake_mode": "local"},
                )
                self.assertEqual(r_create.status_code, 200, r_create.text)
                study = r_create.json()

                r_imp = client.post(
                    f"/api/v2/projects/{study['study_id']}/import-table",
                    json={
                        "filename": "vic_euc.xlsx",
                        "content_base64": xlsx_b64,
                        "image_folder": str(scans_src),
                        "column_mapping": {
                            "catalogNumber": "BarCode",
                            "taxon": "SpeciesLabel",
                            "latitude": "LatDeg",
                            "longitude": "LonDeg",
                            "date": "DateStr",
                            "herbarium": "Herb",
                            "image_filename": "Photo",
                        },
                    },
                )
                self.assertEqual(r_imp.status_code, 200, r_imp.text)
                summary = r_imp.json()["import_summary"]
                self.assertEqual(summary["n_imported"], 2)
                self.assertEqual(summary["n_matched_images"], 1)
                self.assertEqual(summary["rejected_citizen_science"], 1)

                conn = sqlite3.connect(study["db_path"])
                try:
                    rows = conn.execute("SELECT catalogNumber, species_standardized, institutionCode, image_sha256 FROM vouchers ORDER BY catalogNumber").fetchall()
                finally:
                    conn.close()
                self.assertEqual([r[0] for r in rows], ["BRI-00101", "BRI-00102"])
                self.assertEqual(rows[0][1], "Eucalyptus regnans")
                self.assertTrue(bool(rows[0][3]))
            finally:
                if old_env is None:
                    os.environ.pop("PLANTMATICS_STUDIES_DIR", None)
                else:
                    os.environ["PLANTMATICS_STUDIES_DIR"] = old_env

    def test_five_language_i18n_complete_key_parity(self) -> None:
        i18n_dir = REPO_ROOT / "gui" / "src" / "i18n"
        for fname in ("localeCore.ts", "localeStudios.ts"):
            p = i18n_dir / fname
            self.assertTrue(p.is_file(), f"Missing {p}")
            self.assertLess(len(p.read_text(encoding="utf-8").splitlines()), 500)
            packs = _extract_locale_keys(p)
            self.assertEqual(set(packs.keys()), {"en", "es", "pt", "fr", "zh"}, f"Missing locales in {fname}")
            en_keys = set(packs["en"].keys())
            self.assertGreaterEqual(len(en_keys), 35)
            for loc in ("es", "pt", "fr", "zh"):
                self.assertEqual(set(packs[loc].keys()), en_keys, f"Key mismatch for {loc} in {fname}")
                for k, v in packs[loc].items():
                    self.assertTrue(v.strip(), f"Empty value for {loc}.{k}")
            # Confirm Chinese pack uses genuine CJK characters
            zh_joined = " ".join(packs["zh"].values())
            self.assertTrue(any("\u4e00" <= ch <= "\u9fff" for ch in zh_joined))

    def test_one_click_hpc_slurm_and_pbs_exporter_api(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            app = create_plantmatics_app(workspace_root=root, db_path=root / "hpc.sqlite")
            app.state.active_study = {
                "study_id": "carex_global",
                "name": "Global Carex Monograph",
                "target_genus": "Carex",
                "bauplan_id": "graminoid_culm_sheath",
                "evolutionary_mode": "bifurcating_sexual_msc",
                "exports_dir": str(root / "exports"),
                "study_dir": str(root / "study"),
                "db_path": str(root / "hpc.sqlite"),
            }
            app.state.active_genomics_session = {"plan_path": str(root / "genomics_plan.json")}
            client = TestClient(app)

            r = client.post(
                "/api/v2/compute/export-hpc",
                json={
                    "scheduler": "both",
                    "cpus": 32,
                    "mem_gb": 128,
                    "gpus": 2,
                    "walltime": "24:00:00",
                    "partition": "gpu_long",
                    "queue": "workq",
                    "account": "botany_hpc",
                },
            )
            self.assertEqual(r.status_code, 200, r.text)
            body = r.json()
            slurm_p = Path(body["slurm_path"])
            pbs_p = Path(body["pbs_path"])
            man_p = Path(body["manifest_path"])
            self.assertTrue(slurm_p.is_file() and pbs_p.is_file() and man_p.is_file())

            slurm_txt = slurm_p.read_text(encoding="utf-8")
            self.assertIn("#SBATCH --cpus-per-task=32", slurm_txt)
            self.assertIn("#SBATCH --mem=128G", slurm_txt)
            self.assertIn("#SBATCH --gres=gpu:2", slurm_txt)
            self.assertIn("#SBATCH --partition=gpu_long", slurm_txt)
            self.assertIn("#SBATCH --account=botany_hpc", slurm_txt)
            self.assertIn("export OMP_NUM_THREADS=1", slurm_txt)

            pbs_txt = pbs_p.read_text(encoding="utf-8")
            self.assertIn("#PBS -l select=1:ncpus=32:mem=128gb:ngpus=2", pbs_txt)
            self.assertIn("#PBS -q workq", pbs_txt)
            self.assertIn("#PBS -A botany_hpc", pbs_txt)
            self.assertIn("export OPENBLAS_NUM_THREADS=1", pbs_txt)

            man = json.loads(man_p.read_text(encoding="utf-8"))
            self.assertEqual(man["target_genus"], "Carex")
            self.assertEqual(man["bauplan_id"], "graminoid_culm_sheath")
            self.assertEqual(man["active_plans"]["genomics_plan"], str(root / "genomics_plan.json"))


if __name__ == "__main__":
    unittest.main()
