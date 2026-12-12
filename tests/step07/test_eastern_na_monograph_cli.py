#!/usr/bin/env python3
"""Pure-Python unit tests for nested run IDs and Eastern NA monograph orchestration."""

from __future__ import annotations

import contextlib, csv, io, json, os, re, subprocess, sys, tempfile, unittest
from pathlib import Path
from typing import List, Mapping, Sequence
from unittest import mock

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

TRIAGE_CSV_HEADERS = [
    "catalogNumber", "plant_individual_id", "institutionCode", "species_standardized", "recommended_determination",
    "taxonomic_treatment_subtype", "synthesis_triage_priority", "gmm_cluster", "cryptic_cluster_cohesion_pass", "delta_doy_resid", "synthesis_rationale",
]


def _write_csv(path: Path, headers: Sequence[str], rows: Sequence[Mapping[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=headers); w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in headers})


def _seed_voucher_db(db_path: Path, species_counts: Mapping[str, int]) -> Path:
    from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = open_cloned_test_db(db_path)
    try:
        with conn:
            for taxon, count in species_counts.items():
                ep = re.sub(r"[^A-Za-z0-9]+", "", taxon.split()[-1]).upper()[:8]
                for idx in range(1, count + 1):
                    cat = f"NCU_{ep}_{idx:03d}"
                    conn.execute("INSERT INTO vouchers (catalogNumber, institutionCode, scientificName, species_raw, species_standardized, determiner_tier, county, stateProvince, decimalLatitude, decimalLongitude, regional_group, pixels_per_mm, is_calibrated_mm, qc_status) VALUES (?, 'NCU', ?, ?, ?, 'Tier_1_Gold', 'Orange', 'NC', 35.9, -79.0, 'Eastern_NA', 24.0, 1, 'PASS');", (cat, taxon, taxon, taxon))
                    conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 1);", (cat,))
                    conn.execute("INSERT INTO extracted_leaves (catalogNumber, plant_individual_id, leaf_id, shape_id, leaf_zone, lm3_gates_pass, efa_qc_pass, contour_xy_json) VALUES (?, 1, 1, ?, 'basal', 1, 1, '[[0,0],[10,0],[10,10],[0,10]]');", (cat, f"{cat}_p1_l1"))
    finally:
        conn.close()
    return db_path


def _seed_stage_outputs(ws: Path, db_path: Path, run_id: str, triage_rows: Sequence[Mapping[str, object]], *, neighbors: Sequence[str] = ()) -> None:
    from plantmatics.core.db.store.db import ensure_pipeline_run, get_db_connection
    run_dir = ws / "runs" / run_id
    tdir, rdir = run_dir / "data" / "tables", run_dir / "outputs" / "reports"
    _write_csv(tdir / "triage_queue.csv", TRIAGE_CSV_HEADERS, triage_rows)
    _write_csv(rdir / "gmm_bayes_factors_summary.csv", ["optimal_K", "two_delta_BIC"], [{"optimal_K": 2, "two_delta_BIC": 14.5}])
    _write_csv(rdir / "multimodal_spatial_rf_summary.csv", ["D_edaph"], [{"D_edaph": 0.24}])
    if neighbors:
        (rdir / "focal_auto_neighbors.txt").write_text("\n".join(neighbors) + "\n", encoding="utf-8")
    conn = get_db_connection(db_path=db_path, init_schema=False)
    try:
        ensure_pipeline_run(conn, run_id=run_id, run_dir=str(run_dir))
        with conn:
            for idx, row in enumerate(triage_rows, start=1):
                dv = row.get("delta_doy_resid"); coh = 1 if str(row.get("cryptic_cluster_cohesion_pass", "")).upper() == "TRUE" else 0
                conn.execute(
                    "INSERT OR REPLACE INTO curation_triage (run_id, catalogNumber, plant_individual_id, recommended_determination, taxonomic_treatment_subtype, synthesis_triage_priority, cryptic_cluster_cohesion_pass, delta_doy_resid, synthesis_rationale) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?);",
                    (run_id, str(row.get("catalogNumber", f"ROW_{idx}")), int(row.get("plant_individual_id", 1)), str(row.get("recommended_determination") or row.get("species_standardized", "Packera dubia")),
                     str(row.get("taxonomic_treatment_subtype", "Confirmed_Species")), str(row.get("synthesis_triage_priority", "RESOLVED")), coh, float(dv) if dv not in ("", None) else None, str(row.get("synthesis_rationale", ""))))
            for c_idx, sp in enumerate(sorted({str(r.get("species_standardized", "")).strip() for r in triage_rows if r.get("species_standardized")}), start=1):
                conn.execute("INSERT OR REPLACE INTO taxon_complexes (run_id, species_standardized, n_vouchers, consensus_complex_id, complex_label, nearest_neighbor_taxon, within_complex_mean_affinity, integrative_congruence) VALUES (?, ?, 16, ?, ?, ?, 0.81, 1);",
                             (run_id, sp, c_idx, f"Complex_{c_idx}", neighbors[0] if neighbors else ""))
    finally:
        conn.close()


def _extract_pipeline_run_ids(mock_run: mock.MagicMock, ws: Path) -> List[str]:
    from plantmatics.core.db.store.db import normalize_run_id_token
    run_ids: List[str] = []
    for call in mock_run.call_args_list:
        if not call.args or not isinstance(call.args[0], (list, tuple)):
            continue
        parts = [str(x) for x in call.args[0]]
        if any("main.py" in p for p in parts) and "run-dag" in parts and "--run-id" in parts:
            idx = parts.index("--run-id")
            if idx + 1 < len(parts):
                run_ids.append(normalize_run_id_token(parts[idx + 1], workspace_root=ws))
    return run_ids


class TestEasternNAMonographCLI(unittest.TestCase):
    """Pure-Python regression suite for genus monograph orchestration."""

    def test_parent_run_id_format_uniqueness_and_launcher(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import build_parser, generate_parent_run_id
        seen = {generate_parent_run_id("eastern_na") for _ in range(10)}
        self.assertEqual(len(seen), 10)
        for rid in seen:
            self.assertRegex(rid, r"^eastern_na_\d{8}_\d{6}$")
        self.assertTrue((PROJECT_ROOT / "main.py").is_file())
        args = build_parser().parse_args(["--dry-run", "--skip-harvest", "-j", "16", "--parent-run-id", "eastern_na_20261114_abcdef"])
        self.assertTrue(args.dry_run and args.skip_harvest); self.assertEqual(args.parent_run_id, "eastern_na_20261114_abcdef")

    def test_nested_run_id_resolution_and_sqlite_triage_isolation(self) -> None:
        from plantmatics.core.config.config import resolve_canonical_run_id
        from plantmatics.core.db.store.db import ensure_pipeline_run, get_db_connection, normalize_run_id_token, query_misidentified_vouchers_from_db
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}]); flat_dir = ws / "runs" / "dubia_03_intraspecific_clean"
            nested_id = "eastern_na_20261114_a7f3c2/Packera_dubia/03_intraspecific_clean"; nested_dir = ws / "runs" / nested_id
            flat_dir.mkdir(parents=True, exist_ok=True); nested_dir.mkdir(parents=True, exist_ok=True)
            self.assertEqual(resolve_canonical_run_id(run_dir=flat_dir, explicit_run_id=None, workspace_root=ws), "dubia_03_intraspecific_clean")
            self.assertEqual(resolve_canonical_run_id(run_dir=nested_dir, explicit_run_id=None, workspace_root=ws), nested_id)
            self.assertEqual(resolve_canonical_run_id(run_dir=nested_dir, explicit_run_id=f"runs/{nested_id}", workspace_root=ws), nested_id)
            triage_id = "eastern_na_20261114_a7f3c2/Packera_dubia/02_complex_triage"; triage_dir = ws / "runs" / triage_id
            for tok in (triage_id, f"runs/{triage_id}", f"{triage_id}/data/tables/triage_queue.csv", f"runs/{triage_id}/data/tables/triage_queue.csv", str(triage_dir), str(triage_dir / "data" / "tables" / "triage_queue.csv")):
                self.assertEqual(normalize_run_id_token(tok, workspace_root=ws), triage_id)
            from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
            with contextlib.closing(open_cloned_test_db(ws / "data" / "plantmatics.sqlite")) as conn:
                dub_run, aur_run = "eastern_na_20261114_a7f3c2/Packera_dubia/02_complex_triage", "eastern_na_20261114_a7f3c2/Packera_aurea/02_complex_triage"
                ensure_pipeline_run(conn, run_id=dub_run, run_dir=str(ws / "runs" / dub_run)); ensure_pipeline_run(conn, run_id=aur_run, run_dir=str(ws / "runs" / aur_run))
                with conn:
                    for cat, sp, rid in (("V_DUB_MISID", "Packera dubia", dub_run), ("V_AUR_MISID", "Packera aurea", aur_run)):
                        conn.execute("INSERT INTO vouchers (catalogNumber, species_standardized, qc_status) VALUES (?, ?, 'PASS');", (cat, sp))
                        conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id) VALUES (?, 0);", (cat,))
                        conn.execute("INSERT INTO curation_triage (run_id, catalogNumber, plant_individual_id, taxonomic_treatment_broad, taxonomic_treatment_subtype) VALUES (?, ?, 0, 'Misidentified_Specimen', 'Misidentification_Reassign');", (rid, cat))
                flagged, n_runs = query_misidentified_vouchers_from_db(conn, triage_sources=[dub_run], workspace_root=ws)
                self.assertEqual(n_runs, 1); self.assertEqual(flagged, {"V_DUB_MISID"}); self.assertNotIn("V_AUR_MISID", flagged)

    def test_dry_run_dynamic_discovery_and_zero_disk_writes(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import main as monograph_main
        from plantmatics.pipeline.campaigns.resolve_focal_species_complex import _stage_run_ids, build_six_stage_commands, slugify_taxon
        self.assertTrue(callable(_stage_run_ids)); self.assertEqual(slugify_taxon("Packera anonyma"), "Packera_anonyma")
        stages = build_six_stage_commands(run_script=PROJECT_ROOT / "main.py", focal_taxon="Packera dubia", prefix="dubia", geographic_scope="eastern_na")
        self.assertEqual(len(stages), 6); self.assertTrue(all(["--geographic-scope", "eastern_na"] in [c[i:i + 2] for i in range(len(c) - 1)] for _, _, c in stages))
        self.assertIn(["--triage-source", "dubia_01_eastern_discovery"], [stages[1][2][i:i + 2] for i in range(len(stages[1][2]) - 1)])
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}]); (ws / "main.py").write_text("#!/usr/bin/env python3\n", encoding="utf-8")
            db_path = _seed_voucher_db(ws / "data" / "plantmatics.sqlite", {"Packera anonyma": 16, "Packera aurea": 16, "Packera obovata": 15, "Packera schweinitziana": 4})
            def _forbid_pipeline(*args, **kwargs):
                cmd = args[0] if args else []
                if isinstance(cmd, (list, tuple)) and "run-dag" in [str(x) for x in cmd]:
                    raise AssertionError(f"--dry-run must not execute main.py run-dag: {cmd}")
                return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")
            buf = io.StringIO()
            with mock.patch("subprocess.run", side_effect=_forbid_pipeline), contextlib.redirect_stdout(buf):
                rc = monograph_main(["--dry-run", "--skip-harvest", "-j", "16", "--db", str(db_path)], workspace_root=ws)
            self.assertEqual(rc, 0); self.assertFalse((ws / "runs").exists())
            stdout = buf.getvalue(); cmd_lines = [ln for ln in stdout.splitlines() if "run-dag" in ln and "--run-id" in ln]
            self.assertEqual(len(cmd_lines), 19); self.assertTrue(all("--geographic-scope eastern_na" in ln for ln in cmd_lines))
            for stage in ("00_genus_wide/01_raw_discovery", "00_genus_wide/02_purified_genus", "00_genus_wide/03_gold_thin_audit"):
                self.assertIn(stage, stdout)
            for slug in ("Packera_anonyma", "Packera_aurea", "Packera_obovata"):
                for st in ("02_complex_triage", "03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit", "06_lineage_diagnosability"):
                    self.assertIn(f"{slug}/{st}", stdout)
            self.assertIn("Packera_schweinitziana/02_complex_triage", stdout); self.assertNotIn("Packera_schweinitziana/03_intraspecific_clean", stdout)
            self.assertRegex(stdout, r"--triage-source\s+\S*00_genus_wide/01_raw_discovery,\S*00_genus_wide/02_purified_genus")
            self.assertTrue(any("--skip-discovery" in ln for ln in cmd_lines) or all("01_eastern_discovery" not in ln for ln in cmd_lines))

    def test_resume_force_and_summarize_only_synthesis(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import main as monograph_main
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}]); (ws / "main.py").write_text("#!/usr/bin/env python3\n", encoding="utf-8")
            db_path = _seed_voucher_db(ws / "data" / "plantmatics.sqlite", {"Packera dubia": 16, "Packera aurea": 16, "Packera schweinitziana": 4})
            parent_id = "eastern_na_20261114_a7f3c2"; runs_dir = ws / "runs"; parent_dir = runs_dir / parent_id; parent_dir.mkdir(parents=True, exist_ok=True); (runs_dir / "latest_eastern_na").symlink_to(parent_id)
            genus_rows = [{"catalogNumber": f"NCU_{ep}_{idx:03d}", "plant_individual_id": 1, "species_standardized": sp, "taxonomic_treatment_subtype": "Confirmed_Species", "gmm_cluster": str(cid)}
                          for sp, ep, n_rows, cid in (("Packera dubia", "DUBIA", 16, 1), ("Packera aurea", "AUREA", 16, 2), ("Packera schweinitziana", "SCHWEINITZIANA", 4, 3)) for idx in range(1, n_rows + 1)]
            for st in ("01_raw_discovery", "02_purified_genus", "03_gold_thin_audit"):
                _seed_stage_outputs(ws, db_path, f"{parent_id}/00_genus_wide/{st}", genus_rows)
            for slug, sp, ep, neigh in (("Packera_dubia", "Packera dubia", "DUBIA", "Packera aurea"), ("Packera_aurea", "Packera aurea", "AUREA", "Packera dubia")):
                _seed_stage_outputs(ws, db_path, f"{parent_id}/{slug}/02_complex_triage", [
                    {"catalogNumber": f"NCU_{ep}_001", "plant_individual_id": 1, "species_standardized": sp, "taxonomic_treatment_subtype": "Confirmed_Type_Control", "gmm_cluster": "1"},
                    {"catalogNumber": f"NCU_{ep}_002", "plant_individual_id": 1, "species_standardized": sp, "taxonomic_treatment_subtype": "Misidentification_Reassign", "gmm_cluster": "2"},
                ], neighbors=[neigh])
            _fake_run = lambda cmd, *a, **kw: subprocess.CompletedProcess(args=cmd, returncode=0, stdout="000000\n", stderr="")
            with mock.patch("subprocess.run", side_effect=_fake_run) as m_resume:
                self.assertEqual(monograph_main(["--resume", "--skip-harvest", "--db", str(db_path)], workspace_root=ws), 0)
            exp_inc = {
                f"{parent_id}/{sp_s}/{st_s}"
                for sp_s in ("Packera_dubia", "Packera_aurea")
                for st_s in ("03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit", "06_lineage_diagnosability")
            } | {f"{parent_id}/Packera_schweinitziana/02_complex_triage"}
            self.assertEqual(set(_extract_pipeline_run_ids(m_resume, ws)), exp_inc)
            with mock.patch("subprocess.run", side_effect=_fake_run) as m_force:
                self.assertEqual(monograph_main(["--parent-run-id", parent_id, "--force", "--skip-harvest", "--db", str(db_path)], workspace_root=ws), 0)
            forced_ids = set(_extract_pipeline_run_ids(m_force, ws))
            self.assertTrue(exp_inc.issubset(forced_ids) and f"{parent_id}/00_genus_wide/01_raw_discovery" in forced_ids and f"{parent_id}/Packera_dubia/02_complex_triage" in forced_ids)
            _seed_stage_outputs(ws, db_path, f"{parent_id}/Packera_dubia/03_intraspecific_clean", [
                {"catalogNumber": "NCU_DUBIA_001", "plant_individual_id": 1, "institutionCode": "NCU", "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Type_Control", "synthesis_triage_priority": "RESOLVED", "gmm_cluster": "1", "cryptic_cluster_cohesion_pass": "FALSE", "delta_doy_resid": "2.1"},
                {"catalogNumber": "NCU_DUBIA_003", "plant_individual_id": 1, "institutionCode": "NCU", "species_standardized": "Packera dubia", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Putative_Cryptic_Species", "synthesis_triage_priority": "CRITICAL", "gmm_cluster": "2", "cryptic_cluster_cohesion_pass": "TRUE", "delta_doy_resid": "19.5", "synthesis_rationale": "Cohesive outcrop lineage"},
            ])
            for st_d in ("04_spatial_thin_field_audit", "05_monographer_gold_audit", "06_lineage_diagnosability"):
                _seed_stage_outputs(ws, db_path, f"{parent_id}/Packera_dubia/{st_d}", [{"catalogNumber": "NCU_DUBIA_003", "plant_individual_id": 1, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Putative_Cryptic_Species", "gmm_cluster": "2", "cryptic_cluster_cohesion_pass": "TRUE"}])
            for st in ("03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit", "06_lineage_diagnosability"):
                _seed_stage_outputs(ws, db_path, f"{parent_id}/Packera_aurea/{st}", [{"catalogNumber": "NCU_AUREA_001", "plant_individual_id": 1, "species_standardized": "Packera aurea", "taxonomic_treatment_subtype": "Confirmed_Species", "gmm_cluster": "1"}])
            with mock.patch("subprocess.run", side_effect=_fake_run) as m_sum:
                self.assertEqual(monograph_main(["--parent-run-id", parent_id, "--summarize-only", "--db", str(db_path)], workspace_root=ws), 0)
            self.assertEqual(_extract_pipeline_run_ids(m_sum, ws), [])
            self.assertTrue((parent_dir / "00_genus_wide" / "Eastern_NA_Packera_Genus_Three_Stage_Comparison.csv").is_file() and (parent_dir / "00_genus_wide" / "Eastern_NA_Packera_Genus_Summary.md").is_file())
            for slug in ("Packera_dubia", "Packera_aurea"):
                self.assertTrue((parent_dir / slug / f"{slug}_Four_Stage_Comparison.csv").is_file() and (parent_dir / slug / f"{slug}_Complex_Resolution_Report.md").is_file())
            master_csv = parent_dir / "Eastern_NA_Packera_Master_Synthesis.csv"; manifest_path = parent_dir / "monograph_run_manifest.json"
            self.assertTrue(master_csv.is_file() and (parent_dir / "Eastern_NA_Packera_Monograph_Report.md").is_file() and manifest_path.is_file())
            self.assertIn(parent_id, manifest_path.read_text(encoding="utf-8"))
            with open(master_csv, "r", encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh); fields = reader.fieldnames or []
                self.assertEqual((len(fields), len(set(fields))), (35, 35))
                for col in ("parent_run_id", "species_standardized", "n_phase_a_evicted", "n_stage2_evicted", "n_ambiguous_quarantined", "n_inbound_reassigned", "median_coalescent_gdi", "public_backbone_clade", "n_tier0_abstained", "stream_b_ecotype_k", "stream_ab_ari", "ecotype_biological_gate_status", "n_stage6b_confirmed_varieties", "stage6b_confirmed_taxa", "n_stage6b_pending_varieties", "primary_verdict"):
                    self.assertIn(col, fields)
                self.assertGreaterEqual(len(list(reader)), 2)
            for md_file in parent_dir.rglob("*.md"):
                md_t = md_file.read_text(encoding="utf-8")
                self.assertNotIn("\u2013", md_t); self.assertNotIn("\u2014", md_t)

    def test_master_row_focal_only_misid_and_population_verdict_floor(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import _build_master_row
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}])
            db_path = _seed_voucher_db(ws / "data" / "plantmatics.sqlite", {"Packera millefolium": 20})
            pid, g1, g2 = "eastern_na_test", "eastern_na_test/00_genus_wide/01_raw_discovery", "eastern_na_test/00_genus_wide/02_purified_genus"
            _seed_stage_outputs(ws, db_path, g1, [{"catalogNumber": f"M_{i}", "plant_individual_id": 0, "species_standardized": "Packera millefolium", "taxonomic_treatment_subtype": "Confirmed_Species", "gmm_cluster": "1"} for i in range(10)])
            s2_rows = ([{"catalogNumber": f"M_{i}", "plant_individual_id": 0, "species_standardized": "Packera millefolium", "taxonomic_treatment_subtype": "Misidentification_Reassign" if i < 2 else "Confirmed_Species", "gmm_cluster": "1"} for i in range(20)] +
                       [{"catalogNumber": f"OUT_{i}", "plant_individual_id": 0, "species_standardized": "Packera anonyma", "taxonomic_treatment_subtype": "Misidentification_Reassign", "gmm_cluster": "2"} for i in range(15)])
            _seed_stage_outputs(ws, db_path, f"{pid}/Packera_millefolium/02_complex_triage", s2_rows)
            s3_rows = [{"catalogNumber": f"M_{i}", "plant_individual_id": 0, "species_standardized": "Packera millefolium", "taxonomic_treatment_subtype": "Subspecies_Ecotype" if i == 0 else "Confirmed_Species", "gmm_cluster": "1"} for i in range(18)]
            for st in ("03_intraspecific_clean", "04_spatial_thin_field_audit"):
                _seed_stage_outputs(ws, db_path, f"{pid}/Packera_millefolium/{st}", s3_rows)
            row = _build_master_row(ws, None, pid, "Packera millefolium", 10, g1, g2, sweep_ran=True)
            self.assertEqual((row["n_raw_otus"], row["n_misid_purged"], row["pct_misid_purged"]), (20, 2, "10.00"))
            self.assertEqual(row["primary_verdict"], "Single cohesive evolutionary lineage")

    def test_focal_taxon_eastern_gate_and_triage_source_auto_neighbors(self) -> None:
        import pandas as pd
        from plantmatics.core.db.store.db import upsert_vouchers_records
        from tests.integration.test_cli_run_pipeline_preflight import _run_preflight_inprocess
        with tempfile.TemporaryDirectory() as tmp:
            root_data, runs_root = Path(tmp).resolve() / "root_data", Path(tmp).resolve() / "runs"
            run_dir = runs_root / "paupercula_02_complex_triage"; (tables_dir := run_dir / "data" / "tables").mkdir(parents=True, exist_ok=True); (root_data / "cropped_patches" / "capitula").mkdir(parents=True, exist_ok=True)
            recs = [{"catalogNumber": c, "scientificName": sp, "species_standardized": sp, "stateProvince": st, "decimalLatitude": lat, "decimalLongitude": lon, "type_status": ts, "determiner_tier": "Tier_1_Gold", "is_primary_duplicate": 1, "duplicate_count": 1, "image_path": f"data/raw_vouchers/{c}.webp"}
                    for c, sp, st, lat, lon, ts in (("PAUP_NC1", "Packera paupercula", "NC", 35.9, -79.0, ""), ("PAUP_NC2", "Packera paupercula", "NC", 35.8, -79.1, ""), ("PAUP_TYPE", "Packera paupercula", "MT", 46.8, -110.0, "HOLOTYPE"), ("PAUP_MT", "Packera paupercula", "MT", 46.8, -110.0, ""), ("PAUP_CO", "Packera paupercula", "CO", 39.7, -105.0, ""), ("PAUP_ND", "Packera paupercula", "ND", 46.9, -102.8, ""), ("ANON_NC1", "Packera anonyma", "NC", 35.9, -79.0, ""), ("OBOV_NC1", "Packera obovata", "NC", 35.9, -79.0, ""))]
            from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
            with contextlib.closing(open_cloned_test_db(root_data / "plantmatics.sqlite")) as conn:
                upsert_vouchers_records(conn, recs)
            pd.DataFrame([r for r in recs if r["catalogNumber"] not in {"PAUP_MT", "PAUP_CO", "PAUP_ND"}]).to_csv(tables_dir / "curated_vouchers.csv", index=False)
            for rid, neigh in (("run_A", "Packera anonyma"), ("decoy_west", "Packera obovata")):
                _write_csv(runs_root / rid / "outputs" / "reports" / "empirical_taxon_complexes.csv", ["species_standardized", "consensus_complex_id"], [{"species_standardized": "Packera paupercula", "consensus_complex_id": 1}, {"species_standardized": neigh, "consensus_complex_id": 1}])
            (runs_root / "latest").symlink_to("decoy_west")
            res = _run_preflight_inprocess(
                run_dir, root_data,
                {"GEOGRAPHIC_SCOPE": "eastern_na", "INCLUDE_WESTERN": "false", "FOCAL_TAXON": "Packera paupercula", "AUTO_NEIGHBORS": "true", "TRIAGE_SOURCE": "run_A", "REUSE_CANONICAL_DATA": "true", "SEED_DATA_DIR": str(root_data)},
            )
            self.assertEqual(res.returncode, 0, f"Preflight failed:\n{res.stdout}\n{res.stderr}")
            self.assertIn("Restored 3 vouchers", res.stdout); self.assertIn("[Preflight: Cis-Mississippi Eastern NA Scope]", res.stdout)
            self.assertEqual(set(pd.read_csv(tables_dir / "curated_vouchers.csv")["catalogNumber"]), {"PAUP_NC1", "PAUP_NC2", "PAUP_TYPE", "ANON_NC1"}); self.assertNotIn("Packera obovata", res.stdout)

    def test_compile_complex_resolution_summary_full_queue_merged_k_and_stage2_pulls(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_focal_species_complex import compile_complex_resolution_summary
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}])
            for st in ("dubia_01_eastern_discovery", "dubia_02_complex_triage", "dubia_03_intraspecific_clean", "dubia_04_gold_thin_audit"):
                st_dir = ws / "runs" / st
                if st == "dubia_02_complex_triage":
                    _write_csv(st_dir / "data" / "tables" / "triage_queue.csv", ["catalogNumber", "plant_individual_id", "species_standardized", "taxonomic_treatment_subtype", "gmm_cluster"], [{"catalogNumber": "DUB_1", "plant_individual_id": 0, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species", "gmm_cluster": "1"}])
                    _write_csv(st_dir / "data" / "tables" / "triage_queue_complex_full.csv", ["catalogNumber", "plant_individual_id", "species_standardized", "taxonomic_treatment_subtype", "recommended_determination", "gmm_cluster"], [
                        {"catalogNumber": "DUB_1", "plant_individual_id": 0, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species", "recommended_determination": "Packera dubia", "gmm_cluster": "1"},
                        {"catalogNumber": "DUB_MIS2", "plant_individual_id": 0, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Misidentification_Reassign", "recommended_determination": "Packera anonyma", "gmm_cluster": "2"},
                        {"catalogNumber": "ANO_1", "plant_individual_id": 0, "species_standardized": "Packera anonyma", "taxonomic_treatment_subtype": "Confirmed_Species", "recommended_determination": "Packera anonyma", "gmm_cluster": "2"},
                        {"catalogNumber": "ANO_TYPE", "plant_individual_id": 0, "species_standardized": "Packera anonyma", "taxonomic_treatment_subtype": "Confirmed_Type_Control", "recommended_determination": "Packera anonyma", "gmm_cluster": "2"},
                    ])
                else:
                    _write_csv(st_dir / "data" / "tables" / "triage_queue.csv", ["catalogNumber", "plant_individual_id", "species_standardized", "taxonomic_treatment_subtype", "gmm_cluster"], [{"catalogNumber": "DUB_1", "plant_individual_id": 0, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Type_Control", "gmm_cluster": "1"}])
                _write_csv(st_dir / "outputs" / "reports" / "gmm_bayes_factors_summary.csv", ["K", "BIC", "Two_Delta_BIC", "Delta_ICL_vs_Null", "Boot_LRT_P_K1_vs_K2", "is_optimal", "optimal_K", "optimal_K_merged"], [
                    {"K": 1, "BIC": -90.0, "Two_Delta_BIC": 0.0, "Delta_ICL_vs_Null": 0.0, "Boot_LRT_P_K1_vs_K2": 0.4500, "is_optimal": "FALSE", "optimal_K": 4, "optimal_K_merged": 1},
                    {"K": 4, "BIC": -100.0, "Two_Delta_BIC": 20.0, "Delta_ICL_vs_Null": 12.5, "Boot_LRT_P_K1_vs_K2": 0.4500, "is_optimal": "TRUE", "optimal_K": 4, "optimal_K_merged": 1},
                ])
            csv_four, md_path = compile_complex_resolution_summary(focal_taxon="Packera dubia", prefix="dubia", workspace_root=ws)
            csv_cmp = ws / "outputs" / "reports" / "Packera_dubia_complex_stage_comparison.csv"
            self.assertTrue(csv_four.is_file() and csv_cmp.is_file() and csv_four.read_text(encoding="utf-8") == csv_cmp.read_text(encoding="utf-8"))
            with csv_cmp.open("r", encoding="utf-8", newline="") as fh_cmp:
                rows = {r["stage"]: r for r in csv.DictReader(fh_cmp)}
            self.assertEqual((rows["Stage_2_Complex_Triage"]["n_total_otus"], rows["Stage_2_Complex_Triage"]["n_confirmed_type_control"], rows["Stage_2_Complex_Triage"]["n_neighbor_type_controls"]), ("4", "0", "1"))
            self.assertEqual(rows["Stage_2_Complex_Triage"]["n_confirmed_species"], "2")
            self.assertEqual(rows["Stage_2_Complex_Triage"]["n_misidentification_reassign"], "1")
            self.assertEqual((rows["Stage_2_Complex_Triage"]["n_purged_before_stage3_otus"], rows["Stage_2_Complex_Triage"]["n_purged_before_stage3_sheets"]), ("1", "1"))
            self.assertEqual((rows["Stage_3_Intraspecific_Clean"]["gmm_raw_k"], rows["Stage_3_Intraspecific_Clean"]["gmm_optimal_k"], rows["Stage_3_Intraspecific_Clean"]["two_delta_bic_at_optimal_k"], rows["Stage_3_Intraspecific_Clean"]["delta_icl_vs_null"], rows["Stage_3_Intraspecific_Clean"]["boot_lrt_p_k1_vs_k2"]), ("4", "1", "0.00", "12.50", "0.4500"))
            md_txt = md_path.read_text(encoding="utf-8")
            self.assertIn("DUB_MIS2", md_txt); self.assertIn("NY00232445", md_txt); self.assertIn("P-MICH", md_txt); self.assertNotIn("\u2013", md_txt); self.assertNotIn("\u2014", md_txt)

    def test_focal_complex_three_module_reexports_and_gold_only_stage4(self) -> None:
        from plantmatics.pipeline.campaigns import resolve_focal_species_complex as rfsc
        expected_exports = (
            "slugify_taxon",
            "default_prefix_for_taxon",
            "_stage_run_ids",
            "build_six_stage_commands",
            "_read_csv_rows",
            "_fetch_triage_rows_for_run",
            "_fetch_complex_rows_for_run",
            "_extract_stage_metrics",
            "compile_complex_resolution_summary",
            "build_parser",
            "main",
        )
        for sym in expected_exports:
            self.assertTrue(hasattr(rfsc, sym) and callable(getattr(rfsc, sym)), f"Missing callable re-export: {sym}")
        self.assertEqual(rfsc.default_prefix_for_taxon("Packera dubia"), "dubia")
        stages = rfsc.build_six_stage_commands(
            run_script=PROJECT_ROOT / "main.py",
            focal_taxon="Packera dubia",
            prefix="dubia",
            geographic_scope="eastern_na",
            spatial_thin_km=12.5,
        )
        self.assertEqual(len(stages), 6)
        _, s2_run_id, s2_cmd = stages[1]
        _, s4_run_id, s4_cmd = stages[3]
        _, s5_run_id, s5_cmd = stages[4]
        self.assertEqual((s2_run_id, s4_run_id, s5_run_id), ("dubia_02_complex_triage", "dubia_04_spatial_thin_field_audit", "dubia_05_monographer_gold_audit"))
        self.assertIn("--exclude-misidentified", s2_cmd)
        self.assertTrue("--spatial-thin-km" in s4_cmd and "12.5" in s4_cmd and "--determiner-tier" not in s4_cmd)
        self.assertTrue("--gold-only" in s5_cmd and s5_cmd[s5_cmd.index("--spatial-thin-km") + 1] == "0")
        for _, _, cmd in stages:
            self.assertIn("--geographic-scope", cmd)
            self.assertEqual(cmd[cmd.index("--geographic-scope") + 1], "eastern_na")

    def test_focal_parent_run_directory_six_stages_and_resume_manifest(self) -> None:
        from plantmatics.pipeline.campaigns import resolve_focal_species_complex as rfsc
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}]); (ws / "main.py").write_text("#!/usr/bin/env python3\n", encoding="utf-8")
            db_path = _seed_voucher_db(ws / "data" / "plantmatics.sqlite", {"Packera dubia": 10})
            pid = rfsc.generate_focal_parent_run_id("dubia")
            self.assertRegex(pid, r"^dubia_\d{8}_\d{6}$")
            _seed_stage_outputs(ws, db_path, f"{pid}/01_eastern_discovery", [{"catalogNumber": "NCU_DUBIA_001", "plant_individual_id": 1, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species", "gmm_cluster": "1"}])
            _fake_run = lambda cmd, *a, **kw: subprocess.CompletedProcess(args=cmd, returncode=0, stdout="000000\n", stderr="")
            with mock.patch("subprocess.run", side_effect=_fake_run) as m_run:
                self.assertEqual(rfsc.main(["--parent-run-id", pid, "--skip-harvest", "-j", "64", "--db", str(db_path)], workspace_root=ws), 0)
            ran_ids = _extract_pipeline_run_ids(m_run, ws)
            self.assertEqual(ran_ids, [f"{pid}/{s}" for s in ("02_complex_triage", "03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit", "06_lineage_diagnosability")])
            pdir = ws / "runs" / pid
            self.assertTrue((ws / "runs" / "latest_dubia").is_symlink() and os.readlink(ws / "runs" / "latest_dubia") == pid)
            self.assertTrue((pdir / "Packera_dubia_Stage_Comparison.csv").is_file() and (pdir / "Packera_dubia_Complex_Resolution_Report.md").is_file() and (pdir / "focal_complex_run_manifest.json").is_file())

    def test_master_row_focal_gdi_isolation_and_abstention(self) -> None:
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import _build_master_row
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            _write_csv(ws / "data" / "taxonomy" / "curated_locus_classicus.csv", ["species_standardized", "topotype_note"], [{"species_standardized": "Packera dubia", "topotype_note": "Anchored to P-MICH Flat Rock holotype and heterotypic NY00232445 control."}]); db_path = _seed_voucher_db(ws / "data" / "plantmatics.sqlite", {"Packera schweinitziana": 2, "Packera aurea": 2})
            pid = "eastern_na_20261202_000001"; g1 = f"{pid}/00_genus_wide/01_raw_discovery"; g2 = f"{pid}/00_genus_wide/02_purified_genus"
            _seed_stage_outputs(ws, db_path, g1, [{"catalogNumber": "D1", "plant_individual_id": 1, "species_standardized": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species"}])
            _write_csv(ws / "runs" / g1 / "outputs/genomics/coalescent_gdi_delimitation.csv", ["taxon", "coalescent_gdi", "gdi_source"], [{"taxon": "Packera dubia", "coalescent_gdi": "0.5305", "gdi_source": "nextrad_msc"}])
            sch_s3 = f"{pid}/Packera_schweinitziana/03_intraspecific_clean"
            _write_csv(ws / "runs" / sch_s3 / "data/tables/triage_queue.csv", ["catalogNumber", "plant_individual_id", "species_standardized", "cluster_propagated_gdi"], [{"catalogNumber": "S1", "plant_individual_id": 0, "species_standardized": "Packera schweinitziana", "cluster_propagated_gdi": "0.1211"}])
            _write_csv(ws / "runs" / sch_s3 / "outputs/genomics/coalescent_gdi_delimitation.csv", ["taxon", "coalescent_gdi", "gdi_source"], [{"taxon": "Packera schweinitziana", "coalescent_gdi": "0.3455", "gdi_source": "nextrad_msc"}, {"taxon": "Packera sp. nov._VAL1", "coalescent_gdi": "0.1211", "gdi_source": "nextrad_msc"}])
            aur_s3 = f"{pid}/Packera_aurea/03_intraspecific_clean"
            _write_csv(ws / "runs" / aur_s3 / "data/tables/triage_queue.csv", ["catalogNumber", "plant_individual_id", "species_standardized"], [{"catalogNumber": "A1", "plant_individual_id": 0, "species_standardized": "Packera aurea"}])
            _write_csv(ws / "runs" / aur_s3 / "outputs/genomics/coalescent_gdi_delimitation.csv", ["taxon", "coalescent_gdi", "gdi_source"], [{"taxon": "Packera aurea", "coalescent_gdi": "NA", "gdi_source": "hybseq_supermatrix_msc"}])
            row_sch = _build_master_row(ws, None, pid, "Packera schweinitziana", 2, g1, g2, sweep_ran=True)
            row_aur = _build_master_row(ws, None, pid, "Packera aurea", 2, g1, g2, sweep_ran=True)
            self.assertEqual(row_sch["median_coalescent_gdi"], "0.3455")
            self.assertEqual(row_aur["median_coalescent_gdi"], "")

    def test_nested_triage_source_isolated_per_species(self) -> None:
        """Multi-segment --triage-source must not leak misids from sibling species 02_complex_triage runs."""
        from plantmatics.core.db.store.db import ensure_pipeline_run, get_db_connection, upsert_rows_generic, upsert_vouchers_records
        from tests.integration.test_cli_run_pipeline_preflight import _run_preflight_bash

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_p = Path(tmpdir)
            root_data = tmp_p / "root_data"
            root_data.mkdir(parents=True, exist_ok=True)
            run_dir = tmp_p / "runs" / "monograph_test" / "Packera_schweinitziana" / "03_intraspecific_clean"
            tables_dir = run_dir / "data" / "tables"
            tables_dir.mkdir(parents=True, exist_ok=True)

            cats = ["SCH_OK", "SCH_MISID", "SIB_LEAK"]
            from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
            conn = open_cloned_test_db(root_data / "plantmatics.sqlite")
            try:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": c, "scientificName": "Packera schweinitziana", "species_standardized": "Packera schweinitziana", "determiner_tier": "Tier_2_Silver"}
                    for c in cats
                ])
                rid_a = "monograph_test/Packera_schweinitziana/02_complex_triage"
                rid_b = "monograph_test/Packera_aurea/02_complex_triage"
                ensure_pipeline_run(conn, run_id=rid_a)
                ensure_pipeline_run(conn, run_id=rid_b)
                upsert_rows_generic(
                    conn,
                    table_name="curation_triage",
                    rows=[
                        {"run_id": rid_a, "catalogNumber": "SCH_OK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Confirmed_Species"},
                        {"run_id": rid_a, "catalogNumber": "SCH_MISID", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Misidentification_Reassign"},
                        {"run_id": rid_a, "catalogNumber": "SIB_LEAK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Confirmed_Species"},
                        {"run_id": rid_b, "catalogNumber": "SIB_LEAK", "plant_individual_id": 0, "taxonomic_treatment_subtype": "Misidentification_Reassign"},
                    ],
                    pk_cols=("run_id", "catalogNumber", "plant_individual_id"),
                )
            finally:
                conn.close()

            pd.DataFrame({
                "catalogNumber": cats,
                "scientificName": ["Packera schweinitziana"] * len(cats),
                "species_standardized": ["Packera schweinitziana"] * len(cats),
                "determiner_tier": ["Tier_2_Silver"] * len(cats),
                "authority_weight": [1.5] * len(cats),
            }).to_csv(tables_dir / "curated_vouchers.csv", index=False)

            res = _run_preflight_bash(
                run_dir,
                root_data,
                {
                    "FOCAL_TAXON": "Packera schweinitziana",
                    "EXCLUDE_TAXON_CSV": "",
                    "INTRASPECIFIC_MODE": "true",
                    "GOLD_ANCHORS": "30",
                    "GOLD_ONLY": "false",
                    "DETERMINER_TIER": "",
                    "EXCLUDE_MISIDENTIFIED": "true",
                    "TRIAGE_SOURCE": "runs/monograph_test/Packera_schweinitziana/02_complex_triage",
                    "REUSE_CANONICAL_DATA": "false",
                },
                check=True,
            )
            self.assertIn("SQLite runs=1", res.stdout)
            kept = set(pd.read_csv(tables_dir / "curated_vouchers.csv")["catalogNumber"])
            self.assertEqual(kept, {"SCH_OK", "SIB_LEAK"})

    def test_calibrated_neighbors_lpt_scheduler_and_warm_r_daemon_lifecycle(self) -> None:
        """Verify calibrated `[Auto-Neighbors]` cap & sp. nov. exclusion, LPT order, primary-stage gating, and Warm-R ping/shutdown."""
        from plantmatics.core.runtime.r_stage_daemon import WarmRStageDaemon, send_daemon_rpc
        from plantmatics.harvest.spatial.step01_neighbor_calibration import select_calibrated_complex_neighbors
        from plantmatics.pipeline.campaigns.step07_monograph_wave_scheduler import is_primary_decision_stage, sort_species_lpt

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            congeners = [f"Packera sp{i}" for i in range(1, 10)] + ["Packera sp. nov."]
            aff_row = {"species_standardized": "Packera dubia", **{tx: 0.90 - 0.04 * i for i, tx in enumerate(congeners)}}
            aff_p, comp_p, led_p = tp / "aff.csv", tp / "comp.csv", tp / "reass.csv"
            pd.DataFrame([aff_row]).to_csv(aff_p, index=False)
            pd.DataFrame({"species_standardized": ["Packera dubia", "Packera sp. nov.", *congeners[:8]], "consensus_complex_id": ["C1"] * 10, "silhouette_width": [0.4, 0.3, -0.2, *([0.4] * 7)]}).to_csv(comp_p, index=False)
            pd.DataFrame([{"source_taxon": "Packera dubia", "target_taxon": "Packera sp9", "ledger_status": "Verified_Inbound"}] * 2).to_csv(led_p, index=False)
            sel = select_calibrated_complex_neighbors("Packera dubia", aff_file=aff_p, comp_file=comp_p, max_auto_neighbors=6, min_singleton_sisters=2, reassignment_ledger=led_p, standardize_fn=lambda s: str(s).strip())
            self.assertTrue(len(sel) == 6 and "Packera sp. nov." not in sel and "Packera sp9" in sel)

            low_aff_p = tp / "low_aff.csv"
            pd.DataFrame([{"species_standardized": "Packera dubia", "Packera aurea": 0.24, "Packera anonyma": 0.20, "Packera obovata": 0.10}]).to_csv(low_aff_p, index=False)
            sel_s = select_calibrated_complex_neighbors(
                "Packera dubia", aff_file=low_aff_p, max_auto_neighbors=5,
                min_singleton_sisters=2, standardize_fn=lambda s: str(s).strip(),
            )
            self.assertEqual(sel_s, ["Packera aurea", "Packera anonyma"])

            ordered = sort_species_lpt([("Packera dubia", 80), ("Packera aurea", 420), ("Packera anonyma", 420)])
            self.assertEqual(ordered, [("Packera anonyma", 420), ("Packera aurea", 420), ("Packera dubia", 80)])
            self.assertTrue(all(is_primary_decision_stage(f"m/{s}") for s in ("02_purified_genus", "02_complex_triage", "03_intraspecific_clean", "06_lineage_diagnosability")))
            self.assertFalse(any(is_primary_decision_stage(f"m/{s}") for s in ("01_raw_discovery", "04_spatial_thin_field_audit", "05_monographer_gold_audit")))

            sock_p = str(tp / "warm_r_test.sock")
            from plantmatics.core.runtime import r_stage_daemon as _rsd
            with WarmRStageDaemon(workspace_root=PROJECT_ROOT, max_slots=1, socket_path=sock_p) as daemon:
                self.assertTrue(Path(daemon.socket_path).exists())
                pong = send_daemon_rpc(daemon.socket_path, {"action": "ping"}, timeout=5.0)
                self.assertEqual((pong["rc"], pong["status"]), (0, "ok"))
                with mock.patch.object(_rsd, "send_daemon_rpc", return_value={"rc": 0, "stdout": "ok\n", "stderr": ""}) as m_rpc:
                    rc_ex = _rsd.main(["exec", "--socket", sock_p, "--script", "plantmatics/morphometrics/efa_ect/03_fourier_extractor.R", "--cwd", str(PROJECT_ROOT), "--", "--seed", "42"])
                self.assertEqual(rc_ex, 0)
                self.assertEqual(m_rpc.call_args[0][1]["script_path"], "plantmatics/morphometrics/efa_ect/03_fourier_extractor.R")
                self.assertEqual(m_rpc.call_args[0][1]["cli_args"], ["--seed", "42"])
            self.assertFalse(Path(sock_p).exists(), "Warm-R daemon must unlink its Unix socket on clean shutdown")

            from plantmatics.pipeline.campaigns.step07_monograph_verdict_utils import reconcile_monograph_species_verdict, summarize_species_stage6b_varieties
            s6d = tp / "s6_paupercula"; (s6d / "outputs" / "reports").mkdir(parents=True)
            pd.DataFrame([
                {"parent_species": "Packera paupercula", "concept_id": "p__sav", "canonical_concept": "Packera paupercula var. savannarum", "recommended_packera_var_name": "Packera paupercula var. savannarum", "current_taxonomic_status": "Currently_Recognized_Variety", "publication_year": 2006, "taxonomic_verdict": "Retain_Recognized_Variety"},
                {"parent_species": "Packera paupercula", "concept_id": "p__app", "canonical_concept": "Packera paupercula var. appalachiana", "recommended_packera_var_name": "Packera paupercula var. appalachiana", "current_taxonomic_status": "Currently_Recognized_Variety", "publication_year": 2006, "taxonomic_verdict": "Retain_Recognized_Variety_Pending_Evidence"},
            ]).to_csv(s6d / "outputs" / "reports" / "historical_infraspecific_audit.csv", index=False)
            s6b_s = summarize_species_stage6b_varieties(s6d)
            self.assertEqual((s6b_s["n_stage6b_confirmed_varieties"], s6b_s["n_stage6b_pending_varieties"]), (1, 1))
            v_conf = reconcile_monograph_species_verdict(sweep_ran=True, s3={}, s6={"ecotype_biological_gate_status": "Facultative_Edaphic_Breadth_or_Plasticity"}, s6b=s6b_s, n_clean=500, n_eco_s3=0)
            v_pend = reconcile_monograph_species_verdict(sweep_ran=True, s3={}, s6={"ecotype_biological_gate_status": "Facultative_Edaphic_Breadth_or_Plasticity"}, s6b={"n_stage6b_confirmed_varieties": 0, "n_stage6b_pending_varieties": 1}, n_clean=500, n_eco_s3=0)
            v_k1 = reconcile_monograph_species_verdict(sweep_ran=True, s3={}, s6={"ecotype_biological_gate_status": "Facultative_Edaphic_Breadth_or_Plasticity"}, s6b={"n_stage6b_confirmed_varieties": 0, "n_stage6b_pending_varieties": 0}, n_clean=500, n_eco_s3=0)
            v_disj = reconcile_monograph_species_verdict(sweep_ran=True, s3={}, s6={"lineage_rank_calls": "Western_South_Central_Plains_Disjunct:Formal_Subspecies_or_Variety", "has_verified_biological_allopatry": True}, s6b={"n_stage6b_confirmed_varieties": 0, "n_stage6b_pending_varieties": 0}, n_clean=274, n_eco_s3=0)
            v_art = reconcile_monograph_species_verdict(sweep_ran=True, s3={}, s6={"lineage_rank_calls": "Eco2:Clinal_or_Sampling_Density_Artifact"}, s6b={"n_stage6b_confirmed_varieties": 0, "n_stage6b_pending_varieties": 0}, n_clean=274, n_eco_s3=0)
            self.assertEqual((v_conf, v_pend, v_k1, v_disj, v_art), ("Confirmed infraspecific varieties (Stage 6B)", "Recognized varieties retained (pending additional evidence)", "Facultative edaphic breadth (organismally cohesive, K = 1)", "Intraspecific ecotypic substructure + allopatric disjunction", "Clinal or sampling-density variation (Stage 4 collapsed)"))


if __name__ == "__main__":
    unittest.main()
