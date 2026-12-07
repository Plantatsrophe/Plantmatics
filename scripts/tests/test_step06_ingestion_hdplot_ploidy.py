#!/usr/bin/env python3
"""
Pure-Python Wave A tests for Step 06 genomic ingestion, VCF/dosage polyploid scaling,
per-species & 2x-anchored HDplot + ParaLoss-1272 weights, nQuire EM cytotype guards,
unsupervised EB polyRAD dosage, companion VCF intersection, exsiccatae primary-duplicate
linking, concept/quarantine propagation, upsert hygiene, and master-view cardinality.
"""

from __future__ import annotations

import csv
import importlib
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import main as root_main
from scripts.core.db import upsert_genomic_samples
from scripts.core.db_schema import PACKERA_SCHEMA_USER_VERSION, PLANTMATICS_SCHEMA_USER_VERSION
from scripts.core.step01_novel_query_utils import NOVEL_SPECIES_LABEL, load_user_query_vouchers
from scripts.data_prep import step06_ploidy_hdplot_utils as hd_mod
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db

INGEST_MOD = importlib.import_module("scripts.data_prep.06_ingest_genetic_data")


def _build_synthetic_vcf_text(
    samples: list[str], locus_specs: list[tuple[str, list[tuple[str, int, int, int]]]],
) -> str:
    """Build a minimal VCF v4.2 payload with `GT:DP:AD` calls per locus."""
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for pos, (lid, cells) in enumerate(locus_specs, start=1):
        fmt_cells = [f"{gt}:{dp}:{r},{a}" for gt, dp, r, a in cells]
        lines.append(f"contig_{pos}\t{100 + pos}\t{lid}\tA\tG\t99\tPASS\t.\tGT:DP:AD\t" + "\t".join(fmt_cells))
    return "\n".join(lines) + "\n"


class TestStep06IngestionHdplotPloidy(unittest.TestCase):
    """Step 06 ingestion, schema contract, HDplot/ParaLoss-1272, nQuire, linking, and hygiene tests."""

    def test_gitignore_tracks_gitkeep_and_ignores_genomic_payloads(self) -> None:
        text = (PROJECT_ROOT / ".gitignore").read_text(encoding="utf-8")
        lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.strip().startswith("#")]
        for required in (
            "data/genomics/*", "data/genomics/**", "!data/genomics/.gitkeep",
            "*.vcf", "*.vcf.gz", "*.fastq", "*.gz", "*.phylip", "*.nex", "*.bam", "*.tree", "*raxml*",
        ):
            self.assertIn(required, lines, f"Missing required .gitignore pattern: {required}")

        git_bin = shutil.which("git")
        if git_bin and (PROJECT_ROOT / ".git").exists():
            res_keep = subprocess.run([git_bin, "check-ignore", "data/genomics/.gitkeep"], cwd=PROJECT_ROOT, capture_output=True, text=True, check=False)
            self.assertNotEqual(res_keep.returncode, 0, "data/genomics/.gitkeep must remain unignored")
            for probe in (
                "data/genomics/synthetic_test.vcf", "data/genomics/snpsaurus_nextrad/synthetic_test.vcf",
                "data/genomics/nextrad_raw_reads/synthetic_reads_R1.fastq.gz", "data/genomics/snpsaurus_nextrad/RAxML_bestTree.synthetic",
            ):
                res_ign = subprocess.run([git_bin, "check-ignore", probe], cwd=PROJECT_ROOT, capture_output=True, text=True, check=False)
                self.assertEqual(res_ign.returncode, 0, f"Genomic payload not ignored by git: {probe}")

    def test_master_view_genomic_replicate_cardinality_invariance(self) -> None:
        self.assertEqual((PLANTMATICS_SCHEMA_USER_VERSION, PACKERA_SCHEMA_USER_VERSION), (20261127, 20261127))
        with tempfile.TemporaryDirectory() as td:
            ws = Path(td)
            runs_dir = ws / "runs" / "run_alpha"
            runs_dir.mkdir(parents=True, exist_ok=True)
            conn = open_cloned_test_db(ws / "data" / "plantmatics.sqlite")
            try:
                gs_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(genomic_samples);").fetchall()}
                for req_col in (
                    "exsiccatae_key", "genbank_accession", "coordinateUncertainty",
                    "is_centroid_or_inst_coord", "coord_quarantine_reason",
                    "typified_basionym", "concept_synonymy_status", "is_open_or_hybrid_concept",
                ):
                    self.assertIn(req_col, gs_cols)
                conn.executemany("INSERT INTO vouchers (catalogNumber, species_standardized, determiner_tier) VALUES (?, ?, ?);", [("NCU001", "Packera dubia", "Tier_1_Gold"), ("NCU002", "Packera schweinitziana", "Tier_1_Gold")])
                conn.executemany("INSERT INTO plant_individuals (catalogNumber, plant_individual_id, rosette_centroid_x) VALUES (?, ?, ?);", [("NCU001", 0, 100.0), ("NCU001", 1, 200.0), ("NCU002", 0, 150.0)])
                conn.executemany(
                    "INSERT INTO genomic_samples (genetic_sample_id, catalogNumber, linkage_tier, species_standardized, geno_quality_pass, mapped_reads, inferred_cytotype, hdplot_retained_loci) VALUES (?, ?, ?, ?, ?, ?, ?, ?);",
                    [("PACTOMNCU1M", "NCU001", "G1_Direct_Voucher", "Packera dubia", 1, 500000, "4x", 1200), ("PACTOMNCU1P", "NCU001", "G2_Population_Voucher_Proxy", "Packera dubia", 1, 420000, "4x", 1180)],
                )
                conn.execute("INSERT INTO pipeline_runs (run_id, run_dir, intraspecific_mode) VALUES ('run_alpha', ?, 0);", (str(runs_dir),))
                conn.executemany(
                    "INSERT INTO run_active_cohort (run_id, catalogNumber, plant_individual_id, species_standardized, determiner_tier, authority_weight) VALUES (?, ?, ?, ?, ?, ?);",
                    [("run_alpha", "NCU001", 0, "Packera dubia", "Tier_1_Gold", 2.0), ("run_alpha", "NCU001", 1, "Packera dubia", "Tier_1_Gold", 2.0), ("run_alpha", "NCU002", 0, "Packera schweinitziana", "Tier_1_Gold", 2.0)],
                )
                conn.executemany(
                    "INSERT INTO genetic_lineage_assignments (run_id, genetic_sample_id, catalogNumber, geno_predicted_taxon, geno_posterior_prob, hybrid_index_h, interspecific_ancestry_q12, hybrid_generation_class, coalescent_gdi) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?);",
                    [("run_alpha", "PACTOMNCU1M", "NCU001", "Packera dubia", 0.99, 0.04, 0.05, "Pure_Parent_1", 0.88), ("run_alpha", "PACTOMNCU1P", "NCU001", "Packera dubia", 0.96, 0.06, 0.07, "Pure_Parent_1", 0.88)],
                )
                conn.execute("INSERT INTO curation_triage (run_id, catalogNumber, plant_individual_id, recommended_determination, synthesis_triage_priority, taxonomic_treatment_subtype) VALUES ('run_alpha', 'NCU001', 0, 'Packera dubia', 'RESOLVED', 'Confirmed_Species');")
                conn.commit()
                self.assertEqual(conn.execute("SELECT COUNT(*) FROM v_integrative_triage_master;").fetchone()[0], 3)
            finally:
                conn.close()

    def test_empty_genomics_transient_and_flat_dir_guards(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, out_dir, run_dir, tables_dir, figs_dir = tmp / "genomics", tmp / "parsed_out", tmp / "runs" / "latest", tmp / "data_tables", tmp / "figures"
            for d in (geno_dir, run_dir, tables_dir, figs_dir):
                d.mkdir(parents=True, exist_ok=True)
            for fn, payload in (
                (".gitkeep", b""), ("reads.fastq.gz.crdownload", b"partial"), ("bundle.tar.gz.part", b"partial"),
                ("scratch.tmp", b"tmp"), (".hidden.vcf", b"##fileformat=VCFv4.2\n"), ("raw_sample_R1.fastq.gz", b"raw"), ("aligned.bam", b"bam"),
            ):
                (geno_dir / fn).write_bytes(payload)
            (geno_dir / "nextrad_raw_reads").mkdir(parents=True, exist_ok=True)
            (geno_dir / "nextrad_raw_reads" / "sample.F.fq.g").write_bytes(b"raw")

            empty_db = tmp / "empty_guard.sqlite"
            env_guard = {"PLANTMATICS_GENOMICS_DIR": str(geno_dir), "PLANTMATICS_DB_PATH": str(empty_db), "PACKERA_DB_PATH": str(empty_db)}
            with mock.patch.dict(os.environ, env_guard):
                self.assertFalse(INGEST_MOD.discover_genomic_inputs(geno_dir).has_genetic_payload)
                self.assertEqual(INGEST_MOD.run_genomic_ingestion(genomics_dir=geno_dir, out_dir=out_dir, db_path=empty_db)["status"], "skipped_empty")
                self.assertEqual(len(list(geno_dir.iterdir())), 8)
                with self.assertRaises(ValueError):
                    INGEST_MOD.run_genomic_ingestion(genomics_dir=geno_dir, out_dir=geno_dir / "parsed_subdir", db_path=empty_db)

            cli_args = type("Ns", (), {"intraspecific_mode": False, "focal_taxon": None, "db_path": None, "demo": False, "genomics_dir": None})()
            with mock.patch.dict(os.environ, env_guard), mock.patch("subprocess.run") as m_run:
                self.assertIsNone(root_main.run_genomics_stream(cli_args, run_dir, tables_dir, figs_dir, "Rscript"))
                m_run.assert_not_called()

            (geno_dir / "snpsaurus_nextrad").mkdir(parents=True, exist_ok=True)
            (geno_dir / "snpsaurus_nextrad" / "packera_test.vcf").write_text(
                _build_synthetic_vcf_text(["PACTOMSCG1M", "PACSCHNCB1M"], [("loc1", [("0/0", 20, 20, 0), ("1/1", 20, 0, 20)])]), encoding="utf-8",
            )
            with mock.patch.dict(os.environ, env_guard), mock.patch("subprocess.run") as m_run:
                self.assertEqual(root_main.run_genomics_stream(cli_args, run_dir, tables_dir, figs_dir, "Rscript"), run_dir / "outputs" / "genomics")
                self.assertEqual(m_run.call_count, 2)
                cmd0 = " ".join(str(x) for x in m_run.call_args_list[0].args[0])
                cmd1 = " ".join(str(x) for x in m_run.call_args_list[1].args[0])
                self.assertIn("06_ingest_genetic_data.py", cmd0)
                for req_tok in ("06_genomic_phylogenomics.R", "fig06a_genomic_pcoa_tree_concordance.png", "fig06b_reticulation_gdi_landscape.png", "fig06c_cytonuclear_paralog_cytotype_audit.png"):
                    self.assertIn(req_tok, cmd1)

    def test_hdplot_nquire_eb_polyrad_companion_vcf_and_run5563_linker(self) -> None:
        self.assertEqual(INGEST_MOD._extract_cell_depths(["0/1", "40", "12,28"], {"GT": 0, "DP": 1, "AD": 2}, 0.5), (12.0, 28.0))
        self.assertEqual(INGEST_MOD._extract_cell_depths(["0/1", "40", "18"], {"GT": 0, "DP": 1, "AD": 2}, 0.5), (22.0, 18.0))

        # nQuire EM pruned 'free' model, 2x/4x/6x/8x priors, signed scores, noisy mixture, and diploid/query guards
        rng = np.random.default_rng(202611)
        fit = INGEST_MOD._fit_nquire_em_models(np.clip(rng.normal(0.50, 0.05, size=50), 0.12, 0.88))
        self.assertNotIn("free", fit["logL_map"])
        self.assertNotIn("free", fit["bic_map"])
        self.assertNotIn("delta_logl", fit)

        dos40 = np.full(40, 0.5, dtype=np.float32)
        cy_2x, sc_2x = INGEST_MOD._infer_sample_cytotype(np.full(40, 20.0, dtype=np.float32), np.full(40, 20.0, dtype=np.float32), dos40, None)
        self.assertEqual(cy_2x, "2x")
        self.assertLessEqual(float(sc_2x), -4.0)
        cy_4x, sc_4x = INGEST_MOD._infer_sample_cytotype(np.array([30.0, 10.0] * 20, dtype=np.float32), np.array([10.0, 30.0] * 20, dtype=np.float32), dos40, None)
        self.assertEqual(cy_4x, "4x")
        self.assertGreaterEqual(float(sc_4x), 4.0)

        hex_pairs = [(52.0, 8.0)] * 30 + [(8.0, 52.0)] * 30 + [(40.0, 20.0)] * 10 + [(20.0, 40.0)] * 10
        cy_6x, sc_6x = INGEST_MOD._infer_sample_cytotype(np.array([p[0] for p in hex_pairs], dtype=np.float32), np.array([p[1] for p in hex_pairs], dtype=np.float32), np.full(len(hex_pairs), 0.5, dtype=np.float32), None)
        self.assertEqual(cy_6x, "6x")
        self.assertGreater(float(sc_6x), 2.0)
        self.assertEqual(INGEST_MOD._infer_sample_cytotype(np.full(5, 10.0), np.full(5, 10.0), np.full(5, 0.5, dtype=np.float32), 6)[0], "6x")
        self.assertEqual(INGEST_MOD._infer_sample_cytotype(np.full(5, 10.0), np.full(5, 10.0), np.full(5, 0.5, dtype=np.float32), 8), ("8x", 0.0))
        self.assertEqual(INGEST_MOD._infer_sample_cytotype(np.full(5, 10.0), np.full(5, 10.0), np.full(5, 0.5, dtype=np.float32), None, species_modal_ploidy=8, is_multi_cytotype=False), ("8x", 0.0))

        # Noisy 15%-uniform mixture EM + Beta-Binomial 2x/4x separation + weak-4x signed consistency
        dp_v = rng.integers(40, 66, size=100)
        r_2x = np.where(rng.random(100) < 0.15, rng.uniform(0.10, 0.90, 100), np.clip(rng.normal(0.50, 0.045, 100), 0.12, 0.88))
        alt_m2 = np.clip(np.round(r_2x * dp_v), 1, dp_v - 1).astype(np.float64)
        self.assertEqual(INGEST_MOD._infer_sample_cytotype(dp_v - alt_m2, alt_m2, np.full(100, 0.5), None)[0], "2x")
        r_4x = np.where(rng.random(100) < 0.15, rng.uniform(0.10, 0.90, 100), np.clip(rng.normal(rng.choice([0.25, 0.50, 0.75], 100), 0.045), 0.12, 0.88))
        alt_m4 = np.clip(np.round(r_4x * dp_v), 1, dp_v - 1).astype(np.float64)
        c4_em, d4_em = INGEST_MOD._infer_sample_cytotype(dp_v - alt_m4, alt_m4, np.full(100, 0.5), None)
        self.assertEqual(c4_em, "4x")
        self.assertGreaterEqual(float(d4_em), 4.0)

        w_alt = np.round(np.concatenate([np.full(8, 0.25), np.full(8, 0.75), np.full(4, 0.50)]) * 20.0)
        cy_unp, sc_unp = INGEST_MOD._infer_sample_cytotype(20.0 - w_alt, w_alt, np.full(20, 0.5, dtype=np.float32), None)
        if cy_unp == "mixed/uncertain":
            self.assertGreater(float(sc_unp), 0.0)
        self.assertFalse(cy_unp == "2x" and float(sc_unp) > 0.0)
        cy_p2, sc_p2 = INGEST_MOD._infer_sample_cytotype(20.0 - w_alt, w_alt, np.full(20, 0.5, dtype=np.float32), 2)
        if cy_p2 == "2x":
            self.assertLessEqual(float(sc_p2), 0.0)

        # W4 post-HDplot diploid guard + putative novel query abstention + per-species HDplot paralog screen
        n_sc, n_para = 30, 50
        sub_pass = np.tile(np.array([[0.0], [0.5], [1.0]], dtype=np.float32), (2, n_sc + n_para))
        sub_ref, ref_d, alt_d = sub_pass.copy(), np.full((6, n_sc + n_para), 20.0, dtype=np.float32), np.full((6, n_sc + n_para), 20.0, dtype=np.float32)
        sub_ref[:, n_sc:], ref_d[:, n_sc:], alt_d[:, n_sc:] = 0.25, 30.0, 10.0
        keep_mask, _ = hd_mod._evaluate_hdplot_loci(sub_pass, sub_ref, ref_d, alt_d, [f"L{i}" for i in range(n_sc + n_para)])
        self.assertTrue(bool(np.all(keep_mask[:n_sc])) and not bool(np.any(keep_mask[n_sc:])))
        self.assertEqual(hd_mod._infer_sample_cytotype(np.concatenate([np.full(n_sc, 20.0), np.full(n_para, 30.0)])[keep_mask], np.concatenate([np.full(n_sc, 20.0), np.full(n_para, 10.0)])[keep_mask], np.full(n_sc + n_para, 0.5, dtype=np.float32)[keep_mask], None, species_modal_ploidy=2, is_multi_cytotype=False)[0], "2x")
        self.assertEqual(hd_mod._infer_sample_cytotype(np.array([30.0, 10.0] * 20), np.array([10.0, 30.0] * 20), dos40, None, species_modal_ploidy=2, is_multi_cytotype=False, min_het_loci=60, strong_delta_bic=25.0, min_delta_logl_per_locus=0.15), ("2x", 0.0))
        self.assertEqual(hd_mod._infer_sample_cytotype(np.array([30.0, 10.0] * 20), np.array([10.0, 30.0] * 20), dos40, None, species_modal_ploidy=2, is_multi_cytotype=False, min_het_loci=60, strong_delta_bic=25.0, min_delta_logl_per_locus=0.15, is_query=True), ("mixed/uncertain", None))

        rng_hd = np.random.default_rng(202612)
        ref_h, alt_h, dos_h = np.zeros((12, 80)), np.zeros((12, 80)), np.zeros((12, 80))
        for j in range(60):
            for i in range(12):
                gt = int(rng_hd.choice([0, 1, 2], p=[0.4, 0.3, 0.3]))
                if gt == 0:
                    ref_h[i, j], alt_h[i, j], dos_h[i, j] = 35, 0, 0.0
                elif gt == 2:
                    ref_h[i, j], alt_h[i, j], dos_h[i, j] = 0, 35, 1.0
                else:
                    a = int(rng_hd.binomial(35, 0.50))
                    ref_h[i, j], alt_h[i, j], dos_h[i, j] = 35 - a, a, 0.5
        ref_h[:, 60:], alt_h[:, 60:], dos_h[:, 60:] = 30, 10, 0.5
        km_sp, _ = hd_mod._evaluate_hdplot_loci(dos_h, dos_h, ref_h, alt_h, [f"TAG_{j}:10" for j in range(80)], ref_taxa=["Packera dubia"] * 6 + ["Packera aurea"] * 6)
        self.assertGreaterEqual(int(np.sum(~km_sp[60:80])), 15)
        self.assertLessEqual(int(np.sum(~km_sp[0:60])), 5)

        # Unsupervised IteratePopStruct EB polyRAD dosage: zero taxon-label leakage, SVD structure, 2x default
        eb = INGEST_MOD._compute_eb_polyrad_dosage(np.array([[0.5, 0.0], [0.5, 1.0], [0.5, 0.5]], dtype=np.float32), np.array([[30.0, 30.0], [10.0, 0.0], [20.0, 20.0]], dtype=np.float32), np.array([[10.0, 0.0], [30.0, 30.0], [20.0, 20.0]], dtype=np.float32), ["4x", "4x", "2x"])
        self.assertTrue(np.all(np.isfinite(eb)) and float(eb[0, 0]) < 0.40 and float(eb[1, 0]) > 0.60)
        dos_p = np.array([[0.90]] * 4 + [[0.10]] * 3 + [[0.50]] + [[0.90]] + [[0.10]], dtype=np.float32)
        eb_pan = INGEST_MOD._compute_eb_polyrad_dosage(dos_p, np.full((10, 1), 3.0, dtype=np.float32), np.full((10, 1), 1.0, dtype=np.float32), ["4x"] * 10, taxa_labels=None)
        eb_tax = INGEST_MOD._compute_eb_polyrad_dosage(dos_p, np.full((10, 1), 3.0, dtype=np.float32), np.full((10, 1), 1.0, dtype=np.float32), ["4x"] * 10, taxa_labels=["Packera aurea"] * 4 + ["Packera dubia"] * 4 + ["Packera aurea", "Packera dubia"])
        self.assertTrue(np.allclose(eb_tax, eb_pan, atol=1e-6))
        eb_ml = INGEST_MOD._compute_eb_polyrad_dosage(np.vstack([np.full((5, 12), 0.90, dtype=np.float32), np.full((5, 12), 0.10, dtype=np.float32)]), np.full((10, 12), 3.0, dtype=np.float32), np.full((10, 12), 1.0, dtype=np.float32), ["4x"] * 10, taxa_labels=None)
        self.assertGreater(float(eb_ml[0, 0]), float(eb_ml[5, 0]) + 0.15)
        eb_def = INGEST_MOD._compute_eb_polyrad_dosage(np.array([[0.5], [0.5]], dtype=np.float32), np.array([[30.0], [30.0]], dtype=np.float32), np.array([[10.0], [10.0]], dtype=np.float32), ["mixed/uncertain", "mixed/uncertain"], fallback_ploidies=None)
        eb_fb = INGEST_MOD._compute_eb_polyrad_dosage(np.array([[0.5], [0.5]], dtype=np.float32), np.array([[30.0], [30.0]], dtype=np.float32), np.array([[10.0], [10.0]], dtype=np.float32), ["mixed/uncertain", "mixed/uncertain"], fallback_ploidies=[2, 4])
        self.assertGreater(float(eb_def[0, 0]), 0.45)
        self.assertAlmostEqual(float(eb_def[0, 0]), float(eb_fb[0, 0]), places=5)
        self.assertGreater(float(eb_def[1, 0]), float(eb_fb[1, 0]) + 0.15)

        # Full Run 5563 linker + companion VCF & polyrad_dosage.tsv intersection
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, out_dir, db_path = tmp / "genomics", tmp / "parsed", tmp / "packera_test.sqlite"
            geno_dir.mkdir()
            conn = open_cloned_test_db(db_path)
            try:
                conn.executemany(
                    "INSERT INTO vouchers (catalogNumber, recordNumber, recordedBy, scientificName, species_standardized, decimalLatitude, decimalLongitude, stateProvince, determiner_tier) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?);",
                    [("NCU00445952", "PACSCH01-NCB1", "Fuller", "Packera schweinitziana", "Packera schweinitziana", 35.80, -82.90, "NC", "Tier_1_Gold"),
                     ("NCU00112233", "PACTOM-SCG1-01", "Fuller", "Packera tomentosa", "Packera dubia", 35.10, -79.20, "NC", "Tier_1_Gold")],
                )
                conn.commit()
            finally:
                conn.close()
            samples = ["NCU00445952", "PACTOMSCG1M", "PACTOMSCG1P", "PACMILVAL1M", "PACPAUVAL1M", "PACXYZ99M"]
            locus_specs = [
                ("L_PARALOG_HET", [("0/1", 40, 20, 20) for _ in samples]),
                ("L_PARALOG_DBIAS", [("0/1", 40, 36, 4)] * 3 + [("0/0", 40, 40, 0)] * 3),
                ("L_MONOMORPHIC", [("0/0", 30, 30, 0) for _ in samples]),
                ("L_LOWMAF", [("0/0", 30, 30, 0)] * 5 + [("0/1", 30, 15, 15)]),
            ] + [(f"L_GOOD_{k + 1}", [("1/1", 30, 0, 30), ("0/0", 30, 30, 0), ("0/0", 30, 30, 0), ("0/1", 40, 30, 10) if k % 2 == 0 else ("0/1", 40, 10, 30), ("1/1", 30, 0, 30), ("0/1", 30, 15, 15)]) for k in range(20)]
            (geno_dir / "packera.vcf").write_text(_build_synthetic_vcf_text(samples, locus_specs), encoding="utf-8")
            (geno_dir / "packera_key.txt").write_text("SampleID\tLibrary\tBarcode\n" + "\n".join(f"{s}\tlib1\tAA{i:02d}" for i, s in enumerate(samples)) + "\n", encoding="utf-8")
            (geno_dir / "packera_stats.txt").write_text("Sample\tHQ reads\tHQ reads mapped to reference\tpercent reads mapped to reference\tpercent repetitive reads\t# ./. genotypes\t# 0/0 genotypes\t# 0/1 genotypes\t# 1/1 genotypes\n" + "\n".join(f"{s}\t400000\t360000\t90.0\t4.0\t0\t8\t4\t7" for s in samples) + "\n", encoding="utf-8")
            (geno_dir / "user_genetic_metadata.csv").write_text("genetic_sample_id,catalogNumber,decimalLatitude,decimalLongitude,taxon_raw\nPACMILVAL1M,,36.15,-81.65,Packera millefolium\nPACPAUVAL1M,,36.15,-81.65,Packera paupercula\n", encoding="utf-8")

            res = INGEST_MOD.run_genomic_ingestion(genomics_dir=geno_dir, out_dir=out_dir, db_path=db_path)
            self.assertEqual((res["status"], res["n_samples_total"], res["n_loci_raw"], res["n_loci_retained"]), ("ingested", 6, 24, 21))
            with open(out_dir / "hdplot_locus_diagnostics.tsv", encoding="utf-8", newline="") as fh:
                hd_rows = {row["locus_id"]: row for row in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual((hd_rows["L_PARALOG_HET"]["hdplot_keep"], hd_rows["L_PARALOG_HET"]["filter_reason"]), ("0", "HDplot_H>0.60"))
            self.assertEqual(hd_rows["L_PARALOG_DBIAS"]["hdplot_keep"], "0")
            self.assertIn("HDplot_|D|>", hd_rows["L_PARALOG_DBIAS"]["filter_reason"])
            self.assertEqual((hd_rows["L_MONOMORPHIC"]["hdplot_keep"], hd_rows["L_LOWMAF"]["hdplot_keep"], hd_rows["L_GOOD_1"]["hdplot_keep"]), ("0", "1", "1"))
            with open(out_dir / "parsed_genomic_samples.csv", encoding="utf-8", newline="") as fh:
                samp_rows = {row["genetic_sample_id"]: row for row in csv.DictReader(fh)}
            self.assertEqual((samp_rows["NCU00445952"]["linkage_tier"], samp_rows["PACTOMSCG1M"]["linkage_tier"], samp_rows["PACMILVAL1M"]["linkage_tier"], samp_rows["PACMILVAL1M"]["inferred_cytotype"], samp_rows["PACXYZ99M"]["linkage_tier"]), ("G1_Direct_Voucher", "G2_Population_Voucher_Proxy", "G3_Georeferenced_Unvouchered", "4x", "G4_Ungeoreferenced_Tip"))
            with sqlite3.connect(str(db_path)) as conn_c:
                self.assertEqual(conn_c.execute("SELECT COUNT(*) FROM genomic_samples;").fetchone()[0], 6)

            # Companion VCF + polyrad_dosage.tsv intersection
            g_cmp, o_cmp, db_cmp = tmp / "geno_cmp", tmp / "out_cmp", tmp / "cmp.sqlite"
            g_cmp.mkdir()
            open_cloned_test_db(db_cmp).close()
            s_c = ["S1", "S2", "S3", "S4X", "S5", "S6"]
            specs_c = [("L_DBIAS", [("0/1", 40, 36, 4)] * 3 + [("0/0", 40, 40, 0)] * 3)] + [
                (f"L_OK_{k}", [("0/0", 30, 30, 0), ("1/1", 30, 0, 30), ("0/1", 30, 15, 15), ("0/1", 40, 30, 10) if k % 2 == 0 else ("0/1", 40, 10, 30), ("0/0", 30, 30, 0), ("1/1", 30, 0, 30)])
                for k in range(20)
            ]
            (g_cmp / "cohort.vcf").write_text(_build_synthetic_vcf_text(s_c, specs_c), encoding="utf-8")
            with open(g_cmp / "polyrad_dosage.tsv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh, delimiter="\t")
                wr.writerow(["genetic_sample_id", "L_DBIAS", *[f"L_OK_{k}" for k in range(20)]])
                for s in s_c:
                    wr.writerow([s, 0.5 if s in ("S1", "S2", "S3") else 0.0, *[0.27 if (s == "S4X" and k % 2 == 0) else (0.73 if s == "S4X" else (0.0 if s in ("S1", "S5") else (1.0 if s in ("S2", "S6") else 0.5))) for k in range(20)]])
            res_c = INGEST_MOD.run_genomic_ingestion(g_cmp, o_cmp, db_path=db_cmp, min_hq_reads=0)
            self.assertEqual(res_c["n_loci_retained"], 20)
            with open(o_cmp / "parsed_genomic_samples.csv", encoding="utf-8") as fh:
                self.assertEqual({r["genetic_sample_id"]: r for r in csv.DictReader(fh)}["S4X"]["inferred_cytotype"], "4x")
            with open(o_cmp / "allele_dosage_matrix.tsv", encoding="utf-8") as fh:
                self.assertAlmostEqual(float({r["genetic_sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}["S4X"]["L_OK_0"]), 0.27, places=3)

    def test_polyploid_vcf_ds_2x_anchored_hdplot_paraloss_and_upsert_hygiene(self) -> None:
        self.assertFalse(INGEST_MOD.normalize_taxon_name("Packera \u00d7memmingeri")[2])
        self.assertFalse(INGEST_MOD.normalize_taxon_name("Packera x memmingeri")[2])
        for qry in ("Packera cf. aurea", "Packera aff. dubia", "Packera aurea x Packera obovata"):
            self.assertTrue(INGEST_MOD.normalize_taxon_name(qry)[2])
        q_res = INGEST_MOD.sanitize_step06_sample_coordinates(35.9108, -79.0505, state_prov="NC", county="Orange", locality="NCU Herbarium", is_vouchered=True)
        self.assertEqual((q_res[0], q_res[1], bool(q_res[2])), (None, None, True))

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            vcf_p = tmp / "poly.vcf"
            vcf_p.write_text("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"DS\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2X\tS4X\tS6X\nc1\t10\tL1\tA\tG\t99\tPASS\t.\tGT:DS:AD\t0/1:1.0:15,15\t0/0/1/1:2.0:20,20\t0/0/0/1/1/1:3.0:21,21\nc1\t20\tL2\tA\tG\t99\tPASS\t.\tGT:DS:AD\t1/1:2.0:0,30\t0/0/0/1:1.0:30,10\t0/0/0/0/0/1:1.0:30,6\n", encoding="utf-8")
            sids, lids, dmat, _, _ = INGEST_MOD._parse_vcf_with_depths(vcf_p)
            self.assertEqual((sids, lids), (["S2X", "S4X", "S6X"], ["L1", "L2"]))
            np.testing.assert_allclose(dmat, [[0.50, 1.00], [0.50, 0.25], [0.50, 1.0 / 6.0]], atol=1e-3)

            dos_p = tmp / "mixed_ploidy_dosage.tsv"
            dos_p.write_text("genetic_sample_id\tL1\tL2\tL3\tL4\tL5\nS2X\t0\t1\t2\t1\t0\nS4X\t0\t1\t2\t3\t4\nS6X\t0\t1\t3\t5\t6\n", encoding="utf-8")
            ds_ids, _, ds_mat = INGEST_MOD._parse_dosage_table(dos_p)
            self.assertEqual(ds_ids, ["S2X", "S4X", "S6X"])
            np.testing.assert_allclose(ds_mat, [[0.0, 0.5, 1.0, 0.5, 0.0], [0.0, 0.25, 0.5, 0.75, 1.0], [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0]], atol=1e-4)

            # 2x-anchored HDplot, locus_weights.tsv, concept holdouts, & ParaLoss 0.65 rescue
            geno_dir, out_dir, db_path = tmp / "genomics", tmp / "parsed", tmp / "audit.sqlite"
            (geno_dir / "public_catalogs").mkdir(parents=True, exist_ok=True)
            (geno_dir / "public_catalogs" / "public_packera_paraloss1272_loci.csv").write_text("locus_id,paralogy_class,locus_paralogy_weight\nL_SC_1,single_copy,1.5\nL_MC_1,multi_copy,0.5\nL_PL_RESCUE,single_copy,1.5\n", encoding="utf-8")
            conn = open_cloned_test_db(db_path)
            try:
                conn.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, decimalLatitude, decimalLongitude, stateProvince, county, type_status, is_centroid_or_inst_coord, coord_quarantine_reason, concept_synonymy_status, is_open_or_hybrid_concept) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);",
                    [("V_ROOF", "Packera dubia", 35.9108, -79.0505, "NC", "Orange", "none", 0, "", "accepted", 0), ("V_HET", "Packera dubia", 35.40, -79.30, "NC", "Moore", "ISOTYPE", 0, "", "heterotypic_synonym", 0), ("V_OPEN", "Packera cf. dubia", 35.42, -79.32, "NC", "Moore", "none", 0, "", "open_nomenclature", 1)],
                )
                upsert_genomic_samples(conn, [{"genetic_sample_id": "S_PART", "plastid_clade": "cp_Clade_1", "hq_reads": 250000, "inferred_cytotype": "2x"}])
                upsert_genomic_samples(conn, [{"genetic_sample_id": "S_PART", "plastid_clade": None, "hq_reads": None, "inferred_cytotype": "4x"}])
                self.assertEqual(tuple(conn.execute("SELECT plastid_clade, hq_reads, inferred_cytotype FROM genomic_samples WHERE genetic_sample_id='S_PART';").fetchone()), ("cp_Clade_1", 250000, "4x"))
                upsert_genomic_samples(conn, [{"genetic_sample_id": "PACTOMSCG1M", "catalogNumber": "SALK0001014", "exsiccatae_key": "kilpatrick_sn", "eventDate": "2019-03-12", "concept_synonymy_status": "Homotypic_Synonym", "decimalLatitude": 32.87696, "decimalLongitude": -80.77915, "stateProvince": "South Carolina", "county": "Colleton", "coordinateUncertainty": 5000.0, "linkage_tier": "G2_Population_Voucher_Proxy"}])
                upsert_genomic_samples(conn, [{"genetic_sample_id": "PACTOMSCG1M", "catalogNumber": None, "exsiccatae_key": None, "eventDate": None, "concept_synonymy_status": None, "decimalLatitude": 34.668968, "decimalLongitude": -80.527318, "stateProvince": "South Carolina", "county": "Lancaster", "coordinateUncertainty": 200.0, "linkage_tier": "G3_Georeferenced_Unvouchered"}])
                self.assertEqual(tuple(conn.execute("SELECT catalogNumber, exsiccatae_key, eventDate, concept_synonymy_status, county, decimalLatitude, decimalLongitude, coordinateUncertainty, linkage_tier FROM genomic_samples WHERE genetic_sample_id='PACTOMSCG1M';").fetchone()), (None, None, None, None, "Lancaster", 34.668968, -80.527318, 200.0, "G3_Georeferenced_Unvouchered"))
                conn.commit()
            finally:
                conn.close()

            s10 = ["D1", "D2", "D3", "D4", "P1", "P2", "P3", "P4", "H_SYN", "H_OPEN"]
            loci = [
                ("L_SC_1", [("0/0", 30, 30, 0), ("0/0", 30, 30, 0), ("0/1", 40, 20, 20), ("1/1", 30, 0, 30)] + [("0/1", 40, 30, 10)] * 4 + [("0/1", 40, 36, 4)] * 2),
                ("L_UN_1", [("0/0", 30, 30, 0), ("1/1", 30, 0, 30), ("0/1", 40, 20, 20), ("0/0", 30, 30, 0)] + [("0/0", 30, 30, 0), ("1/1", 30, 0, 30), ("0/0", 30, 30, 0), ("1/1", 30, 0, 30)] + [("0/1", 40, 36, 4)] * 2),
                ("L_MC_1", [("0/0", 30, 30, 0), ("1/1", 30, 0, 30), ("0/0", 30, 30, 0), ("1/1", 30, 0, 30)] * 2 + [("0/1", 40, 36, 4)] * 2),
                ("L_DROP_1", [("0/1", 40, 20, 20)] * 10),
            ]
            (geno_dir / "cohort.vcf").write_text(_build_synthetic_vcf_text(s10, loci), encoding="utf-8")
            (geno_dir / "user_genetic_metadata.csv").write_text("genetic_sample_id,catalogNumber,species_standardized,ploidy_level\nD1,V_ROOF,Packera dubia,2\nD2,,Packera dubia,2\nD3,,Packera dubia,2\nD4,,Packera dubia,2\nP1,,Packera dubia,4\nP2,,Packera dubia,4\nP3,,Packera dubia,4\nP4,,Packera dubia,4\nH_SYN,V_HET,Packera dubia,2\nH_OPEN,V_OPEN,Packera cf. dubia,2\n", encoding="utf-8")
            self.assertEqual(INGEST_MOD.run_genomic_ingestion(geno_dir, out_dir, db_path=db_path, min_hq_reads=0)["status"], "ingested")
            with open(out_dir / "allele_dosage_matrix.tsv", encoding="utf-8") as fh:
                dos_cols = next(csv.reader(fh, delimiter="\t"))[1:]
            with open(out_dir / "locus_weights.tsv", encoding="utf-8") as fh:
                w_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["locus_id"] for r in w_rows], dos_cols)
            w_by = {r["locus_id"]: r for r in w_rows}
            self.assertEqual((w_by["L_SC_1"]["paraloss_status"], w_by["L_UN_1"]["paraloss_status"], w_by["L_MC_1"]["paraloss_status"]), ("single_copy", "unannotated", "multi_copy"))
            self.assertAlmostEqual(float(w_by["L_SC_1"]["locus_paralogy_weight"]), 1.5, places=3)
            self.assertAlmostEqual(float(w_by["L_MC_1"]["locus_paralogy_weight"]), 0.5, places=3)
            self.assertNotIn("L_DROP_1", w_by)
            with open(out_dir / "hdplot_locus_diagnostics.tsv", encoding="utf-8") as fh:
                hd_map = {r["locus_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual((hd_map["L_SC_1"]["hdplot_keep"], int(hd_map["L_UN_1"]["n_called_ref"])), ("1", 4))
            with open(out_dir / "parsed_genomic_samples.csv", encoding="utf-8") as fh:
                sm = {r["genetic_sample_id"]: r for r in csv.DictReader(fh)}
            self.assertEqual((sm["D1"]["decimalLatitude"], sm["D1"]["is_centroid_or_inst_coord"]), ("", "1"))

            geno_poly, out_poly, poly_db = tmp / "geno_poly", tmp / "out_poly", tmp / "poly8.sqlite"
            (geno_poly / "public_catalogs").mkdir(parents=True)
            open_cloned_test_db(poly_db).close()
            (geno_poly / "public_catalogs" / "public_packera_paraloss1272_loci.csv").write_text("locus_id,paralogy_class,locus_paralogy_weight\nL_PL_RESCUE,single_copy,1.5\n", encoding="utf-8")
            p8 = [f"TP{i}" for i in range(8)]
            (geno_poly / "poly8.vcf").write_text(_build_synthetic_vcf_text(p8, [("L_PL_RESCUE", [("0/1", 40, 20, 20)] * 5 + [("0/0", 30, 30, 0)] * 3), ("L_UNANN_HI", [("0/1", 40, 20, 20)] * 5 + [("0/0", 30, 30, 0)] * 3)]), encoding="utf-8")
            (geno_poly / "user_genetic_metadata.csv").write_text("genetic_sample_id,species_standardized,ploidy_level\n" + "".join(f"{s},Packera dubia,4\n" for s in p8), encoding="utf-8")
            with mock.patch.dict(os.environ, {"PLANTMATICS_DB_PATH": str(poly_db), "PACKERA_DB_PATH": str(poly_db)}):
                INGEST_MOD.run_genomic_ingestion(geno_poly, out_poly, db_path=poly_db, min_hq_reads=0)
            with open(out_poly / "hdplot_locus_diagnostics.tsv", encoding="utf-8") as fh:
                hd_p = {r["locus_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertEqual((hd_p["L_PL_RESCUE"]["hdplot_keep"], hd_p["L_UNANN_HI"]["hdplot_keep"]), ("1", "0"))

            # G3 coordinate hygiene (0,0 / sign-flip / NCU rooftop -> G4)
            g_hyg, o_hyg, db_hyg = tmp / "g_hyg", tmp / "o_hyg", tmp / "hyg.sqlite"
            g_hyg.mkdir(); open_cloned_test_db(db_hyg).close()
            (g_hyg / "c.vcf").write_text(_build_synthetic_vcf_text(["S_ZERO", "S_FLIP", "S_NCU", "S_GOOD"], [("L1", [("0/0", 20, 20, 0), ("1/1", 20, 0, 20), ("0/1", 20, 10, 10), ("0/1", 20, 10, 10)])]), encoding="utf-8")
            (g_hyg / "user_genetic_metadata.csv").write_text("genetic_sample_id,decimalLatitude,decimalLongitude,stateProvince,species_standardized\nS_ZERO,0.0,0.0,NC,Packera dubia\nS_FLIP,35.91,79.05,NC,Packera dubia\nS_NCU,35.9108,-79.0505,NC,Packera dubia\nS_GOOD,36.15,-81.65,NC,Packera dubia\n", encoding="utf-8")
            INGEST_MOD.run_genomic_ingestion(g_hyg, o_hyg, db_path=db_hyg, min_hq_reads=0)
            with open(o_hyg / "parsed_genomic_samples.csv", encoding="utf-8") as fh:
                sm_h = {r["genetic_sample_id"]: r for r in csv.DictReader(fh)}
            for bad in ("S_ZERO", "S_FLIP", "S_NCU"):
                self.assertEqual((sm_h[bad]["linkage_tier"], sm_h[bad]["decimalLatitude"]), ("G4_Ungeoreferenced_Tip", ""))
            self.assertEqual(sm_h["S_GOOD"]["linkage_tier"], "G3_Georeferenced_Unvouchered")

    def test_exsiccatae_primary_duplicate_linking_concept_propagation_and_case_insensitive_g1(self) -> None:
        vouchers = [
            {"catalogNumber": "DUKE001", "recordNumber": "4421", "recordedBy": "A. E. Radford", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "decimalLatitude": 35.80, "decimalLongitude": -79.05, "stateProvince": "North Carolina", "county": "Orange", "eventDate": "1968-05-14", "determiner_tier": "Tier_1_Gold", "type_status": "none", "image_path": "", "exsiccatae_key": "radford|4421|1968-05-14", "is_primary_duplicate": 0},
            {"catalogNumber": "US003", "recordNumber": "4421", "recordedBy": "Radford, A. E.", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "decimalLatitude": 35.80, "decimalLongitude": -79.05, "stateProvince": "North Carolina", "county": "Orange", "eventDate": "1968-05-14", "determiner_tier": "Tier_1_Gold", "type_status": "none", "image_path": "data/raw_vouchers/US003.webp", "exsiccatae_key": "radford|4421|1968-05-14", "is_primary_duplicate": 0},
            {"catalogNumber": "NCU002", "recordNumber": "4421", "recordedBy": "J. R. Radford", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "decimalLatitude": 35.80, "decimalLongitude": -79.05, "stateProvince": "North Carolina", "county": "Orange", "eventDate": "1968-05-14", "determiner_tier": "Tier_2_Silver", "type_status": "none", "image_path": "data/raw_vouchers/NCU002.webp", "exsiccatae_key": "radford|4421|1968-05-14", "is_primary_duplicate": 1},
        ]
        exs_idx = INGEST_MOD._build_exsiccatae_index(vouchers)
        parsed = {"population_id": "OHS1", "taxon_code": "DUB", "species_standardized": "Packera dubia"}
        self.assertEqual((INGEST_MOD._link_sample_to_voucher("PACDUBOHS1M", parsed, {"catalogNumber": "DUKE001"}, None, vouchers, exsiccatae_index=exs_idx)["catalogNumber"], INGEST_MOD._link_sample_to_voucher("PACDUBOHS1M", parsed, {"exsiccatae_key": "radford|4421|1968-05-14"}, None, vouchers, exsiccatae_index=None)["catalogNumber"], INGEST_MOD._link_sample_to_voucher("4421-M", parsed, None, None, vouchers, exsiccatae_index=exs_idx)["catalogNumber"]), ("NCU002", "NCU002", "NCU002"))

        v_ci = [{"catalogNumber": "NCu00470036 ", "species_standardized": "Packera aurea", "decimalLatitude": 35.085209, "decimalLongitude": -83.617856, "determiner_tier": "Tier_1_Gold", "type_status": "none", "image_path": "data/raw_vouchers/NCu00470036.webp", "is_primary_duplicate": 1}]
        r_ci = INGEST_MOD._link_sample_to_voucher("PACAURNCHSM", {"population_id": "NCHS", "taxon_code": "AUR", "species_standardized": "Packera aurea"}, {"catalogNumber": "NCU00470036", "linkage_tier": "G1_Direct_Voucher"}, None, v_ci)
        self.assertEqual((r_ci["linkage_tier"], r_ci["catalogNumber"].strip()), ("G1_Direct_Voucher", "NCu00470036"))

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, out_dir, db_path = tmp / "genomics", tmp / "parsed", tmp / "prop.sqlite"
            geno_dir.mkdir()
            meta_csv = tmp / "data" / "genomics" / "snpsaurus_nextrad" / "user_genetic_metadata.csv"
            meta_csv.parent.mkdir(parents=True)
            pd.DataFrame([
                {"genetic_sample_id": "PACAURNCHSM", "catalogNumber": "NCU00470036", "species_standardized": "Packera aurea", "linkage_tier": "G1_Direct_Voucher", "is_putative_novel_or_hybrid_query": "0"},
                {"genetic_sample_id": "PACAURFK1M", "catalogNumber": "NCU00470035", "species_standardized": NOVEL_SPECIES_LABEL, "linkage_tier": "G1_Direct_Voucher", "is_putative_novel_or_hybrid_query": "1", "nearest_reference_taxon_hint": "Packera aurea", "population_id": "FK1"},
            ]).to_csv(meta_csv, index=False)
            uq = load_user_query_vouchers(tmp)
            self.assertIn("NCU00470035", uq)
            self.assertNotIn("NCU00470036", uq)

            conn = open_cloned_test_db(db_path)
            try:
                conn.executemany(
                    "INSERT INTO vouchers (catalogNumber, recordNumber, recordedBy, scientificName, species_standardized, decimalLatitude, decimalLongitude, coordinateUncertainty, stateProvince, county, eventDate, determiner_tier, type_status, image_path, exsiccatae_key, is_primary_duplicate, is_centroid_or_inst_coord, coord_quarantine_reason, typified_basionym, verbatim_taxon_concept, concept_synonymy_status, identification_year, is_open_or_hybrid_concept) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);",
                    [("NCU_ISO_1", "77", "B. Fuller", "Senecio tomentosus", "Packera dubia", 35.40, -79.30, 1250.0, "NC", "Moore", "2024-05-01", "Tier_0_Type", "ISOTYPE", "data/raw_vouchers/NCU_ISO_1.webp", "fuller|77|2024-05-01", 1, 1, "county_centroid_match", "Senecio tomentosus", "Packera cf. dubia", "heterotypic_synonym", 2024, 1),
                     ("NCU_CLN_2", "78", "B. Fuller", "Packera schweinitziana", "Packera schweinitziana", 35.82, -82.91, 45.0, "NC", "Haywood", "2024-06-15", "Tier_1_Gold", "none", "data/raw_vouchers/NCU_CLN_2.webp", "fuller|78|2024-06-15", 1, 0, "", "Senecio robbinsii", "Packera schweinitziana", "accepted", 2024, 0)],
                )
                conn.commit()
                by_cat = {v["catalogNumber"]: v for v in INGEST_MOD._load_db_vouchers(conn)}
                self.assertEqual((by_cat["NCU_ISO_1"]["typified_basionym"], by_cat["NCU_ISO_1"]["concept_synonymy_status"], int(by_cat["NCU_ISO_1"]["is_open_or_hybrid_concept"]), int(by_cat["NCU_ISO_1"]["is_centroid_or_inst_coord"]), by_cat["NCU_ISO_1"]["coord_quarantine_reason"]), ("Senecio tomentosus", "heterotypic_synonym", 1, 1, "county_centroid_match"))
            finally:
                conn.close()

            (geno_dir / "prop.vcf").write_text(_build_synthetic_vcf_text(["S_ISO_1", "S_CLN_2"], [("L1", [("0/0", 20, 20, 0), ("1/1", 20, 0, 20)]), ("L2", [("0/1", 30, 15, 15), ("0/0", 20, 20, 0)])]), encoding="utf-8")
            (geno_dir / "user_genetic_metadata.csv").write_text("genetic_sample_id,catalogNumber,linkage_tier,genbank_accession,species_standardized\nS_ISO_1,NCU_ISO_1,G1_Exsiccatae_Isoduplicate,OQ998877,Packera dubia\nS_CLN_2,NCU_CLN_2,G1_Direct_Voucher,OQ998878,Packera schweinitziana\n", encoding="utf-8")
            self.assertEqual(INGEST_MOD.run_genomic_ingestion(geno_dir, out_dir, db_path=db_path, min_hq_reads=0)["status"], "ingested")
            with open(out_dir / "parsed_genomic_samples.csv", encoding="utf-8", newline="") as fh:
                r_iso = {r["genetic_sample_id"]: r for r in csv.DictReader(fh)}["S_ISO_1"]
            self.assertEqual((r_iso["linkage_tier"], r_iso["exsiccatae_key"], r_iso["genbank_accession"], r_iso["is_centroid_or_inst_coord"], r_iso["typified_basionym"], r_iso["concept_synonymy_status"], r_iso["is_open_or_hybrid_concept"]), ("G1_Exsiccatae_Isoduplicate", "fuller|77|2024-05-01", "OQ998877", "1", "Senecio tomentosus", "heterotypic_synonym", "1"))
            with sqlite3.connect(str(db_path)) as conn_c:
                self.assertEqual(conn_c.execute("PRAGMA user_version;").fetchone()[0], PLANTMATICS_SCHEMA_USER_VERSION)
                db_row = conn_c.execute("SELECT linkage_tier, exsiccatae_key, genbank_accession, coordinateUncertainty, is_centroid_or_inst_coord, coord_quarantine_reason, typified_basionym, concept_synonymy_status, is_open_or_hybrid_concept FROM genomic_samples WHERE genetic_sample_id = 'S_ISO_1';").fetchone()
                self.assertEqual((db_row[0], db_row[1], db_row[2], float(db_row[3]), db_row[4], db_row[5], db_row[6], db_row[7], db_row[8]), ("G1_Exsiccatae_Isoduplicate", "fuller|77|2024-05-01", "OQ998877", 1250.0, 1, "county_centroid_match", "Senecio tomentosus", "heterotypic_synonym", 1))


if __name__ == "__main__":
    unittest.main()
