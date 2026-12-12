#!/usr/bin/env python3
"""
Pure-Python Wave A tests for Step 06 off-target organellar/ITS/waxy skimming,
NCBI waxy & cytonuclear discordance, IUPAC 4-state + HKY85/TN93 substitution model
selection (+ASC & thread-safe CTMC), dual-allele multi-sample SVDquartets,
BPP MSCi UPGMA guide-tree export, coalescent introgression BF, single-individual
and bidirectional budding-aware gdi, and shared-site missingness parity.
"""

from __future__ import annotations

import csv
import gzip
import math
import os
import random
import sys
import tempfile
import time
import unittest
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple
from unittest import mock

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.genomics.coalescent import step06_bidirectional_gdi_utils as bgdi
from plantmatics.genomics.coalescent import step06_coalescent_alignment_utils as aln_mod
from plantmatics.genomics.coalescent import step06_coalescent_delimitation as coal_mod
from plantmatics.genomics.coalescent import step06_coalescent_models as mod_sel
from plantmatics.genomics.download import download_public_sequences as pub_dl
from plantmatics.genomics.download import organellar_cytonuclear_utils as ocu_mod
from plantmatics.genomics.download import skim_offtarget_organellar as skim_mod


def _build_r1_fastq_gz_bytes(reads: list[tuple[str, str]]) -> bytes:
    """Compress synthetic FASTQ reads into `.fastq.gz` bytes."""
    return gzip.compress("".join(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in reads).encode("utf-8"))


def _simulate_hky_alignment(
    n_sites: int = 600, kappa: float = 6.0, pi_vec: Tuple[float, float, float, float] = (0.38, 0.12, 0.12, 0.38), seed: int = 202611,
) -> Tuple[List[str], Dict[str, str]]:
    """Simulate 6 taxa along an ultrametric tree under exact reversible HKY85."""
    rng, pi, bases = np.random.default_rng(seed), np.asarray(pi_vec, dtype=np.float64), np.array(["A", "C", "G", "T"])
    q = np.zeros((4, 4), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            if i != j:
                q[i, j] = (kappa if (i, j) in {(0, 2), (2, 0), (1, 3), (3, 1)} else 1.0) * pi[j]
        q[i, i] = -float(np.sum(q[i, :]))
    q /= max(1e-12, -float(np.sum(pi * np.diag(q))))
    sq_pi, inv_sq = np.sqrt(pi), 1.0 / np.sqrt(pi)
    evals, evecs = np.linalg.eigh((sq_pi[:, None] * q) * inv_sq[None, :])

    def _step(states: np.ndarray, t: float) -> np.ndarray:
        p = np.clip((inv_sq[:, None] * evecs) @ (np.exp(evals * t)[:, None] * evecs.T) * sq_pi[None, :], 0.0, None)
        cdf, u, out = np.cumsum(p / np.sum(p, axis=1, keepdims=True), axis=1), rng.random(states.shape[0]), np.empty_like(states)
        for b in range(4):
            m = states == b
            if np.any(m):
                out[m] = np.searchsorted(cdf[b], u[m], side="right").clip(0, 3)
        return out

    root = rng.choice(4, size=n_sites, p=pi)
    nl, np_ = _step(root, 0.05), _step(root, 0.05)
    nl1, nl2 = _step(nl, 0.05), _step(nl, 0.05)
    tips = {"T1": _step(nl1, 0.04), "T2": _step(nl1, 0.04), "T3": _step(nl2, 0.04), "T4": _step(nl2, 0.04), "T5": _step(np_, 0.09), "T6": _step(np_, 0.09)}
    sids = ["T1", "T2", "T3", "T4", "T5", "T6"]
    return sids, {sid: "".join(bases[tips[sid]]) for sid in sids}


class TestStep06OrganellarCoalescent(unittest.TestCase):
    """Pure-Python Step 06 tests for organellar skimming, substitution models, SVDquartets, BPP, and gdi."""

    def test_offtarget_organellar_skim_and_coalescent_delimitation(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, raw_dir, out_dir = tmp / "genomics", tmp / "raw_reads", tmp / "coalescent_out"
            geno_dir.mkdir(); raw_dir.mkdir()

            rbcl_seed, its_seed = skim_mod._SEED_PLASTID_ANCHORS["Packera_rbcL_core"], skim_mod._SEED_ITS_ANCHORS["Packera_ITS_58S_core"]
            rbcl_hap1 = rbcl_seed[:120] + ("A" if rbcl_seed[120] != "A" else "G") + rbcl_seed[121:]
            its_tom = its_seed[:100] + ("C" if its_seed[100] != "C" else "T") + its_seed[101:]
            zip_path = raw_dir / "run_5563_fastqs.zip"
            with zipfile.ZipFile(zip_path, "w") as zf:
                for sid, p_seq, i_seq in (("PACSCHNCB1M", rbcl_hap1, its_seed), ("PACSCHNCB2M", rbcl_hap1, its_seed), ("PACTOMSCG1M", rbcl_hap1, its_tom)):
                    zf.writestr(f"fastqs/{sid}_R1.fastq.gz", _build_r1_fastq_gz_bytes([(f"{sid}_p_{j}", p_seq) for j in range(5)] + [(f"{sid}_i_{j}", i_seq) for j in range(5)]))

            self.assertEqual(skim_mod.run_offtarget_organellar_skim(fastq_source=zip_path, genomics_dir=geno_dir)["status"], "skimmed")
            self.assertEqual([p.name for p in geno_dir.iterdir() if p.is_dir()], ["public_organellar_and_loci"])
            org_dir = geno_dir / "public_organellar_and_loci"
            for fn in ("skimmed_plastid_consensus.fasta", "skimmed_its_consensus.fasta", "cytonuclear_discordance.csv"):
                self.assertTrue((org_dir / fn).is_file())
            with open(org_dir / "cytonuclear_discordance.csv", encoding="utf-8", newline="") as fh:
                cyto_rows = {row["genetic_sample_id"]: row for row in csv.DictReader(fh)}
            self.assertEqual((cyto_rows["PACTOMSCG1M"]["cytonuclear_discordant"], cyto_rows["PACSCHNCB1M"]["cytonuclear_discordant"]), ("1", "0"))

            rng = np.random.default_rng(7)
            anc = rng.choice(np.array(list("ACGT")), size=732)
            seq_b_base = anc.copy()
            for idx in range(0, 732, 14):
                seq_b_base[idx] = "G" if anc[idx] != "G" else "T"

            def _mutate(seq_arr: np.ndarray, n_mut: int, seed_off: int) -> str:
                arr = seq_arr.copy()
                if n_mut > 0:
                    for p in np.random.default_rng(100 + seed_off).choice(len(arr), size=n_mut, replace=False):
                        arr[p] = "C" if arr[p] != "C" else "A"
                return "".join(arr.tolist())

            phy_records = [
                ("PACTOMSCG1M", _mutate(anc, 1, 1)), ("PACTOMSCG1P", _mutate(anc, 1, 2)), ("PACTOMVAL2M", _mutate(anc, 2, 3)),
                ("PACSCHNCB1M", _mutate(seq_b_base, 1, 4)), ("PACSCHNCB1P", _mutate(seq_b_base, 1, 5)), ("PACSCHVT2M", _mutate(seq_b_base, 1, 8)),
                ("PACANOOHS1M", _mutate(anc, 0, 6)), ("PACANOOHS2M", _mutate(anc, 1, 7)),
            ]
            (geno_dir / "snpsaurus_nextrad").mkdir(parents=True, exist_ok=True)
            (geno_dir / "snpsaurus_nextrad" / "packera_invariant.phylip").write_text("\n".join([f" {len(phy_records)} {len(phy_records[0][1])}"] + [f"{nm:<16}{sq}" for nm, sq in phy_records]) + "\n", encoding="utf-8")
            parsed_csv = tmp / "parsed_samples.csv"
            with open(parsed_csv, "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh); wr.writerow(["genetic_sample_id", "species_standardized", "replicate_pair_id", "geno_quality_pass"])
                for nm, _ in phy_records:
                    wr.writerow([nm, "Packera dubia" if nm.startswith("PACTOM") else ("Packera schweinitziana" if nm.startswith("PACSCH") else "Packera anonyma"), nm[:-1], "1"])

            coal_res = coal_mod.run_coalescent_delimitation(genomics_dir=geno_dir, out_dir=out_dir, parsed_samples_csv=parsed_csv, block_len=122, n_boot=25)
            self.assertEqual(coal_res["status"], "completed_alignment")
            for req in ("svdquartets_support.csv", "bpp_msci_loci.phy", "bpp_msci.ctl", "bpp_imap.txt", "coalescent_gdi_delimitation.csv", "coalescent_gdi_samples.csv"):
                self.assertTrue((out_dir / req).is_file())
            with open(out_dir / "coalescent_gdi_delimitation.csv", encoding="utf-8", newline="") as fh:
                gdi_map = {row["taxon"]: row for row in csv.DictReader(fh)}
            self.assertGreater(float(gdi_map["Packera schweinitziana"]["coalescent_gdi"]), 0.70)
            self.assertLess(float(gdi_map["Packera anonyma"]["coalescent_gdi"]), 0.25)

    def test_skim_public_refs_waxy_ets_filter_stride1_and_cytonuclear_discordance(self) -> None:
        self.assertIsNone(pub_dl._classify_ncbi_record(">JX1 Packera aurea nuclear genomic contig", "ACGT" * 40)[0])
        self.assertEqual(pub_dl._classify_ncbi_record(">JX2 Packera aurea granule-bound starch synthase (GBSSI) gene", "ACGT" * 40)[0], "waxy")
        d_rows = ocu_mod._detect_cytonuclear_discordance(
            {"PACAURFK1M": "C1", "PACSERNCS1M": "C2"}, {"PACAURFK1M": "I1", "PACSERNCS1M": "I2"},
            public_plastome_matches={"PACAURFK1M": "Packera dubia", "PACSERNCS1M": "Packera aurea"},
            public_its_matches={"PACAURFK1M": "Packera dubia", "PACSERNCS1M": "Packera serpenticola"},
            waxy_lineage_matches={"PACAURFK1M": "Packera dubia", "PACSERNCS1M": "Packera serpenticola"},
            plastome_match_metrics={"PACAURFK1M": (0.95, 120), "PACSERNCS1M": (0.95, 120)},
            nuclear_taxon_map={"PACAURFK1M": "Packera dubia"},
        )
        by_id = {r["genetic_sample_id"]: r for r in d_rows}
        self.assertEqual((by_id["PACAURFK1M"]["nuclear_taxon"], by_id["PACAURFK1M"]["cytonuclear_discordant"], by_id["PACSERNCS1M"]["cytonuclear_discordant"]), ("Packera dubia", 0, 1))

        def _seq(seed_int: int, length: int = 140) -> str:
            return "".join(np.random.default_rng(seed_int).choice(list("ACGT"), size=length).tolist())

        cp_ser, cp_aur, its_ser, its_aur, waxy_ser, waxy_aur = (_seq(202601 + i) for i in range(6))
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, raw_dir, org_dir = tmp / "genomics", tmp / "raw_reads", tmp / "genomics" / "public_organellar_and_loci"
            org_dir.mkdir(parents=True); raw_dir.mkdir()
            (org_dir / "public_packera_18complete_plastomes.fasta").write_text(f">MK_CP_SER Packera serpenticola\n{cp_ser}\n>MK_CP_AUR Packera aurea\n{cp_aur}\n", encoding="utf-8")
            (org_dir / "public_packera_its_ets.fasta").write_text(f">MT_ITS_SER Packera serpenticola\n{its_ser}\n>MT_ITS_AUR Packera aurea\n{its_aur}\n", encoding="utf-8")
            (org_dir / "public_packera_waxy_nuclear.fasta").write_text(f">JX_WAXY_SER Packera serpenticola\n{waxy_ser}\n>JX_WAXY_AUR Packera aurea\n{waxy_aur}\n", encoding="utf-8")
            self.assertEqual(skim_mod._infer_sample_from_fq_name("EhieraciifoliusEREHIENCS1M_S76.F.fq.gz"), "EREHIENCS1M")
            zip_path = raw_dir / "run_5563_public_skim.zip"
            with zipfile.ZipFile(zip_path, "w") as zf:
                for fq_name, p_s, i_s, w_s in (("fastqs/PACSERNCS1M_R1.fastq.gz", cp_ser, its_ser, waxy_ser), ("fastqs/PaureaPACAURFK1M_S2.F.fq.gz", cp_aur, its_aur, waxy_aur)):
                    sid = fq_name.split("/")[-1].split("_")[0].replace("Paurea", "")
                    zf.writestr(fq_name, _build_r1_fastq_gz_bytes([(f"{sid}_cp_{j}", p_s) for j in range(4)] + [(f"{sid}_its_{j}", i_s) for j in range(4)] + [(f"{sid}_waxy_{j}", w_s) for j in range(4)]))
            self.assertEqual(skim_mod.run_offtarget_organellar_skim(fastq_source=zip_path, genomics_dir=geno_dir)["status"], "skimmed")
            for out_fa in ("skimmed_plastid_consensus.fasta", "skimmed_its_consensus.fasta", "skimmed_waxy_consensus.fasta"):
                txt = (org_dir / out_fa).read_text(encoding="utf-8")
                self.assertIn(">PACSERNCS1M|", txt); self.assertIn(">PACAURFK1M|", txt)
            with open(org_dir / "cytonuclear_discordance.csv", encoding="utf-8", newline="") as fh:
                cyto_rows = {row["genetic_sample_id"]: row for row in csv.DictReader(fh)}
            for sid, sp in (("PACSERNCS1M", "Packera serpenticola"), ("PACAURFK1M", "Packera aurea")):
                self.assertEqual((cyto_rows[sid]["public_plastome_match"], cyto_rows[sid]["public_its_match"], cyto_rows[sid]["waxy_lineage_match"]), (sp, sp, sp))

        rng = random.Random(42)
        its_body = "".join(rng.choice("ACGT") for _ in range(450))
        its_query = its_body[:260] + "".join(rng.choice("ACGT") for _ in range(40)) + its_body[300:]
        self.assertEqual(ocu_mod._match_best_public_lineage(its_query, {"GU818219.1 Packera porteri external transcribed spacer, partial sequence": its_query, "MK123456.1 Packera hartiana internal transcribed spacer 1, 5.8S, internal transcribed spacer 2": its_body}), "Packera hartiana")
        plastome = "".join(rng.choice("ACGT") for _ in range(130000))
        cp_refs = {"NC_099999.1 Packera subnuda complete chloroplast genome": plastome, "KX000001.1 Packera porteri psbA-trnH intergenic spacer": "".join(rng.choice("ACGT") for _ in range(3000))}
        kcache: dict = {}
        self.assertEqual(ocu_mod._match_best_public_lineage(plastome[20000:26000], cp_refs, _kcache=kcache), "Packera subnuda")
        self.assertEqual(ocu_mod._match_best_public_lineage(plastome[20001:26001], cp_refs, _kcache=kcache), "Packera subnuda")

    def test_substitution_model_bic_asc_iupac_thread_safety_and_bpp_guide_tree(self) -> None:
        sids4, inv_tail, het_col, hom_col = ["S1", "S2", "S3", "S4"], "ACGT" * 10, "RYMKSW" * 3 + "RY", "ACAGCACAGCACAGCACAGC"
        seqs_het = {"S1": hom_col + inv_tail, "S2": hom_col + inv_tail, "S3": hom_col + inv_tail, "S4": het_col + inv_tail}
        seqs_snp = {"S1": "ACAGCA" * 10, "S2": "ACAGCA" * 10, "S3": "ACAGCA" * 10, "S4": "RYMKSW" * 10}
        seqs_inv = {s: hom_col + inv_tail for s in sids4}
        sids6, full_seqs = _simulate_hky_alignment(n_sites=600, kappa=6.0, seed=202611)
        mat6 = np.array([list(full_seqs[sid]) for sid in sids6])
        var_cols = [j for j in range(mat6.shape[1]) if len(set(mat6[:, j])) > 1]
        self.assertGreaterEqual(len(var_cols), 120)
        snp_seqs6 = {sid: "".join(mat6[i, var_cols]) for i, sid in enumerate(sids6)}

        with mock.patch.dict(os.environ, {"PLANTMATICS_SKIP_IQTREE2": "1", "PLANTMATICS_MAX_WORKERS": "4"}):
            res_het = mod_sel.select_nucleotide_substitution_model(seqs_het, sids4, alignment_name="het_iupac.phy")
            res_snp = mod_sel.select_nucleotide_substitution_model(seqs_snp, sids4, alignment_name="snp_iupac.phy")
            res_inv = mod_sel.select_nucleotide_substitution_model(seqs_inv, sids4, alignment_name="inv_iupac.phy")
            res_full = mod_sel.select_nucleotide_substitution_model(full_seqs, sids6, alignment_name="full_test.phylip")
            res_snp6 = mod_sel.select_nucleotide_substitution_model(snp_seqs6, sids6, alignment_name="snp_test.phylip")

            rng_ct = np.random.default_rng(42)
            seqs_1k5 = {f"S{i}": "".join(rng_ct.choice(np.array(list("ACGT")), size=1500)) for i in range(6)}
            t0 = time.monotonic()
            with ThreadPoolExecutor(max_workers=2) as pool:
                outs = [f.result() for f in [pool.submit(mod_sel.select_nucleotide_substitution_model, seqs_1k5, list(seqs_1k5), f"t{i}.fa") for i in range(2)]]
            self.assertLess(time.monotonic() - t0, 15.0)
            for out in outs:
                self.assertEqual(out["n_sites"], 1500)

        self.assertEqual((int(res_het["n_var_sites"]), int(res_snp["n_var_sites"])), (20, 60))
        self.assertTrue(bool(res_snp["asc_applied"]) and "+ASC" in str(res_snp["best_model"]) and any(bool(r.get("has_gamma")) for r in res_snp["table_rows"]))
        self.assertNotAlmostEqual(float(next(r["logL"] for r in res_het["table_rows"] if r["model_name"] == "JC69")), float(next(r["logL"] for r in res_inv["table_rows"] if r["model_name"] == "JC69")), places=2)
        self.assertIn(res_full["base_model"], ("HKY85", "TN93"))
        self.assertNotIn(res_full["best_model"], ("JC69", "F81"))
        self.assertFalse(bool(res_full["asc_applied"]))
        self.assertGreater(float(res_full["ti_tv_kappa"]), 2.0)
        self.assertTrue(res_snp6["base_model"] in ("HKY85", "TN93") and bool(res_snp6["asc_applied"]) and "+ASC" in str(res_snp6["best_model"]))

        with tempfile.TemporaryDirectory(prefix="t_bpp_ctl_") as td:
            tp = Path(td)
            _, ctl2 = aln_mod.export_bpp_msci_files(["S1", "S2", "S3", "S4"], ["PopA", "PopA", "PopB", "PopB"], ["ACGTACGTACGT", "ACGTACGTACGA", "TGCATGCATGCA", "TGCATGCATGCG"], [(0, 12)], tp, ploidy_by_taxon={"PopA": 2, "PopB": 4})
            txt2 = ctl2.read_text(encoding="utf-8")
            self.assertIn("species&tree = 2 PopA PopB", txt2); self.assertIn("(PopA,PopB);", txt2)
            _, ctl4 = aln_mod.export_bpp_msci_files(["S1", "S2", "S3", "S4"], ["PopA", "PopB", "PopC", "PopD"], ["AAAAAAAAAAAA", "TTTTTTTTTTTT", "AAAAAAAAAAAAC"[:12], "TTTTTTTTTTTTG"[:12]], [(0, 12)], tp / "bpp4")
            txt4 = ctl4.read_text(encoding="utf-8")
            self.assertTrue("(PopA,PopC)" in txt4 or "(PopC,PopA)" in txt4)
            self.assertTrue("(PopB,PopD)" in txt4 or "(PopD,PopB)" in txt4)

    def test_svdquartets_introgression_bf_replicate_collapse_and_dosage_gdi(self) -> None:
        rng_sv = np.random.default_rng(202611)
        def _sim_quartet(n_sites: int, pairs: Tuple[Tuple[int, int], Tuple[int, int]]) -> np.ndarray:
            def _mut(arr: np.ndarray, p: float) -> np.ndarray:
                return np.where(rng_sv.random(arr.size) < p, (arr + rng_sv.integers(1, 4, size=arr.size, dtype=np.int8)) % 4, arr).astype(np.int8)
            root = rng_sv.integers(0, 4, size=n_sites, dtype=np.int8)
            ca, cb, out = _mut(root, 0.35), _mut(root, 0.35), np.zeros((4, n_sites), dtype=np.int8)
            for ti in pairs[0]:
                out[ti] = _mut(ca, 0.15)
            for ti in pairs[1]:
                out[ti] = _mut(cb, 0.15)
            return out

        tx8 = ["T1", "T1", "T2", "T2", "T3", "T3", "T4", "T4"]
        id8 = [f"{t}_{k}" for t in ("T1", "T2", "T3", "T4") for k in ("a", "b")]
        sv_dual = aln_mod.compute_svdquartets_support(np.zeros((8, 400), dtype=np.int8), np.repeat(_sim_quartet(400, ((0, 1), (2, 3))), 2, axis=0), tx8, id8, n_boot=25, seed=202611)
        self.assertEqual(sv_dual.loc[0, "best_split"], "T1,T2|T3,T4")
        self.assertLess(float(sv_dual.loc[0, "svd_score_best"]), float(sv_dual.loc[0, "svd_score_second"]))
        a1_ms, tr13 = np.zeros((8, 400), dtype=np.int8), _sim_quartet(400, ((0, 2), (1, 3)))
        for t_i in range(4):
            a1_ms[2 * t_i + 1, :380], a1_ms[2 * t_i + 1, 380:] = tr13[t_i, :380], -1
        sv_ms = aln_mod.compute_svdquartets_support(a1_ms, a1_ms.copy(), tx8, id8, n_boot=25, seed=202611)
        self.assertEqual(sv_ms.loc[0, "best_split"], "T1,T3|T2,T4")
        self.assertLess(float(sv_ms.loc[0, "svd_score_best"]), float(sv_ms.loc[0, "svd_score_second"]))

        # Coalescent introgression Bayes factor: pure ILS vs bimodal secondary contact
        rng_bf = np.random.default_rng(202611)
        call_v = np.full(80, 200.0, dtype=np.float64)
        res_ils = mod_sel.compute_coalescent_introgression_bf(rng_bf.poisson(200.0 * rng_bf.exponential(0.015, 80)).astype(np.float64) / 200.0, call_v, bpp_out_path=None)
        self.assertIn(res_ils["bf_method"], ("bic_coalescent_mixture", "gauss_laguerre_bic"))
        self.assertTrue(float(res_ils["bf_10"]) < 1.0 and math.isfinite(float(res_ils["bic_m0"])))
        tau_v = np.concatenate([np.full(24, 0.001), np.full(56, 0.070)])
        res_sec = mod_sel.compute_coalescent_introgression_bf(rng_bf.poisson(200.0 * (tau_v + rng_bf.exponential(0.005, 80))).astype(np.float64) / 200.0, call_v, bpp_out_path=None)
        self.assertTrue(float(res_sec["bf_10"]) > 3.0 and float(res_sec["tau_introgr"]) < float(res_sec["tau_sp"]) and float(res_sec["w_introgr"]) > 0.05)

        # Technical replicate collapsing + multi-block dosage gdi + circularity guard + external demes
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            geno_dir, phy_dir, out_dir = root / "genomics", root / "genomics" / "snpsaurus_nextrad", root / "out"
            phy_dir.mkdir(parents=True); out_dir.mkdir()
            seq_dub, seq_ano = "ACGT" * 24, "TGCA" * 24
            (phy_dir / "packera_invariant.phylip").write_text("\n".join(["6 96", f"TEST_TOMSC1M {'NNNN' + seq_dub[4:]}", f"TEST_TOMSC1P {seq_dub}", f"TEST_TOMGA1M {seq_dub}", f"TEST_ANOJE1M {seq_ano}", f"TEST_ANOJE1P {seq_ano}", f"TEST_ANONC1M {seq_ano}"]) + "\n", encoding="utf-8")
            parsed_csv = out_dir / "parsed_samples.csv"
            pd.DataFrame([
                {"genetic_sample_id": "TEST_TOMSC1M", "species_standardized": "Packera dubia", "replicate_pair_id": "REP_TOM_SC1", "hq_reads": 150000, "missing_genotype_rate": 0.15, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
                {"genetic_sample_id": "TEST_TOMSC1P", "species_standardized": "Packera dubia", "replicate_pair_id": "REP_TOM_SC1", "hq_reads": 300000, "missing_genotype_rate": 0.05, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
                {"genetic_sample_id": "TEST_TOMGA1M", "species_standardized": "Packera dubia", "replicate_pair_id": "REP_TOM_GA1", "hq_reads": 220000, "missing_genotype_rate": 0.08, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
                {"genetic_sample_id": "TEST_ANOJE1M", "species_standardized": "Packera anonyma", "replicate_pair_id": "REP_ANO_JE1", "hq_reads": 180000, "missing_genotype_rate": 0.10, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
                {"genetic_sample_id": "TEST_ANOJE1P", "species_standardized": "Packera anonyma", "replicate_pair_id": "REP_ANO_JE1", "hq_reads": 250000, "missing_genotype_rate": 0.06, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
                {"genetic_sample_id": "TEST_ANONC1M", "species_standardized": "Packera anonyma", "replicate_pair_id": "REP_ANO_NC1", "hq_reads": 240000, "missing_genotype_rate": 0.07, "geno_quality_pass": 1, "is_putative_novel_or_hybrid_query": 0},
            ]).to_csv(parsed_csv, index=False)
            res_r = coal_mod.run_coalescent_delimitation(genomics_dir=geno_dir, out_dir=out_dir, parsed_samples_csv=parsed_csv, block_len=24, n_boot=10)
            self.assertEqual((res_r["status"], res_r["n_samples"]), ("completed_alignment", 4))
            samp_df = pd.read_csv(out_dir / "coalescent_gdi_samples.csv").set_index("genetic_sample_id")
            self.assertAlmostEqual(float(samp_df.loc["TEST_TOMSC1M", "coalescent_gdi"]), float(samp_df.loc["TEST_TOMSC1P", "coalescent_gdi"]), places=6)

            geno_e, out_d = root / "geno_empty", root / "dos_out"
            geno_e.mkdir(); out_d.mkdir()
            dos_tsv, p_csv = root / "dosage.tsv", root / "parsed.csv"
            rng_d, n_loc = np.random.default_rng(202611), 120
            mat = np.zeros((6, n_loc), dtype=np.float64)
            mat[:3, :60], mat[3:, :60], mat[:, 60:] = rng_d.choice([0.0, 0.0, 0.5], (3, 60)), rng_d.choice([1.0, 1.0, 0.5], (3, 60)), rng_d.choice([0.0, 0.5, 1.0], (6, 60))
            s6 = ["PACTOM1M", "PACTOM2M", "PACTOM3M", "PACSCH1M", "PACSCH2M", "PACSCH3M"]
            pd.DataFrame(mat, columns=[f"L{i}" for i in range(n_loc)]).assign(genetic_sample_id=s6)[["genetic_sample_id", *[f"L{i}" for i in range(n_loc)]]].to_csv(dos_tsv, sep="\t", index=False)
            pd.DataFrame([{"genetic_sample_id": s, "species_standardized": "Packera dubia" if s.startswith("PACTOM") else "Packera schweinitziana", "replicate_pair_id": s[:-1], "geno_quality_pass": 1} for s in s6]).to_csv(p_csv, index=False)
            self.assertEqual(coal_mod.run_coalescent_delimitation(genomics_dir=geno_e, out_dir=out_d, parsed_samples_csv=p_csv, dosage_tsv=dos_tsv, n_boot=25)["status"], "completed_dosage_fallback")
            gdi_df, adeq_df = pd.read_csv(out_d / "coalescent_gdi_delimitation.csv"), pd.read_csv(out_d / "coalescent_model_adequacy.csv")
            self.assertTrue(int(gdi_df["n_loci_blocks"].min()) >= 4 and any(float(r["gdi_ci_high"]) > float(r["gdi_ci_low"]) for _, r in gdi_df.iterrows()) and all(str(m) == "bic_coalescent_mixture" for m in adeq_df["bf_method"]))

            out_intra, cl_csv, s6_i = root / "dos_intra", root / "clusters.csv", ["PACTOM1M", "PACTOM2M", "PACTOM3M", "PACTOM4M", "PACSCH1M", "PACSCH2M"]
            out_intra.mkdir()
            mat_i = np.vstack([rng_d.choice([0.0, 0.0, 0.0, 0.5], (2, n_loc)), rng_d.choice([1.0, 1.0, 1.0, 0.5], (2, n_loc)), rng_d.choice([0.0, 1.0], (2, n_loc))])
            pd.DataFrame(mat_i, columns=[f"L{i}" for i in range(n_loc)]).assign(genetic_sample_id=s6_i)[["genetic_sample_id", *[f"L{i}" for i in range(n_loc)]]].to_csv(dos_tsv, sep="\t", index=False)
            pd.DataFrame([{"genetic_sample_id": s, "species_standardized": "Packera dubia" if s.startswith("PACTOM") else "Packera schweinitziana", "replicate_pair_id": s, "geno_quality_pass": 1} for s in s6_i]).to_csv(p_csv, index=False)
            pd.DataFrame([{"genetic_sample_id": s, "genetic_cluster": ("Geno_Cluster_1" if s in {"PACTOM1M", "PACTOM2M"} else ("Geno_Cluster_2" if s in {"PACTOM3M", "PACTOM4M"} else "Polarizing_Sister"))} for s in s6_i]).to_csv(cl_csv, index=False)
            coal_mod.run_coalescent_delimitation(genomics_dir=geno_e, out_dir=out_intra, parsed_samples_csv=p_csv, dosage_tsv=dos_tsv, focal_taxon="Packera dubia", intraspecific_mode=True, cluster_csv=cl_csv, n_boot=25)
            gdi_in = pd.read_csv(out_intra / "coalescent_gdi_delimitation.csv").set_index("taxon")
            self.assertEqual((str(gdi_in.loc["Geno_Cluster_1", "gdi_classification"]), str(gdi_in.loc["Geno_Cluster_2", "gdi_classification"])), ("Undetermined_Circular_Unsupervised_Cluster", "Undetermined_Circular_Unsupervised_Cluster"))
            self.assertTrue(pd.isna(gdi_in.loc["Geno_Cluster_2", "coalescent_gdi"]))

            out_ext, ext_csv, ext_dos = root / "dos_ext", root / "ext_demes.csv", root / "ext_dos.tsv"
            out_ext.mkdir()
            mat_ext = np.vstack([rng_d.choice([0.0, 0.0, 0.0, 0.5], (2, n_loc)), rng_d.choice([1.0, 1.0, 1.0, 0.5], (2, n_loc)), np.tile(np.array([0.0, 1.0] * (n_loc // 2)), (2, 1))])
            pd.DataFrame(mat_ext, columns=[f"L{i}" for i in range(n_loc)]).assign(genetic_sample_id=s6_i)[["genetic_sample_id", *[f"L{i}" for i in range(n_loc)]]].to_csv(ext_dos, sep="\t", index=False)
            pd.DataFrame([{"genetic_sample_id": s, "genetic_cluster": ("Granitic_Outcrop" if s in {"PACTOM1M", "PACTOM2M"} else ("Coastal_Plain" if s in {"PACTOM3M", "PACTOM4M"} else "Polarizing_Sister"))} for s in s6_i]).to_csv(ext_csv, index=False)
            coal_mod.run_coalescent_delimitation(genomics_dir=geno_e, out_dir=out_ext, parsed_samples_csv=p_csv, dosage_tsv=ext_dos, focal_taxon="Packera dubia", intraspecific_mode=True, cluster_csv=ext_csv, n_boot=25)
            samp_ext = pd.read_csv(out_ext / "coalescent_gdi_samples.csv").set_index("genetic_sample_id")
            self.assertEqual((samp_ext.loc["PACTOM1M", "lineage_taxon"], samp_ext.loc["PACTOM3M", "lineage_taxon"]), ("Granitic_Outcrop", "Coastal_Plain"))
            self.assertGreater(float(samp_ext.loc["PACTOM3M", "coalescent_gdi"]), 0.50)

    def test_bidirectional_gdi_single_individual_homeolog_masking_and_shared_site_parity(self) -> None:
        r_bn = bgdi.compute_bidirectional_gdi(d_xy=0.010, theta_a=0.001, theta_b=0.010)
        self.assertEqual((r_bn["tau_net"], r_bn["gdi_min"], bgdi.classify_budding_aware_gdi(r_bn["gdi_taxon"], r_bn["gdi_sister"], r_bn["theta_ratio_min"])), (0.0, 0.0, "Single_Lineage_Oversplit"))
        r_bud = bgdi.compute_bidirectional_gdi(d_xy=0.013, theta_a=0.001, theta_b=0.010)
        self.assertTrue(r_bud["gdi_taxon"] >= 0.70 and r_bud["gdi_sister"] < 0.30)
        self.assertEqual(bgdi.classify_budding_aware_gdi(r_bud["gdi_taxon"], r_bud["gdi_sister"], r_bud["theta_ratio_min"]), "Budding_or_Bottleneck_Isolate")
        r_sym = bgdi.compute_bidirectional_gdi(d_xy=0.030, theta_a=0.010, theta_b=0.010)
        self.assertTrue(r_sym["gdi_min"] >= 0.50 and bgdi.classify_budding_aware_gdi(r_sym["gdi_taxon"], r_sym["gdi_sister"], r_sym["theta_ratio_min"]) == "Distinct_Coalescent_Lineage")
        self.assertEqual(bgdi.classify_budding_aware_gdi(0.9, 0.9, 1.0, is_circular_cluster=True), "Undetermined_Circular_Unsupervised_Cluster")
        self.assertEqual(bgdi.classify_budding_aware_gdi(0.9, 0.9, 1.0, is_unphased_polyploid=True), "Undetermined_Unphased_Polyploid")

        # Helper to build dosage block summaries
        def _blocks(m_in: np.ndarray) -> tuple:
            bcs = list(np.array_split(np.arange(m_in.shape[1]), 8))
            n_b, n_s = len(bcs), m_in.shape[0]
            db, cb, wh, wc = np.zeros((n_b, n_s, n_s)), np.zeros((n_b, n_s, n_s)), np.zeros((n_b, n_s)), np.zeros((n_b, n_s))
            for bi, cols in enumerate(bcs):
                sub = m_in[:, cols]; ok = np.isfinite(sub); ok_f = ok.astype(np.float64)
                xs, omx = np.where(ok, sub, 0.0), np.where(ok, 1.0 - sub, 0.0)
                cb[bi], db[bi] = (ok_f @ ok_f.T) * 50.0, xs @ omx.T + omx @ xs.T
                wc[bi], wh[bi] = np.sum(ok_f, axis=1) * 50.0, np.sum(2.0 * xs * omx, axis=1)
            return db, cb, wh, wc, {"mode": "dosage", "mat": m_in, "ok_all": np.isfinite(m_in), "blk_cols": bcs, "site_scale": 50.0}

        # Single-individual Undetermined + fixed 0.5 homeolog masking
        m_hom = np.zeros((5, 80), dtype=np.float64); m_hom[:, :40] = 0.5; m_hom[3:5, 40:] = 1.0
        db, cb, wh, wc, sh_h = _blocks(m_hom)
        g_hom, _ = coal_mod.compute_coalescent_gdi_delimitation(["SER1", "B1", "B2", "C1", "C2"], ["Packera serpenticola", "Packera B", "Packera B", "Packera C", "Packera C"], db, cb, wh, wc, n_boot=25, shared_ctx=sh_h)
        by_tx = g_hom.set_index("taxon")
        self.assertEqual(by_tx.loc["Packera serpenticola", "gdi_classification"], "Undetermined_Single_Individual")
        self.assertTrue(math.isnan(float(by_tx.loc["Packera serpenticola", "coalescent_gdi"])) and float(by_tx.loc["Packera C", "dosage_amova_phi_st"]) > 0.80 and float(by_tx.loc["Packera C", "coalescent_gdi"]) > 0.70)

        # Shared-site missingness bias elimination
        m_mis = np.zeros((3, 80), dtype=np.float64); m_mis[:, 40:] = 0.5; m_mis[0, :40] = np.nan
        db2, cb2, wh2, wc2, sh_m = _blocks(m_mis)
        b_df, _ = coal_mod.compute_coalescent_gdi_delimitation(["A0", "B0", "B1"], ["Deme_A", "Deme_B", "Deme_B"], db2, cb2, wh2, wc2, n_boot=25, min_bio_samples=1)
        a_df, _ = coal_mod.compute_coalescent_gdi_delimitation(["A0", "B0", "B1"], ["Deme_A", "Deme_B", "Deme_B"], db2, cb2, wh2, wc2, n_boot=25, shared_ctx=sh_m, min_bio_samples=1)
        rb, ra = b_df[b_df["taxon"] == "Deme_A"].iloc[0], a_df[a_df["taxon"] == "Deme_A"].iloc[0]
        self.assertGreater(float(rb["theta_lineage"]), 1.5 * float(rb["theta_sister"]))
        self.assertEqual((float(rb["coalescent_gdi"]), float(ra["coalescent_gdi"])), (0.0, 0.0))
        self.assertAlmostEqual(float(ra["theta_lineage"]), float(ra["theta_sister"]), places=6)

        import os
        from unittest import mock
        from plantmatics.genomics.ingest.step06_star_msa_parallel_utils import align_star_msa_pairs
        ref_s = "ACGTACGTACGTACGTACGTACGTACGTACGT"
        seqs_s = [ref_s, ref_s[:16] + "TT" + ref_s[18:], ref_s[:8] + ref_s[10:], "A" + ref_s[:-1], ref_s[:12] + "GG" + ref_s[14:], ref_s[2:] + "CC"]
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1"}):
            al1 = align_star_msa_pairs(ref_s, seqs_s, 0)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4"}):
            al4 = align_star_msa_pairs(ref_s, seqs_s, 0)
        self.assertEqual(al1, al4)

    def test_dual_stream_contig_split_oof_gdi_and_stream_a_hypotheses(self) -> None:
        import os
        from unittest import mock
        from plantmatics.genomics.coalescent.step06_contig_split_gdi import compute_contig_split_oof_gdi

        rng = np.random.default_rng(202612)
        sids = [f"PACTOM{i}M" for i in range(1, 7)] + ["PACSCH1M", "PACSCH2M"]
        taxa = ["Packera dubia"] * 6 + ["Packera schweinitziana"] * 2
        cmap = {f"PACTOM{i}M": ("Geno_Cluster_1" if i <= 3 else "Geno_Cluster_2") for i in range(1, 7)}
        n_loc = 192
        mat_sep = np.vstack([
            rng.choice([0.0, 0.0, 0.0, 0.0, 0.5], (3, n_loc)),
            rng.choice([1.0, 1.0, 1.0, 1.0, 0.5], (3, n_loc)),
            np.tile(np.array([0.0, 1.0] * (n_loc // 2)), (2, 1)),
        ])

        def _blk(m_in: np.ndarray) -> tuple:
            bcs = list(np.array_split(np.arange(m_in.shape[1]), 24))
            nb, ns = len(bcs), m_in.shape[0]
            db, cb, wh, wc = np.zeros((nb, ns, ns)), np.zeros((nb, ns, ns)), np.zeros((nb, ns)), np.zeros((nb, ns))
            for bi, cols in enumerate(bcs):
                sub = m_in[:, cols]; ok = np.isfinite(sub).astype(np.float64)
                xs, omx = np.where(ok > 0, sub, 0.0), np.where(ok > 0, 1.0 - sub, 0.0)
                cb[bi], db[bi] = (ok @ ok.T) * 50.0, xs @ omx.T + omx @ xs.T
                wc[bi], wh[bi] = np.sum(ok, axis=1) * 50.0, np.sum(2.0 * xs * omx, axis=1)
            return db, cb, wh, wc, {"mode": "dosage", "mat": m_in, "ok_all": np.isfinite(m_in), "blk_cols": bcs, "site_scale": 50.0}

        db1, cb1, wh1, wc1, sh1 = _blk(mat_sep)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1"}):
            oof_t1, oof_s1, m1 = compute_contig_split_oof_gdi(sids, taxa, cmap, "Packera dubia", db1, cb1, wh1, wc1, coal_mod.compute_coalescent_gdi_delimitation, n_boot=25, shared_ctx=sh1)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4"}):
            oof_t4, _, m4 = compute_contig_split_oof_gdi(sids, taxa, cmap, "Packera dubia", db1, cb1, wh1, wc1, coal_mod.compute_coalescent_gdi_delimitation, n_boot=25, shared_ctx=sh1)
        self.assertGreaterEqual(float(m1), 0.60)
        self.assertEqual(float(m1), float(m4))
        self.assertTrue(np.allclose(oof_t1["coalescent_gdi"].to_numpy(dtype=float), oof_t4["coalescent_gdi"].to_numpy(dtype=float), equal_nan=True))
        self.assertGreater(float(oof_s1.set_index("genetic_sample_id").loc["PACTOM1M", "geno_stream_b_contig_oof_gdi"]), 0.50)

        sids_n = [f"PACTOM{i}M" for i in range(1, 11)] + ["PACSCH1M", "PACSCH2M"]
        taxa_n = ["Packera dubia"] * 10 + ["Packera schweinitziana"] * 2
        cmap_n = {f"PACTOM{i}M": ("Geno_Cluster_1" if i <= 5 else "Geno_Cluster_2") for i in range(1, 11)}
        mat_noise = rng.choice([0.0, 0.5, 1.0], (12, n_loc))
        dbn, cbn, whn, wcn, shn = _blk(mat_noise)
        oof_tn, _, mn = compute_contig_split_oof_gdi(sids_n, taxa_n, cmap_n, "Packera dubia", dbn, cbn, whn, wcn, coal_mod.compute_coalescent_gdi_delimitation, n_boot=20, shared_ctx=shn)
        self.assertLess(float(mn), 0.60)
        self.assertTrue(all(str(x) == "Undetermined_Unstable_Contig_Split" for x in oof_tn["gdi_classification"].tolist()))

        with tempfile.TemporaryDirectory() as td:
            rt = Path(td); gd, od = rt / "g", rt / "o"; gd.mkdir(); od.mkdir()
            p_csv, d_tsv, c_csv, sa_csv = rt / "p.csv", rt / "d.tsv", rt / "c.csv", rt / "sa.csv"
            pd.DataFrame([{"genetic_sample_id": s, "species_standardized": tx, "replicate_pair_id": s, "geno_quality_pass": 1} for s, tx in zip(sids, taxa)]).to_csv(p_csv, index=False)
            pd.DataFrame(mat_sep, columns=[f"L{i}" for i in range(n_loc)]).assign(genetic_sample_id=sids)[["genetic_sample_id", *[f"L{i}" for i in range(n_loc)]]].to_csv(d_tsv, sep="\t", index=False)
            pd.DataFrame([{"genetic_sample_id": s, "genetic_cluster": cmap.get(s, "Polarizing_Sister")} for s in sids]).to_csv(c_csv, index=False)
            pd.DataFrame([{"genetic_sample_id": s, "hypothesis_family": "cytotype_c1_c2", "hypothesis_group": ("Cytotype_2x" if i < 3 else "Cytotype_4x")} for i, s in enumerate(sids[:6])]).to_csv(sa_csv, index=False)
            coal_mod.run_coalescent_delimitation(genomics_dir=gd, out_dir=od, parsed_samples_csv=p_csv, dosage_tsv=d_tsv, focal_taxon="Packera dubia", intraspecific_mode=True, cluster_csv=c_csv, stream_a_csv=sa_csv, n_boot=25)
            sa_df = pd.read_csv(od / "coalescent_gdi_stream_a.csv")
            s_out = pd.read_csv(od / "coalescent_gdi_samples.csv").set_index("genetic_sample_id")
            self.assertTrue((od / "coalescent_gdi_stream_b_oof.csv").is_file() and len(sa_df) == 2)
            self.assertGreater(float(s_out.loc["PACTOM1M", "geno_stream_a_gdi"]), 0.50)
            self.assertGreater(float(s_out.loc["PACTOM1M", "geno_stream_b_contig_oof_gdi"]), 0.50)


if __name__ == "__main__":
    unittest.main()
