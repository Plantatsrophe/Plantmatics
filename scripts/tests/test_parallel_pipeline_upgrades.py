#!/usr/bin/env python3
"""1-vs-N bit-parity and concurrency safety tests for pipeline-wide multithreading upgrades."""

from __future__ import annotations

import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.tests._r_session import run_warm_r_cmd

SKIP_R_REASON = "Skipping warm-R upgrade parity tests under fast audit or missing Rscript."
SKIP_R_COND = (
    os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or os.environ.get("PACKERA_FAST_AUDIT") == "1"
    or shutil.which("Rscript") is None
)


_WARM_R_UPGRADE_PARITY_SCRIPT = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
Sys.setenv(PLANTMATICS_SKIP_FIGURES = "1", PACKERA_SKIP_FIGURES = "1")

for (f in c(
  "scripts/core/db_utils.R",
  "scripts/morphometrics/authority_weighting_utils.R",
  "scripts/morphometrics/step04_conformal_osr_utils.R",
  "scripts/morphometrics/step04_batch_quarantine_utils.R",
  "scripts/analysis/step05_hypervolume_niche_utils.R",
  "scripts/analysis/step06_fbranch_quartets.R",
  "scripts/analysis/step07_spatial_outlier_utils.R",
  "scripts/analysis/step07_morph_diagnosability_utils.R",
  "scripts/analysis/step07_novel_morph_size_utils.R"
)) {
  source(f)
}

res <- list()

# 1. Worker cap enforcement when env exceeds explicit cap vs stays below cap
Sys.setenv(PLANTMATICS_MAX_WORKERS = "64", PACKERA_MAX_WORKERS = "64")
Sys.unsetenv("PLANTMATICS_IN_FORK_WORKER")
w16 <- resolve_packera_workers(16L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "58", PACKERA_MAX_WORKERS = "58")
w58 <- resolve_packera_workers(64L)
res$worker_caps <- list(w16 = w16, w58 = w58)

# 2. FastMCD 1 vs 4 worker bit-exactness (both n <= 250 and n > 250)
set.seed(19L)
X_sm <- matrix(rnorm(80L * 4L), ncol = 4L)
X_lg <- matrix(rnorm(320L * 4L), ncol = 4L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
mcd_s1 <- .fit_fast_mcd_cov(X_sm, seed = 42L)
mcd_l1 <- .fit_fast_mcd_cov(X_lg, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
mcd_s4 <- .fit_fast_mcd_cov(X_sm, seed = 42L)
mcd_l4 <- .fit_fast_mcd_cov(X_lg, seed = 42L)
res$mcd <- list(
  sm_cov_diff = max(abs(mcd_s1$cov - mcd_s4$cov)),
  lg_cov_diff = max(abs(mcd_l1$cov - mcd_l4$cov)),
  lg_cen_diff = max(abs(mcd_l1$center - mcd_l4$center))
)

# 3. Step 04 Conformal OSR (findInterval + parallel LOO) 1 vs 4 bit-exactness
set.seed(23L)
X_ref <- rbind(
  matrix(rnorm(45L * 3L, -1.5, 0.6), ncol = 3L),
  matrix(rnorm(45L * 3L,  1.5, 0.6), ncol = 3L),
  matrix(rnorm(45L * 3L,  0.0, 0.8), ncol = 3L)
)
sp_lvls <- c("Packera aurea", "Packera dubia", "Packera anonyma")
y_ref <- rep(sp_lvls, each = 45L)
X_all <- rbind(X_ref, matrix(rnorm(20L * 3L, 4.0, 1.0), ncol = 3L))
S_inv <- solve(stats::cov(X_ref) + diag(1e-4, 3L))
d2_eval <- sapply(sp_lvls, function(sp) {
  mu <- colMeans(X_ref[y_ref == sp, , drop = FALSE])
  dv <- sweep(X_all, 2L, mu, "-")
  pmax(0.0, rowSums((dv %*% S_inv) * dv))
})
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
osr1 <- compute_mondrian_conformal_osr_p_r(d2_eval, X_ref, y_ref, sp_lvls, S_inv)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
osr4 <- compute_mondrian_conformal_osr_p_r(d2_eval, X_ref, y_ref, sp_lvls, S_inv)
res$osr <- list(
  pmax_diff = max(abs(as.numeric(osr1) - as.numeric(osr4))),
  pset_identical = identical(attr(osr1, "conformal_prediction_set"), attr(osr4, "conformal_prediction_set"))
)

# 4. Step 05 K=2 Hypervolume inner permutation 1 vs 4 bit-exactness
set.seed(31L)
df_hv <- data.frame(
  species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 25L),
  analysis_group = rep(c("Packera aurea", "Packera dubia"), each = 25L),
  bio1 = c(rnorm(25L, 12, 1.2), rnorm(25L, 15, 1.2)),
  bio12 = c(rnorm(25L, 1100, 80), rnorm(25L, 1350, 80)),
  ph = c(rnorm(25L, 5.5, 0.4), rnorm(25L, 6.4, 0.4)),
  slope = c(rnorm(25L, 6, 2), rnorm(25L, 12, 2)),
  stringsAsFactors = FALSE
)
hv_vars <- c("bio1", "bio12", "ph", "slope")
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
hv1 <- run_nd_hypervolume_niche_tests(df_hv, hv_vars, n_perm = 25L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
hv4 <- run_nd_hypervolume_niche_tests(df_hv, hv_vars, n_perm = 25L, seed = 42L)
res$hv_k2 <- list(identical = identical(hv1, hv4))

# 5. Step 06 native f-branch rowsum() + parallel trio 1 vs 4 bit-exactness
set.seed(41L)
n_samp <- 20L; n_loci <- 100L
dos <- matrix(sample(c(0, 0.5, 1), n_samp * n_loci, replace = TRUE), nrow = n_samp, ncol = n_loci)
sids <- sprintf("S%02d", seq_len(n_samp))
rownames(dos) <- sids; colnames(dos) <- sprintf("L%03d", seq_len(n_loci))
pass_fb <- data.frame(
  genetic_sample_id = sids,
  species_standardized = rep(c("Packera aurea", "Packera dubia", "Packera anonyma", "Packera obovata", "Packera paupercula"), each = 4L),
  is_putative_novel_or_hybrid_query = 0L,
  population_id = "POP1",
  stringsAsFactors = FALSE
)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
fb1 <- compute_tree_guided_fbranch(pass_fb, dos, raw_genomics_dir = "")
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
fb4 <- compute_tree_guided_fbranch(pass_fb, dos, raw_genomics_dir = "")
res$fbranch <- list(identical = identical(fb1, fb4), n_rows = nrow(fb1$fbranch_df))

# 6. Step 07 spatial outlier + morph diagnosability + novel precompute parity
set.seed(51L)
n_sp <- 240L
sp_vec <- rep(c("Packera aurea", "Packera dubia", "Packera anonyma"), each = 80L)
df_so <- data.frame(
  catalogNumber = sprintf("SO_%03d", seq_len(n_sp)),
  plant_individual_id = 0L,
  species_standardized = sp_vec,
  decimalLatitude = c(rnorm(80L, 35.5, 0.5), rnorm(80L, 34.5, 0.5), rnorm(80L, 37.0, 0.5)),
  decimalLongitude = c(rnorm(80L, -82.0, 0.5), rnorm(80L, -79.5, 0.5), rnorm(80L, -78.0, 0.5)),
  is_type_specimen = FALSE,
  stringsAsFactors = FALSE
)
df_so$decimalLatitude[1L] <- 47.0; df_so$decimalLongitude[1L] <- -68.0
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
so1 <- detect_species_adaptive_spatial_outliers(df_so)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
so4 <- detect_species_adaptive_spatial_outliers(df_so)

df_md <- data.frame(
  catalogNumber = sprintf("MD_%03d", seq_len(220L)),
  exsiccatae_key = "",
  decimalLatitude = rep(seq(34.0, 36.0, length.out = 22L), each = 10L),
  decimalLongitude = rep(seq(-82.0, -78.0, length.out = 22L), each = 10L),
  PC1 = c(rnorm(110L, -1.4, 0.6), rnorm(110L, 1.4, 0.6)),
  PC2 = rnorm(220L, 0.0, 0.7),
  solidity = c(rnorm(110L, 0.85, 0.05), rnorm(110L, 0.72, 0.05)),
  stringsAsFactors = FALSE
)
bg_md <- list(morph_cols = c("PC1", "PC2", "solidity"))
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
md1 <- evaluate_step07_contrast_morph_diagnosability(df_md, bg_md, seq_len(110L), 111:220, n_perm = 99L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
md4 <- evaluate_step07_contrast_morph_diagnosability(df_md, bg_md, seq_len(110L), 111:220, n_perm = 99L, seed = 42L)

df_nv <- data.frame(
  species_standardized = c(rep("Packera aurea", 25L), rep("Packera dubia", 25L), rep("Packera sp. nov.", 5L)),
  is_calibrated_mm = TRUE,
  PC1 = c(rnorm(25L, -1.5, 0.5), rnorm(25L, 1.5, 0.5), rnorm(5L, 0.0, 0.3)),
  PC2 = rnorm(55L),
  solidity = c(rnorm(25L, 0.88, 0.04), rnorm(25L, 0.74, 0.04), rnorm(5L, 0.80, 0.03)),
  blade_length_mm = c(rnorm(25L, 45, 5), rnorm(25L, 65, 6), rnorm(5L, 55, 3)),
  stringsAsFactors = FALSE
)
ref_i <- seq_len(50L); ent_i <- 51:55
pre_nv <- precompute_block_balanced_morph_ref_r(df_nv, ref_i)
nv_raw <- eval_block_balanced_novel_morph_r(df_nv, ref_i, ent_i, "Packera aurea", c("Packera aurea", "Packera dubia"))
nv_pre <- eval_block_balanced_novel_morph_r(df_nv, ref_i, ent_i, "Packera aurea", c("Packera aurea", "Packera dubia"), ref_pre = pre_nv)
res$step07 <- list(
  so_identical = identical(so1, so4),
  md_p_diff = abs(md1$perm_p - md4$perm_p),
  md_auc_diff = abs(md1$cv_auc - md4$cv_auc),
  nv_dist_diff = abs(nv_raw$morph_D_vs_sister - nv_pre$morph_D_vs_sister)
)

jsonlite::write_json(res, out_json, auto_unbox = TRUE, digits = 12)
"""


class TestParallelPipelineUpgrades(unittest.TestCase):
    """Verify 1-vs-N bit-parity and concurrency safety across newly parallelized stages."""

    @classmethod
    def setUpClass(cls) -> None:
        cls._r_res: dict = {}
        if SKIP_R_COND:
            return
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="par_upg_")
        tmp_p = Path(cls._tmp_dir.name)
        r_path, out_json = tmp_p / "run_upg_parity.R", tmp_p / "res.json"
        r_path.write_text(_WARM_R_UPGRADE_PARITY_SCRIPT, encoding="utf-8")
        proc = run_warm_r_cmd(
            ["Rscript", str(r_path), str(out_json)],
            stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True,
        )
        if proc.returncode != 0 or not out_json.exists():
            raise RuntimeError(f"Warm-R upgrade parity script failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
        cls._r_res = json.loads(out_json.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp_dir"):
            cls._tmp_dir.cleanup()

    def test_main_cli_global_threads_not_overwritten_by_subparser(self) -> None:
        from main import build_parser
        parser = build_parser()
        a1 = parser.parse_args(["-j", "16", "segment"])
        self.assertEqual(a1.threads, 16)
        a2 = parser.parse_args(["-j", "12", "download-public-cytology"])
        self.assertEqual(a2.threads, 12)
        a3 = parser.parse_args(["download-taxonomic-backbone", "-j", "6"])
        self.assertEqual(a3.threads, 6)

    def test_monograph_species_jobs_partitions_threads_without_cli_threads_flag(self) -> None:
        from scripts.pipeline.resolve_eastern_na_packera import main as monograph_main
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            (ws / "run_pipeline.sh").write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
            db_p = ws / "data" / "plantmatics.sqlite"
            calls = []
            def _rec(cmd, *a, **kw):
                calls.append((list(cmd), kw.get("env")))
                return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="0\n", stderr="")
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "16", "PACKERA_MAX_WORKERS": "16"}, clear=False), \
                 mock.patch("scripts.pipeline.resolve_eastern_na_packera.discover_qualifying_eastern_species", return_value=[("Packera aurea", 20), ("Packera dubia", 20)]), \
                 mock.patch("subprocess.run", side_effect=_rec):
                rc = monograph_main(["--skip-harvest", "--skip-discovery", "--species-jobs", "2", "--db", str(db_p)], workspace_root=ws)
            self.assertEqual(rc, 0)
            sp_calls = [c for c in calls if any("Packera_aurea" in x or "Packera_dubia" in x for x in c[0])]
            self.assertTrue(sp_calls)
            for cmd, env_d in sp_calls:
                self.assertEqual(env_d.get("PLANTMATICS_MAX_WORKERS"), "8")
                self.assertIn("--threads", cmd)
                self.assertEqual(cmd[cmd.index("--threads") + 1], "8")

    def test_step04_hgb_and_student_t_bit_exact_1_vs_4_workers(self) -> None:
        from argparse import Namespace
        from scripts.morphometrics.step04_hgb_student_t_bridge import run_classify_mode
        from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file

        rng = np.random.default_rng(13)
        n_per = 36
        classes = ["Packera aurea", "Packera dubia", "Packera anonyma"]
        rows = []
        for ci, sp in enumerate(classes):
            for j in range(n_per):
                rows.append({
                    "is_active": True, "species_standardized": sp, "eff_weight": 1.0 + 0.1 * (j % 3),
                    "institutionCode": f"INST_{j % 6}", "spatial_block_id": f"BLK_{j % 5}",
                    "regional_group": f"ECO_{j % 3}",
                    "f1": float(rng.normal(ci * 2.2, 0.7)), "f2": float(rng.normal(-ci * 1.4, 0.8)),
                    "f3": float(np.nan if j % 9 == 0 else rng.normal(ci * 0.8, 0.9)),
                    "vis1": float(rng.normal(50.0 + ci * 4.0 + (j % 6), 2.5)),
                })
        df = pd.DataFrame(rows)
        meta = {"classes": classes, "hgb_cols": ["f1", "f2", "f3", "vis1"], "core_cols": ["f1", "f2", "vis1"], "vis_cols": ["vis1"], "seed": 42}
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            in_csv, meta_j = tp / "in.csv", tp / "meta.json"
            df.to_csv(in_csv, index=False)
            meta_j.write_text(json.dumps(meta), encoding="utf-8")
            out1, sum1 = tp / "out1.csv", tp / "sum1.json"
            out4, sum4 = tp / "out4.csv", tp / "sum4.json"
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
                run_classify_mode(Namespace(input_csv=str(in_csv), meta_json=str(meta_j), output_csv=str(out1), summary_json=str(sum1), benchmark_csv="", threads=None))
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
                run_classify_mode(Namespace(input_csv=str(in_csv), meta_json=str(meta_j), output_csv=str(out4), summary_json=str(sum4), benchmark_csv="", threads=None))
            self.assertEqual(out1.read_text(encoding="utf-8"), out4.read_text(encoding="utf-8"))
            self.assertEqual(sum1.read_text(encoding="utf-8"), sum4.read_text(encoding="utf-8"))

            X_st = np.vstack([rng.normal(-2.0, 0.6, (120, 3)), rng.normal(2.0, 0.6, (120, 3))])
            st_csv = tp / "st.csv"
            pd.DataFrame(X_st, columns=["c1", "c2", "c3"]).to_csv(st_csv, index=False)
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
                r1 = run_student_t_ecm_file(str(st_csv), str(tp / "st1.json"), max_k=4, seed=42)
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
                r4 = run_student_t_ecm_file(str(st_csv), str(tp / "st4.json"), max_k=4, seed=42)
            self.assertEqual(r1, r4)

    def test_step02_vestiture_ro_sqlite_thread_local_safety(self) -> None:
        from scripts.vision.step02_vestiture_resolution_gate import get_cached_ro_sqlite_conn
        with tempfile.TemporaryDirectory() as tmp:
            db_p = Path(tmp) / "tiny.sqlite"
            c0 = sqlite3.connect(str(db_p))
            c0.execute("CREATE TABLE t (x INT);")
            c0.execute("INSERT INTO t VALUES (42);")
            c0.commit(); c0.close()
            def _read(_i: int) -> int:
                conn = get_cached_ro_sqlite_conn(str(db_p))
                assert conn is not None
                return int(conn.execute("SELECT x FROM t;").fetchone()[0])
            with ThreadPoolExecutor(max_workers=6) as pool:
                vals = list(pool.map(_read, range(18)))
            self.assertEqual(vals, [42] * 18)

    def test_step01_spatial_thinning_and_star_msa_1_vs_4_parity(self) -> None:
        from scripts.core.step01_spatial_thinning import spatially_balance_and_thin_vouchers
        from scripts.data_prep.step06_star_msa_parallel_utils import align_star_msa_pairs

        rng = np.random.default_rng(7)
        df = pd.DataFrame({
            "catalogNumber": [f"CAT_{i:03d}" for i in range(60)],
            "species_standardized": ["Packera aurea"] * 30 + ["Packera dubia"] * 30,
            "decimalLatitude": np.concatenate([rng.uniform(34.5, 36.5, 30), rng.uniform(33.5, 35.5, 30)]),
            "decimalLongitude": np.concatenate([rng.uniform(-82.5, -79.5, 30), rng.uniform(-81.0, -78.0, 30)]),
            "determiner_tier": ["Tier_3_Bronze"] * 60,
            "stateProvince": ["NC"] * 60,
        })
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
            t1 = spatially_balance_and_thin_vouchers(df.copy(), spatial_thin_km=5.0, preserve_all_gold=False)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
            t4 = spatially_balance_and_thin_vouchers(df.copy(), spatial_thin_km=5.0, preserve_all_gold=False)
        pd.testing.assert_frame_equal(t1.reset_index(drop=True), t4.reset_index(drop=True))
        self.assertIn("spatial_balance_weight", t1.columns)

        ref = "ACGTACGTACGTACGTACGTACGTACGTACGT"
        seqs = [ref, ref[:16] + "TT" + ref[18:], ref[:8] + ref[10:], "A" + ref[:-1], ref[:12] + "GG" + ref[14:], ref[2:] + "CC"]
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
            a1 = align_star_msa_pairs(ref, seqs, 0)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
            a4 = align_star_msa_pairs(ref, seqs, 0)
        self.assertEqual(a1, a4)

    @unittest.skipIf(SKIP_R_COND, SKIP_R_REASON)
    def test_warm_r_upgrade_parity_suite(self) -> None:
        wc = self._r_res["worker_caps"]
        self.assertEqual((int(wc["w16"]), int(wc["w58"])), (16, 58))
        mcd = self._r_res["mcd"]
        self.assertLessEqual(float(mcd["sm_cov_diff"]), 1e-12)
        self.assertLessEqual(float(mcd["lg_cov_diff"]), 1e-12)
        self.assertLessEqual(float(mcd["lg_cen_diff"]), 1e-12)
        osr = self._r_res["osr"]
        self.assertLessEqual(float(osr["pmax_diff"]), 1e-12)
        self.assertTrue(bool(osr["pset_identical"]))
        self.assertTrue(bool(self._r_res["hv_k2"]["identical"]))
        fb = self._r_res["fbranch"]
        self.assertTrue(bool(fb["identical"]))
        self.assertGreater(int(fb["n_rows"]), 0)
        s7 = self._r_res["step07"]
        self.assertTrue(bool(s7["so_identical"]))
        self.assertLessEqual(float(s7["md_p_diff"]), 1e-12)
        self.assertLessEqual(float(s7["md_auc_diff"]), 1e-12)
        self.assertLessEqual(float(s7["nv_dist_diff"]), 1e-12)


if __name__ == "__main__":
    unittest.main()
