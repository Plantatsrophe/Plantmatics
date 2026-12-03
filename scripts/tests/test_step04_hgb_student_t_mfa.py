#!/usr/bin/env python3
"""Unit and warm-R contract tests for Step 04 v2 HGB+FriedmanRDA, Student-t ECM, batch quarantine, MFA, and Step 07 diagnosability."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.tests._r_session import rscript_available, run_warm_r_cmd


class TestStep04HgbStudentTMfa(unittest.TestCase):
    """Verify Step 04 v2 HGB+FriedmanRDA bridge, Student-t ECM, batch quarantine, MFA, and Step 07 diagnosability."""

    def test_step04_hgb_friedman_rda_and_student_t_bridge(self) -> None:
        """Verify hybrid HGB+RDA spatial/LOIO CV, rare-taxon LR alert, and Student-t ECM."""
        rng = np.random.default_rng(202612)
        with tempfile.TemporaryDirectory(prefix="t_hgb_st_") as td:
            tp = Path(td)
            n_a, n_b, n_c = 120, 120, 24
            y = ["Packera aurea"] * n_a + ["Packera obovata"] * n_b + ["Packera serpenticola"] * n_c
            n_tot = len(y)
            insts = [f"INST_{i % 6}" for i in range(n_tot)]
            inst_off = {f"INST_{k}": (k - 2.5) * 0.6 for k in range(6)}
            blocks = [f"B_{i % 12}" for i in range(n_tot)]
            pc1 = np.concatenate([rng.normal(-2.0, 0.7, n_a), rng.normal(2.0, 0.7, n_b), rng.normal(-0.3, 0.4, n_c)])
            pc2 = np.concatenate([rng.normal(0.0, 0.7, n_a), rng.normal(0.0, 0.7, n_b), rng.normal(2.8, 0.4, n_c)])
            sinus_col = np.concatenate([rng.normal(-1.0, 0.5, n_a), rng.normal(1.0, 0.5, n_b), rng.normal(2.2, 0.4, n_c)])
            sinus_col += np.array([inst_off[s] for s in insts])
            sparse_caul = np.concatenate([rng.normal(-1.5, 0.5, n_a), rng.normal(1.5, 0.5, n_b), rng.normal(3.2, 0.3, n_c)])
            sparse_caul[rng.random(n_tot) < 0.55] = np.nan

            df_in = pd.DataFrame({
                "is_active": [True] * (n_tot - 1) + [False],
                "species_standardized": y,
                "eff_weight": np.ones(n_tot),
                "institutionCode": insts,
                "spatial_block_id": blocks,
                "PC1": pc1, "PC2": pc2,
                "sinus_indentation_ratio_std": sinus_col,
                "cauline_solidity_med_std": sparse_caul,
            })
            df_in.loc[n_tot - 1, ["PC1", "PC2", "sinus_indentation_ratio_std", "cauline_solidity_med_std"]] = [-0.2, 3.3, 2.5, 3.4]
            df_in["lda_p_0"] = 0.33
            df_in["lda_p_1"] = 0.33
            df_in["lda_p_2"] = 0.34
            df_in.loc[n_tot - 1, ["lda_p_0", "lda_p_1", "lda_p_2"]] = [0.90, 0.05, 0.05]

            in_csv, meta_js, out_csv, sum_js, bench_csv = (
                tp / "in.csv", tp / "meta.json", tp / "out.csv", tp / "sum.json", tp / "bench.csv"
            )
            df_in.to_csv(in_csv, index=False)
            meta_js.write_text(json.dumps({
                "classes": ["Packera aurea", "Packera obovata", "Packera serpenticola"],
                "hgb_cols": ["PC1", "PC2", "sinus_indentation_ratio_std", "cauline_solidity_med_std"],
                "core_cols": ["PC1", "PC2", "sinus_indentation_ratio_std"],
                "vis_cols": ["sinus_indentation_ratio_std"],
                "prior_alpha": 0.50, "seed": 42, "hgb_blend_weight": 0.65, "rare_taxon_n_max": 100,
            }), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-m", "scripts.morphometrics.step04_hgb_student_t_bridge", "classify",
                 "--input-csv", str(in_csv), "--meta-json", str(meta_js), "--output-csv", str(out_csv),
                 "--summary-json", str(sum_js), "--benchmark-csv", str(bench_csv)],
                cwd=str(PROJECT_ROOT), capture_output=True, text=True, check=False,
            )
            self.assertEqual(proc.returncode, 0, f"Bridge classify failed:\n{proc.stderr}")
            s_out = json.loads(sum_js.read_text(encoding="utf-8"))
            self.assertGreaterEqual(float(s_out["morph_spatial_cv_acc"]), 0.85)
            self.assertGreaterEqual(float(s_out["morph_loio_cv_acc"]), 0.80)
            self.assertTrue(bench_csv.exists())
            p_df = pd.read_csv(out_csv)
            self.assertEqual(str(p_df.loc[n_tot - 1, "complex_local_taxon"]), "Packera serpenticola")

            x_uni = rng.standard_t(df=4.0, size=(120, 3))
            x_bi = np.vstack([rng.normal(-2.4, 0.7, size=(60, 3)), rng.normal(2.4, 0.7, size=(60, 3))])
            for tag, mat, exp_k in (("uni", x_uni, 1), ("bi", x_bi, 2)):
                c_p, j_p = tp / f"{tag}.csv", tp / f"{tag}.json"
                pd.DataFrame(mat, columns=["V1", "V2", "V3"]).to_csv(c_p, index=False)
                p2 = subprocess.run(
                    [sys.executable, "-m", "scripts.morphometrics.step04_hgb_student_t_bridge", "student_t",
                     "--input-csv", str(c_p), "--output-json", str(j_p), "--max-k", "4", "--seed", "42"],
                    cwd=str(PROJECT_ROOT), capture_output=True, text=True, check=False,
                )
                self.assertEqual(p2.returncode, 0, f"Student-t {tag} failed:\n{p2.stderr}")
                st_res = json.loads(j_p.read_text(encoding="utf-8"))
                self.assertEqual(int(st_res["student_t_gmm_k"]), exp_k, f"Unexpected Student-t K for {tag}: {st_res}")

    def test_warm_r_step03_step04_step07_v2_contracts(self) -> None:
        """Verify Step 03 log_centsize_mm, Step 04 batch quarantine & MFA, and Step 07 diagnosability gate."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = r"""
        if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
        source("scripts/morphometrics/step03_multiorgan_export_utils.R")
        source("scripts/morphometrics/step04_batch_quarantine_utils.R")
        source("scripts/analysis/step07_morph_diagnosability_utils.R")
        set.seed(202612L)

        leaf_d <- data.frame(
          catalogNumber = rep(c("C1", "C2"), each = 4L), plant_individual_id = 0L, leaf_zone = "basal",
          is_calibrated_mm = c(rep(TRUE, 4L), rep(FALSE, 4L)), scale_source = c(rep("ruler_calibrated", 4L), rep("uncalibrated", 4L)),
          area_mm2 = c(100, 120, 140, 160, 200, 210, 220, 230), blade_width_mm = c(10, 12, 16, 20, 15, 16, 17, 18),
          basal_cordate_index = c(0.1, 0.2, 0.4, 0.5, 0.0, 0.1, 0.1, 0.2), ECT_PC1 = c(-1.0, -0.5, 0.5, 1.0, 0.0, 0.1, 0.2, 0.3),
          C1 = c(-0.08, 0.06, -0.04, 0.02, 0.01, -0.01, 0.02, -0.02), B2 = c(0.05, -0.03, 0.04, -0.02, 0.01, 0.01, 0.01, 0.01),
          sinus_indentation_ratio = c(0.02, 0.04, 0.03, 0.05, 0.40, 0.45, 0.50, 0.42), stringsAsFactors = FALSE
        )
        spec_d <- data.frame(catalogNumber = c("C1", "C2"), plant_individual_id = 0L, is_calibrated_mm = c(TRUE, FALSE), scale_source = c("ruler_calibrated", "uncalibrated"), area_mm2 = c(130, 215), stringsAsFactors = FALSE)
        spec_aug <- augment_step03_multiorgan_otu_traits(spec_d, leaf_d)
        stopifnot(is.finite(spec_aug$log_centsize_mm[1L]), is.na(spec_aug$log_centsize_mm[2L]))
        stopifnot(abs(spec_aug$abs_C1_med[1L] - 0.05) < 1e-4, spec_aug$bas_blade_wid_iqr[1L] > 0.0, spec_aug$sinus_indentation_ratio[2L] > 0.40)

        n_q <- 80L; inst_q <- rep(c("NCU", "DUKE"), each = 40L); sp_q <- rep(c("Packera aurea", "Packera dubia"), 40L)
        df_q <- data.frame(
          species_standardized = sp_q, institutionCode = inst_q, regional_group = "Piedmont",
          authority_weight = 1.0, spatial_balance_weight = 1.0,
          PC1 = ifelse(sp_q == "Packera aurea", -2, 2) + rnorm(n_q, 0, 0.4),
          PC2 = rnorm(n_q, 0, 0.5),
          ECT_PC1_std = ifelse(sp_q == "Packera aurea", -1.5, 1.5) + rnorm(n_q, 0, 0.4),
          log_blade_width_mm_std = ifelse(sp_q == "Packera aurea", 1.2, -1.2) + rnorm(n_q, 0, 0.4),
          vest_bad_batch_std = ifelse(inst_q == "NCU", 2.5, -2.5) + rnorm(n_q, 0, 0.3),
          radiate_head_fraction_std = rnorm(n_q), stringsAsFactors = FALSE
        )
        bq <- evaluate_step04_batch_quarantine(df_q, c("ECT_PC1_std", "log_blade_width_mm_std", "vest_bad_batch_std", "radiate_head_fraction_std"))
        stopifnot("vest_bad_batch_std" %in% bq$quarantined_cols, "radiate_head_fraction_std" %in% bq$quarantined_cols)
        stopifnot("ECT_PC1_std" %in% bq$kept_cols, "log_blade_width_mm_std" %in% bq$kept_cols)
        df_q$log_blade_width_mm_std[c(3L, 17L, 45L)] <- NA_real_
        mfa_p <- project_multiblock_mfa_gmm_space(df_q, list(Outline = c("PC1", "PC2"), ECT = c("ECT_PC1_std"), Size = c("log_blade_width_mm_std")), ref_mask = rep(TRUE, n_q), n_pcs = 4L)
        stopifnot(!is.null(mfa_p), nrow(mfa_p$X_mfa) == n_q, all(is.finite(mfa_p$X_mfa)), length(mfa_p$block_names) == 3L)

        X_het <- rbind(matrix(rnorm(120L, 0, 0.25), 40L, 3L), matrix(rnorm(120L, 5, 2.50), 40L, 3L))
        colnames(X_het) <- c("PC1", "PC2", "PC3")
        mus_het <- rbind("Packera serpenticola" = colMeans(X_het[1:40, ]), "Packera paupercula" = colMeans(X_het[41:80, ]))
        s_map <- compute_per_species_shrinkage_s_inv_map(X_het, list("Packera serpenticola" = 1:40, "Packera paupercula" = 41:80), rownames(mus_het), mus_het, cov(X_het))
        stopifnot(mean(diag(s_map[["Packera serpenticola"]])) > 2.0 * mean(diag(s_map[["Packera paupercula"]])))

        n_c <- 100L; dms <- sprintf("DEME_%02d", rep(1:40, length.out = n_c))
        ia <- which(as.integer(sub("DEME_", "", dms)) <= 20L); ib <- which(as.integer(sub("DEME_", "", dms)) > 20L)
        df_sep <- data.frame(PC1 = ifelse(seq_len(n_c) %in% ia, -1.8, 1.8) + rnorm(n_c, 0, 0.8), PC2 = rnorm(n_c), log_blade_width_mm = ifelse(seq_len(n_c) %in% ia, 1.1, 1.5) + rnorm(n_c, 0, 0.12))
        df_null <- data.frame(PC1 = rnorm(n_c), PC2 = rnorm(n_c), log_blade_width_mm = rnorm(n_c))
        d_pass <- evaluate_step07_contrast_morph_diagnosability(df_sep, list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_sep[, 1:2])), ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)
        d_fail <- evaluate_step07_contrast_morph_diagnosability(df_null, list(morph_coord_cols = c("PC1", "PC2"), morph_X = as.matrix(df_null[, 1:2])), ia, ib, spatial_deme_vec = dms, n_perm = 199L, seed = 42L)
        stopifnot(isTRUE(d_pass$pass), d_pass$cv_auc >= 0.85, d_pass$perm_p < 0.01, !isTRUE(d_fail$pass))
        cat("STEP04_V2_WARM_R_OK\n")
        """
        with tempfile.TemporaryDirectory(prefix="t_s04_r_") as td:
            rp = Path(td) / "check_s04_v2.R"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp)], stage_key="step04", cwd=PROJECT_ROOT)
        self.assertEqual(proc.returncode, 0, f"Warm-R Step 04 v2 test failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("STEP04_V2_WARM_R_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
