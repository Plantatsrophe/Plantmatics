#!/usr/bin/env python3
"""Python + Warm-R tests for Step 04 HGB/RDA/Student-t bridges, prior-free BF, plasticity, GMM ICL/LRT, multi-island, and conformal OSR."""

from __future__ import annotations

import json
import math
import re
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from scripts.morphometrics.step04_hgb_student_t_bridge import _build_group_splits, run_classify_mode
from scripts.morphometrics.step04_prior_free_bf_utils import (
    build_prior_free_ensemble,
    compute_rare_taxon_lr_alerts,
    remove_class_prior,
)
from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db

RUN_MI, RUN_P9 = "run_s04_osr_mi", "run_s04_osr_p9"


def _seed_mi_sqlite(tmp_p: Path) -> tuple[Path, Path, Path]:
    mi_d = tmp_p / "mi_run"; mi_d.mkdir(parents=True, exist_ok=True)
    db_p = tmp_p / "step04_mi.sqlite"
    conn = open_cloned_test_db(db_p)
    try:
        offs = [-0.42, -0.30, -0.18, -0.06, 0.06, 0.18, 0.30, 0.42]
        v_r, p_r, rac_r, om_r = [], [], [], []
        vl = ["catalogNumber,scientificName,species_standardized,determiner_tier,type_status,typified_basionym,concept_synonymy_status,institutionCode,regional_group,decimalLatitude,decimalLongitude,is_primary_duplicate,pixels_per_mm,is_calibrated_mm,scale_source"]
        for i in range(1, 17):
            is_a, j = i <= 8, (i - 1) % 8
            sp, cat, is_t = ("Packera aurea" if is_a else "Packera dubia"), f"MI_{i:02d}", (1 if j == 0 else 0)
            ts, bas = ("Holotype" if is_t else ""), (("Senecio aureus" if is_a else "Cineraria dubia") if is_t else "")
            cs, inst, rg = ("Homotypic_Synonym" if is_t else "Accepted_Sensu_Stricto"), ("NCU" if i % 2 else "DUKE"), ("Blue_Ridge" if j < 4 else "Piedmont")
            lat = round((35.50 + 0.002 * j) if (is_a and j < 4) else (35.10 + 0.24 * i), 4)
            lon = round((-82.50 + 0.002 * j) if (is_a and j < 4) else (-83.20 + 0.24 * i), 4)
            v_r.append((cat, sp, sp, "Tier_1_Gold", ts, bas, cs, inst, rg, lat, lon, 1, 10.0, 1)); p_r.append((cat, 0))
            rac_r.append((RUN_MI, cat, 0, sp, "Tier_1_Gold", ts, is_t, 1.0, None))
            if i <= 4:
                rac_r.append((RUN_P9, cat, 0, sp, "Tier_1_Gold", ts, is_t, 1.0, None))
            e1, e2, e3 = round((-2.4 if is_a else 2.4) + offs[j], 4), round((0.35 if j % 2 else -0.35) + 0.4 * offs[j], 4), round((-0.25 if (j // 2) % 2 else 0.25) + 0.25 * offs[j], 4)
            om_r.append((RUN_MI, cat, 0, sp, "Basal_Rosette", 10.0, 1, "ruler_calibrated", e1, e2, e3, round(abs(e1) * 0.4 + 0.2, 4), round((0.88 if is_a else 0.62) + 0.04 * offs[j], 4), round((1.15 if is_a else 1.85) - 0.12 * offs[j], 4), round(1.5 + 0.2 * offs[j], 4)))
            vl.append(f"{cat},{sp},{sp},Tier_1_Gold,{ts},{bas},{cs},{inst},{rg},{lat},{lon},1,10.0,1,ruler_calibrated")
        with conn:
            conn.executemany("INSERT INTO pipeline_runs (run_id) VALUES (?);", [(RUN_MI,), (RUN_P9,)])
            conn.executemany("INSERT INTO vouchers (catalogNumber,scientificName,species_standardized,determiner_tier,type_status,typified_basionym,concept_synonymy_status,institutionCode,regional_group,decimalLatitude,decimalLongitude,is_primary_duplicate,pixels_per_mm,is_calibrated_mm) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?);", v_r)
            conn.executemany("INSERT INTO plant_individuals (catalogNumber,plant_individual_id) VALUES (?,?);", p_r)
            conn.executemany("INSERT INTO run_active_cohort (run_id,catalogNumber,plant_individual_id,species_standardized,determiner_tier,type_status,is_type_specimen,authority_weight,spatial_balance_weight) VALUES (?,?,?,?,?,?,?,?,?);", rac_r)
            conn.executemany("INSERT INTO otu_morphometrics (run_id,catalogNumber,plant_individual_id,species_standardized,morph_tier_source,pixels_per_mm,is_calibrated_mm,scale_source,ECT_PC1,ECT_PC2,ECT_PC3,ect_lobe_complexity,solidity,dissection_index,aspect_ratio) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?);", om_r)
    finally:
        conn.close()
    v_csv = mi_d / "vouchers_mi.csv"; v_csv.write_text("\n".join(vl) + "\n", encoding="utf-8")
    return db_p, mi_d, v_csv


class TestStep04PlasticityOSRAndTraits(unittest.TestCase):
    """Python + Warm-R tests for HGB/RDA/Student-t bridges, prior-free BF, plasticity, GMM ICL/LRT, multi-island, and conformal OSR."""

    def test_inprocess_hgb_oas_rda_student_t_decoupled_cv_and_prior_free_bf(self) -> None:
        # 1. Prior-free Bayes Factor invariance under 19:1 class imbalance
        priors = np.array([0.95, 0.05], dtype=float)
        post = np.array([[0.095 / 0.145, 0.05 / 0.145]], dtype=float)
        self.assertAlmostEqual(float(remove_class_prior(post, priors)[0, 1] / remove_class_prior(post, priors)[0, 0]), 10.0, places=4)
        y_act, act_idx = np.array([0] * 19 + [1], dtype=np.int32), np.arange(20, dtype=np.int32)
        p_hgb = np.vstack([np.tile([0.96, 0.04], (19, 1)), [[0.10, 0.90]], post])
        p_lda = np.vstack([np.tile([0.90, 0.10], (19, 1)), [[0.10, 0.90]], post])
        pf_res = build_prior_free_ensemble(p_hgb, p_lda, np.ones(21, dtype=bool), act_idx, y_act, n_classes=2, hgb_alpha=1.0, lda_active_alpha=0.0, lda_passive_alpha=1.0, blend_w=0.5)
        self.assertTrue(float(pf_res["P_pf_all"][20, 1]) > 0.90 and math.isclose(float(pf_res["P_pf_all"][20, 1] / pf_res["P_pf_all"][20, 0]), 10.0, abs_tol=1e-4))
        alerts, lrs = compute_rare_taxon_lr_alerts(np.vstack([np.tile([0.97, 0.03], (19, 1)), [[0.05, 0.95]], [[0.04, 0.96]]]), np.array([0] * 19 + [1, 0], dtype=np.int32), y_act, act_idx, rare_cls_idx=[1])
        self.assertTrue(int(alerts[20]) == 1 and float(lrs[20]) > 20.0 and int(alerts[0]) == 0)

        # 2. Decoupled 5-fold CV for rare n=2 & single-block endemics
        y_s = np.array([0] * 50 + [1] * 50 + [2] * 2 + [3] * 10, dtype=np.int32)
        g_s = np.array([f"B_{i % 10}" for i in range(50)] + [f"B_{i % 10}" for i in range(50)] + ["B_R1", "B_R2"] + ["B_ENDEMIC"] * 10)
        splits = _build_group_splits(y_s, g_s, n_splits=5, seed=42)
        self.assertEqual(len(splits), 5)
        for tr, te in splits:
            self.assertGreater(int(np.sum(y_s[tr] == 3)), 0)
            self.assertEqual(set(g_s[tr][np.isin(y_s[tr], [0, 1])]) & set(g_s[te][np.isin(y_s[te], [0, 1])]), set())

        # 3. In-process HGB+OAS-RDA classify (spatial/LOIO CV + rare-alert FPR <= 0.055 + complex_local_taxon) + Student-t ECM
        rng = np.random.default_rng(202612)
        with tempfile.TemporaryDirectory(prefix="t_hgb_inproc_") as td:
            tp = Path(td)
            n_a, n_b, n_c = 110, 110, 18
            y = ["Packera aurea"] * n_a + ["Packera obovata"] * n_b + ["Packera serpenticola"] * n_c
            n_tot = len(y); insts = [f"INST_{i % 6}" for i in range(n_tot)]
            sinus = np.concatenate([rng.normal(-1.0, 0.5, n_a), rng.normal(1.0, 0.5, n_b), rng.normal(2.2, 0.4, n_c)]) + np.array([(i % 6 - 2.5) * 0.6 for i in range(n_tot)])
            sp_c = np.concatenate([rng.normal(-1.5, 0.5, n_a), rng.normal(1.5, 0.5, n_b), rng.normal(3.2, 0.3, n_c)]); sp_c[rng.random(n_tot) < 0.55] = np.nan
            df_in = pd.DataFrame({
                "is_active": [True] * (n_tot - 1) + [False], "species_standardized": y, "eff_weight": np.ones(n_tot),
                "institutionCode": insts, "spatial_block_id": [f"SB_{i % 10}" for i in range(n_a + n_b)] + ["SB_SERP"] * n_c,
                "PC1": np.concatenate([rng.normal(-2.0, 0.7, n_a), rng.normal(2.0, 0.7, n_b), rng.normal(-0.3, 0.35, n_c)]),
                "PC2": np.concatenate([rng.normal(0.0, 0.7, n_a), rng.normal(0.0, 0.7, n_b), rng.normal(2.9, 0.35, n_c)]),
                "sinus_indentation_ratio_std": sinus, "cauline_solidity_med_std": sp_c,
                "lda_p_0": [0.85] * n_a + [0.10] * n_b + [0.10] * n_c, "lda_p_1": [0.10] * n_a + [0.85] * n_b + [0.10] * n_c, "lda_p_2": [0.05] * n_a + [0.05] * n_b + [0.80] * n_c,
            })
            df_in.loc[n_tot - 1, ["PC1", "PC2", "sinus_indentation_ratio_std", "cauline_solidity_med_std", "lda_p_0", "lda_p_1", "lda_p_2"]] = [-0.2, 3.3, 2.5, 3.4, 0.90, 0.05, 0.05]
            in_c, mt_j, out_c, sm_j, bn_c = tp / "in.csv", tp / "m.json", tp / "out.csv", tp / "s.json", tp / "b.csv"
            df_in.to_csv(in_c, index=False)
            mt_j.write_text(json.dumps({"classes": ["Packera aurea", "Packera obovata", "Packera serpenticola"], "hgb_cols": ["PC1", "PC2", "sinus_indentation_ratio_std", "cauline_solidity_med_std"], "core_cols": ["PC1", "PC2", "sinus_indentation_ratio_std"], "vis_cols": ["sinus_indentation_ratio_std"], "eb_already_applied": False, "prior_alpha": 0.50, "seed": 42, "hgb_blend_weight": 0.65, "rare_taxon_n_max": 50}), encoding="utf-8")
            run_classify_mode(SimpleNamespace(input_csv=str(in_c), meta_json=str(mt_j), output_csv=str(out_c), summary_json=str(sm_j), benchmark_csv=str(bn_c), threads=1))
            sm, p_df = json.loads(sm_j.read_text(encoding="utf-8")), pd.read_csv(out_c)
            self.assertTrue(int(sm["n_spatial_folds"]) == 5 and float(sm["morph_spatial_cv_acc"]) >= 0.85 and float(sm["morph_loio_cv_acc"]) >= 0.80 and bn_c.exists())
            self.assertTrue(str(p_df.loc[n_tot - 1, "complex_local_taxon"]) == "Packera serpenticola" and float(p_df.iloc[: n_a + n_b]["rare_taxon_lr_alert"].mean()) <= 0.055)

            for tag, mat, exp_k in (("uni", rng.standard_t(df=4.0, size=(120, 3)), 1), ("bi", np.vstack([rng.normal(-2.8, 0.6, (45, 3)), rng.normal(2.8, 0.6, (45, 3))]), 2)):
                cp, jp = tp / f"{tag}.csv", tp / f"{tag}.json"
                pd.DataFrame(mat, columns=["V1", "V2", "V3"]).to_csv(cp, index=False)
                run_student_t_ecm_file(str(cp), str(jp), max_k=3, seed=42, threads=1)
                st_m = json.loads(jp.read_text(encoding="utf-8"))
                self.assertEqual(int(st_m["student_t_gmm_k"]), exp_k)
                if tag == "bi":
                    self.assertTrue(float(st_m["delta_bic_prev_by_k"]["2"]) > 10.0 and float(st_m["delta_bic_prev_by_k"]["3"]) < float(st_m["delta_bic_vs_1"]))

    def test_warm_r_plasticity_gmm_icl_lrt_multi_island_traits_and_conformal_osr(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        with tempfile.TemporaryDirectory(prefix="t_s04_osr_") as td:
            tp = Path(td)
            db_p, mi_d, v_mi = _seed_mi_sqlite(tp)
            out_json, r_script = tp / "osr_res.json", tp / "run_osr.R"
            r_script.write_text(
                f"""
                suppressPackageStartupMessages({{ library(jsonlite); library(mclust) }})
                if (!exists("format_morph_trait_labels", mode = "function")) source("scripts/figures/theme_packera_pub.R")
                tp <- "{tp.as_posix()}"

                # 1. Pure basal vs cauline fallback + CLI fallback + exact mclust params + partial-NA repro/petiole backfill
                df_mx <- data.frame(catalogNumber = "SPEC_MIX", plant_individual_id = 0L, leaf_id = 1:3, leaf_zone = c("basal","basal","cauline"), area_mm2 = c(400,100,90), solidity = c(0.92,0.90,0.42), dissection_index = c(1.08,1.10,2.40), blade_length_mm = c(40,38,19), A1 = c(1.00,1.02,0.30), D1 = c(0.50,0.52,0.95), stringsAsFactors = FALSE)
                s_mx <- reconcile_step03_basal_otu_medians(data.frame(catalogNumber = "SPEC_MIX", plant_individual_id = 0L, solidity = 0, dissection_index = 0, A1 = 0, D1 = 0, stringsAsFactors = FALSE), df_mx, c("A1","D1"), c("A1","D1"))
                df_co <- data.frame(catalogNumber = "SPEC_CAUL", plant_individual_id = 0L, leaf_id = 1:2, leaf_zone = c("cauline","cauline"), area_mm2 = c(120,100), solidity = c(0.52,0.48), A1 = c(0.40,0.44), D1 = c(0.80,0.84), stringsAsFactors = FALSE)
                s_co <- reconcile_step03_basal_otu_medians(data.frame(catalogNumber = "SPEC_CAUL", plant_individual_id = 0L, solidity = 0, A1 = 0, D1 = 0, stringsAsFactors = FALSE), df_co, c("A1","D1"), c("A1","D1"))
                p_cli <- .parse_step04_cli_fallback(c("--vouchers=b.csv","--max-k","6","--seed","99","--outline-only","--intraspecific-mode","--correct-allometry","false"), list(vouchers="a.csv", max_k=8L, seed=42L, outline_only=FALSE, intraspecific_mode=FALSE, correct_allometry="auto"))
                np_eii <- .compute_exact_mclust_params(c(1L,3L), 4L, default_model = "EII"); np_vvi <- .compute_exact_mclust_params(c(1L,3L), 4L, default_model = "VVI"); np_vvv <- .compute_exact_mclust_params(c(1L,3L), 4L, default_model = "VVV")
                rcsv <- file.path(tp, "rp.csv"); mcsv <- file.path(tp, "mp.csv")
                write.csv(data.frame(catalogNumber = c("C1","C2"), plant_individual_id = 0L, AR_inv = c(1.10, 1.45)), rcsv, row.names = FALSE)
                write.csv(data.frame(catalogNumber = c("C1","C2"), plant_individual_id = 0L, leaf_zone = "basal", petiole_length_mm = c(15, 28), blade_length_mm = c(30, 28), petiole_to_blade_ratio = c(0.5, 1.0)), mcsv, row.names = FALSE)
                ap <- merge_manifest_petiole_traits_by_individual(merge_reproductive_traits_by_individual(data.frame(catalogNumber = c("C1","C2"), plant_individual_id = 0L, AR_inv = c(1.10, NA_real_), petiole_length_mm = c(15, NA_real_), blade_length_mm = c(30, NA_real_), petiole_to_blade_ratio = c(0.5, NA_real_), stringsAsFactors = FALSE), rcsv), mcsv)

                # 2. Uncalibrated mm masking, trait integration, constant rejection, collinearity determinism, & intraspecific gmm_cols
                z12 <- seq(-0.4, 0.4, length.out = 12L); sp2 <- rep(c("Packera aurea","Packera dubia"), each = 12L); cal2 <- c(rep(TRUE,6L), rep(FALSE,6L), rep(TRUE,6L), rep(FALSE,6L))
                df_cal <- data.frame(catalogNumber = sprintf("UC_%02d", 1:24), plant_individual_id = 0L, species_standardized = sp2, scientificName = sp2, determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", authority_weight = 1.0, spatial_balance_weight = 1.0, is_calibrated_mm = cal2, scale_source = ifelse(cal2, "ruler_calibrated", rep(c("uncalibrated","tick_lattice_unboxed"), length.out = 24L)), decimalLatitude = seq(34.5, 38.0, length.out = 24L), decimalLongitude = seq(-83.0, -77.5, length.out = 24L), petiole_length_mm = seq(15, 38, length.out = 24L), blade_length_mm = seq(25, 48, length.out = 24L), lamina_trace_length_mm = seq(35, 58, length.out = 24L), plant_height_cm = seq(22, 45, length.out = 24L), log_centsize = seq(2.4, 3.6, length.out = 24L), centroid_size = 10^seq(2.4, 3.6, length.out = 24L), area_mm2 = seq(220, 680, length.out = 24L), PC1 = ifelse(sp2 == "Packera aurea", -2.5, 2.5) + rep(z12, 2L), PC2 = rep(c(-0.3, 0.3), 12L) + 0.4 * rep(z12, 2L), PC3 = rep(c(0.25, 0.25, -0.25, -0.25), 6L), ECT_PC1 = ifelse(sp2 == "Packera aurea", -2.0, 2.0) + 0.5 * rep(z12, 2L), ECT_PC2 = rep(c(0.3, -0.3), 12L), ECT_PC3 = rep(c(-0.2, -0.2, 0.2, 0.2), 6L), solidity = ifelse(sp2 == "Packera aurea", 0.88, 0.64) + 0.03 * rep(z12, 2L), is_dissected = FALSE, basal_cordate_index = ifelse(sp2 == "Packera aurea", 0.35, 0.12) + 0.05 * rep(z12, 2L), AR_inv = ifelse(sp2 == "Packera aurea", 1.25, 1.65) + 0.08 * rep(z12, 2L), radiate_head_fraction = ifelse(sp2 == "Packera aurea", 0.90, 0.20) + 0.05 * rep(z12, 2L), blade_cie_l_q85_sheet_delta = ifelse(sp2 == "Packera aurea", -18.0, -7.0) + 1.5 * rep(z12, 2L), stringsAsFactors = FALSE)
                df_msk <- mask_uncalibrated_step04_mm_cols(df_cal)
                phys_c <- c("petiole_length_mm","blade_length_mm","lamina_trace_length_mm","plant_height_cm","log_centsize","centroid_size","area_mm2")
                diml_c <- c("PC1","PC2","PC3","ECT_PC1","ECT_PC2","ECT_PC3","solidity","basal_cordate_index","AR_inv","radiate_head_fraction","blade_cie_l_q85_sheet_delta")
                prep_u <- prepare_step04_standardized_features(df_msk, c("PC1","PC2","PC3"), outline_only = FALSE)
                gmm_u <- run_gmm_cluster_analysis(prep_u$df, prep_u$gmm_cols, max_k = 3L, use_clustvarsel = FALSE, intraspecific_mode = FALSE, seed = 42L)
                cda_u <- run_canonical_discriminant_analysis(prep_u$df, prep_u$cda_cols, c("Packera aurea","Packera dubia"), gmm_res = gmm_u, intraspecific_mode = FALSE)

                set.seed(33L); Q3 <- qr.Q(qr(matrix(rnorm(480L), 40L, 12L))); t_con <- 0.999 + rnorm(40L, 0, 1e-4); t_var <- rep(c(0.55, 0.85), each = 20L) + rnorm(40L, 0, 0.02)
                df_f3 <- data.frame(catalogNumber = sprintf("F3_%02d", 1:40), plant_individual_id = 0L, species_standardized = rep(c("Packera aurea","Packera dubia"), each = 20L), authority_weight = 1.0, spatial_balance_weight = 1.0, morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, scale_source = "ruler_calibrated", PC1 = 2.4*Q3[,1], PC2 = 1.8*Q3[,2], PC3 = 1.2*Q3[,3], ECT_PC1 = 2.5*Q3[,4], ECT_PC2 = 2.0*Q3[,5], ECT_PC3 = 1.6*Q3[,6], basal_cordate_index = 0.25+0.70*Q3[,7], blade_cie_l_q85_sheet_delta = -14+40*Q3[,8], log1p_capitulum_count = round(log1p(pmax(1, 14+20*Q3[,9])), 5), radiate_head_fraction = pmin(1, pmax(0, 0.5+2.2*Q3[,9])), terminal_lobe_area_frac = t_con, log_centsize = 3+2*Q3[,10], petiole_length_mm = 25+40*Q3[,11], plant_height_cm = 35+50*Q3[,12], lamina_trace_length_mm = 45+30*Q3[,11], q25_solidity = c(rep(0.80, 20L), seq(0.55, 0.90, length.out = 20L)), stringsAsFactors = FALSE)
                df_f3$terminal_lobe_area_frac_std <- as.numeric(scale(t_con))
                df_col <- data.frame(PC1 = Q3[,1], PC2 = Q3[,2], ECT_PC1 = 3*Q3[,4], ECT_PC1_std = as.numeric(scale(Q3[,4]))*0.999, q25_solidity = 0.85+0.01*Q3[,4], q25_solidity_std = as.numeric(scale(Q3[,4]))*1.001, basal_cordate_index = 0.25+0.7*Q3[,7], basal_cordate_index_std = as.numeric(scale(Q3[,7]))*0.999, blade_cie_l_norm = 0.7+0.01*Q3[,7], blade_cie_l_norm_std = as.numeric(scale(Q3[,7]))*1.001)
                cab <- c("q25_solidity_std","ECT_PC1_std","blade_cie_l_norm_std","basal_cordate_index_std")
                pr_ab <- prune_collinear_dissection_scalars(df_col, c("PC1","PC2"), cab, group_vec = NULL, max_r = 0.75)
                pr_ba <- prune_collinear_dissection_scalars(df_col, c("PC1","PC2"), rev(cab), group_vec = NULL, max_r = 0.75)
                prep_f3 <- prepare_step04_standardized_features(df_f3, c("PC1","PC2","PC3"), outline_only = FALSE)
                prep_ol <- prepare_step04_standardized_features(df_f3, c("PC1","PC2","PC3"), outline_only = TRUE)
                prep_in <- prepare_step04_standardized_features(df_f3, c("PC1","PC2","PC3"), outline_only = FALSE, intraspecific_mode = TRUE)

                # 3. Plasticity collapse (K=1) vs segregated (K=2), skewed unimodal ICL/LRT, sequential K=3->2 & non-chaining ridgeline, nested LRT, Kish BF
                set.seed(20261109); n_sym <- 48L; p_sh <- rexp(n_sym, 1) - 1
                df_sym <- data.frame(catalogNumber = sprintf("S_%02d", 1:n_sym), plant_individual_id = 0L, species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", decimalLatitude = rep(c(31.5,33.8,35.9,38.4), length.out = n_sym) + rnorm(n_sym,0,0.02), decimalLongitude = rep(c(-93.2,-84.1,-79.0,-76.1), length.out = n_sym) + rnorm(n_sym,0,0.02), regional_group = rep(c("South_Central_Plains","Piedmont","Piedmont","Middle_Atlantic_Coastal_Plain"), length.out = n_sym), solidity = 0.88, is_dissected = FALSE, PC1 = 1.6*p_sh + rnorm(n_sym,0,0.25), PC2 = -0.8*p_sh + rnorm(n_sym,0,0.25), PC3 = rnorm(n_sym,0,0.20), stringsAsFactors = FALSE)
                gmm_sym <- run_gmm_cluster_analysis(df_sym, c("PC1","PC2","PC3"), max_k = 4L, intraspecific_mode = TRUE)
                cda_sym <- run_canonical_discriminant_analysis(df_sym, c("PC1","PC2","PC3"), "Packera dubia", gmm_res = gmm_sym, intraspecific_mode = TRUE)
                df_geo <- df_sym; wm <- df_geo$decimalLongitude < -88; df_geo$PC1 <- ifelse(wm, -3.2, 2.2) + rnorm(n_sym,0,0.3); df_geo$PC2 <- ifelse(wm, 1.8, -1.2) + rnorm(n_sym,0,0.3)
                gmm_geo <- run_gmm_cluster_analysis(df_geo, c("PC1","PC2","PC3"), max_k = 4L, intraspecific_mode = TRUE)
                rl_u <- .compute_ridgeline_valley_ratio(0.5, c(0,0), diag(2), 0.5, c(0.6,0), diag(2)); rl_b <- .compute_ridgeline_valley_ratio(0.5, c(-3,0), diag(2)*0.25, 0.5, c(3,0), diag(2)*0.25)

                set.seed(202611L); z1_g <- rnorm(72L)
                mk_gd <- function(pc1_v) data.frame(catalogNumber = sprintf("G_%02d", 1:72), plant_individual_id = 1L, species_standardized = "Packera dubia", scientificName = "Packera dubia", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.75, is_dissected = FALSE, exsiccatae_key = paste0("EX_", 1:72), PC1 = pc1_v, PC2 = rnorm(72L), PC3 = rnorm(72L), stringsAsFactors = FALSE)
                gmm_unim <- run_gmm_cluster_analysis(mk_gd(exp(0.55 * z1_g) - exp((0.55^2)/2)), c("PC1","PC2","PC3"), max_k = 4L, use_clustvarsel = FALSE, intraspecific_mode = TRUE, seed = 202611L)
                gmm_sep2 <- run_gmm_cluster_analysis(mk_gd(c(rnorm(36L, -3.8, 0.9), rnorm(36L, 3.8, 0.9))), c("PC1","PC2","PC3"), max_k = 4L, use_clustvarsel = FALSE, intraspecific_mode = TRUE, seed = 202611L)

                run_s3 <- function(Xm) {{ ic <- compute_gmm_icl_profile(Xm, data.frame(K = 1:3, BIC = c(0,0,0)), modelNames = "EEI", seed = 42L); gm <- ic$Classification_Entropy[2L] + ic$Classification_Entropy[3L] - 0.25; b <- c(-500, -500 + gm, -500 + gm + 0.5); set.seed(42L); f3 <- mclust::Mclust(Xm, G = 3L, modelNames = "EEI", verbose = FALSE); p3 <- stats::predict(f3, newdata = Xm); apply_gmm_icl_bootstrap_gate(Xm, Xm, data.frame(K = 1:3, BIC = b, BIC_EEI = b), best_k = 3L, best_name = "EEI", cls_sub = as.integer(p3$classification), unc_sub = as.numeric(p3$uncertainty), modelNames = "EEI", is_intra_gmm = TRUE, seed = 42L, z_eval_mat = as.matrix(p3$z)) }}
                set.seed(501L); gs_sep <- run_s3(cbind(c(rnorm(40L, -4, 0.7), rnorm(40L, 4, 0.7)), rnorm(80L, 0, 0.7)))
                set.seed(505L); zq90 <- stats::qnorm(stats::ppoints(90L)); ys180 <- rnorm(180L); ys180[1:90] <- ys180[1:90] - mean(ys180[1:90]); ys180[91:180] <- ys180[91:180] - mean(ys180[91:180])
                X_sad <- cbind(c(-1.3 + zq90, 1.3 + zq90), ys180); gs_sad <- run_s3(X_sad); mrg_sad <- merge_plastic_gmm_components_ridgeline(X_sad, X_sad, gs_sad$z_eval_mat, gs_sad$z_eval_mat, intraspecific_mode = TRUE)
                set.seed(909L); X_nc <- rbind(cbind(rnorm(35,-3.5,0.45), rnorm(35,0,0.45)), cbind(rnorm(35,-2.5,0.45), rnorm(35,0,0.45)), cbind(rnorm(35,3.5,0.45), rnorm(35,0,0.45)))
                f_nc <- mclust::Mclust(X_nc, G = 3L, modelNames = "EII", verbose = FALSE); mrg_nc <- merge_plastic_gmm_components_ridgeline(X_nc, X_nc, as.matrix(predict(f_nc, newdata = X_nc)$z), as.matrix(predict(f_nc, newdata = X_nc)$z), intraspecific_mode = TRUE)
                bt_k <- data.frame(K = 1:3, BIC = c(-400,-350,-340), stringsAsFactors = FALSE); bf_h <- .finalize_gmm_bic_table(bt_k, 3L, 3L, "VVI", 100, 0.5, 3L, NULL, FALSE, FALSE); bf_f <- .finalize_gmm_bic_table(bt_k, 3L, 3L, "VVI", 100, 1.0, 3L, NULL, FALSE, FALSE)
                set.seed(505L); X_lrt <- rbind(matrix(rnorm(90,-2.5,0.6), 30L, 3L), matrix(rnorm(90,2.5,0.6), 30L, 3L))
                lrt_12 <- run_gmm_pair_bootstrap_lrt(X_lrt, 1L, 2L, c("EEI","VVI","EEE","VVV"), B = 19L, seed = 42L); exp_m1 <- .resolve_nested_null_model_r(lrt_12$alt_model, 1L)
                lrt_23 <- run_gmm_pair_bootstrap_lrt(X_lrt, 2L, 3L, c("EEI","VVI","EEE","VVV"), B = 9L, seed = 42L)

                # 4. Multi-island shared subspace (G>=2 & G==1), SQLite all-ECT ingestion & spatial_balance_weight persistence, g=1 NA LOOCV, K=1 CLEAN
                df_mi <- df_cal[c(1:12, 13:24, 24L, 12L), , drop = FALSE]; rownames(df_mi) <- NULL; df_mi$catalogNumber <- sprintf("MI2_%02d", 1:26); df_mi$is_calibrated_mm <- TRUE; df_mi$scale_source <- "ruler_calibrated"
                df_mi$type_status <- ""; df_mi$is_type_specimen <- FALSE; df_mi$type_status[c(1L, 13L)] <- "Holotype"; df_mi$is_type_specimen[c(1L, 13L)] <- TRUE
                df_mi[25:26, c("PC1","PC2","PC3")] <- NA_real_; df_mi$ECT_PC1[25:26] <- c(2.45, -1.55); df_mi$ECT_PC2[25:26] <- c(-0.75, 0.75); df_mi$ECT_PC3[25:26] <- c(0.55, -0.55); df_mi$solidity[25:26] <- c(0.56, 0.80)
                prep_mi <- prepare_step04_standardized_features(df_mi, c("PC1","PC2","PC3"), outline_only = FALSE)
                gmm_mi <- run_gmm_cluster_analysis(prep_mi$df, prep_mi$gmm_cols, max_k = 3L, use_clustvarsel = FALSE, intraspecific_mode = FALSE, seed = 42L)
                cda_mi <- run_canonical_discriminant_analysis(prep_mi$df, prep_mi$cda_cols, c("Packera aurea","Packera dubia"), gmm_res = gmm_mi, intraspecific_mode = FALSE)
                sh_mi <- project_shared_subspace_step04(prep_mi$df, cda_mi, gmm_mi, c("PC1","PC2","PC3"))
                tc_mi <- compute_type_specimen_morph_control(prep_mi$df, sh_mi$cda_res$X_proj, sh_mi$cda_res$S_reg, sh_mi$cda_res, sh_mi$gmm_res)
                df_g1 <- df_mi[c(13:24, 13:16, 25:26), , drop = FALSE]; rownames(df_g1) <- NULL; df_g1$catalogNumber <- sprintf("G1_%02d", 1:18); df_g1$species_standardized <- "Packera dubia"; df_g1$scientificName <- "Packera dubia"
                df_g1$PC1[1:16] <- seq(-0.6, 0.6, length.out = 16L); df_g1$PC2[1:16] <- rep(c(-0.3, 0.3), 8L); df_g1$PC3[1:16] <- rep(c(-0.2,-0.2,0.2,0.2), 4L); df_g1$ECT_PC1[1:16] <- seq(-0.5,0.5,length.out=16L); df_g1$ECT_PC2[1:16] <- rep(c(0.25,-0.25),8L); df_g1$ECT_PC3[1:16] <- rep(c(-0.2,-0.2,0.2,0.2),4L)
                df_g1[17:18, c("PC1","PC2","PC3")] <- NA_real_; df_g1$ECT_PC1[17:18] <- c(1.6, -1.5); df_g1$ECT_PC2[17:18] <- c(-1.1, 1.2); df_g1$solidity[17:18] <- c(0.50, 0.78)
                prep_g1 <- prepare_step04_standardized_features(df_g1, c("PC1","PC2","PC3"), outline_only = FALSE)
                gmm_g1 <- list(classification = c(rep(1L, 16L), NA_integer_, NA_integer_), uncertainty = c(rep(0.0, 16L), NA_real_, NA_real_), best_k = 1L, selected_features = prep_g1$gmm_cols)
                cda_g1 <- run_canonical_discriminant_analysis(prep_g1$df, prep_g1$cda_cols, "Packera dubia", gmm_res = gmm_g1, intraspecific_mode = TRUE)
                sh_g1 <- project_shared_subspace_step04(prep_g1$df, cda_g1, gmm_g1, c("PC1","PC2","PC3"))
                ar_k1 <- .format_step04_anchor_audit_reason(1L, data.frame(species_standardized = "Packera dubia", determiner_tier = "Tier_3_Bronze", stringsAsFactors = FALSE), list(is_intraspecific_mode = TRUE, anchor_tier_source = "Passive_Projected", self_morph_mahal_d2 = 4.0, self_morph_df = 3L), "Packera dubia", "Morphotype_K1", 1.0, FALSE)
                Sys.setenv(PLANTMATICS_DB_PATH = "{db_p.as_posix()}", PACKERA_DB_PATH = "{db_p.as_posix()}", RUN_ID = "{RUN_MI}")
                out_sql <- run_gmm_morphotools_pipeline(list(vouchers = "{v_mi.as_posix()}", harmonics = file.path("{mi_d.as_posix()}", "missing.csv"), reproductive = "", outline_only = FALSE, correct_allometry = "false", allometry_report = file.path("{mi_d.as_posix()}", "al.csv"), allometry_pairwise = "", allometry_plot = "", use_clustvarsel = FALSE, output_flags = file.path("{mi_d.as_posix()}", "fl.csv"), output_plot = "", output_report = file.path("{mi_d.as_posix()}", "gm.csv"), output_batch_audit = file.path("{mi_d.as_posix()}", "ba.csv"), max_k = 3L, num_pcs = 3L, permutations = 19L, seed = 42L, intraspecific_mode = FALSE, focal_taxon = ""))
                df_p9 <- out_sql[order(out_sql$catalogNumber), , drop = FALSE][1:4, , drop = FALSE]; df_p9$spatial_balance_weight <- c(0.375, 1.625, 0.8125, 1.1875)
                ok_p9 <- persist_step04_to_sqlite(df_p9, vouchers_path = "{v_mi.as_posix()}", run_id = "{RUN_P9}")
                Sys.unsetenv(c("PLANTMATICS_DB_PATH", "PACKERA_DB_PATH", "RUN_ID"))

                # 5. Run-scoped Mondrian conformal OSR + cross-run PC sign-flip invariance + soft Student-t weights + Wilson-Hilferty z
                db_osr <- file.path(tp, "osr_scope.sqlite"); con <- DBI::dbConnect(RSQLite::SQLite(), db_osr)
                DBI::dbWriteTable(con, "pipeline_runs", data.frame(run_id = c("old_hist", "dubia_test/01_eastern_discovery"), start_timestamp = c("2026-01-01T00:00:00", "2026-12-03T10:00:00"), end_timestamp = c("2026-01-01T01:00:00", "2026-12-03T11:00:00"), stringsAsFactors = FALSE), overwrite = TRUE)
                DBI::dbWriteTable(con, "otu_morphometrics", rbind(
                  data.frame(run_id = "dubia_test/01_eastern_discovery", catalogNumber = paste0("AN_", 1:8), species_standardized = "Packera anonyma", authority_weight = 1.0, morph_tier_source = "Basal_Rosette", PC1 = rnorm(8,9,0.1), PC2 = rnorm(8,-9,0.1), A1 = rnorm(8,-0.92,0.01), A2 = rnorm(8,0.12,0.005), D1 = rnorm(8,0.35,0.01), D2 = rnorm(8,-0.08,0.005), solidity = rnorm(8,0.88,0.01), dissection_index = rnorm(8,1.25,0.03)),
                  data.frame(run_id = "dubia_test/01_eastern_discovery", catalogNumber = paste0("AU_", 1:8), species_standardized = "Packera aurea", authority_weight = 1.0, morph_tier_source = "Basal_Rosette", PC1 = rnorm(8,-9,0.1), PC2 = rnorm(8,9,0.1), A1 = rnorm(8,-1.35,0.01), A2 = rnorm(8,-0.18,0.005), D1 = rnorm(8,0.68,0.01), D2 = rnorm(8,0.14,0.005), solidity = rnorm(8,0.82,0.01), dissection_index = rnorm(8,1.45,0.03))
                ), overwrite = TRUE)
                rid_hit <- resolve_osr_reference_run_ids_r(con, "dubia_test/03_intraspecific_clean"); rid_lat <- resolve_osr_reference_run_ids_r(con, "unrelated_xyz"); DBI::dbDisconnect(con)
                Sys.setenv(PLANTMATICS_DB_PATH = db_osr, PACKERA_DB_PATH = db_osr)
                df_q <- data.frame(catalogNumber = paste0("Q_", 1:6), species_standardized = "Packera dubia", PC1 = rnorm(6,-9,0.1), PC2 = rnorm(6,9,0.1), A1 = rnorm(6,-0.92,0.01), A2 = rnorm(6,0.12,0.005), D1 = rnorm(6,0.35,0.01), D2 = rnorm(6,-0.08,0.005), solidity = rnorm(6,0.88,0.01), dissection_index = rnorm(6,1.25,0.03), stringsAsFactors = FALSE)
                osr_flip <- compute_type_specimen_morph_control(df_q, as.matrix(df_q[, c("PC1","PC2")]), S_reg = diag(2), taxon_col = "species_standardized"); Sys.unsetenv(c("PLANTMATICS_DB_PATH", "PACKERA_DB_PATH"))

                set.seed(101L); X_ref <- rbind(matrix(rt(360L, 3), 120L, 3L), matrix(rt(360L, 3) + 8, 120L, 3L)); X_ev <- rbind(matrix(rt(300L, 3), 100L, 3L), matrix(rnorm(30L, -14, 0.5), 10L, 3L))
                p_conf <- compute_mondrian_conformal_osr_p_r(cbind(rowSums(X_ev^2), rowSums((X_ev - 8)^2)), X_ref, c(rep("Packera dubia", 120L), rep("Packera aurea", 120L)), c("Packera dubia", "Packera aurea"), diag(3L))
                d2_cf <- matrix(c(1:9, 4.5), ncol = 1L); cf_m <- compute_mondrian_conformal_from_d2_r(d2_cf, "SpA", rep("SpA", 10L), active_mask = c(rep(TRUE, 9L), FALSE), min_cal_n = 8L, centroid_is_sample_mean = TRUE); cf_e <- compute_mondrian_conformal_from_d2_r(d2_cf, "SpA", rep("SpA", 10L), active_mask = c(rep(TRUE, 9L), FALSE), min_cal_n = 8L, centroid_is_sample_mean = FALSE)
                zw <- chisq_wilson_hilferty_z_r(stats::qchisq(0.99, df = c(2, 8)), c(2, 8))
                set.seed(202L); X_t5 <- matrix(rt(240L, 5), 80L, 3L); X_t5[80L, ] <- c(35, -30, 28)
                st_f <- fit_student_t_loc_scatter_r(X_t5, 5); st_s <- fit_student_t_loc_scatter_r(X_t5[1:4, , drop = FALSE], 5); wt_f <- compute_student_t_anchor_weights_r(X_t5, st_f$center, st_f$scale_mat, 5, 0.001)
                # 6. Besag-Clifford wave curtain decision parity + hybrid >30-deme deterministic K=20 shrinkage CDA CV
                set.seed(811L); X_uni <- matrix(rnorm(180L), 60L, 3L)
                lrt_bc_sep <- run_gmm_pair_bootstrap_lrt(X_lrt, 1L, 2L, "EII", B = 99L, seed = 42L)
                lrt_bc_uni <- run_gmm_pair_bootstrap_lrt(X_uni, 1L, 2L, "EII", B = 99L, seed = 42L)
                set.seed(812L); n_dm <- 36L
                X_hyb <- rbind(matrix(rnorm(n_dm * 3L, -2.5, 0.6), n_dm, 3L), matrix(rnorm(n_dm * 3L, 2.5, 0.6), n_dm, 3L))
                y_hyb <- c(rep("Packera aurea", n_dm), rep("Packera dubia", n_dm))
                cdf_hyb <- data.frame(latitude = seq(33.0, 40.2, length.out = 2L * n_dm), longitude = rep(c(-83.0, -79.0), n_dm), stringsAsFactors = FALSE)
                cv_hyb1 <- compute_weighted_shrinkage_cda_loocv(X_hyb, y_hyb, coords_df = cdf_hyb)
                cv_hyb2 <- compute_weighted_shrinkage_cda_loocv(X_hyb, y_hyb, coords_df = cdf_hyb)
                perf_s04_ok <- (lrt_bc_sep$p_value < 0.05) && (lrt_bc_uni$p_value >= 0.05) && (lrt_bc_uni$n_boot_valid < 99L) && is.finite(cv_hyb1) && (cv_hyb1 > 0.85) && identical(cv_hyb1, cv_hyb2)
                # 7. Step 04 Dual-Stream: tandem-free clustvarsel, spatial MSR Gaussian-field bootstrap LRT (1-vs-4 parity), & Stream A confirmatory CDA
                if (!exists("select_step04_stream_b_gmm_matrix_r", mode = "function")) source("scripts/morphometrics/step04_dual_stream_utils.R")
                set.seed(813L); n_ds <- 48L
                lat_ds <- seq(33.0, 41.0, length.out = n_ds); lon_ds <- seq(-84.0, -76.0, length.out = n_ds)
                sub_ds <- data.frame(catalogNumber = sprintf("DS_%02d", seq_len(n_ds)), species_standardized = "Packera dubia", decimalLatitude = lat_ds, decimalLongitude = lon_ds, voucher_ploidy_level = c(rep("2x", 24L), rep("4x", 24L)), ploidy_confidence_tier = rep("C1", n_ds), t_diag = c(rnorm(24L, -3.0, 0.5), rnorm(24L, 3.0, 0.5)), t_diag2 = c(rnorm(24L, -2.5, 0.6), rnorm(24L, 2.5, 0.6)), t_noise = rnorm(n_ds, 0.0, 4.0), stringsAsFactors = FALSE)
                sb_sel <- select_step04_stream_b_gmm_matrix_r(as.matrix(sub_ds[, c("t_diag", "t_diag2", "t_noise"), drop = FALSE]), sub_ds, sub_ds, rep(TRUE, n_ds), character(0), rep(FALSE, n_ds), seq_len(n_ds), NULL, TRUE, TRUE, 4L, 42L)
                X_cline_m <- cbind(scale(lat_ds) * 2.5 + rnorm(n_ds, 0, 0.4), scale(lon_ds) * 2.2 + rnorm(n_ds, 0, 0.4))
                X_step_m <- cbind(c(rnorm(24L, -3.5, 0.45), rnorm(24L, 3.5, 0.45)), c(rnorm(24L, -2.5, 0.45), rnorm(24L, 2.5, 0.45)))
                Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
                msr_cl <- run_spatial_msr_gmm_bootstrap_lrt_r(X_cline_m, sub_ds, g_null = 1L, g_alt = 2L, modelNames = "EII", B = 49L, seed = 42L)
                msr_st1 <- run_spatial_msr_gmm_bootstrap_lrt_r(X_step_m, sub_ds, g_null = 1L, g_alt = 2L, modelNames = "EII", B = 49L, seed = 42L)
                Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
                msr_st4 <- run_spatial_msr_gmm_bootstrap_lrt_r(X_step_m, sub_ds, g_null = 1L, g_alt = 2L, modelNames = "EII", B = 49L, seed = 42L)
                Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
                sub_ds$infraspecific_taxon <- c(rep("var. typical", 24L), rep("var. woolly", 24L))
                sa_csv <- file.path(tp, "morph_stream_a_hypotheses.csv")
                sa_res <- run_step04_stream_a_confirmatory_cda_r(sub_ds, c("t_diag", "t_diag2", "t_noise"), out_csv = sa_csv, n_perm = 49L, seed = 42L, demo = TRUE)
                # 7b. 1D Delta-BIC pre-filter retains 20%-minority zero-inflated wool over 18 flat noise cols & 16D Fisher ridgeline preserves bimodal clusters
                set.seed(814L); n_bi <- 100L
                X_18 <- matrix(runif(n_bi * 18L, -1, 1), nrow = n_bi, ncol = 18L, dimnames = list(NULL, paste0("noise_", 1:18)))
                wool_v <- c(rep(0.0, 80L), rnorm(20L, 4.5, 0.3)); X_19 <- scale(cbind(X_18, vest_white_wool_frac_std = wool_v))
                keep_bi <- .s04_select_bimodal_organ_pool(X_19, seq_len(n_bi), max_cols = 16L, seed = 42L)
                X_16d <- rbind(cbind(rnorm(40L, -3.2, 0.45), matrix(rnorm(40L * 15L, 0, 0.5), 40L, 15L)), cbind(rnorm(40L, 3.2, 0.45), matrix(rnorm(40L * 15L, 0, 1.8), 40L, 15L)))
                P_16d <- rbind(cbind(rep(0.99, 40L), rep(0.01, 40L)), cbind(rep(0.01, 40L), rep(0.99, 40L)))
                mrg_16d <- merge_plastic_gmm_components_ridgeline(X_16d, X_16d, P_16d, P_16d, intraspecific_mode = TRUE)
                dual_s04_ok <- isTRUE(sb_sel$bypassed_mfa) && isTRUE(length(sb_sel$selected_cols) >= 1L) && ("t_diag" %in% sb_sel$selected_cols) && !is.null(msr_cl) && !is.null(msr_st1) && identical(msr_st1$boot_method, "spatial_msr_gaussian_field") && (msr_st1$p_value < 0.05) && (msr_cl$p_value > msr_st1$p_value) && identical(msr_st1$p_value, msr_st4$p_value) && file.exists(sa_csv) && nrow(sa_res) >= 2L && all(c("cytotype_c1_c2", "recognized_infraspecific") %in% sa_res$hypothesis_family) && sa_res$stream_a_verdict[sa_res$hypothesis_family == "recognized_infraspecific"][1L] == "Morphologically_Diagnosable" && ("vest_white_wool_frac_std" %in% keep_bi) && (mrg_16d$best_k == 2L)

                res <- list(
                  het_cli_ok = abs(s_mx$solidity[1L] - 0.91) < 1e-6 && abs(s_mx$A1[1L] - 1.01) < 1e-6 && abs(s_co$solidity[1L] - 0.50) < 1e-6 && abs(s_co$A1[1L] - 0.42) < 1e-6 && p_cli$vouchers == "b.csv" && p_cli$max_k == 6L && isTRUE(p_cli$outline_only) && np_eii[2L] < np_vvi[2L] && np_vvi[2L] < np_vvv[2L] && abs(ap$AR_inv[2L] - 1.45) < 1e-6 && abs(ap$petiole_length_mm[2L] - 28.0) < 1e-6,
                  uncal_ok = all(vapply(phys_c, function(c) all(is.na(df_msk[[c]][!cal2])) && all(is.finite(df_msk[[c]][cal2])), logical(1L))) && max(vapply(diml_c, function(c) max(abs(df_msk[[c]] - df_cal[[c]])), numeric(1L))) == 0 && all(!is.na(gmm_u$classification[!cal2])) && all(as.logical(cda_u$is_active[!cal2])),
                  traits = list(const_rej = !("terminal_lobe_area_frac_std" %in% filter_biologically_variable_dissection_scalars(df_f3, "terminal_lobe_area_frac_std")), var_ret = "terminal_lobe_area_frac_std" %in% filter_biologically_variable_dissection_scalars(data.frame(terminal_lobe_area_frac = t_var, terminal_lobe_area_frac_std = as.numeric(scale(t_var))), "terminal_lobe_area_frac_std"), pr_ab = as.character(pr_ab), pr_ba = as.character(pr_ba), gmm_c = as.character(prep_f3$gmm_cols), cda_c = as.character(prep_f3$cda_cols), ol_c = as.character(prep_ol$cda_cols), in_gmm = as.character(prep_in$gmm_cols), ar_lbl = as.character(format_morph_trait_labels("AR_inv")[1L])),
                  gmm_ok = gmm_sym$best_k == 1L && all(cda_sym$predicted_taxon == "Morphotype_K1") && gmm_geo$best_k >= 2L && (rl_u$n_modes == 1L || rl_u$ridge_ratio >= 0.45) && rl_b$n_modes >= 2L && rl_b$ridge_ratio < 0.10 && gmm_unim$best_k == 1L && gmm_sep2$best_k == 2L && gmm_sep2$bic_table$Delta_ICL_vs_Null[gmm_sep2$bic_table$K == 2L] > 0 && gmm_sep2$bic_table$Boot_LRT_P_K1_vs_K2[gmm_sep2$bic_table$K == 2L] < 0.05 && gs_sep$best_k == 2L && gs_sad$best_k == 2L && isTRUE(mrg_sad$merged_any) && mrg_sad$best_k == 1L && mrg_nc$best_k == 2L && all(bf_h$BayesFactor_vs_Null[2:3] < bf_h$Two_Delta_BIC[2:3]) && max(abs(bf_f$BayesFactor_vs_Null[2:3] - bf_f$Two_Delta_BIC[2:3])) < 1e-4 && lrt_12$lrt_stat > 20 && lrt_12$p_value < 0.10 && (lrt_12$null_model %in% c(exp_m1, sub("^EE","XX",exp_m1), sub("^E","X",exp_m1))) && identical(lrt_23$null_model, lrt_23$alt_model) && lrt_23$lrt_stat >= 0,
                  mi_ok = is.list(sh_mi$cda_res$shared_subspace) && all(is.na(sh_mi$cda_res$X_proj[25:26, "PC1"])) && tc_mi$min_congener_mahal_d2[25L] > tc_mi$type_morph_mahal_d2[25L] && cda_g1$grouping_col[1L] == "Morphotype_K1" && is.na(cda_g1$loocv_accuracy) && all(is.finite(sh_g1$cda_res$self_morph_mahal_d2[17:18])) && !isTRUE(ar_k1$flag) && ar_k1$triage == "CLEAN" && nrow(out_sql) == 16L && all(is.finite(as.numeric(out_sql$can1))) && isTRUE(ok_p9),
                  osr_ok = !any(c("ECT_PC1","ECT_PC2") %in% STEP04_OSR_NON_SVD_COLS) && identical(rid_hit, "dubia_test/01_eastern_discovery") && identical(rid_lat, "dubia_test/01_eastern_discovery") && all(osr_flip$min_congener_taxon == "Packera anonyma") && mean(p_conf[1:100] < 0.05) <= 0.10 && all(p_conf[101:110] < 0.05) && cf_m[10L] > cf_e[10L] && abs(zw[1L] - zw[2L]) < 0.08 && !is.null(st_f$scale_mat) && !is.null(st_s$scale_mat) && mean(!wt_f$is_extreme[1:79]) >= 0.90 && isTRUE(wt_f$is_extreme[80L]) && wt_f$weights[80L] < 0.05,
                  perf_s04_ok = isTRUE(perf_s04_ok),
                  dual_s04_ok = isTRUE(dual_s04_ok)
                )
                jsonlite::write_json(res, "{out_json.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
                """,
                encoding="utf-8",
            )
            proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step04", cwd=PROJECT_ROOT, skip_figures=True)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            d = json.loads(out_json.read_text(encoding="utf-8"))
            for k in ("het_cli_ok", "uncal_ok", "gmm_ok", "mi_ok", "osr_ok", "perf_s04_ok", "dual_s04_ok"):
                self.assertTrue(bool(d[k]), f"Failed block {k}: {d}")
            tr = d["traits"]
            self.assertTrue(bool(tr["const_rej"]) and bool(tr["var_ret"]) and set(tr["pr_ab"]) == {"ECT_PC1_std", "basal_cordate_index_std"} and set(tr["pr_ba"]) == {"ECT_PC1_std", "basal_cordate_index_std"})
            self.assertTrue(all(re.match(r"^(PC[0-9]+|ECT_PC[0-9]+(_std)?)$", c) for c in tr["gmm_c"]) and {"basal_cordate_index_std", "log1p_capitulum_count_std"}.issubset(tr["cda_c"]) and "basal_cordate_index_std" not in tr["ol_c"] and "basal_cordate_index_std" in tr["in_gmm"] and "q25_solidity_std" not in tr["in_gmm"] and tr["ar_lbl"] == "Involucre Aspect Ratio (H / W)")
            conn = sqlite3.connect(str(db_p))
            try:
                self.assertEqual(int(conn.execute("PRAGMA user_version;").fetchone()[0]), PLANTMATICS_SCHEMA_USER_VERSION)
                p9_w = [float(r[1]) for r in conn.execute("SELECT catalogNumber, spatial_balance_weight FROM run_active_cohort WHERE run_id=? ORDER BY catalogNumber;", (RUN_P9,)).fetchall()]
                self.assertEqual(p9_w, [0.375, 1.625, 0.8125, 1.1875])
            finally:
                conn.close()

    def test_step04_hgb_and_student_t_bit_exact_1_vs_4_workers(self) -> None:
        from argparse import Namespace
        import os
        from unittest import mock
        import numpy as np
        import pandas as pd
        from scripts.morphometrics.step04_hgb_student_t_bridge import run_classify_mode
        from scripts.morphometrics.step04_student_t_gmm import run_student_t_ecm_file

        rng = np.random.default_rng(13)
        classes = ["Packera aurea", "Packera dubia", "Packera anonyma"]
        rows = [
            {
                "is_active": True, "species_standardized": sp, "eff_weight": 1.0 + 0.1 * (j % 3),
                "institutionCode": f"INST_{j % 6}", "spatial_block_id": f"BLK_{j % 5}", "regional_group": f"ECO_{j % 3}",
                "f1": float(rng.normal(ci * 2.2, 0.7)), "f2": float(rng.normal(-ci * 1.4, 0.8)),
                "f3": float(np.nan if j % 9 == 0 else rng.normal(ci * 0.8, 0.9)),
                "vis1": float(rng.normal(50.0 + ci * 4.0 + (j % 6), 2.5)),
            }
            for ci, sp in enumerate(classes) for j in range(24)
        ]
        meta = {"classes": classes, "hgb_cols": ["f1", "f2", "f3", "vis1"], "core_cols": ["f1", "f2", "vis1"], "vis_cols": ["vis1"], "seed": 42}
        with tempfile.TemporaryDirectory() as tmp:
            tp = Path(tmp)
            in_csv, meta_j = tp / "in.csv", tp / "meta.json"
            pd.DataFrame(rows).to_csv(in_csv, index=False)
            meta_j.write_text(json.dumps(meta), encoding="utf-8")
            out1, sum1, out4, sum4 = tp / "out1.csv", tp / "sum1.json", tp / "out4.csv", tp / "sum4.json"
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
                run_classify_mode(Namespace(input_csv=str(in_csv), meta_json=str(meta_j), output_csv=str(out1), summary_json=str(sum1), benchmark_csv="", threads=None))
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
                run_classify_mode(Namespace(input_csv=str(in_csv), meta_json=str(meta_j), output_csv=str(out4), summary_json=str(sum4), benchmark_csv="", threads=None))
            self.assertEqual(out1.read_text(encoding="utf-8"), out4.read_text(encoding="utf-8"))
            self.assertEqual(sum1.read_text(encoding="utf-8"), sum4.read_text(encoding="utf-8"))
            st_csv = tp / "st.csv"
            pd.DataFrame(np.vstack([rng.normal(-2.0, 0.6, (60, 3)), rng.normal(2.0, 0.6, (60, 3))]), columns=["c1", "c2", "c3"]).to_csv(st_csv, index=False)
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
                r1 = run_student_t_ecm_file(str(st_csv), str(tp / "st1.json"), max_k=3, seed=42)
            with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "4", "PACKERA_MAX_WORKERS": "4"}):
                r4 = run_student_t_ecm_file(str(st_csv), str(tp / "st4.json"), max_k=3, seed=42)
            self.assertEqual(r1, r4)


if __name__ == "__main__":
    unittest.main()
