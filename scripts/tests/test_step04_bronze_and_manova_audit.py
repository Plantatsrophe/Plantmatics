#!/usr/bin/env python3
"""Warm-R tests for Step 04 Bronze invariance, pure-Gold lock, MANOVA, >5 PC BH batch audit, SQLite idempotency, and MFA quarantine."""

from __future__ import annotations

import json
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
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db


def _seed_bronze_and_hidim(tmp_p: Path) -> dict[str, Path]:
    # 1. Bronze invariance + pure-Gold lock (N_Gold=15 vs N_Gold=6) + MANOVA + Blue_Ridge<3 exclusion
    rng = np.random.default_rng(314)
    specs = [
        ("Packera anonyma", "Piedmont", 35.9132, -79.0558, "NC", -5.5, -1.5, 20, 15),
        ("Packera dubia", "Middle_Atlantic_Coastal_Plain", 34.2257, -77.9447, "NC", 5.5, -1.5, 20, 15),
        ("Packera paupercula", "South_Central_Plains", 31.6035, -94.6555, "TX", 0.0, 5.0, 11, 6),
    ]
    rows, v_rows = [], []
    for s_idx, (sp, eco, lat0, lon0, st_c, c1, c2, n_v, n_g) in enumerate(specs):
        for j in range(n_v):
            cat = f"MANOVA_{s_idx}_{j:02d}"
            tier = "Tier_1_Gold" if j < n_g else ("Tier_2_Silver" if j < (n_g + 3) else "Tier_3_Bronze")
            cs = float(28.0 + 0.8 * j); lcs = float(np.log(cs))
            pc1, pc2 = float(c1 + 0.25 * (lcs - 3.4) + rng.normal(0, 0.25)), float(c2 + rng.normal(0, 0.25))
            rec = {"catalogNumber": cat, "plant_individual_id": 0, "basal_leaf_count": 3, "morph_tier_source": "Basal_Rosette", "species_raw": sp, "scientificName": sp, "determiner_tier": tier, "PC1": pc1, "PC2": pc2, "PC3": float(0.4 * s_idx + rng.normal(0, 0.15)), "PC4": float(rng.normal(0, 0.12)), "PC5": float(rng.normal(0, 0.10)), "foliar_variance": 0.02, "leaf_count": 3, "centroid_size": cs, "log_centsize": lcs, "is_calibrated_mm": True, "aspect_ratio": float(2.0 + 0.3 * s_idx + rng.normal(0, 0.05)), "solidity": float(0.89 + 0.02 * s_idx), "archetype_score": 0.94}
            for k in range(1, 13):
                rec[f"A{k}"] = float((-1.25 - 0.06 * pc1 + 0.03 * lcs) / k + rng.normal(0, 0.003)); rec[f"B{k}"] = 0.0; rec[f"C{k}"] = 0.0; rec[f"D{k}"] = float((0.46 + 0.05 * pc2 + 0.02 * lcs) / k + rng.normal(0, 0.003))
            rows.append(rec)
            v_rows.append({"catalogNumber": cat, "species_raw": sp, "determiner_tier": tier, "institutionCode": "NCU" if j % 2 == 0 else "BRIT", "stateProvince": st_c, "county": "", "regional_group": eco, "decimalLatitude": float(lat0 + rng.normal(0, 0.03)), "decimalLongitude": float(lon0 + rng.normal(0, 0.03)), "doy": 115 + j})
    for e_i, (rg_v, lv, lov) in enumerate((("Blue_Ridge", 35.5951, -82.5515), ("Blue_Ridge", 35.61, -82.54), ("", np.nan, np.nan), ("", np.nan, np.nan))):
        rows.append({**rows[0], "catalogNumber": f"MANOVA_EXTRA_{e_i:02d}", "determiner_tier": "Tier_1_Gold", "PC1": float(-5.4 + 0.1 * e_i), "PC2": float(-1.4 - 0.1 * e_i)})
        v_rows.append({"catalogNumber": f"MANOVA_EXTRA_{e_i:02d}", "species_raw": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU", "stateProvince": "NC", "county": "", "regional_group": rg_v, "decimalLatitude": lv, "decimalLongitude": lov, "doy": 120})

    for sub, pert in (("base", False), ("pert", True)):
        cd = tmp_p / sub; cd.mkdir(parents=True, exist_ok=True)
        df_h, df_v = pd.DataFrame(rows).copy(), pd.DataFrame(v_rows).copy()
        if pert:
            bm = df_h["determiner_tier"] == "Tier_3_Bronze"
            df_h.loc[bm, ["PC1", "PC2", "PC3"]] += 45.0; df_h.loc[bm, "log_centsize"] += 2.5
            for k in range(1, 13):
                df_h.loc[bm, f"A{k}"] += 0.5; df_h.loc[bm, f"D{k}"] -= 0.5
            df_v.loc[df_v["determiner_tier"] == "Tier_3_Bronze", "regional_group"] = "Blue_Ridge"
        df_h.to_csv(cd / "harm.csv", index=False); df_v.to_csv(cd / "vouch.csv", index=False)

    # 2. High-dim >5 PCs cohort (N_min=24)
    rng_h = np.random.default_rng(20260431)
    h_rows, hv_rows = [], []
    for s_idx, sp in enumerate(("Packera cymbalaria", "Packera hyperborea")):
        for j in range(24):
            cat, cs = f"HI_DIM_{s_idx}_{j:02d}", float(18.0 + 0.3 * j)
            rec = {"catalogNumber": cat, "plant_individual_id": 0, "basal_leaf_count": 3, "morph_tier_source": "Basal_Rosette", "species_raw": sp, "scientificName": sp, "determiner_tier": "Tier_1_Gold", "foliar_variance": 0.015, "leaf_count": 3, "centroid_size": cs, "log_centsize": float(np.log(cs)), "is_calibrated_mm": True, "aspect_ratio": float(1.55 + rng_h.normal(0, 0.02)), "solidity": 0.91, "archetype_score": 0.95}
            for p in range(1, 7):
                rec[f"PC{p}"] = float(rng_h.normal(2.5 if (s_idx == 0 and p == 1) else (-2.5 if (s_idx == 1 and p == 1) else 0.0), 4.0))
            for p in (7, 8):
                rec[f"PC{p}"] = float(rng_h.normal(0, 0.03))
            for k in range(1, 13):
                rec[f"A{k}"] = float(0.05 / k + rng_h.normal(0, 0.002)); rec[f"B{k}"] = 0.0; rec[f"C{k}"] = 0.0; rec[f"D{k}"] = float(0.04 / k + rng_h.normal(0, 0.002))
            h_rows.append(rec)
            hv_rows.append({"catalogNumber": cat, "species_raw": sp, "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU" if j % 2 == 0 else "ALA", "stateProvince": "Alaska", "decimalLatitude": 63.4, "decimalLongitude": -148.9, "regional_group": "Alaska_Range", "doy": 210})
    hi_d = tmp_p / "hidim"; hi_d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(h_rows).to_csv(hi_d / "harm.csv", index=False); pd.DataFrame(hv_rows).to_csv(hi_d / "vouch.csv", index=False)

    # 3. SQLite idempotency fixture using cloned template DB
    s04_d = tmp_p / "s04_sql"; s04_d.mkdir(parents=True, exist_ok=True)
    db_p = tmp_p / "s04_idemp.sqlite"
    conn = open_cloned_test_db(db_p)
    try:
        v_sql, p_sql = [], []
        v_lines = ["catalogNumber,scientificName,species_standardized,determiner_tier,institutionCode,regional_group,decimalLatitude,decimalLongitude,is_primary_duplicate,pixels_per_mm,is_calibrated_mm,scale_source"]
        for i in range(1, 25):
            cat, sp, inst, rg = f"S04_{i:02d}", ("Packera aurea" if i <= 12 else "Packera dubia"), ("NCU" if i % 2 else "DUKE"), ("Blue_Ridge" if ((i - 1) // 6) % 2 == 0 else "Piedmont")
            lat, lon = round(35.2 + 0.08 * i, 4), round(-82.5 + 0.12 * i, 4)
            v_sql.append((cat, sp, sp, "Tier_1_Gold", inst, rg, lat, lon, 1, 10.0, 1)); p_sql.append((cat, 0))
            v_lines.append(f"{cat},{sp},{sp},Tier_1_Gold,{inst},{rg},{lat},{lon},1,10.0,1,ruler_calibrated")
        with conn:
            conn.executemany("INSERT INTO vouchers (catalogNumber,scientificName,species_standardized,determiner_tier,institutionCode,regional_group,decimalLatitude,decimalLongitude,is_primary_duplicate,pixels_per_mm,is_calibrated_mm) VALUES (?,?,?,?,?,?,?,?,?,?,?);", v_sql)
            conn.executemany("INSERT INTO plant_individuals (catalogNumber,plant_individual_id) VALUES (?,?);", p_sql)
        (s04_d / "curated_vouchers.csv").write_text("\n".join(v_lines) + "\n", encoding="utf-8")
    finally:
        conn.close()
    return {"base_d": tmp_p / "base", "pert_d": tmp_p / "pert", "hi_d": hi_d, "s04_d": s04_d, "db_p": db_p}


class TestStep04BronzeAndManovaAudit(unittest.TestCase):
    """Batched warm-R tests for Bronze invariance, MANOVA, >5 PC BH batch audit, SQLite rerun idempotency, and MFA quarantine."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s04_brz_")
        cls.tmp_p = Path(cls._tmp.name)
        cls.fx = _seed_bronze_and_hidim(cls.tmp_p)
        cls.json_out = cls.tmp_p / "s04_brz_res.json"
        r_script = cls.tmp_p / "run_s04_brz.R"
        r_script.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite) }})
            if (!exists("augment_step03_multiorgan_otu_traits", mode = "function")) source("scripts/morphometrics/step03_multiorgan_export_utils.R")
            tmp_r <- "{cls.tmp_p.as_posix()}"

            # 1. Base vs Bronze-perturbed runs + >5 PC run (all skip_figures=TRUE)
            for (tag in c("base", "pert")) {{
              d <- file.path(tmp_r, tag)
              run_gmm_morphotools_pipeline(parse_args_robust(c(
                "--vouchers", file.path(d, "vouch.csv"), "--harmonics", file.path(d, "harm.csv"),
                "--output-flags", file.path(d, "flags.csv"), "--output-report", file.path(d, "bic.csv"),
                "--output-plot", file.path(d, "fig04b.png"), "--output-batch-audit", file.path(d, "batch.csv"),
                "--allometry-report", file.path(d, "allom.csv"), "--allometry-pairwise", file.path(d, "pw.csv"),
                "--allometry-plot", file.path(d, "fig04a.png"), "--correct-allometry", "true", "--permutations", "19"
              )))
            }}
            hd <- file.path(tmp_r, "hidim")
            run_gmm_morphotools_pipeline(parse_args_robust(c(
              "--vouchers", file.path(hd, "vouch.csv"), "--harmonics", file.path(hd, "harm.csv"),
              "--output-flags", file.path(hd, "flags.csv"), "--output-report", file.path(hd, "bic.csv"),
              "--output-plot", file.path(hd, "fig04b.png"), "--output-batch-audit", file.path(hd, "batch.csv"),
              "--allometry-report", file.path(hd, "allom.csv"), "--allometry-pairwise", file.path(hd, "pw.csv"),
              "--allometry-plot", file.path(hd, "fig04a.png"), "--permutations", "19"
            )))

            # 2. Ecoregion-controlled marginal drop-1 batch ANCOVA & aliased safety
            set.seed(404L); rg_u <- c(rep("Blue_Ridge", 20L), rep("Piedmont", 20L)); inst_u <- c(rep("NCU", 16L), rep("DUKE", 4L), rep("NCU", 4L), rep("DUKE", 16L)); sp_u <- rep(c("Packera aurea", "Packera dubia"), 20L)
            df_u <- data.frame(catalogNumber = sprintf("BU_%02d", 1:40), species_standardized = sp_u, institutionCode = inst_u, regional_group = rg_u, authority_weight = 2.0, is_passive = FALSE, morph_tier_source = "Basal_Rosette", PC1 = ifelse(rg_u == "Blue_Ridge", -1.3, 1.3) + ifelse(sp_u == "Packera aurea", -0.2, 0.2) + rnorm(40L, 0, 0.15), PC2 = rnorm(40L, 0, 0.2), stringsAsFactors = FALSE)
            bu <- audit_institutional_batch_effects(df_u, output_csv = file.path(tmp_r, "bu.csv"), min_obs = 5L, selected_features = c("PC1", "PC2"))
            bu_pc1 <- bu$anova_table[bu$anova_table$Response == "PC1" & bu$anova_table$Term == "institutionCode", , drop = FALSE]
            df_al <- data.frame(catalogNumber = sprintf("BA_%02d", 1:32), species_standardized = rep(c("Packera aurea", "Packera dubia"), 16L), institutionCode = rep(c("NCU", "LSU"), each = 16L), regional_group = rep(c("Blue_Ridge", "South_Central_Plains"), each = 16L), authority_weight = 2.0, is_passive = FALSE, morph_tier_source = "Basal_Rosette", PC1 = c(rnorm(16L, -1.3, 0.2), rnorm(16L, 1.3, 0.2)), PC2 = rnorm(32L, 0, 0.25), stringsAsFactors = FALSE)
            ba <- audit_institutional_batch_effects(df_al, output_csv = file.path(tmp_r, "ba.csv"), min_obs = 5L, selected_features = c("PC1", "PC2"))
            ba_inst <- ba$anova_table[ba$anova_table$Term == "institutionCode", , drop = FALSE]

            # 3. SQLite-only Step 04 rerun idempotency + photometry exclusion from selected_morph_features
            set.seed(505L); n_id <- 24L; lc_id <- seq(-1.0, 1.0, length.out = n_id); sp_id <- rep(c("Packera aurea", "Packera dubia"), each = 12L)
            cs_id <- round(10^(3.0 + lc_id), 4); lcs_id <- round(log10(cs_id), 6)
            A1_v <- round(0.55 * lc_id + ifelse(sp_id == "Packera aurea", 0.10, -0.10) + rnorm(n_id, 0, 0.015), 6); D1_v <- round(0.45 * lc_id + rnorm(n_id, 0, 0.015), 6)
            A2_v <- round(0.35 * lc_id + ifelse(sp_id == "Packera aurea", 0.30, -0.30) + rnorm(n_id, 0, 0.015), 6); D2_v <- round(0.25 * lc_id + rnorm(n_id, 0, 0.015), 6)
            A3_v <- round(ifelse(sp_id == "Packera aurea", 0.45, -0.45) + rnorm(n_id, 0, 0.02), 6); D3_v <- round(rnorm(n_id, 0, 0.02), 6); A4_v <- round(rnorm(n_id, 0, 0.02), 6); D4_v <- round(rnorm(n_id, 0, 0.02), 6)
            pc_m <- round(stats::prcomp(cbind(A1_v, D1_v, A2_v, D2_v, A3_v, D3_v, A4_v, D4_v))$x[, 1:5], 6)
            spec_df <- data.frame(catalogNumber = sprintf("S04_%02d", 1:n_id), plant_individual_id = 0L, species_standardized = sp_id, scientificName = sp_id, determiner_tier = "Tier_1_Gold", institutionCode = rep(c("NCU", "DUKE"), length.out = n_id), regional_group = rep(c(rep("Blue_Ridge", 6L), rep("Piedmont", 6L)), 2L), decimalLatitude = round(35.2 + 0.08 * seq_len(n_id), 4), decimalLongitude = round(-82.5 + 0.12 * seq_len(n_id), 4), pixels_per_mm = 10.0, is_calibrated_mm = TRUE, scale_source = "ruler_calibrated", centroid_size = cs_id, log_centsize = lcs_id, solidity = round(0.84 + 0.03 * lc_id + ifelse(sp_id == "Packera aurea", 0.02, -0.02), 4), dissection_index = 0.15, aspect_ratio = 1.6, morph_tier_source = "Basal_Rosette", A1 = A1_v, D1 = D1_v, A2 = A2_v, D2 = D2_v, A3 = A3_v, D3 = D3_v, A4 = A4_v, D4 = D4_v, PC1 = pc_m[, 1L], PC2 = pc_m[, 2L], PC3 = pc_m[, 3L], PC4 = pc_m[, 4L], PC5 = pc_m[, 5L], blade_cie_l_norm = round(rnorm(n_id, 0.70, 0.08), 4), blade_cie_l_sheet_delta = round(rep(c(-32.0, -8.0, -28.0, -12.0), length.out = n_id), 4), stringsAsFactors = FALSE)
            leaf_df <- spec_df; leaf_df$leaf_id <- 1L; leaf_df$leaf_zone <- "basal"; leaf_df$B1 <- 0; leaf_df$C1 <- 0; leaf_df$B2 <- 0; leaf_df$C2 <- 0
            s04_d <- file.path(tmp_r, "s04_sql"); v_csv <- file.path(s04_d, "curated_vouchers.csv"); harm_csv <- file.path(s04_d, "leaf_efa_harmonics.csv")
            write.csv(spec_df, harm_csv, row.names = FALSE)
            Sys.setenv(PLANTMATICS_DB_PATH = "{cls.fx['db_p'].as_posix()}", PACKERA_DB_PATH = "{cls.fx['db_p'].as_posix()}", PLANTMATICS_RUN_DIR = s04_d, PACKERA_RUN_DIR = s04_d, RUN_ID = "run_s04_idemp")
            ok_p3 <- persist_step03_to_sqlite(efa_df = leaf_df, specimen_df = spec_df, vouchers_path = v_csv, run_id = "run_s04_idemp")
            mk_o <- function(tag) {{ d <- file.path(s04_d, tag); dir.create(d, recursive = TRUE, showWarnings = FALSE); list(vouchers = v_csv, harmonics = harm_csv, reproductive = "", outline_only = FALSE, correct_allometry = "auto", allometry_report = file.path(d, "allom.csv"), allometry_pairwise = "", allometry_plot = "", use_clustvarsel = FALSE, output_flags = file.path(d, "flags.csv"), output_plot = "", output_report = file.path(d, "gmm.csv"), output_batch_audit = file.path(d, "batch.csv"), max_k = 4L, num_pcs = 5L, permutations = 49L, seed = 42L, intraspecific_mode = FALSE, focal_taxon = "") }}
            out1 <- run_gmm_morphotools_pipeline(mk_o("r1")); unlink(harm_csv); harm_gone <- !file.exists(harm_csv)
            out2 <- run_gmm_morphotools_pipeline(mk_o("r2"))
            Sys.unsetenv(c("PLANTMATICS_DB_PATH", "PACKERA_DB_PATH", "PLANTMATICS_RUN_DIR", "PACKERA_RUN_DIR", "RUN_ID"))
            out1 <- out1[order(out1$catalogNumber, out1$plant_individual_id), , drop = FALSE]; out2 <- out2[order(out2$catalogNumber, out2$plant_individual_id), , drop = FALSE]
            al_r1 <- read.csv(file.path(s04_d, "r1", "allom.csv"), stringsAsFactors = FALSE); bic_s <- read.csv(file.path(s04_d, "r1", "gmm_bic_model_selection.csv"), stringsAsFactors = FALSE)

            # 4. Batch quarantine, eigenvalue-preserving MFA, Step 03 log_centsize_mm, & Sandhills EB photometry
            set.seed(202612L)
            lf_d <- data.frame(catalogNumber = rep(c("C1","C2"), each = 4L), plant_individual_id = 0L, leaf_zone = "basal", is_calibrated_mm = c(rep(TRUE,4L), rep(FALSE,4L)), scale_source = c(rep("ruler_calibrated",4L), rep("uncalibrated",4L)), area_mm2 = c(100,120,140,160,200,210,220,230), blade_width_mm = c(10,12,16,20,15,16,17,18), basal_cordate_index = c(0.1,0.2,0.4,0.5,0,0.1,0.1,0.2), ECT_PC1 = c(-1,-0.5,0.5,1,0,0.1,0.2,0.3), C1 = c(-0.08,0.06,-0.04,0.02,0.01,-0.01,0.02,-0.02), B2 = c(0.05,-0.03,0.04,-0.02,0.01,0.01,0.01,0.01), sinus_indentation_ratio = c(0.02,0.04,0.03,0.05,0.40,0.45,0.50,0.42), stringsAsFactors = FALSE)
            sp_aug <- augment_step03_multiorgan_otu_traits(data.frame(catalogNumber = c("C1","C2"), plant_individual_id = 0L, is_calibrated_mm = c(TRUE, FALSE), scale_source = c("ruler_calibrated", "uncalibrated"), area_mm2 = c(130, 215), stringsAsFactors = FALSE), lf_d)
            n_q <- 80L; inst_q <- rep(c("NCU", "DUKE"), each = 40L); sp_q <- rep(c("Packera aurea", "Packera dubia"), 40L)
            df_q <- data.frame(species_standardized = sp_q, institutionCode = inst_q, regional_group = "Piedmont", authority_weight = 1.0, spatial_balance_weight = 1.0, PC1 = ifelse(sp_q == "Packera aurea", -2, 2) + rnorm(n_q, 0, 0.4), PC2 = rnorm(n_q, 0, 0.5), ECT_PC1_std = ifelse(sp_q == "Packera aurea", -1.5, 1.5) + rnorm(n_q, 0, 0.4), log_blade_width_mm_std = ifelse(sp_q == "Packera aurea", 1.2, -1.2) + rnorm(n_q, 0, 0.4), vest_bad_batch_std = ifelse(inst_q == "NCU", 2.5, -2.5) + rnorm(n_q, 0, 0.3), radiate_head_fraction_std = rnorm(n_q), stringsAsFactors = FALSE)
            bq <- evaluate_step04_batch_quarantine(df_q, c("ECT_PC1_std", "log_blade_width_mm_std", "vest_bad_batch_std", "radiate_head_fraction_std"))
            z1 <- rnorm(n_q, 0, 3.0); z2 <- rnorm(n_q, 0, 0.8)
            df_m <- data.frame(PC1 = z1 + rnorm(n_q, 0, 0.2), PC2 = z2 + rnorm(n_q, 0, 0.2), ECT_PC1_std = z1 + rnorm(n_q, 0, 0.2), ECT_PC2_std = rnorm(n_q, 0, 0.3), log_centsize_mm_std = z1 * 0.6 + rnorm(n_q, 0, 0.4), log_area_mm2_std = z1 * 0.6 + rnorm(n_q, 0, 0.4))
            blks <- build_step04_mfa_blocks(df_m, c("PC1","PC2"), c("ECT_PC1_std","ECT_PC2_std","log_centsize_mm_std","log_area_mm2_std"), seq_len(n_q))
            df_m$log_centsize_mm_std[c(3L, 17L, 45L)] <- NA_real_
            mfa_r <- project_multiblock_mfa_gmm_space(df_m, blks, rep(TRUE, n_q), n_pcs = 3L); sds_m <- apply(mfa_r$X_mfa, 2L, stats::sd)

            set.seed(910L); reg_ph <- c(rep("Coastal_Plain", 14L), rep("Sandhills", 16L), rep("Piedmont", 14L))
            inst_ph <- c(rep("NCU", 13L), "USCH", rep("NCU", 8L), rep("USCH", 8L), "NCU", rep("USCH", 13L))
            true_v <- ifelse(reg_ph == "Coastal_Plain", -18.0, ifelse(reg_ph == "Sandhills", -10.0, -4.0))
            df_ph <- data.frame(catalogNumber = sprintf("PHEB_%02d", 1:44), species_standardized = "Packera dubia", institutionCode = inst_ph, regional_group = reg_ph, authority_weight = 1.0, spatial_balance_weight = 1.0, morph_tier_source = "Basal_Rosette", is_centroid_or_inst_coord = FALSE, PC1 = true_v * 0.1 + rnorm(44,0,0.05), blade_cie_l_q85_sheet_delta = true_v + ifelse(inst_ph == "NCU", 6.0, 0.0) + rnorm(44,0,0.35), stringsAsFactors = FALSE)
            eb_o <- apply_eb_institution_batch_centering(df_ph, c("PC1","blade_cie_l_q85_sheet_delta"), min_inst_n = 6L, allow_shape_centering = TRUE)
            shm <- reg_ph == "Sandhills"

            res <- list(
              batch = list(uneven_eta = as.numeric(bu_pc1$partial_eta_sq[1L]), uneven_status = as.character(bu_pc1$Batch_Effect_Status[1L]), alias_rows = nrow(ba_inst), alias_resps = as.character(ba_inst$Response), alias_fin = all(is.finite(as.numeric(ba_inst$partial_eta_sq)))),
              rerun = list(ok_p3 = isTRUE(ok_p3), harm_gone = harm_gone, n1 = nrow(out1), n2 = nrow(out2), r2_size = as.numeric(al_r1$R2[grepl("^log_centsize$", al_r1$Term)][1L]), slopes_homog = isTRUE(as.logical(al_r1$Slopes_Homogeneous[grepl(":", al_r1$Term)][1L])), a1_changed = max(abs(out1$A1 - spec_df$A1[match(out1$catalogNumber, spec_df$catalogNumber)])), has_allom_resid = ("allom_resid_PC1" %in% names(out1)) && (max(abs(out1$allom_resid_PC1 - out1$PC1), na.rm = TRUE) > 1e-4), has_homog_csv = file.exists(file.path(s04_d, "r1", "allometry_homogeneity_test.csv")), bic_cols = all(c("optimal_K_raw","optimal_K_merged","selected_model") %in% names(bic_s)), has_sheet_delta = "blade_cie_l_sheet_delta_std" %in% names(out1), sel_feats = as.character(out1$selected_morph_features[1L]), max_diff = max(abs(out1$PC1 - out2$PC1), abs(out1$A1 - out2$A1), abs(out1$solidity - out2$solidity), abs(out1$cda_posterior_prob - out2$cda_posterior_prob))),
              mfa = list(aug_ok = is.finite(sp_aug$log_centsize_mm[1L]) && is.na(sp_aug$log_centsize_mm[2L]) && abs(sp_aug$abs_C1_med[1L] - 0.05) < 1e-4 && sp_aug$bas_blade_wid_iqr[1L] > 0 && sp_aug$sinus_indentation_ratio[2L] > 0.40, bq_ok = all(c("vest_bad_batch_std","radiate_head_fraction_std") %in% bq$quarantined_cols) && all(c("ECT_PC1_std","log_blade_width_mm_std") %in% bq$kept_cols) && ("involucre_width_mm_std" %in% STEP04_UNCONDITIONAL_QUARANTINE_COLS), mfa_ok = !("log_area_mm2_std" %in% blks$Size) && all(is.finite(mfa_r$X_mfa)) && abs(sds_m[1L] - 1.0) < 1e-4 && sds_m[1L] > sds_m[2L] * 1.15, eb_pc1_diff = max(abs(eb_o$PC1 - df_ph$PC1)), eb_raw_gap = abs(mean(df_ph$blade_cie_l_q85_sheet_delta[shm & inst_ph == "NCU"]) - mean(df_ph$blade_cie_l_q85_sheet_delta[shm & inst_ph == "USCH"])), eb_adj_gap = abs(mean(eb_o$blade_cie_l_q85_sheet_delta[shm & inst_ph == "NCU"]) - mean(eb_o$blade_cie_l_q85_sheet_delta[shm & inst_ph == "USCH"])), eb_eco_c = mean(eb_o$blade_cie_l_q85_sheet_delta[reg_ph == "Piedmont"]) - mean(eb_o$blade_cie_l_q85_sheet_delta[reg_ph == "Coastal_Plain"]))
            )
            jsonlite::write_json(res, "{cls.json_out.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step04", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not cls.json_out.exists():
            raise RuntimeError(f"Batched Step 04 bronze/manova Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_tier3_bronze_invariance_pure_gold_lock_manova_and_dynamic_6pc_subspace(self) -> None:
        bd, pd_dir, hd = self.fx["base_d"], self.fx["pert_d"], self.fx["hi_d"]
        f1, f2 = pd.read_csv(bd / "flags.csv"), pd.read_csv(pd_dir / "flags.csv")
        bic1, bic2 = pd.read_csv(bd / "bic.csv"), pd.read_csv(pd_dir / "bic.csv")
        al1, al2 = pd.read_csv(bd / "allom.csv"), pd.read_csv(pd_dir / "allom.csv")
        batch1, grp1, pw1 = pd.read_csv(bd / "batch.csv"), pd.read_csv(bd / "manova_group_significance.csv"), pd.read_csv(bd / "manova_pairwise_posthoc.csv")

        brz = f1[f1["determiner_tier"] == "Tier_3_Bronze"]
        rich_s = f1[(f1["determiner_tier"] == "Tier_2_Silver") & (f1["species_standardized"].isin(["Packera anonyma", "Packera dubia"]))]
        sp_pau = f1[(f1["species_standardized"] == "Packera paupercula") & (f1["authority_weight"] > 0.0)]
        sp_slv = sp_pau[sp_pau["determiner_tier"] == "Tier_2_Silver"]
        act = f1[f1["authority_weight"] > 0.0]
        self.assertTrue((brz["authority_weight"] == 0.0).all() and brz["is_passive"].astype(bool).all() and (rich_s["authority_weight"] == 0.0).all() and rich_s["is_passive"].astype(bool).all())
        self.assertTrue(len(sp_slv) >= 1 and float(sp_slv["authority_weight"].sum() / sp_pau["authority_weight"].sum()) <= 0.405 and abs(float(act["authority_weight"].mean()) - 1.0) < 1e-4 and float(act[act["determiner_tier"] == "Tier_1_Gold"]["authority_weight"].mean()) > float(sp_slv["authority_weight"].mean()))
        for c in ("cda_given_taxon_prob", "cda_sympatric_best_taxon", "cda_sympatric_posterior_prob", "cda_sympatric_bf_vs_given", "target_congener_gold_d2"):
            self.assertIn(c, f1.columns)
        for pc in ("PC1", "PC2"):
            br = batch1[(batch1["Response"] == pc) & (batch1["Term"] == "institutionCode")]
            self.assertTrue(len(br) == 1 and float(br["R_squared"].iloc[0]) < 0.05 and "Pass" in str(br["Batch_Effect_Status"].iloc[0]))
        self.assertTrue({"log_centsize", "scientificName", "Residual"}.issubset(al1["Term"].tolist()))
        self.assertEqual((set(grp1["grouping_factor"]), int(grp1[grp1["grouping_factor"] == "regional_group"]["n_groups"].iloc[0]), len(pw1[pw1["grouping_factor"] == "species_standardized"]), len(pw1[pw1["grouping_factor"] == "regional_group"]), len(pw1[pw1["grouping_factor"] == "gmm_cluster"])), ({"species_standardized", "regional_group"}, 3, 3, 3, 0))
        self.assertNotIn("Blue_Ridge", set(pw1["group_1"]) | set(pw1["group_2"]))
        self.assertTrue((grp1["p_value"].astype(float) < 0.01).all() and (pw1["hotelling_t2"].astype(float) > 0).all())

        # Strict Tier_3_Bronze invariance
        np.testing.assert_allclose(al1.select_dtypes(include=[np.number]).fillna(0).to_numpy(), al2.select_dtypes(include=[np.number]).fillna(0).to_numpy(), atol=1e-6)
        np.testing.assert_allclose(bic1.select_dtypes(include=[np.number]).fillna(0).to_numpy(), bic2.select_dtypes(include=[np.number]).fillna(0).to_numpy(), atol=1e-6)
        a1 = f1[f1["determiner_tier"].isin(["Tier_1_Gold", "Tier_2_Silver"])].sort_values("catalogNumber")
        a2 = f2[f2["determiner_tier"].isin(["Tier_1_Gold", "Tier_2_Silver"])].sort_values("catalogNumber")
        for col in ("can1", "can2", "cda_posterior_prob", "PC1", "PC2"):
            np.testing.assert_allclose(a1[col].to_numpy(), a2[col].to_numpy(), atol=1e-6)
        pd.testing.assert_frame_equal(grp1, pd.read_csv(pd_dir / "manova_group_significance.csv"))
        pd.testing.assert_frame_equal(pw1, pd.read_csv(pd_dir / "manova_pairwise_posthoc.csv"))

        # >5 PC dynamic subspace + multi-feature BH batch audit
        fh, bh = pd.read_csv(hd / "flags.csv"), pd.read_csv(hd / "batch.csv")
        sel_f = [t for t in str(fh["selected_morph_features"].iloc[0]).split(";") if t]
        inst_h = bh[bh["Term"] == "institutionCode"]
        self.assertTrue(len(sel_f) >= 6 and len(inst_h) >= len(sel_f) and inst_h["p_value_bh"].notna().all())

    def test_ecoregion_batch_ancova_sqlite_rerun_idempotency_and_batch_quarantine_mfa(self) -> None:
        bt, rr, mf = self.data["batch"], self.data["rerun"], self.data["mfa"]
        self.assertTrue(float(bt["uneven_eta"]) < 0.05 and "Pass" in str(bt["uneven_status"]) and int(bt["alias_rows"]) >= 2 and sorted(bt["alias_resps"]) == ["PC1", "PC2"] and bool(bt["alias_fin"]))
        self.assertTrue(bool(rr["ok_p3"]) and bool(rr["harm_gone"]) and (int(rr["n1"]), int(rr["n2"])) == (24, 24) and float(rr["r2_size"]) >= 0.10 and bool(rr["slopes_homog"]) and float(rr["a1_changed"]) == 0.0 and bool(rr["has_allom_resid"]) and bool(rr["has_homog_csv"]) and bool(rr["bic_cols"]) and not bool(rr["has_sheet_delta"]) and float(rr["max_diff"]) < 1e-6)
        self.assertTrue("blade_cie_l_norm_std" not in str(rr["sel_feats"]).split(";") and "blade_cie_l_sheet_delta_std" not in str(rr["sel_feats"]).split(";"))
        self.assertTrue(all(bool(mf[k]) for k in ("aug_ok", "bq_ok", "mfa_ok")) and float(mf["eb_pc1_diff"]) == 0.0 and float(mf["eb_adj_gap"]) < 0.40 * float(mf["eb_raw_gap"]) and float(mf["eb_eco_c"]) > 10.0)


if __name__ == "__main__":
    unittest.main()
