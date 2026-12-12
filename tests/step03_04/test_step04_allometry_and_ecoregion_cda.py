#!/usr/bin/env python3
"""Warm-R tests for Step 04 allometry, ecoregion CDA, non-default taxa, RRPP disparity, and calibration/centroid gates."""

from __future__ import annotations

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from tests._fixtures._r_session import rscript_available, run_warm_r_cmd


def _seed_dual_and_nondefault(tmp_p: Path) -> dict[str, Path]:
    # 1. Dual intraspecific Packera anonyma cohort (37 Basal_Rosette + 3 Cauline_Only_Fallback + 4 NA-ecoregion)
    rng, rng_ar = np.random.default_rng(202610), np.random.default_rng(777)
    eco_specs = [
        ("Piedmont", 35.9132, -79.0558, "North Carolina", "Orange", -3.2, -1.6),
        ("Middle_Atlantic_Coastal_Plain", 34.2257, -77.9447, "North Carolina", "New Hanover", 3.2, -1.4),
        ("South_Central_Plains", 31.6035, -94.6555, "Texas", "Nacogdoches", 0.2, 3.0),
    ]
    rows, v_rows, idx_c = [], [], 0
    for eco, lat, lon, st_nm, co_nm, c1, c2 in eco_specs:
        for j in range(12):
            cat = f"DUAL_{idx_c:03d}"; idx_c += 1
            tier = "Tier_1_Gold" if j < 6 else ("Tier_2_Silver" if j < 9 else "Tier_3_Bronze")
            is_fb = j == 11
            cs = float(24.0 + 1.1 * j)
            rec = {
                "catalogNumber": cat, "plant_individual_id": 0, "basal_leaf_count": 0 if is_fb else 3,
                "morph_tier_source": "Cauline_Only_Fallback" if is_fb else "Basal_Rosette", "species_raw": "Packera anonyma",
                "scientificName": "Packera anonyma", "determiner_tier": tier, "PC1": float(c1 + rng.normal(0, 0.22)),
                "PC2": float(c2 + rng.normal(0, 0.22)), "PC3": float(rng.normal(0, 0.15)), "PC4": float(rng.normal(0, 0.12)),
                "PC5": float(rng.normal(0, 0.12)), "foliar_variance": 0.02, "leaf_count": 3, "centroid_size": cs,
                "log_centsize": float(np.log(cs)), "is_calibrated_mm": True, "aspect_ratio": float(1.9 + 0.25 * (c1 > 0) + rng.normal(0, 0.05)),
                "solidity": float(0.88 + rng.normal(0, 0.02)), "archetype_score": 0.94,
                "AR_inv": np.nan if j % 5 == 0 else float(1.15 + 0.08 * c1 + rng_ar.normal(0, 0.015)),
            }
            for k in range(1, 13):
                rec[f"A{k}"] = float((c1 * 0.06) / k + rng.normal(0, 0.003)); rec[f"B{k}"] = 0.0; rec[f"C{k}"] = 0.0; rec[f"D{k}"] = float((c2 * 0.06) / k + rng.normal(0, 0.003))
            rows.append(rec)
            lat_j = (lat + 0.18 * (j % 3) + 0.05) if j < 10 else np.nan
            lon_j = (lon - 0.20 * (j // 3) - 0.05) if j < 10 else np.nan
            v_rows.append({"catalogNumber": cat, "species_raw": "Packera anonyma", "determiner_tier": tier, "institutionCode": "NCU" if j % 2 == 0 else "TEX", "stateProvince": st_nm, "county": co_nm, "decimalLatitude": lat_j, "decimalLongitude": lon_j, "latitude": lat_j, "longitude": lon_j, "regional_group": eco, "doy": 118 + j})
    for u_i in range(4):
        cat = f"DUAL_NA_{u_i:02d}"
        rows.append({**rows[u_i], "catalogNumber": cat, "PC1": float(-2.9 + 0.2 * u_i), "PC2": float(-1.5 + 0.1 * u_i)})
        v_rows.append({"catalogNumber": cat, "species_raw": "Packera anonyma", "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU", "stateProvince": "North Carolina", "county": "Wake", "decimalLatitude": np.nan, "decimalLongitude": np.nan, "latitude": np.nan, "longitude": np.nan, "regional_group": np.nan, "doy": 122})
    dual_d = tmp_p / "dual"; dual_d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(dual_d / "harm.csv", index=False); pd.DataFrame(v_rows).to_csv(dual_d / "vouch.csv", index=False)

    # 2. Dynamic non-default Packera taxa + singleton Packera glabella + multi-plant sheet petioles
    rng2 = np.random.default_rng(2026)
    nd_specs = [
        ("Packera schweinitziana", "Senecio schweinitzianus", (-4.5, -2.5, 0.5)),
        ("Packera serpenticola", "Packera eburnea", (4.5, -2.0, -0.5)),
        ("Packera millefolium", "Senecio millefolium", (-1.5, 4.0, -2.0)),
        ("Packera aurea", "Senecio aureus", (2.5, 3.5, 2.5)),
    ]
    nd_rows, nd_v = [], []
    for idx, (sp, syn, (c1, c2, c3)) in enumerate(nd_specs):
        for j in range(10):
            is_m = idx in (0, 1) and j == 0
            cat, pid = ("MULTI_SHEET_01" if is_m else f"ENA_{idx}_{j:02d}"), ((idx + 1) if is_m else 0)
            tier = "Tier_1_Gold" if j < 6 else ("Tier_2_Silver" if j < 8 else "Tier_3_Bronze")
            cs = float(28.0 + 1.2 * j)
            rec = {"catalogNumber": cat, "plant_individual_id": pid, "basal_leaf_count": 3, "morph_tier_source": "Basal_Rosette", "species_raw": syn if j % 2 == 0 else sp, "scientificName": sp, "determiner_tier": tier, "PC1": float(c1 + rng2.normal(0, 0.15)), "PC2": float(c2 + rng2.normal(0, 0.15)), "PC3": float(c3 + rng2.normal(0, 0.12)), "PC4": float(rng2.normal(0, 0.1)), "PC5": float(rng2.normal(0, 0.1)), "foliar_variance": 0.02, "leaf_count": 3, "centroid_size": cs, "log_centsize": float(np.log(cs)), "is_calibrated_mm": True, "aspect_ratio": float(1.8 + 0.25 * idx + rng2.normal(0, 0.04)), "solidity": float(0.42 if sp == "Packera millefolium" else 0.89), "archetype_score": 0.94}
            for k in range(1, 13):
                rec[f"A{k}"] = float((c1 * 0.06) / k + rng2.normal(0, 0.003)); rec[f"B{k}"] = 0.0; rec[f"C{k}"] = 0.0; rec[f"D{k}"] = float((c2 * 0.06) / k + rng2.normal(0, 0.003))
            nd_rows.append(rec)
            if not any(v["catalogNumber"] == cat for v in nd_v):
                nd_v.append({"catalogNumber": cat, "species_raw": rec["species_raw"], "determiner_tier": tier, "institutionCode": "NCU" if len(nd_v) % 2 == 0 else "NY", "stateProvince": "North Carolina", "latitude": 35.6, "longitude": -82.5, "doy": 132})
    nd_rows.append({**nd_rows[2], "catalogNumber": "ENA_SINGLETON_01", "plant_individual_id": 0, "species_raw": "Senecio glabellus", "scientificName": "Packera glabella", "determiner_tier": "Tier_1_Gold", "PC1": 0.0, "PC2": 0.0, "PC3": 0.0})
    nd_v.append({"catalogNumber": "ENA_SINGLETON_01", "species_raw": "Senecio glabellus", "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU", "stateProvince": "North Carolina", "latitude": 35.6, "longitude": -82.5, "doy": 132})
    nd_d = tmp_p / "nd"; nd_d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(nd_rows).to_csv(nd_d / "harm.csv", index=False); pd.DataFrame(nd_v).to_csv(nd_d / "vouch.csv", index=False)
    pd.DataFrame([
        {"catalogNumber": "MULTI_SHEET_01", "plant_individual_id": 1, "leaf_id": 1, "petiole_length_mm": 32.0, "blade_length_mm": 28.0, "petiole_to_blade_ratio": round(32.0 / 28.0, 4)},
        {"catalogNumber": "MULTI_SHEET_01", "plant_individual_id": 1, "leaf_id": 2, "petiole_length_mm": 32.0, "blade_length_mm": 28.0, "petiole_to_blade_ratio": round(32.0 / 28.0, 4)},
        {"catalogNumber": "MULTI_SHEET_01", "plant_individual_id": 2, "leaf_id": 1, "petiole_length_mm": 12.0, "blade_length_mm": 30.0, "petiole_to_blade_ratio": round(12.0 / 30.0, 4)},
        {"catalogNumber": "MULTI_SHEET_01", "plant_individual_id": 2, "leaf_id": 2, "petiole_length_mm": 12.0, "blade_length_mm": 30.0, "petiole_to_blade_ratio": round(12.0 / 30.0, 4)},
    ]).to_csv(nd_d / "extracted_leaf_manifest.csv", index=False)

    # 3. Manifest + repro + YAML fixtures for helper batch
    (tmp_p / "custom_step04.yaml").write_text('morphometrics:\n  correct_allometry: "true"\n  allometry_r2_threshold: 0.15\n  num_pcs: 6\n  max_k: 5\n  random_seed: 77\n', encoding="utf-8")
    (tmp_p / "man_cal.csv").write_text("catalogNumber,plant_individual_id,leaf_id,leaf_zone,is_calibrated_mm,scale_source,petiole_length_mm,blade_length_mm,petiole_to_blade_ratio,blade_cie_l_norm,blade_cie_l_sd,blade_cie_a_browning_delta\nCAT_CAL,0,1,basal,TRUE,ruler_calibrated,10.0,30.0,0.33,0.45,0.05,1.2\nCAT_CAL,0,2,basal,TRUE,ruler_calibrated,14.0,40.0,0.35,0.47,0.07,1.6\nCAT_UNBOXED,0,1,basal,FALSE,tick_lattice_unboxed,20.0,50.0,0.40,0.38,0.08,4.0\nCAT_UNBOXED,0,2,basal,FALSE,tick_lattice_unboxed,24.0,60.0,0.40,0.40,0.10,5.0\nCAT_MP,0,1,basal,TRUE,mp_estimated,15.0,30.0,0.50,0.41,0.06,3.2\n", encoding="utf-8")
    (tmp_p / "repro_cal.csv").write_text("catalogNumber,plant_individual_id,capitula_count,corymb_head_count_est,AR_inv\nREP_CORYMB,0,3,11,1.45\nREP_SOL,0,6,2,1.30\nREP_STERILE,0,0,0,\n", encoding="utf-8")
    return {"dual_d": dual_d, "nd_d": nd_d}


class TestStep04AllometryAndEcoregionCDA(unittest.TestCase):
    """Batched warm-R tests for Step 04 allometry, ecoregion CDA, non-default taxa, RRPP disparity, and calibration gates."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s04_al_")
        cls.tmp_p = Path(cls._tmp.name)
        cls.fx = _seed_dual_and_nondefault(cls.tmp_p)
        cls.json_out = cls.tmp_p / "s04_al_res.json"
        r_script = cls.tmp_p / "run_s04_al.R"
        r_script.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite) }})
            tmp_r <- "{cls.tmp_p.as_posix()}"
            dd <- file.path(tmp_r, "dual"); nd <- file.path(tmp_r, "nd")

            # 1. Dual intraspecific Packera anonyma + non-default 4-species + singleton runs (skip_figures=TRUE)
            run_gmm_morphotools_pipeline(parse_args_robust(c(
              "--vouchers", file.path(dd, "vouch.csv"), "--harmonics", file.path(dd, "harm.csv"),
              "--output-flags", file.path(dd, "flags.csv"), "--output-report", file.path(dd, "bic.csv"),
              "--output-plot", file.path(dd, "fig04b.png"), "--ecoregion-plot", file.path(dd, "fig04c.png"),
              "--output-batch-audit", file.path(dd, "batch.csv"), "--allometry-report", file.path(dd, "allom.csv"),
              "--allometry-pairwise", file.path(dd, "pw.csv"), "--allometry-plot", file.path(dd, "fig04a.png"),
              "--focal-taxon", "Packera anonyma", "--intraspecific-mode", "--permutations", "19"
            )))
            run_gmm_morphotools_pipeline(parse_args_robust(c(
              "--vouchers", file.path(nd, "vouch.csv"), "--harmonics", file.path(nd, "harm.csv"),
              "--output-flags", file.path(nd, "flags.csv"), "--output-report", file.path(nd, "bic.csv"),
              "--output-plot", file.path(nd, "fig04b.png"), "--output-batch-audit", file.path(nd, "batch.csv"),
              "--allometry-report", file.path(nd, "allom.csv"), "--allometry-pairwise", file.path(nd, "pw.csv"),
              "--allometry-plot", file.path(nd, "fig04a.png"), "--permutations", "19"
            )))

            # 2. Allometry heterogeneous-slope guard, Type-I SS false-positive guard, PC1 sign-lock, & RRPP pairwise/disparity
            n_a <- 32L; lc_v <- rep(seq(-1.5, 1.5, length.out = 16L), 2L); sp_a <- rep(c("Packera aurea", "Packera dubia"), each = 16L)
            mk_allom <- function(s_a, s_d) {{
              set.seed(101L); sl <- ifelse(sp_a == "Packera aurea", s_a, s_d)
              d <- data.frame(catalogNumber = sprintf("AL_%02d", 1:n_a), plant_individual_id = 0L, species_standardized = sp_a, scientificName = sp_a, determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.85, is_dissected = FALSE, is_calibrated_mm = TRUE, scale_source = "ruler_calibrated", decimalLatitude = seq(34.5, 38.5, length.out = n_a), decimalLongitude = seq(-83.5, -77.5, length.out = n_a), log_centsize = 3.0 + lc_v, A1 = sl * lc_v + rnorm(n_a, 0, 0.02), D1 = 0.8 * sl * lc_v + rnorm(n_a, 0, 0.02), A2 = 0.6 * sl * lc_v + rnorm(n_a, 0, 0.02), D2 = 0.5 * sl * lc_v + rnorm(n_a, 0, 0.02), A3 = ifelse(sp_a == "Packera aurea", 0.25, -0.25) + rnorm(n_a, 0, 0.03), D3 = rnorm(n_a, 0, 0.03), A4 = rnorm(n_a, 0, 0.03), D4 = rnorm(n_a, 0, 0.03), stringsAsFactors = FALSE)
              d$PC1 <- d$A1 + 0.5 * d$D1; d$PC2 <- d$A2 - 0.5 * d$D2; d
            }}
            df_het <- mk_allom(0.90, 0.20); df_par <- mk_allom(0.55, 0.55)
            r_ha <- test_and_correct_allometry(df_het, correct_mode = "auto", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")
            r_ht <- test_and_correct_allometry(df_het, correct_mode = "true", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")
            r_pa <- test_and_correct_allometry(df_par, correct_mode = "auto", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")
            ins_al <- test_and_correct_allometry(df_par[1:6, , drop = FALSE], output_report = file.path(tmp_r, "ins_allom.csv"), output_plot = "")

            zw1 <- rep(seq(-0.35, 0.35, length.out = 16L), 2L); is_a1 <- sp_a == "Packera aurea"
            orth_w <- function(v) {{ o <- numeric(n_a); for (s in unique(sp_a)) {{ ii <- which(sp_a == s); o[ii] <- stats::resid(stats::lm(v[ii] ~ zw1[ii])) }}; o }}
            set.seed(11L)
            df_fp <- data.frame(catalogNumber = sprintf("FP_%02d", 1:n_a), plant_individual_id = 0L, species_standardized = sp_a, scientificName = sp_a, determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.85, is_dissected = FALSE, is_calibrated_mm = TRUE, scale_source = "ruler_calibrated", decimalLatitude = seq(34.5, 39.2, length.out = n_a), decimalLongitude = seq(-83.5, -76.8, length.out = n_a), log_centsize = ifelse(is_a1, 2.0, 4.0) + zw1, A1 = ifelse(is_a1, -0.85, 0.85) + orth_w(rnorm(n_a, 0, 0.04)), D1 = ifelse(is_a1, -0.60, 0.60) + orth_w(rnorm(n_a, 0, 0.04)), A2 = ifelse(is_a1, 0.50, -0.50) + orth_w(rnorm(n_a, 0, 0.04)), D2 = ifelse(is_a1, 0.40, -0.40) + orth_w(rnorm(n_a, 0, 0.04)), A3 = orth_w(rnorm(n_a, 0, 0.04)), D3 = orth_w(rnorm(n_a, 0, 0.04)), A4 = orth_w(rnorm(n_a, 0, 0.04)), D4 = orth_w(rnorm(n_a, 0, 0.04)), stringsAsFactors = FALSE)
            df_fp$centroid_size <- 10^df_fp$log_centsize; df_fp$PC1 <- df_fp$A1 + 0.5 * df_fp$D1; df_fp$PC2 <- df_fp$A2 - 0.5 * df_fp$D2
            r_fp <- test_and_correct_allometry(df_fp, correct_mode = "auto", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")
            set.seed(12L); zw_h <- rep(seq(-1.2, 1.2, length.out = 16L), 2L); df_hp <- df_fp; df_hp$log_centsize <- 3.0 + zw_h; df_hp$centroid_size <- 10^df_hp$log_centsize
            df_hp$A1 <- 0.65 * zw_h + ifelse(is_a1, -0.90, 0.90) + rnorm(n_a, 0, 0.03); df_hp$D1 <- 0.45 * zw_h + ifelse(is_a1, -0.35, 0.35) + rnorm(n_a, 0, 0.03)
            df_hp$A2 <- 0.35 * zw_h + rnorm(n_a, 0, 0.03); df_hp$D2 <- 0.25 * zw_h + rnorm(n_a, 0, 0.03); df_hp$A3 <- ifelse(is_a1, 0.20, -0.20) + rnorm(n_a, 0, 0.03)
            pr_h <- stats::prcomp(as.matrix(df_hp[, c("A1","D1","A2","D2","A3","D3","A4","D4")])); df_hp$PC1 <- pr_h$x[, 1L]; df_hp$PC2 <- pr_h$x[, 2L]; df_hn <- df_hp; df_hn$PC1 <- -pr_h$x[, 1L]
            r_hp <- test_and_correct_allometry(df_hp, correct_mode = "auto", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")
            r_hn <- test_and_correct_allometry(df_hn, correct_mode = "auto", permutations = 99L, seed = 42L, r2_threshold = 0.10, output_report = "", output_plot = "", output_pairwise = "")

            set.seed(606L); n_r <- 41L; sp_r <- factor(c(rep("Packera aurea", 20L), rep("Packera dubia", 20L), "Packera memmingeri"))
            lc_r <- rnorm(n_r, 3.0, 0.3); Y_r <- cbind(0.5 * lc_r + ifelse(sp_r == "Packera aurea", 0.3 * lc_r, -0.3 * lc_r) + rnorm(n_r, 0, 0.05), rnorm(n_r, 0, 0.1))
            fit_r <- .run_lm_rrpp_pinned(Y_r, lc_r, sp_r, runif(n_r, 0.4, 2.5), permutations = 49L, rr_par = FALSE)
            pw_r <- .run_rrpp_pairwise_and_disparity(fit_r, Y_r, lc_r, sp_r, permutations = 49L, rr_par = FALSE)

            # 3. Calibration gating, manifest/repro mergers, YAML loader, & ecoregion centroid quarantine
            cal_in <- data.frame(is_calibrated_mm = c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, NA), scale_source = c("ruler_calibrated", "ruler_calibrated", "mp_estimated", "predicted_from_megapixels", "uncalibrated", "tick_lattice_unboxed", "tick_lattice_unboxed"), stringsAsFactors = FALSE)
            agg_m <- merge_manifest_petiole_traits_by_individual(data.frame(catalogNumber = c("CAT_CAL", "CAT_UNBOXED", "CAT_MP"), plant_individual_id = 0L, stringsAsFactors = FALSE), file.path(tmp_r, "man_cal.csv"))
            agg_r <- merge_reproductive_traits_by_individual(data.frame(catalogNumber = c("REP_CORYMB", "REP_SOL", "REP_STERILE"), plant_individual_id = 0L, stringsAsFactors = FALSE), file.path(tmp_r, "repro_cal.csv"))
            cfg_def <- load_step04_morphometrics_config("config/config.yaml"); cfg_cus <- load_step04_morphometrics_config(file.path(tmp_r, "custom_step04.yaml"))

            set.seed(202L); n_e <- 28L; rg_e <- c(rep("Blue_Ridge", 11L), rep("Piedmont", 11L), rep("Middle_Atlantic_Coastal_Plain", 6L))
            cent_e <- c(rep(FALSE, 8L), rep(TRUE, 3L), rep(FALSE, 8L), rep(TRUE, 3L), rep(FALSE, 2L), rep(TRUE, 4L))
            df_eco <- data.frame(catalogNumber = sprintf("EC_%02d", 1:n_e), plant_individual_id = 0L, species_standardized = rep(c("Packera aurea", "Packera dubia"), length.out = n_e), determiner_tier = "Tier_1_Gold", authority_weight = 2.0, morph_tier_source = "Basal_Rosette", regional_group = rg_e, is_centroid_or_inst_coord = cent_e, is_type_specimen = FALSE, decimalLatitude = c(rep(35.6, 11L), rep(35.9, 11L), rep(35.2, 6L)), decimalLongitude = c(rep(-82.5, 11L), rep(-79.0, 11L), rep(-77.5, 6L)), PC1 = c(rnorm(11L, -2.5, 0.25), rnorm(11L, 2.5, 0.25), rnorm(6L, 0.0, 0.25)), PC2 = c(rnorm(22L, 0.0, 0.25), rnorm(6L, 2.0, 0.25)), PC3 = rnorm(n_e, 0.0, 0.25), stringsAsFactors = FALSE)
            eco_res <- run_supervised_ecoregion_cda(df_eco, c("PC1", "PC2", "PC3"), output_summary_csv = file.path(tmp_r, "eco_sum.csv"), permutations = 49L, seed = 42L)
            man_res <- run_multivariate_manova_audit(df_eco, c("PC1", "PC2", "PC3"), output_group_csv = file.path(tmp_r, "man_grp.csv"), output_pairwise_csv = file.path(tmp_r, "man_pw.csv"), include_gmm_clusters = FALSE)
            rg_row <- man_res$group_table[man_res$group_table$grouping_factor == "regional_group", , drop = FALSE]

            res <- list(
              allom = list(het_auto_corr = isTRUE(r_ha$corrected), het_auto_r2 = as.numeric(r_ha$r2_size), het_auto_p_int = as.numeric(r_ha$p_interaction), het_auto_a1_diff = max(abs(r_ha$df$A1 - df_het$A1)), het_true_corr = isTRUE(r_ht$corrected), par_auto_corr = isTRUE(r_pa$corrected), par_auto_p_int = as.numeric(r_pa$p_interaction), ins_csv = file.exists(file.path(tmp_r, "ins_allom.csv")), fp_corr = isTRUE(r_fp$corrected), fp_a1_diff = max(abs(r_fp$df$A1 - df_fp$A1)), hp_corr = isTRUE(r_hp$corrected), hn_corr = isTRUE(r_hn$corrected), cor_pos = stats::cor(r_hp$df$PC1, df_hp$PC1), cor_neg = stats::cor(r_hn$df$PC1, df_hn$PC1), rrpp_ok = is.data.frame(pw_r) && nrow(pw_r) == 1L && is.finite(pw_r$angle_deg[1L]) && ("disparity_p" %in% names(pw_r))),
              calib = list(cal_mask = as.logical(is_step04_calibrated_mm(cal_in)), man_pet_na = is.na(agg_m$petiole_length_mm), man_bld_na = is.na(agg_m$blade_length_mm), man_pbr = as.numeric(agg_m$petiole_to_blade_ratio), man_brown = as.numeric(agg_m$blade_cie_a_browning_delta), repro_log1p = as.numeric(agg_r$log1p_capitulum_count), repro_is_na = is.na(agg_r$log1p_capitulum_count), cfg_def = cfg_def, cfg_cus = cfg_cus),
              eco = list(cent_active_n = sum(eco_res$is_active[cent_e]), cent_can1_fin = all(is.finite(eco_res$ecoregion_can1[cent_e])), active_ecos = as.character(eco_res$active_ecoregions), sum_max_active = max(eco_res$summary_table$n_active_anchors), man_rg_groups = as.integer(rg_row$n_groups[1L]), man_rg_vouchers = as.integer(rg_row$n_active_vouchers[1L]))
            )
            jsonlite::write_json(res, "{cls.json_out.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step04", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not cls.json_out.exists():
            raise RuntimeError(f"Batched Step 04 allometry/ecoregion Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_dual_intraspecific_allometry_ecoregion_cda_and_non_default_taxa(self) -> None:
        dd, nd = self.fx["dual_d"], self.fx["nd_d"]
        self.assertTrue((dd / "allom.csv").exists() and (dd / "bic.csv").exists())
        flags_d = pd.read_csv(dd / "flags.csv")
        self.assertEqual(len(flags_d), 40)
        bas, caul = flags_d[flags_d["morph_tier_source"] != "Cauline_Only_Fallback"], flags_d[flags_d["morph_tier_source"] == "Cauline_Only_Fallback"]
        self.assertTrue(len(bas) == 37 and len(caul) == 3 and not bas["gmm_cluster"].isna().any() and not bas["cda_predicted_taxon"].isna().any())
        for qc in ("gmm_cluster", "cda_predicted_taxon", "ecoregion_cda_predicted", "ecoregion_can1", "PC1", "ECT_PC1", "solidity"):
            if qc in caul.columns:
                self.assertTrue(caul[qc].isna().all(), qc)
        self.assertFalse(caul["morphometric_outlier_flag"].astype(bool).any())
        self.assertTrue(flags_d["loocv_accuracy"].isna().all() and "ecoregion_loocv_accuracy" in flags_d.columns and float(flags_d["ecoregion_loocv_accuracy"].dropna().iloc[0]) >= 0.85)

        bic_df = pd.read_csv(dd / "bic.csv")
        self.assertTrue(int(bic_df["K"].iloc[0]) == 1 and abs(float(bic_df["Two_Delta_BIC"].iloc[0])) < 1e-5)
        self.assertAlmostEqual(float(bic_df["Two_Delta_BIC"].iloc[2]), round(float(bic_df["BIC"].iloc[2] - bic_df["BIC"].iloc[0]), 2), places=2)
        pred_m = set(bas["cda_predicted_taxon"].dropna().astype(str))
        self.assertTrue(len(pred_m) >= 2 and all(m.startswith("Morphotype_K") for m in pred_m))
        for col in ("ecoregion_cda_predicted", "ecoregion_cda_posterior_prob", "ecoregion_can1", "ecoregion_can2"):
            self.assertFalse(bas[col].isna().any(), col)
        self.assertEqual(set(flags_d["ecoregion_cda_predicted"].dropna().astype(str)), {"Piedmont", "Middle_Atlantic_Coastal_Plain", "South_Central_Plains"})
        na_r = flags_d[flags_d["catalogNumber"].str.startswith("DUAL_NA_")]
        self.assertTrue(len(na_r) == 4 and na_r["regional_group"].isna().all() and (na_r["ecoregion_cda_predicted"] == "Piedmont").all())
        sum_df = pd.read_csv(dd / "ecoregion_supervised_cda_summary.csv")
        self.assertTrue(set(sum_df["ecoregion"]) == {"Piedmont", "Middle_Atlantic_Coastal_Plain", "South_Central_Plains"} and float(sum_df["loocv_accuracy"].iloc[0]) > 0.85 and float(sum_df["permanova_r2"].iloc[0]) > 0.50 and float(sum_df["ari_morphotype_vs_ecoregion"].iloc[0]) > 0.50 and float(sum_df["fisher_exact_p_value"].iloc[0]) < 0.01)

        # Non-default 4 species + singleton Packera glabella passive projection + multi-plant sheet petioles
        flags_n = pd.read_csv(nd / "flags.csv")
        exp4 = {"Packera schweinitziana", "Packera serpenticola", "Packera millefolium", "Packera aurea"}
        self.assertEqual((len(flags_n), set(flags_n["cda_predicted_taxon"].dropna().unique())), (41, exp4))
        self.assertTrue(flags_n["cda_second_taxon"].notna().all() and (flags_n["cda_second_taxon"] != flags_n["cda_predicted_taxon"]).all() and set(flags_n["cda_second_taxon"].unique()).issubset(exp4))
        core_n = flags_n[flags_n["species_standardized"].isin(exp4)]
        self.assertGreaterEqual(float((core_n["species_standardized"] == core_n["cda_predicted_taxon"]).mean()), 0.95)
        sing = flags_n[flags_n["catalogNumber"] == "ENA_SINGLETON_01"].iloc[0]
        self.assertTrue(sing["species_standardized"] == "Packera glabella" and bool(sing["is_passive"]) and all(np.isfinite(float(sing[c])) for c in ("can1", "can2", "can3", "cda_posterior_prob")))
        multi = flags_n[flags_n["catalogNumber"] == "MULTI_SHEET_01"].sort_values("plant_individual_id")
        self.assertTrue(len(multi) == 2 and math.isclose(float(multi.iloc[0]["petiole_length_mm"]), 32.0, abs_tol=1e-2) and math.isclose(float(multi.iloc[1]["petiole_length_mm"]), 12.0, abs_tol=1e-2))

    def test_allometry_guards_rrpp_disparity_calibration_and_ecoregion_centroid_quarantine(self) -> None:
        al, cb, ec = self.data["allom"], self.data["calib"], self.data["eco"]
        self.assertTrue(float(al["het_auto_r2"]) > 0.25 and float(al["het_auto_p_int"]) < 0.02 and not bool(al["het_auto_corr"]) and float(al["het_auto_a1_diff"]) == 0.0 and bool(al["het_true_corr"]))
        self.assertTrue(float(al["par_auto_p_int"]) > 0.20 and bool(al["par_auto_corr"]) and bool(al["ins_csv"]) and not bool(al["fp_corr"]) and float(al["fp_a1_diff"]) == 0.0 and bool(al["hp_corr"]) and bool(al["hn_corr"]) and float(al["cor_pos"]) > 0.5 and float(al["cor_neg"]) > 0.5 and bool(al["rrpp_ok"]))
        self.assertEqual((cb["cal_mask"], cb["man_pet_na"], cb["man_bld_na"], cb["repro_is_na"]), ([True, False, False, False, False, False, False], [False, True, True], [False, True, True], [False, False, True]))
        self.assertTrue(math.isclose(float(cb["man_brown"][1]), 4.5, abs_tol=1e-4) and math.isclose(float(cb["repro_log1p"][0]), math.log1p(11.0), abs_tol=1e-4) and math.isclose(float(cb["repro_log1p"][1]), math.log1p(6.0), abs_tol=1e-4))
        self.assertEqual((cb["cfg_def"]["correct_allometry"], int(cb["cfg_def"]["num_pcs"]), int(cb["cfg_def"]["max_k"]), int(cb["cfg_def"]["random_seed"])), ("auto", 5, 8, 42))
        self.assertEqual((cb["cfg_cus"]["correct_allometry"], int(cb["cfg_cus"]["num_pcs"]), int(cb["cfg_cus"]["max_k"]), int(cb["cfg_cus"]["random_seed"])), ("true", 6, 5, 77))
        self.assertTrue(int(ec["cent_active_n"]) == 0 and bool(ec["cent_can1_fin"]) and sorted(ec["active_ecos"]) == ["Blue_Ridge", "Piedmont"] and int(ec["sum_max_active"]) <= 8 and int(ec["man_rg_groups"]) == 2 and int(ec["man_rg_vouchers"]) <= 16)


if __name__ == "__main__":
    unittest.main()
