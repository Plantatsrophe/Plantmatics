#!/usr/bin/env python3
"""Warm-R tests for Step 04 adaptive anchor promotion, type Mahalanobis immunity, heterotypic/open overrides, and basionym centroids."""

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

from tests._fixtures._r_session import rscript_available, run_warm_r_cmd


def _seed_zero_gold_and_basionyms(tmp_p: Path) -> tuple[Path, Path]:
    # 1. Zero-Gold / Zero-Silver species adaptive anchor promotion
    rng = np.random.default_rng(202604)
    specs = [
        ("Packera dubia", (-5.0, -1.8, 0.4), ["Tier_1_Gold"] * 5 + ["Tier_2_Silver"] * 4 + ["Tier_3_Bronze"] * 3),
        ("Packera anonyma", (5.0, -1.5, -0.4), ["Tier_2_Silver"] * 3 + ["Tier_3_Bronze"] * 7),
        ("Packera serpenticola", (0.0, 4.8, 0.8), ["Tier_3_Bronze"] * 10),
    ]
    rows, v_rows = [], []
    for s_idx, (sp, (c1, c2, c3), tiers) in enumerate(specs):
        for j, tier in enumerate(tiers):
            cat = f"ADAPT_{s_idx}_{j:02d}"
            pc1, pc2, pc3 = float(c1 + rng.normal(0, 0.16)), float(c2 + rng.normal(0, 0.16)), float(c3 + rng.normal(0, 0.12))
            if sp == "Packera dubia" and j == len(tiers) - 1:
                pc1, pc2, pc3 = 5.05, -1.45, -0.38
            elif sp == "Packera anonyma" and j == len(tiers) - 1:
                pc1, pc2, pc3 = -18.0, 16.0, 9.0
            elif sp == "Packera serpenticola" and j == len(tiers) - 1:
                pc1, pc2, pc3 = 19.0, -17.0, -8.0
            cs = float(26.0 + 0.9 * j)
            rec = {"catalogNumber": cat, "plant_individual_id": 0, "basal_leaf_count": 3, "morph_tier_source": "Basal_Rosette", "species_raw": sp, "scientificName": sp, "determiner_tier": tier, "PC1": pc1, "PC2": pc2, "PC3": pc3, "PC4": float(rng.normal(0, 0.1)), "PC5": float(rng.normal(0, 0.1)), "foliar_variance": 0.02, "leaf_count": 3, "centroid_size": cs, "log_centsize": float(np.log(cs)), "is_calibrated_mm": True, "aspect_ratio": float(1.9 + 0.2 * s_idx + rng.normal(0, 0.04)), "solidity": 0.90, "archetype_score": 0.94}
            for k in range(1, 13):
                rec[f"A{k}"] = float((pc1 * 0.06) / k + rng.normal(0, 0.002)); rec[f"B{k}"] = 0.0; rec[f"C{k}"] = 0.0; rec[f"D{k}"] = float((pc2 * 0.06) / k + rng.normal(0, 0.002))
            rows.append(rec)
            v_rows.append({"catalogNumber": cat, "species_raw": sp, "determiner_tier": tier, "institutionCode": "NCU" if j % 2 == 0 else "DUKE", "stateProvince": "NC", "county": "Orange", "decimalLatitude": 35.91, "decimalLongitude": -79.05, "regional_group": "Piedmont", "doy": 115 + j})
    zg_d = tmp_p / "zg"; zg_d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(zg_d / "harm.csv", index=False); pd.DataFrame(v_rows).to_csv(zg_d / "vouch.csv", index=False)

    # 2. Basionym-level type centroids (Cineraria dubia vs Senecio alabamensis) + sterile-safe log1p_capitulum_count + blade CIE L*
    rng2 = np.random.default_rng(20261112)
    bv, bh, br = [], [], []
    for i in range(24):
        is_m2, cat = i >= 12, f"DUB_BAS_{i:02d}"
        sp_raw, ts = ("Cineraria dubia Spreng.", "Holotype") if i == 0 else (("Senecio alabamensis Britton", "Holotype") if i == 12 else ("Packera dubia", ""))
        pc1, pc2 = float(rng2.normal(3.2 if is_m2 else -3.2, 0.22)), float(rng2.normal(-1.2 if is_m2 else 1.2, 0.22))
        cap = 0 if i in (5, 17) else (int(rng2.integers(24, 42)) if is_m2 else int(rng2.integers(4, 9)))
        bv.append({"catalogNumber": cat, "institutionCode": "NCU" if i % 2 == 0 else "US", "scientificName": sp_raw, "species_raw": sp_raw, "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "type_status": ts, "decimalLatitude": 35.2 + 0.08 * i, "decimalLongitude": -80.5 + 0.08 * i, "stateProvince": "North Carolina", "regional_group": "Southeastern_Plains" if is_m2 else "Piedmont"})
        bh.append({"catalogNumber": cat, "plant_individual_id": 0, "morph_tier_source": "Basal_Rosette", "basal_leaf_count": 3, "scale_source": "ruler_calibrated", "is_calibrated_mm": True, "pixels_per_mm": 23.6, "centroid_size": 45.0, "log_centsize": float(np.log10(45.0)), "A1": 1.0, "D1": 0.5, "A2": 0.1 * pc1, "D2": 0.1 * pc2, "A3": 0.02, "D3": 0.02, "A4": 0.01, "D4": 0.01, "PC1": pc1, "PC2": pc2, "PC3": float(rng2.normal(0, 0.15)), "PC4": float(rng2.normal(0, 0.12)), "PC5": float(rng2.normal(0, 0.10)), "solidity": 0.86, "dissection_index": 1.22, "blade_cie_l_norm": round(float(rng2.normal(0.41 if is_m2 else 0.74, 0.025)), 4), "blade_cie_l_sd": round(float(rng2.normal(1.05 if is_m2 else 3.85, 0.18)), 4)})
        br.append({"catalogNumber": cat, "plant_individual_id": 0, "capitula_count": cap, "AR_inv": np.nan if cap == 0 else 1.28})
    bas_d = tmp_p / "bas"; bas_d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(bv).to_csv(bas_d / "vouch.csv", index=False); pd.DataFrame(bh).to_csv(bas_d / "harm.csv", index=False); pd.DataFrame(br).to_csv(bas_d / "repro.csv", index=False)
    return zg_d, bas_d


class TestStep04TypeControlsAndBasionyms(unittest.TestCase):
    """Batched warm-R tests for adaptive anchor promotion, type Mahalanobis immunity, heterotypic/open overrides, and basionym centroids."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s04_typ_")
        cls.tmp_p = Path(cls._tmp.name)
        cls.zg_d, cls.bas_d = _seed_zero_gold_and_basionyms(cls.tmp_p)
        cls.json_out = cls.tmp_p / "s04_typ_res.json"
        r_script = cls.tmp_p / "run_s04_typ.R"
        r_script.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite) }})
            zd <- "{cls.zg_d.as_posix()}"; bd <- "{cls.bas_d.as_posix()}"

            # 1. Zero-Gold adaptive anchor promotion + Basionym type centroids end-to-end runs
            run_gmm_morphotools_pipeline(parse_args_robust(c(
              "--vouchers", file.path(zd, "vouch.csv"), "--harmonics", file.path(zd, "harm.csv"),
              "--output-flags", file.path(zd, "flags.csv"), "--output-report", file.path(zd, "bic.csv"),
              "--output-plot", file.path(zd, "fig04b.png"), "--output-batch-audit", file.path(zd, "batch.csv"),
              "--allometry-report", file.path(zd, "allom.csv"), "--allometry-pairwise", file.path(zd, "pw.csv"),
              "--allometry-plot", file.path(zd, "fig04a.png"), "--permutations", "19"
            )))
            run_gmm_morphotools_pipeline(parse_args_robust(c(
              "--vouchers", file.path(bd, "vouch.csv"), "--harmonics", file.path(bd, "harm.csv"),
              "--reproductive", file.path(bd, "repro.csv"), "--output-flags", file.path(bd, "flags.csv"),
              "--output-report", file.path(bd, "bic.csv"), "--allometry-report", file.path(bd, "allom.csv"),
              "--output-batch-audit", file.path(bd, "batch.csv"), "--output-plot", file.path(bd, "plot.png"),
              "--intraspecific-mode", "--focal-taxon", "Packera dubia", "--permutations", "19"
            )))

            # 2. Type immunity, EB pinning, Kish N_eff LW cov, two-sample scaling, & per-species is_typical_morphotype
            set.seed(202611)
            t_id <- .identify_type_specimen_vec(data.frame(type_status = c("Holotype","Isolectotype","Paratype","Syntype","Not a type",NA_character_), stringsAsFactors = FALSE))
            df_anc <- data.frame(catalogNumber = c("HOLO_EXTREME","GOLD_EXTREME_OUTLIER", paste0("G_",1:18), paste0("O_",1:12)), plant_individual_id = 0L, species_standardized = c(rep("Packera dubia", 20L), rep("Packera obovata", 12L)), determiner_tier = "Tier_1_Gold", type_status = c("Holotype","None", rep("None",18L), "Lectotype", rep("None",11L)), morph_tier_source = "Basal_Rosette", PC1 = c(-4.8, 14.5, rnorm(18,-1.8,0.18), 4.2, rnorm(11,3.8,0.18)), PC2 = c(3.9, -12.0, rnorm(18,0.4,0.18), -1.1, rnorm(11,-0.9,0.18)), PC3 = c(2.6, 9.5, rnorm(18,0.1,0.15), -0.4, rnorm(11,-0.3,0.15)), stringsAsFactors = FALSE)
            X_anc <- as.matrix(df_anc[, c("PC1","PC2","PC3")])
            anc_o <- select_adaptive_reference_anchors(df_anc, feature_matrix = X_anc, taxon_col = "species_standardized")
            w_act <- compute_empirical_bayes_authority_weights(df_anc, mode = "active_passive", active_mask = anc_o$active_mask, target_modality = "morph")
            w_cnt <- compute_empirical_bayes_authority_weights(df_anc, mode = "continuous_prior_posterior", active_mask = anc_o$active_mask, target_modality = "morph")
            X_lw <- scale(X_anc[anc_o$active_mask, , drop = FALSE], center = TRUE, scale = FALSE)
            lw_u <- compute_ledoit_wolf_cov(stats::cov(X_lw), X_centered = X_lw, n_obs = nrow(X_lw))
            lw_s <- compute_ledoit_wolf_cov(stats::cov(X_lw), X_centered = X_lw, n_obs = nrow(X_lw), weights = c(100.0, rep(0.05, nrow(X_lw) - 1L)))
            df_ts <- df_anc[c(1, 3:10, 21:28), ]; X_ts <- as.matrix(df_ts[, c("PC1","PC2","PC3")])
            tc_1 <- compute_type_specimen_morph_control(df_ts, X_ts, S_reg = diag(3), taxon_col = "species_standardized")
            df_anc$gmm_cluster <- c(2L, 3L, rep(2L, 18L), rep(1L, 12L)); df_anc$gmm_uncertainty <- 0.04
            cda_a <- run_canonical_discriminant_analysis(df_anc, c("PC1","PC2","PC3"), c("Packera dubia","Packera obovata"))
            aud_a <- audit_misidentifications(df_anc, cda_a, list(classification = df_anc$gmm_cluster, uncertainty = df_anc$gmm_uncertainty))
            df_typ <- data.frame(catalogNumber = c("DT","DG1","DG2","OT","OG1","OG2"), plant_individual_id = 0L, species_standardized = c(rep("Packera dubia",3L), rep("Packera obovata",3L)), determiner_tier = "Tier_1_Gold", authority_weight = 0.98, type_status = c("Holotype","None","None","Holotype","None","None"), is_type_specimen = c(TRUE,FALSE,FALSE,TRUE,FALSE,FALSE), gmm_cluster = c(1L,1L,1L,2L,2L,2L), PC1 = c(-2.2,-2.15,-2.25,2.3,2.25,2.35), PC2 = c(0.1,0.12,0.08,-0.1,-0.12,-0.08), stringsAsFactors = FALSE)
            ctrl_sp <- compute_type_specimen_morph_control(df_typ, as.matrix(df_typ[, c("PC1","PC2")]), taxon_col = "species_standardized")

            # 3. Homotypic immunity vs heterotypic type demotion, locus classicus fallback, & open/hybrid concept overrides
            set.seed(707L)
            df_t7 <- data.frame(catalogNumber = c(sprintf("A_%02d",1:9),"HOLO_EXTREME","DUB_HOLO",sprintf("D_%02d",1:12),"HET_TYPE_EXTREME","MCD_GOLD_OUTLIER"), plant_individual_id = 0L, species_standardized = c(rep("Packera aurea",10L), rep("Packera dubia",15L)), scientificName = c(rep("Packera aurea",10L), rep("Packera dubia",15L)), determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", type_status = c(rep("",9L),"Holotype","Holotype",rep("",12L),"Holotype",""), is_type_specimen = c(rep(FALSE,9L),TRUE,TRUE,rep(FALSE,12L),TRUE,FALSE), typified_basionym = c(rep("",9L),"Senecio aureus","Cineraria dubia",rep("",12L),"Senecio alabamensis",""), concept_synonymy_status = c(rep("Accepted_Sensu_Stricto",9L),"Homotypic_Synonym","Homotypic_Synonym",rep("Accepted_Sensu_Stricto",12L),"Heterotypic_Synonym","Accepted_Sensu_Stricto"), solidity = 0.85, is_dissected = FALSE, decimalLatitude = seq(34.5,38.1,length.out=25L), decimalLongitude = seq(-83.0,-79.4,length.out=25L), PC1 = c(rnorm(9,-3,0.2),-12,3,rnorm(12,3,0.2),9.5,11), PC2 = c(rnorm(9,0,0.2),8,0,rnorm(12,0,0.2),8,9), PC3 = c(rnorm(9,0,0.2),6,0,rnorm(12,0,0.2),6,-7), stringsAsFactors = FALSE)
            anc_t7 <- select_adaptive_reference_anchors(df_t7, as.matrix(df_t7[, c("PC1","PC2","PC3")]), taxon_col = "species_standardized")
            cda_t7 <- run_canonical_discriminant_analysis(df_t7, c("PC1","PC2","PC3"), c("Packera aurea","Packera dubia"), intraspecific_mode = FALSE)
            df_t7$anchor_tier_source <- cda_t7$anchor_tier_source
            tc_t7 <- compute_type_specimen_morph_control(df_t7, cda_t7$X_proj, cda_t7$S_reg, cda_t7, flags = rep(FALSE,25L), triage = rep("CLEAN",25L), reasons = rep("Verified",25L))
            aud_t7 <- audit_misidentifications(df_t7, cda_t7)

            X_nh <- rbind(cbind(rnorm(4,0,0.04), rnorm(4,0,0.04)), cbind(rnorm(6,3,0.1), rnorm(6,3,0.1)), c(8.5,8.5))
            df_nh <- data.frame(catalogNumber = sprintf("NH%d", 1:11), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", stateProvince = c(rep("South Carolina",10L),"Alabama"), county = c(rep("Lancaster",4L), rep("Pickens",6L),"Houston"), locus_classicus_text = "Forty Acre Rock (Flat Rock), Lancaster County and Kershaw County, South Carolina", type_status = c(rep("",10L),"Holotype"), typified_basionym = c(rep("",10L),"Senecio alabamensis"), concept_synonymy_status = c(rep("Accepted_Sensu_Stricto",10L),"Heterotypic_Synonym"), EFA_PC1 = X_nh[,1L], EFA_PC2 = X_nh[,2L], stringsAsFactors = FALSE)
            nh_r <- compute_type_specimen_morph_control(df_nh, X_nh, reasons = rep("Verified",11L), triage = rep("CLEAN",11L), flags = rep(FALSE,11L))

            za <- c(0,-0.45,0.45,-0.35,0.35,-0.25,0.25,-0.15,0.15,0); zb <- c(0,0.3,0.3,-0.4,-0.4,0.2,0.2,-0.1,-0.1,0); zc <- c(0,0.2,-0.2,-0.3,0.3,0.35,-0.35,-0.25,0.25,0)
            df_oh <- data.frame(catalogNumber = c(sprintf("OA_%02d",1:10), sprintf("OD_%02d",1:10), "HYB_01", "OPEN_AFF_01"), plant_individual_id = 0L, species_standardized = c(rep("Packera aurea",10L), rep("Packera dubia",12L)), scientificName = c(rep("Packera aurea",10L), rep("Packera dubia",12L)), verbatim_taxon_concept = c(rep("Packera aurea",10L), rep("Packera dubia",10L), "Packera aurea x Packera dubia", "Packera aff. dubia"), concept_synonymy_status = c("Homotypic_Synonym", rep("Accepted_Sensu_Stricto",9L), "Homotypic_Synonym", rep("Accepted_Sensu_Stricto",9L), "Hybrid_Formula", "Open_Nomenclature"), is_open_or_hybrid_concept = c(rep(FALSE,20L), TRUE, TRUE), determiner_tier = c(rep("Tier_1_Gold",21L), "Tier_2_Silver"), type_status = c("Holotype", rep("",9L), "Holotype", rep("",11L)), is_type_specimen = c(TRUE, rep(FALSE,9L), TRUE, rep(FALSE,11L)), typified_basionym = c("Senecio aureus", rep("",9L), "Cineraria dubia", rep("",11L)), morph_tier_source = "Basal_Rosette", solidity = 0.85, is_dissected = FALSE, decimalLatitude = c(seq(34.5,36.3,length.out=10L), seq(37.0,38.8,length.out=10L), 36.6, 36.8), decimalLongitude = c(seq(-83.0,-81.2,length.out=10L), seq(-80.5,-78.7,length.out=10L), -80.9, -80.7), PC1 = c(-3+za, 3-za, 0, -3), PC2 = c(zb, -zb, 0, 0), PC3 = c(zc, -zc, 0, 0), stringsAsFactors = FALSE)
            cda_oh <- run_canonical_discriminant_analysis(df_oh, c("PC1","PC2","PC3"), c("Packera aurea","Packera dubia"), intraspecific_mode = FALSE)
            aud_oh <- audit_misidentifications(df_oh, cda_oh); df_oh$self_morph_mahal_d2 <- cda_oh$self_morph_mahal_d2; df_oh$self_morph_df <- cda_oh$self_morph_df
            ov_oh <- apply_open_or_hybrid_concept_audit_overrides(df_oh, cda_oh, flags = rep(FALSE,22L), triage = rep("CLEAN",22L), reasons = rep("Verified",22L), misid_flags = rep(FALSE,22L), p_audit = 3L)

            res <- list(
              type_ok = identical(as.integer(t_id$type_rank), c(2L,2L,1L,1L,0L,0L)) && isTRUE(anc_o$active_mask[1L]) && anc_o$anchor_tier_source[1L] == "Tier_0_Type_Anchor" && !isTRUE(anc_o$active_mask[2L]) && w_act[1L] > 1.35 * median(w_act[3:20]) && abs(w_cnt[1L] - 3.0) < 1e-6 && attr(lw_s, "n_eff") < attr(lw_u, "n_eff") && attr(lw_s, "shrinkage_lambda") >= attr(lw_u, "shrinkage_lambda") && abs(tc_1$type_morph_mahal_d2[2L] - round(0.5 * sum((X_ts[2,] - X_ts[1,])^2), 4)) < 1e-4 && abs(tc_1$type_morph_mahal_d2[1L]) < 1e-8 && isTRUE(aud_a$is_typical_morphotype[1L]) && !isTRUE(aud_a$is_typical_morphotype[2L]) && !isTRUE(aud_a$morphometric_outlier_flag[1L]) && aud_a$nearest_type_morph_taxon[21L] == "Packera obovata" && all(ctrl_sp$is_typical_morphotype),
              het_ok = isTRUE(anc_t7$active_mask[10L]) && anc_t7$anchor_tier_source[10L] == "Tier_0_Type_Anchor" && cda_t7$authority_weight[10L] > 0 && !isTRUE(anc_t7$active_mask[24L]) && anc_t7$anchor_tier_source[24L] == "Passive_Heterotypic_Type_Audit" && cda_t7$authority_weight[24L] == 0 && !isTRUE(tc_t7$flags[24L]) && !isTRUE(aud_t7$misidentification_flag[24L]) && tc_t7$triage[24L] == "HIGH" && aud_t7$triage_priority[24L] == "HIGH" && grepl("^Heterotypic_Type_Divergence_", tc_t7$reasons[24L]) && !isTRUE(cda_t7$is_active[25L]) && cda_t7$authority_weight[25L] == 0 && !any(nh_r$has_empirical_type_anchor) && abs(nh_r$type_centroids["Packera dubia", 1L]) < 0.35 && grepl("^Heterotypic_Type_Divergence_Senecio_alabamensis", nh_r$reasons[11L]),
              oh_ok = cda_oh$posterior_prob[21L] < 0.80 && !isTRUE(aud_oh$misidentification_flag[21L]) && !isTRUE(ov_oh$misid_flags[21L]) && aud_oh$triage_priority[21L] == "HIGH" && aud_oh$anchor_tier_source[21L] == "Passive_Open_or_Hybrid_Concept" && grepl("^Hybrid_Concept_Intermediate_", aud_oh$discordance_reason[21L]) && cda_oh$posterior_prob[22L] >= 0.90 && cda_oh$self_morph_mahal_d2[22L] > 15 && isTRUE(aud_oh$misidentification_flag[22L]) && isTRUE(ov_oh$flags[22L]) && isTRUE(ov_oh$misid_flags[22L]) && grepl("^Open_Nomenclature_Reassignment_Candidate_to_", aud_oh$discordance_reason[22L])
            )
            jsonlite::write_json(res, "{cls.json_out.as_posix()}", auto_unbox = TRUE, na = "null")
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step04", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not cls.json_out.exists():
            raise RuntimeError(f"Batched Step 04 type controls Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_zero_gold_adaptive_anchor_promotion_and_basionym_type_centroids(self) -> None:
        fz = pd.read_csv(self.zg_d / "flags.csv")
        self.assertEqual((len(fz), set(fz["cda_predicted_taxon"].dropna().unique())), (32, {"Packera dubia", "Packera anonyma", "Packera serpenticola"}))
        for col in ("min_congener_mahal_d2", "min_congener_taxon", "open_set_novelty_p", "is_confident_label_noise"):
            self.assertTrue(col in fz.columns and fz[col].notna().all(), col)
        an_p = fz[(fz["species_standardized"] == "Packera anonyma") & (fz["determiner_tier"] == "Tier_3_Bronze") & (fz["authority_weight"] > 0)]
        sr_p = fz[(fz["species_standardized"] == "Packera serpenticola") & (fz["authority_weight"] > 0)]
        self.assertTrue(len(an_p) >= 3 and len(sr_p) >= 5)
        for oc in ("ADAPT_1_09", "ADAPT_2_09"):
            r = fz[fz["catalogNumber"] == oc].iloc[0]
            self.assertTrue(float(r["authority_weight"]) == 0.0 and bool(r["is_passive"]))
        dm = fz[fz["catalogNumber"] == "ADAPT_0_11"].iloc[0]
        self.assertEqual((str(dm["cda_predicted_taxon"]), str(dm["discordance_reason"])), ("Packera anonyma", "Packera_dubia_Discordant_to_Packera_anonyma"))

        fb = pd.read_csv(self.bas_d / "flags.csv")
        for col in ("nearest_type_basionym", "nearest_type_basionym_d2", "log1p_capitulum_count", "blade_cie_l_norm", "blade_cie_l_sd"):
            self.assertIn(col, fb.columns)
        self.assertTrue(fb[fb["catalogNumber"].isin(["DUB_BAS_05", "DUB_BAS_17"])]["log1p_capitulum_count"].isna().all() and fb[~fb["catalogNumber"].isin(["DUB_BAS_05", "DUB_BAS_17"])]["log1p_capitulum_count"].notna().all())
        self.assertTrue((fb[fb["catalogNumber"].isin([f"DUB_BAS_{i:02d}" for i in range(12)])]["nearest_type_basionym"] == "Cineraria dubia").all() and (fb[fb["catalogNumber"].isin([f"DUB_BAS_{i:02d}" for i in range(12, 24)])]["nearest_type_basionym"] == "Senecio alabamensis").all())
        self.assertTrue(abs(float(fb.loc[fb["catalogNumber"] == "DUB_BAS_00", "nearest_type_basionym_d2"].iloc[0])) < 1e-4 and abs(float(fb.loc[fb["catalogNumber"] == "DUB_BAS_12", "nearest_type_basionym_d2"].iloc[0])) < 1e-4)

    def test_nomenclatural_type_immunity_heterotypic_demotion_and_open_hybrid_overrides(self) -> None:
        for k in ("type_ok", "het_ok", "oh_ok"):
            self.assertTrue(bool(self.data[k]), f"Failed Step 04 type control block {k}: {self.data}")


if __name__ == "__main__":
    unittest.main()
