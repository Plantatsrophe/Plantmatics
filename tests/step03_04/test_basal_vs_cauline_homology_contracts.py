"""
End-to-end regression suite enforcing strict basal vs. cauline foliar homology
separation across Steps 02 through 07, SQLite multi-plant consolidation,
4-gate trait audits, and R morphometric / ecological / synthesis contracts.
"""

from __future__ import annotations

import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from types import SimpleNamespace

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.db.store.db_cohort_consolidation import consolidate_false_multi_plant_splits_db
from tests._fixtures._lm3_native_test_helpers import seed_lm3_sqlite_and_assets
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_project_db
from plantmatics.vision.morphology.step02_rosette_organismal_readout import assemble_packera_voucher_readout
from plantmatics.vision.morphology.step02_rosette_crown_solver import _estimate_single_plant_crown
from plantmatics.vision.morphology.step02_scale_stature_rescue import sync_plant_individuals_scale_and_stature
from plantmatics.vision.rescore_and_audit.trait_audit_gates_stats import _src_for_trait


class TestBasalVsCaulineHomologyContracts(unittest.TestCase):
    def test_step02_consolidation_rezones_upper_merged_stem_leaves(self) -> None:
        """F6/Q5: Multi-plant SQLite consolidation re-zones upper sessile/clasping leaves to cauline."""
        with tempfile.TemporaryDirectory() as td:
            db_path = Path(td) / "consol.sqlite"
            conn = get_db_connection(db_path, init_schema=True)
            try:
                conn.execute(
                    "INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, image_path) "
                    "VALUES ('V_CONSOL_1', 'Packera aurea', 'Packera aurea', '/tmp/v1.jpg')"
                )
                conn.executemany(
                    "INSERT INTO plant_individuals (catalogNumber, plant_individual_id, crown_x, crown_y) "
                    "VALUES (?, ?, ?, ?)",
                    [
                        ("V_CONSOL_1", 0, 320.0, 1750.0),
                        ("V_CONSOL_1", 1, 290.0, 620.0),
                    ],
                )
                conn.executemany(
                    "INSERT INTO extracted_leaves (leaf_id, shape_id, catalogNumber, plant_individual_id, leaf_zone, "
                    "leaf_zone_confidence, bbox_x1, bbox_y1, bbox_x2, bbox_y2, area_px, petiole_to_blade_ratio, auriculate_clasping_score, contour_xy_json, efa_qc_pass) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, '[[0,0],[1,0],[0,1]]', 1)",
                    [
                        (1, "V_CONSOL_1_p0_leaf1", "V_CONSOL_1", 0, "basal", 0.90, 120, 1500, 340, 1850, 42000.0, 0.85, 0.02),
                        (2, "V_CONSOL_1_p0_leaf2", "V_CONSOL_1", 0, "basal", 0.92, 350, 1520, 580, 1880, 44000.0, 0.90, 0.01),
                        (3, "V_CONSOL_1_p1_leaf3", "V_CONSOL_1", 1, "basal", 0.55, 200, 420, 310, 640, 12000.0, 0.05, 0.42),
                        (4, "V_CONSOL_1_p1_leaf4", "V_CONSOL_1", 1, "basal", 0.58, 150, 1540, 360, 1860, 40000.0, 0.78, 0.03),
                    ],
                )
                conn.commit()
                stats = consolidate_false_multi_plant_splits_db(conn)
                conn.commit()
            finally:
                conn.close()

            self.assertEqual(stats["false_split_individuals_merged"], 1)
            conn2 = sqlite3.connect(str(db_path))
            try:
                rows = dict(
                    conn2.execute(
                        "SELECT leaf_id, leaf_zone || ':' || printf('%.2f', leaf_zone_confidence) FROM extracted_leaves"
                    ).fetchall()
                )
            finally:
                conn2.close()
            self.assertTrue(rows[3].startswith("cauline:"))
            self.assertGreaterEqual(float(rows[3].split(":")[1]), 0.80)
            self.assertTrue(rows[4].startswith("basal:"))

    def test_step02_crown_bractlet_stature_and_trait_audit_guards(self) -> None:
        """F7 + F9a/b/c: Unrooted lower-half crown, <6mm bractlet conf>=0.85, basal stature ratio, and Gate 1/2/4 masking."""
        # F9a: Unrooted shoot with upper cauline bases (y=200, 260) and lower basal bases (y=1500, 1580)
        poses = [
            {"p_base": np.array([280.0, 200.0]), "p_apex": np.array([260.0, 120.0]), "p_petiole_tip": None},
            {"p_base": np.array([290.0, 260.0]), "p_apex": np.array([330.0, 180.0]), "p_petiole_tip": None},
            {"p_base": np.array([300.0, 1500.0]), "p_apex": np.array([210.0, 1320.0]), "p_petiole_tip": None},
            {"p_base": np.array([310.0, 1580.0]), "p_apex": np.array([400.0, 1390.0]), "p_petiole_tip": None},
        ]
        crown_xy = _estimate_single_plant_crown(poses, root_pts=[])
        self.assertGreaterEqual(float(crown_xy[1]), 1450.0, "Unrooted crown fallback must anchor in lower half")

        # F9b + F9c: Seeded LM3 <6.0 mm bractlet forces cauline + conf>=0.85; cauline-only scape_to_basal_leaf_ratio is None
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            img_p = td_p / "BRACT_01.jpg"
            sheet = np.full((800, 600, 3), 240, dtype=np.uint8)
            sheet[280:330, 260:285] = (60, 110, 75)
            cv2.imwrite(str(img_p), sheet)
            lam_m = np.zeros((50, 25), dtype=np.uint8)
            cv2.ellipse(lam_m, (12, 25), (9, 20), 0, 0, 360, 255, -1)
            lm3_db, rep_dir = seed_lm3_sqlite_and_assets(td_p / "lm3", [{
                "image_stem": "BRACT_01", "original_path": str(img_p), "orig_h": 800, "orig_w": 600,
                "cf_px_per_cm": 100.0, "cf_source": "measured_from_ruler",
                "archival_detections": [((680, 380, 780, 580), "Label", 0.96)],
                "leaves": [{
                    "crop_bbox_sheet": (280, 260, 330, 285), "lamina_mask": lam_m, "oriented_mask": lam_m,
                    "solidity": 0.92, "circularity": 0.75, "landmark_meas": {"blade_length_px": 42.0, "blade_width_px": 18.0},
                }],
            }])
            parceled, _ = parcel_lm3_project_db(lm3_db, rep_dir, {"BRACT_01": {"catalogNumber": "BRACT_01", "image_path": str(img_p), "taxon": "Packera aurea"}}, td_p / "out", ect_enabled=False)
            dummy_pipe = SimpleNamespace(config=SimpleNamespace(segmentation=SimpleNamespace(segment_partial_leaves=False), phenology=None))
            bundle = assemble_packera_voucher_readout(dummy_pipe, parceled["BRACT_01"])
            self.assertEqual(len(bundle.extracted_records), 1)
            self.assertEqual(bundle.extracted_records[0]["leaf_zone"], "cauline")
            self.assertGreaterEqual(float(bundle.extracted_records[0]["leaf_zone_confidence"]), 0.85)

            db_p = td_p / "stature.sqlite"
            conn = get_db_connection(db_p, init_schema=True)
            try:
                conn.execute("INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, image_path) VALUES ('S_CAUL', 'Packera aurea', 'Packera aurea', '/tmp/s.jpg')")
                conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id, crown_x, crown_y, plant_height_px) VALUES ('S_CAUL', 0, 220.0, 950.0, 900.0)")
                conn.commit()
                el_df = pd.DataFrame([{
                    "catalogNumber": "S_CAUL", "plant_individual_id": 0, "leaf_zone": "cauline",
                    "is_calibrated_mm": 1, "pixels_per_mm": 10.0, "scale_source": "measured_from_ruler",
                    "petiole_length_px": 45.0, "blade_length_px": 180.0,
                }])
                sync_plant_individuals_scale_and_stature(conn, el_df, td_p)
                ratio_val = conn.execute("SELECT scape_to_basal_leaf_ratio FROM plant_individuals WHERE catalogNumber = 'S_CAUL'").fetchone()[0]
            finally:
                conn.close()
            self.assertIsNone(ratio_val)

        # F7: _src_for_trait masks Cauline_Only_Fallback on basal foliar families, keeps Heteroblasty/Reproductive
        df_aud = pd.DataFrame({
            "morph_tier_source": ["Basal_Rosette", "Cauline_Only_Fallback"],
            "solidity": [0.91, 0.42],
            "auriculate_clasping_score": [np.nan, 0.65],
            "heteroblasty_ect_distance": [0.44, 0.31],
            "involucre_height_mm": [7.5, 7.8],
        })
        self.assertEqual(len(_src_for_trait(df_aud, "solidity", "1_Outline_Topology")), 1)
        self.assertEqual(len(_src_for_trait(df_aud, "auriculate_clasping_score", "2_Margin_Sinus_Base")), 2)
        self.assertEqual(len(_src_for_trait(df_aud, "heteroblasty_ect_distance", "4_Heteroblasty")), 2)
        self.assertEqual(len(_src_for_trait(df_aud, "involucre_height_mm", "6_Reproductive")), 2)

    def test_r_steps_03_to_07_basal_cauline_homology_contracts(self) -> None:
        """Warm-R verification of F1-F5, F8, F9d, and Q1-Q4 across Steps 03, 04, 05, and 07."""
        if not rscript_available():
            self.skipTest("Rscript unavailable or --fast mode active.")
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "homology_res.json"
            r_code = f"""
            suppressPackageStartupMessages({{
              if (!exists("apply_otu_confidence_routing_tier", mode = "function")) source("plantmatics/morphometrics/dissected_and_eco/dissected_leaf_utils.R")
              if (!exists("fit_and_project_otu_ect_pca", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_ect_traits_utils.R")
              if (!exists("augment_step03_multiorgan_otu_traits", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_multiorgan_export_utils.R")
              if (!exists("build_step04_mfa_blocks", mode = "function")) source("plantmatics/morphometrics/gmm_cda/step04_batch_quarantine_utils.R")
              if (!exists("quarantine_cauline_only_basal_cols_r", mode = "function")) source("plantmatics/morphometrics/gmm_cda/step04_size_subspace_utils.R")
              if (!exists("compute_type_specimen_morph_control", mode = "function")) source("plantmatics/morphometrics/authority/authority_weighting_utils.R")
              if (!exists("compute_isolation_by_environment", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_phenology_ecotypes.R")
            }})

            # 1. F1: Multi-island basal leaf (efa_qc_pass=FALSE, ect_qc_pass=TRUE) stays Basal_Rosette; cauline never enters ECT_PC1..8
            ect_b1 <- matrix(seq(-1, 1, length.out = 32L * 360L), nrow = 32L, ncol = 360L)
            ect_b2 <- matrix(seq(-0.8, 0.9, length.out = 32L * 360L), nrow = 32L, ncol = 360L)
            ect_b3 <- matrix(seq(-0.5, 0.7, length.out = 32L * 360L), nrow = 32L, ncol = 360L)
            ect_b4 <- matrix(seq(-0.2, 0.5, length.out = 32L * 360L), nrow = 32L, ncol = 360L)
            ect_caul <- matrix(rep(99.0, 32L * 360L), nrow = 32L, ncol = 360L)
            lf_f1 <- data.frame(
              catalogNumber = c("MI_BAS", "B2", "B3", "B4", "CAUL_SHOOT"),
              plant_individual_id = 0L,
              leaf_zone = c("basal", "basal", "basal", "basal", "cauline"),
              efa_qc_pass = c(FALSE, TRUE, TRUE, TRUE, TRUE),
              ect_qc_pass = c(TRUE, TRUE, TRUE, TRUE, TRUE),
              is_contour_outlier = FALSE,
              solidity = c(0.38, 0.85, 0.88, 0.91, 0.45),
              stringsAsFactors = FALSE
            )
            sp_f1 <- data.frame(
              catalogNumber = c("MI_BAS", "B2", "B3", "B4", "CAUL_SHOOT"),
              plant_individual_id = 0L,
              is_type_specimen = FALSE,
              authority_weight = 1.0,
              is_passive = FALSE,
              solidity = c(0.38, 0.85, 0.88, 0.91, 0.45),
              stringsAsFactors = FALSE
            )
            ect_m_f1 <- rbind(as.numeric(ect_b1), as.numeric(ect_b2), as.numeric(ect_b3), as.numeric(ect_b4), as.numeric(ect_caul))
            sp_f1 <- apply_otu_confidence_routing_tier(sp_f1, lf_f1)
            ect_res <- fit_and_project_otu_ect_pca(ect_m_f1, lf_f1, sp_f1)
            f1_mi_basal <- identical(sp_f1$morph_tier_source[1L], "Basal_Rosette") && is.finite(ect_res$specimen_df$ECT_PC1[1L])
            f1_caul_na <- identical(sp_f1$morph_tier_source[5L], "Cauline_Only_Fallback") && is.na(ect_res$specimen_df$ECT_PC1[5L])

            # 2. F9d: Unconditional Basal_ vs Cauline_ MCD stratification protects cauline leaves from basal ellipsoid
            set.seed(42L)
            mcd_pcs <- rbind(cbind(rnorm(32L, 0.0, 0.08), rnorm(32L, 0.0, 0.08)), matrix(c(25.0, 25.0, 26.0, 26.0), ncol = 2L, byrow = TRUE))
            mcd_pool <- screen_regime_stratified_mcd_outliers(mcd_pcs, zone_vec = rep("basal", 34L))
            mcd_strat <- screen_regime_stratified_mcd_outliers(mcd_pcs, zone_vec = c(rep("basal", 32L), "cauline", "cauline"))
            f9d_strat <- all(mcd_pool[33:34]) && all(!mcd_strat[33:34])

            # 3. F4/Q3: Pure empirical basal median when s_min_bas <= 0.35; BLUP only on transitional 0.35 < s_min_bas <= 0.50
            lf_ont <- data.frame(
              catalogNumber = c(rep("CROWN_SH", 3L), rep("TRANS_SH", 3L), rep("CAUL_SH", 3L)),
              plant_individual_id = 0L,
              species_standardized = "Packera aurea",
              leaf_zone = c("basal", "cauline", "cauline", "basal", "cauline", "cauline", "cauline", "cauline", "cauline"),
              leaf_zone_confidence = c(0.90, 0.55, 0.90, 0.58, 0.68, 0.92, 0.52, 0.72, 0.95),
              A1 = c(1.00, 0.60, 0.20, 0.65, 0.40, 0.15, 0.55, 0.35, 0.15),
              D1 = c(0.50, 0.30, 0.10, 0.35, 0.22, 0.10, 0.30, 0.18, 0.08),
              ECT_PC1 = c(-1.0, 0.0, 1.0, -0.2, 0.4, 1.1, 0.2, 0.7, 1.2),
              solidity = c(0.92, 0.70, 0.52, 0.76, 0.62, 0.50, 0.68, 0.58, 0.48),
              aspect_ratio = c(1.3, 2.0, 2.8, 1.8, 2.3, 2.9, 2.1, 2.5, 3.0),
              efa_qc_pass = TRUE, is_contour_outlier = FALSE,
              stringsAsFactors = FALSE
            )
            sp_ont <- data.frame(
              catalogNumber = c("CROWN_SH", "TRANS_SH", "CAUL_SH"), plant_individual_id = 0L,
              species_standardized = "Packera aurea",
              morph_tier_source = c("Basal_Rosette", "Basal_Rosette", "Cauline_Only_Fallback"),
              A1 = c(1.00, 0.65, NA_real_), D1 = c(0.50, 0.35, NA_real_),
              ECT_PC1 = c(-1.0, -0.2, NA_real_), solidity = c(0.92, 0.76, NA_real_), aspect_ratio = c(1.3, 1.8, NA_real_),
              stringsAsFactors = FALSE
            )
            ont_r <- fit_apply_step03_ontogenetic_reaction_norms(lf_ont, sp_ont)
            q3_crown_unmodified <- abs(ont_r$solidity[1L] - 0.92) < 1e-6 && abs(ont_r$A1[1L] - 1.00) < 1e-6
            q3_trans_homologized <- ont_r$solidity[2L] > 0.76 && is.finite(ont_r$ontogeny_solidity_slope[2L])
            q3_caul_stays_na <- is.na(ont_r$solidity[3L]) && is.na(ont_r$A1[3L]) && is.finite(ont_r$ontogeny_solidity_slope[3L])

            # 4. F5/Q4 + F3/Q1: auriculate_clasping_score cauline-only + quarantine_cauline_only_basal_cols_r
            lf_ac <- data.frame(
              catalogNumber = c("B_ONLY", "B_CAUL", "B_CAUL", "C_ONLY"), plant_individual_id = 0L,
              leaf_zone = c("basal", "basal", "cauline", "cauline"),
              is_contour_outlier = FALSE, is_type_specimen = FALSE, is_calibrated_mm = TRUE,
              scale_source = "measured_from_ruler", blade_length_mm = c(35, 36, 18, 17), blade_width_mm = c(18, 19, 7, 6),
              auriculate_clasping_score = c(0.30, 0.28, 0.74, 0.81), sinus_indentation_ratio = c(0.12, 0.14, 0.45, 0.50),
              stringsAsFactors = FALSE
            )
            sp_ac <- data.frame(
              catalogNumber = c("B_ONLY", "B_CAUL", "C_ONLY"), plant_individual_id = 0L,
              morph_tier_source = c("Basal_Rosette", "Basal_Rosette", "Cauline_Only_Fallback"),
              is_calibrated_mm = TRUE, scale_source = "measured_from_ruler",
              area_mm2 = c(420, 440, 95), blade_length_mm = c(35, 36, 17), solidity = c(0.90, 0.89, 0.55),
              PC1 = c(1.1, 1.2, -2.5), Cauline_PC1 = c(NA_real_, -1.8, -2.1), cauline_solidity_med = c(NA_real_, 0.58, 0.55),
              stringsAsFactors = FALSE
            )
            sp_ac <- quarantine_cauline_only_basal_cols_r(augment_step03_multiorgan_otu_traits(sp_ac, lf_ac))
            q4_ac_b_only_na <- is.na(sp_ac$auriculate_clasping_score[1L])
            q4_ac_caul_ok <- abs(sp_ac$auriculate_clasping_score[2L] - 0.74) < 1e-4 && abs(sp_ac$auriculate_clasping_score[3L] - 0.81) < 1e-4
            q1_c_only_quar <- is.na(sp_ac$PC1[3L]) && is.na(sp_ac$solidity[3L]) && is.na(sp_ac$sinus_indentation_ratio[3L]) && is.finite(sp_ac$Cauline_PC1[3L])

            # 5. Q2: Clipped Cauline_Only_Fallback Type abstains from basal type_centroids & receives CLEAN / NA type_morph_mahal_d2
            tp_df <- data.frame(
              catalogNumber = c("TYPE_CAUL", sprintf("GOLD_%02d", 1:6), sprintf("OTH_%02d", 1:6)),
              species_standardized = c(rep("Packera aurea", 7L), rep("Packera obovata", 6L)),
              determiner_tier = c("Tier_0_Type", rep("Tier_1_Gold", 12L)),
              is_type_specimen = c(TRUE, rep(FALSE, 12L)),
              type_status = c("holotype", rep("", 12L)),
              morph_tier_source = c("Cauline_Only_Fallback", rep("Basal_Rosette", 12L)),
              basal_leaf_count = c(0L, rep(3L, 12L)),
              PC1 = c(999.0, rnorm(6L, -1.5, 0.10), rnorm(6L, 1.8, 0.10)),
              PC2 = c(-999.0, rnorm(6L, 0.2, 0.10), rnorm(6L, -0.3, 0.10)),
              stringsAsFactors = FALSE
            )
            tm_ctl <- compute_type_specimen_morph_control(
              tp_df, X_mat = as.matrix(tp_df[, c("PC1", "PC2")]),
              flags = rep(FALSE, nrow(tp_df)), triage = rep("LOW", nrow(tp_df)), reasons = rep("Init", nrow(tp_df))
            )
            q2_type_abstain <- !isTRUE(tm_ctl$has_empirical_type_anchor[1L]) &&
              abs(tm_ctl$type_centroids["Packera aurea", "PC1"] - (-1.5)) < 0.5 &&
              is.na(tm_ctl$type_morph_mahal_d2[1L]) && is.na(tm_ctl$is_typical_morphotype[1L]) && identical(tm_ctl$triage[1L], "CLEAN")

            # 6. Q4 MFA >= 0.90 Ontogeny gate & Step 05 Foliar_Morphology_IBE basal restriction
            mfa_df80 <- data.frame(
              PC1 = rnorm(20L), PC2 = rnorm(20L),
              auriculate_clasping_score_std = c(runif(16L, 0.1, 0.8), rep(NA_real_, 4L)),
              ontogeny_solidity_slope_std = c(rnorm(16L, -0.2, 0.05), rep(NA_real_, 4L))
            )
            mfa_df95 <- data.frame(PC1 = rnorm(20L), PC2 = rnorm(20L), auriculate_clasping_score_std = c(runif(19L, 0.1, 0.8), NA_real_))
            mfa_b80 <- build_step04_mfa_blocks(mfa_df80, c("PC1", "PC2"), c("auriculate_clasping_score_std", "ontogeny_solidity_slope_std"), seq_len(20L))
            mfa_b95 <- build_step04_mfa_blocks(mfa_df95, c("PC1", "PC2"), c("auriculate_clasping_score_std"), seq_len(20L))
            q4_mfa_sparse_excluded <- !("Ontogeny" %in% names(mfa_b80)) && ("Ontogeny" %in% names(mfa_b95))

            ibe_df <- data.frame(
              morph_tier_source = c(rep("Basal_Rosette", 12L), rep("Cauline_Only_Fallback", 4L)),
              PC1 = c(seq(-1.5, 1.5, length.out = 12L), rep(NA_real_, 4L)),
              PC2 = c(rnorm(12L, 0, 0.3), rep(NA_real_, 4L)),
              delta_doy = rnorm(16L, 0, 4.0),
              fine_soil_ph = seq(4.8, 7.2, length.out = 16L),
              bio1_temp_mean = seq(9.0, 15.0, length.out = 16L),
              longitude = seq(-82.0, -78.0, length.out = 16L),
              latitude = seq(34.5, 37.5, length.out = 16L),
              stringsAsFactors = FALSE
            )
            ibe_out <- compute_isolation_by_environment(ibe_df, edaph_vars = "fine_soil_ph", clim_vars = "bio1_temp_mean", n_perm = 19L)
            fol_n <- ibe_out$N_Specimens[ibe_out$Modality == "Foliar_Morphology_IBE"]
            ant_n <- ibe_out$N_Specimens[ibe_out$Modality == "Anthesis_Phenology_IBE"]
            s05_ibe_ok <- identical(as.integer(fol_n), 12L) && identical(as.integer(ant_n), 16L)

            # 7. F8: Stage 06 OOF CDA & dichotomous key mask Cauline_Only_Fallback on basal traits while keeping cauline clasping
            s06_df <- data.frame(
              morph_tier_source = c(rep("Basal_Rosette", 20L), rep("Cauline_Only_Fallback", 4L)),
              determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, is_calibrated_mm = TRUE,
              decimalLatitude = seq(35.0, 37.3, length.out = 24L), decimalLongitude = seq(-81.5, -79.2, length.out = 24L),
              PC1 = c(rnorm(10L, -2.0, 0.2), rnorm(10L, 2.0, 0.2), rep(NA_real_, 4L)),
              PC2 = c(rnorm(10L, 0.3, 0.2), rnorm(10L, -0.3, 0.2), rep(NA_real_, 4L)),
              solidity = c(rnorm(10L, 0.90, 0.02), rnorm(10L, 0.55, 0.02), rep(0.10, 4L)),
              auriculate_clasping_score = c(runif(10L, 0.05, 0.15), runif(10L, 0.65, 0.85), runif(2L, 0.06, 0.14), runif(2L, 0.68, 0.82)),
              stringsAsFactors = FALSE
            )
            lin_v <- c(rep("Lin_A", 10L), rep("Lin_B", 10L), "Lin_A", "Lin_A", "Lin_B", "Lin_B")
            oof_r <- run_candidate_lineage_oof_cda(s06_df, lin_v, morph_cols = c("PC1", "PC2", "solidity"))
            key_r <- build_dichotomous_key_table(s06_df, lin_v)
            f8_oof_caul_na <- all(is.na(oof_r$oof_pred[21:24])) && all(is.na(oof_r$cv1[21:24])) && all(!is.na(oof_r$cv1[1:20]))
            f8_key_sol_n <- key_r$n_measured[key_r$trait_name == "solidity"]
            f8_key_ac_n <- key_r$n_measured[key_r$trait_name == "auriculate_clasping_score"]
            f8_key_ok <- identical(as.integer(f8_key_sol_n), 20L) && identical(as.integer(f8_key_ac_n), 24L)

            jsonlite::write_json(list(
              f1_mi_basal = f1_mi_basal, f1_caul_na = f1_caul_na, f9d_strat = f9d_strat,
              q3_crown_unmodified = q3_crown_unmodified, q3_trans_homologized = q3_trans_homologized, q3_caul_stays_na = q3_caul_stays_na,
              q4_ac_b_only_na = q4_ac_b_only_na, q4_ac_caul_ok = q4_ac_caul_ok, q1_c_only_quar = q1_c_only_quar,
              q2_type_abstain = q2_type_abstain, q4_mfa_sparse_excluded = q4_mfa_sparse_excluded,
              s05_ibe_ok = s05_ibe_ok, f8_oof_caul_na = f8_oof_caul_na, f8_key_ok = f8_key_ok
            ), {json.dumps(str(out_json))}, auto_unbox = TRUE)
            """
            proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step07")
            self.assertEqual(proc.returncode, 0, msg=f"R homology contract test failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_json.read_text(encoding="utf-8"))
            for k, val in res.items():
                self.assertTrue(val, f"Contract {k} failed: {res}")


if __name__ == "__main__":
    unittest.main()
