#!/usr/bin/env python3
"""
Regression tests for end-to-end physical size calibration, stature rescue,
zero shape-to-size imputation on uncalibrated sheets, compact Escofier-Pages
block-balanced + conformal Size-envelope OSR, and Step 07 size-aware novel-taxa
evaluation (`PACPAUPAR1` / `NCU00438250` invariants).
"""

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
from plantmatics.vision.morphology.step02_scale_stature_rescue import (
    MANUAL_LANDMARK_SOURCE,
    load_curated_scale_overrides,
    rezone_detached_vertical_cauline_shoots,
)


class TestSizeCalibrationAndWeighting(unittest.TestCase):
    """Verify audited landmark calibration, zero size fabrication, and conformal size gating."""

    def test_curated_scale_overrides_and_detached_cauline_rezone(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            data_dir = Path(td) / "data"
            tax_dir = data_dir / "taxonomy"
            tax_dir.mkdir(parents=True, exist_ok=True)
            (tax_dir / "curated_scale_overrides.csv").write_text(
                "catalogNumber,pixels_per_mm,span_px,span_mm\n"
                "NCU00438250,9.9301,,\n"
                "NCU00445611,,1062.0,100.0\n"
                "NCU00445867,10.1250,,\n"
                "OUT_OF_RANGE,120.0,,\n",
                encoding="utf-8",
            )
            overrides = load_curated_scale_overrides(data_dir)
        self.assertIn("NCU00438250", overrides)
        self.assertIn("NCU00445611", overrides)
        self.assertIn("NCU00445867", overrides)
        self.assertNotIn("OUT_OF_RANGE", overrides)
        self.assertAlmostEqual(overrides["NCU00438250"], 9.9301, places=2)
        self.assertAlmostEqual(overrides["NCU00445611"], 10.62, places=2)
        self.assertEqual(MANUAL_LANDMARK_SOURCE, "manual_landmark_calibrated")

        el_df = pd.DataFrame([
            # pid=0 & pid=1: compact entire basal rosettes
            {"catalogNumber": "NCU_TEST", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "solidity": 0.92, "area_px": 11500.0, "blade_length_px": 240.0, "bbox_x1": 1500, "bbox_y1": 2400, "bbox_x2": 1650, "bbox_y2": 2650, "crown_y": 2900.0, "eff_capitula_count": 0, "is_calibrated_mm": 1, "petiole_length_px": 180.0, "petiole_length_mm": 18.0, "petiole_to_blade_ratio": 0.75},
            {"catalogNumber": "NCU_TEST", "plant_individual_id": 0, "leaf_id": 2, "leaf_zone": "basal", "solidity": 0.91, "area_px": 10800.0, "blade_length_px": 230.0, "bbox_x1": 1620, "bbox_y1": 2420, "bbox_x2": 1780, "bbox_y2": 2660, "crown_y": 2900.0, "eff_capitula_count": 0, "is_calibrated_mm": 1, "petiole_length_px": 170.0, "petiole_length_mm": 17.0, "petiole_to_blade_ratio": 0.74},
            # pid=2: headless vertical flowering stem with 3 dissected cauline leaves
            {"catalogNumber": "NCU_TEST", "plant_individual_id": 2, "leaf_id": 3, "leaf_zone": "basal", "solidity": 0.38, "area_px": 6500.0, "blade_length_px": 210.0, "bbox_x1": 480, "bbox_y1": 1290, "bbox_x2": 560, "bbox_y2": 1410, "crown_y": 2780.0, "eff_capitula_count": 0, "is_calibrated_mm": 1, "petiole_length_px": 30.0, "petiole_length_mm": 3.0, "petiole_to_blade_ratio": 0.14},
            {"catalogNumber": "NCU_TEST", "plant_individual_id": 2, "leaf_id": 4, "leaf_zone": "basal", "solidity": 0.42, "area_px": 7100.0, "blade_length_px": 220.0, "bbox_x1": 495, "bbox_y1": 1620, "bbox_x2": 650, "bbox_y2": 1730, "crown_y": 2780.0, "eff_capitula_count": 0, "is_calibrated_mm": 1, "petiole_length_px": 30.0, "petiole_length_mm": 3.0, "petiole_to_blade_ratio": 0.14},
            {"catalogNumber": "NCU_TEST", "plant_individual_id": 2, "leaf_id": 5, "leaf_zone": "basal", "solidity": 0.45, "area_px": 2400.0, "blade_length_px": 105.0, "bbox_x1": 380, "bbox_y1": 1910, "bbox_x2": 540, "bbox_y2": 2020, "crown_y": 2780.0, "eff_capitula_count": 0, "is_calibrated_mm": 1, "petiole_length_px": 10.0, "petiole_length_mm": 1.0, "petiole_to_blade_ratio": 0.10},
        ])
        n_rez = rezone_detached_vertical_cauline_shoots(el_df)
        self.assertEqual(n_rez, 3)
        self.assertTrue((el_df.loc[el_df["plant_individual_id"] == 0, "leaf_zone"] == "basal").all())
        self.assertTrue((el_df.loc[el_df["plant_individual_id"] == 2, "leaf_zone"] == "cauline").all())

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or fast mode active")
    def test_zero_size_fabrication_and_conformal_size_envelope_r(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_json = Path(td) / "size_audit.json"
            r_code = f"""
            .had_rs <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            .old_rs <- if (.had_rs) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
            on.exit({{
              if (.had_rs) assign(".Random.seed", .old_rs, envir = .GlobalEnv)
              else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
            }}, add = TRUE)
            if (!exists("resolve_step03_calibration_provenance", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_config_scale_utils.R")
            if (!exists("augment_step03_multiorgan_otu_traits", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_multiorgan_export_utils.R")
            if (!exists("evaluate_novel_entity_consensus", mode = "function")) source("plantmatics/synthesis/discovery/step07_novel_entity_consensus.R")

            # 1. Verify manual_landmark_calibrated provenance & Step 03 rosette span + paired cauline backfill
            prov <- resolve_step03_calibration_provenance(c(9.93, 10.62), c(1, 0), c("manual_landmark_calibrated", "mp_estimated"))
            spec_s03 <- data.frame(
              catalogNumber = c("S1", "S1"), plant_individual_id = c(0L, 2L),
              morph_tier_source = c("Basal_Rosette", "Cauline_Only_Fallback"),
              is_calibrated_mm = c(TRUE, TRUE), scale_source = c("manual_landmark_calibrated", "manual_landmark_calibrated"),
              solidity = c(0.92, 0.40), dissection_index = c(1.35, 3.05), aspect_ratio = c(2.8, 2.5),
              blade_length_mm = c(24.0, 19.5), area_mm2 = c(85.0, 52.0), ECT_PC1 = c(-0.8, 1.4), ECT_PC2 = c(0.1, -0.3),
              cauline_solidity_med = c(NA_real_, NA_real_), cauline_blade_length_mm = c(NA_real_, NA_real_),
              basal_vs_cauline_solidity_delta = c(NA_real_, NA_real_), basal_vs_cauline_length_ratio = c(NA_real_, NA_real_),
              stringsAsFactors = FALSE
            )
            leaf_s03 <- data.frame(
              catalogNumber = c("S1", "S1", "S1"), plant_individual_id = c(0L, 0L, 2L),
              leaf_zone = c("basal", "basal", "cauline"), is_contour_outlier = c(FALSE, FALSE, FALSE),
              is_type_specimen = c(FALSE, FALSE, FALSE), is_calibrated_mm = c(TRUE, TRUE, TRUE),
              scale_source = rep("manual_landmark_calibrated", 3L), pixels_per_mm = rep(10.0, 3L),
              blade_length_mm = c(23.0, 25.0, 19.5), blade_width_mm = c(7.0, 8.0, 7.5), petiole_length_mm = c(18.0, 20.0, 0.0),
              bbox_x1 = c(100, 320, 50), bbox_y1 = c(200, 210, 80), bbox_x2 = c(180, 410, 125), bbox_y2 = c(440, 460, 275),
              C1 = c(0.01, -0.01, 0.02), B2 = c(0.01, 0.01, 0.02), basal_cordate_index = c(0.02, 0.03, 0.01), ECT_PC1 = c(-0.8, -0.7, 1.4),
              stringsAsFactors = FALSE
            )
            aug <- augment_step03_multiorgan_otu_traits(spec_s03, leaf_s03)

            # 2. Construct 3-species cohort: P. dubia (giant entire), P. paupercula (small entire), P. millefolium (dissected)
            set.seed(42)
            mk_sp <- function(sp, n, pc1, ect1, sol, area0, bl0, bw0, ph0) {{
              data.frame(
                catalogNumber = sprintf("%s_%02d", gsub(" ", "_", sp), seq_len(n)),
                plant_individual_id = 0L, species_standardized = sp, scientificName = sp,
                determiner_tier = "Tier_1_Gold", is_type_specimen = c(TRUE, rep(FALSE, n - 1L)),
                type_status = c("holotype", rep("", n - 1L)), authority_weight = c(3.0, rep(2.0, n - 1L)),
                morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, scale_source = "measured_from_ruler",
                PC1 = rnorm(n, pc1, 0.18), PC2 = rnorm(n, -0.5, 0.18), PC3 = rnorm(n, 0.0, 0.15), PC4 = rnorm(n, 0.0, 0.15),
                ECT_PC1 = rnorm(n, ect1, 0.20), ECT_PC2 = rnorm(n, 0.1, 0.18), ECT_PC3 = rnorm(n, 0.0, 0.15),
                ect_lobe_complexity = rnorm(n, ifelse(sol < 0.6, 3.2, 1.08), 0.08),
                solidity = pmin(0.98, pmax(0.25, rnorm(n, sol, 0.03))),
                dissection_index = rnorm(n, ifelse(sol < 0.6, 3.4, 1.35), 0.10),
                basal_cordate_index = rnorm(n, 0.05, 0.02), aspect_ratio = rnorm(n, 2.8, 0.25),
                petiole_to_blade_ratio = rnorm(n, 0.85, 0.10), margin_serration_index = rnorm(n, 0.08, 0.02),
                sinus_indentation_ratio = rnorm(n, ifelse(sol < 0.6, 0.65, 0.05), 0.03),
                area_mm2 = exp(rnorm(n, log(area0), 0.18)), blade_length_mm = exp(rnorm(n, log(bl0), 0.12)),
                blade_width_mm = exp(rnorm(n, log(bw0), 0.12)), total_basal_leaf_length_mm = exp(rnorm(n, log(bl0 * 1.8), 0.12)),
                rosette_span_mm = exp(rnorm(n, log(bl0 * 2.9), 0.12)), plant_height_cm = exp(rnorm(n, log(ph0), 0.12)),
                decimalLatitude = rnorm(n, 38.0, 0.5), decimalLongitude = rnorm(n, -79.5, 0.5),
                fine_soil_ph = rnorm(n, 6.2, 0.3), fine_soil_sand = rnorm(n, 40, 4), fine_bedrock_depth_cm = rnorm(n, 90, 10),
                sgmc_lithology_class = "Carbonate_Calcareous", novel_entity_id = "", concept_synonymy_status = "Accepted",
                stringsAsFactors = FALSE
              )
            }}
            ref_df <- rbind(
              mk_sp("Packera dubia", 24L, 1.40, -1.10, 0.91, 680.0, 58.0, 22.0, 38.0),
              mk_sp("Packera paupercula", 24L, 1.25, -0.95, 0.90, 155.0, 33.0, 10.5, 31.0),
              mk_sp("Packera millefolium", 24L, -3.50, 2.60, 0.38, 220.0, 42.0, 16.0, 35.0)
            )
            ref_df$log_centsize_mm <- 0.5 * log10(ref_df$area_mm2)

            # Query 1: uncalibrated sheet with entire P. dubia-like shape -> must NOT fabricate size!
            q_uncal <- ref_df[1L, , drop = FALSE]
            q_uncal$catalogNumber <- "Q_UNCAL"; q_uncal$species_standardized <- "Packera sp. nov."
            q_uncal$concept_synonymy_status <- "Putative_Novel_Query"; q_uncal$is_type_specimen <- FALSE; q_uncal$authority_weight <- 0.0
            q_uncal$is_calibrated_mm <- FALSE; q_uncal$scale_source <- "mp_estimated"
            for (mc in c("area_mm2", "blade_length_mm", "blade_width_mm", "total_basal_leaf_length_mm", "rosette_span_mm", "plant_height_cm", "log_centsize_mm")) q_uncal[[mc]] <- NA_real_

            # Query 2: calibrated diminutive PACPAUPAR1-like rosette (65 mm2, 19 mm blade) + detached cauline stem (pid=2)
            q_dwarf <- ref_df[1L, , drop = FALSE]
            q_dwarf$catalogNumber <- "NCU00438250"; q_dwarf$species_standardized <- "Packera sp. nov."
            q_dwarf$concept_synonymy_status <- "Putative_Novel_Query"; q_dwarf$is_type_specimen <- FALSE; q_dwarf$authority_weight <- 0.0
            q_dwarf$is_calibrated_mm <- TRUE; q_dwarf$scale_source <- "manual_landmark_calibrated"; q_dwarf$novel_entity_id <- "PACPAUPAR1"
            q_dwarf$area_mm2 <- 65.0; q_dwarf$log_centsize_mm <- 0.5 * log10(65.0); q_dwarf$blade_length_mm <- 19.0
            q_dwarf$blade_width_mm <- 6.2; q_dwarf$total_basal_leaf_length_mm <- 34.0; q_dwarf$rosette_span_mm <- 55.0; q_dwarf$plant_height_cm <- 24.0

            q_cau <- q_dwarf; q_cau$plant_individual_id <- 2L; q_cau$morph_tier_source <- "Cauline_Only_Fallback"
            q_cau$PC1 <- -3.4; q_cau$ECT_PC1 <- 2.5; q_cau$solidity <- 0.40

            comb <- rbind(ref_df, q_uncal, q_dwarf, q_cau)
            X_in <- as.matrix(comb[, c("PC1", "PC2", "ECT_PC1", "solidity", "log_centsize_mm", "blade_length_mm")])
            ref_m <- comb$authority_weight > 0
            X_imp <- impute_step04_zero_size_fabrication_r(X_in, comb, ref_mask = ref_m, group_vec = comb$species_standardized)
            uncal_row <- which(comb$catalogNumber == "Q_UNCAL")
            uncal_size_stays_na <- all(is.na(X_imp[uncal_row, c("log_centsize_mm", "blade_length_mm")]))

            active_taxa <- c("Packera dubia", "Packera millefolium", "Packera paupercula")
            osr <- compute_block_balanced_osr_metrics_r(
              comb, active_taxa, comb$species_standardized, comb$determiner_tier,
              comb$is_type_specimen, rep(FALSE, nrow(comb)), comb$authority_weight
            )
            comb$min_congener_mahal_d2 <- osr$min_congener_mahal_d2
            comb$min_congener_taxon <- osr$min_congener_taxon
            comb$open_set_novelty_p <- osr$open_set_novelty_p
            comb$open_set_df <- osr$open_set_df
            comb$conformal_prediction_set <- osr$conformal_prediction_set
            dwarf_row <- which(comb$catalogNumber == "NCU00438250" & comb$plant_individual_id == 0L)
            dwarf_cps <- unlist(strsplit(as.character(comb$conformal_prediction_set[dwarf_row]), ";", fixed = TRUE))

            ev <- evaluate_novel_entity_consensus(comb[comb$catalogNumber != "Q_UNCAL", , drop = FALSE])
            es <- ev$entity_summary[ev$entity_summary$novel_entity_id == "PACPAUPAR1", , drop = FALSE]
            d_vs_dubia <- .eval_morph_dist_and_intermediacy(comb, which(ref_m), dwarf_row, "Packera dubia", character(0))

            jsonlite::write_json(list(
              prov_cal = as.logical(prov$is_calibrated_mm),
              prov_src = as.character(prov$scale_source),
              s03_tot_bl = aug$total_basal_leaf_length_mm[1L],
              s03_ros_sp = aug$rosette_span_mm[1L],
              s03_het_delta = aug$basal_vs_cauline_solidity_delta[1L],
              uncal_size_stays_na = uncal_size_stays_na,
              dubia_rejected_from_dwarf_cps = !("Packera dubia" %in% dwarf_cps),
              dwarf_nearest_not_dubia = as.character(es$morph_nearest_taxon[1L]) != "Packera dubia",
              dwarf_nearest = as.character(es$morph_nearest_taxon[1L]),
              d_vs_dubia = d_vs_dubia$morph_D_vs_sister,
              sz_z_vs_dubia = d_vs_dubia$size_z_vs_sister
            ), {json.dumps(str(out_json))}, auto_unbox = TRUE)
            """
            proc = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step04")
            self.assertEqual(proc.returncode, 0, msg=f"R test failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(res["prov_cal"], [True, False])
            self.assertEqual(res["prov_src"][0], "manual_landmark_calibrated")
            self.assertGreater(res["s03_tot_bl"], 40.0)
            self.assertGreater(res["s03_ros_sp"], 40.0)
            self.assertAlmostEqual(res["s03_het_delta"], 0.52, places=2)
            self.assertTrue(res["uncal_size_stays_na"])
            self.assertTrue(res["dubia_rejected_from_dwarf_cps"])
            self.assertTrue(res["dwarf_nearest_not_dubia"])
            self.assertEqual(res["dwarf_nearest"], "Packera paupercula")
            self.assertGreater(res["d_vs_dubia"], 1.8)
            self.assertLess(res["sz_z_vs_dubia"], -3.0)


if __name__ == "__main__":
    unittest.main()
