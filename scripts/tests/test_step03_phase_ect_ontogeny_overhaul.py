#!/usr/bin/env python3
"""Warm-R regression suite for Phase B Step 03 phase-unwound EFA, smooth unified ECT, span-gated ontogeny, and routing."""

from __future__ import annotations

import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db_schema import PLANTMATICS_SCHEMA_USER_VERSION, init_db_schema
from scripts.tests._r_session import rscript_available, run_warm_r_cmd


class TestStep03PhaseEctOntogenyOverhaul(unittest.TestCase):
    """Verify Phase B Step 03 mathematical and schema invariants."""

    def test_01_sqlite_schema_has_tier2_sheet_organs_and_preserves_user_version(self) -> None:
        """Verify additive Tier-2 sheet-organ + ECT_PC4..8_raw columns exist while user_version remains 20261127."""
        with tempfile.TemporaryDirectory(prefix="t_s03_sch_") as td:
            db_p = Path(td) / "test.sqlite"
            conn = sqlite3.connect(str(db_p))
            init_db_schema(conn)
            uv = int(conn.execute("PRAGMA user_version;").fetchone()[0])
            om_cols = {r[1] for r in conn.execute("PRAGMA table_info(otu_morphometrics);").fetchall()}
            conn.close()
        self.assertEqual(uv, 20261127)
        self.assertEqual(uv, PLANTMATICS_SCHEMA_USER_VERSION)
        for col in (
            "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density",
            "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "corymb_span_mm",
            "corymb_flatness_ratio", "corymb_peduncle_spacing_mm",
            "ECT_PC4", "ECT_PC8",
        ):
            self.assertIn(col, om_cols, f"Missing {col} in otu_morphometrics DDL")

    def test_02_warm_r_phase_unwinding_direct_harmonics_smooth_ect_ontogeny_and_routing(self) -> None:
        """Verify fixed-axis phase unwinding, direct harmonic calibration, smooth unified ECT, span-gated ontogeny, and routing."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = r"""
        if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
        source("scripts/morphometrics/step03_phase_and_ect_utils.R")
        source("scripts/morphometrics/step03_ect_traits_utils.R")
        source("scripts/morphometrics/dissect_ontogeny_reaction_norm.R")
        source("scripts/morphometrics/dissect_zone_and_harmonics.R")
        source("scripts/morphometrics/dissect_cauline_track.R")
        source("scripts/morphometrics/step03_multiorgan_export_utils.R")

        # 1. Fixed-axis phase unwinding rescues bilaterally symmetric blade with shifted starting point (psi=0 preserved!)
        t_seq <- seq(0, 2 * pi, length.out = 121L)[-121L]
        # Upright bilaterally symmetric ovate blade in Plantmatics convention: x(t) = -1.0*cos(t) + 0.12*cos(2t), y(t) = 0.45*sin(t) + 0.08*sin(2t)
        coo_sym <- cbind(-1.0 * cos(t_seq) + 0.12 * cos(2 * t_seq), 0.45 * sin(t_seq) + 0.08 * sin(2 * t_seq))
        shift_idx <- c(15:120, 1:14)
        coo_shifted <- coo_sym[shift_idx, , drop = FALSE]
        n_h <- 12L
        dft_efa <- function(xy, nb_h = 12L) {
          m <- nrow(xy); dt <- 2 * pi / m; ts <- (seq_len(m) - 1L) * dt
          an <- bn <- cn <- dn <- numeric(nb_h)
          for (n in seq_len(nb_h)) {
            an[n] <- (2.0 / m) * sum(xy[, 1L] * cos(n * ts))
            bn[n] <- (2.0 / m) * sum(xy[, 1L] * sin(n * ts))
            cn[n] <- (2.0 / m) * sum(xy[, 2L] * cos(n * ts))
            dn[n] <- (2.0 / m) * sum(xy[, 2L] * sin(n * ts))
          }
          out <- c(an, bn, cn, dn)
          names(out) <- c(paste0("A", seq_len(nb_h)), paste0("B", seq_len(nb_h)), paste0("C", seq_len(nb_h)), paste0("D", seq_len(nb_h)))
          out
        }
        h_raw <- matrix(dft_efa(coo_shifted, n_h), nrow = 1L, dimnames = list(NULL, names(dft_efa(coo_shifted, n_h))))
        unw_res <- optimize_upright_efa_phase_r(h_raw)
        h_unw <- unw_res$coe
        stopifnot(unw_res$asym_before[1L] > 0.25, unw_res$asym_after[1L] < 0.005 * unw_res$asym_before[1L])
        # Upright polarity preserved: A1 remains negative (base at -X, apex at +X) and |A1| > |D1|
        stopifnot(h_unw[1L, "A1"] < -0.80, abs(h_unw[1L, "A1"]) > abs(h_unw[1L, "D1"]))

        # 2. Direct harmonic power calibration H=1..24 without Momocs::slice crash or drop=1 off-by-one
        coo_list <- lapply(1:6, function(i) cbind(-1.0 * cos(t_seq) + 0.06 * cos(2 * t_seq), (0.40 + 0.03 * i) * sin(t_seq) + 0.04 * sin(3 * t_seq)))
        cal_h <- calibrate_harmonic_power_direct_r(coo_list, max_h = 24L, target_power = 0.99)
        stopifnot(is.list(cal_h), is.finite(cal_h$h_opt), cal_h$h_opt >= 2L, cal_h$h_opt <= 24L)
        stopifnot(length(cal_h$cum_tot_by_h) == 24L, all(diff(cal_h$cum_tot_by_h) >= -1e-6), cal_h$cum_tot_by_h[24L] >= 99.9)

        # 3. Staircase-free smooth unified [-1, 1] 32x360 ECT & solidity sign-lock
        ect_m <- compute_smooth_unified_ect_r(coo_sym, num_thresh = 32L, num_dirs = 360L)
        stopifnot(is.matrix(ect_m), identical(dim(ect_m), c(32L, 360L)), max(ect_m) <= 2.0, min(ect_m) >= 0.0)
        ect_dis <- compute_smooth_unified_ect_r(cbind(-1.0 * cos(t_seq) * (1 + 0.25 * cos(5 * t_seq)), 0.45 * sin(t_seq) * (1 + 0.35 * cos(5 * t_seq))), num_thresh = 32L, num_dirs = 360L)
        stopifnot(identical(dim(ect_dis), c(32L, 360L)), max(abs(ect_dis - ect_m)) > 0.05)
        tgt_s <- resolve_ect_pc1_sign_target_r(data.frame(solidity = c(0.92, 0.85, 0.55, 0.45), dissection_index = c(1.1, 1.2, 2.3, 2.8)), seq_len(4L))
        stopifnot(length(tgt_s) == 4L, stats::cor(tgt_s, c(0.92, 0.85, 0.55, 0.45)) < -0.99)

        # 4. Span-gated REML ontogeny: single-leaf shoots -> NA slopes & R2; multi-leaf shoots (span >= 0.30, n>=3) -> finite R2 in [0,1]
        df_ont <- data.frame(
          catalogNumber = c("SINGLE", rep("MULTI", 4L), rep("CAUL_ONLY", 2L)),
          plant_individual_id = 0L,
          leaf_zone = c("basal", "basal", "basal", "transitional", "cauline", "cauline", "cauline"),
          leaf_zone_confidence = c(0.90, 0.95, 0.75, 0.45, 0.85, 0.75, 0.88),
          A1 = c(-0.85, -0.70, -1.05, -1.65, -2.35, -2.15, -2.45),
          D1 = c(0.45, 0.50, 0.42, 0.28, 0.16, 0.19, 0.15),
          A2 = c(0.05, 0.04, 0.08, 0.16, 0.28, 0.25, 0.30),
          D2 = c(0.03, 0.02, 0.05, 0.11, 0.18, 0.16, 0.20),
          ECT_PC1 = c(-0.8, -1.5, -0.9, 0.3, 1.4, 1.2, 1.6),
          solidity = c(0.90, 0.92, 0.86, 0.72, 0.55, 0.58, 0.52),
          aspect_ratio = c(1.4, 1.3, 1.6, 2.2, 2.9, 2.7, 3.1),
          is_contour_outlier = FALSE,
          stringsAsFactors = FALSE
        )
        sp_ont <- data.frame(
          catalogNumber = c("SINGLE", "MULTI", "CAUL_ONLY"), plant_individual_id = 0L,
          morph_tier_source = c("Basal_Rosette", "Basal_Rosette", "Cauline_Only_Fallback"),
          A1 = c(-0.85, -0.88, -2.30), D1 = c(0.45, 0.46, 0.17), A2 = c(0.05, 0.06, 0.27), D2 = c(0.03, 0.04, 0.18),
          ECT_PC1 = c(-0.8, -1.2, 1.4), solidity = c(0.90, 0.89, 0.55), aspect_ratio = c(1.4, 1.45, 2.9),
          stringsAsFactors = FALSE
        )
        ont_out <- fit_apply_step03_ontogenetic_reaction_norms(df_ont, sp_ont)
        s_row <- ont_out[ont_out$catalogNumber == "SINGLE", , drop = FALSE]
        m_row <- ont_out[ont_out$catalogNumber == "MULTI", , drop = FALSE]
        c_row <- ont_out[ont_out$catalogNumber == "CAUL_ONLY", , drop = FALSE]
        stopifnot(is.na(s_row$ontogeny_efa_slope_pc1), is.na(s_row$ontogeny_blup_r2))
        stopifnot(is.finite(m_row$ontogeny_efa_slope_pc1), m_row$ontogeny_efa_slope_pc1 > 0.5)
        stopifnot(is.finite(m_row$ontogeny_ect_slope_pc1), m_row$ontogeny_ect_slope_pc1 > 1.0)
        stopifnot(is.finite(m_row$ontogeny_blup_r2), m_row$ontogeny_blup_r2 >= 0.50, m_row$ontogeny_blup_r2 <= 1.0)
        stopifnot(c_row$morph_tier_source == "Cauline_Only_Fallback")

        # 5. Zero-basal cauline fallback routing consistency & calibrated Tier-2 gating
        lf_r <- data.frame(
          catalogNumber = c("B1", "B1", "C1", "C1"), plant_individual_id = 0L,
          leaf_zone = c("basal", "cauline", "cauline", "cauline"),
          efa_qc_pass = TRUE, is_contour_outlier = FALSE,
          solidity = c(0.90, 0.60, 0.55, 0.52), dissection_index = c(1.1, 1.9, 2.1, 2.2),
          aspect_ratio = c(1.5, 2.4, 2.5, 2.6), blade_length_mm = c(40, 20, 22, 19),
          is_calibrated_mm = c(TRUE, TRUE, FALSE, FALSE), scale_source = c("ruler_calibrated", "ruler_calibrated", "uncalibrated", "uncalibrated"),
          root_crown_width_mm = c(12.0, 12.0, 14.0, 14.0), corymb_span_mm = c(55.0, 55.0, 60.0, 60.0),
          tooth_freq_per_cm = c(4.2, 4.5, 5.0, 5.1),
          stringsAsFactors = FALSE
        )
        sp_r <- data.frame(catalogNumber = c("B1", "C1"), plant_individual_id = 0L, is_type_specimen = FALSE,
                           morph_tier_source = c("Basal_Rosette", "Basal_Rosette"),
                           authority_weight = c(1.0, 1.0), is_passive = c(FALSE, FALSE),
                           solidity = c(0.90, 0.535), blade_length_mm = c(40.0, 20.5),
                           is_calibrated_mm = c(TRUE, FALSE), scale_source = c("ruler_calibrated", "uncalibrated"),
                           root_crown_width_mm = c(12.0, 14.0), corymb_span_mm = c(55.0, 60.0),
                           stringsAsFactors = FALSE)
        sp_r <- apply_otu_confidence_routing_tier(sp_r, lf_r)
        stopifnot(sp_r$morph_tier_source[2L] == "Cauline_Only_Fallback", sp_r$authority_weight[2L] == 0.0, isTRUE(sp_r$is_passive[2L]))
        sp_r <- compute_separate_cauline_otu_track(lf_r, sp_r)
        stopifnot(is.finite(sp_r$basal_vs_cauline_solidity_delta[1L]), is.na(sp_r$basal_vs_cauline_solidity_delta[2L]))
        sp_aug <- augment_step03_multiorgan_otu_traits(sp_r, lf_r)
        stopifnot(is.finite(sp_aug$root_crown_width_mm[1L]), is.na(sp_aug$root_crown_width_mm[2L]))
        stopifnot(is.finite(sp_aug$corymb_span_mm[1L]), is.na(sp_aug$corymb_span_mm[2L]))
        stopifnot(is.finite(sp_aug$tooth_freq_per_cm[1L]), is.na(sp_aug$tooth_freq_per_cm[2L]))

        # 6. Legacy [0, 1] superlevel ECT polarity preservation & taxon-stratified BLUP + non_jordan parallel track
        g01 <- seq(0, 1, length.out = 32L)
        m_leg <- matrix(0.5, nrow = 32L, ncol = 360L)
        m_leg[, 1L] <- as.numeric(g01 <= 0.82)
        m_leg[, 181L] <- as.numeric(g01 <= 0.34)
        m_norm <- normalize_ect_matrix_to_unified_sublevel_r(m_leg)
        stopifnot(identical(dim(m_norm), c(32L, 360L)), max(abs(m_norm[1:16, 1L] - rev(m_norm[17:32, 1L]))) > 0.15)
        m_from_coo <- normalize_ect_matrix_to_unified_sublevel_r(m_leg, coo = coo_sym)
        stopifnot(max(abs(m_from_coo - ect_m)) < 1e-9)

        mk_shoot <- function(id, sp, sl_a1, is_nj = FALSE) {
          zs <- c("basal", "transitional", "cauline"); s_v <- c(0.0, 0.5, 1.0)
          data.frame(
            catalogNumber = id, plant_individual_id = 0L, species_standardized = sp,
            leaf_zone = zs, leaf_zone_confidence = c(0.95, 0.50, 0.90),
            A1 = if (is_nj) rep(NA_real_, 3L) else (-0.90 - sl_a1 * s_v),
            D1 = if (is_nj) rep(NA_real_, 3L) else (0.45 - 0.15 * sl_a1 * s_v),
            ECT_PC1 = -1.0 + (if (is_nj) 1.8 else (1.2 * sl_a1)) * s_v,
            solidity = 0.88 - (if (is_nj) 0.45 else (0.20 * sl_a1)) * s_v,
            aspect_ratio = 1.5 + 0.8 * s_v, is_contour_outlier = FALSE, stringsAsFactors = FALSE
          )
        }
        lf_tx <- do.call(rbind, c(
          lapply(1:16, function(i) mk_shoot(sprintf("OBO_%02d", i), "Packera obovata", 0.02 * ((i %% 3L) - 1L))),
          lapply(1:16, function(i) mk_shoot(sprintf("AUR_%02d", i), "Packera aurea", 1.35 + 0.03 * ((i %% 3L) - 1L))),
          list(mk_shoot("MIL_NJ", "Packera millefolium", 0.0, is_nj = TRUE))
        ))
        sp_tx <- aggregate(cbind(solidity, aspect_ratio, ECT_PC1) ~ catalogNumber + plant_individual_id + species_standardized, data = lf_tx[lf_tx$leaf_zone == "basal", ], FUN = median)
        sp_tx$morph_tier_source <- "Basal_Rosette"
        sp_tx$A1 <- ifelse(sp_tx$catalogNumber == "MIL_NJ", NA_real_, -0.90)
        sp_tx$D1 <- ifelse(sp_tx$catalogNumber == "MIL_NJ", NA_real_, 0.45)
        ont_tx <- fit_ontogenetic_reaction_norm_blups(lf_tx, sp_tx, c("A1", "D1"))
        obo_sl <- mean(abs(ont_tx$ontogeny_efa_slope_pc1[ont_tx$species_standardized == "Packera obovata"]))
        aur_sl <- mean(ont_tx$ontogeny_efa_slope_pc1[ont_tx$species_standardized == "Packera aurea"])
        nj_r <- ont_tx[ont_tx$catalogNumber == "MIL_NJ", , drop = FALSE]
        stopifnot(aur_sl > 0.80, obo_sl < 0.15, is.na(nj_r$A1), is.na(nj_r$ontogeny_efa_slope_pc1), is.finite(nj_r$ontogeny_ect_slope_pc1), nj_r$ontogeny_ect_slope_pc1 > 1.0)
        cat("STEP03_OVERHAUL_WARM_R_OK\n")
        """
        with tempfile.TemporaryDirectory(prefix="t_s03_ov_") as td:
            rp = Path(td) / "check_s03_ov.R"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp)], stage_key="step03", cwd=PROJECT_ROOT)
        self.assertEqual(proc.returncode, 0, f"Step 03 overhaul warm-R test failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("STEP03_OVERHAUL_WARM_R_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
