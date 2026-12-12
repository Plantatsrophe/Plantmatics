#!/usr/bin/env python3
"""Warm-R tests for Step 03 orientation, basal/cauline tracks, 32x360 ECT invariance, ontogeny BLUPs, and sheet consolidation."""

from __future__ import annotations

import json
import re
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


def _contour_xy(rx: float, ry: float, lobe: float = 0.0) -> np.ndarray:
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
    mod = 1.0 + lobe * np.cos(4.0 * t)
    return np.column_stack([250.0 - rx * np.sin(t) * mod, 250.0 + ry * np.cos(t)])


def _col_diff(a: np.ndarray, b: np.ndarray) -> float:
    return min(float(np.max(np.abs(a - b))), float(np.max(np.abs(a + b))))


def _seed_heteroblasty_and_tipup(base_dir: Path) -> None:
    cdir, edir = base_dir / "contours", base_dir / "ect"
    cdir.mkdir(parents=True, exist_ok=True); edir.mkdir(parents=True, exist_ok=True)
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)

    def _w(cat: str, lid: int, x: np.ndarray, y: np.ndarray, is_ren: bool = False) -> tuple[str, str]:
        cp = cdir / f"{cat}_leaf{lid}.csv"
        pd.DataFrame({"catalogNumber": cat, "leaf_id": lid, "point_index": np.arange(120), "x": x, "y": y}).to_csv(cp, index=False)
        ep = edir / f"{cat}_leaf{lid}_ect.npy"
        th_g = np.linspace(0.0, 2.0 * np.pi, 360, endpoint=False, dtype=np.float32)
        r_g = np.linspace(-1.0, 1.0, 32, dtype=np.float32)[:, None]
        np.save(str(ep), np.exp(-(r_g ** 2) * (2.0 + (0.0 if is_ren else 1.5 * np.cos(4.0 * th_g)[None, :]))).astype(np.float32))
        return str(cp), str(ep)

    v_defs = [
        ("V_HETERO_1", "Packera aurea"), ("V_DET", "Packera paupercula"), ("V_VERT_1", "Packera dubia"),
        ("V_VERT_2", "Packera dubia"), ("V_REN_MP", "Packera aurea"), ("V_REF_1", "Packera obovata"),
    ]
    pd.DataFrame([{"catalogNumber": c, "taxon": sp, "species_raw": sp, "scientificName": sp, "determiner_tier": "Tier_1_Gold"} for c, sp in v_defs]).to_csv(base_dir / "vouchers.csv", index=False)

    r_b1, r_b2, r_caul = 80.0 * (1.0 + 0.12 * np.cos(t)), 82.0 * (1.0 + 0.14 * np.cos(t)), 55.0 * (1.0 + 0.46 * np.cos(6.0 * t))
    p_h1_b1, e_h1_b1 = _w("V_HETERO_1", 1, 250.0 + r_b1 * np.cos(t), 250.0 + r_b1 * np.sin(t))
    p_h1_b2, e_h1_b2 = _w("V_HETERO_1", 2, 250.0 + r_b2 * np.cos(t), 250.0 + r_b2 * np.sin(t))
    p_h1_c3, e_h1_c3 = _w("V_HETERO_1", 3, 250.0 + r_caul * np.cos(t), 250.0 + r_caul * np.sin(t))
    p_det1, e_det1 = _w("V_DET", 1, 250.0 + 78.0 * np.cos(t), 250.0 + 50.0 * np.sin(t))
    p_det2, e_det2 = _w("V_DET", 2, 250.0 + 95.0 * np.cos(t), 250.0 + 40.0 * np.sin(t) * (0.4 + 0.6 * np.abs(np.sin(4.0 * t))))
    p_v1, e_v1 = _w("V_VERT_1", 1, 250.0 + 36.0 * np.sin(t) * (1.0 - 0.18 * np.cos(t)), 250.0 + 90.0 * np.cos(t))
    p_v2, e_v2 = _w("V_VERT_2", 1, 250.0 + 39.0 * np.sin(t) * (1.0 - 0.18 * np.cos(t)), 250.0 + 92.0 * np.cos(t))
    p_ren, e_ren = _w("V_REN_MP", 1, 250.0 - 80.0 * np.sin(t), 250.0 + 55.0 * np.cos(t), is_ren=True)
    p_ref, e_ref = _w("V_REF_1", 1, 250.0 + 78.0 * np.cos(t), 250.0 + 48.0 * np.sin(t))

    basal_rows = [
        {"catalogNumber": "V_HETERO_1", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.94, "dissection_index": 1.08, "blade_length_mm": 42.0, "petiole_length_mm": 28.0, "petiole_to_blade_ratio": 0.67, "cy_rel_plant_bbox": 0.86, "cy_rel_sheet": 0.80, "area_mm2": 420.0, "aspect_ratio": 1.5, "archetype_score": 0.95, "contour_path": p_h1_b1, "ect_path": e_h1_b1},
        {"catalogNumber": "V_HETERO_1", "plant_individual_id": 0, "leaf_id": 2, "leaf_zone": "basal", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.46, "dissection_index": 1.80, "blade_length_mm": 40.0, "petiole_length_mm": 25.0, "petiole_to_blade_ratio": 0.625, "cy_rel_plant_bbox": 0.84, "cy_rel_sheet": 0.78, "area_mm2": 400.0, "aspect_ratio": 1.6, "is_dissected": True, "archetype_score": 0.95, "contour_path": p_h1_b2, "ect_path": e_h1_b2},
        {"catalogNumber": "V_DET", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": None, "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.91, "dissection_index": 1.10, "blade_length_mm": 38.0, "petiole_length_mm": 20.0, "petiole_to_blade_ratio": 0.53, "cy_rel_plant_bbox": 0.22, "cy_rel_sheet": 0.22, "area_mm2": 320.0, "aspect_ratio": 1.5, "archetype_score": 0.94, "contour_path": p_det1, "ect_path": e_det1},
        {"catalogNumber": "V_DET", "plant_individual_id": 0, "leaf_id": 2, "leaf_zone": None, "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.45, "dissection_index": 1.85, "blade_length_mm": 36.0, "petiole_length_mm": 18.0, "petiole_to_blade_ratio": 0.50, "cy_rel_plant_bbox": 0.31, "cy_rel_sheet": 0.31, "area_mm2": 300.0, "aspect_ratio": 1.7, "is_dissected": True, "archetype_score": 0.94, "contour_path": p_det2, "ect_path": e_det2},
        {"catalogNumber": "V_VERT_1", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.94, "dissection_index": 1.05, "blade_length_mm": 40.0, "petiole_length_mm": 20.0, "petiole_to_blade_ratio": 0.50, "cy_rel_plant_bbox": 0.80, "cy_rel_sheet": 0.80, "area_mm2": 350.0, "aspect_ratio": 2.2, "archetype_score": 0.96, "contour_path": p_v1, "ect_path": e_v1},
        {"catalogNumber": "V_VERT_2", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.94, "dissection_index": 1.05, "blade_length_mm": 40.0, "petiole_length_mm": 20.0, "petiole_to_blade_ratio": 0.50, "cy_rel_plant_bbox": 0.80, "cy_rel_sheet": 0.80, "area_mm2": 360.0, "aspect_ratio": 2.1, "archetype_score": 0.96, "contour_path": p_v2, "ect_path": e_v2},
        {"catalogNumber": "V_REN_MP", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "pixels_per_mm": 10.5, "is_calibrated_mm": False, "scale_source": "mp_estimated", "solidity": 0.93, "dissection_index": 1.04, "blade_length_mm": 22.0, "petiole_length_mm": 14.0, "petiole_to_blade_ratio": 0.64, "cy_rel_plant_bbox": 0.82, "cy_rel_sheet": 0.82, "area_mm2": 380.0, "aspect_ratio": 0.6875, "archetype_score": 0.94, "contour_path": p_ren, "ect_path": e_ren},
        {"catalogNumber": "V_REF_1", "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.92, "dissection_index": 1.08, "blade_length_mm": 38.0, "petiole_length_mm": 20.0, "petiole_to_blade_ratio": 0.53, "cy_rel_plant_bbox": 0.82, "cy_rel_sheet": 0.78, "area_mm2": 360.0, "aspect_ratio": 1.6, "archetype_score": 0.94, "contour_path": p_ref, "ect_path": e_ref},
    ]
    cauline_row = {"catalogNumber": "V_HETERO_1", "plant_individual_id": 0, "leaf_id": 3, "leaf_zone": "cauline", "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.48, "dissection_index": 2.35, "blade_length_mm": 20.5, "petiole_length_mm": 0.8, "petiole_to_blade_ratio": 0.039, "cy_rel_plant_bbox": 0.20, "cy_rel_sheet": 0.22, "area_mm2": 110.0, "aspect_ratio": 2.4, "archetype_score": 0.90, "contour_path": p_h1_c3, "ect_path": e_h1_c3}
    pd.DataFrame(basal_rows).to_csv(base_dir / "manifest_basal.csv", index=False)
    pd.DataFrame(basal_rows + [cauline_row]).to_csv(base_dir / "manifest_mixed.csv", index=False)


def _seed_ect_cohort(base_dir: Path, rep_g1: int = 1, include_void: bool = True, include_bronze: bool = False) -> None:
    cdir = base_dir / "contours"
    cdir.mkdir(parents=True, exist_ok=True)
    items = [
        ("G1", "Tier_1_Gold", 64.0, 38.0, 0.00, 0.90, 0.0, 1), ("G2", "Tier_1_Gold", 60.0, 41.0, 0.06, 0.88, 0.0, 1),
        ("G3", "Tier_1_Gold", 56.0, 44.0, 0.12, 0.85, 0.0, 1), ("G4", "Tier_1_Gold", 52.0, 48.0, 0.04, 0.89, 0.0, 1),
        ("G5", "Tier_1_Gold", 48.0, 52.0, 0.10, 0.86, 0.0, 1), ("G6", "Tier_1_Gold", 44.0, 56.0, 0.16, 0.83, 0.0, 1),
    ]
    if include_void:
        items.append(("G_VOID", "Tier_1_Gold", 28.0, 86.0, 0.28, 0.62, 0.045, 2))
    if include_bronze:
        items.append(("B_EXTREME", "Tier_3_Bronze", 18.0, 96.0, 0.34, 0.58, 0.0, 1))
    v_rows, m_rows = [], []
    for cat, tier, rx, ry, lobe, sol, void_f, n_comp in items:
        v_rows.append({"catalogNumber": cat, "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": tier, "type_status": "", "is_primary_duplicate": 1})
        pts = _contour_xy(rx, ry, lobe=lobe)
        for lid in range(1, (rep_g1 if cat == "G1" else 1) + 1):
            cp = cdir / f"{cat}_leaf{lid}.csv"
            pd.DataFrame({"x": pts[:, 0], "y": pts[:, 1]}).to_csv(cp, index=False)
            m_rows.append({
                "catalogNumber": cat, "plant_individual_id": 0, "leaf_id": lid, "leaf_zone": "basal", "leaf_zone_confidence": 0.95,
                "mask_is_upright": 1, "pixels_per_mm": 10.0, "is_calibrated_mm": 1, "scale_source": "ruler_calibrated", "solidity": sol,
                "archetype_score": 0.95, "lm3_gates_pass": 1, "efa_qc_pass": 1, "is_crop_clipped": 0, "n_lamina_components": n_comp,
                "enclosed_void_frac": void_f, "qc_flag_reason": "PASS", "contour_path": str(cp),
            })
    pd.DataFrame(v_rows).to_csv(base_dir / "vouchers.csv", index=False)
    pd.DataFrame(m_rows).to_csv(base_dir / "manifest.csv", index=False)


class TestStep03BasalCaulineAndECT(unittest.TestCase):
    """Batched warm-R tests for tip-up orientation, basal/cauline tracks, ECT invariance, ontogeny BLUPs, and consolidation."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s03_ect_")
        cls.tmp_p = Path(cls._tmp.name)
        _seed_heteroblasty_and_tipup(cls.tmp_p / "het")
        for tag, rep, v_on, b_on in (("ect_base", 1, True, False), ("ect_rep4", 4, True, False), ("ect_bronze", 1, True, True), ("ect_novoid", 1, False, False)):
            _seed_ect_cohort(cls.tmp_p / tag, rep_g1=rep, include_void=v_on, include_bronze=b_on)
        cfg_y = cls.tmp_p / "s03_ect.yaml"
        cfg_y.write_text("morphometrics:\n  harmonics: 6\n  num_pcs: 5\n  fourier:\n    min_harmonics: 6\n    max_harmonics: 8\n    min_export_pcs: 5\n    max_export_pcs: 6\n", encoding="utf-8")

        cls.json_out = cls.tmp_p / "s03_ect_res.json"
        r_script = cls.tmp_p / "run_s03_ect.R"
        r_script.write_text(
            f"""
            if (!exists("augment_step03_multiorgan_otu_traits", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_multiorgan_export_utils.R")
            # 1. Basal-only vs Mixed heteroblasty + detached rosette + vertical tip-up + 32x360 .npy ECT + mp_estimated
            hdir <- "{cls.tmp_p / 'het'}"
            run_fourier_extraction(parse_args_robust(c("--contours-dir", file.path(hdir, "contours"), "--masks-dir", "{cls.tmp_p / 'masks'}", "--vouchers", file.path(hdir, "vouchers.csv"), "--manifest", file.path(hdir, "manifest_basal.csv"), "--output", file.path(hdir, "spec_basal.csv"), "--output-individual", file.path(hdir, "ind_basal.csv"), "--harmonics", "12", "--num-pcs", "5")))
            run_fourier_extraction(parse_args_robust(c("--contours-dir", file.path(hdir, "contours"), "--masks-dir", "{cls.tmp_p / 'masks'}", "--vouchers", file.path(hdir, "vouchers.csv"), "--manifest", file.path(hdir, "manifest_mixed.csv"), "--output", file.path(hdir, "spec_mixed.csv"), "--output-individual", file.path(hdir, "ind_mixed.csv"), "--harmonics", "12", "--num-pcs", "5")))

            # 2. ECT OTU invariance (base vs rep4 vs bronze vs novoid)
            for (tag in c("ect_base", "ect_rep4", "ect_bronze", "ect_novoid")) {{
              pdir <- file.path("{cls.tmp_p}", tag)
              run_fourier_extraction(parse_args_robust(c("--config", "{cfg_y}", "--contours-dir", file.path(pdir, "contours"), "--manifest", file.path(pdir, "manifest.csv"), "--vouchers", file.path(pdir, "vouchers.csv"), "--output", file.path(pdir, "spec.csv"), "--output-individual", file.path(pdir, "ind.csv"))))
            }}

            # 3. Orientation, CW preservation, Step02 ECT exact parity, type immunity & multi-island OutCoe
            s_area <- function(m) 0.5 * sum(m[, 1L] * c(m[-1L, 2L], m[1L, 2L]) - c(m[-1L, 1L], m[1L, 1L]) * m[, 2L])
            th <- seq(0, 2 * pi * (1 - 1/120), length.out = 120)
            aur <- exp(-((abs(((th + pi) %% (2 * pi)) - pi) - 0.72)^2) / 0.10)
            al_cord <- align_contour_horizontal_xax(cbind(250 - 115 * sin(th), 235 + 50 * cos(th) + 62 * aur), is_upright = TRUE)
            lx <- -60 * cos(th); ly <- 24 * sin(th) * (1 + 0.15 * cos(th)); phi <- 0.65
            cw_obl <- cbind(250 + lx * cos(phi) - ly * sin(phi), 250 + lx * sin(phi) + ly * cos(phi))
            ccw_obl <- cw_obl[c(1L, seq(120L, 2L)), , drop = FALSE]; cw_rev <- cbind(250 - lx, 250 - ly)
            out_ccw <- ensure_clockwise_keep_start_r(ccw_obl); out_cw <- ensure_clockwise_keep_start_r(cw_obl)
            al_obl <- align_contour_horizontal_xax(cw_obl, is_upright = FALSE); al_rev <- align_contour_horizontal_xax(cw_rev, is_upright = FALSE)

            x_img_r <- ifelse(sin(th) >= 0, 250 - 35 * sin(th), 250 - (35 + 55 * (sin(4 * th)^2)) * sin(th))
            coo_img_r <- cbind(x_img_r, 250 + 90 * cos(th))
            ect_r <- compute_cycle_ect_r(align_contour_horizontal_xax(coo_img_r, is_upright = TRUE), num_thresh = 16L, num_dirs = 36L)
            xy_c2 <- sweep(coo_img_r, 2L, colMeans(coo_img_r), "-"); xy_n2 <- xy_c2 / max(sqrt(rowSums(xy_c2^2)))
            phis2 <- seq(0, 2 * pi * (1 - 1/36), length.out = 36L); thr2 <- seq(-1, 1, length.out = 16L); nxt2 <- c(2:nrow(xy_n2), 1L)
            ect_s02 <- matrix(0.0, 16L, 36L)
            for (jj in seq_len(36L)) {{ hv2 <- as.numeric(xy_n2[, 1L] * sin(phis2[jj]) - xy_n2[, 2L] * cos(phis2[jj])); ect_s02[, jj] <- as.numeric(findInterval(thr2, sort(hv2)) - findInterval(thr2, sort(pmax(hv2, hv2[nxt2])))) }}

            coo_sym <- cbind(-1.0 * cos(th) + 0.12 * cos(2 * th), 0.45 * sin(th) + 0.08 * sin(2 * th))
            ect_sm <- compute_smooth_unified_ect_r(coo_sym, num_thresh = 32L, num_dirs = 360L)
            ect_dis <- compute_smooth_unified_ect_r(cbind(-1.0 * cos(th) * (1 + 0.25 * cos(5 * th)), 0.45 * sin(th) * (1 + 0.35 * cos(5 * th))), num_thresh = 32L, num_dirs = 360L)
            g01 <- seq(0, 1, length.out = 32L); m_leg <- matrix(0.5, 32L, 360L); m_leg[, 1L] <- as.numeric(g01 <= 0.82); m_leg[, 181L] <- as.numeric(g01 <= 0.34)
            m_norm <- normalize_ect_matrix_to_unified_sublevel_r(m_leg)
            m_from_coo <- normalize_ect_matrix_to_unified_sublevel_r(m_leg, coo = coo_sym)
            tgt_s <- resolve_ect_pc1_sign_target_r(data.frame(solidity = c(0.92, 0.85, 0.55, 0.45), dissection_index = c(1.1, 1.2, 2.3, 2.8)), 1:4)

            coe_m <- matrix(0.0, 12L, 16L); colnames(coe_m) <- as.vector(outer(c("A","B","C","D"), 1:4, paste0)); set.seed(11)
            for (i in 1:11) {{ coe_m[i, c("A1","D1","A2","D2","A3","D3","A4","D4")] <- c(-1.2 + 0.05*i, 0.55 - 0.02*i, rnorm(6, 0, 0.02)); coe_m[i, c("B1","C1","B2","C2")] <- c(0.08, 0.14 * ((-1)^i), 0.03, -0.04) }}
            coe_m[1, c("A4","D4","B1","C1")] <- c(0.45, 0.45, 0.35, 0.35); coe_m[12, ] <- NA_real_
            fac_t <- data.frame(catalogNumber = paste0("CAT_", 1:12), plant_individual_id = 0L, leaf_id = 1L, scientificName = rep(c("Packera dubia", "Packera aurea"), each = 6L), determiner_tier = c(rep("Tier_1_Gold", 10L), "Tier_3_Bronze", "Tier_1_Gold"), type_status = c("holotype", rep("", 11L)), leaf_zone = "basal", solidity = c(rep(0.88, 11L), 0.38), stringsAsFactors = FALSE)
            res_s <- extract_symmetric_fourier_pcs(list(coe = coe_m, fac = fac_t), fac_df = fac_t, num_pcs = 3)

            # 4. Span-gated REML ontogeny, taxon-stratified BLUPs, Cauline_Only_Fallback routing & Tier-2 gating
            df_ont <- data.frame(catalogNumber = c("SINGLE", rep("MULTI", 4L), rep("CAUL_ONLY", 2L)), plant_individual_id = 0L, leaf_zone = c("basal","basal","basal","transitional","cauline","cauline","cauline"), leaf_zone_confidence = c(0.90,0.95,0.75,0.45,0.85,0.75,0.88), A1 = c(-0.85,-0.70,-1.05,-1.65,-2.35,-2.15,-2.45), D1 = c(0.45,0.50,0.42,0.28,0.16,0.19,0.15), A2 = c(0.05,0.04,0.08,0.16,0.28,0.25,0.30), D2 = c(0.03,0.02,0.05,0.11,0.18,0.16,0.20), ECT_PC1 = c(-0.8,-1.5,-0.9,0.3,1.4,1.2,1.6), solidity = c(0.90,0.92,0.86,0.72,0.55,0.58,0.52), aspect_ratio = c(1.4,1.3,1.6,2.2,2.9,2.7,3.1), is_contour_outlier = FALSE, stringsAsFactors = FALSE)
            sp_ont <- data.frame(catalogNumber = c("SINGLE","MULTI","CAUL_ONLY"), plant_individual_id = 0L, morph_tier_source = c("Basal_Rosette","Basal_Rosette","Cauline_Only_Fallback"), A1 = c(-0.85,-0.88,-2.30), D1 = c(0.45,0.46,0.17), A2 = c(0.05,0.06,0.27), D2 = c(0.03,0.04,0.18), ECT_PC1 = c(-0.8,-1.2,1.4), solidity = c(0.90,0.89,0.55), aspect_ratio = c(1.4,1.45,2.9), stringsAsFactors = FALSE)
            ont_out <- fit_apply_step03_ontogenetic_reaction_norms(df_ont, sp_ont)

            mk_shoot <- function(id, sp, sl_a1, is_nj = FALSE) {{ zs <- c("basal","transitional","cauline"); s_v <- c(0.0,0.5,1.0); data.frame(catalogNumber = id, plant_individual_id = 0L, species_standardized = sp, leaf_zone = zs, leaf_zone_confidence = c(0.95,0.50,0.90), A1 = if (is_nj) rep(NA_real_,3L) else (-0.90 - sl_a1 * s_v), D1 = if (is_nj) rep(NA_real_,3L) else (0.45 - 0.15 * sl_a1 * s_v), ECT_PC1 = -1.0 + (if (is_nj) 1.8 else (1.2 * sl_a1)) * s_v, solidity = 0.88 - (if (is_nj) 0.45 else (0.20 * sl_a1)) * s_v, aspect_ratio = 1.5 + 0.8 * s_v, is_contour_outlier = FALSE, stringsAsFactors = FALSE) }}
            lf_tx <- do.call(rbind, c(lapply(1:16, function(i) mk_shoot(sprintf("OBO_%02d", i), "Packera obovata", 0.02 * ((i %% 3L) - 1L))), lapply(1:16, function(i) mk_shoot(sprintf("AUR_%02d", i), "Packera aurea", 1.35 + 0.03 * ((i %% 3L) - 1L))), list(mk_shoot("MIL_NJ", "Packera millefolium", 0.0, TRUE))))
            sp_tx <- aggregate(cbind(solidity, aspect_ratio, ECT_PC1) ~ catalogNumber + plant_individual_id + species_standardized, data = lf_tx[lf_tx$leaf_zone == "basal", ], FUN = median)
            sp_tx$morph_tier_source <- "Basal_Rosette"; sp_tx$A1 <- ifelse(sp_tx$catalogNumber == "MIL_NJ", NA_real_, -0.90); sp_tx$D1 <- ifelse(sp_tx$catalogNumber == "MIL_NJ", NA_real_, 0.45)
            ont_tx <- fit_ontogenetic_reaction_norm_blups(lf_tx, sp_tx, c("A1", "D1"))

            lf_r <- data.frame(catalogNumber = c("B1","B1","C1","C1"), plant_individual_id = 0L, leaf_zone = c("basal","cauline","cauline","cauline"), efa_qc_pass = TRUE, is_contour_outlier = FALSE, solidity = c(0.90,0.60,0.55,0.52), dissection_index = c(1.1,1.9,2.1,2.2), aspect_ratio = c(1.5,2.4,2.5,2.6), blade_length_mm = c(40,20,22,19), is_calibrated_mm = c(TRUE,TRUE,FALSE,FALSE), scale_source = c("ruler_calibrated","ruler_calibrated","uncalibrated","uncalibrated"), root_crown_width_mm = c(12,12,14,14), corymb_span_mm = c(55,55,60,60), tooth_freq_per_cm = c(4.2,4.5,5.0,5.1), stringsAsFactors = FALSE)
            sp_r <- data.frame(catalogNumber = c("B1","C1"), plant_individual_id = 0L, is_type_specimen = FALSE, morph_tier_source = c("Basal_Rosette","Basal_Rosette"), authority_weight = c(1.0,1.0), is_passive = c(FALSE,FALSE), solidity = c(0.90,0.535), blade_length_mm = c(40.0,20.5), is_calibrated_mm = c(TRUE,FALSE), scale_source = c("ruler_calibrated","uncalibrated"), root_crown_width_mm = c(12,14), corymb_span_mm = c(55,60), stringsAsFactors = FALSE)
            sp_r <- compute_separate_cauline_otu_track(lf_r, apply_otu_confidence_routing_tier(sp_r, lf_r))
            sp_aug <- augment_step03_multiorgan_otu_traits(sp_r, lf_r)

            # 5. Shape-free zone routing + cx_px & bbox consolidation + all-NA refusal
            z_out <- classify_and_partition_leaf_zones(data.frame(catalogNumber = rep("Z_NARROW", 3L), plant_individual_id = 0L, leaf_id = 1:3, leaf_zone = NA_character_, petiole_to_blade_ratio = c(0.03,0.04,0.90), area_px = c(1200,1300,4500), dist_from_crown_norm = c(0.11,0.12,0.09), cy_rel_plant_bbox = c(0.80,0.78,0.85), stringsAsFactors = FALSE))
            sh_out <- consolidate_fragmented_sheet_individuals(data.frame(catalogNumber = c(rep("SH_CAL", 4L), rep("SH_UNCAL", 3L)), plant_individual_id = c(0L,0L,1L,2L,0L,0L,1L), leaf_id = c(1L,2L,3L,4L,1L,2L,3L), leaf_zone = "basal", dist_from_crown_norm = c(0.08,0.09,0.31,0.09,0.08,0.09,0.10), cy_rel_plant_bbox = c(0.80,0.82,0.35,0.80,0.80,0.82,0.80), petiole_to_blade_ratio = c(0.4,0.4,0.5,0.4,0.4,0.4,0.4), pixels_per_mm = c(rep(10.0, 4L), rep(NA_real_, 3L)), is_calibrated_mm = c(rep(TRUE, 4L), rep(FALSE, 3L)), scale_source = c(rep("ruler_calibrated", 4L), rep("tick_lattice_unboxed", 3L)), cx_px = c(500,520,680,1150,NA,NA,NA), cy_px = c(500,510,500,500,NA,NA,NA), cx_rel_sheet = c(NA,NA,NA,NA,0.50,0.52,0.82), cy_rel_sheet = c(NA,NA,NA,NA,0.50,0.51,0.50), stringsAsFactors = FALSE))
            cons_bb <- consolidate_fragmented_sheet_individuals(data.frame(catalogNumber = c(rep("SH_BBOX", 4L), rep("SH_NOCOORD", 3L)), plant_individual_id = c(0L,0L,1L,2L,0L,0L,1L), leaf_id = c(1L,2L,3L,4L,1L,2L,3L), leaf_zone = "basal", dist_from_crown_norm = c(0.08,0.09,0.10,0.09,0.08,0.09,0.10), cy_rel_plant_bbox = c(0.80,0.82,0.79,0.80,0.80,0.82,0.80), pixels_per_mm = 10.0, is_calibrated_mm = TRUE, scale_source = "ruler_calibrated", cx_px = NA_real_, cy_px = NA_real_, cx_rel_sheet = NA_real_, cy_rel_sheet = NA_real_, bbox_x1 = c(480,500,680,1100,NA,NA,NA), bbox_y1 = c(480,490,490,490,NA,NA,NA), bbox_x2 = c(520,540,720,1140,NA,NA,NA), bbox_y2 = c(520,530,530,530,NA,NA,NA), stringsAsFactors = FALSE))
            # 6. Truncated right SVD parity vs full svd() on wide (24x600) and square-ish (40x60) matrices
            set.seed(707L); Z_wide <- scale(matrix(rnorm(24L * 600L), 24L, 600L), center = TRUE, scale = FALSE); Z_med <- scale(matrix(rnorm(40L * 60L), 40L, 60L), center = TRUE, scale = FALSE)
            sv_w_ref <- svd(Z_wide, nu = 0L, nv = 8L); sv_w_fast <- .fast_truncated_right_svd_r(Z_wide, k_req = 8L)
            sv_m_ref <- svd(Z_med, nu = 0L, nv = 8L); sv_m_fast <- .fast_truncated_right_svd_r(Z_med, k_req = 8L)
            trunc_svd_ok <- !is.null(sv_w_fast) && !is.null(sv_m_fast) && max(abs(sv_w_fast$d[1:8] - sv_w_ref$d[1:8])) < 1e-10 && min(abs(colSums(sv_w_fast$v[, 1:8] * sv_w_ref$v[, 1:8]))) > (1.0 - 1e-10) && max(abs(sv_m_fast$d[1:8] - sv_m_ref$d[1:8])) < 1e-10 && min(abs(colSums(sv_m_fast$v[, 1:8] * sv_m_ref$v[, 1:8]))) > (1.0 - 1e-10)

            res <- list(
              cord_tipup = isTRUE(attr(al_cord, "lm3_from_tipup")), cord_dy = abs(al_cord[1L, 2L] - al_cord[61L, 2L]),
              in_ccw_area = s_area(ccw_obl), out_ccw_area = s_area(out_ccw), ccw_p1_diff = max(abs(out_ccw[1L,] - ccw_obl[1L,])),
              in_cw_area = s_area(cw_obl), out_cw_area = s_area(out_cw), cw_p1_diff = max(abs(out_cw[1L,] - cw_obl[1L,])),
              obl_p1_dx = al_obl[1L, 1L] - mean(al_obl[, 1L]), obl_p61_dx = al_obl[61L, 1L] - mean(al_obl[, 1L]),
              obl_p1_dy = abs(al_obl[1L, 2L] - mean(al_obl[, 2L])), obl_p61_dy = abs(al_obl[61L, 2L] - mean(al_obl[, 2L])),
              rev_p1_dx = al_rev[1L, 1L] - mean(al_rev[, 1L]), rev_p61_dx = al_rev[61L, 1L] - mean(al_rev[, 1L]),
              ect_s02_diff = max(abs(ect_r - ect_s02)), ect_right_gt_left = sum(ect_r[10:14, 10L]) > sum(ect_r[10:14, 28L]),
              ect_sm_ok = identical(dim(ect_sm), c(32L, 360L)) && max(ect_sm) <= 2.0 && min(ect_sm) >= 0.0 && max(abs(ect_dis - ect_sm)) > 0.05,
              ect_norm_ok = identical(dim(m_norm), c(32L, 360L)) && max(abs(m_norm[1:16, 1L] - rev(m_norm[17:32, 1L]))) > 0.15 && max(abs(m_from_coo - ect_sm)) < 1e-9,
              ect_sign_cor = stats::cor(tgt_s, c(0.92, 0.85, 0.55, 0.45)),
              type_out = res_s$df$is_contour_outlier[1L], has_c1 = "C1" %in% colnames(res_s$sym_mat), island_pc1_na = is.na(res_s$df$PC1[12L]),
              ont_s_na = is.na(ont_out$ontogeny_efa_slope_pc1[1L]) && is.na(ont_out$ontogeny_blup_r2[1L]),
              ont_m_ok = is.finite(ont_out$ontogeny_efa_slope_pc1[2L]) && ont_out$ontogeny_efa_slope_pc1[2L] > 0.5 && ont_out$ontogeny_ect_slope_pc1[2L] > 1.0 && ont_out$ontogeny_blup_r2[2L] >= 0.50 && ont_out$ontogeny_blup_r2[2L] <= 1.0,
              ont_c_tier = ont_out$morph_tier_source[3L],
              blup_aur = mean(ont_tx$ontogeny_efa_slope_pc1[ont_tx$species_standardized == "Packera aurea"]),
              blup_obo = mean(abs(ont_tx$ontogeny_efa_slope_pc1[ont_tx$species_standardized == "Packera obovata"])),
              blup_nj_ok = is.na(ont_tx$A1[ont_tx$catalogNumber == "MIL_NJ"]) && is.na(ont_tx$ontogeny_efa_slope_pc1[ont_tx$catalogNumber == "MIL_NJ"]) && ont_tx$ontogeny_ect_slope_pc1[ont_tx$catalogNumber == "MIL_NJ"] > 1.0,
              route_ok = sp_r$morph_tier_source[2L] == "Cauline_Only_Fallback" && sp_r$authority_weight[2L] == 0.0 && isTRUE(sp_r$is_passive[2L]) && is.finite(sp_r$basal_vs_cauline_solidity_delta[1L]) && is.na(sp_r$basal_vs_cauline_solidity_delta[2L]),
              tier2_ok = is.finite(sp_aug$root_crown_width_mm[1L]) && is.na(sp_aug$root_crown_width_mm[2L]) && is.finite(sp_aug$corymb_span_mm[1L]) && is.na(sp_aug$corymb_span_mm[2L]) && is.finite(sp_aug$tooth_freq_per_cm[1L]) && is.na(sp_aug$tooth_freq_per_cm[2L]),
              z_zones = z_out$leaf_zone, sh_pids = as.integer(sh_out$plant_individual_id), sh_zones = sh_out$leaf_zone, cons_bb_pids = as.integer(cons_bb$plant_individual_id),
              trunc_svd_ok = isTRUE(trunc_svd_ok)
            )
            writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, na = "null"), "{cls.json_out}")
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step03", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0:
            raise RuntimeError(f"Batched Step 03 ECT/Basal Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_basal_cauline_isolation_detached_rosette_tipup_and_32x360_ect_handoff(self) -> None:
        hdir = self.tmp_p / "het"
        ind_m, spec_b, spec_m = pd.read_csv(hdir / "ind_mixed.csv"), pd.read_csv(hdir / "spec_basal.csv"), pd.read_csv(hdir / "spec_mixed.csv")

        # Vertical tip-up symmetric leaves keep pct_asymmetry < 0.05 and zero contour outliers
        v_rows = ind_m[ind_m["catalogNumber"].isin(["V_VERT_1", "V_VERT_2"])]
        self.assertTrue(len(v_rows) == 2 and (v_rows["pct_asymmetry"].astype(float) < 0.05).all() and (v_rows["is_contour_outlier"].astype(str).str.upper() == "FALSE").all())

        # Detached top-mounted rosette rescued by lowest-lamina fallback; reniform L/W < 0.80 & mp_estimated centroid_size NA
        self.assertEqual(sorted(ind_m.loc[ind_m["catalogNumber"] == "V_DET", "leaf_id"].astype(int).tolist()), [1, 2])
        ren_r = ind_m[ind_m["catalogNumber"] == "V_REN_MP"].iloc[0]
        self.assertTrue(float(ren_r["aspect_ratio"]) < 0.80 and pd.isna(ren_r["centroid_size"]) and ind_m["ECT_PC1"].notna().all())

        # Pure basal OTU medians (w_cauline = 0) + separate cauline EFA/ECT track
        h1_ind = ind_m[ind_m["catalogNumber"] == "V_HETERO_1"].sort_values("leaf_id")
        self.assertEqual((h1_ind["leaf_id"].astype(int).tolist(), h1_ind["leaf_zone"].astype(str).str.lower().tolist()), ([1, 2, 3], ["basal", "basal", "cauline"]))
        rb, rm = spec_b[spec_b["catalogNumber"] == "V_HETERO_1"].iloc[0], spec_m[spec_m["catalogNumber"] == "V_HETERO_1"].iloc[0]
        self.assertEqual((int(rm["basal_leaf_count"]), int(rm["cauline_leaf_count"])), (2, 1))
        self.assertAlmostEqual(float(rm["solidity"]), float(rb["solidity"]), places=4)
        for h_col in ("A1", "A2", "A3", "D1", "D2", "D3"):
            self.assertAlmostEqual(float(rm[h_col]), float(rb[h_col]), places=5)
        self.assertTrue(abs(float(rm["cauline_solidity_med"]) - 0.48) < 0.02 and float(rm["cauline_dissection_index_med"]) > 1.8 and float(rm["basal_vs_cauline_length_ratio"]) > 1.5 and float(rm["heteroblasty_efa_distance"]) > 0.01)
        self.assertTrue(np.isfinite(float(rm["ECT_PC1"])) and np.isfinite(float(rm["ect_lobe_complexity"])) and np.isfinite(float(rm["cauline_ect_lobe_complexity"])) and float(rm["heteroblasty_ect_distance"]) > 0.0)

        # Mathematical verification of Step 02 rigid (-dy, -dx) vs old vertex-60 drift
        t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
        lobe_a = np.where(np.sin(t) > 0.0, 1.0 + 0.42 * np.sin(5.0 * t) ** 2, 1.0)
        xy_raw = np.column_stack([250.0 - 38.0 * np.sin(t) * lobe_a, 250.0 + 90.0 * np.cos(t)])
        cl = np.vstack([xy_raw, xy_raw[0:1]])
        cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(cl[:, 0]), np.diff(cl[:, 1])))])
        tgts = np.linspace(0.0, cum[-1], 120, endpoint=False)
        coo_s02 = np.column_stack([np.interp(tgts, cum, cl[:, 0]), np.interp(tgts, cum, cl[:, 1])])
        self.assertGreater(abs(np.degrees(np.arctan2(coo_s02[60, 0] - coo_s02[0, 0], coo_s02[0, 1] - coo_s02[60, 1]))), 3.0)
        m_xy = np.column_stack([-(coo_s02[:, 1] - coo_s02[:, 1].mean()) + coo_s02[:, 0].mean(), -(coo_s02[:, 0] - coo_s02[:, 0].mean()) + coo_s02[:, 1].mean()])
        self.assertLess(float(0.5 * np.sum(m_xy[:, 0] * np.roll(m_xy[:, 1], -1) - np.roll(m_xy[:, 0], -1) * m_xy[:, 1])), 0.0)

    def test_ect_otu_invariance_multi_island_and_bronze_zero_weight(self) -> None:
        dfs = {t: pd.read_csv(self.tmp_p / t / "spec.csv").sort_values("catalogNumber") for t in ("ect_base", "ect_rep4", "ect_bronze", "ect_novoid")}
        s_base, s_rep4, s_brz, s_nov = dfs["ect_base"], dfs["ect_rep4"], dfs["ect_bronze"], dfs["ect_novoid"]
        ect_cols = ["ECT_PC1", "ECT_PC2", "ECT_PC3"]
        for col in ect_cols:
            self.assertLess(_col_diff(s_base[col].to_numpy(dtype=float), s_rep4[col].to_numpy(dtype=float)), 1e-6)
        v_row = s_base[s_base["catalogNumber"] == "G_VOID"].iloc[0]
        self.assertTrue(all(np.isfinite(float(v_row[c])) for c in ect_cols) and pd.isna(v_row["PC1"]))
        for hcol in [c for c in s_base.columns if re.match(r"^[ABCD][0-9]+$", c)]:
            self.assertTrue(pd.isna(v_row[hcol]), f"Expected NA {hcol} for non-Jordan G_VOID")
        g_ids = [f"G{i}" for i in range(1, 7)]
        b_gold, n_gold = s_base[s_base["catalogNumber"].isin(g_ids)], s_nov[s_nov["catalogNumber"].isin(g_ids)]
        self.assertGreater(max(_col_diff(b_gold[c].to_numpy(dtype=float), n_gold[c].to_numpy(dtype=float)) for c in ect_cols), 1e-4)
        self.assertEqual(float(s_brz[s_brz["catalogNumber"] == "B_EXTREME"].iloc[0]["authority_weight"]), 0.0)
        brz_gold = s_brz[s_brz["catalogNumber"] != "B_EXTREME"]
        for col in ect_cols:
            self.assertLess(_col_diff(s_base[col].to_numpy(dtype=float), brz_gold[col].to_numpy(dtype=float)), 1e-6)

    def test_cw_orientation_smooth_ect_ontogeny_blups_routing_and_consolidation(self) -> None:
        d = self.data
        self.assertTrue(bool(d["cord_tipup"]) and float(d["cord_dy"]) < 1e-9 and float(d["in_ccw_area"]) > 0.0)
        self.assertTrue(all(float(d[k]) < 0.0 for k in ("out_ccw_area", "in_cw_area", "out_cw_area")))
        self.assertTrue(max(float(d["ccw_p1_diff"]), float(d["cw_p1_diff"])) < 1e-12)
        self.assertTrue(float(d["obl_p1_dx"]) < -40.0 and float(d["rev_p1_dx"]) < -40.0 and float(d["obl_p61_dx"]) > 40.0 and float(d["rev_p61_dx"]) > 40.0)
        self.assertLess(max(float(d["obl_p1_dy"]), float(d["obl_p61_dy"])), 1e-2)
        self.assertTrue(float(d["ect_s02_diff"]) == 0.0 and bool(d["ect_right_gt_left"]) and bool(d["ect_sm_ok"]) and bool(d["ect_norm_ok"]) and float(d["ect_sign_cor"]) < -0.99)
        self.assertTrue(not bool(d["type_out"]) and not bool(d["has_c1"]) and bool(d["island_pc1_na"]))
        self.assertTrue(bool(d["ont_s_na"]) and bool(d["ont_m_ok"]) and d["ont_c_tier"] == "Cauline_Only_Fallback")
        self.assertTrue(float(d["blup_aur"]) > 0.80 and float(d["blup_obo"]) < 0.15 and bool(d["blup_nj_ok"]) and bool(d["route_ok"]) and bool(d["tier2_ok"]))
        self.assertEqual((d["z_zones"], d["sh_pids"][2], d["sh_zones"][2], d["sh_pids"][3], d["sh_pids"][6]), (["basal", "basal", "basal"], 0, "cauline", 2, 1))
        self.assertEqual(d["cons_bb_pids"], [0, 0, 0, 2, 0, 0, 1])
        self.assertTrue(bool(d["trunc_svd_ok"]), "Truncated right SVD diverged from full svd()")


if __name__ == "__main__":
    unittest.main()
