#!/usr/bin/env python3
"""Warm-R tests for Step 03 EFA QC, anchors, dynamic harmonics, phase unwinding, plasticity, and EB centering."""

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


def _write_contour(path: Path, cat: str, lid: int, a: float, b: float, d2_mod: float = 0.0) -> None:
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
    x = a * np.cos(t) + 200.0
    y = b * np.sin(t) * (1.0 + d2_mod * np.cos(t)) + 200.0
    pd.DataFrame({"catalogNumber": cat, "leaf_id": lid, "point_index": np.arange(120), "x": x, "y": y}).to_csv(path, index=False)


def _seed_anchor_cohort(base_dir: Path) -> tuple[Path, Path, Path]:
    cdir = base_dir / "contours"
    cdir.mkdir(parents=True, exist_ok=True)
    v_csv, m_csv = base_dir / "curated_vouchers.csv", base_dir / "extracted_leaf_manifest.csv"
    v_defs = [
        ("G1", "Packera dubia", "Tier_1_Gold", "Holotype"), ("G2", "Packera dubia", "Tier_1_Gold", ""),
        ("G3", "Packera anonyma", "Tier_1_Gold", ""), ("S1", "Packera anonyma", "Tier_2_Silver", ""),
        ("S2", "Packera paupercula", "Tier_2_Silver", ""), ("B1", "Packera dubia", "Tier_3_Bronze", ""),
        ("T2_ONLY", "Packera dubia", "Tier_1_Gold", ""), ("R_B1", "Packera serpenticola", "Tier_3_Bronze", ""),
        ("R_B2", "Packera serpenticola", "Tier_3_Bronze", ""), ("R_B3", "Packera serpenticola", "Tier_3_Bronze", ""),
    ]
    v_rows = [{
        "catalogNumber": c, "taxon": sp, "scientificName": sp, "species_raw": sp, "institutionCode": "NCU",
        "determiner_tier": tier, "authority_tier": tier, "type_status": ts, "stateProvince": "North Carolina",
        "county": "Macon", "locality": "Whiteside Mountain granitic dome", "decimalLatitude": 35.081,
        "decimalLongitude": -83.138, "coordinateUncertainty": 120.0, "year": 2021, "month": 5, "day": 14, "eventDate": "2021-05-14",
    } for c, sp, tier, ts in v_defs]
    pd.DataFrame(v_rows).to_csv(v_csv, index=False)

    leaf_specs = [
        ("G1", 1, 90.0, 35.0, -0.15, True, "PASS", 0.95, 0.95, False),
        ("G1", 2, 90.0, 45.0, 0.00, True, "PASS", 0.90, 0.90, False),
        ("G1", 3, 90.0, 60.0, 0.20, True, "PASS", 0.85, 0.85, False),
        ("G1", 4, 90.0, 85.0, 0.45, False, "UNRESOLVED_CLUMP", 0.92, 0.40, False),
        ("G2", 1, 85.0, 42.0, -0.10, True, "PASS", 0.93, 0.93, False),
        ("G3", 1, 95.0, 30.0, 0.18, True, "PASS", 0.42, 0.91, True),
        ("S1", 1, 92.0, 32.0, 0.12, True, "PASS", 0.44, 0.92, True),
        ("S2", 1, 100.0, 28.0, -0.22, True, "PASS", 0.90, 0.90, False),
        ("B1", 1, 88.0, 40.0, 0.05, True, "PASS", 0.91, 0.91, False),
        ("T2_ONLY", 1, 80.0, 50.0, 0.10, False, "UNRESOLVED_CLUMP", 0.89, 0.35, False),
        ("EXCL_PLAT", 1, 85.0, 45.0, 0.08, True, "PASS", 0.94, 0.94, False),
        ("R_B1", 1, 72.0, 58.0, 0.28, True, "PASS", 0.93, 0.94, False),
        ("R_B2", 1, 74.0, 56.0, 0.26, True, "PASS", 0.93, 0.94, False),
        ("R_B3", 1, 73.0, 57.0, 0.27, True, "PASS", 0.93, 0.94, False),
    ]
    m_rows = []
    for idx, (cat, lid, a, b, d2, qc, qcr, sol, arch, diss) in enumerate(leaf_specs):
        cp = cdir / f"{cat}_leaf{lid}.csv"
        _write_contour(cp, cat, lid, a, b, d2)
        pet, bld = 18.5 + (0.0 if cat == "G1" else idx), 24.0 + (0.0 if cat == "G1" else idx)
        m_rows.append({
            "catalogNumber": cat, "plant_individual_id": 0, "leaf_id": lid, "efa_qc_pass": qc, "qc_flag_reason": qcr,
            "pixels_per_mm": 10.0, "is_calibrated_mm": True, "solidity": sol, "archetype_score": arch,
            "petiole_length_mm": pet, "blade_length_mm": bld, "petiole_to_blade_ratio": round(pet / bld, 4),
            "is_dissected": diss, "contour_path": str(cp),
        })
    pd.DataFrame(m_rows).to_csv(m_csv, index=False)
    return cdir, v_csv, m_csv


def _seed_dyn_pca_cohort(base_dir: Path) -> None:
    cdir = base_dir / "contours"
    cdir.mkdir(parents=True, exist_ok=True)
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
    rng = np.random.default_rng(20260430)
    freqs = [2, 3, 4, 5, 6, 7, 8, 9]
    v_rows, m_rows = [], []
    for i in range(18):
        cat = f"DYN_H_{i:02d}"
        sp = "Packera millefolium" if i < 9 else "Packera schweinitziana"
        coefs = rng.normal(0.0, 0.055, size=len(freqs))
        x = 85.0 * np.cos(t) + sum(85.0 * coefs[m] * np.cos(freqs[m] * t) for m in range(len(freqs))) + 250.0
        y = 42.0 * np.sin(t) + sum(42.0 * coefs[m] * np.sin(freqs[m] * t) for m in range(len(freqs))) + 250.0
        v_rows.append({"catalogNumber": cat, "species_raw": sp, "scientificName": sp, "species_standardized": sp, "determiner_tier": "Tier_1_Gold", "is_primary_duplicate": 1})
        cp = cdir / f"{cat}_leaf1.csv"
        pd.DataFrame({"catalogNumber": cat, "leaf_id": 1, "point_index": np.arange(120), "x": x, "y": y}).to_csv(cp, index=False)
        m_rows.append({
            "catalogNumber": cat, "plant_individual_id": 0, "leaf_id": 1, "leaf_zone": "basal", "leaf_zone_confidence": 0.95,
            "pixels_per_mm": 10.0, "is_calibrated_mm": True, "scale_source": "ruler_calibrated", "solidity": 0.62,
            "archetype_score": 0.94, "is_dissected": True, "contour_path": str(cp),
        })
    pd.DataFrame(v_rows).to_csv(base_dir / "vouchers.csv", index=False)
    pd.DataFrame(m_rows).to_csv(base_dir / "manifest.csv", index=False)


def _seed_otu_pca_cohort(base_dir: Path, rep_first: int) -> None:
    cdir = base_dir / "contours"
    cdir.mkdir(parents=True, exist_ok=True)
    t = np.linspace(0.0, 2.0 * np.pi, 120, endpoint=False)
    items = [("P1", "Packera aurea", 70.0, 35.0), ("P2", "Packera aurea", 65.0, 38.0), ("P3", "Packera aurea", 60.0, 40.0), ("P4", "Packera dubia", 40.0, 74.0), ("P5", "Packera dubia", 42.0, 70.0), ("P6", "Packera dubia", 44.0, 66.0)]
    v_rows, m_rows = [], []
    for cat, sp, rx, ry in items:
        v_rows.append({"catalogNumber": cat, "scientificName": sp, "species_standardized": sp, "determiner_tier": "Tier_1_Gold", "is_primary_duplicate": 1})
        x, y = 250.0 - rx * np.sin(t), 250.0 + ry * np.cos(t)
        for lid in range(1, (rep_first if cat == "P1" else 1) + 1):
            cp = cdir / f"{cat}_leaf{lid}.csv"
            pd.DataFrame({"x": x, "y": y}).to_csv(cp, index=False)
            m_rows.append({"catalogNumber": cat, "plant_individual_id": 0, "leaf_id": lid, "leaf_zone": "basal", "leaf_zone_confidence": 0.95, "mask_is_upright": 1, "pixels_per_mm": 10.0, "is_calibrated_mm": 1, "scale_source": "ruler_calibrated", "solidity": 0.90, "archetype_score": 0.95, "contour_path": str(cp)})
    pd.DataFrame(v_rows).to_csv(base_dir / "vouchers.csv", index=False)
    pd.DataFrame(m_rows).to_csv(base_dir / "manifest.csv", index=False)


class TestStep03EFAAnchorsAndHarmonics(unittest.TestCase):
    """Batched warm-R tests for Step 03 EFA QC, adaptive anchors, dynamic harmonics, phase unwinding, and batch/plasticity guards."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s03_efa_")
        cls.tmp_p = Path(cls._tmp.name)
        cdir, v_csv, m_csv = _seed_anchor_cohort(cls.tmp_p / "anc")
        _seed_dyn_pca_cohort(cls.tmp_p / "dyn1")
        _seed_otu_pca_cohort(cls.tmp_p / "pca1", rep_first=1)
        _seed_otu_pca_cohort(cls.tmp_p / "pca6", rep_first=6)
        cfg_y = cls.tmp_p / "custom_s03.yaml"
        cfg_y.write_text("morphometrics:\n  harmonics: 8\n  num_pcs: 5\n  fourier:\n    min_harmonics: 6\n    max_harmonics: 12\n    min_export_pcs: 6\n    max_export_pcs: 10\n", encoding="utf-8")

        # Write perturbed B1 contour file for run2 inside R
        b1_pert = cls.tmp_p / "B1_leaf1_pert.csv"
        _write_contour(b1_pert, "B1", 1, 130.0, 22.0, -0.38)

        cls.json_out = cls.tmp_p / "s03_efa_res.json"
        r_script = cls.tmp_p / "run_s03_efa.R"
        r_script.write_text(
            f"""
            if (!exists("residualize_ontogenetic_phenophase_plasticity", mode = "function")) {{
              source("plantmatics/morphometrics/gmm_cda/plasticity_mitigation_utils.R")
            }}
            # 1. Anchor cohort run1 + Bronze perturbation run2
            run_fourier_extraction(parse_args_robust(c(
              "--contours-dir", "{cdir}", "--masks-dir", "{cls.tmp_p / 'masks'}",
              "--vouchers", "{v_csv}", "--manifest", "{m_csv}",
              "--output", "{cls.tmp_p / 'spec1.csv'}", "--output-individual", "{cls.tmp_p / 'ind1.csv'}"
            )))
            file.copy("{b1_pert}", "{cdir / 'B1_leaf1.csv'}", overwrite = TRUE)
            run_fourier_extraction(parse_args_robust(c(
              "--contours-dir", "{cdir}", "--masks-dir", "{cls.tmp_p / 'masks'}",
              "--vouchers", "{v_csv}", "--manifest", "{m_csv}",
              "--output", "{cls.tmp_p / 'spec2.csv'}", "--output-individual", "{cls.tmp_p / 'ind2.csv'}"
            )))

            # 2. Dynamic H_opt + single-OTU PCA invariance (pca1 vs pca6) + custom YAML
            run_fourier_extraction(parse_args_robust(c(
              "--contours-dir", "{cls.tmp_p / 'dyn1' / 'contours'}", "--masks-dir", "{cls.tmp_p / 'masks'}",
              "--vouchers", "{cls.tmp_p / 'dyn1' / 'vouchers.csv'}", "--manifest", "{cls.tmp_p / 'dyn1' / 'manifest.csv'}",
              "--output", "{cls.tmp_p / 'dyn1' / 'spec.csv'}", "--output-individual", "{cls.tmp_p / 'dyn1' / 'ind.csv'}"
            )))
            for (tag in c("pca1", "pca6")) {{
              pdir <- file.path("{cls.tmp_p}", tag)
              run_fourier_extraction(parse_args_robust(c(
                "--config", "{cfg_y}", "--contours-dir", file.path(pdir, "contours"),
                "--masks-dir", "{cls.tmp_p / 'masks'}", "--vouchers", file.path(pdir, "vouchers.csv"),
                "--manifest", file.path(pdir, "manifest.csv"),
                "--output", file.path(pdir, "spec.csv"), "--output-individual", file.path(pdir, "ind.csv")
              )))
            }}

            # 3. Phase unwinding + direct H=1..24 harmonic calibration + cordate reconstruction
            t_seq <- seq(0, 2 * pi, length.out = 121L)[-121L]
            coo_sym <- cbind(-1.0 * cos(t_seq) + 0.12 * cos(2 * t_seq), 0.45 * sin(t_seq) + 0.08 * sin(2 * t_seq))
            coo_sh <- coo_sym[c(15:120, 1:14), , drop = FALSE]
            dft_efa <- function(xy, nb_h = 12L) {{
              m <- nrow(xy); ts <- (seq_len(m) - 1L) * (2 * pi / m)
              an <- bn <- cn <- dn <- numeric(nb_h)
              for (n in seq_len(nb_h)) {{
                an[n] <- (2.0 / m) * sum(xy[, 1L] * cos(n * ts)); bn[n] <- (2.0 / m) * sum(xy[, 1L] * sin(n * ts))
                cn[n] <- (2.0 / m) * sum(xy[, 2L] * cos(n * ts)); dn[n] <- (2.0 / m) * sum(xy[, 2L] * sin(n * ts))
              }}
              stats::setNames(c(an, bn, cn, dn), c(paste0("A", 1:nb_h), paste0("B", 1:nb_h), paste0("C", 1:nb_h), paste0("D", 1:nb_h)))
            }}
            h_raw <- matrix(dft_efa(coo_sh, 12L), nrow = 1L, dimnames = list(NULL, names(dft_efa(coo_sh, 12L))))
            unw <- optimize_upright_efa_phase_r(h_raw)
            coo_pi <- coo_sym[c(61:120, 1:60), , drop = FALSE]
            h_coh <- rbind(dft_efa(coo_sym, 12L), dft_efa(coo_sym, 12L), dft_efa(coo_sym, 12L), dft_efa(coo_pi, 12L))
            unw_pi <- optimize_upright_efa_phase_r(h_coh)
            coo_list <- lapply(1:6, function(i) cbind(-1.0 * cos(t_seq) + 0.06 * cos(2 * t_seq), (0.40 + 0.03 * i) * sin(t_seq) + 0.04 * sin(3 * t_seq)))
            cal_h <- calibrate_harmonic_power_direct_r(coo_list, max_h = 24L, target_power = 0.99)
            h_cord <- compute_efourier_coords_pure(cbind(-0.40 * cos(t_seq) + 0.18 * cos(2 * t_seq), 0.72 * sin(t_seq) + 0.18 * sin(2 * t_seq)), nb_h = 8L, norm = FALSE, start = FALSE)
            names(h_cord) <- as.vector(outer(c("A", "B", "C", "D"), 1:8, paste0))
            rec_cord <- reconstruct_efa_outline(h_cord); tip_idx <- as.integer(round((nrow(rec_cord) + 1L) / 2L))

            # 4. Adaptive anchor min_anchors=5 + single-positive-weight cauline fallback
            set.seed(17)
            mk_tx <- function(tx, n_g, n_b, cx) data.frame(
              catalogNumber = paste0(tx, "_", seq_len(n_g + n_b)), species_standardized = tx,
              determiner_tier = c(rep("Tier_1_Gold", n_g), rep("Tier_3_Bronze", n_b)),
              PC1 = rnorm(n_g + n_b, cx, 0.08), PC2 = rnorm(n_g + n_b, 0.0, 0.08), stringsAsFactors = FALSE
            )
            df_anc <- rbind(mk_tx("Packera small", 2L, 1L, -2.0), mk_tx("Packera med", 2L, 10L, 2.0))
            anc_res <- select_adaptive_reference_anchors(df_anc, feature_matrix = as.matrix(df_anc[, c("PC1", "PC2")]), taxon_col = "species_standardized", min_anchors_per_taxon = 5L)
            w_anc <- compute_authority_precision_weights(df_anc, active_mask = anc_res$active_mask)

            sp_c1 <- data.frame(otu_id = c("S1","S2","S3","S4"), catalogNumber = c("C1","C2","C3","C4"), authority_weight = c(3.0,0,0,0), spatial_balance_weight = rep(1.0, 4L), stringsAsFactors = FALSE)
            ef_c1 <- data.frame(otu_id = c("S1","S2","S3","S4"), catalogNumber = c("C1","C2","C3","C4"), leaf_zone = rep("cauline", 4L), efa_qc_pass = rep(1L, 4L), is_contour_outlier = rep(FALSE, 4L), authority_weight = c(3.0,0,0,0), A1 = c(1.0,1.2,0.8,1.5), D1 = c(0.4,0.2,0.6,0.3), A2 = c(0.1,0.3,-0.1,0.2), D2 = c(-0.2,0.1,0.0,0.3), dissection_index = c(0.3,0.5,0.2,0.7), stringsAsFactors = FALSE)
            caul_1w <- compute_separate_cauline_otu_track(ef_c1, sp_c1)

            # 5. Herbarium EB batch centering + centroid-pin & Cramer's V >= 0.45 guards + institution weight invariance
            set.seed(101)
            df_herb <- data.frame(
              catalogNumber = paste0("H_", 1:24), species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 12L),
              institutionCode = rep(c("NCU", "LSU"), times = 12L), regional_group = rep(c("Piedmont", "South_Central_Plains"), times = 12L),
              authority_weight = rep(2.0, 24L), is_passive = FALSE, PC1 = rnorm(24, rep(c(-1.0, 1.0), times = 12L), 0.1),
              PC2 = rnorm(24, 0, 0.1), PC3 = rnorm(24, 0, 0.1), ECT_PC1 = rnorm(24, rep(c(-0.5, 0.5), times = 12L), 0.1),
              solidity = rep(c(0.82, 0.90), times = 12L), blade_cie_l_norm = rnorm(24, 0.4, 0.02),
              blade_cie_b_delta = rnorm(24, rep(c(5.0, 12.0), times = 12L), 0.3), stringsAsFactors = FALSE
            )
            eb_conf <- apply_eb_institution_batch_centering(df_herb, target_cols = c("PC1", "PC2", "PC3", "ECT_PC1", "solidity", "blade_cie_l_norm", "blade_cie_b_delta"), min_inst_n = 5L)
            df_bal <- df_herb; df_bal$regional_group <- rep(c("Piedmont", "Piedmont", "South_Central_Plains", "South_Central_Plains"), length.out = 24L)
            eb_bal <- apply_eb_institution_batch_centering(df_bal, target_cols = c("PC1", "blade_cie_b_delta"), min_inst_n = 5L)

            df_eb_w <- data.frame(catalogNumber = paste0("W_", 1:12), species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 6L), identifiedBy = rep(c("Spec A", "Spec B"), times = 6L), determiner_tier = "Tier_1_Gold", institutionCode = rep(c("NCU", "LSU"), times = 6L), vision_predicted_label = rep(c("Packera aurea", "Packera dubia"), each = 6L), PC1 = c(rnorm(6, -2, 0.1), rnorm(6, 2, 0.1)), stringsAsFactors = FALSE)
            w_i1 <- compute_empirical_bayes_authority_weights(df_eb_w, mode = "active_passive")
            df_eb_w2 <- df_eb_w; df_eb_w2$institutionCode <- ifelse(df_eb_w2$institutionCode == "NCU", "LSU", "NCU")
            w_i2 <- compute_empirical_bayes_authority_weights(df_eb_w2, mode = "active_passive")

            set.seed(202)
            inst_c <- c(rep("NCU", 12L), rep("LSU", 12L), rep("NCU", 20L), rep("LSU", 20L))
            df_cent <- data.frame(catalogNumber = paste0("C_", 1:64), species_standardized = rep(c("Packera aurea", "Packera dubia"), times = 32L), institutionCode = inst_c, regional_group = c(rep(c("Piedmont", "Coastal_Plain"), each = 6L), rep(c("Piedmont", "Coastal_Plain"), each = 6L), rep("Piedmont", 20L), rep("Coastal_Plain", 20L)), is_centroid_or_inst_coord = c(rep(FALSE, 24L), rep(TRUE, 40L)), authority_weight = rep(1.0, 64L), is_passive = FALSE, PC1 = rnorm(64, 0, 0.1), blade_cie_b_delta = ifelse(inst_c == "NCU", 5.0, 14.0) + rnorm(64, 0, 0.2), stringsAsFactors = FALSE)
            eb_cent <- apply_eb_institution_batch_centering(df_cent, target_cols = c("PC1", "blade_cie_b_delta"), min_inst_n = 5L)
            inst_m <- rep(c("NCU", "LSU", "BRIT"), each = 20L)
            reg_m <- c(rep("R1", 14L), rep("R2", 3L), rep("R3", 3L), rep("R1", 3L), rep("R2", 14L), rep("R3", 3L), rep("R1", 3L), rep("R2", 3L), rep("R3", 14L))
            df_mod <- data.frame(catalogNumber = paste0("M_", 1:60), species_standardized = rep(c("Packera aurea", "Packera dubia"), times = 30L), institutionCode = inst_m, regional_group = reg_m, is_centroid_or_inst_coord = FALSE, authority_weight = rep(1.0, 60L), is_passive = FALSE, blade_cie_b_delta = ifelse(inst_m == "NCU", 4.0, ifelse(inst_m == "LSU", 9.0, 14.0)) + rnorm(60, 0, 0.2), stringsAsFactors = FALSE)
            eb_mod <- apply_eb_institution_batch_centering(df_mod, target_cols = c("blade_cie_b_delta"), min_inst_n = 5L)

            # 6. Ontogenetic / phenophase plasticity residualization guards
            df_nf <- data.frame(species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 12L), authority_weight = 1.0, spatial_balance_weight = 1.0, morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, total_capitula = 10L, n_fruiting = 0L, n_senescent = 0L, log_centsize = rep(seq(1.2, 2.3, length.out = 12L), 2L), stringsAsFactors = FALSE)
            df_nf$solidity <- 0.65 + 0.14 * (df_nf$log_centsize - 1.75) + rnorm(24L, 0, 0.008)
            out_nf <- residualize_ontogenetic_phenophase_plasticity(df_nf, target_cols = c("solidity"))
            fr_all <- rep(c(rep(0.0, 8L), rep(c(0.4, 0.6, 0.8, 1.0), 2L)), 2L); is_a <- rep(c(TRUE, FALSE), each = 16L)
            df_fr <- data.frame(species_standardized = ifelse(is_a, "Packera aurea", "Packera dubia"), authority_weight = 1.0, spatial_balance_weight = 1.0, morph_tier_source = "Basal_Rosette", is_calibrated_mm = TRUE, total_capitula = 10L, n_fruiting = as.integer(round(fr_all * 10L)), n_senescent = 0L, log_centsize = rep(seq(1.2, 2.2, length.out = 16L), 2L), blade_cie_b_delta = ifelse(is_a, 5.0, 8.0) + 2.0 * fr_all + rnorm(32, 0, 0.02), dissection_index = 1.5 + ifelse(is_a, 2.5, 0.2) * fr_all + rnorm(32, 0, 0.02), AR_inv = ifelse(is_a, 1.2, 1.8) + 1.5 * fr_all + rnorm(32, 0, 0.02), radiate_head_fraction = ifelse(is_a, 0.2, 0.3) + 0.6 * fr_all + rnorm(32, 0, 0.015), stringsAsFactors = FALSE)
            out_fr <- residualize_ontogenetic_phenophase_plasticity(df_fr, target_cols = c("blade_cie_b_delta", "dissection_index", "AR_inv", "radiate_head_fraction"))

            # 7. Taxon-blind closed-form peak-anthesis vestiture standardization
            if (!exists("standardize_vestiture_to_peak_anthesis_r", mode = "function")) source("plantmatics/morphometrics/efa_ect/step03_vestiture_phenophase_utils.R")
            set.seed(303L)
            p_r <- rep(c(rep(0.0, 6L), rep(0.85, 6L)), 2L)
            df_vp <- data.frame(
              decimalLatitude = rep(c(35.1, 37.2), each = 12L), decimalLongitude = rep(c(-79.1, -81.2), each = 12L),
              bud_fraction = rep(0.0, 24L), anthesis_dominance_weight = 1.0 - p_r, dominant_pappus_ratio = p_r,
              vest_white_wool_frac = rep(c(0.70, 0.35), each = 12L) - 0.25 * p_r + rnorm(24L, 0, 0.008),
              vest_wool_whiteness_idx = rep(c(0.60, 0.25), each = 12L) - 0.18 * p_r + rnorm(24L, 0, 0.008),
              abaxial_cie_l_sheet_delta = rep(c(10.0, 4.0), each = 12L) - 3.5 * p_r + rnorm(24L, 0, 0.05),
              stringsAsFactors = FALSE
            )
            out_vp <- standardize_vestiture_to_peak_anthesis_r(df_vp, ridge_lambda = 0.05, min_obs = 12L)
            vp_raw_unchanged <- max(abs(out_vp$vest_white_wool_frac - df_vp$vest_white_wool_frac)) < 1e-12
            vp_gap_after <- abs(mean(out_vp$vest_peak_wool_frac[1:6]) - mean(out_vp$vest_peak_wool_frac[7:12]))
            vp_base_pres <- abs(mean(out_vp$vest_peak_wool_frac[1:12]) - mean(out_vp$vest_peak_wool_frac[13:24]) - 0.35) < 0.04

            res <- list(
              unw_before = unw$asym_before[1L], unw_after = unw$asym_after[1L], unw_a1 = as.numeric(unw$coe[1L, "A1"]), unw_d1 = as.numeric(unw$coe[1L, "D1"]),
              unw_pi_a1 = as.numeric(unw_pi$coe[4L, "A1"]), unw_pi_d1 = as.numeric(unw_pi$coe[4L, "D1"]),
              cal_h_opt = cal_h$h_opt, cal_len = length(cal_h$cum_tot_by_h), cal_mono = all(diff(cal_h$cum_tot_by_h) >= -1e-6), cal_end = cal_h$cum_tot_by_h[24L],
              cord_y_base = as.numeric(rec_cord[1L, 2L]), cord_y_tip = as.numeric(rec_cord[tip_idx, 2L]),
              cord_span_x = diff(range(rec_cord[, 1L], na.rm = TRUE)), cord_span_y = diff(range(rec_cord[, 2L], na.rm = TRUE)),
              k1_pow_cord = 0.5 * sum(h_cord[c("A1", "B1", "C1", "D1")]^2),
              small_bronze_active = anc_res$active_mask[df_anc$species_standardized == "Packera small" & df_anc$determiner_tier == "Tier_3_Bronze"],
              small_bronze_wt = w_anc[df_anc$species_standardized == "Packera small" & df_anc$determiner_tier == "Tier_3_Bronze"],
              med_active_n = sum(anc_res$active_mask[df_anc$species_standardized == "Packera med"]),
              caul_1w_n = nrow(caul_1w), caul_1w_fin = sum(is.finite(caul_1w$Cauline_PC1)),
              eb_shape_diffs = c(max(abs(eb_conf$PC1 - df_herb$PC1)), max(abs(eb_conf$PC2 - df_herb$PC2)), max(abs(eb_conf$PC3 - df_herb$PC3)), max(abs(eb_conf$ECT_PC1 - df_herb$ECT_PC1)), max(abs(eb_conf$solidity - df_herb$solidity)), max(abs(eb_conf$blade_cie_b_delta - df_herb$blade_cie_b_delta)), max(abs(eb_bal$PC1 - df_bal$PC1))),
              eb_bal_phot_diff = max(abs(eb_bal$blade_cie_b_delta - df_bal$blade_cie_b_delta)), pre_eta_names = names(attr(eb_conf, "pre_eb_batch_partial_eta_sq")),
              inst_weight_max_diff = max(abs(w_i1 - w_i2)), eb_cent_phot_diff = max(abs(eb_cent$blade_cie_b_delta - df_cent$blade_cie_b_delta)),
              eb_cent_pc1_diff = max(abs(eb_cent$PC1 - df_cent$PC1)), eb_mod_phot_diff = max(abs(eb_mod$blade_cie_b_delta - df_mod$blade_cie_b_delta)),
              nf_sol_diff = max(abs(out_nf$solidity - df_nf$solidity)), fr_het_diff = max(abs(out_fr$dissection_index - df_fr$dissection_index)),
              fr_ar_diff = max(abs(out_fr$AR_inv - df_fr$AR_inv)), fr_rad_diff = max(abs(out_fr$radiate_head_fraction - df_fr$radiate_head_fraction)),
              fr_sp_mean_shift = max(abs(mean(out_fr$blade_cie_b_delta[is_a]) - mean(df_fr$blade_cie_b_delta[is_a])), abs(mean(out_fr$blade_cie_b_delta[!is_a]) - mean(df_fr$blade_cie_b_delta[!is_a]))),
              fr_hom_fruit_shift = max(abs(out_fr$blade_cie_b_delta[fr_all > 0] - df_fr$blade_cie_b_delta[fr_all > 0])),
              fr_hom_gap_a = abs(mean(out_fr$blade_cie_b_delta[is_a & fr_all > 0]) - mean(out_fr$blade_cie_b_delta[is_a & fr_all == 0])),
              fr_hom_gap_b = abs(mean(out_fr$blade_cie_b_delta[!is_a & fr_all > 0]) - mean(out_fr$blade_cie_b_delta[!is_a & fr_all == 0])),
              vp_ok = isTRUE(vp_raw_unchanged) && isTRUE(vp_gap_after < 0.03) && isTRUE(vp_base_pres)
            )
            writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, na = "null"), "{cls.json_out}")
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step03", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0:
            raise RuntimeError(f"Batched Step 03 EFA Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_tier1_qc_unweighted_median_bronze_invariance_and_adaptive_anchors(self) -> None:
        spec1, ind1 = pd.read_csv(self.tmp_p / "spec1.csv"), pd.read_csv(self.tmp_p / "ind1.csv")
        spec2, ind2 = pd.read_csv(self.tmp_p / "spec2.csv"), pd.read_csv(self.tmp_p / "ind2.csv")

        self.assertEqual(len(ind1[ind1["catalogNumber"] == "G1"]), 3)
        self.assertNotIn("T2_ONLY", set(spec1["catalogNumber"]))
        self.assertNotIn("EXCL_PLAT", set(ind1["catalogNumber"]) | set(spec1["catalogNumber"]))
        for col in ("catalogNumber", "plant_individual_id", "pixels_per_mm", "is_calibrated_mm", "solidity", "archetype_score", "centroid_size", "log_centsize", "petiole_length_mm", "blade_length_mm", "petiole_to_blade_ratio", "is_dissected", "locality", "decimalLatitude", "decimalLongitude", "coordinateUncertainty", "year", "month", "day", "eventDate", "type_status"):
            self.assertIn(col, spec1.columns)
            self.assertIn(col, ind1.columns)

        g1_ind, g1_spec = ind1[ind1["catalogNumber"] == "G1"], spec1[spec1["catalogNumber"] == "G1"].iloc[0]
        for h_col in ("A1", "A2", "A3", "D1", "D2", "D3"):
            self.assertAlmostEqual(float(g1_spec[h_col]), float(np.median(g1_ind[h_col].to_numpy())), places=5)
        self.assertTrue(abs(float(g1_spec["petiole_length_mm"]) - 18.5) < 1e-3 and abs(float(g1_spec["blade_length_mm"]) - 24.0) < 1e-3)
        self.assertEqual((str(g1_spec["locality"]), str(g1_spec["eventDate"])), ("Whiteside Mountain granitic dome", "2021-05-14"))
        self.assertTrue(bool(spec1.loc[spec1["catalogNumber"] == "G3", "is_dissected"].iloc[0]))

        # Adaptive anchor promotion: Gold > Silver > Promoted Bronze > 0, Bronze with Gold stays 0, mean active weight == 1
        self.assertEqual(float(spec1.loc[spec1["catalogNumber"] == "B1", "authority_weight"].iloc[0]), 0.0)
        rare = spec1[spec1["catalogNumber"].isin(["R_B1", "R_B2", "R_B3"])]
        self.assertGreaterEqual(int((rare["authority_weight"] > 0.0).sum()), 2)
        w_g = float(spec1.loc[spec1["catalogNumber"] == "G1", "authority_weight"].iloc[0])
        w_s = float(spec1.loc[spec1["catalogNumber"] == "S1", "authority_weight"].iloc[0])
        w_p = float(rare.loc[rare["authority_weight"] > 0.0, "authority_weight"].iloc[0])
        self.assertTrue(w_g > w_s > w_p > 0.0)
        self.assertAlmostEqual(float(spec1.loc[spec1["authority_weight"] > 0.0, "authority_weight"].mean()), 1.0, places=4)

        # Bronze perturbation leaves all reference PC1..PC3 bit-identical
        for df1, df2, keys in ((spec1, spec2, ["catalogNumber"]), (ind1, ind2, ["catalogNumber", "leaf_id"])):
            r1 = df1[df1["catalogNumber"] != "B1"].sort_values(keys)
            r2 = df2[df2["catalogNumber"] != "B1"].sort_values(keys)
            for pc in ("PC1", "PC2", "PC3"):
                np.testing.assert_allclose(r1[pc].to_numpy(), r2[pc].to_numpy(), atol=1e-6)

        self.assertFalse(bool(self.data["small_bronze_active"]))
        self.assertEqual((float(self.data["small_bronze_wt"]), int(self.data["med_active_n"])), (0.0, 5))
        self.assertEqual((int(self.data["caul_1w_n"]), int(self.data["caul_1w_fin"])), (4, 4))

    def test_dynamic_harmonics_single_otu_pca_invariance_phase_unwinding_and_cordate_k1(self) -> None:
        sdyn = pd.read_csv(self.tmp_p / "dyn1" / "spec.csv").sort_values("catalogNumber")
        s1 = pd.read_csv(self.tmp_p / "pca1" / "spec.csv").sort_values("catalogNumber")
        s6 = pd.read_csv(self.tmp_p / "pca6" / "spec.csv").sort_values("catalogNumber")
        self.assertTrue(6 <= int(sdyn["efd_harmonic_opt"].iloc[0]) <= 24 and int(sdyn["efd_k95_pcs"].iloc[0]) >= 6 and "PC6" in sdyn.columns and "PC6" in s1.columns)
        for pc in [f"PC{i}" for i in range(1, 7)]:
            np.testing.assert_allclose(s1[pc].to_numpy(), s6[pc].to_numpy(), atol=1e-6)
        self.assertGreater(float(0.5 * (sdyn["A1"].dropna() ** 2 + sdyn["D1"].dropna() ** 2).mean()), 0.0)

        d = self.data
        self.assertTrue(float(d["unw_before"]) > 0.25 and float(d["unw_after"]) < 0.005 * float(d["unw_before"]))
        self.assertTrue(float(d["unw_a1"]) < -0.80 and abs(float(d["unw_a1"])) > abs(float(d["unw_d1"])))
        self.assertTrue(float(d["unw_pi_a1"]) < -0.80 and float(d["unw_pi_d1"]) > 0.30)
        self.assertTrue(2 <= int(d["cal_h_opt"]) <= 24 and int(d["cal_len"]) == 24 and bool(d["cal_mono"]) and float(d["cal_end"]) >= 99.9)
        self.assertTrue(float(d["cord_y_base"]) < 0.0 < float(d["cord_y_tip"]) and float(d["cord_span_x"]) > float(d["cord_span_y"]) and float(d["k1_pow_cord"]) > 0.0)

    def test_eb_batch_centering_institution_invariance_and_plasticity_residualization(self) -> None:
        d = self.data
        for diff_val in d["eb_shape_diffs"]:
            self.assertLessEqual(float(diff_val), 1e-12)
        self.assertGreater(float(d["eb_bal_phot_diff"]), 0.1)
        for col in ("PC1", "PC2", "PC3", "ECT_PC1", "solidity", "blade_cie_b_delta"):
            self.assertIn(col, d["pre_eta_names"])
        self.assertLessEqual(float(d["inst_weight_max_diff"]), 1e-12)
        self.assertTrue(float(d["eb_cent_phot_diff"]) > 1.0 and float(d["eb_cent_pc1_diff"]) < 1e-12 and float(d["eb_mod_phot_diff"]) < 1e-12)
        for k in ("nf_sol_diff", "fr_het_diff", "fr_ar_diff", "fr_rad_diff", "fr_sp_mean_shift"):
            self.assertLess(float(d[k]), 1e-12, msg=k)
        self.assertTrue(float(d["fr_hom_fruit_shift"]) > 0.5 and max(float(d["fr_hom_gap_a"]), float(d["fr_hom_gap_b"])) < 0.08)
        self.assertTrue(bool(d["vp_ok"]))


if __name__ == "__main__":
    unittest.main()
