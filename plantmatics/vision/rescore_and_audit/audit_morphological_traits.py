#!/usr/bin/env python3
"""
Master 4-Gate Morphological Trait Validity Audit CLI (`audit_morphological_traits.py`).

Executes:
  - Gate 1: Cross-herbarium collector duplicate & within-sheet sister-ramet repeatability (`ICC`).
  - Gate 2: Type-II marginal partial eta-squared decomposition (`Taxon` vs. `Institution`, `DPI`, `Year`, `Phenophase`).
  - Gate 3: Live GPU perturbation torture suite (`0.65x` downsample, `180 deg` flip, `+8 L*` exposure shift).
  - Gate 4: 15-species Kruskal-Wallis & *Flora of North America* (Barkley 2006) positive-control contrasts.
  - Visual Plates: 300-DPI PNG scorecard, extreme-tail (`LOW` vs `HIGH`) leaf/scale/wool strips, and perturbation parity.
"""

from __future__ import annotations

import argparse
import logging
import os
from pathlib import Path
import sys
from typing import List, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers  # noqa: E402
from plantmatics.vision.rescore_and_audit.trait_audit_gate3_gpu import run_gate3_perturbation_suite  # noqa: E402
from plantmatics.vision.rescore_and_audit.trait_audit_gates_stats import (  # noqa: E402
    load_canonical_trait_audit_dataframe,
    run_gate1_repeatability,
    run_gate2_nuisance_variance,
    run_gate4_fna_positive_controls,
)
from plantmatics.vision.rescore_and_audit.trait_audit_visual_plates import (  # noqa: E402
    render_extreme_leaf_tails_png,
    render_gate3_parity_png,
    render_scorecard_overview_png,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
logger = logging.getLogger("MorphTraitAudit")


def _safe_num(row: pd.Series, key: str, default: float) -> float:
    val = row.get(key, default)
    if val is None or pd.isna(val):
        return default
    return float(val)


def _adjudicate_trait_row(row: pd.Series) -> Tuple[str, str]:
    tr = str(row["trait_name"])
    e_tax = _safe_num(row, "eta2_taxon", np.nan)
    e_tech = _safe_num(row, "eta2_tech_total", np.nan)
    e_dpi = _safe_num(row, "eta2_dpi", 0.0)
    e_inst = _safe_num(row, "eta2_institution", 0.0)
    e_phe = _safe_num(row, "eta2_phenophase", 0.0)
    kw_p = _safe_num(row, "kw_p_15sp", 1.0)
    default_sign = 0.0 if ("PC" in tr or tr in {"pixels_per_mm", "lamina_curvature"}) else 1.0
    exp_sign = int(_safe_num(row, "fna_expected_sign", default_sign))
    fna_dir = True if exp_sign == 0 else bool(row.get("fna_direction_matches", True))
    fna_p = _safe_num(row, "fna_mw_p", 1.0)
    fna_q = _safe_num(row, "fna_bh_q", 1.0)
    fna_r = _safe_num(row, "fna_rank_biserial_r", 0.0)
    n_valid = _safe_num(row, "n_valid", _safe_num(row, "n_gold_silver", _safe_num(row, "n_measured_gs", 0.0)))
    ccc_ds = _safe_num(row, "ccc_downsample_065x", np.nan)
    ccc_exp = _safe_num(row, "ccc_exposure_warm", np.nan)
    ccc_rot = _safe_num(row, "ccc_rotate_180", np.nan)

    if tr == "pixels_per_mm":
        if np.isnan(ccc_ds) or ccc_ds >= 0.85:
            return "CALIBRATION_ANCHOR_PASS", f"Ruler calibration scales cleanly under 0.65x downsampling (CCC={ccc_ds:.3f})."
        return "CONDITIONAL_NEEDS_GUARD", f"Ruler lattice sensitivity under 0.65x downsampling (CCC={ccc_ds:.3f})."

    if tr == "blade_cie_l_norm" or (np.isfinite(ccc_exp) and ccc_exp < 0.65):
        return "QUARANTINE_ARTIFACT_OR_DRIFT", f"Drifts under +8 L* camera exposure shift (CCC={ccc_exp:.3f}) or institution rig (eta2_inst={e_inst:.3f}); sheet-referenced delta required."
    if not np.isfinite(e_tax) or not np.isfinite(n_valid) or n_valid < 150.0:
        n_disp = 0 if not np.isfinite(n_valid) else int(n_valid)
        return "QUARANTINE_INSUFFICIENT_COVERAGE", f"Insufficient non-missing Gold/Silver coverage (n_valid={n_disp} < 150, eta2_taxon={e_tax}) for biological validation."
    if np.isfinite(e_tech) and e_tech >= e_tax:
        sn_ratio = e_tax / max(e_tech, 1e-6)
        return "QUARANTINE_TECH_NUISANCE", f"Technical nuisance variance (eta2_tech={e_tech:.3f}) meets or exceeds biological signal (eta2_taxon={e_tax:.3f}, S/N={sn_ratio:.2f} < 1.0)."
    if exp_sign != 0 and np.isfinite(fna_p) and fna_p < 0.01 and ((np.isfinite(fna_r) and (fna_r * float(exp_sign)) < 0.0) or (not np.isfinite(fna_r) and not fna_dir)):
        return "QUARANTINE_INVERTED_FNA", f"Statistically inverted against expected FNA directionality (p={fna_p:.3g}, rank-biserial r={fna_r:.3f}); cut-stem or pressing bias."
    if kw_p > 0.05 and fna_q > 0.05:
        return "WEAK_OR_UNINFORMATIVE", f"Weak interspecific signal across 15 species (KW p={kw_p:.3g}, FNA q={fna_q:.3g})."

    notes: List[str] = []
    if not fna_dir and fna_q < 0.05:
        notes.append("inverted vs simple FNA expectation (check phenophase/allometry confounding)")
    if np.isfinite(e_dpi) and e_dpi >= 0.04:
        notes.append(f"moderate scan-DPI sensitivity (eta2_dpi={e_dpi:.3f})")
    if np.isfinite(e_inst) and e_inst >= 0.05:
        notes.append(f"herbarium camera batch variance (eta2_inst={e_inst:.3f}; EB centering recommended)")
    if np.isfinite(e_phe) and e_phe >= 0.05:
        notes.append(f"strong phenophase shift (eta2_pheno={e_phe:.3f}; anthesis-referencing required)")
    if np.isfinite(ccc_ds) and ccc_ds < 0.75:
        notes.append(f"resolution sensitivity at 0.65x downsample (CCC={ccc_ds:.3f})")
    if np.isfinite(ccc_rot) and ccc_rot < 0.70:
        notes.append(f"180-deg inverted-sheet sensitivity (CCC={ccc_rot:.3f})")

    if notes:
        return "CONDITIONAL_WITH_GUARD", "; ".join(notes)
    return "PASS_BIOLOGICAL", f"Strong biological signal (n={int(n_valid)}, eta2_taxon={e_tax:.3f}, KW p={kw_p:.2g}) with low technical drift (eta2_tech={e_tech:.3f})."


def main() -> None:
    ap = argparse.ArgumentParser(description="Run the 4-Gate Morphological Trait Validity Audit.")
    ap.add_argument("--db-path", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument(
        "--discovery-run-id",
        type=str,
        default=None,
        help="Optional Step 04 run_id in SQLite (defaults to most recent */01_eastern_discovery or latest run).",
    )
    ap.add_argument("--output-dir", type=Path, default=PROJECT_ROOT / "outputs" / "trait_validity_audit")
    ap.add_argument("--gate3-sheets", type=int, default=36)
    ap.add_argument("--device", type=str, default="cuda")
    ap.add_argument("--skip-gate3", action="store_true")
    ap.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None, help="Maximum CPU worker threads (default: auto).")
    args = ap.parse_args()

    eff_threads = int(args.threads) if (args.threads is not None and int(args.threads) >= 1) else resolve_max_workers()
    os.environ["PLANTMATICS_MAX_WORKERS"] = str(eff_threads)
    for _bk in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ.setdefault(_bk, "1")

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Loading canonical morphological dataset from %s...", args.db_path)
    df = load_canonical_trait_audit_dataframe(args.db_path, discovery_run_id=args.discovery_run_id)
    if df.empty:
        logger.warning("No canonical OTU rows found in %s for run %s; exiting cleanly.", args.db_path, args.discovery_run_id or "<latest>")
        return
    logger.info("Loaded %d OTU rows across %d species.", len(df), df["species_standardized"].nunique())

    logger.info("Running Gate 1 (Cross-Herbarium & Sister-Ramet Repeatability)...")
    g1 = run_gate1_repeatability(df)
    g1.to_csv(out_dir / "gate1_repeatability.csv", index=False)

    logger.info("Running Gate 2 (Type-II Technical Nuisance Variance Decomposition)...")
    g2 = run_gate2_nuisance_variance(df)
    g2.to_csv(out_dir / "gate2_nuisance_variance.csv", index=False)

    logger.info("Running Gate 4 (15-Species Kruskal-Wallis & FNA Positive Controls)...")
    g4 = run_gate4_fna_positive_controls(df)
    g4.to_csv(out_dir / "gate4_fna_positive_controls.csv", index=False)

    g3_path = out_dir / "gate3_perturbation_invariance.csv"
    g3_raw_path = out_dir / "gate3_perturbation_paired_raw.csv"
    if not args.skip_gate3:
        logger.info("Running Gate 3 (GPU Perturbation Torture Suite on %d Gold sheets)...", args.gate3_sheets)
        g3, g3_raw = run_gate3_perturbation_suite(args.db_path, n_sheets=args.gate3_sheets, device=args.device)
        g3.to_csv(g3_path, index=False)
        g3_raw.to_csv(g3_raw_path, index=False)
    else:
        g3 = pd.read_csv(g3_path) if g3_path.is_file() else pd.DataFrame(columns=["trait_name"])
        g3_raw = pd.read_csv(g3_raw_path) if g3_raw_path.is_file() else pd.DataFrame()

    merged = g4.merge(g2.drop(columns=["family"], errors="ignore"), on="trait_name", how="left")
    merged = merged.merge(g1.drop(columns=["family"], errors="ignore"), on="trait_name", how="left")
    if not g3.empty:
        merged = merged.merge(g3, on="trait_name", how="left")
    merged["n_valid"] = merged["n_gold_silver"].combine_first(merged["n_measured_gs"]) if "n_gold_silver" in merged.columns else merged["n_measured_gs"]

    verdicts, notes = zip(*[_adjudicate_trait_row(r) for _, r in merged.iterrows()])
    merged["audit_verdict"] = list(verdicts)
    merged["audit_diagnostic_note"] = list(notes)
    merged.to_csv(out_dir / "morphological_trait_scorecard.csv", index=False)

    logger.info("Rendering 300-DPI PNG visual audit plates...")
    render_scorecard_overview_png(merged, out_dir / "fig_audit_01_scorecard_heatmap.png")
    render_extreme_leaf_tails_png(
        args.db_path,
        [
            ("solidity", "Solidity\n(Entire vs Lobed)"),
            ("basal_cordate_index", "Cordate Index\n(Cuneate vs Cordate)"),
            ("margin_serration_index", "Serration Index\n(Entire vs Toothed)"),
            ("petiole_to_blade_ratio", "Petiole / Blade\nRatio"),
        ],
        out_dir / "fig_audit_02_leaf_shape_keypoint_tails.png",
    )
    render_extreme_leaf_tails_png(
        args.db_path,
        [
            ("pixels_per_mm", "Ruler Scale\n(pixels / mm)"),
            ("blade_length_mm", "Calibrated Blade\nLength (mm)"),
            ("blade_cie_l_q85_sheet_delta", "Sheet-Delta\nLeaf Wool (L*)"),
            ("base_angle_deg", "Lamina Base\nAngle (deg)"),
        ],
        out_dir / "fig_audit_03_scale_vestiture_tails.png",
    )
    if not g3_raw.empty:
        render_gate3_parity_png(g3_raw, out_dir / "fig_audit_04_gate3_perturbation_parity.png")

    vc = merged["audit_verdict"].value_counts().to_dict()
    logger.info("Audit complete -> %s | Verdicts: %s", out_dir, vc)


if __name__ == "__main__":
    main()

