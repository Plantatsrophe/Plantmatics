#!/usr/bin/env python3
"""
300-DPI PNG Visual Audit Plates for the 4-Gate Morphological Trait Validity Suite:
  1. `fig_audit_01_scorecard_heatmap.png`: Taxon signal vs. technical nuisance & repeatability.
  2. `fig_audit_02_leaf_shape_keypoint_tails.png`: Extreme-tail (`Lowest` vs `Highest`) leaf mask/contour overlays.
  3. `fig_audit_03_scale_vestiture_repro_tails.png`: Extreme-tail (`Lowest` vs `Highest`) scale, wool & capitula crops.
  4. `fig_audit_04_gate3_perturbation_parity.png`: `1.0x` vs `0.65x`, `180 deg`, and `+8 L*` exposure parity plots.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plantmatics.core.config.config import resolve_max_workers

PROJECT_ROOT = Path(__file__).resolve().parents[3]


def _resolve_existing_path(raw: Optional[str]) -> Optional[Path]:
    if not raw or pd.isna(raw):
        return None
    for cand in (Path(str(raw)), PROJECT_ROOT / str(raw)):
        if cand.is_file():
            return cand
    return None


def render_scorecard_overview_png(scorecard: pd.DataFrame, out_path: Path) -> None:
    df = scorecard.dropna(subset=["eta2_taxon"]).copy()
    if df.empty:
        return
    df = df.sort_values("eta2_taxon", ascending=True).tail(36)
    y = np.arange(len(df))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 11.5), dpi=300, sharey=True)
    ax1.barh(y + 0.18, df["eta2_taxon"], height=0.35, color="#0072B2", label="Taxon Biological Signal (eta2)")
    left_n = np.zeros(len(df))
    for col, lbl, clr in (
        ("eta2_institution", "Institution Camera Rig", "#D55E00"),
        ("eta2_dpi", "Scan Resolution (DPI)", "#E69F00"),
        ("eta2_year", "Specimen Age (Year)", "#CC79A7"),
        ("eta2_phenophase", "Phenophase Shift", "#56B4E9"),
    ):
        vals = df[col].fillna(0.0).to_numpy(dtype=float)
        ax1.barh(y - 0.18, vals, left=left_n, height=0.35, color=clr, label=lbl)
        left_n += vals

    ax1.set_yticks(y)
    ax1.set_yticklabels(df["trait_name"].tolist(), fontsize=8)
    ax1.set_xlabel("Type-II Partial Eta-Squared (Gold + Silver Cohort)", fontsize=9.5)
    ax1.set_title("A. Biological Taxon Signal vs. Technical Nuisance", fontsize=11, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True)
    ax1.grid(axis="x", alpha=0.25)

    w = 0.25
    ax2.barh(y + w, df["icc_sister_ramets"].fillna(0.0).clip(-0.1, 1.0), height=w, color="#009E73", label="Sister-Ramet ICC")
    if "ccc_downsample_065x" in df.columns:
        ax2.barh(y, df["ccc_downsample_065x"].fillna(0.0).clip(-0.1, 1.0), height=w, color="#0072B2", label="0.65x Downsample CCC")
    if "ccc_exposure_warm" in df.columns:
        ax2.barh(y - w, df["ccc_exposure_warm"].fillna(0.0).clip(-0.1, 1.0), height=w, color="#E69F00", label="+8 L* Exposure CCC")
    ax2.axvline(0.80, color="#333333", linestyle="--", linewidth=0.9, label="0.80 Invariance Gate")
    ax2.set_xlim(-0.1, 1.05)
    ax2.set_xlabel("Repeatability ICC / Perturbation Concordance (CCC)", fontsize=9.5)
    ax2.set_title("B. Multi-Ramet Repeatability & Perturbation Invariance", fontsize=11, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True)
    ax2.grid(axis="x", alpha=0.25)

    fig.suptitle("Plantmatics 4-Gate Morphological Trait Validity Scorecard", fontsize=13, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def _render_leaf_crop_with_mask(row: Mapping[str, Any]) -> Optional[np.ndarray]:
    img_p = _resolve_existing_path(row["image_path"]) or _resolve_existing_path(f"data/raw_vouchers/{row['catalogNumber']}.webp")
    mask_p = _resolve_existing_path(row["mask_path"])
    if img_p is None:
        return None
    sheet = cv2.imread(str(img_p))
    if sheet is None:
        return None
    sh, sw = sheet.shape[:2]
    x1, y1, x2, y2 = [int(round(float(row[k] or 0))) for k in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")]
    pad = max(12, int(0.12 * max(x2 - x1, y2 - y1, 40)))
    xa, ya = max(0, x1 - pad), max(0, y1 - pad)
    xb, yb = min(sw, max(xa + 20, x2 + pad)), min(sh, max(ya + 20, y2 + pad))
    crop = cv2.cvtColor(sheet[ya:yb, xa:xb].copy(), cv2.COLOR_BGR2RGB)
    if mask_p is not None:
        m = cv2.imread(str(mask_p), cv2.IMREAD_GRAYSCALE)
        if m is not None and m.size > 0:
            thumb_h = max(36, int(0.32 * crop.shape[0]))
            thumb_w = max(36, int(round(thumb_h * (m.shape[1] / max(1, m.shape[0])))))
            if thumb_h < crop.shape[0] - 4 and thumb_w < crop.shape[1] - 4:
                m_rgb = np.zeros((thumb_h, thumb_w, 3), dtype=np.uint8)
                m_rs = cv2.resize(m, (thumb_w, thumb_h), interpolation=cv2.INTER_NEAREST)
                m_rgb[m_rs > 0] = (0, 210, 140)
                crop[2 : 2 + thumb_h, crop.shape[1] - thumb_w - 2 : crop.shape[1] - 2] = m_rgb
    cv2.rectangle(crop, (x1 - xa, y1 - ya), (x2 - xa, y2 - ya), (0, 114, 178), 2)
    return crop


def render_extreme_leaf_tails_png(db_path: Path, traits: Sequence[Tuple[str, str]], out_path: Path, k_each: int = 4) -> None:
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    n_rows = len(traits)
    n_cols = 2 * k_each
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(2.35 * n_cols, 2.75 * n_rows), dpi=300)
    if n_rows == 1:
        axes = np.expand_dims(axes, axis=0)

    trait_cands: List[Tuple[str, str, List[Dict[str, Any]], List[Dict[str, Any]]]] = []
    all_jobs: List[Dict[str, Any]] = []
    for tr_col, tr_lbl in traits:
        cal_clause = "AND v.is_calibrated_mm = 1" if tr_col.endswith("_mm") else ""
        low_rows = [
            dict(r)
            for r in conn.execute(
                f"""
                SELECT el.*, v.image_path, v.species_standardized
                FROM extracted_leaves el
                JOIN vouchers v ON v.catalogNumber = el.catalogNumber
                WHERE el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND el.{tr_col} IS NOT NULL
                  AND v.determiner_tier IN ('Tier_0_Type_Anchor', 'Tier_0_Type', 'Tier_1_Gold', 'Tier_2_Silver')
                  {cal_clause}
                ORDER BY el.{tr_col} ASC LIMIT ?
                """,
                (k_each * 3,),
            ).fetchall()
        ]
        high_rows = [
            dict(r)
            for r in conn.execute(
                f"""
                SELECT el.*, v.image_path, v.species_standardized
                FROM extracted_leaves el
                JOIN vouchers v ON v.catalogNumber = el.catalogNumber
                WHERE el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND el.{tr_col} IS NOT NULL
                  AND v.determiner_tier IN ('Tier_0_Type_Anchor', 'Tier_0_Type', 'Tier_1_Gold', 'Tier_2_Silver')
                  {cal_clause}
                ORDER BY el.{tr_col} DESC LIMIT ?
                """,
                (k_each * 3,),
            ).fetchall()
        ]
        hi_rev = list(reversed(high_rows[: k_each * 2]))
        trait_cands.append((tr_col, tr_lbl, low_rows, hi_rev))
        all_jobs.extend(low_rows)
        all_jobs.extend(hi_rev)
    conn.close()

    n_w = min(resolve_max_workers(cap=16), len(all_jobs)) if len(all_jobs) >= 2 else 1
    if n_w > 1:
        prev_cv_threads = cv2.getNumThreads()
        try:
            cv2.setNumThreads(1)
            with ThreadPoolExecutor(max_workers=n_w) as tpool:
                all_crops = list(tpool.map(_render_leaf_crop_with_mask, all_jobs))
        finally:
            if prev_cv_threads > 0:
                cv2.setNumThreads(prev_cv_threads)
    else:
        all_crops = [_render_leaf_crop_with_mask(rw) for rw in all_jobs]

    offset = 0
    for r_i, (tr_col, tr_lbl, low_rows, hi_rev) in enumerate(trait_cands):
        lo_crops = all_crops[offset : offset + len(low_rows)]
        offset += len(low_rows)
        hi_crops = all_crops[offset : offset + len(hi_rev)]
        offset += len(hi_rev)

        picked_lo: List[Tuple[np.ndarray, Dict[str, Any]]] = []
        for cp, rw in zip(lo_crops, low_rows):
            if cp is not None:
                picked_lo.append((cp, rw))
            if len(picked_lo) == k_each:
                break
        picked_hi: List[Tuple[np.ndarray, Dict[str, Any]]] = []
        for cp, rw in zip(hi_crops, hi_rev):
            if cp is not None:
                picked_hi.append((cp, rw))
            if len(picked_hi) == k_each:
                break

        combined = [("LOW", c, rw) for c, rw in picked_lo] + [("HIGH", c, rw) for c, rw in picked_hi]
        for c_i in range(n_cols):
            ax = axes[r_i, c_i]
            ax.set_xticks([])
            ax.set_yticks([])
            if c_i < len(combined):
                tag, cp, rw = combined[c_i]
                ax.imshow(cp)
                sp_short = str(rw["species_standardized"]).replace("Packera ", "P. ")
                ax.set_title(f"[{tag}] {sp_short}\n{tr_col}={float(rw[tr_col]):.2f}", fontsize=7.0,
                             color="#0072B2" if tag == "LOW" else "#D55E00")
            if c_i == 0:
                ax.set_ylabel(tr_lbl, fontsize=8.5, fontweight="bold")
    fig.suptitle("Extreme-Tail Visual Audit (Lowest 4 vs. Highest 4 Gold/Silver Leaves + Upright Mask Inset)", fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def render_gate3_parity_png(raw_g3: pd.DataFrame, out_path: Path) -> None:
    if raw_g3 is None or raw_g3.empty:
        return
    focal = [
        ("blade_length_mm", "val_ds065", "0.65x Downsample: Blade Length (mm)"),
        ("pixels_per_mm", "val_ds065", "0.65x Downsample: Scale Rescaled (px/mm)"),
        ("solidity", "val_ds065", "0.65x Downsample: Lamina Solidity"),
        ("basal_cordate_index", "val_rot180", "180 deg Sheet Flip: Basal Cordate Index"),
        ("petiole_to_blade_ratio", "val_rot180", "180 deg Sheet Flip: Petiole/Blade Ratio"),
        ("capitula_count", "val_ds065", "0.65x Downsample: Capitula Count"),
        ("blade_cie_l_q85_sheet_delta", "val_exp8", "+8 L* Shift: Sheet-Delta Leaf Wool"),
        ("blade_cie_l_norm", "val_exp8", "+8 L* Shift: Unreferenced Raw L* (Drift Control)"),
    ]
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 7.6), dpi=300)
    axes_f = axes.ravel()
    for idx, (tr, col_p, title_s) in enumerate(focal):
        ax = axes_f[idx]
        sub = raw_g3[raw_g3["trait_name"] == tr][["val_base", col_p]].dropna()
        if not sub.empty:
            xb = sub["val_base"].to_numpy(dtype=float)
            yp = sub[col_p].to_numpy(dtype=float)
            lo = min(float(np.min(xb)), float(np.min(yp)))
            hi = max(float(np.max(xb)), float(np.max(yp)))
            pad = 0.06 * max(1e-3, hi - lo)
            ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], "--", color="#666666", linewidth=1.0)
            ax.scatter(xb, yp, s=26, facecolors="none", edgecolors="#0072B2" if tr != "blade_cie_l_norm" else "#D55E00", linewidths=1.15)
            # CCC annotation
            sx, sy = float(np.var(xb, ddof=1)), float(np.var(yp, ddof=1))
            ccc = (2.0 * float(np.cov(xb, yp, ddof=1)[0, 1])) / max(1e-12, sx + sy + (float(np.mean(xb)) - float(np.mean(yp))) ** 2) if len(xb) >= 5 else np.nan
            ax.text(0.05, 0.90, f"n = {len(xb)}\nCCC = {ccc:.3f}", transform=ax.transAxes, fontsize=8.0,
                    bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "alpha": 0.85, "edgecolor": "#CCCCCC"})
        ax.set_title(title_s, fontsize=8.8, fontweight="bold")
        ax.set_xlabel("Baseline 1.0x Scan", fontsize=8.0)
        ax.set_ylabel("Perturbed Scan", fontsize=8.0)
        ax.grid(alpha=0.25)

    fig.suptitle("Gate 3 GPU Perturbation Torture Suite: Exact Parity vs. Hardware/Exposure Drift", fontsize=12, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)

