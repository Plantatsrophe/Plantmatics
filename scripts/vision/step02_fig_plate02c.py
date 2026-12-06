#!/usr/bin/env python3
"""
Step 02 Plate 02C (`fig02c_multiorgan_diagnostic_anatomy.png`):
Multi-organ botanical anatomy plate showcasing macroscopic Tier 2 non-outline
descriptors (Model-B-verified involucre cup height & width with native-resolution
single-head cutouts ordered by involucre size, underground habit/stolons,
geodesic plant height & basal petiole architecture, and leaf margin/sinus
dissection). Adapts cleanly between genus-wide species comparisons and focal
single-species regional comparisons. 300-DPI PNG-only.
"""

from __future__ import annotations

import logging
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.io_utils import open_sqlite_readonly
from scripts.vision.step02_fig_plate02a import _resolve_atomic_fig_saver
from scripts.vision.step02_fig_sheet_overlays import _repel_medoid_annotations
from scripts.vision.step02_fig_style_assets import format_icn_taxon_mathtext, get_combinatorial_taxon_style

logger = logging.getLogger("SegmentAndExtract")

_MARGIN_COLS = ("sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm")
_PLANT_COLS = ("root_spread_ar", "stolon_bridge_score", "plant_height_cm", "petiole_length_mm")
_REPRO_COLS = ("involucre_height_mm", "involucre_width_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "phyllary_tip_melanism_l")


def _locate_lm3_sqlite_db(out_dir: Path) -> Optional[Path]:
    bases = (out_dir.parents[1] / "data" / "lm3_project" if len(out_dir.parents) >= 2 else None, PROJECT_ROOT / "data" / "lm3_project")
    for base in bases:
        if base is not None and base.is_dir():
            for cand in (base / "plantmatics" / "plantmatics.sqlite", *sorted(base.glob("*/*.sqlite"))):
                if cand.is_file() and cand.stat().st_size > 0:
                    return cand
    return None


def _locate_sqlite_db(out_dir: Path) -> Optional[Path]:
    cands = (out_dir.parents[1] / "data" / "plantmatics.sqlite" if len(out_dir.parents) >= 2 else None, PROJECT_ROOT / "data" / "plantmatics.sqlite")
    return next((c for c in cands if c is not None and c.is_file() and c.stat().st_size > 0), None)


def _hydrate_tier2_tables_ro(
    df: pd.DataFrame, repro_df: Optional[pd.DataFrame], out_dir: Path
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Read missing Tier 2 leaf, plant_individuals, and reproductive columns from SQLite (read-only)."""
    work_leaf = df.copy()
    work_repro = repro_df.copy() if (repro_df is not None and len(repro_df) > 0) else pd.DataFrame()
    work_plant = pd.DataFrame()
    cats = sorted(set(work_leaf["cat_clean"].dropna().astype(str)) - {"", "nan", "None"})
    if not cats:
        return work_leaf, work_plant, work_repro
    need_leaf = any(c not in work_leaf.columns for c in _MARGIN_COLS)
    need_repro = any(c not in work_repro.columns for c in _REPRO_COLS)
    db_p = _locate_sqlite_db(out_dir)
    if db_p is None:
        return work_leaf, work_plant, work_repro
    try:
        conn = open_sqlite_readonly(db_p, timeout=5.0)
    except Exception:
        return work_leaf, work_plant, work_repro
    try:
        tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        cat_set = set(cats)
        if need_leaf and "extracted_leaves" in tbls:
            l_cols = {r[1] for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
            want = [c for c in _MARGIN_COLS if c in l_cols and c not in work_leaf.columns]
            if want:
                q_cols = ", ".join(["catalogNumber", "leaf_id", *want])
                el_df = pd.read_sql_query(f"SELECT {q_cols} FROM extracted_leaves;", conn)
                el_df["cat_clean"] = el_df["catalogNumber"].astype(str).str.strip()
                el_df = el_df[el_df["cat_clean"].isin(cat_set)].copy()
                if len(el_df) > 0:
                    if "leaf_id" in work_leaf.columns:
                        work_leaf["_lid_i"] = pd.to_numeric(work_leaf["leaf_id"], errors="coerce").fillna(1).astype(int)
                        el_df["_lid_i"] = pd.to_numeric(el_df["leaf_id"], errors="coerce").fillna(1).astype(int)
                        work_leaf = work_leaf.merge(el_df.drop_duplicates(["cat_clean", "_lid_i"])[["cat_clean", "_lid_i", *want]], on=["cat_clean", "_lid_i"], how="left")
                    else:
                        work_leaf = work_leaf.merge(el_df.groupby("cat_clean", as_index=False)[want].median(numeric_only=True), on="cat_clean", how="left")
        if "plant_individuals" in tbls:
            p_cols = {r[1] for r in conn.execute("PRAGMA table_info(plant_individuals);").fetchall()}
            pwant = [c for c in _PLANT_COLS if c in p_cols]
            if pwant:
                p_df = pd.read_sql_query(f"SELECT catalogNumber, {', '.join(pwant)} FROM plant_individuals;", conn)
                p_df["cat_clean"] = p_df["catalogNumber"].astype(str).str.strip()
                work_plant = p_df[p_df["cat_clean"].isin(cat_set)].copy()
        if need_repro and "voucher_reproductive_phenology" in tbls:
            r_cols = {r[1] for r in conn.execute("PRAGMA table_info(voucher_reproductive_phenology);").fetchall()}
            rwant = [c for c in _REPRO_COLS if c in r_cols]
            if rwant:
                r_df = pd.read_sql_query(f"SELECT catalogNumber, {', '.join(rwant)} FROM voucher_reproductive_phenology;", conn)
                r_df["cat_clean"] = r_df["catalogNumber"].astype(str).str.strip()
                r_df = r_df[r_df["cat_clean"].isin(cat_set)].copy()
                if len(r_df) > 0:
                    work_repro = r_df
    except Exception as exc:
        logger.debug(f"fig02c SQLite Tier-2 hydration note: {exc}")
    finally:
        conn.close()
    return work_leaf, work_plant, work_repro


def _resolve_grouping_02c(
    df: pd.DataFrame, vouchers_df: Optional[pd.DataFrame], active_taxa: List[str]
) -> Tuple[pd.Series, List[str], Dict[str, Tuple[str, str]], bool]:
    """Use species for multi-species runs and top EPA ecoregions/states for single-species focal runs."""
    clean_taxa = [t for t in active_taxa if str(t).strip().lower() not in {"packera sp", "packera sp.", "unknown", "unassigned_packera"}]
    if len(clean_taxa) >= 2:
        return df["species_clean"], clean_taxa, get_combinatorial_taxon_style(clean_taxa), False
    grp_s = df["species_clean"].copy()
    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        vs = vouchers_df.drop_duplicates("catalogNumber").copy()
        vs["cat_clean"] = vs["catalogNumber"].astype(str).str.strip()
        for cand_col in ("regional_group", "stateProvince"):
            if cand_col in vs.columns:
                mapped = df["cat_clean"].map(dict(zip(vs["cat_clean"], vs[cand_col].astype(str).str.strip())))
                valid = mapped[~mapped.str.lower().isin({"", "nan", "none", "na", "unknown"})]
                vc = valid.value_counts()
                top_g = [g for g in vc.head(8).index if int(vc[g]) >= 5]
                if len(top_g) >= 2:
                    grp_s = mapped.where(mapped.isin(top_g), "Other_Regions")
                    groups = sorted(g for g in grp_s.unique() if g != "Other_Regions")
                    return grp_s, groups, get_combinatorial_taxon_style(groups), True
    return grp_s, active_taxa, get_combinatorial_taxon_style(active_taxa), True


def _fmt_grp_lbl(g: str, is_focal: bool, abbr: bool = True) -> str:
    if not is_focal and str(g).startswith("Packera "):
        return format_icn_taxon_mathtext(g, abbreviate_genus=abbr)
    return str(g).replace("_", " ")[:24]


def _draw_1d_intervals_py(
    ax: Any, df: pd.DataFrame, grp_col: str, val_col: str, groups: List[str],
    style_map: Dict[str, Tuple[str, str]], is_focal: bool, title: str, xlabel: str,
    overlay_df: Optional[pd.DataFrame] = None, overlay_col: Optional[str] = None, overlay_lbl: str = "",
    fixed_order: Optional[List[str]] = None, hide_yticklabels: bool = False,
) -> List[str]:
    """Render clean horizontal 10-90% whisker + 25-75% IQR bar + median dot (or box+jitter at small N)."""
    if df is None or len(df) == 0 or grp_col not in df.columns or val_col not in df.columns:
        ax.text(0.5, 0.5, f"{val_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.5, color="#64748B")
        ax.set(xticks=[], yticks=[])
        ax.set_title(title, fontsize=9.2, fontweight="bold", loc="left")
        return []
    vals_num = pd.to_numeric(df[val_col], errors="coerce")
    valid = df.assign(_v=vals_num).dropna(subset=["_v"])
    valid = valid[valid[grp_col].isin(groups)]
    if len(valid) < 2:
        ax.text(0.5, 0.5, f"{val_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.5, color="#64748B")
        ax.set(xticks=[], yticks=[])
        ax.set_title(title, fontsize=9.2, fontweight="bold", loc="left")
        return []
    stats_map: Dict[str, Tuple[int, float, float, float, float, float]] = {}
    for g in groups:
        arr = valid.loc[valid[grp_col] == g, "_v"].to_numpy(dtype=float)
        if len(arr) >= 2:
            q10, q25, med, q75, q90 = np.nanpercentile(arr, [10, 25, 50, 75, 90])
            stats_map[g] = (len(arr), float(q10), float(q25), float(med), float(q75), float(q90))
    if fixed_order:
        ord_g = [g for g in fixed_order if g in stats_map or g in groups]
    else:
        ord_g = sorted(stats_map.keys(), key=lambda g: stats_map[g][3], reverse=True)
    ypos = np.arange(len(ord_g))
    for i, g in enumerate(ord_g):
        ax.axhline(i, color="#E2E8F0", ls=":", lw=0.65, zorder=1)
        if g not in stats_map:
            continue
        n_g, q10, q25, med, q75, q90 = stats_map[g]
        col, _ = style_map.get(g, ("#0072B2", "o"))
        ax.plot([q10, q90], [i, i], color="#94A3B8", lw=1.4, solid_capstyle="round", zorder=2)
        ax.plot([q25, q75], [i, i], color=col, lw=4.5, alpha=0.88, solid_capstyle="round", zorder=3)
        ax.scatter([med], [i], s=40, marker="o", facecolors="white", edgecolors=col, linewidths=1.4, zorder=4)
    if overlay_df is not None and overlay_col and overlay_col in overlay_df.columns and grp_col in overlay_df.columns:
        ov_num = pd.to_numeric(overlay_df[overlay_col], errors="coerce")
        ov_ok = overlay_df.assign(_ov=ov_num).dropna(subset=["_ov"])
        xs_o, ys_o = [], []
        for i, g in enumerate(ord_g):
            arr_o = ov_ok.loc[ov_ok[grp_col] == g, "_ov"].to_numpy(dtype=float)
            if len(arr_o) >= 2:
                xs_o.append(float(np.nanmedian(arr_o)))
                ys_o.append(float(i))
        if xs_o:
            ax.scatter(xs_o, ys_o, s=36, marker="D", facecolors="none", edgecolors="#111827", linewidths=1.2, zorder=5, label=overlay_lbl)
            ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.90)
    ax.set_yticks(ypos)
    if hide_yticklabels:
        ax.tick_params(axis="y", labelleft=False)
    else:
        ax.set_yticklabels([f"{_fmt_grp_lbl(g, is_focal)} (n={stats_map[g][0]:,})" if g in stats_map else _fmt_grp_lbl(g, is_focal) for g in ord_g], fontsize=8.8)
        ax.invert_yaxis()
    ax.tick_params(axis="x", labelsize=9.0)
    ax.set_xlabel(xlabel, fontsize=10.0, fontweight="bold")
    ax.set_title(title, fontsize=10.8, fontweight="bold", loc="left")
    ax.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)
    return ord_g


def _draw_2d_iqr_centroids_py(
    ax: Any, df: pd.DataFrame, grp_col: str, x_col: str, y_col: str, groups: List[str],
    style_map: Dict[str, Tuple[str, str]], is_focal: bool, title: str, xlabel: str, ylabel: str,
    use_mean_y: bool = False,
) -> None:
    """Render clean 2D median centroids + IQR crosshairs (plus hollow points at small N)."""
    if df is None or len(df) == 0 or grp_col not in df.columns or x_col not in df.columns or y_col not in df.columns:
        ax.text(0.5, 0.5, f"{x_col} / {y_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.5, color="#64748B")
        ax.set(xticks=[], yticks=[])
        ax.set_title(title, fontsize=9.6, fontweight="bold", loc="left")
        return
    sub = df.assign(_x=pd.to_numeric(df[x_col], errors="coerce"), _y=pd.to_numeric(df[y_col], errors="coerce")).dropna(subset=["_x", "_y"])
    sub = sub[sub[grp_col].isin(groups)]
    if len(sub) < 3:
        ax.text(0.5, 0.5, "Insufficient finite records", ha="center", va="center", transform=ax.transAxes, fontsize=8.5, color="#64748B")
        ax.set(xticks=[], yticks=[])
        ax.set_title(title, fontsize=9.6, fontweight="bold", loc="left")
        return
    if len(sub) <= 400:
        for g in groups:
            sg = sub[sub[grp_col] == g]
            if len(sg) == 0:
                continue
            col, mk = style_map.get(g, ("#0072B2", "o"))
            ax.scatter(sg["_x"], sg["_y"], s=24, marker=mk, facecolors="none", edgecolors=col, linewidths=0.85, alpha=0.72, zorder=2)
    else:
        x_lo, x_hi = np.nanpercentile(sub["_x"], [1, 99])
        y_lo, y_hi = np.nanpercentile(sub["_y"], [1, 99])
        in_b = sub["_x"].between(x_lo, x_hi) & sub["_y"].between(y_lo, y_hi)
        if int(in_b.sum()) >= 20:
            ax.hexbin(sub.loc[in_b, "_x"], sub.loc[in_b, "_y"], gridsize=26, cmap="Greys", mincnt=1, alpha=0.28, zorder=1)
    cent_pts: List[Tuple[float, float, str, str]] = []
    iqr_xs: List[float] = []
    iqr_ys: List[float] = []
    for g in groups:
        sg = sub[sub[grp_col] == g]
        if len(sg) < 2:
            continue
        col, mk = style_map.get(g, ("#0072B2", "o"))
        xq25, xmed, xq75 = np.nanpercentile(sg["_x"], [25, 50, 75])
        yq25, ymed_q, yq75 = np.nanpercentile(sg["_y"], [25, 50, 75])
        ymed = float(np.nanmean(sg["_y"])) if use_mean_y else float(ymed_q)
        iqr_xs.extend([float(xq25), float(xq75), float(xmed)])
        iqr_ys.extend([float(yq25), float(yq75), float(ymed)])
        ax.plot([xq25, xq75], [ymed, ymed], color=col, lw=1.45, alpha=0.75, zorder=3)
        ax.plot([xmed, xmed], [min(yq25, ymed), max(yq75, ymed)], color=col, lw=1.45, alpha=0.75, zorder=3)
        ax.scatter([xmed], [ymed], s=84, marker="o", facecolors="white", edgecolors="none", alpha=0.92, zorder=4)
        ax.scatter([xmed], [ymed], s=58, marker=mk, facecolors="none", edgecolors=col, linewidths=1.45, zorder=5)
        cent_pts.append((float(xmed), float(ymed), _fmt_grp_lbl(g, is_focal), col))
    if iqr_xs and iqr_ys:
        x_lo_i, x_hi_i = min(iqr_xs), max(iqr_xs)
        y_lo_i, y_hi_i = min(iqr_ys), max(iqr_ys)
        x_sp = max(x_hi_i - x_lo_i, 0.08 * max(abs(x_hi_i), 1.0))
        y_sp = max(y_hi_i - y_lo_i, 0.08 * max(abs(y_hi_i), 1.0))
        ax.set_xlim(x_lo_i - 0.18 * x_sp, x_hi_i + 0.24 * x_sp)
        ax.set_ylim(y_lo_i - 0.18 * y_sp, y_hi_i + 0.24 * y_sp)
    _repel_medoid_annotations(ax, cent_pts, ax.get_xlim(), ax.get_ylim(), scatter_xy=sub[["_x", "_y"]].to_numpy(dtype=float))
    ax.set_xlabel(xlabel, fontsize=10.0, fontweight="bold")
    ax.set_ylabel(ylabel, fontsize=10.0, fontweight="bold")
    ax.tick_params(labelsize=9.2)
    ax.set_title(title, fontsize=11.0, fontweight="bold", loc="left")
    ax.grid(True, linestyle=":", lw=0.5, alpha=0.55)


def _load_native_capitulum_cutout(cat: str, lm3_conn: Optional[sqlite3.Connection], out_dir: Path) -> Optional[np.ndarray]:
    """Load a padded native-resolution `Flower_ONE` capitulum cutout from the raw herbarium scan."""
    import cv2 as _cv2
    if lm3_conn is None or not cat:
        return None
    row_s = lm3_conn.execute("SELECT specimen_id, work_scale FROM specimen WHERE image_stem = ? LIMIT 1;", (cat,)).fetchone()
    if row_s is None:
        return None
    sid, ws = int(row_s[0]), float(row_s[1] or 1.0)
    ws = ws if (np.isfinite(ws) and ws > 0.0) else 1.0
    det = lm3_conn.execute("SELECT x1, y1, x2, y2 FROM plant_detection WHERE specimen_id = ? AND suppressed = 0 AND cls_name = 'Flower_ONE' ORDER BY conf DESC, (x2 - x1) * (y2 - y1) DESC LIMIT 1;", (sid,)).fetchone()
    if det is None:
        return None
    x1, y1, x2, y2 = (int(round(float(v) / ws)) for v in det)
    bases = (PROJECT_ROOT / "data" / "raw_vouchers", out_dir.parents[1] / "data" / "raw_vouchers" if len(out_dir.parents) >= 2 else PROJECT_ROOT / "data" / "raw_vouchers")
    for base in bases:
        for ext in (".webp", ".jpg", ".jpeg", ".png"):
            cand = base / f"{cat}{ext}"
            if cand.is_file():
                bgr = _cv2.imread(str(cand), _cv2.IMREAD_COLOR)
                if bgr is not None and bgr.size > 0:
                    sh, sw = bgr.shape[:2]
                    cx, cy, half = max(0, min(sw - 1, (x1 + x2) // 2)), max(0, min(sh - 1, (y1 + y2) // 2)), max(32, int(round(0.72 * max(x2 - x1, y2 - y1))))
                    crop = bgr[max(0, cy - half) : min(sh, cy + half), max(0, cx - half) : min(sw, cx + half)]
                    if crop.shape[0] >= 24 and crop.shape[1] >= 24:
                        return _cv2.cvtColor(crop, _cv2.COLOR_BGR2RGB)
                break
    return None


def _draw_capitulum_inset_strip(
    fig: Any, gs_cell: Any, repro_df: pd.DataFrame, out_dir: Path, is_focal: bool, groups: Optional[List[str]] = None
) -> None:
    """Render 3 zoomed native-resolution capitulum cutouts ordered by involucre height (P10, P50, P90)."""
    sub_gs = gs_cell.subgridspec(1, 3, wspace=0.06)
    if "involucre_height_mm" not in repro_df.columns:
        return
    cand = repro_df.assign(
        _ih=pd.to_numeric(repro_df["involucre_height_mm"], errors="coerce"),
        _iw=pd.to_numeric(repro_df["involucre_width_mm"], errors="coerce") if "involucre_width_mm" in repro_df.columns else np.nan,
    ).dropna(subset=["_ih"])
    if "_grp" in cand.columns:
        cand = cand[cand["_grp"].notna() & (cand["_grp"].astype(str).str.strip() != "")]
        if groups:
            in_g = cand[cand["_grp"].isin(groups)]
            if len(in_g) >= 3:
                cand = in_g
    if len(cand) < 3:
        return
    lm3_p = _locate_lm3_sqlite_db(out_dir)
    lm3_conn = None
    if lm3_p is not None:
        try:
            lm3_conn = open_sqlite_readonly(lm3_p, timeout=3.0)
        except Exception:
            lm3_conn = None
    try:
        qs = np.nanpercentile(cand["_ih"], [10, 50, 90])
        tags = ["P10 (Compact Involucre)", "P50 (Median Involucre)", "P90 (Large Involucre)"]
        used_cats: set[str] = set()
        used_grps: set[str] = set()
        for idx, (qv, tag) in enumerate(zip(qs, tags)):
            ax = fig.add_subplot(sub_gs[0, idx])
            ax.set(xticks=[], yticks=[])
            avail = cand[~cand["cat_clean"].isin(used_cats)].copy()
            if len(avail) == 0:
                ax.axis("off")
                continue
            avail["_dist"] = np.abs(avail["_ih"].to_numpy(dtype=float) - float(qv))
            if "_grp" in avail.columns and len(set(avail["_grp"].dropna()) - used_grps) >= 1:
                avail["_dup_g"] = avail["_grp"].isin(used_grps).astype(int)
                avail = avail.sort_values(["_dup_g", "_dist"], ascending=[True, True])
            else:
                avail = avail.sort_values("_dist", ascending=True)
            chosen_row, cut_rgb = None, None
            for _, r_try in avail.head(12).iterrows():
                c_try = str(r_try.get("cat_clean", "")).strip()
                im_try = _load_native_capitulum_cutout(c_try, lm3_conn, out_dir)
                if im_try is not None:
                    chosen_row, cut_rgb = r_try, im_try
                    break
            if chosen_row is None:
                chosen_row = avail.iloc[0]
            used_cats.add(str(chosen_row.get("cat_clean", "")).strip())
            if "_grp" in chosen_row.index and pd.notna(chosen_row["_grp"]):
                used_grps.add(str(chosen_row["_grp"]))
            sp_s = _fmt_grp_lbl(str(chosen_row.get("_grp", "")), is_focal)
            ih_v = float(chosen_row["_ih"])
            iw_v = float(chosen_row["_iw"]) if pd.notna(chosen_row["_iw"]) else np.nan
            stat_s = f"H={ih_v:.1f}mm, W={iw_v:.1f}mm" if np.isfinite(iw_v) else f"H={ih_v:.1f}mm"
            if cut_rgb is not None:
                ax.imshow(cut_rgb)
                if np.isfinite(ih_v) and ih_v > 0.5:
                    frac_2mm = min(0.55, max(0.14, 2.0 / (1.44 * ih_v)))
                    ax.plot([0.92 - frac_2mm, 0.92], [0.09, 0.09], transform=ax.transAxes, color="white", lw=3.0, zorder=5)
                    ax.plot([0.92 - frac_2mm, 0.92], [0.09, 0.09], transform=ax.transAxes, color="#111827", lw=1.4, zorder=6)
                    ax.text(0.92 - 0.5 * frac_2mm, 0.13, "2 mm", transform=ax.transAxes, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#111827", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.84), zorder=7)
                ax.set_title(f"{tag}\n{sp_s} ({stat_s})", fontsize=8.0, pad=2.5)
            else:
                ax.set_facecolor("#f8fafc")
                ax.text(0.5, 0.5, f"{tag}\n{sp_s}\n({stat_s})", ha="center", va="center", fontsize=8.2, color="#64748B", transform=ax.transAxes)
    finally:
        if lm3_conn is not None:
            lm3_conn.close()


def render_plate02c_multiorgan_anatomy(
    ctx: Dict[str, Any], repro_df: Optional[pd.DataFrame], out_dir: Path, save_fig_fn: Optional[Any] = None,
) -> Path:
    """Render Plate 02C (`fig02c_multiorgan_diagnostic_anatomy.png`) at 300 DPI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()
    leaf_df, plant_df, repro_h = _hydrate_tier2_tables_ro(ctx["df"], repro_df, out_dir)
    grp_s, groups, style_map, is_focal = _resolve_grouping_02c(leaf_df, ctx.get("vouchers_df"), ctx["active_taxa"])
    leaf_df = leaf_df.assign(_grp=grp_s)
    cat_to_grp = dict(zip(leaf_df["cat_clean"], leaf_df["_grp"]))
    if len(plant_df) > 0:
        plant_df = plant_df.assign(_grp=plant_df["cat_clean"].map(cat_to_grp))
    if len(repro_h) > 0:
        if "cat_clean" not in repro_h.columns and "catalogNumber" in repro_h.columns:
            repro_h["cat_clean"] = repro_h["catalogNumber"].astype(str).str.strip()
        repro_h = repro_h.assign(_grp=repro_h["cat_clean"].map(cat_to_grp))

    has_cap_strip = (
        len(repro_h) > 0
        and "involucre_height_mm" in repro_h.columns
        and pd.to_numeric(repro_h["involucre_height_mm"], errors="coerce").notna().sum() >= 3
    )
    extra_h = max(0.0, 0.18 * max(0, len(groups) - 10))
    fig = plt.figure(figsize=(14.4, 12.2 + extra_h), dpi=300, layout="constrained")
    gs = GridSpec(3, 2, figure=fig, height_ratios=[1.25, 0.16, 1.05])

    # Panel A: Involucre Cup Architecture (Principal Phyllary Length vs. Involucre Width) + native head cutouts
    if has_cap_strip:
        gs_a = gs[0, 0].subgridspec(2, 1, height_ratios=[3.3, 1.05], hspace=0.18)
        ax_a = fig.add_subplot(gs_a[0, 0])
        _draw_2d_iqr_centroids_py(
            ax_a, repro_h, "_grp", "involucre_height_mm", "involucre_width_mm",
            groups, style_map, is_focal,
            "A. Involucre Cup Dimensions (Medians ± IQR)",
            "Principal Phyllary Length / Involucre Height (mm)", "Involucre Width (mm)",
        )
        _draw_capitulum_inset_strip(fig, gs_a[1, 0], repro_h, out_dir, is_focal, groups=groups)
    else:
        _draw_2d_iqr_centroids_py(
            fig.add_subplot(gs[0, 0]), repro_h, "_grp", "involucre_height_mm", "involucre_width_mm",
            groups, style_map, is_focal,
            "A. Involucre Cup Dimensions (Medians ± IQR)",
            "Principal Phyllary Length / Involucre Height (mm)", "Involucre Width (mm)",
        )

    # Panel B: Underground Habit (Root Spread AR vs. Stolon Bridge Score)
    _draw_2d_iqr_centroids_py(
        fig.add_subplot(gs[0, 1]), plant_df if len(plant_df) > 0 else leaf_df, "_grp",
        "root_spread_ar", "stolon_bridge_score", groups, style_map, is_focal,
        "B. Underground Habit & Clonality (Medians ± IQR)",
        "Root Spread Aspect Ratio (Width / Depth)", "Stolon Bridge Score",
    )

    # Shared Legend Strip Centered Directly Between Row 1 (A | B) and Row 2 (C1/C2 | D)
    from matplotlib.lines import Line2D
    ax_leg = fig.add_subplot(gs[1, :])
    ax_leg.axis("off")
    leg_h = [Line2D([0], [0], marker=style_map.get(g, ("#0072B2", "o"))[1], color=style_map.get(g, ("#0072B2", "o"))[0],
                    lw=2.6, markerfacecolor="white", markeredgewidth=1.1, markersize=5.8, label=_fmt_grp_lbl(g, is_focal))
             for g in groups]
    leg_h += [
        Line2D([0], [0], marker="o", color="#94A3B8", lw=1.2, markerfacecolor="white", markeredgecolor="#111827", markersize=5.4, label="Dot=Median | Bar=IQR | Whisker=10-90%"),
    ]
    ax_leg.legend(handles=leg_h, loc="center", ncol=min(6, max(3, int(np.ceil(len(leg_h) / 3.0)))),
                  fontsize=8.6, frameon=True, facecolor="#FAFAF8", edgecolor="#CBD5E1", title="Taxon / Group & Interval Key (Shared Across Panels A, B, C & D)", title_fontsize=9.2)

    # Panel C: Plant Stature & Petiole Architecture (Geodesic Plant Height + Native LM3 Petiole Length)
    bas_leaf_df = leaf_df[leaf_df["zone_clean"] == "basal"] if ("zone_clean" in leaf_df.columns and (leaf_df["zone_clean"] == "basal").any()) else leaf_df
    gs_c = gs[2, 0].subgridspec(1, 2, wspace=0.10)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    has_pht = len(plant_df) > 0 and "plant_height_cm" in plant_df.columns and pd.to_numeric(plant_df["plant_height_cm"], errors="coerce").notna().sum() >= 3
    if has_pht:
        ord_c = _draw_1d_intervals_py(ax_c1, plant_df, "_grp", "plant_height_cm", groups, style_map, is_focal, "C1. Geodesic Plant Height", "Height (cm)")
        pet_src = plant_df if ("petiole_length_mm" in plant_df.columns and pd.to_numeric(plant_df["petiole_length_mm"], errors="coerce").notna().sum() >= 3) else bas_leaf_df
        _draw_1d_intervals_py(
            fig.add_subplot(gs_c[0, 1], sharey=ax_c1), pet_src, "_grp", "petiole_length_mm", groups, style_map, is_focal,
            "C2. Basal Petiole Length", "Petiole (mm)", fixed_order=(ord_c if ord_c else None), hide_yticklabels=bool(ord_c),
        )
    else:
        ord_c = _draw_1d_intervals_py(ax_c1, repro_h, "_grp", "involucre_height_mm", groups, style_map, is_focal, "C1. Involucre Height", "Height (mm)")
        _draw_1d_intervals_py(
            fig.add_subplot(gs_c[0, 1], sharey=ax_c1), repro_h, "_grp", "corymb_peduncle_spacing_mm", groups, style_map, is_focal,
            "C2. Corymb Spacing", "Peduncle Spacing (mm)", fixed_order=(ord_c if ord_c else None), hide_yticklabels=bool(ord_c),
        )

    # Panel D: Margin & Dissection Architecture (Sinus Indentation vs. Mean Lateral Lobe Count)
    _draw_2d_iqr_centroids_py(
        fig.add_subplot(gs[2, 1]), bas_leaf_df, "_grp",
        "sinus_indentation_ratio", "lateral_lobe_count", groups, style_map, is_focal,
        "D. Leaf Margin & Sinus Dissection (Mean Lobes vs. Median Sinus)",
        "Sinus Indentation Ratio (0=Entire, 1=Deeply Pinnatifid)", "Mean Lateral Lobe Count (with IQR)",
        use_mean_y=True,
    )

    scope_tag = f"Focal Intraspecific ({ctx['active_taxa'][0]})" if is_focal and ctx["active_taxa"] else f"N = {len(groups)} Taxa"
    fig.suptitle(f"Step 02: Multi-Organ Diagnostic Botanical Anatomy ({scope_tag})", fontsize=13.0, fontweight="bold")
    out_png = saver(fig, out_dir / "fig02c_multiorgan_diagnostic_anatomy", dpi=300)
    plt.close(fig)
    return out_png[1] if isinstance(out_png, tuple) else Path(out_png)


__all__ = ["render_plate02c_multiorgan_anatomy"]
