#!/usr/bin/env python3
"""
Tier-2 SQLite hydration (including NaN-column backfill), regional/species label
formatting, fixed CVD-safe palette resolution, and tape-screened native
capitulum cutout helpers for Plate 02C (`fig02c_multiorgan_diagnostic_anatomy.png`).
"""

from __future__ import annotations

import logging
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from plantmatics.core.runtime.io_utils import open_sqlite_readonly
from plantmatics.figures.shared.taxon_palette_py import get_fixed_taxon_palette_py
from plantmatics.figures.vision_plates.step02_fig_style_assets import format_icn_taxon_mathtext

logger = logging.getLogger("SegmentAndExtract")

PROJECT_ROOT = Path(__file__).resolve().parents[3]

MARGIN_COLS: Tuple[str, ...] = ("sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm")
PLANT_COLS: Tuple[str, ...] = ("root_spread_ar", "stolon_bridge_score", "plant_height_cm", "petiole_length_mm")
REPRO_COLS: Tuple[str, ...] = ("involucre_height_mm", "involucre_width_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "phyllary_tip_melanism_l")

_REGION_CVD_8: Tuple[Tuple[str, str], ...] = (
    ("#0072B2", "o"), ("#D55E00", "^"), ("#009E73", "D"), ("#CC79A7", "s"),
    ("#E69F00", "v"), ("#56B4E9", "o"), ("#332288", "^"), ("#882255", "D"),
)
_SHORT_REGION_SUBS: Tuple[Tuple[str, str], ...] = (
    ("Middle Atlantic Coastal Plain", "Mid. Atl. Coastal"),
    ("Mississippi Alluvial Plain", "Miss. Alluvial Plain"),
    ("East Central Texas Plains", "E. Cent. Texas Plains"),
    ("Western Gulf Coastal Plain", "W. Gulf Coastal Plain"),
    ("Southern Coastal Plain", "S. Coastal Plain"),
    ("Southeastern Plains", "SE Plains"),
    ("South Central Plains", "S. Cent. Plains"),
    ("Western Allegheny Plateau", "W. Allegheny Plateau"),
    ("Northern Lakes and Forests", "N. Lakes & Forests"),
    ("Central Appalachians", "Cent. Appalachians"),
    ("Ouachita Mountains", "Ouachita Mtns."),
)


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


def _col_coverage(frame: pd.DataFrame, col: str) -> float:
    if frame is None or len(frame) == 0 or col not in frame.columns:
        return 0.0
    return float(pd.to_numeric(frame[col], errors="coerce").notna().mean())


def hydrate_tier2_tables_ro(
    df: pd.DataFrame, repro_df: Optional[pd.DataFrame], out_dir: Path
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Hydrate missing OR NaN-sparse Tier-2 leaf, plant, and reproductive columns from SQLite (read-only)."""
    work_leaf = df.copy()
    work_repro = repro_df.copy() if (repro_df is not None and len(repro_df) > 0) else pd.DataFrame()
    work_plant = pd.DataFrame()
    cats = sorted(set(work_leaf["cat_clean"].dropna().astype(str)) - {"", "nan", "None"})
    if not cats:
        return work_leaf, work_plant, work_repro

    need_leaf = any(_col_coverage(work_leaf, c) < 0.85 for c in MARGIN_COLS)
    need_repro = len(work_repro) == 0 or any(_col_coverage(work_repro, c) < 0.50 for c in REPRO_COLS)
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
            want = [c for c in MARGIN_COLS if c in l_cols and _col_coverage(work_leaf, c) < 0.85]
            if want:
                q_cols = ", ".join(["catalogNumber", "leaf_id", *want])
                el_df = pd.read_sql_query(f"SELECT {q_cols} FROM extracted_leaves;", conn)
                el_df["cat_clean"] = el_df["catalogNumber"].astype(str).str.strip()
                el_df = el_df[el_df["cat_clean"].isin(cat_set)].copy()
                if len(el_df) > 0:
                    if "leaf_id" in work_leaf.columns:
                        work_leaf["_lid_i"] = pd.to_numeric(work_leaf["leaf_id"], errors="coerce").fillna(1).astype(int)
                        el_df["_lid_i"] = pd.to_numeric(el_df["leaf_id"], errors="coerce").fillna(1).astype(int)
                        ded = el_df.drop_duplicates(["cat_clean", "_lid_i"])[["cat_clean", "_lid_i", *want]].rename(columns={c: f"{c}__db" for c in want})
                        work_leaf = work_leaf.merge(ded, on=["cat_clean", "_lid_i"], how="left")
                    else:
                        grp_el = el_df.groupby("cat_clean", as_index=False)[want].median(numeric_only=True).rename(columns={c: f"{c}__db" for c in want})
                        work_leaf = work_leaf.merge(grp_el, on="cat_clean", how="left")
                    for c in want:
                        db_v = pd.to_numeric(work_leaf.pop(f"{c}__db"), errors="coerce")
                        if c in work_leaf.columns:
                            work_leaf[c] = pd.to_numeric(work_leaf[c], errors="coerce").combine_first(db_v)
                        else:
                            work_leaf[c] = db_v
        if "plant_individuals" in tbls:
            p_cols = {r[1] for r in conn.execute("PRAGMA table_info(plant_individuals);").fetchall()}
            pwant = [c for c in PLANT_COLS if c in p_cols]
            if pwant:
                p_df = pd.read_sql_query(f"SELECT catalogNumber, {', '.join(pwant)} FROM plant_individuals;", conn)
                p_df["cat_clean"] = p_df["catalogNumber"].astype(str).str.strip()
                work_plant = p_df[p_df["cat_clean"].isin(cat_set)].copy()
        if need_repro and "voucher_reproductive_phenology" in tbls:
            r_cols = {r[1] for r in conn.execute("PRAGMA table_info(voucher_reproductive_phenology);").fetchall()}
            rwant = [c for c in REPRO_COLS if c in r_cols]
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


def resolve_grouping_02c(
    df: pd.DataFrame, vouchers_df: Optional[pd.DataFrame], active_taxa: List[str]
) -> Tuple[pd.Series, List[str], Dict[str, Tuple[str, str]], bool]:
    """Use locked monograph species styles for multi-species runs and CVD-safe ecoregions for focal runs."""
    clean_taxa = [t for t in active_taxa if str(t).strip().lower() not in {"packera sp", "packera sp.", "unknown", "unassigned_packera"}]
    if len(clean_taxa) >= 2:
        return df["species_clean"], clean_taxa, get_fixed_taxon_palette_py(clean_taxa), False
    grp_s = df["species_clean"].copy()
    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        vs = vouchers_df.drop_duplicates("catalogNumber").copy()
        vs["cat_clean"] = vs["catalogNumber"].astype(str).str.strip()
        for cand_col in ("regional_group", "stateProvince"):
            if cand_col in vs.columns:
                mapped = df["cat_clean"].map(dict(zip(vs["cat_clean"], vs[cand_col].fillna("").astype(str).str.strip())))
                valid = mapped[~mapped.str.lower().isin({"", "nan", "none", "na", "unknown"})]
                vc = valid.value_counts()
                top_g = [g for g in vc.head(8).index if int(vc[g]) >= 5]
                if len(top_g) >= 2:
                    grp_s = mapped.where(mapped.isin(top_g), "Other_Regions")
                    groups = sorted(g for g in grp_s.unique() if g != "Other_Regions")
                    reg_map = {g: _REGION_CVD_8[i % len(_REGION_CVD_8)] for i, g in enumerate(groups)}
                    return grp_s, groups, reg_map, True
    return grp_s, active_taxa, get_fixed_taxon_palette_py(active_taxa), True


def fmt_grp_lbl(g: str, is_focal: bool, abbr: bool = True, compact: bool = False) -> str:
    """Format taxon or EPA ecoregion label cleanly without mid-word clipping."""
    s = str(g).replace("_", " ").strip()
    if not is_focal and s.startswith("Packera "):
        return format_icn_taxon_mathtext(s, abbreviate_genus=abbr)
    if compact:
        for full_nm, short_nm in _SHORT_REGION_SUBS:
            if s.lower() == full_nm.lower():
                return short_nm
    return s


def _is_taped_or_blank_capitulum(rgb: np.ndarray) -> bool:
    """Reject Flower_ONE crops obscured by bright mounting tape or washed-out paper strips."""
    import cv2 as _cv2

    if rgb is None or rgb.size == 0:
        return True
    hsv = _cv2.cvtColor(rgb, _cv2.COLOR_RGB2HSV)
    paper_m = (hsv[:, :, 2] >= 212) & (hsv[:, :, 1] <= 38)
    if float(paper_m.mean()) > 0.62:
        return True
    h, w = rgb.shape[:2]
    center = paper_m[h // 4 : (3 * h) // 4, w // 4 : (3 * w) // 4]
    if center.size > 0 and float(center.mean()) > 0.50:
        return True
    # Detect straight full-span paper/tape bands cutting across the middle of the crop
    mid_cols = paper_m[:, w // 5 : (4 * w) // 5].mean(axis=0)
    mid_rows = paper_m[h // 5 : (4 * h) // 5, :].mean(axis=1)
    if (mid_cols.size > 0 and float(mid_cols.max()) > 0.88) or (mid_rows.size > 0 and float(mid_rows.max()) > 0.88):
        return True
    return False


def _load_native_capitulum_cutout(cat: str, lm3_conn: Optional[sqlite3.Connection], out_dir: Path) -> Optional[np.ndarray]:
    """Load an unobstructed native-resolution `Flower_ONE` capitulum cutout from the raw herbarium scan."""
    import cv2 as _cv2

    if lm3_conn is None or not cat:
        return None
    row_s = lm3_conn.execute("SELECT specimen_id, work_scale FROM specimen WHERE image_stem = ? LIMIT 1;", (cat,)).fetchone()
    if row_s is None:
        return None
    sid, ws = int(row_s[0]), float(row_s[1] or 1.0)
    ws = ws if (np.isfinite(ws) and ws > 0.0) else 1.0
    dets = lm3_conn.execute(
        "SELECT x1, y1, x2, y2 FROM plant_detection WHERE specimen_id = ? AND suppressed = 0 AND cls_name = 'Flower_ONE' "
        "ORDER BY conf DESC, (x2 - x1) * (y2 - y1) DESC LIMIT 4;",
        (sid,),
    ).fetchall()
    if not dets:
        return None
    bases = (PROJECT_ROOT / "data" / "raw_vouchers", out_dir.parents[1] / "data" / "raw_vouchers" if len(out_dir.parents) >= 2 else PROJECT_ROOT / "data" / "raw_vouchers")
    bgr = None
    for base in bases:
        for ext in (".webp", ".jpg", ".jpeg", ".png"):
            cand = base / f"{cat}{ext}"
            if cand.is_file():
                bgr = _cv2.imread(str(cand), _cv2.IMREAD_COLOR)
                break
        if bgr is not None:
            break
    if bgr is None or bgr.size == 0:
        return None
    sh, sw = bgr.shape[:2]
    for det in dets:
        x1, y1, x2, y2 = (int(round(float(v) / ws)) for v in det)
        cx, cy = max(0, min(sw - 1, (x1 + x2) // 2)), max(0, min(sh - 1, (y1 + y2) // 2))
        half = max(32, int(round(0.72 * max(x2 - x1, y2 - y1))))
        crop = bgr[max(0, cy - half) : min(sh, cy + half), max(0, cx - half) : min(sw, cx + half)]
        if crop.shape[0] >= 24 and crop.shape[1] >= 24:
            rgb = _cv2.cvtColor(crop, _cv2.COLOR_BGR2RGB)
            if not _is_taped_or_blank_capitulum(rgb):
                return rgb
    return None


def draw_capitulum_inset_strip(
    fig: Any, gs_cell: Any, repro_df: pd.DataFrame, out_dir: Path, is_focal: bool, groups: Optional[List[str]] = None
) -> None:
    """Render 3 zoomed native-resolution capitulum cutouts ordered by involucre height (P10, P50, P90)."""
    sub_gs = gs_cell.subgridspec(1, 3, wspace=0.18)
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
    lm3_conn = open_sqlite_readonly(lm3_p, timeout=3.0) if lm3_p is not None else None
    try:
        qs = np.nanpercentile(cand["_ih"], [10, 50, 90])
        tags = ["P10 (Compact)", "P50 (Median)", "P90 (Large)"]
        used_cats, used_grps = set(), set()
        for idx, (qv, tag) in enumerate(zip(qs, tags)):
            ax = fig.add_subplot(sub_gs[0, idx])
            ax.set(xticks=[], yticks=[])
            for sp in ax.spines.values():
                sp.set_edgecolor("#CBD5E1"); sp.set_linewidth(0.8)
            avail = cand[~cand["cat_clean"].isin(used_cats)].copy()
            if len(avail) == 0:
                ax.axis("off"); continue
            avail["_dist"] = np.abs(avail["_ih"].to_numpy(float) - float(qv))
            if "_grp" in avail.columns and len(set(avail["_grp"].dropna()) - used_grps) >= 1:
                avail["_dup_g"] = avail["_grp"].isin(used_grps).astype(int)
                avail = avail.sort_values(["_dup_g", "_dist"], ascending=[True, True])
            else:
                avail = avail.sort_values("_dist", ascending=True)
            chosen_row, cut_rgb = None, None
            for _, r_try in avail.head(20).iterrows():
                im_try = _load_native_capitulum_cutout(str(r_try.get("cat_clean", "")).strip(), lm3_conn, out_dir)
                if im_try is not None:
                    chosen_row, cut_rgb = r_try, im_try; break
            if chosen_row is None:
                chosen_row = avail.iloc[0]
            used_cats.add(str(chosen_row.get("cat_clean", "")).strip())
            if "_grp" in chosen_row.index and pd.notna(chosen_row["_grp"]):
                used_grps.add(str(chosen_row["_grp"]))
            sp_s = fmt_grp_lbl(str(chosen_row.get("_grp", "")), is_focal, abbr=True, compact=True)
            ih_v = float(chosen_row["_ih"])
            iw_v = float(chosen_row["_iw"]) if pd.notna(chosen_row["_iw"]) else np.nan
            stat_s = f"H={ih_v:.1f}, W={iw_v:.1f} mm" if np.isfinite(iw_v) else f"H={ih_v:.1f} mm"
            if cut_rgb is not None:
                ax.imshow(cut_rgb)
                if np.isfinite(ih_v) and ih_v > 0.5:
                    frac_2mm = min(0.55, max(0.14, 2.0 / (1.44 * ih_v)))
                    ax.plot([0.92 - frac_2mm, 0.92], [0.09, 0.09], transform=ax.transAxes, color="white", lw=3.0, zorder=5)
                    ax.plot([0.92 - frac_2mm, 0.92], [0.09, 0.09], transform=ax.transAxes, color="#0F172A", lw=1.4, zorder=6)
                    ax.text(0.92 - 0.5 * frac_2mm, 0.13, "2 mm", transform=ax.transAxes, ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.86), zorder=7)
                ax.set_title(f"{tag}\n{sp_s}\n({stat_s})", fontsize=7.6, color="#1E293B", pad=2.5)
            else:
                ax.set_facecolor("#F8FAFC")
                ax.text(0.5, 0.5, f"{tag}\n{sp_s}\n({stat_s})", ha="center", va="center", fontsize=7.8, color="#64748B", transform=ax.transAxes)
    finally:
        if lm3_conn is not None:
            lm3_conn.close()


__all__ = [
    "MARGIN_COLS", "PLANT_COLS", "REPRO_COLS", "draw_capitulum_inset_strip",
    "fmt_grp_lbl", "hydrate_tier2_tables_ro", "resolve_grouping_02c",
]
