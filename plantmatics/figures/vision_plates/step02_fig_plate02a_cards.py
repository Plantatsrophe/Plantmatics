#!/usr/bin/env python3
"""
Card-level rendering, guillotine-clip/tape eviction, scale-bar layout, and
bottom landmark legend helpers for Plate 02A (`fig02a_lm3_organ_and_ect_exemplars.png`).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional, Set, Tuple

import cv2
import numpy as np
import pandas as pd

from plantmatics.figures.vision_plates.step02_fig_style_assets import _load_mask_or_contour_u8, _parse_bool_val

_ORIG_LOAD_MASK = _load_mask_or_contour_u8
CARD_SIZE_PX = 320
CARD_LEAF_FRAC = 0.72


def has_guillotine_clip(mask_u8: Optional[np.ndarray]) -> bool:
    """Detect straight-cut truncated blade apices/bases (long flat chord across top/bottom 25% of blade)."""
    if mask_u8 is None or int(np.count_nonzero(mask_u8)) < 80:
        return False
    cnts, _ = cv2.findContours((mask_u8 > 0).astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return False
    cnt = max(cnts, key=cv2.contourArea)
    _, y0, bw, bh = cv2.boundingRect(cnt)
    if bw < 12 or bh < 12:
        return False
    approx = cv2.approxPolyDP(cnt, 0.008 * cv2.arcLength(cnt, True), True).reshape(-1, 2)
    if len(approx) < 3:
        return False
    for i in range(len(approx)):
        p1, p2 = approx[i], approx[(i + 1) % len(approx)]
        dx, dy = abs(float(p2[0] - p1[0])), abs(float(p2[1] - p1[1]))
        seg_len = float(np.hypot(dx, dy))
        y_mid = 0.5 * (float(p1[1]) + float(p2[1]))
        in_pole = (y_mid <= y0 + 0.25 * bh) or (y_mid >= y0 + 0.78 * bh)
        if in_pole and seg_len >= 0.48 * bw and dx >= 0.55 * seg_len:
            return True
    return False


def evict_taped_or_clipped_exemplar(
    cand_row: Optional[pd.Series], pool_df: pd.DataFrame, out_dir: Path, load_mask_fn: Any, used_indices: Set[Any],
) -> Optional[pd.Series]:
    """Skip exemplars with >4% mounting-tape bleed or straight-cut clipped poles when a cleaner neighbor exists."""
    if cand_row is None:
        return None
    if cand_row.name in used_indices:
        avail0 = pool_df.loc[~pool_df.index.isin(used_indices)]
        if len(avail0) == 0:
            return None
        cand_row = avail0.iloc[0]
    if len(pool_df) <= 1 or load_mask_fn is not _ORIG_LOAD_MASK:
        return cand_row
    from plantmatics.vision.lm3.lm3_compat import measure_lm3_white_peak_and_roughness

    def _is_clean(r_chk: pd.Series) -> bool:
        m, rgb = load_mask_fn(r_chk, out_dir, want_rgb=True)
        if m is None or has_guillotine_clip(m):
            return False
        return rgb is None or measure_lm3_white_peak_and_roughness(m, rgb)["white_excl_frac"] <= 0.04

    if _is_clean(cand_row):
        return cand_row
    ar_t = float(cand_row.get("ar_clean") or 2.0)
    avail = pool_df.loc[~pool_df.index.isin(used_indices | {cand_row.name})]
    alts = avail.assign(_d=(avail["ar_clean"].fillna(ar_t) - ar_t).abs()).sort_values("_d").head(8)
    for _, r_a in alts.iterrows():
        if _is_clean(r_a):
            return r_a
    return cand_row


def build_leaf_tile_entry(
    row_sel: Optional[pd.Series], col_hex: str, out_dir: Path, load_mask_fn: Any, render_sil_fn: Any,
    tile_cache: Dict[Any, Tuple[Optional[np.ndarray], Optional[np.ndarray]]], empty_label: str,
) -> Tuple[Optional[np.ndarray], str, str, str, Optional[Tuple[int, float]], bool]:
    """Render one RGB organ cutout tile plus scale-bar and type metadata."""
    if row_sel is None:
        return None, empty_label, "", "#64748b", None, False
    cat_lbl = str(row_sel.get("cat_clean", row_sel.get("catalogNumber", "")))
    lid_lbl = int(float(row_sel.get("leaf_id", 1))) if pd.notna(row_sel.get("leaf_id", 1)) else 1
    if row_sel.name in tile_cache:
        mask_u8, rgb_patch = tile_cache[row_sel.name]
    else:
        mask_u8, rgb_patch = load_mask_fn(row_sel, out_dir, want_rgb=True) if load_mask_fn is _ORIG_LOAD_MASK else load_mask_fn(row_sel, out_dir)
        tile_cache[row_sel.name] = (mask_u8, rgb_patch)
    if mask_u8 is None or int(np.count_nonzero(mask_u8)) == 0:
        return None, f"{cat_lbl}\n(mask unavailable)", f"{cat_lbl} (L{lid_lbl})", "#475569", None, False
    ar_v, sol_v = pd.to_numeric(row_sel.get("ar_clean", np.nan), errors="coerce"), pd.to_numeric(row_sel.get("solidity_clean", np.nan), errors="coerce")
    stat_s = f"L/W={float(ar_v):.2f}, Sol={float(sol_v):.2f}" if (pd.notna(ar_v) and pd.notna(sol_v)) else f"L{lid_lbl}"
    sub_s = f"{cat_lbl}\n({stat_s})"
    px_mm = pd.to_numeric(row_sel.get("pixels_per_mm", np.nan), errors="coerce")
    is_cal = _parse_bool_val(row_sel.get("is_calibrated_mm", False)) and str(row_sel.get("scale_source", "")).strip().lower() not in {"mp_estimated", "predicted_from_megapixels", "uncalibrated", "tick_lattice_unboxed"}
    is_type_row = _parse_bool_val(row_sel.get("is_type_specimen", False)) or (str(row_sel.get("type_status", "")).strip().lower() not in {"", "none", "nan", "na", "not a type"})
    scale_spec: Optional[Tuple[int, float]] = None
    if is_cal and pd.notna(px_mm) and float(px_mm) > 0:
        card_sc = float(int(CARD_SIZE_PX * CARD_LEAF_FRAC)) / float(max(mask_u8.shape[0], mask_u8.shape[1], 1))
        for b_mm in (20, 10, 5, 2):
            b_px = float(b_mm) * float(px_mm) * card_sc
            if 18.0 <= b_px <= 160.0:
                scale_spec = (b_mm, b_px / float(CARD_SIZE_PX))
                break
    try:
        leaf_card = render_sil_fn(mask_u8, rgb_patch, accent_hex=col_hex, pixels_per_mm=float(px_mm) if pd.notna(px_mm) else None, is_calibrated=is_cal, card_size=CARD_SIZE_PX, prefer_rgb=True, is_type=is_type_row, draw_text_badges=False)
    except TypeError:
        leaf_card = render_sil_fn(mask_u8, rgb_patch, accent_hex=col_hex, pixels_per_mm=float(px_mm) if pd.notna(px_mm) else None, is_calibrated=is_cal, card_size=CARD_SIZE_PX, prefer_rgb=True)
    return leaf_card, "", sub_s, "#1e293b", scale_spec, is_type_row


def draw_tile_ax(ax: Any, entry: Tuple[Optional[np.ndarray], str, str, str, Optional[Tuple[int, float]], bool], col_banner: str, small_font: bool) -> None:
    """Render one formatted exemplar tile, zero-overlap bottom scale bar, and crisp banner/caption."""
    card_rgb, empty_msg, sub_s, title_col, scale_spec, is_t = entry
    ax.set_xticks([]); ax.set_yticks([])
    for sp_edge in ax.spines.values():
        sp_edge.set_edgecolor("#cbd5e1" if card_rgb is not None else "#e2e8f0")
        sp_edge.set_linewidth(0.85)
        if card_rgb is None:
            sp_edge.set_linestyle("--")
    if card_rgb is not None:
        ax.imshow(card_rgb)
        if scale_spec is not None:
            b_mm, frac_w = scale_spec
            x1_f, x0_f, y_f = 0.94, max(0.08, 0.94 - frac_w), 0.055
            ax.plot([x0_f, x1_f], [y_f, y_f], transform=ax.transAxes, color="white", lw=3.2, solid_capstyle="butt", zorder=5)
            ax.plot([x0_f, x1_f], [y_f, y_f], transform=ax.transAxes, color="#0f172a", lw=1.6, solid_capstyle="butt", zorder=6)
            ax.text(0.5 * (x0_f + x1_f), y_f + 0.026, f"{b_mm} mm", transform=ax.transAxes, ha="center", va="bottom", fontsize=7.6 if small_font else 8.4, fontweight="bold", color="#0f172a", zorder=7)
        if is_t:
            ax.text(0.05, 0.95, "TYPE", transform=ax.transAxes, ha="left", va="top", fontsize=7.2 if small_font else 8.0, fontweight="bold", color="white", bbox=dict(boxstyle="round,pad=0.16", fc="#332288", ec="white", lw=0.6), zorder=7)
    else:
        ax.set_facecolor("#f8fafc")
        ax.text(0.5, 0.5, empty_msg, ha="center", va="center", fontsize=8.0 if small_font else 8.8, color="#64748b", style="italic", transform=ax.transAxes)
    if col_banner:
        pad_pt = (29 if small_font else 33) if sub_s else 7
        ax.set_title(col_banner, fontsize=8.8 if small_font else 9.8, fontweight="bold", color="#0f172a", pad=pad_pt)
        if sub_s:
            ax.text(0.5, 1.02, sub_s, transform=ax.transAxes, ha="center", va="bottom", fontsize=7.4 if small_font else 8.3, color=title_col)
    elif sub_s:
        ax.set_title(sub_s, fontsize=7.5 if small_font else 8.4, fontweight="normal", color=title_col, pad=3.0)


def draw_bottom_landmark_legend(fig: Any, footnote_txt: str = "", include_row_glyph_note: bool = True) -> None:
    """Draw a compact bottom legend strip explaining neutral base/apex landmarks and fixed species styling."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    key_lbl = "Contour & Row Glyph = Fixed Species Key" if include_row_glyph_note else "Contour Color = Fixed Species Key"
    handles = [
        Line2D([0], [0], marker="o", color="none", mfc="#0f172a", mec="white", mew=1.0, ms=7.2, label="Base (p_base)"),
        Line2D([0], [0], marker="o", color="none", mfc="white", mec="#0f172a", mew=1.6, ms=6.8, label="Apex (p_apex)"),
        Line2D([0], [0], color="#64748b", ls="--", lw=1.3, label="Principal Axis"),
        Patch(facecolor="#332288", edgecolor="#332288", label="TYPE = Nomenclatural Type"),
        Line2D([0], [0], color="#475569", lw=2.0, label=key_lbl),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.022 if footnote_txt else 0.010), ncol=5, fontsize=8.4, frameon=True, facecolor="#f8fafc", edgecolor="#e2e8f0", handlelength=1.4, columnspacing=1.15)
    if footnote_txt:
        fig.text(0.5, 0.004, footnote_txt, ha="center", va="bottom", fontsize=8.4, color="#475569", style="italic")


__all__ = [
    "CARD_LEAF_FRAC", "CARD_SIZE_PX", "build_leaf_tile_entry", "draw_bottom_landmark_legend",
    "draw_tile_ax", "evict_taped_or_clipped_exemplar", "has_guillotine_clip",
]
