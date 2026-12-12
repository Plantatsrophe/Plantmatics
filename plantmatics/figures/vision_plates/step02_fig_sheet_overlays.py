#!/usr/bin/env python3
"""
Step 02 whole-sheet LeafMachine3 diagnostic overlay exporter, 2D medoid label
repulsion helper, and hollow-marker Solidity vs. Aspect Ratio zone panel renderer.
"""

from __future__ import annotations

import logging
import os
import re
import sys
import textwrap
import threading
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.figures.vision_plates.step02_fig_parallel_utils import render_sheet_overlay_tasks
from plantmatics.figures.vision_plates.step02_fig_style_assets import (
    _parse_bool_val,
    _resolve_asset_path,
    _resolve_facade_hook,
    _standardize_packera_species_py,
)

logger = logging.getLogger("SegmentAndExtract")

_ORIG_RESOLVE_ASSET_PATH = _resolve_asset_path


def _find_sheet_image_path(cat_id: str, hint_path: Any, out_dir: Path, resolve_fn: Any) -> Optional[Path]:
    """Locate the raw herbarium sheet image from metadata path or standard raw_vouchers extensions."""
    img_p = resolve_fn(hint_path, out_dir)
    if img_p is None:
        for ext in (".webp", ".jpg", ".jpeg", ".png", ".tif"):
            cand = resolve_fn(f"raw_vouchers/{cat_id}{ext}", out_dir)
            if cand is not None:
                img_p = cand
                break
    return img_p if (img_p is not None and img_p.exists()) else None


def _render_single_sheet_overlay_task(task: tuple) -> Optional[Path]:
    cat_id, img_p_str, grp_records, has_bboxes, ph_txt, tier_txt, repro_txt, sp_override, is_type_sheet, sheet_dir_str = task
    bgr = cv2.imread(img_p_str, cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0 or not grp_records:
        return None
    H_orig, W_orig = bgr.shape[:2]
    disp_scale = min(1.0, 1800.0 / float(max(H_orig, W_orig, 1)))
    canvas = (
        cv2.resize(bgr, (max(1, int(round(W_orig * disp_scale))), max(1, int(round(H_orig * disp_scale)))), interpolation=cv2.INTER_AREA)
        if disp_scale < 1.0 else bgr.copy()
    )
    b_cols = ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")
    ramet_boxes: Dict[int, List[Tuple[int, int, int, int]]] = {}
    for lrow in grp_records:
        if not has_bboxes or any(pd.isna(lrow.get(c)) for c in b_cols):
            continue
        x1, y1 = int(round(float(lrow["bbox_x1"]) * disp_scale)), int(round(float(lrow["bbox_y1"]) * disp_scale))
        x2, y2 = int(round(float(lrow["bbox_x2"]) * disp_scale)), int(round(float(lrow["bbox_y2"]) * disp_scale))
        lz = str(lrow.get("leaf_zone", "basal")).strip().lower()
        gates_ok = _parse_bool_val(lrow.get("lm3_gates_pass", True), default=True)
        col_bgr = (110, 110, 110) if not gates_ok else ((178, 114, 0) if lz != "cauline" else (115, 158, 0))
        cv2.rectangle(canvas, (x1, y1), (x2, y2), col_bgr, 2, cv2.LINE_AA)
        pid = int(pd.to_numeric(lrow.get("plant_individual_id", 1), errors="coerce") or 1)
        ramet_boxes.setdefault(pid, []).append((x1, y1, x2, y2))
        lbl_l = f"L{int(lrow.get('leaf_id', 1))}:{lz[:3].upper()}"
        (lw_t, lh_t), _ = cv2.getTextSize(lbl_l, cv2.FONT_HERSHEY_DUPLEX, 0.44, 1)
        tx0 = max(2, min(canvas.shape[1] - lw_t - 8, x1))
        ty0 = max(lh_t + 6, y1 - 4)
        px0, py0, px1, py1 = max(0, tx0 - 3), max(0, ty0 - lh_t - 4), min(canvas.shape[1], tx0 + lw_t + 5), min(canvas.shape[0], ty0 + 3)
        sub_p = canvas[py0:py1, px0:px1]
        if sub_p.size > 0:
            canvas[py0:py1, px0:px1] = cv2.addWeighted(np.full_like(sub_p, 255), 0.85, sub_p, 0.15, 0.0)
            cv2.rectangle(canvas, (px0, py0), (px1, py1), col_bgr, 1, cv2.LINE_AA)
        cv2.putText(canvas, lbl_l, (tx0 + 1, ty0 - 1), cv2.FONT_HERSHEY_DUPLEX, 0.44, col_bgr, 1, cv2.LINE_AA)

    if len(ramet_boxes) >= 2:
        for pid, boxes in sorted(ramet_boxes.items()):
            rx1, ry1 = max(2, min(b[0] for b in boxes) - 10), max(2, min(b[1] for b in boxes) - 24)
            rx2, ry2 = min(canvas.shape[1] - 2, max(b[2] for b in boxes) + 10), min(canvas.shape[0] - 2, max(b[3] for b in boxes) + 10)
            cv2.rectangle(canvas, (rx1, ry1), (rx2, ry2), (0, 94, 213), 2, cv2.LINE_AA)
            tag_txt = f"Ramet #{pid}"
            (tw, th), _ = cv2.getTextSize(tag_txt, cv2.FONT_HERSHEY_DUPLEX, 0.50, 1)
            by_top = max(4, ry1 - th - 10)
            cv2.rectangle(canvas, (rx1, by_top), (rx1 + tw + 12, by_top + th + 8), (0, 94, 213), -1)
            cv2.putText(canvas, tag_txt, (rx1 + 6, by_top + th + 2), cv2.FONT_HERSHEY_DUPLEX, 0.50, (255, 255, 255), 1, cv2.LINE_AA)

    r0 = grp_records[0]
    sp_raw_v = sp_override or r0.get("species_standardized", r0.get("scientificName", ""))
    sp_lbl = _standardize_packera_species_py(sp_raw_v, r0.get("infraspecific_taxon", None)).replace("×", "x")
    px_mm = pd.to_numeric(r0.get("pixels_per_mm", np.nan), errors="coerce")
    sc_src = str(r0.get("scale_source", "tick_lattice_unboxed")).strip()
    is_cal_ok = _parse_bool_val(r0.get("is_calibrated_mm", False)) and pd.notna(px_mm) and float(px_mm) > 0
    sc_low = sc_src.lower()
    sc_clean = "ruler" if "ruler" in sc_low else ("mp-est." if ("mp_" in sc_low or "megapixel" in sc_low) else sc_src.replace("_", " "))
    cal_txt = f"{float(px_mm):.2f} px/mm ({sc_clean})" if is_cal_ok else "uncalibrated (tick_lattice_unboxed)"
    if is_cal_ok:
        bar_mm_s = 50 if (50.0 * float(px_mm) * disp_scale <= 0.42 * canvas.shape[1]) else 20
        bar_px_s = int(round(float(bar_mm_s) * float(px_mm) * disp_scale))
        if 20 <= bar_px_s <= int(0.65 * canvas.shape[1]):
            bx1_s, by_s = canvas.shape[1] - 18, canvas.shape[0] - 18
            bx0_s = bx1_s - bar_px_s
            cv2.rectangle(canvas, (max(0, bx0_s - 8), max(0, by_s - 26)), (min(canvas.shape[1], bx1_s + 8), min(canvas.shape[0], by_s + 8)), (255, 255, 255), -1)
            cv2.rectangle(canvas, (max(0, bx0_s - 8), max(0, by_s - 26)), (min(canvas.shape[1], bx1_s + 8), min(canvas.shape[0], by_s + 8)), (40, 48, 60), 1, cv2.LINE_AA)
            cv2.line(canvas, (bx0_s, by_s), (bx1_s, by_s), (20, 24, 28), 3, cv2.LINE_AA)
            s_lbl = f"{bar_mm_s} mm verified"
            (sw_b, _), _ = cv2.getTextSize(s_lbl, cv2.FONT_HERSHEY_DUPLEX, 0.46, 1)
            cv2.putText(canvas, s_lbl, (max(4, bx0_s + (bar_px_s - sw_b) // 2), by_s - 7), cv2.FONT_HERSHEY_DUPLEX, 0.46, (20, 24, 28), 1, cv2.LINE_AA)

    fscale = min(0.50, max(0.36, canvas.shape[1] / 1820.0))
    (cw_ref, ch_ref), _ = cv2.getTextSize("ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789", cv2.FONT_HERSHEY_DUPLEX, fscale, 1)
    right_pad = 92 if is_type_sheet else 28
    max_chars_1 = max(20, int((canvas.shape[1] - right_pad) / max(6.2, float(cw_ref) / 34.0)))
    max_chars_2 = max(22, int((canvas.shape[1] - 28) / max(6.0, float(cw_ref) / 34.0)))
    tier_clean = tier_txt.replace("_", " ").strip() or "Unscored"
    ph_clean = ph_txt.replace("_", " ").strip().capitalize() if (ph_txt and ph_txt.lower() != "unscored") else "Unscored"
    n_ram = max(1, len(ramet_boxes))
    repro_part = f" | {repro_txt}" if repro_txt else ""
    line1 = f"{cat_id} | {sp_lbl} | Authority: {tier_clean}"
    line2 = f"Leaves: {len(grp_records)} ({n_ram} {'Ramet' if n_ram == 1 else 'Ramets'}){repro_part} | {ph_clean} | Scale: {cal_txt}"
    w1 = textwrap.wrap(line1, width=max_chars_1, break_long_words=False, break_on_hyphens=False) or [line1]
    w2 = textwrap.wrap(line2, width=max_chars_2, break_long_words=False, break_on_hyphens=False) or [line2]
    b_lines = [(ln, fscale, (15, 23, 42)) for ln in w1] + [(ln, fscale * 0.92, (55, 65, 81)) for ln in w2]
    line_step = max(20, int(round(ch_ref * 1.80)) + 5)
    key_h = 22 if canvas.shape[1] >= 420 else 0
    banner_h = 16 + line_step * len(b_lines) + key_h
    banner_2x = np.full((banner_h * 2, canvas.shape[1] * 2, 3), 248, dtype=np.uint8)
    for li, (txt_ln, fs_ln, col_ln) in enumerate(b_lines):
        cv2.putText(banner_2x, txt_ln, (28, 18 + (li + 1) * line_step * 2 - 10), cv2.FONT_HERSHEY_DUPLEX, fs_ln * 2.0, col_ln, 2, cv2.LINE_AA)
    if is_type_sheet and canvas.shape[1] >= 260:
        bx1_t, bx0_t = canvas.shape[1] * 2 - 24, canvas.shape[1] * 2 - 134
        cv2.rectangle(banner_2x, (bx0_t, 14), (bx1_t, 58), (136, 34, 51), -1)
        cv2.putText(banner_2x, "TYPE", (bx0_t + 22, 46), cv2.FONT_HERSHEY_DUPLEX, 0.86, (255, 255, 255), 2, cv2.LINE_AA)
    if key_h > 0:
        ky = banner_h * 2 - 22
        kx = 28
        key_items = [((178, 114, 0), "Basal"), ((115, 158, 0), "Cauline"), ((110, 110, 110), "QC-Fail"), ((0, 94, 213), "Multi-Ramet")]
        for kbgr, klbl in key_items:
            cv2.rectangle(banner_2x, (kx, ky - 14), (kx + 18, ky + 4), kbgr, -1)
            cv2.putText(banner_2x, klbl, (kx + 26, ky + 3), cv2.FONT_HERSHEY_DUPLEX, fscale * 1.70, (51, 65, 85), 2, cv2.LINE_AA)
            (ktw, _), _ = cv2.getTextSize(klbl, cv2.FONT_HERSHEY_DUPLEX, fscale * 1.70, 2)
            kx += 56 + ktw
    banner = cv2.resize(banner_2x, (canvas.shape[1], banner_h), interpolation=cv2.INTER_AREA)
    cv2.line(banner, (0, banner_h - 1), (canvas.shape[1], banner_h - 1), (190, 195, 202), 1)
    sheet_dir = Path(sheet_dir_str)
    out_overlay = sheet_dir / f"{re.sub(r'[^A-Za-z0-9_.-]+', '_', cat_id)}_lm3_sheet_overlay.png"
    tmp_ov = sheet_dir / f".{out_overlay.stem}_{os.getpid()}_{threading.get_ident()}.png"
    cv2.imwrite(str(tmp_ov), np.vstack([banner, canvas]))
    tmp_ov.replace(out_overlay)
    return out_overlay


def export_lm3_sheet_diagnostic_overlays(
    extracted_df: pd.DataFrame,
    repro_df: Optional[pd.DataFrame],
    pheno_df: Optional[pd.DataFrame],
    figures_dir: Union[str, Path],
    vouchers_df: Optional[pd.DataFrame] = None,
    max_sheets: int = 24,
) -> List[Path]:
    """Export capped 300-DPI whole-sheet LeafMachine3 overlays (`lm3_sheet_overlays/*.png`) for priority sheets."""
    resolve_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
    out_dir = Path(figures_dir)
    sheet_dir = out_dir / "lm3_sheet_overlays"
    if extracted_df is None or len(extracted_df) == 0 or "catalogNumber" not in extracted_df.columns or int(max_sheets) <= 0:
        return []

    repro_map: Dict[str, str] = {}
    if repro_df is not None and len(repro_df) > 0 and "catalogNumber" in repro_df.columns:
        cap_col = next((c for c in ("capitulum_count", "capitula_count", "n_capitula") if c in repro_df.columns), None)
        ih_col = next((c for c in ("involucre_height_mm", "involucre_height_med_mm") if c in repro_df.columns), None)
        for cat_r, rg in repro_df.groupby(repro_df["catalogNumber"].astype(str).str.strip(), sort=False):
            if not cat_r:
                continue
            caps = int(pd.to_numeric(rg[cap_col], errors="coerce").fillna(0).sum()) if cap_col else len(rg)
            ih_m = pd.to_numeric(rg[ih_col], errors="coerce").dropna() if ih_col else pd.Series(dtype=float)
            bits = ([f"Capitula: {caps}"] if caps > 0 else []) + ([f"Inv. H {float(ih_m.median()):.1f} mm"] if len(ih_m) > 0 else [])
            if bits:
                repro_map[cat_r] = ", ".join(bits)

    df = extracted_df.copy()
    df["cat_clean"] = df["catalogNumber"].astype(str).str.strip()
    v_map_img, v_map_tier, v_map_type, v_map_sp = {}, {}, {}, {}
    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        v_sub = vouchers_df.copy()
        v_sub["_ck"] = v_sub["catalogNumber"].fillna("").astype(str).str.strip()
        v_sub = v_sub[v_sub["_ck"] != ""].drop_duplicates("_ck")
        if "image_path" in v_sub.columns:
            v_map_img = {k: str(v).strip() for k, v in zip(v_sub["_ck"], v_sub["image_path"]) if pd.notna(v)}
        if "determiner_tier" in v_sub.columns:
            v_map_tier = {k: str(v).strip() for k, v in zip(v_sub["_ck"], v_sub["determiner_tier"]) if pd.notna(v)}
        sp_c = next((c for c in ("species_standardized", "scientificName") if c in v_sub.columns), None)
        if sp_c is not None:
            inf_s = v_sub["infraspecific_taxon"] if "infraspecific_taxon" in v_sub.columns else [None] * len(v_sub)
            v_map_sp = {k: _standardize_packera_species_py(s, inf) for k, s, inf in zip(v_sub["_ck"], v_sub[sp_c], inf_s)}
        t_bool = v_sub["is_type_specimen"].apply(_parse_bool_val) if "is_type_specimen" in v_sub.columns else pd.Series(False, index=v_sub.index)
        if "type_status" in v_sub.columns:
            t_bool |= ~v_sub["type_status"].fillna("").astype(str).str.strip().str.lower().isin({"", "none", "nan", "na", "not a type"})
        v_map_type = dict(zip(v_sub["_ck"], t_bool.astype(bool)))

    pheno_map: Dict[str, str] = {}
    if pheno_df is not None and len(pheno_df) > 0 and "catalogNumber" in pheno_df.columns:
        st_col = next((c for c in ("voucher_phenological_state", "phenological_state", "pheno_state") if c in pheno_df.columns), None)
        if st_col is not None:
            pheno_map = dict(zip(pheno_df["catalogNumber"].fillna("").astype(str).str.strip(), pheno_df[st_col].fillna("").astype(str).str.strip()))

    # Score candidate sheets in memory first; resolve `_find_sheet_image_path` lazily after priority sorting
    grouped_by_cat: Dict[str, pd.DataFrame] = {}
    is_type_by_cat: Dict[str, bool] = {}
    candidates: List[Tuple[int, str]] = []
    for cat_id, grp in df.groupby("cat_clean", sort=False):
        if not cat_id:
            continue
        grouped_by_cat[cat_id] = grp
        is_t = v_map_type.get(cat_id, False) or any(_parse_bool_val(x) for x in grp.get("is_type_specimen", pd.Series(dtype=object)))
        is_type_by_cat[cat_id] = bool(is_t)
        pids = {int(x) for x in pd.to_numeric(grp.get("plant_individual_id", pd.Series([1])), errors="coerce").dropna() if int(x) > 0}
        zones = {str(z).strip().lower() for z in grp.get("leaf_zone", pd.Series(dtype=object)).dropna()}
        is_cal = any(_parse_bool_val(x) for x in grp.get("is_calibrated_mm", pd.Series(dtype=object)))
        prio = (100 if is_t else 0) + (50 if len(pids) >= 2 else 0) + (25 if {"basal", "cauline"}.issubset(zones) else 0) + (10 if is_cal else 0) + min(len(grp), 9)
        candidates.append((prio, cat_id))

    if not candidates:
        return []
    candidates.sort(key=lambda item: (-item[0], item[1]))
    has_bboxes = all(c in df.columns for c in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2"))
    tasks: list = []
    for _, cat_id in candidates:
        grp = grouped_by_cat[cat_id]
        img_p = _find_sheet_image_path(cat_id, v_map_img.get(cat_id, grp.iloc[0].get("image_path", "")), out_dir, resolve_fn)
        if img_p is None:
            continue
        tasks.append((
            cat_id, str(img_p), grp.to_dict(orient="records"), has_bboxes,
            pheno_map.get(cat_id, "unscored"), v_map_tier.get(cat_id, str(grp.iloc[0].get("determiner_tier", ""))),
            repro_map.get(cat_id, ""), v_map_sp.get(cat_id, ""), is_type_by_cat.get(cat_id, False), str(sheet_dir),
        ))
        if len(tasks) >= int(max_sheets):
            break

    if not tasks:
        return []
    sheet_dir.mkdir(parents=True, exist_ok=True)
    written = [p for p in render_sheet_overlay_tasks(tasks, _render_single_sheet_overlay_task, resolve_fn is _ORIG_RESOLVE_ASSET_PATH) if p is not None]
    if written:
        logger.info(f"Exported {len(written)} whole-sheet LeafMachine3 diagnostic overlays to {sheet_dir}")
    return written


def _wrap_mathtext_label(lbl: str, width: int = 24) -> str:
    """Wrap mathtext taxon labels cleanly at token boundaries without splitting math spans."""
    toks = lbl.split()
    if len(toks) <= 1:
        return lbl
    lines: List[str] = []
    cur: List[str] = []
    cur_len = 0
    for tok in toks:
        vis_len = len(re.sub(r"\$\\it\{([^}]*)\}\$", r"\1", tok))
        if cur and (cur_len + 1 + vis_len > width or tok in {"subsp.", "var.", "f."}):
            lines.append(" ".join(cur))
            cur, cur_len = [tok], vis_len
        else:
            cur.append(tok)
            cur_len = vis_len if not cur_len else (cur_len + 1 + vis_len)
    if cur:
        lines.append(" ".join(cur))
    return "\n".join(lines)


def _repel_medoid_annotations(
    ax: Any,
    points_xy_label_col: List[Tuple[float, float, str, str]],
    xlim: Tuple[float, float],
    ylim: Tuple[float, float],
    scatter_xy: Optional[np.ndarray] = None,
) -> None:
    """Place direct centroid/medoid labels inside plot bounds with box + scatter-point repulsion."""
    if not points_xy_label_col:
        return
    x_span = max(xlim[1] - xlim[0], 1e-6)
    y_span = max(ylim[1] - ylim[0], 1e-6)
    n_lbl = len(points_xy_label_col)
    wrapped_lbls = [_wrap_mathtext_label(p[2], width=24) for p in points_xy_label_col]
    pos = np.array([[p[0], p[1] + 0.04 * y_span] for p in points_xy_label_col], dtype=float)
    widths = np.array([
        min(0.42, max(0.16, 0.0155 * max(len(re.sub(r"[$\\{}]|it", "", ln)) for ln in wl.split("\n")))) * x_span
        for wl in wrapped_lbls
    ])
    heights = np.array([(0.076 * len(wl.split("\n")) + 0.020) * y_span for wl in wrapped_lbls])
    pts_sc: Optional[np.ndarray] = None
    if scatter_xy is not None and len(scatter_xy) > 0:
        arr_sc = np.asarray(scatter_xy, dtype=float)
        if arr_sc.ndim == 2 and arr_sc.shape[1] >= 2:
            pts_sc = arr_sc[:: max(1, len(arr_sc) // 350), :2]

    for _ in range(80):
        for i in range(n_lbl):
            pos[i, 0] = np.clip(pos[i, 0], xlim[0] + 0.52 * widths[i], xlim[1] - 0.52 * widths[i])
            pos[i, 1] = np.clip(pos[i, 1], ylim[0] + 0.62 * heights[i], ylim[1] - 0.62 * heights[i])
        for i in range(n_lbl):
            for j in range(i + 1, n_lbl):
                dx, dy = pos[i, 0] - pos[j, 0], pos[i, 1] - pos[j, 1]
                req_x, req_y = 0.54 * (widths[i] + widths[j]), 0.54 * (heights[i] + heights[j])
                if abs(dx) < req_x and abs(dy) < req_y:
                    push_y = 0.50 * (req_y - abs(dy)) * (1.0 if dy >= 0 else -1.0)
                    pos[i, 1] += push_y
                    pos[j, 1] -= push_y
                    push_x = 0.18 * (req_x - abs(dx)) * (1.0 if dx >= 0 else -1.0)
                    pos[i, 0] += push_x
                    pos[j, 0] -= push_x
        if pts_sc is not None:
            for i in range(n_lbl):
                dx_s = pos[i, 0] - pts_sc[:, 0]
                dy_s = pos[i, 1] - pts_sc[:, 1]
                hit = (np.abs(dx_s) < 0.55 * widths[i]) & (np.abs(dy_s) < 0.58 * heights[i])
                if np.any(hit):
                    mx = float(np.mean(dx_s[hit]))
                    my = float(np.mean(dy_s[hit]))
                    pos[i, 0] += (0.06 * widths[i]) * (1.0 if mx >= 0 else -1.0)
                    pos[i, 1] += (0.09 * heights[i]) * (1.0 if my >= 0 else -1.0)

    for idx, (x0, y0, _lbl, col) in enumerate(points_xy_label_col):
        xk = float(np.clip(pos[idx, 0], xlim[0] + 0.52 * widths[idx], xlim[1] - 0.52 * widths[idx]))
        yk = float(np.clip(pos[idx, 1], ylim[0] + 0.62 * heights[idx], ylim[1] - 0.62 * heights[idx]))
        ax.annotate(
            wrapped_lbls[idx], xy=(x0, y0), xytext=(xk, yk), ha="center", va="center", fontsize=8.8, color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, alpha=0.92, linewidth=0.85),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, shrinkA=2, shrinkB=3), zorder=8,
        )


__all__ = [
    "export_lm3_sheet_diagnostic_overlays",
    "_repel_medoid_annotations",
]
