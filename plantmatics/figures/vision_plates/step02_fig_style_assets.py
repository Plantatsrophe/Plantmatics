#!/usr/bin/env python3
"""
Step 02 figure styling, ICN botanical mathtext formatting, atomic 300-DPI PNG
export, path resolution, closed-mask validation, and LeafMachine3 cutout loading.
"""

from __future__ import annotations

import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, Optional, Sequence, Set, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import plantmatics.vision.lm3.lm3_compat  # noqa: F401

# 24-hue Tol + Okabe-Ito colorblind-safe categorical palette (matching R PLANTMATICS_TOL_OKABE_24)
TOL_OKABE_24: Tuple[str, ...] = (
    "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
    "#332288", "#882255", "#44AA99", "#999933", "#666666", "#117733",
    "#DDCC77", "#661100", "#6699CC", "#D95F02", "#7570B3", "#E7298A",
    "#66A61E", "#E6AB02", "#A6761D", "#008080", "#88CCEE", "#AA4499",
)
TOL_OKABE_12: Tuple[str, ...] = TOL_OKABE_24[:12]

# 5 unfilled/hollow marker geometries -> 24 x 5 = 120 unique taxon combinations
HOLLOW_MARKERS_5: Tuple[str, ...] = ("o", "^", "D", "s", "v")

ICN_ROMAN_TOKENS: Set[str] = {
    "subsp.", "subsp", "ssp.", "ssp", "var.", "var", "f.", "forma",
    "×", "x", "aff.", "aff", "cf.", "cf", "sp.", "sp", "s.s.", "s.l.", "ined.",
    "sect.", "sect", "ser.", "ser", "subgen.", "subgen", "nov.", "nov",
    "comb.", "auct.", "non", "p.p.",
}

_ASSET_ANCHOR_DIRS = ("masks", "contours", "cropped_patches", "raw_vouchers")
_NULL_TAXON_STRINGS: Set[str] = {"none", "nan", "null", "na", "unknown", "unassigned_packera"}
_INFRA_RANK_RE = re.compile(r"\b(subsp\.?|ssp\.?|var\.?|f\.?|forma)\s+([a-z][a-z-]+)\b", flags=re.I)
_ICN_RANK_MAP: Dict[str, str] = {
    "x": "×", "×": "×", "subsp": "subsp.", "ssp": "subsp.", "subsp.": "subsp.",
    "ssp.": "subsp.", "var": "var.", "var.": "var.", "f": "f.", "f.": "f.", "forma": "f.",
    "sect": "sect.", "ser": "ser.", "subgen": "subgen.", "nov": "nov.",
}


def _resolve_facade_hook(name: str, local_obj: Any, orig_obj: Any) -> Any:
    """Honor monkeypatches applied either to the `step02_figures` facade or local submodule."""
    if local_obj is not orig_obj:
        return local_obj
    facade = sys.modules.get("plantmatics.figures.vision_plates.step02_figures")
    if facade is not None:
        patched = getattr(facade, name, orig_obj)
        if patched is not orig_obj:
            return patched
    return local_obj


def _atomic_save_matplotlib_fig(fig: Any, out_base_path: Path, dpi: int = 300) -> Path:
    """Atomically save a Matplotlib figure strictly as a 300-DPI PNG and remove stale PDF siblings."""
    out_base = Path(out_base_path)
    out_base.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_base.with_suffix(".png")
    stale_pdf = out_base.with_suffix(".pdf")
    tmp_png = out_base.with_name(f".{out_base.stem}_{os.getpid()}_tmp.png")
    try:
        fig.savefig(str(tmp_png), format="png", dpi=int(dpi), bbox_inches="tight", facecolor="white")
        tmp_png.replace(png_path)
        if stale_pdf.exists():
            stale_pdf.unlink(missing_ok=True)
    finally:
        if tmp_png.exists():
            tmp_png.unlink(missing_ok=True)
    return png_path


def _extract_infra_suffix(text: str) -> str:
    """Parse an explicit botanical infraspecific rank + epithet suffix from text."""
    m_inf = _INFRA_RANK_RE.search(text)
    if not m_inf:
        return ""
    rk = m_inf.group(1).lower().rstrip(".")
    rk_std = "subsp." if rk in {"subsp", "ssp"} else ("var." if rk == "var" else "f.")
    return f" {rk_std} {m_inf.group(2).lower()}"


def _standardize_packera_species_py(raw_val: Any, infraspecific_val: Any = None) -> str:
    """Standardize Packera species, nothospecies, infraspecific ranks (subsp./var./f.), or morphotype IDs."""
    if raw_val is None or pd.isna(raw_val):
        return "Unassigned_Packera"
    s_raw = str(raw_val).strip()
    if not s_raw or s_raw.lower() in _NULL_TAXON_STRINGS:
        return "Unassigned_Packera"
    if re.match(r"^(?:Morphotype|Ecotype|Complex)_[A-Za-z0-9_.-]+$", s_raw):
        return s_raw
    if re.match(r"^(?:Packera|P\.)\s+(?:sp\.?\s+nov\.?|nov\.?\s+sp\.?|spec\.?\s+nov\.?|sp\.?\s+ined\.?)$", s_raw, flags=re.I):
        return "Packera sp. nov."

    # Extract explicit infraspecific rank from raw string or companion column before binomial standardization
    infra_suffix = ""
    if infraspecific_val is not None and not pd.isna(infraspecific_val):
        inf_str = str(infraspecific_val).strip()
        if inf_str and inf_str.lower() not in {"none", "nan", "null", "na"}:
            infra_suffix = _extract_infra_suffix(inf_str)
            if not infra_suffix and re.match(r"^[a-z][a-z-]+$", inf_str.lower()):
                infra_suffix = f" var. {inf_str.lower()}"
    if not infra_suffix:
        infra_suffix = _extract_infra_suffix(s_raw)

    # Preserve explicit two-parent hybrid formulas with spaces around ×
    m_hyb_f = re.match(
        r"^([A-Za-z][a-z]+)\s+([a-z][a-z-]+)\s+[xX×]\s+([A-Za-z][a-z]*\.?)\s+([a-z][a-z-]+)\b",
        s_raw.split("(")[0].strip(),
    )
    if m_hyb_f:
        g1, ep1, g2_raw, ep2 = m_hyb_f.groups()
        g2 = g1.capitalize() if (g2_raw.endswith(".") and g2_raw[0].lower() == g1[0].lower()) else g2_raw.capitalize()
        return f"{g1.capitalize()} {ep1.lower()} × {g2} {ep2.lower()}"

    is_notho = bool(re.match(r"^[A-Za-z][a-z]+\s+(?:×\s*|[xX]\s+)[a-z][a-z-]+\b", s_raw))
    base_std = None
    try:
        from plantmatics.harvest.intake.harvester import standardize_packera_taxon

        std = standardize_packera_taxon(s_raw)
        if std and str(std).strip() and str(std).strip().lower() not in _NULL_TAXON_STRINGS:
            base_std = str(std).strip()
    except Exception:
        base_std = None

    if base_std is None:
        m_binom = re.match(r"^([A-Za-z][a-z]+)\s+(?:(×)\s*|([xX])\s+)?([a-z][a-z-]+)\b", s_raw.split("(")[0].strip())
        if m_binom:
            hyb = "×" if (m_binom.group(2) or m_binom.group(3)) else ""
            base_std = f"{m_binom.group(1).capitalize()} {hyb}{m_binom.group(4).lower()}"

    if base_std:
        base_std = re.sub(r"^([A-Z][a-z]+)\s+[×x]\s+([a-z][a-z-]+)\b", r"\1 ×\2", base_std)
        if is_notho and "×" not in base_std:
            b_parts = base_std.split()
            if len(b_parts) >= 2:
                base_std = f"{b_parts[0]} ×{' '.join(b_parts[1:])}"
        if infra_suffix and (infra_suffix.split()[-1] not in base_std.replace("×", "").split()[1:2] or re.search(r"\b(subsp\.?|ssp\.?|var\.?|f\.?)\s+", s_raw, flags=re.I)):
            return f"{base_std}{infra_suffix}"
        return base_std
    return "Unassigned_Packera"


def format_icn_taxon_mathtext(label_raw: Any, abbreviate_genus: bool = False) -> str:
    """Format a botanical name using ICN typographic conventions in Matplotlib mathtext."""
    s = str(label_raw or "").strip()
    if not s:
        return "Unknown"
    if re.match(r"^(?:Morphotype|Ecotype|Complex|Unassigned|Cluster|Unknown)\b", s, flags=re.I):
        return s.replace("_", " ")
    s = re.sub(r"^(Packera|P\.)\s+memmingeri(\b|$)", r"\1 ×memmingeri\2", s)
    tokens = s.split()
    if len(tokens) < 2 or not re.match(r"^[A-Z][a-z]+$", tokens[0]):
        return s.replace("_", " ")

    out_parts = []
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        low = tok.lower()
        if i == 0:
            g_txt = f"{tok[0]}." if abbreviate_genus else tok
            out_parts.append(rf"$\it{{{g_txt}}}$")
        elif i == 1 and low in {"×", "x"} and i + 1 < len(tokens) and re.match(r"^[a-z][a-z-]+$", tokens[i + 1]) and tokens[i + 1].lower() not in ICN_ROMAN_TOKENS:
            out_parts.append(rf"×$\it{{{tokens[i + 1]}}}$")
            i += 2
            continue
        elif re.match(r"^×[a-z][a-z-]+$", tok):
            out_parts.append(rf"×$\it{{{tok[1:]}}}$")
        elif low in ICN_ROMAN_TOKENS:
            out_parts.append(_ICN_RANK_MAP.get(low, tok))
        elif i >= 3 and out_parts and out_parts[-1] == "×" and re.match(r"^[A-Z](?:[a-z]+|\.)$", tok):
            g2_txt = f"{tok[0]}." if abbreviate_genus else tok
            out_parts.append(rf"$\it{{{g2_txt}}}$")
        elif re.match(r"^[a-z][a-z-]+$", tok):
            out_parts.append(rf"$\it{{{tok}}}$")
        else:
            out_parts.append(tok)
        i += 1
    return " ".join(out_parts)


def get_combinatorial_taxon_style(taxa_seq: Sequence[str]) -> Dict[str, Tuple[str, str]]:
    """Map an arbitrary number of taxa (1..120+) to distinct (color, hollow_marker) pairs."""
    unique_taxa = list(dict.fromkeys(str(t) for t in taxa_seq if str(t).strip()))
    n_c, n_m = len(TOL_OKABE_24), len(HOLLOW_MARKERS_5)
    return {
        tx: (
            TOL_OKABE_24[idx % n_c],
            HOLLOW_MARKERS_5[(idx // n_c) % n_m] if len(unique_taxa) > 8 else HOLLOW_MARKERS_5[idx % n_m],
        )
        for idx, tx in enumerate(unique_taxa)
    }


def _parse_bool_val(val: Any, default: bool = False) -> bool:
    """Parse boolean flags exported by Python or R ('TRUE'/'FALSE', True/False, 1/0)."""
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return default
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    s = str(val).strip().upper()
    if s in {"TRUE", "T", "1", "1.0", "YES"}:
        return True
    return False if s in {"FALSE", "F", "0", "0.0", "NO"} else default


def _resolve_asset_path(p_str: Any, out_dir: Path) -> Optional[Path]:
    """Resolve mask, contour, crop, or raw voucher scan path across run-scoped and canonical stores."""
    raw = str(p_str or "").strip()
    if not raw or raw.lower() in {"nan", "none", "na"}:
        return None
    p = Path(raw)
    if p.exists():
        return p
    for base in (out_dir.parent.parent, out_dir.parent, PROJECT_ROOT):
        cand = base / raw
        if cand.exists():
            return cand
    parts = p.parts
    anchor_idx = next((i for i in range(len(parts) - 1, -1, -1) if parts[i] in _ASSET_ANCHOR_DIRS), None)
    if anchor_idx is not None and anchor_idx < len(parts) - 1:
        rel_tail = Path(*parts[anchor_idx:])
        for data_root in (out_dir.parent.parent / "data", out_dir.parent / "data", PROJECT_ROOT / "data"):
            cand = data_root / rel_tail
            if cand.exists():
                return cand
    return None


_ORIG_RESOLVE_ASSET_PATH = _resolve_asset_path


def _is_valid_smooth_closed_mask(m_path_str: Any, out_dir: Path) -> bool:
    """Verify binary mask has unclipped borders, coherent lamina islands, and clean geometry."""
    resolve_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
    resolved = resolve_fn(m_path_str, out_dir)
    if resolved is None:
        return not bool(str(m_path_str or "").strip())
    mask_img = cv2.imread(str(resolved), cv2.IMREAD_GRAYSCALE)
    if mask_img is None:
        return False
    if mask_img.ndim == 3:
        mask_img = mask_img[:, :, 0]
    fg = (mask_img > 0).astype(np.uint8)
    total_fg = int(np.count_nonzero(fg))
    if total_fg < 50:
        return False

    h_m, w_m = fg.shape[:2]
    max_edge_touch = max(3, int(0.02 * max(h_m, w_m)))
    if any(int(np.count_nonzero(edge)) > max_edge_touch for edge in (fg[0, :], fg[-1, :], fg[:, 0], fg[:, -1])):
        return False

    num_l, lbls_cc, stats_cc, _ = cv2.connectedComponentsWithStats(fg, connectivity=8)
    if num_l <= 1:
        return False
    min_sig_area = max(25, int(0.01 * total_fg))
    cc_areas = stats_cc[1:, cv2.CC_STAT_AREA]
    sig_comps = int(np.sum(cc_areas >= min_sig_area))
    if sig_comps != 1:
        best_cc = 1 + int(np.argmax(cc_areas))
        best_cc_area = int(stats_cc[best_cc, cv2.CC_STAT_AREA])
        if float(best_cc_area) / float(max(total_fg, 1)) >= 0.85:
            fg = (lbls_cc == best_cc).astype(np.uint8)
            total_fg = best_cc_area
        else:
            # Allow multi-island deeply pinnatifid Packera leaves when clean and unclipped
            if sig_comps > 12:
                return False
            fg = (lbls_cc == best_cc).astype(np.uint8)
            total_fg = int(np.count_nonzero(fg))

    cnts, hier = cv2.findContours(fg, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_NONE)
    if not cnts or hier is None:
        return False
    outer_cnts = [
        cnts[i] for i in range(len(cnts))
        if int(hier[0][i][3]) == -1 and float(cv2.contourArea(cnts[i])) >= min(25, total_fg // 2)
    ]
    if not outer_cnts:
        return False
    main_cnt = max(outer_cnts, key=cv2.contourArea)
    if len(main_cnt) < 12:
        return False
    area_c = float(cv2.contourArea(main_cnt))
    perim_c = float(cv2.arcLength(main_cnt, True))
    if area_c <= 0.0 or perim_c <= 0.0:
        return False
    sol_c = area_c / max(float(cv2.contourArea(cv2.convexHull(main_cnt))), 1.0)
    min_hole_area = max(12.0, (0.025 if sol_c < 0.80 else 0.005) * float(total_fg))
    for i, c in enumerate(cnts):
        if int(hier[0][i][3]) != -1 and float(cv2.contourArea(c)) >= min_hole_area:
            return False
    circ = (4.0 * math.pi * area_c) / (perim_c * perim_c)
    return not (circ < 0.12 and not (circ >= 0.020 and sol_c < 0.78))


def _discover_downstream_table(filename: str, out_dir: Path, active_cats: Set[str]) -> Optional[Path]:
    """Locate downstream QC/morphometric CSV tables in run-scoped or workspace-root table directories."""
    for d in (out_dir.parent.parent / "data" / "tables", out_dir.parent / "data" / "tables", out_dir.parent / "tables", out_dir / "tables"):
        cand = d / filename
        if cand.exists() and cand.stat().st_size > 0:
            return cand

    root_cand = PROJECT_ROOT / "data" / "tables" / filename
    if root_cand.exists() and root_cand.stat().st_size > 0:
        try:
            out_res, root_res = out_dir.resolve(), PROJECT_ROOT.resolve()
            if out_res == root_res or root_res in out_res.parents:
                return root_cand
        except Exception:
            pass
        if active_cats:
            try:
                tdf = pd.read_csv(root_cand, usecols=lambda c: c == "catalogNumber", dtype=str)
                if "catalogNumber" in tdf.columns and (set(tdf["catalogNumber"].astype(str).str.strip()) & active_cats):
                    return root_cand
            except Exception:
                pass
    return None


def _load_mask_or_contour_u8(
    row: pd.Series, out_dir: Path, want_rgb: bool = True
) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """Load upright binary mask (`uint8` 0/255) and optional RGB patch via LM3 `render_leaf_products` rules."""
    resolve_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
    mask_u8: Optional[np.ndarray] = None
    rgb_patch: Optional[np.ndarray] = None

    m_path = resolve_fn(row.get("mask_path", ""), out_dir)
    if m_path is not None and m_path.exists():
        m_in = cv2.imread(str(m_path), cv2.IMREAD_GRAYSCALE)
        if m_in is not None and np.count_nonzero(m_in) > 0:
            mask_u8 = ((m_in > 0).astype(np.uint8)) * 255

    if mask_u8 is None:
        c_path = resolve_fn(row.get("contour_path", ""), out_dir)
        if c_path is not None and c_path.exists():
            try:
                c_df = pd.read_csv(c_path)
                if {"x", "y"}.issubset(c_df.columns) and len(c_df) >= 6:
                    pts = c_df[["x", "y"]].to_numpy(dtype=np.float32)
                    min_xy = pts.min(axis=0)
                    scale_f = 320.0 / float(np.max(np.maximum(pts.max(axis=0) - min_xy, 1.0)))
                    canvas = np.zeros((384, 384), dtype=np.uint8)
                    cv2.fillPoly(canvas, [((pts - min_xy) * scale_f + 32.0).astype(np.int32)], 255)
                    mask_u8 = canvas
            except Exception:
                pass

    if mask_u8 is None or int(np.count_nonzero(mask_u8)) == 0:
        return None, None

    is_upright = _parse_bool_val(row.get("mask_is_upright", True)) if ("mask_is_upright" in row and pd.notna(row.get("mask_is_upright"))) else True
    rot_cw: Optional[float] = None
    m_ang = row.get("midrib_angle_deg", np.nan)
    if pd.notna(m_ang) and str(m_ang).strip() != "":
        try:
            scw = (-(float(m_ang) + 90.0)) % 360.0
            rot_cw = float(scw) if 0.25 < scw < 359.75 else None
        except (TypeError, ValueError):
            rot_cw = None
    angle_cw: Optional[float] = None if is_upright else rot_cw

    # Attempt to extract authentic RGB crop from voucher sheet only when `want_rgb=True`
    b_cols = ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")
    img_cand = resolve_fn(row.get("image_path", ""), out_dir) if want_rgb else None
    if want_rgb and img_cand is None and (cat_s := str(row.get("catalogNumber", "")).strip()):
        img_cand = next((p_c for ext in (".webp", ".jpg", ".jpeg", ".png", ".tif") if (p_c := resolve_fn(f"raw_vouchers/{cat_s}{ext}", out_dir)) is not None), None)

    if want_rgb and img_cand is not None and img_cand.exists() and all(c in row and pd.notna(row.get(c)) for c in b_cols):
        try:
            bgr_full = cv2.imread(str(img_cand), cv2.IMREAD_COLOR)
            if bgr_full is not None:
                H_f, W_f = bgr_full.shape[:2]
                ys_fg, xs_fg = np.where(mask_u8 > 0)
                if ys_fg.size > 0:
                    y0_m, y1_m, x0_m, x1_m = int(ys_fg.min()), int(ys_fg.max()) + 1, int(xs_fg.min()), int(xs_fg.max()) + 1
                    fh, fw = y1_m - y0_m, x1_m - x0_m
                    ws_f = min(1.0, 3200.0 / max(H_f, W_f, 1))
                    bl_r = pd.to_numeric(row.get("blade_length_px"), errors="coerce")
                    bl_e = float(bl_r) if (pd.notna(bl_r) and float(bl_r) > 1.0) else (fh / max(ws_f, 1e-3))
                    s_m = ws_f if abs((fh / max(bl_e, 1.0)) - ws_f) < abs((fh / max(bl_e, 1.0)) - 1.0) else 1.0
                    bx1_f, by1_f, bx2_f, by2_f = float(row["bbox_x1"]), float(row["bbox_y1"]), float(row["bbox_x2"]), float(row["bbox_y2"])
                    cx_f, cy_f = 0.5 * (bx1_f + bx2_f), 0.5 * (by1_f + by2_f)
                    rad_f = int(math.ceil(0.65 * math.hypot(max(bx2_f - bx1_f, fw / max(s_m, 1e-3)), max(by2_f - by1_f, fh / max(s_m, 1e-3))))) + 16
                    wx1, wy1 = max(0, int(round(cx_f)) - rad_f), max(0, int(round(cy_f)) - rad_f)
                    win_b = bgr_full[wy1 : min(H_f, int(round(cy_f)) + rad_f), wx1 : min(W_f, int(round(cx_f)) + rad_f)]
                    if win_b.size > 0:
                        ang_use = float(rot_cw) if (is_upright and rot_cw is not None) else 0.0
                        M_f = cv2.getRotationMatrix2D((cx_f - wx1, cy_f - wy1), -ang_use, s_m)
                        M_f[0, 2] += (fw * 0.5) - (cx_f - wx1)
                        M_f[1, 2] += (fh * 0.5) - (cy_f - wy1)
                        fg_rgb = cv2.cvtColor(cv2.warpAffine(win_b, M_f, (fw, fh), flags=cv2.INTER_LINEAR, borderValue=(255, 255, 255)), cv2.COLOR_BGR2RGB)
                        aligned = np.full((*mask_u8.shape[:2], 3), 255, dtype=np.uint8)
                        aligned[y0_m:y1_m, x0_m:x1_m] = fg_rgb
                        rgb_patch = aligned
        except Exception:
            rgb_patch = None

    # Delegate orientation & cutout generation directly to LeafMachine3 render_leaf_products
    from leafmachine3.reporting.leaf_products import render_leaf_products

    base_rgb = rgb_patch if rgb_patch is not None else np.full((*mask_u8.shape[:2], 3), 42, dtype=np.uint8)
    prods = render_leaf_products(
        base_rgb, {"lamina": mask_u8 > 0, "silhouette": mask_u8 > 0, "silhouettepet": mask_u8 > 0, "hole": None},
        angle_cw=angle_cw, want={"lamina", "rgb_cropped"} if rgb_patch is not None else {"lamina"},
    )
    sil_prod = prods.get("lamina") if prods.get("lamina") is not None else prods.get("silhouette")
    if sil_prod is not None and np.count_nonzero(sil_prod) > 0:
        mask_u8 = (np.asarray(sil_prod) > 0).astype(np.uint8) * 255
    if rgb_patch is not None:
        rgb_prod = prods.get("rgb_cropped")
        if isinstance(rgb_prod, np.ndarray) and rgb_prod.ndim == 3 and rgb_prod.shape[:2] == mask_u8.shape[:2]:
            rgb_patch = rgb_prod
        elif angle_cw is not None:
            from leafmachine3.core.imaging import rotate_image
            rgb_patch = rotate_image(rgb_patch, angle_cw, bg=255, nearest=False)

    # Tightly crop around foreground with clean margin
    ys, xs = np.where(mask_u8 > 0)
    if len(xs) > 0 and len(ys) > 0:
        pad = max(10, int(0.08 * max(ys.max() - ys.min() + 1, xs.max() - xs.min() + 1)))
        y0, y1 = max(0, int(ys.min()) - pad), min(mask_u8.shape[0], int(ys.max()) + pad + 1)
        x0, x1 = max(0, int(xs.min()) - pad), min(mask_u8.shape[1], int(xs.max()) + pad + 1)
        mask_u8 = mask_u8[y0:y1, x0:x1]
        if rgb_patch is not None and rgb_patch.shape[:2] != mask_u8.shape[:2]:
            rgb_patch = rgb_patch[y0:y1, x0:x1]
    return mask_u8, rgb_patch


__all__ = [
    "PROJECT_ROOT", "TOL_OKABE_24", "TOL_OKABE_12", "HOLLOW_MARKERS_5", "ICN_ROMAN_TOKENS",
    "_ASSET_ANCHOR_DIRS", "_resolve_facade_hook", "_atomic_save_matplotlib_fig",
    "_standardize_packera_species_py", "format_icn_taxon_mathtext", "get_combinatorial_taxon_style",
    "_parse_bool_val", "_resolve_asset_path", "_is_valid_smooth_closed_mask",
    "_discover_downstream_table", "_load_mask_or_contour_u8",
]
