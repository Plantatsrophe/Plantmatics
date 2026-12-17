"""Hydrate real canonical Step 02 SQLite organ polygons, bounding boxes, and ruler scale into Lightbox regions."""

from __future__ import annotations

import json
from pathlib import Path
import sqlite3
from statistics import median
from typing import Any, Dict, List, Optional, Tuple

from PIL import Image


def _resolve_voucher_image_hw(
    raw_img_path: str,
    study_dir: Optional[Path],
    size_cache: Dict[str, Optional[Tuple[int, int]]],
) -> Optional[Tuple[int, int]]:
    txt = str(raw_img_path or "").strip()
    if not txt:
        return None
    if txt in size_cache:
        return size_cache[txt]
    candidates: List[Path] = []
    p = Path(txt)
    if p.is_absolute():
        candidates.append(p)
    elif study_dir is not None:
        candidates.append(study_dir / p)
        if not txt.startswith("data/"):
            candidates.append(study_dir / "data" / "raw_vouchers" / p.name)
    for cand in candidates:
        if cand.is_file():
            try:
                with Image.open(cand) as im:
                    wh = (int(im.width), int(im.height))
                size_cache[txt] = wh
                return wh
            except Exception:
                continue
    size_cache[txt] = None
    return None


def _parse_contour_polygon_pct(
    contour_json: Any,
    iw: int,
    ih: int,
    bbox_px: Optional[Tuple[float, float, float, float]] = None,
    *,
    max_vertices: int = 64,
) -> List[List[float]]:
    if not contour_json or iw <= 0 or ih <= 0:
        return []
    try:
        pts = json.loads(str(contour_json))
    except Exception:
        return []
    if not isinstance(pts, list) or len(pts) < 3:
        return []
    coords: List[Tuple[float, float]] = []
    for pt in pts:
        if isinstance(pt, (list, tuple)) and len(pt) >= 2:
            try:
                coords.append((float(pt[0]), float(pt[1])))
            except (TypeError, ValueError):
                continue
    if len(coords) < 3:
        return []

    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    # Standardized upright contours are sometimes centered near (0, 0) or local crop coordinates;
    # map them inside the native sheet bbox when bbox_px is supplied and coords are not in native sheet frame.
    if bbox_px is not None:
        bx1, by1, bx2, by2 = bbox_px
        bw, bh = max(1.0, bx2 - bx1), max(1.0, by2 - by1)
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)
        in_sheet_box = (min_x >= bx1 - 0.35 * bw and max_x <= bx2 + 0.35 * bw and min_y >= by1 - 0.35 * bh and max_y <= by2 + 0.35 * bh)
        if not in_sheet_box:
            span_x = max(1e-6, max_x - min_x)
            span_y = max(1e-6, max_y - min_y)
            coords = [
                (bx1 + ((x - min_x) / span_x) * bw, by1 + ((y - min_y) / span_y) * bh)
                for x, y in coords
            ]

    if len(coords) > max_vertices:
        step_idxs = [int(round(i * (len(coords) - 1) / (max_vertices - 1))) for i in range(max_vertices)]
        coords = [coords[i] for i in step_idxs]

    return [
        [
            round(max(0.0, min(100.0, (x / float(iw)) * 100.0)), 2),
            round(max(0.0, min(100.0, (y / float(ih)) * 100.0)), 2),
        ]
        for x, y in coords
    ]


def load_voucher_organ_regions(
    conn: sqlite3.Connection,
    study_dir: Optional[Path] = None,
) -> Dict[str, List[Dict[str, Any]]]:
    """Return real Step 02 SQLite polygon contours and `%` bounding boxes per voucher."""
    try:
        cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
    except sqlite3.OperationalError:
        return {}
    if not {"catalogNumber", "leaf_id"}.issubset(cols):
        return {}

    has_xyxy = {"bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2"}.issubset(cols)
    has_xywh = {"bbox_x", "bbox_y", "bbox_w", "bbox_h"}.issubset(cols)
    has_contour = "contour_xy_json" in cols
    if not (has_xyxy or has_xywh or has_contour):
        return {}

    img_by_cat: Dict[str, str] = {}
    try:
        for cat_v, img_p in conn.execute("SELECT catalogNumber, image_path FROM vouchers;").fetchall():
            if cat_v and img_p:
                img_by_cat[str(cat_v)] = str(img_p)
    except sqlite3.OperationalError:
        pass

    sel_parts = [
        "catalogNumber",
        "leaf_id",
        "leaf_zone" if "leaf_zone" in cols else "'basal' AS leaf_zone",
        "efa_qc_pass" if "efa_qc_pass" in cols else "1 AS efa_qc_pass",
        "contour_xy_json" if has_contour else "NULL AS contour_xy_json",
        "bbox_x1" if has_xyxy else ("bbox_x" if has_xywh else "NULL AS bbox_x1"),
        "bbox_y1" if has_xyxy else ("bbox_y" if has_xywh else "NULL AS bbox_y1"),
        "bbox_x2" if has_xyxy else ("bbox_w" if has_xywh else "NULL AS bbox_x2"),
        "bbox_y2" if has_xyxy else ("bbox_h" if has_xywh else "NULL AS bbox_y2"),
        "img_width" if "img_width" in cols else "NULL AS img_width",
        "img_height" if "img_height" in cols else "NULL AS img_height",
        "blade_length_mm" if "blade_length_mm" in cols else "NULL AS blade_length_mm",
        "blade_width_mm" if "blade_width_mm" in cols else "NULL AS blade_width_mm",
        "pixels_per_mm" if "pixels_per_mm" in cols else "NULL AS pixels_per_mm",
        "is_calibrated_mm" if "is_calibrated_mm" in cols else "0 AS is_calibrated_mm",
    ]
    sql = f"SELECT {', '.join(sel_parts)} FROM extracted_leaves ORDER BY catalogNumber ASC, leaf_id ASC;"
    try:
        rows = conn.execute(sql).fetchall()
    except sqlite3.OperationalError:
        return {}

    size_cache: Dict[str, Optional[Tuple[int, int]]] = {}
    out: Dict[str, List[Dict[str, Any]]] = {}
    for row in rows:
        cat, lid, zone, qc_pass, cjson, b1, b2, b3, b4, iw, ih, bl_mm, bw_mm, ppm, is_cal = row
        cat_s = str(cat or "").strip()
        if not cat_s:
            continue
        wh = (int(iw), int(ih)) if (iw and ih and float(iw) > 0 and float(ih) > 0) else _resolve_voucher_image_hw(img_by_cat.get(cat_s, ""), study_dir, size_cache)
        bbox_px: Optional[Tuple[float, float, float, float]] = None
        px = py = pw = ph = None
        if None not in (b1, b2, b3, b4):
            f1, f2, f3, f4 = float(b1), float(b2), float(b3), float(b4)
            if has_xyxy and f3 > f1 and f4 > f2:
                bbox_px = (f1, f2, f3, f4)
                if wh:
                    px, py = (f1 / wh[0]) * 100.0, (f2 / wh[1]) * 100.0
                    pw, ph = ((f3 - f1) / wh[0]) * 100.0, ((f4 - f2) / wh[1]) * 100.0
            elif has_xywh and f3 > 0 and f4 > 0:
                if f1 <= 1.0 and f2 <= 1.0 and f3 <= 1.0 and f4 <= 1.0:
                    px, py, pw, ph = f1 * 100.0, f2 * 100.0, f3 * 100.0, f4 * 100.0
                elif wh:
                    bbox_px = (f1, f2, f1 + f3, f2 + f4)
                    px, py, pw, ph = (f1 / wh[0]) * 100.0, (f2 / wh[1]) * 100.0, (f3 / wh[0]) * 100.0, (f4 / wh[1]) * 100.0

        poly_pct = _parse_contour_polygon_pct(cjson, wh[0], wh[1], bbox_px=bbox_px) if wh else []
        if poly_pct and (px is None or pw is None):
            xs_p = [p[0] for p in poly_pct]
            ys_p = [p[1] for p in poly_pct]
            px, py = min(xs_p), min(ys_p)
            pw, ph = max(1.0, max(xs_p) - px), max(1.0, max(ys_p) - py)
        if px is None or py is None or pw is None or ph is None or pw <= 0 or ph <= 0:
            continue

        z_str = str(zone or "basal").strip() or "basal"
        out.setdefault(cat_s, []).append({
            "id": str(lid),
            "label": f"{z_str.replace('_', ' ').title()} #{lid}",
            "zone": z_str,
            "x": round(max(0.0, min(98.0, px)), 2),
            "y": round(max(0.0, min(98.0, py)), 2),
            "w": round(max(1.0, min(100.0 - max(0.0, px), pw)), 2),
            "h": round(max(1.0, min(100.0 - max(0.0, py), ph)), 2),
            "polygon_pct": poly_pct,
            "blade_length_mm": round(float(bl_mm), 2) if bl_mm is not None else None,
            "blade_width_mm": round(float(bw_mm), 2) if bw_mm is not None else None,
            "pixels_per_mm": round(float(ppm), 3) if ppm is not None else None,
            "is_calibrated_mm": bool(is_cal),
            "excluded": int(qc_pass if qc_pass is not None else 1) == 0,
            "source": "step02_sqlite",
        })
    return out


def load_voucher_scale_calibrations(conn: sqlite3.Connection) -> Dict[str, Tuple[float, bool]]:
    """Return empirical per-voucher `(pixels_per_mm, is_calibrated_mm)` from Step 02 `extracted_leaves`."""
    try:
        cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
    except sqlite3.OperationalError:
        return {}
    if not {"catalogNumber", "pixels_per_mm"}.issubset(cols):
        return {}
    cal_expr = "is_calibrated_mm" if "is_calibrated_mm" in cols else "0"
    by_cat: Dict[str, List[Tuple[float, bool]]] = {}
    try:
        for cat, ppm, is_cal in conn.execute(
            f"SELECT catalogNumber, pixels_per_mm, {cal_expr} FROM extracted_leaves WHERE pixels_per_mm IS NOT NULL AND pixels_per_mm > 0;"
        ).fetchall():
            by_cat.setdefault(str(cat), []).append((float(ppm), bool(is_cal)))
    except sqlite3.OperationalError:
        return {}
    out: Dict[str, Tuple[float, bool]] = {}
    for cat, vals in by_cat.items():
        cal_vals = [v for v, c in vals if c]
        if cal_vals:
            out[cat] = (round(float(median(cal_vals)), 3), True)
        else:
            out[cat] = (round(float(median([v for v, _ in vals])), 3), False)
    return out
