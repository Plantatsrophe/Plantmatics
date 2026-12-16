"""Hydrate real Step 02 SQLite organ bounding boxes into lightbox percentage regions."""

from __future__ import annotations

import sqlite3
from typing import Any, Dict, List


def load_voucher_organ_regions(conn: sqlite3.Connection) -> Dict[str, List[Dict[str, Any]]]:
    """Return normalized `%` bounding-box regions per voucher from `extracted_leaves` when present."""
    try:
        cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
    except sqlite3.OperationalError:
        return {}
    if not {"catalogNumber", "leaf_id"}.issubset(cols):
        return {}
    has_bbox = {"bbox_x", "bbox_y", "bbox_w", "bbox_h"}.issubset(cols)
    if not has_bbox:
        return {}
    zone_col = "leaf_zone" if "leaf_zone" in cols else "'basal'"
    pass_col = "efa_qc_pass" if "efa_qc_pass" in cols else "1"
    w_col = "img_width" if "img_width" in cols else "NULL"
    h_col = "img_height" if "img_height" in cols else "NULL"
    sql = (
        f"SELECT catalogNumber, leaf_id, {zone_col}, bbox_x, bbox_y, bbox_w, bbox_h, {pass_col}, {w_col}, {h_col} "
        "FROM extracted_leaves ORDER BY catalogNumber ASC, leaf_id ASC;"
    )
    out: Dict[str, List[Dict[str, Any]]] = {}
    try:
        rows = conn.execute(sql).fetchall()
    except sqlite3.OperationalError:
        return {}
    for cat, lid, zone, bx, by, bw, bh, qc_pass, iw, ih in rows:
        if None in (bx, by, bw, bh):
            continue
        fx, fy, fw, fh = float(bx), float(by), float(bw), float(bh)
        if fw <= 0 or fh <= 0:
            continue
        if fx <= 1.0 and fy <= 1.0 and fw <= 1.0 and fh <= 1.0:
            px, py, pw, ph = fx * 100.0, fy * 100.0, fw * 100.0, fh * 100.0
        elif iw and ih and float(iw) > 0 and float(ih) > 0:
            px = (fx / float(iw)) * 100.0
            py = (fy / float(ih)) * 100.0
            pw = (fw / float(iw)) * 100.0
            ph = (fh / float(ih)) * 100.0
        else:
            continue
        z_str = str(zone or "basal").strip() or "basal"
        out.setdefault(str(cat), []).append({
            "id": str(lid),
            "label": f"{z_str.replace('_', ' ').title()} #{lid}",
            "zone": z_str,
            "x": round(max(0.0, min(98.0, px)), 2),
            "y": round(max(0.0, min(98.0, py)), 2),
            "w": round(max(1.0, min(100.0 - max(0.0, px), pw)), 2),
            "h": round(max(1.0, min(100.0 - max(0.0, py), ph)), 2),
            "excluded": int(qc_pass if qc_pass is not None else 1) == 0,
            "source": "step02_sqlite",
        })
    return out
