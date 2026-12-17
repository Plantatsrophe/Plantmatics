"""Dynamic Step 02 organ detail cropper replacing blind center-crops with real detected organ crops."""

from __future__ import annotations

import math
from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
from PIL import Image

from plantmatics.core.db.schema.db_v2_curation_micro_schema import upsert_micro_organ_images


def save_dynamic_organ_detail_crops(
    conn: Optional[sqlite3.Connection],
    *,
    catalog_number: str,
    sheet_bgr: np.ndarray,
    repro_boxes_xyxy: Sequence[Tuple[int, int, int, int, str, float]] = (),
    leaf_boxes_xyxy: Sequence[Tuple[int, int, int, int, str, float]] = (),
    output_dir: Path,
    pixels_per_mm: float = 0.0,
    max_crops: int = 3,
    max_dim: int = 768,
) -> List[Dict[str, Any]]:
    """Crop top reproductive and foliar detections from a real sheet and persist into `micro_organ_images`."""
    if sheet_bgr is None or sheet_bgr.size == 0:
        return []
    sh, sw = sheet_bgr.shape[:2]
    crop_dir = Path(output_dir) / "cropped_patches" / "micro_organs"
    crop_dir.mkdir(parents=True, exist_ok=True)

    ranked: List[Tuple[int, float, int, int, int, int, str]] = []
    for x1, y1, x2, y2, lbl, score in repro_boxes_xyxy:
        ranked.append((0, float(score), int(x1), int(y1), int(x2), int(y2), str(lbl or "Reproductive Organ")))
    for x1, y1, x2, y2, lbl, score in leaf_boxes_xyxy:
        ranked.append((1, float(score), int(x1), int(y1), int(x2), int(y2), str(lbl or "Diagnostic Lamina")))
    ranked.sort(key=lambda t: (t[0], -t[1]))

    records: List[Dict[str, Any]] = []
    for idx, (_pri, score, x1, y1, x2, y2, organ_lbl) in enumerate(ranked[:max_crops], start=1):
        bw, bh = max(1, x2 - x1), max(1, y2 - y1)
        if bw < 20 or bh < 20:
            continue
        pad_x = int(math.ceil(bw * 0.16))
        pad_y = int(math.ceil(bh * 0.16))
        cx1, cy1 = max(0, x1 - pad_x), max(0, y1 - pad_y)
        cx2, cy2 = min(sw, x2 + pad_x), min(sh, y2 + pad_y)
        patch_bgr = sheet_bgr[cy1:cy2, cx1:cx2]
        if patch_bgr.size == 0:
            continue
        patch_rgb = cv2.cvtColor(patch_bgr, cv2.COLOR_BGR2RGB)
        pil = Image.fromarray(patch_rgb)
        if max(pil.size) > max_dim:
            pil.thumbnail((max_dim, max_dim), Image.Resampling.LANCZOS)
        safe_cat = "".join(ch if (ch.isalnum() or ch in {"_", "-"}) else "_" for ch in catalog_number)
        safe_lbl = "".join(ch if ch.isalnum() else "_" for ch in organ_lbl.lower()).strip("_") or "organ"
        out_p = crop_dir / f"{safe_cat}_{safe_lbl}_{idx:02d}.webp"
        pil.save(out_p, format="WEBP", quality=86, method=4)
        eff_mag = round(min(40.0, max(2.0, float(max(sh, sw)) / max(1.0, float(max(cy2 - cy1, cx2 - cx1))))), 1)
        records.append({
            "catalogNumber": catalog_number,
            "organ_class": organ_lbl.replace("_", " ").title(),
            "magnification_x": eff_mag,
            "pixels_per_mm": float(pixels_per_mm) if pixels_per_mm and pixels_per_mm > 0 else None,
            "image_path": str(out_p),
            "source_device": "LeafMachine3_Step02_Organ_Crop",
            "notes": f"Dynamic Step 02 organ crop (conf={score:.2f}, box=[{cx1},{cy1},{cx2},{cy2}])",
        })

    if conn is not None and records:
        upsert_micro_organ_images(conn, records)
    return records
