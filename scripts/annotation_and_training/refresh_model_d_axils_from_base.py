#!/usr/bin/env python3
"""
Replace Model D `basal_axil_crown` items with native full-resolution crops
centered strictly on human-verified intact `BASE` (root-crown / basal-collar)
coordinates from Priority 2 (`packera_stem_pose_batch1`), preserving 100% of
existing `leaf_lamina` items and verified leaf labels.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import shutil
import sqlite3
import sys
from typing import Any, Dict, List, Optional

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.stage_packera_vestiture_model_d_pool import (
    _draw_scale_bar,
    _make_context_thumb,
    load_unseen_reserve_catalogs,
)
from scripts.core.config import resolve_max_workers
from scripts.vision.step02_vestiture_resolution_gate import compute_sheet_optical_acuity


def _render_base_axil(task: Dict[str, Any], out_dir: Path) -> Optional[Dict[str, Any]]:
    """Extract 5.0x5.0 cm full-res basal collar crop & 2.2x2.2 cm 1:1 macro zoom around verified BASE."""
    cv2.setNumThreads(1)
    img_p = Path(str(task["source_image_path"]))
    if not img_p.is_file():
        return None
    sheet = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if sheet is None or sheet.size == 0:
        return None
    sh, sw = sheet.shape[:2]
    # Native pixels_per_mm derived directly from verified ruler sheet_w_cm / sheet_h_cm
    sw_cm = float(task.get("sheet_w_cm") or 0.0)
    sh_cm = float(task.get("sheet_h_cm") or 0.0)
    if sw_cm > 5.0 and sh_cm > 5.0:
        ppm = 0.5 * ((sw / sw_cm) + (sh / sh_cm)) / 10.0
    else:
        ppm = float(task.get("pixels_per_mm") or 10.0)
    acuity = compute_sheet_optical_acuity(sheet, ppm)
    if not math.isfinite(acuity):
        acuity = 200.0

    p0_x, p0_y = float(task["base_norm"][0]) * sw, float(task["base_norm"][1]) * sh
    p1_x, p1_y = float(task["next_norm"][0]) * sw, float(task["next_norm"][1]) * sh
    dx, dy = p1_x - p0_x, p1_y - p0_y
    dn = math.hypot(dx, dy)
    ux, uy = (dx / dn, dy / dn) if dn > 1e-4 else (0.0, -1.0)

    # Shift +6 mm up the stem from BASE so root-crown collar + basal petiole axils sit dead center
    cx = int(round(np.clip(p0_x + ux * (6.0 * ppm), 0.0, sw - 1.0)))
    cy = int(round(np.clip(p0_y + uy * (6.0 * ppm), 0.0, sh - 1.0)))

    half_px = max(160, min(int(round(25.0 * ppm)), min(sw, sh) // 3))
    x1, y1 = max(0, cx - half_px), max(0, cy - half_px)
    x2, y2 = min(sw, cx + half_px), min(sh, cy + half_px)
    crop = sheet[y1:y2, x1:x2]
    if crop.size == 0 or min(crop.shape[:2]) < 120:
        return None

    z_half = max(120, min(260, int(round(11.0 * ppm))))
    zx1, zy1 = max(0, cx - z_half), max(0, cy - z_half)
    zx2, zy2 = min(sw, cx + z_half), min(sh, cy + z_half)
    zoom = sheet[zy1:zy2, zx1:zx2]

    rel_box = [
        round((zx1 - x1) / max(1, x2 - x1), 4),
        round((zy1 - y1) / max(1, y2 - y1), 4),
        round((zx2 - x1) / max(1, x2 - x1), 4),
        round((zy2 - y1) / max(1, y2 - y1), 4),
    ]

    disp_crop = crop.copy()
    disp_ppm = ppm
    if max(disp_crop.shape[:2]) > 1024:
        sc = 1024.0 / float(max(disp_crop.shape[:2]))
        disp_crop = cv2.resize(
            disp_crop,
            (max(64, int(round(disp_crop.shape[1] * sc))), max(64, int(round(disp_crop.shape[0] * sc)))),
            interpolation=cv2.INTER_AREA,
        )
        disp_ppm = ppm * sc
    # Subtle tiny green dot at exact human-clicked BASE point on display crop (raw crop stays 100% clean)
    bx_d = int(round((p0_x - x1) * (disp_crop.shape[1] / max(1, x2 - x1))))
    by_d = int(round((p0_y - y1) * (disp_crop.shape[0] / max(1, y2 - y1))))
    if 0 <= bx_d < disp_crop.shape[1] and 0 <= by_d < disp_crop.shape[0]:
        cv2.circle(disp_crop, (bx_d, by_d), 5, (30, 230, 80), -1, cv2.LINE_AA)
        cv2.circle(disp_crop, (bx_d, by_d), 7, (10, 20, 10), 1, cv2.LINE_AA)

    disp_bar = _draw_scale_bar(disp_crop, disp_ppm, bar_mm=10.0)
    zoom_bar = _draw_scale_bar(zoom, ppm, bar_mm=5.0)
    ctx_thumb = _make_context_thumb(sheet, (x1, y1, x2, y2), max_h=720)

    item_id = str(task["item_id"])
    cv2.imwrite(str(out_dir / "crops" / f"{item_id}.jpg"), disp_bar, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    cv2.imwrite(str(out_dir / "crops_raw" / f"{item_id}.jpg"), crop, [int(cv2.IMWRITE_JPEG_QUALITY), 96])
    cv2.imwrite(str(out_dir / "zooms" / f"{item_id}.jpg"), zoom_bar, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    cv2.imwrite(str(out_dir / "context" / f"{item_id}.jpg"), ctx_thumb, [int(cv2.IMWRITE_JPEG_QUALITY), 88])

    # Sanity-check foreground density (fraction of non-paper pixels < 215 grayscale)
    gray_z = cv2.cvtColor(zoom, cv2.COLOR_BGR2GRAY)
    fg_frac = float(np.mean(gray_z < 210))

    return {
        "item_id": item_id,
        "task_type": "basal_axil_crown",
        "catalogNumber": str(task["catalogNumber"]),
        "species": str(task["species"]),
        "institutionCode": str(task.get("institutionCode") or "UNK"),
        "image_path": str(task["image_path"]),
        "leaf_id": None,
        "plant_individual_id": 0,
        "leaf_zone": "basal_collar_verified_BASE",
        "pixels_per_mm": round(ppm, 3),
        "sheet_acuity": round(float(acuity), 1),
        "crop_box_sheet_xyxy": [int(x1), int(y1), int(x2), int(y2)],
        "target_box_sheet_xyxy": [int(zx1), int(zy1), int(zx2), int(zy2)],
        "rel_target_box": rel_box,
        "base_xy_native": [round(p0_x, 1), round(p0_y, 1)],
        "stem_unit_xy": [round(ux, 4), round(uy, 4)],
        "zoom_fg_frac": round(fg_frac, 3),
        "crop_img": f"crops/{item_id}.jpg",
        "crop_raw_img": f"crops_raw/{item_id}.jpg",
        "zoom_img": f"zooms/{item_id}.jpg",
        "context_img": f"context/{item_id}.jpg",
        "l_delta": None,
        "is_abaxial_heur": 0,
    }


def main() -> None:
    pool_dir = PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_batch1"
    sp_root = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_batch1"
    reserve = load_unseen_reserve_catalogs(
        PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json"
    )

    manifest_p = pool_dir / "manifest.json"
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    leaf_items = [it for it in manifest["items"] if it["task_type"] == "leaf_lamina"]

    # Archive legacy crown axil labels cleanly (preserving user's verified leaf_lamina labels untouched!)
    backup_dir = pool_dir / "labels_legacy_crown_backup"
    vdir = pool_dir / "labels_verified"
    old_ax_labels = sorted(vdir.glob("axil__*.json"))
    if old_ax_labels:
        backup_dir.mkdir(parents=True, exist_ok=True)
        for fp in old_ax_labels:
            shutil.move(str(fp), str(backup_dir / fp.name))

    # Remove stale legacy axil images so directory stays clean
    for sub in ("crops", "crops_raw", "zooms", "context"):
        for fp in (pool_dir / sub).glob("axil__*.jpg"):
            fp.unlink()

    conn = sqlite3.connect(f"file:{PROJECT_ROOT / 'data' / 'plantmatics.sqlite'}?mode=ro", uri=True)
    try:
        inst_map = dict(conn.execute("SELECT catalogNumber, institutionCode FROM vouchers").fetchall())
        ppm_map = dict(conn.execute("SELECT catalogNumber, MAX(pixels_per_mm) FROM extracted_leaves WHERE pixels_per_mm IS NOT NULL GROUP BY catalogNumber").fetchall())
    finally:
        conn.close()

    sp_man = json.loads((sp_root / "manifest.json").read_text(encoding="utf-8"))
    tasks: List[Dict[str, Any]] = []
    for sh in sp_man["sheets"]:
        cat = str(sh["catalogNumber"])
        if cat in reserve:
            continue
        vp = sp_root / "labels_verified" / f"{sh['stem']}.json"
        if not vp.is_file():
            continue
        rec = json.loads(vp.read_text(encoding="utf-8"))
        intact = [s for s in rec.get("stems", []) if int(s.get("cls", 0)) == 0 and len(s.get("pts", [])) >= 2]
        if not intact:
            continue
        # Prefer interior, tallest intact stem whose BASE is clear of sheet edge
        def _rank_stem(s: Dict[str, Any]) -> tuple:
            bx, by = float(s["pts"][0][0]), float(s["pts"][0][1])
            edge_ok = 1 if (0.06 <= bx <= 0.94 and 0.06 <= by <= 0.94) else 0
            return (-edge_ok, -float(s.get("arc_cm") or 0.0))

        best = sorted(intact, key=_rank_stem)[0]
        sp_tag = str(sh["species"]).replace("Packera ", "P_")
        tasks.append({
            "item_id": f"axil_base__{sp_tag}__{cat}",
            "catalogNumber": cat,
            "species": str(sh["species"]),
            "institutionCode": str(inst_map.get(cat) or "UNK"),
            "source_image_path": str(sh["source_image_path"]),
            "image_path": str(Path(sh["source_image_path"]).relative_to(PROJECT_ROOT)),
            "sheet_w_cm": sh.get("sheet_w_cm"),
            "sheet_h_cm": sh.get("sheet_h_cm"),
            "pixels_per_mm": float(ppm_map.get(cat) or 10.0),
            "base_norm": best["pts"][0],
            "next_norm": best["pts"][1],
        })

    n_workers = resolve_max_workers(None, cap=16)
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        rendered = [r for r in ex.map(lambda t: _render_base_axil(t, pool_dir), tasks) if r is not None]

    rng = random.Random(42)
    rng.shuffle(rendered)
    items = leaf_items + rendered

    sp_summary: Dict[str, Dict[str, int]] = {}
    for it in items:
        s = sp_summary.setdefault(it["species"], {"leaf_lamina": 0, "basal_axil_crown": 0})
        s[it["task_type"]] += 1

    manifest.update({
        "n_total": len(items),
        "n_leaf_lamina": len(leaf_items),
        "n_basal_axil_crown": len(rendered),
        "axil_anchor_source": "packera_stem_pose_batch1_human_verified_BASE",
        "n_unique_institutions": len({it["institutionCode"] for it in items}),
        "species_summary": dict(sorted(sp_summary.items())),
        "items": items,
    })
    manifest_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    fg_vals = [float(r["zoom_fg_frac"]) for r in rendered]
    low_fg = sum(1 for v in fg_vals if v < 0.08)
    print(f"Rebuilt {len(rendered)} basal_axil_crown crops anchored on human-verified BASE (preserved {len(leaf_items)} leaf_lamina items, archived {len(old_ax_labels)} legacy axil labels).")
    print(f"  Zoom plant-foreground median={np.median(fg_vals):.2f} (p10={np.percentile(fg_vals,10):.2f}, p90={np.percentile(fg_vals,90):.2f}) | low-fg (<8%)={low_fg}/{len(rendered)}")


if __name__ == "__main__":
    main()
