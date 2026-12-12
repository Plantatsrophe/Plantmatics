#!/usr/bin/env python3
"""
Stage Priority 4 Model C Annotation Pool: Underground Habit Classifier
(`stage_packera_roots_model_c_pool.py`).

Uses the freshly generated R5 `plant_detector` (`Roots` class 7) +
`PackeraStemFieldNet` v1 (`BASE` coordinates & `is_cut_stem`) corpus cache
(`corpus_r5_stemfield_v1_cache.jsonl`) to stage `200` leak-free, full-resolution
underground-habit crops across all 15 Eastern NA Packera species:
  - `stoloniferous`       (surface runners / stolons connecting rosettes)
  - `creeping_rhizome`    (horizontal / ascending subterranean rhizome)
  - `erect_caudex_fibrous` (short vertical caudex + fibrous root tuft)
  - `annual_taproot`      (slender annual/biennial taproot or weak sparse roots)
  - `cut_absent`          (cut off above ground / rootless / obscured)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import sqlite3
import sys
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.run_gpu_corpus_r5_stemfield_v1 import DEFAULT_CACHE, DEFAULT_DB
from scripts.annotation_and_training.stage_packera_vestiture_model_d_pool import (
    _draw_scale_bar,
    _make_context_thumb,
    load_unseen_reserve_catalogs,
)
from scripts.core.config import resolve_max_workers

EASTERN_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)

# Balanced across all 5 underground habit guilds (total target = 200)
SPECIES_QUOTAS_C: Dict[str, int] = {
    "Packera obovata": 20,          # stoloniferous flagship
    "Packera aurea": 18,            # creeping rhizome flagship
    "Packera glabella": 18,         # annual taproot flagship
    "Packera tampicana": 14,        # annual taproot control
    "Packera anonyma": 15,          # erect caudex fibrous
    "Packera paupercula": 15,       # erect caudex / sub-rhizomatous / stoloniferous
    "Packera dubia": 15,            # erect caudex fibrous
    "Packera plattensis": 14,       # erect caudex / sub-stoloniferous
    "Packera schweinitziana": 14,   # creeping rhizome
    "Packera crawfordii": 12,       # ascending rhizome
    "Packera pauciflora": 12,       # short rhizome / caudex
    "Packera antennariifolia": 12,  # short branching caudex / stoloniferous
    "Packera indecora": 11,         # rhizome / caudex
    "Packera millefolium": 10,      # short caudex
    "Packera serpenticola": 10,     # serpentine caudex
}


def _compute_underground_roi(rec: Dict[str, Any], sw: int, sh: int, ppm: float) -> Tuple[int, int, int, int, List[List[float]]]:
    """Compute a wide physical underground ROI covering R5 Roots + intact/cut BASE collar."""
    r5_roots: List[Tuple[float, float, float, float]] = []
    for d in rec.get("r5_dets") or ():
        if int(d[5]) == 7:
            r5_roots.append((float(d[0]) * sw, float(d[1]) * sh, float(d[2]) * sw, float(d[3]) * sh))
    stems = rec.get("stems") or []
    intact_bases = [tuple(s["base_xy"]) for s in stems if not bool(s.get("is_cut_stem", False))]
    all_bases = [tuple(s["base_xy"]) for s in stems]

    pad_px = max(80.0, 28.0 * ppm)  # +2.8 cm margin around roots/base to show stolons & basal collar
    min_half = max(180.0, 65.0 * ppm)  # >= 13 x 13 cm field of view so horizontal stolons/rhizomes stay visible!

    if r5_roots:
        # Pick the primary root cluster (if multiple roots are within 14 cm, union them to capture stolon bridges!)
        r5_roots.sort(key=lambda b: -(b[2] - b[0]) * (b[3] - b[1]))
        anchor = r5_roots[0]
        ax, ay = 0.5 * (anchor[0] + anchor[2]), 0.5 * (anchor[1] + anchor[3])
        grp = [b for b in r5_roots if math.hypot(0.5 * (b[0] + b[2]) - ax, 0.5 * (b[1] + b[3]) - ay) <= 140.0 * ppm]
        x1 = min(b[0] for b in grp) - pad_px
        y1 = min(b[1] for b in grp) - pad_px * 1.15
        x2 = max(b[2] for b in grp) + pad_px
        y2 = max(b[3] for b in grp) + pad_px * 0.85
    elif intact_bases:
        bx, by = intact_bases[0]
        x1, y1, x2, y2 = bx - min_half, by - min_half * 0.85, bx + min_half, by + min_half * 1.15
    elif all_bases:
        bx, by = all_bases[0]
        x1, y1, x2, y2 = bx - min_half, by - min_half * 0.85, bx + min_half, by + min_half * 1.15
    else:
        # Lower half center fallback
        x1, y1, x2, y2 = 0.15 * sw, 0.52 * sh, 0.85 * sw, 0.96 * sh

    # Ensure square-ish minimum physical field of view (~13 cm) while capping runaway full-sheet boxes
    cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    hw = float(np.clip(0.5 * (x2 - x1), min_half, min(0.46 * sw, 115.0 * ppm)))
    hh = float(np.clip(0.5 * (y2 - y1), min_half, min(0.42 * sh, 105.0 * ppm)))
    ix1, iy1 = int(round(max(0.0, cx - hw))), int(round(max(0.0, cy - hh)))
    ix2, iy2 = int(round(min(float(sw), cx + hw))), int(round(min(float(sh), cy + hh)))
    # Store relative root boxes inside ROI for optional UI box overlay
    rel_roots = []
    for rx1, ry1, rx2, ry2 in r5_roots:
        if rx2 >= ix1 and rx1 <= ix2 and ry2 >= iy1 and ry1 <= iy2:
            rel_roots.append([
                round(max(0.0, (rx1 - ix1) / max(1, ix2 - ix1)), 4),
                round(max(0.0, (ry1 - iy1) / max(1, iy2 - iy1)), 4),
                round(min(1.0, (rx2 - ix1) / max(1, ix2 - ix1)), 4),
                round(min(1.0, (ry2 - iy1) / max(1, iy2 - iy1)), 4),
            ])
    return ix1, iy1, ix2, iy2, rel_roots


def _render_root_item(task: Dict[str, Any], out_dir: Path) -> Optional[Dict[str, Any]]:
    cv2.setNumThreads(1)
    img_p = PROJECT_ROOT / str(task["image_path"])
    if not img_p.is_file():
        return None
    sheet = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if sheet is None or sheet.size == 0:
        return None
    sh, sw = sheet.shape[:2]
    ppm = float(task["pixels_per_mm"])
    ix1, iy1, ix2, iy2, rel_roots = _compute_underground_roi(task["pred"], sw, sh, ppm)
    crop = sheet[iy1:iy2, ix1:ix2]
    if crop.size == 0 or min(crop.shape[:2]) < 120:
        return None

    # Center zoom (5.5 x 5.5 cm) focused on the root crown / rhizome body
    cx, cy = (ix1 + ix2) // 2, (iy1 + iy2) // 2
    zh = max(140, min(int(round(28.0 * ppm)), min(sw, sh) // 4))
    zx1, zy1 = max(0, cx - zh), max(0, cy - zh)
    zx2, zy2 = min(sw, cx + zh), min(sh, cy + zh)
    zoom = sheet[zy1:zy2, zx1:zx2]

    disp_crop = crop
    disp_ppm = ppm
    if max(disp_crop.shape[:2]) > 1080:
        sc = 1080.0 / float(max(disp_crop.shape[:2]))
        disp_crop = cv2.resize(disp_crop, (max(64, int(round(disp_crop.shape[1] * sc))), max(64, int(round(disp_crop.shape[0] * sc)))), interpolation=cv2.INTER_AREA)
        disp_ppm = ppm * sc

    disp_zoom = zoom
    zoom_ppm = ppm
    if max(disp_zoom.shape[:2]) > 640:
        sc_z = 640.0 / float(max(disp_zoom.shape[:2]))
        disp_zoom = cv2.resize(disp_zoom, (max(64, int(round(disp_zoom.shape[1] * sc_z))), max(64, int(round(disp_zoom.shape[0] * sc_z)))), interpolation=cv2.INTER_AREA)
        zoom_ppm = ppm * sc_z

    item_id = str(task["item_id"])
    cv2.imwrite(str(out_dir / "crops" / f"{item_id}.jpg"), _draw_scale_bar(disp_crop, disp_ppm, bar_mm=20.0), [int(cv2.IMWRITE_JPEG_QUALITY), 94])
    cv2.imwrite(str(out_dir / "crops_raw" / f"{item_id}.jpg"), crop, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    cv2.imwrite(str(out_dir / "zooms" / f"{item_id}.jpg"), _draw_scale_bar(disp_zoom, zoom_ppm, bar_mm=10.0), [int(cv2.IMWRITE_JPEG_QUALITY), 94])
    cv2.imwrite(str(out_dir / "context" / f"{item_id}.jpg"), _make_context_thumb(sheet, (ix1, iy1, ix2, iy2), max_h=760), [int(cv2.IMWRITE_JPEG_QUALITY), 88])

    return {
        "item_id": item_id,
        "catalogNumber": str(task["catalogNumber"]),
        "species": str(task["species"]),
        "institutionCode": str(task["institutionCode"]),
        "image_path": str(task["image_path"]),
        "pixels_per_mm": round(ppm, 3),
        "roi_sheet_xyxy": [ix1, iy1, ix2, iy2],
        "rel_root_boxes": rel_roots,
        "n_r5_roots": int(task["n_r5_roots"]),
        "has_cut_stem": bool(task["has_cut_stem"]),
        "crop_img": f"crops/{item_id}.jpg",
        "crop_raw_img": f"crops_raw/{item_id}.jpg",
        "zoom_img": f"zooms/{item_id}.jpg",
        "context_img": f"context/{item_id}.jpg",
    }


def stage_model_c_pool(
    db_path: Path,
    cache_jsonl: Path,
    reserve_json: Path,
    out_dir: Path,
    *,
    seed: int = 42,
    workers: int = 16,
) -> Dict[str, Any]:
    rng = random.Random(seed)
    reserve = load_unseen_reserve_catalogs(reserve_json)
    if len(reserve) < 100:
        raise RuntimeError(f"Expected >= 100 reserve sheets, got {len(reserve)}")

    for sub in ("crops", "crops_raw", "zooms", "context", "labels_verified"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    # Load R5+StemFieldNet corpus cache
    cache: Dict[str, Dict[str, Any]] = {}
    with cache_jsonl.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            cache[str(r["catalogNumber"])] = r

    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        ph = ",".join("?" for _ in EASTERN_15)
        rows = conn.execute(
            f"""
            SELECT v.catalogNumber, v.species_standardized AS species, v.institutionCode, v.image_path,
                   v.determiner_tier
            FROM vouchers v
            WHERE v.species_standardized IN ({ph})
              AND v.determiner_tier IN ('Tier_1_Gold', 'Tier_2_Silver')
              AND v.image_path IS NOT NULL
            """,
            EASTERN_15,
        ).fetchall()
    finally:
        conn.close()

    by_sp: Dict[str, List[Dict[str, Any]]] = {sp: [] for sp in EASTERN_15}
    for r in rows:
        cat = str(r["catalogNumber"])
        if cat in reserve or cat not in cache:
            continue
        pred = cache[cat]
        ppm = pred.get("pixels_per_mm")
        if not pred.get("is_calibrated_mm") or ppm is None or float(ppm) < 7.0:
            continue
        r5_roots = [d for d in (pred.get("r5_dets") or ()) if int(d[5]) == 7]
        stems = pred.get("stems") or []
        all_cut = bool(stems) and all(bool(s.get("is_cut_stem", False)) for s in stems)
        by_sp[str(r["species"])].append({
            "catalogNumber": cat,
            "species": str(r["species"]),
            "institutionCode": str(r["institutionCode"] or "UNK"),
            "image_path": str(r["image_path"]),
            "pixels_per_mm": float(ppm),
            "n_r5_roots": len(r5_roots),
            "has_cut_stem": all_cut or (len(r5_roots) == 0),
            "pred": pred,
        })

    # Per species: ~85% sheets WITH R5 Roots (stratified across single-root + multi-root/wide-root) + ~15% cut/rootless controls
    tasks: List[Dict[str, Any]] = []
    for sp in EASTERN_15:
        quota = SPECIES_QUOTAS_C[sp]
        cands = by_sp[sp]
        with_rt = [c for c in cands if c["n_r5_roots"] >= 1]
        multi_rt = [c for c in with_rt if c["n_r5_roots"] >= 2]
        single_rt = [c for c in with_rt if c["n_r5_roots"] == 1]
        no_rt = [c for c in cands if c["n_r5_roots"] == 0]
        for lst in (multi_rt, single_rt, no_rt):
            rng.shuffle(lst)

        picked: List[Dict[str, Any]] = []
        used_c: Set[str] = set()
        inst_c: Dict[str, int] = {}

        def _pick_from(src: Sequence[Dict[str, Any]], target_n: int) -> None:
            got = 0
            for cap in (1, 2, 4, 99):
                for c in src:
                    if got >= target_n or len(picked) >= quota:
                        return
                    cat = c["catalogNumber"]
                    ins = c["institutionCode"]
                    if cat in used_c or inst_c.get(ins, 0) >= cap:
                        continue
                    picked.append(c); used_c.add(cat); inst_c[ins] = inst_c.get(ins, 0) + 1; got += 1

        _pick_from(multi_rt, max(2, quota // 3))
        _pick_from(single_rt, max(2, quota - len(picked) - max(1, quota // 7)))
        _pick_from(no_rt, max(1, quota // 7))
        _pick_from(with_rt + no_rt, quota - len(picked))

        sp_tag = sp.replace("Packera ", "P_")
        for c in picked[:quota]:
            c_out = dict(c)
            c_out["item_id"] = f"root__{sp_tag}__{c['catalogNumber']}"
            tasks.append(c_out)

    n_workers = resolve_max_workers(workers, cap=16)
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        rendered = [r for r in ex.map(lambda t: _render_root_item(t, out_dir), tasks) if r is not None]

    rng.shuffle(rendered)
    overlap = {it["catalogNumber"] for it in rendered} & reserve
    if overlap:
        raise RuntimeError(f"Reserve leak detected: {sorted(overlap)[:5]}")

    sp_cnt: Dict[str, int] = {}
    for it in rendered:
        sp_cnt[it["species"]] = sp_cnt.get(it["species"], 0) + 1

    manifest = {
        "batch": "packera_roots_model_c_batch1",
        "classes": ["stoloniferous", "creeping_rhizome", "erect_caudex_fibrous", "annual_taproot", "cut_absent"],
        "excluded_reserve_count": len(reserve),
        "n_total": len(rendered),
        "n_unique_institutions": len({it["institutionCode"] for it in rendered}),
        "species_summary": dict(sorted(sp_cnt.items())),
        "items": rendered,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Priority 4 Model C underground habit annotation pool.")
    ap.add_argument("--db-path", type=Path, default=DEFAULT_DB)
    ap.add_argument("--cache-jsonl", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--reserve", type=Path, default=PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json")
    ap.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_batch1")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("-j", "--threads", type=int, default=16)
    args = ap.parse_args()
    m = stage_model_c_pool(args.db_path, args.cache_jsonl, args.reserve, args.out_dir, seed=args.seed, workers=args.threads)
    print(f"Staged Model C pool -> {args.out_dir}")
    print(f"  Total={m['n_total']} | Institutions={m['n_unique_institutions']} | Reserve excluded={m['excluded_reserve_count']}")
    for sp, n in m["species_summary"].items():
        print(f"    {sp:26s} n={n:2d}")


if __name__ == "__main__":
    main()
