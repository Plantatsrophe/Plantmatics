#!/usr/bin/env python3
"""
Stage Priority 3 Model D Annotation Pool: Foliar Vestiture, Adaxial/Abaxial
Surface & Basal-Axil Wool (`stage_packera_vestiture_model_d_pool.py`).

Extracts a leak-free (zero overlap with the frozen 114-sheet unseen reserve),
resolution- & optical-acuity-gated, multi-institution stratified pool of:
  - 220 full-resolution native `leaf_lamina` crops (+ 1:1 macro interior zoom + sheet context)
  - 100 full-resolution native `basal_axil_crown` 4.5x4.5 cm crops (+ 2.2x2.2 cm macro zoom + sheet context)
across all 15 Eastern NA Packera species plus tomentose control Packera cana.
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

from scripts.core.config import resolve_max_workers
from scripts.vision.step02_vestiture_resolution_gate import compute_sheet_optical_acuity

EASTERN_15_PLUS_CANA: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana", "Packera cana",
)

# Per-species target counts (leaf_lamina, basal_axil_crown) — balanced across vestiture guilds
SPECIES_QUOTAS: Dict[str, Tuple[int, int]] = {
    "Packera antennariifolia": (20, 8), "Packera dubia": (20, 9), "Packera plattensis": (20, 9),
    "Packera anonyma": (16, 9), "Packera paupercula": (16, 9), "Packera aurea": (16, 8),
    "Packera obovata": (16, 8), "Packera schweinitziana": (14, 7), "Packera glabella": (14, 6),
    "Packera pauciflora": (12, 5), "Packera crawfordii": (12, 5), "Packera tampicana": (12, 4),
    "Packera serpenticola": (10, 4), "Packera indecora": (10, 4), "Packera millefolium": (10, 3),
    "Packera cana": (12, 4),
}


def load_unseen_reserve_catalogs(reserve_json: Path) -> Set[str]:
    """Load all catalogNumbers from the frozen 114-sheet unseen test reserve."""
    out: Set[str] = set()
    if not reserve_json.is_file():
        return out
    raw = json.loads(reserve_json.read_text(encoding="utf-8"))
    seq = [x for v in raw.values() if isinstance(v, list) for x in v] if isinstance(raw, dict) else (raw if isinstance(raw, list) else [])
    for item in seq:
        if isinstance(item, dict) and item.get("catalogNumber"):
            out.add(str(item["catalogNumber"]).strip())
        elif isinstance(item, str):
            out.add(item.strip())
    return out


def _draw_scale_bar(img_bgr: np.ndarray, ppm: float, bar_mm: float = 10.0) -> np.ndarray:
    """Draw a subtle crisp physical scale bar in the lower-right corner."""
    out = img_bgr.copy()
    h, w = out.shape[:2]
    bar_px = int(round(bar_mm * ppm))
    if bar_px < 16 or bar_px > int(0.45 * w):
        bar_mm = 5.0
        bar_px = int(round(bar_mm * ppm))
    if bar_px < 12 or bar_px > int(0.50 * w):
        return out
    pad = max(10, int(0.025 * min(h, w)))
    x2, y2 = w - pad, h - pad
    x1, y1 = max(pad, x2 - bar_px), max(pad, y2 - 6)
    cv2.rectangle(out, (x1 - 4, y1 - 22), (x2 + 4, y2 + 4), (15, 18, 22), -1)
    cv2.rectangle(out, (x1, y1), (x2, y2), (240, 248, 255), -1)
    label = f"{int(bar_mm)} mm" if bar_mm < 10 else f"{int(bar_mm // 10)} cm"
    cv2.putText(out, label, (x1, y1 - 6), cv2.FONT_HERSHEY_SIMPLEX, 0.48, (240, 248, 255), 1, cv2.LINE_AA)
    return out


def _make_context_thumb(
    sheet_bgr: np.ndarray,
    box_xyxy: Tuple[int, int, int, int],
    max_h: int = 720,
) -> np.ndarray:
    """Build a crisp sheet context thumbnail with a cyan locator rectangle."""
    sh, sw = sheet_bgr.shape[:2]
    sc = min(1.0, float(max_h) / float(max(sh, 1)))
    nw, nh = max(64, int(round(sw * sc))), max(64, int(round(sh * sc)))
    thumb = cv2.resize(sheet_bgr, (nw, nh), interpolation=cv2.INTER_AREA)
    x1, y1, x2, y2 = [int(round(v * sc)) for v in box_xyxy]
    cv2.rectangle(thumb, (max(0, x1), max(0, y1)), (min(nw - 1, x2), min(nh - 1, y2)), (255, 230, 0), 3)
    return thumb


def _select_stratified_leaves(
    rows: Sequence[Dict[str, Any]],
    quota: int,
    rng: random.Random,
) -> List[Dict[str, Any]]:
    """Select up to `quota` leaves (1 per voucher), diversified across institutions, zone, and lightness quantiles."""
    if not rows or quota <= 0:
        return []
    by_vouch: Dict[str, List[Dict[str, Any]]] = {}
    for r in rows:
        by_vouch.setdefault(str(r["catalogNumber"]), []).append(r)

    # Pick one strong representative leaf per voucher (preferring abaxial-flagged or crisp medium-large blades)
    v_reps: List[Dict[str, Any]] = []
    for cat, l_list in by_vouch.items():
        l_sorted = sorted(
            l_list,
            key=lambda d: (
                -int(d.get("is_abaxial_pressed_leaf") or 0),
                -min(float(d.get("pixels_per_mm") or 0.0), 18.0),
                -float(d.get("box_min_dim") or 0.0),
            ),
        )
        # Rotate between basal and cauline occasionally so cauline leaves enter pool (~25%)
        caul = [d for d in l_sorted if d.get("leaf_zone") == "cauline"]
        basal = [d for d in l_sorted if d.get("leaf_zone") != "cauline"]
        if caul and rng.random() < 0.25:
            v_reps.append(caul[0])
        elif basal:
            v_reps.append(basal[0])
        else:
            v_reps.append(l_sorted[0])

    # Sort by brightness delta so we draw across dark (adaxial), mid, and bright (tomentose/abaxial/pale-scanner) quantiles
    v_reps.sort(key=lambda d: (float(d.get("l_delta") if d.get("l_delta") is not None else -35.0), str(d["catalogNumber"])))
    n_v = len(v_reps)
    if n_v <= quota:
        return v_reps

    # Split into 3 lightness terciles + force-include top abaxial heuristic hits
    picked: List[Dict[str, Any]] = []
    used_cats: Set[str] = set()
    inst_counts: Dict[str, int] = {}

    def _try_add(cand: Dict[str, Any], max_per_inst: int) -> bool:
        cat = str(cand["catalogNumber"])
        inst = str(cand.get("institutionCode") or "UNK")
        if cat in used_cats or inst_counts.get(inst, 0) >= max_per_inst:
            return False
        picked.append(cand)
        used_cats.add(cat)
        inst_counts[inst] = inst_counts.get(inst, 0) + 1
        return True

    # 1. Include up to 25% of quota from heuristic abaxial candidates first
    abax_cands = [d for d in v_reps if int(d.get("is_abaxial_pressed_leaf") or 0) == 1]
    rng.shuffle(abax_cands)
    for c in abax_cands[: max(2, quota // 4)]:
        _try_add(c, max_per_inst=2)

    # 2. Round-robin across bright, mid, dark lightness terciles with institution diversity cap
    t1, t2 = n_v // 3, (2 * n_v) // 3
    terciles = [v_reps[t2:], v_reps[t1:t2], v_reps[:t1]]
    for tc in terciles:
        rng.shuffle(tc)
    for cap in (1, 2, 4, 99):
        progressed = True
        while len(picked) < quota and progressed:
            progressed = False
            for tc in terciles:
                if len(picked) >= quota:
                    break
                for c in tc:
                    if _try_add(c, max_per_inst=cap):
                        progressed = True
                        break
        if len(picked) >= quota:
            break
    return picked[:quota]


def _select_stratified_axils(
    rows: Sequence[Dict[str, Any]],
    quota: int,
    rng: random.Random,
    prefer_disjoint_cats: Set[str],
) -> List[Dict[str, Any]]:
    """Select up to `quota` basal-crown / petiole-axil crops diversified by institution."""
    if not rows or quota <= 0:
        return []
    by_vouch: Dict[str, Dict[str, Any]] = {}
    for r in rows:
        cat = str(r["catalogNumber"])
        if cat not in by_vouch or float(r.get("pixels_per_mm") or 0.0) > float(by_vouch[cat].get("pixels_per_mm") or 0.0):
            by_vouch[cat] = r
    cands = list(by_vouch.values())
    rng.shuffle(cands)
    # Prefer sheets not already in leaf pool first (still allow if small species), highest ppm first within tier
    cands.sort(key=lambda d: (1 if str(d["catalogNumber"]) in prefer_disjoint_cats else 0, -min(float(d.get("pixels_per_mm") or 0.0), 16.0)))
    picked: List[Dict[str, Any]] = []
    used: Set[str] = set()
    inst_cnt: Dict[str, int] = {}
    for cap in (1, 2, 4, 99):
        for c in cands:
            if len(picked) >= quota:
                break
            cat = str(c["catalogNumber"])
            inst = str(c.get("institutionCode") or "UNK")
            if cat in used or inst_cnt.get(inst, 0) >= cap:
                continue
            picked.append(c)
            used.add(cat)
            inst_cnt[inst] = inst_cnt.get(inst, 0) + 1
    return picked[:quota]


def _render_item_assets(task: Dict[str, Any], out_dir: Path) -> Optional[Dict[str, Any]]:
    """Extract native full-res crop, 1:1 macro zoom, and context thumbnail for one leaf or axil item."""
    cv2.setNumThreads(1)
    img_p = PROJECT_ROOT / str(task["image_path"])
    if not img_p.is_file():
        return None
    sheet = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if sheet is None or sheet.size == 0:
        return None
    sh, sw = sheet.shape[:2]
    ppm = float(task["pixels_per_mm"])
    acuity = compute_sheet_optical_acuity(sheet, ppm)
    if not math.isfinite(acuity) or acuity < 110.0:
        return None

    item_id = str(task["item_id"])
    task_type = str(task["task_type"])

    if task_type == "leaf_lamina":
        bx1, by1, bx2, by2 = int(task["bbox_x1"]), int(task["bbox_y1"]), int(task["bbox_x2"]), int(task["bbox_y2"])
        bw, bh = max(1, bx2 - bx1), max(1, by2 - by1)
        pad_x, pad_y = max(24, int(round(0.24 * bw))), max(24, int(round(0.24 * bh)))
        x1, y1 = max(0, bx1 - pad_x), max(0, by1 - pad_y)
        x2, y2 = min(sw, bx2 + pad_x), min(sh, by2 + pad_y)
        crop = sheet[y1:y2, x1:x2]
        if crop.size == 0 or min(crop.shape[:2]) < 80:
            return None
        # Relative target box inside crop (for optional overlay toggle in UI)
        rel_box = [
            round((bx1 - x1) / max(1, x2 - x1), 4),
            round((by1 - y1) / max(1, y2 - y1), 4),
            round((bx2 - x1) / max(1, x2 - x1), 4),
            round((by2 - y1) / max(1, y2 - y1), 4),
        ]
        # Native 1:1 macro interior zoom (up to 420x420 px around lamina center, never downscaled!)
        cx, cy = (bx1 + bx2) // 2, (by1 + by2) // 2
        z_half = max(110, min(220, int(round(max(bw, bh) * 0.42))))
        zx1, zy1 = max(0, cx - z_half), max(0, cy - z_half)
        zx2, zy2 = min(sw, cx + z_half), min(sh, cy + z_half)
        zoom = sheet[zy1:zy2, zx1:zx2]
        ctx_box = (bx1, by1, bx2, by2)
    else:
        # 4.5 x 4.5 cm physical crop around basal crown / petiole axil
        cx, cy = int(round(float(task["crown_x"]))), int(round(float(task["crown_y"])))
        half_px = max(140, min(int(round(22.5 * ppm)), min(sw, sh) // 3))
        x1, y1 = max(0, cx - half_px), max(0, cy - half_px)
        x2, y2 = min(sw, cx + half_px), min(sh, cy + half_px)
        crop = sheet[y1:y2, x1:x2]
        if crop.size == 0 or min(crop.shape[:2]) < 120:
            return None
        z_half = max(110, min(230, int(round(11.0 * ppm))))
        zx1, zy1 = max(0, cx - z_half), max(0, cy - z_half)
        zx2, zy2 = min(sw, cx + z_half), min(sh, cy + z_half)
        zoom = sheet[zy1:zy2, zx1:zx2]
        rel_box = [
            round((zx1 - x1) / max(1, x2 - x1), 4),
            round((zy1 - y1) / max(1, y2 - y1), 4),
            round((zx2 - x1) / max(1, x2 - x1), 4),
            round((zy2 - y1) / max(1, y2 - y1), 4),
        ]
        ctx_box = (x1, y1, x2, y2)

    # Cap display crop max edge at 1024 px while keeping native zoom 1:1 untouched!
    disp_crop = crop
    disp_ppm = ppm
    if max(disp_crop.shape[:2]) > 1024:
        sc = 1024.0 / float(max(disp_crop.shape[:2]))
        disp_crop = cv2.resize(disp_crop, (max(64, int(round(disp_crop.shape[1] * sc))), max(64, int(round(disp_crop.shape[0] * sc)))), interpolation=cv2.INTER_AREA)
        disp_ppm = ppm * sc

    disp_crop_bar = _draw_scale_bar(disp_crop, disp_ppm, bar_mm=10.0)
    zoom_bar = _draw_scale_bar(zoom, ppm, bar_mm=5.0)
    ctx_thumb = _make_context_thumb(sheet, ctx_box, max_h=720)

    cv2.imwrite(str(out_dir / "crops" / f"{item_id}.jpg"), disp_crop_bar, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    cv2.imwrite(str(out_dir / "crops_raw" / f"{item_id}.jpg"), crop, [int(cv2.IMWRITE_JPEG_QUALITY), 96])
    cv2.imwrite(str(out_dir / "zooms" / f"{item_id}.jpg"), zoom_bar, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    cv2.imwrite(str(out_dir / "context" / f"{item_id}.jpg"), ctx_thumb, [int(cv2.IMWRITE_JPEG_QUALITY), 88])

    return {
        "item_id": item_id,
        "task_type": task_type,
        "catalogNumber": str(task["catalogNumber"]),
        "species": str(task["species"]),
        "institutionCode": str(task.get("institutionCode") or "UNK"),
        "image_path": str(task["image_path"]),
        "leaf_id": task.get("leaf_id"),
        "plant_individual_id": task.get("plant_individual_id"),
        "leaf_zone": task.get("leaf_zone"),
        "pixels_per_mm": round(ppm, 3),
        "sheet_acuity": round(float(acuity), 1),
        "crop_box_sheet_xyxy": [int(x1), int(y1), int(x2), int(y2)],
        "target_box_sheet_xyxy": [int(v) for v in ctx_box],
        "rel_target_box": rel_box,
        "crop_img": f"crops/{item_id}.jpg",
        "crop_raw_img": f"crops_raw/{item_id}.jpg",
        "zoom_img": f"zooms/{item_id}.jpg",
        "context_img": f"context/{item_id}.jpg",
        "l_delta": task.get("l_delta"),
        "is_abaxial_heur": int(task.get("is_abaxial_pressed_leaf") or 0),
    }


def stage_pool(
    db_path: Path,
    reserve_json: Path,
    out_dir: Path,
    *,
    seed: int = 42,
    workers: int = 0,
) -> Dict[str, Any]:
    """Query canonical SQLite, exclude unseen reserve, and render Model D annotation assets in parallel."""
    rng = random.Random(seed)
    reserve = load_unseen_reserve_catalogs(reserve_json)
    if len(reserve) < 100:
        raise RuntimeError(f"Expected >= 100 reserve vouchers in {reserve_json}, found {len(reserve)}")

    for sub in ("crops", "crops_raw", "zooms", "context", "labels_verified"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        ph = ",".join("?" for _ in EASTERN_15_PLUS_CANA)
        leaf_rows_raw = conn.execute(
            f"""
            SELECT v.catalogNumber, v.species_standardized AS species, v.institutionCode, v.image_path,
                   el.leaf_id, el.plant_individual_id, el.leaf_zone, el.pixels_per_mm,
                   el.bbox_x1, el.bbox_y1, el.bbox_x2, el.bbox_y2,
                   el.blade_cie_l_sheet_delta AS l_delta, el.is_abaxial_pressed_leaf
            FROM vouchers v
            JOIN extracted_leaves el ON el.catalogNumber = v.catalogNumber
            WHERE v.species_standardized IN ({ph})
              AND v.determiner_tier IN ('Tier_1_Gold', 'Tier_2_Silver')
              AND el.efa_qc_pass = 1
              AND el.pixels_per_mm >= 10.0
              AND el.bbox_x2 > el.bbox_x1 + 90
              AND el.bbox_y2 > el.bbox_y1 + 90
            """,
            EASTERN_15_PLUS_CANA,
        ).fetchall()

        axil_rows_raw = conn.execute(
            f"""
            SELECT v.catalogNumber, v.species_standardized AS species, v.institutionCode, v.image_path,
                   pi.plant_individual_id, pi.crown_x, pi.crown_y,
                   MAX(el.pixels_per_mm) AS pixels_per_mm
            FROM vouchers v
            JOIN plant_individuals pi ON pi.catalogNumber = v.catalogNumber
            JOIN extracted_leaves el ON el.catalogNumber = v.catalogNumber
            WHERE v.species_standardized IN ({ph})
              AND v.determiner_tier IN ('Tier_1_Gold', 'Tier_2_Silver')
              AND pi.crown_x IS NOT NULL AND pi.crown_y IS NOT NULL
              AND el.pixels_per_mm >= 10.0
            GROUP BY v.catalogNumber, pi.plant_individual_id
            """,
            EASTERN_15_PLUS_CANA,
        ).fetchall()
    finally:
        conn.close()

    leaves_by_sp: Dict[str, List[Dict[str, Any]]] = {sp: [] for sp in EASTERN_15_PLUS_CANA}
    for r in leaf_rows_raw:
        d = dict(r)
        if str(d["catalogNumber"]) in reserve:
            continue
        d["box_min_dim"] = min(int(d["bbox_x2"]) - int(d["bbox_x1"]), int(d["bbox_y2"]) - int(d["bbox_y1"]))
        leaves_by_sp[str(d["species"])].append(d)

    axils_by_sp: Dict[str, List[Dict[str, Any]]] = {sp: [] for sp in EASTERN_15_PLUS_CANA}
    for r in axil_rows_raw:
        d = dict(r)
        if str(d["catalogNumber"]) in reserve:
            continue
        axils_by_sp[str(d["species"])].append(d)

    # Oversample slightly (1.35x) before optical acuity gate so target quota is met cleanly
    leaf_tasks: List[Dict[str, Any]] = []
    axil_tasks: List[Dict[str, Any]] = []
    leaf_cats_used: Set[str] = set()
    for sp in EASTERN_15_PLUS_CANA:
        q_l, q_a = SPECIES_QUOTAS[sp]
        sp_tag = sp.replace("Packera ", "P_")
        picked_l = _select_stratified_leaves(leaves_by_sp[sp], int(math.ceil(q_l * 1.45)), rng)
        for c in picked_l:
            leaf_cats_used.add(str(c["catalogNumber"]))
            c_out = dict(c)
            c_out["task_type"] = "leaf_lamina"
            c_out["item_id"] = f"leaf__{sp_tag}__{c['catalogNumber']}__L{int(c['leaf_id'])}"
            c_out["target_quota"] = q_l
            leaf_tasks.append(c_out)
        picked_a = _select_stratified_axils(axils_by_sp[sp], int(math.ceil(q_a * 1.45)), rng, leaf_cats_used)
        for c in picked_a:
            c_out = dict(c)
            c_out["task_type"] = "basal_axil_crown"
            c_out["item_id"] = f"axil__{sp_tag}__{c['catalogNumber']}__P{int(c['plant_individual_id'])}"
            c_out["target_quota"] = q_a
            axil_tasks.append(c_out)

    all_tasks = leaf_tasks + axil_tasks
    n_workers = resolve_max_workers(workers if workers > 0 else None, cap=16)
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        rendered = list(ex.map(lambda t: _render_item_assets(t, out_dir), all_tasks))

    # Trim each (task_type, species) cleanly back to exact SPECIES_QUOTAS and clean excess files
    kept_by_key: Dict[Tuple[str, str], List[Dict[str, Any]]] = {}
    dropped_ids: List[str] = []
    for rec in rendered:
        if rec is None:
            continue
        sp = str(rec["species"])
        tt = str(rec["task_type"])
        lim = SPECIES_QUOTAS[sp][0 if tt == "leaf_lamina" else 1]
        bucket = kept_by_key.setdefault((tt, sp), [])
        if len(bucket) < lim:
            bucket.append(rec)
        else:
            dropped_ids.append(str(rec["item_id"]))

    for did in dropped_ids:
        for sub in ("crops", "crops_raw", "zooms", "context"):
            fp = out_dir / sub / f"{did}.jpg"
            if fp.is_file():
                fp.unlink()

    # Interleave deterministically across species (blind labeling order!) with leaf_lamina first, then basal_axil_crown
    leaf_items = [it for (tt, _), lst in sorted(kept_by_key.items()) if tt == "leaf_lamina" for it in lst]
    axil_items = [it for (tt, _), lst in sorted(kept_by_key.items()) if tt == "basal_axil_crown" for it in lst]
    rng.shuffle(leaf_items)
    rng.shuffle(axil_items)
    items = leaf_items + axil_items

    overlap = {it["catalogNumber"] for it in items} & reserve
    if overlap:
        raise RuntimeError(f"Reserve leakage detected: {sorted(overlap)[:5]}")

    sp_summary: Dict[str, Dict[str, int]] = {}
    for it in items:
        s = sp_summary.setdefault(it["species"], {"leaf_lamina": 0, "basal_axil_crown": 0})
        s[it["task_type"]] += 1

    manifest = {
        "batch": "packera_vestiture_model_d_batch1",
        "excluded_reserve_count": len(reserve),
        "n_total": len(items),
        "n_leaf_lamina": len(leaf_items),
        "n_basal_axil_crown": len(axil_items),
        "n_unique_institutions": len({it["institutionCode"] for it in items}),
        "species_summary": dict(sorted(sp_summary.items())),
        "items": items,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Priority 3 Model D foliar vestiture & surface pool.")
    ap.add_argument("--db", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--reserve", type=Path, default=PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json")
    ap.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_batch1")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("-j", "--threads", type=int, default=0)
    args = ap.parse_args()
    m = stage_pool(args.db, args.reserve, args.out_dir, seed=args.seed, workers=args.threads)
    print(f"Staged Model D pool -> {args.out_dir}")
    print(f"  Total={m['n_total']} (leaf_lamina={m['n_leaf_lamina']}, basal_axil_crown={m['n_basal_axil_crown']}) | Institutions={m['n_unique_institutions']} | Reserve excluded={m['excluded_reserve_count']}")
    for sp, cnts in m["species_summary"].items():
        print(f"    {sp:26s} leaf={cnts['leaf_lamina']:2d}  axil={cnts['basal_axil_crown']:2d}")


if __name__ == "__main__":
    main()
