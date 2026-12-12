#!/usr/bin/env python3
"""
Stage Priority 2 (Option A) Whole-Sheet Stem Polyline Pose annotation pool
(`120` calibrated Eastern NA flowering sheets across all 15 species) for
`YOLO26-pose` (`2` classes: `stem_intact`, `stem_cut`; `16` arc-length spine
keypoints `stem_base` -> `apex_head`).

Uses the deployed Round 5 `plant_detector` (`r5_soup_5050`) + cached UNet++
`specimen_mask` + `compute_geodesic_plant_heights_on_sheet()` to pre-populate
clean Douglas-Peucker editable draft polylines and R5 organ reference overlays,
while strictly excluding all `114` permanently frozen unseen reserve sheets.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_text, open_sqlite_readonly
from scripts.vision.lm3_data_loader import _CALIBRATED_SCALE_SOURCES
from scripts.vision.step02_geodesic_plant_height import compute_geodesic_plant_heights_on_sheet

EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)
STEM_CLASSES: Tuple[str, ...] = ("stem_intact", "stem_cut")
N_SPINE_KPTS = 16

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_LM3_DB = PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite"
DEFAULT_STEM_MAP = PROJECT_ROOT / "data" / "lm3_project" / "stem_to_catalog.json"
DEFAULT_RESERVE = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json"
DEFAULT_R5_PT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5" / "exported_r5_soup_5050" / "plant_detector" / "best.pt"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_batch1"


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _norm_species(sp: str) -> str:
    s = str(sp or "").strip()
    return "Packera millefolium" if s == "Packera millefolia" else s


def _safe_stem(species: str, catalog: str) -> str:
    sp = species.replace("Packera ", "P_").replace(" ", "_")
    cat = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in str(catalog).strip())
    return f"{sp}__{cat}"


def _resolve_img_path(working_path: Optional[str], original_path: Optional[str], raw_ip: Optional[str]) -> Optional[Path]:
    for cand_s in (working_path, original_path, raw_ip):
        if not cand_s:
            continue
        for p in (Path(str(cand_s)), PROJECT_ROOT / str(cand_s)):
            if p.is_file():
                return p
    return None


def resample_polyline_uniform(pts: Sequence[Sequence[float]], n_kpts: int = N_SPINE_KPTS) -> List[List[float]]:
    """Resample a 2D normalized polyline uniformly by arc length to `n_kpts` ordered points."""
    arr = np.asarray(pts, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] < 2:
        return []
    segs = np.hypot(np.diff(arr[:, 0]), np.diff(arr[:, 1]))
    cum = np.concatenate([[0.0], np.cumsum(segs)])
    total = float(cum[-1])
    if total < 1e-6:
        return [[round(float(arr[0, 0]), 6), round(float(arr[0, 1]), 6)] for _ in range(n_kpts)]
    targets = np.linspace(0.0, total, n_kpts)
    xs = np.interp(targets, cum, arr[:, 0])
    ys = np.interp(targets, cum, arr[:, 1])
    return [[round(float(np.clip(x, 0.0, 1.0)), 6), round(float(np.clip(y, 0.0, 1.0)), 6)] for x, y in zip(xs, ys)]


def polyline_metrics_cm(pts: Sequence[Sequence[float]], sheet_w_cm: Optional[float], sheet_h_cm: Optional[float]) -> Dict[str, Any]:
    """Compute physical arc length, straight chord, tortuosity, and bend flag in cm."""
    if len(pts) < 2:
        return {"arc_cm": None, "straight_cm": None, "tortuosity": 1.0, "is_bent_stem": False}
    arr = np.asarray(pts, dtype=np.float64)
    sw = float(sheet_w_cm) if (sheet_w_cm and sheet_w_cm > 0) else 29.0
    sh = float(sheet_h_cm) if (sheet_h_cm and sheet_h_cm > 0) else 42.0
    scaled = np.column_stack([arr[:, 0] * sw, arr[:, 1] * sh])
    arc = float(np.sum(np.hypot(np.diff(scaled[:, 0]), np.diff(scaled[:, 1]))))
    chord = float(math.hypot(scaled[-1, 0] - scaled[0, 0], scaled[-1, 1] - scaled[0, 1]))
    tort = arc / max(chord, 1e-3)
    has_cal = bool(sheet_w_cm and sheet_w_cm > 0 and sheet_h_cm and sheet_h_cm > 0)
    return {
        "arc_cm": round(arc, 2) if has_cal else None,
        "straight_cm": round(chord, 2) if has_cal else None,
        "tortuosity": round(tort, 3),
        "is_bent_stem": bool(tort >= 1.12),
    }


def _simplify_path_norm(path_xy: np.ndarray, w: float, h: float) -> List[List[float]]:
    """Simplify pixel geodesic path via Douglas-Peucker to 2..7 clean editable normalized vertices."""
    if path_xy is None or len(path_xy) < 2:
        return []
    pts_f = np.asarray(path_xy, dtype=np.float32).reshape(-1, 1, 2)
    eps = max(8.0, 0.015 * float(max(w, h)))
    approx = cv2.approxPolyDP(pts_f, epsilon=eps, closed=False).reshape(-1, 2)
    if len(approx) < 2:
        approx = np.vstack([path_xy[0], path_xy[-1]])
    # Keep endpoints exact and cap interior vertices at 5 so drafts stay effortless to edit
    if len(approx) > 7:
        idx = np.linspace(0, len(approx) - 1, 7).round().astype(int)
        approx = approx[idx]
    out: List[List[float]] = []
    for x, y in approx:
        out.append([round(float(np.clip(x / max(w, 1.0), 0.0, 1.0)), 6), round(float(np.clip(y / max(h, 1.0), 0.0, 1.0)), 6)])
    return out


def _load_candidates(db_path: Path, lm3_db_path: Path, stem_map_path: Path, reserve_cats: Set[str]) -> Dict[str, List[Dict[str, Any]]]:
    pcon = open_sqlite_readonly(db_path)
    v_meta = {
        str(cat).strip(): (_norm_species(sp), str(ip or "").strip())
        for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE species_standardized IS NOT NULL;").fetchall()
    }
    pi_stats: Dict[str, Dict[str, Any]] = {}
    for cat, n_pi, max_ht, min_ht, any_bent in pcon.execute(
        """
        SELECT catalogNumber, COUNT(*) AS n_pi, MAX(plant_height_cm), MIN(plant_height_cm), MAX(COALESCE(is_bent_stem, 0))
        FROM plant_individuals
        GROUP BY catalogNumber;
        """
    ).fetchall():
        pi_stats[str(cat).strip()] = {
            "n_pi": int(n_pi or 0),
            "max_ht_cm": float(max_ht) if max_ht is not None else None,
            "min_ht_cm": float(min_ht) if min_ht is not None else None,
            "any_bent": bool(any_bent),
        }
    pcon.close()

    s2c_raw = json.loads(stem_map_path.read_text(encoding="utf-8")) if stem_map_path.is_file() else {}
    s2c = {k: (v if isinstance(v, str) else str(v.get("catalogNumber") or k)) for k, v in s2c_raw.items()}

    lcon = open_sqlite_readonly(lm3_db_path)
    spec_rows = lcon.execute(
        """
        SELECT s.specimen_id, s.image_stem, s.original_path, s.working_path, s.width, s.height,
               s.original_width, s.original_height, s.work_scale, s.cf_px_per_cm, s.cf_source,
               sm.mask_path
        FROM specimen s
        LEFT JOIN specimen_mask sm ON sm.specimen_id = s.specimen_id
        ORDER BY s.specimen_id;
        """
    ).fetchall()
    det_cnts: Dict[int, Counter[str]] = defaultdict(Counter)
    for sid, cn in lcon.execute("SELECT specimen_id, cls_name FROM plant_detection WHERE suppressed = 0;").fetchall():
        det_cnts[int(sid)][str(cn)] += 1
    lcon.close()

    cal_set = {s.lower() for s in _CALIBRATED_SCALE_SOURCES}
    ena_set = set(EASTERN_NA_15)
    by_sp: Dict[str, List[Dict[str, Any]]] = defaultdict(list)

    for sid, stem, orig_p, work_p, w, h, ow, oh, ws, cf_work, cf_src, mask_p in spec_rows:
        cat = s2c.get(str(stem), str(stem)).strip()
        if cat in reserve_cats:
            continue
        vm = v_meta.get(cat) or v_meta.get(str(stem).strip())
        if not vm or vm[0] not in ena_set:
            continue
        sp, raw_ip = vm
        img_p = _resolve_img_path(work_p, orig_p, raw_ip)
        if img_p is None or int(w or 0) < 600 or int(h or 0) < 600:
            continue
        is_cal = bool(cf_work and float(cf_work) > 0.0 and str(cf_src or "").strip().lower() in cal_set)
        if not is_cal:
            continue
        wf, hf, cf_f = float(w), float(h), float(cf_work)
        sheet_w_cm, sheet_h_cm = wf / cf_f, hf / cf_f
        # Reject extreme calibration outliers (herbarium sheets are ~20..40 cm x 30..55 cm)
        if not (15.0 <= sheet_w_cm <= 55.0 and 22.0 <= sheet_h_cm <= 70.0):
            continue
        dc = det_cnts.get(int(sid), Counter())
        n_fl = dc["Flower_ONE"] + dc["Flower_MANY"] + dc["Seed_Fruit_ONE"] + dc["Bud"]
        if n_fl < 1:
            continue
        ps = pi_stats.get(cat, {"n_pi": 0, "max_ht_cm": None, "min_ht_cm": None, "any_bent": False})
        mp_ok = str(mask_p) if (mask_p and Path(str(mask_p)).is_file()) else ""
        by_sp[sp].append({
            "specimen_id": int(sid), "catalogNumber": cat, "species": sp,
            "img_path": str(img_p), "orig_path": str(_resolve_img_path(None, orig_p, raw_ip) or img_p),
            "mask_path": mp_ok, "w": int(w), "h": int(h), "orig_w": int(ow or w), "orig_h": int(oh or h),
            "work_scale": float(ws or 1.0), "cf_px_per_cm_work": round(cf_f, 4), "cf_source": str(cf_src or ""),
            "sheet_w_cm": round(sheet_w_cm, 3), "sheet_h_cm": round(sheet_h_cm, 3),
            "n_rt": int(dc["Roots"]), "n_fl": int(n_fl), "n_fl1": int(dc["Flower_ONE"]), "n_fln": int(dc["Flower_MANY"]),
            "n_lw": int(dc["Leaf_WHOLE"]), "n_lp": int(dc["Leaf_PARTIAL"]),
            "n_pi": int(ps["n_pi"]), "max_ht_cm": ps["max_ht_cm"], "any_bent": bool(ps["any_bent"]),
        })
    return by_sp


def _select_stem_pool(by_sp: Dict[str, List[Dict[str, Any]]]) -> List[Dict[str, Any]]:
    picked: List[Dict[str, Any]] = []
    used: Set[str] = set()

    def _take(sp: str, n_need: int, bucket: str, pred_fn, score_fn) -> None:
        pool = [c for c in by_sp.get(sp, []) if c["catalogNumber"] not in used and pred_fn(c)]
        pool.sort(key=lambda c: (-score_fn(c), _stable_hash(f"stem_b1|{bucket}|{c['catalogNumber']}")))
        for c in pool[:n_need]:
            picked.append({**c, "bucket": bucket})
            used.add(c["catalogNumber"])

    # Bucket 1: V-folded / L-bent / N-zigzag tall stems (36 sheets)
    tall_quotas = (
        ("Packera aurea", 6), ("Packera anonyma", 6), ("Packera glabella", 5), ("Packera dubia", 5),
        ("Packera obovata", 4), ("Packera plattensis", 4), ("Packera schweinitziana", 3), ("Packera paupercula", 3),
    )
    for sp, nq in tall_quotas:
        n_hi = nq // 2
        n_short_bent = nq - n_hi
        # Extreme tall / bent specimens (>= 44 cm)
        _take(
            sp, n_hi, "bent_folded_tall",
            lambda c: c["any_bent"] and c["n_rt"] >= 1 and (c["max_ht_cm"] or 0.0) >= 44.0 and bool(c["mask_path"]),
            lambda c: float(c["max_ht_cm"] or 0.0) + 1.5 * min(c["n_fl"], 12),
        )
        # Suspected V-fold short-circuit (bent flag on tall species compressed to 20..36 cm)
        _take(
            sp, n_short_bent, "bent_folded_tall",
            lambda c: c["any_bent"] and c["n_rt"] >= 1 and 18.0 <= (c["max_ht_cm"] or 0.0) <= 36.0 and c["n_fl"] >= 3 and bool(c["mask_path"]),
            lambda c: (38.0 - float(c["max_ht_cm"] or 30.0)) + min(c["n_fl"], 15) + min(c["n_lp"], 10),
        )

    # Bucket 2: Cut / rootless flowering stems (24 sheets)
    cut_quotas = (
        ("Packera aurea", 4), ("Packera anonyma", 4), ("Packera glabella", 3), ("Packera dubia", 3),
        ("Packera obovata", 3), ("Packera paupercula", 3), ("Packera plattensis", 2), ("Packera schweinitziana", 2),
    )
    for sp, nq in cut_quotas:
        _take(
            sp, nq, "cut_or_rootless",
            lambda c: c["n_rt"] == 0 and c["n_fl"] >= 2 and bool(c["mask_path"]),
            lambda c: min(c["n_fl"], 15) + min(c["n_lp"], 8),
        )

    # Bucket 3: Multi-plant / multi-stem sheets (24 sheets)
    multi_quotas = (
        ("Packera paupercula", 4), ("Packera obovata", 4), ("Packera aurea", 3), ("Packera anonyma", 3),
        ("Packera plattensis", 3), ("Packera dubia", 3), ("Packera pauciflora", 2), ("Packera crawfordii", 2),
    )
    for sp, nq in multi_quotas:
        _take(
            sp, nq, "multi_plant_sheet",
            lambda c: (c["n_pi"] >= 2 or c["n_rt"] >= 2) and c["n_fl"] >= 3 and bool(c["mask_path"]),
            lambda c: c["n_pi"] * 5.0 + min(c["n_rt"], 4) * 3.0 + min(c["n_fl"], 12),
        )

    # Bucket 4: Dwarf, short & dissected species (20 sheets across remaining 7 Eastern NA taxa)
    dwarf_quotas = (
        ("Packera antennariifolia", 4), ("Packera pauciflora", 3), ("Packera indecora", 3),
        ("Packera crawfordii", 2), ("Packera serpenticola", 2), ("Packera millefolium", 3), ("Packera tampicana", 3),
    )
    for sp, nq in dwarf_quotas:
        _take(
            sp, nq, "dwarf_or_dissected",
            lambda c: c["n_fl"] >= 2 and bool(c["mask_path"]),
            lambda c: (4.0 if c["n_rt"] >= 1 else 0.0) + (2.0 if c["any_bent"] else 0.0) + min(c["n_fl"], 10),
        )

    # Bucket 5: Clean straight single-plant controls across species (16 sheets)
    ctrl_species = (
        "Packera aurea", "Packera anonyma", "Packera obovata", "Packera paupercula",
        "Packera dubia", "Packera glabella", "Packera plattensis", "Packera schweinitziana",
        "Packera antennariifolia", "Packera pauciflora", "Packera indecora", "Packera crawfordii",
        "Packera millefolium", "Packera tampicana", "Packera serpenticola", "Packera aurea",
    )
    for sp in ctrl_species:
        _take(
            sp, 1, "straight_control",
            lambda c: (not c["any_bent"]) and c["n_rt"] == 1 and c["n_pi"] <= 1 and c["n_fl"] >= 2 and bool(c["mask_path"]),
            lambda c: min(c["n_fl"], 10) + min(c["n_lw"], 6),
        )
    return picked


def _run_r5_reference_boxes(items: List[Dict[str, Any]], r5_pt: Path) -> Dict[str, List[Dict[str, Any]]]:
    """Run deployed Round 5 `plant_detector` (`r5_soup_5050`) on selected sheets for clean reference boxes."""
    from ultralytics import YOLO

    model = YOLO(str(r5_pt))
    refs: Dict[str, List[Dict[str, Any]]] = {}
    paths = [it["img_path"] for it in items]
    for i in range(0, len(paths), 8):
        chunk_it = items[i : i + 8]
        chunk_p = paths[i : i + 8]
        preds = model.predict(chunk_p, imgsz=1280, conf=0.28, iou=0.60, verbose=False, device=0)
        for it, r in zip(chunk_it, preds):
            h_img, w_img = r.orig_shape[:2]
            boxes_out: List[Dict[str, Any]] = []
            if r.boxes is not None and len(r.boxes) > 0:
                xyxy = r.boxes.xyxy.cpu().numpy()
                clss = r.boxes.cls.cpu().numpy().astype(int)
                confs = r.boxes.conf.cpu().numpy()
                for (x1, y1, x2, y2), c, cf in zip(xyxy, clss, confs):
                    if c in (2, 3, 4, 5, 6, 7):
                        boxes_out.append({
                            "cls": int(c), "conf": round(float(cf), 3),
                            "x1": round(float(np.clip(x1 / max(w_img, 1.0), 0.0, 1.0)), 6),
                            "y1": round(float(np.clip(y1 / max(h_img, 1.0), 0.0, 1.0)), 6),
                            "x2": round(float(np.clip(x2 / max(w_img, 1.0), 0.0, 1.0)), 6),
                            "y2": round(float(np.clip(y2 / max(h_img, 1.0), 0.0, 1.0)), 6),
                        })
            refs[it["stem"]] = boxes_out
    return refs


def _build_cut_stem_draft(
    spec_mask: np.ndarray, flower_xyxy: List[Tuple[float, float, float, float]], w: float, h: float
) -> List[Dict[str, Any]]:
    """Build one editable `stem_cut` auto-draft on rootless flowering sheets via specimen mask endpoints."""
    if spec_mask is None or not flower_xyxy:
        return []
    ys, xs = np.where(spec_mask > 0)
    if ys.size < 64:
        return []
    # Pick highest flowering box center and lowest mask point in bottom 25% of foreground
    top_fl = min(flower_xyxy, key=lambda b: 0.5 * (b[1] + b[3]))
    fx, fy = 0.5 * (top_fl[0] + top_fl[2]), 0.5 * (top_fl[1] + top_fl[3])
    y_cut = float(np.percentile(ys, 97))
    bot_mask = ys >= (y_cut - 0.02 * h)
    bx, by = float(np.median(xs[bot_mask])), float(np.median(ys[bot_mask]))
    if math.hypot(fx - bx, fy - by) < 0.08 * max(w, h):
        return []
    # Run geodesic between virtual root box at (bx, by) and flowers so bends along the cut stem are drafted too
    pad = max(6.0, 0.015 * max(w, h))
    virt_rt = [((max(0.0, bx - pad), max(0.0, by - pad), min(w - 1.0, bx + pad), min(h - 1.0, by + pad)), 0.90)]
    geo = compute_geodesic_plant_heights_on_sheet(spec_mask, virt_rt, flower_xyxy, boxes_are_yxyx=False, min_root_conf=0.30)
    if geo:
        pts_n = _simplify_path_norm(geo[0]["path_xy"], w, h)
        if len(pts_n) >= 2:
            return [{"id": "s1", "cls": 1, "pts": pts_n, "source": "auto_draft"}]
    return [{
        "id": "s1", "cls": 1,
        "pts": [
            [round(float(np.clip(bx / w, 0.0, 1.0)), 6), round(float(np.clip(by / h, 0.0, 1.0)), 6)],
            [round(float(np.clip(fx / w, 0.0, 1.0)), 6), round(float(np.clip(fy / h, 0.0, 1.0)), 6)],
        ],
        "source": "auto_draft",
    }]


def _stage_one_worker(task: Tuple[Dict[str, Any], List[Dict[str, Any]], str, int]) -> Tuple[str, bool, List[Dict[str, Any]]]:
    """Render preview JPEG and compute editable geodesic stem auto-drafts (`cv2.setNumThreads(1)`)."""
    cv2.setNumThreads(1)
    it, ref_boxes, dst_jpg, max_side = task
    bgr = cv2.imread(it["img_path"], cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return it["stem"], False, []
    h, w = bgr.shape[:2]
    sc = min(1.0, float(max_side) / float(max(h, w)))
    vis = cv2.resize(bgr, (int(round(w * sc)), int(round(h * sc))), interpolation=cv2.INTER_AREA) if sc < 1.0 else bgr
    ok = bool(cv2.imwrite(dst_jpg, vis, [int(cv2.IMWRITE_JPEG_QUALITY), 92]))
    if not ok:
        return it["stem"], False, []

    drafts: List[Dict[str, Any]] = []
    sm_path = it.get("mask_path") or ""
    spec_mask: Optional[np.ndarray] = None
    if sm_path and Path(sm_path).is_file():
        raw_m = cv2.imread(sm_path, cv2.IMREAD_GRAYSCALE)
        if raw_m is not None and raw_m.size > 0:
            spec_mask = np.where(raw_m > 0, 255, 0).astype(np.uint8)
            if spec_mask.shape[:2] != (h, w):
                spec_mask = cv2.resize(spec_mask, (w, h), interpolation=cv2.INTER_NEAREST)

    roots_xyxy = [((b["x1"] * w, b["y1"] * h, b["x2"] * w, b["y2"] * h), float(b["conf"])) for b in ref_boxes if b["cls"] == 7]
    fl_xyxy = [(b["x1"] * w, b["y1"] * h, b["x2"] * w, b["y2"] * h) for b in ref_boxes if b["cls"] in (2, 3, 4, 5, 6)]
    if spec_mask is not None and fl_xyxy:
        if roots_xyxy:
            ppm = (float(w) / float(it["sheet_w_cm"])) / 10.0 if it.get("sheet_w_cm") else None
            geo = compute_geodesic_plant_heights_on_sheet(
                spec_mask, roots_xyxy, fl_xyxy, pixels_per_mm=ppm, is_calibrated_mm=bool(ppm),
                boxes_are_yxyx=False, min_root_conf=0.30,
            )
            for idx_g, g in enumerate(geo, start=1):
                pts_n = _simplify_path_norm(g["path_xy"], float(w), float(h))
                if len(pts_n) >= 2:
                    drafts.append({"id": f"s{idx_g}", "cls": 0, "pts": pts_n, "source": "auto_draft"})
        else:
            drafts = _build_cut_stem_draft(spec_mask, fl_xyxy, float(w), float(h))
    return it["stem"], True, drafts


def stage_stem_pose_batch1(
    db_path: Path, lm3_db_path: Path, stem_map_path: Path, reserve_path: Path, r5_pt: Path, out_dir: Path,
    *, max_preview_side: int = 2000, workers: Optional[int] = None,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    img_dir, draft_dir, meta_dir, ver_dir = (
        out_dir / "images", out_dir / "labels_draft", out_dir / "labels_meta", out_dir / "labels_verified",
    )
    for d in (img_dir, draft_dir, meta_dir, ver_dir):
        d.mkdir(parents=True, exist_ok=True)

    reserve_raw = json.loads(reserve_path.read_text(encoding="utf-8")) if reserve_path.is_file() else {}
    reserve_cats = {str(it["catalogNumber"]).strip() for items in reserve_raw.values() for it in items}
    by_sp = _load_candidates(db_path, lm3_db_path, stem_map_path, reserve_cats)
    picked = _select_stem_pool(by_sp)
    assert not ({c["catalogNumber"] for c in picked} & reserve_cats), "Reserve leakage detected!"

    for it in picked:
        it["stem"] = _safe_stem(it["species"], it["catalogNumber"])

    print(f"Running deployed R5 plant_detector on {len(picked)} selected sheets for reference overlays + auto-drafts...")
    refs_by_stem = _run_r5_reference_boxes(picked, r5_pt)

    eff_workers = resolve_max_workers(default=workers, cap=16)
    tasks = [(it, refs_by_stem.get(it["stem"], []), str(img_dir / f"{it['stem']}.jpg"), max_preview_side) for it in picked]
    with ThreadPoolExecutor(max_workers=eff_workers) as pool:
        results = list(pool.map(_stage_one_worker, tasks))

    manifest_sheets: List[Dict[str, Any]] = []
    n_drafts_tot = 0
    for it, (_stem, ok, drafts) in zip(picked, results):
        if not ok:
            continue
        stem = it["stem"]
        ref_boxes = refs_by_stem.get(stem, [])
        n_r5_rt = sum(1 for b in ref_boxes if b["cls"] == 7)
        n_r5_fl = sum(1 for b in ref_boxes if b["cls"] in (2, 3, 4, 5, 6))
        enriched_drafts = []
        for dr in drafts:
            m = polyline_metrics_cm(dr["pts"], it["sheet_w_cm"], it["sheet_h_cm"])
            enriched_drafts.append({**dr, **m})
        n_drafts_tot += len(enriched_drafts)
        atomic_write_text(draft_dir / f"{stem}.json", json.dumps({"stem": stem, "stems": enriched_drafts}, indent=2))
        atomic_write_text(meta_dir / f"{stem}.json", json.dumps({"ref_boxes": ref_boxes, "n_r5_rt": n_r5_rt, "n_r5_fl": n_r5_fl}, indent=2))
        manifest_sheets.append({
            "stem": stem, "species": it["species"], "catalogNumber": it["catalogNumber"],
            "bucket": it["bucket"], "source_image_path": it["orig_path"], "working_image_path": it["img_path"],
            "preview_image": f"images/{stem}.jpg", "work_w": it["w"], "work_h": it["h"],
            "sheet_w_cm": it["sheet_w_cm"], "sheet_h_cm": it["sheet_h_cm"],
            "cf_px_per_cm_work": it["cf_px_per_cm_work"], "cf_source": it["cf_source"],
            "n_r5_rt": n_r5_rt, "n_r5_fl": n_r5_fl, "n_draft_stems": len(enriched_drafts),
            "prior_max_ht_cm": it["max_ht_cm"], "status": "pending",
        })

    atomic_write_text(out_dir / "manifest.json", json.dumps({
        "batch": "packera_stem_pose_batch1", "classes": list(STEM_CLASSES),
        "n_keypoints": N_SPINE_KPTS, "n_sheets": len(manifest_sheets),
        "n_draft_stems_total": n_drafts_tot, "excluded_reserve_count": len(reserve_cats),
        "sheets": manifest_sheets,
    }, indent=2))
    print(f"Staged {len(manifest_sheets)} Stem Polyline Pose Batch 1 sheets ({n_drafts_tot} auto-draft stems) -> {out_dir}")
    print("By bucket:", dict(sorted(Counter(s["bucket"] for s in manifest_sheets).items())))
    print("By species:", dict(sorted(Counter(s["species"] for s in manifest_sheets).items())))


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Priority 2 Whole-Sheet Stem Polyline Pose annotation pool.")
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--lm3-db", type=Path, default=DEFAULT_LM3_DB)
    ap.add_argument("--stem-map", type=Path, default=DEFAULT_STEM_MAP)
    ap.add_argument("--reserve-json", type=Path, default=DEFAULT_RESERVE)
    ap.add_argument("--r5-pt", type=Path, default=DEFAULT_R5_PT)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--max-preview-side", type=int, default=2000)
    ap.add_argument("-j", "--threads", type=int, default=None)
    args = ap.parse_args()
    stage_stem_pose_batch1(
        args.db, args.lm3_db, args.stem_map, args.reserve_json, args.r5_pt, args.out_dir,
        max_preview_side=args.max_preview_side, workers=args.threads,
    )


if __name__ == "__main__":
    main()
