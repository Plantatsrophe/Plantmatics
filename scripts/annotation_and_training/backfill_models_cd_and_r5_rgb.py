#!/usr/bin/env python3
"""
Combined GPU Corpus Backfill for Priority 3 (Model D Vestiture & Axil Wool),
Priority 4 (Model C Underground Habit & Cut-Root Quarantine), and Exact RGB
Foreground `Flower_MANY` Deconvolution (`backfill_models_cd_and_r5_rgb.py`).

Reuses `corpus_r5_stemfield_v1_cache.jsonl` (R5 detections + `PackeraStemFieldNet`
v1 polylines & `BASE` coordinates), reads each voucher image once via a bounded
CPU prefetch pool, executes FP16 CUDA 4x-dihedral-TTA batched inference across
all 6 dual-stream PyTorch checkpoints in streaming waves, appends a crash-resumable
JSONL cache, and commits atomic SQLite + canonical CSV bridge updates.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sqlite3
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
import pandas as pd
import torch
import torch.nn as nn

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_vestiture_model_d_arch import (
    DualStreamVestitureNet,
    predict_dihedral_tta_torch,
)
from scripts.annotation_and_training.run_gpu_corpus_r5_stemfield_v1 import DEFAULT_CACHE as DEFAULT_R5_CACHE, DEFAULT_DB
from scripts.annotation_and_training.train_packera_roots_model_c import DualStreamRootHabitNet
from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_botanical_extractors import extract_root_habit_and_corymb_geometry
from scripts.vision.step02_photometry_corymb_utils import estimate_corymb_cluster_head_count
from scripts.vision.step02_roots_habit_sidecar import (
    compute_underground_roi_xyxy,
    decode_model_c_root_logits,
)
from scripts.vision.step02_vestiture_sidecar import (
    decode_model_d_axil_logits,
    decode_model_d_leaf_logits,
)

DEFAULT_MODEL_D_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_models"
DEFAULT_MODEL_C_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_models"
DEFAULT_OUT_CACHE = DEFAULT_MODEL_C_DIR / "corpus_models_cd_r5rgb_cache.jsonl"
DEFAULT_REPORT = DEFAULT_MODEL_C_DIR / "models_cd_r5rgb_backfill_report.txt"

EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)


def _fin_or_none(v: Any) -> Optional[float]:
    if v is None:
        return None
    try:
        fv = float(v)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _resize_rgb_u8(bgr: np.ndarray, size: int = 224) -> np.ndarray:
    interp = cv2.INTER_AREA if max(bgr.shape[:2]) > size else cv2.INTER_LINEAR
    return cv2.cvtColor(cv2.resize(bgr, (size, size), interpolation=interp), cv2.COLOR_BGR2RGB)


def _match_stems_to_pids(
    stems: Sequence[Dict[str, Any]],
    pids: Sequence[int],
    crowns_by_pid: Dict[int, Tuple[float, float]],
    oh: int,
    ow: int,
    ppm: Optional[float],
) -> Dict[int, Dict[str, Any]]:
    """Match PackeraStemFieldNet stems to ramet PIDs identically to Step 02."""
    if not stems or not pids:
        return {}
    max_match_px = max(350.0, 120.0 * ppm) if (ppm and ppm > 2.0) else (0.35 * math.hypot(ow, oh))
    assigned: Dict[int, List[Dict[str, Any]]] = {pid: [] for pid in pids}
    for st in stems:
        bx, by = float(st["base_xy"][0]), float(st["base_xy"][1])
        cands = [(math.hypot(bx - cx, by - cy), pid) for pid, (cx, cy) in crowns_by_pid.items() if pid in assigned]
        if not cands:
            assigned[pids[0]].append(st)
            continue
        d_min, pid_best = min(cands, key=lambda t: t[0])
        if len(pids) <= 1 or d_min <= max_match_px:
            assigned[pid_best].append(st)
    best: Dict[int, Dict[str, Any]] = {}
    for pid in pids:
        s_list = assigned.get(pid) or []
        if not s_list:
            continue
        intact = [s for s in s_list if not bool(s.get("is_cut_stem", False))]
        best[pid] = max(intact or s_list, key=lambda s: float(s.get("plant_height_px") or 0.0))
    return best


def _stem_dir_xy(stem: Optional[Dict[str, Any]]) -> Tuple[float, float]:
    if not stem or not stem.get("path_xy") or len(stem["path_xy"]) < 2:
        return (0.0, -1.0)
    pts = stem["path_xy"]
    p0, p1 = pts[0], pts[min(3, len(pts) - 1)]
    dx, dy = float(p1[0]) - float(p0[0]), float(p1[1]) - float(p0[1])
    dn = math.hypot(dx, dy)
    return (dx / dn, dy / dn) if dn > 1e-6 else (0.0, -1.0)


def _prepare_sheet_bundle(job: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """CPU worker: read voucher image once, crop Model D/C dual-stream patches, & deconvolve RGB Flower_MANY."""
    cv2.setNumThreads(1)
    cat = str(job["catalogNumber"])
    img_p = PROJECT_ROOT / str(job["image_path"])
    if not img_p.is_file():
        return None
    img_bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if img_bgr is None or img_bgr.size == 0:
        return None
    sh, sw = img_bgr.shape[:2]
    pred = job["r5_pred"]
    ppm_raw = _fin_or_none(pred.get("pixels_per_mm"))
    is_cal = bool(pred.get("is_calibrated_mm") and ppm_raw is not None and ppm_raw > 2.0)
    ppm = float(ppm_raw) if is_cal else (max(sw, sh) / 420.0)

    pi_rows: List[Dict[str, Any]] = job["pi_rows"]
    el_rows: List[Dict[str, Any]] = job["el_rows"]
    pids = sorted({int(r["plant_individual_id"]) for r in pi_rows})
    crowns_by_pid: Dict[int, Tuple[float, float]] = {}
    for r in pi_rows:
        cx, cy = _fin_or_none(r.get("crown_x")), _fin_or_none(r.get("crown_y"))
        if cx is not None and cy is not None:
            crowns_by_pid[int(r["plant_individual_id"])] = (cx, cy)

    stems = pred.get("stems") or []
    best_stem = _match_stems_to_pids(stems, pids, crowns_by_pid, sh, sw, ppm if is_cal else None)
    anchors_by_pid: Dict[int, Tuple[float, float]] = {}
    for pid in pids:
        st = best_stem.get(pid)
        if st is not None and st.get("base_xy"):
            anchors_by_pid[pid] = (float(st["base_xy"][0]), float(st["base_xy"][1]))
        elif pid in crowns_by_pid:
            anchors_by_pid[pid] = crowns_by_pid[pid]

    # 1. Model D Leaf dual-stream crops (matches step02_vestiture_sidecar.py pixel-for-pixel)
    leaf_ids: List[int] = []
    leaf_full: List[np.ndarray] = []
    leaf_macro: List[np.ndarray] = []
    leaf_too_small: List[int] = []
    for lr in el_rows:
        lid = int(lr["leaf_id"])
        bx1, by1 = _fin_or_none(lr.get("bbox_x1")), _fin_or_none(lr.get("bbox_y1"))
        bx2, by2 = _fin_or_none(lr.get("bbox_x2")), _fin_or_none(lr.get("bbox_y2"))
        if bx1 is None or by1 is None or bx2 is None or by2 is None:
            leaf_too_small.append(lid)
            continue
        bw, bh = max(1, int(round(bx2)) - int(round(bx1))), max(1, int(round(by2)) - int(round(by1)))
        if min(bw, bh) < 32:
            leaf_too_small.append(lid)
            continue
        px, py = max(16, int(round(0.24 * bw))), max(16, int(round(0.24 * bh)))
        x1, y1 = max(0, int(round(bx1)) - px), max(0, int(round(by1)) - py)
        x2, y2 = min(sw, int(round(bx2)) + px), min(sh, int(round(by2)) + py)
        crop = img_bgr[y1:y2, x1:x2]
        if crop.size == 0:
            leaf_too_small.append(lid)
            continue
        cx, cy = 0.5 * (bx1 + bx2), 0.5 * (by1 + by2)
        half = float(np.clip(7.0 * ppm, 64.0, max(64.0, 0.45 * min(bw, bh)))) if is_cal else float(np.clip(0.38 * min(bw, bh), 64.0, 224.0))
        mx1, my1 = int(round(max(0.0, cx - half))), int(round(max(0.0, cy - half)))
        mx2, my2 = int(round(min(float(sw), cx + half))), int(round(min(float(sh), cy + half)))
        macro = img_bgr[my1:my2, mx1:mx2]
        if macro.size == 0:
            macro = crop
        leaf_ids.append(lid)
        leaf_full.append(_resize_rgb_u8(crop))
        leaf_macro.append(_resize_rgb_u8(macro))

    # 2. Parse R5 roots & floral detections in native pixel space
    r5_roots_yxyx: List[Tuple[int, int, int, int]] = []
    r5_caps: List[Dict[str, Any]] = []
    for d in pred.get("r5_dets") or ():
        xn1, yn1, xn2, yn2, cf, cid = float(d[0]), float(d[1]), float(d[2]), float(d[3]), float(d[4]), int(d[5])
        y1, x1, y2, x2 = max(0, int(round(yn1 * sh))), max(0, int(round(xn1 * sw))), min(sh, int(round(yn2 * sh))), min(sw, int(round(xn2 * sw)))
        if cid == 7:
            r5_roots_yxyx.append((y1, x1, y2, x2))
        elif cid in (2, 3, 4, 5, 6):
            item: Dict[str, Any] = {
                "bbox": (y1, x1, y2, x2),
                "center_xy": (0.5 * (x1 + x2), 0.5 * (y1 + y2)),
                "class_id": cid,
                "score": cf,
            }
            if cid in (3, 5) and y2 > y1 and x2 > x1:
                item["crop_bgr"] = img_bgr[y1:y2, x1:x2]
            r5_caps.append(item)

    # 3. Model D Axil + Model C Roots + Exact RGB-foreground R5 corymb deconvolution per PID
    axil_pids: List[int] = []
    axil_full: List[np.ndarray] = []
    axil_macro: List[np.ndarray] = []
    root_pids: List[int] = []
    root_wide: List[np.ndarray] = []
    root_close: List[np.ndarray] = []
    repro_by_pid: Dict[int, Dict[str, Any]] = {}

    half_ax = max(140, min(int(round(25.0 * ppm)), min(sw, sh) // 3))
    zh_ax = max(100, min(int(round(11.0 * ppm)), half_ax))
    n_shoots = max(1, len(pids))

    for pid in pids:
        anc = anchors_by_pid.get(pid)
        if anc is not None:
            ux, uy = _stem_dir_xy(best_stem.get(pid))
            acx = int(round(np.clip(anc[0] + ux * (6.0 * ppm), 0.0, sw - 1.0)))
            acy = int(round(np.clip(anc[1] + uy * (6.0 * ppm), 0.0, sh - 1.0)))
            acrop = img_bgr[max(0, acy - half_ax) : min(sh, acy + half_ax), max(0, acx - half_ax) : min(sw, acx + half_ax)]
            amacro = img_bgr[max(0, acy - zh_ax) : min(sh, acy + zh_ax), max(0, acx - zh_ax) : min(sw, acx + zh_ax)]
            if acrop.size > 0:
                axil_pids.append(pid)
                axil_full.append(_resize_rgb_u8(acrop))
                axil_macro.append(_resize_rgb_u8(amacro if amacro.size > 0 else acrop))

        if len(pids) > 1 and anchors_by_pid:
            r_sub = [
                b for b in r5_roots_yxyx
                if min(anchors_by_pid, key=lambda k: (0.5 * (b[1] + b[3]) - anchors_by_pid[k][0]) ** 2 + (0.5 * (b[0] + b[2]) - anchors_by_pid[k][1]) ** 2) == pid
            ]
            c_sub = [
                it for it in r5_caps
                if min(anchors_by_pid, key=lambda k: (it["center_xy"][0] - anchors_by_pid[k][0]) ** 2 + (it["center_xy"][1] - anchors_by_pid[k][1]) ** 2) == pid
            ]
        else:
            r_sub, c_sub = r5_roots_yxyx, r5_caps

        ix1, iy1, ix2, iy2 = compute_underground_roi_xyxy(sw, sh, ppm, r_sub, base_xy=anc)
        rcrop = img_bgr[iy1:iy2, ix1:ix2]
        if rcrop.size == 0 or min(rcrop.shape[:2]) < 32:
            rcrop = img_bgr[max(0, sh // 2) : sh, :sw]
        rh, rw = rcrop.shape[:2]
        rcx, rcy = 0.5 * rw, 0.5 * rh
        rhalf = float(np.clip(0.24 * min(rw, rh), 64.0, 0.40 * min(rw, rh)))
        rclose = rcrop[
            int(round(max(0.0, rcy - rhalf))) : int(round(min(float(rh), rcy + rhalf))),
            int(round(max(0.0, rcx - rhalf))) : int(round(min(float(rw), rcx + rhalf))),
        ]
        root_pids.append(pid)
        root_wide.append(_resize_rgb_u8(rcrop))
        root_close.append(_resize_rgb_u8(rclose if rclose.size > 0 else rcrop))

        singles = [it for it in c_sub if int(it["class_id"]) in (2, 4, 6)]
        clusters = [it for it in c_sub if int(it["class_id"]) in (3, 5)]
        extra_h, _ = estimate_corymb_cluster_head_count(
            clusters, singles, pixels_per_mm=(ppm_raw if is_cal else None), sheet_shape_hw=(sh, sw),
        )
        fl_boxes = [it["bbox"] for it in c_sub]
        geom = extract_root_habit_and_corymb_geometry(
            r_sub, fl_boxes, anc, ppm_raw if is_cal else None, is_cal, n_rosette_shoots=n_shoots,
        )
        repro_by_pid[pid] = {
            "capitula_count": int(len(singles) + extra_h),
            "corymb_head_count_est": int(extra_h),
            "corymb_span_mm": _fin_or_none(geom.get("corymb_span_mm")),
            "corymb_flatness_ratio": _fin_or_none(geom.get("corymb_flatness_ratio")),
            "corymb_peduncle_spacing_mm": _fin_or_none(geom.get("corymb_peduncle_spacing_mm")),
        }

    return {
        "catalogNumber": cat,
        "leaf_ids": leaf_ids, "leaf_too_small": leaf_too_small,
        "leaf_full": leaf_full, "leaf_macro": leaf_macro,
        "axil_pids": axil_pids, "axil_full": axil_full, "axil_macro": axil_macro,
        "root_pids": root_pids, "root_wide": root_wide, "root_close": root_close,
        "repro_by_pid": repro_by_pid,
    }


@torch.no_grad()
def _infer_dual_ensemble_gpu(
    m_cn: nn.Module,
    m_rn: nn.Module,
    imgs_a: Sequence[np.ndarray],
    imgs_b: Sequence[np.ndarray],
    *,
    w_cn: float,
    batch_size: int,
    device: torch.device,
    mean_t: torch.Tensor,
    std_t: torch.Tensor,
) -> np.ndarray:
    """Fast FP16 CUDA batched 4x-dihedral-TTA inference for any Dual-Stream ensemble."""
    n = len(imgs_a)
    if n == 0:
        return np.zeros((0, 1), dtype=np.float32)
    a_np = np.stack(imgs_a, axis=0)
    b_np = np.stack(imgs_b, axis=0)
    outs: List[np.ndarray] = []
    for i in range(0, n, batch_size):
        xa = torch.from_numpy(a_np[i : i + batch_size]).to(device, non_blocking=True).permute(0, 3, 1, 2).float().div_(255.0)
        xb = torch.from_numpy(b_np[i : i + batch_size]).to(device, non_blocking=True).permute(0, 3, 1, 2).float().div_(255.0)
        xa = (xa - mean_t) / std_t
        xb = (xb - mean_t) / std_t
        with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
            lg = w_cn * predict_dihedral_tta_torch(m_cn, xa, xb) + (1.0 - w_cn) * predict_dihedral_tta_torch(m_rn, xa, xb)
        outs.append(lg.float().cpu().numpy())
    return np.concatenate(outs, axis=0)


def _load_pt_model(cls: Any, ckpt_path: Path, device: torch.device, **kwargs: Any) -> nn.Module:
    ck = torch.load(str(ckpt_path), map_location="cpu", weights_only=True)
    m = cls(backbone=str(ck["backbone"]), pretrained=False, **kwargs)
    m.load_state_dict(ck["model"])
    return m.to(device).eval()


def _run_gpu_wave_inference(args: argparse.Namespace) -> None:
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    args.cache_out.parent.mkdir(parents=True, exist_ok=True)

    done_cats: set[str] = set()
    if args.cache_out.is_file():
        with args.cache_out.open("r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    done_cats.add(str(json.loads(line)["catalogNumber"]))

    r5_cache: Dict[str, Dict[str, Any]] = {}
    with args.r5_cache.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                rec = json.loads(line)
                r5_cache[str(rec["catalogNumber"])] = rec

    conn = sqlite3.connect(f"file:{args.db_path}?mode=ro", uri=True)
    try:
        v_map = dict(conn.execute("SELECT catalogNumber, image_path FROM vouchers WHERE image_path IS NOT NULL").fetchall())
        pi_df = pd.read_sql_query("SELECT catalogNumber, plant_individual_id, crown_x, crown_y FROM plant_individuals", conn)
        el_df = pd.read_sql_query("SELECT catalogNumber, leaf_id, bbox_x1, bbox_y1, bbox_x2, bbox_y2 FROM extracted_leaves", conn)
    finally:
        conn.close()

    pi_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in pi_df.to_dict("records"):
        pi_by_cat[str(r["catalogNumber"])].append(r)
    el_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in el_df.to_dict("records"):
        el_by_cat[str(r["catalogNumber"])].append(r)

    jobs: List[Dict[str, Any]] = []
    for cat in sorted(r5_cache.keys()):
        if cat in done_cats or cat not in v_map or cat not in pi_by_cat:
            continue
        jobs.append({
            "catalogNumber": cat, "image_path": v_map[cat], "r5_pred": r5_cache[cat],
            "pi_rows": pi_by_cat[cat], "el_rows": el_by_cat.get(cat, []),
        })
    if args.limit > 0:
        jobs = jobs[: args.limit]
    print(f"[GPU Backfill] Already cached: {len(done_cats)} | Pending: {len(jobs)} | Device={device}", flush=True)
    if not jobs:
        return

    # Load all 6 PyTorch dual-stream checkpoints onto RTX 4080 SUPER (~1.1 GB total VRAM)
    lc = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "leaf_convnext_tiny.pt", device, task="leaf")
    lr = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "leaf_resnet50.pt", device, task="leaf")
    ac = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "axil_convnext_tiny.pt", device, task="axil")
    ar = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "axil_resnet50.pt", device, task="axil")
    rc = _load_pt_model(DualStreamRootHabitNet, args.model_c_dir / "roots_convnext_tiny.pt", device)
    rr = _load_pt_model(DualStreamRootHabitNet, args.model_c_dir / "roots_resnet50.pt", device)
    mean_t = torch.tensor([0.485, 0.456, 0.406], device=device).view(1, 3, 1, 1)
    std_t = torch.tensor([0.229, 0.224, 0.225], device=device).view(1, 3, 1, 1)

    n_io = resolve_max_workers(args.io_workers, cap=16)
    wave_sz = max(16, int(args.wave_size))
    tot_done = 0
    tot_leaves = 0
    with ThreadPoolExecutor(max_workers=n_io) as pool, args.cache_out.open("a", encoding="utf-8") as out_fh:
        for w0 in range(0, len(jobs), wave_sz):
            wave_jobs = jobs[w0 : w0 + wave_sz]
            bundles = [b for b in pool.map(_prepare_sheet_bundle, wave_jobs) if b is not None]
            if not bundles:
                continue

            lf_a, lf_b, lf_slices = [], [], []
            ax_a, ax_b, ax_slices = [], [], []
            rt_a, rt_b, rt_slices = [], [], []
            for b in bundles:
                s0 = len(lf_a); lf_a.extend(b["leaf_full"]); lf_b.extend(b["leaf_macro"]); lf_slices.append((s0, len(lf_a)))
                s0 = len(ax_a); ax_a.extend(b["axil_full"]); ax_b.extend(b["axil_macro"]); ax_slices.append((s0, len(ax_a)))
                s0 = len(rt_a); rt_a.extend(b["root_wide"]); rt_b.extend(b["root_close"]); rt_slices.append((s0, len(rt_a)))

            lg_lf = _infer_dual_ensemble_gpu(lc, lr, lf_a, lf_b, w_cn=0.55, batch_size=args.gpu_batch, device=device, mean_t=mean_t, std_t=std_t)
            lg_ax = _infer_dual_ensemble_gpu(ac, ar, ax_a, ax_b, w_cn=0.55, batch_size=args.gpu_batch, device=device, mean_t=mean_t, std_t=std_t)
            lg_rt = _infer_dual_ensemble_gpu(rc, rr, rt_a, rt_b, w_cn=0.55, batch_size=args.gpu_batch, device=device, mean_t=mean_t, std_t=std_t)

            for bi, b in enumerate(bundles):
                ls0, ls1 = lf_slices[bi]
                leaves_out: Dict[str, Dict[str, Any]] = {}
                for k, lid in enumerate(b["leaf_ids"]):
                    d = decode_model_d_leaf_logits(lg_lf[ls0 + k])
                    leaves_out[str(lid)] = {
                        "v": _fin_or_none(d["vestiture_score"]),
                        "p2": _fin_or_none(d["p_vest_ge2"]),
                        "ab": 1 if d["is_abaxial_pressed_leaf"] else 0,
                    }
                for lid in b["leaf_too_small"]:
                    leaves_out[str(lid)] = {"v": None, "p2": None, "ab": 0}

                as0, as1 = ax_slices[bi]
                axils_out: Dict[str, Dict[str, Any]] = {}
                for k, pid in enumerate(b["axil_pids"]):
                    d = decode_model_d_axil_logits(lg_ax[as0 + k])
                    axils_out[str(pid)] = {"a": _fin_or_none(d["axil_wool_score"]), "p2": _fin_or_none(d["p_axil_ge2"])}

                rs0, rs1 = rt_slices[bi]
                roots_out: Dict[str, Dict[str, Any]] = {}
                for k, pid in enumerate(b["root_pids"]):
                    d = decode_model_c_root_logits(lg_rt[rs0 + k])
                    roots_out[str(pid)] = {
                        "h": d["habit_label"], "cut": 1 if d["is_cut_absent"] else 0,
                        "st": _fin_or_none(d["stolon_bridge_score"]), "cl": _fin_or_none(d["underground_clonality_index"]),
                    }

                rec = {
                    "catalogNumber": b["catalogNumber"],
                    "leaves": leaves_out, "axils": axils_out, "roots": roots_out,
                    "repro": {str(pid): rv for pid, rv in b["repro_by_pid"].items()},
                }
                out_fh.write(json.dumps(rec, separators=(",", ":")) + "\n")
                tot_done += 1
                tot_leaves += len(b["leaf_ids"])
            out_fh.flush()
            if (tot_done % 480) < wave_sz or (w0 + wave_sz) >= len(jobs):
                dt = max(time.time() - t0, 1e-3)
                vram = (torch.cuda.max_memory_allocated() / (1024 ** 3)) if device.type == "cuda" else 0.0
                eta = (len(jobs) - tot_done) / max(tot_done / dt, 1e-3) / 60.0
                print(f"  [Wave] {tot_done}/{len(jobs)} sheets | {tot_leaves} leaves | {tot_done/dt:.1f} sh/s | VRAM={vram:.2f} GB | ETA={eta:.1f} min", flush=True)


def _backup_sqlite(src: Path, dst: Path) -> None:
    t0 = time.time()
    sc, dc = sqlite3.connect(str(src), timeout=30.0), sqlite3.connect(str(dst))
    try:
        sc.backup(dc)
    finally:
        dc.close(); sc.close()
    print(f"[Backup] Online SQLite backup -> {dst} ({time.time() - t0:.1f}s)", flush=True)


def _sync_cache_to_sqlite_and_csvs(args: argparse.Namespace) -> None:
    t0 = time.time()
    cache: Dict[str, Dict[str, Any]] = {}
    with args.cache_out.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                rec = json.loads(line)
                cache[str(rec["catalogNumber"])] = rec
    print(f"[Sync] Loaded {len(cache)} cached Model D + Model C + R5-RGB records.", flush=True)
    if not cache:
        return

    if not args.dry_run and not args.no_backup:
        bak = args.db_path.with_suffix(".sqlite.pre_models_cd_bak")
        if not bak.exists():
            _backup_sqlite(args.db_path, bak)

    conn = sqlite3.connect(str(args.db_path), timeout=60.0)
    try:
        sp_map = dict(conn.execute("SELECT catalogNumber, species_standardized FROM vouchers").fetchall())
        el_upd: List[Tuple[Any, ...]] = []
        pi_intact_upd: List[Tuple[Any, ...]] = []
        pi_cut_upd: List[Tuple[Any, ...]] = []
        vrp_upd: List[Tuple[Any, ...]] = []
        stats_pi: List[Dict[str, Any]] = []
        stats_el: List[Dict[str, Any]] = []

        for cat, rec in cache.items():
            sp = str(sp_map.get(cat) or "")
            for lid_s, lv in (rec.get("leaves") or {}).items():
                vs, p2, ab = _fin_or_none(lv.get("v")), _fin_or_none(lv.get("p2")), int(lv.get("ab") or 0)
                ab_v = vs if (ab == 1 and vs is not None) else None
                el_upd.append((vs, p2, ab, ab_v, cat, int(lid_s)))
                if sp in EASTERN_NA_15:
                    stats_el.append({"sp": sp, "v": vs, "p2": p2, "ab": ab})

            axils = rec.get("axils") or {}
            roots = rec.get("roots") or {}
            repro = rec.get("repro") or {}
            all_pids = sorted({int(k) for k in set(axils) | set(roots) | set(repro)})
            for pid in all_pids:
                ps = str(pid)
                ax = axils.get(ps) or {}
                rt = roots.get(ps) or {}
                rp = repro.get(ps) or {}
                a_sc, a_p2 = _fin_or_none(ax.get("a")), _fin_or_none(ax.get("p2"))
                is_cut = bool(int(rt.get("cut") or 0) == 1)
                st_sc, cl_sc = _fin_or_none(rt.get("st")), _fin_or_none(rt.get("cl"))
                if is_cut:
                    pi_cut_upd.append((a_sc, a_p2, None, None, None, None, cat, pid))
                else:
                    pi_intact_upd.append((a_sc, a_p2, st_sc, cl_sc, cat, pid))
                if rp:
                    vrp_upd.append((
                        int(rp["capitula_count"]), int(rp["corymb_head_count_est"]),
                        _fin_or_none(rp.get("corymb_span_mm")), _fin_or_none(rp.get("corymb_flatness_ratio")),
                        _fin_or_none(rp.get("corymb_peduncle_spacing_mm")), cat, pid,
                    ))
                if sp in EASTERN_NA_15:
                    stats_pi.append({
                        "sp": sp, "ax": a_sc, "st": st_sc, "cut": 1 if is_cut else 0,
                        "hab": str(rt.get("h") or ""), "cap": rp.get("capitula_count"),
                    })

        df_el, df_pi = pd.DataFrame(stats_el), pd.DataFrame(stats_pi)
        lines = [
            f"=== MODELS D + C + R5-RGB BACKFILL SUMMARY (dry_run={args.dry_run}) ===",
            f"Vouchers={len(cache)} | Leaves={len(el_upd)} | PlantIntact={len(pi_intact_upd)} | PlantCutQuar={len(pi_cut_upd)} | Repro={len(vrp_upd)}",
            "",
            f"{'Species':25s} | {'VestMed':>7s} | {'Abax%':>5s} | {'AxilMed':>7s} | {'StolMed':>7s} | {'Cut%':>5s} | {'Tap%':>5s} | {'CapMed':>6s}",
            "-" * 88,
        ]
        for sp in EASTERN_NA_15:
            se = df_el[df_el["sp"] == sp] if not df_el.empty else pd.DataFrame()
            sp_i = df_pi[df_pi["sp"] == sp] if not df_pi.empty else pd.DataFrame()
            vm = se["v"].dropna().median() if (not se.empty and se["v"].notna().any()) else float("nan")
            abp = 100.0 * se["ab"].mean() if not se.empty else float("nan")
            am = sp_i["ax"].dropna().median() if (not sp_i.empty and sp_i["ax"].notna().any()) else float("nan")
            sm = sp_i["st"].dropna().median() if (not sp_i.empty and sp_i["st"].notna().any()) else float("nan")
            cp = 100.0 * sp_i["cut"].mean() if not sp_i.empty else float("nan")
            tp = 100.0 * (sp_i["hab"] == "annual_taproot").mean() if not sp_i.empty else float("nan")
            cm = sp_i["cap"].dropna().median() if (not sp_i.empty and sp_i["cap"].notna().any()) else float("nan")
            lines.append(f"{sp:25s} | {vm:7.3f} | {abp:5.1f} | {am:7.3f} | {sm:7.3f} | {cp:5.1f} | {tp:5.1f} | {cm:6.1f}")
        report_txt = "\n".join(lines) + "\n"
        print(report_txt, flush=True)
        atomic_write_text(args.report_out, report_txt)

        if args.dry_run:
            print("[Sync] Dry-run finished — zero SQLite/CSV changes written.", flush=True)
            return

        with conn:
            conn.executemany(
                """
                UPDATE extracted_leaves
                SET vest_wool_whiteness_idx = ?, vest_white_wool_frac = ?,
                    is_abaxial_pressed_leaf = ?, abaxial_cie_l_sheet_delta = ?
                WHERE catalogNumber = ? AND leaf_id = ?;
                """,
                el_upd,
            )
            if pi_intact_upd:
                conn.executemany(
                    """
                    UPDATE plant_individuals
                    SET axil_wool_gabor_aniso = ?, axil_wool_glcm_contrast = ?,
                        stolon_bridge_score = ?, root_spread_ar = ?
                    WHERE catalogNumber = ? AND plant_individual_id = ?;
                    """,
                    pi_intact_upd,
                )
            if pi_cut_upd:
                conn.executemany(
                    """
                    UPDATE plant_individuals
                    SET axil_wool_gabor_aniso = ?, axil_wool_glcm_contrast = ?,
                        stolon_bridge_score = ?, root_spread_ar = ?,
                        root_branching_density = ?, root_crown_width_mm = ?
                    WHERE catalogNumber = ? AND plant_individual_id = ?;
                    """,
                    pi_cut_upd,
                )
            if vrp_upd:
                conn.executemany(
                    """
                    UPDATE voucher_reproductive_phenology
                    SET capitula_count = ?, corymb_head_count_est = ?,
                        corymb_span_mm = ?, corymb_flatness_ratio = ?, corymb_peduncle_spacing_mm = ?
                    WHERE catalogNumber = ? AND plant_individual_id = ?;
                    """,
                    vrp_upd,
                )
        print(f"[Sync] Committed atomic SQLite updates in {time.time() - t0:.1f}s.", flush=True)

        # Synchronize canonical CSV bridges
        tables_dir = args.data_dir / "tables"
        rm_df = pd.read_sql_query(
            """
            SELECT r.catalogNumber, r.plant_individual_id, r.capitula_count, r.corymb_head_count_est,
                   r.involucre_height_px, r.involucre_width_px, r.involucre_height_mm, r.involucre_width_mm,
                   r.AR_inv, pi.plant_height_cm, pi.scape_to_basal_leaf_ratio, pi.is_bent_stem,
                   r.radiate_head_fraction, r.ray_corona_protrusion,
                   r.phyllary_tip_melanism_l, r.phyllary_tip_melanism_a,
                   r.corymb_span_mm, r.corymb_flatness_ratio, r.corymb_peduncle_spacing_mm
            FROM voucher_reproductive_phenology r
            LEFT JOIN plant_individuals pi
              ON r.catalogNumber = pi.catalogNumber AND r.plant_individual_id = pi.plant_individual_id
            ORDER BY r.catalogNumber, r.plant_individual_id
            """,
            conn,
        )
        atomic_write_text(tables_dir / "voucher_reproductive_metrics.csv", rm_df.to_csv(index=False))

        man_p = tables_dir / "extracted_leaf_manifest.csv"
        if man_p.is_file():
            mdf = pd.read_csv(man_p, low_memory=False)
            lmap = {(c, lid): (v, p2, ab, abv) for v, p2, ab, abv, c, lid in el_upd}
            keys = list(zip(mdf["catalogNumber"].astype(str), mdf["leaf_id"].astype(int)))
            for col_i, col_nm in enumerate(("vest_wool_whiteness_idx", "vest_white_wool_frac", "is_abaxial_pressed_leaf", "abaxial_cie_l_sheet_delta")):
                if col_nm in mdf.columns:
                    orig = mdf[col_nm].tolist()
                    mdf[col_nm] = [lmap[k][col_i] if k in lmap else orig[idx] for idx, k in enumerate(keys)]
            atomic_write_text(man_p, mdf.to_csv(index=False))
        print(f"[Sync] Synchronized canonical CSV bridges in {time.time() - t0:.1f}s total.", flush=True)
    finally:
        conn.close()


def main() -> None:
    ap = argparse.ArgumentParser(description="Combined GPU backfill for Model D, Model C, and exact R5 RGB Flower_MANY deconvolution.")
    ap.add_argument("--db-path", type=Path, default=DEFAULT_DB)
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--r5-cache", type=Path, default=DEFAULT_R5_CACHE)
    ap.add_argument("--model-d-dir", type=Path, default=DEFAULT_MODEL_D_DIR)
    ap.add_argument("--model-c-dir", type=Path, default=DEFAULT_MODEL_C_DIR)
    ap.add_argument("--cache-out", type=Path, default=DEFAULT_OUT_CACHE)
    ap.add_argument("--report-out", type=Path, default=DEFAULT_REPORT)
    ap.add_argument("--gpu-batch", type=int, default=96)
    ap.add_argument("--wave-size", type=int, default=48)
    ap.add_argument("-j", "--io-workers", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--sync-only", action="store_true")
    ap.add_argument("--no-backup", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not args.sync_only:
        _run_gpu_wave_inference(args)
    _sync_cache_to_sqlite_and_csvs(args)


if __name__ == "__main__":
    main()
