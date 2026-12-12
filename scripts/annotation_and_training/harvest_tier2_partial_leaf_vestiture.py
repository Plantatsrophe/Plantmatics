#!/usr/bin/env python3
"""
GPU Tier 2 Partial-Leaf & Unsegmented-Leaf Vestiture Harvester
(`harvest_tier2_partial_leaf_vestiture.py`).

Runs our fine-tuned Round 5 `plant_detector` (`r5_soup_5050`, classes `0=Leaf_WHOLE`,
`1=Leaf_PARTIAL`) + Priority 3 Model D Leaf (`ConvNeXt-Tiny` + `ResNet50` 55/45,
exact 4x dihedral TTA, FP16 CUDA) across all herbarium sheets in `data/plantmatics.sqlite`.

Harvests ONLY non-overlapping partial/unsegmented leaves (`IoU < 0.45` against existing
`extracted_leaves`), drops Model D `is_unusable` crops automatically, assigns each crop
to its ramet `plant_individual_id` and `leaf_zone` (`basal` vs. `cauline`) via
`PackeraStemFieldNet` polylines, and atomically populates `leaf_partial_vestiture`
without touching EFA/ECT outline tables.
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
from ultralytics import YOLO

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.backfill_models_cd_and_r5_rgb import (
    DEFAULT_MODEL_D_DIR,
    EASTERN_NA_15,
    _fin_or_none,
    _infer_dual_ensemble_gpu,
    _load_pt_model,
    _match_stems_to_pids,
    _resize_rgb_u8,
)
from scripts.annotation_and_training.packera_vestiture_model_d_arch import DualStreamVestitureNet
from scripts.annotation_and_training.run_gpu_corpus_r5_stemfield_v1 import (
    DEFAULT_CACHE as DEFAULT_R5_CACHE,
    DEFAULT_DB,
    DEFAULT_R5_PT,
)
from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_stem_field_decoder import project_point_onto_polyline
from scripts.vision.step02_vestiture_sidecar import (
    decode_model_d_leaf_logits,
    select_non_overlapping_partial_leaf_boxes,
)

DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_models"
DEFAULT_CACHE_OUT = DEFAULT_OUT_DIR / "corpus_tier2_partial_vestiture_cache.jsonl"
DEFAULT_REPORT_OUT = DEFAULT_OUT_DIR / "tier2_partial_vestiture_report.txt"

_DDL_LEAF_PARTIAL_VEST = """
CREATE TABLE IF NOT EXISTS leaf_partial_vestiture (
    catalogNumber TEXT NOT NULL,
    plant_individual_id INTEGER NOT NULL DEFAULT 0,
    partial_id INTEGER NOT NULL,
    bbox_x1 INTEGER, bbox_y1 INTEGER, bbox_x2 INTEGER, bbox_y2 INTEGER,
    leaf_zone TEXT DEFAULT 'basal',
    det_conf REAL,
    vest_wool_whiteness_idx REAL,
    vest_white_wool_frac REAL,
    is_abaxial_pressed_leaf INTEGER DEFAULT 0,
    abaxial_cie_l_sheet_delta REAL,
    PRIMARY KEY (catalogNumber, plant_individual_id, partial_id),
    FOREIGN KEY (catalogNumber, plant_individual_id)
        REFERENCES plant_individuals(catalogNumber, plant_individual_id) ON DELETE CASCADE
);
CREATE INDEX IF NOT EXISTS idx_leaf_partial_vest_cat ON leaf_partial_vestiture(catalogNumber);
"""


def _read_bgr_worker(job: Dict[str, Any]) -> Optional[Tuple[Dict[str, Any], np.ndarray]]:
    cv2.setNumThreads(1)
    p = PROJECT_ROOT / str(job["image_path"])
    if not p.is_file():
        return None
    img = cv2.imread(str(p), cv2.IMREAD_COLOR)
    if img is None or img.size == 0 or min(img.shape[:2]) < 400:
        return None
    return job, img


def _crop_dual_leaf_patches(
    img_bgr: np.ndarray,
    boxes_xyxy: Sequence[Tuple[int, int, int, int]],
    ppm: float,
    is_cal: bool,
) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    cv2.setNumThreads(1)
    sh, sw = img_bgr.shape[:2]
    full_l, macro_l = [], []
    for bx1, by1, bx2, by2 in boxes_xyxy:
        bw, bh = max(1, bx2 - bx1), max(1, by2 - by1)
        px, py = max(16, int(round(0.24 * bw))), max(16, int(round(0.24 * bh)))
        crop = img_bgr[max(0, by1 - py) : min(sh, by2 + py), max(0, bx1 - px) : min(sw, bx2 + px)]
        if crop.size == 0:
            crop = img_bgr[max(0, by1) : min(sh, by2), max(0, bx1) : min(sw, bx2)]
        cx, cy = 0.5 * (bx1 + bx2), 0.5 * (by1 + by2)
        half = float(np.clip(7.0 * ppm, 64.0, max(64.0, 0.45 * min(bw, bh)))) if is_cal else float(np.clip(0.38 * min(bw, bh), 64.0, 224.0))
        macro = img_bgr[
            int(round(max(0.0, cy - half))) : int(round(min(float(sh), cy + half))),
            int(round(max(0.0, cx - half))) : int(round(min(float(sw), cx + half))),
        ]
        if macro.size == 0:
            macro = crop
        full_l.append(_resize_rgb_u8(crop))
        macro_l.append(_resize_rgb_u8(macro))
    return full_l, macro_l


def _assign_pid_and_zone(
    box: Tuple[int, int, int, int],
    pids: Sequence[int],
    anchors_by_pid: Dict[int, Tuple[float, float]],
    best_stem_by_pid: Dict[int, Dict[str, Any]],
    sh: int,
    sw: int,
    ppm: float,
    is_cal: bool,
) -> Tuple[int, str]:
    cx, cy = 0.5 * (box[0] + box[2]), 0.5 * (box[1] + box[3])
    pid = min(anchors_by_pid, key=lambda k: (cx - anchors_by_pid[k][0]) ** 2 + (cy - anchors_by_pid[k][1]) ** 2) if anchors_by_pid else pids[0]
    st = best_stem_by_pid.get(pid)
    if st is not None and st.get("path_xy") and len(st["path_xy"]) >= 2:
        pts = np.asarray(st["path_xy"], dtype=np.float64)
        s_norm, d_perp = project_point_onto_polyline((cx, cy), pts)
        perp_cap = (45.0 * ppm) if is_cal else (0.08 * math.hypot(sw, sh))
        if d_perp <= perp_cap:
            return pid, ("cauline" if s_norm >= 0.28 else "basal")
    anc = anchors_by_pid.get(pid)
    if anc is not None and cy < min(0.62 * float(anc[1]), 0.45 * sh):
        return pid, "cauline"
    return pid, "basal"


def _run_gpu_tier2_harvest(args: argparse.Namespace) -> None:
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
        el_df = pd.read_sql_query("SELECT catalogNumber, bbox_x1, bbox_y1, bbox_x2, bbox_y2 FROM extracted_leaves", conn)
    finally:
        conn.close()

    pi_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in pi_df.to_dict("records"):
        pi_by_cat[str(r["catalogNumber"])].append(r)
    ex_boxes_by_cat: Dict[str, List[Tuple[int, int, int, int]]] = defaultdict(list)
    for r in el_df.to_dict("records"):
        b = (_fin_or_none(r["bbox_x1"]), _fin_or_none(r["bbox_y1"]), _fin_or_none(r["bbox_x2"]), _fin_or_none(r["bbox_y2"]))
        if all(v is not None for v in b):
            ex_boxes_by_cat[str(r["catalogNumber"])].append((int(round(b[0])), int(round(b[1])), int(round(b[2])), int(round(b[3]))))

    jobs: List[Dict[str, Any]] = []
    for cat in sorted(r5_cache.keys()):
        if cat in done_cats or cat not in v_map or cat not in pi_by_cat:
            continue
        jobs.append({
            "catalogNumber": cat, "image_path": v_map[cat], "r5_pred": r5_cache[cat],
            "pi_rows": pi_by_cat[cat], "ex_boxes": ex_boxes_by_cat.get(cat, []),
        })
    if args.limit > 0:
        jobs = jobs[: args.limit]
    print(f"[Tier 2 Harvest] Already cached: {len(done_cats)} | Pending: {len(jobs)} | Device={device}", flush=True)
    if not jobs:
        return

    r5_model = YOLO(str(args.r5_pt))
    lc = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "leaf_convnext_tiny.pt", device, task="leaf")
    lr = _load_pt_model(DualStreamVestitureNet, args.model_d_dir / "leaf_resnet50.pt", device, task="leaf")
    mean_t = torch.tensor([0.485, 0.456, 0.406], device=device).view(1, 3, 1, 1)
    std_t = torch.tensor([0.229, 0.224, 0.225], device=device).view(1, 3, 1, 1)

    n_io = resolve_max_workers(args.io_workers, cap=16)
    wave_sz = max(16, int(args.wave_size))
    tot_done, tot_kept_partials = 0, 0

    with ThreadPoolExecutor(max_workers=n_io) as pool, args.cache_out.open("a", encoding="utf-8") as out_fh:
        for w0 in range(0, len(jobs), wave_sz):
            loaded = [x for x in pool.map(_read_bgr_worker, jobs[w0 : w0 + wave_sz]) if x is not None]
            if not loaded:
                continue
            w_jobs = [x[0] for x in loaded]
            w_imgs = [x[1] for x in loaded]

            # 1. Batched R5 YOLO26x detection (classes 0=Leaf_WHOLE, 1=Leaf_PARTIAL)
            det_res: List[Any] = []
            for bi in range(0, len(w_imgs), args.r5_batch):
                det_res.extend(
                    r5_model.predict(
                        w_imgs[bi : bi + args.r5_batch], imgsz=1280, conf=args.min_conf,
                        classes=[0, 1], half=(device.type == "cuda"), device=(0 if device.type == "cuda" else "cpu"),
                        verbose=False,
                    )
                )

            # 2. Deduplicate against existing extracted_leaves + crop dual-stream patches
            sheet_meta: List[Dict[str, Any]] = []
            all_full: List[np.ndarray] = []
            all_macro: List[np.ndarray] = []
            slices: List[Tuple[int, int]] = []
            for job, img_bgr, dres in zip(w_jobs, w_imgs, det_res):
                sh, sw = img_bgr.shape[:2]
                pred = job["r5_pred"]
                ppm_raw = _fin_or_none(pred.get("pixels_per_mm"))
                is_cal = bool(pred.get("is_calibrated_mm") and ppm_raw is not None and ppm_raw > 2.0)
                ppm = float(ppm_raw) if is_cal else (max(sw, sh) / 420.0)

                raw_cands: List[Tuple[Tuple[int, int, int, int], float]] = []
                if dres.boxes is not None and len(dres.boxes) > 0:
                    xyxy = dres.boxes.xyxy.cpu().numpy()
                    confs = dres.boxes.conf.cpu().numpy()
                    for bx, cf in zip(xyxy, confs):
                        x1, y1 = max(0, int(round(bx[0]))), max(0, int(round(bx[1])))
                        x2, y2 = min(sw, int(round(bx[2]))), min(sh, int(round(bx[3])))
                        raw_cands.append(((y1, x1, y2, x2), float(cf)))

                kept = select_non_overlapping_partial_leaf_boxes(
                    raw_cands, job["ex_boxes"], min_conf=args.min_conf,
                    max_iou_existing=0.45, max_partials=args.max_partials,
                )
                s0 = len(all_full)
                if kept:
                    fl, ml = _crop_dual_leaf_patches(img_bgr, [b for b, _ in kept], ppm, is_cal)
                    all_full.extend(fl); all_macro.extend(ml)
                slices.append((s0, len(all_full)))
                sheet_meta.append({"job": job, "kept": kept, "sh": sh, "sw": sw, "ppm": ppm, "is_cal": is_cal})

            # 3. Batched Model D Leaf 4x-dihedral-TTA inference on GPU
            lg_all = _infer_dual_ensemble_gpu(
                lc, lr, all_full, all_macro, w_cn=0.55, batch_size=args.gpu_batch,
                device=device, mean_t=mean_t, std_t=std_t,
            )

            # 4. Decode, drop unusable, assign ramet PID + basal/cauline zone, flush JSONL
            for sm, (s0, s1) in zip(sheet_meta, slices):
                job = sm["job"]
                cat = str(job["catalogNumber"])
                pi_rows = job["pi_rows"]
                pids = sorted({int(r["plant_individual_id"]) for r in pi_rows})
                crowns = {int(r["plant_individual_id"]): (float(r["crown_x"]), float(r["crown_y"])) for r in pi_rows if _fin_or_none(r.get("crown_x")) is not None and _fin_or_none(r.get("crown_y")) is not None}
                best_st = _match_stems_to_pids(job["r5_pred"].get("stems") or [], pids, crowns, sm["sh"], sm["sw"], sm["ppm"] if sm["is_cal"] else None)
                anchors = {pid: (float(best_st[pid]["base_xy"][0]), float(best_st[pid]["base_xy"][1])) if (pid in best_st and best_st[pid].get("base_xy")) else crowns[pid] for pid in pids if (pid in best_st or pid in crowns)}

                rows_out: List[Dict[str, Any]] = []
                for k, (box, conf) in enumerate(sm["kept"]):
                    dec = decode_model_d_leaf_logits(lg_all[s0 + k])
                    vs = _fin_or_none(dec["vestiture_score"])
                    if dec["is_unusable"] or vs is None:
                        continue
                    pid, lz = _assign_pid_and_zone(box, pids, anchors, best_st, sm["sh"], sm["sw"], sm["ppm"], sm["is_cal"])
                    ab = 1 if dec["is_abaxial_pressed_leaf"] else 0
                    rows_out.append({
                        "p": pid, "b": list(box), "z": lz, "c": round(conf, 3),
                        "v": vs, "p2": _fin_or_none(dec["p_vest_ge2"]), "ab": ab,
                    })
                out_fh.write(json.dumps({"catalogNumber": cat, "partials": rows_out}, separators=(",", ":")) + "\n")
                tot_done += 1
                tot_kept_partials += len(rows_out)
            out_fh.flush()
            del w_imgs, loaded, all_full, all_macro
            if (tot_done % 480) < wave_sz or (w0 + wave_sz) >= len(jobs):
                dt = max(time.time() - t0, 1e-3)
                vram = (torch.cuda.max_memory_allocated() / (1024 ** 3)) if device.type == "cuda" else 0.0
                eta = (len(jobs) - tot_done) / max(tot_done / dt, 1e-3) / 60.0
                print(f"  [Tier2] {tot_done}/{len(jobs)} sheets | +{tot_kept_partials} usable partial leaves | {tot_done/dt:.1f} sh/s | VRAM={vram:.2f} GB | ETA={eta:.1f} min", flush=True)


def _sync_tier2_to_sqlite(args: argparse.Namespace) -> None:
    t0 = time.time()
    rows_ins: List[Tuple[Any, ...]] = []
    n_sheets = 0
    by_cat_cnt: Dict[str, int] = {}
    with args.cache_out.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            cat = str(rec["catalogNumber"])
            n_sheets += 1
            pts = rec.get("partials") or []
            by_cat_cnt[cat] = len(pts)
            per_pid_idx: Dict[int, int] = defaultdict(int)
            for p in pts:
                pid = int(p["p"])
                per_pid_idx[pid] += 1
                bx = p["b"]
                vs = _fin_or_none(p["v"])
                ab = int(p["ab"])
                rows_ins.append((
                    cat, pid, per_pid_idx[pid], int(bx[0]), int(bx[1]), int(bx[2]), int(bx[3]),
                    str(p["z"]), _fin_or_none(p["c"]), vs, _fin_or_none(p["p2"]), ab, (vs if ab == 1 else None),
                ))

    conn = sqlite3.connect(str(args.db_path), timeout=60.0)
    try:
        sp_map = dict(conn.execute("SELECT catalogNumber, species_standardized FROM vouchers").fetchall())
        lines = [
            f"=== TIER 2 LEAF_PARTIAL MODEL D HARVEST SUMMARY (dry_run={args.dry_run}) ===",
            f"Sheets scanned: {n_sheets} | Usable partial leaves harvested: {len(rows_ins)} ({len(rows_ins)/max(n_sheets,1):.2f} / sheet)",
            "",
            f"{'Species':25s} | {'Sheets':>6s} | {'Partials':>8s} | {'Mean/Sh':>7s} | {'VestMed':>7s} | {'Abax%':>5s}",
            "-" * 74,
        ]
        sp_rows = defaultdict(list)
        for r in rows_ins:
            sp = sp_map.get(r[0], "")
            if sp in EASTERN_NA_15:
                sp_rows[sp].append((r[9], r[11]))
        sp_sh = defaultdict(int)
        for cat in by_cat_cnt:
            sp = sp_map.get(cat, "")
            if sp in EASTERN_NA_15:
                sp_sh[sp] += 1
        for sp in EASTERN_NA_15:
            vals = sp_rows[sp]
            ns = sp_sh[sp]
            vm = float(np.median([v[0] for v in vals if v[0] is not None])) if vals else float("nan")
            abp = 100.0 * float(np.mean([v[1] for v in vals])) if vals else float("nan")
            lines.append(f"{sp:25s} | {ns:6d} | {len(vals):8d} | {len(vals)/max(ns,1):7.2f} | {vm:7.3f} | {abp:5.1f}")
        report_txt = "\n".join(lines) + "\n"
        print(report_txt, flush=True)
        atomic_write_text(args.report_out, report_txt)

        if args.dry_run:
            print("[Tier 2 Sync] Dry-run finished — zero SQLite changes written.", flush=True)
            return

        with conn:
            conn.executescript(_DDL_LEAF_PARTIAL_VEST)
            conn.execute("DELETE FROM leaf_partial_vestiture;")
            conn.executemany(
                """
                INSERT OR REPLACE INTO leaf_partial_vestiture (
                    catalogNumber, plant_individual_id, partial_id, bbox_x1, bbox_y1, bbox_x2, bbox_y2,
                    leaf_zone, det_conf, vest_wool_whiteness_idx, vest_white_wool_frac,
                    is_abaxial_pressed_leaf, abaxial_cie_l_sheet_delta
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
                """,
                rows_ins,
            )
        print(f"[Tier 2 Sync] Committed {len(rows_ins)} rows to leaf_partial_vestiture in {time.time() - t0:.1f}s.", flush=True)
    finally:
        conn.close()


def main() -> None:
    ap = argparse.ArgumentParser(description="GPU Tier 2 Leaf_PARTIAL Model D vestiture harvester.")
    ap.add_argument("--db-path", type=Path, default=DEFAULT_DB)
    ap.add_argument("--r5-cache", type=Path, default=DEFAULT_R5_CACHE)
    ap.add_argument("--r5-pt", type=Path, default=DEFAULT_R5_PT)
    ap.add_argument("--model-d-dir", type=Path, default=DEFAULT_MODEL_D_DIR)
    ap.add_argument("--cache-out", type=Path, default=DEFAULT_CACHE_OUT)
    ap.add_argument("--report-out", type=Path, default=DEFAULT_REPORT_OUT)
    ap.add_argument("--min-conf", type=float, default=0.30)
    ap.add_argument("--max-partials", type=int, default=16)
    ap.add_argument("--r5-batch", type=int, default=16)
    ap.add_argument("--gpu-batch", type=int, default=128)
    ap.add_argument("--wave-size", type=int, default=64)
    ap.add_argument("-j", "--io-workers", type=int, default=16)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--sync-only", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not args.sync_only:
        _run_gpu_tier2_harvest(args)
    _sync_tier2_to_sqlite(args)


if __name__ == "__main__":
    main()
