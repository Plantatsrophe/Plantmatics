#!/usr/bin/env python3
"""
GPU Corpus Inference Runner for Priority 1 (`plant_detector` R5 `r5_soup_5050`)
+ Priority 2 (`PackeraStemFieldNet` v1 65/35 + Stage 2 full-res `BaseCls`).

Runs batched FP16 CUDA inference across all vouchers in `data/plantmatics.sqlite`
with parallel CPU image prefetch + 16-worker Dijkstra decoding, writing a
crash-resumable JSONL prediction cache for atomic SQLite backfill and future
Model D / Model C crop anchoring.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sqlite3
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np
import torch

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.evaluate_packera_stem_field_v1 import DEFAULT_MODELS, _load_model
from scripts.annotation_and_training.train_packera_stem_base_cls import (
    DEFAULT_R5_PT,
    PackeraStemBaseClassifier,
    compute_base_aux_feats,
    crop_base_patch,
)
from scripts.annotation_and_training.train_packera_stem_field import IMAGENET_MEAN, IMAGENET_STD
from scripts.core.config import resolve_max_workers
from scripts.vision.step02_stem_field_decoder import decode_stem_field_logits
from scripts.vision.step02_stem_field_sidecar import _letterbox_bgr

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_CACHE = DEFAULT_MODELS / "corpus_r5_stemfield_v1_cache.jsonl"
KEEP_R5_CLASSES = frozenset({2, 3, 4, 5, 6, 7})


def _load_voucher_queue(db_path: Path, done_cats: Set[str], limit: int = 0) -> List[Dict[str, Any]]:
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        rows = conn.execute(
            """
            SELECT v.catalogNumber, v.species_standardized AS species, v.image_path,
                   COALESCE(v.pixels_per_mm, el.ppm) AS pixels_per_mm,
                   COALESCE(v.is_calibrated_mm, el.has_cal, 0) AS is_calibrated_mm
            FROM vouchers v
            LEFT JOIN (
                SELECT catalogNumber, MAX(pixels_per_mm) AS ppm,
                       MAX(CASE WHEN blade_length_mm IS NOT NULL THEN 1 ELSE 0 END) AS has_cal
                FROM extracted_leaves
                GROUP BY catalogNumber
            ) el ON el.catalogNumber = v.catalogNumber
            WHERE v.image_path IS NOT NULL AND v.image_path != ''
            ORDER BY v.catalogNumber
            """
        ).fetchall()
    finally:
        conn.close()

    queue: List[Dict[str, Any]] = []
    for r in rows:
        cat = str(r["catalogNumber"])
        if cat in done_cats:
            continue
        ip = Path(str(r["image_path"]))
        if not ip.is_absolute():
            ip = PROJECT_ROOT / ip
        if not ip.is_file():
            continue
        ppm = float(r["pixels_per_mm"]) if (r["pixels_per_mm"] is not None and math.isfinite(float(r["pixels_per_mm"])) and float(r["pixels_per_mm"]) > 0.0) else None
        is_cal = bool(int(r["is_calibrated_mm"] or 0) == 1 and ppm is not None)
        queue.append({
            "catalogNumber": cat,
            "species": str(r["species"] or ""),
            "abs_image_path": str(ip),
            "pixels_per_mm": ppm,
            "is_calibrated_mm": is_cal,
        })
        if limit > 0 and len(queue) >= limit:
            break
    return queue


def _read_and_prep(rec: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Read native image on CPU worker thread and prepare 960x640 letterbox tensor."""
    cv2.setNumThreads(1)
    bgr = cv2.imread(rec["abs_image_path"], cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0 or min(bgr.shape[:2]) < 200:
        return None
    oh, ow = bgr.shape[:2]
    x_sf, lb_meta = _letterbox_bgr(bgr, in_h=960, in_w=640)
    return {"rec": rec, "bgr": bgr, "oh": oh, "ow": ow, "x_sf": x_sf[0], "lb_meta": lb_meta}


def _decode_one(args_t: Tuple[np.ndarray, Dict[str, float], Optional[float], bool]) -> List[Dict[str, Any]]:
    cv2.setNumThreads(1)
    lg, lb_meta, ppm, is_cal = args_t
    return decode_stem_field_logits(
        lg, lb_meta, pixels_per_mm=ppm, is_calibrated_mm=is_cal,
        base_thresh=0.20, apex_thresh=0.22,
    )


@torch.no_grad()
def run_corpus_gpu(args: argparse.Namespace) -> None:
    from ultralytics import YOLO

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    args.cache_jsonl.parent.mkdir(parents=True, exist_ok=True)
    done_cats: Set[str] = set()
    if args.cache_jsonl.is_file() and not args.force:
        with args.cache_jsonl.open("r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    done_cats.add(str(json.loads(line)["catalogNumber"]))
                except Exception:
                    continue

    queue = _load_voucher_queue(args.db_path, done_cats, limit=args.limit)
    print(f"[GPU Backfill] Already cached: {len(done_cats)} | Pending: {len(queue)} | Device: {device}", flush=True)
    if not queue:
        return

    r5_model = YOLO(str(args.r5_pt))
    m_cn, _ = _load_model(args.models_dir / "v1_convnext_small" / "best_stemfield.pt", device)
    m_rn, _ = _load_model(args.models_dir / "v1_resnet50" / "best_stemfield.pt", device)
    bc_ckpt = torch.load(args.models_dir / "v1_base_cls" / "best_base_cls.pt", map_location=device, weights_only=True)
    m_bc = PackeraStemBaseClassifier(pretrained=False).to(device).eval()
    m_bc.load_state_dict(bc_ckpt["model"])

    n_io = resolve_max_workers(args.io_workers, cap=12)
    n_dec = resolve_max_workers(args.decode_workers, cap=16)
    t_start = time.time()
    n_done = 0
    bs = max(1, int(args.batch))

    mode = "w" if args.force else "a"
    with ThreadPoolExecutor(max_workers=n_io) as io_pool, ThreadPoolExecutor(max_workers=n_dec) as dec_pool, args.cache_jsonl.open(mode, encoding="utf-8") as out_f:
        for i0 in range(0, len(queue), bs):
            chunk_recs = queue[i0 : i0 + bs]
            loaded = [x for x in io_pool.map(_read_and_prep, chunk_recs) if x is not None]
            if not loaded:
                continue

            # 1. Batched R5 plant_detector (classes 2..7: floral + fruits + buds + roots)
            bgr_list = [x["bgr"] for x in loaded]
            r5_preds = r5_model.predict(
                bgr_list, imgsz=1280, conf=0.25, iou=0.60,
                verbose=False, device=(0 if device.type == "cuda" else "cpu"),
            )
            r5_by_idx: List[List[List[float]]] = []
            r5_roots_norm: List[List[Dict[str, float]]] = []
            for item, rp in zip(loaded, r5_preds):
                oh, ow = float(item["oh"]), float(item["ow"])
                dets: List[List[float]] = []
                rts: List[Dict[str, float]] = []
                if rp.boxes is not None and len(rp.boxes) > 0:
                    boxes_np = rp.boxes.xyxy.cpu().numpy()
                    cls_np = rp.boxes.cls.cpu().numpy().astype(int)
                    conf_np = rp.boxes.conf.cpu().numpy()
                    for (x1, y1, x2, y2), cid, cf in zip(boxes_np, cls_np, conf_np):
                        if int(cid) not in KEEP_R5_CLASSES:
                            continue
                        xn1, yn1 = float(np.clip(x1 / ow, 0.0, 1.0)), float(np.clip(y1 / oh, 0.0, 1.0))
                        xn2, yn2 = float(np.clip(x2 / ow, 0.0, 1.0)), float(np.clip(y2 / oh, 0.0, 1.0))
                        dets.append([round(xn1, 5), round(yn1, 5), round(xn2, 5), round(yn2, 5), round(float(cf), 4), int(cid)])
                        if int(cid) == 7:
                            rts.append({"x1": xn1, "y1": yn1, "x2": xn2, "y2": yn2, "conf": float(cf)})
                r5_by_idx.append(dets)
                r5_roots_norm.append(rts)

            # 2. Batched PackeraStemFieldNet v1 65/35 ensemble (h-flip TTA, FP16 CUDA)
            xb = torch.from_numpy(np.stack([x["x_sf"] for x in loaded])).to(device, non_blocking=True)
            xf = torch.flip(xb, dims=[3])
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                p_cn0 = m_cn(xb); p_cnf = torch.flip(m_cn(xf), dims=[3]); p_cnf[:, 5] = -p_cnf[:, 5]
                p_rn0 = m_rn(xb); p_rnf = torch.flip(m_rn(xf), dims=[3]); p_rnf[:, 5] = -p_rnf[:, 5]
                lg_b = 0.65 * 0.5 * (p_cn0 + p_cnf) + 0.35 * 0.5 * (p_rn0 + p_rnf)
            lg_np = lg_b.float().cpu().numpy()
            del xb, xf, p_cn0, p_cnf, p_rn0, p_rnf, lg_b

            # 3. Parallel CPU tangent-guided Dijkstra decoding
            dec_jobs = [
                (lg_np[k], loaded[k]["lb_meta"], loaded[k]["rec"]["pixels_per_mm"], loaded[k]["rec"]["is_calibrated_mm"])
                for k in range(len(loaded))
            ]
            stems_batch = list(dec_pool.map(_decode_one, dec_jobs))

            # 4. Batched Stage 2 BaseCls on full-res 7x7 cm BASE crops + fresh R5 Roots
            bc_crops: List[np.ndarray] = []
            bc_auxs: List[np.ndarray] = []
            bc_refs: List[Tuple[int, int]] = []
            for k, (item, st_list, rts) in enumerate(zip(loaded, stems_batch, r5_roots_norm)):
                if not st_list:
                    continue
                oh, ow = float(item["oh"]), float(item["ow"])
                ppm = item["rec"]["pixels_per_mm"]
                is_cal = item["rec"]["is_calibrated_mm"]
                sw_cm = (ow / (ppm * 10.0)) if (is_cal and ppm and ppm > 0.0) else None
                sh_cm = (oh / (ppm * 10.0)) if (is_cal and ppm and ppm > 0.0) else None
                for sj, st in enumerate(st_list):
                    bx_n, by_n = float(st["base_norm"][0]), float(st["base_norm"][1])
                    rgb = crop_base_patch(item["bgr"], bx_n, by_n, sw_cm, sh_cm)
                    bc_crops.append((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0 - IMAGENET_MEAN) / IMAGENET_STD)
                    bc_auxs.append(compute_base_aux_feats(bx_n, by_n, rts, sw_cm, sh_cm))
                    bc_refs.append((k, sj))

            if bc_crops:
                pc_all: List[float] = []
                for b0 in range(0, len(bc_crops), 32):
                    xt = torch.from_numpy(np.stack(bc_crops[b0 : b0 + 32])).to(device, non_blocking=True)
                    at = torch.from_numpy(np.stack(bc_auxs[b0 : b0 + 32])).to(device, non_blocking=True)
                    with torch.amp.autocast("cuda", dtype=torch.float16, enabled=(device.type == "cuda")):
                        p0 = torch.sigmoid(m_bc(xt, at))
                        p1 = torch.sigmoid(m_bc(torch.flip(xt, dims=[3]), at))
                        pc_all.extend((0.5 * (p0 + p1)).float().cpu().numpy().tolist())
                    del xt, at, p0, p1
                for (k, sj), pc in zip(bc_refs, pc_all):
                    st = stems_batch[k][sj]
                    st["cut_prob"] = round(float(pc), 4)
                    st["is_cut_stem"] = bool(float(pc) >= 0.45)

            # 5. Serialize compact resumable JSONL cache
            for item, dets, st_list in zip(loaded, r5_by_idx, stems_batch):
                ser_stems = []
                for st in st_list:
                    pts = st["path_xy"]
                    ser_stems.append({
                        "path_xy": [[round(float(p[0]), 1), round(float(p[1]), 1)] for p in pts],
                        "base_xy": [round(float(st["base_xy"][0]), 1), round(float(st["base_xy"][1]), 1)],
                        "apex_xy": [round(float(st["apex_xy"][0]), 1), round(float(st["apex_xy"][1]), 1)],
                        "plant_height_px": st["plant_height_px"],
                        "plant_height_mm": None if not math.isfinite(float(st["plant_height_mm"])) else st["plant_height_mm"],
                        "plant_height_cm": None if not math.isfinite(float(st["plant_height_cm"])) else st["plant_height_cm"],
                        "tortuosity": st["tortuosity"],
                        "is_bent_stem": bool(st["is_bent_stem"]),
                        "is_cut_stem": bool(st["is_cut_stem"]),
                        "cut_prob": st["cut_prob"],
                        "conf": st["conf"],
                    })
                row_out = {
                    "catalogNumber": item["rec"]["catalogNumber"],
                    "species": item["rec"]["species"],
                    "oh": int(item["oh"]),
                    "ow": int(item["ow"]),
                    "pixels_per_mm": item["rec"]["pixels_per_mm"],
                    "is_calibrated_mm": bool(item["rec"]["is_calibrated_mm"]),
                    "r5_dets": dets,
                    "stems": ser_stems,
                }
                out_f.write(json.dumps(row_out) + "\n")
            out_f.flush()

            n_done += len(loaded)
            if n_done % 240 < bs or n_done == len(queue):
                el = max(time.time() - t_start, 1e-3)
                rate = n_done / el
                rem = max(0, len(queue) - n_done) / max(rate, 1e-6)
                print(f"[GPU Backfill] {n_done}/{len(queue)} ({100.0 * n_done / max(len(queue), 1):.1f}%) | {rate:.2f} img/s | ETA {rem / 60.0:.1f} min", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Run batched FP16 GPU R5 + PackeraStemFieldNet v1 + BaseCls corpus inference.")
    ap.add_argument("--db-path", type=Path, default=DEFAULT_DB)
    ap.add_argument("--models-dir", type=Path, default=DEFAULT_MODELS)
    ap.add_argument("--r5-pt", type=Path, default=DEFAULT_R5_PT)
    ap.add_argument("--cache-jsonl", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--batch", type=int, default=12)
    ap.add_argument("--io-workers", type=int, default=12)
    ap.add_argument("--decode-workers", type=int, default=16)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    run_corpus_gpu(args)


if __name__ == "__main__":
    main()
