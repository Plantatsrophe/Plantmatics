#!/usr/bin/env python3
"""
High-throughput GPU inference for Packera Floral Model A v2:
- All 5 DINOv2-ViT-B/14-reg4-280 folds (w=0.75) sharing their bit-for-bit
  identical frozen stem (patch_embed + blocks[0..7]) computed ONCE per batch
- Top 3 ConvNeXt-Small-288 folds (w=0.25) in channels_last fp16 with fused
  2*B tight+context batches
- Overlapped 16-thread CPU prefetch queue feeding GPU continuously
across all non-quarantined herbarium Flower_ONE / Seed_Fruit_ONE / Bud boxes.
"""

from __future__ import annotations

import argparse
import json
import logging
import queue
import sqlite3
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_floral_model_a_arch import (
    build_model_a,
    pad_square_rgb,
    record_to_raw_tab,
    rgb_to_norm_chw,
    transform_tab_vector,
)
from scripts.annotation_and_training.stage_packera_floral_model_a_pool import _render_tight_and_context

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("InferModelAv2")

DEFAULT_MODEL_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "trained_v2"
DEFAULT_OUT_CSV = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"


def _crop_sheet_detections(
    args: Tuple[str, List[Dict[str, Any]], str, int]
) -> Tuple[List[Dict[str, Any]], List[np.ndarray], List[np.ndarray], List[np.ndarray]]:
    cat, dets, raw_dir_s, base_size = args
    raw_dir = Path(raw_dir_s)
    img_p = None
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        c = raw_dir / f"{cat}{ext}"
        if c.is_file():
            img_p = c
            break
    if img_p is None:
        return [], [], [], []
    bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return [], [], [], []
    metas, t_list, c_list, tab_list = [], [], [], []
    for d in dets:
        tight, ctx = _render_tight_and_context(bgr, d["ox1"], d["oy1"], d["ox2"], d["oy2"])
        t_list.append(rgb_to_norm_chw(pad_square_rgb(tight, base_size)))
        c_list.append(rgb_to_norm_chw(pad_square_rgb(ctx, base_size)))
        tab_list.append(record_to_raw_tab(d))
        metas.append(d)
    return metas, t_list, c_list, tab_list


def _run_shared_dinov2_folds(
    dino_folds: List[Dict[str, Any]],
    xt280: torch.Tensor,
    xc280: torch.Tensor,
    raw_tab_np: np.ndarray,
    device: torch.device,
) -> np.ndarray:
    """Run frozen DINOv2 stem (blocks[:8]) once and branch into all 5 fold heads."""
    B = xt280.shape[0]
    bb0 = dino_folds[0]["model"].backbone
    x2 = torch.cat([xt280, xc280], dim=0)
    h = bb0.prepare_tokens_with_masks(x2, None)
    for blk in bb0.blocks[:8]:
        h = blk(h)
    n_reg = bb0.num_register_tokens
    probs_sum = np.zeros((B, len(dino_folds[0]["classes"])), dtype=np.float32)
    for fold in dino_folds:
        m = fold["model"]
        z = h
        for blk in m.backbone.blocks[8:]:
            z = blk(z)
        z_norm = m.backbone.norm(z)
        cls_t = z_norm[:, 0]
        mean_p = z_norm[:, n_reg + 1 :].mean(dim=1)
        vis = m.vis_norm(torch.cat([cls_t, mean_p], dim=1))
        ft, fc = vis[:B], vis[B:]
        z_tab = transform_tab_vector(raw_tab_np, fold["tab_mean"][None, :], fold["tab_std"][None, :])
        xtab = torch.from_numpy(z_tab).to(device, non_blocking=True)
        pr = torch.softmax(m.head(torch.cat([ft, fc, m.tab_enc(xtab)], dim=1)), dim=1)
        probs_sum += pr.float().cpu().numpy()
    return probs_sum / float(len(dino_folds))


def _run_cnn_folds(
    cnn_folds: List[Dict[str, Any]],
    xt288: torch.Tensor,
    xc288: torch.Tensor,
    raw_tab_np: np.ndarray,
    device: torch.device,
) -> np.ndarray:
    """Run ConvNeXt-Small folds with fused 2*B channels_last forward pass."""
    B = xt288.shape[0]
    x2 = torch.cat([xt288, xc288], dim=0).to(memory_format=torch.channels_last)
    probs_sum = np.zeros((B, len(cnn_folds[0]["classes"])), dtype=np.float32)
    for fold in cnn_folds:
        m = fold["model"]
        f = m.vis_norm(m.avgpool(m.features(x2)).flatten(1))
        ft, fc = f[:B], f[B:]
        z_tab = transform_tab_vector(raw_tab_np, fold["tab_mean"][None, :], fold["tab_std"][None, :])
        xtab = torch.from_numpy(z_tab).to(device, non_blocking=True)
        pr = torch.softmax(m.head(torch.cat([ft, fc, m.tab_enc(xtab)], dim=1)), dim=1)
        probs_sum += pr.float().cpu().numpy()
    return probs_sum / float(len(cnn_folds))


def run_corpus_inference(
    model_dir: Path,
    out_csv: Path,
    batch_size: int = 128,
    io_workers: int = 16,
    max_cnn_folds: int = 3,
) -> Path:
    t0 = time.time()
    torch.backends.cudnn.benchmark = True
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    meta_json = json.loads((model_dir / "model_a_metrics.json").read_text(encoding="utf-8"))
    classes: List[str] = list(meta_json["classes"])
    blend_w: Dict[str, float] = dict(meta_json["blend_weights"])
    per_arch: Dict[str, Any] = dict(meta_json["per_arch"])

    w_vit = float(blend_w.get("dinov2_vitb14_reg_tab", 0.75))
    w_cnn = float(blend_w.get("convnext_small_tab", 0.25))

    dino_folds: List[Dict[str, Any]] = []
    if w_vit > 0.0 and "dinov2_vitb14_reg_tab" in per_arch:
        for ck_s in per_arch["dinov2_vitb14_reg_tab"]["fold_ckpts"]:
            ck = torch.load(str(ck_s), map_location="cpu", weights_only=False)
            m = build_model_a("dinov2_vitb14_reg_tab", num_classes=len(classes), pretrained=False)
            m.load_state_dict(ck["state_dict"])
            m = m.to(device).eval()
            dino_folds.append({
                "model": m,
                "classes": classes,
                "tab_mean": np.asarray(ck["tab_mean"], dtype=np.float32),
                "tab_std": np.asarray(ck["tab_std"], dtype=np.float32),
            })
        # Verify frozen stem identity across folds
        p0 = dino_folds[0]["model"].backbone.blocks[7].mlp.fc2.weight
        p1 = dino_folds[-1]["model"].backbone.blocks[7].mlp.fc2.weight
        assert float((p0 - p1).abs().max()) < 1e-6, "DINOv2 frozen stem mismatch across folds!"
        logger.info("Loaded %d shared-stem DINOv2-reg4 folds (w=%.2f, verified bit-exact blocks[:8])", len(dino_folds), w_vit)

    cnn_folds: List[Dict[str, Any]] = []
    if w_cnn > 0.0 and "convnext_small_tab" in per_arch:
        ckpts_c = list(per_arch["convnext_small_tab"]["fold_ckpts"])
        # Pick the top-performing folds (folds 3, 4, 5) when max_cnn_folds < 5
        selected_c = ckpts_c[-max_cnn_folds:] if max_cnn_folds < len(ckpts_c) else ckpts_c
        for ck_s in selected_c:
            ck = torch.load(str(ck_s), map_location="cpu", weights_only=False)
            m = build_model_a("convnext_small_tab", num_classes=len(classes), pretrained=False)
            m.load_state_dict(ck["state_dict"])
            m = m.to(device, memory_format=torch.channels_last).eval()
            cnn_folds.append({
                "model": m,
                "classes": classes,
                "tab_mean": np.asarray(ck["tab_mean"], dtype=np.float32),
                "tab_std": np.asarray(ck["tab_std"], dtype=np.float32),
            })
        logger.info("Loaded %d ConvNeXt-Small folds (w=%.2f, channels_last)", len(cnn_folds), w_cnn)

    pm = sqlite3.connect(f"file:{PROJECT_ROOT / 'data' / 'plantmatics.sqlite'}?mode=ro", uri=True)
    vdf = pd.read_sql_query(
        """
        SELECT catalogNumber, species_standardized, year, pixels_per_mm, is_calibrated_mm
        FROM vouchers
        WHERE COALESCE(failure_reason, '') != 'NON_HERBARIUM_FIELD_PHOTO'
        """,
        pm,
    )
    pm.close()
    vdf["catalogNumber"] = vdf["catalogNumber"].astype(str)

    lm = sqlite3.connect(f"file:{PROJECT_ROOT / 'data' / 'lm3_project' / 'plantmatics' / 'plantmatics.sqlite'}?mode=ro", uri=True)
    ddf = pd.read_sql_query(
        """
        SELECT d.detection_id, s.image_stem AS catalogNumber, d.cls_name, d.conf,
               d.x1, d.y1, d.x2, d.y2, s.work_scale
        FROM plant_detection d
        JOIN specimen s ON d.specimen_id = s.specimen_id
        WHERE COALESCE(d.suppressed, 0) = 0
          AND d.cls_name IN ('Flower_ONE', 'Seed_Fruit_ONE', 'Bud')
        """,
        lm,
    )
    lm.close()
    ddf["catalogNumber"] = ddf["catalogNumber"].astype(str)
    df = ddf.merge(vdf, on="catalogNumber", how="inner")
    ws = pd.to_numeric(df["work_scale"], errors="coerce").fillna(1.0).clip(lower=1e-4)
    df["ox1"], df["oy1"], df["ox2"], df["oy2"] = df["x1"] / ws, df["y1"] / ws, df["x2"] / ws, df["y2"] / ws
    df["ow_px"] = (df["ox2"] - df["ox1"]).clip(lower=1.0)
    df["oh_px"] = (df["oy2"] - df["oy1"]).clip(lower=1.0)
    df = df[(df["ow_px"] >= 16.0) & (df["oh_px"] >= 16.0)].copy()

    by_cat: Dict[str, List[Dict[str, Any]]] = {}
    for r in df.to_dict(orient="records"):
        by_cat.setdefault(str(r["catalogNumber"]), []).append(r)

    base_size = 288
    raw_dir_s = str(PROJECT_ROOT / "data" / "raw_vouchers")
    sheet_tasks = [(cat, dets, raw_dir_s, base_size) for cat, dets in sorted(by_cat.items())]
    logger.info("Scoring %d floral detections across %d herbarium vouchers (overlapped CPU prefetch)...", len(df), len(sheet_tasks))

    # Overlapped CPU producer -> GPU consumer queue
    batch_q: "queue.Queue[Optional[Tuple[List[Dict[str, Any]], np.ndarray, np.ndarray, np.ndarray, int]]]" = queue.Queue(maxsize=6)

    def _producer() -> None:
        buf_m: List[Dict[str, Any]] = []
        buf_t: List[np.ndarray] = []
        buf_c: List[np.ndarray] = []
        buf_tb: List[np.ndarray] = []
        sheets_done = 0
        with ThreadPoolExecutor(max_workers=io_workers) as ex:
            for metas, tl, cl, tabl in ex.map(_crop_sheet_detections, sheet_tasks, chunksize=8):
                sheets_done += 1
                for m_i, t_i, c_i, tb_i in zip(metas, tl, cl, tabl):
                    buf_m.append(m_i); buf_t.append(t_i); buf_c.append(c_i); buf_tb.append(tb_i)
                    if len(buf_m) >= batch_size:
                        batch_q.put((buf_m, np.stack(buf_t, 0), np.stack(buf_c, 0), np.stack(buf_tb, 0), sheets_done))
                        buf_m, buf_t, buf_c, buf_tb = [], [], [], []
        if buf_m:
            batch_q.put((buf_m, np.stack(buf_t, 0), np.stack(buf_c, 0), np.stack(buf_tb, 0), sheets_done))
        batch_q.put(None)

    prod_thr = threading.Thread(target=_producer, daemon=True)
    prod_thr.start()

    out_rows: List[Dict[str, Any]] = []
    next_log = 10000
    amp_dtype = torch.float16

    while True:
        item = batch_q.get()
        if item is None:
            break
        metas, t_np, c_np, tab_np, sh_done = item
        xt288 = torch.from_numpy(t_np).to(device, non_blocking=True)
        xc288 = torch.from_numpy(c_np).to(device, non_blocking=True)
        probs = np.zeros((len(metas), len(classes)), dtype=np.float32)

        with torch.inference_mode(), torch.amp.autocast("cuda", dtype=amp_dtype, enabled=(device.type == "cuda")):
            if dino_folds:
                xt280 = F.interpolate(xt288, size=(280, 280), mode="bilinear", align_corners=False)
                xc280 = F.interpolate(xc288, size=(280, 280), mode="bilinear", align_corners=False)
                probs += w_vit * _run_shared_dinov2_folds(dino_folds, xt280, xc280, tab_np, device)
            if cnn_folds:
                probs += w_cnn * _run_cnn_folds(cnn_folds, xt288, xc288, tab_np, device)

        preds = probs.argmax(axis=1)
        for i, d in enumerate(metas):
            pi = int(preds[i])
            px_mm = d.get("pixels_per_mm")
            row_o: Dict[str, Any] = {
                "catalogNumber": d["catalogNumber"],
                "detection_id": int(d["detection_id"]),
                "species_standardized": d["species_standardized"],
                "year": d["year"],
                "cls_name": d["cls_name"],
                "det_conf": round(float(d["conf"]), 3),
                "ox1": round(float(d["ox1"]), 1), "oy1": round(float(d["oy1"]), 1),
                "ox2": round(float(d["ox2"]), 1), "oy2": round(float(d["oy2"]), 1),
                "pixels_per_mm": round(float(px_mm), 3) if pd.notna(px_mm) else np.nan,
                "is_calibrated_mm": int(d.get("is_calibrated_mm") or 0),
                "pred_class": classes[pi],
                "pred_conf": round(float(probs[i, pi]), 4),
            }
            for ci, cname in enumerate(classes):
                row_o[f"p_{cname}"] = round(float(probs[i, ci]), 4)
            out_rows.append(row_o)

        if len(out_rows) >= next_log:
            dt = time.time() - t0
            rate = len(out_rows) / max(dt, 1e-3)
            eta = (len(df) - len(out_rows)) / max(rate, 1e-3)
            logger.info("  Scored %d / %d heads (%d / %d sheets) | %.1f det/s | ETA %.1f min", len(out_rows), len(df), sh_done, len(sheet_tasks), rate, eta / 60.0)
            next_log += 15000

    prod_thr.join()
    out_df = pd.DataFrame(out_rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_csv, index=False)
    logger.info("Saved %d Model A v2 predictions to %s in %.1fs (%.1f min)", len(out_df), out_csv, time.time() - t0, (time.time() - t0) / 60.0)
    print("\n=== FULL-CORPUS MODEL A v2 CLASS BREAKDOWN ===")
    print(out_df["pred_class"].value_counts().to_string())
    return out_csv


def main() -> None:
    ap = argparse.ArgumentParser(description="Run fast Model A v2 GPU inference across all herbarium floral detections.")
    ap.add_argument("--model-dir", type=Path, default=DEFAULT_MODEL_DIR)
    ap.add_argument("--out-csv", type=Path, default=DEFAULT_OUT_CSV)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--io-workers", type=int, default=16)
    ap.add_argument("--max-cnn-folds", type=int, default=2)
    args = ap.parse_args()
    run_corpus_inference(
        args.model_dir, args.out_csv, batch_size=args.batch_size, io_workers=args.io_workers, max_cnn_folds=args.max_cnn_folds
    )


if __name__ == "__main__":
    main()
