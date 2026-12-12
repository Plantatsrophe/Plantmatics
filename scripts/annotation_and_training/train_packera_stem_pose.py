#!/usr/bin/env python3
"""
Build dataset, train, evaluate, and boost/export Priority 2 (Option A)
Whole-Sheet Packera Stem Polyline Pose (`YOLO26-pose`, 2 classes:
`stem_intact`, `stem_cut`; 16 uniform arc-length spine keypoints
`BASE -> apical meristem`).

Supports two modes:
  1. `--boost-drafts`: Train fast bootstrap v0.5 on verified sheets and
     regenerate clean per-plant drafts ONLY for `pending` sheets (never
     touching verified or skipped labels).
  2. Full training + physical `cm` MAE evaluation + ONNX export.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.stage_packera_stem_pose_pool import (
    N_SPINE_KPTS,
    STEM_CLASSES,
    polyline_metrics_cm,
    resample_polyline_uniform,
)
from scripts.core.io_utils import atomic_write_text

DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_batch1"
DEFAULT_RESERVE = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1" / "unseen_test_reserve.json"
DEFAULT_MODELS_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_models"


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _smooth_and_simplify_kpts(kpts_norm: np.ndarray, eps: float = 0.013) -> List[List[float]]:
    """Smooth interior spine keypoints gently and simplify via Douglas-Peucker to 2..6 editable points."""
    arr = np.clip(np.asarray(kpts_norm, dtype=np.float64)[:, :2], 0.0, 1.0)
    if arr.shape[0] < 2:
        return []
    sm = arr.copy()
    if sm.shape[0] >= 4:
        for i in range(1, sm.shape[0] - 1):
            sm[i] = 0.20 * arr[i - 1] + 0.60 * arr[i] + 0.20 * arr[i + 1]
    pts_cv = (sm * 1000.0).astype(np.float32).reshape(-1, 1, 2)
    approx = cv2.approxPolyDP(pts_cv, epsilon=eps * 1000.0, closed=False).reshape(-1, 2) / 1000.0
    if len(approx) < 2:
        approx = np.vstack([sm[0], sm[-1]])
    approx[0], approx[-1] = arr[0], arr[-1]
    if len(approx) > 6:
        idx = np.linspace(0, len(approx) - 1, 6).round().astype(int)
        approx = approx[idx]
    return [[round(float(np.clip(x, 0.0, 1.0)), 6), round(float(np.clip(y, 0.0, 1.0)), 6)] for x, y in approx]


def _dedup_pred_stems(preds: List[Dict[str, Any]], endpoint_thresh: float = 0.035) -> List[Dict[str, Any]]:
    """Suppress near-duplicate predicted stems with matching BASE+APEX endpoints (keep higher conf)."""
    preds_s = sorted(preds, key=lambda d: -float(d.get("conf", 0.0)))
    kept: List[Dict[str, Any]] = []
    for p in preds_s:
        k_p = np.asarray(p["kpts16"], dtype=np.float64)
        dup = False
        for q in kept:
            k_q = np.asarray(q["kpts16"], dtype=np.float64)
            d_base = float(np.hypot(k_p[0, 0] - k_q[0, 0], k_p[0, 1] - k_q[0, 1]))
            d_apex = float(np.hypot(k_p[-1, 0] - k_q[-1, 0], k_p[-1, 1] - k_q[-1, 1]))
            d_mean = float(np.mean(np.hypot(k_p[:, 0] - k_q[:, 0], k_p[:, 1] - k_q[:, 1])))
            if (d_base < endpoint_thresh and d_apex < endpoint_thresh) or d_mean < 0.028:
                dup = True
                break
        if not dup:
            kept.append(p)
    kept.sort(key=lambda d: (float(d["pts"][0][0]), float(d["pts"][0][1])))
    return kept


def build_pose_dataset(
    pool_dir: Path, out_dir: Path, reserve_path: Path, *, val_frac: float = 0.18, seed_tag: str = "stem_pose_v1",
) -> Tuple[Path, List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Create stratified train/val YOLO26-pose dataset from verified human labels."""
    manifest = json.loads((pool_dir / "manifest.json").read_text(encoding="utf-8"))
    ver_dir = pool_dir / "labels_verified"
    img_src_dir = pool_dir / "images"
    reserve_cats = set()
    if reserve_path.is_file():
        res_raw = json.loads(reserve_path.read_text(encoding="utf-8"))
        reserve_cats = {str(it["catalogNumber"]).strip() for items in res_raw.values() for it in items}

    verified: List[Dict[str, Any]] = []
    for s in manifest.get("sheets", []):
        if s.get("status") != "verified":
            continue
        stem = s["stem"]
        vj, vt, ip = ver_dir / f"{stem}.json", ver_dir / f"{stem}.txt", img_src_dir / f"{stem}.jpg"
        if not (vj.is_file() and vt.is_file() and ip.is_file()):
            continue
        assert str(s["catalogNumber"]).strip() not in reserve_cats, f"Reserve leak: {s['catalogNumber']}"
        rec = json.loads(vj.read_text(encoding="utf-8"))
        stems = rec.get("stems", [])
        if not stems:
            continue
        verified.append({
            **s,
            "img_jpg": str(ip.resolve()),
            "lbl_txt": str(vt.resolve()),
            "lbl_json": str(vj.resolve()),
            "stems": stems,
            "has_cut": any(int(st["cls"]) == 1 for st in stems),
            "is_multi": len(stems) >= 2,
        })

    if len(verified) < 10:
        raise RuntimeError(f"Need at least 10 verified sheets to train; found {len(verified)}")

    # Stratified split by (bucket, has_cut)
    groups: Dict[Tuple[str, bool], List[Dict[str, Any]]] = {}
    for item in verified:
        groups.setdefault((str(item["bucket"]), bool(item["has_cut"])), []).append(item)
    train_items: List[Dict[str, Any]] = []
    val_items: List[Dict[str, Any]] = []
    for gkey in sorted(groups.keys()):
        glist = sorted(groups[gkey], key=lambda it: _stable_hash(f"{seed_tag}|{it['stem']}"))
        n_v = max(1, int(round(len(glist) * val_frac))) if len(glist) >= 4 else (1 if len(glist) >= 3 else 0)
        val_items.extend(glist[:n_v])
        train_items.extend(glist[n_v:])
    if not val_items:
        val_items.append(train_items.pop())

    if out_dir.exists():
        for sub in ("images", "labels"):
            p_sub = out_dir / sub
            if p_sub.exists():
                shutil.rmtree(p_sub)
    for split, items in (("train", train_items), ("val", val_items)):
        (out_dir / "images" / split).mkdir(parents=True, exist_ok=True)
        (out_dir / "labels" / split).mkdir(parents=True, exist_ok=True)
        lines: List[str] = []
        for it in items:
            dst_img = out_dir / "images" / split / f"{it['stem']}.jpg"
            dst_lbl = out_dir / "labels" / split / f"{it['stem']}.txt"
            try:
                os.link(it["img_jpg"], dst_img)
            except OSError:
                shutil.copy2(it["img_jpg"], dst_img)
            shutil.copy2(it["lbl_txt"], dst_lbl)
            lines.append(os.path.abspath(str(dst_img)))
        atomic_write_text(out_dir / f"{split}.txt", "\n".join(lines) + "\n")

    yaml_text = (
        f"path: {out_dir.resolve()}\n"
        f"train: images/train\n"
        f"val: images/val\n"
        f"kpt_shape: [{N_SPINE_KPTS}, 3]\n"
        f"flip_idx: [{', '.join(str(i) for i in range(N_SPINE_KPTS))}]\n"
        f"names:\n"
        f"  0: {STEM_CLASSES[0]}\n"
        f"  1: {STEM_CLASSES[1]}\n"
    )
    data_yaml = out_dir / "data.yaml"
    atomic_write_text(data_yaml, yaml_text)

    n_tr_s = sum(len(it["stems"]) for it in train_items)
    n_va_s = sum(len(it["stems"]) for it in val_items)
    n_tr_cut = sum(1 for it in train_items for st in it["stems"] if int(st["cls"]) == 1)
    n_va_cut = sum(1 for it in val_items for st in it["stems"] if int(st["cls"]) == 1)
    print(f"Built YOLO26-pose dataset -> {out_dir}")
    print(f"  Train: {len(train_items)} sheets ({n_tr_s} stems: {n_tr_s - n_tr_cut} intact, {n_tr_cut} cut)")
    print(f"  Val:   {len(val_items)} sheets ({n_va_s} stems: {n_va_s - n_va_cut} intact, {n_va_cut} cut)")
    return data_yaml, train_items, val_items


def _predict_stems_on_sheets(
    model_pt: Path, sheets: Sequence[Dict[str, Any]], img_dir: Path, *, imgsz: int = 1024, conf: float = 0.22, iou: float = 0.55,
) -> Dict[str, List[Dict[str, Any]]]:
    """Run YOLO26-pose batch inference and return deduplicated editable stem dicts per sheet."""
    from ultralytics import YOLO

    model = YOLO(str(model_pt))
    out: Dict[str, List[Dict[str, Any]]] = {}
    items = [s for s in sheets if (img_dir / f"{s['stem']}.jpg").is_file()]
    paths = [str((img_dir / f"{s['stem']}.jpg").resolve()) for s in items]

    for i in range(0, len(items), 8):
        chunk_s = items[i : i + 8]
        chunk_p = paths[i : i + 8]
        preds = model.predict(chunk_p, imgsz=imgsz, conf=conf, iou=iou, verbose=False, device=0, max_det=24)
        for s_info, r in zip(chunk_s, preds):
            stems_pred: List[Dict[str, Any]] = []
            if r.boxes is not None and r.keypoints is not None and len(r.boxes) > 0:
                clss = r.boxes.cls.cpu().numpy().astype(int)
                confs = r.boxes.conf.cpu().numpy()
                kpts_xyn = r.keypoints.xyn.cpu().numpy()
                for c, cf, kp in zip(clss, confs, kpts_xyn):
                    if kp.shape[0] != N_SPINE_KPTS:
                        continue
                    pts_ed = _smooth_and_simplify_kpts(kp, eps=0.013)
                    if len(pts_ed) < 2:
                        continue
                    # Drop degenerate tiny noise predictions (< 3% of sheet diagonal)
                    if math.hypot(pts_ed[-1][0] - pts_ed[0][0], pts_ed[-1][1] - pts_ed[0][1]) < 0.03:
                        continue
                    k16 = resample_polyline_uniform(pts_ed, N_SPINE_KPTS)
                    m = polyline_metrics_cm(pts_ed, s_info.get("sheet_w_cm"), s_info.get("sheet_h_cm"))
                    stems_pred.append({
                        "cls": int(c), "conf": round(float(cf), 3), "pts": pts_ed,
                        "kpts16": k16, **m,
                    })
            deduped = _dedup_pred_stems(stems_pred)
            for idx_d, d in enumerate(deduped, start=1):
                d["id"] = f"s{idx_d}"
            out[s_info["stem"]] = deduped
    return out


def evaluate_val_physical(
    model_pt: Path, val_items: Sequence[Dict[str, Any]], img_dir: Path, *, imgsz: int = 1024, conf: float = 0.25,
) -> Dict[str, Any]:
    """Evaluate physical cm MAE, endpoint errors, bend accuracy, and intact/cut F1 on held-out val sheets."""
    preds_map = _predict_stems_on_sheets(model_pt, val_items, img_dir, imgsz=imgsz, conf=conf, iou=0.55)
    tp = fp = fn = cls_ok = bent_ok = 0
    len_errs_cm: List[float] = []
    base_errs_cm: List[float] = []
    apex_errs_cm: List[float] = []
    gt_lens: List[float] = []
    pr_lens: List[float] = []

    for it in val_items:
        sw = float(it.get("sheet_w_cm") or 29.0)
        sh = float(it.get("sheet_h_cm") or 42.0)
        gts = it["stems"]
        prs = preds_map.get(it["stem"], [])
        used_p = set()
        # Greedy match by mean normalized 16-kpt distance
        pairs: List[Tuple[float, int, int]] = []
        for gi, g in enumerate(gts):
            kg = np.asarray(g["kpts16"], dtype=np.float64)
            for pi, p in enumerate(prs):
                kp = np.asarray(p["kpts16"], dtype=np.float64)
                d = float(np.mean(np.hypot(kg[:, 0] - kp[:, 0], kg[:, 1] - kp[:, 1])))
                pairs.append((d, gi, pi))
        pairs.sort(key=lambda t: t[0])
        matched_g = set()
        for d, gi, pi in pairs:
            if d > 0.14 or gi in matched_g or pi in used_p:
                continue
            matched_g.add(gi)
            used_p.add(pi)
            tp += 1
            g, p = gts[gi], prs[pi]
            if int(g["cls"]) == int(p["cls"]):
                cls_ok += 1
            if bool(g.get("is_bent_stem")) == bool(p.get("is_bent_stem")):
                bent_ok += 1
            kg, kp = np.asarray(g["kpts16"], dtype=np.float64), np.asarray(p["kpts16"], dtype=np.float64)
            base_errs_cm.append(float(math.hypot((kg[0, 0] - kp[0, 0]) * sw, (kg[0, 1] - kp[0, 1]) * sh)))
            apex_errs_cm.append(float(math.hypot((kg[-1, 0] - kp[-1, 0]) * sw, (kg[-1, 1] - kp[-1, 1]) * sh)))
            if g.get("arc_cm") is not None and p.get("arc_cm") is not None:
                gl, pl = float(g["arc_cm"]), float(p["arc_cm"])
                gt_lens.append(gl)
                pr_lens.append(pl)
                len_errs_cm.append(abs(pl - gl))
        fn += len(gts) - len(matched_g)
        fp += len(prs) - len(used_p)

    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2.0 * prec * rec / max(prec + rec, 1e-9)
    corr = float(np.corrcoef(gt_lens, pr_lens)[0, 1]) if len(gt_lens) >= 3 else float("nan")
    res = {
        "n_val_sheets": len(val_items),
        "tp": tp, "fp": fp, "fn": fn,
        "stem_det_precision": round(prec, 4), "stem_det_recall": round(rec, 4), "stem_det_f1": round(f1, 4),
        "intact_vs_cut_acc": round(cls_ok / max(tp, 1), 4),
        "bent_stem_acc": round(bent_ok / max(tp, 1), 4),
        "length_mae_cm": round(float(np.mean(len_errs_cm)), 2) if len_errs_cm else None,
        "length_median_ae_cm": round(float(np.median(len_errs_cm)), 2) if len_errs_cm else None,
        "length_pearson_r": round(corr, 4) if math.isfinite(corr) else None,
        "base_err_med_cm": round(float(np.median(base_errs_cm)), 2) if base_errs_cm else None,
        "apex_err_med_cm": round(float(np.median(apex_errs_cm)), 2) if apex_errs_cm else None,
    }
    print("Physical Val Evaluation:", json.dumps(res, indent=2))
    return res


def boost_pending_drafts(
    model_pt: Path, pool_dir: Path, *, imgsz: int = 1024, conf: float = 0.20, iou: float = 0.55,
    draft_tag: str = "yolo26_stem_pose_v05", update_manifest: bool = True,
) -> Dict[str, Any]:
    """Regenerate clean per-plant editable drafts ONLY for pending sheets (zero touch to verified/skipped)."""
    manifest_p = pool_dir / "manifest.json"
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    ver_dir = pool_dir / "labels_verified"
    draft_dir = pool_dir / "labels_draft"
    img_dir = pool_dir / "images"

    pending_sheets = [
        s for s in manifest.get("sheets", [])
        if s.get("status") == "pending"
        and not (ver_dir / f"{s['stem']}.json").is_file()
        and not (ver_dir / f"{s['stem']}.txt").is_file()
    ]
    preds_map = _predict_stems_on_sheets(model_pt, pending_sheets, img_dir, imgsz=imgsz, conf=conf, iou=iou)

    n_updated = 0
    n_stems_new = 0
    cls_cnt: Counter[int] = Counter()
    for s in pending_sheets:
        stem = s["stem"]
        # Re-check safety lock right before atomic write
        if (ver_dir / f"{stem}.json").is_file() or (ver_dir / f"{stem}.txt").is_file():
            continue
        raw_preds = preds_map.get(stem, [])
        draft_stems = []
        for idx_p, p in enumerate(raw_preds, start=1):
            cls_cnt[int(p["cls"])] += 1
            draft_stems.append({
                "id": f"s{idx_p}", "cls": int(p["cls"]), "pts": p["pts"],
                "arc_cm": p.get("arc_cm"), "straight_cm": p.get("straight_cm"),
                "tortuosity": p.get("tortuosity"), "is_bent_stem": p.get("is_bent_stem"),
                "conf": p.get("conf"), "source": "auto_draft", "draft_model": draft_tag,
            })
        atomic_write_text(draft_dir / f"{stem}.json", json.dumps({"stem": stem, "stems": draft_stems}, indent=2))
        s["n_draft_stems"] = len(draft_stems)
        n_updated += 1
        n_stems_new += len(draft_stems)

    if update_manifest:
        manifest["draft_boost_model"] = draft_tag
        manifest["n_draft_stems_total"] = sum(int(s.get("n_draft_stems", 0)) for s in manifest.get("sheets", []))
        atomic_write_text(manifest_p, json.dumps(manifest, indent=2))

    summary = {
        "n_pending_updated": n_updated,
        "n_draft_stems_predicted": n_stems_new,
        "mean_stems_per_pending_sheet": round(n_stems_new / max(n_updated, 1), 2),
        "pred_intact": int(cls_cnt[0]),
        "pred_cut": int(cls_cnt[1]),
    }
    print("Boosted Pending Drafts:", json.dumps(summary, indent=2))
    return summary


def main() -> None:
    ap = argparse.ArgumentParser(description="Train YOLO26-pose whole-sheet Packera stem model & boost drafts.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--reserve-json", type=Path, default=DEFAULT_RESERVE)
    ap.add_argument("--work-dir", type=Path, default=DEFAULT_MODELS_DIR / "v05_bootstrap")
    ap.add_argument("--weights", type=Path, default=DEFAULT_MODELS_DIR / "pretrained" / "yolo26l-pose.pt")
    ap.add_argument("--run-name", type=str, default="yolo26l_stem_pose_v05")
    ap.add_argument("--imgsz", type=int, default=896)
    ap.add_argument("--epochs", type=int, default=240)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--nbs", type=int, default=6)
    ap.add_argument("--optimizer", type=str, default="AdamW")
    ap.add_argument("--lr0", type=float, default=2e-3)
    ap.add_argument("--pose-gain", type=float, default=12.0)
    ap.add_argument("--rle-gain", type=float, default=2.0)
    ap.add_argument("--box-gain", type=float, default=5.0)
    ap.add_argument("--cls-gain", type=float, default=1.0)
    ap.add_argument("--mosaic", type=float, default=0.5)
    ap.add_argument("--close-mosaic", type=int, default=40)
    ap.add_argument("--cache", type=str, default="ram")
    ap.add_argument("--val-frac", type=float, default=0.18)
    ap.add_argument("--conf", type=float, default=0.22)
    ap.add_argument("--boost-drafts", action="store_true")
    ap.add_argument("--min-boost-f1", type=float, default=0.35)
    ap.add_argument("--no-manifest-update", action="store_true")
    ap.add_argument("--export-onnx", action="store_true")
    args = ap.parse_args()

    args.work_dir.mkdir(parents=True, exist_ok=True)
    ds_dir = args.work_dir / "dataset"
    data_yaml, _tr, val_items = build_pose_dataset(args.pool_dir, ds_dir, args.reserve_json, val_frac=args.val_frac)

    from ultralytics import YOLO

    model = YOLO(str(args.weights.resolve()))
    proj_dir = (args.work_dir / "runs").resolve()
    model.train(
        data=str(data_yaml.resolve()),
        project=str(proj_dir),
        name=args.run_name,
        exist_ok=True,
        imgsz=args.imgsz,
        epochs=args.epochs,
        batch=args.batch,
        nbs=args.nbs,
        cache=(args.cache if args.cache.lower() != "false" else False),
        device=0,
        workers=8,
        optimizer=args.optimizer,
        lr0=args.lr0,
        lrf=0.02,
        cos_lr=True,
        warmup_epochs=5.0,
        patience=80,
        pose=args.pose_gain,
        rle=args.rle_gain,
        kobj=2.0,
        box=args.box_gain,
        cls=args.cls_gain,
        dfl=1.5,
        fliplr=0.5,
        flipud=0.0,
        degrees=15.0,
        translate=0.10,
        scale=0.35,
        hsv_h=0.012,
        hsv_s=0.45,
        hsv_v=0.30,
        mosaic=args.mosaic,
        close_mosaic=args.close_mosaic,
        mixup=0.0,
        erasing=0.0,
        seed=42,
        plots=False,
        verbose=False,
    )
    best_pt = proj_dir / args.run_name / "weights" / "best.pt"
    if not best_pt.is_file():
        raise FileNotFoundError(f"Expected trained weights missing: {best_pt}")

    val_res = evaluate_val_physical(best_pt, val_items, args.pool_dir / "images", imgsz=args.imgsz, conf=args.conf)
    atomic_write_text(args.work_dir / f"eval_{args.run_name}.json", json.dumps(val_res, indent=2))

    if args.boost_drafts:
        if float(val_res.get("stem_det_f1") or 0.0) < args.min_boost_f1:
            print(f"Skipping draft overwrite: val stem_det_f1={val_res.get('stem_det_f1')} < {args.min_boost_f1}")
        else:
            boost_res = boost_pending_drafts(
                best_pt, args.pool_dir, imgsz=args.imgsz, conf=max(0.18, args.conf - 0.02),
                draft_tag=args.run_name, update_manifest=(not args.no_manifest_update),
            )
            atomic_write_text(args.work_dir / f"boost_{args.run_name}.json", json.dumps(boost_res, indent=2))

    if args.export_onnx:
        exp_m = YOLO(str(best_pt))
        onnx_p = exp_m.export(format="onnx", imgsz=args.imgsz, simplify=True, opset=17)
        print("Exported ONNX:", onnx_p)


if __name__ == "__main__":
    main()
