#!/usr/bin/env python3
"""
Step 02 ONNX Runtime Dual-Stream Underground Habit Sidecar (`step02_roots_habit_sidecar.py`).

Runs Priority 4 Model C (`models/packera_roots/`):
  - Dual-Stream (`wide` ~14x14 cm underground ROI + `closeup` ~5.5x5.5 cm root-crown)
    55/45 ConvNeXt-Tiny + ResNet-50 5-class ensemble with exact 4x dihedral TTA:
      0: `stoloniferous`
      1: `creeping_rhizome`
      2: `erect_caudex_fibrous`
      3: `annual_taproot`
      4: `cut_absent`

Maps calibrated probabilities cleanly into existing Step 02 SQLite `plant_individuals`
columns (`stolon_bridge_score`, `root_spread_ar`) and strictly quarantines `cut_absent`
ramets (`stolon_bridge_score`, `root_spread_ar`, `root_branching_density`, and
`root_crown_width_mm` -> `NaN`). Automatically falls back to native heuristics when
ONNX sidecars are absent or `PLANTMATICS_DISABLE_ROOTS_SIDECAR=1`.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import threading
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import cv2
import numpy as np

from plantmatics.vision.lm3.onnx_provider_utils import (
    create_optimized_onnx_session,
    resolve_onnx_providers,
    run_onnx_with_oom_backoff,
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_ROOTS_DIR = PROJECT_ROOT / "models" / "packera_roots"
_IMAGENET_MEAN = np.array([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
_IMAGENET_STD = np.array([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)
ROOT_HABIT_CLASSES: Tuple[str, ...] = (
    "stoloniferous", "creeping_rhizome", "erect_caudex_fibrous", "annual_taproot", "cut_absent",
)

_ROOTS_LOCK = threading.Lock()
_ROOTS_CACHE: Dict[str, Optional[Dict[str, Any]]] = {}


def _load_roots_bundle(model_dir: Path = DEFAULT_ROOTS_DIR) -> Optional[Dict[str, Any]]:
    """Lazy thread-safe ONNXRuntime session loader for installed Model C sidecars."""
    if os.environ.get("PLANTMATICS_DISABLE_ROOTS_SIDECAR", "0").strip().lower() in ("1", "true", "yes"):
        return None
    key = str(model_dir.resolve())
    with _ROOTS_LOCK:
        if key in _ROOTS_CACHE:
            return _ROOTS_CACHE[key]
        cn_p = model_dir / "roots_habit_convnext.onnx"
        rn_p = model_dir / "roots_habit_resnet50.onnx"
        if not cn_p.is_file():
            _ROOTS_CACHE[key] = None
            return None
        try:
            import onnxruntime as ort
            ort.set_default_logger_severity(3)
            if hasattr(ort, "preload_dlls"):
                try:
                    ort.preload_dlls()
                except Exception:
                    pass
        except Exception:
            _ROOTS_CACHE[key] = None
            return None
        cfg_p = model_dir / "sidecar_config.json"
        cfg = json.loads(cfg_p.read_text(encoding="utf-8")) if cfg_p.is_file() else {}
        avail = set(ort.get_available_providers())
        use_cpu = os.environ.get("PLANTMATICS_ROOTS_SIDECAR_CPU", "0").strip().lower() in ("1", "true", "yes")
        provs = resolve_onnx_providers(avail, force_cpu=use_cpu)
        try:
            bundle = {
                "cn": create_optimized_onnx_session(ort, cn_p, provs, default_intra_threads=4),
                "rn": create_optimized_onnx_session(ort, rn_p, provs, default_intra_threads=4) if rn_p.is_file() else None,
                "cfg": cfg,
            }
        except Exception:
            _ROOTS_CACHE[key] = None
            return None
        _ROOTS_CACHE[key] = bundle
        return bundle


def _to_norm_tensor(bgr: np.ndarray, size: int = 224) -> np.ndarray:
    interp = cv2.INTER_AREA if max(bgr.shape[:2]) > size else cv2.INTER_LINEAR
    rgb = cv2.cvtColor(cv2.resize(bgr, (size, size), interpolation=interp), cv2.COLOR_BGR2RGB)
    return ((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0) - _IMAGENET_MEAN) / _IMAGENET_STD


def _run_dihedral_tta_ort(sess: Any, xa: np.ndarray, xb: np.ndarray, keys: Tuple[str, str] = ("wide", "closeup")) -> np.ndarray:
    """Exact 4x dihedral TTA (`id`, `hflip`, `vflip`, `rot180`) packed into batched ORT inference."""
    ka, kb = keys
    n = int(xa.shape[0])
    if n <= 0:
        return np.empty((0, 0), dtype=np.float32)
    raw_bs = int(os.environ.get("PLANTMATICS_GPU_BATCH_SIZE", "16") or "16")
    chunk_n = max(1, min(n, max(4, raw_bs // 4)))

    def _infer_chunk(indices: Sequence[int], _force_cpu: bool) -> List[np.ndarray]:
        idx_arr = np.asarray(indices, dtype=np.int64)
        ca, cb = xa[idx_arr], xb[idx_arr]
        m = len(indices)
        a_cat = np.concatenate((ca, ca[:, :, :, ::-1], ca[:, :, ::-1, :], ca[:, :, ::-1, ::-1]), axis=0)
        b_cat = np.concatenate((cb, cb[:, :, :, ::-1], cb[:, :, ::-1, :], cb[:, :, ::-1, ::-1]), axis=0)
        lg_all = sess.run(None, {ka: np.ascontiguousarray(a_cat), kb: np.ascontiguousarray(b_cat)})[0]
        avg = 0.25 * (lg_all[0:m] + lg_all[m : 2 * m] + lg_all[2 * m : 3 * m] + lg_all[3 * m : 4 * m])
        return [avg[j] for j in range(m)]

    rows = run_onnx_with_oom_backoff(list(range(n)), _infer_chunk, initial_batch_size=chunk_n)
    return np.stack(rows, axis=0)


def compute_underground_roi_xyxy(
    sw: int,
    sh: int,
    ppm: float,
    root_boxes_yxyx: Sequence[Tuple[float, float, float, float]],
    base_xy: Optional[Tuple[float, float]] = None,
) -> Tuple[int, int, int, int]:
    """Compute physical ~14x14 cm underground ROI around root boxes or basal stem anchor."""
    pad_px = max(80.0, 28.0 * ppm)
    min_half = max(180.0, 65.0 * ppm)
    if root_boxes_yxyx:
        r_xyxy = [(float(b[1]), float(b[0]), float(b[3]), float(b[2])) for b in root_boxes_yxyx]
        r_xyxy.sort(key=lambda b: -(b[2] - b[0]) * (b[3] - b[1]))
        anchor = r_xyxy[0]
        ax, ay = 0.5 * (anchor[0] + anchor[2]), 0.5 * (anchor[1] + anchor[3])
        grp = [b for b in r_xyxy if math.hypot(0.5 * (b[0] + b[2]) - ax, 0.5 * (b[1] + b[3]) - ay) <= 140.0 * ppm]
        x1 = min(b[0] for b in grp) - pad_px
        y1 = min(b[1] for b in grp) - pad_px * 1.15
        x2 = max(b[2] for b in grp) + pad_px
        y2 = max(b[3] for b in grp) + pad_px * 0.85
    elif base_xy is not None:
        bx, by = float(base_xy[0]), float(base_xy[1])
        x1, y1, x2, y2 = bx - min_half, by - min_half * 0.85, bx + min_half, by + min_half * 1.15
    else:
        x1, y1, x2, y2 = 0.15 * sw, 0.52 * sh, 0.85 * sw, 0.96 * sh

    cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    hw = float(np.clip(0.5 * (x2 - x1), min_half, min(0.46 * sw, 115.0 * ppm)))
    hh = float(np.clip(0.5 * (y2 - y1), min_half, min(0.42 * sh, 105.0 * ppm)))
    return (
        int(round(max(0.0, cx - hw))),
        int(round(max(0.0, cy - hh))),
        int(round(min(float(sw), cx + hw))),
        int(round(min(float(sh), cy + hh))),
    )


def decode_model_c_root_logits(logits: np.ndarray, *, cut_thresh: float = 0.55) -> Dict[str, Any]:
    """Decode 5-class underground habit logits into probabilities and continuous clonality indices."""
    z = logits.astype(np.float64) - float(np.max(logits))
    pr = np.exp(z) / float(np.sum(np.exp(z)))
    idx = int(np.argmax(pr))
    p_stol, p_rhiz, p_caud, p_tap, p_cut = [float(pr[i]) for i in range(5)]
    is_cut = bool(idx == 4 or p_cut >= cut_thresh)
    denom = max(1.0 - p_cut, 1e-4)
    stolon_idx = float("nan") if is_cut else float((p_stol + 0.65 * p_rhiz) / denom)
    clonality = float("nan") if is_cut else float((2.0 * p_stol + 1.0 * p_rhiz - 1.0 * p_tap) / denom)
    return {
        "habit_idx": idx,
        "habit_label": ROOT_HABIT_CLASSES[idx],
        "is_cut_absent": is_cut,
        "p_stoloniferous": round(p_stol, 4),
        "p_creeping_rhizome": round(p_rhiz, 4),
        "p_erect_caudex_fibrous": round(p_caud, 4),
        "p_annual_taproot": round(p_tap, 4),
        "p_cut_absent": round(p_cut, 4),
        "stolon_bridge_score": round(stolon_idx, 4) if math.isfinite(stolon_idx) else float("nan"),
        "underground_clonality_index": round(clonality, 4) if math.isfinite(clonality) else float("nan"),
    }


def _normalize_root_boxes_yxyx(root_detections: Sequence[Any]) -> List[Tuple[float, float, float, float]]:
    out: List[Tuple[float, float, float, float]] = []
    for item in root_detections or ():
        box = item[0] if (isinstance(item, (tuple, list)) and len(item) >= 2 and isinstance(item[0], (tuple, list, np.ndarray))) else item
        if isinstance(box, (tuple, list, np.ndarray)) and len(box) >= 4:
            out.append((float(box[0]), float(box[1]), float(box[2]), float(box[3])))
    return out


def predict_roots_habit_sidecar(
    img_bgr: Optional[np.ndarray],
    rois_xyxy: Sequence[Tuple[int, int, int, int]],
    *,
    model_dir: Path = DEFAULT_ROOTS_DIR,
) -> Optional[List[Dict[str, Any]]]:
    """Batch-run Model C dual-stream underground habit ONNX sidecar over underground ROIs."""
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or not rois_xyxy:
        return None
    if min(img_bgr.shape[:2]) < 800 or float(np.std(img_bgr[::16, ::16])) < 5.0:
        return None
    bundle = _load_roots_bundle(model_dir)
    if bundle is None or bundle.get("cn") is None:
        return None
    cv2.setNumThreads(1)
    sh, sw = img_bgr.shape[:2]
    wide_t, close_t = [], []
    for ix1, iy1, ix2, iy2 in rois_xyxy:
        crop = img_bgr[max(0, int(iy1)) : min(sh, int(iy2)), max(0, int(ix1)) : min(sw, int(ix2))]
        if crop.size == 0 or min(crop.shape[:2]) < 32:
            crop = img_bgr[max(0, sh // 2) : sh, :sw]
        ch, cw = crop.shape[:2]
        cx, cy = 0.5 * cw, 0.5 * ch
        half = float(np.clip(0.24 * min(cw, ch), 64.0, 0.40 * min(cw, ch)))
        close = crop[
            int(round(max(0.0, cy - half))) : int(round(min(float(ch), cy + half))),
            int(round(max(0.0, cx - half))) : int(round(min(float(cw), cx + half))),
        ]
        if close.size == 0:
            close = crop
        wide_t.append(_to_norm_tensor(crop))
        close_t.append(_to_norm_tensor(close))

    xw = np.stack(wide_t).astype(np.float32)
    xc = np.stack(close_t).astype(np.float32)
    w_cn = float(bundle["cfg"].get("weight_convnext", 0.55))
    lg = _run_dihedral_tta_ort(bundle["cn"], xw, xc)
    if bundle.get("rn") is not None:
        lg = w_cn * lg + (1.0 - w_cn) * _run_dihedral_tta_ort(bundle["rn"], xw, xc)
    c_th = float(bundle["cfg"].get("cut_thresh", 0.55))
    return [decode_model_c_root_logits(lg[k], cut_thresh=c_th) for k in range(len(rois_xyxy))]


def apply_roots_habit_sidecar_to_sheet(
    img_bgr: Optional[np.ndarray],
    root_detections: Sequence[Any],
    by_plant_pet: Dict[int, Dict[str, Any]],
    crowns_by_pid: Mapping[int, Tuple[float, float]],
    *,
    pixels_per_mm: Optional[float] = None,
    model_dir: Path = DEFAULT_ROOTS_DIR,
) -> str:
    """Apply Model C underground habit & cut-root quarantine onto Step 02 per-ramet records."""
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or not by_plant_pet:
        return "heuristic_fallback"
    sh, sw = img_bgr.shape[:2]
    ppm = float(pixels_per_mm) if (pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 2.0) else (max(sw, sh) / 420.0)
    r_boxes = _normalize_root_boxes_yxyx(root_detections)
    pids = sorted(by_plant_pet.keys())

    rois: List[Tuple[int, int, int, int]] = []
    for pid in pids:
        anc = by_plant_pet[pid].get("_stem_base_xy") or crowns_by_pid.get(pid)
        if len(pids) > 1 and crowns_by_pid:
            r_sub = [
                b for b in r_boxes
                if min(
                    crowns_by_pid,
                    key=lambda k: (0.5 * (b[1] + b[3]) - crowns_by_pid[k][0]) ** 2 + (0.5 * (b[0] + b[2]) - crowns_by_pid[k][1]) ** 2,
                ) == pid
            ]
        else:
            r_sub = r_boxes
        rois.append(compute_underground_roi_xyxy(sw, sh, ppm, r_sub, base_xy=anc))

    preds = predict_roots_habit_sidecar(img_bgr, rois, model_dir=model_dir)
    if preds is None:
        return "heuristic_fallback"
    for pid, pred in zip(pids, preds):
        p_sub = by_plant_pet[pid]
        p_sub["stolon_bridge_score"] = pred["stolon_bridge_score"]
        p_sub["root_spread_ar"] = pred["underground_clonality_index"]
        if pred["is_cut_absent"]:
            p_sub["root_branching_density"] = float("nan")
            p_sub["root_crown_width_mm"] = float("nan")
    return "model_c_sidecar"


__all__ = [
    "DEFAULT_ROOTS_DIR", "ROOT_HABIT_CLASSES", "compute_underground_roi_xyxy",
    "decode_model_c_root_logits", "predict_roots_habit_sidecar", "apply_roots_habit_sidecar_to_sheet",
]
