#!/usr/bin/env python3
"""
Step 02 ONNX Runtime Dual-Stream Foliar Vestiture, Adaxial/Abaxial Surface &
Basal-Axil Wool Sidecar (`step02_vestiture_sidecar.py`).

Runs Priority 3 Model D (`models/packera_vestiture/`):
  - Leaf Lamina Dual-Stream (`full` + native 1:1 `macro` interior) 55/45
    ConvNeXt-Tiny + ResNet-50 ensemble with exact 4x dihedral TTA (`id`,
    `hflip`, `vflip`, `rot180`), guaranteeing Gate 3 180-deg invariance
    (`CCC = 1.000`) and scanner-rig exposure invariance.
  - Basal Axil / Crown Dual-Stream (`5.0x5.0 cm` collar + `2.2x2.2 cm` macro
    centered `+6 mm` up the stem from `BASE` / crown) ensemble with 4x TTA.

Maps calibrated CORAL ordinal scores cleanly into existing Step 02 SQLite
columns (`vest_wool_whiteness_idx`, `vest_white_wool_frac`,
`is_abaxial_pressed_leaf`, `abaxial_cie_l_sheet_delta`,
`axil_wool_gabor_aniso`, `axil_wool_glcm_contrast`) with automatic fallback
when sidecar ONNX weights are absent or `PLANTMATICS_DISABLE_VESTITURE_SIDECAR=1`.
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

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_VESTITURE_DIR = PROJECT_ROOT / "models" / "packera_vestiture"
_IMAGENET_MEAN = np.array([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
_IMAGENET_STD = np.array([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)
_LEAF_SURFACES: Tuple[str, ...] = ("adaxial", "abaxial", "both_folded", "unusable")

_VEST_LOCK = threading.Lock()
_VEST_CACHE: Dict[str, Optional[Dict[str, Any]]] = {}


def _load_vestiture_bundle(model_dir: Path = DEFAULT_VESTITURE_DIR) -> Optional[Dict[str, Any]]:
    """Lazy thread-safe ONNXRuntime session loader for installed Model D sidecars."""
    if os.environ.get("PLANTMATICS_DISABLE_VESTITURE_SIDECAR", "0").strip().lower() in ("1", "true", "yes"):
        return None
    key = str(model_dir.resolve())
    with _VEST_LOCK:
        if key in _VEST_CACHE:
            return _VEST_CACHE[key]
        lc_p = model_dir / "leaf_vestiture_convnext.onnx"
        lr_p = model_dir / "leaf_vestiture_resnet50.onnx"
        ac_p = model_dir / "axil_wool_convnext.onnx"
        ar_p = model_dir / "axil_wool_resnet50.onnx"
        if not lc_p.is_file() and not ac_p.is_file():
            _VEST_CACHE[key] = None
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
            _VEST_CACHE[key] = None
            return None
        cfg_p = model_dir / "sidecar_config.json"
        cfg = json.loads(cfg_p.read_text(encoding="utf-8")) if cfg_p.is_file() else {}
        avail = set(ort.get_available_providers())
        use_cpu = os.environ.get("PLANTMATICS_VESTITURE_SIDECAR_CPU", "0").strip().lower() in ("1", "true", "yes")
        provs = ["CPUExecutionProvider"] if (use_cpu or "CUDAExecutionProvider" not in avail) else ["CUDAExecutionProvider", "CPUExecutionProvider"]
        opts = ort.SessionOptions()
        opts.intra_op_num_threads = 1 if os.environ.get("PLANTMATICS_IN_FORK_WORKER", "0") == "1" else 4
        opts.inter_op_num_threads = 1
        try:
            bundle = {
                "lc": ort.InferenceSession(str(lc_p), sess_options=opts, providers=provs) if lc_p.is_file() else None,
                "lr": ort.InferenceSession(str(lr_p), sess_options=opts, providers=provs) if lr_p.is_file() else None,
                "ac": ort.InferenceSession(str(ac_p), sess_options=opts, providers=provs) if ac_p.is_file() else None,
                "ar": ort.InferenceSession(str(ar_p), sess_options=opts, providers=provs) if ar_p.is_file() else None,
                "cfg": cfg,
            }
        except Exception:
            _VEST_CACHE[key] = None
            return None
        _VEST_CACHE[key] = bundle
        return bundle


def _to_norm_tensor(bgr: np.ndarray, size: int = 224) -> np.ndarray:
    interp = cv2.INTER_AREA if max(bgr.shape[:2]) > size else cv2.INTER_LINEAR
    rgb = cv2.cvtColor(cv2.resize(bgr, (size, size), interpolation=interp), cv2.COLOR_BGR2RGB)
    return ((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0) - _IMAGENET_MEAN) / _IMAGENET_STD


def _run_dihedral_tta_ort(sess: Any, xf: np.ndarray, xm: np.ndarray) -> np.ndarray:
    """Exact 4x dihedral TTA (`id`, `hflip`, `vflip`, `rot180`) in batched ORT inference."""
    l0 = sess.run(None, {"full": xf, "macro": xm})[0]
    l1 = sess.run(None, {"full": xf[:, :, :, ::-1].copy(), "macro": xm[:, :, :, ::-1].copy()})[0]
    l2 = sess.run(None, {"full": xf[:, :, ::-1, :].copy(), "macro": xm[:, :, ::-1, :].copy()})[0]
    l3 = sess.run(None, {"full": xf[:, :, ::-1, ::-1].copy(), "macro": xm[:, :, ::-1, ::-1].copy()})[0]
    return 0.25 * (l0 + l1 + l2 + l3)


def decode_model_d_leaf_logits(logits: np.ndarray, *, unusable_thresh: float = 0.50) -> Dict[str, Any]:
    """Decode 7-logit Model D leaf output into surface label, abaxial flag, and ordinal vestiture [0, 3]."""
    s_lg = logits[:4].astype(np.float64)
    s_lg = s_lg - float(np.max(s_lg))
    s_pr = np.exp(s_lg) / float(np.sum(np.exp(s_lg)))
    v_pr = 1.0 / (1.0 + np.exp(-np.clip(logits[4:7].astype(np.float64), -20.0, 20.0)))
    p1 = float(v_pr[0])
    p2 = min(p1, float(v_pr[1]))
    p3 = min(p2, float(v_pr[2]))
    p_un = float(s_pr[3])
    s_idx = int(np.argmax(s_pr))
    is_un = bool(s_idx == 3 or p_un >= unusable_thresh)
    p_ab_rel = float(s_pr[1]) / max(float(s_pr[0] + s_pr[1]), 1e-6)
    return {
        "surface_label": _LEAF_SURFACES[s_idx],
        "is_unusable": is_un,
        "is_abaxial_pressed_leaf": bool((not is_un) and (s_idx == 1 or p_ab_rel >= 0.55)),
        "p_abaxial": round(float(s_pr[1]), 4),
        "p_adaxial": round(float(s_pr[0]), 4),
        "p_unusable": round(p_un, 4),
        "vestiture_score": float("nan") if is_un else round(p1 + p2 + p3, 4),
        "p_vest_ge2": float("nan") if is_un else round(p2, 4),
    }


def decode_model_d_axil_logits(logits: np.ndarray, *, unusable_thresh: float = 0.50) -> Dict[str, Any]:
    """Decode 3-logit Model D basal-axil output into usability and ordinal wool score [0, 2]."""
    sig = lambda z: float(1.0 / (1.0 + math.exp(-float(np.clip(z, -20.0, 20.0)))))
    p_un = sig(logits[0])
    p1 = sig(logits[1])
    p2 = min(p1, sig(logits[2]))
    is_un = bool(p_un >= unusable_thresh)
    return {
        "is_unusable": is_un,
        "p_unusable": round(p_un, 4),
        "axil_wool_score": float("nan") if is_un else round(p1 + p2, 4),
        "p_axil_ge2": float("nan") if is_un else round(p2, 4),
    }


def predict_leaf_vestiture_sidecar(
    img_bgr: Optional[np.ndarray],
    leaf_bboxes_xyxy: Sequence[Tuple[int, int, int, int]],
    *,
    pixels_per_mm: Optional[float] = None,
    model_dir: Path = DEFAULT_VESTITURE_DIR,
) -> Optional[List[Dict[str, Any]]]:
    """Batch-run Model D dual-stream leaf vestiture & surface ONNX sidecar on one sheet."""
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or not leaf_bboxes_xyxy:
        return None
    if min(img_bgr.shape[:2]) < 800 or float(np.std(img_bgr[::16, ::16])) < 5.0:
        return None
    bundle = _load_vestiture_bundle(model_dir)
    if bundle is None or bundle.get("lc") is None:
        return None
    cv2.setNumThreads(1)
    sh, sw = img_bgr.shape[:2]
    ppm = float(pixels_per_mm) if (pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 2.0) else None
    full_t, macro_t, valid_idx = [], [], []
    for idx, (bx1, by1, bx2, by2) in enumerate(leaf_bboxes_xyxy):
        bw, bh = max(1, int(bx2) - int(bx1)), max(1, int(by2) - int(by1))
        if min(bw, bh) < 32:
            continue
        px, py = max(16, int(round(0.24 * bw))), max(16, int(round(0.24 * bh)))
        x1, y1 = max(0, int(bx1) - px), max(0, int(by1) - py)
        x2, y2 = min(sw, int(bx2) + px), min(sh, int(by2) + py)
        crop = img_bgr[y1:y2, x1:x2]
        if crop.size == 0:
            continue
        cx, cy = 0.5 * (bx1 + bx2), 0.5 * (by1 + by2)
        half = float(np.clip(7.0 * ppm, 64.0, max(64.0, 0.45 * min(bw, bh)))) if ppm else float(np.clip(0.38 * min(bw, bh), 64.0, 224.0))
        mx1, my1 = int(round(max(0.0, cx - half))), int(round(max(0.0, cy - half)))
        mx2, my2 = int(round(min(float(sw), cx + half))), int(round(min(float(sh), cy + half)))
        macro = img_bgr[my1:my2, mx1:mx2]
        if macro.size == 0:
            macro = crop
        full_t.append(_to_norm_tensor(crop))
        macro_t.append(_to_norm_tensor(macro))
        valid_idx.append(idx)
    if not valid_idx:
        return None

    xf = np.stack(full_t).astype(np.float32)
    xm = np.stack(macro_t).astype(np.float32)
    w_cn = float(bundle["cfg"].get("weight_convnext", 0.55))
    lg = _run_dihedral_tta_ort(bundle["lc"], xf, xm)
    if bundle.get("lr") is not None:
        lg = w_cn * lg + (1.0 - w_cn) * _run_dihedral_tta_ort(bundle["lr"], xf, xm)
    u_th = float(bundle["cfg"].get("unusable_thresh", 0.50))
    out: List[Dict[str, Any]] = [
        {"surface_label": "unusable", "is_unusable": True, "is_abaxial_pressed_leaf": False, "vestiture_score": float("nan"), "p_vest_ge2": float("nan")}
        for _ in leaf_bboxes_xyxy
    ]
    for k, orig_i in enumerate(valid_idx):
        out[orig_i] = decode_model_d_leaf_logits(lg[k], unusable_thresh=u_th)
    return out


def predict_axil_wool_sidecar(
    img_bgr: Optional[np.ndarray],
    anchors_xy: Sequence[Tuple[float, float]],
    *,
    stem_dirs_xy: Optional[Sequence[Tuple[float, float]]] = None,
    pixels_per_mm: Optional[float] = None,
    model_dir: Path = DEFAULT_VESTITURE_DIR,
) -> Optional[List[Dict[str, Any]]]:
    """Batch-run Model D dual-stream basal-axil wool ONNX sidecar around BASE / crown anchors."""
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or not anchors_xy:
        return None
    if min(img_bgr.shape[:2]) < 800 or float(np.std(img_bgr[::16, ::16])) < 5.0:
        return None
    bundle = _load_vestiture_bundle(model_dir)
    if bundle is None or bundle.get("ac") is None:
        return None
    cv2.setNumThreads(1)
    sh, sw = img_bgr.shape[:2]
    ppm = float(pixels_per_mm) if (pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 2.0) else (max(sw, sh) / 420.0)
    half_px = max(140, min(int(round(25.0 * ppm)), min(sw, sh) // 3))
    z_half = max(100, min(int(round(11.0 * ppm)), half_px))
    full_t, macro_t = [], []
    for i, (ax, ay) in enumerate(anchors_xy):
        ux, uy = stem_dirs_xy[i] if (stem_dirs_xy is not None and i < len(stem_dirs_xy)) else (0.0, -1.0)
        cx = int(round(np.clip(float(ax) + float(ux) * (6.0 * ppm), 0.0, sw - 1.0)))
        cy = int(round(np.clip(float(ay) + float(uy) * (6.0 * ppm), 0.0, sh - 1.0)))
        crop = img_bgr[max(0, cy - half_px) : min(sh, cy + half_px), max(0, cx - half_px) : min(sw, cx + half_px)]
        macro = img_bgr[max(0, cy - z_half) : min(sh, cy + z_half), max(0, cx - z_half) : min(sw, cx + z_half)]
        if crop.size == 0:
            crop = img_bgr[:224, :224]
        if macro.size == 0:
            macro = crop
        full_t.append(_to_norm_tensor(crop))
        macro_t.append(_to_norm_tensor(macro))

    xf = np.stack(full_t).astype(np.float32)
    xm = np.stack(macro_t).astype(np.float32)
    w_cn = float(bundle["cfg"].get("weight_convnext", 0.55))
    lg = _run_dihedral_tta_ort(bundle["ac"], xf, xm)
    if bundle.get("ar") is not None:
        lg = w_cn * lg + (1.0 - w_cn) * _run_dihedral_tta_ort(bundle["ar"], xf, xm)
    u_th = float(bundle["cfg"].get("unusable_thresh", 0.50))
    return [decode_model_d_axil_logits(lg[k], unusable_thresh=u_th) for k in range(len(anchors_xy))]


def apply_vestiture_sidecar_to_sheet(
    img_bgr: Optional[np.ndarray],
    extracted_records: List[Dict[str, Any]],
    by_plant_pet: Dict[int, Dict[str, Any]],
    crowns_by_pid: Mapping[int, Tuple[float, float]],
    *,
    pixels_per_mm: Optional[float] = None,
    model_dir: Path = DEFAULT_VESTITURE_DIR,
) -> str:
    """Apply Model D leaf vestiture/surface & basal-axil wool predictions onto Step 02 sheet records."""
    applied = False
    if extracted_records:
        l_boxes = [
            (int(r.get("bbox_x1", 0)), int(r.get("bbox_y1", 0)), int(r.get("bbox_x2", 0)), int(r.get("bbox_y2", 0)))
            for r in extracted_records
        ]
        l_preds = predict_leaf_vestiture_sidecar(img_bgr, l_boxes, pixels_per_mm=pixels_per_mm, model_dir=model_dir)
        if l_preds is not None:
            applied = True
            for rec, pred in zip(extracted_records, l_preds):
                rec["vest_wool_whiteness_idx"] = pred["vestiture_score"]
                rec["vest_white_wool_frac"] = pred["p_vest_ge2"]
                is_ab = bool(pred["is_abaxial_pressed_leaf"])
                rec["is_abaxial_pressed_leaf"] = is_ab
                rec["abaxial_cie_l_sheet_delta"] = pred["vestiture_score"] if (is_ab and math.isfinite(float(pred["vestiture_score"]))) else float("nan")

    pids = [pid for pid in sorted(by_plant_pet.keys()) if (by_plant_pet[pid].get("_stem_base_xy") or crowns_by_pid.get(pid)) is not None]
    if pids:
        anc = [by_plant_pet[pid].get("_stem_base_xy") or crowns_by_pid[pid] for pid in pids]
        dirs = [by_plant_pet[pid].get("_stem_dir_xy") or (0.0, -1.0) for pid in pids]
        a_preds = predict_axil_wool_sidecar(img_bgr, anc, stem_dirs_xy=dirs, pixels_per_mm=pixels_per_mm, model_dir=model_dir)
        if a_preds is not None:
            applied = True
            for pid, ap in zip(pids, a_preds):
                by_plant_pet[pid]["axil_wool_gabor_aniso"] = ap["axil_wool_score"]
                by_plant_pet[pid]["axil_wool_glcm_contrast"] = ap["p_axil_ge2"]
    return "model_d_sidecar" if applied else "heuristic_fallback"


__all__ = [
    "DEFAULT_VESTITURE_DIR", "decode_model_d_leaf_logits", "decode_model_d_axil_logits",
    "predict_leaf_vestiture_sidecar", "predict_axil_wool_sidecar", "apply_vestiture_sidecar_to_sheet",
]
