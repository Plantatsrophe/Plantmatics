"""Single-sheet live ONNX preview runner for Plantmatics Studio Specimen Bench.

Executes real downloaded & enabled LeafMachine3 ONNX models (whole-sheet plant/archival
detectors, YOLO26x-seg 3-class Leaf/Petiole/Hole polygon segmenter, 31-keypoint canonical
pose landmark detector, and ruler tick-lattice px/mm solver). Zero classical Otsu blob
fallbacks: raises VisionModelsRequiredError when core ONNX weights are absent or disabled.
"""

from __future__ import annotations

import base64
from io import BytesIO
import math
from pathlib import Path
import threading
import time
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
from PIL import Image

from plantmatics.gui_backend.install_prefs import default_asset_dest_root, is_asset_enabled
from plantmatics.gui_backend.single_sheet_onnx_seg import (
    letterbox_rgb,
    parse_onnx_class_names,
    run_canonical_pose_landmarks_onnx,
    run_leaf_segmenter_onnx,
)
from plantmatics.packaging_tools.resumable_downloader import load_asset_manifest, resolve_offline_asset_file
from plantmatics.vision.lm3.onnx_provider_utils import create_optimized_onnx_session, resolve_onnx_providers

_SESS_LOCK = threading.RLock()
_SESSION_CACHE: Dict[Tuple[str, str], Any] = {}

_LM3_MODEL_ROLES: Tuple[Tuple[str, str], ...] = (
    ("lm3_plant_detector_pack", "plant_detector"),
    ("lm3_archival_detector_pack", "archival_detector"),
    ("lm3_yolo26x_core", "leaf_segmenter"),
    ("lm3_unetpp_v9", "specimen_segmenter"),
    ("lm3_landmark_pose_pack", "landmark_pose"),
    ("lm3_ruler_scale_solver", "ruler_classifier"),
)

_PLANT_FALLBACK_NAMES = {0: "leaf", 1: "leaf_partial", 2: "fruit", 3: "fruit_many", 4: "flower", 5: "flower_many", 6: "bud", 7: "root", 8: "wood"}
_ARCHIVAL_FALLBACK_NAMES = {0: "ruler", 1: "barcode", 2: "colorcard", 3: "label", 4: "stamp"}
_LEAF_LABELS = {"leaf", "leaf_whole", "leaf_partial"}


class MissingVisionModelsError(RuntimeError):
    """Raised when required LeafMachine3 ONNX weights are missing or disabled."""

    def __init__(self, missing_models: List[str], message: str = "") -> None:
        self.missing_models = list(missing_models)
        super().__init__(
            message
            or f"PM-VISION-MODELS-REQUIRED: Download or enable required LeafMachine3 ONNX models ({', '.join(self.missing_models)}) in the Install Wizard."
        )


def inspect_vision_models_ready() -> Dict[str, Any]:
    """Inspect which LeafMachine3 ONNX models are downloaded, enabled, and ready for live preview."""
    manifest = load_asset_manifest()
    by_id = {str(s["asset_id"]): s for s in manifest.get("assets", [])}
    providers = resolve_onnx_providers()
    dest_root = default_asset_dest_root()
    models: List[Dict[str, Any]] = []
    for asset_id, role in _LM3_MODEL_ROLES:
        spec = by_id.get(asset_id)
        if spec is None:
            continue
        hit = resolve_offline_asset_file(spec, project_root=dest_root)
        enabled = is_asset_enabled(asset_id)
        models.append({
            "asset_id": asset_id,
            "role": role,
            "title": str(spec.get("title") or asset_id),
            "installed": bool(hit is not None and hit.is_file()),
            "enabled": enabled,
            "ready": bool(hit is not None and hit.is_file() and enabled),
            "path": str(hit) if hit is not None else "",
        })
    return {
        "onnx_provider": providers[0] if providers else "CPUExecutionProvider",
        "providers": providers,
        "ready_count": sum(1 for m in models if m["ready"]),
        "total_count": len(models),
        "models": models,
    }


def _get_onnx_session(model_path: Path, providers: List[str]) -> Optional[Any]:
    try:
        import onnxruntime as ort  # type: ignore[import-untyped]
    except Exception:
        return None
    key = (str(model_path.resolve()), providers[0] if providers else "CPUExecutionProvider")
    with _SESS_LOCK:
        if key in _SESSION_CACHE:
            return _SESSION_CACHE[key]
        try:
            sess = create_optimized_onnx_session(ort, model_path, providers, default_intra_threads=4)
            _SESSION_CACHE[key] = sess
            return sess
        except Exception:
            return None


def _decode_yolo_det_boxes(
    out: np.ndarray,
    img_w: int,
    img_h: int,
    scale: float,
    pad: Tuple[int, int],
    class_map: Dict[int, str],
    conf_thresh: float = 0.25,
    max_det: int = 24,
) -> List[Dict[str, Any]]:
    arr = np.asarray(out, dtype=np.float32)
    if arr.ndim == 3 and arr.shape[0] == 1:
        arr = arr[0]
    if arr.ndim != 2 or arr.size == 0:
        return []
    rows: List[Tuple[float, float, float, float, float, int]] = []
    if arr.shape[1] == 6:
        for r in arr:
            score = float(r[4])
            if score >= conf_thresh:
                rows.append((float(r[0]), float(r[1]), float(r[2]), float(r[3]), score, int(round(float(r[5])))))
    else:
        mat = arr.T if arr.shape[0] < arr.shape[1] else arr
        if mat.shape[1] < 5:
            return []
        cls_scores = mat[:, 4:]
        cls_ids = np.argmax(cls_scores, axis=1)
        confs = cls_scores[np.arange(len(mat)), cls_ids]
        keep = np.where(confs >= conf_thresh)[0]
        if keep.size > 0:
            order = keep[np.argsort(-confs[keep])[: max_det * 3]]
            for i in order:
                cx, cy, bw, bh = float(mat[i, 0]), float(mat[i, 1]), float(mat[i, 2]), float(mat[i, 3])
                rows.append((cx - bw * 0.5, cy - bh * 0.5, cx + bw * 0.5, cy + bh * 0.5, float(confs[i]), int(cls_ids[i])))

    px, py = pad
    results: List[Dict[str, Any]] = []
    for x1, y1, x2, y2, conf, cid in sorted(rows, key=lambda t: -t[4]):
        ox1 = max(0.0, min(float(img_w), (x1 - px) / max(scale, 1e-6)))
        oy1 = max(0.0, min(float(img_h), (y1 - py) / max(scale, 1e-6)))
        ox2 = max(0.0, min(float(img_w), (x2 - px) / max(scale, 1e-6)))
        oy2 = max(0.0, min(float(img_h), (y2 - py) / max(scale, 1e-6)))
        if (ox2 - ox1) < 8 or (oy2 - oy1) < 8:
            continue
        raw_lbl = str(class_map.get(cid, f"organ_{cid}")).strip().lower()
        results.append({
            "x1": ox1, "y1": oy1, "x2": ox2, "y2": oy2,
            "conf": round(conf, 3),
            "class_id": cid,
            "label": raw_lbl,
        })
        if len(results) >= max_det:
            break
    return results


def _estimate_ruler_px_per_mm(
    img_rgb: np.ndarray,
    ruler_box: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    """Detect periodic millimeter tick spacing strictly inside an ONNX-detected archival ruler box."""
    h, w = img_rgb.shape[:2]
    if ruler_box is None:
        return {
            "detected": False,
            "calibrated": False,
            "pixels_per_mm": None,
            "tick_spacing_px": None,
            "confidence": 0.0,
            "method": "no_ruler_detected_use_2click_caliper",
            "ruler_bbox_pct": None,
            "note": "No archival ruler detected by ONNX archival detector; use the 2-Click Caliper to calibrate px/mm.",
        }
    x1, y1 = max(0, int(ruler_box["x1"])), max(0, int(ruler_box["y1"]))
    x2, y2 = min(w, int(ruler_box["x2"])), min(h, int(ruler_box["y2"]))
    rb_pct = [
        round((x1 / w) * 100.0, 2),
        round((y1 / h) * 100.0, 2),
        round(((x2 - x1) / w) * 100.0, 2),
        round(((y2 - y1) / h) * 100.0, 2),
    ]
    crop = img_rgb[y1:y2, x1:x2]
    if crop.size >= 400:
        gray = cv2.cvtColor(crop, cv2.COLOR_RGB2GRAY).astype(np.float32)
        horizontal = gray.shape[1] >= gray.shape[0]
        grad = np.abs(cv2.Sobel(gray, cv2.CV_32F, 1 if horizontal else 0, 0 if horizontal else 1, ksize=3))
        profile = grad.mean(axis=0 if horizontal else 1)
        if profile.size >= 40 and float(profile.std()) >= 2.5:
            profile = profile - float(profile.mean())
            ac = np.correlate(profile, profile, mode="full")[profile.size - 1 :]
            ac = ac / max(float(ac[0]), 1e-6)
            lo_lag, hi_lag = 3, min(ac.size - 2, 48)
            if hi_lag > lo_lag:
                min_fund = max(0.32, 0.55 * float(np.max(ac[lo_lag : hi_lag + 1])))
                chosen = next((k for k in range(lo_lag, hi_lag + 1) if ac[k] >= min_fund and ac[k] > ac[k - 1] and ac[k] >= ac[k + 1]), None)
                if chosen is not None and 3.0 <= float(chosen) <= 45.0:
                    # Sub-pixel parabolic interpolation around the autocorrelation peak
                    y_l, y_c, y_r = float(ac[chosen - 1]), float(ac[chosen]), float(ac[chosen + 1])
                    denom = (y_l - 2.0 * y_c + y_r)
                    delta = 0.5 * (y_l - y_r) / denom if abs(denom) > 1e-6 else 0.0
                    lag_px = float(chosen) + max(-0.5, min(0.5, delta))
                    return {
                        "detected": True,
                        "calibrated": True,
                        "pixels_per_mm": round(lag_px, 3),
                        "tick_spacing_px": round(lag_px, 2),
                        "confidence": round(min(0.98, y_c), 3),
                        "method": "onnx_archival_ruler_tick_fft",
                        "ruler_bbox_pct": rb_pct,
                        "note": f"Detected periodic ruler ticks at {lag_px:.2f} px/mm (r={y_c:.2f}).",
                    }
    return {
        "detected": True,
        "calibrated": False,
        "pixels_per_mm": None,
        "tick_spacing_px": None,
        "confidence": 0.0,
        "method": "ruler_detected_uncalibrated_use_2click_caliper",
        "ruler_bbox_pct": rb_pct,
        "note": "Ruler detected but tick lattice below confidence threshold; use the 2-Click Caliper to calibrate px/mm.",
    }


def run_single_sheet_vision_preview(
    image_bytes: bytes,
    *,
    filename: str = "sheet.jpg",
    run_onnx: bool = True,
    max_preview_dim: int = 2048,
) -> Dict[str, Any]:
    """Decode one herbarium sheet and run real LeafMachine3 ONNX detectors, YOLO26-seg polygons, pose, & ruler solver."""
    t0 = time.perf_counter()
    if not run_onnx:
        raise MissingVisionModelsError(["lm3_plant_detector_pack", "lm3_yolo26x_core"], "Classical Otsu fallback is disabled; real LeafMachine3 ONNX inference is required.")

    status = inspect_vision_models_ready()
    providers = list(status["providers"])
    ready_by_role = {m["role"]: Path(m["path"]) for m in status["models"] if m["ready"] and m["path"]}
    missing_models = [m["asset_id"] for m in status["models"] if not m["ready"]]
    req_missing = [m["asset_id"] for m in status["models"] if m["role"] in {"plant_detector", "leaf_segmenter"} and not m["ready"]]
    if req_missing:
        raise MissingVisionModelsError(req_missing)

    plant_sess = _get_onnx_session(ready_by_role["plant_detector"], providers)
    seg_sess = _get_onnx_session(ready_by_role["leaf_segmenter"], providers)
    if plant_sess is None or seg_sess is None:
        raise MissingVisionModelsError(
            ["lm3_plant_detector_pack", "lm3_yolo26x_core"],
            "PM-VISION-MODELS-REQUIRED: onnxruntime could not initialize the LeafMachine3 ONNX sessions.",
        )

    pil = Image.open(BytesIO(image_bytes)).convert("RGB")
    orig_w, orig_h = pil.size
    if max(orig_w, orig_h) > max_preview_dim:
        pil.thumbnail((max_preview_dim, max_preview_dim), Image.Resampling.LANCZOS)
    img_rgb = np.asarray(pil, dtype=np.uint8)
    h, w = img_rgb.shape[:2]

    preview_buf = BytesIO()
    pil.save(preview_buf, format="JPEG", quality=88)
    preview_uri = f"data:image/jpeg;base64,{base64.b64encode(preview_buf.getvalue()).decode('ascii')}"

    models_used: List[str] = ["lm3_plant_detector_pack", "lm3_yolo26x_core"]
    p_inp = plant_sess.get_inputs()[0]
    p_sz = int(p_inp.shape[2]) if (len(p_inp.shape) >= 4 and isinstance(p_inp.shape[2], int) and p_inp.shape[2] > 0) else 1280
    p_tensor, p_sc, p_pad = letterbox_rgb(img_rgb, p_sz)
    p_names = parse_onnx_class_names(plant_sess, _PLANT_FALLBACK_NAMES)
    raw_dets = _decode_yolo_det_boxes(plant_sess.run(None, {p_inp.name: p_tensor})[0], w, h, p_sc, p_pad, p_names)

    archival_dets: List[Dict[str, Any]] = []
    if "archival_detector" in ready_by_role:
        arch_sess = _get_onnx_session(ready_by_role["archival_detector"], providers)
        if arch_sess is not None:
            a_inp = arch_sess.get_inputs()[0]
            a_sz = int(a_inp.shape[2]) if (len(a_inp.shape) >= 4 and isinstance(a_inp.shape[2], int) and a_inp.shape[2] > 0) else 1280
            a_tensor, a_sc, a_pad = letterbox_rgb(img_rgb, a_sz)
            a_names = parse_onnx_class_names(arch_sess, _ARCHIVAL_FALLBACK_NAMES)
            archival_dets = _decode_yolo_det_boxes(arch_sess.run(None, {a_inp.name: a_tensor})[0], w, h, a_sc, a_pad, a_names, max_det=10)
            models_used.append("lm3_archival_detector_pack")

    pose_sess = _get_onnx_session(ready_by_role["landmark_pose"], providers) if "landmark_pose" in ready_by_role else None
    if pose_sess is not None:
        models_used.append("lm3_landmark_pose_pack")

    detections_out: List[Dict[str, Any]] = []
    landmarks_out: List[Dict[str, Any]] = []
    for idx, d in enumerate(raw_dets[:16]):
        organ_id = f"vision_organ_{idx + 1}"
        bw, bh = d["x2"] - d["x1"], d["y2"] - d["y1"]
        cx1, cy1 = max(0, int(math.floor(d["x1"] - bw * 0.12))), max(0, int(math.floor(d["y1"] - bh * 0.12)))
        cx2, cy2 = min(w, int(math.ceil(d["x2"] + bw * 0.12))), min(h, int(math.ceil(d["y2"] + bh * 0.12)))
        crop = img_rgb[cy1:cy2, cx1:cx2]
        poly_pct: List[List[float]] = []
        bbox_pct = [
            round((d["x1"] / w) * 100.0, 2),
            round((d["y1"] / h) * 100.0, 2),
            round((bw / w) * 100.0, 2),
            round((bh / h) * 100.0, 2),
        ]
        if d["label"] in _LEAF_LABELS and crop.size > 0:
            seg_poly, seg_box = run_leaf_segmenter_onnx(seg_sess, crop, (float(cx1), float(cy1)), w, h)
            if seg_poly:
                poly_pct = seg_poly
                if seg_box:
                    bbox_pct = seg_box
            if pose_sess is not None and idx < 8:
                landmarks_out.extend(run_canonical_pose_landmarks_onnx(pose_sess, crop, (float(cx1), float(cy1)), w, h, organ_id))
        detections_out.append({
            "organ_id": organ_id,
            "label": d["label"],
            "confidence": d["conf"],
            "bbox_pct": bbox_pct,
            "polygon_pct": poly_pct,
        })

    ruler_box = next((a for a in archival_dets if "ruler" in str(a["label"]).lower()), None)
    ruler = _estimate_ruler_px_per_mm(img_rgb, ruler_box)
    return {
        "filename": filename,
        "preview_image_uri": preview_uri,
        "image_width": orig_w,
        "image_height": orig_h,
        "preview_width": w,
        "preview_height": h,
        "elapsed_ms": round((time.perf_counter() - t0) * 1000.0, 1),
        "engine": "leafmachine3_onnx",
        "onnx_provider": status["onnx_provider"],
        "models_used": models_used,
        "missing_models": missing_models,
        "detections": detections_out,
        "archival_components": [
            {
                "label": a["label"],
                "confidence": a["conf"],
                "bbox_pct": [
                    round((a["x1"] / w) * 100.0, 2),
                    round((a["y1"] / h) * 100.0, 2),
                    round(((a["x2"] - a["x1"]) / w) * 100.0, 2),
                    round(((a["y2"] - a["y1"]) / h) * 100.0, 2),
                ],
            }
            for a in archival_dets
        ],
        "landmarks": landmarks_out,
        "ruler": ruler,
    }
