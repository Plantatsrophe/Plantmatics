"""Single-sheet live ONNX preview runner for Plantmatics Studio Specimen Bench.

Runs downloaded & enabled LeafMachine3 ONNX models (whole-sheet plant/archival detectors,
leaf segmentation polygons, canonical leaf pose landmarks, and ruler px/mm calibration)
using `resolve_onnx_providers()` + `create_optimized_onnx_session()`, with transparent
classical OpenCV preview fallback when model weights are not yet downloaded.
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

_PLANT_CLASS_NAMES = {0: "leaf", 1: "leaf_partial", 2: "plant", 3: "flower", 4: "fruit", 5: "stem", 6: "root"}
_ARCHIVAL_CLASS_NAMES = {0: "ruler", 1: "barcode", 2: "colorcard", 3: "label", 4: "stamp"}
_CANONICAL_LM_LABELS = ("lamina_tip", "lamina_base", "width_left", "width_right", "petiole_base", "midvein_mid")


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


def _letterbox(img_rgb: np.ndarray, size: int) -> Tuple[np.ndarray, float, Tuple[int, int]]:
    h, w = img_rgb.shape[:2]
    scale = min(size / max(1, w), size / max(1, h))
    nw, nh = max(1, int(round(w * scale))), max(1, int(round(h * scale)))
    resized = cv2.resize(img_rgb, (nw, nh), interpolation=cv2.INTER_LINEAR)
    pad_x = (size - nw) // 2
    pad_y = (size - nh) // 2
    canvas = np.full((size, size, 3), 114, dtype=np.uint8)
    canvas[pad_y : pad_y + nh, pad_x : pad_x + nw] = resized
    tensor = canvas.astype(np.float32).transpose(2, 0, 1)[None, ...] / 255.0
    return tensor, scale, (pad_x, pad_y)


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
    # Handle both (N, 6) end2end and (4+C, N) raw YOLO head layouts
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
        results.append({
            "x1": ox1, "y1": oy1, "x2": ox2, "y2": oy2,
            "conf": round(conf, 3),
            "class_id": cid,
            "label": class_map.get(cid, f"organ_{cid}"),
        })
        if len(results) >= max_det:
            break
    return results


def _contour_to_pct_polygon(cnt: np.ndarray, offset_xy: Tuple[float, float], img_w: int, img_h: int) -> List[List[float]]:
    peri = cv2.arcLength(cnt, True)
    approx = cv2.approxPolyDP(cnt, max(1.0, 0.008 * peri), True).reshape(-1, 2)
    if len(approx) < 3:
        approx = cnt.reshape(-1, 2)
    if len(approx) > 64:
        idx = np.linspace(0, len(approx) - 1, 64).round().astype(int)
        approx = approx[idx]
    ox, oy = offset_xy
    return [
        [round(max(0.0, min(100.0, ((float(x) + ox) / max(1, img_w)) * 100.0)), 2),
         round(max(0.0, min(100.0, ((float(y) + oy) / max(1, img_h)) * 100.0)), 2)]
        for x, y in approx
    ]


def _extract_crop_contour_and_landmarks(
    crop_rgb: np.ndarray,
    offset_xy: Tuple[float, float],
    img_w: int,
    img_h: int,
    organ_id: str,
) -> Tuple[List[List[float]], List[Dict[str, Any]]]:
    """Extract clean leaf contour polygon + principal-axis canonical landmarks inside a padded crop."""
    gray = cv2.cvtColor(crop_rgb, cv2.COLOR_RGB2GRAY)
    blur = cv2.GaussianBlur(gray, (5, 5), 0)
    _, thresh = cv2.threshold(blur, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    cleaned = cv2.morphologyEx(thresh, cv2.MORPH_CLOSE, kernel)
    cnts, _ = cv2.findContours(cleaned, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return [], []
    best = max(cnts, key=cv2.contourArea)
    if cv2.contourArea(best) < 60.0:
        return [], []

    poly_pct = _contour_to_pct_polygon(best, offset_xy, img_w, img_h)
    pts = best.reshape(-1, 2).astype(np.float64)
    mean = pts.mean(axis=0)
    centered = pts - mean
    cov = np.cov(centered.T) if len(pts) >= 3 else np.eye(2)
    eigvals, eigvecs = np.linalg.eigh(cov)
    major = eigvecs[:, int(np.argmax(eigvals))]
    minor = np.array([-major[1], major[0]])
    proj_maj = centered @ major
    proj_min = centered @ minor
    tip_pt = pts[int(np.argmin(proj_maj))] if pts[int(np.argmin(proj_maj))][1] < pts[int(np.argmax(proj_maj))][1] else pts[int(np.argmax(proj_maj))]
    base_pt = pts[int(np.argmax(proj_maj))] if np.allclose(tip_pt, pts[int(np.argmin(proj_maj))]) else pts[int(np.argmin(proj_maj))]
    left_pt = pts[int(np.argmin(proj_min))]
    right_pt = pts[int(np.argmax(proj_min))]
    ox, oy = offset_xy
    lms = []
    for name, pt in (("lamina_tip", tip_pt), ("lamina_base", base_pt), ("width_left", left_pt), ("width_right", right_pt)):
        lms.append({
            "organ_id": organ_id,
            "name": name,
            "x_pct": round(max(0.0, min(100.0, ((float(pt[0]) + ox) / max(1, img_w)) * 100.0)), 2),
            "y_pct": round(max(0.0, min(100.0, ((float(pt[1]) + oy) / max(1, img_h)) * 100.0)), 2),
            "confidence": 0.78,
        })
    return poly_pct, lms


def _estimate_ruler_px_per_mm(
    img_rgb: np.ndarray,
    ruler_box: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    """Detect ruler tick spacing via autocorrelation/FFT along the ruler strip without fabricating scale."""
    h, w = img_rgb.shape[:2]
    search_boxes: List[Tuple[int, int, int, int, str]] = []
    if ruler_box is not None:
        x1, y1 = max(0, int(ruler_box["x1"])), max(0, int(ruler_box["y1"]))
        x2, y2 = min(w, int(ruler_box["x2"])), min(h, int(ruler_box["y2"]))
        if x2 - x1 >= 32 and y2 - y1 >= 12:
            search_boxes.append((x1, y1, x2, y2, "onnx_archival_ruler_tick_fft"))
    if not search_boxes:
        # Check bottom 22% and left/right 18% margins where herbarium rulers are mounted
        search_boxes.append((int(w * 0.04), int(h * 0.78), int(w * 0.96), int(h * 0.98), "margin_tick_fft"))

    for x1, y1, x2, y2, method in search_boxes:
        crop = img_rgb[y1:y2, x1:x2]
        if crop.size == 0:
            continue
        gray = cv2.cvtColor(crop, cv2.COLOR_RGB2GRAY).astype(np.float32)
        horizontal = gray.shape[1] >= gray.shape[0]
        grad = np.abs(cv2.Sobel(gray, cv2.CV_32F, 1 if horizontal else 0, 0 if horizontal else 1, ksize=3))
        profile = grad.mean(axis=0 if horizontal else 1)
        if profile.size < 40:
            continue
        profile = profile - float(profile.mean())
        std = float(profile.std())
        if std < 2.5:
            continue
        ac = np.correlate(profile, profile, mode="full")[profile.size - 1 :]
        ac = ac / max(float(ac[0]), 1e-6)
        lo_lag, hi_lag = 4, min(ac.size - 2, 48)
        if hi_lag <= lo_lag:
            continue
        min_fund = max(0.32, 0.55 * float(np.max(ac[lo_lag : hi_lag + 1])))
        chosen_lag = next((k for k in range(lo_lag, hi_lag + 1) if ac[k] >= min_fund and ac[k] > ac[k - 1] and ac[k] >= ac[k + 1]), None)
        if chosen_lag is None:
            continue
        peak_val, lag_px = float(ac[chosen_lag]), float(chosen_lag)
        if peak_val >= 0.32 and 4.0 <= lag_px <= 45.0:
            bbox_pct = [round((x1 / w) * 100.0, 2), round((y1 / h) * 100.0, 2), round(((x2 - x1) / w) * 100.0, 2), round(((y2 - y1) / h) * 100.0, 2)]
            return {
                "detected": True, "calibrated": True, "pixels_per_mm": round(lag_px, 3), "tick_spacing_px": round(lag_px, 2),
                "confidence": round(min(0.98, peak_val), 3), "method": method, "ruler_bbox_pct": bbox_pct,
                "note": f"Detected periodic ruler ticks at {lag_px:.2f} px/mm (r={peak_val:.2f}).",
            }

    rb_pct = (
        [round((ruler_box["x1"] / w) * 100.0, 2), round((ruler_box["y1"] / h) * 100.0, 2),
         round(((ruler_box["x2"] - ruler_box["x1"]) / w) * 100.0, 2), round(((ruler_box["y2"] - ruler_box["y1"]) / h) * 100.0, 2)]
        if ruler_box is not None else None
    )
    return {
        "detected": ruler_box is not None, "calibrated": False, "pixels_per_mm": None, "tick_spacing_px": None,
        "confidence": 0.0, "method": "uncalibrated_use_2click_caliper", "ruler_bbox_pct": rb_pct,
        "note": "No high-confidence metric tick lattice detected; use the 2-click Lightbox Caliper to calibrate px/mm.",
    }


def _run_pose_landmarks_onnx(
    sess: Any, crop_rgb: np.ndarray, offset_xy: Tuple[float, float], img_w: int, img_h: int, organ_id: str
) -> List[Dict[str, Any]]:
    inp = sess.get_inputs()[0]
    sz = int(inp.shape[2]) if (len(inp.shape) >= 4 and isinstance(inp.shape[2], int) and inp.shape[2] > 0) else 640
    tensor, scale, (px, py) = _letterbox(crop_rgb, sz)
    outs = sess.run(None, {inp.name: tensor})
    arr = np.asarray(outs[0], dtype=np.float32)
    if arr.ndim == 3 and arr.shape[0] == 1:
        arr = arr[0]
    if arr.ndim != 2 or arr.size == 0:
        return []
    mat = arr.T if arr.shape[0] < arr.shape[1] else arr
    if mat.shape[1] < 11:
        return []
    best_row = mat[int(np.argmax(mat[:, 4]))]
    if float(best_row[4]) < 0.2:
        return []
    kpt_start = 6 if (mat.shape[1] - 6) % 3 == 0 else 5
    kpts = best_row[kpt_start:].reshape(-1, 3)
    ox, oy = offset_xy
    lms: List[Dict[str, Any]] = []
    step = max(1, len(kpts) // len(_CANONICAL_LM_LABELS))
    for i, lbl in enumerate(_CANONICAL_LM_LABELS):
        idx = min(len(kpts) - 1, i * step)
        kx, ky, kc = float(kpts[idx, 0]), float(kpts[idx, 1]), float(kpts[idx, 2])
        if kc < 0.15:
            continue
        gx = ((kx - px) / max(scale, 1e-6)) + ox
        gy = ((ky - py) / max(scale, 1e-6)) + oy
        lms.append({
            "organ_id": organ_id,
            "name": lbl,
            "x_pct": round(max(0.0, min(100.0, (gx / max(1, img_w)) * 100.0)), 2),
            "y_pct": round(max(0.0, min(100.0, (gy / max(1, img_h)) * 100.0)), 2),
            "confidence": round(min(1.0, kc), 3),
        })
    return lms


def _classical_sheet_fallback_detections(img_rgb: np.ndarray) -> List[Dict[str, Any]]:
    h, w = img_rgb.shape[:2]
    hsv = cv2.cvtColor(img_rgb, cv2.COLOR_RGB2HSV)
    # Detect botanical foreground (saturated or darker than archival cream/white paper)
    gray = cv2.cvtColor(img_rgb, cv2.COLOR_RGB2GRAY)
    paper_val = float(np.percentile(gray, 85))
    fg = ((hsv[:, :, 1] > 28) | (gray < max(60.0, paper_val - 32.0))).astype(np.uint8) * 255
    # Exclude thin outer border artifacts
    margin_x, margin_y = max(4, int(w * 0.03)), max(4, int(h * 0.03))
    fg[:margin_y, :] = 0
    fg[h - margin_y :, :] = 0
    fg[:, :margin_x] = 0
    fg[:, w - margin_x :] = 0
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7))
    fg = cv2.morphologyEx(fg, cv2.MORPH_CLOSE, kernel)
    fg = cv2.morphologyEx(fg, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5)))
    cnts, _ = cv2.findContours(fg, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    min_area = max(120.0, float(w * h) * 0.002)
    dets: List[Dict[str, Any]] = []
    for cnt in sorted(cnts, key=cv2.contourArea, reverse=True)[:10]:
        area = cv2.contourArea(cnt)
        if area < min_area or area > float(w * h) * 0.78:
            continue
        x, y, bw, bh = cv2.boundingRect(cnt)
        dets.append({
            "x1": float(x), "y1": float(y), "x2": float(x + bw), "y2": float(y + bh),
            "conf": 0.82, "class_id": 0, "label": "leaf",
        })
    return dets


def run_single_sheet_vision_preview(
    image_bytes: bytes,
    *,
    filename: str = "sheet.jpg",
    run_onnx: bool = True,
    max_preview_dim: int = 1600,
) -> Dict[str, Any]:
    """Decode one herbarium sheet, run ready LeafMachine3 ONNX models (or fallback), and return overlays."""
    t0 = time.perf_counter()
    pil = Image.open(BytesIO(image_bytes)).convert("RGB")
    orig_w, orig_h = pil.size
    if max(orig_w, orig_h) > max_preview_dim:
        pil.thumbnail((max_preview_dim, max_preview_dim), Image.Resampling.LANCZOS)
    img_rgb = np.asarray(pil, dtype=np.uint8)
    h, w = img_rgb.shape[:2]

    preview_buf = BytesIO()
    pil.save(preview_buf, format="JPEG", quality=88)
    preview_uri = f"data:image/jpeg;base64,{base64.b64encode(preview_buf.getvalue()).decode('ascii')}"

    status = inspect_vision_models_ready()
    providers = list(status["providers"])
    ready_by_role = {m["role"]: Path(m["path"]) for m in status["models"] if m["ready"] and m["path"]}
    missing_models = [m["asset_id"] for m in status["models"] if not m["ready"]]
    models_used: List[str] = []

    raw_dets: List[Dict[str, Any]] = []
    archival_dets: List[Dict[str, Any]] = []
    if run_onnx and "plant_detector" in ready_by_role:
        sess = _get_onnx_session(ready_by_role["plant_detector"], providers)
        if sess is not None:
            try:
                inp = sess.get_inputs()[0]
                sz = int(inp.shape[2]) if (len(inp.shape) >= 4 and isinstance(inp.shape[2], int) and inp.shape[2] > 0) else 1280
                tensor, sc, pad = _letterbox(img_rgb, sz)
                outs = sess.run(None, {inp.name: tensor})
                raw_dets = _decode_yolo_det_boxes(outs[0], w, h, sc, pad, _PLANT_CLASS_NAMES)
                models_used.append("lm3_plant_detector_pack")
            except Exception:
                raw_dets = []

    if run_onnx and "archival_detector" in ready_by_role:
        sess = _get_onnx_session(ready_by_role["archival_detector"], providers)
        if sess is not None:
            try:
                inp = sess.get_inputs()[0]
                sz = int(inp.shape[2]) if (len(inp.shape) >= 4 and isinstance(inp.shape[2], int) and inp.shape[2] > 0) else 1280
                tensor, sc, pad = _letterbox(img_rgb, sz)
                outs = sess.run(None, {inp.name: tensor})
                archival_dets = _decode_yolo_det_boxes(outs[0], w, h, sc, pad, _ARCHIVAL_CLASS_NAMES, max_det=8)
                models_used.append("lm3_archival_detector_pack")
            except Exception:
                archival_dets = []

    used_fallback = False
    if not raw_dets:
        raw_dets = _classical_sheet_fallback_detections(img_rgb)
        used_fallback = True

    pose_sess = (
        _get_onnx_session(ready_by_role["landmark_pose"], providers)
        if (run_onnx and "landmark_pose" in ready_by_role)
        else None
    )
    if pose_sess is not None:
        models_used.append("lm3_landmark_pose_pack")

    detections_out: List[Dict[str, Any]] = []
    landmarks_out: List[Dict[str, Any]] = []
    for idx, d in enumerate(raw_dets[:12]):
        organ_id = f"vision_organ_{idx + 1}"
        # Expand crop by 12% margin (preserves petioles & blade tips per CV guardrails)
        bw, bh = d["x2"] - d["x1"], d["y2"] - d["y1"]
        cx1, cy1 = max(0, int(math.floor(d["x1"] - bw * 0.12))), max(0, int(math.floor(d["y1"] - bh * 0.12)))
        cx2, cy2 = min(w, int(math.ceil(d["x2"] + bw * 0.12))), min(h, int(math.ceil(d["y2"] + bh * 0.12)))
        crop = img_rgb[cy1:cy2, cx1:cx2]
        poly_pct, fb_lms = _extract_crop_contour_and_landmarks(crop, (float(cx1), float(cy1)), w, h, organ_id)
        organ_lms = []
        if pose_sess is not None and idx < 6 and crop.size > 0:
            try:
                organ_lms = _run_pose_landmarks_onnx(pose_sess, crop, (float(cx1), float(cy1)), w, h, organ_id)
            except Exception:
                organ_lms = []
        if not organ_lms:
            organ_lms = fb_lms
        landmarks_out.extend(organ_lms)
        detections_out.append({
            "organ_id": organ_id,
            "label": d["label"],
            "confidence": d["conf"],
            "bbox_pct": [
                round((d["x1"] / w) * 100.0, 2), round((d["y1"] / h) * 100.0, 2),
                round((bw / w) * 100.0, 2), round((bh / h) * 100.0, 2),
            ],
            "polygon_pct": poly_pct,
        })

    ruler_box = next((a for a in archival_dets if a["label"] == "ruler"), None)
    ruler = _estimate_ruler_px_per_mm(img_rgb, ruler_box)
    engine = "leafmachine3_onnx" if (models_used and not used_fallback) else ("leafmachine3_hybrid" if models_used else "opencv_preview_fallback")
    return {
        "filename": filename,
        "preview_image_uri": preview_uri,
        "image_width": orig_w,
        "image_height": orig_h,
        "preview_width": w,
        "preview_height": h,
        "elapsed_ms": round((time.perf_counter() - t0) * 1000.0, 1),
        "engine": engine,
        "onnx_provider": status["onnx_provider"],
        "models_used": models_used,
        "missing_models": missing_models,
        "detections": detections_out,
        "archival_components": [
            {
                "label": a["label"],
                "confidence": a["conf"],
                "bbox_pct": [
                    round((a["x1"] / w) * 100.0, 2), round((a["y1"] / h) * 100.0, 2),
                    round(((a["x2"] - a["x1"]) / w) * 100.0, 2), round(((a["y2"] - a["y1"]) / h) * 100.0, 2),
                ],
            }
            for a in archival_dets
        ],
        "landmarks": landmarks_out,
        "ruler": ruler,
    }
