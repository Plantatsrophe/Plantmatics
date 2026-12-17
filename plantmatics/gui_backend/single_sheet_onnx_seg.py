"""Pure-ONNX YOLO26-seg 3-class (Leaf/Petiole/Hole) and 31-keypoint canonical pose decoders."""

from __future__ import annotations

import ast
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

from plantmatics.vision.lm3.lm3_compat import LM3_KEYPOINT_NAMES_31

_DISPLAY_POSE_INDICES: Tuple[Tuple[int, str], ...] = (
    (0, "lamina_tip"),
    (22, "lamina_base"),
    (29, "width_left"),
    (30, "width_right"),
    (23, "petiole_base"),
    (11, "midvein_mid"),
)


def parse_onnx_class_names(sess: Any, fallback: Dict[int, str]) -> Dict[int, str]:
    """Read Ultralytics/LM3 `names` dictionary directly from ONNX model metadata when available."""
    try:
        meta = dict(sess.get_modelmeta().custom_metadata_map or {})
        raw = meta.get("names")
        if isinstance(raw, str) and raw.strip():
            parsed = ast.literal_eval(raw)
            if isinstance(parsed, dict):
                return {int(k): str(v) for k, v in parsed.items()}
            if isinstance(parsed, (list, tuple)):
                return {i: str(v) for i, v in enumerate(parsed)}
    except Exception:
        pass
    return dict(fallback)


def letterbox_rgb(img_rgb: np.ndarray, size: int) -> Tuple[np.ndarray, float, Tuple[int, int]]:
    """Letterbox RGB image onto `size x size` canvas with gray=114 padding (matching LM3 ONNX)."""
    h, w = img_rgb.shape[:2]
    scale = min(size / max(1, w), size / max(1, h))
    nw, nh = max(1, int(round(w * scale))), max(1, int(round(h * scale)))
    resized = cv2.resize(img_rgb, (nw, nh), interpolation=cv2.INTER_LINEAR_EXACT)
    pad_x = (size - nw) // 2
    pad_y = (size - nh) // 2
    canvas = np.full((size, size, 3), 114, dtype=np.uint8)
    canvas[pad_y : pad_y + nh, pad_x : pad_x + nw] = resized
    tensor = canvas.astype(np.float32).transpose(2, 0, 1)[None, ...] / 255.0
    return tensor, scale, (pad_x, pad_y)


def contour_to_pct_polygon(
    cnt: np.ndarray,
    offset_xy: Tuple[float, float],
    img_w: int,
    img_h: int,
    *,
    max_vertices: int = 64,
) -> List[List[float]]:
    """Simplify and normalize a native pixel contour to sheet-percentage `[x_pct, y_pct]` points."""
    peri = cv2.arcLength(cnt, True)
    approx = cv2.approxPolyDP(cnt, max(0.8, 0.0045 * peri), True).reshape(-1, 2)
    if len(approx) < 3:
        approx = cnt.reshape(-1, 2)
    if len(approx) > max_vertices:
        idx = np.linspace(0, len(approx) - 1, max_vertices).round().astype(int)
        approx = approx[idx]
    ox, oy = offset_xy
    return [
        [
            round(max(0.0, min(100.0, ((float(x) + ox) / max(1, img_w)) * 100.0)), 2),
            round(max(0.0, min(100.0, ((float(y) + oy) / max(1, img_h)) * 100.0)), 2),
        ]
        for x, y in approx
    ]


def _largest_connected_component(mask_bool: np.ndarray) -> np.ndarray:
    n, lab, stats, _ = cv2.connectedComponentsWithStats(mask_bool.astype(np.uint8), 8)
    if n <= 1:
        return np.zeros(mask_bool.shape, dtype=bool)
    best_id = 1 + int(np.argmax(stats[1:, cv2.CC_STAT_AREA]))
    return lab == best_id


def run_leaf_segmenter_onnx(
    sess: Any,
    crop_rgb: np.ndarray,
    offset_xy: Tuple[float, float],
    img_w: int,
    img_h: int,
    *,
    conf_thresh: float = 0.28,
) -> Tuple[List[List[float]], Optional[List[float]]]:
    """Run `lm3_leaf_segmenter__yolo26x_seg_1024.onnx` on a leaf crop, subtracting Hole masks from Leaf."""
    if crop_rgb.size == 0:
        return [], None
    inp = sess.get_inputs()[0]
    sz = int(inp.shape[2]) if (len(inp.shape) >= 4 and isinstance(inp.shape[2], int) and inp.shape[2] > 0) else 1024
    tensor, scale, (pad_x, pad_y) = letterbox_rgb(crop_rgb, sz)
    if "float16" in str(inp.type).lower():
        tensor = tensor.astype(np.float16)
    outs = sess.run(None, {inp.name: tensor})
    if len(outs) < 2:
        return [], None

    pred = np.asarray(outs[0], dtype=np.float32)
    if pred.ndim == 3 and pred.shape[0] == 1:
        pred = pred[0]
    proto = np.asarray(outs[1], dtype=np.float32)
    if proto.ndim == 4 and proto.shape[0] == 1:
        proto = proto[0]
    if pred.ndim != 2 or proto.ndim != 3 or pred.shape[1] < 8:
        return [], None

    keep = pred[:, 4] >= float(conf_thresh)
    pred = pred[keep]
    if pred.shape[0] == 0:
        return [], None

    c_proto, mh, mw = proto.shape
    if pred.shape[1] < 6 + c_proto:
        return [], None

    ch, cw = crop_rgb.shape[:2]
    coeffs = pred[:, 6 : 6 + c_proto]
    logits = (coeffs @ proto.reshape(c_proto, -1)).reshape(pred.shape[0], mh, mw)

    # Strip letterbox pad at proto resolution before upsampling to crop resolution
    p_gain = min(mh / max(1, ch), mw / max(1, cw))
    p_pad_w = (mw - round(cw * p_gain)) / 2.0
    p_pad_h = (mh - round(ch * p_gain)) / 2.0
    top = max(0, int(round(p_pad_h - 0.1)))
    left = max(0, int(round(p_pad_w - 0.1)))
    bottom = min(mh, mh - int(round(p_pad_h + 0.1)))
    right = min(mw, mw - int(round(p_pad_w + 0.1)))
    if bottom <= top or right <= left:
        top, left, bottom, right = 0, 0, mh, mw

    class_names = parse_onnx_class_names(sess, {0: "Leaf", 1: "Petiole", 2: "Hole"})
    leaf_mask = np.zeros((ch, cw), dtype=bool)
    petiole_mask = np.zeros((ch, cw), dtype=bool)
    hole_mask = np.zeros((ch, cw), dtype=bool)
    cols = np.arange(cw, dtype=np.float32)[None, :]
    rows = np.arange(ch, dtype=np.float32)[:, None]

    for i in range(pred.shape[0]):
        x1 = max(0.0, min(float(cw), (float(pred[i, 0]) - pad_x) / max(scale, 1e-6)))
        y1 = max(0.0, min(float(ch), (float(pred[i, 1]) - pad_y) / max(scale, 1e-6)))
        x2 = max(0.0, min(float(cw), (float(pred[i, 2]) - pad_x) / max(scale, 1e-6)))
        y2 = max(0.0, min(float(ch), (float(pred[i, 3]) - pad_y) / max(scale, 1e-6)))
        if (x2 - x1) < 3.0 or (y2 - y1) < 3.0:
            continue
        up = cv2.resize(np.ascontiguousarray(logits[i, top:bottom, left:right]), (cw, ch), interpolation=cv2.INTER_LINEAR_EXACT)
        m_i = (up > 0.0) & (cols >= x1) & (cols < x2) & (rows >= y1) & (rows < y2)
        cname = class_names.get(int(round(float(pred[i, 5]))), "leaf").strip().lower()
        if cname == "hole":
            hole_mask |= m_i
        elif cname == "petiole":
            petiole_mask |= m_i
        else:
            leaf_mask |= m_i

    # Keep largest connected lamina component and subtract Hole pixels per UNC-BOT-SOP-2026-04-REV5
    if leaf_mask.any():
        combined = _largest_connected_component(leaf_mask)
        if hole_mask.any():
            combined = combined & (~hole_mask)
    elif petiole_mask.any():
        combined = _largest_connected_component(petiole_mask)
    else:
        return [], None

    cnts, _ = cv2.findContours(combined.astype(np.uint8) * 255, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    if not cnts:
        return [], None
    best = max(cnts, key=cv2.contourArea)
    if cv2.contourArea(best) < 36.0:
        return [], None
    poly_pct = contour_to_pct_polygon(best, offset_xy, img_w, img_h)
    xs = [p[0] for p in poly_pct]
    ys = [p[1] for p in poly_pct]
    bbox_pct = [round(min(xs), 2), round(min(ys), 2), round(max(xs) - min(xs), 2), round(max(ys) - min(ys), 2)]
    return poly_pct, bbox_pct


def run_canonical_pose_landmarks_onnx(
    sess: Any,
    crop_rgb: np.ndarray,
    offset_xy: Tuple[float, float],
    img_w: int,
    img_h: int,
    organ_id: str,
) -> List[Dict[str, Any]]:
    """Run `lm3_landmark_detector__yolo26x_pose_640_canonical.onnx` using true 31-keypoint indices."""
    if crop_rgb.size == 0:
        return []
    inp = sess.get_inputs()[0]
    sz = int(inp.shape[2]) if (len(inp.shape) >= 4 and isinstance(inp.shape[2], int) and inp.shape[2] > 0) else 640
    tensor, scale, (px, py) = letterbox_rgb(crop_rgb, sz)
    if "float16" in str(inp.type).lower():
        tensor = tensor.astype(np.float16)
    outs = sess.run(None, {inp.name: tensor})
    arr = np.asarray(outs[0], dtype=np.float32)
    if arr.ndim == 3 and arr.shape[0] == 1:
        arr = arr[0]
    if arr.ndim != 2 or arr.size == 0 or arr.shape[1] < 12:
        return []
    best_row = arr[int(np.argmax(arr[:, 4]))]
    if float(best_row[4]) < 0.22:
        return []
    kpt_start = 6 if (arr.shape[1] - 6) % 3 == 0 else 5
    kpts = best_row[kpt_start:].reshape(-1, 3)
    ox, oy = offset_xy
    lms: List[Dict[str, Any]] = []
    use_canonical = len(kpts) >= len(LM3_KEYPOINT_NAMES_31)
    pairs = _DISPLAY_POSE_INDICES if use_canonical else tuple((i, f"landmark_{i + 1}") for i in range(min(6, len(kpts))))
    for k_idx, lbl in pairs:
        if k_idx >= len(kpts):
            continue
        kx, ky, kc = float(kpts[k_idx, 0]), float(kpts[k_idx, 1]), float(kpts[k_idx, 2])
        if kc < 0.20:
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
