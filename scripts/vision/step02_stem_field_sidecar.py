#!/usr/bin/env python3
"""
Step 02 ONNX Runtime Whole-Sheet Stem Polyline Field Sidecar (`step02_stem_field_sidecar.py`).

Runs `PackeraStemFieldNet` v1 (65/35 ConvNeXt-Small + ResNet-50 7-channel stem
centerline, BASE, apical meristem, and directed tangent field ONNX sidecar)
paired with Stage 2 full-resolution `7x7 cm` BASE crop intact-vs-cut ONNX
classification (`models/packera_stem_field/`).

Key invariants:
  - Measures true main flowering stem length from `BASE` (root crown / basal
    collar) along physical stem bends/V-folds to `APEX` (apical meristem / end
    of main stem, never tracing out lateral peduncles).
  - Separates multi-plant & multi-stem sheets cleanly without copying heights
    across distinct `plant_individual_id` ramets.
  - Quarantines cut/truncated stems (`is_cut_stem == True`) to `NaN` so cut
    stems never contaminate intact `plant_height_cm`.
  - Refines basal-vs-cauline `dist_from_crown_norm` along bent stem polylines.
  - Falls back transparently to `compute_geodesic_plant_heights_on_sheet()` when
    sidecar ONNX weights are absent or `PLANTMATICS_DISABLE_STEM_SIDECAR=1`.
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

from scripts.vision.step02_geodesic_plant_height import (
    apply_geodesic_heights_to_ramets,
    compute_geodesic_plant_heights_on_sheet,
)
from scripts.vision.step02_stem_field_decoder import (
    decode_stem_field_logits,
    project_point_onto_polyline,
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SIDECAR_DIR = PROJECT_ROOT / "models" / "packera_stem_field"
_IMAGENET_MEAN = np.array([0.485, 0.456, 0.406], dtype=np.float32).reshape(3, 1, 1)
_IMAGENET_STD = np.array([0.229, 0.224, 0.225], dtype=np.float32).reshape(3, 1, 1)

_SESSION_LOCK = threading.Lock()
_SESSION_CACHE: Dict[str, Optional[Dict[str, Any]]] = {}


def _load_sidecar_bundle(model_dir: Path = DEFAULT_SIDECAR_DIR) -> Optional[Dict[str, Any]]:
    """Lazy thread-safe ONNXRuntime session loader for installed `packera_stem_field` sidecars."""
    if os.environ.get("PLANTMATICS_DISABLE_STEM_SIDECAR", "0").strip().lower() in ("1", "true", "yes"):
        return None
    key = str(model_dir.resolve())
    with _SESSION_LOCK:
        if key in _SESSION_CACHE:
            return _SESSION_CACHE[key]
        cn_p = model_dir / "stem_field_convnext_small.onnx"
        rn_p = model_dir / "stem_field_resnet50.onnx"
        bc_p = model_dir / "stem_base_cls.onnx"
        if not cn_p.is_file():
            _SESSION_CACHE[key] = None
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
            _SESSION_CACHE[key] = None
            return None
        cfg_p = model_dir / "sidecar_config.json"
        cfg = json.loads(cfg_p.read_text(encoding="utf-8")) if cfg_p.is_file() else {}
        avail = set(ort.get_available_providers())
        use_cpu = os.environ.get("PLANTMATICS_STEM_SIDECAR_CPU", "0").strip().lower() in ("1", "true", "yes")
        provs = ["CPUExecutionProvider"] if (use_cpu or "CUDAExecutionProvider" not in avail) else ["CUDAExecutionProvider", "CPUExecutionProvider"]
        opts = ort.SessionOptions()
        opts.intra_op_num_threads = 1 if os.environ.get("PLANTMATICS_IN_FORK_WORKER", "0") == "1" else 4
        opts.inter_op_num_threads = 1
        try:
            s_cn = ort.InferenceSession(str(cn_p), sess_options=opts, providers=provs)
            s_rn = ort.InferenceSession(str(rn_p), sess_options=opts, providers=provs) if rn_p.is_file() else None
            s_bc = ort.InferenceSession(str(bc_p), sess_options=opts, providers=provs) if bc_p.is_file() else None
        except Exception:
            _SESSION_CACHE[key] = None
            return None
        bundle = {"cn": s_cn, "rn": s_rn, "bc": s_bc, "cfg": cfg}
        _SESSION_CACHE[key] = bundle
        return bundle


def _letterbox_bgr(bgr: np.ndarray, in_h: int = 960, in_w: int = 640) -> Tuple[np.ndarray, Dict[str, float]]:
    oh, ow = bgr.shape[:2]
    sc = min(float(in_w) / float(ow), float(in_h) / float(oh))
    nw, nh = max(1, int(round(ow * sc))), max(1, int(round(oh * sc)))
    res = cv2.resize(bgr, (nw, nh), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    px, py = (in_w - nw) // 2, (in_h - nh) // 2
    canvas = np.full((in_h, in_w, 3), 235, dtype=np.uint8)
    canvas[py : py + nh, px : px + nw] = res
    rgb = cv2.cvtColor(canvas, cv2.COLOR_BGR2RGB)
    x = ((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0) - _IMAGENET_MEAN) / _IMAGENET_STD
    meta = {
        "oh": float(oh), "ow": float(ow), "nw": float(nw), "nh": float(nh),
        "pad_x": float(px), "pad_y": float(py), "in_w": float(in_w), "in_h": float(in_h),
    }
    return x[None, ...].astype(np.float32), meta


def _classify_bases_ort(
    bc_sess: Any,
    img_bgr: np.ndarray,
    stems: List[Dict[str, Any]],
    root_detections: Sequence[Any],
    pixels_per_mm: Optional[float],
    is_calibrated_mm: bool,
    *,
    boxes_are_yxyx: bool = True,
    cut_thresh: float = 0.45,
) -> None:
    """Run Stage 2 full-res 7x7 cm BASE crop ONNX classifier with R5 `Roots` proximity features."""
    if not stems or bc_sess is None:
        return
    oh, ow = img_bgr.shape[:2]
    cal_ppcm = (float(pixels_per_mm) * 10.0) if (is_calibrated_mm and pixels_per_mm and float(pixels_per_mm) > 0.0) else None
    sw_cm = (ow / cal_ppcm) if cal_ppcm else 29.0
    sh_cm = (oh / cal_ppcm) if cal_ppcm else 42.0
    ppcm = 0.5 * (ow / sw_cm + oh / sh_cm)

    rboxes: List[Tuple[float, float, float, float]] = []
    for item in root_detections or ():
        rb = item.get("bbox") if isinstance(item, dict) else (
            item[0] if (isinstance(item, (tuple, list)) and len(item) == 2 and isinstance(item[0], (tuple, list, np.ndarray))) else item
        )
        if rb is None or len(rb) != 4:
            continue
        b0, b1, b2, b3 = (float(rb[0]), float(rb[1]), float(rb[2]), float(rb[3]))
        x1, y1, x2, y2 = (min(b1, b3), min(b0, b2), max(b1, b3), max(b0, b2)) if boxes_are_yxyx else (min(b0, b2), min(b1, b3), max(b0, b2), max(b1, b3))
        rboxes.append((x1 / ow, y1 / oh, x2 / ow, y2 / oh))

    crops, auxs = [], []
    half_px = max(32.0, 3.5 * ppcm)
    for st in stems:
        cx, cy = st["base_xy"]
        bx_n, by_n = float(np.clip(cx / ow, 0.0, 1.0)), float(np.clip(cy / oh, 0.0, 1.0))
        x1, y1, x2, y2 = int(round(cx - half_px)), int(round(cy - half_px)), int(round(cx + half_px)), int(round(cy + half_px))
        sub = img_bgr[max(0, y1) : min(oh, y2), max(0, x1) : min(ow, x2)]
        if x1 < 0 or y1 < 0 or x2 > ow or y2 > oh:
            sub = cv2.copyMakeBorder(sub, max(0, -y1), max(0, y2 - oh), max(0, -x1), max(0, x2 - ow), cv2.BORDER_CONSTANT, value=(235, 235, 235))
        rgb = cv2.cvtColor(cv2.resize(sub, (224, 224), interpolation=cv2.INTER_AREA), cv2.COLOR_BGR2RGB)
        crops.append(((rgb.astype(np.float32).transpose(2, 0, 1) / 255.0) - _IMAGENET_MEAN) / _IMAGENET_STD)
        min_d, inside = 15.0, 0.0
        ex, ey = 1.2 / sw_cm, 1.2 / sh_cm
        for rx1, ry1, rx2, ry2 in rboxes:
            if (rx1 - ex) <= bx_n <= (rx2 + ex) and (ry1 - ey) <= by_n <= (ry2 + ey):
                inside = 1.0
            d = math.hypot(max(0.0, max(rx1 - bx_n, bx_n - rx2)) * sw_cm, max(0.0, max(ry1 - by_n, by_n - ry2)) * sh_cm)
            if d < min_d:
                min_d = d
        auxs.append([min(min_d, 15.0) / 15.0, inside, by_n])

    x_b = np.stack(crops).astype(np.float32)
    a_b = np.asarray(auxs, dtype=np.float32)
    l0 = bc_sess.run(None, {"crop": x_b, "aux": a_b})[0]
    l1 = bc_sess.run(None, {"crop": x_b[:, :, :, ::-1].copy(), "aux": a_b})[0]
    p_cut = 0.5 * (1.0 / (1.0 + np.exp(-np.clip(l0, -20.0, 20.0))) + 1.0 / (1.0 + np.exp(-np.clip(l1, -20.0, 20.0))))
    for st, pc in zip(stems, p_cut.tolist()):
        st["cut_prob"] = round(float(pc), 4)
        st["is_cut_stem"] = bool(float(pc) >= cut_thresh)


def predict_stems_on_sheet_sidecar(
    img_bgr: Optional[np.ndarray],
    root_detections: Sequence[Any] = (),
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    boxes_are_yxyx: bool = True,
    model_dir: Path = DEFAULT_SIDECAR_DIR,
) -> Optional[List[Dict[str, Any]]]:
    """Run ONNX `PackeraStemFieldNet` v1 + Stage 2 `BaseCls` on a full herbarium sheet (`None` if disabled/absent)."""
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or min(img_bgr.shape[:2]) < 800 or float(np.std(img_bgr[::16, ::16])) < 5.0:
        return None
    bundle = _load_sidecar_bundle(model_dir)
    if bundle is None:
        return None
    cv2.setNumThreads(1)
    cfg = bundle["cfg"]
    in_h, in_w = int(cfg.get("in_h", 960)), int(cfg.get("in_w", 640))
    x0, lb_meta = _letterbox_bgr(img_bgr, in_h=in_h, in_w=in_w)
    xf = x0[:, :, :, ::-1].copy()

    def _run_tta(sess: Any) -> np.ndarray:
        p0 = sess.run(None, {"images": x0})[0][0]
        pf = sess.run(None, {"images": xf})[0][0][:, :, ::-1].copy()
        pf[5] = -pf[5]
        return 0.5 * (p0 + pf)

    lg = _run_tta(bundle["cn"])
    if bundle["rn"] is not None:
        w_cn = float(cfg.get("weight_convnext", 0.65))
        lg = w_cn * lg + (1.0 - w_cn) * _run_tta(bundle["rn"])

    stems = decode_stem_field_logits(
        lg, lb_meta, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm,
        base_thresh=float(cfg.get("base_thresh", 0.20)), apex_thresh=float(cfg.get("apex_thresh", 0.22)),
    )
    _classify_bases_ort(
        bundle["bc"], img_bgr, stems, root_detections, pixels_per_mm, is_calibrated_mm,
        boxes_are_yxyx=boxes_are_yxyx, cut_thresh=float(cfg.get("cut_thresh", 0.45)),
    )
    return stems


def apply_stem_field_to_ramets_and_zones(
    stems: Sequence[Dict[str, Any]],
    by_plant_pet: Dict[int, Dict[str, Any]],
    crowns_by_pid: Mapping[int, Tuple[float, float]],
    repro_summary: Dict[str, Any],
    leaf_zones: Optional[Dict[int, Dict[str, Any]]] = None,
    pose_inputs: Optional[Sequence[Mapping[str, Any]]] = None,
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    sheet_hw: Tuple[int, int] = (1, 1),
) -> None:
    """Assign separated stems to ramets (quarantining `stem_cut` heights to `NaN`) and refine bent cauline zoning."""
    if not stems:
        return
    pids = sorted(by_plant_pet.keys())
    diag_px = math.hypot(float(sheet_hw[0]), float(sheet_hw[1]))
    cal_ppm = float(pixels_per_mm) if (is_calibrated_mm and pixels_per_mm and float(pixels_per_mm) > 0.0) else None
    max_match_px = max(120.0 * cal_ppm, 0.18 * diag_px) if cal_ppm else (0.25 * diag_px)

    assigned: Dict[int, List[Dict[str, Any]]] = {pid: [] for pid in pids}
    for st in stems:
        bx, by = st["base_xy"]
        cands = [
            (math.hypot(bx - float(c[0]), by - float(c[1])), pid)
            for pid in pids
            if (c := crowns_by_pid.get(pid) or by_plant_pet[pid].get("p_crown")) is not None and len(c) == 2
        ]
        if not cands:
            if pids:
                assigned[pids[0]].append(st)
            continue
        d_min, pid_best = min(cands, key=lambda t: t[0])
        if len(pids) <= 1 or d_min <= max_match_px:
            assigned[pid_best].append(st)

    best_stem_by_pid: Dict[int, Dict[str, Any]] = {}
    intact_ratio_by_stem: Dict[int, float] = {}
    for pid in pids:
        p_sub = by_plant_pet[pid]
        s_list = assigned.get(pid) or []
        if not s_list:
            continue
        intact_l = [s for s in s_list if not bool(s.get("is_cut_stem", False))]
        if intact_l:
            pick = max(intact_l, key=lambda s: float(s["plant_height_px"]))
            best_stem_by_pid[pid] = pick
            arc_px = float(pick["plant_height_px"])
            p_sub["scape_length_px"] = round(arc_px, 2)
            p_sub["plant_height_px"] = round(arc_px, 2)
            p_sub["plant_height_mm"] = pick["plant_height_mm"]
            p_sub["plant_height_cm"] = pick["plant_height_cm"]
            p_sub["is_bent_stem"] = bool(pick["is_bent_stem"])
            p_sub["_stem_base_xy"] = tuple(pick["base_xy"])
            if pick.get("path_xy") is not None and len(pick["path_xy"]) >= 2:
                _p0, _p1 = pick["path_xy"][0], pick["path_xy"][min(3, len(pick["path_xy"]) - 1)]
                _dn = max(math.hypot(float(_p1[0] - _p0[0]), float(_p1[1] - _p0[1])), 1e-6)
                p_sub["_stem_dir_xy"] = (float(_p1[0] - _p0[0]) / _dn, float(_p1[1] - _p0[1]) / _dn)
            pet_px, bld_px = p_sub.get("petiole_length_px"), p_sub.get("blade_length_px")
            if (
                pet_px is not None and bld_px is not None
                and math.isfinite(float(pet_px)) and math.isfinite(float(bld_px))
                and float(pet_px) > 0.0 and (float(pet_px) + float(bld_px)) > 1e-6
            ):
                ratio = round(arc_px / (float(pet_px) + float(bld_px)), 4)
                p_sub["scape_to_basal_leaf_ratio"] = ratio
                intact_ratio_by_stem[id(pick)] = ratio
        else:
            # Cut-stem quarantine: never let cut stems contaminate intact plant_height_cm
            pick_c = max(s_list, key=lambda s: float(s["plant_height_px"]))
            best_stem_by_pid[pid] = pick_c
            p_sub["scape_length_px"] = float("nan")
            p_sub["plant_height_px"] = float("nan")
            p_sub["plant_height_mm"] = float("nan")
            p_sub["plant_height_cm"] = float("nan")
            p_sub["scape_to_basal_leaf_ratio"] = float("nan")
            p_sub["is_bent_stem"] = bool(pick_c["is_bent_stem"])
            p_sub["_stem_base_xy"] = tuple(pick_c["base_xy"])

    intact_all = [s for s in stems if not bool(s.get("is_cut_stem", False))]
    if intact_all:
        prim = max(intact_all, key=lambda s: float(s["plant_height_px"]))
        repro_summary["plant_height_cm"] = prim["plant_height_cm"]
        repro_summary["is_bent_stem"] = bool(prim["is_bent_stem"])
        if id(prim) in intact_ratio_by_stem:
            repro_summary["scape_to_basal_leaf_ratio"] = intact_ratio_by_stem[id(prim)]
        elif intact_ratio_by_stem:
            repro_summary["scape_to_basal_leaf_ratio"] = next(iter(intact_ratio_by_stem.values()))
    else:
        repro_summary["plant_height_cm"] = float("nan")
        repro_summary["scape_to_basal_leaf_ratio"] = float("nan")
        repro_summary["is_bent_stem"] = any(bool(s.get("is_bent_stem", False)) for s in stems)

    if leaf_zones and pose_inputs:
        perp_cap = (35.0 * cal_ppm) if cal_ppm else (0.06 * diag_px)
        for p_in in pose_inputs:
            lid = int(p_in["leaf_id"])
            pid = int(p_in.get("plant_individual_id", 0))
            st = best_stem_by_pid.get(pid)
            lz_rec = leaf_zones.get(lid)
            if st is None or lz_rec is None or st.get("path_xy") is None:
                continue
            pb = p_in.get("p_base_sheet") or p_in.get("p_base")
            if pb is None or len(pb) < 2:
                continue
            s_norm, d_perp = project_point_onto_polyline((float(pb[0]), float(pb[1])), st["path_xy"])
            if d_perp <= perp_cap:
                lz_rec["dist_from_crown_norm"] = round(s_norm, 4)
                if bool(st.get("is_bent_stem", False)) and s_norm >= 0.32 and not bool(p_in.get("has_petiole_mask", False)):
                    lz_rec["leaf_zone"] = "cauline"
                    lz_rec["leaf_zone_confidence"] = round(max(float(lz_rec.get("leaf_zone_confidence") or 0.0), 0.82), 4)


def resolve_sheet_stem_heights_and_zones(
    img_bgr: Optional[np.ndarray],
    spec_mask_sheet: Optional[np.ndarray],
    sheet_has_plant_fg: bool,
    root_detections: Sequence[Any],
    cap_boxes_all: Sequence[Sequence[float]],
    by_plant_pet: Dict[int, Dict[str, Any]],
    crowns_by_pid: Mapping[int, Tuple[float, float]],
    repro_summary: Dict[str, Any],
    *,
    leaf_zones: Optional[Dict[int, Dict[str, Any]]] = None,
    pose_inputs: Optional[Sequence[Mapping[str, Any]]] = None,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
) -> str:
    """Resolve sheet stem heights via `PackeraStemFieldNet` ONNX sidecar with automatic geodesic fallback."""
    sf_stems = predict_stems_on_sheet_sidecar(
        img_bgr, root_detections, pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm, boxes_are_yxyx=True,
    )
    if sf_stems:
        apply_stem_field_to_ramets_and_zones(
            sf_stems, by_plant_pet, crowns_by_pid, repro_summary, leaf_zones=leaf_zones, pose_inputs=pose_inputs,
            pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm, sheet_hw=img_bgr.shape[:2] if img_bgr is not None else (1, 1),
        )
        return "stem_field_sidecar"
    if sheet_has_plant_fg and spec_mask_sheet is not None and cap_boxes_all and root_detections:
        geo_stems = compute_geodesic_plant_heights_on_sheet(
            spec_mask_sheet, root_detections, cap_boxes_all,
            pixels_per_mm=pixels_per_mm, is_calibrated_mm=is_calibrated_mm, boxes_are_yxyx=True,
        )
        apply_geodesic_heights_to_ramets(geo_stems, by_plant_pet, dict(crowns_by_pid), repro_summary)
        return "geodesic_fallback"
    return "none"


__all__ = [
    "DEFAULT_SIDECAR_DIR", "decode_stem_field_logits", "predict_stems_on_sheet_sidecar",
    "project_point_onto_polyline", "apply_stem_field_to_ramets_and_zones", "resolve_sheet_stem_heights_and_zones",
]
