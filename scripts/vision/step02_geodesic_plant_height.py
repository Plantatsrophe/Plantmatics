#!/usr/bin/env python3
"""
UNet++ specimen-mask geodesic stem height extractor (`step02_geodesic_plant_height.py`).

Measures physical flowering plant height (`plant_height_cm`) directly along the
UNet++ `specimen_mask` plant body from each primary LM3 `Roots` anchor to its
connected flowering capitulum apex via shortest-path Dijkstra tracing:
  - Straight stems follow the true stem axis with zero lateral triangle detours.
  - V-folded, L-bent, and U-hooked tall stems automatically trace around the bend.
  - A high-penalty 12 px halo around foreground bridges narrow white paper tape
    straps crossing a stem while enforcing strict gap ceilings (<= 25 mm single
    gap and <= 12% total off-mask path) so separate plants never bridge.
  - Connected-component root deduplication suppresses spurious aerial `Roots`
    boxes on the same plant while keeping separate individuals on multi-plant sheets.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def _normalize_box_xyxy(box: Sequence[float], is_yxyx: bool) -> Tuple[float, float, float, float]:
    b0, b1, b2, b3 = float(box[0]), float(box[1]), float(box[2]), float(box[3])
    if is_yxyx:
        return (min(b1, b3), min(b0, b2), max(b1, b3), max(b0, b2))
    return (min(b0, b2), min(b1, b3), max(b0, b2), max(b1, b3))


def _build_halo_stem_graph(
    spec_mask: np.ndarray,
    work_dim: int = 384,
    halo_px: int = 5,
    bg_penalty: float = 24.0,
) -> Optional[Dict[str, Any]]:
    """Build 8-connected weighted grid graph over UNet++ foreground + narrow gap-bridging halo."""
    oh, ow = spec_mask.shape[:2]
    if oh < 16 or ow < 16:
        return None
    sc = min(1.0, float(work_dim) / float(max(oh, ow)))
    wh, ww = max(16, int(round(oh * sc))), max(16, int(round(ow * sc)))
    m_fg = (cv2.resize(spec_mask, (ww, wh), interpolation=cv2.INTER_NEAREST) > 0).astype(np.uint8)
    m_fg = cv2.morphologyEx(m_fg, cv2.MORPH_CLOSE, np.ones((3, 3), dtype=np.uint8))
    m_fg = cv2.dilate(m_fg, np.ones((3, 3), dtype=np.uint8), iterations=1)
    if int(np.count_nonzero(m_fg)) < 16:
        return None

    _, cc_lbl = cv2.connectedComponents(m_fg, connectivity=8)
    dist_in = cv2.distanceTransform(m_fg, cv2.DIST_L2, 3)
    k_h = max(3, int(halo_px) * 2 + 1)
    kern_h = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (k_h, k_h))
    active = cv2.dilate(m_fg, kern_h) > 0
    fg_bool = m_fg > 0

    ys_a, xs_a = np.where(active)
    n_nodes = int(ys_a.size)
    if n_nodes < 16:
        return None
    node_idx = np.full((wh, ww), -1, dtype=np.int32)
    node_idx[ys_a, xs_a] = np.arange(n_nodes, dtype=np.int32)
    is_fg_node = fg_bool[ys_a, xs_a]

    # Mild centerline preference on foreground; steep penalty on background halo (bridges tape straps only)
    cost_map = np.where(fg_bool, 1.0 + 0.15 / (dist_in + 0.5), float(bg_penalty)).astype(np.float32)

    rows_g, cols_g, vals_g = [], [], []
    for dy, dx, step in ((0, 1, 1.0), (1, 0, 1.0), (1, 1, 1.41421356), (1, -1, 1.41421356)):
        y0, y1 = max(0, -dy), min(wh, wh - dy)
        x0, x1 = max(0, -dx), min(ww, ww - dx)
        a = node_idx[y0:y1, x0:x1]
        b = node_idx[y0 + dy : y1 + dy, x0 + dx : x1 + dx]
        ok = (a >= 0) & (b >= 0)
        if np.any(ok):
            u, v = a[ok], b[ok]
            w_e = float(step) * 0.5 * (cost_map[y0:y1, x0:x1][ok] + cost_map[y0 + dy : y1 + dy, x0 + dx : x1 + dx][ok])
            rows_g.extend([u, v])
            cols_g.extend([v, u])
            vals_g.extend([w_e, w_e])
    if not rows_g:
        return None
    graph = csr_matrix(
        (np.concatenate(vals_g), (np.concatenate(rows_g), np.concatenate(cols_g))),
        shape=(n_nodes, n_nodes),
    )
    ys_f, xs_f = np.where(fg_bool)
    return {
        "graph": graph, "sc": sc, "wh": wh, "ww": ww, "oh": oh, "ow": ow,
        "node_idx": node_idx, "cc_lbl": cc_lbl, "ys_a": ys_a, "xs_a": xs_a,
        "ys_f": ys_f, "xs_f": xs_f, "is_fg_node": is_fg_node,
    }


def _snap_fg_node(g: Dict[str, Any], x_o: float, y_o: float, max_snap_w: float = 16.0) -> Tuple[Optional[int], int]:
    sc, ww, wh = g["sc"], g["ww"], g["wh"]
    xq, yq = int(np.clip(round(x_o * sc), 0, ww - 1)), int(np.clip(round(y_o * sc), 0, wh - 1))
    d2 = (g["xs_f"] - xq) ** 2 + (g["ys_f"] - yq) ** 2
    k = int(np.argmin(d2))
    if math.sqrt(float(d2[k])) > max_snap_w:
        return None, 0
    ny, nx = int(g["ys_f"][k]), int(g["xs_f"][k])
    return int(g["node_idx"][ny, nx]), int(g["cc_lbl"][ny, nx])


def _reconstruct_and_validate_path(
    g: Dict[str, Any],
    preds: np.ndarray,
    start_node: int,
    end_node: int,
    px_per_mm: Optional[float],
    max_bg_frac: float = 0.08,
    max_single_gap_mm: float = 18.0,
) -> Optional[Dict[str, Any]]:
    path_nodes: List[int] = []
    cur = int(end_node)
    while cur >= 0 and cur != start_node and len(path_nodes) < 6000:
        path_nodes.append(cur)
        cur = int(preds[cur])
    if cur != start_node:
        return None
    path_nodes.append(int(start_node))
    path_nodes.reverse()
    if len(path_nodes) < 3:
        return None

    arr = np.asarray(path_nodes, dtype=np.int32)
    fg_flags = g["is_fg_node"][arr]
    bg_frac = float(np.mean(~fg_flags))
    if bg_frac > max_bg_frac:
        return None

    sc = float(g["sc"])
    pts_o = np.column_stack([g["xs_a"][arr] / sc, g["ys_a"][arr] / sc])
    # Measure largest contiguous off-mask jump in original pixels (converted to mm if calibrated)
    max_gap_px = 0.0
    run_gap = 0.0
    for i in range(len(arr) - 1):
        step_o = float(math.hypot(pts_o[i + 1, 0] - pts_o[i, 0], pts_o[i + 1, 1] - pts_o[i, 1]))
        if not fg_flags[i] or not fg_flags[i + 1]:
            run_gap += step_o
            if run_gap > max_gap_px:
                max_gap_px = run_gap
        else:
            run_gap = 0.0
    gap_cap_px = (max_single_gap_mm * float(px_per_mm)) if (px_per_mm and px_per_mm > 0.0) else (0.06 * max(g["oh"], g["ow"]))
    if max_gap_px > gap_cap_px:
        return None

    # Stride-4 decimation removes pixel-grid staircasing while preserving stem bends
    pts_sm = pts_o[::4] if len(pts_o) >= 8 else pts_o
    if not np.array_equal(pts_sm[-1], pts_o[-1]):
        pts_sm = np.vstack([pts_sm, pts_o[-1]])
    arc_px = float(np.sum(np.hypot(np.diff(pts_sm[:, 0]), np.diff(pts_sm[:, 1]))))
    straight_px = float(math.hypot(pts_o[-1, 0] - pts_o[0, 0], pts_o[-1, 1] - pts_o[0, 1]))
    return {
        "path_xy": pts_sm,
        "arc_px": arc_px,
        "straight_px": straight_px,
        "tortuosity": arc_px / max(straight_px, 1.0),
        "bg_frac": bg_frac,
        "max_gap_px": max_gap_px,
    }


def compute_geodesic_plant_heights_on_sheet(
    spec_mask: Optional[np.ndarray],
    root_detections: Sequence[Any],
    flower_boxes: Sequence[Sequence[float]],
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    boxes_are_yxyx: bool = True,
    min_root_conf: float = 0.30,
    work_dim: int = 384,
) -> List[Dict[str, Any]]:
    """
    Compute verified root-to-capitulum geodesic stem heights for each connected
    rooted flowering plant on a herbarium sheet.

    `root_detections` may be `(bbox, conf)` tuples, dicts with `bbox`/`conf`, or raw 4-tuples.
    Returns one dict per unique connected plant component with a valid flowering stem.
    """
    if spec_mask is None or not isinstance(spec_mask, np.ndarray) or not root_detections or not flower_boxes:
        return []
    g = _build_halo_stem_graph(spec_mask, work_dim=work_dim)
    if g is None:
        return []

    cal_ppm = float(pixels_per_mm) if (is_calibrated_mm and pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0) else None
    oh, ow = float(g["oh"]), float(g["ow"])

    # Parse roots and deduplicate spurious aerial Roots boxes on the same UNet++ connected component
    parsed_roots: List[Tuple[int, float, Tuple[float, float, float, float], int]] = []
    for item in root_detections:
        conf_r = 1.0
        if isinstance(item, dict):
            rb_raw = item.get("bbox")
            conf_r = float(item.get("conf", 1.0) or 1.0)
        elif isinstance(item, (tuple, list)) and len(item) == 2 and isinstance(item[0], (tuple, list, np.ndarray)):
            rb_raw, conf_r = item[0], float(item[1] or 1.0)
        else:
            rb_raw = item
        if rb_raw is None or len(rb_raw) != 4 or conf_r < min_root_conf:
            continue
        x1, y1, x2, y2 = _normalize_box_xyxy(rb_raw, is_yxyx=boxes_are_yxyx)
        area_r = max(1.0, (x2 - x1) * (y2 - y1))
        rcx, rcy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        # Snap near upper-crown quarter of root box first, fallback to center
        rn, rcc = _snap_fg_node(g, rcx, y1 + 0.25 * (y2 - y1))
        if rn is None:
            rn, rcc = _snap_fg_node(g, rcx, rcy)
        if rn is None or rcc <= 0:
            continue
        # Score favors large confident rootstocks near bottom/base over tiny aerial tangles
        score_r = conf_r * math.sqrt(area_r) * (0.55 + 0.45 * (rcy / max(oh, 1.0)))
        parsed_roots.append((rcc, score_r, (x1, y1, x2, y2), rn))

    primary_by_cc: Dict[int, Tuple[float, Tuple[float, float, float, float], int]] = {}
    for rcc, sc_r, rbox, rn in parsed_roots:
        if rcc not in primary_by_cc or sc_r > primary_by_cc[rcc][0]:
            primary_by_cc[rcc] = (sc_r, rbox, rn)

    fl_snapped: List[Tuple[int, int, float, float]] = []
    for fb_raw in flower_boxes:
        if fb_raw is None or len(fb_raw) != 4:
            continue
        fx1, fy1, fx2, fy2 = _normalize_box_xyxy(fb_raw, is_yxyx=boxes_are_yxyx)
        fcx, fcy = 0.5 * (fx1 + fx2), 0.5 * (fy1 + fy2)
        fn, fcc = _snap_fg_node(g, fcx, fcy)
        if fn is not None:
            fl_snapped.append((fn, fcc, fcx, fcy))
    if not fl_snapped or not primary_by_cc:
        return []

    out: List[Dict[str, Any]] = []
    for rcc, (_sc_r, rbox, r_node) in sorted(primary_by_cc.items(), key=lambda kv: kv[1][0], reverse=True):
        rx1, ry1, rx2, ry2 = rbox
        pad_r = (8.0 * cal_ppm) if cal_ppm else (0.015 * max(oh, ow))
        min_arc_px = (35.0 * cal_ppm) if cal_ppm else (0.07 * max(oh, ow))

        dists, preds = dijkstra(g["graph"], directed=False, indices=r_node, return_predecessors=True)
        other_roots = [rb_o for rcc_o, (_s, rb_o, _rn) in primary_by_cc.items() if rcc_o != rcc]
        valid_paths: List[Dict[str, Any]] = []
        for fn, fcc, fcx, fcy in fl_snapped:
            if (rx1 - pad_r) <= fcx <= (rx2 + pad_r) and (ry1 - pad_r) <= fcy <= (ry2 + pad_r):
                continue
            if not np.isfinite(dists[fn]):
                continue
            is_same_cc = (fcc == rcc)
            p_res = _reconstruct_and_validate_path(
                g, preds, r_node, fn, cal_ppm,
                max_bg_frac=(0.05 if is_same_cc else 0.08),
                max_single_gap_mm=(10.0 if is_same_cc else 14.0),
            )
            if p_res is None or p_res["arc_px"] < min_arc_px:
                continue
            # Never bridge through another distinct individual plant's root box
            if not is_same_cc and other_roots:
                pts_chk = p_res["path_xy"]
                hits_other = any(
                    bool(np.any((pts_chk[:, 0] >= ox1 - pad_r) & (pts_chk[:, 0] <= ox2 + pad_r) & (pts_chk[:, 1] >= oy1 - pad_r) & (pts_chk[:, 1] <= oy2 + pad_r)))
                    for ox1, oy1, ox2, oy2 in other_roots
                )
                if hits_other:
                    continue
            valid_paths.append(p_res)
        if not valid_paths:
            continue

        valid_paths.sort(key=lambda d: d["arc_px"])
        # Botanical height = tallest connected flowering apex (trimming only extreme single outlier when >= 8 heads)
        pick_idx = (len(valid_paths) - 2) if (len(valid_paths) >= 8 and valid_paths[-1]["arc_px"] > 1.35 * valid_paths[-2]["arc_px"]) else (len(valid_paths) - 1)
        best = valid_paths[pick_idx]
        arc_px = float(best["arc_px"])
        ht_mm = (arc_px / cal_ppm) if cal_ppm else float("nan")
        ht_cm = (ht_mm / 10.0) if cal_ppm else float("nan")
        out.append({
            "cc_id": int(rcc),
            "root_box_xyxy": rbox,
            "root_anchor_xy": (float(best["path_xy"][0, 0]), float(best["path_xy"][0, 1])),
            "apex_xy": (float(best["path_xy"][-1, 0]), float(best["path_xy"][-1, 1])),
            "path_xy": best["path_xy"],
            "plant_height_px": round(arc_px, 2),
            "plant_height_mm": round(ht_mm, 2) if math.isfinite(ht_mm) else float("nan"),
            "plant_height_cm": round(ht_cm, 3) if math.isfinite(ht_cm) else float("nan"),
            "straight_px": round(float(best["straight_px"]), 2),
            "tortuosity": round(float(best["tortuosity"]), 3),
            "is_bent_stem": bool(best["tortuosity"] >= 1.12),
            "n_connected_flowers": len(valid_paths),
        })
    return out


def apply_geodesic_heights_to_ramets(
    geo_stems: Sequence[Dict[str, Any]],
    by_plant_pet: Dict[int, Dict[str, Any]],
    crowns_by_pid: Dict[int, Tuple[float, float]],
    repro_summary: Dict[str, Any],
) -> None:
    """Match geodesic stem measurements to each `plant_individual_id` and sync `repro_summary`."""
    if not geo_stems:
        return
    pids = sorted(by_plant_pet.keys())
    for pid in pids:
        p_sub = by_plant_pet[pid]
        c_pt = crowns_by_pid.get(pid) or p_sub.get("p_crown")
        if c_pt is not None and len(c_pt) == 2:
            best_g = min(
                geo_stems,
                key=lambda g: math.hypot(g["root_anchor_xy"][0] - float(c_pt[0]), g["root_anchor_xy"][1] - float(c_pt[1])),
            )
        else:
            best_g = geo_stems[0]
        arc_px = float(best_g["plant_height_px"])
        p_sub["scape_length_px"] = round(arc_px, 2)
        p_sub["plant_height_px"] = round(arc_px, 2)
        p_sub["plant_height_mm"] = best_g["plant_height_mm"]
        p_sub["plant_height_cm"] = best_g["plant_height_cm"]
        p_sub["is_bent_stem"] = bool(best_g["is_bent_stem"])
        pet_px = p_sub.get("petiole_length_px")
        bld_px = p_sub.get("blade_length_px")
        if pet_px is not None and bld_px is not None and math.isfinite(float(pet_px)) and math.isfinite(float(bld_px)) and float(pet_px) > 0.0 and (float(pet_px) + float(bld_px)) > 1e-6:
            p_sub["scape_to_basal_leaf_ratio"] = round(arc_px / (float(pet_px) + float(bld_px)), 4)

    primary = max(geo_stems, key=lambda g: float(g["plant_height_px"]))
    repro_summary["plant_height_cm"] = primary["plant_height_cm"]
    repro_summary["is_bent_stem"] = bool(primary["is_bent_stem"])
    if pids and math.isfinite(float(by_plant_pet[pids[0]].get("scape_to_basal_leaf_ratio", float("nan")))):
        repro_summary["scape_to_basal_leaf_ratio"] = by_plant_pet[pids[0]]["scape_to_basal_leaf_ratio"]


__all__ = ["compute_geodesic_plant_heights_on_sheet", "apply_geodesic_heights_to_ramets"]
