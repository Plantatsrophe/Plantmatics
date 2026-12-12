#!/usr/bin/env python3
"""
Step 02 Stem Polyline Field Decoder (`step02_stem_field_decoder.py`).

Pure NumPy/OpenCV/SciPy decoder for the 7-channel `PackeraStemFieldNet` v1
output tensor (`stem_centerline`, `base_intact`, `base_cut`, `apical_meristem`,
`is_intact_ribbon`, `tangent_x`, `tangent_y`):
  - Bilinear sharp centerline downsampling (zero dilation corner-cutting).
  - Full-grid 8-connected directed tangent-aligned Dijkstra with contiguous
    off-stem gap guard to bridge paper mounting straps without jumping across
    unrelated neighboring plants.
  - Orthogonal projection onto piecewise stem polylines for bent-stem cauline
    leaf zoning (`s_norm in [0, 1]`).
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Mapping, Optional, Tuple

import cv2
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def _find_peaks(
    hm: np.ndarray,
    thresh: float,
    nms_size: int = 7,
    max_peaks: int = 32,
) -> List[Tuple[float, float, float]]:
    """Extract subpixel 3x3 center-of-mass local maxima above `thresh`."""
    loc_max = (hm == maximum_filter(hm, size=nms_size)) & (hm >= thresh)
    ys, xs = np.where(loc_max)
    if ys.size == 0:
        return []
    scores = hm[ys, xs]
    order = np.argsort(-scores)[:max_peaks]
    h, w = hm.shape
    out: List[Tuple[float, float, float]] = []
    for idx in order:
        y, x, sc = int(ys[idx]), int(xs[idx]), float(scores[idx])
        y0, y1, x0, x1 = max(0, y - 1), min(h, y + 2), max(0, x - 1), min(w, x + 2)
        patch = hm[y0:y1, x0:x1]
        sp = float(patch.sum())
        if sp > 1e-6:
            yy, xx = np.mgrid[y0:y1, x0:x1]
            cx, cy = float((xx * patch).sum() / sp), float((yy * patch).sum() / sp)
        else:
            cx, cy = float(x), float(y)
        out.append((cx, cy, sc))
    return out


def decode_stem_field_logits(
    pred_7ch: np.ndarray,
    lb_meta: Mapping[str, float],
    *,
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    base_thresh: float = 0.20,
    apex_thresh: float = 0.22,
    stem_thresh: float = 0.12,
    trace_stride: int = 2,
) -> List[Dict[str, Any]]:
    """Decode 7-channel stem field logits into sheet-pixel `BASE -> apical meristem` polylines."""
    sig = lambda z: 1.0 / (1.0 + np.exp(-np.clip(z, -20.0, 20.0)))
    stem_p, bi_p, bc_p, apex_p, intact_p = (
        sig(pred_7ch[0]), sig(pred_7ch[1]), sig(pred_7ch[2]), sig(pred_7ch[3]), sig(pred_7ch[4]),
    )
    tx_r, ty_r = pred_7ch[5], pred_7ch[6]
    tnorm = np.hypot(tx_r, ty_r)
    tx_u = np.where(tnorm > 1e-4, tx_r / np.maximum(tnorm, 1e-4), 0.0)
    ty_u = np.where(tnorm > 1e-4, ty_r / np.maximum(tnorm, 1e-4), 0.0)

    oh, ow = stem_p.shape
    bases_raw = _find_peaks(np.clip(bi_p + bc_p, 0.0, 1.0), thresh=base_thresh, nms_size=7, max_peaks=28)
    apexes = _find_peaks(apex_p, thresh=apex_thresh, nms_size=7, max_peaks=32)
    if not bases_raw or not apexes:
        return []

    gh, gw = oh // trace_stride, ow // trace_stride
    sp_g = cv2.resize(stem_p, (gw, gh), interpolation=cv2.INTER_LINEAR)
    tx_g = cv2.resize(tx_u, (gw, gh), interpolation=cv2.INTER_AREA)
    ty_g = cv2.resize(ty_u, (gw, gh), interpolation=cv2.INTER_AREA)
    int_g = cv2.resize(intact_p, (gw, gh), interpolation=cv2.INTER_AREA)

    n_nodes = gh * gw
    node_idx = np.arange(n_nodes, dtype=np.int32).reshape(gh, gw)
    ys_a = np.arange(n_nodes, dtype=np.int32) // gw
    xs_a = np.arange(n_nodes, dtype=np.int32) % gw
    rows_g, cols_g, vals_g = [], [], []
    dirs8 = (
        (0, 1, 1.0, 1.0, 0.0), (0, -1, 1.0, -1.0, 0.0),
        (1, 0, 1.0, 0.0, 1.0), (-1, 0, 1.0, 0.0, -1.0),
        (1, 1, 1.4142, 0.7071, 0.7071), (1, -1, 1.4142, -0.7071, 0.7071),
        (-1, 1, 1.4142, 0.7071, -0.7071), (-1, -1, 1.4142, -0.7071, -0.7071),
    )
    for dy, dx, step, ux, uy in dirs8:
        y0, y1, x0, x1 = max(0, -dy), min(gh, gh - dy), max(0, -dx), min(gw, gw - dx)
        u = node_idx[y0:y1, x0:x1].ravel()
        v = node_idx[y0 + dy : y1 + dy, x0 + dx : x1 + dx].ravel()
        pv = sp_g[y0 + dy : y1 + dy, x0 + dx : x1 + dx].ravel()
        dot = tx_g[y0:y1, x0:x1].ravel() * ux + ty_g[y0:y1, x0:x1].ravel() * uy
        w_e = step * (1.0 + 42.0 * ((1.0 - pv) ** 2) + 5.0 * np.maximum(0.0, 1.0 - dot) * np.clip(pv * 2.5, 0.0, 1.0))
        rows_g.append(u); cols_g.append(v); vals_g.append(w_e.astype(np.float32))

    graph = csr_matrix((np.concatenate(vals_g), (np.concatenate(rows_g), np.concatenate(cols_g))), shape=(n_nodes, n_nodes))
    b_nodes = [int(node_idx[int(np.clip(round(b[1] / trace_stride), 0, gh - 1)), int(np.clip(round(b[0] / trace_stride), 0, gw - 1))]) for b in bases_raw]
    a_nodes = [int(node_idx[int(np.clip(round(a[1] / trace_stride), 0, gh - 1)), int(np.clip(round(a[0] / trace_stride), 0, gw - 1))]) for a in apexes]
    dists_m, preds_m = dijkstra(graph, directed=True, indices=b_nodes, return_predecessors=True)
    max_gap_g = max(10.0, 0.14 * math.hypot(gw, gh))

    cal_ppm = float(pixels_per_mm) if (is_calibrated_mm and pixels_per_mm and math.isfinite(float(pixels_per_mm)) and float(pixels_per_mm) > 0.0) else None
    sh_o, sw_o = float(lb_meta["oh"]), float(lb_meta["ow"])
    decoded: List[Dict[str, Any]] = []
    for ai, (ax, ay, a_sc) in enumerate(apexes):
        an = a_nodes[ai]
        best_bi, best_sc, best_path = -1, float("inf"), None
        for bi, (bx, by, b_sc) in enumerate(bases_raw):
            bn = b_nodes[bi]
            if bn == an or not math.isfinite(float(dists_m[bi, an])):
                continue
            path_n, cur = [], an
            while cur >= 0 and cur != bn and len(path_n) < 2000:
                path_n.append(cur)
                cur = int(preds_m[bi, cur])
            if cur != bn or len(path_n) < 2:
                continue
            path_n.append(bn)
            path_n.reverse()
            arr_n = np.asarray(path_n, dtype=np.int32)
            p_vals = sp_g[ys_a[arr_n], xs_a[arr_n]]
            if float(np.mean(p_vals)) < 0.20 or float(np.mean(p_vals < stem_thresh)) > 0.35:
                continue
            max_run = cur_run = 0
            for low in (p_vals < stem_thresh):
                cur_run = (cur_run + 1) if low else 0
                if cur_run > max_run:
                    max_run = cur_run
            if float(max_run) > max_gap_g:
                continue
            nc = float(dists_m[bi, an]) / max(float(len(path_n)), 1.0)
            if nc < best_sc:
                best_sc, best_bi, best_path = nc, bi, arr_n
        if best_bi < 0 or best_path is None:
            continue
        bx, by, b_sc = bases_raw[best_bi]
        px_lb = np.column_stack([
            (xs_a[best_path] * trace_stride + 0.5 * trace_stride) / float(ow - 1),
            (ys_a[best_path] * trace_stride + 0.5 * trace_stride) / float(oh - 1),
        ])
        px_lb[0], px_lb[-1] = [bx / float(ow - 1), by / float(oh - 1)], [ax / float(ow - 1), ay / float(oh - 1)]
        pts_cv = (px_lb * 1000.0).astype(np.float32).reshape(-1, 1, 2)
        approx = cv2.approxPolyDP(pts_cv, epsilon=11.0, closed=False).reshape(-1, 2) / 1000.0
        if len(approx) < 2:
            approx = np.vstack([px_lb[0], px_lb[-1]])
        approx[0], approx[-1] = px_lb[0], px_lb[-1]
        if len(approx) > 6:
            approx = approx[np.linspace(0, len(approx) - 1, 6).round().astype(int)]

        xn = np.clip((approx[:, 0] * lb_meta["in_w"] - lb_meta["pad_x"]) / max(lb_meta["nw"], 1.0), 0.0, 1.0)
        yn = np.clip((approx[:, 1] * lb_meta["in_h"] - lb_meta["pad_y"]) / max(lb_meta["nh"], 1.0), 0.0, 1.0)
        if math.hypot(float(xn[-1] - xn[0]), float(yn[-1] - yn[0])) < 0.015:
            continue
        pts_s = np.column_stack([xn * sw_o, yn * sh_o])
        chord_px = float(math.hypot(pts_s[-1, 0] - pts_s[0, 0], pts_s[-1, 1] - pts_s[0, 1]))
        arc_px = float(np.sum(np.hypot(np.diff(pts_s[:, 0]), np.diff(pts_s[:, 1]))))
        tort = arc_px / max(chord_px, 1.0)
        ht_mm = (arc_px / cal_ppm) if cal_ppm else float("nan")
        ht_cm = (ht_mm / 10.0) if cal_ppm else float("nan")
        ix, iy = int(np.clip(round(bx), 0, ow - 1)), int(np.clip(round(by), 0, oh - 1))
        pi_v = float(bi_p[max(0, iy - 2) : min(oh, iy + 3), max(0, ix - 2) : min(ow, ix + 3)].max())
        pc_v = float(bc_p[max(0, iy - 2) : min(oh, iy + 3), max(0, ix - 2) : min(ow, ix + 3)].max())
        intact_p1 = 0.65 * (pi_v / max(pi_v + pc_v, 1e-6)) + 0.35 * float(np.mean(int_g[ys_a[best_path], xs_a[best_path]]))
        decoded.append({
            "path_xy": pts_s, "base_xy": (float(pts_s[0, 0]), float(pts_s[0, 1])), "apex_xy": (float(pts_s[-1, 0]), float(pts_s[-1, 1])),
            "base_norm": (float(xn[0]), float(yn[0])), "apex_norm": (float(xn[-1]), float(yn[-1])),
            "plant_height_px": round(arc_px, 2), "plant_height_mm": round(ht_mm, 2) if math.isfinite(ht_mm) else float("nan"),
            "plant_height_cm": round(ht_cm, 3) if math.isfinite(ht_cm) else float("nan"), "straight_px": round(chord_px, 2),
            "tortuosity": round(tort, 3), "is_bent_stem": bool(tort >= 1.12), "is_cut_stem": bool(intact_p1 < 0.50),
            "cut_prob": round(1.0 - intact_p1, 4), "conf": round(float(math.sqrt(max(b_sc, 1e-4) * max(a_sc, 1e-4))), 3),
        })

    decoded.sort(key=lambda d: -float(d["conf"]))
    kept: List[Dict[str, Any]] = []
    for d in decoded:
        if any(math.hypot(d["base_norm"][0] - q["base_norm"][0], d["base_norm"][1] - q["base_norm"][1]) < 0.025
               and math.hypot(d["apex_norm"][0] - q["apex_norm"][0], d["apex_norm"][1] - q["apex_norm"][1]) < 0.025 for q in kept):
            continue
        kept.append(d)
    kept.sort(key=lambda d: (d["base_norm"][0], d["base_norm"][1]))
    return kept


def project_point_onto_polyline(pt_xy: Tuple[float, float], path_xy: np.ndarray) -> Tuple[float, float]:
    """Project `pt_xy` orthogonally onto piecewise polyline `path_xy`, returning `(s_norm in [0,1], perp_dist_px)`."""
    if path_xy is None or len(path_xy) < 2:
        return 0.0, float("inf")
    segs = np.diff(path_xy, axis=0)
    lens = np.hypot(segs[:, 0], segs[:, 1])
    tot = float(np.sum(lens))
    if tot < 1e-6:
        return 0.0, float(math.hypot(pt_xy[0] - path_xy[0, 0], pt_xy[1] - path_xy[0, 1]))
    cum, best_d, best_s = 0.0, float("inf"), 0.0
    px, py = float(pt_xy[0]), float(pt_xy[1])
    for i in range(len(lens)):
        l_i = float(lens[i])
        if l_i < 1e-6:
            continue
        x0, y0 = float(path_xy[i, 0]), float(path_xy[i, 1])
        dx, dy = float(segs[i, 0]), float(segs[i, 1])
        t = max(0.0, min(1.0, ((px - x0) * dx + (py - y0) * dy) / (l_i * l_i)))
        d = math.hypot(px - (x0 + t * dx), py - (y0 + t * dy))
        if d < best_d:
            best_d, best_s = d, (cum + t * l_i) / tot
        cum += l_i
    return float(np.clip(best_s, 0.0, 1.0)), float(best_d)


__all__ = ["decode_stem_field_logits", "project_point_onto_polyline"]
