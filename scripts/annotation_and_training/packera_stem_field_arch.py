#!/usr/bin/env python3
"""
`PackeraStemFieldNet` v1 — 7-Channel Dense Stem-Centerline + Dual-Base
(`base_intact` vs `base_cut`) + Apical-Meristem Heatmap + Directed Tangent Field
UNet (`resnet34`, `resnet50`, or `convnext_small` backbone).

Outputs `(B, 7, H/2, W/2)` (e.g., `480 x 320` for `960 x 640` input, ~0.85 mm/px):
  ch0: stem_centerline logit  (Gaussian ribbon along every stem axis)
  ch1: base_intact logit      (Gaussian peak at intact BASE / root collar)
  ch2: base_cut logit         (Gaussian peak at cut/snipped stem BASE)
  ch3: apex logit             (Gaussian peak at APEX / apical meristem)
  ch4: is_intact_ribbon logit (1 = stem_intact, 0 = stem_cut on stem pixels)
  ch5, ch6: tangent (tx, ty)  (unit vector pointing BASE -> APEX along stem)
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
import torch
import torch.nn as nn
import torch.nn.functional as F
from torchvision.models import (
    ConvNeXt_Small_Weights,
    ResNet34_Weights,
    ResNet50_Weights,
    convnext_small,
    resnet34,
    resnet50,
)

from scripts.annotation_and_training.stage_packera_stem_pose_pool import (
    N_SPINE_KPTS,
    polyline_metrics_cm,
    resample_polyline_uniform,
)


class _UpBlock(nn.Module):
    def __init__(self, in_ch: int, skip_ch: int, out_ch: int) -> None:
        super().__init__()
        self.conv = nn.Sequential(
            nn.Conv2d(in_ch + skip_ch, out_ch, kernel_size=3, padding=1, bias=False),
            nn.BatchNorm2d(out_ch),
            nn.SiLU(inplace=True),
            nn.Conv2d(out_ch, out_ch, kernel_size=3, padding=1, bias=False),
            nn.BatchNorm2d(out_ch),
            nn.SiLU(inplace=True),
        )

    def forward(self, x: torch.Tensor, skip: torch.Tensor) -> torch.Tensor:
        x = F.interpolate(x, size=skip.shape[-2:], mode="bilinear", align_corners=False)
        return self.conv(torch.cat([x, skip], dim=1))


class PackeraStemFieldNet(nn.Module):
    """Multi-backbone UNet (`resnet34`, `resnet50`, `convnext_small`) -> 7 stem-field channels at H/2 x W/2."""

    def __init__(self, backbone: str = "convnext_small", pretrained: bool = True) -> None:
        super().__init__()
        self.backbone_name = str(backbone).strip().lower()
        if self.backbone_name == "convnext_small":
            cn = convnext_small(weights=ConvNeXt_Small_Weights.DEFAULT if pretrained else None)
            self.hi_stem = nn.Sequential(
                nn.Conv2d(3, 32, kernel_size=3, stride=2, padding=1, bias=False),
                nn.BatchNorm2d(32),
                nn.SiLU(inplace=True),
                nn.Conv2d(32, 48, kernel_size=3, padding=1, bias=False),
                nn.BatchNorm2d(48),
                nn.SiLU(inplace=True),
            )
            self.s1_enc = nn.Sequential(cn.features[0], cn.features[1])  # /4, 96
            self.s2_enc = nn.Sequential(cn.features[2], cn.features[3])  # /8, 192
            self.s3_enc = nn.Sequential(cn.features[4], cn.features[5])  # /16, 384
            self.s4_enc = nn.Sequential(cn.features[6], cn.features[7])  # /32, 768
            self.up3 = _UpBlock(768, 384, 256)
            self.up2 = _UpBlock(256, 192, 160)
            self.up1 = _UpBlock(160, 96, 96)
            self.up0 = _UpBlock(96, 48, 64)
        elif self.backbone_name in ("resnet50", "resnet34"):
            if self.backbone_name == "resnet50":
                enc = resnet50(weights=ResNet50_Weights.DEFAULT if pretrained else None)
                c1, c2, c3, c4 = 256, 512, 1024, 2048
            else:
                enc = resnet34(weights=ResNet34_Weights.DEFAULT if pretrained else None)
                c1, c2, c3, c4 = 64, 128, 256, 512
            self.stem = nn.Sequential(enc.conv1, enc.bn1, enc.relu)  # /2, 64
            self.pool = enc.maxpool
            self.layer1, self.layer2, self.layer3, self.layer4 = enc.layer1, enc.layer2, enc.layer3, enc.layer4
            self.up3 = _UpBlock(c4, c3, 256)
            self.up2 = _UpBlock(256, c2, 160)
            self.up1 = _UpBlock(160, c1, 96)
            self.up0 = _UpBlock(96, 64, 64)
        else:
            raise ValueError(f"Unsupported backbone: {backbone}")

        self.head = nn.Sequential(
            nn.Conv2d(64, 64, kernel_size=3, padding=1, bias=False),
            nn.BatchNorm2d(64),
            nn.SiLU(inplace=True),
            nn.Conv2d(64, 7, kernel_size=1),
        )
        nn.init.constant_(self.head[-1].bias[0], -2.5)
        nn.init.constant_(self.head[-1].bias[1], -3.5)
        nn.init.constant_(self.head[-1].bias[2], -4.0)
        nn.init.constant_(self.head[-1].bias[3], -3.5)
        nn.init.constant_(self.head[-1].bias[4], 0.5)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        if self.backbone_name == "convnext_small":
            s0 = self.hi_stem(x)
            s1 = self.s1_enc(x)
            s2 = self.s2_enc(s1)
            s3 = self.s3_enc(s2)
            s4 = self.s4_enc(s3)
        else:
            s0 = self.stem(x)
            s1 = self.layer1(self.pool(s0))
            s2 = self.layer2(s1)
            s3 = self.layer3(s2)
            s4 = self.layer4(s3)
        d3 = self.up3(s4, s3)
        d2 = self.up2(d3, s2)
        d1 = self.up1(d2, s1)
        d0 = self.up0(d1, s0)
        return self.head(d0)


def letterbox_rgb_and_polylines(
    bgr: np.ndarray,
    stems: Sequence[Dict[str, Any]],
    in_h: int = 960,
    in_w: int = 640,
) -> Tuple[np.ndarray, List[Dict[str, Any]], Dict[str, float]]:
    """Resize herbarium sheet aspect-preserving into `(in_h, in_w)` and transform normalized polylines."""
    oh, ow = bgr.shape[:2]
    sc = min(float(in_w) / float(ow), float(in_h) / float(oh))
    nw, nh = max(1, int(round(ow * sc))), max(1, int(round(oh * sc)))
    resized = cv2.resize(bgr, (nw, nh), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    pad_x, pad_y = (in_w - nw) // 2, (in_h - nh) // 2
    canvas = np.full((in_h, in_w, 3), 235, dtype=np.uint8)
    canvas[pad_y : pad_y + nh, pad_x : pad_x + nw] = resized
    rgb = cv2.cvtColor(canvas, cv2.COLOR_BGR2RGB)

    xf_stems: List[Dict[str, Any]] = []
    for st in stems:
        pts_new = [[(float(xn) * nw + pad_x) / float(in_w), (float(yn) * nh + pad_y) / float(in_h)] for xn, yn in st["pts"]]
        xf_stems.append({"cls": int(st["cls"]), "pts": pts_new})
    meta = {
        "oh": float(oh), "ow": float(ow), "nw": float(nw), "nh": float(nh),
        "pad_x": float(pad_x), "pad_y": float(pad_y), "in_w": float(in_w), "in_h": float(in_h),
    }
    return rgb, xf_stems, meta


def unletterbox_pts(pts_lb: Sequence[Sequence[float]], meta: Dict[str, float]) -> List[List[float]]:
    out: List[List[float]] = []
    for lx, ly in pts_lb:
        nx = (float(lx) * meta["in_w"] - meta["pad_x"]) / max(meta["nw"], 1.0)
        ny = (float(ly) * meta["in_h"] - meta["pad_y"]) / max(meta["nh"], 1.0)
        out.append([round(float(np.clip(nx, 0.0, 1.0)), 6), round(float(np.clip(ny, 0.0, 1.0)), 6)])
    return out


def _draw_gaussian_peak(hm: np.ndarray, cx: float, cy: float, sigma: float) -> None:
    h, w = hm.shape
    rad = int(math.ceil(3.0 * sigma))
    x0, x1 = max(0, int(round(cx)) - rad), min(w, int(round(cx)) + rad + 1)
    y0, y1 = max(0, int(round(cy)) - rad), min(h, int(round(cy)) + rad + 1)
    if x1 <= x0 or y1 <= y0:
        return
    yy, xx = np.mgrid[y0:y1, x0:x1]
    g = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2.0 * sigma * sigma)).astype(np.float32)
    hm[y0:y1, x0:x1] = np.maximum(hm[y0:y1, x0:x1], g)


def render_stem_field_targets(
    stems_lb: Sequence[Dict[str, Any]],
    out_h: int = 480,
    out_w: int = 320,
    ribbon_sigma: float = 3.6,
    peak_sigma: float = 5.4,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build 7-channel dense supervision target `(7, out_h, out_w)` + `(1, out_h, out_w)` stem mask."""
    tgt = np.zeros((7, out_h, out_w), dtype=np.float32)
    line_bin = np.zeros((out_h, out_w), dtype=np.uint8)
    tx_sum = np.zeros((out_h, out_w), dtype=np.float32)
    ty_sum = np.zeros((out_h, out_w), dtype=np.float32)
    intact_sum = np.zeros((out_h, out_w), dtype=np.float32)
    cnt_px = np.zeros((out_h, out_w), dtype=np.float32)
    rad_px = max(2, int(round(ribbon_sigma * 1.4)))

    for st in stems_lb:
        pts = st.get("pts") or []
        if len(pts) < 2:
            continue
        is_intact = int(st["cls"]) == 0
        px = np.asarray([[p[0] * (out_w - 1), p[1] * (out_h - 1)] for p in pts], dtype=np.float32)
        _draw_gaussian_peak(tgt[1 if is_intact else 2], float(px[0, 0]), float(px[0, 1]), peak_sigma)
        _draw_gaussian_peak(tgt[3], float(px[-1, 0]), float(px[-1, 1]), peak_sigma)

        for i in range(len(px) - 1):
            p0, p1 = px[i], px[i + 1]
            dx, dy = float(p1[0] - p0[0]), float(p1[1] - p0[1])
            seg_len = math.hypot(dx, dy)
            if seg_len < 1e-3:
                continue
            ux, uy = dx / seg_len, dy / seg_len
            seg_mask = np.zeros((out_h, out_w), dtype=np.uint8)
            cv2.line(seg_mask, (int(round(p0[0])), int(round(p0[1]))), (int(round(p1[0])), int(round(p1[1]))), 1, thickness=max(1, rad_px * 2 - 1), lineType=cv2.LINE_AA)
            cv2.line(line_bin, (int(round(p0[0])), int(round(p0[1]))), (int(round(p1[0])), int(round(p1[1]))), 1, thickness=1, lineType=cv2.LINE_AA)
            mb = seg_mask > 0
            tx_sum[mb] += ux
            ty_sum[mb] += uy
            intact_sum[mb] += 1.0 if is_intact else 0.0
            cnt_px[mb] += 1.0

    if np.any(line_bin > 0):
        dist = cv2.distanceTransform((1 - line_bin).astype(np.uint8), cv2.DIST_L2, 3)
        tgt[0] = np.exp(-(dist * dist) / (2.0 * ribbon_sigma * ribbon_sigma)).astype(np.float32)
    m_pos = cnt_px > 0
    if np.any(m_pos):
        tgt[4, m_pos] = intact_sum[m_pos] / cnt_px[m_pos]
        nx, ny = tx_sum[m_pos] / cnt_px[m_pos], ty_sum[m_pos] / cnt_px[m_pos]
        nrm = np.hypot(nx, ny)
        ok_n = nrm > 1e-4
        tgt[5, m_pos] = np.where(ok_n, nx / np.maximum(nrm, 1e-4), 0.0)
        tgt[6, m_pos] = np.where(ok_n, ny / np.maximum(nrm, 1e-4), 0.0)
    return tgt, m_pos.astype(np.float32)[None, :, :]


def _find_peaks(hm: np.ndarray, thresh: float = 0.25, nms_size: int = 9, max_peaks: int = 28) -> List[Tuple[float, float, float]]:
    loc_max = (hm == maximum_filter(hm, size=nms_size)) & (hm >= thresh)
    ys, xs = np.where(loc_max)
    if ys.size == 0:
        return []
    scores = hm[ys, xs]
    order = np.argsort(-scores)[:max_peaks]
    peaks: List[Tuple[float, float, float]] = []
    h, w = hm.shape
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
        peaks.append((cx, cy, sc))
    return peaks


def trace_stems_from_field(
    pred_7ch: np.ndarray,
    lb_meta: Dict[str, float],
    sheet_w_cm: Optional[float] = None,
    sheet_h_cm: Optional[float] = None,
    *,
    base_thresh: float = 0.28,
    apex_thresh: float = 0.28,
    cut_boost: float = 1.0,
    intact_thresh: float = 0.50,
    stem_thresh: float = 0.12,
    trace_stride: int = 2,
    simplify_eps: float = 0.011,
) -> List[Dict[str, Any]]:
    """Decode 7-channel stem field into separated, directed `BASE -> apical meristem` stem polylines."""
    sig = lambda z: 1.0 / (1.0 + np.exp(-np.clip(z, -20.0, 20.0)))
    stem_p = sig(pred_7ch[0])
    bi_p = sig(pred_7ch[1])
    bc_p = sig(pred_7ch[2])
    apex_p = sig(pred_7ch[3])
    intact_p = sig(pred_7ch[4])
    tx_raw, ty_raw = pred_7ch[5], pred_7ch[6]
    tnorm = np.hypot(tx_raw, ty_raw)
    tx_u = np.where(tnorm > 1e-4, tx_raw / np.maximum(tnorm, 1e-4), 0.0)
    ty_u = np.where(tnorm > 1e-4, ty_raw / np.maximum(tnorm, 1e-4), 0.0)

    oh, ow = stem_p.shape
    base_any = np.clip(bi_p + bc_p * cut_boost, 0.0, 1.0)
    bases_raw = _find_peaks(base_any, thresh=base_thresh, nms_size=7, max_peaks=28)
    apexes = _find_peaks(apex_p, thresh=apex_thresh, nms_size=7, max_peaks=32)
    if not bases_raw or not apexes:
        return []

    bases: List[Tuple[float, float, float, float]] = []
    for bx, by, bsc in bases_raw:
        ix, iy = int(np.clip(round(bx), 0, ow - 1)), int(np.clip(round(by), 0, oh - 1))
        pi = float(bi_p[max(0, iy - 2) : min(oh, iy + 3), max(0, ix - 2) : min(ow, ix + 3)].max())
        pc = float(bc_p[max(0, iy - 2) : min(oh, iy + 3), max(0, ix - 2) : min(ow, ix + 3)].max()) * cut_boost
        bases.append((bx, by, bsc, pi / max(pi + pc, 1e-6)))

    # Sharp bilinear downsample preserves exact centerline ridge while full-grid Dijkstra bridges tape/leaf gaps cleanly
    gh, gw = oh // trace_stride, ow // trace_stride
    sp_g = cv2.resize(stem_p, (gw, gh), interpolation=cv2.INTER_LINEAR)
    tx_g = cv2.resize(tx_u, (gw, gh), interpolation=cv2.INTER_AREA)
    ty_g = cv2.resize(ty_u, (gw, gh), interpolation=cv2.INTER_AREA)
    int_g = cv2.resize(intact_p, (gw, gh), interpolation=cv2.INTER_AREA)

    n_nodes = gh * gw
    node_idx = np.arange(n_nodes, dtype=np.int32).reshape(gh, gw)
    ys_a = (np.arange(n_nodes, dtype=np.int32) // gw)
    xs_a = (np.arange(n_nodes, dtype=np.int32) % gw)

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
        w_e = (step * (1.0 + 42.0 * ((1.0 - pv) ** 2) + 5.0 * np.maximum(0.0, 1.0 - dot) * np.clip(pv * 2.5, 0.0, 1.0))).astype(np.float32)
        rows_g.append(u); cols_g.append(v); vals_g.append(w_e)

    graph = csr_matrix((np.concatenate(vals_g), (np.concatenate(rows_g), np.concatenate(cols_g))), shape=(n_nodes, n_nodes))
    base_nodes = [int(node_idx[int(np.clip(round(b[1] / trace_stride), 0, gh - 1)), int(np.clip(round(b[0] / trace_stride), 0, gw - 1))]) for b in bases]
    apex_nodes = [int(node_idx[int(np.clip(round(a[1] / trace_stride), 0, gh - 1)), int(np.clip(round(a[0] / trace_stride), 0, gw - 1))]) for a in apexes]

    dists_mat, preds_mat = dijkstra(graph, directed=True, indices=base_nodes, return_predecessors=True)
    max_gap_grid = max(10.0, 0.14 * math.hypot(gw, gh))
    decoded: List[Dict[str, Any]] = []
    for ai, (ax, ay, a_sc) in enumerate(apexes):
        an = apex_nodes[ai]
        if an < 0:
            continue
        best_bi, best_score, best_path = -1, float("inf"), None
        for bi, (bx, by, b_sc, _bir) in enumerate(bases):
            bn = base_nodes[bi]
            if bn < 0 or bn == an:
                continue
            d_raw = float(dists_mat[bi, an])
            if not math.isfinite(d_raw):
                continue
            path_n, cur = [], an
            while cur >= 0 and cur != bn and len(path_n) < 2000:
                path_n.append(cur)
                cur = int(preds_mat[bi, cur])
            if cur != bn or len(path_n) < 2:
                continue
            path_n.append(bn)
            path_n.reverse()
            arr_n = np.asarray(path_n, dtype=np.int32)
            p_vals = sp_g[ys_a[arr_n], xs_a[arr_n]]
            if float(np.mean(p_vals)) < 0.20 or float(np.mean(p_vals < stem_thresh)) > 0.35:
                continue
            # Check longest contiguous off-stem jump (bridges tape straps/leaves, blocks cross-plant white paper)
            low_b = p_vals < stem_thresh
            max_run = cur_run = 0
            for flag in low_b:
                if flag:
                    cur_run += 1
                    if cur_run > max_run:
                        max_run = cur_run
                else:
                    cur_run = 0
            if float(max_run) > max_gap_grid:
                continue
            norm_cost = d_raw / max(float(len(path_n)), 1.0)
            if norm_cost < best_score:
                best_score, best_bi, best_path = norm_cost, bi, arr_n
        if best_bi < 0 or best_path is None:
            continue
        bx, by, b_sc, b_intact_ratio = bases[best_bi]
        px_lb = np.column_stack([
            (xs_a[best_path] * trace_stride + 0.5 * trace_stride) / float(ow - 1),
            (ys_a[best_path] * trace_stride + 0.5 * trace_stride) / float(oh - 1),
        ])
        px_lb[0] = [bx / float(ow - 1), by / float(oh - 1)]
        px_lb[-1] = [ax / float(ow - 1), ay / float(oh - 1)]

        pts_cv = (px_lb * 1000.0).astype(np.float32).reshape(-1, 1, 2)
        approx = cv2.approxPolyDP(pts_cv, epsilon=simplify_eps * 1000.0, closed=False).reshape(-1, 2) / 1000.0
        if len(approx) < 2:
            approx = np.vstack([px_lb[0], px_lb[-1]])
        approx[0], approx[-1] = px_lb[0], px_lb[-1]
        if len(approx) > 6:
            approx = approx[np.linspace(0, len(approx) - 1, 6).round().astype(int)]

        pts_orig = unletterbox_pts(approx, lb_meta)
        if math.hypot(pts_orig[-1][0] - pts_orig[0][0], pts_orig[-1][1] - pts_orig[0][1]) < 0.015:
            continue
        k16 = resample_polyline_uniform(pts_orig, N_SPINE_KPTS)
        path_intact = float(np.mean(int_g[ys_a[best_path], xs_a[best_path]]))
        intact_prob = 0.65 * b_intact_ratio + 0.35 * path_intact
        cid = 0 if intact_prob >= intact_thresh else 1
        m = polyline_metrics_cm(pts_orig, sheet_w_cm, sheet_h_cm)
        decoded.append({
            "cls": cid, "conf": round(float(math.sqrt(max(b_sc, 1e-4) * max(a_sc, 1e-4))), 3),
            "intact_prob": round(intact_prob, 3), "pts": pts_orig, "kpts16": k16, **m,
        })

    # Suppress redundant near-identical double-peaks on the same stem
    decoded.sort(key=lambda d: -float(d["conf"]))
    kept: List[Dict[str, Any]] = []
    for d in decoded:
        dup = False
        for q in kept:
            if (math.hypot(d["pts"][0][0] - q["pts"][0][0], d["pts"][0][1] - q["pts"][0][1]) < 0.025
                    and math.hypot(d["pts"][-1][0] - q["pts"][-1][0], d["pts"][-1][1] - q["pts"][-1][1]) < 0.025):
                dup = True
                break
        if not dup:
            kept.append(d)
    kept.sort(key=lambda d: (float(d["pts"][0][0]), float(d["pts"][0][1])))
    for idx_d, d in enumerate(kept, start=1):
        d["id"] = f"s{idx_d}"
    return kept
