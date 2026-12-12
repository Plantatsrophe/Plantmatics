#!/usr/bin/env python3
"""
Fast 5-fold corpus inference for Packera Floral Model B (ConvNeXt-Small FPN-DSNT
5-point involucre cup + ray-tip localizer) paired with canonical warped involucre
phyllary zone photometry (tip melanism, basal wool, experimental ridge density),
automatic occlusion scoring (`kpt_conf_min` & 5-fold `kpt_spread_mm`), 15-species
visual audit plate, and scanner-DPI invariance diagnostics.
"""

from __future__ import annotations

import argparse
import math
import queue
import sqlite3
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_floral_model_b_arch import (
    ConvNeXtFloralPoseNet,
    compute_floral_geometry_mm,
    extract_canonical_involucre_phyllary_traits,
    letterbox_crop_and_points,
    predict_pose_tta4_with_conf,
    rgb_to_norm_chw,
    unmap_points_from_letterbox,
)
from scripts.core.io_utils import atomic_write_text
from scripts.vision.step02_conservative_quality_gate import DEFAULT_HARD_FLOOR, is_primary_nomenclatural_type

DEFAULT_MODEL_A_CSV = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"
DEFAULT_MODEL_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b" / "trained"
DEFAULT_OUT_CSV = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b" / "corpus_pose_predictions.csv"
DEFAULT_AUDIT_PNG = Path("/home/brandon/.gemini/antigravity/brain/df0d32c6-fefd-433d-8f45-fcb1ccb73392/scratch/model_b_corpus_phyllary_audit.png")

EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolia",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)


def _find_raw_image(cat: str, img_path_hint: str, raw_dir: Path) -> Optional[Path]:
    cands: List[Path] = []
    if img_path_hint:
        p0 = Path(img_path_hint)
        cands.extend([p0, PROJECT_ROOT / img_path_hint, raw_dir / p0.name])
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        cands.append(raw_dir / f"{cat}{ext}")
    return next((c for c in cands if c.is_file() and c.stat().st_size > 0), None)


def _extract_model_b_crop_from_sheet(bgr: np.ndarray, row: Dict[str, Any]) -> Optional[Tuple[np.ndarray, float]]:
    """Bit-identical crop geometry to `stage_packera_floral_model_b_pool.py`."""
    sh, sw = bgr.shape[:2]
    ox1, oy1, ox2, oy2 = float(row["ox1"]), float(row["oy1"]), float(row["ox2"]), float(row["oy2"])
    bw, bh = max(12.0, ox2 - ox1), max(12.0, oy2 - oy1)
    cx, cy = 0.5 * (ox1 + ox2), 0.5 * (oy1 + oy2)
    half = max(bw, bh) * 0.725
    x1, y1 = max(0, int(round(cx - half))), max(0, int(round(cy - half)))
    x2, y2 = min(sw, int(round(cx + half))), min(sh, int(round(cy + half)))
    crop = bgr[y1:y2, x1:x2]
    if crop.size == 0:
        return None
    ch, cw = crop.shape[:2]
    crop_scale = min(1.0, 640.0 / float(max(ch, cw)))
    if crop_scale < 1.0:
        crop = cv2.resize(crop, (max(1, int(round(cw * crop_scale))), max(1, int(round(ch * crop_scale)))), interpolation=cv2.INTER_AREA)
    else:
        crop = crop.copy()
    return crop, float(crop_scale)


def _decode_sheet_group(
    cat: str,
    img_hint: str,
    rows: List[Dict[str, Any]],
    raw_dir: Path,
    img_size: int,
) -> List[Tuple[Dict[str, Any], np.ndarray, np.ndarray, Tuple[float, int, int], float]]:
    """Decode one voucher sheet ONCE and prepare all its lateral single-head crops."""
    img_p = _find_raw_image(cat, img_hint, raw_dir)
    if img_p is None:
        return []
    bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return []
    items: List[Tuple[Dict[str, Any], np.ndarray, np.ndarray, Tuple[float, int, int], float]] = []
    for r in rows:
        res = _extract_model_b_crop_from_sheet(bgr, r)
        if res is None:
            continue
        crop_bgr, c_scale = res
        rgb_lb, _, lb_meta = letterbox_crop_and_points(crop_bgr, None, size=img_size)
        chw = rgb_to_norm_chw(rgb_lb)
        items.append((r, crop_bgr, chw, lb_meta, c_scale))
    return items


def _load_eligible_heads(model_a_csv: Path, db_path: Path, opt_csv: Path, min_conf: float) -> pd.DataFrame:
    ma = pd.read_csv(model_a_csv, dtype={"catalogNumber": str})
    ma = ma[ma["pred_class"].isin(["anthesis_lateral", "late_anthesis_senescent", "bud"]) & (ma["pred_conf"] >= min_conf)].copy()

    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True)
    try:
        vdf = pd.read_sql_query(
            """
            SELECT catalogNumber, species_standardized AS v_species, image_path AS v_img_path,
                   pixels_per_mm AS v_ppm, is_calibrated_mm AS v_cal,
                   is_primary_duplicate, exsiccatae_taxonomic_conflict, type_status, qc_status
            FROM vouchers
            WHERE COALESCE(qc_status, 'PASS') != 'FAILED_QC'
            """,
            conn,
        )
    finally:
        conn.close()
    vdf["catalogNumber"] = vdf["catalogNumber"].astype(str)
    opt = pd.read_csv(opt_csv, dtype={"catalogNumber": str})[["catalogNumber", "sharp_10ppm"]]
    df = ma.merge(vdf, on="catalogNumber", how="inner").merge(opt, on="catalogNumber", how="left")

    is_type = df["type_status"].map(is_primary_nomenclatural_type)
    keep = (
        (df["is_primary_duplicate"].fillna(1).astype(int) != 0)
        & (df["exsiccatae_taxonomic_conflict"].fillna(0).astype(int) == 0)
        & (
            is_type
            | (
                (df["v_cal"].fillna(0).astype(int) == 1)
                & (df["v_ppm"].fillna(0.0) >= DEFAULT_HARD_FLOOR.min_pixels_per_mm)
                & (df["sharp_10ppm"].fillna(999.0) >= DEFAULT_HARD_FLOOR.min_sharpness_10ppm)
            )
        )
    )
    out = df[keep].copy().reset_index(drop=True)
    return out


def _render_phyllary_audit_plate(df: pd.DataFrame, raw_dir: Path, out_png: Path) -> None:
    """Render 15-species visual audit: top clean unoccluded head + canonical warped involucre."""
    clean = df[
        df["v_species"].isin(EASTERN_NA_15)
        & (df["kpt_conf_min"] >= 0.25)
        & (df["kpt_spread_mm"] <= 0.60)
        & (df["involucre_height_mm"].between(1.5, 16.0))
        & (df["involucre_width_mm"].between(1.2, 16.0))
    ].copy()
    clean["q_rank"] = clean["pred_conf"] * clean["kpt_conf_min"] / (1.0 + clean["kpt_spread_mm"].fillna(1.0))

    fig, axes = plt.subplots(5, 6, figsize=(22.0, 17.5), dpi=150, layout="constrained")
    for idx, sp in enumerate(EASTERN_NA_15):
        r_i, c_base = idx // 3, (idx % 3) * 2
        ax_head, ax_warp = axes[r_i, c_base], axes[r_i, c_base + 1]
        ax_head.set(xticks=[], yticks=[]); ax_warp.set(xticks=[], yticks=[])
        sub = clean[clean["v_species"] == sp].sort_values("q_rank", ascending=False)
        if sub.empty:
            ax_head.set_title(f"{sp.replace('Packera ', 'P. ')} (n=0)", fontsize=8)
            continue
        row = sub.iloc[0].to_dict()
        ip = _find_raw_image(str(row["catalogNumber"]), str(row.get("v_img_path") or ""), raw_dir)
        if ip is None:
            continue
        bgr = cv2.imread(str(ip), cv2.IMREAD_COLOR)
        if bgr is None:
            continue
        res = _extract_model_b_crop_from_sheet(bgr, row)
        if res is None:
            continue
        crop_bgr, c_scale = res
        pts = np.asarray([
            [row["kpt0_x"], row["kpt0_y"]], [row["kpt1_x"], row["kpt1_y"]],
            [row["kpt2_x"], row["kpt2_y"]], [row["kpt3_x"], row["kpt3_y"]],
            [row["kpt4_x"], row["kpt4_y"]],
        ], dtype=np.float32)
        eff_ppm = float(row["v_ppm"]) * c_scale if pd.notna(row.get("v_ppm")) else None
        _, patch_rgb = extract_canonical_involucre_phyllary_traits(crop_bgr, pts, eff_ppm, return_patch=True)

        ax_head.imshow(cv2.cvtColor(crop_bgr, cv2.COLOR_BGR2RGB))
        ax_head.plot([pts[0, 0], pts[1, 0], pts[2, 0], pts[0, 0]], [pts[0, 1], pts[1, 1], pts[2, 1], pts[0, 1]], "-", color="#22c55e", lw=1.8)
        ax_head.plot([pts[0, 0], pts[3, 0]], [pts[0, 1], pts[3, 1]], "-", color="#facc15", lw=2.0)
        if float(row["has_ray_prob"]) >= 0.5:
            ax_head.plot([pts[3, 0], pts[4, 0]], [pts[3, 1], pts[4, 1]], "-", color="#ec4899", lw=2.0)
            ax_head.scatter([pts[4, 0]], [pts[4, 1]], s=24, color="#ec4899", edgecolors="black", lw=0.6, zorder=6)
        ax_head.scatter(pts[:4, 0], pts[:4, 1], s=22, color=["#22d3ee", "#4ade80", "#86efac", "#facc15"], edgecolors="black", lw=0.6, zorder=6)
        sp_s = sp.replace("Packera ", "P. ")
        r_txt = "Rays vis" if (float(row["has_ray_prob"]) >= 0.5) else "No rays vis"
        ax_head.set_title(
            f"{sp_s} | {row['catalogNumber']} ({row['v_ppm']:.1f}px/mm)\nH={row['involucre_height_mm']:.1f}mm W={row['involucre_width_mm']:.1f}mm AR={row['AR_inv']:.2f} | {r_txt}",
            fontsize=7.3, fontweight="bold",
        )
        if patch_rgb is not None:
            ax_warp.imshow(patch_rgb)
            ax_warp.axhline(21, color="#facc15", ls="--", lw=0.9, alpha=0.85)
            ax_warp.axhline(46, color="#38bdf8", ls="--", lw=0.9, alpha=0.85)
            ax_warp.set_title(
                f"Warped Phyllaries (n={len(sub):,})\nTipMel L={row['phyllary_tip_melanism_l']:+.1f} a={row['phyllary_tip_melanism_a']:+.1f}\nWool={row['involucre_base_wool_l']:+.1f} | Acut={row['phyllary_apex_acuteness']:.2f}",
                fontsize=6.9,
            )

    fig.suptitle("Packera Floral Model B Corpus Audit: 5-Pt Involucre/Ray Pose + Canonical Warped Phyllary Zones (All 15 Eastern NA Species)", fontsize=12.5, fontweight="bold")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def _print_dpi_invariance_audit(df: pd.DataFrame) -> None:
    """Verify scanner-DPI invariance (R^2 vs pixels_per_mm) and print species medians."""
    ok = df[
        df["v_species"].isin(EASTERN_NA_15)
        & (df["kpt_conf_min"] >= 0.25)
        & (df["kpt_spread_mm"] <= 0.60)
        & (df["involucre_height_mm"].between(1.5, 16.0))
        & (df["involucre_width_mm"].between(1.2, 16.0))
    ].copy()
    print(f"\n=== DPI-INVARIANCE AUDIT (n={len(ok):,} clean unoccluded heads across {ok['catalogNumber'].nunique():,} vouchers) ===")
    for col in (
        "involucre_height_mm", "involucre_width_mm", "AR_inv", "ray_length_mm",
        "phyllary_tip_melanism_l", "phyllary_tip_melanism_a",
        "involucre_base_wool_l", "involucre_base_wool_c",
        "phyllary_apex_acuteness", "phyllary_ridge_freq_per_mm",
    ):
        sub = ok[["v_ppm", col]].dropna()
        if len(sub) < 20:
            continue
        r = float(np.corrcoef(sub["v_ppm"].to_numpy(), sub[col].to_numpy())[0, 1])
        r2 = r * r
        flag = "PASS (DPI-safe)" if r2 < 0.03 else ("CAUTION" if r2 < 0.08 else "DPI-CONFOUNDED")
        print(f"  {col:28s}: r={r:+.3f} | R^2={r2:.4f} -> {flag}")

    print(f"\n{'Species':25s} | {'Heads':>6s} | {'Vouch':>5s} | {'H mm':>5s} | {'W mm':>5s} | {'AR':>4s} | {'Ray':>5s} | {'Rad%':>5s} | {'TipL':>5s} | {'TipA':>5s} | {'WoolL':>5s}")
    print("-" * 104)
    for sp in EASTERN_NA_15:
        s = ok[ok["v_species"] == sp]
        if s.empty:
            continue
        rad_s = s[s["has_ray_prob"] >= 0.5]
        rmed = f"{rad_s['ray_length_mm'].median():5.2f}" if len(rad_s) else "  nan"
        print(
            f"{sp:25s} | {len(s):6d} | {s['catalogNumber'].nunique():5d} | "
            f"{s['involucre_height_mm'].median():5.2f} | {s['involucre_width_mm'].median():5.2f} | "
            f"{s['AR_inv'].median():4.2f} | {rmed} | {100.0 * (s['has_ray_prob'] >= 0.5).mean():4.0f}% | "
            f"{s['phyllary_tip_melanism_l'].median():+5.1f} | {s['phyllary_tip_melanism_a'].median():+5.1f} | "
            f"{s['involucre_base_wool_l'].median():+5.1f}"
        )


def run_inference(args: argparse.Namespace) -> None:
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ckpts = sorted(args.model_dir.glob("model_b_fold*.pt"))
    if not ckpts:
        raise FileNotFoundError(f"No model_b_fold*.pt checkpoints found in {args.model_dir}")

    models_list: List[ConvNeXtFloralPoseNet] = []
    img_size = 256
    for ck in ckpts:
        blob = torch.load(ck, map_location="cpu", weights_only=True)
        img_size = int(blob.get("img_size", 256))
        m = ConvNeXtFloralPoseNet(num_kpts=5, pretrained=False)
        m.load_state_dict(blob["state_dict"])
        m.eval().to(device)
        if device.type == "cuda":
            m = m.to(memory_format=torch.channels_last)
        models_list.append(m)
    print(f"Loaded {len(models_list)} Model B fold checkpoints (img_size={img_size}, tta={args.tta}) on {device}", flush=True)

    df_elig = _load_eligible_heads(args.model_a_csv, args.db_path, args.opt_csv, args.min_model_a_conf)
    n_tot = len(df_elig)
    groups = [(str(cat), str(g["v_img_path"].iloc[0] or ""), g.to_dict(orient="records")) for cat, g in df_elig.groupby("catalogNumber", sort=False)]
    print(f"Scoring {n_tot:,} verified lateral heads across {len(groups):,} voucher sheets (sheet-grouped {args.workers}-thread prefetch)...", flush=True)

    raw_dir = PROJECT_ROOT / "data" / "raw_vouchers"
    batch_q: "queue.Queue[Optional[List[Tuple[Dict[str, Any], np.ndarray, np.ndarray, Tuple[float, int, int], float]]]]" = queue.Queue(maxsize=12)

    def _producer() -> None:
        buf: List[Tuple[Dict[str, Any], np.ndarray, np.ndarray, Tuple[float, int, int], float]] = []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            for sheet_items in pool.map(lambda g: _decode_sheet_group(g[0], g[1], g[2], raw_dir, img_size), groups):
                for it in sheet_items:
                    buf.append(it)
                    if len(buf) >= args.batch_size:
                        batch_q.put(buf)
                        buf = []
        if buf:
            batch_q.put(buf)
        batch_q.put(None)

    prod_th = threading.Thread(target=_producer, daemon=True)
    prod_th.start()

    out_rows: List[Dict[str, Any]] = []
    done_n = 0
    while True:
        batch = batch_q.get()
        if batch is None:
            break
        B = len(batch)
        x_np = np.stack([b[2] for b in batch], axis=0)
        x_t = torch.from_numpy(x_np).to(device, non_blocking=True)
        if device.type == "cuda":
            x_t = x_t.to(memory_format=torch.channels_last)

        fold_coords = np.zeros((len(models_list), B, 5, 2), dtype=np.float32)
        fold_rays = np.zeros((len(models_list), B), dtype=np.float32)
        fold_confs = np.zeros((len(models_list), B, 5), dtype=np.float32)
        for fi, m_f in enumerate(models_list):
            c_f, r_f, cf_f = predict_pose_tta4_with_conf(m_f, x_t, device, n_tta=args.tta)
            fold_coords[fi] = c_f
            fold_rays[fi] = r_f
            fold_confs[fi] = cf_f

        mean_coords = fold_coords.mean(axis=0)
        mean_ray = fold_rays.mean(axis=0)
        mean_conf = fold_confs.mean(axis=0)

        for i, (r, crop_bgr, _, (sc, x0, y0), c_scale) in enumerate(batch):
            pts_px = unmap_points_from_letterbox(mean_coords[i], img_size, sc, x0, y0)
            # Compute 5-fold ensemble spatial disagreement across 4 core involucre landmarks (mm)
            f_px = np.stack([unmap_points_from_letterbox(fold_coords[fi, i], img_size, sc, x0, y0) for fi in range(len(models_list))], axis=0)
            core_std_px = float(np.mean(np.hypot(f_px[:, :4, 0].std(axis=0), f_px[:, :4, 1].std(axis=0))))
            v_ppm = float(r["v_ppm"]) if pd.notna(r.get("v_ppm")) else float("nan")
            eff_ppm = (v_ppm * c_scale) if (math.isfinite(v_ppm) and v_ppm > 0.0) else float("nan")
            spread_mm = (core_std_px / eff_ppm) if (math.isfinite(eff_ppm) and eff_ppm > 0.0) else float("nan")

            has_r = bool(mean_ray[i] >= 0.5)
            geom = compute_floral_geometry_mm(pts_px, has_r, eff_ppm if math.isfinite(eff_ppm) else None)
            phy, _ = extract_canonical_involucre_phyllary_traits(crop_bgr, pts_px, eff_ppm if math.isfinite(eff_ppm) else None)

            h_mm = geom["involucre_height_mm"]
            r_mm = geom["ray_length_mm"]
            ray_prot = (r_mm / h_mm) if (has_r and math.isfinite(r_mm) and math.isfinite(h_mm) and h_mm > 0.5) else float("nan")

            out_rows.append({
                "catalogNumber": str(r["catalogNumber"]),
                "detection_id": int(r["detection_id"]),
                "v_species": str(r["v_species"]),
                "v_img_path": str(r.get("v_img_path") or ""),
                "ox1": float(r["ox1"]), "oy1": float(r["oy1"]), "ox2": float(r["ox2"]), "oy2": float(r["oy2"]),
                "pred_class": str(r["pred_class"]),
                "pred_conf": round(float(r["pred_conf"]), 4),
                "v_ppm": round(v_ppm, 4) if math.isfinite(v_ppm) else np.nan,
                "v_cal": int(r.get("v_cal") or 0),
                "sharp_10ppm": round(float(r["sharp_10ppm"]), 2) if pd.notna(r.get("sharp_10ppm")) else np.nan,
                "has_ray_prob": round(float(mean_ray[i]), 4),
                "kpt_conf_min": round(float(mean_conf[i, :4].min()), 4),
                "kpt_conf_mean": round(float(mean_conf[i, :4].mean()), 4),
                "kpt_spread_mm": round(spread_mm, 4) if math.isfinite(spread_mm) else np.nan,
                "involucre_height_px": round(geom["involucre_height_px"] / max(c_scale, 1e-6), 2),
                "involucre_width_px": round(geom["involucre_width_px"] / max(c_scale, 1e-6), 2),
                "involucre_height_mm": round(h_mm, 3) if math.isfinite(h_mm) else np.nan,
                "involucre_width_mm": round(geom["involucre_width_mm"], 3) if math.isfinite(geom["involucre_width_mm"]) else np.nan,
                "AR_inv": round(geom["AR_inv"], 4) if math.isfinite(geom["AR_inv"]) else np.nan,
                "ray_length_mm": round(r_mm, 3) if math.isfinite(r_mm) else np.nan,
                "ray_corona_protrusion": round(ray_prot, 4) if math.isfinite(ray_prot) else np.nan,
                "phyllary_tip_melanism_l": phy["phyllary_tip_melanism_l"],
                "phyllary_tip_melanism_a": phy["phyllary_tip_melanism_a"],
                "involucre_base_wool_l": phy["involucre_base_wool_l"],
                "involucre_base_wool_c": phy["involucre_base_wool_c"],
                "phyllary_apex_acuteness": phy["phyllary_apex_acuteness"],
                "phyllary_ridge_freq_per_mm": phy["phyllary_ridge_freq_per_mm"],
                "kpt0_x": round(float(pts_px[0, 0]), 2), "kpt0_y": round(float(pts_px[0, 1]), 2),
                "kpt1_x": round(float(pts_px[1, 0]), 2), "kpt1_y": round(float(pts_px[1, 1]), 2),
                "kpt2_x": round(float(pts_px[2, 0]), 2), "kpt2_y": round(float(pts_px[2, 1]), 2),
                "kpt3_x": round(float(pts_px[3, 0]), 2), "kpt3_y": round(float(pts_px[3, 1]), 2),
                "kpt4_x": round(float(pts_px[4, 0]), 2), "kpt4_y": round(float(pts_px[4, 1]), 2),
            })

        done_n += B
        if done_n % 4000 < B or done_n >= n_tot:
            el = time.time() - t0
            rate = done_n / max(el, 1e-3)
            print(f"  Scored {done_n:,} / {n_tot:,} heads ({rate:.1f} heads/s, {el:.1f}s elapsed)...", flush=True)

    prod_th.join()
    out_df = pd.DataFrame(out_rows)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    atomic_write_text(args.out_csv, out_df.to_csv(index=False))
    print(f"Saved {len(out_df):,} Model B pose + phyllary predictions in {time.time()-t0:.1f}s -> {args.out_csv}", flush=True)

    _print_dpi_invariance_audit(out_df)
    _render_phyllary_audit_plate(out_df, raw_dir, args.audit_png)
    print(f"Rendered 15-species phyllary & pose audit plate -> {args.audit_png}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Run 5-fold Packera Floral Model B inference + canonical phyllary extraction.")
    ap.add_argument("--model-a-csv", type=Path, default=DEFAULT_MODEL_A_CSV)
    ap.add_argument("--model-dir", type=Path, default=DEFAULT_MODEL_DIR)
    ap.add_argument("--db-path", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--opt-csv", type=Path, default=PROJECT_ROOT / "data" / "tables" / "voucher_optical_quality_cache.csv")
    ap.add_argument("--out-csv", type=Path, default=DEFAULT_OUT_CSV)
    ap.add_argument("--audit-png", type=Path, default=DEFAULT_AUDIT_PNG)
    ap.add_argument("--min-model-a-conf", type=float, default=0.65)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--tta", type=int, default=2, choices=[2, 4])
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()
    run_inference(args)


if __name__ == "__main__":
    main()
