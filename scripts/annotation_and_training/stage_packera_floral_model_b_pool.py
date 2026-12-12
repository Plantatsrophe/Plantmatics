#!/usr/bin/env python3
"""
Stage ~450 calibrated, sharp lateral single-head crops for Packera Floral
Model B (5-point involucre cup & ray-tip landmark pose model), stratified
across all 15 Eastern NA Packera species (including discoid P. indecora and
P. pauciflora) from Model A's high-confidence predictions.
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PRED_CSV = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"
DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b"

EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma",
    "Packera antennariifolia",
    "Packera aurea",
    "Packera crawfordii",
    "Packera dubia",
    "Packera glabella",
    "Packera indecora",
    "Packera millefolia",
    "Packera obovata",
    "Packera pauciflora",
    "Packera paupercula",
    "Packera plattensis",
    "Packera schweinitziana",
    "Packera serpenticola",
    "Packera tampicana",
)

MODEL_B_LANDMARKS: List[Dict[str, Any]] = [
    {"idx": 0, "id": "receptacle_base", "label": "1. Receptacle Base", "color": "#22d3ee", "optional": False, "hint": "Bottom center where peduncle meets involucre base"},
    {"idx": 1, "id": "involucre_left_rim", "label": "2. Involucre Left Rim", "color": "#4ade80", "optional": False, "hint": "Left upper rim corner of the phyllary cup"},
    {"idx": 2, "id": "involucre_right_rim", "label": "3. Involucre Right Rim", "color": "#86efac", "optional": False, "hint": "Right upper rim corner of the phyllary cup"},
    {"idx": 3, "id": "phyllary_tip_center", "label": "4. Phyllary Tip Center", "color": "#facc15", "optional": False, "hint": "Center apex of the main phyllaries (top midline of cup)"},
    {"idx": 4, "id": "ray_tip", "label": "5. Ray Tip (Optional)", "color": "#f472b6", "optional": True, "hint": "Furthest intact ray/ligule tip — press R/Space to skip if discoid, bud, or absent"},
]


def _render_pose_crop(args: Tuple[Dict[str, Any], str, str, str]) -> Optional[Dict[str, Any]]:
    row, raw_dir_s, img_dir_s, ctx_dir_s = args
    cat = str(row["catalogNumber"])
    raw_dir = Path(raw_dir_s)
    img_p = None
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        c = raw_dir / f"{cat}{ext}"
        if c.is_file():
            img_p = c
            break
    if img_p is None:
        return None
    bgr = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return None
    sh, sw = bgr.shape[:2]
    ox1, oy1, ox2, oy2 = float(row["ox1"]), float(row["oy1"]), float(row["ox2"]), float(row["oy2"])
    bw, bh = max(12.0, ox2 - ox1), max(12.0, oy2 - oy1)
    cx, cy = 0.5 * (ox1 + ox2), 0.5 * (oy1 + oy2)

    # Save generous square-padded crop (1.45x max dim) resized cleanly up to 512px max side
    half = max(bw, bh) * 0.725
    x1, y1 = max(0, int(round(cx - half))), max(0, int(round(cy - half)))
    x2, y2 = min(sw, int(round(cx + half))), min(sh, int(round(cy + half)))
    crop = bgr[y1:y2, x1:x2].copy()
    if crop.size == 0:
        return None
    ch, cw = crop.shape[:2]
    # Keep native pixels if <= 640px, downscale only huge crops so pixels_per_mm stays exact
    crop_scale = min(1.0, 640.0 / float(max(ch, cw)))
    if crop_scale < 1.0:
        crop = cv2.resize(crop, (max(1, int(round(cw * crop_scale))), max(1, int(round(ch * crop_scale)))), interpolation=cv2.INTER_AREA)

    # Also save 2.8x context crop with cyan box for reference
    ctx_half = max(bw, bh) * 1.4
    kx1, ky1 = max(0, int(round(cx - ctx_half))), max(0, int(round(cy - ctx_half)))
    kx2, ky2 = min(sw, int(round(cx + ctx_half))), min(sh, int(round(cy + ctx_half)))
    ctx = bgr[ky1:ky2, kx1:kx2].copy()
    sc_c = min(1.0, 480.0 / float(max(ctx.shape[:2])))
    if sc_c < 1.0:
        ctx = cv2.resize(ctx, (max(1, int(round(ctx.shape[1] * sc_c))), max(1, int(round(ctx.shape[0] * sc_c)))), interpolation=cv2.INTER_AREA)
    cv2.rectangle(
        ctx,
        (max(0, int(round((ox1 - kx1) * sc_c))), max(0, int(round((oy1 - ky1) * sc_c)))),
        (min(ctx.shape[1] - 1, int(round((ox2 - kx1) * sc_c))), min(ctx.shape[0] - 1, int(round((oy2 - ky1) * sc_c)))),
        (245, 225, 30), 2,
    )

    det_id = int(row["detection_id"])
    item_id = f"{cat}__det{det_id}"
    cv2.imwrite(str(Path(img_dir_s) / f"{item_id}.jpg"), crop, [int(cv2.IMWRITE_JPEG_QUALITY), 94])
    cv2.imwrite(str(Path(ctx_dir_s) / f"{item_id}.jpg"), ctx, [int(cv2.IMWRITE_JPEG_QUALITY), 90])

    eff_px_mm = round(float(row["pixels_per_mm"]) * crop_scale, 4) if pd.notna(row.get("pixels_per_mm")) else None
    return {
        "item_id": item_id,
        "detection_id": det_id,
        "catalogNumber": cat,
        "species_standardized": str(row["species_standardized"]),
        "year": int(float(row["year"])) if pd.notna(row.get("year")) else None,
        "model_a_class": str(row["pred_class"]),
        "model_a_conf": round(float(row["pred_conf"]), 4),
        "crop_w": int(crop.shape[1]),
        "crop_h": int(crop.shape[0]),
        "crop_scale": round(float(crop_scale), 5),
        "crop_origin_xy": [x1, y1],
        "pixels_per_mm_orig": round(float(row["pixels_per_mm"]), 4) if pd.notna(row.get("pixels_per_mm")) else None,
        "pixels_per_mm_crop": eff_px_mm,
        "is_calibrated_mm": int(row.get("is_calibrated_mm") or 0),
    }


def stage_model_b_pool(pred_csv: Path, out_dir: Path, target_n: int = 450, seed: int = 2026) -> Path:
    rng = np.random.default_rng(seed)
    df = pd.read_csv(pred_csv, dtype={"catalogNumber": str})
    # Eligible lateral single heads: calibrated, good pixel size (>= 64px), high-confidence Model A
    df["ow_px"] = (df["ox2"] - df["ox1"]).clip(lower=1.0)
    df["oh_px"] = (df["oy2"] - df["oy1"]).clip(lower=1.0)
    df["max_px"] = np.fmax(df["ow_px"], df["oh_px"])
    elig = df[
        df["species_standardized"].isin(EASTERN_NA_15)
        & (df["is_calibrated_mm"] == 1)
        & (df["pixels_per_mm"] >= 8.0)
        & (df["max_px"] >= 64.0)
        & (
            ((df["pred_class"] == "anthesis_lateral") & (df["pred_conf"] >= 0.72))
            | ((df["pred_class"] == "bud") & (df["pred_conf"] >= 0.75))
            | ((df["pred_class"] == "late_anthesis_senescent") & (df["pred_conf"] >= 0.50))
        )
    ].copy()

    # Balanced species quotas across all 15 Eastern NA taxa (30 per species -> 450 total)
    # Within each species: ~70% anthesis_lateral, ~18% bud, ~12% late_anthesis_senescent, max 1 head per voucher!
    base_q = max(20, target_n // len(EASTERN_NA_15))
    picked_parts: List[pd.DataFrame] = []
    for sp in EASTERN_NA_15:
        sub = elig[elig["species_standardized"] == sp].copy()
        if sub.empty:
            continue
        # Keep highest-confidence detection per voucher per class so every head comes from a distinct sheet
        sub = sub.sort_values("pred_conf", ascending=False).drop_duplicates(subset=["catalogNumber"])
        q_ant = int(round(base_q * 0.70))
        q_bud = int(round(base_q * 0.18))
        q_lat = max(1, base_q - q_ant - q_bud)
        chosen_idx: List[Any] = []
        for cls_nm, q_c in (("anthesis_lateral", q_ant), ("bud", q_bud), ("late_anthesis_senescent", q_lat)):
            pool_c = sub[(sub["pred_class"] == cls_nm) & (~sub.index.isin(chosen_idx))]
            if not pool_c.empty:
                take = min(len(pool_c), q_c)
                chosen_idx.extend(list(rng.choice(pool_c.index.to_numpy(), size=take, replace=False)))
        if len(chosen_idx) < base_q:
            rem = sub[~sub.index.isin(chosen_idx)]
            if not rem.empty:
                take = min(len(rem), base_q - len(chosen_idx))
                chosen_idx.extend(list(rng.choice(rem.index.to_numpy(), size=take, replace=False)))
        picked_parts.append(sub.loc[chosen_idx])

    sel = pd.concat(picked_parts, ignore_index=True)
    sel = sel.iloc[rng.permutation(len(sel))].reset_index(drop=True)

    img_dir = out_dir / "crops"
    ctx_dir = out_dir / "crops_context"
    img_dir.mkdir(parents=True, exist_ok=True)
    ctx_dir.mkdir(parents=True, exist_ok=True)
    raw_dir_s = str(PROJECT_ROOT / "data" / "raw_vouchers")

    tasks = [(r, raw_dir_s, str(img_dir), str(ctx_dir)) for r in sel.to_dict(orient="records")]
    with ThreadPoolExecutor(max_workers=16) as ex:
        items = [it for it in ex.map(_render_pose_crop, tasks) if it is not None]

    manifest = {
        "schema_version": "packera_floral_model_b_v1",
        "target_n": target_n,
        "staged_n": len(items),
        "landmarks": MODEL_B_LANDMARKS,
        "items": items,
    }
    man_p = out_dir / "manifest.json"
    man_p.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    lbl_p = out_dir / "annotations.json"
    if not lbl_p.exists():
        lbl_p.write_text("{}", encoding="utf-8")

    print(f"Staged {len(items)} Model B 5-point landmark heads in {out_dir}")
    st = pd.DataFrame(items)
    print("\nBy species:")
    print(st["species_standardized"].value_counts().sort_index().to_string())
    print("\nBy Model A phenophase:")
    print(st["model_a_class"].value_counts().to_string())
    return man_p


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage ~450 calibrated lateral heads for Model B 5-point landmarking.")
    ap.add_argument("--pred-csv", type=Path, default=DEFAULT_PRED_CSV)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--target-n", type=int, default=450)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    stage_model_b_pool(args.pred_csv, args.out_dir, target_n=args.target_n, seed=args.seed)


if __name__ == "__main__":
    main()
