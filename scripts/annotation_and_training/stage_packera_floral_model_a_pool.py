#!/usr/bin/env python3
"""
Stage a stratified ~800-crop Eastern NA Packera capitulum annotation pool for
Model A (6-class phenophase + viewing-angle classifier), saving both tight
inference crops and 2.6x context crops with cyan YOLO detection overlays.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a"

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

MODEL_A_CLASSES: List[Dict[str, str]] = [
    {"id": "bud", "key": "1", "label": "Bud", "color": "#4ade80", "hint": "Unopened bud / closed involucre, florets not open"},
    {"id": "anthesis_lateral", "key": "2", "label": "Anthesis (Lateral)", "color": "#facc15", "hint": "Open flower in SIDE PROFILE — involucre cup clearly visible"},
    {"id": "anthesis_face_on", "key": "3", "label": "Anthesis (Face-On)", "color": "#fb923c", "hint": "Open flower FACE-ON / TOP-DOWN — involucre cup hidden beneath"},
    {"id": "late_anthesis_senescent", "key": "4", "label": "Late / Senescent", "color": "#c084fc", "hint": "Fading/wilted rays or transitional head with early pappus emerging"},
    {"id": "fruiting_pappus", "key": "5", "label": "Fruiting / Pappus", "color": "#38bdf8", "hint": "Mature pappus plume/dome or bare reflexed post-seed receptacle"},
    {"id": "not_single_head", "key": "6", "label": "Not Single Head", "color": "#f87171", "hint": "Multi-head corymb, stem, leaf, label, or unusable blur/fragment"},
]


def _find_voucher_image(raw_dir: Path, cat: str) -> Optional[Path]:
    for ext in (".webp", ".jpg", ".jpeg", ".png"):
        p = raw_dir / f"{cat}{ext}"
        if p.is_file():
            return p
    return None


def _assign_stratum(row: pd.Series) -> str:
    cls_n = str(row["cls_name"])
    if cls_n == "Bud":
        return "lm3_bud"
    if cls_n == "Seed_Fruit_ONE":
        return "lm3_seed_fruit_one"
    max_mm = float(row["max_dim_mm"]) if pd.notna(row["max_dim_mm"]) else float("nan")
    if np.isfinite(max_mm):
        if max_mm < 8.5:
            return "small_lt8.5mm"
        if max_mm > 19.0:
            return "large_gt19mm"
        return "mid_8.5_19mm"
    return "uncal_mid"


def _assign_era(year_val: Any) -> str:
    try:
        y = int(float(year_val))
    except (TypeError, ValueError):
        return "unknown"
    if y <= 1950:
        return "historic_le1950"
    if y <= 1995:
        return "mid_1951_1995"
    return "modern_ge1996"


def _sample_species_rows(sp_df: pd.DataFrame, quota: int, rng: np.random.Generator, max_per_voucher: int = 2) -> pd.DataFrame:
    if len(sp_df) <= quota:
        return sp_df.copy()
    # Target balanced strata: seed_fruit_one (18%), small (22%), mid (38%), large (22%)
    stratum_weights = {
        "lm3_bud": 0.05,
        "lm3_seed_fruit_one": 0.20,
        "small_lt8.5mm": 0.22,
        "mid_8.5_19mm": 0.35,
        "large_gt19mm": 0.18,
        "uncal_mid": 0.08,
    }
    picked_idx: List[Any] = []
    cat_counts: Dict[str, int] = {}

    def _take_from(sub: pd.DataFrame, n_need: int) -> None:
        if sub.empty or n_need <= 0:
            return
        # Spread across eras first
        eras = ["historic_le1950", "mid_1951_1995", "modern_ge1996", "unknown"]
        era_pools = {e: list(rng.permutation(sub.index[sub["era"] == e].to_numpy())) for e in eras}
        taken = 0
        while taken < n_need:
            progressed = False
            for e in eras:
                pool = era_pools[e]
                while pool and taken < n_need:
                    idx = pool.pop()
                    if idx in picked_idx:
                        continue
                    cat = str(sub.at[idx, "catalogNumber"])
                    if cat_counts.get(cat, 0) >= max_per_voucher:
                        continue
                    picked_idx.append(idx)
                    cat_counts[cat] = cat_counts.get(cat, 0) + 1
                    taken += 1
                    progressed = True
                    break
                if taken >= n_need:
                    break
            if not progressed:
                break

    for st, frac in stratum_weights.items():
        sub = sp_df[sp_df["stratum"] == st]
        if not sub.empty:
            _take_from(sub, max(1, int(round(quota * frac))))

    if len(picked_idx) < quota:
        rem = sp_df.drop(index=picked_idx, errors="ignore")
        _take_from(rem, quota - len(picked_idx))
    if len(picked_idx) < quota:
        # Relax max_per_voucher only if a rare species has few sheets
        rem_idx = list(rng.permutation(sp_df.drop(index=picked_idx, errors="ignore").index.to_numpy()))
        picked_idx.extend(rem_idx[: max(0, quota - len(picked_idx))])
    return sp_df.loc[picked_idx[:quota]].copy()


def _render_tight_and_context(
    img_bgr: np.ndarray,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    tight_pad_frac: float = 0.15,
    ctx_scale: float = 2.6,
    max_tight_side: int = 512,
    max_ctx_side: int = 640,
) -> Tuple[np.ndarray, np.ndarray]:
    sh, sw = img_bgr.shape[:2]
    bw, bh = max(8.0, x2 - x1), max(8.0, y2 - y1)
    cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)

    # Tight crop (what Model A sees at inference)
    pad_x, pad_y = bw * tight_pad_frac, bh * tight_pad_frac
    tx1, ty1 = max(0, int(round(x1 - pad_x))), max(0, int(round(y1 - pad_y)))
    tx2, ty2 = min(sw, int(round(x2 + pad_x))), min(sh, int(round(y2 + pad_y)))
    tight = img_bgr[ty1:ty2, tx1:tx2].copy()
    if max(tight.shape[:2]) > max_tight_side:
        sc = max_tight_side / float(max(tight.shape[:2]))
        tight = cv2.resize(tight, (max(1, int(round(tight.shape[1] * sc))), max(1, int(round(tight.shape[0] * sc)))), interpolation=cv2.INTER_AREA)

    # Context crop (2.6x expanded square-ish window with cyan detection box overlay)
    ctx_half = max(bw, bh) * 0.5 * ctx_scale
    kx1, ky1 = max(0, int(round(cx - ctx_half))), max(0, int(round(cy - ctx_half)))
    kx2, ky2 = min(sw, int(round(cx + ctx_half))), min(sh, int(round(cy + ctx_half)))
    ctx = img_bgr[ky1:ky2, kx1:kx2].copy()
    ch, cw = ctx.shape[:2]
    sc_c = min(1.0, max_ctx_side / float(max(ch, cw, 1)))
    if sc_c < 1.0:
        ctx = cv2.resize(ctx, (max(1, int(round(cw * sc_c))), max(1, int(round(ch * sc_c)))), interpolation=cv2.INTER_AREA)
    bx1 = max(0, int(round((x1 - kx1) * sc_c)))
    by1 = max(0, int(round((y1 - ky1) * sc_c)))
    bx2 = min(ctx.shape[1] - 1, int(round((x2 - kx1) * sc_c)))
    by2 = min(ctx.shape[0] - 1, int(round((y2 - ky1) * sc_c)))
    cv2.rectangle(ctx, (bx1, by1), (bx2, by2), (245, 225, 30), 2)
    return tight, ctx


def stage_pool(out_dir: Path, target_n: int = 800, seed: int = 2026) -> Path:
    rng = np.random.default_rng(seed)
    raw_dir = PROJECT_ROOT / "data" / "raw_vouchers"
    pm_con = sqlite3.connect(f"file:{PROJECT_ROOT / 'data' / 'plantmatics.sqlite'}?mode=ro", uri=True)
    vdf = pd.read_sql_query(
        """
        SELECT catalogNumber, species_standardized, year, institutionCode, stateProvince,
               pixels_per_mm, is_calibrated_mm
        FROM vouchers
        WHERE species_standardized IN ({})
        """.format(",".join("?" for _ in EASTERN_NA_15)),
        pm_con,
        params=list(EASTERN_NA_15),
    )
    pm_con.close()
    vdf["catalogNumber"] = vdf["catalogNumber"].astype(str)

    lm_con = sqlite3.connect(f"file:{PROJECT_ROOT / 'data' / 'lm3_project' / 'plantmatics' / 'plantmatics.sqlite'}?mode=ro", uri=True)
    ddf = pd.read_sql_query(
        """
        SELECT d.detection_id, s.image_stem AS catalogNumber, d.cls_id, d.cls_name, d.conf,
               d.x1, d.y1, d.x2, d.y2, s.work_scale, s.original_width, s.original_height
        FROM plant_detection d
        JOIN specimen s ON d.specimen_id = s.specimen_id
        WHERE COALESCE(d.suppressed, 0) = 0
          AND d.cls_name IN ('Flower_ONE', 'Seed_Fruit_ONE', 'Bud')
        """,
        lm_con,
    )
    lm_con.close()
    ddf["catalogNumber"] = ddf["catalogNumber"].astype(str)

    df = ddf.merge(vdf, on="catalogNumber", how="inner")
    ws = pd.to_numeric(df["work_scale"], errors="coerce").fillna(1.0).clip(lower=1e-4)
    df["ox1"], df["oy1"], df["ox2"], df["oy2"] = df["x1"] / ws, df["y1"] / ws, df["x2"] / ws, df["y2"] / ws
    df["ow_px"] = (df["ox2"] - df["ox1"]).clip(lower=1.0)
    df["oh_px"] = (df["oy2"] - df["oy1"]).clip(lower=1.0)
    px_mm = pd.to_numeric(df["pixels_per_mm"], errors="coerce")
    is_cal = pd.to_numeric(df["is_calibrated_mm"], errors="coerce").fillna(0) == 1
    df["box_w_mm"] = np.where(is_cal & (px_mm > 0), df["ow_px"] / px_mm, np.nan)
    df["box_h_mm"] = np.where(is_cal & (px_mm > 0), df["oh_px"] / px_mm, np.nan)
    df["max_dim_mm"] = np.fmax(df["box_w_mm"], df["box_h_mm"])
    # Filter out microscopic < 24 px detections that cannot be classified visually
    df = df[(df["ow_px"] >= 24.0) & (df["oh_px"] >= 24.0)].copy()
    df["stratum"] = df.apply(_assign_stratum, axis=1)
    df["era"] = df["year"].apply(_assign_era)

    # Compute per-species quotas (even floor across all 15 Eastern NA taxa, filling remainder proportionally)
    sp_counts = df["species_standardized"].value_counts().to_dict()
    base_q = max(25, target_n // len(EASTERN_NA_15))
    quotas: Dict[str, int] = {sp: min(int(sp_counts.get(sp, 0)), base_q) for sp in EASTERN_NA_15}
    rem = target_n - sum(quotas.values())
    if rem > 0:
        avail_sp = [sp for sp in EASTERN_NA_15 if sp_counts.get(sp, 0) > quotas[sp]]
        while rem > 0 and avail_sp:
            for sp in list(avail_sp):
                if rem <= 0:
                    break
                if quotas[sp] < sp_counts.get(sp, 0):
                    quotas[sp] += 1
                    rem -= 1
                else:
                    avail_sp.remove(sp)

    sampled_parts = []
    for sp in EASTERN_NA_15:
        sub = df[df["species_standardized"] == sp]
        if not sub.empty and quotas.get(sp, 0) > 0:
            sampled_parts.append(_sample_species_rows(sub, quotas[sp], rng, max_per_voucher=2))
    sel = pd.concat(sampled_parts, ignore_index=True)
    # Shuffle presentation order so Brandon does not get species-block bias while labeling
    sel = sel.iloc[rng.permutation(len(sel))].reset_index(drop=True)

    tight_dir = out_dir / "crops_tight"
    ctx_dir = out_dir / "crops_context"
    tight_dir.mkdir(parents=True, exist_ok=True)
    ctx_dir.mkdir(parents=True, exist_ok=True)

    img_cache: Dict[str, Optional[np.ndarray]] = {}
    items: List[Dict[str, Any]] = []
    for _, r in sel.iterrows():
        cat = str(r["catalogNumber"])
        if cat not in img_cache:
            img_p = _find_voucher_image(raw_dir, cat)
            img_cache[cat] = cv2.imread(str(img_p), cv2.IMREAD_COLOR) if img_p is not None else None
            # Keep memory tiny
            if len(img_cache) > 8:
                img_cache.pop(next(iter(img_cache)))
        bgr = img_cache.get(cat)
        if bgr is None or bgr.size == 0:
            continue
        det_id = int(r["detection_id"])
        item_id = f"{cat}__det{det_id}"
        tight, ctx = _render_tight_and_context(bgr, float(r["ox1"]), float(r["oy1"]), float(r["ox2"]), float(r["oy2"]))
        cv2.imwrite(str(tight_dir / f"{item_id}.jpg"), tight, [int(cv2.IMWRITE_JPEG_QUALITY), 93])
        cv2.imwrite(str(ctx_dir / f"{item_id}.jpg"), ctx, [int(cv2.IMWRITE_JPEG_QUALITY), 91])
        items.append({
            "item_id": item_id,
            "detection_id": det_id,
            "catalogNumber": cat,
            "species_standardized": str(r["species_standardized"]),
            "year": int(float(r["year"])) if pd.notna(r["year"]) else None,
            "institutionCode": str(r["institutionCode"] or ""),
            "cls_name": str(r["cls_name"]),
            "conf": round(float(r["conf"]), 3),
            "stratum": str(r["stratum"]),
            "era": str(r["era"]),
            "bbox_orig_xyxy": [round(float(r["ox1"]), 1), round(float(r["oy1"]), 1), round(float(r["ox2"]), 1), round(float(r["oy2"]), 1)],
            "box_w_mm": round(float(r["box_w_mm"]), 2) if pd.notna(r["box_w_mm"]) else None,
            "box_h_mm": round(float(r["box_h_mm"]), 2) if pd.notna(r["box_h_mm"]) else None,
            "pixels_per_mm": round(float(r["pixels_per_mm"]), 2) if pd.notna(r["pixels_per_mm"]) else None,
            "is_calibrated_mm": int(r["is_calibrated_mm"] or 0),
        })

    manifest = {
        "schema_version": "packera_floral_model_a_v1",
        "target_n": target_n,
        "staged_n": len(items),
        "classes": MODEL_A_CLASSES,
        "items": items,
    }
    manifest_p = out_dir / "manifest.json"
    manifest_p.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    labels_p = out_dir / "labels.json"
    if not labels_p.exists():
        labels_p.write_text("{}", encoding="utf-8")

    print(f"Staged {len(items)} Model A floral crops in {out_dir}")
    st_df = pd.DataFrame(items)
    print("\nBy species:")
    print(st_df["species_standardized"].value_counts().sort_index().to_string())
    print("\nBy stratum:")
    print(st_df["stratum"].value_counts().to_string())
    return manifest_p


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage stratified ~800-crop Packera floral Model A annotation pool.")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--target-n", type=int, default=800)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    stage_pool(args.out_dir, target_n=args.target_n, seed=args.seed)


if __name__ == "__main__":
    main()
