#!/usr/bin/env python3
"""
Head-to-head benchmark, 2-model ensemble comparison, untouched 114-sheet unseen
reserve physical species-height audit, and 300-DPI PNG plate renderer for
`PackeraStemFieldNet` v1 (`ConvNeXt-Small`, `ResNet50`, and `50/50 Ensemble`).
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_stem_field_arch import (
    PackeraStemFieldNet,
    trace_stems_from_field,
)
from scripts.annotation_and_training.train_packera_stem_field import (
    DEFAULT_POOL,
    DEFAULT_RESERVE,
    load_verified_split,
    predict_field_logits,
    score_predictions_on_val,
)
from scripts.core.io_utils import atomic_write_text, open_sqlite_readonly
from scripts.vision.lm3_data_loader import _CALIBRATED_SCALE_SOURCES

DEFAULT_MODELS = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_models"
DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_LM3_DB = PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite"
DEFAULT_STEM_MAP = PROJECT_ROOT / "data" / "lm3_project" / "stem_to_catalog.json"


def _load_model(ckpt_path: Path, device: torch.device) -> Tuple[PackeraStemFieldNet, Dict[str, Any]]:
    ckpt = torch.load(ckpt_path, map_location=device, weights_only=True)
    m = PackeraStemFieldNet(backbone=str(ckpt["backbone"]), pretrained=False).to(device).eval()
    m.load_state_dict(ckpt["model"])
    return m, ckpt


def _draw_stems_on_ax(ax: Any, rgb: np.ndarray, stems: Sequence[Dict[str, Any]], title: str) -> None:
    ih, iw = rgb.shape[:2]
    ax.imshow(rgb)
    for st in stems:
        col = "#22c55e" if int(st["cls"]) == 0 else "#f97316"
        pts = np.asarray(st["pts"], dtype=np.float64)
        ax.plot(pts[:, 0] * iw, pts[:, 1] * ih, color="black", lw=2.8)
        ax.plot(pts[:, 0] * iw, pts[:, 1] * ih, color=col, lw=1.7)
        ax.scatter([pts[0, 0] * iw], [pts[0, 1] * ih], s=22, marker="s", color="white", edgecolors="black", zorder=5)
        ax.scatter([pts[-1, 0] * iw], [pts[-1, 1] * ih], s=26, marker="D", color="#facc15", edgecolors="black", zorder=5)
        if st.get("arc_cm") is not None:
            ax.text(
                pts[-1, 0] * iw, max(18.0, pts[-1, 1] * ih - 14.0),
                f"{float(st['arc_cm']):.0f}", color="white", fontsize=6.5, fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.14", fc=col, ec="black", lw=0.6, alpha=0.88),
            )
    ax.set_title(title, fontsize=7.5, pad=3)
    ax.axis("off")


def _sweep_thresholds(
    val_items: Sequence[Dict[str, Any]],
    logits_map: Dict[str, Tuple[np.ndarray, Dict[str, float]]],
) -> Tuple[Dict[str, Any], Dict[str, List[Dict[str, Any]]], Dict[str, float]]:
    best_ev: Optional[Dict[str, Any]] = None
    best_pmap: Dict[str, List[Dict[str, Any]]] = {}
    best_cfg: Dict[str, float] = {"base_thresh": 0.30, "apex_thresh": 0.30, "cut_boost": 1.0}
    best_obj = -1.0

    for bth in (0.24, 0.30, 0.36):
        for ath in (0.24, 0.30, 0.36):
            for cboost in (0.9, 1.15, 1.4):
                pmap = {
                    it["stem"]: trace_stems_from_field(
                        logits_map[it["stem"]][0], logits_map[it["stem"]][1],
                        it.get("sheet_w_cm"), it.get("sheet_h_cm"),
                        base_thresh=bth, apex_thresh=ath, cut_boost=cboost,
                    )
                    for it in val_items
                }
                ev = score_predictions_on_val(val_items, pmap)
                obj = ev["stem_det"]["f1"] + 0.25 * ev["stem_cut"]["f1"] + 0.15 * ev["stem_intact"]["f1"]
                if obj > best_obj:
                    best_obj = obj
                    best_ev = ev
                    best_pmap = pmap
                    best_cfg = {"base_thresh": bth, "apex_thresh": ath, "cut_boost": cboost}
    assert best_ev is not None
    best_ev["decode_cfg"] = best_cfg
    return best_ev, best_pmap, best_cfg


def _render_val_plate(
    val_items: Sequence[Dict[str, Any]],
    preds_map: Dict[str, List[Dict[str, Any]]],
    ev: Dict[str, Any],
    winner_name: str,
    out_png: Path,
) -> None:
    # Select 8 diverse sheets covering all 5 buckets
    picked: List[Dict[str, Any]] = []
    seen = set()
    for bk in ("bent_folded_tall", "cut_or_rootless", "multi_plant_sheet", "dwarf_or_dissected", "straight_control"):
        for it in val_items:
            if it["bucket"] == bk and it["stem"] not in seen and len(picked) < 8:
                picked.append(it)
                seen.add(it["stem"])
                if sum(1 for x in picked if x["bucket"] == bk) >= (2 if bk in ("bent_folded_tall", "cut_or_rootless", "multi_plant_sheet") else 1):
                    break
    for it in val_items:
        if len(picked) >= 8:
            break
        if it["stem"] not in seen:
            picked.append(it)
            seen.add(it["stem"])

    fig, axes = plt.subplots(4, 4, figsize=(16, 20.5), dpi=300)
    for idx_r, it in enumerate(picked[:8]):
        r_i, c0 = idx_r // 2, (idx_r % 2) * 2
        rgb = cv2.cvtColor(cv2.imread(it["img_jpg"], cv2.IMREAD_COLOR), cv2.COLOR_BGR2RGB)
        sp_s = it["species"].replace("Packera ", "P. ")
        gts, prs = it["stems"], preds_map.get(it["stem"], [])
        n_gi = sum(1 for s in gts if int(s["cls"]) == 0); n_gc = len(gts) - n_gi
        n_pi = sum(1 for s in prs if int(s["cls"]) == 0); n_pc = len(prs) - n_pi
        _draw_stems_on_ax(axes[r_i, c0], rgb, gts, f"GT (I:{n_gi} C:{n_gc}) | {sp_s} {it['catalogNumber']} [{it['bucket'].split('_')[0]}]")
        _draw_stems_on_ax(axes[r_i, c0 + 1], rgb, prs, f"PRED (I:{n_pi} C:{n_pc}) | {sp_s} {it['catalogNumber']}")

    fig.suptitle(
        f"Held-Out 24-Sheet Human Val ({winner_name}): Stem F1={ev['stem_det']['f1']:.3f} | "
        f"Intact F1={ev['stem_intact']['f1']:.3f} | Cut F1={ev['stem_cut']['f1']:.3f} | "
        f"MAE={ev['length_mae_cm']} cm (r={ev['length_pearson_r']}) | Base={ev['base_err_med_cm']} cm Apex={ev['apex_err_med_cm']} cm",
        fontsize=10.5, fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def _evaluate_unseen_reserve(
    models: Sequence[PackeraStemFieldNet],
    decode_cfg: Dict[str, float],
    reserve_path: Path,
    db_path: Path,
    lm3_db_path: Path,
    stem_map_path: Path,
    device: torch.device,
    out_plate: Path,
    *,
    in_h: int = 960,
    in_w: int = 640,
) -> Dict[str, Any]:
    reserve = json.loads(reserve_path.read_text(encoding="utf-8"))
    s2c_raw = json.loads(stem_map_path.read_text(encoding="utf-8")) if stem_map_path.is_file() else {}
    c2s = {}
    for st_k, v in s2c_raw.items():
        cat = v if isinstance(v, str) else str(v.get("catalogNumber") or st_k)
        c2s[cat.strip()] = st_k

    lcon = open_sqlite_readonly(lm3_db_path)
    lm3_by_stem = {}
    for stem, wp, op, w, h, cf, cf_src in lcon.execute(
        "SELECT image_stem, working_path, original_path, width, height, cf_px_per_cm, cf_source FROM specimen;"
    ).fetchall():
        lm3_by_stem[str(stem)] = (wp, op, w, h, cf, cf_src)
    lcon.close()

    pcon = open_sqlite_readonly(db_path)
    old_ht_by_cat: Dict[str, float] = {}
    for cat, mht in pcon.execute("SELECT catalogNumber, MAX(plant_height_cm) FROM plant_individuals WHERE plant_height_cm IS NOT NULL GROUP BY catalogNumber;").fetchall():
        old_ht_by_cat[str(cat).strip()] = float(mht)
    pcon.close()

    cal_set = {s.lower() for s in _CALIBRATED_SCALE_SOURCES}
    by_sp_new: Dict[str, List[float]] = defaultdict(list)
    by_sp_old: Dict[str, List[float]] = defaultdict(list)
    by_sp_counts: Dict[str, Counter[str]] = defaultdict(Counter)
    sample_vis: List[Tuple[str, str, str, List[Dict[str, Any]]]] = []
    n_sheets = n_intact = n_cut = n_bent = n_multi = 0

    for sp in sorted(reserve.keys()):
        for it in reserve[sp]:
            cat = str(it["catalogNumber"]).strip()
            st_key = c2s.get(cat, cat)
            row = lm3_by_stem.get(st_key)
            img_p: Optional[Path] = None
            sw_cm = sh_cm = None
            if row is not None:
                wp, op, w, h, cf, cf_src = row
                for cand in (wp, op, it.get("image_path")):
                    if cand and Path(str(cand)).is_file():
                        img_p = Path(str(cand))
                        break
                if cf and float(cf) > 0 and str(cf_src or "").lower() in cal_set and w and h:
                    sw_c, sh_c = float(w) / float(cf), float(h) / float(cf)
                    if 15.0 <= sw_c <= 55.0 and 22.0 <= sh_c <= 70.0:
                        sw_cm, sh_cm = sw_c, sh_c
            if img_p is None and it.get("image_path") and Path(str(it["image_path"])).is_file():
                img_p = Path(str(it["image_path"]))
            if img_p is None:
                continue
            bgr_chk = cv2.imread(str(img_p), cv2.IMREAD_COLOR)
            if bgr_chk is None or bgr_chk.size == 0:
                continue

            logits, meta = predict_field_logits(models, str(img_p), device, in_h=in_h, in_w=in_w, tta_flip=True)
            preds = trace_stems_from_field(logits, meta, sw_cm, sh_cm, **decode_cfg)
            n_sheets += 1
            by_sp_counts[sp]["sheets"] += 1
            if len(preds) >= 2:
                n_multi += 1
                by_sp_counts[sp]["multi_sheets"] += 1
            intact_cm_sheet = []
            for p in preds:
                if int(p["cls"]) == 0:
                    n_intact += 1
                    by_sp_counts[sp]["intact"] += 1
                    if p.get("arc_cm") is not None:
                        intact_cm_sheet.append(float(p["arc_cm"]))
                else:
                    n_cut += 1
                    by_sp_counts[sp]["cut"] += 1
                if p.get("is_bent_stem"):
                    n_bent += 1
            if intact_cm_sheet:
                by_sp_new[sp].append(max(intact_cm_sheet))
            if cat in old_ht_by_cat:
                by_sp_old[sp].append(old_ht_by_cat[cat])
            if len(sample_vis) < 12 and sum(1 for x in sample_vis if x[0] == sp) == 0 and preds:
                sample_vis.append((sp, cat, str(img_p), preds))

    sp_table = {}
    for sp in sorted(by_sp_counts.keys()):
        nw = by_sp_new.get(sp, [])
        ol = by_sp_old.get(sp, [])
        sp_table[sp] = {
            **dict(by_sp_counts[sp]),
            "new_max_stem_med_cm": round(float(np.median(nw)), 1) if nw else None,
            "new_max_stem_mean_cm": round(float(np.mean(nw)), 1) if nw else None,
            "old_geodesic_med_cm": round(float(np.median(ol)), 1) if ol else None,
        }

    # Render 300-DPI 12-sheet unseen reserve visual plate (12 distinct Eastern NA species!)
    fig, axes = plt.subplots(3, 4, figsize=(16, 15.5), dpi=300)
    axes_f = axes.ravel()
    for i, ax in enumerate(axes_f):
        if i >= len(sample_vis):
            ax.axis("off")
            continue
        sp, cat, ip_s, prs = sample_vis[i]
        rgb = cv2.cvtColor(cv2.imread(ip_s, cv2.IMREAD_COLOR), cv2.COLOR_BGR2RGB)
        ni = sum(1 for s in prs if int(s["cls"]) == 0); nc = len(prs) - ni
        _draw_stems_on_ax(ax, rgb, prs, f"{sp.replace('Packera ', 'P. ')} {cat} (I:{ni} C:{nc})")
    fig.suptitle(
        f"Untouched 114-Sheet Unseen Reserve ({n_sheets} readable): {n_intact} intact, {n_cut} cut, {n_bent} bent, {n_multi}/{n_sheets} multi-stem sheets (cm labels at apical meristem)",
        fontsize=10.5, fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out_plate, dpi=300)
    plt.close(fig)

    return {
        "n_readable_unseen_sheets": n_sheets,
        "total_intact_stems": n_intact,
        "total_cut_stems": n_cut,
        "total_bent_stems": n_bent,
        "multi_stem_sheets": n_multi,
        "by_species": sp_table,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Benchmark PackeraStemFieldNet v1 single models vs ensemble + unseen reserve.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--reserve-json", type=Path, default=DEFAULT_RESERVE)
    ap.add_argument("--models-dir", type=Path, default=DEFAULT_MODELS)
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--lm3-db", type=Path, default=DEFAULT_LM3_DB)
    ap.add_argument("--stem-map", type=Path, default=DEFAULT_STEM_MAP)
    args = ap.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    _tr, va_items = load_verified_split(args.pool_dir, args.reserve_json, val_frac=0.20)
    cn_m, cn_ck = _load_model(args.models_dir / "v1_convnext_small" / "best_stemfield.pt", device)
    rn_m, rn_ck = _load_model(args.models_dir / "v1_resnet50" / "best_stemfield.pt", device)
    in_h, in_w = int(cn_ck["in_h"]), int(cn_ck["in_w"])

    print(f"Precomputing TTA logits on {len(va_items)} held-out val sheets...", flush=True)
    cn_logits = {it["stem"]: predict_field_logits([cn_m], it["img_jpg"], device, in_h=in_h, in_w=in_w, tta_flip=True) for it in va_items}
    rn_logits = {it["stem"]: predict_field_logits([rn_m], it["img_jpg"], device, in_h=in_h, in_w=in_w, tta_flip=True) for it in va_items}
    ens_logits = {st: (0.5 * (cn_logits[st][0] + rn_logits[st][0]), cn_logits[st][1]) for st in cn_logits}

    results: Dict[str, Any] = {}
    pmaps: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    cfgs: Dict[str, Dict[str, float]] = {}
    for name, lmap in (("v1_convnext_small", cn_logits), ("v1_resnet50", rn_logits), ("v1_ensemble_5050", ens_logits)):
        ev, pmap, cfg = _sweep_thresholds(va_items, lmap)
        results[name], pmaps[name], cfgs[name] = ev, pmap, cfg
        print(
            f"  {name:<18} | Det F1={ev['stem_det']['f1']:.4f} (P={ev['stem_det']['precision']:.3f} R={ev['stem_det']['recall']:.3f}) | "
            f"Intact F1={ev['stem_intact']['f1']:.4f} Cut F1={ev['stem_cut']['f1']:.4f} | "
            f"MAE={ev['length_mae_cm']}cm Med={ev['length_median_ae_cm']}cm r={ev['length_pearson_r']} | "
            f"Base={ev['base_err_med_cm']}cm Apex={ev['apex_err_med_cm']}cm Bent={ev['bent_stem_acc']:.3f}",
            flush=True,
        )

    winner = max(results.keys(), key=lambda k: results[k]["stem_det"]["f1"] + 0.25 * results[k]["stem_cut"]["f1"])
    win_models = [cn_m, rn_m] if winner == "v1_ensemble_5050" else ([cn_m] if winner == "v1_convnext_small" else [rn_m])
    _render_val_plate(va_items, pmaps[winner], results[winner], winner, args.models_dir / "plate_val_stemfield_v1.png")

    print(f"Winner = {winner}; running unseen 114-sheet reserve audit...", flush=True)
    unseen_res = _evaluate_unseen_reserve(
        win_models, cfgs[winner], args.reserve_json, args.db, args.lm3_db, args.stem_map, device,
        args.models_dir / "plate_unseen_stemfield_v1.png", in_h=in_h, in_w=in_w,
    )

    out_summary = {"winner": winner, "val_comparison": results, "unseen_114_reserve": unseen_res}
    atomic_write_text(args.models_dir / "benchmark_stemfield_v1.json", json.dumps(out_summary, indent=2))
    print("Saved benchmark ->", args.models_dir / "benchmark_stemfield_v1.json", flush=True)


if __name__ == "__main__":
    main()
