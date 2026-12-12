#!/usr/bin/env python3
"""
Stage Round 5 Batch 1 all-class (`0..7`) whole-sheet annotation pool (`64` sheets)
for `plant_detector` (`yolo26x_det_1280`) directly from cached `r4b_soup50` detections
in `data/lm3_project/plantmatics/plantmatics.sqlite` + Floral Model A v2 corpus
distillation (`corpus_predictions.csv`), with a permanently frozen unseen test reserve
covering all 15 Eastern NA Packera species.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Set, Tuple

import cv2
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_text, open_sqlite_readonly

LM3_PLANT_CLASSES: Tuple[str, ...] = (
    "Leaf_WHOLE", "Leaf_PARTIAL", "Seed_Fruit_ONE", "Seed_Fruit_MANY",
    "Flower_ONE", "Flower_MANY", "Bud", "Roots", "Wood",
)
NAME_TO_CID: Dict[str, int] = {nm: i for i, nm in enumerate(LM3_PLANT_CLASSES)}
EASTERN_NA_15: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera dubia", "Packera glabella", "Packera indecora", "Packera millefolium",
    "Packera obovata", "Packera pauciflora", "Packera paupercula", "Packera plattensis",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_LM3_DB = PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite"
DEFAULT_STEM_MAP = PROJECT_ROOT / "data" / "lm3_project" / "stem_to_catalog.json"
DEFAULT_MODEL_A = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"
DEFAULT_R4_B1 = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch1"
DEFAULT_R4_B2 = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch2"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1"


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _safe_stem(species: str, catalog: str) -> str:
    sp = species.replace("Packera ", "P_").replace(" ", "_")
    cat = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in str(catalog).strip())
    return f"{sp}__{cat}"


def _norm_species(sp: str) -> str:
    s = str(sp or "").strip()
    return "Packera millefolium" if s == "Packera millefolia" else s


def _count_nested_lw_pairs(lw_boxes: List[Tuple[float, float, float, float]]) -> int:
    """Count inner Leaf_WHOLE boxes >= 70% contained inside a >= 1.6x larger Leaf_WHOLE box."""
    n = 0
    for i, a in enumerate(lw_boxes):
        aa = max((a[2] - a[0]) * (a[3] - a[1]), 1e-9)
        for j, b in enumerate(lw_boxes):
            if i == j:
                continue
            ba = max((b[2] - b[0]) * (b[3] - b[1]), 1e-9)
            if ba < 1.6 * aa:
                continue
            iw = max(0.0, min(a[2], b[2]) - max(a[0], b[0]))
            ih = max(0.0, min(a[3], b[3]) - max(a[1], b[1]))
            if (iw * ih) / aa >= 0.70:
                n += 1
                break
    return n


def _load_r4_exclusions(r4_b1: Path, r4_b2: Path) -> Tuple[Set[str], Dict[str, List[Dict[str, str]]]]:
    r4_annotated: Set[str] = set()
    for bdir in (r4_b1, r4_b2):
        mp = bdir / "manifest.json"
        if mp.is_file():
            for s in json.loads(mp.read_text(encoding="utf-8")).get("sheets", []):
                r4_annotated.add(str(s["catalogNumber"]).strip())
    frozen_reserve: Dict[str, List[Dict[str, str]]] = {}
    rp = r4_b1 / "unseen_test_reserve.json"
    if rp.is_file():
        for sp_k, items in json.loads(rp.read_text(encoding="utf-8")).items():
            frozen_reserve[_norm_species(sp_k)] = list(items)
    return r4_annotated, frozen_reserve


def _resolve_img_path(working_path: Optional[str], original_path: Optional[str], raw_ip: Optional[str]) -> Optional[Path]:
    for cand_s in (working_path, original_path, raw_ip):
        if not cand_s:
            continue
        for p in (Path(str(cand_s)), PROJECT_ROOT / str(cand_s)):
            if p.is_file():
                return p
    return None


def _write_yolo_lines(boxes: List[Dict[str, Any]]) -> str:
    lines: List[str] = []
    for b in boxes:
        x1, y1 = float(np.clip(b["x1"], 0.0, 1.0)), float(np.clip(b["y1"], 0.0, 1.0))
        x2, y2 = float(np.clip(b["x2"], 0.0, 1.0)), float(np.clip(b["y2"], 0.0, 1.0))
        bw, bh = x2 - x1, y2 - y1
        if bw < 0.002 or bh < 0.002:
            continue
        lines.append(f"{int(b['cls'])} {0.5 * (x1 + x2):.6f} {0.5 * (y1 + y2):.6f} {bw:.6f} {bh:.6f}")
    return "\n".join(lines) + ("\n" if lines else "")


def _distill_sheet_boxes(
    raw_dets: List[Tuple[int, int, str, float, float, float, float, float]],
    w: float,
    h: float,
    ma_by_did: Dict[int, Tuple[str, float]],
    *,
    drop_junk_conf: float = 0.72,
    relabel_bud_conf: float = 0.65,
    relabel_fruit_conf: float = 0.65,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, int]]:
    """Build raw R4b boxes, Model-A-distilled R5 initial boxes, and auto-dropped ghost boxes."""
    raw_boxes, init_boxes, dropped_ghosts = [], [], []
    fl_cys = [
        0.5 * (y1 + y2) / max(h, 1.0)
        for _d, _c, cn, _cf, _x1, y1, _x2, y2 in raw_dets
        if cn in ("Flower_ONE", "Flower_MANY", "Seed_Fruit_ONE", "Seed_Fruit_MANY")
    ]
    is_upright = (len(fl_cys) == 0) or (float(np.median(fl_cys)) <= 0.55)
    stats = {"auto_dropped_junk": 0, "auto_bud": 0, "auto_fruit": 0, "aerial_root_suspects": 0}

    for did, cid_raw, cn, cf, x1, y1, x2, y2 in raw_dets:
        cid = NAME_TO_CID.get(cn, int(cid_raw))
        nx1, ny1 = round(float(np.clip(x1 / max(w, 1.0), 0.0, 1.0)), 6), round(float(np.clip(y1 / max(h, 1.0), 0.0, 1.0)), 6)
        nx2, ny2 = round(float(np.clip(x2 / max(w, 1.0), 0.0, 1.0)), 6), round(float(np.clip(y2 / max(h, 1.0), 0.0, 1.0)), 6)
        if (nx2 - nx1) < 0.002 or (ny2 - ny1) < 0.002:
            continue
        base_rec = {"cls": cid, "x1": nx1, "y1": ny1, "x2": nx2, "y2": ny2, "conf": round(float(cf), 3), "src": "r4b"}
        raw_boxes.append(dict(base_rec))

        if cid in (2, 4, 6) and did in ma_by_did:
            pred_cls, pred_conf = ma_by_did[did]
            if pred_cls == "not_single_head" and pred_conf >= drop_junk_conf:
                dropped_ghosts.append({**base_rec, "src": "ma_dropped_junk", "ma_conf": round(pred_conf, 3)})
                stats["auto_dropped_junk"] += 1
                continue
            if pred_cls == "bud" and pred_conf >= relabel_bud_conf:
                init_boxes.append({**base_rec, "cls": 6, "src": "ma_bud", "ma_conf": round(pred_conf, 3)})
                stats["auto_bud"] += 1
                continue
            if pred_cls == "fruiting_pappus" and pred_conf >= relabel_fruit_conf:
                init_boxes.append({**base_rec, "cls": 2, "src": "ma_fruit", "ma_conf": round(pred_conf, 3)})
                stats["auto_fruit"] += 1
                continue

        rec = dict(base_rec)
        if cid == 7 and is_upright and (0.5 * (ny1 + ny2)) < 0.40:
            rec["flag"] = "aerial_root_suspect"
            stats["aerial_root_suspects"] += 1
        init_boxes.append(rec)
    return raw_boxes, init_boxes, dropped_ghosts, stats


def _render_preview_worker(task: Tuple[str, str, int]) -> Tuple[str, bool, int, int]:
    """Resize and write one preview JPEG cleanly on a worker thread (`cv2.setNumThreads(1)`)."""
    cv2.setNumThreads(1)
    src_s, dst_s, max_side = task
    bgr = cv2.imread(src_s, cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0:
        return dst_s, False, 0, 0
    h, w = bgr.shape[:2]
    scale = min(1.0, float(max_side) / float(max(h, w)))
    vis = cv2.resize(bgr, (int(round(w * scale)), int(round(h * scale))), interpolation=cv2.INTER_AREA) if scale < 1.0 else bgr
    return dst_s, bool(cv2.imwrite(dst_s, vis, [int(cv2.IMWRITE_JPEG_QUALITY), 92])), w, h


def _load_candidates(
    db_path: Path, lm3_db_path: Path, stem_map_path: Path, ma_by_did: Dict[int, Tuple[str, float]],
) -> Dict[str, List[Dict[str, Any]]]:
    pcon = open_sqlite_readonly(db_path)
    v_meta = {
        str(cat).strip(): (_norm_species(sp), str(ip or "").strip())
        for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE species_standardized IS NOT NULL;").fetchall()
    }
    pcon.close()

    s2c_raw = json.loads(stem_map_path.read_text(encoding="utf-8")) if stem_map_path.is_file() else {}
    s2c = {k: (v if isinstance(v, str) else str(v.get("catalogNumber") or k)) for k, v in s2c_raw.items()}

    lcon = open_sqlite_readonly(lm3_db_path)
    spec_rows = lcon.execute(
        "SELECT specimen_id, image_stem, original_path, working_path, width, height, original_width, original_height FROM specimen ORDER BY specimen_id;"
    ).fetchall()
    dets_by_sid: Dict[int, List[Tuple[int, int, str, float, float, float, float, float]]] = defaultdict(list)
    for row in lcon.execute("SELECT specimen_id, detection_id, cls_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0;").fetchall():
        dets_by_sid[int(row[0])].append((int(row[1]), int(row[2]), str(row[3]), float(row[4] or 0.0), float(row[5]), float(row[6]), float(row[7]), float(row[8])))
    lcon.close()

    by_sp_all: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    ena_set = set(EASTERN_NA_15)
    for sid, stem, orig_p, work_p, w, h, ow, oh in spec_rows:
        cat = s2c.get(str(stem), str(stem)).strip()
        vm = v_meta.get(cat) or v_meta.get(str(stem).strip())
        if not vm or vm[0] not in ena_set:
            continue
        sp, raw_ip = vm
        img_p = _resolve_img_path(work_p, orig_p, raw_ip)
        if img_p is None or int(w or 0) < 600 or int(h or 0) < 600:
            continue
        dets, wf, hf = dets_by_sid.get(int(sid), []), float(w), float(h)
        cnt = Counter(NAME_TO_CID.get(d[2], d[1]) for d in dets)
        lw_norm = [(d[4] / wf, d[5] / hf, d[6] / wf, d[7] / hf) for d in dets if NAME_TO_CID.get(d[2], d[1]) == 0]
        fl_cys = [0.5 * (d[5] + d[7]) / hf for d in dets if NAME_TO_CID.get(d[2], d[1]) in (2, 3, 4, 5)]
        is_upright = (len(fl_cys) == 0) or (float(np.median(fl_cys)) <= 0.55)
        n_aerial_rt = sum(1 for d in dets if NAME_TO_CID.get(d[2], d[1]) == 7 and is_upright and (0.5 * (d[5] + d[7]) / hf) < 0.40)
        n_ma_junk = n_ma_bud = n_ma_fruit = 0
        for d in dets:
            if d[0] in ma_by_did:
                pc, pcf = ma_by_did[d[0]]
                if pc == "not_single_head" and pcf >= 0.65:
                    n_ma_junk += 1
                elif pc == "bud" and pcf >= 0.65:
                    n_ma_bud += 1
                elif pc == "fruiting_pappus" and pcf >= 0.65:
                    n_ma_fruit += 1
        by_sp_all[sp].append({
            "specimen_id": int(sid), "catalogNumber": cat, "species": sp, "img_path": str(img_p),
            "orig_path": str(_resolve_img_path(None, orig_p, raw_ip) or img_p),
            "w": int(w), "h": int(h), "orig_w": int(ow or w), "orig_h": int(oh or h), "dets": dets,
            "n_lw": cnt[0], "n_lp": cnt[1], "n_fr1": cnt[2], "n_frn": cnt[3], "n_fl1": cnt[4], "n_fln": cnt[5],
            "n_bud": cnt[6], "n_rt": cnt[7], "n_nested_lw": _count_nested_lw_pairs(lw_norm),
            "n_aerial_rt": n_aerial_rt, "n_ma_junk": n_ma_junk, "n_ma_bud": n_ma_bud, "n_ma_fruit": n_ma_fruit,
            "junk_frac": float(n_ma_junk) / float(max(cnt[4] + cnt[2], 1)),
        })
    return by_sp_all


def _select_r5_sheets(avail_by_sp: Dict[str, List[Dict[str, Any]]]) -> List[Dict[str, Any]]:
    picked: List[Dict[str, Any]] = []
    used: Set[str] = set()

    def _take(sp: str, n_need: int, reason: str, pred_fn, score_fn) -> None:
        pool = [c for c in avail_by_sp.get(sp, []) if c["catalogNumber"] not in used and pred_fn(c)]
        pool.sort(key=lambda c: (-score_fn(c), _stable_hash(f"r5_pick|{reason}|{c['catalogNumber']}")))
        for c in pool[:n_need]:
            picked.append({**c, "reason_selected": reason})
            used.add(c["catalogNumber"])

    # Bucket A: Dense/junk-heavy Flower_ONE & Flower_MANY-only corymbs (22 sheets)
    _take("Packera dubia", 4, "dubia_dense_junk_corymb", lambda c: c["n_fl1"] >= 4 and c["junk_frac"] >= 0.55, lambda c: c["n_ma_junk"] + 2.0 * c["n_fln"])
    _take("Packera dubia", 4, "dubia_flmany_starved", lambda c: c["n_fln"] >= 1 and c["n_fl1"] <= 2, lambda c: c["n_fln"] * 3.0 - c["n_fl1"])
    _take("Packera pauciflora", 3, "discoid_dense_corymb", lambda c: (c["n_fln"] >= 1 or c["n_fl1"] >= 3), lambda c: c["n_ma_junk"] + c["n_ma_fruit"] + c["n_fln"])
    _take("Packera plattensis", 3, "dense_corymb_junk", lambda c: c["n_fl1"] >= 4 and (c["junk_frac"] >= 0.45 or c["n_fln"] >= 2), lambda c: c["n_ma_junk"] + c["n_fln"])
    _take("Packera antennariifolia", 2, "flmany_or_junk_corymb", lambda c: c["n_fln"] >= 1 and (c["n_fl1"] <= 3 or c["junk_frac"] >= 0.40), lambda c: c["n_fln"] * 2 + c["n_ma_junk"])
    _take("Packera paupercula", 2, "flmany_only_corymb", lambda c: c["n_fln"] >= 1 and c["n_fl1"] == 0, lambda c: c["n_fln"] * 3 + c["n_lw"])
    _take("Packera glabella", 2, "flmany_only_corymb", lambda c: c["n_fln"] >= 2 and c["n_fl1"] <= 1, lambda c: c["n_fln"] * 2 - c["n_fl1"])
    _take("Packera anonyma", 2, "congested_corymb_junk", lambda c: c["n_fl1"] >= 8 and c["junk_frac"] >= 0.45, lambda c: c["n_ma_junk"] + c["n_fln"])

    # Bucket B: Bud-rich & Fruiting-pappus-rich sheets to revive cid=6 (Bud) & cid=2/3 (Seed_Fruit) (16 sheets)
    for sp, nq in (("Packera obovata", 3), ("Packera aurea", 3), ("Packera indecora", 2), ("Packera pauciflora", 1), ("Packera tampicana", 2), ("Packera anonyma", 2), ("Packera schweinitziana", 1), ("Packera crawfordii", 1), ("Packera serpenticola", 1)):
        min_bf = 1 if sp == "Packera serpenticola" else 3
        _take(sp, nq, "bud_and_fruiting_rich", lambda c, m=min_bf: (c["n_ma_bud"] + c["n_ma_fruit"]) >= m, lambda c: 1.4 * min(c["n_ma_fruit"], 10) + min(c["n_ma_bud"], 10) + 2.0 * (c["n_ma_fruit"] > 0 and c["n_ma_bud"] > 0))

    # Bucket C1: Missing-root flowering sheets (9 sheets)
    for sp, nq in (("Packera glabella", 2), ("Packera dubia", 2), ("Packera aurea", 1), ("Packera anonyma", 1), ("Packera obovata", 1), ("Packera crawfordii", 1), ("Packera antennariifolia", 1)):
        _take(sp, nq, "missing_root_flowering", lambda c: c["n_rt"] == 0 and (c["n_fl1"] + c["n_fln"]) >= 2 and c["n_lw"] >= 2, lambda c: c["n_fl1"] + c["n_fln"] * 2 + c["n_lw"])

    # Bucket C2: Aerial-root false-positive sheets on upright specimens (9 sheets)
    for sp, nq in (("Packera anonyma", 2), ("Packera schweinitziana", 2), ("Packera indecora", 1), ("Packera glabella", 1), ("Packera dubia", 1), ("Packera aurea", 1), ("Packera paupercula", 1)):
        _take(sp, nq, "aerial_root_fp_upright", lambda c: c["n_aerial_rt"] >= 1 and (c["n_fl1"] + c["n_fln"]) >= 2, lambda c: c["n_aerial_rt"] * 4 + c["n_rt"])

    # Bucket D: Residual dissected P. millefolium & nested P. tampicana leaf hard tails (8 sheets)
    _take("Packera millefolium", 5, "dissected_millefolium_tail", lambda c: c["n_lp"] >= 2, lambda c: (5 - min(c["n_lw"], 5)) * 3 + c["n_lp"] + c["n_fl1"] + c["n_fln"])
    _take("Packera tampicana", 3, "nested_sublobe_tampicana", lambda c: c["n_nested_lw"] >= 1 or c["n_lp"] >= 6, lambda c: c["n_nested_lw"] * 5 + c["n_lp"])
    return picked


def stage_r5_batch1(
    db_path: Path, lm3_db_path: Path, stem_map_path: Path, model_a_csv: Path,
    r4_b1: Path, r4_b2: Path, out_dir: Path, *, max_preview_side: int = 2200, workers: Optional[int] = None,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    img_dir, raw_dir, init_dir, meta_dir, ver_dir = (
        out_dir / "images", out_dir / "labels_r4b_raw", out_dir / "labels_r5_init",
        out_dir / "labels_r5_meta", out_dir / "labels_verified",
    )
    for d in (img_dir, raw_dir, init_dir, meta_dir, ver_dir):
        d.mkdir(parents=True, exist_ok=True)

    r4_annotated, frozen_reserve = _load_r4_exclusions(r4_b1, r4_b2)
    frozen_cats = {str(it["catalogNumber"]).strip() for items in frozen_reserve.values() for it in items}
    ma_df = pd.read_csv(model_a_csv, usecols=["detection_id", "pred_class", "pred_conf"])
    ma_by_did = dict(zip(ma_df["detection_id"].astype(int).tolist(), zip(ma_df["pred_class"].astype(str).tolist(), ma_df["pred_conf"].astype(float).tolist())))
    by_sp_all = _load_candidates(db_path, lm3_db_path, stem_map_path, ma_by_did)

    # Freeze unseen reserve for the 9 Eastern NA species not yet in R4 reserve
    for sp in EASTERN_NA_15:
        if sp in frozen_reserve:
            continue
        cands = [c for c in by_sp_all.get(sp, []) if c["catalogNumber"] not in r4_annotated and c["catalogNumber"] not in frozen_cats]
        cands.sort(key=lambda c: _stable_hash(f"r5_reserve_v1|{sp}|{c['catalogNumber']}"))
        n_res = min(5, max(2, len(cands) // 6)) if len(cands) >= 12 else min(2, len(cands) // 4)
        chosen_res = cands[:n_res]
        frozen_reserve[sp] = [{"catalogNumber": c["catalogNumber"], "image_path": c["orig_path"]} for c in chosen_res]
        frozen_cats.update(c["catalogNumber"] for c in chosen_res)

    avail_by_sp = {sp: [c for c in recs if c["catalogNumber"] not in frozen_cats and c["catalogNumber"] not in r4_annotated] for sp, recs in by_sp_all.items()}
    picked = _select_r5_sheets(avail_by_sp)

    eff_workers = resolve_max_workers(default=workers, cap=16)
    render_tasks: List[Tuple[str, str, int]] = []
    for item in picked:
        item["stem"] = _safe_stem(item["species"], item["catalogNumber"])
        render_tasks.append((item["img_path"], str(img_dir / f"{item['stem']}.jpg"), max_preview_side))

    with ThreadPoolExecutor(max_workers=eff_workers) as pool:
        render_results = list(pool.map(_render_preview_worker, render_tasks))

    manifest_sheets: List[Dict[str, Any]] = []
    tot_stats: Counter[str] = Counter()
    for item, (_dst, ok, _pw, _ph) in zip(picked, render_results):
        if not ok:
            continue
        stem = item["stem"]
        raw_b, init_b, ghosts, dstats = _distill_sheet_boxes(item["dets"], float(item["w"]), float(item["h"]), ma_by_did)
        for k, v in dstats.items():
            tot_stats[k] += v
        atomic_write_text(raw_dir / f"{stem}.txt", _write_yolo_lines(raw_b))
        atomic_write_text(init_dir / f"{stem}.txt", _write_yolo_lines(init_b))
        atomic_write_text(meta_dir / f"{stem}.json", json.dumps({"init_boxes": init_b, "raw_boxes": raw_b, "dropped_ghosts": ghosts, "distill_stats": dstats}, indent=2))
        cls_cnt = Counter(int(b["cls"]) for b in init_b)
        manifest_sheets.append({
            "stem": stem, "species": item["species"], "catalogNumber": item["catalogNumber"],
            "source_image_path": item["orig_path"], "working_image_path": item["img_path"],
            "preview_image": f"images/{stem}.jpg", "orig_w": item["orig_w"], "orig_h": item["orig_h"],
            "work_w": item["w"], "work_h": item["h"], "reason_selected": item["reason_selected"],
            "init_counts": {str(cid): int(cls_cnt[cid]) for cid in range(8)}, "distill_stats": dstats, "status": "pending",
        })

    atomic_write_text(out_dir / "unseen_test_reserve.json", json.dumps(frozen_reserve, indent=2, sort_keys=True))
    atomic_write_text(out_dir / "manifest.json", json.dumps({
        "batch": "packera_det_r5_batch1", "init_source": "r4b_soup50 + floral_model_a_v2_distilled",
        "classes": list(LM3_PLANT_CLASSES), "n_sheets": len(manifest_sheets),
        "distill_totals": dict(tot_stats), "sheets": manifest_sheets,
    }, indent=2))
    print(f"Staged {len(manifest_sheets)} Round 5 Batch 1 sheets -> {out_dir}")
    print(f"Frozen unseen test reserve: {sum(len(v) for v in frozen_reserve.values())} sheets across {len(frozen_reserve)} species")
    print(f"Model A distillation pre-cleanup: {dict(tot_stats)}")
    print("By failure bucket:", dict(sorted(Counter(s["reason_selected"] for s in manifest_sheets).items())))
    print("By species:", dict(sorted(Counter(s["species"] for s in manifest_sheets).items())))


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage Round 5 all-class Packera plant_detector pool.")
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--lm3-db", type=Path, default=DEFAULT_LM3_DB)
    ap.add_argument("--stem-map", type=Path, default=DEFAULT_STEM_MAP)
    ap.add_argument("--model-a-csv", type=Path, default=DEFAULT_MODEL_A)
    ap.add_argument("--r4-batch1", type=Path, default=DEFAULT_R4_B1)
    ap.add_argument("--r4-batch2", type=Path, default=DEFAULT_R4_B2)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--max-preview-side", type=int, default=2200)
    ap.add_argument("-j", "--threads", type=int, default=None)
    args = ap.parse_args()
    stage_r5_batch1(
        args.db, args.lm3_db, args.stem_map, args.model_a_csv, args.r4_batch1, args.r4_batch2, args.out_dir,
        max_preview_side=args.max_preview_side, workers=args.threads,
    )


if __name__ == "__main__":
    main()
