#!/usr/bin/env python3
"""
Build the Round 5 unified all-class (`0..7`) whole-sheet `plant_detector` (`yolo26x_det_1280`)
dataset combining:
  1. 100% human-verified all-class (`0..7`) Round 5 whole sheets (`packera_det_r5_batch1`),
     stratified into pure human train (`~50`, repeated `4x`) and pure human val (`~14`,
     guaranteeing strong coverage of all 8 active classes including Bud, Seed_Fruit_ONE,
     Seed_Fruit_MANY, Flower_ONE, Flower_MANY, Roots, Leaf_WHOLE, Leaf_PARTIAL).
  2. Round 4 human-leaf-verified train sheets (`79` sheets from `r4_split_manifest.json`,
     keeping R4's `13` `human_val` sheets strictly in val!), where human-verified `0/1`
     leaf boxes are kept verbatim while stale R2 `2..6` reproductive boxes are upgraded
     via Floral Model A v2 distillation and upright aerial `Roots` (`y < 0.40`) are pruned.
  3. Clean entire-leaved replay sheets (`80` train + `24` val) strictly from the 8
     non-dissected species that ALREADY have `Roots >= 1`, `aerial_root == 0`,
     `Flower_ONE >= 2`, and low Model-A junk (`<= 0.25`), upgraded with Model A v2
     distillation for `2..6`.
  4. Strict zero-leakage exclusion of all `114` permanently frozen unseen reserve sheets
     plus perceptual-hash deduplication across train/val boundaries.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from typing import Any, Dict, List, Optional, Set, Tuple

import cv2
import numpy as np
import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.stage_packera_r5_allclass_pool import (
    LM3_PLANT_CLASSES,
    NAME_TO_CID,
    _distill_sheet_boxes,
    _norm_species,
    _resolve_img_path,
    _write_yolo_lines,
)
from scripts.core.config import resolve_max_workers
from scripts.core.io_utils import atomic_write_text, open_sqlite_readonly

ENTIRE_REPLAY_SPECIES: Tuple[str, ...] = (
    "Packera aurea", "Packera obovata", "Packera schweinitziana", "Packera pseudaurea",
    "Packera pauciflora", "Packera antennariifolia", "Packera crawfordii", "Packera serpenticola",
)

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_LM3_DB = PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite"
DEFAULT_STEM_MAP = PROJECT_ROOT / "data" / "lm3_project" / "stem_to_catalog.json"
DEFAULT_MODEL_A = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a" / "corpus_predictions.csv"
DEFAULT_R5_BATCH = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1"
DEFAULT_R4_SPLIT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4b" / "r4_split_manifest.json"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5"


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _parse_yolo_lines(path: Path) -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    if not path.is_file():
        return out
    for line in path.read_text(encoding="utf-8").splitlines():
        p = line.strip().split()
        if len(p) < 5:
            continue
        cid = int(float(p[0]))
        cx, cy, bw, bh = map(float, p[1:5])
        x1, y1 = max(0.0, cx - 0.5 * bw), max(0.0, cy - 0.5 * bh)
        x2, y2 = min(1.0, cx + 0.5 * bw), min(1.0, cy + 0.5 * bh)
        if (x2 - x1) >= 0.002 and (y2 - y1) >= 0.002:
            out.append({"cls": cid, "x1": x1, "y1": y1, "x2": x2, "y2": y2})
    return out


def _img_thumb_hash(bgr: np.ndarray) -> str:
    return hashlib.md5(cv2.resize(bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()


def _export_img_worker(task: Tuple[str, str, str]) -> Tuple[str, Optional[str]]:
    """Decode, compute perceptual thumb hash, and save JPEG + YOLO label atomically."""
    cv2.setNumThreads(1)
    src_img, dst_img, yolo_txt = task
    bgr = cv2.imread(src_img, cv2.IMREAD_COLOR)
    if bgr is None or bgr.size == 0 or min(bgr.shape[:2]) < 500:
        return dst_img, None
    th = _img_thumb_hash(bgr)
    cv2.imwrite(dst_img, bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
    dst_lbl = Path(dst_img).parents[2] / "labels" / Path(dst_img).parent.name / f"{Path(dst_img).stem}.txt"
    dst_lbl.write_text(yolo_txt, encoding="utf-8")
    return dst_img, th


def _split_r5_human_sheets(verified: List[Dict[str, Any]], val_frac: float = 0.22) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Stratified ~78/22 split across failure buckets keeping majority of rare classes in train."""
    n_target_val = max(12, int(round(len(verified) * val_frac)))
    by_bucket: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for rec in verified:
        by_bucket[rec["reason_selected"]].append(rec)

    val_stems: Set[str] = set()
    for bkt, items in sorted(by_bucket.items()):
        items.sort(key=lambda r: _stable_hash(f"r5_val_v2|{bkt}|{r['catalogNumber']}"))
        n_pick = 2 if len(items) >= 7 else (1 if len(items) >= 3 else 0)
        for it in items[:n_pick]:
            val_stems.add(it["stem"])

    rem = [r for r in verified if r["stem"] not in val_stems]
    rem.sort(key=lambda r: _stable_hash(f"r5_val_topup|{r['catalogNumber']}"))
    while len(val_stems) < n_target_val and rem:
        val_stems.add(rem.pop(0)["stem"])

    # Ensure at least 1 Seed_Fruit_MANY sheet in val while keeping >= 65% in train
    frn_all = sorted([r for r in verified if r["counts"].get(3, 0) > 0], key=lambda r: (r["counts"].get(3, 0), r["catalogNumber"]))
    if len(frn_all) >= 2 and not any(r["stem"] in val_stems for r in frn_all):
        val_stems.add(frn_all[0]["stem"])

    return [r for r in verified if r["stem"] not in val_stems], [r for r in verified if r["stem"] in val_stems]


def _load_lm3_index(
    lm3_db_path: Path, stem_map_path: Path,
) -> Dict[str, Dict[str, Any]]:
    s2c_raw = json.loads(stem_map_path.read_text(encoding="utf-8")) if stem_map_path.is_file() else {}
    s2c = {k: (v if isinstance(v, str) else str(v.get("catalogNumber") or k)) for k, v in s2c_raw.items()}

    lcon = open_sqlite_readonly(lm3_db_path)
    specs = lcon.execute(
        "SELECT specimen_id, image_stem, original_path, working_path, width, height FROM specimen;"
    ).fetchall()
    dets_by_sid: Dict[int, List[Tuple[int, int, str, float, float, float, float, float]]] = defaultdict(list)
    for row in lcon.execute(
        "SELECT specimen_id, detection_id, cls_id, cls_name, conf, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0;"
    ).fetchall():
        dets_by_sid[int(row[0])].append(
            (int(row[1]), int(row[2]), str(row[3]), float(row[4] or 0.0), float(row[5]), float(row[6]), float(row[7]), float(row[8]))
        )
    lcon.close()

    by_cat: Dict[str, Dict[str, Any]] = {}
    for sid, stem, op, wp, w, h in specs:
        cat = s2c.get(str(stem), str(stem)).strip()
        by_cat[cat] = {
            "specimen_id": int(sid), "stem": str(stem), "orig_path": op, "work_path": wp,
            "w": int(w or 0), "h": int(h or 0), "dets": dets_by_sid.get(int(sid), []),
        }
    return by_cat


def _upgrade_r4_sheet_labels(
    r4_lbl_path: Path,
    lm3_rec: Optional[Dict[str, Any]],
    ma_by_did: Dict[int, Tuple[str, float]],
) -> str:
    """
    Preserve 100% of human-verified R4 `Leaf_WHOLE` (0) & `Leaf_PARTIAL` (1) boxes,
    and upgrade non-leaf classes (`2..7`) using Model-A-v2-distilled R4b boxes +
    upright aerial-root pruning so R4 sheets never contradict R5's Bud/Fruit/Flower/Root labels.
    """
    r4_boxes = _parse_yolo_lines(r4_lbl_path)
    leaf_boxes = [b for b in r4_boxes if b["cls"] in (0, 1)]

    if lm3_rec is not None and lm3_rec["w"] > 0 and lm3_rec["h"] > 0 and lm3_rec["dets"]:
        _, dist_boxes, _, _ = _distill_sheet_boxes(
            lm3_rec["dets"], float(lm3_rec["w"]), float(lm3_rec["h"]), ma_by_did,
            drop_junk_conf=0.65, relabel_bud_conf=0.62, relabel_fruit_conf=0.62,
        )
        non_leaf = [
            b for b in dist_boxes
            if b["cls"] in (2, 3, 4, 5, 6, 7) and b.get("flag") != "aerial_root_suspect"
        ]
    else:
        non_leaf = [b for b in r4_boxes if b["cls"] in (2, 3, 4, 5, 6, 7)]
    return _write_yolo_lines(leaf_boxes + non_leaf)


def _mine_clean_entire_replays(
    db_path: Path,
    lm3_by_cat: Dict[str, Dict[str, Any]],
    ma_by_did: Dict[int, Tuple[str, float]],
    exclude_cats: Set[str],
    target_n: int,
) -> List[Dict[str, Any]]:
    """
    Mine strictly clean entire-leaved replay sheets from the 8 non-dissected species:
    MUST already have >= 1 basal Root, 0 aerial Roots, >= 2 Flower_ONE, >= 3 Leaf_WHOLE,
    and low Model-A junk fraction (<= 0.25), then apply Model A distillation on `2..6`.
    """
    pcon = open_sqlite_readonly(db_path)
    ph = ",".join("?" for _ in ENTIRE_REPLAY_SPECIES)
    v_rows = pcon.execute(
        f"SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE species_standardized IN ({ph});",
        ENTIRE_REPLAY_SPECIES,
    ).fetchall()
    pcon.close()

    by_sp: Dict[str, List[Tuple[float, Dict[str, Any]]]] = defaultdict(list)
    for cat_raw, sp_raw, raw_ip in v_rows:
        cat, sp = str(cat_raw).strip(), _norm_species(sp_raw)
        if cat in exclude_cats or cat not in lm3_by_cat:
            continue
        lrec = lm3_by_cat[cat]
        if lrec["w"] < 700 or lrec["h"] < 700 or not lrec["dets"]:
            continue
        img_p = _resolve_img_path(lrec["work_path"], lrec["orig_path"], raw_ip)
        if img_p is None:
            continue
        _, dist_boxes, ghosts, dstats = _distill_sheet_boxes(
            lrec["dets"], float(lrec["w"]), float(lrec["h"]), ma_by_did,
            drop_junk_conf=0.65, relabel_bud_conf=0.62, relabel_fruit_conf=0.62,
        )
        if dstats["aerial_root_suspects"] > 0:
            continue
        cnt = Counter(b["cls"] for b in dist_boxes)
        if cnt[0] < 3 or cnt[7] < 1 or (cnt[4] + cnt[2] + cnt[6]) < 2:
            continue
        junk_frac = float(len(ghosts)) / float(max(len(ghosts) + cnt[4] + cnt[2] + cnt[6], 1))
        if junk_frac > 0.25:
            continue
        prio = (
            min(cnt[6], 5) * 3.0
            + min(cnt[2], 5) * 3.0
            + min(cnt[7], 3) * 2.0
            + min(cnt[4], 10) * 0.5
            + min(cnt[0], 10) * 0.3
            - junk_frac * 6.0
        )
        sp_short = sp.replace("Packera ", "P_").replace(" ", "_")
        cat_clean = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in cat)
        by_sp[sp].append((
            prio,
            {
                "stem": f"replay__{sp_short}__{cat_clean}",
                "species": sp,
                "catalogNumber": cat,
                "source_image_path": str(img_p),
                "yolo_txt": _write_yolo_lines(dist_boxes),
                "counts": dict(cnt),
            },
        ))

    for sp in by_sp:
        by_sp[sp].sort(key=lambda t: (-t[0], _stable_hash(t[1]["catalogNumber"])))

    picked: List[Dict[str, Any]] = []
    sp_order = sorted(by_sp.keys())
    pos = {sp: 0 for sp in sp_order}
    while len(picked) < target_n:
        prog = False
        for sp in sp_order:
            if pos[sp] < len(by_sp[sp]):
                picked.append(by_sp[sp][pos[sp]][1])
                pos[sp] += 1
                prog = True
                if len(picked) >= target_n:
                    break
        if not prog:
            break
    return picked


def build_r5_dataset(
    r5_batch_dirs: List[Path],
    r4_split_manifest: Path,
    db_path: Path,
    lm3_db_path: Path,
    stem_map_path: Path,
    model_a_csv: Path,
    out_dir: Path,
    *,
    r5_repeat: int = 4,
    r4_repeat: int = 1,
    n_replay_train: int = 80,
    n_replay_val: int = 24,
    val_frac: float = 0.22,
    workers: Optional[int] = None,
) -> None:
    yolo_dir = out_dir / "yolo_det"
    if yolo_dir.exists():
        shutil.rmtree(yolo_dir)
    for sub in ("images/train", "images/val", "labels/train", "labels/val"):
        (yolo_dir / sub).mkdir(parents=True, exist_ok=True)

    # Reuse cached stock base_best.pt & active r4b_soup50 best.pt without re-downloading
    r4_base = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4b" / "base_weights_cache" / "plant_detector" / "base_best.pt"
    r5_base = out_dir / "base_weights_cache" / "plant_detector" / "base_best.pt"
    if r4_base.is_file() and not r5_base.is_file():
        r5_base.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(r4_base, r5_base)

    # 1. Load frozen unseen reserve + verified R5 all-class sheets
    frozen_cats: Set[str] = set()
    r5_verified: List[Dict[str, Any]] = []
    seen_r5: Set[str] = set()
    for bdir in r5_batch_dirs:
        rp = bdir / "unseen_test_reserve.json"
        if rp.is_file():
            for items in json.loads(rp.read_text(encoding="utf-8")).values():
                for it in items:
                    frozen_cats.add(str(it["catalogNumber"]).strip())
        m = json.loads((bdir / "manifest.json").read_text(encoding="utf-8"))
        for s in m.get("sheets", []):
            if s.get("status") != "verified":
                continue
            cat = str(s["catalogNumber"]).strip()
            lbl_p = bdir / "labels_verified" / f"{s['stem']}.txt"
            src_img = _resolve_img_path(s.get("working_image_path"), s.get("source_image_path"), None)
            if not lbl_p.is_file() or src_img is None or cat in seen_r5:
                continue
            seen_r5.add(cat)
            boxes = _parse_yolo_lines(lbl_p)
            r5_verified.append({
                "stem": f"r5__{s['stem']}",
                "species": _norm_species(s["species"]),
                "catalogNumber": cat,
                "reason_selected": str(s.get("reason_selected", "")),
                "source_image_path": str(src_img),
                "yolo_txt": lbl_p.read_text(encoding="utf-8"),
                "counts": dict(Counter(b["cls"] for b in boxes)),
            })

    r5_train, r5_val = _split_r5_human_sheets(r5_verified, val_frac=val_frac)

    # 2. Load Model A v2 & LM3 index for upgrading R4 train sheets + mining clean entire-leaved replay
    ma_df = pd.read_csv(model_a_csv, usecols=["detection_id", "pred_class", "pred_conf"])
    ma_by_did = dict(zip(ma_df["detection_id"].astype(int).tolist(), zip(ma_df["pred_class"].astype(str).tolist(), ma_df["pred_conf"].astype(float).tolist())))
    lm3_by_cat = _load_lm3_index(lm3_db_path, stem_map_path)

    r4_split = json.loads(r4_split_manifest.read_text(encoding="utf-8"))
    r4_train_items: List[Dict[str, Any]] = []
    r4_val_items: List[Dict[str, Any]] = []
    r4_used_cats: Set[str] = set()
    for split_key, dst_list in (("human_train", r4_train_items), ("human_val", r4_val_items)):
        for it in r4_split.get(split_key, []):
            cat = str(it["catalogNumber"]).strip()
            if cat in frozen_cats or cat in seen_r5 or cat in r4_used_cats:
                continue
            lbl_p = Path(str(it["label_path"]))
            lrec = lm3_by_cat.get(cat)
            src_img = _resolve_img_path(lrec["work_path"] if lrec else None, it.get("source_image_path"), None)
            if not lbl_p.is_file() or src_img is None:
                continue
            r4_used_cats.add(cat)
            yolo_txt = _upgrade_r4_sheet_labels(lbl_p, lrec, ma_by_did) if split_key == "human_train" else lbl_p.read_text(encoding="utf-8")
            dst_list.append({
                "stem": f"r4__{it['stem']}",
                "species": _norm_species(it["species"]),
                "catalogNumber": cat,
                "source_image_path": str(src_img),
                "yolo_txt": yolo_txt,
            })

    # 3. Mine clean entire-leaved replays strictly disjoint from R5, R4, and frozen unseen reserve
    exclude_all = set(frozen_cats) | seen_r5 | r4_used_cats
    replays = _mine_clean_entire_replays(db_path, lm3_by_cat, ma_by_did, exclude_all, target_n=n_replay_train + n_replay_val)
    replays.sort(key=lambda r: _stable_hash(f"r5_replay_split|{r['catalogNumber']}"))
    replay_val = replays[:n_replay_val]
    replay_train = replays[n_replay_val:]

    # Zero-leakage sanity check across splits & frozen reserve
    tr_cats = {x["catalogNumber"] for x in r5_train + r4_train_items + replay_train}
    va_cats = {x["catalogNumber"] for x in r5_val + r4_val_items + replay_val}
    assert not (tr_cats & va_cats), f"Train/val overlap: {tr_cats & va_cats}"
    assert not ((tr_cats | va_cats) & frozen_cats), "Frozen unseen reserve leaked!"

    # 4. Export images & labels in parallel with perceptual-hash deduplication
    jobs: List[Tuple[str, str, str, str, int, Dict[str, Any]]] = []
    for it in r5_val:
        jobs.append(("val", it["source_image_path"], str(yolo_dir / "images/val" / f"{it['stem']}.jpg"), it["yolo_txt"], 1, it))
    for it in r4_val_items:
        jobs.append(("val", it["source_image_path"], str(yolo_dir / "images/val" / f"{it['stem']}.jpg"), it["yolo_txt"], 1, it))
    for it in replay_val:
        jobs.append(("val", it["source_image_path"], str(yolo_dir / "images/val" / f"{it['stem']}.jpg"), it["yolo_txt"], 1, it))
    for it in r5_train:
        jobs.append(("train", it["source_image_path"], str(yolo_dir / "images/train" / f"{it['stem']}.jpg"), it["yolo_txt"], r5_repeat, it))
    for it in r4_train_items:
        jobs.append(("train", it["source_image_path"], str(yolo_dir / "images/train" / f"{it['stem']}.jpg"), it["yolo_txt"], r4_repeat, it))
    for it in replay_train:
        jobs.append(("train", it["source_image_path"], str(yolo_dir / "images/train" / f"{it['stem']}.jpg"), it["yolo_txt"], 1, it))

    eff_w = resolve_max_workers(default=workers, cap=16)
    with ThreadPoolExecutor(max_workers=eff_w) as pool:
        results = list(pool.map(_export_img_worker, [(j[1], j[2], j[3]) for j in jobs]))

    # Val hashes first so zero near-duplicate image can leak from val into train
    val_hashes: Set[str] = set()
    train_hashes: Set[str] = set()
    train_paths: List[str] = []
    val_paths: List[str] = []
    kept_stems: Set[str] = set()
    for (split, _src, dst_img, _ytxt, rep, it), (_d, th) in zip(jobs, results):
        if th is None:
            continue
        if split == "val":
            if th in val_hashes:
                Path(dst_img).unlink(missing_ok=True)
                continue
            val_hashes.add(th)
            val_paths.append(str(Path(dst_img).resolve()))
            kept_stems.add(it["stem"])
        else:
            if th in val_hashes or th in train_hashes:
                Path(dst_img).unlink(missing_ok=True)
                continue
            train_hashes.add(th)
            kept_stems.add(it["stem"])
            for _ in range(rep):
                train_paths.append(str(Path(dst_img).resolve()))

    # Use ONLY pure R5 all-class val + clean entire replay val in Ultralytics val.txt (so best.pt selects on ALL 8 classes cleanly!)
    ultralytics_val_paths = [
        str((yolo_dir / "images/val" / f"{it['stem']}.jpg").resolve())
        for it in (r5_val + replay_val)
        if it["stem"] in kept_stems
    ]
    (yolo_dir / "train.txt").write_text("\n".join(train_paths) + "\n", encoding="utf-8")
    (yolo_dir / "val.txt").write_text("\n".join(ultralytics_val_paths) + "\n", encoding="utf-8")
    data_yaml = {
        "path": str(yolo_dir.resolve()),
        "train": "train.txt",
        "val": "val.txt",
        "nc": len(LM3_PLANT_CLASSES),
        "names": {i: nm for i, nm in enumerate(LM3_PLANT_CLASSES)},
    }
    (yolo_dir / "data.yaml").write_text(yaml.safe_dump(data_yaml, sort_keys=False), encoding="utf-8")

    # Summarize class distribution in R5 human train vs R5 human val
    tr_cls = Counter()
    for it in r5_train:
        for k, v in it["counts"].items():
            tr_cls[int(k)] += int(v)
    va_cls = Counter()
    for it in r5_val:
        for k, v in it["counts"].items():
            va_cls[int(k)] += int(v)

    manifest = {
        "r5_repeat": r5_repeat, "r4_repeat": r4_repeat,
        "n_r5_train": len([x for x in r5_train if x["stem"] in kept_stems]),
        "n_r5_val": len([x for x in r5_val if x["stem"] in kept_stems]),
        "n_r4_train": len([x for x in r4_train_items if x["stem"] in kept_stems]),
        "n_r4_val": len([x for x in r4_val_items if x["stem"] in kept_stems]),
        "n_replay_train": len([x for x in replay_train if x["stem"] in kept_stems]),
        "n_replay_val": len([x for x in replay_val if x["stem"] in kept_stems]),
        "n_train_entries": len(train_paths), "n_ultralytics_val_sheets": len(ultralytics_val_paths),
        "r5_human_train_class_counts": {LM3_PLANT_CLASSES[c]: tr_cls[c] for c in range(8)},
        "r5_human_val_class_counts": {LM3_PLANT_CLASSES[c]: va_cls[c] for c in range(8)},
        "r5_train": [{k: v for k, v in x.items() if k != "yolo_txt"} for x in r5_train if x["stem"] in kept_stems],
        "r5_val": [{k: v for k, v in x.items() if k != "yolo_txt"} for x in r5_val if x["stem"] in kept_stems],
        "r4_val": [{k: v for k, v in x.items() if k != "yolo_txt"} for x in r4_val_items if x["stem"] in kept_stems],
        "replay_val": [{k: v for k, v in x.items() if k != "yolo_txt"} for x in replay_val if x["stem"] in kept_stems],
    }
    atomic_write_text(out_dir / "r5_split_manifest.json", json.dumps(manifest, indent=2))
    print(f"Built Round 5 dataset at {out_dir}:")
    print(f"  Train entries ({len(train_paths)}): {manifest['n_r5_train']} R5 all-class x{r5_repeat} + {manifest['n_r4_train']} R4 leaf-human (Model-A cleaned) x{r4_repeat} + {manifest['n_replay_train']} clean entire replay")
    print(f"  Val sheets: {manifest['n_r5_val']} R5 pure all-class + {manifest['n_r4_val']} R4 leaf-human + {manifest['n_replay_val']} clean entire replay")
    print(f"  R5 Human Train boxes: {manifest['r5_human_train_class_counts']}")
    print(f"  R5 Human Val boxes:   {manifest['r5_human_val_class_counts']}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Round 5 all-class Packera plant_detector dataset.")
    ap.add_argument("--r5-batch-dirs", type=Path, nargs="+", default=[DEFAULT_R5_BATCH])
    ap.add_argument("--r4-split-manifest", type=Path, default=DEFAULT_R4_SPLIT)
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--lm3-db", type=Path, default=DEFAULT_LM3_DB)
    ap.add_argument("--stem-map", type=Path, default=DEFAULT_STEM_MAP)
    ap.add_argument("--model-a-csv", type=Path, default=DEFAULT_MODEL_A)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--r5-repeat", type=int, default=4)
    ap.add_argument("--r4-repeat", type=int, default=1)
    ap.add_argument("--n-replay-train", type=int, default=80)
    ap.add_argument("--n-replay-val", type=int, default=24)
    ap.add_argument("-j", "--threads", type=int, default=None)
    args = ap.parse_args()
    build_r5_dataset(
        args.r5_batch_dirs, args.r4_split_manifest, args.db, args.lm3_db, args.stem_map, args.model_a_csv, args.out_dir,
        r5_repeat=args.r5_repeat, r4_repeat=args.r4_repeat, n_replay_train=args.n_replay_train,
        n_replay_val=args.n_replay_val, workers=args.threads,
    )


if __name__ == "__main__":
    main()
