#!/usr/bin/env python3
"""
Build the clean Round 4 whole-sheet `plant_detector` (`yolo26x_det_1280`) dataset:
  1. 100% human-verified whole-sheet annotations from one or more batch pools
     (e.g., `data/annotations/packera_det_r4_batch1`), stratified 80/20 into
     `train` and pure human-verified `val` per species.
  2. Clean entire-leaved-only Round 2 replay sheets (`conf=0.32`) mined strictly
     from non-dissected Packera species (`P. aurea`, `P. obovata`, `P. schweinitziana`,
     `P. pseudaurea`, `P. pauciflora`, `P. antennariifolia`, `P. crawfordii`,
     `P. serpenticola`) so ZERO unedited dissected-leaf pseudo-labels contaminate training.
  3. Strict exclusion of `unseen_test_reserve.json` from both train and val.

Run under `LeafMachine3/.venv/bin/python` (GPU ONNX Runtime for replay generation).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.evaluate_packera_dissected_det import _predict_boxes
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES

DEFAULT_DB = PROJECT_ROOT / "data" / "plantmatics.sqlite"
DEFAULT_LM3_DB = PROJECT_ROOT / "data" / "lm3_project" / "plantmatics" / "plantmatics.sqlite"
DEFAULT_MODEL = LM3_ROOT / "models" / "plant_detector" / "model.onnx"
DEFAULT_BATCH = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch1"
DEFAULT_OUT = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4a"

# Strictly entire-leaved / non-dissected replay species (ZERO overlap with dissected/dubia targets!)
ENTIRE_REPLAY_SPECIES: Tuple[str, ...] = (
    "Packera aurea",
    "Packera obovata",
    "Packera schweinitziana",
    "Packera pseudaurea",
    "Packera pauciflora",
    "Packera antennariifolia",
    "Packera crawfordii",
    "Packera serpenticola",
)


def _stable_hash(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()


def _img_thumb_hash(bgr: np.ndarray) -> str:
    return hashlib.md5(cv2.resize(bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()


def _write_yolo_from_preds(out_path: Path, preds: List[Tuple[int, float, List[float]]], w: int, h: int) -> Dict[str, int]:
    lines: List[str] = []
    counts = {"lw": 0, "lp": 0, "roots": 0, "repro": 0, "other": 0}
    for cid, _sc, box in preds:
        x1 = float(np.clip(box[0] / max(w, 1), 0.0, 1.0))
        y1 = float(np.clip(box[1] / max(h, 1), 0.0, 1.0))
        x2 = float(np.clip(box[2] / max(w, 1), 0.0, 1.0))
        y2 = float(np.clip(box[3] / max(h, 1), 0.0, 1.0))
        bw, bh = x2 - x1, y2 - y1
        if bw < 0.003 or bh < 0.003:
            continue
        cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        lines.append(f"{int(cid)} {cx:.6f} {cy:.6f} {bw:.6f} {bh:.6f}")
        if cid == 0:
            counts["lw"] += 1
        elif cid == 1:
            counts["lp"] += 1
        elif cid == 7:
            counts["roots"] += 1
        elif cid in (2, 3, 4, 5, 6):
            counts["repro"] += 1
        else:
            counts["other"] += 1
    out_path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    return counts


def _load_verified_batches(batch_dirs: List[Path]) -> Tuple[List[Dict[str, Any]], Set[str]]:
    """Collect all human-verified whole sheets and union of frozen unseen reserve catalogNumbers."""
    verified: List[Dict[str, Any]] = []
    seen_cats: Set[str] = set()
    reserved_cats: Set[str] = set()

    for bdir in batch_dirs:
        res_p = bdir / "unseen_test_reserve.json"
        if res_p.is_file():
            res_obj = json.loads(res_p.read_text(encoding="utf-8"))
            for items in res_obj.values():
                for it in items:
                    reserved_cats.add(str(it["catalogNumber"]).strip())

        m = json.loads((bdir / "manifest.json").read_text(encoding="utf-8"))
        ver_dir = bdir / "labels_verified"
        for s in m.get("sheets", []):
            if s.get("status") != "verified":
                continue
            cat = str(s["catalogNumber"]).strip()
            lbl_p = ver_dir / f"{s['stem']}.txt"
            src_img = Path(str(s["source_image_path"]))
            if not lbl_p.is_file() or not src_img.is_file() or cat in seen_cats:
                continue
            seen_cats.add(cat)
            verified.append(
                {
                    "stem": str(s["stem"]),
                    "species": str(s["species"]),
                    "catalogNumber": cat,
                    "source_image_path": str(src_img),
                    "label_path": str(lbl_p),
                    "r2_lw": int(s.get("r2_lw", 0)),
                    "r2_lp": int(s.get("r2_lp", 0)),
                }
            )
    return verified, reserved_cats


def _mine_entire_replay_sheets(
    db_path: Path,
    lm3_db_path: Path,
    model: ultra_rep.YOLO,
    exclude_cats: Set[str],
    existing_hashes: Set[str],
    target_n: int,
    replay_conf: float,
) -> List[Dict[str, Any]]:
    """Mine clean entire-leaved replay sheets prioritizing hard Roots & Capitula at conf=0.32."""
    pcon = sqlite3.connect(str(db_path))
    lcon = sqlite3.connect(str(lm3_db_path))
    lcon.row_factory = sqlite3.Row

    placeholders = ",".join("?" for _ in ENTIRE_REPLAY_SPECIES)
    v_rows = pcon.execute(
        f"""
        SELECT catalogNumber, species_standardized, image_path
        FROM vouchers
        WHERE species_standardized IN ({placeholders})
          AND image_path IS NOT NULL AND image_path != ''
        """,
        ENTIRE_REPLAY_SPECIES,
    ).fetchall()
    pcon.close()

    v_by_stem: Dict[str, Tuple[str, str, str]] = {}
    for cat, sp, ip in v_rows:
        c_s, sp_s, ip_s = str(cat).strip(), str(sp).strip(), str(ip).strip()
        if c_s in exclude_cats:
            continue
        v_by_stem[Path(ip_s).stem] = (c_s, sp_s, ip_s)
        v_by_stem[c_s] = (c_s, sp_s, ip_s)

    stats: Dict[int, Dict[str, int]] = defaultdict(lambda: {"lw": 0, "rt": 0, "hard_rt": 0, "repro": 0, "rare_repro": 0})
    for sid, cn, cf in lcon.execute("SELECT specimen_id, cls_name, conf FROM plant_detection WHERE suppressed = 0;").fetchall():
        st = stats[int(sid)]
        cfv = float(cf or 0.0)
        if cn == "Leaf_WHOLE":
            st["lw"] += 1
        elif cn == "Roots":
            st["rt"] += 1
            if 0.30 <= cfv <= 0.72:
                st["hard_rt"] += 1
        elif cn in ("Flower_ONE", "Flower_MANY"):
            st["repro"] += 1
        elif cn in ("Seed_Fruit_ONE", "Seed_Fruit_MANY", "Bud"):
            st["repro"] += 1
            st["rare_repro"] += 1

    by_sp: Dict[str, List[Tuple[float, Dict[str, Any]]]] = defaultdict(list)
    seen_c: Set[str] = set(exclude_cats)
    for row in lcon.execute("SELECT specimen_id, image_stem, working_path, original_path FROM specimen ORDER BY image_stem;").fetchall():
        sid, stem = int(row["specimen_id"]), str(row["image_stem"])
        hit = v_by_stem.get(stem) or (v_by_stem.get(Path(str(row["original_path"])).stem) if row["original_path"] else None)
        if not hit:
            continue
        cat, sp, raw_ip = hit
        if cat in seen_c:
            continue
        img_p = Path(str(row["working_path"])) if row["working_path"] and Path(str(row["working_path"])).is_file() else Path(raw_ip)
        if not img_p.is_file():
            img_p = PROJECT_ROOT / raw_ip
        if not img_p.is_file():
            continue
        st = stats[sid]
        if st["lw"] < 3 or (st["rt"] == 0 and st["repro"] < 2):
            continue
        seen_c.add(cat)
        prio = (
            (10.0 if st["hard_rt"] > 0 else 0.0)
            + (5.0 if st["rt"] > 0 else 0.0)
            + min(st["rare_repro"], 3) * 2.5
            + min(st["repro"], 10) * 0.4
            + min(st["lw"], 12) * 0.25
        )
        by_sp[sp].append((prio, {"catalogNumber": cat, "species": sp, "img_path": str(img_p)}))
    lcon.close()

    for sp in by_sp:
        by_sp[sp].sort(key=lambda t: (-t[0], _stable_hash(t[1]["catalogNumber"])))

    # Round-robin across entire-leaved species
    sp_order = sorted(by_sp.keys())
    pos = {sp: 0 for sp in sp_order}
    candidates: List[Dict[str, Any]] = []
    while len(candidates) < int(target_n * 1.25):
        prog = False
        for sp in sp_order:
            if pos[sp] < len(by_sp[sp]):
                candidates.append(by_sp[sp][pos[sp]][1])
                pos[sp] += 1
                prog = True
                if len(candidates) >= int(target_n * 1.25):
                    break
        if not prog:
            break

    replays: List[Dict[str, Any]] = []
    for rec in candidates:
        if len(replays) >= target_n:
            break
        bgr = cv2.imread(rec["img_path"], cv2.IMREAD_COLOR)
        if bgr is None or min(bgr.shape[:2]) < 800:
            continue
        th = _img_thumb_hash(bgr)
        if th in existing_hashes:
            continue
        preds = _predict_boxes(model, bgr, conf=replay_conf)
        lw_n = sum(1 for c, _, _ in preds if c == 0)
        if lw_n < 2:
            continue
        existing_hashes.add(th)
        h, w = bgr.shape[:2]
        sp_short = rec["species"].replace("Packera ", "P_").replace(" ", "_")
        cat_clean = "".join(ch if (ch.isalnum() or ch in "-_") else "_" for ch in rec["catalogNumber"])
        replays.append(
            {
                "stem": f"replay__{sp_short}__{cat_clean}",
                "species": rec["species"],
                "catalogNumber": rec["catalogNumber"],
                "source_image_path": rec["img_path"],
                "w": w,
                "h": h,
                "preds": preds,
            }
        )
    return replays


def build_r4_dataset(
    batch_dirs: List[Path],
    out_dir: Path,
    db_path: Path,
    lm3_db_path: Path,
    model_path: Path,
    n_replay_train: int = 120,
    n_replay_val: int = 30,
    human_repeat: int = 3,
    val_frac: float = 0.20,
    replay_conf: float = 0.32,
) -> None:
    if out_dir.exists():
        shutil.rmtree(out_dir / "yolo_det", ignore_errors=True)
    yolo_dir = out_dir / "yolo_det"
    for sub in ("images/train", "images/val", "labels/train", "labels/val"):
        (yolo_dir / sub).mkdir(parents=True, exist_ok=True)

    # Copy cached base_best.pt from R3.5 if present so zero re-download
    r35_base = PROJECT_ROOT / "data" / "annotations" / "packera_det_r35" / "base_weights_cache" / "plant_detector" / "base_best.pt"
    r4_base = out_dir / "base_weights_cache" / "plant_detector" / "base_best.pt"
    if r35_base.is_file() and not r4_base.is_file():
        r4_base.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(r35_base, r4_base)

    verified, reserved_cats = _load_verified_batches(batch_dirs)
    print(f"Loaded {len(verified)} human-verified whole sheets; {len(reserved_cats)} unseen reserve sheets excluded.", flush=True)

    # Stratified 80/20 human-verified train/val split per species
    by_sp: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for item in verified:
        by_sp[item["species"]].append(item)

    human_train: List[Dict[str, Any]] = []
    human_val: List[Dict[str, Any]] = []
    for sp, items in sorted(by_sp.items()):
        items.sort(key=lambda x: _stable_hash(f"r4_split_v1|{sp}|{x['catalogNumber']}"))
        n_v = max(1, int(round(len(items) * val_frac)))
        human_val.extend(items[:n_v])
        human_train.extend(items[n_v:])
        print(f"  [{sp:18s}] human_train={len(items) - n_v:2d} | human_val={n_v:2d}", flush=True)

    # Deduplicate perceptual hashes so zero duplicate sheets leak across splits
    existing_hashes: Set[str] = set()
    train_paths: List[str] = []
    val_paths: List[str] = []

    def _export_human(items: List[Dict[str, Any]], split: str, repeat: int) -> None:
        for it in items:
            bgr = cv2.imread(it["source_image_path"], cv2.IMREAD_COLOR)
            if bgr is None:
                continue
            existing_hashes.add(_img_thumb_hash(bgr))
            dst_img = yolo_dir / "images" / split / f"{it['stem']}.jpg"
            dst_lbl = yolo_dir / "labels" / split / f"{it['stem']}.txt"
            cv2.imwrite(str(dst_img), bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
            shutil.copy2(it["label_path"], dst_lbl)
            if split == "train":
                for _ in range(repeat):
                    train_paths.append(str(dst_img.resolve()))
            else:
                val_paths.append(str(dst_img.resolve()))

    _export_human(human_train, "train", human_repeat)
    _export_human(human_val, "val", 1)

    # Mine strictly entire-leaved Round 2 replay sheets at conf=0.32
    exclude_all = set(reserved_cats) | {x["catalogNumber"] for x in verified}
    model = ultra_rep.YOLO(str(model_path), task="detect")
    replays = _mine_entire_replay_sheets(
        db_path, lm3_db_path, model, exclude_all, existing_hashes,
        target_n=n_replay_train + n_replay_val, replay_conf=replay_conf,
    )
    replays.sort(key=lambda x: _stable_hash(f"r4_replay_v1|{x['catalogNumber']}"))
    replay_val = replays[:n_replay_val]
    replay_train = replays[n_replay_val:]

    replay_sp_counts: Dict[str, int] = defaultdict(int)
    for split, items in (("train", replay_train), ("val", replay_val)):
        for it in items:
            replay_sp_counts[it["species"]] += 1
            bgr = cv2.imread(it["source_image_path"], cv2.IMREAD_COLOR)
            dst_img = yolo_dir / "images" / split / f"{it['stem']}.jpg"
            dst_lbl = yolo_dir / "labels" / split / f"{it['stem']}.txt"
            cv2.imwrite(str(dst_img), bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
            _write_yolo_from_preds(dst_lbl, it["preds"], it["w"], it["h"])
            if split == "train":
                train_paths.append(str(dst_img.resolve()))
            else:
                val_paths.append(str(dst_img.resolve()))

    (yolo_dir / "train.txt").write_text("\n".join(train_paths) + "\n", encoding="utf-8")
    (yolo_dir / "val.txt").write_text("\n".join(val_paths) + "\n", encoding="utf-8")
    data_yaml = {
        "path": str(yolo_dir.resolve()),
        "train": "train.txt",
        "val": "val.txt",
        "nc": len(LM3_PLANT_CLASSES),
        "names": {i: nm for i, nm in enumerate(LM3_PLANT_CLASSES)},
    }
    (yolo_dir / "data.yaml").write_text(yaml.safe_dump(data_yaml, sort_keys=False), encoding="utf-8")

    manifest_out = {
        "human_repeat": human_repeat,
        "replay_conf": replay_conf,
        "n_human_train": len(human_train),
        "n_human_val": len(human_val),
        "n_replay_train": len(replay_train),
        "n_replay_val": len(replay_val),
        "n_train_entries": len(train_paths),
        "n_val_sheets": len(val_paths),
        "replay_species_counts": dict(sorted(replay_sp_counts.items())),
        "human_train": [{k: v for k, v in x.items()} for x in human_train],
        "human_val": [{k: v for k, v in x.items()} for x in human_val],
        "replay_val": [{"stem": x["stem"], "species": x["species"], "catalogNumber": x["catalogNumber"]} for x in replay_val],
    }
    (out_dir / "r4_split_manifest.json").write_text(json.dumps(manifest_out, indent=2), encoding="utf-8")
    print(
        f"\nBuilt Round 4 dataset at {out_dir}:\n"
        f"  Train: {len(human_train)} human x{human_repeat} ({len(human_train)*human_repeat}) + "
        f"{len(replay_train)} entire-leaved replay = {len(train_paths)} entries\n"
        f"  Val:   {len(human_val)} pure human-verified + {len(replay_val)} entire-leaved replay = {len(val_paths)} sheets\n"
        f"  Replay species (strictly non-dissected): {dict(sorted(replay_sp_counts.items()))}",
        flush=True,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Round 4 whole-sheet Packera plant_detector dataset.")
    ap.add_argument("--batch-dirs", type=Path, nargs="+", default=[DEFAULT_BATCH])
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--lm3-db", type=Path, default=DEFAULT_LM3_DB)
    ap.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    ap.add_argument("--n-replay-train", type=int, default=120)
    ap.add_argument("--n-replay-val", type=int, default=30)
    ap.add_argument("--human-repeat", type=int, default=3)
    ap.add_argument("--replay-conf", type=float, default=0.32)
    args = ap.parse_args()
    build_r4_dataset(
        args.batch_dirs, args.out_dir, args.db, args.lm3_db, args.model,
        n_replay_train=args.n_replay_train, n_replay_val=args.n_replay_val,
        human_repeat=args.human_repeat, replay_conf=args.replay_conf,
    )


if __name__ == "__main__":
    main()
