#!/usr/bin/env python3
"""
Build the unified Round 3.5 `plant_detector` (`yolo26x_det_1280`) training & validation
dataset combining:
  1. All 58 QA-approved dissected-leaf edits (`lobe_drop`, `lobe_expand`, `frond_promote`)
     from `data/annotations/packera_dissected_det_r3/dissected_qa_manifest.json`.
  2. All QA-approved `Leaf_WHOLE (0) -> Leaf_PARTIAL (1)` artifact & lone-lobe demotions
     (`part_overlap`, `part_damaged`, `part_tape`, `part_lobe`) from
     `data/annotations/packera_partial_r35/partial_artifact_proposals.json` after applying
     human veto IDs (while preserving sheets containing dropped intact dissected leaves
     as positive hard-anchors!).
  3. ~200 Round 2 hard-root / hard-capitulum / multi-species replay anchor sheets mined
     directly from `data/lm3_project/plantmatics/plantmatics.sqlite` using Round 2
     `plant_detector/model.onnx` at `conf=0.275` so zero Round 2 gains regress.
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
from typing import Any, Dict, List, Sequence, Set, Tuple

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.build_packera_dissected_det_dataset import (
    apply_dissected_edits_to_base_dets,
)
from scripts.annotation_and_training.build_packera_plant_det_dataset import _load_sheet_bgr
from scripts.annotation_and_training.packera_dissected_seg_utils import _run_round2_base_dets
from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES
from scripts.annotation_and_training.packera_plant_det_miner import _ARCHIVAL_EXCLUDE, _iou


def apply_unified_r35_edits(
    base_dets: Sequence[Dict[str, Any]],
    dissected_props: Sequence[Dict[str, Any]],
    partial_props: Sequence[Dict[str, Any]],
) -> List[Tuple[int, float, float, float, float]]:
    """Apply dissected edits (expand/drop/promote) plus lw_to_partial demotions cleanly."""
    # First apply lw_to_partial class flips (0 -> 1) on base_dets by matching box IoU/detection_id
    partial_boxes = [p["box"] for p in partial_props]
    patched_base: List[Dict[str, Any]] = []
    for d in base_dets:
        d_copy = dict(d)
        if int(d_copy["cid"]) == 0 and any(_iou(d_copy["box"], pb) >= 0.75 for pb in partial_boxes):
            d_copy["cid"] = 1
            d_copy["cls_name"] = "Leaf_PARTIAL"
        patched_base.append(d_copy)
    return apply_dissected_edits_to_base_dets(patched_base, dissected_props)


def _mine_hard_replay_anchors(
    pcon: sqlite3.Connection,
    lcon: sqlite3.Connection,
    det_model: ultra_rep.YOLO,
    exclude_cats: Set[str],
    existing_hashes: Set[str],
    target_n: int,
) -> Dict[str, Dict[str, Any]]:
    """Select diverse Round 2 replay sheets prioritizing hard Roots (0.30-0.70 conf) & Capitula."""
    v_by_stem: Dict[str, Tuple[str, str]] = {}
    for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE image_path IS NOT NULL;").fetchall():
        c_s, sp_s = str(cat).strip(), str(sp or "Packera sp.").strip()
        v_by_stem[Path(str(ip)).stem] = (c_s, sp_s)
        v_by_stem[c_s] = (c_s, sp_s)

    stats: Dict[int, Dict[str, Any]] = defaultdict(lambda: {"lw": 0, "rt": 0, "hard_rt": 0, "repro": 0, "rare_repro": 0})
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
    for row in lcon.execute("SELECT specimen_id, image_stem, working_path, original_path, width, height FROM specimen ORDER BY image_stem;").fetchall():
        sid, stem = int(row["specimen_id"]), str(row["image_stem"])
        hit = v_by_stem.get(stem) or (v_by_stem.get(Path(str(row["original_path"])).stem) if row["original_path"] else None)
        if not hit:
            continue
        cat, sp = hit
        if cat in seen_c or not row["working_path"] or not Path(str(row["working_path"])).is_file():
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
        by_sp[sp].append((prio, {
            "specimen_id": sid, "catalogNumber": cat, "species": sp, "stem": stem,
            "work_path": str(row["working_path"]), "orig_path": str(row["original_path"] or row["working_path"]),
            "width": int(row["width"] or 0), "height": int(row["height"] or 0),
        }))

    for sp in by_sp:
        by_sp[sp].sort(key=lambda t: (-t[0], t[1]["catalogNumber"]))

    # Round-robin across all Packera species so replay covers every leaf & root morphology
    sp_order = sorted(by_sp.keys())
    pos = {sp: 0 for sp in sp_order}
    picked_recs: List[Dict[str, Any]] = []
    while len(picked_recs) < int(target_n * 1.15):
        prog = False
        for sp in sp_order:
            if len(picked_recs) >= int(target_n * 1.15):
                break
            if pos[sp] < len(by_sp[sp]):
                picked_recs.append(by_sp[sp][pos[sp]][1])
                pos[sp] += 1
                prog = True
        if not prog:
            break

    replays: Dict[str, Dict[str, Any]] = {}
    for rec in picked_recs:
        if len(replays) >= target_n:
            break
        img_bgr = cv2.imread(rec["work_path"], cv2.IMREAD_COLOR)
        if img_bgr is None or img_bgr.size == 0:
            continue
        h, w = img_bgr.shape[:2]
        th = hashlib.md5(cv2.resize(img_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
        if th in existing_hashes:
            continue
        existing_hashes.add(th)
        sid = rec["specimen_id"]
        sm_row = lcon.execute("SELECT mask_path FROM specimen_mask WHERE specimen_id = ?;", (sid,)).fetchone()
        spec_mask = np.zeros((h, w), dtype=np.uint8)
        if sm_row and sm_row["mask_path"] and Path(str(sm_row["mask_path"])).is_file():
            raw_sm = cv2.imread(str(sm_row["mask_path"]), cv2.IMREAD_GRAYSCALE)
            if raw_sm is not None and raw_sm.size > 0:
                if raw_sm.shape != (h, w):
                    raw_sm = cv2.resize(raw_sm, (w, h), interpolation=cv2.INTER_NEAREST)
                spec_mask = ((raw_sm > 0).astype(np.uint8)) * 255
        arch_boxes = [
            (float(r["x1"]), float(r["y1"]), float(r["x2"]), float(r["y2"]))
            for r in lcon.execute(
                "SELECT cls_name, x1, y1, x2, y2 FROM archival_detection WHERE specimen_id = ? AND suppressed = 0;", (sid,)
            ).fetchall()
            if str(r["cls_name"]) in _ARCHIVAL_EXCLUDE
        ]
        base_dets, _ = _run_round2_base_dets(det_model, img_bgr, spec_mask, arch_boxes, conf_base=0.275)
        if not base_dets:
            continue
        replays[rec["catalogNumber"]] = {
            "catalogNumber": rec["catalogNumber"], "species": rec["species"], "stem": rec["stem"],
            "work_path": rec["work_path"], "orig_path": rec["orig_path"],
            "width": w, "height": h, "is_replay_anchor": True, "base_dets": base_dets,
        }
    return replays


def main() -> None:
    parser = argparse.ArgumentParser(description="Build unified Round 3.5 Packera plant_detector dataset.")
    parser.add_argument("--r3-proposals-json", type=Path, default=Path("data/annotations/packera_dissected_det_r3/dissected_det_proposals.json"))
    parser.add_argument("--r3-manifest-json", type=Path, default=Path("data/annotations/packera_dissected_det_r3/dissected_qa_manifest.json"))
    parser.add_argument("--partial-proposals-json", type=Path, default=Path("data/annotations/packera_partial_r35/partial_artifact_proposals.json"))
    parser.add_argument("--partial-exclude-ids", type=str, required=True)
    parser.add_argument("--plantmatics-db", type=Path, default=Path("data/plantmatics.sqlite"))
    parser.add_argument("--lm3-db", type=Path, default=Path("data/lm3_project/plantmatics/plantmatics.sqlite"))
    parser.add_argument("--det-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/plant_detector/model.onnx"))
    parser.add_argument("--replay-sheets", type=int, default=180)
    parser.add_argument("--edited-oversample", type=int, default=3)
    parser.add_argument("--out-root", type=Path, default=Path("data/annotations/packera_det_r35"))
    args = parser.parse_args()

    # 1. Load Brandon's 58 verified Round 3 dissected-leaf edits
    r3_raw = json.loads(args.r3_proposals_json.read_text(encoding="utf-8"))
    r3_man = json.loads(args.r3_manifest_json.read_text(encoding="utf-8"))
    r3_props: List[Dict[str, Any]] = r3_man["proposals"]

    # 2. Load partial artifact proposals & split into KEPT demotions vs DROPPED intact-leaf hard anchors
    part_raw = json.loads(args.partial_proposals_json.read_text(encoding="utf-8"))
    excl_ids: Set[int] = set()
    for tok in args.partial_exclude_ids.replace(".", ",").split(","):
        t = tok.strip().lstrip("#")
        if t.isdigit():
            excl_ids.add(int(t))
    kept_part: List[Dict[str, Any]] = []
    dropped_intact: List[Dict[str, Any]] = []
    for p in part_raw["proposals"]:
        if int(p["sample_id"]) in excl_ids:
            dropped_intact.append(p)
        else:
            kept_part.append(p)
    print(f"[Merge] R3 dissected edits={len(r3_props)}, Kept LW->PARTIAL={len(kept_part)}, Preserved intact anchors={len(dropped_intact)}", flush=True)

    # Combine sheet dictionaries (deduping identical image thumbnails so train/val never leak duplicates!)
    all_sheets: Dict[str, Dict[str, Any]] = {}
    seen_hashes: Set[str] = set()
    cat_remap: Dict[str, str] = {}
    hash_to_cat: Dict[str, str] = {}

    def _register_sheet(cat: str, srec: Dict[str, Any]) -> Optional[str]:
        if cat in all_sheets:
            return cat
        bgr = _load_sheet_bgr(srec)
        if bgr is None:
            return None
        th = hashlib.md5(cv2.resize(bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
        if th in hash_to_cat:
            cat_remap[cat] = hash_to_cat[th]
            return hash_to_cat[th]
        seen_hashes.add(th)
        hash_to_cat[th] = cat
        all_sheets[cat] = srec
        return cat

    r3_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for p in r3_props:
        c = _register_sheet(p["catalogNumber"], r3_raw["sheets"][p["catalogNumber"]])
        if c:
            r3_by_cat[c].append(p)

    part_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for p in kept_part:
        c = _register_sheet(p["catalogNumber"], part_raw["sheets"][p["catalogNumber"]])
        if c:
            part_by_cat[c].append(p)

    intact_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for p in dropped_intact:
        c = _register_sheet(p["catalogNumber"], part_raw["sheets"][p["catalogNumber"]])
        if c:
            intact_by_cat[c].append(p)

    # 3. Mine ~180 hard-root / hard-capitulum Round 2 replay anchor sheets across all Packera species
    pcon = sqlite3.connect(f"file:{args.plantmatics_db.resolve()}?mode=ro", uri=True)
    lcon = sqlite3.connect(f"file:{args.lm3_db.resolve()}?mode=ro", uri=True)
    lcon.row_factory = sqlite3.Row
    try:
        prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
        det_model = ultra_rep.YOLO(str(args.det_onnx.resolve()), task="detect", providers=prov)
        replays = _mine_hard_replay_anchors(pcon, lcon, det_model, set(all_sheets.keys()), seen_hashes, args.replay_sheets)
    finally:
        pcon.close()
        lcon.close()
    print(f"[Replay] Mined {len(replays)} hard-root/capitulum multi-species Round 2 replay sheets", flush=True)
    all_sheets.update(replays)

    # 4. Stratified voucher-disjoint 80/20 split across edited, intact-anchor, and replay sheets
    edited_cats = sorted(set(r3_by_cat.keys()) | set(part_by_cat.keys()))
    intact_only_cats = sorted(set(intact_by_cat.keys()) - set(edited_cats))
    replay_cats = sorted(replays.keys())

    def _primary_bucket(cat: str) -> str:
        if cat in part_by_cat:
            return part_by_cat[cat][0]["kind"]
        if cat in r3_by_cat:
            return r3_by_cat[cat][0]["kind"]
        if cat in intact_by_cat:
            return "intact_anchor"
        return "replay"

    b_ord = {
        "part_lobe": 0, "part_damaged": 1, "part_tape": 2, "part_overlap": 3,
        "lobe_drop": 4, "frond_promote": 5, "lobe_expand": 6, "intact_anchor": 7, "replay": 8,
    }
    active_cats = sorted(all_sheets.keys(), key=lambda c: (b_ord.get(_primary_bucket(c), 9), all_sheets[c]["species"], c))
    val_cats: Set[str] = {c for idx, c in enumerate(active_cats) if idx % 5 == 2}

    out_root = args.out_root.resolve()
    det_dir = out_root / "yolo_det"
    if det_dir.exists():
        shutil.rmtree(det_dir)
    for sp_sub in ("train", "val"):
        (det_dir / "images" / sp_sub).mkdir(parents=True, exist_ok=True)
        (det_dir / "labels" / sp_sub).mkdir(parents=True, exist_ok=True)
    (det_dir / "data.yaml").write_text(
        yaml.safe_dump({
            "path": str(det_dir.resolve()), "train": "images/train", "val": "images/val",
            "nc": len(LM3_PLANT_CLASSES), "names": {i: n for i, n in enumerate(LM3_PLANT_CLASSES)},
        }, sort_keys=False),
        encoding="utf-8",
    )

    val_gt: Dict[str, List[Dict[str, Any]]] = {"dissected_edits": [], "partial_edits": [], "intact_anchors": [], "replays": []}
    n_train_entries = 0
    for cat in active_cats:
        srec = all_sheets[cat]
        bgr = _load_sheet_bgr(srec)
        if bgr is None:
            continue
        h, w = bgr.shape[:2]
        split = "val" if cat in val_cats else "train"
        c_r3 = r3_by_cat.get(cat, [])
        c_pt = part_by_cat.get(cat, [])
        c_in = intact_by_cat.get(cat, [])
        final_boxes = apply_unified_r35_edits(srec["base_dets"], c_r3, c_pt)

        if split == "val":
            if c_r3:
                det_by_id = {int(d["detection_id"]): d for d in srec["base_dets"]}
                enr = []
                for p in c_r3:
                    pe = dict(p)
                    pe["drop_boxes"] = [det_by_id[did]["box"] for did in p.get("drop_dids", []) if did in det_by_id]
                    enr.append(pe)
                val_gt["dissected_edits"].append({"catalogNumber": cat, "stem": srec["stem"], "species": srec["species"], "edits": enr})
            if c_pt:
                val_gt["partial_edits"].append({"catalogNumber": cat, "stem": srec["stem"], "species": srec["species"], "edits": c_pt})
            if c_in:
                val_gt["intact_anchors"].append({"catalogNumber": cat, "stem": srec["stem"], "species": srec["species"], "anchors": c_in})
            if not c_r3 and not c_pt:
                val_gt["replays"].append({"catalogNumber": cat, "stem": srec["stem"], "species": srec["species"], "base_dets": srec["base_dets"]})

        lines = []
        for cid, x1, y1, x2, y2 in final_boxes:
            x1c, y1c = max(0.0, min(float(w), x1)), max(0.0, min(float(h), y1))
            x2c, y2c = max(0.0, min(float(w), x2)), max(0.0, min(float(h), y2))
            bw, bh = x2c - x1c, y2c - y1c
            if bw >= 2.0 and bh >= 2.0:
                lines.append(f"{cid} {(0.5 * (x1c + x2c)) / w:.6f} {(0.5 * (y1c + y2c)) / h:.6f} {bw / w:.6f} {bh / h:.6f}")
        lbl_txt = "\n".join(lines) + ("\n" if lines else "")

        is_edited = bool(c_r3 or c_pt)
        reps = max(1, int(args.edited_oversample)) if (split == "train" and is_edited) else (2 if (split == "train" and c_in) else 1)
        base_img_p = det_dir / "images" / split / f"{srec['stem']}.jpg"
        cv2.imwrite(str(base_img_p), bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
        (det_dir / "labels" / split / f"{srec['stem']}.txt").write_text(lbl_txt, encoding="utf-8")
        if split == "train":
            n_train_entries += 1
        for rep_i in range(1, reps):
            ov_stem = f"{srec['stem']}__ov{rep_i}"
            shutil.copy2(base_img_p, det_dir / "images" / split / f"{ov_stem}.jpg")
            (det_dir / "labels" / split / f"{ov_stem}.txt").write_text(lbl_txt, encoding="utf-8")
            n_train_entries += 1

    summary = {
        "n_total_sheets": len(active_cats),
        "n_edited_sheets": len(edited_cats),
        "n_intact_only_sheets": len(intact_only_cats),
        "n_replay_sheets": len(replay_cats),
        "n_train_sheets": sum(1 for c in active_cats if c not in val_cats),
        "n_train_entries": n_train_entries,
        "n_val_sheets": len(val_cats),
        "n_val_dissected_edits": sum(len(x["edits"]) for x in val_gt["dissected_edits"]),
        "n_val_partial_edits": sum(len(x["edits"]) for x in val_gt["partial_edits"]),
        "n_val_intact_anchors": sum(len(x["anchors"]) for x in val_gt["intact_anchors"]),
        "n_val_replay_sheets": len(val_gt["replays"]),
    }
    (out_root / "r35_dataset_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (out_root / "val_r35_gt.json").write_text(json.dumps(val_gt, indent=2), encoding="utf-8")
    print(f"[Done] Unified Round 3.5 dataset -> {out_root}", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
