#!/usr/bin/env python3
"""
Build voucher-disjoint Ultralytics YOLO-det, YOLO-seg, and YOLO-pose fine-tuning
datasets plus numbered 25-panel visual QA contact sheets directly from native
LeafMachine3 SQLite shards for Eastern North American Packera.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_lm3_dataset_writer import (
    render_det_expansion_sheet,
    render_qa_contact_sheets,
    write_dataset_yamls,
    write_yolo_det_sample,
    write_yolo_seg_and_pose_sample,
)
from scripts.annotation_and_training.packera_lm3_shard_scanner import (
    extract_sheet_candidates,
    load_plantmatics_meta,
)


def select_balanced_and_split(
    candidates: List[Dict[str, Any]],
    max_lyrate: int,
    max_replay: int,
    max_cauline: int,
    val_frac: float = 0.20,
    max_lyrate_clean: int = 0,
) -> List[Dict[str, Any]]:
    """Select balanced per-category crops (capped per voucher) and assign voucher-disjoint train/val splits."""
    limits = {
        "lyrate_recovered": (max_lyrate, 3),
        "lyrate_clean": (max_lyrate_clean, 2),
        "basal_replay": (max_replay, 2),
        "cauline_sessile_neg": (max_cauline, 2),
    }
    chosen: List[Dict[str, Any]] = []
    for cat_type, (cap_total, cap_per_voucher) in limits.items():
        pool = [c for c in candidates if c["category"] == cat_type]
        pool.sort(key=lambda r: (-r["score"], r["catalogNumber"], r["detection_id"]))
        per_v: Dict[str, int] = defaultdict(int)
        kept = 0
        for rec in pool:
            if kept >= cap_total:
                break
            v_id = rec["catalogNumber"]
            if per_v[v_id] >= cap_per_voucher:
                continue
            per_v[v_id] += 1
            chosen.append(rec)
            kept += 1

    vouchers_by_sp: Dict[str, List[str]] = defaultdict(list)
    for rec in chosen:
        v_id, sp = rec["catalogNumber"], rec["species"]
        if v_id not in vouchers_by_sp[sp]:
            vouchers_by_sp[sp].append(v_id)
    val_vouchers: Set[str] = set()
    for _sp, vlist in sorted(vouchers_by_sp.items()):
        v_sorted = sorted(vlist)
        n_val = max(1, int(round(len(v_sorted) * val_frac))) if len(v_sorted) >= 3 else 0
        if n_val > 0:
            step = len(v_sorted) / float(n_val)
            for j in range(n_val):
                val_vouchers.add(v_sorted[min(len(v_sorted) - 1, int(round((j + 0.5) * step)) - 1)])

    cat_order = {"lyrate_recovered": 0, "lyrate_clean": 1, "basal_replay": 2, "cauline_sessile_neg": 3}
    chosen.sort(key=lambda r: (cat_order.get(r["category"], 9), r["species"], r["catalogNumber"], r["detection_id"]))
    for idx, rec in enumerate(chosen, start=1):
        rec["sample_id"] = idx
        rec["split"] = "val" if rec["catalogNumber"] in val_vouchers else "train"
    return chosen


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Packera LM3 YOLO-det/seg/pose datasets and QA contact sheets.")
    parser.add_argument("--plantmatics-db", type=Path, required=True)
    parser.add_argument("--lm3-shard", type=str, action="append", required=True, help="Pairs of <lm3_sqlite>::<stem_to_catalog.json>")
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--max-lyrate", type=int, default=125)
    parser.add_argument("--max-lyrate-clean", type=int, default=0)
    parser.add_argument("--max-replay", type=int, default=75)
    parser.add_argument("--max-cauline", type=int, default=50)
    parser.add_argument("--exclude-ids", type=str, default="", help="Comma-separated sample IDs from existing qa_manifest.json to veto")
    parser.add_argument("--exclude-keys-file", type=Path, default=None, help="Persistent JSON list of vetoed sample_keys")
    parser.add_argument("--lock-to-manifest", action="store_true", help="Restrict selection strictly to non-vetoed sample_keys already in qa_manifest.json (zero uninspected backfill)")
    args = parser.parse_args()

    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    excl_file = args.exclude_keys_file or (out_root / "excluded_sample_keys.json")
    excluded_keys: Set[str] = set()
    if excl_file.is_file():
        try:
            excluded_keys.update(str(k) for k in json.loads(excl_file.read_text(encoding="utf-8")))
        except Exception:
            pass
    manifest_p = out_root / "qa_manifest.json"
    allowed_keys: Set[str] = set()
    if manifest_p.is_file():
        prev = json.loads(manifest_p.read_text(encoding="utf-8"))
        id_to_key = {int(r["sample_id"]): str(r["sample_key"]) for r in prev.get("samples", [])}
        if args.lock_to_manifest:
            allowed_keys.update(id_to_key.values())
        if args.exclude_ids.strip():
            for tok in args.exclude_ids.replace(".", ",").split(","):
                tok = tok.strip().lstrip("#")
                if tok.isdigit() and int(tok) in id_to_key:
                    excluded_keys.add(id_to_key[int(tok)])
            excl_file.write_text(json.dumps(sorted(excluded_keys), indent=2), encoding="utf-8")
            print(f"[QA] Recorded {len(excluded_keys)} cumulative excluded sample keys in {excl_file}.")
        if allowed_keys:
            allowed_keys -= excluded_keys
            print(f"[QA] Locked to {len(allowed_keys)} previously inspected non-vetoed sample keys.")

    sp_by_cat, leaves_by_cat = load_plantmatics_meta(args.plantmatics_db)
    all_cands: List[Dict[str, Any]] = []
    all_sheets: Dict[str, Dict[str, Any]] = {}
    seen_cats: Set[str] = set()
    seen_img_hashes: Set[str] = set()
    for spec in args.lm3_shard:
        db_s, map_s = spec.split("::", 1)
        db_p, map_p = Path(db_s), Path(map_s)
        smap = json.loads(map_p.read_text(encoding="utf-8")) if map_p.is_file() else {}
        cands, sheets = extract_sheet_candidates(
            db_p, smap, sp_by_cat, leaves_by_cat, seen_cats, excluded_keys, seen_img_hashes=seen_img_hashes,
        )
        all_cands.extend(cands)
        all_sheets.update(sheets)
        print(f"[Shard] {db_p.name}: +{len(sheets)} sheets, +{len(cands)} candidate crops")

    if allowed_keys:
        all_cands = [c for c in all_cands if c["sample_key"] in allowed_keys]
    chosen = select_balanced_and_split(
        all_cands, args.max_lyrate, args.max_replay, args.max_cauline, max_lyrate_clean=args.max_lyrate_clean,
    )
    for sub in ("yolo_det", "yolo_seg", "yolo_pose"):
        if (out_root / sub).exists():
            shutil.rmtree(out_root / sub)
    write_dataset_yamls(out_root)

    active_sheet_splits: Dict[str, str] = {}
    for rec in chosen:
        cat = rec["catalogNumber"]
        active_sheet_splits[cat] = rec["split"]
        write_yolo_seg_and_pose_sample(
            out_root, rec["split"], rec["sample_key"],
            rec["crop_bgr"], rec["leaf_mask"], rec["pet_mask"], rec["hole_mask"], rec["kps_local"],
        )
        if rec["category"] == "lyrate_recovered" and cat in all_sheets:
            all_sheets[cat]["expanded_overrides"][rec["detection_id"]] = (rec["orig_det_box"], rec["new_det_box"])

    det_previews: List[Dict[str, Any]] = []
    n_det_sheets = 0
    for cat, split in sorted(active_sheet_splits.items()):
        srec = all_sheets.get(cat)
        if srec is None:
            continue
        final_boxes: List[Tuple[int, float, float, float, float]] = []
        orig_exp, new_exp, others = [], [], []
        for did, (cid, x1, y1, x2, y2) in srec["det_boxes"].items():
            if did in srec["expanded_overrides"]:
                ob, nb = srec["expanded_overrides"][did]
                final_boxes.append((cid, nb[0], nb[1], nb[2], nb[3]))
                orig_exp.append(ob)
                new_exp.append(nb)
            else:
                final_boxes.append((cid, x1, y1, x2, y2))
                others.append((cid, x1, y1, x2, y2))
        write_yolo_det_sample(out_root, split, srec["stem"], srec["sheet_bgr"], final_boxes)
        n_det_sheets += 1
        if new_exp:
            det_previews.append({
                "catalogNumber": cat, "species": srec["species"], "split": split,
                "sheet_bgr": srec["sheet_bgr"], "orig_expanded_boxes": orig_exp,
                "new_expanded_boxes": new_exp, "other_boxes": others,
            })

    qa_dir = out_root / "qa_contact_sheets"
    qa_paths = render_qa_contact_sheets(chosen, qa_dir)
    det_previews.sort(key=lambda d: (-len(d["new_expanded_boxes"]), d["catalogNumber"]))
    det_qa_p = render_det_expansion_sheet(det_previews, qa_dir / "qa_plant_detector_box_expansion.png")

    summary_counts: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for rec in chosen:
        summary_counts[rec["category"]][rec["split"]] += 1
    manifest = {
        "total_vouchers_scanned": len(seen_cats),
        "total_det_sheets": n_det_sheets,
        "total_crops": len(chosen),
        "excluded_keys_count": len(excluded_keys),
        "counts_by_category_split": {k: dict(v) for k, v in summary_counts.items()},
        "qa_sheets": [str(p) for p in qa_paths],
        "det_qa_sheet": str(det_qa_p) if det_qa_p else None,
        "samples": [
            {
                "sample_id": r["sample_id"], "sample_key": r["sample_key"],
                "catalogNumber": r["catalogNumber"], "species": r["species"],
                "detection_id": r["detection_id"], "category": r["category"],
                "split": r["split"], "added_area_frac": r["added_area_frac"],
                "old_pet_px": r["old_pet_px"], "new_pet_px": r["new_pet_px"],
            }
            for r in chosen
        ],
    }
    manifest_p.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[Done] Built det={n_det_sheets} sheets, seg/pose={len(chosen)} crops -> {out_root}")
    print(f"[Counts] {json.dumps(manifest['counts_by_category_split'])}")
    print(f"[QA Sheets] {len(qa_paths)} crop sheets + det expansion grid in {qa_dir}")


if __name__ == "__main__":
    main()
