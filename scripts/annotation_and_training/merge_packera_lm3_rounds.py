#!/usr/bin/env python3
"""
Merge two voucher-disjoint QA-approved Packera LeafMachine3 YOLO-seg/YOLO-pose
datasets (e.g. Round 1 locked baseline + Round 2 QA-vetoed expansion) into a single
combined training root while preserving the exact Round 1 held-out `val` split.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_lm3_dataset_writer import write_dataset_yamls


def _copy_sample_pair(src_root: Path, dst_root: Path, src_split: str, dst_split: str, sample_key: str) -> bool:
    """Copy matched YOLO-seg and YOLO-pose image+label pairs from src_root to dst_root."""
    copied_any = False
    for sub in ("yolo_seg", "yolo_pose"):
        s_img = src_root / sub / "images" / src_split / f"{sample_key}.jpg"
        s_lbl = src_root / sub / "labels" / src_split / f"{sample_key}.txt"
        if not s_img.is_file() or not s_lbl.is_file():
            continue
        d_img = dst_root / sub / "images" / dst_split / f"{sample_key}.jpg"
        d_lbl = dst_root / sub / "labels" / dst_split / f"{sample_key}.txt"
        d_img.parent.mkdir(parents=True, exist_ok=True)
        d_lbl.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(s_img, d_img)
        shutil.copy2(s_lbl, d_lbl)
        copied_any = True
    return copied_any


def merge_rounds(base_root: Path, add_roots: List[Path], out_root: Path) -> Dict[str, Any]:
    """Combine base_root (locked split) with one or more add_roots enforcing strict voucher disjointness."""
    base_root = base_root.resolve()
    out_root = out_root.resolve()
    for sub in ("yolo_seg", "yolo_pose"):
        if (out_root / sub).exists():
            shutil.rmtree(out_root / sub)
    out_root.mkdir(parents=True, exist_ok=True)
    write_dataset_yamls(out_root)

    voucher_split: Dict[str, str] = {}
    seen_keys: Set[str] = set()
    merged_samples: List[Dict[str, Any]] = []
    counts: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))

    def _ingest(src_root: Path, round_tag: str) -> int:
        man_p = src_root / "qa_manifest.json"
        if not man_p.is_file():
            raise FileNotFoundError(f"Missing qa_manifest.json in {src_root}")
        man = json.loads(man_p.read_text(encoding="utf-8"))
        added = 0
        for rec in man.get("samples", []):
            sk = str(rec["sample_key"])
            cat = str(rec["catalogNumber"])
            src_split = str(rec["split"])
            if sk in seen_keys:
                continue
            dst_split = voucher_split.get(cat, src_split)
            if not _copy_sample_pair(src_root, out_root, src_split, dst_split, sk):
                continue
            voucher_split[cat] = dst_split
            seen_keys.add(sk)
            row = dict(rec)
            row["split"] = dst_split
            row["source_round"] = round_tag
            row["sample_id"] = len(merged_samples) + 1
            merged_samples.append(row)
            counts[str(row["category"])][dst_split] += 1
            added += 1
        return added

    n_base = _ingest(base_root, "round1")
    n_add = sum(_ingest(ar.resolve(), f"round{i + 2}") for i, ar in enumerate(add_roots))

    # Sanity assertion: zero voucher overlap between train and val
    train_v = {r["catalogNumber"] for r in merged_samples if r["split"] == "train"}
    val_v = {r["catalogNumber"] for r in merged_samples if r["split"] == "val"}
    overlap = train_v & val_v
    if overlap:
        raise RuntimeError(f"Voucher split leakage detected: {sorted(overlap)[:5]}")

    summary = {
        "total_crops": len(merged_samples),
        "n_base_crops": n_base,
        "n_added_crops": n_add,
        "n_train_vouchers": len(train_v),
        "n_val_vouchers": len(val_v),
        "counts_by_category_split": {k: dict(v) for k, v in counts.items()},
        "samples": merged_samples,
    }
    (out_root / "qa_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[Merge] Combined base={n_base} + added={n_add} -> total={len(merged_samples)} crops ({len(train_v)} train / {len(val_v)} val vouchers)")
    print(f"[Merge] Counts: {json.dumps(summary['counts_by_category_split'])}")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge Round 1 + Round 2 QA-approved Packera seg/pose datasets.")
    parser.add_argument("--base-root", type=Path, required=True)
    parser.add_argument("--add-root", type=Path, action="append", required=True)
    parser.add_argument("--out-root", type=Path, required=True)
    args = parser.parse_args()
    merge_rounds(args.base_root, args.add_root, args.out_root)


if __name__ == "__main__":
    main()

