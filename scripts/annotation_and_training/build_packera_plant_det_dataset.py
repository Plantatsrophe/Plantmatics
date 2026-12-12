#!/usr/bin/env python3
"""
Select balanced automated `plant_detector` box-edit proposals (`root_add`, `cap_add`,
`lw_expand`, `fp_drop`), render zoomed 25-panel numbered QA contact sheets, apply
user veto IDs with `--lock-to-manifest`, and write the voucher-disjoint 9-class YOLO
detection dataset (`yolo_det/`) plus `val_edit_gt.json` for apples-to-apples evaluation.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import cv2
import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.packera_lm3_lobe_recovery_utils import LM3_PLANT_CLASSES

_HDR_COLORS: Dict[str, Tuple[int, int, int]] = {
    "root_add": (35, 35, 165),
    "cap_add": (150, 35, 145),
    "lw_expand": (30, 125, 45),
    "fp_drop": (75, 75, 85),
}
_HDR_TAGS: Dict[str, str] = {
    "root_add": "ROOT-ADD",
    "cap_add": "CAP-ADD",
    "lw_expand": "LW-EXP",
    "fp_drop": "FP-DROP",
}


def _load_sheet_bgr(srec: Dict[str, Any]) -> np.ndarray | None:
    w, h = int(srec["width"]), int(srec["height"])
    for p_str in (srec.get("work_path"), srec.get("orig_path")):
        if p_str and Path(str(p_str)).is_file():
            im = cv2.imread(str(p_str), cv2.IMREAD_COLOR)
            if im is not None and im.size > 0:
                if im.shape[1] != w or im.shape[0] != h:
                    im = cv2.resize(im, (w, h), interpolation=cv2.INTER_AREA)
                return im
    return None


def _draw_proposal_panel(prop: Dict[str, Any], srec: Dict[str, Any], img_bgr: np.ndarray, panel_sz: int = 560) -> np.ndarray:
    """Render one zoomed 560x560 QA panel centered on the proposed Roots/Capitulum/Leaf_WHOLE edit."""
    h, w = img_bgr.shape[:2]
    bx1, by1, bx2, by2 = prop["box"]
    bw, bh = max(24.0, bx2 - bx1), max(24.0, by2 - by1)
    pad_scale = 1.45 if prop["kind"] in ("root_add", "cap_add", "fp_drop") else 0.55
    pad = max(65.0, max(bw, bh) * pad_scale)
    cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
    cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))
    vis = img_bgr[cy1:cy2, cx1:cx2].copy()

    # Muted existing context boxes in crop
    for d in srec["base_dets"]:
        dx1, dy1, dx2, dy2 = d["box"]
        if dx2 < cx1 or dx1 > cx2 or dy2 < cy1 or dy1 > cy2:
            continue
        if prop.get("detection_id") == d["detection_id"]:
            continue
        p1, p2 = (int(round(dx1 - cx1)), int(round(dy1 - cy1))), (int(round(dx2 - cx1)), int(round(dy2 - cy1)))
        col_ctx = (140, 190, 140) if d["cid"] == 0 else ((180, 130, 180) if d["cid"] in (2, 3, 4, 5, 6) else (130, 130, 195))
        cv2.rectangle(vis, p1, p2, col_ctx, 1, cv2.LINE_AA)

    # Proposed target edit overlay
    p1 = (int(round(bx1 - cx1)), int(round(by1 - cy1)))
    p2 = (int(round(bx2 - cx1)), int(round(by2 - cy1)))
    kind = prop["kind"]
    if kind == "lw_expand" and "orig_box" in prop:
        ox1, oy1, ox2, oy2 = prop["orig_box"]
        cv2.rectangle(vis, (int(round(ox1 - cx1)), int(round(oy1 - cy1))), (int(round(ox2 - cx1)), int(round(oy2 - cy1))), (255, 255, 0), 2, cv2.LINE_AA)
        cv2.rectangle(vis, p1, p2, (40, 240, 30), 3, cv2.LINE_AA)
    elif kind == "root_add":
        cv2.rectangle(vis, p1, p2, (30, 40, 255), 3, cv2.LINE_AA)
    elif kind == "cap_add":
        col_c = (0, 140, 255) if prop["cid"] in (2, 3) else ((0, 230, 255) if prop["cid"] == 6 else (255, 50, 230))
        cv2.rectangle(vis, p1, p2, col_c, 3, cv2.LINE_AA)
    elif kind == "fp_drop":
        cv2.rectangle(vis, p1, p2, (0, 0, 255), 2, cv2.LINE_AA)
        cv2.line(vis, p1, p2, (0, 0, 255), 2, cv2.LINE_AA)
        cv2.line(vis, (p1[0], p2[1]), (p2[0], p1[1]), (0, 0, 255), 2, cv2.LINE_AA)

    hdr_h = 48
    vh, vw = vis.shape[:2]
    sc = min(panel_sz / max(vw, 1), (panel_sz - hdr_h) / max(vh, 1))
    rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((panel_sz, panel_sz, 3), 245, dtype=np.uint8)
    panel[:hdr_h, :] = _HDR_COLORS.get(kind, (80, 80, 80))
    y0, x0 = hdr_h + ((panel_sz - hdr_h) - rsz.shape[0]) // 2, (panel_sz - rsz.shape[1]) // 2
    panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz

    sp_s = str(prop["species"]).replace("Packera ", "P. ")
    meta = prop.get("meta", {})
    extra = (
        f"v={meta.get('n_views',0)} c={meta.get('max_conf',0):.2f}"
        if kind in ("root_add", "cap_add")
        else (f"+{int(round(100*meta.get('area_gain_frac',0)))}%" if kind == "lw_expand" else f"arch={meta.get('arch_ov',0):.2f}")
    )
    l1 = f"#{prop['sample_id']:03d} | {_HDR_TAGS[kind]}:{prop['cls_name']} | {sp_s} [{prop['split']}]"
    l2 = f"{prop['catalogNumber']} | {extra}"
    cv2.putText(panel, l1[:54], (8, 19), cv2.FONT_HERSHEY_SIMPLEX, 0.46, (255, 255, 255), 1, cv2.LINE_AA)
    cv2.putText(panel, l2[:56], (8, 39), cv2.FONT_HERSHEY_SIMPLEX, 0.42, (225, 240, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (panel_sz - 1, panel_sz - 1), (40, 40, 40), 2)
    return panel


def _save_png_300dpi(path: Path, bgr: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        from PIL import Image
        Image.fromarray(cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB)).save(str(path), format="PNG", dpi=(300, 300))
    except Exception:
        cv2.imwrite(str(path), bgr)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build automated QA-vetoed 9-class Packera plant_detector dataset.")
    parser.add_argument("--proposals-json", type=Path, required=True)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--max-root-add", type=int, default=80)
    parser.add_argument("--max-cap-add", type=int, default=110)
    parser.add_argument("--max-lw-expand", type=int, default=70)
    parser.add_argument("--max-fp-drop", type=int, default=25)
    parser.add_argument("--replay-sheets", type=int, default=75, help="Clean replay sheets without edits to prevent forgetting")
    parser.add_argument("--exclude-ids", type=str, default="")
    parser.add_argument("--lock-to-manifest", action="store_true")
    args = parser.parse_args()

    raw = json.loads(args.proposals_json.read_text(encoding="utf-8"))
    sheets: Dict[str, Dict[str, Any]] = raw["sheets"]
    all_props: List[Dict[str, Any]] = raw["proposals"]

    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    excl_p = out_root / "excluded_proposal_keys.json"
    excluded: Set[str] = set(json.loads(excl_p.read_text(encoding="utf-8"))) if excl_p.is_file() else set()
    man_p = out_root / "det_qa_manifest.json"
    allowed: Set[str] = set()
    if man_p.is_file():
        prev = json.loads(man_p.read_text(encoding="utf-8"))
        id_map = {int(r["sample_id"]): str(r["proposal_key"]) for r in prev.get("proposals", [])}
        if args.lock_to_manifest:
            allowed.update(id_map.values())
        if args.exclude_ids.strip():
            for tok in args.exclude_ids.replace(".", ",").split(","):
                t = tok.strip().lstrip("#")
                if t.isdigit() and int(t) in id_map:
                    excluded.add(id_map[int(t)])
            excl_p.write_text(json.dumps(sorted(excluded), indent=2), encoding="utf-8")
            print(f"[QA] Recorded {len(excluded)} cumulative excluded proposal keys.")
        if allowed:
            allowed -= excluded
            print(f"[QA] Locked to {len(allowed)} previously inspected non-vetoed proposals.")

    # Select balanced proposals capped per voucher so diversity across species stays high
    caps = {
        "root_add": (args.max_root_add, 2),
        "cap_add": (args.max_cap_add, 3),
        "lw_expand": (args.max_lw_expand, 2),
        "fp_drop": (args.max_fp_drop, 2),
    }
    chosen: List[Dict[str, Any]] = []
    for kind, (lim_tot, lim_v) in caps.items():
        pool = [p for p in all_props if p["kind"] == kind and p["proposal_key"] not in excluded and (not allowed or p["proposal_key"] in allowed)]
        pool.sort(key=lambda r: (-float(r["score"]), r["catalogNumber"], r["proposal_key"]))
        per_v: Dict[str, int] = defaultdict(int)
        for p in pool:
            if len([c for c in chosen if c["kind"] == kind]) >= lim_tot:
                break
            if per_v[p["catalogNumber"]] >= lim_v:
                continue
            per_v[p["catalogNumber"]] += 1
            chosen.append(dict(p))

    # Active sheets = edited sheets + clean replay sheets (species-balanced)
    edited_cats = sorted({p["catalogNumber"] for p in chosen})
    replay_pool = [c for c, s in sorted(sheets.items()) if c not in edited_cats and any(d["cid"] == 7 for d in s["base_dets"]) and any(d["cid"] in (2, 3, 4, 5, 6) for d in s["base_dets"])]
    by_sp_rep: Dict[str, List[str]] = defaultdict(list)
    for c in replay_pool:
        by_sp_rep[sheets[c]["species"]].append(c)
    replay_cats: List[str] = []
    idx_sp = {sp: 0 for sp in sorted(by_sp_rep)}
    while len(replay_cats) < args.replay_sheets:
        prog = False
        for sp in sorted(by_sp_rep):
            i = idx_sp[sp]
            if i < len(by_sp_rep[sp]):
                replay_cats.append(by_sp_rep[sp][i])
                idx_sp[sp] += 1
                prog = True
                if len(replay_cats) >= args.replay_sheets:
                    break
        if not prog:
            break

    active_cats = sorted(set(edited_cats) | set(replay_cats))
    k_ord = {"root_add": 0, "cap_add": 1, "lw_expand": 2, "fp_drop": 3, "replay": 4}
    kinds_by_cat: Dict[str, Set[str]] = defaultdict(set)
    for p in chosen:
        kinds_by_cat[p["catalogNumber"]].add(p["kind"])
    ordered_cats = sorted(
        active_cats,
        key=lambda c: (min((k_ord.get(k, 4) for k in kinds_by_cat.get(c, {"replay"})), default=4), sheets[c]["species"], c),
    )
    # Voucher-disjoint 80/20 split stratified by primary edit kind and species
    val_cats: Set[str] = {c for idx, c in enumerate(ordered_cats) if idx % 5 == 2}
    chosen.sort(key=lambda r: (k_ord.get(r["kind"], 9), r["species"], r["catalogNumber"], r["proposal_key"]))
    for i, p in enumerate(chosen, start=1):
        p["sample_id"] = i
        p["split"] = "val" if p["catalogNumber"] in val_cats else "train"

    # Write 9-class YOLO dataset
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

    props_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for p in chosen:
        props_by_cat[p["catalogNumber"]].append(p)

    img_cache: Dict[str, np.ndarray] = {}
    val_edits: List[Dict[str, Any]] = []
    for cat in active_cats:
        srec = sheets[cat]
        bgr = _load_sheet_bgr(srec)
        if bgr is None:
            continue
        if cat in props_by_cat:
            img_cache[cat] = bgr
        split = "val" if cat in val_cats else "train"
        h, w = bgr.shape[:2]
        c_props = props_by_cat.get(cat, [])
        drop_dids = {int(p["detection_id"]) for p in c_props if p["kind"] == "fp_drop"}
        exp_map = {int(p["detection_id"]): p["box"] for p in c_props if p["kind"] == "lw_expand"}
        final_boxes: List[Tuple[int, float, float, float, float]] = []
        for d in srec["base_dets"]:
            did = int(d["detection_id"])
            if did in drop_dids:
                continue
            bx = exp_map.get(did, d["box"])
            final_boxes.append((int(d["cid"]), float(bx[0]), float(bx[1]), float(bx[2]), float(bx[3])))
        for p in c_props:
            if p["kind"] in ("root_add", "cap_add"):
                bx = p["box"]
                final_boxes.append((int(p["cid"]), float(bx[0]), float(bx[1]), float(bx[2]), float(bx[3])))
        if split == "val" and c_props:
            val_edits.append({"catalogNumber": cat, "stem": srec["stem"], "species": srec["species"], "edits": c_props})

        cv2.imwrite(str(det_dir / "images" / split / f"{srec['stem']}.jpg"), bgr, [int(cv2.IMWRITE_JPEG_QUALITY), 95])
        lines = []
        for cid, x1, y1, x2, y2 in final_boxes:
            x1c, y1c = max(0.0, min(float(w), x1)), max(0.0, min(float(h), y1))
            x2c, y2c = max(0.0, min(float(w), x2)), max(0.0, min(float(h), y2))
            bw, bh = x2c - x1c, y2c - y1c
            if bw >= 2.0 and bh >= 2.0:
                lines.append(f"{cid} {(0.5*(x1c+x2c))/w:.6f} {(0.5*(y1c+y2c))/h:.6f} {bw/w:.6f} {bh/h:.6f}")
        (det_dir / "labels" / split / f"{srec['stem']}.txt").write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")

    # Render numbered 25-panel zoomed QA contact sheets
    qa_dir = out_root / "qa_contact_sheets"
    if qa_dir.exists():
        shutil.rmtree(qa_dir)
    qa_dir.mkdir(parents=True, exist_ok=True)
    qa_paths: List[str] = []
    per_sheet, psz, th = 25, 560, 56
    for s_idx in range(0, len(chosen), per_sheet):
        chunk = chosen[s_idx : s_idx + per_sheet]
        n_rows = (len(chunk) + 4) // 5
        canvas = np.full((th + n_rows * psz, 5 * psz, 3), 235, dtype=np.uint8)
        canvas[:th, :] = (25, 30, 38)
        cv2.putText(
            canvas,
            f"Packera plant_detector Auto-QA Sheet {s_idx//per_sheet + 1:02d} (#{chunk[0]['sample_id']:03d}-#{chunk[-1]['sample_id']:03d}) | Red=ROOT-ADD | Magenta/Orange=CAP-ADD | Green=LW-EXP | RedX=FP-DROP",
            (14, 36), cv2.FONT_HERSHEY_SIMPLEX, 0.72, (255, 255, 255), 2, cv2.LINE_AA,
        )
        for j, p in enumerate(chunk):
            r, c = divmod(j, 5)
            bgr = img_cache.get(p["catalogNumber"])
            if bgr is not None:
                canvas[th + r * psz : th + (r + 1) * psz, c * psz : (c + 1) * psz] = _draw_proposal_panel(p, sheets[p["catalogNumber"]], bgr, psz)
        sp = qa_dir / f"det_qa_sheet_{s_idx//per_sheet + 1:02d}_ids_{chunk[0]['sample_id']:03d}_{chunk[-1]['sample_id']:03d}.png"
        _save_png_300dpi(sp, canvas)
        qa_paths.append(str(sp))

    counts = defaultdict(lambda: defaultdict(int))
    for p in chosen:
        counts[p["kind"]][p["split"]] += 1
    man_obj = {
        "n_active_sheets": len(active_cats),
        "n_edited_sheets": len(edited_cats),
        "n_replay_sheets": len(replay_cats),
        "n_train_sheets": sum(1 for c in active_cats if c not in val_cats),
        "n_val_sheets": sum(1 for c in active_cats if c in val_cats),
        "n_proposals": len(chosen),
        "counts_by_kind_split": {k: dict(v) for k, v in counts.items()},
        "qa_sheets": qa_paths,
        "proposals": chosen,
    }
    man_p.write_text(json.dumps(man_obj, indent=2), encoding="utf-8")
    (out_root / "val_edit_gt.json").write_text(json.dumps(val_edits, indent=2), encoding="utf-8")
    print(f"[Done] Built {len(active_cats)} sheets ({man_obj['n_train_sheets']} train / {man_obj['n_val_sheets']} val), {len(chosen)} proposals -> {out_root}")
    print(f"[Counts] {json.dumps(man_obj['counts_by_kind_split'])}")
    print(f"[QA Sheets] {len(qa_paths)} zoomed sheets in {qa_dir}")


if __name__ == "__main__":
    main()

