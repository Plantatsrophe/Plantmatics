#!/usr/bin/env python3
"""
Select balanced dissected-leaf `plant_detector` Round 3 proposals (`lobe_expand`,
`lobe_drop`, `frond_promote`), render zoomed 25-panel numbered 300-DPI QA contact
sheets, apply human veto IDs with `--lock-to-manifest`, and write the voucher-disjoint
9-class YOLO detection dataset (`yolo_det/`) plus `val_dissected_gt.json`.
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
from scripts.annotation_and_training.build_packera_plant_det_dataset import _load_sheet_bgr, _save_png_300dpi

_HDR_COLORS: Dict[str, Tuple[int, int, int]] = {
    "lobe_expand": (25, 115, 45),
    "lobe_drop": (35, 35, 165),
    "frond_promote": (135, 95, 20),
}
_HDR_TAGS: Dict[str, str] = {
    "lobe_expand": "LOBE-EXP",
    "lobe_drop": "LOBE-DROP",
    "frond_promote": "FROND-PRO",
}


def _draw_x_box(img: np.ndarray, p1: Tuple[int, int], p2: Tuple[int, int], color: Tuple[int, int, int], thick: int = 2) -> None:
    cv2.rectangle(img, p1, p2, color, thick, cv2.LINE_AA)
    cv2.line(img, p1, p2, color, thick, cv2.LINE_AA)
    cv2.line(img, (p1[0], p2[1]), (p2[0], p1[1]), color, thick, cv2.LINE_AA)


def _draw_dissected_panel(prop: Dict[str, Any], srec: Dict[str, Any], img_bgr: np.ndarray, panel_sz: int = 560) -> np.ndarray:
    """Render one zoomed 560x560 QA panel displaying before/after boxes, polygon, and removals."""
    h, w = img_bgr.shape[:2]
    bx1, by1, bx2, by2 = prop["box"]
    bw, bh = max(24.0, bx2 - bx1), max(24.0, by2 - by1)
    pad = max(55.0, max(bw, bh) * 0.42)
    cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
    cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))
    vis = img_bgr[cy1:cy2, cx1:cx2].copy()

    abs_dids = set(prop.get("absorbed_dids", []))
    drop_lw = set(prop.get("drop_dids", []))
    det_by_id = {int(d["detection_id"]): d for d in srec["base_dets"]}

    # Draw subtle existing context boxes first
    for d in srec["base_dets"]:
        did = int(d["detection_id"])
        if did == prop.get("detection_id") or did in abs_dids or did in drop_lw:
            continue
        dx1, dy1, dx2, dy2 = d["box"]
        if dx2 < cx1 or dx1 > cx2 or dy2 < cy1 or dy1 > cy2:
            continue
        p1, p2 = (int(round(dx1 - cx1)), int(round(dy1 - cy1))), (int(round(dx2 - cx1)), int(round(dy2 - cy1)))
        col_ctx = (150, 185, 150) if d["cid"] == 0 else ((170, 170, 195) if d["cid"] == 1 else (180, 140, 180))
        cv2.rectangle(vis, p1, p2, col_ctx, 1, cv2.LINE_AA)

    # Draw thin cyan polygon of the anchored leaf_segmenter mask so whole-leaf boundaries are obvious
    poly_lite = prop.get("meta", {}).get("poly_lite")
    if poly_lite and len(poly_lite) >= 3:
        pts = np.array([[int(round(px - cx1)), int(round(py - cy1))] for px, py in poly_lite], dtype=np.int32)
        cv2.polylines(vis, [pts], True, (255, 185, 0), 2, cv2.LINE_AA)

    # Draw swallowed/dropped inner boxes with X markers (Red = Leaf_WHOLE drop, Orange = Leaf_PARTIAL drop)
    for did in sorted(abs_dids | drop_lw):
        d = det_by_id.get(did)
        if d is None:
            continue
        dx1, dy1, dx2, dy2 = d["box"]
        p1, p2 = (int(round(dx1 - cx1)), int(round(dy1 - cy1))), (int(round(dx2 - cx1)), int(round(dy2 - cy1)))
        col_x = (0, 0, 255) if d["cid"] == 0 else (0, 140, 255)
        _draw_x_box(vis, p1, p2, col_x, thick=(2 if d["cid"] == 0 else 1))

    # Draw original seed box in yellow (for lobe_expand / frond_promote) and surviving/new box in bright green
    kind = prop["kind"]
    if kind == "lobe_expand" and "orig_box" in prop:
        ox1, oy1, ox2, oy2 = prop["orig_box"]
        cv2.rectangle(vis, (int(round(ox1 - cx1)), int(round(oy1 - cy1))), (int(round(ox2 - cx1)), int(round(oy2 - cy1))), (0, 255, 255), 2, cv2.LINE_AA)
    p1 = (int(round(bx1 - cx1)), int(round(by1 - cy1)))
    p2 = (int(round(bx2 - cx1)), int(round(by2 - cy1)))
    cv2.rectangle(vis, p1, p2, (40, 240, 30), 3, cv2.LINE_AA)

    hdr_h = 74
    vh, vw = vis.shape[:2]
    sc = min(panel_sz / max(vw, 1), (panel_sz - hdr_h) / max(vh, 1))
    rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((panel_sz, panel_sz, 3), 245, dtype=np.uint8)
    panel[:hdr_h, :] = _HDR_COLORS.get(kind, (80, 80, 80))
    y0, x0 = hdr_h + ((panel_sz - hdr_h) - rsz.shape[0]) // 2, (panel_sz - rsz.shape[1]) // 2
    panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz

    # Bold high-contrast sample number badge on top-left of header
    cv2.rectangle(panel, (0, 0), (138, hdr_h), (15, 18, 24), -1)
    cv2.putText(panel, f"#{prop['sample_id']:03d}", (10, 50), cv2.FONT_HERSHEY_DUPLEX, 1.35, (0, 255, 255), 3, cv2.LINE_AA)

    sp_s = str(prop["species"]).replace("Packera ", "P. ")
    meta = prop.get("meta", {})
    if kind == "lobe_expand":
        extra = f"+{int(round(100 * meta.get('area_gain_frac', 0)))}% sol:{meta.get('orig_sol', 0):.2f}->{meta.get('new_sol', 0):.2f}"
    elif kind == "lobe_drop":
        extra = f"dropLW={meta.get('n_dropped_lw', 0)} dropLP={meta.get('n_dropped_lp', 0)} sol={meta.get('solidity', 0):.2f}"
    else:
        extra = f"sol={meta.get('solidity', 0):.2f} pth={meta.get('peri_to_hull', 0):.1f} abs={meta.get('n_absorbed', 0)}"
    l1 = f"{_HDR_TAGS[kind]} | {sp_s} [{prop['split']}]"
    l2 = f"{prop['catalogNumber']} | {extra}"
    cv2.putText(panel, l1[:34], (148, 30), cv2.FONT_HERSHEY_SIMPLEX, 0.66, (255, 255, 255), 2, cv2.LINE_AA)
    cv2.putText(panel, l2[:42], (148, 60), cv2.FONT_HERSHEY_SIMPLEX, 0.54, (230, 242, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (panel_sz - 1, panel_sz - 1), (40, 40, 40), 2)
    return panel


def _round_robin_species_select(
    pool: List[Dict[str, Any]],
    lim_total: int,
    lim_per_voucher: int,
    priority_species: Tuple[str, ...] = (),
) -> List[Dict[str, Any]]:
    """Select high-scoring proposals balanced across target dissected species and vouchers."""
    by_sp: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for p in pool:
        by_sp[str(p["species"])].append(p)
    for sp in by_sp:
        by_sp[sp].sort(key=lambda r: (-float(r["score"]), r["catalogNumber"], r["proposal_key"]))

    sp_order = [s for s in priority_species if s in by_sp] + sorted(s for s in by_sp if s not in priority_species)
    selected: List[Dict[str, Any]] = []
    per_v: Dict[str, int] = defaultdict(int)
    pos = {sp: 0 for sp in sp_order}
    # Give priority species (e.g. P. millefolia for frond_promote) 2 picks per round
    while len(selected) < lim_total:
        prog = False
        for sp in sp_order:
            n_picks = 2 if sp in priority_species else 1
            for _ in range(n_picks):
                if len(selected) >= lim_total:
                    break
                lst = by_sp[sp]
                while pos[sp] < len(lst):
                    cand = lst[pos[sp]]
                    pos[sp] += 1
                    if per_v[cand["catalogNumber"]] >= lim_per_voucher:
                        continue
                    per_v[cand["catalogNumber"]] += 1
                    selected.append(dict(cand))
                    prog = True
                    break
        if not prog:
            break
    return selected


def apply_dissected_edits_to_base_dets(
    base_dets: Sequence[Dict[str, Any]],
    sheet_props: Sequence[Dict[str, Any]],
) -> List[Tuple[int, float, float, float, float]]:
    """Apply lobe_expand, lobe_drop, and frond_promote edits cleanly onto base_dets."""
    drop_dids: Set[int] = set()
    exp_map: Dict[int, List[float]] = {}
    new_fronds: List[List[float]] = []

    for p in sheet_props:
        drop_dids.update(int(x) for x in p.get("absorbed_dids", []))
        drop_dids.update(int(x) for x in p.get("drop_dids", []))
        if p["kind"] == "lobe_expand" and p.get("detection_id") is not None:
            exp_map[int(p["detection_id"])] = list(p["box"])
        elif p["kind"] == "frond_promote":
            if p.get("detection_id") is not None:
                drop_dids.add(int(p["detection_id"]))
            new_fronds.append(list(p["box"]))

    # Never drop an expanded box itself
    drop_dids -= set(exp_map.keys())
    out: List[Tuple[int, float, float, float, float]] = []
    for d in base_dets:
        did = int(d["detection_id"])
        if did in drop_dids:
            continue
        bx = exp_map.get(did, d["box"])
        out.append((int(d["cid"]), float(bx[0]), float(bx[1]), float(bx[2]), float(bx[3])))
    for fb in new_fronds:
        out.append((0, float(fb[0]), float(fb[1]), float(fb[2]), float(fb[3])))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Build QA-curated dissected-leaf Packera plant_detector dataset.")
    parser.add_argument("--proposals-json", type=Path, default=Path("data/annotations/packera_dissected_det_r3/dissected_det_proposals.json"))
    parser.add_argument("--out-root", type=Path, default=Path("data/annotations/packera_dissected_det_r3"))
    parser.add_argument("--max-lobe-expand", type=int, default=85)
    parser.add_argument("--max-lobe-drop", type=int, default=55)
    parser.add_argument("--max-frond-promote", type=int, default=70)
    parser.add_argument("--replay-sheets", type=int, default=110)
    parser.add_argument("--edited-oversample", type=int, default=2, help="Train-split repetition factor for edited dissected sheets")
    parser.add_argument("--exclude-ids", type=str, default="")
    parser.add_argument("--lock-to-manifest", action="store_true")
    parser.add_argument("--copy-qa-dir", type=Path, default=None)
    args = parser.parse_args()

    raw = json.loads(args.proposals_json.read_text(encoding="utf-8"))
    sheets: Dict[str, Dict[str, Any]] = raw["sheets"]
    all_props: List[Dict[str, Any]] = raw["proposals"]

    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    excl_p = out_root / "excluded_proposal_keys.json"
    excluded: Set[str] = set(json.loads(excl_p.read_text(encoding="utf-8"))) if excl_p.is_file() else set()
    man_p = out_root / "dissected_qa_manifest.json"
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

    specs_sel = [
        ("lobe_expand", args.max_lobe_expand, 2, ("Packera glabella", "Packera tampicana")),
        ("lobe_drop", args.max_lobe_drop, 2, ("Packera glabella", "Packera anonyma", "Packera plattensis")),
        ("frond_promote", args.max_frond_promote, 3, ("Packera millefolia", "Packera tampicana")),
    ]
    chosen: List[Dict[str, Any]] = []
    for kind, lim_tot, lim_v, prio_sp in specs_sel:
        pool = [
            p for p in all_props
            if p["kind"] == kind and p["proposal_key"] not in excluded and (not allowed or p["proposal_key"] in allowed)
        ]
        chosen.extend(_round_robin_species_select(pool, lim_tot, lim_v, prio_sp))

    edited_cats = sorted({p["catalogNumber"] for p in chosen})
    replay_pool = [c for c, s in sorted(sheets.items()) if c not in edited_cats and s.get("is_replay_anchor")]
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
    k_ord = {"lobe_expand": 0, "lobe_drop": 1, "frond_promote": 2, "replay": 3}
    kinds_by_cat: Dict[str, Set[str]] = defaultdict(set)
    for p in chosen:
        kinds_by_cat[p["catalogNumber"]].add(p["kind"])
    ordered_cats = sorted(
        active_cats,
        key=lambda c: (min((k_ord.get(k, 3) for k in kinds_by_cat.get(c, {"replay"})), default=3), sheets[c]["species"], c),
    )
    val_cats: Set[str] = {c for idx, c in enumerate(ordered_cats) if idx % 5 == 2}
    chosen.sort(key=lambda r: (k_ord.get(r["kind"], 9), r["species"], r["catalogNumber"], r["proposal_key"]))
    for i, p in enumerate(chosen, start=1):
        p["sample_id"] = i
        p["split"] = "val" if p["catalogNumber"] in val_cats else "train"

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
    val_replays: List[Dict[str, Any]] = []
    n_train_entries = 0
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
        final_boxes = apply_dissected_edits_to_base_dets(srec["base_dets"], c_props)

        if split == "val":
            if c_props:
                det_by_id = {int(d["detection_id"]): d for d in srec["base_dets"]}
                enriched = []
                for p in c_props:
                    pe = dict(p)
                    pe["drop_boxes"] = [det_by_id[did]["box"] for did in p.get("drop_dids", []) if did in det_by_id]
                    pe["absorbed_boxes"] = [det_by_id[did]["box"] for did in p.get("absorbed_dids", []) if did in det_by_id]
                    enriched.append(pe)
                val_edits.append({
                    "catalogNumber": cat, "stem": srec["stem"], "species": srec["species"],
                    "width": w, "height": h, "edits": enriched, "base_dets": srec["base_dets"],
                })
            else:
                val_replays.append({
                    "catalogNumber": cat, "stem": srec["stem"], "species": srec["species"],
                    "width": w, "height": h, "base_dets": srec["base_dets"],
                })

        lines = []
        for cid, x1, y1, x2, y2 in final_boxes:
            x1c, y1c = max(0.0, min(float(w), x1)), max(0.0, min(float(h), y1))
            x2c, y2c = max(0.0, min(float(w), x2)), max(0.0, min(float(h), y2))
            bw, bh = x2c - x1c, y2c - y1c
            if bw >= 2.0 and bh >= 2.0:
                lines.append(f"{cid} {(0.5 * (x1c + x2c)) / w:.6f} {(0.5 * (y1c + y2c)) / h:.6f} {bw / w:.6f} {bh / h:.6f}")
        lbl_txt = "\n".join(lines) + ("\n" if lines else "")

        reps = max(1, int(args.edited_oversample)) if (split == "train" and c_props) else 1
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
            f"Packera Dissected-Leaf R3 QA Sheet {s_idx // per_sheet + 1:02d} (#{chunk[0]['sample_id']:03d}-#{chunk[-1]['sample_id']:03d}) | Green=Whole Leaf | Yellow=Orig Lobe | RedX=Drop LW | OrangeX=Drop LP",
            (14, 36), cv2.FONT_HERSHEY_SIMPLEX, 0.66, (255, 255, 255), 2, cv2.LINE_AA,
        )
        for j, p in enumerate(chunk):
            r, c = divmod(j, 5)
            bgr = img_cache.get(p["catalogNumber"])
            if bgr is not None:
                canvas[th + r * psz : th + (r + 1) * psz, c * psz : (c + 1) * psz] = _draw_dissected_panel(p, sheets[p["catalogNumber"]], bgr, psz)
        sp = qa_dir / f"dissected_qa_sheet_{s_idx // per_sheet + 1:02d}_ids_{chunk[0]['sample_id']:03d}_{chunk[-1]['sample_id']:03d}.png"
        _save_png_300dpi(sp, canvas)
        qa_paths.append(str(sp))

    if args.copy_qa_dir is not None:
        args.copy_qa_dir.mkdir(parents=True, exist_ok=True)
        for old_f in args.copy_qa_dir.glob("dissected_qa_sheet_*.png"):
            old_f.unlink()
        for qp in qa_paths:
            shutil.copy2(qp, args.copy_qa_dir / Path(qp).name)

    counts = defaultdict(lambda: defaultdict(int))
    by_sp = defaultdict(lambda: defaultdict(int))
    for p in chosen:
        counts[p["kind"]][p["split"]] += 1
        by_sp[p["species"]][p["kind"]] += 1
    man_obj = {
        "n_active_sheets": len(active_cats),
        "n_edited_sheets": len(edited_cats),
        "n_replay_sheets": len(replay_cats),
        "n_train_sheets": sum(1 for c in active_cats if c not in val_cats),
        "n_train_entries": n_train_entries,
        "n_val_sheets": sum(1 for c in active_cats if c in val_cats),
        "n_proposals": len(chosen),
        "counts_by_kind_split": {k: dict(v) for k, v in counts.items()},
        "counts_by_species_kind": {k: dict(v) for k, v in sorted(by_sp.items())},
        "qa_sheets": qa_paths,
        "proposals": chosen,
    }
    man_p.write_text(json.dumps(man_obj, indent=2), encoding="utf-8")
    (out_root / "val_dissected_gt.json").write_text(json.dumps({"edits": val_edits, "replays": val_replays}, indent=2), encoding="utf-8")
    print(f"[Done] Built {len(active_cats)} sheets ({man_obj['n_train_sheets']} train / {n_train_entries} entries, {man_obj['n_val_sheets']} val), {len(chosen)} proposals -> {out_root}")
    print(f"[Counts] {json.dumps(man_obj['counts_by_kind_split'])}")
    print(f"[BySpecies] {json.dumps(man_obj['counts_by_species_kind'])}")
    print(f"[QA Sheets] {len(qa_paths)} zoomed sheets in {qa_dir}")


if __name__ == "__main__":
    main()
