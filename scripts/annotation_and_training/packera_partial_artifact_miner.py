#!/usr/bin/env python3
"""
Fast automated miner for `Leaf_WHOLE (0) -> Leaf_PARTIAL (1)` voucher-artifact
demotions (`PART-OVERLAP`, `PART-DAMAGED`, `PART-TAPE`, `PART-LOBE`) directly from
existing `data/plantmatics.sqlite` (`extracted_leaves`) and
`data/lm3_project/plantmatics/plantmatics.sqlite` (`plant_detection`, `specimen`).

Also mines high-signal Round 2 hard-root / hard-capitulum replay anchor sheets
and exports giant-badge 300-DPI 25-panel QA contact sheets for human-in-the-loop
veto review before unified Round 3.5 `plant_detector` training.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_ROOT = (PROJECT_ROOT / "LeafMachine3").resolve()
for _p in (str(LM3_ROOT), str(PROJECT_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from leafmachine3.inference import ultra_replacements as ultra_rep
from scripts.annotation_and_training.build_packera_plant_det_dataset import _save_png_300dpi
from scripts.annotation_and_training.packera_dissected_seg_utils import _run_round2_base_dets
from scripts.annotation_and_training.packera_plant_det_miner import (
    _ARCHIVAL_EXCLUDE,
    _iou,
    _overlap_frac_of_a,
)

DISSECTED_TAXA: Set[str] = {
    "Packera glabella",
    "Packera tampicana",
    "Packera millefolia",
    "Packera anonyma",
    "Packera plattensis",
}
_HDR_COLORS: Dict[str, Tuple[int, int, int]] = {
    "part_overlap": (25, 65, 165),
    "part_damaged": (35, 35, 155),
    "part_tape": (125, 40, 130),
    "part_lobe": (20, 105, 145),
}
_HDR_TAGS: Dict[str, str] = {
    "part_overlap": "PART-OVERLAP",
    "part_damaged": "PART-DAMAGED",
    "part_tape": "PART-TAPE",
    "part_lobe": "PART-LOBE",
}


def _box_touches_within(a: Sequence[float], b: Sequence[float], margin: float = 20.0) -> bool:
    return not (a[2] + margin < b[0] or b[2] + margin < a[0] or a[3] + margin < b[1] or b[3] + margin < a[1])


def _draw_partial_panel(
    prop: Dict[str, Any],
    srec: Dict[str, Any],
    img_bgr: np.ndarray,
    panel_sz: int = 560,
) -> np.ndarray:
    """Render one zoomed 560x560 QA panel with giant yellow #ID badge for LW -> PARTIAL demotion."""
    h, w = img_bgr.shape[:2]
    bx1, by1, bx2, by2 = prop["box"]
    bw, bh = max(24.0, bx2 - bx1), max(24.0, by2 - by1)
    pad = max(70.0, max(bw, bh) * 0.65)
    cx1, cy1 = max(0, int(math.floor(bx1 - pad))), max(0, int(math.floor(by1 - pad)))
    cx2, cy2 = min(w, int(math.ceil(bx2 + pad))), min(h, int(math.ceil(by2 + pad)))
    vis = img_bgr[cy1:cy2, cx1:cx2].copy()

    # Muted neighboring context boxes (thin green = other Leaf_WHOLE, thin gray = existing Leaf_PARTIAL)
    for d in srec["base_dets"]:
        if int(d["detection_id"]) == int(prop["detection_id"]):
            continue
        dx1, dy1, dx2, dy2 = d["box"]
        if dx2 < cx1 or dx1 > cx2 or dy2 < cy1 or dy1 > cy2:
            continue
        p1 = (int(round(dx1 - cx1)), int(round(dy1 - cy1)))
        p2 = (int(round(dx2 - cx1)), int(round(dy2 - cy1)))
        col_c = (110, 195, 110) if d["cid"] == 0 else ((155, 155, 175) if d["cid"] == 1 else (170, 130, 170))
        cv2.rectangle(vis, p1, p2, col_c, 1, cv2.LINE_AA)

    # Target box being demoted from Leaf_WHOLE -> Leaf_PARTIAL in bright thick orange-red
    p1 = (int(round(bx1 - cx1)), int(round(by1 - cy1)))
    p2 = (int(round(bx2 - cx1)), int(round(by2 - cy1)))
    cv2.rectangle(vis, p1, p2, (0, 90, 255), 4, cv2.LINE_AA)
    cv2.putText(vis, "LW->PARTIAL", (p1[0] + 4, max(22, p1[1] + 22)), cv2.FONT_HERSHEY_SIMPLEX, 0.58, (0, 0, 0), 3, cv2.LINE_AA)
    cv2.putText(vis, "LW->PARTIAL", (p1[0] + 4, max(22, p1[1] + 22)), cv2.FONT_HERSHEY_SIMPLEX, 0.58, (0, 200, 255), 2, cv2.LINE_AA)

    hdr_h = 74
    vh, vw = vis.shape[:2]
    sc = min(panel_sz / max(vw, 1), (panel_sz - hdr_h) / max(vh, 1))
    rsz = cv2.resize(vis, (max(1, int(round(vw * sc))), max(1, int(round(vh * sc)))), interpolation=cv2.INTER_AREA if sc < 1.0 else cv2.INTER_LINEAR)
    panel = np.full((panel_sz, panel_sz, 3), 245, dtype=np.uint8)
    kind = str(prop["kind"])
    panel[:hdr_h, :] = _HDR_COLORS.get(kind, (80, 80, 80))
    y0, x0 = hdr_h + ((panel_sz - hdr_h) - rsz.shape[0]) // 2, (panel_sz - rsz.shape[1]) // 2
    panel[y0 : y0 + rsz.shape[0], x0 : x0 + rsz.shape[1]] = rsz

    cv2.rectangle(panel, (0, 0), (138, hdr_h), (15, 18, 24), -1)
    cv2.putText(panel, f"#{prop['sample_id']:03d}", (10, 50), cv2.FONT_HERSHEY_DUPLEX, 1.35, (0, 255, 255), 3, cv2.LINE_AA)

    sp_s = str(prop["species"]).replace("Packera ", "P. ")
    meta = prop.get("meta", {})
    l1 = f"{_HDR_TAGS.get(kind, kind)} | {sp_s}"
    l2 = f"{prop['catalogNumber']} | {meta.get('reason_short', '')}"
    cv2.putText(panel, l1[:34], (148, 30), cv2.FONT_HERSHEY_SIMPLEX, 0.66, (255, 255, 255), 2, cv2.LINE_AA)
    cv2.putText(panel, l2[:42], (148, 60), cv2.FONT_HERSHEY_SIMPLEX, 0.52, (230, 242, 255), 1, cv2.LINE_AA)
    cv2.rectangle(panel, (0, 0), (panel_sz - 1, panel_sz - 1), (40, 40, 40), 2)
    return panel


def _collect_artifact_candidates(
    pcon: sqlite3.Connection,
    lcon: sqlite3.Connection,
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]]]:
    """Scan extracted_leaves + LM3 detections purely in SQLite/CPU to shortlist artifact sheets."""
    v_by_stem: Dict[str, Tuple[str, str]] = {}
    for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE image_path IS NOT NULL;").fetchall():
        c_s, sp_s = str(cat).strip(), str(sp or "Packera sp.").strip()
        v_by_stem[Path(str(ip)).stem] = (c_s, sp_s)
        v_by_stem[c_s] = (c_s, sp_s)

    spec_by_cat: Dict[str, Dict[str, Any]] = {}
    for row in lcon.execute("SELECT specimen_id, image_stem, working_path, original_path, width, height, work_scale FROM specimen;").fetchall():
        stem = str(row["image_stem"])
        hit = v_by_stem.get(stem) or (v_by_stem.get(Path(str(row["original_path"])).stem) if row["original_path"] else None)
        if not hit:
            continue
        cat, sp = hit
        wp = str(row["working_path"] or "")
        if not wp or not Path(wp).is_file():
            continue
        spec_by_cat[cat] = {
            "specimen_id": int(row["specimen_id"]), "catalogNumber": cat, "species": sp,
            "stem": stem, "work_path": wp, "orig_path": str(row["original_path"] or wp),
            "width": int(row["width"] or 0), "height": int(row["height"] or 0),
            "work_scale": float(row["work_scale"] or 1.0),
        }

    # Query extracted_leaves for damaged, clumped, tape-bleed, and dissected single-lobe suspects
    raw_cands: List[Dict[str, Any]] = []
    q = """
        SELECT catalogNumber, leaf_id, solidity, area_px, area_mm2,
               bbox_x1, bbox_y1, bbox_x2, bbox_y2,
               bilateral_dice, si_a, bilateral_lobe_symmetry, n_lamina_components,
               hole_area_frac, lamina_curvature, qc_flag_reason
        FROM extracted_leaves
        WHERE bbox_x1 IS NOT NULL AND bbox_x2 IS NOT NULL
    """
    for r in pcon.execute(q).fetchall():
        cat = str(r["catalogNumber"]).strip()
        srec = spec_by_cat.get(cat)
        if srec is None:
            continue
        sp = srec["species"]
        ws = float(srec["work_scale"] or 1.0)
        bx = [float(r["bbox_x1"]) * ws, float(r["bbox_y1"]) * ws, float(r["bbox_x2"]) * ws, float(r["bbox_y2"]) * ws]
        if (bx[2] - bx[0]) < 24.0 or (bx[3] - bx[1]) < 24.0:
            continue
        qfr = str(r["qc_flag_reason"] or "")
        sol = float(r["solidity"] or 0.0)
        sia = abs(float(r["si_a"] or 0.0))
        bdice = float(r["bilateral_dice"] or 1.0)
        bls = int(r["bilateral_lobe_symmetry"] or 0)
        n_comp = int(r["n_lamina_components"] or 1)
        hfrac = float(r["hole_area_frac"] or 0.0)
        curv = float(r["lamina_curvature"] or 0.0)
        amm2 = float(r["area_mm2"] or 0.0)
        apx = float(r["area_px"] or 0.0)

        kind: Optional[str] = None
        score = 0.0
        reason = ""
        if "PAPER_OR_TAPE_MASK_BLEED" in qfr:
            kind = "part_tape"
            score = 5.0 + (1.0 if sp in DISSECTED_TAXA else 0.0)
            reason = f"tape/bleed sol={sol:.2f}"
        elif ("SEVERE_HERBIVORY_HOLES" in qfr and hfrac >= 0.08) or (
            "DEGRADED_OR_TATTERED_BLADE" in qfr and bls == 0 and (sia >= 0.36 or bdice <= 0.48)
        ) or ("FOLDED_MIDVEIN_TRACE" in qfr and curv >= 48.0 and sia >= 0.30) or ("APICAL_TIP_FOLD" in qfr and sia >= 0.35):
            kind = "part_damaged"
            score = 3.5 + min(hfrac * 15.0, 2.5) + sia * 2.5 + (0.8 if sp in DISSECTED_TAXA else 0.0)
            reason = f"holes={hfrac:.2f} sia={sia:.2f} curv={curv:.0f}"
        elif "UNRESOLVED_CLUMP" in qfr and bls == 0 and (n_comp >= 2 or bdice <= 0.52 or sol <= 0.72):
            kind = "part_overlap"
            score = 3.8 + min(n_comp, 4) * 0.6 + (1.0 - bdice) * 2.0 + (0.8 if sp in DISSECTED_TAXA else 0.0)
            reason = f"clump nc={n_comp} bd={bdice:.2f}"
        elif sp in ("Packera glabella", "Packera tampicana") and sol >= 0.80 and ((0 < amm2 <= 380.0) or (amm2 <= 0 and apx <= 14000.0)):
            kind = "part_lobe"
            score = 3.2 + (sol - 0.75) * 8.0
            reason = f"iso_lobe sol={sol:.2f}"

        if kind is not None:
            raw_cands.append({
                "catalogNumber": cat, "species": sp, "leaf_id": str(r["leaf_id"]),
                "kind": kind, "approx_box": bx, "score": round(score, 4), "reason_short": reason,
            })

    return spec_by_cat, raw_cands


def main() -> None:
    parser = argparse.ArgumentParser(description="Mine Leaf_WHOLE -> Leaf_PARTIAL artifact QA pool.")
    parser.add_argument("--plantmatics-db", type=Path, default=Path("data/plantmatics.sqlite"))
    parser.add_argument("--lm3-db", type=Path, default=Path("data/lm3_project/plantmatics/plantmatics.sqlite"))
    parser.add_argument("--det-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/plant_detector/model.onnx"))
    parser.add_argument("--out-root", type=Path, default=Path("data/annotations/packera_partial_r35"))
    parser.add_argument("--max-overlap", type=int, default=50)
    parser.add_argument("--max-damaged", type=int, default=45)
    parser.add_argument("--max-tape", type=int, default=25)
    parser.add_argument("--max-lobe", type=int, default=55)
    parser.add_argument("--copy-qa-dir", type=Path, default=None)
    args = parser.parse_args()

    pcon = sqlite3.connect(f"file:{args.plantmatics_db.resolve()}?mode=ro", uri=True)
    pcon.row_factory = sqlite3.Row
    lcon = sqlite3.connect(f"file:{args.lm3_db.resolve()}?mode=ro", uri=True)
    lcon.row_factory = sqlite3.Row
    try:
        spec_by_cat, raw_cands = _collect_artifact_candidates(pcon, lcon)
    finally:
        pcon.close()

    # Pre-select diverse high-scoring candidates per bucket before running Round 2 base_dets on GPU
    quotas = {
        "part_overlap": args.max_overlap,
        "part_damaged": args.max_damaged,
        "part_tape": args.max_tape,
        "part_lobe": args.max_lobe,
    }
    by_kind_sp: Dict[str, Dict[str, List[Dict[str, Any]]]] = defaultdict(lambda: defaultdict(list))
    for c in raw_cands:
        by_kind_sp[c["kind"]][c["species"]].append(c)
    for k in by_kind_sp:
        for sp in by_kind_sp[k]:
            by_kind_sp[k][sp].sort(key=lambda r: (-float(r["score"]), r["catalogNumber"], r["leaf_id"]))

    pre_sel_by_cat: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for kind, lim in quotas.items():
        # Over-sample 1.5x before Round 2 base_dets IoU matching + overlap verification
        target_n = int(math.ceil(lim * 1.5))
        sp_list = sorted(by_kind_sp[kind].keys(), key=lambda s: (0 if s in DISSECTED_TAXA else 1, s))
        pos = {sp: 0 for sp in sp_list}
        per_v: Dict[str, int] = defaultdict(int)
        picked = 0
        while picked < target_n:
            prog = False
            for sp in sp_list:
                if picked >= target_n:
                    break
                lst = by_kind_sp[kind][sp]
                while pos[sp] < len(lst):
                    cand = lst[pos[sp]]
                    pos[sp] += 1
                    if per_v[cand["catalogNumber"]] >= 3:
                        continue
                    per_v[cand["catalogNumber"]] += 1
                    pre_sel_by_cat[cand["catalogNumber"]].append(cand)
                    picked += 1
                    prog = True
                    break
            if not prog:
                break

    print(f"[PreSelect] Shortlisted {sum(len(v) for v in pre_sel_by_cat.values())} candidates across {len(pre_sel_by_cat)} sheets", flush=True)

    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    det_model = ultra_rep.YOLO(str(args.det_onnx.resolve()), task="detect", providers=prov)

    sheets_out: Dict[str, Dict[str, Any]] = {}
    verified_props: List[Dict[str, Any]] = []
    seen_hashes: Set[str] = set()
    try:
        for cat in sorted(pre_sel_by_cat.keys()):
            srec = spec_by_cat[cat]
            img_bgr = cv2.imread(srec["work_path"], cv2.IMREAD_COLOR)
            if img_bgr is None or img_bgr.size == 0:
                continue
            h, w = img_bgr.shape[:2]
            th = hashlib.md5(cv2.resize(img_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
            if th in seen_hashes:
                continue
            seen_hashes.add(th)
            sid = srec["specimen_id"]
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
            lw_dets = [d for d in base_dets if d["cid"] == 0]
            lp_dets = [d for d in base_dets if d["cid"] == 1]
            if not lw_dets:
                continue

            sheets_out[cat] = {
                "catalogNumber": cat, "species": srec["species"], "stem": srec["stem"],
                "work_path": srec["work_path"], "orig_path": srec["orig_path"],
                "width": w, "height": h, "is_replay_anchor": False, "base_dets": base_dets,
            }

            used_dids: Set[int] = set()
            for cand in pre_sel_by_cat[cat]:
                best_d, best_i = None, 0.45
                for d in lw_dets:
                    if int(d["detection_id"]) in used_dids:
                        continue
                    iv = _iou(d["box"], cand["approx_box"])
                    if iv > best_i:
                        best_i = iv
                        best_d = d
                if best_d is None:
                    continue
                did = int(best_d["detection_id"])
                b = best_d["box"]
                kind = cand["kind"]
                # Extra spatial verification for part_lobe (must touch adjacent LP/LW cluster) and part_overlap
                if kind == "part_lobe":
                    adj_lp = sum(1 for lp in lp_dets if _box_touches_within(b, lp["box"], 22.0))
                    adj_lw = sum(1 for lw in lw_dets if lw["detection_id"] != did and _box_touches_within(b, lw["box"], 16.0))
                    if adj_lp == 0 and adj_lw == 0:
                        continue
                elif kind == "part_overlap":
                    ov_lw = max((_overlap_frac_of_a(b, lw["box"]) for lw in lw_dets if lw["detection_id"] != did), default=0.0)
                    ov_lp = sum(1 for lp in lp_dets if _overlap_frac_of_a(lp["box"], b) >= 0.30 or _overlap_frac_of_a(b, lp["box"]) >= 0.30)
                    if ov_lw < 0.20 and ov_lp < 2 and "clump" not in cand["reason_short"]:
                        continue

                used_dids.add(did)
                verified_props.append({
                    "proposal_key": f"{cat}__lw2part__{did}",
                    "kind": kind, "action": "lw_to_partial",
                    "catalogNumber": cat, "species": srec["species"],
                    "detection_id": did, "cid": 1, "cls_name": "Leaf_PARTIAL",
                    "box": b, "score": cand["score"],
                    "meta": {"reason_short": cand["reason_short"], "orig_conf": best_d["conf"]},
                })
    finally:
        lcon.close()

    # Select final balanced pool per kind capped at quotas
    final_props: List[Dict[str, Any]] = []
    for kind, lim in quotas.items():
        pool = [p for p in verified_props if p["kind"] == kind]
        pool.sort(key=lambda r: (-float(r["score"]), r["catalogNumber"], r["proposal_key"]))
        per_v: Dict[str, int] = defaultdict(int)
        for p in pool:
            if sum(1 for x in final_props if x["kind"] == kind) >= lim:
                break
            if per_v[p["catalogNumber"]] >= 3:
                continue
            per_v[p["catalogNumber"]] += 1
            final_props.append(p)

    k_ord = {"part_overlap": 0, "part_damaged": 1, "part_tape": 2, "part_lobe": 3}
    final_props.sort(key=lambda r: (k_ord.get(r["kind"], 9), r["species"], r["catalogNumber"], r["proposal_key"]))
    for i, p in enumerate(final_props, start=1):
        p["sample_id"] = i

    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    qa_dir = out_root / "qa_contact_sheets"
    if qa_dir.exists():
        shutil.rmtree(qa_dir)
    qa_dir.mkdir(parents=True, exist_ok=True)

    # Render giant-badge 25-panel QA contact sheets
    img_cache: Dict[str, np.ndarray] = {}
    for cat in sorted({p["catalogNumber"] for p in final_props}):
        im = cv2.imread(sheets_out[cat]["work_path"], cv2.IMREAD_COLOR)
        if im is not None:
            img_cache[cat] = im

    qa_paths: List[str] = []
    per_sheet, psz, th = 25, 560, 56
    for s_idx in range(0, len(final_props), per_sheet):
        chunk = final_props[s_idx : s_idx + per_sheet]
        n_rows = (len(chunk) + 4) // 5
        canvas = np.full((th + n_rows * psz, 5 * psz, 3), 235, dtype=np.uint8)
        canvas[:th, :] = (25, 30, 38)
        cv2.putText(
            canvas,
            f"Packera Leaf_PARTIAL Routing QA Sheet {s_idx // per_sheet + 1:02d} (#{chunk[0]['sample_id']:03d}-#{chunk[-1]['sample_id']:03d}) | Orange-Red Box = Demote Leaf_WHOLE -> Leaf_PARTIAL | Drop ONLY clean intact leaves",
            (14, 36), cv2.FONT_HERSHEY_SIMPLEX, 0.62, (255, 255, 255), 2, cv2.LINE_AA,
        )
        for j, p in enumerate(chunk):
            r, c = divmod(j, 5)
            bgr = img_cache.get(p["catalogNumber"])
            if bgr is not None:
                canvas[th + r * psz : th + (r + 1) * psz, c * psz : (c + 1) * psz] = _draw_partial_panel(p, sheets_out[p["catalogNumber"]], bgr, psz)
        sp = qa_dir / f"partial_qa_sheet_{s_idx // per_sheet + 1:02d}_ids_{chunk[0]['sample_id']:03d}_{chunk[-1]['sample_id']:03d}.png"
        _save_png_300dpi(sp, canvas)
        qa_paths.append(str(sp))

    if args.copy_qa_dir is not None:
        args.copy_qa_dir.mkdir(parents=True, exist_ok=True)
        for old_f in args.copy_qa_dir.glob("partial_qa_sheet_*.png"):
            old_f.unlink()
        for qp in qa_paths:
            shutil.copy2(qp, args.copy_qa_dir / Path(qp).name)

    by_k: Dict[str, int] = defaultdict(int)
    by_sp: Dict[str, int] = defaultdict(int)
    for p in final_props:
        by_k[p["kind"]] += 1
        by_sp[p["species"]] += 1
    out_obj = {
        "n_sheets": len({p["catalogNumber"] for p in final_props}),
        "n_proposals": len(final_props),
        "counts_by_kind": dict(by_k),
        "counts_by_species": dict(sorted(by_sp.items())),
        "qa_sheets": qa_paths,
        "sheets": {c: sheets_out[c] for c in sorted({p["catalogNumber"] for p in final_props})},
        "proposals": final_props,
    }
    (out_root / "partial_artifact_proposals.json").write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"[Done] Mined {len(final_props)} Leaf_WHOLE->Leaf_PARTIAL proposals across {out_obj['n_sheets']} sheets -> {out_root}", flush=True)
    print(f"[Kinds] {json.dumps(dict(by_k))}", flush=True)
    print(f"[Species] {json.dumps(dict(sorted(by_sp.items())))}", flush=True)
    print(f"[QA Sheets] {len(qa_paths)} sheets copied to {args.copy_qa_dir or qa_dir}", flush=True)


if __name__ == "__main__":
    main()
