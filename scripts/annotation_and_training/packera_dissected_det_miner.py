#!/usr/bin/env python3
"""
Automated dissected-leaf proposal miner for Packera `plant_detector` (`yolo26x_det_1280`)
running inside `.venv_LM3` on CUDA. Targets highly lobed and bipinnatisect taxa
(Packera millefolia, P. glabella, P. tampicana, P. anonyma, P. plattensis) plus
clean Round 2 replay anchors across entire-leaved congeners.

Generates base labels directly from the installed Round 2 `plant_detector` ONNX at
`conf=0.275` (preserving all Round 2 Roots, Capitula, and entire-leaf gains) and
mines three surgical dissected-leaf box edits:
  1. `lobe_expand`: Expands clipped terminal/lateral-lobe `Leaf_WHOLE` boxes to the
     full pinnatifid/lyrate leaf via 2-pass re-centered Round 2 `leaf_segmenter`,
     marking swallowed inner sub-lobe `Leaf_WHOLE`/`Leaf_PARTIAL` boxes for removal.
  2. `lobe_drop`: Deletes nested inner terminal/lateral-lobe `Leaf_WHOLE` boxes
     verified to lie on the same coherent dissected lamina as an outer `Leaf_WHOLE`.
  3. `frond_promote`: Promotes shattered bipinnatisect/pinnatisect fronds
     (especially P. millefolia and P. tampicana) from `Leaf_PARTIAL` seeds and
     low-confidence `Leaf_WHOLE` cues into intact `Leaf_WHOLE` boxes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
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
from scripts.annotation_and_training.packera_dissected_seg_utils import (
    _anchored_two_pass_leaf_seg,
    _dedup_proposals_by_box,
    _run_round2_base_dets,
    _run_seg_on_window,
)
from scripts.annotation_and_training.packera_plant_det_miner import (
    _ARCHIVAL_EXCLUDE,
    _iou,
    _overlap_frac_of_a,
)

DISSECTED_QUOTAS: Dict[str, int] = {
    "Packera millefolia": 60,
    "Packera glabella": 60,
    "Packera tampicana": 45,
    "Packera anonyma": 35,
    "Packera plattensis": 35,
}
REPLAY_SPECIES: Tuple[str, ...] = (
    "Packera dubia",
    "Packera aurea",
    "Packera obovata",
    "Packera schweinitziana",
    "Packera paupercula",
    "Packera crawfordii",
    "Packera pseudaurea",
    "Packera pauciflora",
)


def _select_target_specimens(
    pcon: sqlite3.Connection,
    lcon: sqlite3.Connection,
    max_replay: int,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Select priority dissected-taxon sheets plus species-balanced Round 2 replay anchors."""
    v_by_stem: Dict[str, Tuple[str, str]] = {}
    for cat, sp, ip in pcon.execute("SELECT catalogNumber, species_standardized, image_path FROM vouchers WHERE image_path IS NOT NULL;").fetchall():
        c_s, sp_s = str(cat).strip(), str(sp or "Packera sp.").strip()
        v_by_stem[Path(str(ip)).stem] = (c_s, sp_s)
        v_by_stem[c_s] = (c_s, sp_s)

    # Pre-aggregate LM3 detection stats per specimen for high-signal ranking
    lw_lp_roots: Dict[int, List[int]] = defaultdict(lambda: [0, 0, 0, 0])  # [lw, lp, roots, repro]
    lw_boxes_by_sid: Dict[int, List[Tuple[float, float, float, float]]] = defaultdict(list)
    for sid, cn, x1, y1, x2, y2 in lcon.execute(
        "SELECT specimen_id, cls_name, x1, y1, x2, y2 FROM plant_detection WHERE suppressed = 0;"
    ).fetchall():
        st = lw_lp_roots[int(sid)]
        if cn == "Leaf_WHOLE":
            st[0] += 1
            lw_boxes_by_sid[int(sid)].append((float(x1), float(y1), float(x2), float(y2)))
        elif cn == "Leaf_PARTIAL":
            st[1] += 1
        elif cn == "Roots":
            st[2] += 1
        elif cn in ("Flower_ONE", "Flower_MANY", "Seed_Fruit_ONE", "Seed_Fruit_MANY", "Bud"):
            st[3] += 1

    hi_sol_by_sid: Dict[int, int] = defaultdict(int)
    for sid, apx, chull in lcon.execute("SELECT specimen_id, area_px, convex_hull_area FROM leaf_morphology;").fetchall():
        if chull and float(chull) > 0 and (float(apx or 0) / float(chull)) >= 0.72:
            hi_sol_by_sid[int(sid)] += 1

    dissected_by_sp: Dict[str, List[Tuple[float, Dict[str, Any]]]] = defaultdict(list)
    replay_by_sp: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    seen_cats: Set[str] = set()
    for row in lcon.execute("SELECT specimen_id, image_stem, working_path, original_path, width, height FROM specimen ORDER BY image_stem;").fetchall():
        sid, stem = int(row["specimen_id"]), str(row["image_stem"])
        hit = v_by_stem.get(stem) or (v_by_stem.get(Path(str(row["original_path"])).stem) if row["original_path"] else None)
        if not hit:
            continue
        cat, sp = hit
        if cat in seen_cats or not row["working_path"] or not Path(str(row["working_path"])).is_file():
            continue
        seen_cats.add(cat)
        n_lw, n_lp, n_rt, n_rp = lw_lp_roots[sid]
        rec = {
            "specimen_id": sid, "catalogNumber": cat, "species": sp, "stem": stem,
            "work_path": str(row["working_path"]), "orig_path": str(row["original_path"] or row["working_path"]),
            "width": int(row["width"] or 0), "height": int(row["height"] or 0),
        }
        if sp in DISSECTED_QUOTAS:
            lws = lw_boxes_by_sid[sid]
            n_nested = sum(
                1 for i, a in enumerate(lws)
                if any(
                    i != j and _overlap_frac_of_a(a, b) >= 0.72
                    and ((b[2] - b[0]) * (b[3] - b[1])) >= 1.65 * max(1.0, (a[2] - a[0]) * (a[3] - a[1]))
                    for j, b in enumerate(lws)
                )
            )
            prio = (
                (50.0 if sp == "Packera millefolia" and n_lw == 0 and n_lp >= 4 else 0.0)
                + n_nested * 6.0
                + min(hi_sol_by_sid[sid], 8) * 1.8
                + min(n_lp, 30) * 0.4
                + (1.5 if n_rt > 0 else 0.0)
            )
            dissected_by_sp[sp].append((prio, rec))
        elif sp in REPLAY_SPECIES and n_lw >= 3 and n_rt >= 1 and n_rp >= 2:
            replay_by_sp[sp].append(rec)

    dissected_sel: List[Dict[str, Any]] = []
    for sp, cap in DISSECTED_QUOTAS.items():
        ranked = sorted(dissected_by_sp[sp], key=lambda t: (-t[0], t[1]["catalogNumber"]))
        dissected_sel.extend(r for _, r in ranked[:cap])

    replay_sel: List[Dict[str, Any]] = []
    idx_sp = {sp: 0 for sp in REPLAY_SPECIES}
    while len(replay_sel) < max_replay:
        prog = False
        for sp in REPLAY_SPECIES:
            i = idx_sp[sp]
            if i < len(replay_by_sp[sp]):
                replay_sel.append(replay_by_sp[sp][i])
                idx_sp[sp] += 1
                prog = True
                if len(replay_sel) >= max_replay:
                    break
        if not prog:
            break
    return dissected_sel, replay_sel


def main() -> None:
    parser = argparse.ArgumentParser(description="Mine dissected-leaf Packera plant_detector Round 3 proposals.")
    parser.add_argument("--plantmatics-db", type=Path, default=Path("data/plantmatics.sqlite"))
    parser.add_argument("--lm3-db", type=Path, default=Path("data/lm3_project/plantmatics/plantmatics.sqlite"))
    parser.add_argument("--det-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/plant_detector/model.onnx"))
    parser.add_argument("--seg-onnx", type=Path, default=Path("data/annotations/packera_lm3_r2_backup/leaf_segmenter/model.onnx"))
    parser.add_argument("--max-replay", type=int, default=110)
    parser.add_argument("--out-json", type=Path, default=Path("data/annotations/packera_dissected_det_r3/dissected_det_proposals.json"))
    args = parser.parse_args()

    pcon = sqlite3.connect(f"file:{args.plantmatics_db.resolve()}?mode=ro", uri=True)
    lcon = sqlite3.connect(f"file:{args.lm3_db.resolve()}?mode=ro", uri=True)
    lcon.row_factory = sqlite3.Row
    try:
        dissected_sel, replay_sel = _select_target_specimens(pcon, lcon, args.max_replay)
    finally:
        pcon.close()
    print(f"[Select] Dissected sheets={len(dissected_sel)}, Replay anchor sheets={len(replay_sel)}")

    prov = ["CUDAExecutionProvider", "CPUExecutionProvider"]
    det_model = ultra_rep.YOLO(str(args.det_onnx.resolve()), task="detect", providers=prov)
    seg_model = ultra_rep.YOLO(str(args.seg_onnx.resolve()), task="segment", providers=prov)

    sheets_out: Dict[str, Dict[str, Any]] = {}
    proposals: List[Dict[str, Any]] = []
    seen_hashes: Set[str] = set()
    all_jobs = [(True, r) for r in dissected_sel] + [(False, r) for r in replay_sel]

    try:
        for idx_j, (is_dissected, rec) in enumerate(all_jobs, start=1):
            sid, cat, sp = rec["specimen_id"], rec["catalogNumber"], rec["species"]
            img_bgr = cv2.imread(rec["work_path"], cv2.IMREAD_COLOR)
            if img_bgr is None or img_bgr.size == 0:
                continue
            h, w = img_bgr.shape[:2]
            th = hashlib.md5(cv2.resize(img_bgr, (64, 64), interpolation=cv2.INTER_AREA).tobytes()).hexdigest()
            if th in seen_hashes:
                continue
            seen_hashes.add(th)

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
            base_dets, low_lw = _run_round2_base_dets(det_model, img_bgr, spec_mask, arch_boxes, conf_base=0.275)
            if not base_dets and not low_lw:
                continue

            sheets_out[cat] = {
                "catalogNumber": cat, "species": sp, "stem": rec["stem"],
                "work_path": rec["work_path"], "orig_path": rec["orig_path"],
                "width": w, "height": h, "is_replay_anchor": (not is_dissected),
                "base_dets": base_dets,
            }
            if not is_dissected:
                continue

            # Map LM3 leaf_morphology solidity onto Round 2 base_dets by IoU
            lm_sol_rows = lcon.execute(
                """SELECT p.x1, p.y1, p.x2, p.y2, m.area_px, m.convex_hull_area
                   FROM leaf_morphology m JOIN plant_detection p ON p.detection_id = m.detection_id
                   WHERE m.specimen_id = ? AND m.convex_hull_area > 0;""",
                (sid,),
            ).fetchall()
            sol_by_did: Dict[int, float] = {}
            for d in base_dets:
                if d["cid"] != 0:
                    continue
                best_s = 0.85
                best_i = 0.70
                for mr in lm_sol_rows:
                    iv = _iou(d["box"], (float(mr["x1"]), float(mr["y1"]), float(mr["x2"]), float(mr["y2"])))
                    if iv > best_i:
                        best_i = iv
                        best_s = float(mr["area_px"] or 0.0) / max(float(mr["convex_hull_area"] or 1.0), 1.0)
                sol_by_did[d["detection_id"]] = best_s

            lw_dets = [d for d in base_dets if d["cid"] == 0]
            lp_dets = [d for d in base_dets if d["cid"] == 1]

            # 1. LOBE-DROP: Verified nested inner Leaf_WHOLE inside a coherent outer dissected Leaf_WHOLE
            sheet_drops: List[Dict[str, Any]] = []
            handled_outer_dids: Set[int] = set()
            for outer in sorted(lw_dets, key=lambda d: -((d["box"][2] - d["box"][0]) * (d["box"][3] - d["box"][1]))):
                ob = outer["box"]
                oa = max(1.0, (ob[2] - ob[0]) * (ob[3] - ob[1]))
                if oa / float(w * h) > 0.16 or sol_by_did.get(outer["detection_id"], 0.85) > 0.78:
                    continue
                inners = [
                    d for d in lw_dets
                    if d["detection_id"] != outer["detection_id"]
                    and _overlap_frac_of_a(d["box"], ob) >= 0.72
                    and oa >= 1.65 * max(1.0, (d["box"][2] - d["box"][0]) * (d["box"][3] - d["box"][1]))
                ]
                if not inners or len(inners) > 5:
                    continue
                pad_o = max(24, int(0.15 * max(ob[2] - ob[0], ob[3] - ob[1])))
                ox1, oy1 = max(0, int(ob[0]) - pad_o), max(0, int(ob[1]) - pad_o)
                ox2, oy2 = min(w, int(ob[2]) + pad_o), min(h, int(ob[3]) + pad_o)
                seg_o = _run_seg_on_window(seg_model, img_bgr, ox1, oy1, ox2, oy2, ob, conf=0.30)
                if seg_o is None or seg_o["solidity"] > 0.74 or seg_o["peri_to_hull"] < 1.32:
                    continue
                um_o = seg_o["union_mask_crop"]
                ch_o, cw_o = um_o.shape[:2]
                verified_drop_dids: List[int] = []
                for inn in inners:
                    dx1, dy1 = max(0, int(round(inn["box"][0] - ox1))), max(0, int(round(inn["box"][1] - oy1)))
                    dx2, dy2 = min(cw_o, int(round(inn["box"][2] - ox1))), min(ch_o, int(round(inn["box"][3] - oy1)))
                    if dx2 <= dx1 or dy2 <= dy1:
                        continue
                    sub_u = um_o[dy1:dy2, dx1:dx2]
                    sub_s = spec_mask[oy1 + dy1 : oy1 + dy2, ox1 + dx1 : ox1 + dx2]
                    fg_s = int(np.count_nonzero(sub_s > 0))
                    cov = float(np.count_nonzero((sub_u > 0) & (sub_s > 0))) / float(max(1, fg_s)) if fg_s >= 25 else 0.0
                    if cov >= 0.45:
                        verified_drop_dids.append(int(inn["detection_id"]))
                if not verified_drop_dids:
                    continue
                # Also drop nested Leaf_PARTIAL inside the same verified outer leaf
                inner_lp_dids = [int(d["detection_id"]) for d in lp_dets if _overlap_frac_of_a(d["box"], ob) >= 0.70]
                poly_s = seg_o["leaf_poly_sheet"]
                step = max(1, len(poly_s) // 48)
                handled_outer_dids.add(outer["detection_id"])
                sc = 4.0 + len(verified_drop_dids) * 1.2 + (seg_o["peri_to_hull"] - 1.3) * 1.5 + (1.0 - seg_o["solidity"])
                sheet_drops.append({
                    "proposal_key": f"{cat}__lobedrop__{outer['detection_id']}",
                    "kind": "lobe_drop", "catalogNumber": cat, "species": sp,
                    "detection_id": outer["detection_id"], "cid": 0, "cls_name": "Leaf_WHOLE",
                    "box": ob, "drop_dids": sorted(verified_drop_dids),
                    "absorbed_dids": sorted(set(verified_drop_dids) | set(inner_lp_dids)),
                    "score": round(sc, 4),
                    "meta": {
                        "n_dropped_lw": len(verified_drop_dids), "n_dropped_lp": len(inner_lp_dids),
                        "solidity": round(seg_o["solidity"], 3), "peri_to_hull": round(seg_o["peri_to_hull"], 2),
                        "poly_lite": [[round(float(p[0]), 1), round(float(p[1]), 1)] for p in poly_s[::step]],
                    },
                })
            proposals.extend(sheet_drops)

            # 2. LOBE-EXPAND: Expand clipped terminal/lateral-lobe Leaf_WHOLE to full pinnatifid leaf
            already_dropped = {did for pr in sheet_drops for did in pr["absorbed_dids"]}
            sheet_exps: List[Dict[str, Any]] = []
            exp_cands = [
                d for d in lw_dets
                if int(d["detection_id"]) not in already_dropped
                and int(d["detection_id"]) not in handled_outer_dids
                and sol_by_did.get(int(d["detection_id"]), 0.85) >= 0.72
            ]
            exp_cands.sort(key=lambda d: (-sol_by_did.get(int(d["detection_id"]), 0.85), -((d["box"][2] - d["box"][0]) * (d["box"][3] - d["box"][1]))))
            for d in exp_cands[:5]:
                if len(sheet_exps) >= 3:
                    break
                did = int(d["detection_id"])
                orig_sol = sol_by_did.get(did, 0.85)
                ob = d["box"]
                oa = max(1.0, (ob[2] - ob[0]) * (ob[3] - ob[1]))
                exp = _anchored_two_pass_leaf_seg(
                    seg_model, img_bgr, spec_mask, ob, base_dets, arch_boxes,
                    seed_did=did, pad_frac=1.20, max_edge_touches=0,
                    min_peri_to_hull=1.40, max_solidity=0.70, min_conf=0.40,
                )
                if exp is None:
                    continue
                nb = exp["new_box"]
                na = max(1.0, (nb[2] - nb[0]) * (nb[3] - nb[1]))
                gain = (na - oa) / oa
                if gain < 0.45 or gain > 7.5:
                    continue
                if exp["solidity"] > orig_sol - 0.08 and exp["peri_to_hull"] < 1.55:
                    continue
                sc = (
                    3.0 + min(exp["peri_to_hull"] - 1.35, 2.5) * 1.4
                    + (orig_sol - exp["solidity"]) * 3.0
                    + exp["seg_conf"] * 2.0
                    + (0.7 if exp["has_petiole"] else 0.0)
                    + min(len(exp["absorbed_dids"]), 4) * 0.45
                )
                sheet_exps.append({
                    "proposal_key": f"{cat}__lobeexp__{did}",
                    "kind": "lobe_expand", "catalogNumber": cat, "species": sp,
                    "detection_id": did, "cid": 0, "cls_name": "Leaf_WHOLE",
                    "orig_box": ob, "box": nb, "absorbed_dids": exp["absorbed_dids"],
                    "score": round(sc, 4),
                    "meta": {
                        "orig_sol": round(orig_sol, 3), "new_sol": exp["solidity"],
                        "peri_to_hull": exp["peri_to_hull"], "area_gain_frac": round(gain, 3),
                        "seg_conf": exp["seg_conf"], "has_petiole": exp["has_petiole"],
                        "n_absorbed": len(exp["absorbed_dids"]), "poly_lite": exp["poly_lite"],
                    },
                })
            proposals.extend(_dedup_proposals_by_box(sheet_exps, iou_thr=0.45))

            # 3. FROND-PROMOTE: Promote shattered bipinnatisect fronds (P. millefolia, P. tampicana, P. glabella)
            if sp == "Packera millefolia" or (sp in ("Packera tampicana", "Packera glabella") and len(lp_dets) >= 8):
                is_mill = (sp == "Packera millefolia")
                frond_seeds: List[Tuple[str, Optional[int], List[float]]] = []
                for idx_l, lw_c in enumerate(sorted(low_lw, key=lambda x: -float(x["conf"]))[: (4 if is_mill else 2)]):
                    if not any(_iou(lw_c["box"], d["box"]) >= 0.30 for d in lw_dets):
                        frond_seeds.append((f"low{idx_l}", None, lw_c["box"]))
                lp_lim = 8 if is_mill else 4
                for d in sorted(lp_dets, key=lambda x: -((x["box"][2] - x["box"][0]) * (x["box"][3] - x["box"][1])))[:lp_lim]:
                    if not any(_overlap_frac_of_a(d["box"], lw["box"]) >= 0.65 for lw in lw_dets):
                        frond_seeds.append((f"lp{d['detection_id']}", int(d["detection_id"]), d["box"]))

                sheet_promos: List[Dict[str, Any]] = []
                max_promos = 4 if is_mill else 2
                for stag, sdid, sbox in frond_seeds:
                    if len(sheet_promos) >= max_promos:
                        break
                    if any(_overlap_frac_of_a(sbox, ep["box"]) >= 0.55 for ep in sheet_promos):
                        continue
                    exp = _anchored_two_pass_leaf_seg(
                        seg_model, img_bgr, spec_mask, sbox, base_dets, arch_boxes,
                        seed_did=sdid, pad_frac=1.05,
                        max_edge_touches=(1 if is_mill else 0), max_single_touch_span=16.0,
                        min_peri_to_hull=(1.60 if is_mill else 1.85), max_solidity=0.66, min_conf=0.38,
                    )
                    if exp is None:
                        continue
                    nb = exp["new_box"]
                    if any(_iou(nb, lw["box"]) >= 0.35 or _overlap_frac_of_a(nb, lw["box"]) >= 0.60 for lw in lw_dets):
                        continue
                    if any(_iou(nb, ep["box"]) >= 0.40 for ep in sheet_exps):
                        continue
                    abs_all = sorted(set(exp["absorbed_dids"]) | ({sdid} if sdid is not None else set()))
                    sc = (
                        (2.5 if is_mill else 0.5)
                        + min(exp["peri_to_hull"] - 1.50, 3.0) * 1.4
                        + (0.70 - exp["solidity"]) * 3.0
                        + exp["seg_conf"] * 2.5
                        + (0.6 if exp["has_petiole"] else 0.0)
                        + min(len(abs_all), 5) * 0.40
                        - exp["n_edge_touches"] * 0.9
                    )
                    sheet_promos.append({
                        "proposal_key": f"{cat}__frondpro__{stag}",
                        "kind": "frond_promote", "catalogNumber": cat, "species": sp,
                        "detection_id": sdid, "cid": 0, "cls_name": "Leaf_WHOLE",
                        "orig_box": sbox, "box": nb, "absorbed_dids": abs_all,
                        "score": round(sc, 4),
                        "meta": {
                            "solidity": exp["solidity"], "peri_to_hull": exp["peri_to_hull"],
                            "seg_conf": exp["seg_conf"], "has_petiole": exp["has_petiole"],
                            "n_edge_touches": exp["n_edge_touches"], "n_absorbed": len(abs_all),
                            "poly_lite": exp["poly_lite"],
                        },
                    })
                proposals.extend(_dedup_proposals_by_box(sheet_promos, iou_thr=0.40))

            if idx_j % 25 == 0 or idx_j == len(all_jobs):
                print(f"[Mine] {idx_j}/{len(all_jobs)} sheets processed | raw proposals={len(proposals)}", flush=True)
    finally:
        lcon.close()

    by_kind: Dict[str, int] = defaultdict(int)
    by_sp_kind: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for p in proposals:
        by_kind[p["kind"]] += 1
        by_sp_kind[p["species"]][p["kind"]] += 1
    out_obj = {
        "n_sheets": len(sheets_out),
        "counts_by_kind": dict(by_kind),
        "counts_by_species_kind": {k: dict(v) for k, v in sorted(by_sp_kind.items())},
        "sheets": sheets_out,
        "proposals": proposals,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"[Done] Saved {len(proposals)} raw proposals across {len(sheets_out)} sheets -> {args.out_json}")
    print(f"[Kinds] {json.dumps(dict(by_kind))}")
    print(f"[BySpecies] {json.dumps(out_obj['counts_by_species_kind'])}")


if __name__ == "__main__":
    main()
