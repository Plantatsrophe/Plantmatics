#!/usr/bin/env python3
"""
===============================================================================
Module: step02_nested_sublobe_guard.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Label-blind deterministic Step 02 guard suppressing duplicate inner
    terminal/lateral sub-lobe `Leaf_WHOLE` detections contained within an
    intact outer dissected/lobed `Leaf_WHOLE` detection on the same herbarium
    sheet (`NESTED_SUBLOBE_DUPLICATE`). Operates identically across live
    Step 02 readout (with native-sheet pixel-mask overlap verification) and
    offline Step 02 CPU rescoring (`el_df`).
===============================================================================
"""

from __future__ import annotations

from typing import Any, Dict, List, Sequence, Set, Tuple

import numpy as np
import pandas as pd


def _bbox_area_yxyx(b: Tuple[float, float, float, float]) -> float:
    return max(0.0, float(b[2]) - float(b[0])) * max(0.0, float(b[3]) - float(b[1]))


def _bbox_overlap_frac_yxyx(
    a: Tuple[float, float, float, float],
    b: Tuple[float, float, float, float],
) -> float:
    iy = max(0.0, min(float(a[2]), float(b[2])) - max(float(a[0]), float(b[0])))
    ix = max(0.0, min(float(a[3]), float(b[3])) - max(float(a[1]), float(b[1])))
    return (iy * ix) / max(_bbox_area_yxyx(a), 1.0)


def _sheet_mask_overlap_frac(inst_a: Any, inst_b: Any) -> float:
    """Return fraction of `inst_a` foreground pixels covered by `inst_b` in native sheet space."""
    ma = getattr(inst_a, "mask", None)
    mb = getattr(inst_b, "mask", None)
    if ma is None or mb is None:
        return 1.0
    ox_a, oy_a = inst_a.mask_origin
    ox_b, oy_b = inst_b.mask_origin
    ha, wa = ma.shape[:2]
    hb, wb = mb.shape[:2]
    fg_a_tot = int(np.count_nonzero(ma > 0))
    if fg_a_tot <= 0:
        return 0.0
    x0 = max(int(ox_a), int(ox_b))
    y0 = max(int(oy_a), int(oy_b))
    x1 = min(int(ox_a) + wa, int(ox_b) + wb)
    y1 = min(int(oy_a) + ha, int(oy_b) + hb)
    if x1 <= x0 or y1 <= y0:
        return 0.0
    sub_a = ma[(y0 - int(oy_a)) : (y1 - int(oy_a)), (x0 - int(ox_a)) : (x1 - int(ox_a))] > 0
    sub_b = mb[(y0 - int(oy_b)) : (y1 - int(oy_b)), (x0 - int(ox_b)) : (x1 - int(ox_b))] > 0
    return float(np.count_nonzero(sub_a & sub_b)) / float(fg_a_tot)


def flag_nested_sublobe_duplicates_on_sheet(
    parceled_leaves: Sequence[Dict[str, Any]],
) -> Set[int]:
    """Flag inner sub-lobe `Leaf_WHOLE` detections nested inside an intact outer lobed leaf."""
    flagged_ids: Set[int] = set()
    valid: List[Tuple[Any, float]] = []
    for item in parceled_leaves:
        inst = item["inst"]
        if bool(getattr(inst, "_is_archival_tag", False)):
            continue
        if int(getattr(inst, "class_id", 0)) != 0:
            continue
        valid.append((inst, float(item.get("area_px_native") or _bbox_area_yxyx(inst.bbox))))

    if len(valid) < 2:
        return flagged_ids

    for inst_a, area_a in valid:
        ba = tuple(float(v) for v in inst_a.bbox)
        ba_area = _bbox_area_yxyx(ba)
        if ba_area <= 0.0:
            continue
        for inst_b, area_b in valid:
            if inst_a.leaf_id == inst_b.leaf_id:
                continue
            if not bool(getattr(inst_b, "efa_qc_pass", True)):
                continue
            qfr_b = str(getattr(inst_b, "qc_flag_reason", "") or "")
            if "NON_PLANT_ARCHIVAL_ARTIFACT" in qfr_b or "UNRESOLVED_CLUMP" in qfr_b:
                continue
            if float(getattr(inst_b, "solidity", 1.0)) > 0.78:
                continue
            arch_b = getattr(inst_b, "archetype_score", None)
            llc_b = getattr(inst_b, "lateral_lobe_count", None)
            if (
                float(getattr(inst_a, "solidity", 0.0)) >= 0.85
                and arch_b is not None and np.isfinite(float(arch_b)) and float(arch_b) <= 0.05
                and llc_b is not None and np.isfinite(float(llc_b)) and int(llc_b) < 2
            ):
                continue
            bb = tuple(float(v) for v in inst_b.bbox)
            bb_area = _bbox_area_yxyx(bb)
            if bb_area < 1.65 * ba_area or area_b < 1.45 * max(area_a, 1.0):
                continue
            if _bbox_overlap_frac_yxyx(ba, bb) < 0.72:
                continue
            if _sheet_mask_overlap_frac(inst_a, inst_b) < 0.45:
                continue
            flagged_ids.add(int(inst_a.leaf_id))
            break

    for item in parceled_leaves:
        inst = item["inst"]
        is_sub = int(inst.leaf_id) in flagged_ids
        inst._is_nested_sublobe = is_sub  # type: ignore[attr-defined]
        if is_sub:
            toks = [t for t in str(getattr(inst, "qc_flag_reason", "") or "").split(";") if t and t != "PASS"]
            if "NESTED_SUBLOBE_DUPLICATE" not in toks:
                toks.append("NESTED_SUBLOBE_DUPLICATE")
            inst.efa_qc_pass = False  # type: ignore[attr-defined]
            inst.ect_qc_pass = False  # type: ignore[attr-defined]
            inst.qc_flag_reason = ";".join(toks)  # type: ignore[attr-defined]
    return flagged_ids


def flag_nested_sublobe_duplicates_in_df(el_df: pd.DataFrame) -> int:
    """Offline DataFrame equivalent for Step 02 rescoring using sheet-space `bbox_x1..y2`."""
    req = {"catalogNumber", "bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2", "solidity", "efa_qc_pass", "qc_flag_reason"}
    if el_df.empty or not req.issubset(el_df.columns):
        return 0
    n_flagged = 0
    has_apx = "area_px" in el_df.columns
    has_dcid = "detector_class_id" in el_df.columns
    for _, grp in el_df.groupby("catalogNumber", sort=False):
        if len(grp) < 2:
            continue
        has_arch = "archetype_score" in el_df.columns
        has_llc = "lateral_lobe_count" in el_df.columns
        rows: List[Tuple[Any, Tuple[float, float, float, float], float, float, float, str, int, float, float]] = []
        for idx, r in grp.iterrows():
            if has_dcid and pd.notna(r["detector_class_id"]) and int(r["detector_class_id"]) != 0:
                continue
            if any(pd.isna(r[k]) for k in ("bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2")):
                continue
            qfr = str(r["qc_flag_reason"] or "")
            if "NON_PLANT_ARCHIVAL_ARTIFACT" in qfr:
                continue
            b = (float(r["bbox_y1"]), float(r["bbox_x1"]), float(r["bbox_y2"]), float(r["bbox_x2"]))
            ba = _bbox_area_yxyx(b)
            if ba <= 0.0:
                continue
            apx = float(r["area_px"]) if (has_apx and pd.notna(r["area_px"]) and float(r["area_px"]) > 0.0) else ba
            sol = float(r["solidity"]) if pd.notna(r["solidity"]) else 1.0
            epass = int(bool(r["efa_qc_pass"])) if pd.notna(r["efa_qc_pass"]) else 1
            arch_v = float(r["archetype_score"]) if (has_arch and pd.notna(r["archetype_score"])) else float("nan")
            llc_v = float(r["lateral_lobe_count"]) if (has_llc and pd.notna(r["lateral_lobe_count"])) else float("nan")
            rows.append((idx, b, ba, apx, sol, qfr, epass, arch_v, llc_v))
        if len(rows) < 2:
            continue
        for idx_a, ba_box, ba_area, apx_a, sol_a, _, _, _, _ in rows:
            is_dup = False
            for idx_b, bb_box, bb_area, apx_b, sol_b, qfr_b, ep_b, arch_b, llc_b in rows:
                if idx_a == idx_b or ep_b == 0 or sol_b > 0.76 or "UNRESOLVED_CLUMP" in qfr_b:
                    continue
                if sol_a >= 0.85 and np.isfinite(arch_b) and arch_b <= 0.05 and np.isfinite(llc_b) and llc_b < 2.0:
                    continue
                if bb_area < 1.80 * ba_area or apx_b < 1.50 * max(apx_a, 1.0):
                    continue
                if _bbox_overlap_frac_yxyx(ba_box, bb_box) >= 0.78:
                    is_dup = True
                    break
            if is_dup:
                toks = [t for t in str(el_df.at[idx_a, "qc_flag_reason"] or "").split(";") if t and t != "PASS"]
                if "NESTED_SUBLOBE_DUPLICATE" not in toks:
                    toks.append("NESTED_SUBLOBE_DUPLICATE")
                el_df.at[idx_a, "efa_qc_pass"] = 0
                if "ect_qc_pass" in el_df.columns:
                    el_df.at[idx_a, "ect_qc_pass"] = 0
                el_df.at[idx_a, "qc_flag_reason"] = ";".join(toks)
                n_flagged += 1
    return n_flagged


__all__ = ["flag_nested_sublobe_duplicates_on_sheet", "flag_nested_sublobe_duplicates_in_df"]
