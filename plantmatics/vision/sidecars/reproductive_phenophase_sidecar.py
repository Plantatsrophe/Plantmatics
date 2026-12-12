"""Multi-clade vascular-plant ReproductivePhenophaseSidecar across five reproductive modalities."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import cv2
import numpy as np

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.vision.sidecars.capitulum_phenology_classifier import (
    HEAD_ANTHESIS,
    HEAD_BUD,
    HEAD_FRUIT,
    HEAD_UNKNOWN,
    VOUCHER_ANTHESIS,
    VOUCHER_BUD,
    VOUCHER_FRUIT,
    VOUCHER_STERILE,
    classify_single_capitulum,
    classify_voucher_phenology,
)

STATE_FERTILE_SPORULATING = "fertile_sporulating"
STATE_IMMATURE_SORI = "immature_sori"
STATE_POLLEN_CONE = "pollen_cone"
STATE_MATURE_CONE = "mature_cone"

ACTIVE_REPRO_STATES = frozenset({
    VOUCHER_ANTHESIS,
    STATE_FERTILE_SPORULATING,
    STATE_POLLEN_CONE,
})


def _extract_foreground_stats(crop_rgb: np.ndarray) -> Optional[Dict[str, float]]:
    if (
        crop_rgb is None
        or crop_rgb.size == 0
        or crop_rgb.ndim < 3
        or crop_rgb.shape[2] < 3
        or crop_rgb.shape[0] < 5
        or crop_rgb.shape[1] < 5
    ):
        return None
    img = crop_rgb[:, :, :3].astype(np.uint8, copy=False)
    hsv = cv2.cvtColor(img, cv2.COLOR_RGB2HSV)
    lab = cv2.cvtColor(img, cv2.COLOR_RGB2LAB)
    h_ch = hsv[:, :, 0].astype(np.float32) * 2.0
    s_ch = hsv[:, :, 1].astype(np.float32) / 255.0
    v_ch = hsv[:, :, 2].astype(np.float32) / 255.0
    l_star = lab[:, :, 0].astype(np.float32) * (100.0 / 255.0)

    # Separate plant organ pixels from neutral herbarium paper (high luminance, low saturation)
    fg = ~((l_star >= 86.0) & (s_ch <= 0.14))
    fg_n = int(np.count_nonzero(fg))
    if fg_n < 12:
        fg = np.ones(img.shape[:2], dtype=bool)
        fg_n = int(fg.size)

    fg_h = h_ch[fg]
    fg_s = s_ch[fg]
    fg_l = l_star[fg]
    fg_v = v_ch[fg]

    # Non-green floral/petal/stamen chroma (yellow, orange, red, pink, violet, bright white corolla)
    non_green_chroma = (fg_s >= 0.28) & ((fg_h < 68.0) | (fg_h > 165.0))
    bright_petal = (fg_l >= 76.0) & (fg_s >= 0.06) & (fg_s <= 0.30)
    dark_woody = (fg_l <= 42.0) & (fg_s <= 0.55)
    rust_brown_sorus = (fg_h >= 8.0) & (fg_h <= 46.0) & (fg_s >= 0.25) & (fg_l >= 16.0) & (fg_l <= 56.0)
    green_foliar = (fg_h >= 68.0) & (fg_h <= 165.0) & (fg_s >= 0.16)
    pale_straw = (fg_h >= 24.0) & (fg_h <= 66.0) & (fg_s >= 0.12) & (fg_s <= 0.45) & (fg_l >= 56.0)

    gray = cv2.cvtColor(img, cv2.COLOR_RGB2GRAY)
    lap_var = float(cv2.Laplacian(gray, cv2.CV_64F).var())
    edges = cv2.Canny(gray, 50, 150)
    edge_density = float(np.count_nonzero(edges[fg])) / float(max(1, fg_n))
    h_px, w_px = img.shape[:2]
    aspect = float(max(h_px, w_px)) / float(max(1, min(h_px, w_px)))
    return {
        "fg_frac": float(fg_n) / float(max(1, img.shape[0] * img.shape[1])),
        "non_green_chroma_frac": float(np.mean(non_green_chroma)),
        "bright_petal_frac": float(np.mean(bright_petal)),
        "dark_woody_frac": float(np.mean(dark_woody)),
        "rust_sorus_frac": float(np.mean(rust_brown_sorus)),
        "green_frac": float(np.mean(green_foliar)),
        "pale_straw_frac": float(np.mean(pale_straw)),
        "mean_l": float(np.mean(fg_l)),
        "mean_s": float(np.mean(fg_s)),
        "mean_v": float(np.mean(fg_v)),
        "lap_var": lap_var,
        "edge_density": edge_density,
        "aspect_ratio": aspect,
    }


def classify_reproductive_organ(
    crop_rgb: np.ndarray,
    *,
    modality: str = "angiosperm_flower_fruit",
    class_id: Optional[int] = None,
    peduncle_dir_xy: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """Classify one cropped reproductive organ under the active clade modality."""
    mod = str(modality or "angiosperm_flower_fruit").strip().lower()
    if mod == "capitulum_asteraceae":
        res = dict(classify_single_capitulum(crop_rgb, class_id=class_id, peduncle_dir_xy=peduncle_dir_xy))
        res["modality"] = mod
        res["organ_state"] = str(res.get("head_state", HEAD_UNKNOWN))
        res["is_active_reproductive"] = res["organ_state"] == HEAD_ANTHESIS
        return res

    st = _extract_foreground_stats(crop_rgb)
    if st is None:
        return {"modality": mod, "organ_state": HEAD_UNKNOWN, "is_active_reproductive": False, "metrics": {}}

    if mod == "fern_sori_sporangia":
        # Score abaxial dark-brown / rust sporangial sori clusters on fern pinnae
        if st["rust_sorus_frac"] >= 0.14 or (st["dark_woody_frac"] >= 0.18 and st["edge_density"] >= 0.08):
            state = STATE_FERTILE_SPORULATING
        elif st["pale_straw_frac"] >= 0.16 and st["green_frac"] >= 0.20:
            state = STATE_IMMATURE_SORI
        else:
            state = VOUCHER_STERILE
        return {
            "modality": mod,
            "organ_state": state,
            "is_active_reproductive": state == STATE_FERTILE_SPORULATING,
            "metrics": st,
        }

    if mod == "graminoid_spikelet":
        # Graminoid spikelets: exserted yellow/purple anthers vs swollen brown/straw perigynia/grains
        if class_id in (2, 3) or (st["dark_woody_frac"] >= 0.25 and st["non_green_chroma_frac"] < 0.15):
            state = HEAD_FRUIT
        elif st["non_green_chroma_frac"] >= 0.16 or (st["pale_straw_frac"] >= 0.22 and st["edge_density"] >= 0.09):
            state = HEAD_ANTHESIS
        elif st["pale_straw_frac"] >= 0.30 and st["aspect_ratio"] <= 2.2:
            state = HEAD_FRUIT
        elif st["green_frac"] >= 0.35:
            state = HEAD_BUD
        else:
            state = HEAD_ANTHESIS
        return {
            "modality": mod,
            "organ_state": state,
            "is_active_reproductive": state == HEAD_ANTHESIS,
            "metrics": st,
        }

    if mod == "gymnosperm_cone":
        # Conifer strobili: golden/ochre pollen cones vs woody ovulate cones
        if st["non_green_chroma_frac"] >= 0.20 and st["dark_woody_frac"] < 0.25:
            state = STATE_POLLEN_CONE
        elif st["dark_woody_frac"] >= 0.28 or (st["edge_density"] >= 0.10 and st["mean_l"] < 55.0):
            state = STATE_MATURE_CONE
        elif st["green_frac"] >= 0.35:
            state = HEAD_BUD
        else:
            state = STATE_MATURE_CONE
        return {
            "modality": mod,
            "organ_state": state,
            "is_active_reproductive": state == STATE_POLLEN_CONE,
            "metrics": st,
        }

    # Default angiosperm_flower_fruit (woody branches, compound eudicots, petaloid monocots)
    if class_id == 6:
        state = HEAD_BUD
    elif class_id in (2, 3) and st["non_green_chroma_frac"] < 0.18:
        state = HEAD_FRUIT
    elif st["non_green_chroma_frac"] >= 0.16 or st["bright_petal_frac"] >= 0.28:
        state = HEAD_ANTHESIS
    elif st["dark_woody_frac"] >= 0.28 or (st["pale_straw_frac"] >= 0.28 and st["green_frac"] < 0.25):
        state = HEAD_FRUIT
    elif st["green_frac"] >= 0.35:
        state = HEAD_BUD
    else:
        state = HEAD_FRUIT if st["mean_l"] < 48.0 else HEAD_ANTHESIS
    return {
        "modality": mod,
        "organ_state": state,
        "is_active_reproductive": state == HEAD_ANTHESIS,
        "metrics": st,
    }


def classify_voucher_reproductive_phenophase(
    catalog_number: str,
    organ_crops: Sequence[Mapping[str, Any]],
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
    modality: Optional[str] = None,
    min_active_organs: int = 1,
) -> Dict[str, Any]:
    """Aggregate organ-level reproductive calls into one voucher-level phenophase record."""
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus, target_family=target_family)
    eff_mod = str(modality or prof.repro_phenophase_modality).strip().lower()

    if eff_mod == "capitulum_asteraceae":
        head_res = [
            classify_single_capitulum(
                item["crop_rgb"],
                class_id=item.get("class_id"),
                peduncle_dir_xy=item.get("peduncle_dir_xy"),
            )
            for item in organ_crops
            if item.get("crop_rgb") is not None
        ]
        v_rec = dict(classify_voucher_phenology(catalog_number, head_res, min_anthesis_heads=min_active_organs))
        v_rec["bauplan_id"] = prof.bauplan_id
        v_rec["repro_modality"] = eff_mod
        v_rec["is_active_reproductive_phenophase"] = bool(
            v_rec.get("voucher_phenological_state") == VOUCHER_ANTHESIS
        )
        return v_rec

    organ_calls = [
        classify_reproductive_organ(
            item["crop_rgb"],
            modality=eff_mod,
            class_id=item.get("class_id"),
            peduncle_dir_xy=item.get("peduncle_dir_xy"),
        )
        for item in organ_crops
        if item.get("crop_rgb") is not None
    ]
    counts: Dict[str, int] = {}
    for oc in organ_calls:
        st = str(oc.get("organ_state") or HEAD_UNKNOWN)
        counts[st] = counts.get(st, 0) + 1

    n_active = sum(1 for oc in organ_calls if oc.get("is_active_reproductive"))
    n_tot = len(organ_calls)
    if n_tot == 0:
        v_state = VOUCHER_STERILE
    elif eff_mod == "fern_sori_sporangia":
        if counts.get(STATE_FERTILE_SPORULATING, 0) >= max(1, int(min_active_organs)):
            v_state = STATE_FERTILE_SPORULATING
        elif counts.get(STATE_IMMATURE_SORI, 0) > 0:
            v_state = STATE_IMMATURE_SORI
        else:
            v_state = VOUCHER_STERILE
    elif eff_mod == "gymnosperm_cone":
        if counts.get(STATE_POLLEN_CONE, 0) >= max(1, int(min_active_organs)):
            v_state = STATE_POLLEN_CONE
        elif counts.get(STATE_MATURE_CONE, 0) > 0:
            v_state = STATE_MATURE_CONE
        elif counts.get(HEAD_BUD, 0) > 0:
            v_state = VOUCHER_BUD
        else:
            v_state = VOUCHER_STERILE
    else:
        if counts.get(HEAD_ANTHESIS, 0) >= max(1, int(min_active_organs)):
            v_state = VOUCHER_ANTHESIS
        elif counts.get(HEAD_FRUIT, 0) > 0:
            v_state = VOUCHER_FRUIT
        elif counts.get(HEAD_BUD, 0) > 0:
            v_state = VOUCHER_BUD
        else:
            v_state = VOUCHER_STERILE

    return {
        "catalogNumber": str(catalog_number),
        "bauplan_id": prof.bauplan_id,
        "repro_modality": eff_mod,
        "voucher_phenological_state": v_state,
        "is_active_reproductive_phenophase": bool(v_state in ACTIVE_REPRO_STATES),
        "n_reproductive_organs": int(n_tot),
        "n_active_reproductive_organs": int(n_active),
        "anthesis_head_count": int(counts.get(HEAD_ANTHESIS, 0) + counts.get(STATE_FERTILE_SPORULATING, 0) + counts.get(STATE_POLLEN_CONE, 0)),
        "fruiting_head_count": int(counts.get(HEAD_FRUIT, 0) + counts.get(STATE_MATURE_CONE, 0)),
        "bud_head_count": int(counts.get(HEAD_BUD, 0) + counts.get(STATE_IMMATURE_SORI, 0)),
        "state_counts": counts,
    }


def score_reproductive_phenophase_batch(
    voucher_items: Sequence[Mapping[str, Any]],
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
    max_workers: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Parallel bit-exact batch scorer for reproductive phenophase across vouchers."""
    if not voucher_items:
        return []
    eff_cap = min(16, len(voucher_items), int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else min(16, len(voucher_items))
    n_w = resolve_max_workers(cap=max(1, eff_cap))

    def _run_one(item: Mapping[str, Any]) -> Dict[str, Any]:
        return classify_voucher_reproductive_phenophase(
            catalog_number=str(item.get("catalogNumber") or ""),
            organ_crops=item.get("organ_crops") or (),
            bauplan_id=item.get("bauplan_id") or bauplan_id,
            target_genus=item.get("target_genus") or target_genus,
            target_family=item.get("target_family") or target_family,
            modality=item.get("modality"),
        )

    if n_w <= 1 or len(voucher_items) < 2:
        return [_run_one(it) for it in voucher_items]
    old_cv_t = cv2.getNumThreads()
    cv2.setNumThreads(1)
    try:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            return list(pool.map(_run_one, voucher_items))
    finally:
        cv2.setNumThreads(old_cv_t)
