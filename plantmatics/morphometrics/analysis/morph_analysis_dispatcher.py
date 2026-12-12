"""Selective morphometrics analysis planner, prerequisite resolver, and Step 07 tier calculator."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.compute_profiles import load_compute_settings, resolve_compute_plan
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.morphometrics.analysis.morph_analysis_registry import (
    MORPH_ANALYSIS_CATALOG,
    MORPH_ANALYSIS_PRESETS,
    evaluate_morph_compatibility,
    get_morph_analysis_spec,
)

_PRESET_MAP: Dict[str, Dict[str, Any]] = {p["preset_id"]: p for p in MORPH_ANALYSIS_PRESETS}
_RUNTIME_WEIGHT_S = {"fast": 1.2, "moderate": 7.5, "heavy": 35.0}


def _classify_step07_morph_tier(profile: Mapping[str, Any], active_ids: Sequence[str]) -> Tuple[str, str, bool]:
    """Determine Step 07 morphological stream weight and formal species-split eligibility."""
    aset = set(active_ids)
    n_spec = int(profile.get("n_specimens") or 0)
    n_taxa = int(profile.get("n_taxa") or 0)
    n_cal = int(profile.get("n_calibrated_mm") or 0)
    has_stat = bool(aset & {"supervised_oof_cda_osr", "unsupervised_gmm_icl_lrt", "pairwise_permanova_rrpp", "multiblock_escofier_mfa"})
    if has_stat and n_spec >= 6 and (n_cal >= 6 or "landmarks_2d_3d" in (profile.get("capabilities") or []) or "discrete_traits" in (profile.get("capabilities") or [])):
        return (
            "Full_Morphometric_Stream",
            "Full Morphological Evidence Stream (Eligible for Step 07 Multi-Modal Delimitation & Keys)",
            True,
        )
    if aset & {"weighted_morphospace_pca", "mixed_famd_gower", "procrustes_gpa_landmarks", "closed_efa_harmonics", "diagnostic_character_ranking"}:
        return (
            "Advisory_ScaleFree_Morph_Stream",
            "Scale-Free Shape / Advisory Morphological Stream (Size & Allometry Locked)",
            (n_taxa >= 2 and n_spec >= 6),
        )
    return ("No_Active_Morphometrics", "No Active Morphological Stream", False)


def compile_morph_analysis_plan(
    profile: Mapping[str, Any],
    *,
    selected_analyses: Optional[Sequence[str]] = None,
    preset_id: Optional[str] = None,
    param_overrides: Optional[Mapping[str, Mapping[str, Any]]] = None,
    strict_reject_inapplicable: bool = False,
) -> Dict[str, Any]:
    """Validate selected morphometric analyses against `profile`, resolve prerequisites, and estimate runtime."""
    compat_list = evaluate_morph_compatibility(profile)
    compat_by_id = {c["analysis_id"]: c for c in compat_list}

    eff_preset = str(preset_id or ("custom" if selected_analyses is not None else "auto_recommended")).strip()
    if selected_analyses is None:
        preset_obj = _PRESET_MAP.get(eff_preset) or _PRESET_MAP["auto_recommended"]
        requested = [aid for aid in preset_obj["analysis_ids"] if compat_by_id.get(aid, {}).get("applicable")]
    else:
        requested = [str(a).strip() for a in selected_analyses if str(a).strip()]

    rejected: List[Dict[str, str]] = []
    valid_req: List[str] = []
    for aid in dict.fromkeys(requested):
        c = compat_by_id.get(aid)
        if c is None:
            rejected.append({"analysis_id": aid, "reason": f"Unknown morphometric analysis '{aid}'."})
            continue
        if not c["applicable"]:
            rejected.append({"analysis_id": aid, "reason": c["locked_reason"] or "Inapplicable for loaded dataset."})
            continue
        valid_req.append(aid)

    if strict_reject_inapplicable and rejected:
        msg = "; ".join(f"{r['analysis_id']}: {r['reason']}" for r in rejected)
        raise ValueError(f"Inapplicable morphometric analyses selected: {msg}")

    # Resolve upstream prerequisites transitively in canonical order
    selected_set = set(valid_req)
    auto_added: List[str] = []
    changed = True
    while changed:
        changed = False
        for aid in list(selected_set):
            spec = get_morph_analysis_spec(aid)
            if not spec:
                continue
            for pre in spec.prerequisites:
                if pre not in selected_set and compat_by_id.get(pre, {}).get("applicable"):
                    selected_set.add(pre)
                    auto_added.append(pre)
                    changed = True

    ordered_active = [s.analysis_id for s in MORPH_ANALYSIS_CATALOG if s.analysis_id in selected_set]

    merged_params: Dict[str, Dict[str, Any]] = {}
    p_ov = param_overrides or {}
    for aid in ordered_active:
        spec = get_morph_analysis_spec(aid)
        base = dict(spec.default_params) if spec else {}
        if isinstance(p_ov.get(aid), Mapping):
            base.update(dict(p_ov[aid]))
        merged_params[aid] = base

    cautions = list(profile.get("warnings") or [])
    tier_id, tier_label, split_ok = _classify_step07_morph_tier(profile, ordered_active)

    hw = detect_hardware_snapshot()
    cplan = resolve_compute_plan(hw, load_compute_settings())
    n_spec = max(1, int(profile.get("n_specimens") or 1))
    scale = max(1.0, n_spec / 100.0)
    speedup = max(1.0, min(8.0, float(cplan.r_parallel_workers) ** 0.6))
    est_sec = sum(_RUNTIME_WEIGHT_S.get(compat_by_id[a]["runtime_tier"], 3.0) for a in ordered_active) * scale / speedup
    est_min = round(max(0.1, est_sec / 60.0), 1)

    return {
        "schema_version": "2.0.0",
        "preset_id": eff_preset,
        "selected_analyses": ordered_active,
        "n_selected": len(ordered_active),
        "n_applicable": sum(1 for c in compat_list if c["applicable"]),
        "n_total": len(compat_list),
        "auto_added_prerequisites": sorted(set(auto_added)),
        "rejected_analyses": rejected,
        "parameters": merged_params,
        "cautions": cautions,
        "step07_morph_tier": tier_id,
        "step07_morph_tier_label": tier_label,
        "step07_full_weight_eligible": split_ok,
        "estimated_runtime_min": est_min,
        "compute_preset": cplan.effective_preset,
        "compute_workers": cplan.r_parallel_workers,
        "compatibility": compat_list,
    }


def write_morph_plan(plan: Mapping[str, Any], path: Path) -> Path:
    """Persist validated `selected_morph_analyses.json` atomically for Step 03/04 R engines."""
    compact = {k: v for k, v in plan.items() if k != "compatibility"}
    atomic_write_text(path, json.dumps(compact, indent=2) + "\n")
    return path


def load_morph_plan(path: Path) -> Optional[Dict[str, Any]]:
    """Load persisted `selected_morph_analyses.json` when present."""
    if not path or not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None
