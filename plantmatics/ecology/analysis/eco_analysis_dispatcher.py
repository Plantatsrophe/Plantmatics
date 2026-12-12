"""Selective ecological analysis planner, prerequisite resolver, and Step 07 tier calculator (`Plantmatics 2.0`)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.compute_profiles import load_compute_settings, resolve_compute_plan
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.ecology.analysis.eco_analysis_registry import (
    ECOLOGICAL_ANALYSIS_CATALOG,
    ECOLOGICAL_ANALYSIS_PRESETS,
    evaluate_ecology_compatibility,
    get_eco_analysis_spec,
)

_PRESET_MAP: Dict[str, Dict[str, Any]] = {p["preset_id"]: p for p in ECOLOGICAL_ANALYSIS_PRESETS}
_RUNTIME_WEIGHT_S = {"fast": 1.8, "moderate": 10.0, "heavy": 40.0}


def _classify_step07_eco_tier(profile: Mapping[str, Any], active_ids: Sequence[str]) -> Tuple[str, str, bool]:
    """Determine Step 07 ecological evidence stream weight and species-split eligibility."""
    aset = set(active_ids)
    n_clean = int(profile.get("n_clean_georef") or 0)
    n_taxa = int(profile.get("n_taxa") or 0)
    has_niche_null = bool(aset & {"schoener_d_nunes_pearson", "spatial_rf_block_cv", "nd_hypervolume_overlap", "edaphic_substrate_contingency", "potts_mrf_ecotype_discovery"})
    if has_niche_null and (n_clean >= 6 or int(profile.get("n_lab_soil_rows") or 0) >= 6):
        return (
            "Full_Ecological_Stream",
            "Full Ecological Evidence Stream (Eligible for Step 07 Multi-Modal Delimitation)",
            True,
        )
    if aset & {"circular_phenology_all_biome", "allochronic_isolation_overlap", "community_biotic_indval", "niche_pca_env_ordination"}:
        return (
            "Advisory_Pheno_Biotic_Stream",
            "Advisory Phenology / Microhabitat Stream (Supporting Evidence)",
            (n_taxa >= 2 and bool(aset & {"allochronic_isolation_overlap", "community_biotic_indval"})),
        )
    if "iucn_eoo_aoo_metrics" in aset:
        return (
            "Conservation_Range_Only",
            "Conservation & IUCN Range Geometry Only (No Niche Divergence Test)",
            False,
        )
    return ("No_Active_Ecology", "No Active Ecological Stream", False)


def compile_ecology_analysis_plan(
    profile: Mapping[str, Any],
    *,
    selected_analyses: Optional[Sequence[str]] = None,
    preset_id: Optional[str] = None,
    param_overrides: Optional[Mapping[str, Mapping[str, Any]]] = None,
    strict_reject_inapplicable: bool = False,
) -> Dict[str, Any]:
    """Validate selected ecological analyses against `profile`, resolve prerequisites, and estimate runtime."""
    compat_list = evaluate_ecology_compatibility(profile)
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
            rejected.append({"analysis_id": aid, "reason": f"Unknown ecological analysis '{aid}'."})
            continue
        if not c["applicable"]:
            rejected.append({"analysis_id": aid, "reason": c["locked_reason"] or "Inapplicable for loaded dataset."})
            continue
        valid_req.append(aid)

    if strict_reject_inapplicable and rejected:
        msg = "; ".join(f"{r['analysis_id']}: {r['reason']}" for r in rejected)
        raise ValueError(f"Inapplicable ecological analyses selected: {msg}")

    # Resolve upstream prerequisites transitively in canonical order
    selected_set = set(valid_req)
    auto_added: List[str] = []
    changed = True
    while changed:
        changed = False
        for aid in list(selected_set):
            spec = get_eco_analysis_spec(aid)
            if not spec:
                continue
            for pre in spec.prerequisites:
                if pre not in selected_set and compat_by_id.get(pre, {}).get("applicable"):
                    selected_set.add(pre)
                    auto_added.append(pre)
                    changed = True

    ordered_active = [s.analysis_id for s in ECOLOGICAL_ANALYSIS_CATALOG if s.analysis_id in selected_set]

    merged_params: Dict[str, Dict[str, Any]] = {}
    p_ov = param_overrides or {}
    for aid in ordered_active:
        spec = get_eco_analysis_spec(aid)
        base = dict(spec.default_params) if spec else {}
        if isinstance(p_ov.get(aid), Mapping):
            base.update(dict(p_ov[aid]))
        merged_params[aid] = base

    cautions = [
        f"{compat_by_id[a]['title']}: {compat_by_id[a]['caution_note']}"
        for a in ordered_active if compat_by_id[a].get("caution_note")
    ]
    for w in (profile.get("warnings") or []):
        if w not in cautions:
            cautions.append(str(w))

    tier_id, tier_label, split_ok = _classify_step07_eco_tier(profile, ordered_active)

    hw = detect_hardware_snapshot()
    cplan = resolve_compute_plan(hw, load_compute_settings())
    n_occ = max(1, int(profile.get("n_clean_georef") or 1))
    scale = max(1.0, n_occ / 120.0)
    speedup = max(1.0, min(8.0, float(cplan.r_parallel_workers) ** 0.6))
    est_sec = sum(_RUNTIME_WEIGHT_S.get(compat_by_id[a]["runtime_tier"], 4.0) for a in ordered_active) * scale / speedup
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
        "step07_eco_tier": tier_id,
        "step07_eco_tier_label": tier_label,
        "step07_full_weight_eligible": split_ok,
        "estimated_runtime_min": est_min,
        "compute_preset": cplan.effective_preset,
        "compute_workers": cplan.r_parallel_workers,
        "compatibility": compat_list,
    }


def write_ecology_plan(plan: Mapping[str, Any], path: Path) -> Path:
    """Persist validated `selected_eco_analyses.json` atomically for Step 05 R engines."""
    compact = {k: v for k, v in plan.items() if k != "compatibility"}
    atomic_write_text(path, json.dumps(compact, indent=2) + "\n")
    return path


def load_ecology_plan(path: Path) -> Optional[Dict[str, Any]]:
    """Load persisted `selected_eco_analyses.json` when present."""
    if not path or not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None
