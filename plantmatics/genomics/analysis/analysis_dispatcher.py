"""Selective genetic analysis planner, dependency resolver, and Step 07 tier calculator (`Plantmatics 2.0`)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.compute_profiles import load_compute_settings, resolve_compute_plan
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.genomics.analysis.analysis_registry import (
    GENETIC_ANALYSIS_CATALOG,
    GENETIC_ANALYSIS_PRESETS,
    detect_bundled_bio_toolchain,
    evaluate_analysis_compatibility,
    get_analysis_spec,
)

_PRESET_MAP: Dict[str, Dict[str, Any]] = {p["preset_id"]: p for p in GENETIC_ANALYSIS_PRESETS}
_RUNTIME_WEIGHT_S = {"fast": 2.0, "moderate": 12.0, "heavy": 45.0}


def _classify_step07_genomic_tier(profile: Mapping[str, Any], active_ids: Sequence[str]) -> Tuple[str, str, bool]:
    """Determine Step 07 genomic tier, label, and formal species-delimitation eligibility."""
    caps = set(profile.get("capabilities") or [])
    n_loci = int(profile.get("n_loci") or 0)
    n_alns = int(profile.get("n_alignments") or 0)
    comps = set(profile.get("compartments") or [])
    active_set = set(active_ids)

    if ("variant_matrix" in caps and n_loci >= 50 and "nuclear" in comps) or ("biallelic_snps" in caps and n_loci >= 50):
        return (
            "Tier_1_NextRAD_PopGen",
            "Tier 1 Full Nuclear Phylogenomics (Full Step 07 Weight)",
            True,
        )
    if ("multi_locus_alignments" in caps and n_alns >= 3) or "multi_gene_trees" in caps:
        return (
            "Tier_2_Public_HybSeq",
            "Tier 2 Multi-Locus / Hyb-Seq Phylogenomics (Full Step 07 Weight)",
            True,
        )
    if "alignment_set" in caps or "tree_set" in caps or "ssr_markers" in caps or "aflp_markers" in caps or "distance_matrix" in caps or "precomputed_q" in caps:
        is_multi_marker = ("ssr_markers" in caps and n_loci >= 8) or ("aflp_markers" in caps and n_loci >= 30) or ("precomputed_q" in caps)
        if is_multi_marker and len(active_set & {"distance_pcoa_pam", "admixture_k_ibd_gate", "evolutionary_mode_engine"}) > 0:
            return (
                "Tier_2_Public_HybSeq",
                "Tier 2 Multi-Marker Nuclear Stream (Full Step 07 Weight)",
                True,
            )
        return (
            "Tier_3_Public_MultiLocus",
            "Tier 3 Single/Few-Locus Advisory Stream (Triage Weight Only)",
            False,
        )
    if "cytology_table" in caps:
        return (
            "Tier_4_Cytology_Gap",
            "Tier 4 Cytology & Ploidy Advisory (No Nuclear Sequence Delimitation)",
            False,
        )
    return (
        "Tier_4_Zero_DNA_Fallback",
        "No Active Genetic Stream",
        False,
    )


def compile_genomics_analysis_plan(
    profile: Mapping[str, Any],
    *,
    selected_analyses: Optional[Sequence[str]] = None,
    preset_id: Optional[str] = None,
    param_overrides: Optional[Mapping[str, Mapping[str, Any]]] = None,
    strict_reject_inapplicable: bool = False,
) -> Dict[str, Any]:
    """Validate selected analyses against `profile`, resolve prerequisites, and estimate runtime."""
    toolchain = detect_bundled_bio_toolchain()
    compat_list = evaluate_analysis_compatibility(profile, toolchain=toolchain)
    compat_by_id = {c["analysis_id"]: c for c in compat_list}

    eff_preset = str(preset_id or ("custom" if selected_analyses is not None else "auto_recommended")).strip()
    if selected_analyses is None:
        preset_obj = _PRESET_MAP.get(eff_preset) or _PRESET_MAP["auto_recommended"]
        requested = [
            aid for aid in preset_obj["analysis_ids"]
            if compat_by_id.get(aid, {}).get("applicable")
            and (eff_preset != "auto_recommended" or compat_by_id[aid].get("recommended"))
        ]
    else:
        requested = [str(a).strip() for a in selected_analyses if str(a).strip()]

    rejected: List[Dict[str, str]] = []
    valid_req: List[str] = []
    for aid in dict.fromkeys(requested):
        c = compat_by_id.get(aid)
        if c is None:
            rejected.append({"analysis_id": aid, "reason": f"Unknown genetic analysis '{aid}'."})
            continue
        if not c["applicable"]:
            rejected.append({"analysis_id": aid, "reason": c["locked_reason"] or "Inapplicable for loaded dataset."})
            continue
        valid_req.append(aid)

    if strict_reject_inapplicable and rejected:
        msg = "; ".join(f"{r['analysis_id']}: {r['reason']}" for r in rejected)
        raise ValueError(f"Inapplicable genetic analyses selected: {msg}")

    # Resolve upstream prerequisites transitively in canonical catalog order
    selected_set = set(valid_req)
    auto_added: List[str] = []
    changed = True
    while changed:
        changed = False
        for aid in list(selected_set):
            spec = get_analysis_spec(aid)
            if not spec:
                continue
            for pre in spec.prerequisites:
                if pre not in selected_set and compat_by_id.get(pre, {}).get("applicable"):
                    selected_set.add(pre)
                    auto_added.append(pre)
                    changed = True

    ordered_active = [s.analysis_id for s in GENETIC_ANALYSIS_CATALOG if s.analysis_id in selected_set]

    # Merge per-analysis parameter defaults with user overrides
    merged_params: Dict[str, Dict[str, Any]] = {}
    p_ov = param_overrides or {}
    for aid in ordered_active:
        spec = get_analysis_spec(aid)
        base = dict(spec.default_params) if spec else {}
        if isinstance(p_ov.get(aid), Mapping):
            base.update(dict(p_ov[aid]))
        merged_params[aid] = base

    # Compute scientific cautions and Step 07 tier preview
    cautions: List[str] = []
    ascertainment_caveat = False
    for aid in ordered_active:
        cn = compat_by_id[aid].get("caution_note", "")
        if cn:
            cautions.append(f"{compat_by_id[aid]['title']}: {cn}")
            if aid == "coalescent_gdi_and_bpp" and not bool(profile.get("has_invariant_sites")):
                ascertainment_caveat = True

    tier_id, tier_label, split_ok = _classify_step07_genomic_tier(profile, ordered_active)

    # Hardware-aware runtime estimate
    hw = detect_hardware_snapshot()
    cplan = resolve_compute_plan(hw, load_compute_settings())
    n_samp = max(1, int(profile.get("n_samples") or 1))
    n_loci = max(1, int(profile.get("n_loci") or 1))
    scale_factor = max(1.0, (n_samp / 25.0) * (1.0 + min(5.0, n_loci / 5000.0)))
    worker_speedup = max(1.0, min(8.0, float(cplan.r_parallel_workers) ** 0.65))
    est_sec = sum(_RUNTIME_WEIGHT_S.get(compat_by_id[a]["runtime_tier"], 5.0) for a in ordered_active) * scale_factor / worker_speedup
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
        "ascertainment_caveat": ascertainment_caveat,
        "step07_genomic_tier": tier_id,
        "step07_genomic_tier_label": tier_label,
        "step07_full_weight_eligible": split_ok,
        "estimated_runtime_min": est_min,
        "compute_preset": cplan.effective_preset,
        "compute_workers": cplan.r_parallel_workers,
        "toolchain": toolchain,
        "compatibility": compat_list,
    }


def write_genomics_plan(plan: Mapping[str, Any], path: Path) -> Path:
    """Persist validated `selected_analyses.json` atomically for Python & R Step 06 engines."""
    compact = {k: v for k, v in plan.items() if k != "compatibility"}
    atomic_write_text(path, json.dumps(compact, indent=2) + "\n")
    return path


def load_genomics_plan(path: Path) -> Optional[Dict[str, Any]]:
    """Load persisted `selected_analyses.json` when present."""
    if not path or not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None
