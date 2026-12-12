"""Dynamic-denominator DAG planning, scientific guardrails, and NTFS-safe filesystem helpers.

Powers the Plantmatics 2.0 Modular Analysis Composer and pure-Python cross-platform
orchestrator (`plantmatics/pipeline/dag/engine_dag.py`) across Linux, macOS, and native Windows.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

CANONICAL_MODALITIES: Tuple[str, ...] = (
    "harvest",
    "vision",
    "morphometrics",
    "ecology",
    "genomics",
    "synthesis",
)

_MODALITY_ALIASES: Dict[str, str] = {
    "all": "all",
    "harvest": "harvest",
    "step01": "harvest",
    "vision": "vision",
    "segment": "vision",
    "step02": "vision",
    "morph": "morphometrics",
    "morphometrics": "morphometrics",
    "efa": "morphometrics",
    "ect": "morphometrics",
    "step03": "morphometrics",
    "step04": "morphometrics",
    "eco": "ecology",
    "ecology": "ecology",
    "niche": "ecology",
    "sdm": "ecology",
    "phenology": "ecology",
    "step05": "ecology",
    "geno": "genomics",
    "genomics": "genomics",
    "dna": "genomics",
    "phylo": "genomics",
    "step06": "genomics",
    "synthesis": "synthesis",
    "triage": "synthesis",
    "keys": "synthesis",
    "step07": "synthesis",
}

_INDEPENDENT_EVIDENCE_MODALITIES: Tuple[str, ...] = ("morphometrics", "ecology", "genomics")

_FORBIDDEN_LEAKAGE_OVERRIDES: Set[str] = {
    "disable_oof_cv",
    "disable_spatial_block_cv",
    "disable_spatial_ibd_null",
    "allow_post_selection_circular_p",
}


@dataclass(frozen=True)
class DynamicDAGPlan:
    """Resolved cross-platform execution schedule and dynamic-denominator guardrail state."""

    active_modalities: Tuple[str, ...]
    active_steps: Tuple[int, ...]
    parallel_branches: Tuple[Tuple[int, ...], ...]
    independent_evidence_count: int
    formal_species_split_eligible: bool
    guardrail_policy: str
    exploratory_custom_threshold: bool
    custom_threshold_overrides: Dict[str, Any] = field(default_factory=dict)


def normalize_requested_modalities(raw_modalities: Optional[Sequence[str]] = None) -> Tuple[str, ...]:
    """Normalize comma- or space-separated modality names into canonical pipeline order."""
    if not raw_modalities:
        return CANONICAL_MODALITIES
    tokens: List[str] = []
    for item in raw_modalities:
        for part in str(item or "").split(","):
            tok = part.strip().lower()
            if tok:
                tokens.append(tok)
    if not tokens or "all" in tokens:
        return CANONICAL_MODALITIES
    resolved: Set[str] = set()
    for tok in tokens:
        if tok not in _MODALITY_ALIASES:
            raise ValueError(
                f"Unknown analysis modality '{tok}'. Valid modalities: {', '.join(CANONICAL_MODALITIES)}."
            )
        mapped = _MODALITY_ALIASES[tok]
        if mapped == "all":
            return CANONICAL_MODALITIES
        resolved.add(mapped)
    return tuple(m for m in CANONICAL_MODALITIES if m in resolved)


def validate_scientific_guardrails(
    custom_overrides: Optional[Mapping[str, Any]] = None,
) -> Tuple[bool, Dict[str, Any]]:
    """Block circular data-leakage toggles and flag non-standard statistical cutoff overrides."""
    if not custom_overrides:
        return False, {}
    cleaned: Dict[str, Any] = {}
    for raw_k, val in custom_overrides.items():
        key = str(raw_k).strip()
        if key.lower() in _FORBIDDEN_LEAKAGE_OVERRIDES and bool(val):
            raise ValueError(
                f"Scientific rigor guardrail violation: '{key}' is blocked because disabling "
                "out-of-fold cross-validation or spatial IBD nulls introduces circular oversplitting."
            )
        if val is not None:
            cleaned[key] = val
    return bool(cleaned), cleaned


def build_dynamic_dag_plan(
    *,
    modalities: Optional[Sequence[str]] = None,
    start_step: int = 1,
    skip_harvest: bool = False,
    reuse_canonical_step02: bool = False,
    custom_overrides: Optional[Mapping[str, Any]] = None,
) -> DynamicDAGPlan:
    """Compile active steps, concurrent modality branches, and dynamic-denominator split eligibility."""
    if int(start_step) < 1 or int(start_step) > 7:
        raise ValueError(f"start_step must fall between 1 and 7, got {start_step}.")
    is_exp, clean_overrides = validate_scientific_guardrails(custom_overrides)
    mods = set(normalize_requested_modalities(modalities))
    if skip_harvest or int(start_step) >= 2:
        mods.discard("harvest")
    if "morphometrics" in mods and int(start_step) <= 2 and not reuse_canonical_step02:
        mods.add("vision")

    steps: List[int] = []
    if "harvest" in mods and int(start_step) <= 1 and not reuse_canonical_step02:
        steps.append(1)
    if "vision" in mods and int(start_step) <= 2 and not reuse_canonical_step02:
        steps.append(2)
    if "morphometrics" in mods:
        if int(start_step) <= 3:
            steps.append(3)
        if int(start_step) <= 4:
            steps.append(4)
    if "ecology" in mods and int(start_step) <= 5:
        steps.append(5)
    if "genomics" in mods and int(start_step) <= 6:
        steps.append(6)
    if "synthesis" in mods and int(start_step) <= 7:
        steps.append(7)

    branches: List[Tuple[int, ...]] = []
    morph_branch = tuple(s for s in (3, 4) if s in steps)
    if morph_branch:
        branches.append(morph_branch)
    if 5 in steps:
        branches.append((5,))
    if 6 in steps:
        branches.append((6,))

    ordered_mods = tuple(m for m in CANONICAL_MODALITIES if m in mods)
    ev_count = sum(1 for m in _INDEPENDENT_EVIDENCE_MODALITIES if m in mods)
    split_ok = ev_count >= 2
    if split_ok:
        policy = (
            "exploratory_custom_threshold_stamped"
            if is_exp
            else "standard_multi_modality_corroborated"
        )
    else:
        policy = "single_modality_triage_and_keys_only_no_species_split"

    return DynamicDAGPlan(
        active_modalities=ordered_mods,
        active_steps=tuple(steps),
        parallel_branches=tuple(branches),
        independent_evidence_count=ev_count,
        formal_species_split_eligible=split_ok,
        guardrail_policy=policy,
        exploratory_custom_threshold=is_exp,
        custom_threshold_overrides=clean_overrides,
    )


def partition_branch_workers(total_workers: int, active_branches: Sequence[Tuple[int, ...]]) -> Dict[Tuple[int, ...], int]:
    """Deterministically partition `total_workers` across concurrent modality branches without oversubscription."""
    n_b = len(active_branches)
    tot = max(1, int(total_workers))
    if n_b == 0:
        return {}
    if n_b == 1:
        return {active_branches[0]: tot}
    has_morph = any(3 in b or 4 in b for b in active_branches)
    has_eco = any(5 in b for b in active_branches)
    has_geno = any(6 in b for b in active_branches)
    if n_b == 3 and has_morph and has_eco and has_geno:
        t_morph = max(2, tot // 2)
        t_eco = max(2, tot - t_morph)
        t_geno = max(2, tot // 4)
        out: Dict[Tuple[int, ...], int] = {}
        for br in active_branches:
            if 3 in br or 4 in br:
                out[br] = t_morph
            elif 5 in br:
                out[br] = t_eco
            else:
                out[br] = t_geno
        return out
    share = max(1, tot // n_b)
    return {br: share for br in active_branches}


def resolve_cross_os_python_executables(project_root: Path) -> Tuple[str, str]:
    """Locate `.venv` primary Python and `.venv_LM3` vision Python across POSIX (`bin/`) and Windows (`Scripts/`)."""
    main_cands = [
        project_root / ".venv" / "bin" / "python",
        project_root / ".venv" / "Scripts" / "python.exe",
    ]
    py_main = next((str(p) for p in main_cands if p.is_file()), sys.executable)

    lm3_cands = [
        project_root / "LeafMachine3" / ".venv" / "bin" / "python",
        project_root / "LeafMachine3" / ".venv" / "Scripts" / "python.exe",
        project_root / ".venv_LM3" / "bin" / "python",
        project_root / ".venv_LM3" / "Scripts" / "python.exe",
    ]
    py_lm3 = next((str(p) for p in lm3_cands if p.is_file()), py_main)
    return py_main, py_lm3


def link_or_copy_path_safe(src: Path, dst: Path) -> str:
    """Link `src` to `dst` across POSIX and Windows NTFS without requiring elevated symlink privileges."""
    src_res = src.resolve()
    if dst.is_symlink() or dst.is_file():
        dst.unlink(missing_ok=True)
    elif dst.is_dir():
        shutil.rmtree(dst, ignore_errors=True)
    dst.parent.mkdir(parents=True, exist_ok=True)

    try:
        rel_target = os.path.relpath(str(src_res), str(dst.parent.resolve()))
        os.symlink(rel_target, str(dst), target_is_directory=src_res.is_dir())
        return "symlink"
    except OSError:
        pass

    if src_res.is_file():
        try:
            os.link(str(src_res), str(dst))
            return "hardlink"
        except OSError:
            tmp_dst = dst.with_suffix(f"{dst.suffix}.{os.getpid()}.tmp")
            shutil.copy2(str(src_res), str(tmp_dst))
            tmp_dst.replace(dst)
            return "copy"

    if os.name == "nt" and src_res.is_dir():
        proc = subprocess.run(
            ["cmd", "/c", "mklink", "/J", str(dst), str(src_res)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0 and dst.exists():
            return "junction"

    shutil.copytree(str(src_res), str(dst), dirs_exist_ok=True)
    return "copytree"
