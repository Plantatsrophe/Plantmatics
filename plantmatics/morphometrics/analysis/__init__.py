"""Modular 22-analysis morphometrics and vision registry, compatibility gate, and planner."""

from plantmatics.morphometrics.analysis.morph_analysis_dispatcher import (
    compile_morph_analysis_plan,
    load_morph_plan,
    write_morph_plan,
)
from plantmatics.morphometrics.analysis.morph_analysis_registry import (
    MORPH_ANALYSIS_CATALOG,
    MORPH_ANALYSIS_GROUPS,
    MORPH_ANALYSIS_PRESETS,
    MorphAnalysisSpec,
    evaluate_morph_compatibility,
    get_morph_analysis_spec,
)

__all__ = [
    "MORPH_ANALYSIS_CATALOG",
    "MORPH_ANALYSIS_GROUPS",
    "MORPH_ANALYSIS_PRESETS",
    "MorphAnalysisSpec",
    "compile_morph_analysis_plan",
    "evaluate_morph_compatibility",
    "get_morph_analysis_spec",
    "load_morph_plan",
    "write_morph_plan",
]
