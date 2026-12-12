"""Capability-gated 20-module ecological analysis registry and selective dispatcher (`Plantmatics 2.0`)."""

from plantmatics.ecology.analysis.eco_analysis_dispatcher import (
    compile_ecology_analysis_plan,
    load_ecology_plan,
    write_ecology_plan,
)
from plantmatics.ecology.analysis.eco_analysis_registry import (
    ECOLOGICAL_ANALYSIS_CATALOG,
    ECOLOGICAL_ANALYSIS_GROUPS,
    ECOLOGICAL_ANALYSIS_PRESETS,
    evaluate_ecology_compatibility,
    get_eco_analysis_spec,
)

__all__ = [
    "ECOLOGICAL_ANALYSIS_CATALOG",
    "ECOLOGICAL_ANALYSIS_GROUPS",
    "ECOLOGICAL_ANALYSIS_PRESETS",
    "compile_ecology_analysis_plan",
    "evaluate_ecology_compatibility",
    "get_eco_analysis_spec",
    "load_ecology_plan",
    "write_ecology_plan",
]
