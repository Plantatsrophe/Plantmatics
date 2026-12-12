"""Capability-gated modular genetic analysis registry and selective dispatcher (`Plantmatics 2.0`)."""

from plantmatics.genomics.analysis.analysis_dispatcher import (
    compile_genomics_analysis_plan,
    load_genomics_plan,
    write_genomics_plan,
)
from plantmatics.genomics.analysis.analysis_registry import (
    BUNDLED_BIO_TOOLCHAIN,
    GENETIC_ANALYSIS_CATALOG,
    GENETIC_ANALYSIS_GROUPS,
    GENETIC_ANALYSIS_PRESETS,
    detect_bundled_bio_toolchain,
    evaluate_analysis_compatibility,
    get_analysis_spec,
)

__all__ = [
    "BUNDLED_BIO_TOOLCHAIN",
    "GENETIC_ANALYSIS_CATALOG",
    "GENETIC_ANALYSIS_GROUPS",
    "GENETIC_ANALYSIS_PRESETS",
    "compile_genomics_analysis_plan",
    "detect_bundled_bio_toolchain",
    "evaluate_analysis_compatibility",
    "get_analysis_spec",
    "load_genomics_plan",
    "write_genomics_plan",
]
