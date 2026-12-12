"""Adaptive Step 07 synthesis manifest, polymorphic slot routing, captions, and tidy plot-data export."""

from plantmatics.synthesis.adaptive.caption_synthesizer import (
    export_tidy_plot_data_bundle,
    synthesize_adaptive_figure_caption_and_methods,
)
from plantmatics.synthesis.adaptive.evidence_manifest import (
    build_step07_evidence_manifest,
    resolve_global_projection_spec,
    write_evidence_manifest_atomic,
)
from plantmatics.synthesis.adaptive.synthesis_registry import (
    BAUPLAN_COLLECTION_CHECKLISTS,
    BASE_PALETTES,
    EVOLUTIONARY_MODES_SPEC,
    JOURNAL_SIZE_PRESETS,
    plan_adaptive_figure_slots,
    resolve_taxon_palette,
)

__all__ = (
    "BAUPLAN_COLLECTION_CHECKLISTS",
    "BASE_PALETTES",
    "EVOLUTIONARY_MODES_SPEC",
    "JOURNAL_SIZE_PRESETS",
    "build_step07_evidence_manifest",
    "export_tidy_plot_data_bundle",
    "plan_adaptive_figure_slots",
    "resolve_global_projection_spec",
    "resolve_taxon_palette",
    "synthesize_adaptive_figure_caption_and_methods",
    "write_evidence_manifest_atomic",
)
