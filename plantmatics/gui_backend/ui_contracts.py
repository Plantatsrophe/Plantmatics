"""Canonical Plantmatics 2.0 UI/UX contracts: design tokens, dock presets, recipes, and 5-stream pills."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Union

from plantmatics.core.db.store.db import fetch_run_scoped_master_view_rows, get_db_connection

DESIGN_TOKENS_SPEC: Dict[str, Any] = {
    "theme_identity": "Dark-Room Microscopy Studio (Hybrid Lightbox Mode)",
    "default_mode": "dark_studio_hybrid_lightbox",
    "supports_mode_toggle": True,
    "wcag_level": "AA",
    "palette": {
        "dark_studio": {
            "bg_canvas": "#14171A",
            "bg_lightbox": "#0E1114",
            "bg_panel": "#1C2127",
            "bg_elevated": "#252C34",
            "bg_reading_sheet": "#F7F4EE",
            "border_subtle": "#2D3640",
            "text_primary": "#EDF1F5",
            "text_muted": "#96A3B0",
            "accent_botanical": "#3FA37A",
            "accent_type_gold": "#D4A359",
        },
        "light_archival": {
            "bg_canvas": "#F4F1EA",
            "bg_lightbox": "#14171A",
            "bg_panel": "#FAF8F4",
            "bg_elevated": "#FFFFFF",
            "bg_reading_sheet": "#FFFFFF",
            "border_subtle": "#DDD6C9",
            "text_primary": "#1B2025",
            "text_muted": "#5B6570",
            "accent_botanical": "#247353",
            "accent_type_gold": "#9A6B1E",
        },
        "okabe_ito_streams": {
            "pass": "#009E73",
            "conflict": "#D55E00",
            "caution": "#E69F00",
            "info": "#56B4E9",
            "neutral": "#7F8C99",
        },
    },
    "typography": {
        "ui_sans": "Inter, system-ui, sans-serif",
        "taxonomic_serif": "Newsreader, Source Serif 4, Georgia, serif",
        "diagnostic_mono": "JetBrains Mono, Cascadia Mono, monospace",
        "tabular_nums": True,
    },
    "hotkeys": {
        "command_palette": "Mod+K",
        "approve_determination": "A",
        "reassign_determination": "R",
        "toggle_2click_caliper": "C",
        "toggle_mask_qc": "M",
        "toggle_300dpi_plate": "P",
    },
}

WORKSPACE_PRESETS: List[Dict[str, Any]] = [
    {
        "preset_id": "welcome_hub",
        "title": "Welcome Hub",
        "description": "3-minute offline sandbox tutorials and Goal Recipe launchers.",
        "panes": ["welcome_tutorials", "goal_recipes", "recent_studies"],
    },
    {
        "preset_id": "composer",
        "title": "Modular Analysis Composer",
        "description": "Interactive visual pipeline flow with Preset, Guided, and Expert stage drawers.",
        "panes": ["goal_recipe_ribbon", "pipeline_stage_flow", "stage_settings_drawer", "guardrail_banner"],
    },
    {
        "preset_id": "voucher_harvester",
        "title": "Global Voucher Harvester",
        "description": "Multi-portal global digital herbarium acquisition across keyless and optional free-key networks with 4-layer deduplication.",
        "panes": ["global_portal_matrix", "geo_quality_dedup_panel", "harvest_live_queue_preview"],
    },
    {
        "preset_id": "specimen_bench_3col",
        "title": "Specimen Bench (3-Column Lightbox)",
        "description": "Filterable voucher filmstrip, dark-room OpenSeadragon canvas, and Evidence Inspector.",
        "layout": "3_column_lightbox",
        "columns": [
            {"id": "voucher_filmstrip", "width_px": 240, "collapsible": True},
            {"id": "deep_zoom_canvas", "surface": "bg_lightbox", "floating_tools": ["pan", "caliper_2click", "mask_qc", "micro_strip"]},
            {"id": "evidence_inspector", "width_px": 360, "collapsible": True, "sections": ["taxon_header", "evidence_pills_5stream", "why_verdict_drawer", "curation_actions", "micro_organ_gallery"]},
        ],
    },
    {
        "preset_id": "morphometrics_studio",
        "title": "Morphometrics Studio",
        "description": "Universal vascular-plant morphometric intake, 12-Bauplan growth-habit routing, Scale Firewall, and 22-analysis picker.",
        "panes": ["morph_intake_scale_audit", "bauplan_homology_config", "analysis_picker_22", "diagnostic_keys_preview"],
    },
    {
        "preset_id": "ecology_studio",
        "title": "Ecology Studio",
        "description": "Universal spatial/field ecological intake, coordinate hygiene, IUCN EOO/AOO, and 20-analysis picker.",
        "panes": ["ecology_layer_intake", "coord_hygiene_panel", "analysis_picker_20", "iucn_step07_preview"],
    },
    {
        "preset_id": "genomics_studio",
        "title": "Genomics Studio",
        "description": "Universal multi-format genetic intake, sample-to-voucher mapper, and 21-analysis capability picker.",
        "panes": ["genomics_file_intake", "sample_voucher_map", "analysis_picker_21", "step07_tier_preview"],
    },
    {
        "preset_id": "triage_maps",
        "title": "Triage and Linked Maps",
        "description": "Dockable linked-brushing ordinations, Equal-Area map, queue table, and 300-DPI Plate toggle.",
        "panes": ["linked_morphospace_plot", "linked_equal_area_map", "triage_queue_table", "plate_300dpi_lightbox"],
    },
    {
        "preset_id": "publication_studio",
        "title": "Publication and Conservation Studio",
        "description": "Hybrid Lightbox reading pane for keys, TaxPub/Word/LaTeX protologues, IUCN redaction, and RO-Crate.",
        "panes": ["reading_sheet_preview", "key_style_selector", "iucn_redaction_panel", "rocrate_exporter"],
    },
    {
        "preset_id": "sidecar_studio",
        "title": "Few-Shot Organ Sidecar Studio",
        "description": "Box/mask annotation bench gated by the 4-Gate Morphological Trait Validity Audit.",
        "panes": ["annotation_canvas", "training_progress", "four_gate_scorecard"],
    },
]

GOAL_RECIPES: List[Dict[str, Any]] = [
    {
        "recipe_id": "clean_misids",
        "title": "Clean Herbarium Misidentifications",
        "subtitle": "Fast morphological and curatorial MisID queue without waiting for ecology or DNA.",
        "modalities": ["vision", "morphometrics", "synthesis"],
        "formal_species_split_eligible": False,
        "recommended_workspace": "specimen_bench_3col",
    },
    {
        "recipe_id": "test_putative_sp_nov",
        "title": "Test a Putative New Species",
        "subtitle": "Full cross-modal morphology, rhizosphere niche, and molecular delimitation gate.",
        "modalities": ["harvest", "vision", "morphometrics", "ecology", "genomics", "synthesis"],
        "formal_species_split_eligible": True,
        "recommended_workspace": "triage_maps",
    },
    {
        "recipe_id": "evaluate_historical_varieties",
        "title": "Evaluate Historical Varieties",
        "subtitle": "Protologue-anchored heterotypic synonymy and infraspecific resurrection audit.",
        "modalities": ["harvest", "vision", "morphometrics", "ecology", "synthesis"],
        "formal_species_split_eligible": True,
        "recommended_workspace": "triage_maps",
    },
    {
        "recipe_id": "build_floristic_key",
        "title": "Build a Floristic Key",
        "subtitle": "Generate FSUS, FNA, PhytoKeys, Systematic Botany, and DELTA/Lucid multi-access keys.",
        "modalities": ["vision", "morphometrics", "synthesis"],
        "formal_species_split_eligible": False,
        "recommended_workspace": "publication_studio",
    },
    {
        "recipe_id": "full_genus_monograph",
        "title": "Full Genus Monograph and RO-Crate",
        "subtitle": "End-to-end vascular-plant revision with IUCN redaction and peer-review bundle.",
        "modalities": ["harvest", "vision", "morphometrics", "ecology", "genomics", "synthesis"],
        "formal_species_split_eligible": True,
        "recommended_workspace": "composer",
    },
]


def _safe_float(val: Any) -> Optional[float]:
    if val in (None, ""):
        return None
    try:
        fv = float(val)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def build_voucher_evidence_pills(row: Mapping[str, Any]) -> Dict[str, Any]:
    """Construct the 5-Stream Evidence Pill Strip and plain-English 'Why This Verdict?' drawer."""
    given = str(row.get("species_standardized") or row.get("scientificName") or "Unknown").strip()
    triage_status = str(row.get("triage_status") or row.get("status_call") or "Pending_Review").strip()
    rec_taxon = str(row.get("recommended_taxon") or given).strip()

    cda_pred = str(row.get("cda_predicted_taxon") or "").strip()
    cda_p = _safe_float(row.get("cda_posterior_prob"))
    if not cda_pred:
        morph_pill = {"stream": "Morph", "state": "neutral", "color": "#7F8C99", "metric": "Not scored",
                      "explanation": "No intact Tier 1 contour or bench morphology scored for this voucher.", "jump_figure": "fig04b"}
    elif cda_pred.lower() == given.lower():
        morph_pill = {"stream": "Morph", "state": "pass", "color": "#009E73", "metric": f"CDA p={cda_p:.2f}" if cda_p is not None else "Concordant",
                      "explanation": f"Foliar and multi-organ morphometrics match {given} within the active reference envelope.", "jump_figure": "fig04b"}
    else:
        morph_pill = {"stream": "Morph", "state": "conflict", "color": "#D55E00", "metric": f"Pred: {cda_pred} ({cda_p:.2f})" if cda_p is not None else f"Pred: {cda_pred}",
                      "explanation": f"Morphometric discriminant model favors {cda_pred} over the current label {given}.", "jump_figure": "fig04b"}

    rf_pred = str(row.get("rf_predicted_taxon") or row.get("edaphic_best_fit_taxon") or "").strip()
    ed_z = _safe_float(row.get("edaphic_z_score"))
    if not rf_pred and ed_z is None:
        niche_pill = {"stream": "Niche", "state": "neutral", "color": "#7F8C99", "metric": "No coords",
                      "explanation": "Voucher lacks verified non-centroid coordinates for rhizosphere niche scoring.", "jump_figure": "fig05a"}
    elif (rf_pred and rf_pred.lower() != given.lower()) or (ed_z is not None and ed_z > 2.5):
        niche_pill = {"stream": "Niche", "state": "conflict", "color": "#D55E00", "metric": f"Edaphic z={ed_z:.2f}" if ed_z is not None else f"Pred: {rf_pred}",
                      "explanation": f"Climate and rhizosphere profile departs from {given} baseline (favors {rf_pred or 'alternate niche'}).", "jump_figure": "fig05a"}
    else:
        niche_pill = {"stream": "Niche", "state": "pass", "color": "#009E73", "metric": f"Edaphic z={ed_z:.2f}" if ed_z is not None else "In envelope",
                      "explanation": f"Climate, soil horizon, and substrate profile fit the {given} niche baseline.", "jump_figure": "fig05a"}

    ddoy = _safe_float(row.get("pheno_residual_days") or row.get("hopkins_residual_days"))
    if ddoy is None:
        pheno_pill = {"stream": "Pheno", "state": "neutral", "color": "#7F8C99", "metric": "No anthesis DOY",
                      "explanation": "Collection date or active reproductive phenophase unavailable for circular phenology test.", "jump_figure": "fig05b"}
    elif abs(ddoy) > 25.0:
        pheno_pill = {"stream": "Pheno", "state": "caution", "color": "#E69F00", "metric": f"Delta={ddoy:+.1f} d",
                      "explanation": f"Flowering or sporulation timing departs by {ddoy:+.1f} days from the expected seasonal baseline.", "jump_figure": "fig05b"}
    else:
        pheno_pill = {"stream": "Pheno", "state": "pass", "color": "#009E73", "metric": f"Delta={ddoy:+.1f} d",
                      "explanation": f"Reproductive phenophase aligns within {abs(ddoy):.1f} days of expected seasonal timing.", "jump_figure": "fig05b"}

    geno_pred = str(row.get("genomic_assigned_taxon") or row.get("genetic_cluster_taxon") or "").strip()
    if not geno_pred:
        dna_pill = {"stream": "DNA", "state": "neutral", "color": "#7F8C99", "metric": "No sequence",
                    "explanation": "No nuclear capture, RADseq, or organellar sequence linked to this voucher.", "jump_figure": "fig06a"}
    elif geno_pred.lower() == given.lower():
        dna_pill = {"stream": "DNA", "state": "pass", "color": "#009E73", "metric": "Clade match",
                    "explanation": f"Molecular assignment confirms placement in {given}.", "jump_figure": "fig06a"}
    else:
        dna_pill = {"stream": "DNA", "state": "conflict", "color": "#D55E00", "metric": f"Clade: {geno_pred}",
                    "explanation": f"Molecular lineage places this voucher with {geno_pred} rather than {given}.", "jump_figure": "fig06a"}

    is_type = bool(row.get("is_type_specimen")) or (str(row.get("type_status") or "").strip().lower() not in {"", "none", "not a type"})
    typ_match = row.get("is_typical_morphotype")
    if is_type:
        type_pill = {"stream": "Type", "state": "info", "color": "#D4A359", "metric": str(row.get("type_status") or "TYPE"),
                     "explanation": "Nomenclatural type control specimen protected from automated MisID reassignment.", "jump_figure": "fig07a"}
    elif typ_match in (True, 1, "1", "TRUE"):
        type_pill = {"stream": "Type", "state": "pass", "color": "#009E73", "metric": "Sensu stricto",
                     "explanation": f"Falls inside the {given} sensu stricto type-anchored morphological core.", "jump_figure": "fig07a"}
    elif typ_match in (False, 0, "0", "FALSE"):
        type_pill = {"stream": "Type", "state": "caution", "color": "#E69F00", "metric": "Outside type core",
                     "explanation": f"Sits outside the {given} type-anchored core cluster; inspect heterotypic synonymy or misidentification.", "jump_figure": "fig07a"}
    else:
        type_pill = {"stream": "Type", "state": "neutral", "color": "#7F8C99", "metric": "Unanchored",
                     "explanation": "Type morphological control distance not computed in this run.", "jump_figure": "fig07a"}

    return {
        "catalogNumber": str(row.get("catalogNumber") or ""),
        "plant_individual_id": int(row.get("plant_individual_id") or 0),
        "given_taxon": given,
        "recommended_taxon": rec_taxon,
        "triage_status": triage_status,
        "rationale": str(row.get("triage_rationale") or f"Status: {triage_status} ({rec_taxon})."),
        "pills": [morph_pill, niche_pill, pheno_pill, dna_pill, type_pill],
    }


def fetch_brushing_matrix_for_run(
    db_path: Union[str, Path],
    run_id: str,
    *,
    limit: int = 5000,
) -> Dict[str, Any]:
    """Return compact linked-brushing voucher payloads for WebGL/SVG ordinations and maps."""
    conn = get_db_connection(db_path)
    try:
        rows = fetch_run_scoped_master_view_rows(conn, run_id=run_id)
        if not rows:
            # Fallback to direct Tier A vouchers when run has not executed Steps 03-07 yet
            cur = conn.execute(
                "SELECT catalogNumber, 0 AS plant_individual_id, species_standardized, institutionCode, "
                "decimalLatitude, decimalLongitude, determiner_tier, type_status FROM vouchers LIMIT ?;",
                (int(limit),),
            )
            cols = [d[0] for d in cur.description]
            rows = [dict(zip(cols, r)) for r in cur.fetchall()]
    finally:
        conn.close()

    items: List[Dict[str, Any]] = []
    for r in rows[: int(limit)]:
        ev = build_voucher_evidence_pills(r)
        items.append({
            "catalogNumber": ev["catalogNumber"],
            "plant_individual_id": ev["plant_individual_id"],
            "species_standardized": ev["given_taxon"],
            "recommended_taxon": ev["recommended_taxon"],
            "triage_status": ev["triage_status"],
            "institutionCode": str(r.get("institutionCode") or ""),
            "determiner_tier": str(r.get("determiner_tier") or ""),
            "is_type_specimen": bool(str(r.get("type_status") or "").strip().lower() not in {"", "none", "not a type"}),
            "PC1": _safe_float(r.get("PC1")),
            "PC2": _safe_float(r.get("PC2")),
            "decimalLatitude": _safe_float(r.get("decimalLatitude")),
            "decimalLongitude": _safe_float(r.get("decimalLongitude")),
            "pill_states": {p["stream"]: p["state"] for p in ev["pills"]},
        })
    return {"run_id": run_id, "n_vouchers": len(items), "vouchers": items}
