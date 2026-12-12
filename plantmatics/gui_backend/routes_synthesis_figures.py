"""FastAPI routes for Adaptive Step 07 Synthesis, Novel Taxa Modes, Custom Plate Styling & Tidy Plot-Data Export."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import tempfile
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.synthesis.adaptive.caption_synthesizer import (
    export_tidy_plot_data_bundle,
    synthesize_adaptive_figure_caption_and_methods,
)
from plantmatics.synthesis.adaptive.evidence_manifest import (
    build_step07_evidence_manifest,
    write_evidence_manifest_atomic,
)
from plantmatics.synthesis.adaptive.synthesis_registry import (
    BASE_PALETTES,
    EVOLUTIONARY_MODES_SPEC,
    JOURNAL_SIZE_PRESETS,
    plan_adaptive_figure_slots,
)
from plantmatics.synthesis.adaptive.synthesis_service import (
    SCENARIO_PRESETS,
    default_diagnostic_characters,
    evaluate_entities_from_manifest,
    render_fallback_svg_or_raster,
)

router = APIRouter(tags=["synthesis_figures"])


class SynthesisEvaluateRequest(BaseModel):
    target_genus: str = "Packera"
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    scenario_id: str = "active_session"
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    scale_calibrated_mm: Optional[bool] = None
    single_locus_only: bool = False
    custom_thresholds: Dict[str, Any] = Field(default_factory=dict)


class FigurePlanRequest(BaseModel):
    manifest: Optional[Dict[str, Any]] = None
    target_genus: str = "Packera"
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    enabled_slots: Optional[List[str]] = None
    journal_preset: str = "monograph_full_page"
    palette_id: str = "okabe_ito"
    taxon_color_overrides: Dict[str, str] = Field(default_factory=dict)
    taxa: List[str] = Field(default_factory=list)
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    figure_number: int = 1


class RenderAdaptivePlateRequest(BaseModel):
    manifest: Dict[str, Any]
    figure_plan: Dict[str, Any]
    format: str = "png"
    output_dir: str = ""
    filename_stem: str = "Figure_Adaptive_Synthesis"
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    entities: List[Dict[str, Any]] = Field(default_factory=list)
    diagnostic_characters: List[Dict[str, Any]] = Field(default_factory=list)
    figure_number: int = 1


class ExportPlotDataRequest(BaseModel):
    output_dir: str = ""
    filename: str = "plantmatics_plot_data_bundle.zip"
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    entities: List[Dict[str, Any]] = Field(default_factory=list)
    diagnostic_characters: List[Dict[str, Any]] = Field(default_factory=list)
    manifest: Optional[Dict[str, Any]] = None
    figure_plan: Optional[Dict[str, Any]] = None
    caption_bundle: Optional[Dict[str, Any]] = None


def _session_summary(app_state: Any, attr: str) -> Dict[str, Any]:
    raw = getattr(app_state, attr, None)
    if not isinstance(raw, dict):
        return {}
    plan = raw.get("plan") if isinstance(raw.get("plan"), dict) else {}
    out = dict(plan)
    if "selected_analyses" in plan:
        out["executed_analyses"] = list(plan["selected_analyses"])
    if isinstance(raw.get("profile"), dict):
        prof = raw["profile"]
        for k in ("scale_calibrated_mm", "n_calibrated_mm"):
            if k in prof:
                out[k] = prof[k]
    return out


@router.get("/api/v2/synthesis/manifest")
def api_get_synthesis_manifest(
    request: Request,
    target_genus: str = "Packera",
    bauplan_id: str = "auto",
    evolutionary_mode: str = "auto",
    scenario_id: str = "active_session",
) -> Dict[str, Any]:
    """Return the live Step 07 Evidence Manifest plus evolutionary mode, preset, and palette catalogs."""
    sc = SCENARIO_PRESETS.get(scenario_id) or SCENARIO_PRESETS["active_session"]
    if scenario_id != "active_session":
        eff_gen, eff_bp, eff_evo = sc["target_genus"] or target_genus, sc["bauplan_id"], sc["evolutionary_mode"]
        m_sum, e_sum, g_sum = sc.get("morph_summary") or {}, sc.get("eco_summary") or {}, sc.get("geno_summary") or {}
        coords = sc.get("coords") or []
        lons, lats, has_cyto = [c[0] for c in coords], [c[1] for c in coords], bool(sc.get("has_cytology", False))
    else:
        eff_gen, eff_bp, eff_evo = target_genus, bauplan_id, evolutionary_mode
        m_sum = _session_summary(request.app.state, "morph_session") or {"executed_analyses": ["supervised_oof_cda_osr", "diagnostic_character_ranking"]}
        e_sum = _session_summary(request.app.state, "ecology_session") or {"executed_analyses": ["spatial_rf_niche_cv", "allochrony_circular_phenology"]}
        g_sum = _session_summary(request.app.state, "genomics_session") or {}
        lons, lats, has_cyto = [-82.5, -79.1], [35.4, 37.8], False

    manifest = build_step07_evidence_manifest(
        target_genus=eff_gen, bauplan_id=eff_bp, evolutionary_mode=eff_evo,
        morph_summary=m_sum, eco_summary=e_sum, geno_summary=g_sum,
        harvester_summary=getattr(request.app.state, "harvester_session", None),
        lons=lons, lats=lats, has_cytology=has_cyto,
    )
    return {
        "manifest": manifest,
        "evolutionary_modes": list(EVOLUTIONARY_MODES_SPEC.values()),
        "journal_presets": list(JOURNAL_SIZE_PRESETS.values()),
        "base_palettes": list(BASE_PALETTES.values()),
        "scenarios": [{"scenario_id": k, "label": v["label"], "description": v["description"]} for k, v in SCENARIO_PRESETS.items()],
    }


@router.post("/api/v2/synthesis/evaluate")
def api_evaluate_synthesis(body: SynthesisEvaluateRequest, request: Request) -> Dict[str, Any]:
    """Evaluate adaptive polymorphic synthesis, putative novel entities, and figure plan for any taxon/mode."""
    sc = SCENARIO_PRESETS.get(body.scenario_id) or SCENARIO_PRESETS["active_session"]
    use_sc = body.scenario_id != "active_session"
    eff_gen = (sc.get("target_genus") if use_sc else body.target_genus) or body.target_genus or "Packera"
    eff_bp = sc["bauplan_id"] if use_sc and body.bauplan_id == "auto" else body.bauplan_id
    eff_evo = sc["evolutionary_mode"] if use_sc and body.evolutionary_mode == "auto" else body.evolutionary_mode

    if use_sc:
        m_sum, e_sum, g_sum = dict(sc.get("morph_summary") or {}), dict(sc.get("eco_summary") or {}), dict(sc.get("geno_summary") or {})
        coords = sc.get("coords") or []
        lons, lats = [c[0] for c in coords], [c[1] for c in coords]
        taxa, has_cyto = list(sc.get("taxa") or []), bool(sc.get("has_cytology", False))
    else:
        m_sum = _session_summary(request.app.state, "morph_session") or {"executed_analyses": ["supervised_oof_cda_osr", "diagnostic_character_ranking"]}
        e_sum = _session_summary(request.app.state, "ecology_session") or {"executed_analyses": ["spatial_rf_niche_cv", "allochrony_circular_phenology"]}
        g_sum = _session_summary(request.app.state, "genomics_session") or {}
        if body.single_locus_only:
            g_sum["executed_analyses"] = ["single_locus_asap_abgd_ptp"]
        lons = [v.get("decimalLongitude") for v in body.vouchers if v.get("decimalLongitude") is not None]
        lats = [v.get("decimalLatitude") for v in body.vouchers if v.get("decimalLatitude") is not None]
        taxa = sorted({str(v.get("species_standardized") or "").strip() for v in body.vouchers if str(v.get("species_standardized") or "").strip()})
        has_cyto = False

    manifest = build_step07_evidence_manifest(
        target_genus=eff_gen, bauplan_id=eff_bp, evolutionary_mode=eff_evo,
        morph_summary=m_sum, eco_summary=e_sum, geno_summary=g_sum,
        harvester_summary=getattr(request.app.state, "harvester_session", None),
        lons=lons, lats=lats, has_cytology=has_cyto, scale_calibrated_mm=body.scale_calibrated_mm,
    )
    entities = evaluate_entities_from_manifest(manifest, body.vouchers, scenario_id=body.scenario_id)
    diag_chars = default_diagnostic_characters(manifest["bauplan_id"])
    fig_plan = plan_adaptive_figure_slots(manifest, taxa=taxa or [f"{eff_gen} sp."])
    caption_bundle = synthesize_adaptive_figure_caption_and_methods(
        manifest, fig_plan, n_vouchers=len(body.vouchers), n_taxa=len(taxa),
    )
    out = {
        "manifest": manifest, "entities": entities, "diagnostic_characters": diag_chars,
        "figure_plan": fig_plan, "caption_bundle": caption_bundle,
    }
    request.app.state.synthesis_session = out
    return out


@router.post("/api/v2/figures/plan")
def api_plan_adaptive_figures(body: FigurePlanRequest, request: Request) -> Dict[str, Any]:
    """Compute active panel layout, custom per-taxon hex colors, and synchronized caption/methods text."""
    manifest = body.manifest
    if not manifest:
        lons = [v.get("decimalLongitude") for v in body.vouchers if v.get("decimalLongitude") is not None]
        lats = [v.get("decimalLatitude") for v in body.vouchers if v.get("decimalLatitude") is not None]
        manifest = build_step07_evidence_manifest(
            target_genus=body.target_genus, bauplan_id=body.bauplan_id, evolutionary_mode=body.evolutionary_mode,
            morph_summary=_session_summary(request.app.state, "morph_session") or {"executed_analyses": ["supervised_oof_cda_osr", "diagnostic_character_ranking"]},
            eco_summary=_session_summary(request.app.state, "ecology_session") or {"executed_analyses": ["spatial_rf_niche_cv"]},
            geno_summary=_session_summary(request.app.state, "genomics_session") or {},
            lons=lons, lats=lats,
        )
    taxa = body.taxa or sorted({str(v.get("species_standardized") or "").strip() for v in body.vouchers if str(v.get("species_standardized") or "").strip()})
    fig_plan = plan_adaptive_figure_slots(
        manifest, enabled_slots=body.enabled_slots, journal_preset=body.journal_preset,
        palette_id=body.palette_id, taxon_color_overrides=body.taxon_color_overrides, taxa=taxa,
    )
    cap = synthesize_adaptive_figure_caption_and_methods(
        manifest, fig_plan, figure_number=body.figure_number, n_vouchers=len(body.vouchers), n_taxa=len(taxa),
    )
    res = {"manifest": manifest, "figure_plan": fig_plan, "caption_bundle": cap}
    request.app.state.figure_plan_session = res
    return res


@router.post("/api/v2/figures/render-adaptive")
def api_render_adaptive_plate(body: RenderAdaptivePlateRequest, request: Request) -> Dict[str, Any]:
    """Export an adaptive synthesis plate on demand as 300-DPI PNG, SVG, or 300-DPI LZW TIFF (zero PDF)."""
    fmt = body.format.strip().lower()
    if fmt == "pdf":
        raise HTTPException(status_code=422, detail="PDF figure exports are disabled by policy; use 300-DPI PNG, SVG, or 300-DPI TIFF.")
    if fmt not in {"png", "svg", "tiff"}:
        raise HTTPException(status_code=422, detail=f"Unsupported export format '{body.format}'. Use png, svg, or tiff.")

    ws = Path(request.app.state.workspace_root)
    out_dir = Path(body.output_dir).expanduser() if body.output_dir.strip() else (ws / "data" / ".gui_exports" / "adaptive_plates")
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = "".join(ch if (ch.isalnum() or ch in {"_", "-"}) else "_" for ch in (body.filename_stem or "Figure_Adaptive_Synthesis")).strip("_") or "Figure_Adaptive_Synthesis"
    out_file = out_dir / f"{stem}.{fmt}"
    write_evidence_manifest_atomic(body.manifest, out_dir / "step07_evidence_manifest.json")

    rendered_via = "python_fast_renderer"
    r_router = ws / "plantmatics" / "figures" / "synth_plates" / "step07_adaptive_plate_router.R"
    if r_router.is_file() and os.environ.get("PLANTMATICS_FAST_GUI_RENDER", "0") != "1" and len(body.vouchers) >= 3:
        spec_payload = {
            "ref_rows": body.vouchers, "entity_rows": body.entities, "key_chars_rows": body.diagnostic_characters,
            "manifest": body.manifest, "figure_plan": body.figure_plan, "format": fmt, "out_path": str(out_file),
        }
        try:
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
                json.dump(spec_payload, tf)
                spec_p = Path(tf.name)
            proc = subprocess.run(["Rscript", str(r_router), "--spec-json", str(spec_p)], cwd=str(ws), capture_output=True, text=True, timeout=35, check=False)
            spec_p.unlink(missing_ok=True)
            if proc.returncode == 0 and out_file.is_file() and out_file.stat().st_size > 100:
                rendered_via = "r_ggplot2_patchwork_300dpi"
        except Exception:
            pass

    if not (out_file.is_file() and out_file.stat().st_size > 100):
        render_fallback_svg_or_raster(out_file=out_file, fmt=fmt, manifest=body.manifest, figure_plan=body.figure_plan)

    cap = synthesize_adaptive_figure_caption_and_methods(body.manifest, body.figure_plan, figure_number=body.figure_number, n_vouchers=len(body.vouchers))
    jp = body.figure_plan.get("journal_preset") or JOURNAL_SIZE_PRESETS["monograph_full_page"]
    return {
        "format": fmt, "dpi": int(jp.get("dpi", 300)), "width_in": float(jp.get("width_in", 12.0)),
        "height_in": float(jp.get("height_in", 8.5)), "output_path": str(out_file.resolve()),
        "size_bytes": int(out_file.stat().st_size), "rendered_via": rendered_via,
        "zero_pdf_enforced": True, "caption_bundle": cap,
    }


@router.post("/api/v2/figures/export-data")
def api_export_tidy_plot_data(body: ExportPlotDataRequest, request: Request) -> Dict[str, Any]:
    """Export tidy CSV + JSON plot-data archive (.zip) for custom plotting in R, Python, or Illustrator."""
    ws = Path(request.app.state.workspace_root)
    out_dir = Path(body.output_dir).expanduser() if body.output_dir.strip() else (ws / "data" / ".gui_exports" / "plot_data")
    out_dir.mkdir(parents=True, exist_ok=True)
    fname = body.filename.strip() or "plantmatics_plot_data_bundle.zip"
    if not fname.endswith(".zip"):
        fname += ".zip"
    fig_plan = body.figure_plan or {}
    cap = body.caption_bundle or (synthesize_adaptive_figure_caption_and_methods(body.manifest, fig_plan, n_vouchers=len(body.vouchers)) if body.manifest else {})
    diag = body.diagnostic_characters or default_diagnostic_characters(str((body.manifest or {}).get("bauplan_id") or "herb_rosette_cauline"))
    return export_tidy_plot_data_bundle(
        output_zip_path=out_dir / fname, manifest=body.manifest or {}, vouchers=body.vouchers,
        entities=body.entities, diagnostic_characters=diag, figure_plan=fig_plan, caption_bundle=cap,
    )
