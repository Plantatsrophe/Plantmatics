"""FastAPI routes for strictly empirical Step 07 Synthesis, Custom Plate Styling & Tidy Plot-Data Export."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from plantmatics.gui_backend.synthesis_plates_helpers import (
    active_study_paths,
    coords_from_vouchers_or_db,
    render_r_adaptive_plate,
    session_summary,
)
from plantmatics.synthesis.adaptive.caption_synthesizer import (
    export_tidy_plot_data_bundle,
    synthesize_adaptive_figure_caption_and_methods,
)
from plantmatics.synthesis.adaptive.evidence_manifest import build_step07_evidence_manifest
from plantmatics.synthesis.adaptive.synthesis_registry import (
    BASE_PALETTES,
    EVOLUTIONARY_MODES_SPEC,
    JOURNAL_SIZE_PRESETS,
    plan_adaptive_figure_slots,
)
from plantmatics.synthesis.adaptive.synthesis_service import (
    compute_empirical_diagnostic_characters,
    evaluate_entities_from_manifest,
    load_study_synthesis_artifacts,
)

router = APIRouter(tags=["synthesis_figures"])


class SynthesisEvaluateRequest(BaseModel):
    target_genus: str = ""
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    scale_calibrated_mm: Optional[bool] = None
    custom_thresholds: Dict[str, Any] = Field(default_factory=dict)


class FigurePlanRequest(BaseModel):
    manifest: Optional[Dict[str, Any]] = None
    target_genus: str = ""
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


@router.get("/api/v2/synthesis/manifest")
def api_get_synthesis_manifest(
    request: Request,
    target_genus: str = "",
    bauplan_id: str = "auto",
    evolutionary_mode: str = "auto",
) -> Dict[str, Any]:
    """Return the empirical Step 07 Evidence Manifest for the active study (zero synthetic presets)."""
    st_dir, db_p, st_dict = active_study_paths(request)
    artifacts = load_study_synthesis_artifacts(st_dir)
    eff_gen = target_genus.strip() or str(st_dict.get("target_genus") or "")
    eff_bp = bauplan_id if bauplan_id != "auto" else str(st_dict.get("bauplan_id") or "auto")

    if isinstance(artifacts["manifest_on_disk"], dict):
        manifest = dict(artifacts["manifest_on_disk"])
    else:
        g_sum = session_summary(request.app.state, "genomics_session")
        lons, lats, cal_mm = coords_from_vouchers_or_db([], db_p)
        manifest = build_step07_evidence_manifest(
            target_genus=eff_gen or "Study",
            bauplan_id=eff_bp,
            evolutionary_mode=evolutionary_mode,
            morph_summary=session_summary(request.app.state, "morph_session"),
            eco_summary=session_summary(request.app.state, "ecology_session"),
            geno_summary=g_sum,
            harvester_summary=getattr(request.app.state, "harvester_session", None),
            lons=lons,
            lats=lats,
            has_cytology=bool(g_sum.get("has_cytology", False)),
            scale_calibrated_mm=cal_mm,
        )
    return {
        "available": bool(artifacts["has_step07_outputs"]),
        "manifest": manifest,
        "study_plates": artifacts["plate_files"],
        "evolutionary_modes": list(EVOLUTIONARY_MODES_SPEC.values()),
        "journal_presets": list(JOURNAL_SIZE_PRESETS.values()),
        "base_palettes": list(BASE_PALETTES.values()),
    }


@router.post("/api/v2/synthesis/evaluate")
def api_evaluate_synthesis(body: SynthesisEvaluateRequest, request: Request) -> Dict[str, Any]:
    """Evaluate strictly empirical synthesis entities, ANOVA diagnostic characters, and plate plan."""
    st_dir, db_p, st_dict = active_study_paths(request)
    artifacts = load_study_synthesis_artifacts(st_dir)
    eff_gen = body.target_genus.strip() or str(st_dict.get("target_genus") or "") or "Study"
    eff_bp = body.bauplan_id if body.bauplan_id != "auto" else str(st_dict.get("bauplan_id") or "auto")

    g_sum = session_summary(request.app.state, "genomics_session")
    lons, lats, db_cal_mm = coords_from_vouchers_or_db(body.vouchers, db_p)
    scale_cal = body.scale_calibrated_mm if body.scale_calibrated_mm is not None else db_cal_mm
    taxa = sorted({str(v.get("species_standardized") or "").strip() for v in body.vouchers if str(v.get("species_standardized") or "").strip()})

    if isinstance(artifacts["manifest_on_disk"], dict) and body.evolutionary_mode == "auto":
        manifest = dict(artifacts["manifest_on_disk"])
    else:
        manifest = build_step07_evidence_manifest(
            target_genus=eff_gen,
            bauplan_id=eff_bp,
            evolutionary_mode=body.evolutionary_mode,
            morph_summary=session_summary(request.app.state, "morph_session"),
            eco_summary=session_summary(request.app.state, "ecology_session"),
            geno_summary=g_sum,
            harvester_summary=getattr(request.app.state, "harvester_session", None),
            lons=lons,
            lats=lats,
            has_cytology=bool(g_sum.get("has_cytology", False)),
            scale_calibrated_mm=scale_cal,
        )

    entities = evaluate_entities_from_manifest(manifest, body.vouchers, study_dir=st_dir)
    diag_chars = compute_empirical_diagnostic_characters(body.vouchers, db_path=db_p)
    fig_plan = plan_adaptive_figure_slots(manifest, taxa=taxa or [f"{eff_gen} sp."])
    caption_bundle = synthesize_adaptive_figure_caption_and_methods(manifest, fig_plan, n_vouchers=len(body.vouchers), n_taxa=len(taxa))
    has_evidence = bool(artifacts["has_step07_outputs"] or entities or diag_chars)
    out = {
        "available": has_evidence,
        "reason": "" if has_evidence else "Run the Live Analysis Pipeline (Steps 02-07) to compute empirical characters, lineages, and 300-DPI plates.",
        "manifest": manifest,
        "entities": entities,
        "diagnostic_characters": diag_chars,
        "figure_plan": fig_plan,
        "caption_bundle": caption_bundle,
        "study_plates": artifacts["plate_files"],
    }
    request.app.state.synthesis_session = out
    return out


@router.get("/api/v2/figures/study-plates")
def api_list_study_plates(request: Request) -> Dict[str, Any]:
    """List real R-rendered 300-DPI plates produced inside the active study."""
    st_dir, _, st_dict = active_study_paths(request)
    artifacts = load_study_synthesis_artifacts(st_dir)
    return {"study_id": st_dict.get("study_id"), "available": len(artifacts["plate_files"]) > 0, "plates": artifacts["plate_files"]}


@router.get("/api/v2/figures/study-plate-file/{plate_path:path}")
def api_serve_study_plate_file(plate_path: str, request: Request) -> FileResponse:
    """Stream a real rendered plate image from inside the active study directory."""
    st_dir, _, _ = active_study_paths(request)
    if not st_dir or not st_dir.is_dir():
        raise HTTPException(status_code=404, detail="No active study directory.")
    target = (st_dir / plate_path).resolve()
    try:
        target.relative_to(st_dir.resolve())
    except ValueError as exc:
        raise HTTPException(status_code=403, detail="Path outside active study directory.") from exc
    if not target.is_file() or target.suffix.lower() not in {".png", ".svg", ".tif", ".tiff"}:
        raise HTTPException(status_code=404, detail="Study plate file not found.")
    media = {".png": "image/png", ".svg": "image/svg+xml", ".tif": "image/tiff", ".tiff": "image/tiff"}[target.suffix.lower()]
    return FileResponse(path=str(target), media_type=media, filename=target.name)


@router.post("/api/v2/figures/plan")
def api_plan_adaptive_figures(body: FigurePlanRequest, request: Request) -> Dict[str, Any]:
    """Compute active panel layout, custom per-taxon hex colors, and synchronized caption/methods text."""
    _, db_p, st_dict = active_study_paths(request)
    manifest = body.manifest
    if not manifest:
        lons, lats, cal_mm = coords_from_vouchers_or_db(body.vouchers, db_p)
        manifest = build_step07_evidence_manifest(
            target_genus=body.target_genus or str(st_dict.get("target_genus") or "Study"),
            bauplan_id=body.bauplan_id,
            evolutionary_mode=body.evolutionary_mode,
            morph_summary=session_summary(request.app.state, "morph_session"),
            eco_summary=session_summary(request.app.state, "ecology_session"),
            geno_summary=session_summary(request.app.state, "genomics_session"),
            lons=lons,
            lats=lats,
            scale_calibrated_mm=cal_mm,
        )
    taxa = body.taxa or sorted({str(v.get("species_standardized") or "").strip() for v in body.vouchers if str(v.get("species_standardized") or "").strip()})
    res = {"manifest": manifest, "figure_plan": plan_adaptive_figure_slots(manifest, enabled_slots=body.enabled_slots, journal_preset=body.journal_preset, palette_id=body.palette_id, taxon_color_overrides=body.taxon_color_overrides, taxa=taxa)}
    res["caption_bundle"] = synthesize_adaptive_figure_caption_and_methods(manifest, res["figure_plan"], figure_number=body.figure_number, n_vouchers=len(body.vouchers), n_taxa=len(taxa))
    request.app.state.figure_plan_session = res
    return res


@router.post("/api/v2/figures/render-adaptive")
def api_render_adaptive_plate(body: RenderAdaptivePlateRequest, request: Request) -> Dict[str, Any]:
    """Render an authentic ggplot2/patchwork 300-DPI PNG, SVG, or LZW TIFF plate (zero placeholder fallback, zero PDF)."""
    fmt = body.format.strip().lower()
    if fmt == "pdf":
        raise HTTPException(status_code=422, detail="PDF figure exports are disabled by policy; use 300-DPI PNG, SVG, or 300-DPI TIFF.")
    if fmt not in {"png", "svg", "tiff"}:
        raise HTTPException(status_code=422, detail=f"Unsupported export format '{body.format}'. Use png, svg, or tiff.")
    if len(body.vouchers) < 3:
        raise HTTPException(status_code=422, detail="Adaptive synthesis plate rendering requires at least 3 measured vouchers from a completed pipeline run.")
    st_dir, _, _ = active_study_paths(request)
    return render_r_adaptive_plate(
        ws=Path(request.app.state.workspace_root),
        study_dir=st_dir,
        manifest=body.manifest,
        figure_plan=body.figure_plan,
        fmt=fmt,
        output_dir=body.output_dir,
        filename_stem=body.filename_stem,
        vouchers=body.vouchers,
        entities=body.entities,
        diagnostic_characters=body.diagnostic_characters,
        figure_number=body.figure_number,
    )


@router.post("/api/v2/figures/export-data")
def api_export_tidy_plot_data(body: ExportPlotDataRequest, request: Request) -> Dict[str, Any]:
    """Export tidy CSV + JSON plot-data archive (.zip) for custom plotting in R, Python, or Illustrator."""
    ws = Path(request.app.state.workspace_root)
    st_dir, db_p, _ = active_study_paths(request)
    default_out = (st_dir / "exports" / "plot_data") if st_dir else (ws / "data" / ".gui_exports" / "plot_data")
    out_dir = Path(body.output_dir).expanduser() if body.output_dir.strip() else default_out
    out_dir.mkdir(parents=True, exist_ok=True)
    fname = body.filename.strip() or "plantmatics_plot_data_bundle.zip"
    if not fname.endswith(".zip"):
        fname += ".zip"
    fig_plan = body.figure_plan or {}
    cap = body.caption_bundle or (synthesize_adaptive_figure_caption_and_methods(body.manifest, fig_plan, n_vouchers=len(body.vouchers)) if body.manifest else {})
    diag = body.diagnostic_characters or compute_empirical_diagnostic_characters(body.vouchers, db_path=db_p)
    return export_tidy_plot_data_bundle(output_zip_path=out_dir / fname, manifest=body.manifest or {}, vouchers=body.vouchers, entities=body.entities, diagnostic_characters=diag, figure_plan=fig_plan, caption_bundle=cap)
