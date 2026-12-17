"""FastAPI endpoints for Universal Ecological Intake, Coordinate Hygiene, & 20-Analysis Picker (`Plantmatics`)."""

from __future__ import annotations

import base64
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Tuple
import uuid

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.ecology.analysis.eco_analysis_dispatcher import (
    compile_ecology_analysis_plan,
    write_ecology_plan,
)
from plantmatics.ecology.analysis.eco_analysis_registry import (
    ECOLOGICAL_ANALYSIS_CATALOG,
    ECOLOGICAL_ANALYSIS_GROUPS,
    ECOLOGICAL_ANALYSIS_PRESETS,
)
from plantmatics.ecology.intake.canonical_eco_bundle import (
    CLIMATE_SCENARIO_PRESETS,
    GLOBAL_ECO_LAYER_DOMAINS,
    inspect_ecological_inputs,
)

router = APIRouter(prefix="/api/v2/ecology", tags=["ecology"])
_SAFE_FN = re.compile(r"[^A-Za-z0-9._-]+")


class UploadedEcologicalFile(BaseModel):
    filename: str
    content_text: Optional[str] = None
    content_base64: Optional[str] = None


class EcologyInspectRequest(BaseModel):
    paths: List[str] = Field(default_factory=list)
    upload_files: List[UploadedEcologicalFile] = Field(default_factory=list)
    target_genus: str = ""
    bauplan_id: str = "auto"
    enabled_global_domains: Optional[List[str]] = None
    enabled_scenarios: List[str] = Field(default_factory=list)
    root_depth_override: str = "auto"
    preset_id: str = "auto_recommended"


class EcologyHygieneRequest(BaseModel):
    max_uncertainty_m: float = 5000.0
    spatial_thin_km: float = 5.0
    accessible_m_method: str = "buffered_hull"
    accessible_m_buffer_km: float = 150.0
    max_abs_r: float = 0.70
    max_vif: float = 5.0
    auto_quarantine: bool = True
    root_depth_override: str = "auto"
    enabled_global_domains: Optional[List[str]] = None
    enabled_scenarios: Optional[List[str]] = None
    point_overrides: Optional[Dict[str, str]] = None
    layer_var_type_overrides: Optional[Dict[str, str]] = None
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None


class EcologyPlanRequest(BaseModel):
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None
    param_overrides: Dict[str, Dict[str, Any]] = Field(default_factory=dict)
    strict_reject_inapplicable: bool = False


class EcologyDemoRequest(BaseModel):
    target_genus: str = "Packera"


def _inbox_root(request: Request) -> Path:
    ws = Path(request.app.state.workspace_root)
    out = ws / "data" / ".ecology_inbox"
    out.mkdir(parents=True, exist_ok=True)
    return out


def _stage_uploads(request: Request, uploads: List[UploadedEcologicalFile]) -> List[str]:
    if not uploads:
        return []
    sess_dir = _inbox_root(request) / f"upload_{uuid.uuid4().hex[:10]}"
    sess_dir.mkdir(parents=True, exist_ok=True)
    staged: List[str] = []
    for item in uploads:
        safe = _SAFE_FN.sub("_", Path(item.filename).name).strip("._") or "eco_input.csv"
        dst = sess_dir / safe
        if item.content_base64:
            dst.write_bytes(base64.b64decode(item.content_base64))
        elif item.content_text is not None:
            atomic_write_text(dst, item.content_text)
        else:
            continue
        staged.append(str(dst))
    return staged


def _convex_hull_area_km2(pts: List[Tuple[float, float]]) -> float:
    u = sorted(set(pts))
    if len(u) < 3:
        return 0.0

    def _cross(o: Tuple[float, float], a: Tuple[float, float], b: Tuple[float, float]) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower: List[Tuple[float, float]] = []
    for p in u:
        while len(lower) >= 2 and _cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper: List[Tuple[float, float]] = []
    for p in reversed(u):
        while len(upper) >= 2 and _cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    if len(hull) < 3:
        return 0.0
    area = 0.0
    for i in range(len(hull)):
        x1, y1 = hull[i]
        x2, y2 = hull[(i + 1) % len(hull)]
        area += x1 * y2 - x2 * y1
    return round(abs(area) * 0.5 / 1e6, 2)


def _compute_iucn_preview(occurrences: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    by_tx: Dict[str, List[Tuple[float, float]]] = {}
    for rec in occurrences:
        if rec.get("quarantined"):
            continue
        la, lo = rec.get("decimalLatitude"), rec.get("decimalLongitude")
        if la is None or lo is None:
            continue
        tx = str(rec.get("species_standardized") or "Target Taxon").strip() or "Target Taxon"
        by_tx.setdefault(tx, []).append((float(la), float(lo)))

    out: List[Dict[str, Any]] = []
    r_earth = 6371007.2
    for tx in sorted(by_tx):
        coords = by_tx[tx]
        phi0 = math.radians(sum(c[0] for c in coords) / len(coords))
        cos_p0 = max(0.25, math.cos(phi0))
        xy = [(r_earth * math.radians(lo) * cos_p0, r_earth * math.sin(math.radians(la)) / cos_p0) for la, lo in coords]
        uniq_cells = {(math.floor(x / 2000.0), math.floor(y / 2000.0)) for x, y in xy}
        aoo = float(len(uniq_cells) * 4.0)
        eoo = _convex_hull_area_km2(xy) if len(xy) >= 3 else None
        if (eoo is not None and 0 < eoo < 100.0) or aoo < 10.0:
            cat = "CR"
        elif (eoo is not None and 0 < eoo < 5000.0) or aoo < 500.0:
            cat = "EN"
        elif (eoo is not None and 0 < eoo < 20000.0) or aoo < 2000.0:
            cat = "VU"
        elif (eoo is not None and 0 < eoo < 30000.0) or aoo < 3000.0:
            cat = "NT"
        else:
            cat = "LC"
        out.append({
            "taxon": tx,
            "n_clean": len(coords),
            "eoo_km2": eoo,
            "aoo_km2": aoo,
            "preliminary_category": cat,
            "recommend_redaction": cat in ("CR", "EN", "VU"),
        })
    return out


@router.get("/analyses")
def api_ecology_analyses(request: Request) -> Dict[str, Any]:
    """Return full 20-analysis catalog, 6 presets, global domains, CMIP6/LGM scenarios, and active session."""
    sess = getattr(request.app.state, "ecology_session", None)
    return {
        "groups": list(ECOLOGICAL_ANALYSIS_GROUPS),
        "catalog": [s.to_dict() for s in ECOLOGICAL_ANALYSIS_CATALOG],
        "presets": list(ECOLOGICAL_ANALYSIS_PRESETS),
        "global_domains": list(GLOBAL_ECO_LAYER_DOMAINS),
        "scenario_presets": list(CLIMATE_SCENARIO_PRESETS),
        "active_session": sess,
    }


@router.post("/inspect")
def api_ecology_inspect(req: EcologyInspectRequest, request: Request) -> Dict[str, Any]:
    """Sniff, parse, and audit arbitrary spatial rasters, vectors, occurrences, and field/lab tables."""
    staged = _stage_uploads(request, req.upload_files)
    all_paths = [p for p in req.paths if str(p).strip()] + staged
    insp = inspect_ecological_inputs(
        all_paths,
        target_genus=req.target_genus,
        bauplan_id=req.bauplan_id,
        db_path=Path(request.app.state.db_path),
        enabled_global_domains=req.enabled_global_domains,
        enabled_scenarios=req.enabled_scenarios,
        root_depth_override=req.root_depth_override,
    )
    plan = compile_ecology_analysis_plan(insp["profile"], preset_id=req.preset_id)
    plan_path = write_ecology_plan(plan, _inbox_root(request) / "active_ecology_plan.json")
    sess = {
        "paths": all_paths,
        "target_genus": req.target_genus,
        "bauplan_id": req.bauplan_id,
        "point_overrides": {},
        "layer_var_type_overrides": {},
        "profile": insp["profile"],
        "occurrences": insp["occurrences"],
        "iucn_preview": _compute_iucn_preview(insp["occurrences"]),
        "plan": plan,
        "plan_path": str(plan_path),
    }
    request.app.state.ecology_session = sess
    return sess


@router.post("/sync-active-study")
def api_ecology_sync_active_study(req: EcologyDemoRequest, request: Request) -> Dict[str, Any]:
    """Inspect real staged environmental GeoTIFFs and georeferenced occurrences from the active study."""
    from plantmatics.gui_backend.sandbox_study_launcher import discover_study_modality_files

    act = getattr(request.app.state, "active_study", None)
    if not isinstance(act, dict) or not act.get("study_dir"):
        raise HTTPException(
            status_code=422,
            detail="No active study selected. Launch a Sandbox Tutorial or open a Live Study first.",
        )
    paths = discover_study_modality_files(Path(str(act["study_dir"]))).get("ecology", [])
    if not paths:
        raise HTTPException(
            status_code=422,
            detail="No environmental GeoTIFF layers or occurrence tables exist in this study yet. Upload real GeoTIFF/CSV files or harvest occurrences first.",
        )
    return api_ecology_inspect(
        EcologyInspectRequest(
            paths=paths,
            target_genus=req.target_genus or str(act.get("target_genus") or ""),
            bauplan_id=str(act.get("bauplan_id") or "auto"),
            preset_id="auto_recommended",
        ),
        request,
    )


@router.post("/hygiene")
def api_ecology_hygiene(req: EcologyHygieneRequest, request: Request) -> Dict[str, Any]:
    """Update coordinate quarantine, spatial thinning, Accessible Area M, global/scenario layers, or per-point overrides."""
    sess = getattr(request.app.state, "ecology_session", None)
    if not sess:
        raise HTTPException(status_code=400, detail="Inspect ecological inputs first before adjusting hygiene settings.")
    pt_ov = req.point_overrides if req.point_overrides is not None else sess.get("point_overrides", {})
    vt_ov = req.layer_var_type_overrides if req.layer_var_type_overrides is not None else sess.get("layer_var_type_overrides", {})
    domains = req.enabled_global_domains if req.enabled_global_domains is not None else sess["profile"].get("enabled_global_domains")
    scenarios = req.enabled_scenarios if req.enabled_scenarios is not None else sess["profile"].get("enabled_scenarios", [])

    insp = inspect_ecological_inputs(
        sess.get("paths") or [],
        target_genus=sess.get("target_genus", ""),
        bauplan_id=sess.get("bauplan_id", "auto"),
        db_path=Path(request.app.state.db_path),
        enabled_global_domains=domains,
        enabled_scenarios=scenarios,
        root_depth_override=req.root_depth_override,
        max_uncertainty_m=req.max_uncertainty_m,
        spatial_thin_km=req.spatial_thin_km,
        accessible_m_method=req.accessible_m_method,
        accessible_m_buffer_km=req.accessible_m_buffer_km,
        max_abs_r=req.max_abs_r,
        max_vif=req.max_vif,
        auto_quarantine=req.auto_quarantine,
        point_overrides=pt_ov,
        layer_var_type_overrides=vt_ov,
    )
    plan = compile_ecology_analysis_plan(
        insp["profile"],
        selected_analyses=req.selected_analyses,
        preset_id=(req.preset_id or sess.get("plan", {}).get("preset_id") or "auto_recommended"),
    )
    plan_path = write_ecology_plan(plan, _inbox_root(request) / "active_ecology_plan.json")
    sess.update({
        "point_overrides": dict(pt_ov),
        "layer_var_type_overrides": dict(vt_ov),
        "profile": insp["profile"],
        "occurrences": insp["occurrences"],
        "iucn_preview": _compute_iucn_preview(insp["occurrences"]),
        "plan": plan,
        "plan_path": str(plan_path),
    })
    request.app.state.ecology_session = sess
    return sess


@router.post("/plan")
def api_ecology_plan(req: EcologyPlanRequest, request: Request) -> Dict[str, Any]:
    """Validate and save user-selected ecological analyses and parameter overrides for Step 05."""
    sess = getattr(request.app.state, "ecology_session", None)
    if not sess or not sess.get("profile"):
        raise HTTPException(status_code=400, detail="Inspect ecological inputs first before saving an analysis plan.")
    try:
        plan = compile_ecology_analysis_plan(
            sess["profile"],
            selected_analyses=req.selected_analyses,
            preset_id=req.preset_id,
            param_overrides=req.param_overrides,
            strict_reject_inapplicable=req.strict_reject_inapplicable,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    plan_path = write_ecology_plan(plan, _inbox_root(request) / "active_ecology_plan.json")
    sess["plan"] = plan
    sess["plan_path"] = str(plan_path)
    request.app.state.ecology_session = sess
    return {"plan": plan, "plan_path": str(plan_path), "profile": sess["profile"]}
