"""FastAPI endpoints for Universal Ecological Intake, Coordinate Hygiene, & 20-Analysis Picker (`Plantmatics 2.0`)."""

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


def _build_demo_multisource_files(target_genus: str) -> List[UploadedEcologicalFile]:
    g = re.sub(r"[^A-Za-z]", "", target_genus or "Packera") or "Packera"
    occ_lines = ["catalogNumber,species_standardized,decimalLatitude,decimalLongitude,coordinateUncertaintyInMeters,eventDate,typeStatus"]
    alpha_pts = [
        (35.98, -79.15, "2024-04-12", "Holotype"), (35.84, -79.28, "2024-04-18", ""),
        (35.72, -79.42, "2024-04-21", ""), (35.61, -79.68, "2024-04-15", ""),
        (35.48, -79.95, "2024-04-25", ""), (35.35, -80.12, "2024-04-19", ""),
        (35.22, -80.34, "2024-04-27", ""), (35.11, -80.51, "2024-04-14", ""),
        (34.98, -80.62, "2024-04-22", ""), (34.85, -80.74, "2024-04-16", ""),
        (34.71, -80.89, "2024-04-29", ""), (34.62, -81.05, "2024-04-20", ""),
    ]
    beta_pts = [
        (36.32, -81.65, "2024-08-08", ""), (36.21, -81.82, "2024-08-14", ""),
        (36.08, -82.01, "2024-08-19", ""), (35.96, -82.18, "2024-08-11", ""),
        (35.82, -82.36, "2024-08-22", ""), (35.69, -82.55, "2024-08-15", ""),
        (35.56, -82.71, "2024-08-25", ""), (35.44, -82.89, "2024-08-12", ""),
        (35.31, -83.06, "2024-08-27", ""), (35.18, -83.24, "2024-08-18", ""),
        (35.04, -83.41, "2024-08-29", ""), (34.92, -83.58, "2024-08-21", ""),
    ]
    for i, (la, lo, dt, ts) in enumerate(alpha_pts, start=1):
        occ_lines.append(f"NCU_A{i:03d},{g} alpha,{la},{lo},450,{dt},{ts}")
    for i, (la, lo, dt, ts) in enumerate(beta_pts, start=1):
        occ_lines.append(f"NCU_B{i:03d},{g} beta,{la},{lo},600,{dt},{ts}")
    # Include 1 political centroid & 1 high-uncertainty outlier to exercise auto-quarantine visibly
    occ_lines.append(f"NCU_Q001,{g} alpha,35.7596,-79.0193,50000,2024-04-10,")
    occ_lines.append(f"NCU_Q002,{g} beta,35.5000,-82.2000,18000,2024-08-10,")

    # Custom ESRI ASCII Grid covering the full buffered Accessible Area M (100% overlap)
    asc_txt = "\n".join([
        "ncols 6", "nrows 6", "xllcorner -86.5", "yllcorner 32.5", "cellsize 1.6", "NODATA_value -9999",
        "1200 1050 920 680 410 220", "1140 990 850 610 380 195", "1080 940 790 540 340 180",
        "980 860 710 490 310 165", "880 760 640 450 280 150", "790 690 580 410 250 135",
    ]) + "\n"

    soil_lines = [
        "catalogNumber,species_standardized,soil_pH,Ca_ppm,Mg_ppm,organic_matter_pct,Ni_ppm,substrate",
        f"NCU_A001,{g} alpha,6.9,380,920,2.1,145,serpentine", f"NCU_A002,{g} alpha,7.1,410,980,1.9,162,serpentine",
        f"NCU_A003,{g} alpha,6.8,350,890,2.4,138,serpentine", f"NCU_A004,{g} alpha,7.2,430,1040,1.8,175,serpentine",
        f"NCU_A005,{g} alpha,7.0,395,950,2.0,151,serpentine", f"NCU_A006,{g} alpha,6.9,370,910,2.2,140,serpentine",
        f"NCU_B001,{g} beta,5.1,1420,240,6.4,8,granite_gneiss", f"NCU_B002,{g} beta,4.9,1310,210,7.1,6,granite_gneiss",
        f"NCU_B003,{g} beta,5.3,1560,260,5.9,9,granite_gneiss", f"NCU_B004,{g} beta,5.0,1380,225,6.8,7,granite_gneiss",
        f"NCU_B005,{g} beta,5.2,1490,250,6.2,8,granite_gneiss", f"NCU_B006,{g} beta,4.8,1290,205,7.3,5,granite_gneiss",
    ]
    comm_lines = [
        "plot_id,species_standardized,Schizachyrium_scoparium,Quercus_stellata,Juniperus_virginiana,Rhododendron_maximum,Tsuga_canadensis,Betula_alleghaniensis",
        f"P01,{g} alpha,45,30,25,0,0,0", f"P02,{g} alpha,52,28,20,0,0,0", f"P03,{g} alpha,48,35,18,0,0,0",
        f"P04,{g} alpha,40,32,22,0,0,0", f"P05,{g} alpha,55,25,24,0,0,0",
        f"P06,{g} beta,0,0,0,48,32,20", f"P07,{g} beta,0,0,0,55,28,24", f"P08,{g} beta,0,0,0,44,35,19",
        f"P09,{g} beta,0,0,0,50,30,22", f"P10,{g} beta,0,0,0,46,34,25",
    ]
    pheno_lines = [
        "catalogNumber,species_standardized,eventDate,phenophase,pollinator_guild",
        f"NCU_A001,{g} alpha,2024-04-12,anthesis,Andrena_solitary_bee", f"NCU_A002,{g} alpha,2024-04-18,anthesis,Andrena_solitary_bee",
        f"NCU_A003,{g} alpha,2024-04-21,anthesis,Syrphidae_hoverfly", f"NCU_A004,{g} alpha,2024-04-15,anthesis,Andrena_solitary_bee",
        f"NCU_B001,{g} beta,2024-08-08,anthesis,Bombus_bumblebee", f"NCU_B002,{g} beta,2024-08-14,anthesis,Bombus_bumblebee",
        f"NCU_B003,{g} beta,2024-08-19,anthesis,Papilionidae_butterfly", f"NCU_B004,{g} beta,2024-08-11,anthesis,Bombus_bumblebee",
    ]
    return [
        UploadedEcologicalFile(filename=f"{g.lower()}_occurrences.csv", content_text="\n".join(occ_lines) + "\n"),
        UploadedEcologicalFile(filename=f"{g.lower()}_custom_elevation.asc", content_text=asc_txt),
        UploadedEcologicalFile(filename=f"{g.lower()}_lab_soil_chemistry.csv", content_text="\n".join(soil_lines) + "\n"),
        UploadedEcologicalFile(filename=f"{g.lower()}_community_plots.csv", content_text="\n".join(comm_lines) + "\n"),
        UploadedEcologicalFile(filename=f"{g.lower()}_pollinator_phenology.csv", content_text="\n".join(pheno_lines) + "\n"),
    ]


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


@router.post("/demo-load")
def api_ecology_demo_load(req: EcologyDemoRequest, request: Request) -> Dict[str, Any]:
    """Load an interactive multi-source ecological bundle (occurrences + custom raster + lab soils + community + pollinators)."""
    uploads = _build_demo_multisource_files(req.target_genus)
    return api_ecology_inspect(
        EcologyInspectRequest(upload_files=uploads, target_genus=req.target_genus, preset_id="auto_recommended"),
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
