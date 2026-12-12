"""FastAPI endpoints for Universal Morphometric Intake, 12-Bauplan Routing, & 22-Analysis Picker."""

from __future__ import annotations

import base64
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional
import uuid

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.core.config.bauplan_registry import VALID_SYMMETRY_MODES, list_bauplan_profiles
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.morphometrics.analysis.morph_analysis_dispatcher import (
    compile_morph_analysis_plan,
    write_morph_plan,
)
from plantmatics.morphometrics.analysis.morph_analysis_registry import (
    MORPH_ANALYSIS_CATALOG,
    MORPH_ANALYSIS_GROUPS,
    MORPH_ANALYSIS_PRESETS,
)
from plantmatics.morphometrics.intake.canonical_morph_bundle import build_morphometric_bundle

router = APIRouter(prefix="/api/v2/morphometrics", tags=["morphometrics"])
_SAFE_FN = re.compile(r"[^A-Za-z0-9._-]+")


class UploadedMorphFile(BaseModel):
    filename: str
    content_text: Optional[str] = None
    content_base64: Optional[str] = None


class MorphInspectRequest(BaseModel):
    paths: List[str] = Field(default_factory=list)
    upload_files: List[UploadedMorphFile] = Field(default_factory=list)
    target_genus: str = ""
    target_family: str = ""
    bauplan_id: str = "auto"
    preset_id: str = "auto_recommended"


class MorphConfigRequest(BaseModel):
    bauplan_id: str = "auto"
    symmetry_mode: Optional[str] = None
    primary_organ_zone: Optional[str] = None
    isolate_organ_zones: bool = True
    allow_cut_branch_sheets: Optional[bool] = None
    treat_leaflet_as_leaf_whole: Optional[bool] = None
    use_closed_efa_primary: Optional[bool] = None
    use_ect_primary: Optional[bool] = None
    strict_scale_firewall: bool = True
    active_mfa_blocks: Optional[List[str]] = None
    file_block_overrides: Optional[Dict[str, str]] = None
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None


class MorphPlanRequest(BaseModel):
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None
    param_overrides: Dict[str, Dict[str, Any]] = Field(default_factory=dict)
    strict_reject_inapplicable: bool = False


class MorphDemoRequest(BaseModel):
    target_genus: str = "Packera"
    bauplan_id: str = "auto"


def _inbox_root(request: Request) -> Path:
    ws = Path(request.app.state.workspace_root)
    out = ws / "data" / ".morph_inbox"
    out.mkdir(parents=True, exist_ok=True)
    return out


def _stage_uploads(request: Request, uploads: List[UploadedMorphFile]) -> List[str]:
    if not uploads:
        return []
    sess_dir = _inbox_root(request) / f"upload_{uuid.uuid4().hex[:10]}"
    sess_dir.mkdir(parents=True, exist_ok=True)
    staged: List[str] = []
    for item in uploads:
        safe = _SAFE_FN.sub("_", Path(item.filename).name).strip("._") or "morph_input.csv"
        dst = sess_dir / safe
        if item.content_base64:
            dst.write_bytes(base64.b64decode(item.content_base64))
        elif item.content_text is not None:
            atomic_write_text(dst, item.content_text)
        else:
            continue
        staged.append(str(dst))
    return staged


def _compute_diagnostic_key_preview(bundle: Any) -> List[Dict[str, Any]]:
    """Fast pure-Python preview of top discriminating continuous & discrete traits for keys."""
    out: List[Dict[str, Any]] = []
    # Continuous traits: standardized mean separation between top 2 taxa
    if bundle.continuous_rows:
        by_col: Dict[str, Dict[str, List[float]]] = {}
        for r in bundle.continuous_rows:
            tx = str(r.get("species_standardized") or "").strip()
            if not tx:
                continue
            for k, v in r.items():
                if k in ("catalogNumber", "species_standardized", "organ_zone"):
                    continue
                if isinstance(v, (int, float)) and math.isfinite(float(v)):
                    by_col.setdefault(k, {}).setdefault(tx, []).append(float(v))
        for col, tmap in by_col.items():
            taxa = sorted(t for t, vs in tmap.items() if len(vs) >= 2)
            if len(taxa) < 2:
                continue
            all_v = [x for t in taxa for x in tmap[t]]
            rng = max(all_v) - min(all_v)
            if rng <= 1e-9:
                continue
            meds = {t: sorted(tmap[t])[len(tmap[t]) // 2] for t in taxa}
            sep = min(1.0, (max(meds.values()) - min(meds.values())) / rng)
            summary = " vs ".join(f"{t}: {meds[t]:.1f}" for t in taxa[:2])
            out.append({"character_name": col, "character_type": "continuous", "separation_score": round(sep, 3), "summary": summary})

    # Discrete traits: modal state exclusivity across taxa
    if bundle.discrete_rows:
        by_d: Dict[str, Dict[str, Dict[str, int]]] = {}
        for r in bundle.discrete_rows:
            tx = str(r.get("species_standardized") or "").strip()
            if not tx:
                continue
            for k, v in r.items():
                if k in ("catalogNumber", "species_standardized", "organ_zone") or not v:
                    continue
                by_d.setdefault(k, {}).setdefault(tx, {})
                by_d[k][tx][str(v)] = by_d[k][tx].get(str(v), 0) + 1
        for col, tmap in by_d.items():
            taxa = sorted(tmap)
            if len(taxa) < 2:
                continue
            modes = {t: max(tmap[t].items(), key=lambda kv: kv[1]) for t in taxa}
            distinct_modes = len({m[0] for m in modes.values()})
            if distinct_modes < 2:
                continue
            purity = sum(modes[t][1] / max(1, sum(tmap[t].values())) for t in taxa) / len(taxa)
            summary = " vs ".join(f"{t}: {modes[t][0]}" for t in taxa[:2])
            out.append({"character_name": col, "character_type": "discrete", "separation_score": round(purity, 3), "summary": summary})

    out.sort(key=lambda x: (-x["separation_score"], x["character_name"]))
    return out[:10]


def _build_demo_multimodal_files(target_genus: str) -> List[UploadedMorphFile]:
    g = re.sub(r"[^A-Za-z]", "", target_genus or "Packera") or "Packera"
    # 1. 16-specimen 2D .tps landmarks (6 landmarks per organ, SCALE=0.05 mm/px)
    tps_lines: List[str] = []
    for i in range(1, 9):
        tps_lines.append("LM=6")
        pts = [(0, 0), (14 + i * 0.2, 22), (8, 48 + i * 0.3), (0, 62), (-8, 48), (-14, 22)]
        for x, y in pts:
            tps_lines.append(f"{x:.2f} {y:.2f}")
        tps_lines.extend([f"ID={g}_alpha_{i:02d}", "SCALE=0.05"])
    for i in range(1, 9):
        tps_lines.append("LM=6")
        pts = [(0, 0), (26 + i * 0.2, 18), (22, 34 + i * 0.3), (0, 44), (-20, 34), (-25, 18)]
        for x, y in pts:
            tps_lines.append(f"{x:.2f} {y:.2f}")
        tps_lines.extend([f"ID={g}_beta_{i:02d}", "SCALE=0.05"])

    # 2. Mixed continuous (mm) + discrete/meristic botanical traits across 2 herbaria + 2 types + 2 zones
    mix_lines = ["catalogNumber,species_standardized,institutionCode,organ_zone,typeStatus,blade_length_mm,blade_width_mm,petiole_length_mm,vein_angle_deg,pubescence_type,margin_state,n_lobe_pairs,stipules_present"]
    for i in range(1, 9):
        inst = "NCU" if i <= 4 else "US"
        zn = "basal" if i <= 6 else "cauline"
        tp = "Holotype" if i == 1 else ""
        mix_lines.append(f"{g}_alpha_{i:02d},{g} alpha,{inst},{zn},{tp},{62.0 + i * 1.4:.1f},{28.0 + i * 0.6:.1f},{38.0 + i * 0.8:.1f},{42.0 + i * 0.5:.1f},tomentose,dentate,4,1")
    for i in range(1, 9):
        inst = "NCU" if i <= 4 else "US"
        zn = "basal" if i <= 6 else "cauline"
        tp = "Holotype" if i == 1 else ""
        mix_lines.append(f"{g}_beta_{i:02d},{g} beta,{inst},{zn},{tp},{41.0 + i * 1.1:.1f},{46.0 + i * 0.9:.1f},{14.0 + i * 0.5:.1f},{68.0 + i * 0.7:.1f},glabrous,entire,0,0")

    uploads = [
        UploadedMorphFile(filename=f"{g.lower()}_landmarks_2d.tps", content_text="\n".join(tps_lines) + "\n"),
        UploadedMorphFile(filename=f"{g.lower()}_mixed_traits_characters.csv", content_text="\n".join(mix_lines) + "\n"),
    ]
    # 3. 6 closed 2D outline contours (3 alpha lanceolate + 3 beta orbicular)
    for tx, rx, ry in (("alpha", 14.0, 32.0), ("beta", 24.0, 22.0)):
        for i in range(1, 4):
            ol_lines = ["x,y"]
            for k in range(36):
                th = 2.0 * math.pi * k / 36.0
                x = (rx + i * 0.5) * math.cos(th)
                y = (ry + i * 0.6) * math.sin(th) + 1.5 * math.sin(2.0 * th)
                ol_lines.append(f"{x:.3f},{y:.3f}")
            uploads.append(UploadedMorphFile(filename=f"{g}_{tx}_{i:02d}_outline.csv", content_text="\n".join(ol_lines) + "\n"))
    return uploads


@router.get("/analyses")
def api_morph_analyses(request: Request) -> Dict[str, Any]:
    """Return 22-analysis catalog, 6 presets, all 12 Bauplan profiles, symmetry modes, and active session."""
    sess = getattr(request.app.state, "morph_session", None)
    return {
        "groups": list(MORPH_ANALYSIS_GROUPS),
        "catalog": [s.to_dict() for s in MORPH_ANALYSIS_CATALOG],
        "presets": list(MORPH_ANALYSIS_PRESETS),
        "bauplans": [p.to_dict() for p in list_bauplan_profiles()],
        "symmetry_modes": list(VALID_SYMMETRY_MODES),
        "active_session": sess,
    }


@router.get("/key-characters")
def api_morph_key_characters(request: Request) -> Dict[str, Any]:
    """Return ranked diagnostic characters from the active morphometric session for Publication Studio keys."""
    sess = getattr(request.app.state, "morph_session", None)
    chars = list(sess.get("diagnostic_key_preview") or []) if isinstance(sess, dict) else []
    return {"n_characters": len(chars), "characters": chars}


@router.post("/inspect")
def api_morph_inspect(req: MorphInspectRequest, request: Request) -> Dict[str, Any]:
    """Sniff, parse, scale-audit, and merge arbitrary visual and tabular morphometric inputs."""
    staged = _stage_uploads(request, req.upload_files)
    all_paths = [p for p in req.paths if str(p).strip()] + staged
    if not all_paths:
        raise HTTPException(status_code=422, detail="Provide at least one morphometric file path or uploaded file.")

    bundle = build_morphometric_bundle(
        all_paths,
        target_genus=req.target_genus,
        target_family=req.target_family,
        bauplan_id=req.bauplan_id,
    )
    prof = bundle.profile.to_dict()
    plan = compile_morph_analysis_plan(prof, preset_id=req.preset_id)
    plan_path = write_morph_plan(plan, _inbox_root(request) / "active_morph_plan.json")
    sess = {
        "paths": all_paths,
        "target_genus": req.target_genus,
        "target_family": req.target_family,
        "file_block_overrides": {},
        "profile": prof,
        "specimens": bundle.specimens[:250],
        "routing_config": bundle.routing_config,
        "diagnostic_key_preview": _compute_diagnostic_key_preview(bundle),
        "plan": plan,
        "plan_path": str(plan_path),
    }
    request.app.state.morph_session = sess
    return sess


@router.post("/demo-load")
def api_morph_demo_load(req: MorphDemoRequest, request: Request) -> Dict[str, Any]:
    """Load an interactive multi-modal example (2D .tps landmarks + outlines + mixed continuous/discrete traits)."""
    uploads = _build_demo_multimodal_files(req.target_genus)
    return api_morph_inspect(
        MorphInspectRequest(
            upload_files=uploads,
            target_genus=req.target_genus,
            bauplan_id=req.bauplan_id,
            preset_id="auto_recommended",
        ),
        request,
    )


@router.post("/config")
def api_morph_config(req: MorphConfigRequest, request: Request) -> Dict[str, Any]:
    """Update Growth Habit (Bauplan), Symmetry Mode, Organ Zones, Scale Firewall, or Active MFA Blocks."""
    sess = getattr(request.app.state, "morph_session", None)
    if not sess or not sess.get("paths"):
        raise HTTPException(status_code=400, detail="Inspect morphometric inputs first before changing habit or routing.")
    f_ov = req.file_block_overrides if req.file_block_overrides is not None else sess.get("file_block_overrides", {})
    bundle = build_morphometric_bundle(
        sess["paths"],
        target_genus=sess.get("target_genus", ""),
        target_family=sess.get("target_family", ""),
        bauplan_id=req.bauplan_id,
        symmetry_mode=req.symmetry_mode,
        primary_organ_zone=req.primary_organ_zone,
        isolate_organ_zones=req.isolate_organ_zones,
        allow_cut_branch_sheets=req.allow_cut_branch_sheets,
        treat_leaflet_as_leaf_whole=req.treat_leaflet_as_leaf_whole,
        use_closed_efa_primary=req.use_closed_efa_primary,
        use_ect_primary=req.use_ect_primary,
        strict_scale_firewall=req.strict_scale_firewall,
        active_mfa_blocks=req.active_mfa_blocks,
        file_block_overrides=f_ov,
    )
    prof = bundle.profile.to_dict()
    plan = compile_morph_analysis_plan(
        prof,
        selected_analyses=req.selected_analyses,
        preset_id=(req.preset_id or sess.get("plan", {}).get("preset_id") or "auto_recommended"),
    )
    plan_path = write_morph_plan(plan, _inbox_root(request) / "active_morph_plan.json")
    sess.update({
        "file_block_overrides": dict(f_ov),
        "profile": prof,
        "specimens": bundle.specimens[:250],
        "routing_config": bundle.routing_config,
        "diagnostic_key_preview": _compute_diagnostic_key_preview(bundle),
        "plan": plan,
        "plan_path": str(plan_path),
    })
    request.app.state.morph_session = sess
    return sess


@router.post("/plan")
def api_morph_plan(req: MorphPlanRequest, request: Request) -> Dict[str, Any]:
    """Validate and save user-selected morphometric analyses and parameter overrides for Step 03/04."""
    sess = getattr(request.app.state, "morph_session", None)
    if not sess or not sess.get("profile"):
        raise HTTPException(status_code=400, detail="Inspect morphometric inputs first before saving an analysis plan.")
    try:
        plan = compile_morph_analysis_plan(
            sess["profile"],
            selected_analyses=req.selected_analyses,
            preset_id=req.preset_id,
            param_overrides=req.param_overrides,
            strict_reject_inapplicable=req.strict_reject_inapplicable,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    plan_path = write_morph_plan(plan, _inbox_root(request) / "active_morph_plan.json")
    sess["plan"] = plan
    sess["plan_path"] = str(plan_path)
    request.app.state.morph_session = sess
    return {"plan": plan, "plan_path": str(plan_path), "profile": sess["profile"]}
