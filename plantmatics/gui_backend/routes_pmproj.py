"""FastAPI routes for saving/loading full per-study project state and `.pmproj` project images."""

from __future__ import annotations

from pathlib import Path
import re
from typing import Any, Dict, Optional

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from plantmatics.core.runtime.pmproj_packager import (
    export_pmproj_bundle,
    import_pmproj_bundle,
    inspect_pmproj_bundle,
)
from plantmatics.gui_backend.project_state_service import (
    hydrate_backend_sessions_from_state,
    load_project_state,
    save_project_state,
)
from plantmatics.gui_backend.routes_projects_crud import allocate_unique_study_slug
from plantmatics.gui_backend.study_hydration import load_study_vouchers, resolve_study_dir
from plantmatics.gui_backend.user_workspace_context import (
    get_authenticated_user,
    get_profile_store,
    get_user_studies_root,
)

router = APIRouter(prefix="/api/v2", tags=["project-image"])
_SAFE_NAME_RE = re.compile(r"[^A-Za-z0-9._-]+")


class ProjectStateSaveRequest(BaseModel):
    state: Dict[str, Any] = Field(default_factory=dict)


class ExportPmprojRequest(BaseModel):
    output_path: Optional[str] = None
    state: Optional[Dict[str, Any]] = None


class ImportPmprojRequest(BaseModel):
    pmproj_path: str
    activate: bool = True


@router.get("/projects/{study_id}/state")
def api_get_project_state(study_id: str, request: Request) -> Dict[str, Any]:
    root = get_user_studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return {"study_id": study_id, "project_state": load_project_state(study_dir, resolve_paths=True)}


@router.put("/projects/{study_id}/state")
def api_save_project_state(study_id: str, body: ProjectStateSaveRequest, request: Request) -> Dict[str, Any]:
    root = get_user_studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    saved = save_project_state(study_dir, body.state)
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and str(act.get("study_id")) == study_id:
        hydrate_backend_sessions_from_state(request.app.state, saved)
    return {"study_id": study_id, "saved_at": saved.get("saved_at", ""), "project_state": saved}


@router.post("/projects/{study_id}/export-pmproj")
def api_export_pmproj(study_id: str, body: ExportPmprojRequest, request: Request) -> Dict[str, Any]:
    root = get_user_studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    user = get_authenticated_user(request) or {}
    if body.output_path and str(body.output_path).strip():
        out_p = Path(str(body.output_path).strip())
    else:
        safe_slug = _SAFE_NAME_RE.sub("_", study_id).strip("._") or "study"
        out_p = study_dir / "exports" / f"{safe_slug}.pmproj"

    try:
        res = export_pmproj_bundle(
            study_dir,
            out_p,
            state_override=body.state,
            creator_name=str(user.get("display_name") or ""),
            creator_orcid=str(user.get("curator_orcid") or ""),
        )
    except (FileNotFoundError, ValueError, OSError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {**res, "download_url": f"/api/v2/projects/{study_id}/download-pmproj"}


@router.get("/projects/{study_id}/download-pmproj")
def api_download_pmproj(study_id: str, request: Request) -> FileResponse:
    root = get_user_studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    safe_slug = _SAFE_NAME_RE.sub("_", study_id).strip("._") or "study"
    out_p = study_dir / "exports" / f"{safe_slug}.pmproj"
    user = get_authenticated_user(request) or {}
    export_pmproj_bundle(
        study_dir,
        out_p,
        creator_name=str(user.get("display_name") or ""),
        creator_orcid=str(user.get("curator_orcid") or ""),
    )
    return FileResponse(str(out_p), media_type="application/octet-stream", filename=out_p.name)


@router.post("/projects/inspect-pmproj")
def api_inspect_pmproj(body: ImportPmprojRequest) -> Dict[str, Any]:
    try:
        return inspect_pmproj_bundle(Path(body.pmproj_path))
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/projects/import-pmproj")
def api_import_pmproj(body: ImportPmprojRequest, request: Request) -> Dict[str, Any]:
    root = get_user_studies_root(request)
    try:
        imported = import_pmproj_bundle(
            Path(body.pmproj_path),
            root,
            allocate_slug_fn=allocate_unique_study_slug,
        )
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc

    meta = imported["study"]
    study_dir = Path(meta["study_dir"]).resolve()
    hydrated = load_study_vouchers(study_dir, str(meta["study_id"]))
    state = imported["project_state"]
    if body.activate:
        db_p = Path(meta["db_path"]).resolve()
        request.app.state.active_study = hydrated["study"]
        request.app.state.db_path = db_p
        request.app.state.jobs.db_path = db_p
        hydrate_backend_sessions_from_state(request.app.state, state)
        user = get_authenticated_user(request)
        if isinstance(user, dict) and user.get("user_id"):
            get_profile_store(request).update_profile(
                str(user["user_id"]), {"last_active_study_id": str(meta["study_id"])}
            )
    return {
        **hydrated,
        "project_state": state,
        "verified_files": imported["verified_files"],
    }
