"""FastAPI router for Study Project management, OS folder reveal, and job cancellation."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Dict, List, Optional, Union

from fastapi import APIRouter, HTTPException, Request, Response
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.config.compute_profiles import load_compute_settings
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.gui_backend.byo_table_importer import (
    import_mapped_voucher_table,
    preview_voucher_spreadsheet,
)
from plantmatics.gui_backend.curation_service import import_local_herbarium_scans
from plantmatics.gui_backend.media_thumb_cache import (
    clear_thumb_cache,
    compute_file_etag,
    get_or_build_thumbnail,
    get_thumb_cache_stats,
)
from plantmatics.gui_backend.project_scope_utils import (
    build_study_harvester_plan,
    normalize_study_scope_fields,
)
from plantmatics.gui_backend.project_state_service import (
    hydrate_backend_sessions_from_state,
    load_project_state,
)
from plantmatics.gui_backend.routes_projects_crud import (
    allocate_unique_study_slug,
    reset_study_scoped_app_sessions,
)
from plantmatics.gui_backend.study_hydration import (
    load_study_vouchers,
    resolve_safe_study_media_path,
    resolve_study_dir,
)
from plantmatics.gui_backend.user_workspace_context import (
    get_authenticated_user,
    get_profile_store,
    get_user_studies_root,
    get_user_vault,
)

router = APIRouter(prefix="/api/v2")


class ProjectCreateRequest(BaseModel):
    name: str
    taxon_rank_mode: str = "genus"
    target_genus: str = "Packera"
    target_genera: List[str] = Field(default_factory=list)
    target_family: Optional[str] = None
    target_species: Union[str, List[str]] = Field(default_factory=list)
    auto_recruit_neighbors: bool = False
    geographic_scope: str = "global"
    countries: Union[str, List[str]] = Field(default_factory=list)
    states_provinces: Union[str, List[str]] = Field(default_factory=list)
    tdwg_regions: Union[str, List[str]] = Field(default_factory=list)
    bbox: Optional[Union[str, List[float]]] = None
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    intake_mode: str = "hybrid"
    local_scan_paths: List[str] = Field(default_factory=list)
    metadata_csv: Optional[str] = None
    determiner_name: str = ""
    determiner_orcid: str = ""
    herbarium_header: str = ""


class ProjectScopeUpdateRequest(BaseModel):
    taxon_rank_mode: Optional[str] = None
    target_genus: Optional[str] = None
    target_genera: Optional[List[str]] = None
    target_family: Optional[str] = None
    target_species: Optional[Union[str, List[str]]] = None
    auto_recruit_neighbors: Optional[bool] = None
    geographic_scope: Optional[str] = None
    countries: Optional[Union[str, List[str]]] = None
    states_provinces: Optional[Union[str, List[str]]] = None
    tdwg_regions: Optional[Union[str, List[str]]] = None
    bbox: Optional[Union[str, List[float]]] = None
    bauplan_id: Optional[str] = None
    evolutionary_mode: Optional[str] = None
    determiner_name: Optional[str] = None
    determiner_orcid: Optional[str] = None
    herbarium_header: Optional[str] = None


class RevealPathRequest(BaseModel):
    path: str


class TablePreviewRequest(BaseModel):
    filename: str = "vouchers.csv"
    content_text: Optional[str] = None
    content_base64: Optional[str] = None
    file_path: Optional[str] = None


class TableImportRequest(BaseModel):
    filename: str = "vouchers.csv"
    column_mapping: Dict[str, str] = {}
    content_text: Optional[str] = None
    content_base64: Optional[str] = None
    file_path: Optional[str] = None
    image_folder: Optional[str] = None
    curator_name: str = "Curator"
    curator_orcid: Optional[str] = None
    filter_to_study_scope: bool = False


def _studies_root(request: Request) -> Path:
    return get_user_studies_root(request)


def _slugify(text: str) -> str:
    slug = re.sub(r"[^a-zA-Z0-9_-]+", "_", text.strip()).strip("_").lower()
    return slug[:48] or "plantmatics_study"


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


@router.get("/projects")
def api_list_projects(request: Request, include_sandbox: bool = False) -> Dict[str, Any]:
    root = _studies_root(request)
    projects: List[Dict[str, Any]] = []
    for sub in sorted(root.iterdir()):
        meta_p = sub / "study.json"
        if sub.is_dir() and meta_p.is_file():
            try:
                rec = json.loads(meta_p.read_text(encoding="utf-8"))
                if not include_sandbox and (bool(rec.get("is_sandbox")) or str(rec.get("study_id") or sub.name).startswith("_sandbox_")):
                    continue
                projects.append(rec)
            except Exception:
                continue
    projects.sort(key=lambda r: str(r.get("updated_at") or ""), reverse=True)
    return {"studies_root": str(root), "projects": projects}


@router.post("/projects/create")
def api_create_project(body: ProjectCreateRequest, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    slug = allocate_unique_study_slug(root, body.name or f"{body.target_genus}_study")
    study_dir = root / slug
    exports_dir = study_dir / "exports"
    scans_dir = study_dir / "scans"
    exports_dir.mkdir(parents=True, exist_ok=True)
    scans_dir.mkdir(parents=True, exist_ok=True)

    db_file = study_dir / "plantmatics.sqlite"
    get_db_connection(db_path=db_file, init_schema=True).close()

    imported_count = len([p for p in body.local_scan_paths if str(p).strip()])
    valid_local = [p for p in body.local_scan_paths if str(p).strip() and Path(str(p)).exists()]
    if valid_local:
        imp = import_local_herbarium_scans(
            valid_local,
            db_path=db_file,
            metadata_csv=body.metadata_csv,
            copy_into_dir=scans_dir,
        )
        imported_count = int(imp.get("imported_count") or len(valid_local))

    scope = normalize_study_scope_fields(body.model_dump())
    prof = resolve_bauplan_profile(
        bauplan_id=body.bauplan_id,
        target_genus=scope["target_genus"],
        target_family=scope.get("target_family"),
    )
    eff_evo = prof.default_evolutionary_mode if body.evolutionary_mode == "auto" else body.evolutionary_mode
    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta: Dict[str, Any] = {
        "study_id": slug,
        "name": body.name.strip() or f"{scope['target_genus']} Revision",
        **scope,
        "bauplan_id": prof.bauplan_id,
        "evolutionary_mode": eff_evo,
        "intake_mode": body.intake_mode,
        "determiner_name": str(body.determiner_name or "").strip(),
        "determiner_orcid": str(body.determiner_orcid or "").strip(),
        "herbarium_header": str(body.herbarium_header or "").strip(),
        "study_dir": str(study_dir),
        "exports_dir": str(exports_dir),
        "db_path": str(db_file),
        "voucher_count": imported_count,
        "updated_at": now_iso,
    }
    _atomic_write_json(study_dir / "study.json", meta)
    _atomic_write_json(study_dir / "harvester_plan.json", build_study_harvester_plan(meta, vault=get_user_vault(request)))
    return meta


@router.patch("/projects/{study_id}/scope")
def api_update_project_scope(study_id: str, body: ProjectScopeUpdateRequest, request: Request) -> Dict[str, Any]:
    """Atomically update a study's taxonomic and geographic scope in `study.json` and `harvester_plan.json`."""
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    meta_p = study_dir / "study.json"
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    updates = body.model_dump(exclude_unset=True)
    merged_in = {**meta, **updates}
    if "target_genus" in updates and "target_genera" not in updates:
        merged_in.pop("target_genera", None)
    scope = normalize_study_scope_fields(merged_in)
    req_bp = str(updates.get("bauplan_id") or meta.get("bauplan_id") or "auto")
    prof = resolve_bauplan_profile(
        bauplan_id=req_bp,
        target_genus=scope["target_genus"],
        target_family=scope.get("target_family"),
    )
    req_evo = str(updates.get("evolutionary_mode") or meta.get("evolutionary_mode") or "auto")
    eff_evo = prof.default_evolutionary_mode if req_evo == "auto" else req_evo
    meta.update(scope)
    meta["bauplan_id"] = prof.bauplan_id
    meta["evolutionary_mode"] = eff_evo
    for fld in ("determiner_name", "determiner_orcid", "herbarium_header"):
        if fld in updates:
            meta[fld] = str(updates.get(fld) or "").strip()
    meta["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    _atomic_write_json(meta_p, meta)
    _atomic_write_json(study_dir / "harvester_plan.json", build_study_harvester_plan(meta, vault=get_user_vault(request)))
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and str(act.get("study_id")) == study_id:
        request.app.state.active_study = meta
    return meta


@router.get("/projects/{study_id}/vouchers")
def api_get_project_vouchers(
    study_id: str,
    request: Request,
    limit: int = 2000,
    mode: str = "full",
) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return load_study_vouchers(study_dir, study_id, limit=limit, mode=mode)


@router.get("/projects/{study_id}/vouchers/{catalog_number}")
def api_get_single_project_voucher(study_id: str, catalog_number: str, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    full = load_study_vouchers(study_dir, study_id, limit=20000, mode="full")
    hit = next((v for v in full.get("vouchers", []) if str(v.get("catalogNumber")) == catalog_number), None)
    if hit is None:
        raise HTTPException(status_code=404, detail=f"Voucher '{catalog_number}' not found in study '{study_id}'.")
    return hit


@router.post("/projects/{study_id}/activate")
def api_activate_project(study_id: str, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    hydrated = load_study_vouchers(study_dir, study_id)
    meta = hydrated["study"]
    db_p = Path(meta["db_path"]).resolve()
    project_state = load_project_state(study_dir, resolve_paths=True)
    request.app.state.active_study = meta
    request.app.state.db_path = db_p
    request.app.state.jobs.db_path = db_p
    hydrate_backend_sessions_from_state(request.app.state, project_state)
    auth_u = get_authenticated_user(request)
    if isinstance(auth_u, dict) and auth_u.get("user_id") and not meta.get("is_sandbox"):
        try:
            get_profile_store(request).update_profile(str(auth_u["user_id"]), {"last_active_study_id": study_id})
        except Exception:
            pass
    return {**hydrated, "project_state": project_state}


@router.post("/projects/deactivate")
def api_deactivate_project(request: Request) -> Dict[str, Any]:
    default_db = getattr(request.app.state, "default_db_path", request.app.state.db_path)
    request.app.state.active_study = None
    request.app.state.db_path = Path(default_db).resolve()
    request.app.state.jobs.db_path = Path(default_db).resolve()
    reset_study_scoped_app_sessions(request.app.state)
    return {"active_study": None, "mode": "sandbox"}


@router.get("/projects/{study_id}/media/{rel_path:path}")
def api_get_project_media(
    study_id: str,
    rel_path: str,
    request: Request,
    w: Optional[int] = None,
    fmt: str = "webp",
) -> Response:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
        media_p = resolve_safe_study_media_path(study_dir, rel_path)
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    serve_p = media_p
    media_type: Optional[str] = None
    if w is not None and int(w) > 0:
        max_mb = load_compute_settings().thumb_cache_max_mb
        serve_p, media_type = get_or_build_thumbnail(
            study_dir, media_p, width=int(w), fmt=fmt, max_cache_mb=max_mb
        )
    etag = compute_file_etag(serve_p)
    headers = {"ETag": etag, "Cache-Control": "public, max-age=31536000, immutable"}
    if request.headers.get("if-none-match") == etag:
        return Response(status_code=304, headers=headers)
    return FileResponse(path=str(serve_p), media_type=media_type, headers=headers)


@router.get("/projects/{study_id}/thumb-cache")
def api_get_thumb_cache(study_id: str, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return get_thumb_cache_stats(study_dir, max_mb=load_compute_settings().thumb_cache_max_mb)


@router.delete("/projects/{study_id}/thumb-cache")
def api_clear_thumb_cache(study_id: str, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return clear_thumb_cache(study_dir)


@router.get("/compute/thumb-cache")
def api_get_active_thumb_cache(request: Request) -> Dict[str, Any]:
    max_mb = load_compute_settings().thumb_cache_max_mb
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("study_dir"):
        return get_thumb_cache_stats(Path(str(act["study_dir"])), max_mb=max_mb)
    ws = Path(request.app.state.workspace_root).resolve()
    return get_thumb_cache_stats(ws / "data", max_mb=max_mb)


@router.delete("/compute/thumb-cache")
def api_clear_active_thumb_cache(request: Request) -> Dict[str, Any]:
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("study_dir"):
        return clear_thumb_cache(Path(str(act["study_dir"])))
    ws = Path(request.app.state.workspace_root).resolve()
    return clear_thumb_cache(ws / "data")


@router.post("/projects/reveal")
def api_reveal_path(body: RevealPathRequest) -> Dict[str, Any]:
    target = Path(body.path).expanduser().resolve()
    if not target.exists():
        target.mkdir(parents=True, exist_ok=True)
    folder = target if target.is_dir() else target.parent
    can_open = bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY") or sys.platform in {"darwin", "win32"})
    is_ci = bool(os.environ.get("CI") or os.environ.get("PLANTMATICS_HEADLESS"))
    opened = False
    if can_open and not is_ci:
        try:
            if sys.platform == "darwin":
                subprocess.Popen(["open", str(folder)])
            elif os.name == "nt":
                os.startfile(str(folder))  # type: ignore[attr-defined]
            else:
                subprocess.Popen(["xdg-open", str(folder)])
            opened = True
        except Exception:
            opened = False
    return {"path": str(folder), "revealed": opened}


@router.post("/projects/preview-table")
def api_preview_voucher_table(body: TablePreviewRequest) -> Dict[str, Any]:
    """Preview headers, sample rows, and smart column mappings for a BYO CSV/TSV/XLSX voucher table."""
    try:
        return preview_voucher_spreadsheet(
            filename=body.filename,
            content_text=body.content_text,
            content_base64=body.content_base64,
            file_path=body.file_path,
        )
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/projects/{study_id}/import-table")
def api_import_voucher_table(study_id: str, body: TableImportRequest, request: Request) -> Dict[str, Any]:
    """Import a column-mapped BYO CSV/TSV/XLSX table (+ optional local image folder) into a Study SQLite DB."""
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    meta_p = study_dir / "study.json"
    meta = json.loads(meta_p.read_text(encoding="utf-8")) if meta_p.is_file() else {}
    db_file = Path(meta.get("db_path") or (study_dir / "plantmatics.sqlite"))
    scans_dir = study_dir / "scans"
    try:
        imp = import_mapped_voucher_table(
            db_path=db_file,
            filename=body.filename,
            column_mapping=body.column_mapping,
            target_genus=str(meta.get("target_genus") or ""),
            content_text=body.content_text,
            content_base64=body.content_base64,
            file_path=body.file_path,
            image_folder=body.image_folder,
            copy_into_dir=scans_dir,
            curator_name=body.curator_name,
            curator_orcid=body.curator_orcid,
            study_scope=meta,
            filter_to_study_scope=bool(body.filter_to_study_scope),
        )
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc

    hydrated = load_study_vouchers(study_dir, study_id)
    meta["voucher_count"] = int(hydrated.get("voucher_count") or imp["n_imported"])
    meta["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    _atomic_write_json(meta_p, meta)
    return {"import_summary": imp, "study": meta, "voucher_count": meta["voucher_count"]}


@router.post("/jobs/{job_id}/cancel")
def api_cancel_job(job_id: str, request: Request) -> Dict[str, Any]:
    rec = request.app.state.jobs.cancel_job(job_id)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"Job '{job_id}' not found.")
    return rec
