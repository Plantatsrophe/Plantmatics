"""FastAPI router for Study Project management, OS folder reveal, and job cancellation."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import FileResponse
from pydantic import BaseModel

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.gui_backend.curation_service import import_local_herbarium_scans
from plantmatics.gui_backend.study_hydration import (
    load_study_vouchers,
    resolve_safe_study_media_path,
    resolve_study_dir,
)

router = APIRouter(prefix="/api/v2")


class ProjectCreateRequest(BaseModel):
    name: str
    target_genus: str = "Packera"
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    intake_mode: str = "hybrid"
    local_scan_paths: List[str] = []
    metadata_csv: Optional[str] = None


class RevealPathRequest(BaseModel):
    path: str


def _studies_root(request: Request) -> Path:
    env_dir = str(os.environ.get("PLANTMATICS_STUDIES_DIR", "")).strip()
    if env_dir:
        root = Path(env_dir).expanduser().resolve()
    else:
        root = Path(request.app.state.workspace_root).resolve() / "studies"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _slugify(text: str) -> str:
    slug = re.sub(r"[^a-zA-Z0-9_-]+", "_", text.strip()).strip("_").lower()
    return slug[:48] or "plantmatics_study"


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


@router.get("/projects")
def api_list_projects(request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    projects: List[Dict[str, Any]] = []
    for sub in sorted(root.iterdir()):
        meta_p = sub / "study.json"
        if sub.is_dir() and meta_p.is_file():
            try:
                projects.append(json.loads(meta_p.read_text(encoding="utf-8")))
            except Exception:
                continue
    projects.sort(key=lambda r: str(r.get("updated_at") or ""), reverse=True)
    return {"studies_root": str(root), "projects": projects}


@router.post("/projects/create")
def api_create_project(body: ProjectCreateRequest, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    slug = _slugify(body.name or f"{body.target_genus}_study")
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

    prof = resolve_bauplan_profile(bauplan_id=body.bauplan_id, target_genus=body.target_genus)
    eff_evo = prof.default_evolutionary_mode if body.evolutionary_mode == "auto" else body.evolutionary_mode
    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta: Dict[str, Any] = {
        "study_id": slug,
        "name": body.name.strip() or f"{body.target_genus} Revision",
        "target_genus": body.target_genus.strip() or "Packera",
        "bauplan_id": prof.bauplan_id,
        "evolutionary_mode": eff_evo,
        "intake_mode": body.intake_mode,
        "study_dir": str(study_dir),
        "exports_dir": str(exports_dir),
        "db_path": str(db_file),
        "voucher_count": imported_count,
        "updated_at": now_iso,
    }
    _atomic_write_json(study_dir / "study.json", meta)
    return meta


@router.get("/projects/{study_id}/vouchers")
def api_get_project_vouchers(study_id: str, request: Request, limit: int = 2000) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return load_study_vouchers(study_dir, study_id, limit=limit)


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
    request.app.state.active_study = meta
    request.app.state.db_path = db_p
    request.app.state.jobs.db_path = db_p
    return hydrated


@router.post("/projects/deactivate")
def api_deactivate_project(request: Request) -> Dict[str, Any]:
    default_db = getattr(request.app.state, "default_db_path", request.app.state.db_path)
    request.app.state.active_study = None
    request.app.state.db_path = Path(default_db).resolve()
    request.app.state.jobs.db_path = Path(default_db).resolve()
    return {"active_study": None, "mode": "sandbox"}


@router.get("/projects/{study_id}/media/{rel_path:path}")
def api_get_project_media(study_id: str, rel_path: str, request: Request) -> FileResponse:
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
    return FileResponse(path=str(media_p))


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


@router.post("/jobs/{job_id}/cancel")
def api_cancel_job(job_id: str, request: Request) -> Dict[str, Any]:
    rec = request.app.state.jobs.cancel_job(job_id)
    if rec is None:
        raise HTTPException(status_code=404, detail=f"Job '{job_id}' not found.")
    return rec
