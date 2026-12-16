"""FastAPI router for atomic curatorial undo, Study CRUD (rename/duplicate/delete), RO-Crate import, and session isolation."""

from __future__ import annotations

from datetime import datetime, timezone
import csv
import io
import json
import os
from pathlib import Path
import re
import shutil
import zipfile
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.runtime.rocrate_packager import inspect_plantmatics_rocrate
from plantmatics.gui_backend.curation_undo import undo_curatorial_action_safe
from plantmatics.gui_backend.project_scope_utils import build_study_harvester_plan
from plantmatics.gui_backend.study_hydration import (
    ingest_harvest_records_into_study_db,
    load_study_vouchers,
    resolve_study_dir,
)

router = APIRouter(prefix="/api/v2")


class StudyRenameRequest(BaseModel):
    name: str


class StudyDuplicateRequest(BaseModel):
    name: Optional[str] = None


class ImportRocrateRequest(BaseModel):
    bundle_path: str


class UndoActionRequest(BaseModel):
    curator_name: str = "Curator"
    curator_orcid: Optional[str] = None


def _studies_root(request: Request) -> Path:
    env_dir = str(os.environ.get("PLANTMATICS_STUDIES_DIR", "")).strip()
    root = Path(env_dir).expanduser().resolve() if env_dir else (Path(request.app.state.workspace_root).resolve() / "studies")
    root.mkdir(parents=True, exist_ok=True)
    return root


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def allocate_unique_study_slug(studies_root: Path, raw_name: str) -> str:
    """Return a filesystem-safe unique study slug (`slug`, `slug_2`, `slug_3`...) that never overwrites an existing study."""
    base = re.sub(r"[^a-zA-Z0-9_-]+", "_", str(raw_name or "").strip()).strip("_").lower()[:44] or "plantmatics_study"
    if not (studies_root / base).exists():
        return base
    idx = 2
    while (studies_root / f"{base}_{idx}").exists():
        idx += 1
    return f"{base}_{idx}"


def reset_study_scoped_app_sessions(app_state: Any) -> None:
    """Clear in-memory modality intake sessions whenever the user switches studies or enters Sandbox mode."""
    for attr in ("morph_session", "ecology_session", "genomics_session", "harvester_session"):
        if hasattr(app_state, attr):
            setattr(app_state, attr, None)


@router.post("/curation/undo/{action_id}")
def api_undo_curatorial_action(action_id: int, request: Request, body: Optional[UndoActionRequest] = None) -> Dict[str, Any]:
    db_path = Path(request.app.state.db_path)
    try:
        return undo_curatorial_action_safe(
            db_path,
            action_id,
            curator_name=(body.curator_name if body else "Curator"),
            curator_orcid=(body.curator_orcid if body else None),
        )
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.patch("/projects/{study_id}")
def api_rename_project(study_id: str, body: StudyRenameRequest, request: Request) -> Dict[str, Any]:
    new_name = str(body.name or "").strip()
    if not new_name:
        raise HTTPException(status_code=422, detail="Study name cannot be empty.")
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    meta_p = study_dir / "study.json"
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    meta["name"] = new_name
    meta["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    _atomic_write_json(meta_p, meta)
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and str(act.get("study_id")) == study_id:
        request.app.state.active_study = meta
    return meta


@router.post("/projects/{study_id}/duplicate")
def api_duplicate_project(study_id: str, request: Request, body: Optional[StudyDuplicateRequest] = None) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        src_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    src_meta = json.loads((src_dir / "study.json").read_text(encoding="utf-8"))
    new_name = str((body.name if body and body.name else "") or f"{src_meta.get('name', study_id)} (Copy)").strip()
    new_slug = allocate_unique_study_slug(root, new_name)
    dst_dir = root / new_slug
    shutil.copytree(src_dir, dst_dir, dirs_exist_ok=False)

    new_meta = {
        **src_meta,
        "study_id": new_slug,
        "name": new_name,
        "study_dir": str(dst_dir),
        "exports_dir": str(dst_dir / "exports"),
        "db_path": str(dst_dir / "plantmatics.sqlite"),
        "updated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    _atomic_write_json(dst_dir / "study.json", new_meta)
    vault = getattr(request.app.state, "credential_vault", None)
    _atomic_write_json(dst_dir / "harvester_plan.json", build_study_harvester_plan(new_meta, vault=vault))
    return new_meta


@router.delete("/projects/{study_id}")
def api_delete_project(study_id: str, request: Request) -> Dict[str, Any]:
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, study_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and str(act.get("study_id")) == study_id:
        default_db = getattr(request.app.state, "default_db_path", request.app.state.db_path)
        request.app.state.active_study = None
        request.app.state.db_path = Path(default_db).resolve()
        request.app.state.jobs.db_path = Path(default_db).resolve()
        reset_study_scoped_app_sessions(request.app.state)

    shutil.rmtree(study_dir)
    return {"deleted": True, "study_id": study_id}


@router.post("/projects/import-rocrate")
def api_import_rocrate_project(body: ImportRocrateRequest, request: Request) -> Dict[str, Any]:
    """Verify SHA-256 of a `.plantmatics` RO-Crate archive and import it as a new isolated Live Study."""
    bundle_p = Path(body.bundle_path).expanduser().resolve()
    try:
        inspected = inspect_plantmatics_rocrate(bundle_p)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    if not inspected.get("valid"):
        raise HTTPException(status_code=422, detail="RO-Crate archive failed SHA-256 integrity verification.")

    root = _studies_root(request)
    study_title = str(inspected.get("study_title") or bundle_p.stem).strip()
    slug = allocate_unique_study_slug(root, study_title)
    study_dir = root / slug
    exports_dir = study_dir / "exports"
    scans_dir = study_dir / "scans"
    crate_dir = study_dir / "imported_rocrate"
    for d in (exports_dir, scans_dir, crate_dir):
        d.mkdir(parents=True, exist_ok=True)

    vouchers: List[Dict[str, Any]] = []
    target_genus = "Plantae"
    bauplan_id = "auto"
    evo_mode = "auto"
    with zipfile.ZipFile(bundle_p, "r") as zf:
        for member in zf.namelist():
            if member.startswith("/") or ".." in Path(member).parts:
                continue
            target = (crate_dir / member).resolve()
            if not target.is_relative_to(crate_dir.resolve()):
                continue
            if member.endswith("/"):
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(zf.read(member))
        if "reader_index.json" in zf.namelist():
            ridx = json.loads(zf.read("reader_index.json").decode("utf-8"))
            if isinstance(ridx, dict):
                target_genus = str(ridx.get("target_genus") or target_genus)
                bauplan_id = str(ridx.get("bauplan_id") or bauplan_id)
                evo_mode = str(ridx.get("evolutionary_mode") or evo_mode)
                if isinstance(ridx.get("vouchers_preview"), list) and not vouchers:
                    vouchers = [r for r in ridx["vouchers_preview"] if isinstance(r, dict)]
        if "data/vouchers_public.csv" in zf.namelist():
            csv_txt = zf.read("data/vouchers_public.csv").decode("utf-8", errors="replace")
            rows = list(csv.DictReader(io.StringIO(csv_txt)))
            if rows:
                vouchers = rows
        for cand in ("data/public_vouchers_redacted.json", "data/vouchers.json"):
            if not vouchers and cand in zf.namelist():
                raw_v = json.loads(zf.read(cand).decode("utf-8"))
                if isinstance(raw_v, list):
                    vouchers = [r for r in raw_v if isinstance(r, dict)]
                    break

    db_file = study_dir / "plantmatics.sqlite"
    get_db_connection(db_path=db_file, init_schema=True).close()
    if vouchers:
        ingest_harvest_records_into_study_db(db_file, vouchers, target_genus=target_genus)

    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta: Dict[str, Any] = {
        "study_id": slug,
        "name": study_title,
        "taxon_rank_mode": "genus",
        "target_genus": target_genus,
        "target_genera": [target_genus],
        "target_family": None,
        "target_species": [],
        "auto_recruit_neighbors": False,
        "geographic_scope": "global",
        "countries": [],
        "states_provinces": [],
        "tdwg_regions": [],
        "bbox": None,
        "bauplan_id": bauplan_id,
        "evolutionary_mode": evo_mode,
        "intake_mode": "local",
        "study_dir": str(study_dir),
        "exports_dir": str(exports_dir),
        "db_path": str(db_file),
        "voucher_count": len(vouchers),
        "imported_from_rocrate": str(bundle_p),
        "updated_at": now_iso,
    }
    _atomic_write_json(study_dir / "study.json", meta)
    _atomic_write_json(study_dir / "harvester_plan.json", build_study_harvester_plan(meta, vault=getattr(request.app.state, "credential_vault", None)))
    hydrated = load_study_vouchers(study_dir, slug)
    return {**hydrated, "rocrate_verification": inspected}
