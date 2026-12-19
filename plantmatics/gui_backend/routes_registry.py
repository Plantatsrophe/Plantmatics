"""Router registration and static asset / frontend override mounting for Plantmatics FastAPI."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from fastapi import FastAPI
from fastapi.staticfiles import StaticFiles
from starlette.responses import Response
from starlette.types import Scope

from plantmatics.core.config.config import PROJECT_ROOT
from plantmatics.gui_backend.routes_auth import router as auth_router
from plantmatics.gui_backend.routes_compute import router as compute_router
from plantmatics.gui_backend.routes_curation_export import router as curation_export_router
from plantmatics.gui_backend.routes_diagnostics import router as diagnostics_router
from plantmatics.gui_backend.routes_ecology import router as ecology_router
from plantmatics.gui_backend.routes_genomics import router as genomics_router
from plantmatics.gui_backend.routes_harvester import router as harvester_router
from plantmatics.gui_backend.routes_maps import router as maps_router
from plantmatics.gui_backend.routes_morphometrics import router as morphometrics_router
from plantmatics.gui_backend.routes_pmproj import router as pmproj_router
from plantmatics.gui_backend.routes_projects import router as projects_router
from plantmatics.gui_backend.routes_projects_crud import router as projects_crud_router
from plantmatics.gui_backend.routes_security_io import router as security_io_router
from plantmatics.gui_backend.routes_studio_tutorials import router as studio_tutorials_router
from plantmatics.gui_backend.routes_synthesis_figures import router as synthesis_figures_router
from plantmatics.gui_backend.routes_type_designations import router as type_designations_router
from plantmatics.gui_backend.routes_updates import router as updates_router
from plantmatics.gui_backend.routes_vision_preview import router as vision_preview_router
from plantmatics.gui_backend.routes_vision_training import router as vision_training_router


def resolve_frontend_override_dir(workspace_root: Path) -> Optional[Path]:
    """Locate an updated React frontend `gui_dist` bundle if an in-app override is active."""
    env_dir = str(os.environ.get("PLANTMATICS_FRONTEND_OVERRIDE_DIR", "")).strip()
    candidates = []
    if env_dir:
        candidates.append(Path(env_dir))
    candidates.extend([
        PROJECT_ROOT / "gui_dist",
        workspace_root / "gui_dist",
    ])
    for cand in candidates:
        if cand.is_dir() and (cand / "index.html").is_file():
            return cand.resolve()
    return None


_TUTORIAL_IMAGE_EXTS = frozenset({".webp", ".jpg", ".jpeg", ".png", ".svg"})


def _dir_has_tutorial_images(directory: Path) -> bool:
    if not directory.is_dir():
        return False
    try:
        for entry in directory.iterdir():
            if entry.is_file() and entry.suffix.lower() in _TUTORIAL_IMAGE_EXTS:
                return True
    except OSError:
        return False
    return False


def resolve_tutorial_assets_dir(
    workspace_root: Path,
    frontend_override_dir: Optional[Path] = None,
) -> Optional[Path]:
    """Locate the tutorial assets folder containing real `.webp` herbarium images.

    Avoids mounting manifest-only stub directories (such as an `override_app` tree's
    `gui/public/tutorial_assets` containing only `tutorials_real_manifest.json`) that
    would shadow `gui_dist/tutorial_assets` or the installed Tauri resource bundle.
    """
    candidates: list[Path] = []
    if frontend_override_dir is not None:
        candidates.append(frontend_override_dir / "tutorial_assets")
    env_dir = str(os.environ.get("PLANTMATICS_TUTORIAL_ASSETS_DIR", "")).strip()
    if env_dir:
        candidates.append(Path(env_dir))
    candidates.extend([
        PROJECT_ROOT / "gui" / "public" / "tutorial_assets",
        PROJECT_ROOT / "gui_dist" / "tutorial_assets",
        PROJECT_ROOT / "resources" / "tutorial_assets",
        PROJECT_ROOT.parent / "resources" / "tutorial_assets",
        PROJECT_ROOT.parent / "tutorial_assets",
        workspace_root / "gui" / "public" / "tutorial_assets",
        workspace_root / "gui_dist" / "tutorial_assets",
        workspace_root / "tutorial_assets",
    ])
    for cand in candidates:
        if _dir_has_tutorial_images(cand):
            return cand.resolve()
    for cand in candidates:
        if cand.is_dir():
            return cand.resolve()
    return None


class NoCacheSpaStaticFiles(StaticFiles):
    """Serve SPA HTML entrypoints with strict no-store headers while caching hashed assets."""

    async def get_response(self, path: str, scope: Scope) -> Response:
        norm = path.lstrip("/")
        req_is_html = not norm or norm.endswith(".html")
        eff_scope = scope
        if req_is_html and "headers" in scope:
            eff_scope = dict(scope)
            eff_scope["headers"] = [
                (k, v)
                for k, v in scope["headers"]
                if k.lower() not in (b"if-none-match", b"if-modified-since")
            ]
        resp = await super().get_response(path, eff_scope)
        ctype = str(resp.headers.get("content-type", "")).lower()
        if req_is_html or "text/html" in ctype:
            resp.headers["Cache-Control"] = "no-store, no-cache, must-revalidate, max-age=0"
            resp.headers["Pragma"] = "no-cache"
            resp.headers["Expires"] = "0"
            for hdr in ("etag", "last-modified"):
                if hdr in resp.headers:
                    del resp.headers[hdr]
        elif norm.startswith("assets/"):
            resp.headers["Cache-Control"] = "public, max-age=31536000, immutable"
        return resp


def register_gui_routers_and_static(app: FastAPI, workspace_root: Path) -> None:
    """Attach all Plantmatics Studio API routers, tutorial assets, and optional updated SPA bundle."""
    for rtr in (
        auth_router,
        compute_router,
        curation_export_router,
        diagnostics_router,
        ecology_router,
        genomics_router,
        harvester_router,
        maps_router,
        morphometrics_router,
        pmproj_router,
        projects_router,
        projects_crud_router,
        security_io_router,
        studio_tutorials_router,
        synthesis_figures_router,
        type_designations_router,
        updates_router,
        vision_preview_router,
        vision_training_router,
    ):
        app.include_router(rtr)

    fe_dir = resolve_frontend_override_dir(workspace_root)
    app.state.frontend_override_dir = str(fe_dir) if fe_dir else ""

    tut_assets = resolve_tutorial_assets_dir(workspace_root, fe_dir)
    app.state.tutorial_assets_dir = str(tut_assets) if tut_assets else ""
    if tut_assets is not None:
        app.mount("/tutorial_assets", StaticFiles(directory=str(tut_assets)), name="tutorial_assets")

    if fe_dir is not None:
        app.mount("/", NoCacheSpaStaticFiles(directory=str(fe_dir), html=True), name="frontend_override")
