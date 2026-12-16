"""Router registration and static asset / frontend override mounting for Plantmatics FastAPI."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

from fastapi import FastAPI
from fastapi.staticfiles import StaticFiles

from plantmatics.core.config.config import PROJECT_ROOT
from plantmatics.gui_backend.routes_compute import router as compute_router
from plantmatics.gui_backend.routes_curation_export import router as curation_export_router
from plantmatics.gui_backend.routes_diagnostics import router as diagnostics_router
from plantmatics.gui_backend.routes_ecology import router as ecology_router
from plantmatics.gui_backend.routes_genomics import router as genomics_router
from plantmatics.gui_backend.routes_harvester import router as harvester_router
from plantmatics.gui_backend.routes_maps import router as maps_router
from plantmatics.gui_backend.routes_morphometrics import router as morphometrics_router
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


def register_gui_routers_and_static(app: FastAPI, workspace_root: Path) -> None:
    """Attach all Plantmatics Studio API routers, tutorial assets, and optional updated SPA bundle."""
    for rtr in (
        compute_router,
        curation_export_router,
        diagnostics_router,
        ecology_router,
        genomics_router,
        harvester_router,
        maps_router,
        morphometrics_router,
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

    tut_assets = PROJECT_ROOT / "gui" / "public" / "tutorial_assets"
    if tut_assets.is_dir():
        app.mount("/tutorial_assets", StaticFiles(directory=str(tut_assets)), name="tutorial_assets")

    fe_dir = resolve_frontend_override_dir(workspace_root)
    app.state.frontend_override_dir = str(fe_dir) if fe_dir else ""
    if fe_dir is not None:
        app.mount("/", StaticFiles(directory=str(fe_dir), html=True), name="frontend_override")
