"""Plantmatics FastAPI + WebSocket backend for desktop Tauri v2 and remote SSH HPC attach."""

from __future__ import annotations

import asyncio
from contextlib import asynccontextmanager
import hmac
import os
from pathlib import Path
from typing import Any, AsyncIterator, Callable, Dict, List, Optional

from fastapi import FastAPI, HTTPException, Request, WebSocket, WebSocketDisconnect
from fastapi.exceptions import RequestValidationError
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from starlette.exceptions import HTTPException as StarletteHTTPException

from plantmatics.core.config.bauplan_registry import list_bauplan_profiles, resolve_bauplan_profile
from plantmatics.core.config.config import PROJECT_ROOT
from plantmatics.core.db.store.db import fetch_run_scoped_master_view_rows, get_db_connection
from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.core.errors import PlantmaticsError, classify_exception_to_error_spec
from plantmatics.core.runtime.warm_r_app_pool import AppWarmRManager
from plantmatics.gui_backend.job_runner import JobManager
from plantmatics.gui_backend.routes_compute import router as compute_router
from plantmatics.gui_backend.routes_curation_export import router as curation_export_router
from plantmatics.gui_backend.routes_diagnostics import router as diagnostics_router
from plantmatics.gui_backend.routes_ecology import router as ecology_router
from plantmatics.gui_backend.routes_genomics import router as genomics_router
from plantmatics.gui_backend.routes_harvester import router as harvester_router
from plantmatics.gui_backend.routes_morphometrics import router as morphometrics_router
from plantmatics.gui_backend.routes_projects import router as projects_router
from plantmatics.gui_backend.routes_studio_tutorials import router as studio_tutorials_router
from plantmatics.gui_backend.routes_synthesis_figures import router as synthesis_figures_router
from plantmatics.gui_backend.routes_type_designations import router as type_designations_router
from plantmatics.gui_backend.routes_updates import router as updates_router
from plantmatics.gui_backend.routes_vision_training import router as vision_training_router
from plantmatics.gui_backend.update_manager import AppUpdateManager
from plantmatics.gui_backend.ui_contracts import (
    DESIGN_TOKENS_SPEC,
    GOAL_RECIPES,
    WORKSPACE_PRESETS,
    build_voucher_evidence_pills,
    fetch_brushing_matrix_for_run,
)
from plantmatics.pipeline.dag.engine_dag_plan import build_dynamic_dag_plan


class ComposerPlanRequest(BaseModel):
    modalities: Optional[List[str]] = None
    start_step: int = 1
    skip_harvest: bool = False
    reuse_canonical_step02: bool = False
    target_genus: str = "Packera"
    target_family: Optional[str] = None
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    custom_overrides: Optional[Dict[str, Any]] = None


class JobLaunchRequest(BaseModel):
    run_id: Optional[str] = None
    study_id: Optional[str] = None
    modalities: Optional[List[str]] = None
    start_step: int = 1
    skip_harvest: bool = False
    threads: Optional[int] = None
    focal_taxon: str = ""
    taxa: Optional[List[str]] = None
    target_family: Optional[str] = None
    discover_complexes: bool = False
    geographic_scope: str = "auto"
    countries: Optional[List[str]] = None
    states_provinces: Optional[List[str]] = None
    tdwg_regions: Optional[List[str]] = None
    bbox: Optional[List[float]] = None
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    bench_traits_csv: str = ""
    demo: bool = False
    defer_figures: bool = False
    dry_run: bool = False
    harvester_config: Optional[Dict[str, Any]] = None
    custom_overrides: Optional[Dict[str, Any]] = None


def create_plantmatics_app(
    *,
    workspace_root: Path = PROJECT_ROOT,
    db_path: Optional[Path] = None,
    api_token: Optional[str] = None,
    job_executor: Optional[Callable[[Dict[str, Any], Callable[[Dict[str, Any]], None]], Dict[str, Any]]] = None,
) -> FastAPI:
    """Instantiate the Plantmatics FastAPI application for local desktop or SSH HPC attach."""
    eff_ws = Path(workspace_root).resolve()
    warm_r_mgr = AppWarmRManager(eff_ws, idle_ttl_sec=900.0, min_prewarm_ram_gib=16.0)

    @asynccontextmanager
    async def _lifespan(_app: FastAPI) -> AsyncIterator[None]:
        try:
            yield
        finally:
            warm_r_mgr.close()

    app = FastAPI(
        title="Plantmatics Backend",
        version=PLANTMATICS_VERSION,
        description="Cross-platform vascular-plant systematics API, curation ledger, and WebSocket job server.",
        lifespan=_lifespan,
    )
    eff_db = Path(db_path).resolve() if db_path else (eff_ws / "data" / "plantmatics.sqlite")
    eff_db.parent.mkdir(parents=True, exist_ok=True)
    get_db_connection(db_path=eff_db, init_schema=True).close()
    eff_token = str(api_token if api_token is not None else os.environ.get("PLANTMATICS_API_TOKEN", "")).strip()

    app.state.workspace_root = eff_ws
    app.state.default_db_path = eff_db
    app.state.db_path = eff_db
    app.state.active_study = None
    app.state.api_token = eff_token
    app.state.warm_r_manager = warm_r_mgr
    app.state.jobs = JobManager(eff_ws, db_path=eff_db, executor_fn=job_executor, warm_r_manager=warm_r_mgr)
    app.state.updater = AppUpdateManager(eff_ws, current_version=PLANTMATICS_VERSION)

    app.add_middleware(GZipMiddleware, minimum_size=1024)

    app.add_middleware(
        CORSMiddleware,
        allow_origins=[
            "tauri://localhost",
            "http://tauri.localhost",
            "https://tauri.localhost",
            "http://localhost:1420",
            "http://localhost:5173",
            "http://127.0.0.1:1420",
            "http://127.0.0.1:5173",
            "http://localhost:4173",
            "http://127.0.0.1:4173",
        ],
        allow_credentials=True,
        allow_methods=["*"],
        allow_headers=["*"],
    )

    @app.middleware("http")
    async def _bearer_auth_middleware(request: Request, call_next: Any) -> Any:
        tok = request.app.state.api_token
        if tok and request.url.path != "/api/v2/health":
            auth = request.headers.get("authorization", "")
            supplied = auth[7:].strip() if auth.lower().startswith("bearer ") else request.query_params.get("token", "")
            if not hmac.compare_digest(supplied, tok):
                payload = classify_exception_to_error_spec(
                    PlantmaticsError("PM-AUTH-401", "Unauthorized: invalid or missing Bearer token."),
                    request_path=request.url.path,
                )
                return JSONResponse(status_code=401, content=payload)
        return await call_next(request)

    @app.exception_handler(PlantmaticsError)
    async def _plantmatics_error_handler(request: Request, exc: PlantmaticsError) -> JSONResponse:
        payload = classify_exception_to_error_spec(exc, request_path=request.url.path)
        return JSONResponse(status_code=payload["http_status"], content=payload)

    @app.exception_handler(StarletteHTTPException)
    async def _http_exception_handler(request: Request, exc: StarletteHTTPException) -> JSONResponse:
        detail_str = exc.detail if isinstance(exc.detail, str) else str(exc.detail)
        payload = classify_exception_to_error_spec(
            exc,
            request_path=request.url.path,
            status_code=exc.status_code,
            detail_override=detail_str,
        )
        return JSONResponse(status_code=exc.status_code, content=payload)

    @app.exception_handler(RequestValidationError)
    async def _validation_error_handler(request: Request, exc: RequestValidationError) -> JSONResponse:
        errs = exc.errors()
        summary = "; ".join(f"{'.'.join(str(x) for x in e.get('loc', ()))}: {e.get('msg', 'invalid')}" for e in errs[:3])
        payload = classify_exception_to_error_spec(
            exc,
            request_path=request.url.path,
            status_code=422,
            detail_override=summary or "Malformed request payload.",
        )
        return JSONResponse(status_code=422, content=payload)

    @app.exception_handler(Exception)
    async def _unhandled_exception_handler(request: Request, exc: Exception) -> JSONResponse:
        payload = classify_exception_to_error_spec(exc, request_path=request.url.path, status_code=500)
        return JSONResponse(status_code=500, content=payload)

    @app.get("/api/v2/health")
    def api_health() -> Dict[str, Any]:
        return {
            "status": "ok",
            "version": PLANTMATICS_VERSION,
            "workspace_root": str(eff_ws),
            "db_path": str(eff_db),
            "auth_required": bool(eff_token),
            "remote_ssh_attach_supported": True,
        }

    @app.get("/api/v2/ui/design-tokens")
    def api_design_tokens() -> Dict[str, Any]:
        return DESIGN_TOKENS_SPEC

    @app.get("/api/v2/ui/workspace-presets")
    def api_workspace_presets() -> Dict[str, Any]:
        return {"presets": WORKSPACE_PRESETS}

    @app.get("/api/v2/ui/recipes")
    def api_goal_recipes() -> Dict[str, Any]:
        return {"recipes": GOAL_RECIPES}

    @app.get("/api/v2/bauplans")
    def api_list_bauplans() -> Dict[str, Any]:
        return {"bauplans": [p.to_dict() for p in list_bauplan_profiles()]}

    @app.post("/api/v2/composer/plan")
    def api_composer_plan(body: ComposerPlanRequest) -> Dict[str, Any]:
        try:
            plan = build_dynamic_dag_plan(
                modalities=body.modalities,
                start_step=body.start_step,
                skip_harvest=body.skip_harvest,
                reuse_canonical_step02=body.reuse_canonical_step02,
                custom_overrides=body.custom_overrides,
            )
            prof = resolve_bauplan_profile(
                bauplan_id=body.bauplan_id,
                target_genus=body.target_genus,
                target_family=body.target_family,
            )
        except (ValueError, KeyError) as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc

        eff_evo = prof.default_evolutionary_mode if body.evolutionary_mode == "auto" else body.evolutionary_mode
        return {
            "active_modalities": list(plan.active_modalities),
            "active_steps": list(plan.active_steps),
            "parallel_branches": [list(b) for b in plan.parallel_branches],
            "independent_evidence_count": plan.independent_evidence_count,
            "formal_species_split_eligible": plan.formal_species_split_eligible,
            "guardrail_policy": plan.guardrail_policy,
            "exploratory_custom_threshold": plan.exploratory_custom_threshold,
            "custom_threshold_overrides": plan.custom_threshold_overrides,
            "resolved_bauplan": prof.to_dict(),
            "resolved_evolutionary_mode": eff_evo,
        }

    @app.get("/api/v2/runs/{run_id}/brushing-matrix")
    def api_brushing_matrix(run_id: str, limit: int = 5000) -> Dict[str, Any]:
        return fetch_brushing_matrix_for_run(eff_db, run_id=run_id, limit=limit)

    @app.get("/api/v2/runs/{run_id}/vouchers/{catalog_number}/evidence")
    def api_voucher_evidence(run_id: str, catalog_number: str) -> Dict[str, Any]:
        conn = get_db_connection(eff_db)
        try:
            rows = fetch_run_scoped_master_view_rows(conn, run_id=run_id)
            match = next((r for r in rows if str(r.get("catalogNumber") or "") == catalog_number), None)
            if match is None:
                cur = conn.execute(
                    "SELECT catalogNumber, 0 AS plant_individual_id, species_standardized, institutionCode, "
                    "decimalLatitude, decimalLongitude, determiner_tier, type_status FROM vouchers WHERE catalogNumber = ?;",
                    (catalog_number,),
                )
                row_t = cur.fetchone()
                if row_t is None:
                    raise HTTPException(status_code=404, detail=f"Voucher '{catalog_number}' not found.")
                match = dict(zip([d[0] for d in cur.description], row_t))
        finally:
            conn.close()
        return build_voucher_evidence_pills(match)

    @app.post("/api/v2/jobs")
    def api_submit_job(body: JobLaunchRequest) -> Dict[str, Any]:
        try:
            build_dynamic_dag_plan(
                modalities=body.modalities,
                start_step=body.start_step,
                skip_harvest=body.skip_harvest,
                custom_overrides=body.custom_overrides,
            )
        except ValueError as exc:
            raise HTTPException(status_code=422, detail=str(exc)) from exc
        payload = body.model_dump()
        act_study = getattr(app.state, "active_study", None)
        if isinstance(act_study, dict) and act_study.get("db_path"):
            payload.setdefault("db_path", str(act_study["db_path"]))
            payload.setdefault("study_dir", str(act_study.get("study_dir") or ""))
            if not payload.get("taxa") and act_study.get("target_species"):
                payload["taxa"] = list(act_study["target_species"])
            if not payload.get("focal_taxon") and act_study.get("focal_taxon"):
                payload["focal_taxon"] = str(act_study["focal_taxon"])
            if not payload.get("discover_complexes") and act_study.get("auto_recruit_neighbors"):
                payload["discover_complexes"] = True
            if str(payload.get("geographic_scope") or "auto") == "auto" and act_study.get("geographic_scope"):
                payload["geographic_scope"] = str(act_study["geographic_scope"])
            for k in ("countries", "states_provinces", "tdwg_regions", "bbox"):
                if not payload.get(k) and act_study.get(k):
                    payload[k] = list(act_study[k])
            h_plan_p = Path(str(act_study.get("study_dir") or "")) / "harvester_plan.json"
            if h_plan_p.is_file():
                payload.setdefault("harvester_plan_path", str(h_plan_p))
        hsess = getattr(app.state, "harvester_session", None)
        if isinstance(hsess, dict) and not payload.get("harvester_config"):
            payload["harvester_config"] = {
                "target_genus": hsess.get("target_genus") or body.focal_taxon,
                "taxa": hsess.get("queried_taxa") or body.taxa or [],
                "portals": hsess.get("selected_portals"),
                "geographic_scope": hsess.get("geographic_scope") or body.geographic_scope,
            }
        gsess = getattr(app.state, "genomics_session", None)
        if isinstance(gsess, dict) and gsess.get("plan_path"):
            payload["genomics_plan_path"] = str(gsess["plan_path"])
            if gsess.get("paths"):
                payload["genomics_inputs"] = list(gsess["paths"])
        esess = getattr(app.state, "ecology_session", None)
        if isinstance(esess, dict) and esess.get("plan_path"):
            payload["ecology_plan_path"] = str(esess["plan_path"])
            if esess.get("paths"):
                payload["ecology_inputs"] = list(esess["paths"])
        msess = getattr(app.state, "morph_session", None)
        if isinstance(msess, dict) and msess.get("plan_path"):
            payload["morph_plan_path"] = str(msess["plan_path"])
            if msess.get("paths"):
                payload["morph_inputs"] = list(msess["paths"])
        return app.state.jobs.submit_job(payload)

    @app.get("/api/v2/jobs")
    def api_list_jobs() -> Dict[str, Any]:
        return {"jobs": app.state.jobs.list_jobs()}

    @app.get("/api/v2/jobs/{job_id}")
    def api_get_job(job_id: str) -> Dict[str, Any]:
        rec = app.state.jobs.get_job(job_id)
        if rec is None:
            raise HTTPException(status_code=404, detail=f"Job '{job_id}' not found.")
        return rec

    @app.websocket("/ws/v2/jobs/{job_id}")
    async def ws_job_stream(websocket: WebSocket, job_id: str) -> None:
        if eff_token:
            supplied = websocket.query_params.get("token", "")
            if not hmac.compare_digest(supplied, eff_token):
                await websocket.close(code=4401)
                return
        await websocket.accept()
        loop = asyncio.get_running_loop()
        backlog, queue = app.state.jobs.subscribe(job_id, loop)
        try:
            for ev in backlog:
                await websocket.send_json(ev)
                if ev.get("type") in {"completed", "failed"}:
                    return
            while True:
                ev = await asyncio.wait_for(queue.get(), timeout=30.0)
                await websocket.send_json(ev)
                if ev.get("type") in {"completed", "failed"}:
                    return
        except (WebSocketDisconnect, asyncio.TimeoutError):
            pass
        finally:
            app.state.jobs.unsubscribe(job_id, loop, queue)

    app.include_router(compute_router)
    app.include_router(curation_export_router)
    app.include_router(diagnostics_router)
    app.include_router(ecology_router)
    app.include_router(genomics_router)
    app.include_router(harvester_router)
    app.include_router(morphometrics_router)
    app.include_router(projects_router)
    app.include_router(studio_tutorials_router)
    app.include_router(synthesis_figures_router)
    app.include_router(type_designations_router)
    app.include_router(updates_router)
    app.include_router(vision_training_router)
    tut_assets = PROJECT_ROOT / "gui" / "public" / "tutorial_assets"
    if tut_assets.is_dir():
        app.mount("/tutorial_assets", StaticFiles(directory=str(tut_assets)), name="tutorial_assets")
    return app


def run_gui_backend_server(
    *,
    host: str = "127.0.0.1",
    port: int = 8765,
    workspace_root: Path = PROJECT_ROOT,
    db_path: Optional[Path] = None,
    api_token: Optional[str] = None,
) -> int:
    """Launch the local or remote SSH-attachable Uvicorn ASGI server."""
    import uvicorn

    app = create_plantmatics_app(workspace_root=workspace_root, db_path=db_path, api_token=api_token)
    uvicorn.run(app, host=host, port=int(port), log_level="info")
    return 0
