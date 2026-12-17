"""FastAPI router for Plantmatics application update checks, preferences, and SHA-256 staging."""

from __future__ import annotations

import os, signal, threading, time
from typing import Any, Dict, Optional
from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel
from plantmatics.packaging_tools.resumable_downloader import AirGappedNetworkError, ChecksumMismatchError

router = APIRouter(prefix="/api/v2/updates")


class UpdateCheckRequest(BaseModel):
    feed_url: Optional[str] = None


class UpdatePreferencesRequest(BaseModel):
    channel: Optional[str] = None
    auto_check: Optional[bool] = None
    auto_download: Optional[bool] = None
    feed_url: Optional[str] = None
    skipped_version: Optional[str] = None


class NativeShellInstallRequest(BaseModel):
    target_version: Optional[str] = None
    release_base_url: Optional[str] = None


@router.get("/status")
def api_updates_status(request: Request) -> Dict[str, Any]:
    return request.app.state.updater.get_status()


@router.post("/check")
def api_updates_check(request: Request, body: Optional[UpdateCheckRequest] = None) -> Dict[str, Any]:
    return request.app.state.updater.check_for_updates(feed_override_url=body.feed_url if body else None)


@router.post("/preferences")
def api_updates_preferences(request: Request, body: UpdatePreferencesRequest) -> Dict[str, Any]:
    try:
        return request.app.state.updater.update_preferences(**body.model_dump())
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/download")
def api_updates_download(request: Request) -> Dict[str, Any]:
    try:
        return request.app.state.updater.start_download()
    except AirGappedNetworkError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/apply")
def api_updates_apply(request: Request) -> Dict[str, Any]:
    try:
        return request.app.state.updater.apply_staged_update()
    except (ValueError, ChecksumMismatchError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/install-native-shell")
def api_updates_install_native_shell(request: Request, body: Optional[NativeShellInstallRequest] = None) -> Dict[str, Any]:
    try:
        return request.app.state.updater.start_native_shell_install(
            target_version=body.target_version if body else None,
            release_base_url=body.release_base_url if body else None,
        )
    except AirGappedNetworkError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    except (ValueError, ChecksumMismatchError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/shutdown-for-restart")
def api_updates_shutdown_for_restart(request: Request) -> Dict[str, Any]:
    if not request.app.state.updater.has_pending_update_handoff():
        raise HTTPException(status_code=409, detail="No verified pending update handoff exists on disk.")
    threading.Thread(target=lambda: (time.sleep(0.08), os._exit(0) if os.name == "nt" else os.kill(os.getpid(), signal.SIGTERM)), daemon=True).start()
    return {"shutting_down": True}
