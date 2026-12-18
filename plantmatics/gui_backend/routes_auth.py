"""FastAPI routes for offline password-protected researcher profiles and session management."""

from __future__ import annotations

from typing import Any, Dict, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel

from plantmatics.gui_backend.user_workspace_context import (
    clear_user_runtime_context,
    extract_user_token,
    get_authenticated_user,
    get_profile_store,
)

router = APIRouter(prefix="/api/v2/auth", tags=["auth"])


class RegisterRequest(BaseModel):
    username: str
    password: str
    display_name: str = ""
    curator_orcid: str = ""
    herbarium_header: str = ""
    stay_signed_in: bool = False
    migrate_existing_studies: bool = True


class LoginRequest(BaseModel):
    username: str
    password: str
    stay_signed_in: bool = False


class ProfileUpdateRequest(BaseModel):
    display_name: Optional[str] = None
    curator_orcid: Optional[str] = None
    herbarium_header: Optional[str] = None
    theme: Optional[str] = None
    locale: Optional[str] = None
    last_active_study_id: Optional[str] = None


class ChangePasswordRequest(BaseModel):
    current_password: str
    new_password: str


class DeleteAccountRequest(BaseModel):
    current_password: str


@router.get("/status")
def api_auth_status(request: Request) -> Dict[str, Any]:
    store = get_profile_store(request)
    user = get_authenticated_user(request)
    profiles = store.list_public_profiles()
    return {
        "has_users": len(profiles) > 0,
        "authenticated": user is not None,
        "active_user": user,
        "profiles": [
            {
                "user_id": p["user_id"],
                "username": p["username"],
                "display_name": p["display_name"],
                "herbarium_header": p["herbarium_header"],
                "last_login_at": p["last_login_at"],
            }
            for p in profiles
        ],
        "legacy_studies_count": store.count_legacy_studies() if len(profiles) == 0 else 0,
    }


@router.post("/register")
def api_auth_register(body: RegisterRequest, request: Request) -> Dict[str, Any]:
    store = get_profile_store(request)
    try:
        res = store.register_user(
            username=body.username,
            password=body.password,
            display_name=body.display_name,
            curator_orcid=body.curator_orcid,
            herbarium_header=body.herbarium_header,
            stay_signed_in=body.stay_signed_in,
            migrate_existing_studies=body.migrate_existing_studies,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return res


@router.post("/login")
def api_auth_login(body: LoginRequest, request: Request) -> Dict[str, Any]:
    store = get_profile_store(request)
    try:
        return store.login(
            username=body.username,
            password=body.password,
            stay_signed_in=body.stay_signed_in,
        )
    except PermissionError as exc:
        raise HTTPException(status_code=401, detail=str(exc)) from exc


@router.post("/logout")
def api_auth_logout(request: Request) -> Dict[str, Any]:
    store = get_profile_store(request)
    user = get_authenticated_user(request)
    tok = extract_user_token(request)
    revoked = store.logout(tok)
    if isinstance(user, dict) and user.get("user_id"):
        clear_user_runtime_context(request.app, str(user["user_id"]))
    return {"logged_out": True, "revoked": revoked}


@router.patch("/profile")
def api_auth_update_profile(body: ProfileUpdateRequest, request: Request) -> Dict[str, Any]:
    user = get_authenticated_user(request)
    if not isinstance(user, dict) or not user.get("user_id"):
        raise HTTPException(status_code=401, detail="Sign in to update your researcher profile.")
    store = get_profile_store(request)
    try:
        updated = store.update_profile(str(user["user_id"]), body.model_dump(exclude_unset=True))
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return {"user": updated}


@router.post("/change-password")
def api_auth_change_password(body: ChangePasswordRequest, request: Request) -> Dict[str, Any]:
    user = get_authenticated_user(request)
    if not isinstance(user, dict) or not user.get("user_id"):
        raise HTTPException(status_code=401, detail="Sign in to change your password.")
    store = get_profile_store(request)
    tok = extract_user_token(request)
    try:
        updated = store.change_password(
            str(user["user_id"]),
            body.current_password,
            body.new_password,
            keep_token=tok or None,
        )
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {"updated": True, "user": updated}


@router.post("/delete-account")
def api_auth_delete_account(body: DeleteAccountRequest, request: Request) -> Dict[str, Any]:
    user = get_authenticated_user(request)
    if not isinstance(user, dict) or not user.get("user_id"):
        raise HTTPException(status_code=401, detail="Sign in to delete your profile.")
    uid = str(user["user_id"])
    store = get_profile_store(request)
    try:
        store.delete_account(uid, body.current_password)
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc)) from exc
    clear_user_runtime_context(request.app, uid)
    return {"deleted": True, "user_id": uid}
