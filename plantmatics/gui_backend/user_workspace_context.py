"""Per-request user authentication middleware and isolated per-researcher workspace resolution."""

from __future__ import annotations

import os
from pathlib import Path
import threading
from typing import Any, Dict, Optional

from fastapi import FastAPI, Request, WebSocket
from fastapi.responses import JSONResponse

from plantmatics.core.errors import PlantmaticsError, classify_exception_to_error_spec
from plantmatics.core.security.credential_vault import CredentialVault, get_default_vault
from plantmatics.core.security.user_profiles import UserProfileStore

USER_TOKEN_HEADER = "x-plantmatics-user-token"
_PUBLIC_EXACT = frozenset({
    "/api/v2/health",
    "/api/v2/install/status",
    "/api/v2/updates/status",
    "/api/v2/ui/design-tokens",
    "/api/v2/ui/workspace-presets",
    "/api/v2/ui/recipes",
    "/api/v2/bauplans",
    "/api/v2/tutorials",
    "/api/v2/tutorials/screen-tours",
    "/api/v2/plugins/hub",
})
_PUBLIC_PREFIXES = ("/api/v2/auth/", "/tutorial_assets/")
_SESSION_ATTRS = ("active_study", "harvester_session", "morph_session", "ecology_session", "genomics_session")


def extract_user_token(conn: Request | WebSocket) -> str:
    """Extract the local researcher session token from header or query string."""
    hdr = str(conn.headers.get(USER_TOKEN_HEADER) or "").strip()
    if hdr:
        return hdr
    return str(conn.query_params.get("user_token") or "").strip()


def get_profile_store(app_or_req: Any) -> UserProfileStore:
    state = app_or_req.app.state if hasattr(app_or_req, "app") else app_or_req.state
    store = getattr(state, "user_profiles", None)
    if isinstance(store, UserProfileStore):
        return store
    store = UserProfileStore(Path(state.workspace_root))
    state.user_profiles = store
    return store


def get_authenticated_user(request: Request) -> Optional[Dict[str, Any]]:
    return getattr(request.state, "auth_user", None)


def get_user_key(request: Request) -> str:
    user = get_authenticated_user(request)
    return str(user["user_id"]) if isinstance(user, dict) and user.get("user_id") else "__legacy__"


def get_user_studies_root(request: Request) -> Path:
    """Return the authenticated researcher's isolated studies directory (or legacy root when no profiles exist)."""
    user = get_authenticated_user(request)
    if isinstance(user, dict) and user.get("user_id"):
        root = get_profile_store(request).user_dir(str(user["user_id"])) / "studies"
        root.mkdir(parents=True, exist_ok=True)
        return root
    env_dir = str(os.environ.get("PLANTMATICS_STUDIES_DIR", "")).strip()
    root = Path(env_dir).expanduser().resolve() if env_dir else (Path(request.app.state.workspace_root).resolve() / "studies")
    root.mkdir(parents=True, exist_ok=True)
    return root


def get_user_vault(request: Request) -> CredentialVault:
    """Return an isolated per-user AES-256-GCM CredentialVault when logged in, else machine default."""
    user = get_authenticated_user(request)
    if isinstance(user, dict) and user.get("user_id"):
        uid = str(user["user_id"])
        cache: Dict[str, CredentialVault] = getattr(request.app.state, "user_vaults", {})
        if uid not in cache:
            vdir = get_profile_store(request).user_dir(uid) / "vault"
            cache[uid] = CredentialVault(vault_dir=vdir, use_os_keyring=False)
            request.app.state.user_vaults = cache
        return cache[uid]
    v = getattr(request.app.state, "credential_vault", None)
    if isinstance(v, CredentialVault):
        return v
    v = get_default_vault()
    request.app.state.credential_vault = v
    return v


def get_user_inbox_dir(request: Request, bucket: str) -> Path:
    """Return study-scoped `inputs/<bucket>` if a study is active, else user-isolated inbox directory."""
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("study_dir"):
        out = Path(str(act["study_dir"])) / "inputs" / bucket
        out.mkdir(parents=True, exist_ok=True)
        return out
    user = get_authenticated_user(request)
    if isinstance(user, dict) and user.get("user_id"):
        out = get_profile_store(request).user_dir(str(user["user_id"])) / "inbox" / bucket
        out.mkdir(parents=True, exist_ok=True)
        return out
    out = Path(request.app.state.workspace_root).resolve() / "data" / f".{bucket}_inbox"
    out.mkdir(parents=True, exist_ok=True)
    return out


def _get_ctx_store(app: FastAPI) -> Dict[str, Dict[str, Any]]:
    ctx_map = getattr(app.state, "user_contexts", None)
    if not isinstance(ctx_map, dict):
        ctx_map = {}
        app.state.user_contexts = ctx_map
    return ctx_map


def _ensure_user_ctx(app: FastAPI, uid: str) -> Dict[str, Any]:
    ctx_map = _get_ctx_store(app)
    if uid not in ctx_map:
        ctx_map[uid] = {
            "active_study": None,
            "db_path": Path(getattr(app.state, "default_db_path", app.state.db_path)).resolve(),
            "harvester_session": None,
            "morph_session": None,
            "ecology_session": None,
            "genomics_session": None,
        }
    return ctx_map[uid]


def clear_user_runtime_context(app: FastAPI, user_id: str) -> None:
    """Reset a user's in-memory active study and modality sessions on logout/lock or account deletion."""
    ctx_map = _get_ctx_store(app)
    ctx_map.pop(user_id, None)
    if getattr(app.state, "_bound_user_key", None) == user_id:
        default_db = Path(getattr(app.state, "default_db_path", app.state.db_path)).resolve()
        app.state.active_study = None
        app.state.db_path = default_db
        if hasattr(app.state, "jobs"):
            app.state.jobs.db_path = default_db
        for attr in _SESSION_ATTRS:
            setattr(app.state, attr, None)
        app.state._bound_user_key = None


def _is_public_path(path: str) -> bool:
    if not path.startswith(("/api/", "/ws/")):
        return True
    if path in _PUBLIC_EXACT:
        return True
    return any(path.startswith(pfx) for pfx in _PUBLIC_PREFIXES)


def attach_user_auth_middleware(app: FastAPI) -> None:
    """Attach fail-closed per-user session verification and isolated app-state context swapping."""
    app.state.user_profiles = UserProfileStore(Path(app.state.workspace_root))
    app.state.user_contexts = {}
    app.state.user_vaults = {}
    app.state._ctx_lock = threading.RLock()
    app.state._bound_user_key = None

    @app.middleware("http")
    async def _user_profile_isolation_middleware(request: Request, call_next: Any) -> Any:
        if request.method == "OPTIONS":
            return await call_next(request)
        store = get_profile_store(request)
        tok = extract_user_token(request)
        user = store.verify_session(tok) if tok else None
        request.state.auth_user = user
        request.state.auth_token = tok

        path = request.url.path
        if store.has_users() and user is None and not _is_public_path(path):
            payload = classify_exception_to_error_spec(
                PlantmaticsError("PM-AUTH-402", "Sign in to your researcher profile to access studies and tools."),
                request_path=path,
                status_code=401,
            )
            return JSONResponse(status_code=401, content=payload)

        uid = str(user["user_id"]) if isinstance(user, dict) and user.get("user_id") else "__legacy__"
        with app.state._ctx_lock:
            prev_uid = getattr(app.state, "_bound_user_key", None)
            if prev_uid != uid:
                if prev_uid is not None:
                    prev_ctx = _ensure_user_ctx(app, prev_uid)
                    prev_ctx["db_path"] = Path(app.state.db_path).resolve()
                    for attr in _SESSION_ATTRS:
                        prev_ctx[attr] = getattr(app.state, attr, None)
                ctx = _ensure_user_ctx(app, uid)
                if uid != "__legacy__" or prev_uid is not None:
                    app.state.db_path = Path(ctx["db_path"]).resolve()
                    if hasattr(app.state, "jobs"):
                        app.state.jobs.db_path = app.state.db_path
                    for attr in _SESSION_ATTRS:
                        setattr(app.state, attr, ctx.get(attr))
                app.state._bound_user_key = uid
            if uid != "__legacy__":
                app.state.credential_vault = get_user_vault(request)

        resp = await call_next(request)

        with app.state._ctx_lock:
            if getattr(app.state, "_bound_user_key", None) == uid:
                ctx = _ensure_user_ctx(app, uid)
                ctx["db_path"] = Path(app.state.db_path).resolve()
                for attr in _SESSION_ATTRS:
                    ctx[attr] = getattr(app.state, attr, None)
        return resp
