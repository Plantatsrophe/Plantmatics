"""FastAPI routes for OS Credential Vault IUCN passphrases, CSP-safe remote media proxy, and streamed uploads."""

from __future__ import annotations

import hashlib
import ipaddress
import mimetypes
import os
from pathlib import Path
import re
import socket
from typing import Any, Dict, List, Optional
from urllib.parse import urlparse

from fastapi import APIRouter, HTTPException, Query, Request
from fastapi.responses import FileResponse
import httpx
from pydantic import BaseModel

from plantmatics.core.security.credential_vault import get_default_vault
from plantmatics.gui_backend.user_workspace_context import get_user_inbox_dir, get_user_studies_root, get_user_vault
from plantmatics.packaging_tools.resumable_downloader import is_airgapped_mode

router = APIRouter(prefix="/api/v2", tags=["security-io"])

_IUCN_VAULT_SERVICE = "iucn_locality_vault"
_MAX_REMOTE_IMAGE_BYTES = 35 * 1024 * 1024
_ALLOWED_BUCKETS = frozenset({"scans", "morph", "ecology", "genomics", "byo", "rocrate", "pmproj"})
_SAFE_NAME_RE = re.compile(r"[^A-Za-z0-9._-]+")


class VaultPassphraseUpdate(BaseModel):
    passphrase: str


def _get_vault(request: Request):
    return get_user_vault(request)


def resolve_vault_passphrase(request: Request, explicit: Optional[str] = None) -> Optional[str]:
    """Return explicit passphrase or fall back to the encrypted OS Credential Vault entry."""
    clean = str(explicit or "").strip()
    if clean and clean != "HerbariumVault#2027":
        return clean
    rec, _ = _get_vault(request).get_secret_record(_IUCN_VAULT_SERVICE)
    stored = str(rec.get("password") or rec.get("token") or "").strip()
    return stored or None


def _is_public_https_url(raw_url: str) -> str:
    url = str(raw_url or "").strip()
    parsed = urlparse(url)
    if parsed.scheme != "https" or not parsed.hostname:
        raise HTTPException(status_code=422, detail="Remote media proxy requires an https:// URL.")
    host = parsed.hostname.strip().lower()
    if host in {"localhost", "localhost.localdomain"} or host.endswith(".local"):
        raise HTTPException(status_code=403, detail="Loopback/local host blocked by remote media proxy.")
    try:
        ip_obj = ipaddress.ip_address(host)
        if not ip_obj.is_global:
            raise HTTPException(status_code=403, detail="Non-public IP blocked by remote media proxy.")
    except ValueError:
        try:
            infos = socket.getaddrinfo(host, parsed.port or 443, type=socket.SOCK_STREAM)
            for info in infos:
                ip_s = info[4][0]
                if not ipaddress.ip_address(ip_s).is_global:
                    raise HTTPException(status_code=403, detail="Private network address blocked by remote media proxy.")
        except HTTPException:
            raise
        except OSError:
            pass
    return url


def _remote_cache_dir(request: Request) -> Path:
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("study_dir"):
        base = Path(str(act["study_dir"])) / ".remote_media_cache"
    else:
        base = Path(request.app.state.workspace_root).resolve() / "data" / ".remote_media_cache"
    base.mkdir(parents=True, exist_ok=True)
    return base


def _fetch_remote_image_bytes(url: str) -> tuple[bytes, str]:
    with httpx.Client(follow_redirects=True, timeout=20.0) as client:
        with client.stream("GET", url, headers={"User-Agent": "PlantmaticsStudio/2.0"}) as resp:
            if resp.status_code != 200:
                raise HTTPException(status_code=502, detail=f"Upstream media server returned HTTP {resp.status_code}.")
            ctype = str(resp.headers.get("content-type") or "image/jpeg").split(";")[0].strip().lower()
            if not ctype.startswith("image/"):
                raise HTTPException(status_code=415, detail=f"Upstream media is not an image ({ctype}).")
            chunks: List[bytes] = []
            total = 0
            for chunk in resp.iter_bytes(chunk_size=65536):
                total += len(chunk)
                if total > _MAX_REMOTE_IMAGE_BYTES:
                    raise HTTPException(status_code=413, detail="Remote herbarium image exceeds 35 MB safety limit.")
                chunks.append(chunk)
            return b"".join(chunks), ctype


@router.get("/curator/vault-passphrase")
def api_get_vault_passphrase_status(request: Request) -> Dict[str, Any]:
    """Return non-secret status of the IUCN conservation locality vault passphrase."""
    st = _get_vault(request).get_status(_IUCN_VAULT_SERVICE)
    return st.to_dict()


@router.put("/curator/vault-passphrase")
def api_set_vault_passphrase(body: VaultPassphraseUpdate, request: Request) -> Dict[str, Any]:
    """Store IUCN locality vault passphrase inside OS Keychain / AES-256-GCM Credential Vault."""
    pw = str(body.passphrase or "").strip()
    if len(pw) < 8:
        raise HTTPException(status_code=422, detail="IUCN vault passphrase must be at least 8 characters.")
    if pw == "HerbariumVault#2027":
        raise HTTPException(status_code=422, detail="Refused legacy public placeholder passphrase; choose a unique passphrase.")
    st = _get_vault(request).set_credential(_IUCN_VAULT_SERVICE, password=pw)
    return st.to_dict()


@router.delete("/curator/vault-passphrase")
def api_delete_vault_passphrase(request: Request) -> Dict[str, Any]:
    """Delete stored IUCN locality vault passphrase from the encrypted Credential Vault."""
    st = _get_vault(request).delete_credential(_IUCN_VAULT_SERVICE)
    return st.to_dict()


@router.get("/media/remote-proxy")
def api_remote_media_proxy(request: Request, url: str = Query(..., min_length=10)) -> FileResponse:
    """Disk-cached HTTPS image proxy allowing strict localhost Tauri CSP to display live herbarium scans."""
    clean_url = _is_public_https_url(url)
    digest = hashlib.sha256(clean_url.encode("utf-8")).hexdigest()[:32]
    cache_dir = _remote_cache_dir(request)
    existing = next(cache_dir.glob(f"{digest}.*"), None)
    if existing is not None and existing.is_file():
        ctype = mimetypes.guess_type(existing.name)[0] or "image/jpeg"
        return FileResponse(str(existing), media_type=ctype, headers={"X-Plantmatics-Media-Cache": "HIT", "Cache-Control": "public, max-age=86400"})
    if is_airgapped_mode():
        raise HTTPException(status_code=503, detail="Remote herbarium image not cached locally and air-gapped mode is active.")
    blob, ctype = _fetch_remote_image_bytes(clean_url)
    ext = mimetypes.guess_extension(ctype) or ".jpg"
    if ext == ".jpe":
        ext = ".jpg"
    dst = cache_dir / f"{digest}{ext}"
    tmp = cache_dir / f"{digest}.{os.getpid()}.tmp"
    tmp.write_bytes(blob)
    os.replace(tmp, dst)
    return FileResponse(str(dst), media_type=ctype, headers={"X-Plantmatics-Media-Cache": "MISS", "Cache-Control": "public, max-age=86400"})


@router.post("/io/upload-stream")
async def api_upload_stream(
    request: Request,
    filename: str = Query("upload.bin"),
    bucket: str = Query("scans"),
    study_id: Optional[str] = Query(None),
) -> Dict[str, Any]:
    """Stream raw binary file bytes directly to disk in chunks (zero base64 OOM, zero extra deps)."""
    safe_bucket = bucket if bucket in _ALLOWED_BUCKETS else "scans"
    act = getattr(request.app.state, "active_study", None)
    if study_id:
        base_root = get_user_studies_root(request) / re.sub(r"[^a-zA-Z0-9_-]+", "_", study_id) / "inbox" / safe_bucket
    elif isinstance(act, dict) and act.get("study_dir") and safe_bucket != "pmproj":
        base_root = Path(str(act["study_dir"])) / "inputs" / safe_bucket
    else:
        base_root = get_user_inbox_dir(request, safe_bucket)
    base_root.mkdir(parents=True, exist_ok=True)
    raw_name = Path(filename or "upload.bin").name
    clean_name = _SAFE_NAME_RE.sub("_", raw_name).strip("._") or "upload.bin"
    dst = base_root / clean_name
    if dst.exists():
        stem, suf = dst.stem, dst.suffix
        idx = 2
        while (base_root / f"{stem}_{idx}{suf}").exists():
            idx += 1
        dst = base_root / f"{stem}_{idx}{suf}"
    tmp = base_root / f".{dst.name}.{os.getpid()}.tmp"
    total_bytes = 0
    with tmp.open("wb") as fh:
        async for chunk in request.stream():
            if chunk:
                fh.write(chunk)
                total_bytes += len(chunk)
    os.replace(tmp, dst)
    return {"bucket": safe_bucket, "path": str(dst), "paths": [str(dst)], "size_bytes": total_bytes}
