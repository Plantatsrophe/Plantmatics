"""Encrypted local API key vault (OS keychain + AES-256-GCM fallback) and custom portal store."""

from __future__ import annotations

import base64
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import getpass
import hashlib
import json
import os
from pathlib import Path
import platform
import secrets
import threading
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC

try:
    import keyring as _keyring_mod  # type: ignore[import-not-found]
except Exception:
    _keyring_mod = None

_VAULT_AAD = b"plantmatics.credential_vault.v2"
_KEYRING_SERVICE = "PlantmaticsStudio"
_VAULT_LOCK = threading.RLock()

SERVICE_ENV_MAP: Dict[str, Tuple[str, ...]] = {
    "specieslink": ("SPECIESLINK_API_KEY",),
    "tropicos": ("TROPICOS_API_KEY",),
    "bhl": ("BHL_API_KEY",),
    "gbif_downloads": ("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"),
    "symbiota_token": ("SYMBIOTA_API_TOKEN",),
    "ala_jwt": ("ALA_JWT_TOKEN",),
    "cvh_partner": ("CVH_API_KEY",),
}


@dataclass(frozen=True)
class CredentialStatus:
    """Safe, non-secret status summary returned to UI layers and logs."""

    service_id: str
    configured: bool
    storage_source: str
    masked_preview: str
    username_hint: str = ""
    verified: bool = False
    verified_at: Optional[str] = None
    last_error: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class CustomPortalEntry:
    """User-defined reusable digital herbarium endpoint persisted across studies."""

    portal_id: str
    name: str
    portal_type: str  # "symbiota" | "biocache" | "ipt_dwca" | "iiif_collection" | "custom_rest"
    base_url: str
    region_hint: str = "global"
    requires_token: bool = False
    enabled: bool = True
    created_at: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def mask_secret(secret: str) -> str:
    """Return a non-reversible preview string revealing at most the trailing 4 characters."""
    s = str(secret or "").strip()
    if not s:
        return ""
    if len(s) <= 4:
        return "••••"
    return f"••••{s[-4:]}"


def _derive_local_machine_passphrase(vault_dir: Path) -> bytes:
    """Derive a deterministic per-user/per-host key seed stored outside the repository."""
    key_file = vault_dir / ".vault_machine_seed"
    vault_dir.mkdir(parents=True, exist_ok=True)
    if key_file.is_file():
        seed_txt = key_file.read_text(encoding="utf-8").strip()
    else:
        seed_txt = secrets.token_hex(32)
        tmp = vault_dir / f".vault_machine_seed.{os.getpid()}.tmp"
        tmp.write_text(seed_txt, encoding="utf-8")
        try:
            os.chmod(tmp, 0o600)
        except OSError:
            pass
        os.replace(tmp, key_file)
        try:
            os.chmod(key_file, 0o600)
        except OSError:
            pass
    user_sig = f"{getpass.getuser()}@{platform.node()}:{seed_txt}"
    return hashlib.sha256(user_sig.encode("utf-8")).digest()


def _encrypt_payload(payload: Mapping[str, Any], seed_bytes: bytes) -> Dict[str, Any]:
    salt = os.urandom(16)
    nonce = os.urandom(12)
    kdf = PBKDF2HMAC(algorithm=hashes.SHA256(), length=32, salt=salt, iterations=120_000)
    key = kdf.derive(seed_bytes)
    plaintext = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ct = AESGCM(key).encrypt(nonce, plaintext, _VAULT_AAD)
    return {
        "schema": "plantmatics.credential_vault.v2",
        "kdf": "PBKDF2-SHA256",
        "iterations": 120_000,
        "salt_b64": base64.b64encode(salt).decode("ascii"),
        "nonce_b64": base64.b64encode(nonce).decode("ascii"),
        "ciphertext_b64": base64.b64encode(ct).decode("ascii"),
    }


def _decrypt_payload(envelope: Mapping[str, Any], seed_bytes: bytes) -> Dict[str, Any]:
    salt = base64.b64decode(str(envelope["salt_b64"]))
    nonce = base64.b64decode(str(envelope["nonce_b64"]))
    ct = base64.b64decode(str(envelope["ciphertext_b64"]))
    iters = int(envelope.get("iterations") or 120_000)
    kdf = PBKDF2HMAC(algorithm=hashes.SHA256(), length=32, salt=salt, iterations=iters)
    key = kdf.derive(seed_bytes)
    pt = AESGCM(key).decrypt(nonce, ct, _VAULT_AAD)
    parsed = json.loads(pt.decode("utf-8"))
    return parsed if isinstance(parsed, dict) else {}


def _atomic_write_json(path: Path, data: Any, *, mode: int = 0o600) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        os.chmod(tmp, mode)
    except OSError:
        pass
    os.replace(tmp, path)
    try:
        os.chmod(path, mode)
    except OSError:
        pass


class CredentialVault:
    """Thread-safe local credential vault supporting OS keyring, AES-256-GCM file, and env overrides."""

    def __init__(self, vault_dir: Optional[Path] = None, *, use_os_keyring: bool = True) -> None:
        default_dir = Path(os.environ.get("PLANTMATICS_VAULT_DIR") or (Path.home() / ".plantmatics"))
        self.vault_dir = Path(vault_dir) if vault_dir is not None else default_dir
        self.vault_file = self.vault_dir / "credentials.vault.enc"
        self.meta_file = self.vault_dir / "credentials.meta.json"
        self.custom_portals_file = self.vault_dir / "custom_portals.json"
        self._use_keyring = bool(use_os_keyring and _keyring_mod is not None and vault_dir is None)

    def _read_encrypted_store(self) -> Dict[str, Dict[str, str]]:
        if not self.vault_file.is_file():
            return {}
        try:
            env = json.loads(self.vault_file.read_text(encoding="utf-8"))
            seed = _derive_local_machine_passphrase(self.vault_dir)
            data = _decrypt_payload(env, seed)
            return {
                str(k): {str(fk): str(fv) for fk, fv in v.items()}
                for k, v in data.items()
                if isinstance(v, Mapping)
            }
        except Exception:
            return {}

    def _write_encrypted_store(self, data: Mapping[str, Mapping[str, str]]) -> None:
        seed = _derive_local_machine_passphrase(self.vault_dir)
        envelope = _encrypt_payload(data, seed)
        _atomic_write_json(self.vault_file, envelope, mode=0o600)

    def _read_meta(self) -> Dict[str, Dict[str, Any]]:
        if not self.meta_file.is_file():
            return {}
        try:
            raw = json.loads(self.meta_file.read_text(encoding="utf-8"))
            return raw if isinstance(raw, dict) else {}
        except Exception:
            return {}

    def _write_meta(self, meta: Mapping[str, Any]) -> None:
        _atomic_write_json(self.meta_file, meta, mode=0o600)

    def set_credential(
        self,
        service_id: str,
        *,
        api_key: str = "",
        username: str = "",
        password: str = "",
        email: str = "",
        token: str = "",
    ) -> CredentialStatus:
        """Persist credentials for `service_id` in OS keyring or AES-256-GCM local vault."""
        sid = str(service_id or "").strip().lower()
        if not sid:
            raise ValueError("service_id must be non-empty")
        record = {
            k: str(v).strip()
            for k, v in {
                "api_key": api_key,
                "username": username,
                "password": password,
                "email": email,
                "token": token,
            }.items()
            if str(v or "").strip()
        }
        if not record:
            raise ValueError(f"At least one credential field is required for '{sid}'.")

        storage_src = "encrypted_vault"
        with _VAULT_LOCK:
            stored_keyring = False
            if self._use_keyring and _keyring_mod is not None:
                try:
                    _keyring_mod.set_password(_KEYRING_SERVICE, sid, json.dumps(record))
                    stored_keyring = True
                    storage_src = "os_keychain"
                except Exception:
                    stored_keyring = False
            if not stored_keyring:
                store = self._read_encrypted_store()
                store[sid] = record
                self._write_encrypted_store(store)
            meta = self._read_meta()
            meta[sid] = {
                "storage_source": storage_src,
                "updated_at": _now_iso(),
                "verified": False,
                "verified_at": None,
                "last_error": "",
            }
            self._write_meta(meta)
        return self.get_status(sid)

    def get_secret_record(self, service_id: str) -> Tuple[Dict[str, str], str]:
        """Return `(secret_dict, storage_source)` for internal connector calls only."""
        sid = str(service_id or "").strip().lower()
        with _VAULT_LOCK:
            if self._use_keyring and _keyring_mod is not None:
                try:
                    raw = _keyring_mod.get_password(_KEYRING_SERVICE, sid)
                    if raw:
                        parsed = json.loads(raw)
                        if isinstance(parsed, dict) and parsed:
                            return {str(k): str(v) for k, v in parsed.items()}, "os_keychain"
                except Exception:
                    pass
            store = self._read_encrypted_store()
            if sid in store and store[sid]:
                return dict(store[sid]), "encrypted_vault"

        env_vars = SERVICE_ENV_MAP.get(sid, ())
        if sid == "gbif_downloads":
            u = os.environ.get("GBIF_USER", "").strip()
            p = os.environ.get("GBIF_PWD", "").strip()
            e = os.environ.get("GBIF_EMAIL", "").strip()
            if u and p:
                out = {"username": u, "password": p}
                if e:
                    out["email"] = e
                return out, "environment"
        else:
            for ev in env_vars:
                val = os.environ.get(ev, "").strip()
                if val:
                    return {"api_key": val, "token": val}, "environment"
        return {}, "none"

    def get_api_key(self, service_id: str) -> Optional[str]:
        """Return plaintext API key/token for internal HTTP requests, or None if absent."""
        rec, _ = self.get_secret_record(service_id)
        return rec.get("api_key") or rec.get("token") or None

    def mark_verification(self, service_id: str, *, verified: bool, error: str = "") -> CredentialStatus:
        sid = str(service_id or "").strip().lower()
        with _VAULT_LOCK:
            meta = self._read_meta()
            entry = dict(meta.get(sid) or {})
            entry["verified"] = bool(verified)
            entry["verified_at"] = _now_iso() if verified else entry.get("verified_at")
            entry["last_error"] = "" if verified else str(error or "")[:240]
            meta[sid] = entry
            self._write_meta(meta)
        return self.get_status(sid)

    def delete_credential(self, service_id: str) -> CredentialStatus:
        sid = str(service_id or "").strip().lower()
        with _VAULT_LOCK:
            if self._use_keyring and _keyring_mod is not None:
                try:
                    _keyring_mod.delete_password(_KEYRING_SERVICE, sid)
                except Exception:
                    pass
            store = self._read_encrypted_store()
            if sid in store:
                del store[sid]
                self._write_encrypted_store(store)
            meta = self._read_meta()
            if sid in meta:
                del meta[sid]
                self._write_meta(meta)
        return self.get_status(sid)

    def get_status(self, service_id: str) -> CredentialStatus:
        sid = str(service_id or "").strip().lower()
        rec, src = self.get_secret_record(sid)
        meta = self._read_meta().get(sid) or {}
        secret_primary = rec.get("api_key") or rec.get("token") or rec.get("password") or ""
        return CredentialStatus(
            service_id=sid,
            configured=bool(rec),
            storage_source=src,
            masked_preview=mask_secret(secret_primary) if rec else "",
            username_hint=rec.get("username", ""),
            verified=bool(meta.get("verified")) if rec else False,
            verified_at=meta.get("verified_at") if rec else None,
            last_error=str(meta.get("last_error") or "") if rec else "",
        )

    def list_all_statuses(self, service_ids: Sequence[str]) -> Dict[str, CredentialStatus]:
        return {sid: self.get_status(sid) for sid in service_ids}

    def list_secret_values(self) -> List[str]:
        """Collect active secret values solely for redaction filtering in logs/exports."""
        secrets_found: List[str] = []
        with _VAULT_LOCK:
            for rec in self._read_encrypted_store().values():
                for k in ("api_key", "password", "token"):
                    val = str(rec.get(k) or "").strip()
                    if len(val) >= 6:
                        secrets_found.append(val)
        return secrets_found

    # ---- Persistent Custom Herbarium Endpoints (non-secret metadata + optional vault token) ----

    def list_custom_portals(self) -> List[CustomPortalEntry]:
        with _VAULT_LOCK:
            if not self.custom_portals_file.is_file():
                return []
            try:
                rows = json.loads(self.custom_portals_file.read_text(encoding="utf-8"))
                return [
                    CustomPortalEntry(
                        portal_id=str(r["portal_id"]),
                        name=str(r["name"]),
                        portal_type=str(r["portal_type"]),
                        base_url=str(r["base_url"]),
                        region_hint=str(r.get("region_hint") or "global"),
                        requires_token=bool(r.get("requires_token", False)),
                        enabled=bool(r.get("enabled", True)),
                        created_at=str(r.get("created_at") or ""),
                    )
                    for r in (rows if isinstance(rows, list) else [])
                    if isinstance(r, Mapping) and r.get("portal_id") and r.get("base_url")
                ]
            except Exception:
                return []

    def upsert_custom_portal(self, entry: CustomPortalEntry, *, token: str = "") -> CustomPortalEntry:
        clean_url = str(entry.base_url or "").strip().rstrip("/")
        if not clean_url.startswith(("http://", "https://")):
            raise ValueError("Custom portal base_url must start with http:// or https://")
        pid = str(entry.portal_id or "").strip().lower()
        if not pid:
            raise ValueError("Custom portal_id must be non-empty")
        saved = CustomPortalEntry(
            portal_id=pid,
            name=str(entry.name or pid).strip(),
            portal_type=str(entry.portal_type or "symbiota").strip().lower(),
            base_url=clean_url,
            region_hint=str(entry.region_hint or "global").strip().lower(),
            requires_token=bool(entry.requires_token or bool(token.strip())),
            enabled=bool(entry.enabled),
            created_at=entry.created_at or _now_iso(),
        )
        with _VAULT_LOCK:
            current = [p for p in self.list_custom_portals() if p.portal_id != pid]
            current.append(saved)
            _atomic_write_json(self.custom_portals_file, [p.to_dict() for p in current], mode=0o600)
        if token.strip():
            self.set_credential(f"custom_{pid}", token=token.strip())
        return saved

    def delete_custom_portal(self, portal_id: str) -> bool:
        pid = str(portal_id or "").strip().lower()
        with _VAULT_LOCK:
            existing = self.list_custom_portals()
            kept = [p for p in existing if p.portal_id != pid]
            if len(kept) == len(existing):
                return False
            _atomic_write_json(self.custom_portals_file, [p.to_dict() for p in kept], mode=0o600)
        self.delete_credential(f"custom_{pid}")
        return True


def sanitize_secrets_in_text(text: str, vault: Optional[CredentialVault] = None) -> str:
    """Redact any stored API keys or passwords from logs or exported manifests."""
    out = str(text or "")
    v = vault or get_default_vault()
    for sec in v.list_secret_values():
        if sec in out:
            out = out.replace(sec, "[REDACTED_SECRET]")
    return out


_DEFAULT_VAULT: Optional[CredentialVault] = None


def get_default_vault() -> CredentialVault:
    global _DEFAULT_VAULT
    if _DEFAULT_VAULT is None:
        _DEFAULT_VAULT = CredentialVault()
    return _DEFAULT_VAULT
