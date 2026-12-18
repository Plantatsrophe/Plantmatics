"""Offline password-protected researcher profiles, scrypt hashing, sessions, and legacy migration."""

from __future__ import annotations

import base64
from datetime import datetime, timedelta, timezone
import hashlib
import hmac
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import threading
import time
from typing import Any, Dict, List, Optional

_USERNAME_RE = re.compile(r"^[a-zA-Z0-9][a-zA-Z0-9._-]{1,31}$")
_SAFE_SLUG_RE = re.compile(r"[^a-zA-Z0-9_-]+")
_SCRYPT_N = 16384
_SCRYPT_R = 8
_SCRYPT_P = 1
_SCRYPT_DKLEN = 32
_TRUSTED_TTL_DAYS = 30
_LEGACY_VAULT_FILES = (
    "credentials.vault.enc",
    "credentials.meta.json",
    "custom_portals.json",
    ".vault_machine_seed",
)


def _utc_now() -> datetime:
    return datetime.now(timezone.utc).replace(microsecond=0)


def _iso_now() -> str:
    return _utc_now().strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_json(path: Path, payload: Any, *, mode: int = 0o600) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.{secrets.token_hex(4)}.tmp"
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        os.chmod(tmp, mode)
    except OSError:
        pass
    os.replace(tmp, path)
    try:
        os.chmod(path, mode)
    except OSError:
        pass


def hash_password_scrypt(password: str) -> Dict[str, Any]:
    """Hash a researcher password offline using memory-hard scrypt and a 128-bit CSPRNG salt."""
    raw = str(password or "")
    if len(raw) < 4 or len(raw) > 128:
        raise ValueError("Password must be between 4 and 128 characters.")
    salt = secrets.token_bytes(16)
    dk = hashlib.scrypt(
        raw.encode("utf-8"),
        salt=salt,
        n=_SCRYPT_N,
        r=_SCRYPT_R,
        p=_SCRYPT_P,
        dklen=_SCRYPT_DKLEN,
    )
    return {
        "kdf": "scrypt",
        "n": _SCRYPT_N,
        "r": _SCRYPT_R,
        "p": _SCRYPT_P,
        "salt_b64": base64.b64encode(salt).decode("ascii"),
        "hash_b64": base64.b64encode(dk).decode("ascii"),
    }


def verify_password_scrypt(password: str, stored: Dict[str, Any]) -> bool:
    """Verify a password against a stored scrypt hash envelope in constant time."""
    try:
        salt = base64.b64decode(str(stored["salt_b64"]))
        expected = base64.b64decode(str(stored["hash_b64"]))
        dk = hashlib.scrypt(
            str(password or "").encode("utf-8"),
            salt=salt,
            n=int(stored.get("n") or _SCRYPT_N),
            r=int(stored.get("r") or _SCRYPT_R),
            p=int(stored.get("p") or _SCRYPT_P),
            dklen=len(expected),
        )
        return hmac.compare_digest(dk, expected)
    except Exception:
        return False


def _public_user_view(rec: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "user_id": str(rec["user_id"]),
        "username": str(rec["username"]),
        "display_name": str(rec.get("display_name") or rec["username"]),
        "curator_orcid": str(rec.get("curator_orcid") or ""),
        "herbarium_header": str(rec.get("herbarium_header") or ""),
        "theme": str(rec.get("theme") or "dark-hybrid"),
        "locale": str(rec.get("locale") or "en"),
        "last_active_study_id": str(rec.get("last_active_study_id") or ""),
        "created_at": str(rec.get("created_at") or ""),
        "last_login_at": str(rec.get("last_login_at") or ""),
    }


class UserProfileStore:
    """Thread-safe offline multi-user profile, password, and session manager for shared workstations."""

    def __init__(self, workspace_root: Path) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.auth_dir = self.workspace_root / "auth"
        self.users_root = self.workspace_root / "users"
        self.registry_path = self.auth_dir / "users_registry.json"
        self.sessions_path = self.auth_dir / "trusted_sessions.json"
        self._lock = threading.RLock()
        self._mem_sessions: Dict[str, Dict[str, Any]] = {}
        self._fail_counts: Dict[str, int] = {}

    def _read_registry(self) -> List[Dict[str, Any]]:
        if not self.registry_path.is_file():
            return []
        try:
            data = json.loads(self.registry_path.read_text(encoding="utf-8"))
            users = data.get("users") if isinstance(data, dict) else []
            return [u for u in users if isinstance(u, dict) and u.get("user_id")]
        except Exception:
            return []

    def _write_registry(self, users: List[Dict[str, Any]]) -> None:
        _atomic_write_json(
            self.registry_path,
            {"schema": "plantmatics.users_registry.v1", "users": users},
            mode=0o600,
        )

    def _read_trusted_sessions(self) -> Dict[str, Dict[str, Any]]:
        if not self.sessions_path.is_file():
            return {}
        try:
            data = json.loads(self.sessions_path.read_text(encoding="utf-8"))
            sess = data.get("sessions") if isinstance(data, dict) else {}
            return sess if isinstance(sess, dict) else {}
        except Exception:
            return {}

    def _write_trusted_sessions(self, sessions: Dict[str, Dict[str, Any]]) -> None:
        _atomic_write_json(
            self.sessions_path,
            {"schema": "plantmatics.trusted_sessions.v1", "sessions": sessions},
            mode=0o600,
        )

    def has_users(self) -> bool:
        with self._lock:
            return len(self._read_registry()) > 0

    def user_dir(self, user_id: str) -> Path:
        uid = _SAFE_SLUG_RE.sub("_", str(user_id or "").strip()).strip("_")
        if not uid:
            raise ValueError("Invalid user_id.")
        cand = (self.users_root / uid).resolve()
        if not cand.is_relative_to(self.users_root.resolve()):
            raise ValueError("User directory escapes workspace.")
        for sub in ("studies", "vault", "inbox"):
            (cand / sub).mkdir(parents=True, exist_ok=True)
        return cand

    def list_public_profiles(self) -> List[Dict[str, Any]]:
        with self._lock:
            return [_public_user_view(u) for u in self._read_registry()]

    def count_legacy_studies(self) -> int:
        legacy_dir = self.workspace_root / "studies"
        if not legacy_dir.is_dir():
            return 0
        count = 0
        for sub in legacy_dir.iterdir():
            if not sub.is_dir() or sub.name.startswith("_sandbox_"):
                continue
            meta_p = sub / "study.json"
            if meta_p.is_file():
                try:
                    rec = json.loads(meta_p.read_text(encoding="utf-8"))
                    if not rec.get("is_sandbox"):
                        count += 1
                except Exception:
                    continue
        return count

    def _migrate_legacy_to_user(self, user_id: str) -> int:
        legacy_studies = self.workspace_root / "studies"
        dest_studies = self.user_dir(user_id) / "studies"
        migrated = 0
        if legacy_studies.is_dir():
            for sub in sorted(legacy_studies.iterdir()):
                if not sub.is_dir() or sub.name.startswith("_sandbox_") or not (sub / "study.json").is_file():
                    continue
                try:
                    meta = json.loads((sub / "study.json").read_text(encoding="utf-8"))
                    if meta.get("is_sandbox"):
                        continue
                except Exception:
                    continue
                slug = sub.name
                dst = dest_studies / slug
                idx = 2
                while dst.exists():
                    slug = f"{sub.name}_{idx}"
                    dst = dest_studies / slug
                    idx += 1
                shutil.move(str(sub), str(dst))
                meta["study_id"] = slug
                meta["study_dir"] = str(dst)
                meta["exports_dir"] = str(dst / "exports")
                meta["db_path"] = str(dst / "plantmatics.sqlite")
                _atomic_write_json(dst / "study.json", meta, mode=0o644)
                migrated += 1

        legacy_vault = Path(os.environ.get("PLANTMATICS_VAULT_DIR") or (self.workspace_root / "vault"))
        user_vault = self.user_dir(user_id) / "vault"
        if legacy_vault.is_dir() and legacy_vault.resolve() != user_vault.resolve():
            if not (user_vault / "credentials.vault.enc").is_file():
                for fname in _LEGACY_VAULT_FILES:
                    src_f = legacy_vault / fname
                    if src_f.is_file():
                        shutil.copy2(src_f, user_vault / fname)
        return migrated

    def _issue_session(self, user_id: str, *, stay_signed_in: bool) -> str:
        tok = secrets.token_urlsafe(32)
        exp = (_utc_now() + timedelta(days=_TRUSTED_TTL_DAYS if stay_signed_in else 1)).strftime("%Y-%m-%dT%H:%M:%SZ")
        entry = {"user_id": user_id, "stay_signed_in": bool(stay_signed_in), "created_at": _iso_now(), "expires_at": exp}
        self._mem_sessions[tok] = entry
        if stay_signed_in:
            persisted = self._read_trusted_sessions()
            persisted[tok] = entry
            self._write_trusted_sessions(persisted)
        return tok

    def register_user(
        self,
        *,
        username: str,
        password: str,
        display_name: str = "",
        curator_orcid: str = "",
        herbarium_header: str = "",
        stay_signed_in: bool = False,
        migrate_existing_studies: bool = True,
    ) -> Dict[str, Any]:
        uname = str(username or "").strip()
        if not _USERNAME_RE.match(uname):
            raise ValueError("Username must be 2-32 characters (letters, digits, '.', '_', '-').")
        pw_env = hash_password_scrypt(password)
        with self._lock:
            users = self._read_registry()
            if any(str(u.get("username") or "").lower() == uname.lower() for u in users):
                raise ValueError(f"A researcher profile named '{uname}' already exists on this workstation.")
            is_first = len(users) == 0
            base_slug = _SAFE_SLUG_RE.sub("_", uname.lower()).strip("_")[:24] or "researcher"
            uid = f"{base_slug}_{secrets.token_hex(4)}"
            now = _iso_now()
            rec: Dict[str, Any] = {
                "user_id": uid,
                "username": uname,
                "display_name": str(display_name or uname).strip() or uname,
                "curator_orcid": str(curator_orcid or "").strip(),
                "herbarium_header": str(herbarium_header or "").strip(),
                "theme": "dark-hybrid",
                "locale": "en",
                "last_active_study_id": "",
                "password_hash": pw_env,
                "created_at": now,
                "last_login_at": now,
            }
            self.user_dir(uid)
            migrated = self._migrate_legacy_to_user(uid) if (is_first and migrate_existing_studies) else 0
            users.append(rec)
            self._write_registry(users)
            _atomic_write_json(self.user_dir(uid) / "profile.json", _public_user_view(rec), mode=0o600)
            token = self._issue_session(uid, stay_signed_in=stay_signed_in)
            return {
                "token": token,
                "stay_signed_in": bool(stay_signed_in),
                "user": _public_user_view(rec),
                "migrated_studies": migrated,
            }

    def login(self, *, username: str, password: str, stay_signed_in: bool = False) -> Dict[str, Any]:
        key = str(username or "").strip().lower()
        with self._lock:
            users = self._read_registry()
            hit = next(
                (u for u in users if str(u.get("username") or "").lower() == key or str(u.get("user_id") or "").lower() == key),
                None,
            )
            if hit is None or not verify_password_scrypt(password, hit.get("password_hash") or {}):
                fails = self._fail_counts.get(key, 0) + 1
                self._fail_counts[key] = fails
                if fails >= 5:
                    time.sleep(0.35)
                raise PermissionError("Invalid username or password.")
            self._fail_counts.pop(key, None)
            hit["last_login_at"] = _iso_now()
            self._write_registry(users)
            token = self._issue_session(str(hit["user_id"]), stay_signed_in=stay_signed_in)
            return {"token": token, "stay_signed_in": bool(stay_signed_in), "user": _public_user_view(hit)}

    def verify_session(self, token: Optional[str]) -> Optional[Dict[str, Any]]:
        tok = str(token or "").strip()
        if not tok:
            return None
        with self._lock:
            entry = self._mem_sessions.get(tok)
            if entry is None:
                persisted = self._read_trusted_sessions()
                entry = persisted.get(tok)
                if entry is not None:
                    self._mem_sessions[tok] = entry
            if not entry:
                return None
            exp_raw = str(entry.get("expires_at") or "")
            if exp_raw:
                try:
                    exp_dt = datetime.strptime(exp_raw, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
                    if _utc_now() > exp_dt:
                        self.logout(tok)
                        return None
                except ValueError:
                    pass
            uid = str(entry.get("user_id") or "")
            users = self._read_registry()
            hit = next((u for u in users if str(u.get("user_id")) == uid), None)
            return _public_user_view(hit) if hit else None

    def logout(self, token: Optional[str]) -> bool:
        tok = str(token or "").strip()
        if not tok:
            return False
        with self._lock:
            removed = self._mem_sessions.pop(tok, None) is not None
            persisted = self._read_trusted_sessions()
            if tok in persisted:
                persisted.pop(tok, None)
                self._write_trusted_sessions(persisted)
                removed = True
            return removed

    def _revoke_user_sessions(self, user_id: str, *, keep_token: Optional[str] = None) -> None:
        for t in [k for k, v in self._mem_sessions.items() if v.get("user_id") == user_id and k != keep_token]:
            self._mem_sessions.pop(t, None)
        persisted = self._read_trusted_sessions()
        changed = False
        for t in [k for k, v in persisted.items() if v.get("user_id") == user_id and k != keep_token]:
            persisted.pop(t, None)
            changed = True
        if changed:
            self._write_trusted_sessions(persisted)

    def update_profile(self, user_id: str, updates: Dict[str, Any]) -> Dict[str, Any]:
        allowed = {"display_name", "curator_orcid", "herbarium_header", "theme", "locale", "last_active_study_id"}
        with self._lock:
            users = self._read_registry()
            hit = next((u for u in users if str(u.get("user_id")) == user_id), None)
            if hit is None:
                raise FileNotFoundError("Researcher profile not found.")
            for k, v in updates.items():
                if k in allowed and v is not None:
                    hit[k] = str(v).strip()
            self._write_registry(users)
            pub = _public_user_view(hit)
            _atomic_write_json(self.user_dir(user_id) / "profile.json", pub, mode=0o600)
            return pub

    def change_password(
        self, user_id: str, current_password: str, new_password: str, *, keep_token: Optional[str] = None
    ) -> Dict[str, Any]:
        new_env = hash_password_scrypt(new_password)
        with self._lock:
            users = self._read_registry()
            hit = next((u for u in users if str(u.get("user_id")) == user_id), None)
            if hit is None or not verify_password_scrypt(current_password, hit.get("password_hash") or {}):
                raise PermissionError("Current password is incorrect.")
            hit["password_hash"] = new_env
            self._write_registry(users)
            self._revoke_user_sessions(user_id, keep_token=keep_token)
            return _public_user_view(hit)

    def delete_account(self, user_id: str, current_password: str) -> bool:
        with self._lock:
            users = self._read_registry()
            hit = next((u for u in users if str(u.get("user_id")) == user_id), None)
            if hit is None or not verify_password_scrypt(current_password, hit.get("password_hash") or {}):
                raise PermissionError("Current password is incorrect.")
            self._revoke_user_sessions(user_id)
            remaining = [u for u in users if str(u.get("user_id")) != user_id]
            self._write_registry(remaining)
            udir = (self.users_root / user_id).resolve()
            if udir.is_dir() and udir.is_relative_to(self.users_root.resolve()):
                shutil.rmtree(udir, ignore_errors=True)
            return True
