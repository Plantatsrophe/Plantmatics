"""Verified TLS CA bundle relocation and SSL context helpers for relocated desktop runtimes."""

from __future__ import annotations

import os
from pathlib import Path
import ssl
import sys
from typing import List, Optional


def _candidate_ca_paths() -> List[Path]:
    candidates: List[Path] = []
    for prefix_raw in (os.environ.get("CONDA_PREFIX"), sys.prefix):
        if prefix_raw:
            p = Path(prefix_raw)
            candidates.extend([
                p / "ssl" / "cacert.pem",
                p / "ssl" / "cert.pem",
                p / "Library" / "ssl" / "cacert.pem",
                p / "Library" / "ssl" / "cert.pem",
            ])
    try:
        import certifi  # type: ignore
        candidates.append(Path(certifi.where()))
    except Exception:
        pass
    return candidates


def resolve_ca_bundle_path() -> Optional[str]:
    """Return a valid CA bundle path for HTTPS verification inside relocated conda-pack runtimes."""
    env_ca = str(os.environ.get("SSL_CERT_FILE") or "").strip()
    if env_ca and Path(env_ca).is_file():
        return env_ca
    default_ca = ssl.get_default_verify_paths().cafile
    if default_ca and Path(default_ca).is_file():
        return default_ca
    for ca in _candidate_ca_paths():
        if ca.is_file():
            return str(ca)
    return None


def ensure_relocated_ca_bundle() -> None:
    """Ensure SSL_CERT_FILE / REQUESTS_CA_BUNDLE / CURL_CA_BUNDLE point to a valid CA store."""
    existing = str(os.environ.get("SSL_CERT_FILE") or "").strip()
    if existing and Path(existing).is_file():
        return
    default_ca = ssl.get_default_verify_paths().cafile
    if default_ca and Path(default_ca).is_file():
        return
    for ca in _candidate_ca_paths():
        if ca.is_file():
            ca_str = str(ca)
            os.environ["SSL_CERT_FILE"] = ca_str
            os.environ.setdefault("REQUESTS_CA_BUNDLE", ca_str)
            os.environ.setdefault("CURL_CA_BUNDLE", ca_str)
            return


def build_verified_ssl_context() -> ssl.SSLContext:
    """Build a verified TLS context that works cleanly inside relocated conda-pack runtimes."""
    ca_path = resolve_ca_bundle_path()
    if ca_path:
        return ssl.create_default_context(cafile=ca_path)
    return ssl.create_default_context()
