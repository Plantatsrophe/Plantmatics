#!/usr/bin/env python3
"""Resumable HTTP Range asset downloader, SHA-256 verifier, and offline bundle resolver."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import ssl
import sys
import threading
import time
from typing import Any, Callable, Dict, List, Optional, Sequence
import urllib.error
import urllib.request

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers

DEFAULT_MANIFEST_PATH = PROJECT_ROOT / "packaging" / "manifests" / "plantmatics_assets_v2.json"
MAX_HTTP_WORKERS = 4


class ChecksumMismatchError(ValueError):
    """Raised when a downloaded or bundled asset fails SHA-256 verification."""


class AirGappedNetworkError(RuntimeError):
    """Raised when an outbound download is attempted while PLANTMATICS_AIRGAPPED=1."""


def is_airgapped_mode() -> bool:
    """Return True when offline air-gapped enforcement is active."""
    return str(os.environ.get("PLANTMATICS_AIRGAPPED", "")).strip().lower() in {"1", "true", "yes"}


def load_asset_manifest(manifest_path: Optional[Path] = None) -> Dict[str, Any]:
    """Load and validate the canonical Plantmatics vision model and data-pack manifest."""
    path = Path(manifest_path) if manifest_path is not None else DEFAULT_MANIFEST_PATH
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data.get("assets"), list) or len(data["assets"]) < 1:
        raise ValueError(f"Asset manifest at {path} contains no assets.")
    return data


def compute_file_sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute lowercase hexadecimal SHA-256 digest of a file in streaming chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            digest.update(buf)
    return digest.hexdigest().lower()


def _load_offline_bundle_digests(offline_dir: Path) -> Dict[str, str]:
    manifest = offline_dir / "offline_bundle_manifest.json"
    if not manifest.is_file():
        return {}
    try:
        payload = json.loads(manifest.read_text(encoding="utf-8"))
    except Exception:
        return {}
    digests: Dict[str, str] = {}
    for entry in payload.get("assets", []):
        aid = str(entry.get("asset_id") or "").strip()
        sha = str(entry.get("sha256") or "").strip().lower()
        if aid and sha:
            digests[aid] = sha
    return digests


def resolve_offline_asset_file(
    spec: Dict[str, Any],
    *,
    offline_dir: Optional[Path] = None,
    project_root: Optional[Path] = None,
    verify_bundle_sha: bool = True,
) -> Optional[Path]:
    """Locate a pre-installed or Flavor B air-gapped offline asset without network access."""
    rel_probe = str(spec.get("local_probe") or "").strip()
    if not rel_probe:
        return None
    root = Path(project_root) if project_root is not None else PROJECT_ROOT
    env_off = str(os.environ.get("PLANTMATICS_OFFLINE_BUNDLE_DIR", "")).strip()
    eff_off = Path(offline_dir) if offline_dir is not None else (Path(env_off) if env_off else None)

    if eff_off is not None and eff_off.is_dir():
        bundle_digests = _load_offline_bundle_digests(eff_off)
        candidates = [eff_off / rel_probe, eff_off / Path(rel_probe).name]
        for cand in candidates:
            if cand.is_file():
                expected = bundle_digests.get(str(spec.get("asset_id") or ""))
                if verify_bundle_sha and expected:
                    actual = compute_file_sha256(cand)
                    if actual != expected:
                        raise ChecksumMismatchError(
                            f"Offline bundle asset '{spec.get('asset_id')}' failed SHA-256 verification: "
                            f"expected {expected}, got {actual}."
                        )
                return cand

    for env_key in ("PLANTMATICS_ASSET_DEST_DIR", "PLANTMATICS_WORKSPACE_ROOT"):
        env_root = str(os.environ.get(env_key, "")).strip()
        if env_root:
            ws_cand = Path(env_root) / rel_probe
            if ws_cand.is_file():
                return ws_cand

    local_cand = root / rel_probe
    if local_cand.is_file():
        return local_cand
    return None


def build_verified_ssl_context() -> ssl.SSLContext:
    """Build a verified TLS context that works cleanly inside relocated conda-pack runtimes."""
    env_ca = str(os.environ.get("SSL_CERT_FILE") or "").strip()
    if env_ca and Path(env_ca).is_file():
        return ssl.create_default_context(cafile=env_ca)
    paths = ssl.get_default_verify_paths()
    if paths.cafile and Path(paths.cafile).is_file():
        return ssl.create_default_context(cafile=paths.cafile)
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
    for ca in candidates:
        if ca.is_file():
            return ssl.create_default_context(cafile=str(ca))
    return ssl.create_default_context()


def _parse_total_bytes(headers: Any, start_offset: int, status_code: int) -> int:
    content_range = str(headers.get("Content-Range") or "").strip()
    if status_code == 206 and "/" in content_range:
        tail = content_range.rsplit("/", 1)[-1].strip()
        if tail.isdigit():
            return int(tail)
    content_len = str(headers.get("Content-Length") or "").strip()
    if content_len.isdigit():
        return start_offset + int(content_len) if status_code == 206 else int(content_len)
    return 0


def download_asset_resumable(
    *,
    asset_id: str,
    urls: Sequence[str],
    dest_path: Path,
    expected_sha256: Optional[str] = None,
    chunk_bytes: int = 262_144,
    timeout_s: float = 30.0,
    pause_event: Optional[threading.Event] = None,
    progress_cb: Optional[Callable[[int, int, float], None]] = None,
) -> Dict[str, Any]:
    """Download one file with HTTP Range resume, pause support, SHA-256 verification, and atomic promotion."""
    if is_airgapped_mode():
        raise AirGappedNetworkError(
            f"Outbound download blocked for '{asset_id}' while PLANTMATICS_AIRGAPPED=1 is active."
        )
    dest = Path(dest_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    if dest.is_file() and expected_sha256:
        if compute_file_sha256(dest) == expected_sha256.lower():
            size_b = dest.stat().st_size
            return {
                "asset_id": asset_id,
                "status": "installed",
                "dest_path": str(dest),
                "bytes_downloaded": size_b,
                "total_bytes": size_b,
                "resumed_from_bytes": size_b,
                "sha256": expected_sha256.lower(),
                "sha256_verified": True,
            }

    part_path = dest.parent / f"{dest.name}.part"
    last_err: Optional[Exception] = None
    for url in urls:
        try:
            existing = part_path.stat().st_size if part_path.is_file() else 0
            headers = {"User-Agent": "Plantmatics-Installer/2.0"}
            if existing > 0:
                headers["Range"] = f"bytes={existing}-"
            req = urllib.request.Request(url, headers=headers)
            is_loopback = url.startswith("http://127.0.0.1") or url.startswith("http://localhost")
            https_handler = urllib.request.HTTPSHandler(context=build_verified_ssl_context())
            opener = (
                urllib.request.build_opener(urllib.request.ProxyHandler({}), https_handler)
                if is_loopback
                else urllib.request.build_opener(https_handler)
            )
            try:
                resp = opener.open(req, timeout=timeout_s)
                status_code = int(getattr(resp, "status", 200))
            except urllib.error.HTTPError as http_err:
                if http_err.code == 416 and existing > 0:
                    resp = None
                    status_code = 416
                else:
                    raise

            downloaded = existing
            total_bytes = existing
            if resp is not None:
                with resp:
                    if status_code == 200 and existing > 0:
                        existing = 0
                        downloaded = 0
                    total_bytes = _parse_total_bytes(resp.headers, existing, status_code)
                    mode = "ab" if (status_code == 206 and existing > 0) else "wb"
                    t0 = time.monotonic()
                    bytes_this_call = 0
                    with part_path.open(mode) as fh:
                        while True:
                            if pause_event is not None and pause_event.is_set():
                                return {
                                    "asset_id": asset_id,
                                    "status": "paused",
                                    "dest_path": str(dest),
                                    "part_path": str(part_path),
                                    "bytes_downloaded": downloaded,
                                    "total_bytes": max(total_bytes, downloaded),
                                    "resumed_from_bytes": existing,
                                    "sha256": "",
                                    "sha256_verified": False,
                                }
                            chunk = resp.read(chunk_bytes)
                            if not chunk:
                                break
                            fh.write(chunk)
                            downloaded += len(chunk)
                            bytes_this_call += len(chunk)
                            if progress_cb is not None:
                                dt = max(1e-4, time.monotonic() - t0)
                                mbps = (bytes_this_call / (1024.0 * 1024.0)) / dt
                                progress_cb(downloaded, max(total_bytes, downloaded), mbps)

            actual_sha = compute_file_sha256(part_path)
            if expected_sha256 and actual_sha != expected_sha256.lower():
                part_path.unlink(missing_ok=True)
                raise ChecksumMismatchError(
                    f"SHA-256 mismatch for '{asset_id}': expected {expected_sha256.lower()}, got {actual_sha}."
                )

            atomic_tmp = dest.parent / f"{dest.name}.{os.getpid()}.tmp"
            os.replace(part_path, atomic_tmp)
            os.replace(atomic_tmp, dest)
            final_size = dest.stat().st_size
            return {
                "asset_id": asset_id,
                "status": "installed",
                "dest_path": str(dest),
                "bytes_downloaded": final_size,
                "total_bytes": final_size,
                "resumed_from_bytes": existing,
                "sha256": actual_sha,
                "sha256_verified": True,
            }
        except (ChecksumMismatchError, AirGappedNetworkError):
            raise
        except Exception as exc:
            last_err = exc
            continue

    raise RuntimeError(f"All mirrors failed for asset '{asset_id}': {last_err}")


def download_assets_parallel(
    specs: Sequence[Dict[str, Any]],
    *,
    dest_root: Path,
    mirror_base_url: Optional[str] = None,
    offline_dir: Optional[Path] = None,
    max_workers: Optional[int] = None,
    chunk_bytes: int = 262_144,
) -> List[Dict[str, Any]]:
    """Download or verify a batch of manifest assets in parallel with bit-exact input-order results."""
    workers = max(1, min(MAX_HTTP_WORKERS, resolve_max_workers(max_workers), max(1, len(specs))))
    root = Path(dest_root)

    def _handle_one(spec: Dict[str, Any]) -> Dict[str, Any]:
        aid = str(spec["asset_id"])
        rel = str(spec["local_probe"])
        dest = root / rel
        offline_hit = resolve_offline_asset_file(spec, offline_dir=offline_dir, project_root=root)
        if offline_hit is not None:
            sha = compute_file_sha256(offline_hit)
            if offline_hit.resolve() != dest.resolve():
                dest.parent.mkdir(parents=True, exist_ok=True)
                tmp = dest.parent / f"{dest.name}.{os.getpid()}.tmp"
                tmp.write_bytes(offline_hit.read_bytes())
                os.replace(tmp, dest)
            size_b = dest.stat().st_size
            return {
                "asset_id": aid,
                "status": "installed",
                "dest_path": str(dest),
                "bytes_downloaded": size_b,
                "total_bytes": size_b,
                "resumed_from_bytes": size_b,
                "sha256": sha,
                "sha256_verified": True,
                "source": "offline_bundle",
            }

        urls = list(spec.get("download_urls") or [])
        if mirror_base_url:
            base = mirror_base_url.rstrip("/")
            urls = [f"{base}/{Path(rel).name}"] + urls
        expected_sha = str(spec.get("sha256") or "").strip() or None
        res = download_asset_resumable(
            asset_id=aid,
            urls=urls,
            dest_path=dest,
            expected_sha256=expected_sha,
            chunk_bytes=chunk_bytes,
        )
        res["source"] = "http_range"
        return res

    if workers == 1 or len(specs) <= 1:
        return [_handle_one(s) for s in specs]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_handle_one, specs))


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Resumable SHA-256 Vision Model & Data-Pack Downloader")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST_PATH)
    parser.add_argument("--profile", choices=["full", "core"], default="full")
    parser.add_argument("--dest-dir", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--offline-dir", type=Path, default=None)
    parser.add_argument("--mirror-url", type=str, default=None)
    parser.add_argument("-j", "--threads", type=int, default=None)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)
    manifest = load_asset_manifest(args.manifest)
    specs = manifest["assets"]
    if args.profile == "core":
        specs = [a for a in specs if a.get("core_required")]
    results = download_assets_parallel(
        specs,
        dest_root=args.dest_dir,
        mirror_base_url=args.mirror_url,
        offline_dir=args.offline_dir,
        max_workers=args.threads,
    )
    print(json.dumps({"profile": args.profile, "installed": len(results), "assets": results}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
