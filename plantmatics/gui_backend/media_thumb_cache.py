"""Disk-backed WebP thumbnail pyramid and automatic LRU eviction for study media.

Serves resized WebP/JPEG thumbnails (`< 20 KB` vs `25 MB` full scans) cached
under `<study_dir>/.thumb_cache/`, enforces configurable LRU size budgets
(`500 MB` default), and computes strong HTTP ETag hashes for 304 responses.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
import threading
from typing import Any, Dict, Tuple

_CACHE_LOCK = threading.Lock()
_SUPPORTED_THUMBS = frozenset({".jpg", ".jpeg", ".png", ".webp", ".tif", ".tiff"})


def thumb_cache_dir(study_dir: Path) -> Path:
    return Path(study_dir).resolve() / ".thumb_cache"


def compute_file_etag(path: Path) -> str:
    """Compute a fast strong-enough ETag from file inode, size, and mtime_ns."""
    st = path.stat()
    raw = f"{st.st_ino}:{st.st_size}:{st.st_mtime_ns}".encode("utf-8")
    return f'"{hashlib.sha256(raw).hexdigest()[:20]}"'


def enforce_thumb_cache_lru_cap(cache_dir: Path, max_mb: int = 500) -> Dict[str, Any]:
    """Evict least-recently-used thumbnails when `.thumb_cache/` exceeds `max_mb`."""
    if not cache_dir.is_dir():
        return {"evicted": 0, "total_bytes": 0}
    max_bytes = max(10, int(max_mb)) * 1024 * 1024
    entries = []
    total_bytes = 0
    for ent in cache_dir.iterdir():
        if not ent.is_file() or ent.name.endswith(".tmp"):
            continue
        try:
            st = ent.stat()
            entries.append((st.st_atime_ns, st.st_mtime_ns, st.st_size, ent))
            total_bytes += st.st_size
        except OSError:
            continue
    evicted = 0
    if total_bytes > max_bytes:
        entries.sort(key=lambda item: (item[0], item[1]))
        for _at, _mt, sz, fp in entries:
            if total_bytes <= int(max_bytes * 0.85):
                break
            try:
                fp.unlink(missing_ok=True)
                total_bytes -= sz
                evicted += 1
            except OSError:
                continue
    return {"evicted": evicted, "total_bytes": max(0, total_bytes)}


def get_thumb_cache_stats(study_dir: Path, max_mb: int = 500) -> Dict[str, Any]:
    """Return current thumbnail file count and disk footprint for Settings -> Compute."""
    cdir = thumb_cache_dir(study_dir)
    if not cdir.is_dir():
        return {"files": 0, "size_mb": 0.0, "max_mb": int(max_mb), "cache_dir": str(cdir)}
    n_files = 0
    total_bytes = 0
    for ent in cdir.iterdir():
        if ent.is_file() and not ent.name.endswith(".tmp"):
            try:
                total_bytes += ent.stat().st_size
                n_files += 1
            except OSError:
                continue
    return {
        "files": n_files,
        "size_mb": round(total_bytes / float(1024 * 1024), 2),
        "max_mb": int(max_mb),
        "cache_dir": str(cdir),
    }


def clear_thumb_cache(study_dir: Path) -> Dict[str, Any]:
    """Remove all cached thumbnails for a study directory cleanly."""
    cdir = thumb_cache_dir(study_dir)
    removed = 0
    freed_bytes = 0
    if cdir.is_dir():
        for ent in list(cdir.iterdir()):
            if ent.is_file():
                try:
                    freed_bytes += ent.stat().st_size
                    ent.unlink(missing_ok=True)
                    removed += 1
                except OSError:
                    continue
    return {"removed_files": removed, "freed_mb": round(freed_bytes / float(1024 * 1024), 2)}


def get_or_build_thumbnail(
    study_dir: Path,
    media_path: Path,
    *,
    width: int = 320,
    fmt: str = "webp",
    max_cache_mb: int = 500,
) -> Tuple[Path, str]:
    """Return `(thumbnail_path, media_type)` building and caching atomically on miss."""
    src = Path(media_path).resolve()
    if src.suffix.lower() not in _SUPPORTED_THUMBS:
        return src, "application/octet-stream"

    w_clamped = max(64, min(2048, int(width)))
    eff_fmt = "jpeg" if str(fmt).strip().lower() in {"jpg", "jpeg"} else "webp"
    ext = ".jpg" if eff_fmt == "jpeg" else ".webp"
    media_type = "image/jpeg" if eff_fmt == "jpeg" else "image/webp"

    st = src.stat()
    key_raw = f"{src}:{st.st_size}:{st.st_mtime_ns}:{w_clamped}:{eff_fmt}".encode("utf-8")
    digest = hashlib.sha256(key_raw).hexdigest()[:20]
    cdir = thumb_cache_dir(study_dir)
    dst = cdir / f"thumb_{digest}_w{w_clamped}{ext}"

    if dst.is_file() and dst.stat().st_size > 0:
        try:
            os.utime(dst, None)
        except OSError:
            pass
        return dst, media_type

    with _CACHE_LOCK:
        if dst.is_file() and dst.stat().st_size > 0:
            return dst, media_type
        cdir.mkdir(parents=True, exist_ok=True)
        try:
            from PIL import Image, ImageOps

            with Image.open(src) as im:
                im = ImageOps.exif_transpose(im)
                if im.mode not in ("RGB", "L"):
                    im = im.convert("RGB")
                ow, oh = im.size
                if ow > w_clamped:
                    nh = max(1, int(round(oh * (w_clamped / float(ow)))))
                    im = im.resize((w_clamped, nh), Image.Resampling.LANCZOS)
                tmp = cdir / f"{dst.name}.{os.getpid()}.tmp"
                if eff_fmt == "webp":
                    im.save(tmp, format="WEBP", quality=82, method=4)
                else:
                    im.save(tmp, format="JPEG", quality=84, optimize=True)
                os.replace(tmp, dst)
        except Exception:
            return src, "image/jpeg" if src.suffix.lower() in {".jpg", ".jpeg"} else "image/png"
        enforce_thumb_cache_lru_cap(cdir, max_mb=max_cache_mb)
    return dst, media_type


__all__ = (
    "compute_file_etag",
    "enforce_thumb_cache_lru_cap",
    "get_thumb_cache_stats",
    "clear_thumb_cache",
    "get_or_build_thumbnail",
)
