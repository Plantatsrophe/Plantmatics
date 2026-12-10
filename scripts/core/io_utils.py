"""Stdlib-only flat-path, atomic file I/O, text decoding, and HTTP GET helpers."""

from __future__ import annotations

import csv
import gzip
import io
import math
import os
import shutil
import sqlite3
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Iterable, Mapping, Optional, Sequence, Union

_ORIG_URLOPEN = urllib.request.urlopen
_HTTP_TLS = threading.local()


def _get_pooled_requests_session() -> Any:
    """Return a thread-local persistent requests.Session with HTTP keep-alive pooling, or None."""
    sess = getattr(_HTTP_TLS, "session", None)
    if sess is not None:
        return sess
    try:
        import requests
        sess = requests.Session()
        adapter = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
        sess.mount("http://", adapter)
        sess.mount("https://", adapter)
        _HTTP_TLS.session = sess
        return sess
    except Exception:
        return None

_NA_FLOAT_TOKENS = frozenset({"", "na", "n/a", "nan", "none", "null", "<na>", "nat"})


def clean_scalar_text(val: Any) -> str:
    """Normalize scalar values to single-spaced text; map missing/null tokens to empty string."""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    s = " ".join(str(val).split())
    return "" if s.lower() in _NA_FLOAT_TOKENS else s


def is_valid_gpkg(path: Union[str, Path], min_bytes: int = 4096) -> bool:
    """Return True when `path` is a non-trivial SQLite/GeoPackage file with a valid header."""
    p = Path(path)
    try:
        if not p.is_file() or p.stat().st_size < int(min_bytes):
            return False
        with p.open("rb") as fh:
            return fh.read(16) == b"SQLite format 3\x00"
    except OSError:
        return False


def ensure_flat_filename(path_or_name: Union[str, Path]) -> str:
    """Validate that `path_or_name` is a flat single filename with no directory traversal."""
    raw = str(path_or_name).strip()
    if not raw or "/" in raw or "\\" in raw or raw in {".", ".."} or Path(raw).name != raw:
        raise ValueError(f"Unsafe or non-flat filename: {path_or_name!r}")
    return raw


def to_text(payload: Union[bytes, bytearray, str]) -> str:
    """Decode raw bytes/bytearray payload as UTF-8 text with replacement, or return str as is."""
    if isinstance(payload, str):
        return payload
    if isinstance(payload, (bytes, bytearray)):
        return bytes(payload).decode("utf-8", errors="replace")
    return str(payload)


def atomic_write_bytes(path: Union[str, Path], data: bytes) -> Path:
    """Atomically write `data` to `path` via a sibling temporary file, fsync, and replace."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=str(target.parent),
        prefix=f".{target.stem}_",
        suffix=f"{target.suffix}.tmp",
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, target)
    except Exception:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass
        raise
    return target


def atomic_write_text(path: Union[str, Path], text: str, encoding: str = "utf-8") -> Path:
    """Atomically write string `text` to `path` encoded as `encoding`."""
    return atomic_write_bytes(path, (text or "").encode(encoding))


def atomic_write_csv_rows(
    path: Union[str, Path],
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, Any]],
) -> Path:
    """Atomically serialize row dictionaries with fixed `fieldnames` to UTF-8 CSV at `path`."""
    cols = list(fieldnames)
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows({k: ("" if row.get(k) is None else row.get(k)) for k in cols} for row in rows)
    return atomic_write_text(path, buf.getvalue())


def safe_finite_float(val: Any, *, positive_only: bool = False) -> Optional[float]:
    """Coerce `val` to a finite Python float, returning None for missing/boolean/non-finite inputs."""
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, str):
        s = val.strip().lower()
        if s in _NA_FLOAT_TOKENS:
            return None
        val = s
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(f):
        return None
    return None if (positive_only and f <= 0.0) else f


def get_env_dual(suffix: str, default: str = "") -> str:
    """Read `PLANTMATICS_<suffix>` with fallback to `PACKERA_<suffix>`."""
    clean = str(suffix).strip().lstrip("_")
    val = os.environ.get(f"PLANTMATICS_{clean}", "").strip() or os.environ.get(f"PACKERA_{clean}", "").strip()
    return val if val else default


def is_env_flag(suffix: str) -> bool:
    """Return True when dual `PLANTMATICS_<suffix>` / `PACKERA_<suffix>` is truthy (`1`, `true`, `yes`)."""
    return get_env_dual(suffix).lower() in {"1", "true", "yes"}


def load_dotenv_defaults(paths: Optional[Sequence[Path]] = None) -> None:
    """Load missing KEY=VALUE credentials from `.env` files without overriding active env vars."""
    if is_env_flag("SKIP_DOTENV"):
        return
    repo_root = Path(__file__).resolve().parents[2]
    for env_path in (tuple(paths) if paths is not None else (repo_root / ".env", Path.home() / ".env")):
        if not env_path.is_file():
            continue
        try:
            lines = env_path.read_text(encoding="utf-8", errors="ignore").splitlines()
        except OSError:
            continue
        for raw_line in lines:
            ln = raw_line.strip()
            if not ln or ln.startswith("#"):
                continue
            if ln.startswith("export "):
                ln = ln[7:].strip()
            if "=" in ln:
                k, v = (p.strip() for p in ln.split("=", 1))
                v = v[1:-1] if len(v) >= 2 and v[0] == v[-1] and v[0] in ("'", '"') else v
                if k and k not in os.environ:
                    os.environ[k] = v


class CrossHostAuthStripRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Strip Authorization and Cookie headers when HTTP redirects cross hostnames."""

    def redirect_request(self, req: Any, fp: Any, code: int, msg: str, headers: Any, newurl: str) -> Any:
        new_req = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new_req is not None and urllib.parse.urlparse(req.full_url).netloc.lower() != urllib.parse.urlparse(newurl).netloc.lower():
            for hdrs in (new_req.headers, new_req.unredirected_hdrs):
                for k in [k for k in hdrs if k.lower() in {"authorization", "cookie"}]:
                    hdrs.pop(k, None)
        return new_req


def open_sqlite_readonly(
    path: Union[str, Path],
    timeout: float = 5.0,
    row_factory: Any = None,
) -> sqlite3.Connection:
    """Open an existing SQLite database in read-only URI mode."""
    p = Path(path).resolve()
    conn = sqlite3.connect(f"file:{p.as_posix()}?mode=ro", uri=True, timeout=float(timeout))
    if row_factory is not None:
        conn.row_factory = row_factory
    return conn


def http_request_bytes(
    url: str,
    *,
    headers: Optional[Mapping[str, str]] = None,
    data: Optional[bytes] = None,
    timeout: float = 60.0,
    retries: int = 1,
    retry_backoff: float = 1.2,
    opener: Optional[urllib.request.OpenerDirector] = None,
    dest: Optional[Path] = None,
    strip_cross_host_auth: bool = False,
    user_agent: str = "Plantmatics/2.0 (UNC Herbarium NCU)",
    gunzip: bool = True,
) -> bytes:
    """Perform HTTP GET/POST with optional cross-host auth stripping, retries, streaming, and gunzip."""
    eff_opener = opener if opener is not None else (
        urllib.request.build_opener(CrossHostAuthStripRedirectHandler) if strip_cross_host_auth else None
    )
    open_fn = eff_opener.open if eff_opener is not None else urllib.request.urlopen
    req_headers: dict[str, str] = {"User-Agent": user_agent}
    if headers:
        req_headers.update({str(k): str(v) for k, v in headers.items()})
    use_pooled = (
        opener is None
        and not strip_cross_host_auth
        and urllib.request.urlopen is _ORIG_URLOPEN
        and str(url).startswith(("http://", "https://"))
    )
    sess = _get_pooled_requests_session() if use_pooled else None
    last_err: Optional[Exception] = None
    for attempt in range(max(1, int(retries))):
        try:
            if sess is not None:
                with sess.request("POST" if data is not None else "GET", url, data=data, headers=req_headers, timeout=timeout, stream=(dest is not None)) as r_resp:
                    if r_resp.status_code >= 400:
                        raise urllib.error.HTTPError(url, r_resp.status_code, r_resp.reason or "", r_resp.headers, None)  # type: ignore[arg-type]
                    if dest is not None:
                        with open(dest, "wb") as out:
                            for chunk in r_resp.iter_content(chunk_size=65536):
                                if chunk:
                                    out.write(chunk)
                        return b""
                    raw = r_resp.content
                return gzip.decompress(raw) if (gunzip and raw[:2] == b"\x1f\x8b") else raw
            req = urllib.request.Request(url, data=data, headers=req_headers, method="POST" if data is not None else "GET")
            with open_fn(req, timeout=timeout) as resp:
                if dest is not None:
                    with open(dest, "wb") as out:
                        shutil.copyfileobj(resp, out, length=65536)
                    return b""
                raw = resp.read()
            return gzip.decompress(raw) if (gunzip and raw[:2] == b"\x1f\x8b") else raw
        except Exception as exc:
            last_err = exc
            if (isinstance(exc, urllib.error.HTTPError) and exc.code not in (429, 500, 502, 503, 504)) or attempt >= retries - 1:
                raise
            time.sleep(retry_backoff * (2 ** attempt))
    raise last_err if last_err else RuntimeError(url)


def default_http_get(
    url: str,
    timeout: float = 30.0,
    user_agent: str = "Plantmatics/2.0 (UNC Herbarium NCU)",
    *,
    headers: Optional[Mapping[str, str]] = None,
    data: Optional[bytes] = None,
) -> bytes:
    """Perform a simple HTTP GET (or POST when `data` is given) returning raw response bytes."""
    return http_request_bytes(url, timeout=timeout, user_agent=user_agent, headers=headers, data=data, gunzip=False)


def resolve_bio_binary(
    name: str,
    aliases: Sequence[str] = (),
    *,
    which_fn: Any = None,
) -> Optional[str]:
    """Locate a bioinformatics binary in `PLANTMATICS_BIO_BIN_DIR`, `$PATH`, or `~/.local/share/plantmatics_bio/bin`."""
    candidates = [str(name).strip(), *(str(a).strip() for a in aliases)]
    candidates = [c for c in candidates if c]
    if not candidates:
        return None
    extra_dirs: list[Path] = []
    if env_dir := get_env_dual("BIO_BIN_DIR"):
        extra_dirs.append(Path(env_dir).expanduser())
    extra_dirs.append(Path.home() / ".local" / "share" / "plantmatics_bio" / "bin")
    finder = which_fn or shutil.which
    for cand in candidates:
        for bdir in extra_dirs:
            fp = bdir / cand
            if fp.is_file() and os.access(fp, os.X_OK):
                return str(fp)
        if hit := finder(cand):
            return str(hit)
    return None


