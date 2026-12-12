"""Cross-platform OS transport, RSS memory probes, PID liveness, and Rscript resolution for Warm-R pools.

Uses strictly Python's standard library (with optional `psutil` acceleration when present)
so Warm-R CLI dispatch retains < 25 ms startup overhead across Linux, macOS, and native Windows.
"""

from __future__ import annotations

import ctypes
import os
from pathlib import Path
import secrets
import shutil
import socket
import socketserver
import subprocess
import sys
import threading
import time
from typing import Any, Dict, List, Mapping, Optional, Tuple
from urllib.parse import parse_qs, urlparse


def supports_af_unix_server() -> bool:
    """Return True when the active OS and Python runtime support `UnixStreamServer` cleanly."""
    return (
        os.name != "nt"
        and hasattr(socket, "AF_UNIX")
        and hasattr(socketserver, "UnixStreamServer")
    )


def resolve_rscript_binary() -> Optional[str]:
    """Locate `Rscript` across PATH and standard Windows or macOS desktop install locations."""
    env_bin = os.environ.get("PLANTMATICS_RSCRIPT_BIN", "").strip()
    if env_bin and Path(env_bin).is_file():
        return str(Path(env_bin).resolve())
    for exe_name in ("Rscript", "Rscript.exe"):
        found = shutil.which(exe_name)
        if found:
            return found
    candidates: List[Path] = []
    if os.name == "nt":
        for prog_env in ("ProgramFiles", "ProgramW6432", "LOCALAPPDATA"):
            root = os.environ.get(prog_env, "").strip()
            if root:
                r_base = Path(root) / "R"
                if r_base.is_dir():
                    for r_dir in sorted(r_base.glob("R-*"), reverse=True):
                        candidates.append(r_dir / "bin" / "x64" / "Rscript.exe")
                        candidates.append(r_dir / "bin" / "Rscript.exe")
    elif sys.platform == "darwin":
        candidates.extend([
            Path("/Library/Frameworks/R.framework/Resources/bin/Rscript"),
            Path("/opt/homebrew/bin/Rscript"),
            Path("/usr/local/bin/Rscript"),
        ])
    for cand in candidates:
        if cand.is_file():
            return str(cand)
    return None


def pid_is_alive(pid: int) -> bool:
    """Check whether `pid` refers to a live OS process across Linux, macOS, and Windows."""
    if pid <= 1:
        return False
    if os.name == "nt":
        try:
            kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
            process_query_limited_info = 0x1000
            still_active = 259
            handle = kernel32.OpenProcess(process_query_limited_info, False, int(pid))
            if not handle:
                return False
            try:
                exit_code = ctypes.c_ulong(0)
                ok = kernel32.GetExitCodeProcess(handle, ctypes.byref(exit_code))
                return bool(ok and int(exit_code.value) == still_active)
            finally:
                kernel32.CloseHandle(handle)
        except Exception:
            return False
    try:
        os.kill(int(pid), 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


class _WinProcessMemoryCounters(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.c_ulong),
        ("PageFaultCount", ctypes.c_ulong),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def read_process_rss_bytes(pid: int) -> int:
    """Return resident set size (RSS / working set) in bytes for `pid` across Linux, macOS, and Windows."""
    if pid <= 1:
        return 0
    if sys.platform.startswith("linux"):
        try:
            for line in Path(f"/proc/{pid}/status").read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith("VmRSS:"):
                    parts = line.split()
                    if len(parts) >= 2:
                        return int(parts[1]) * 1024
        except OSError:
            return 0
    if "psutil" in sys.modules:
        try:
            psutil_mod = sys.modules["psutil"]
            return int(psutil_mod.Process(int(pid)).memory_info().rss)
        except Exception:
            pass
    if os.name == "nt":
        try:
            kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
            psapi = ctypes.windll.psapi  # type: ignore[attr-defined]
            handle = kernel32.OpenProcess(0x1000 | 0x0010, False, int(pid))
            if not handle:
                return 0
            try:
                pmc = _WinProcessMemoryCounters()
                pmc.cb = ctypes.sizeof(_WinProcessMemoryCounters)
                if psapi.GetProcessMemoryInfo(handle, ctypes.byref(pmc), pmc.cb):
                    return int(pmc.WorkingSetSize)
            finally:
                kernel32.CloseHandle(handle)
        except Exception:
            return 0
        return 0
    try:
        proc = subprocess.run(
            ["ps", "-o", "rss=", "-p", str(int(pid))],
            capture_output=True,
            text=True,
            timeout=1.5,
            check=False,
        )
        raw_kb = proc.stdout.strip()
        if proc.returncode == 0 and raw_kb.isdigit():
            return int(raw_kb) * 1024
    except Exception:
        pass
    return 0


def default_warm_r_endpoint(transport: Optional[str] = None) -> str:
    """Build a platform-appropriate default Warm-R endpoint (`AF_UNIX` path or `tcp://127.0.0.1:0?token=...`)."""
    req_mode = (transport or os.environ.get("PLANTMATICS_WARM_R_TRANSPORT", "")).strip().lower()
    if req_mode == "tcp" or not supports_af_unix_server():
        tok = secrets.token_hex(16)
        return f"tcp://127.0.0.1:0?token={tok}"
    tmp_base = Path(os.environ.get("TMPDIR", "/tmp"))
    return str(tmp_base / f"plantmatics_warm_r_{os.getpid()}_{int(time.time() * 1000) % 100000}.sock")


def parse_warm_r_endpoint(endpoint: str) -> Tuple[str, Any, Optional[str]]:
    """Parse an endpoint string into `('tcp', (host, port), token)` or `('unix', sock_path, None)`."""
    ep = str(endpoint or "").strip()
    if ep.startswith("tcp://"):
        parsed = urlparse(ep)
        host = parsed.hostname or "127.0.0.1"
        port = int(parsed.port or 0)
        qs = parse_qs(parsed.query or "")
        tok_list = qs.get("token") or []
        token = str(tok_list[0]).strip() if tok_list and str(tok_list[0]).strip() else None
        return "tcp", (host, port), token
    return "unix", ep, None


def is_warm_r_endpoint_active(endpoint: str) -> bool:
    """Return True when `endpoint` is a configured TCP URI with a non-zero port or an existing Unix socket file."""
    ep = str(endpoint or "").strip()
    if not ep:
        return False
    kind, addr, _tok = parse_warm_r_endpoint(ep)
    if kind == "tcp":
        _host, port = addr
        return int(port) > 0
    return Path(str(addr)).exists()


class _TcpWarmRServer(socketserver.ThreadingMixIn, socketserver.TCPServer):
    daemon_threads = True
    allow_reuse_address = True

    def __init__(
        self,
        addr: Tuple[str, int],
        pool: Any,
        stop_event: threading.Event,
        auth_token: Optional[str],
        handler_cls: Any,
    ) -> None:
        self.pool = pool
        self.stop_event = stop_event
        self.auth_token = auth_token
        super().__init__(addr, handler_cls)


def build_warm_r_server(
    endpoint: str,
    pool: Any,
    stop_event: threading.Event,
    handler_cls: Any,
) -> Tuple[socketserver.BaseServer, str]:
    """Instantiate either a POSIX `UnixStreamServer` or an authenticated loopback `TCPServer`."""
    kind, addr, token = parse_warm_r_endpoint(endpoint)
    if kind == "tcp" or not supports_af_unix_server():
        if kind != "tcp":
            host, port, token = "127.0.0.1", 0, secrets.token_hex(16)
        else:
            host, port = addr
            token = token or secrets.token_hex(16)
        srv = _TcpWarmRServer((host, int(port)), pool, stop_event, token, handler_cls)
        bound_host, bound_port = srv.server_address[:2]
        return srv, f"tcp://{bound_host}:{int(bound_port)}?token={token}"

    sock_path = str(addr)
    Path(sock_path).parent.mkdir(parents=True, exist_ok=True)
    Path(sock_path).unlink(missing_ok=True)

    class _UnixWarmRServer(socketserver.ThreadingMixIn, socketserver.UnixStreamServer):  # type: ignore[attr-defined]
        daemon_threads = True
        allow_reuse_address = True

        def __init__(self) -> None:
            self.pool = pool
            self.stop_event = stop_event
            self.auth_token: Optional[str] = None
            super().__init__(sock_path, handler_cls)

    u_srv = _UnixWarmRServer()
    try:
        os.chmod(sock_path, 0o600)
    except OSError:
        pass
    return u_srv, sock_path


def send_warm_r_rpc(endpoint: str, payload: Mapping[str, Any], timeout: float = 3600.0) -> Dict[str, Any]:
    """Send one newline-delimited JSON RPC request over `AF_UNIX` or authenticated loopback TCP."""
    import json

    kind, addr, token = parse_warm_r_endpoint(endpoint)
    req_dict = dict(payload)
    if token and "token" not in req_dict:
        req_dict["token"] = token
    wire = (json.dumps(req_dict) + "\n").encode("utf-8")

    if kind == "tcp":
        host, port = addr
        sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        try:
            sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        except OSError:
            pass
        target: Any = (host, int(port))
    else:
        sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)  # type: ignore[attr-defined]
        target = str(addr)

    with sock:
        sock.settimeout(timeout)
        sock.connect(target)
        sock.sendall(wire)
        chunks: List[bytes] = []
        while True:
            buf = sock.recv(65536)
            if not buf:
                break
            chunks.append(buf)
            if b"\n" in buf:
                break
    return json.loads(b"".join(chunks).decode("utf-8"))
