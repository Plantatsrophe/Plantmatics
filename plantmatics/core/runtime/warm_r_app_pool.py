"""Pipe-framed Warm-R RPC helpers and FastAPI app-scoped Warm-R pool manager.

Replaces the legacy 7-file disk spool per R invocation with a zero-disk
line-framed pipe protocol over the worker's existing stdin/stdout pipes, and
manages a hardware-adaptive desktop Warm-R daemon with 15-minute idle worker
eviction plus speculative 1-slot pre-warming strictly on >= 16 GB RAM hosts.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
import threading
import time
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.compute_profiles import load_compute_settings, resolve_compute_plan
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
from plantmatics.core.runtime.r_stage_os_transport import is_warm_r_endpoint_active, send_warm_r_rpc

logger = logging.getLogger("plantmatics.warm_r_app")


def sanitize_pipe_field(value: Any) -> str:
    """Escape CR/LF so single-line pipe fields stay strictly newline-safe."""
    return str(value or "").replace("\r", " ").replace("\n", " ")


def format_pipe_rpc_request(
    *,
    mode: str,
    entry_fn: str,
    cwd: str,
    script_path: str,
    done_token: str,
    cli_args: Sequence[str],
    managed_keys: Sequence[str],
    env_map: Mapping[str, str],
) -> str:
    """Serialize a Warm-R RPC frame directly for stdin without temporary files."""
    clean_args = [sanitize_pipe_field(a) for a in cli_args]
    keys = list(managed_keys) + [
        k for k in env_map if k not in managed_keys and "\n" not in k and "\n" not in str(env_map[k])
    ]
    env_pairs = [
        f"{sanitize_pipe_field(k)}={sanitize_pipe_field(env_map[k]) if k in env_map else '__UNSET__'}"
        for k in keys
    ]
    lines: List[str] = [
        "__PIPE_RPC__",
        sanitize_pipe_field(mode),
        sanitize_pipe_field(entry_fn if mode == "cli" else ""),
        sanitize_pipe_field(cwd),
        sanitize_pipe_field(script_path),
        sanitize_pipe_field(done_token),
        str(len(clean_args)),
        *clean_args,
        str(len(env_pairs)),
        *env_pairs,
    ]
    return "\n".join(lines) + "\n"


def read_pipe_rpc_response(stdout_stream: Any, jid: str, done_token: str) -> Tuple[Optional[int], str, str, bool]:
    """Read framed RC, stdout, and stderr blocks emitted by `r_stage_worker.R`."""
    meta_prefix = f"<<<PLANTMATICS_RPC_META_{jid}>>>:"
    out_start = f"<<<PLANTMATICS_RPC_OUT_{jid}>>>"
    err_start = f"<<<PLANTMATICS_RPC_ERR_{jid}>>>"
    rc_val: Optional[int] = None
    out_lines: List[str] = []
    err_lines: List[str] = []
    passthrough: List[str] = []
    section = "pre"

    while True:
        line = stdout_stream.readline()
        if not line:
            return None, "".join(out_lines), "".join(passthrough) + "".join(err_lines), False
        stripped = line.rstrip("\r\n")
        if stripped == done_token or done_token in stripped:
            break
        if stripped.startswith(meta_prefix):
            parts = stripped[len(meta_prefix):].split(":")
            try:
                rc_val = int(parts[0])
            except (ValueError, IndexError):
                rc_val = 1
            continue
        if stripped == out_start:
            section = "out"
            continue
        if stripped == err_start:
            section = "err"
            continue
        if section == "out":
            out_lines.append(line)
        elif section == "err":
            err_lines.append(line)
        else:
            passthrough.append(line)

    eff_rc = 0 if rc_val is None else rc_val
    return eff_rc, "".join(out_lines), "".join(passthrough) + "".join(err_lines), True


class AppWarmRManager:
    """App-scoped Warm-R daemon lifecycle with idle worker eviction and >= 16 GB pre-warming."""

    def __init__(
        self,
        workspace_root: Path,
        *,
        idle_ttl_sec: float = 900.0,
        min_prewarm_ram_gib: float = 16.0,
    ) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.idle_ttl_sec = max(60.0, float(idle_ttl_sec))
        self.min_prewarm_ram_gib = float(min_prewarm_ram_gib)
        self._lock = threading.Lock()
        self._daemon: Optional[Any] = None
        self._endpoint: str = ""
        self._stop_ev = threading.Event()
        self._watchdog: Optional[threading.Thread] = None
        self._prewarm_in_flight = False
        self._last_prewarm_ts = 0.0

    def _ensure_watchdog_locked(self) -> None:
        if self._watchdog is not None and self._watchdog.is_alive():
            return
        self._stop_ev.clear()

        def _loop() -> None:
            while not self._stop_ev.wait(timeout=60.0):
                with self._lock:
                    d = self._daemon
                if d is not None:
                    try:
                        d.pool.evict_idle(self.idle_ttl_sec)
                    except Exception:
                        pass

        self._watchdog = threading.Thread(target=_loop, name="pm_warmr_watchdog", daemon=True)
        self._watchdog.start()

    def get_or_start_endpoint(self) -> str:
        """Return the active app-scoped Warm-R socket/TCP endpoint, starting on demand."""
        if self._stop_ev.is_set() or os.environ.get("PLANTMATICS_NO_WARM_R") == "1" or not self.workspace_root.is_dir():
            return ""
        hw = detect_hardware_snapshot(storage_path=self.workspace_root)
        plan = resolve_compute_plan(hw, load_compute_settings())
        if not plan.warm_r_enabled or plan.warm_r_max_workers <= 0:
            return ""
        with self._lock:
            if self._daemon is not None and self._endpoint and is_warm_r_endpoint_active(self._endpoint):
                return self._endpoint
            from plantmatics.core.runtime.r_stage_daemon import WarmRStageDaemon

            self._daemon = WarmRStageDaemon(
                workspace_root=self.workspace_root,
                max_slots=max(1, plan.warm_r_max_workers),
                max_rss_gb=plan.warm_r_max_rss_gb,
                max_jobs=15,
            )
            self._endpoint = self._daemon.start()
            self._ensure_watchdog_locked()
            return self._endpoint

    def speculative_prewarm(self, *, stage_key: str = "step03", hw_override: Optional[Any] = None) -> Dict[str, Any]:
        """Trigger non-blocking 1-slot pre-warming strictly on machines with >= 16 GB RAM."""
        if self._stop_ev.is_set() or os.environ.get("PLANTMATICS_NO_WARM_R") == "1":
            return {"status": "skipped", "reason": "warm_r_disabled"}
        hw = hw_override if hw_override is not None else detect_hardware_snapshot(storage_path=self.workspace_root)
        if hw.total_ram_gib < self.min_prewarm_ram_gib:
            return {
                "status": "skipped",
                "reason": "below_16gb_ram_threshold",
                "total_ram_gib": hw.total_ram_gib,
            }
        plan = resolve_compute_plan(hw, load_compute_settings())
        if not plan.warm_r_enabled or plan.low_ram_streaming_mode:
            return {"status": "skipped", "reason": "low_ram_or_disabled"}

        now = time.monotonic()
        with self._lock:
            if self._prewarm_in_flight or (now - self._last_prewarm_ts) < 30.0:
                return {"status": "already_warm_or_warming", "stage_key": stage_key}
            self._prewarm_in_flight = True

        def _bg() -> None:
            try:
                if self._stop_ev.is_set() or not self.workspace_root.is_dir():
                    return
                ep = self.get_or_start_endpoint()
                if ep and not self._stop_ev.is_set():
                    send_warm_r_rpc(ep, {"action": "prewarm", "stage_key": stage_key}, timeout=45.0)
            except Exception as exc:
                logger.debug("Speculative Warm-R prewarm skipped: %s", exc)
            finally:
                with self._lock:
                    self._prewarm_in_flight = False
                    self._last_prewarm_ts = time.monotonic()

        threading.Thread(target=_bg, name="pm_warmr_prewarm", daemon=True).start()
        return {"status": "warming", "stage_key": stage_key, "total_ram_gib": hw.total_ram_gib}

    def status(self) -> Dict[str, Any]:
        with self._lock:
            d = self._daemon
            ep = self._endpoint
        if d is None or not ep:
            return {"active": False, "workers": 0, "idle_ttl_sec": self.idle_ttl_sec}
        pool_st = d.pool.stats() if hasattr(d.pool, "stats") else {}
        return {"active": True, "endpoint": ep, "idle_ttl_sec": self.idle_ttl_sec, **pool_st}

    def close(self) -> None:
        self._stop_ev.set()
        with self._lock:
            d = self._daemon
            self._daemon = None
            self._endpoint = ""
        if d is not None:
            try:
                d.stop()
            except Exception:
                pass
