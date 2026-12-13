#!/usr/bin/env python3
"""Run-scoped cross-platform Warm-R Stage Worker Pool and CLI dispatcher.

Supports POSIX `AF_UNIX` sockets on Linux and macOS alongside authenticated
loopback TCP (`tcp://127.0.0.1:<port>?token=<hex>`) on native Windows (or via
`PLANTMATICS_WARM_R_TRANSPORT=tcp`). Relies strictly on Python's standard
library so `exec` subcommand dispatch incurs < 25 ms startup overhead.
Automatically recycles workers exceeding `max_rss_gb` (default 4.5 GB) or
`max_jobs` (default 15) and shuts down 100% of workers on exit, SIGINT,
SIGTERM, or parent-PID death unless `--keep-warm-r` is set.
"""

from __future__ import annotations

import argparse
import atexit
import hmac
import json
import os
from pathlib import Path
import signal
import socketserver
import subprocess
import sys
import threading
import time
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.runtime.r_stage_os_transport import (
    build_warm_r_server, default_warm_r_endpoint, is_warm_r_endpoint_active,
    parse_warm_r_endpoint, pid_is_alive, read_process_rss_bytes,
    resolve_rscript_binary, send_warm_r_rpc,
)
from plantmatics.core.runtime.warm_r_app_pool import format_pipe_rpc_request, read_pipe_rpc_response

WORKER_R_PATH = Path(__file__).resolve().parent / "r_stage_worker.R"

STAGE_DISPATCH_MAP: Dict[str, Tuple[str, str, str]] = {
    "03_fourier_extractor.R": ("step03", "plantmatics/morphometrics/efa_ect/03_fourier_extractor.R", "run_fourier_extraction"),
    "04_gmm_morphotools.R": ("step04", "plantmatics/morphometrics/gmm_cda/04_gmm_morphotools.R", "run_gmm_morphotools_pipeline"),
    "05_multimodal_spatial_rf.R": ("step05", "plantmatics/ecology/niche_and_sdm/05_multimodal_spatial_rf.R", "main"),
    "06_genomic_phylogenomics.R": ("step06", "plantmatics/genomics/phylo/06_genomic_phylogenomics.R", "main"),
    "07_triage_dashboard_synthesis.R": ("step07", "plantmatics/synthesis/triage/07_triage_dashboard_synthesis.R", "main"),
    "step07_lineage_diagnosability.R": ("stage06_diag", "plantmatics/synthesis/discovery/step07_lineage_diagnosability.R", "main_stage06_diagnosability"),
    "step07_orphan_swarm_discovery.R": ("orphan_swarm", "plantmatics/synthesis/discovery/step07_orphan_swarm_discovery.R", "main_orphan_swarm_discovery"),
    "step07_orphan_swarm_figures.R": ("orphan_swarm_figs", "plantmatics/figures/synth_plates/step07_orphan_swarm_figures.R", "main_orphan_swarm_figures"),
    "step07_delimited_range_maps.R": ("delimited_range_maps", "plantmatics/figures/synth_plates/step07_delimited_range_maps.R", "main_delimited_range_maps"),
    "regenerate_stage_r_figures.R": ("regen_figs", "plantmatics/figures/shared/regenerate_stage_r_figures.R", "main_regen"),
}

MANAGED_ENV_KEYS: Tuple[str, ...] = (
    "PLANTMATICS_DB_PATH", "PLANTMATICS_RUN_DIR", "PLANTMATICS_GENOMICS_DIR", "PLANTMATICS_GENOMICS_PLAN", "PLANTMATICS_GENOMICS_INPUTS", "PLANTMATICS_ECOLOGY_PLAN", "PLANTMATICS_ECOLOGY_INPUTS", "PLANTMATICS_MORPH_PLAN", "PLANTMATICS_MORPH_INPUTS",
    "PLANTMATICS_SKIP_FIGURES", "PLANTMATICS_DEFER_FIGURES", "PLANTMATICS_FORCE_SKIP_FIGURES",
    "PLANTMATICS_ALLOW_SINK_PARALLEL", "PLANTMATICS_DEMO_MODE", "PLANTMATICS_MAX_WORKERS",
    "PLANTMATICS_R_MAX_WORKERS", "PLANTMATICS_MAX_MEMORY_GB", "PLANTMATICS_LOW_RAM_STREAMING",
    "PLANTMATICS_ONNX_PROVIDER", "PLANTMATICS_AUTO_OOM_BACKOFF", "PLANTMATICS_COMPUTE_PRESET",
    "PLANTMATICS_IN_FORK_WORKER", "PLANTMATICS_R_PARALLEL_BACKEND", "PLANTMATICS_CYTOLOGY_DIR",
    "PLANTMATICS_STAGE2_UNIFORM_PRIOR", "PLANTMATICS_GMM_BOOT_B", "PLANTMATICS_COALESCENT_BOOT_CAP",
    "PLANTMATICS_M_NULL_B", "PLANTMATICS_SKIP_IQTREE2", "PLANTMATICS_SKIP_BPP",
    "PLANTMATICS_SKIP_DSUITE", "PLANTMATICS_SKIP_ASTRAL", "PLANTMATICS_SKIP_FSUS_SUBPROCESS",
    "PLANTMATICS_SKIP_STEP04_PY_BRIDGE", "PLANTMATICS_SKIP_SDM_PROJECTION",
    "PLANTMATICS_CACHE_DIR", "PLANTMATICS_BIO_BIN_DIR", "PLANTMATICS_DISABLE_STEP06_CACHE",
    "PLANTMATICS_BAUPLAN_ID", "PLANTMATICS_EVOLUTIONARY_MODE", "PLANTMATICS_BENCH_TRAITS_CSV", "PLANTMATICS_GEOGRAPHIC_SCOPE",
    "PLANTMATICS_STAT_MODE", "PLANTMATICS_LAZY_CSV_EXPORTS", "PLANTMATICS_ONNX_FP16",
    "RUN_ID", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS",
)

_read_proc_rss_bytes = read_process_rss_bytes
_pid_alive = pid_is_alive


class _WarmRWorker:
    """Single persistent Rscript worker bound to one preloaded stage_key."""

    def __init__(self, stage_key: str, preload_rel: str, entry_fn: str, workspace_root: Path) -> None:
        self.stage_key = stage_key
        self.preload_rel = preload_rel
        self.entry_fn = entry_fn
        self.workspace_root = workspace_root
        self.busy = False
        self.job_count = 0
        self.last_used = time.monotonic()
        self._proc: Optional[subprocess.Popen[str]] = None

    def start(self) -> None:
        self.close()
        r_bin = resolve_rscript_binary()
        if not r_bin:
            raise RuntimeError("Rscript binary not found on PATH or standard OS install directories.")
        boot_env = os.environ.copy()
        boot_env["PLANTMATICS_PRELOAD_R_SCRIPT"] = str((self.workspace_root / self.preload_rel).resolve())
        for k in MANAGED_ENV_KEYS:
            boot_env.pop(k, None)
        self._proc = subprocess.Popen(
            [r_bin, "--vanilla", str(WORKER_R_PATH)],
            cwd=str(self.workspace_root),
            env=boot_env,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
        )
        assert self._proc.stdout is not None
        boot_lines: List[str] = []
        while True:
            line = self._proc.stdout.readline()
            if not line:
                rc = self._proc.wait()
                self.close()
                raise RuntimeError(f"Warm-R worker ({self.stage_key}) exited during boot ({rc}):\n" + "".join(boot_lines))
            if "<<<PLANTMATICS_BOOT_READY>>>" in line:
                break
            if line.startswith("<<<PLANTMATICS_BOOT_ERROR>>>:"):
                rc = self._proc.wait()
                self.close()
                raise RuntimeError(f"Warm-R boot failed ({self.stage_key}, rc={rc}):\n" + "".join(boot_lines) + line)
            boot_lines.append(line)

    def is_alive(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def rss_bytes(self) -> int:
        return read_process_rss_bytes(self._proc.pid) if (self._proc is not None and self.is_alive()) else 0

    def execute(self, mode: str, script_path: str, cli_args: Sequence[str], cwd: str, env_map: Mapping[str, str]) -> Tuple[int, str, str]:
        if not self.is_alive():
            self.start()
        assert self._proc is not None and self._proc.stdin is not None and self._proc.stdout is not None
        self.job_count += 1
        jid = f"{self.job_count:05d}"
        done_tok = f"<<<PLANTMATICS_RPC_DONE_{jid}>>>"
        payload = format_pipe_rpc_request(
            mode=mode, entry_fn=self.entry_fn, cwd=cwd, script_path=script_path,
            done_token=done_tok, cli_args=cli_args, managed_keys=MANAGED_ENV_KEYS, env_map=env_map,
        )
        self._proc.stdin.write(payload)
        self._proc.stdin.flush()
        rc_val, out_t, err_t, completed = read_pipe_rpc_response(self._proc.stdout, jid, done_tok)
        if not completed:
            rc = self._proc.wait() or 1
            self.close()
            return rc, out_t, err_t
        self.last_used = time.monotonic()
        return int(rc_val or 0), out_t, err_t

    def close(self) -> None:
        if self._proc is None:
            return
        try:
            if self._proc.poll() is None and self._proc.stdin is not None:
                try:
                    self._proc.stdin.write("__QUIT__\n")
                    self._proc.stdin.flush()
                    self._proc.stdin.close()
                except OSError:
                    pass
                try:
                    self._proc.wait(timeout=4)
                except subprocess.TimeoutExpired:
                    self._proc.kill()
                    self._proc.wait(timeout=2)
        finally:
            if self._proc.stdout is not None:
                try:
                    self._proc.stdout.close()
                except OSError:
                    pass
            self._proc = None


class WarmRWorkerPool:
    """Thread-safe pool of Warm-R workers with RSS and job-count auto-recycling."""

    def __init__(self, workspace_root: Path = PROJECT_ROOT, max_slots: int = 8, max_rss_gb: float = 4.5, max_jobs: int = 15) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.max_slots = max(1, int(max_slots))
        self.max_rss_bytes = int(max(0.5, float(max_rss_gb)) * (1024 ** 3))
        self.max_jobs = max(1, int(max_jobs))
        self._lock = threading.Lock()
        self._cond = threading.Condition(self._lock)
        self._workers: List[_WarmRWorker] = []
        self._closed = False

    def _acquire(self, stage_key: str, preload_rel: str, entry_fn: str) -> _WarmRWorker:
        with self._cond:
            while not self._closed:
                for w in self._workers:
                    if not w.busy and w.stage_key == stage_key and w.is_alive():
                        w.busy = True
                        return w
                if len(self._workers) < self.max_slots:
                    w_new = _WarmRWorker(stage_key, preload_rel, entry_fn, self.workspace_root)
                    w_new.busy = True
                    self._workers.append(w_new)
                    return w_new
                idle = [w for w in self._workers if not w.busy]
                if idle:
                    victim = min(idle, key=lambda item: item.last_used)
                    self._workers.remove(victim)
                    victim.close()
                    w_new = _WarmRWorker(stage_key, preload_rel, entry_fn, self.workspace_root)
                    w_new.busy = True
                    self._workers.append(w_new)
                    return w_new
                self._cond.wait(timeout=0.5)
        raise RuntimeError("Warm-R pool is closed.")

    def _release(self, w: _WarmRWorker) -> None:
        recycle = (not w.is_alive()) or (w.job_count >= self.max_jobs) or (w.rss_bytes() > self.max_rss_bytes)
        with self._cond:
            if recycle or self._closed:
                if w in self._workers:
                    self._workers.remove(w)
                w.close()
            else:
                w.busy = False
                w.last_used = time.monotonic()
            self._cond.notify_all()

    def run_job(self, script_path: str, cli_args: Sequence[str], cwd: str, env_map: Mapping[str, str]) -> Tuple[int, str, str]:
        sp = Path(script_path)
        mapped = STAGE_DISPATCH_MAP.get(sp.name)
        if mapped is not None:
            stage_key, preload_rel, entry_fn = mapped
            mode = "cli"
        else:
            stage_key, preload_rel, entry_fn = "step03", "plantmatics/morphometrics/efa_ect/03_fourier_extractor.R", "run_fourier_extraction"
            mode = "script"
        w = self._acquire(stage_key, preload_rel, entry_fn)
        try:
            return w.execute(mode, str(sp.resolve()) if sp.exists() else script_path, cli_args, cwd, env_map)
        finally:
            self._release(w)

    def prewarm_stage(self, stage_key: str = "step03") -> bool:
        """Speculatively boot 1 idle worker slot for `stage_key` if capacity permits."""
        target = next((v for v in STAGE_DISPATCH_MAP.values() if v[0] == stage_key), None)
        if target is None:
            return False
        s_key, preload_rel, entry_fn = target
        with self._cond:
            if self._closed:
                return False
            if any(w.stage_key == s_key and w.is_alive() for w in self._workers):
                return True
            if len(self._workers) >= self.max_slots:
                return False
            w_new = _WarmRWorker(s_key, preload_rel, entry_fn, self.workspace_root)
            w_new.busy = True
            self._workers.append(w_new)
        try:
            w_new.start()
            return True
        finally:
            self._release(w_new)

    def evict_idle(self, max_idle_sec: float = 900.0) -> int:
        """Close idle workers untouched for more than `max_idle_sec` seconds."""
        cutoff = time.monotonic() - max(30.0, float(max_idle_sec))
        victims: List[_WarmRWorker] = []
        with self._cond:
            for w in list(self._workers):
                if not w.busy and w.last_used < cutoff:
                    self._workers.remove(w)
                    victims.append(w)
        for v in victims:
            v.close()
        return len(victims)

    def stats(self) -> Dict[str, Any]:
        with self._cond:
            return {
                "workers": len(self._workers),
                "busy": sum(1 for w in self._workers if w.busy),
                "max_slots": self.max_slots,
                "stages": [w.stage_key for w in self._workers],
            }

    def close_all(self) -> None:
        with self._cond:
            self._closed = True
            workers = list(self._workers)
            self._workers.clear()
            self._cond.notify_all()
        for w in workers:
            w.close()


class _WarmRRequestHandler(socketserver.StreamRequestHandler):
    def handle(self) -> None:
        srv: Any = self.server
        raw = self.rfile.readline()
        if not raw:
            return
        try:
            req = json.loads(raw.decode("utf-8"))
        except Exception as exc:
            self.wfile.write((json.dumps({"rc": 1, "stdout": "", "stderr": f"Invalid RPC payload: {exc}\n"}) + "\n").encode("utf-8"))
            return
        req_tok = getattr(srv, "auth_token", None)
        if req_tok and not hmac.compare_digest(str(req.get("token") or ""), str(req_tok)):
            self.wfile.write((json.dumps({"rc": 1, "stdout": "", "stderr": "Unauthorized Warm-R RPC token.\n"}) + "\n").encode("utf-8"))
            self.wfile.flush()
            return
        action = str(req.get("action") or "exec")
        if action == "ping":
            resp = {"rc": 0, "status": "ok"}
        elif action == "prewarm":
            ok = srv.pool.prewarm_stage(str(req.get("stage_key") or "step03"))
            resp = {"rc": 0 if ok else 1, "status": "warm" if ok else "skipped"}
        elif action == "stop":
            resp = {"rc": 0, "status": "stopping"}
            srv.stop_event.set()
            threading.Thread(target=srv.shutdown, daemon=True).start()
        else:
            try:
                rc, out_t, err_t = srv.pool.run_job(
                    str(req.get("script_path") or ""),
                    [str(a) for a in (req.get("cli_args") or [])],
                    str(req.get("cwd") or PROJECT_ROOT),
                    dict(req.get("env") or {}),
                )
                resp = {"rc": int(rc), "stdout": out_t, "stderr": err_t}
            except Exception as exc:
                resp = {"rc": 1, "stdout": "", "stderr": f"Warm-R daemon dispatch error: {exc}\n"}
        self.wfile.write((json.dumps(resp) + "\n").encode("utf-8"))
        self.wfile.flush()


class WarmRStageDaemon:
    """In-process context manager hosting an ephemeral `AF_UNIX` or authenticated loopback TCP Warm-R daemon."""

    def __init__(self, workspace_root: Path = PROJECT_ROOT, max_slots: int = 8, max_rss_gb: float = 4.5, max_jobs: int = 15, socket_path: Optional[str] = None, max_workers: Optional[int] = None, transport: Optional[str] = None) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        eff_slots = max_workers if max_workers is not None else max_slots
        self.socket_path = socket_path or default_warm_r_endpoint(transport=transport)
        self.pool = WarmRWorkerPool(self.workspace_root, max_slots=eff_slots, max_rss_gb=max_rss_gb, max_jobs=max_jobs)
        self._stop_event = threading.Event()
        self._server: Optional[socketserver.BaseServer] = None
        self._thread: Optional[threading.Thread] = None

    def start(self) -> str:
        self._server, self.socket_path = build_warm_r_server(
            self.socket_path, self.pool, self._stop_event, _WarmRRequestHandler
        )
        self._thread = threading.Thread(target=self._server.serve_forever, kwargs={"poll_interval": 0.2}, daemon=True)
        self._thread.start()
        atexit.register(self.stop)
        return self.socket_path

    def stop(self) -> None:
        self._stop_event.set()
        if self._server is not None:
            try:
                self._server.shutdown()
                self._server.server_close()
            except Exception:
                pass
            self._server = None
        self.pool.close_all()
        kind, addr, _tok = parse_warm_r_endpoint(self.socket_path)
        if kind == "unix":
            try:
                Path(str(addr)).unlink(missing_ok=True)
            except OSError:
                pass

    def __enter__(self) -> "WarmRStageDaemon":
        self.start()
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.stop()


send_daemon_rpc = send_warm_r_rpc


def _cli_serve(args: argparse.Namespace) -> int:
    daemon = WarmRStageDaemon(
        workspace_root=Path(args.workspace_root).resolve(), max_slots=args.max_slots,
        max_rss_gb=args.max_rss_gb, max_jobs=args.max_jobs,
        socket_path=args.socket or None, transport=args.transport or None,
    )
    bound_ep = daemon.start()
    if args.endpoint_file:
        ef = Path(args.endpoint_file)
        ef.parent.mkdir(parents=True, exist_ok=True)
        ef.write_text(bound_ep + "\n", encoding="utf-8")

    def _handle_sig(_signum: int, _frame: Any) -> None:
        daemon._stop_event.set()
        if daemon._server is not None:
            threading.Thread(target=daemon._server.shutdown, daemon=True).start()

    signal.signal(signal.SIGINT, _handle_sig)
    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _handle_sig)
    try:
        while not daemon._stop_event.is_set():
            if args.parent_pid and not args.keep_warm_r and not pid_is_alive(int(args.parent_pid)):
                break
            daemon._stop_event.wait(timeout=1.0)
    finally:
        daemon.stop()
    return 0


def _cli_exec(args: argparse.Namespace) -> int:
    rest = list(args.cmd)
    if rest and rest[0] == "--":
        rest = rest[1:]
    if args.script:
        script_path, cli_args = str(args.script), rest
    else:
        if not rest:
            raise SystemExit("Usage: r_stage_daemon.py exec --socket <endpoint> [--script <script.R>] [--cwd <dir>] -- [args...]")
        script_path, cli_args = rest[0], rest[1:]
    cwd_eff = str(args.cwd) if args.cwd else os.getcwd()
    sock_p = args.socket or os.environ.get("PLANTMATICS_WARM_R_SOCK", "").strip()
    if is_warm_r_endpoint_active(sock_p):
        env_subset = {k: os.environ[k] for k in MANAGED_ENV_KEYS if k in os.environ}
        try:
            resp = send_daemon_rpc(sock_p, {
                "action": "exec",
                "script_path": script_path,
                "cli_args": cli_args,
                "cwd": cwd_eff,
                "env": env_subset,
            })
            if resp.get("stdout"):
                sys.stdout.write(resp["stdout"])
                sys.stdout.flush()
            if resp.get("stderr"):
                sys.stderr.write(resp["stderr"])
                sys.stderr.flush()
            return int(resp.get("rc", 1))
        except OSError:
            pass
    r_bin = resolve_rscript_binary() or "Rscript"
    proc = subprocess.run([r_bin, script_path, *cli_args], cwd=cwd_eff, check=False)
    return int(proc.returncode)


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Run-scoped cross-platform Warm-R stage daemon and RPC client.")
    sub = p.add_subparsers(dest="subcmd", required=True)
    ps = sub.add_parser("serve")
    for flag, kw in (
        ("--socket", {"default": ""}), ("--transport", {"choices": ("auto", "unix", "tcp"), "default": "auto"}),
        ("--endpoint-file", {"default": ""}), ("--workspace-root", {"default": str(PROJECT_ROOT)}),
        ("--max-slots", {"type": int, "default": 8}), ("--max-rss-gb", {"type": float, "default": 4.5}),
        ("--max-jobs", {"type": int, "default": 15}), ("--parent-pid", {"type": int, "default": 0}),
        ("--keep-warm-r", {"action": "store_true"}),
    ):
        ps.add_argument(flag, **kw)  # type: ignore[arg-type]
    pe = sub.add_parser("exec")
    for flag in ("--socket", "--script", "--cwd"):
        pe.add_argument(flag, default="")
    pe.add_argument("cmd", nargs=argparse.REMAINDER)
    sub.add_parser("stop").add_argument("--socket", required=True)
    args = p.parse_args(list(argv) if argv is not None else None)
    if args.subcmd == "serve":
        args.transport = "" if args.transport == "auto" else args.transport
        return _cli_serve(args)
    if args.subcmd == "exec":
        return _cli_exec(args)
    if is_warm_r_endpoint_active(args.socket):
        try:
            send_daemon_rpc(args.socket, {"action": "stop"}, timeout=5.0)
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
