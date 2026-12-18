"""Thread-safe background DAG job runner with live WebSocket telemetry fanout."""

from __future__ import annotations

import asyncio
from datetime import datetime, timezone
from pathlib import Path
import threading
import traceback
from typing import Any, Callable, Dict, List, Mapping, Optional, Set
import uuid

from plantmatics.core.errors import classify_exception_to_error_spec
from plantmatics.pipeline.dag.engine_dag import CrossPlatformDAGEngine


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

class JobManager:
    """Manages local or remote SSH HPC DAG jobs and streams live events to WebSockets."""
    def __init__(self, workspace_root: Path, *, db_path: Optional[Path] = None, executor_fn: Optional[Callable[[Dict[str, Any], Callable[[Dict[str, Any]], None]], Dict[str, Any]]] = None, warm_r_manager: Optional[Any] = None) -> None:
        self.workspace_root = Path(workspace_root).resolve()
        self.db_path = Path(db_path).resolve() if db_path else None
        self._executor_fn = executor_fn
        self._warm_r_manager = warm_r_manager
        self._lock = threading.RLock()
        self._jobs: Dict[str, Dict[str, Any]] = {}
        self._events: Dict[str, List[Dict[str, Any]]] = {}
        self._pause_events: Dict[str, threading.Event] = {}
        self._subscribers: Dict[str, Set[tuple[asyncio.AbstractEventLoop, asyncio.Queue[Dict[str, Any]]]]] = {}

    def _emit(self, job_id: str, event: Dict[str, Any]) -> None:
        payload = {"job_id": job_id, "timestamp_utc": _utc_now(), **event}
        with self._lock:
            self._events.setdefault(job_id, []).append(payload)
            subs = list(self._subscribers.get(job_id, ()))
        for loop, q in subs:
            try:
                loop.call_soon_threadsafe(q.put_nowait, payload)
            except RuntimeError:
                pass

    def _default_execute(self, params: Dict[str, Any], emit_fn: Callable[[Dict[str, Any]], None]) -> Dict[str, Any]:
        emit_fn({"type": "progress", "stage": "dag_init", "pct": 0, "progress_pct": 0, "eta_calibrated": False, "eta_label": "Calibrating ETA...", "message": "Initializing cohort preflight & DAG plan..."})
        app_sock = ""
        if self._warm_r_manager is not None and not bool(params.get("demo", False)):
            try:
                app_sock = str(self._warm_r_manager.get_or_start_endpoint() or "")
            except Exception:
                app_sock = ""
        study_dir_val = str(params.get("study_dir") or "").strip()
        study_dir_p = Path(study_dir_val).resolve() if study_dir_val else None
        is_sandbox_run = bool(params.get("is_sandbox", False)) or (
            study_dir_p is not None and study_dir_p.name.startswith("_sandbox_")
        )
        engine = CrossPlatformDAGEngine(
            self.workspace_root,
            run_id=params.get("run_id"),
            db_path=Path(params["db_path"]) if params.get("db_path") else self.db_path,
            study_dir=study_dir_p,
            modalities=params.get("modalities"),
            start_step=int(params.get("start_step", 2 if is_sandbox_run else 1)),
            skip_harvest=bool(params.get("skip_harvest", is_sandbox_run)),
            threads=params.get("threads"),
            focal_taxon=str(params.get("focal_taxon") or ""),
            taxa=params.get("taxa"),
            discover_complexes=bool(params.get("discover_complexes", False)),
            geographic_scope=str(params.get("geographic_scope") or "auto"),
            countries=params.get("countries"),
            states_provinces=params.get("states_provinces"),
            tdwg_regions=params.get("tdwg_regions"),
            bbox=params.get("bbox"),
            bauplan_id=str(params.get("bauplan_id") or "auto"),
            evolutionary_mode=str(params.get("evolutionary_mode") or "auto"),
            bench_traits_csv=str(params.get("bench_traits_csv") or ""),
            demo=False if is_sandbox_run else bool(params.get("demo", False)),
            force=bool(params.get("force", is_sandbox_run)),
            skip_env_download=bool(params.get("skip_env_download", is_sandbox_run)),
            skip_cytology_download=bool(params.get("skip_cytology_download", is_sandbox_run)),
            skip_backbone_download=bool(params.get("skip_backbone_download", is_sandbox_run)),
            skip_nwi_network=bool(params.get("skip_nwi_network", is_sandbox_run)),
            defer_figures=bool(params.get("defer_figures", False)), custom_overrides=params.get("custom_overrides"),
            genomics_plan_path=str(params.get("genomics_plan_path") or ""), genomics_inputs=params.get("genomics_inputs"),
            ecology_plan_path=str(params.get("ecology_plan_path") or ""), ecology_inputs=params.get("ecology_inputs"),
            morph_plan_path=str(params.get("morph_plan_path") or ""), morph_inputs=params.get("morph_inputs"),
            harvester_plan_path=str(params.get("harvester_plan_path") or ""), harvester_config=params.get("harvester_config"),
            progress_callback=emit_fn, pause_wait_fn=params.get("_pause_wait_fn"),
            warm_r_sock=app_sock,
        )
        dry_run = bool(params.get("dry_run", False))
        emit_fn({
            "type": "progress",
            "stage": "dag_execute",
            "pct": 0 if not dry_run else 50,
            "progress_pct": 0 if not dry_run else 50,
            "eta_calibrated": False,
            "eta_label": "Validating plan..." if dry_run else "Calibrating ETA...",
            "message": f"Preparing steps {list(engine.plan.active_steps)} ({'dry-run validation' if dry_run else 'live execution'})",
        })
        return engine.execute(dry_run=dry_run)

    def submit_job(self, params: Mapping[str, Any]) -> Dict[str, Any]:
        """Launch a DAG job on a daemon worker thread and return initial job metadata."""
        job_id = uuid.uuid4().hex[:12]
        job_params = dict(params)
        record: Dict[str, Any] = {
            "job_id": job_id,
            "owner_user_id": str(job_params.get("owner_user_id") or "__legacy__"),
            "status": "queued",
            "created_at_utc": _utc_now(),
            "finished_at_utc": None,
            "params": job_params,
            "result": None,
            "error": None,
        }
        pause_ev = threading.Event()
        pause_ev.set()
        with self._lock:
            self._jobs[job_id] = record
            self._events[job_id] = []
            self._pause_events[job_id] = pause_ev

        def _worker() -> None:
            with self._lock:
                self._jobs[job_id]["status"] = "running"
            self._emit(job_id, {"type": "status", "status": "running", "pct": 0, "progress_pct": 0, "eta_calibrated": False, "eta_label": "Calibrating ETA..."})
            try:
                if self._executor_fn is not None:
                    res = self._executor_fn(job_params, lambda ev: self._emit(job_id, ev))
                else:
                    res = self._default_execute({**job_params, "_pause_wait_fn": pause_ev.wait}, lambda ev: self._emit(job_id, ev))
                with self._lock:
                    if self._jobs[job_id]["status"] != "cancelled":
                        self._jobs[job_id]["status"] = "completed"
                        self._jobs[job_id]["result"] = res
                        self._jobs[job_id]["finished_at_utc"] = _utc_now()
                self._emit(job_id, {"type": "completed", "status": "completed", "progress_pct": 100, "result": res})
            except Exception as exc:
                tb_txt = traceback.format_exc(limit=5)
                stage_hint = str(job_params.get("modalities") or "")
                err_env = classify_exception_to_error_spec(exc, stage_hint=stage_hint, technical_details=tb_txt)
                err_txt = f"{exc}\n{tb_txt}"
                with self._lock:
                    self._jobs[job_id]["status"] = "failed"
                    self._jobs[job_id]["error"] = str(exc)
                    self._jobs[job_id]["error_code"] = err_env["error_code"]
                    self._jobs[job_id]["reason"] = err_env["reason"]
                    self._jobs[job_id]["remediation"] = err_env["remediation"]
                    self._jobs[job_id]["finished_at_utc"] = _utc_now()
                self._emit(
                    job_id,
                    {
                        "type": "failed",
                        "status": "failed",
                        "error": err_txt,
                        "error_code": err_env["error_code"],
                        "reason": err_env["reason"],
                        "detail": err_env["detail"],
                        "remediation": err_env["remediation"],
                        "technical_details": tb_txt,
                    },
                )
            finally:
                pause_ev.set()

        t = threading.Thread(target=_worker, name=f"pm_job_{job_id}", daemon=True)
        t.start()
        return dict(record)

    def get_job(self, job_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            rec = self._jobs.get(job_id)
            if rec is None:
                return None
            out = dict(rec)
            out["events_count"] = len(self._events.get(job_id, ()))
            return out

    def list_jobs(self, *, owner_user_id: Optional[str] = None) -> List[Dict[str, Any]]:
        with self._lock:
            return [dict(r) for r in self._jobs.values() if owner_user_id is None or r.get("owner_user_id") in (None, owner_user_id)]

    def pause_job(self, job_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            rec = self._jobs.get(job_id)
            ev = self._pause_events.get(job_id)
            if rec is None:
                return None
            if rec["status"] == "running" and ev is not None:
                ev.clear()
                rec["status"] = "paused"
        self._emit(job_id, {"type": "status", "status": "paused", "message": "Paused cleanly at checkpoint."})
        return self.get_job(job_id)

    def resume_job(self, job_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            rec = self._jobs.get(job_id)
            ev = self._pause_events.get(job_id)
            if rec is None:
                return None
            if rec["status"] == "paused" and ev is not None:
                rec["status"] = "running"
                ev.set()
        self._emit(job_id, {"type": "status", "status": "running", "message": "Resumed pipeline job."})
        return self.get_job(job_id)

    def active_worker_count(self) -> int:
        with self._lock:
            total = 0
            for rec in self._jobs.values():
                if rec.get("status") == "running":
                    t_val = rec.get("params", {}).get("threads")
                    total += int(t_val) if t_val else 4
            return total

    def cancel_job(self, job_id: str) -> Optional[Dict[str, Any]]:
        with self._lock:
            rec = self._jobs.get(job_id)
            ev = self._pause_events.get(job_id)
            if rec is None:
                return None
            if rec["status"] in {"queued", "running", "paused"}:
                rec["status"] = "cancelled"
                rec["finished_at_utc"] = _utc_now()
            if ev is not None:
                ev.set()
        self._emit(job_id, {"type": "failed", "status": "cancelled", "error": "Analysis job cancelled by user."})
        return self.get_job(job_id)

    def subscribe(self, job_id: str, loop: asyncio.AbstractEventLoop) -> tuple[List[Dict[str, Any]], asyncio.Queue[Dict[str, Any]]]:
        q: asyncio.Queue[Dict[str, Any]] = asyncio.Queue()
        with self._lock:
            backlog = list(self._events.get(job_id, ()))
            self._subscribers.setdefault(job_id, set()).add((loop, q))
        return backlog, q

    def unsubscribe(self, job_id: str, loop: asyncio.AbstractEventLoop, q: asyncio.Queue[Dict[str, Any]]) -> None:
        with self._lock:
            subs = self._subscribers.get(job_id)
            if subs:
                subs.discard((loop, q))
