"""Work-weighted 0%-100% pipeline progress tracker and hardware-calibrated EWMA ETA estimator."""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
import threading
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence

from plantmatics.core.config.compute_profiles import (
    ResolvedComputePlan,
    default_compute_settings_path,
)
from plantmatics.core.runtime.hardware_profiler import HardwareSnapshot

PROGRESS_MARKER = "@@PM_PROGRESS@@"
_PARCEL_RE = re.compile(r"Parceling Progress:\s*\[Processed:\s*(\d+)\s*\|\s*Skipped:\s*(\d+)\s*\|\s*Total:\s*(\d+)")

STEP_META: Dict[int, Dict[str, str]] = {
    0: {"id": "preflight", "label": "Cohort Preflight", "unit": "tasks"},
    1: {"id": "harvest", "label": "Voucher Harvest & Preflight", "unit": "vouchers"},
    2: {"id": "vision", "label": "Sheet & Micro Vision", "unit": "sheets"},
    3: {"id": "morphometrics", "label": "Fourier & ECT Extraction", "unit": "contours"},
    4: {"id": "morphometrics", "label": "Morphometrics & OOF CDA", "unit": "taxa"},
    5: {"id": "ecology", "label": "Rhizosphere & Phenology", "unit": "localities"},
    6: {"id": "genomics", "label": "Phylogenomics & Ploidy", "unit": "samples"},
    7: {"id": "synthesis", "label": "Integrative Synthesis", "unit": "vouchers"},
}


def emit_progress_marker(step: int, done: int, total: int, unit: str = "items", substage: str = "") -> None:
    """Emit a single structured JSONL progress line parsed live by `CrossPlatformDAGEngine`."""
    payload = {
        "step": int(step),
        "done": max(0, int(done)),
        "total": max(1, int(total)),
        "unit": str(unit or "items"),
        "substage": str(substage or ""),
    }
    sys.stdout.write(f"{PROGRESS_MARKER} {json.dumps(payload, separators=(',', ':'))}\n")
    sys.stdout.flush()


def parse_progress_line(line: str, default_step: Optional[int] = None) -> Optional[Dict[str, Any]]:
    """Parse either an `@@PM_PROGRESS@@` JSONL marker or legacy Step 02 parceling progress log line."""
    text = str(line or "").strip()
    if PROGRESS_MARKER in text:
        raw = text.split(PROGRESS_MARKER, 1)[1].strip()
        try:
            obj = json.loads(raw)
            if isinstance(obj, dict) and "done" in obj and "total" in obj:
                return {
                    "step": int(obj.get("step", default_step or 0)),
                    "done": max(0, int(obj["done"])),
                    "total": max(1, int(obj["total"])),
                    "unit": str(obj.get("unit") or "items"),
                    "substage": str(obj.get("substage") or ""),
                }
        except (ValueError, TypeError):
            return None
    m = _PARCEL_RE.search(text)
    if m:
        proc_n, skip_n, tot_n = int(m.group(1)), int(m.group(2)), max(1, int(m.group(3)))
        return {
            "step": int(default_step if default_step is not None else 2),
            "done": min(tot_n, proc_n + skip_n),
            "total": tot_n,
            "unit": "sheets",
            "substage": "parceling",
        }
    return None


def format_eta_label(eta_sec: Optional[float], calibrated: bool, done: bool = False) -> str:
    """Format a clear human-readable ETA readout."""
    if done:
        return "Completed"
    if not calibrated or eta_sec is None or not math.isfinite(eta_sec):
        return "Calibrating ETA..."
    sec = max(0, int(round(eta_sec)))
    if sec < 5:
        return "< 5s remaining"
    if sec < 60:
        return f"~{sec}s remaining"
    mins, rem_s = divmod(sec, 60)
    if mins < 60:
        return f"~{mins}m {rem_s:02d}s remaining"
    hrs, rem_m = divmod(mins, 60)
    return f"~{hrs}h {rem_m:02d}m remaining"


def _timing_history_path() -> Path:
    return default_compute_settings_path().parent / "stage_timing_history.json"


def load_stage_timing_history() -> Dict[str, float]:
    """Load rolling per-stage sec-per-voucher calibration factors for this machine."""
    p = _timing_history_path()
    if not p.is_file():
        return {}
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(raw, dict):
            return {str(k): float(v) for k, v in raw.items() if isinstance(v, (int, float)) and float(v) > 0}
    except (OSError, ValueError):
        pass
    return {}


def record_stage_timing_history(timings: Mapping[str, float], n_vouchers: int, gpu_accelerated: bool) -> None:
    """Blend observed per-stage sec/voucher timings into the local hardware calibration cache."""
    n = max(1, int(n_vouchers))
    prefix = "gpu" if gpu_accelerated else "cpu"
    hist = load_stage_timing_history()
    updated = False
    for step in range(1, 8):
        key = f"step0{step}_sec"
        saved_key = f"step0{step}_saved_sec"
        if key not in timings or float(timings.get(saved_key, 0.0)) > 0:
            continue
        obs = max(0.05, float(timings[key])) / float(n)
        h_key = f"{prefix}_step0{step}_spv"
        prev = hist.get(h_key)
        hist[h_key] = round((0.65 * prev + 0.35 * obs) if prev else obs, 5)
        updated = True
    if not updated:
        return
    p = _timing_history_path()
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(hist, indent=2) + "\n", encoding="utf-8")
    except OSError:
        pass


def estimate_step_prior_seconds(
    active_steps: Sequence[int],
    *,
    n_vouchers: int,
    hw: HardwareSnapshot,
    compute_plan: ResolvedComputePlan,
    include_preflight: bool = True,
    history: Optional[Mapping[str, float]] = None,
) -> Dict[int, float]:
    """Predict wall-clock seconds per active step from cohort size, hardware profile, and local history."""
    n = max(1, int(n_vouchers))
    has_gpu = compute_plan.onnx_provider != "CPUExecutionProvider"
    cpu_f = max(1.0, math.sqrt(max(1, int(compute_plan.cpu_workers))))
    r_f = max(1.0, math.sqrt(max(1, int(compute_plan.r_parallel_workers))))
    hist = history if history is not None else load_stage_timing_history()
    prefix = "gpu" if has_gpu else "cpu"

    def _blend(step_num: int, model_sec: float) -> float:
        spv = hist.get(f"{prefix}_step0{step_num}_spv")
        if spv is not None and spv > 0:
            return max(0.8, 0.55 * (spv * n) + 0.45 * model_sec)
        return max(0.8, model_sec)

    priors: Dict[int, float] = {}
    ordered = list(active_steps)
    if include_preflight and 1 not in ordered:
        priors[0] = max(1.5, 1.5 + 0.008 * n)
    for st in ordered:
        if st == 1:
            priors[1] = _blend(1, 5.0 + 0.045 * n)
        elif st == 2:
            per_sheet = (0.45 if hw.gpu_vram_gib >= 12.0 else 0.85) if has_gpu else (4.2 / cpu_f)
            priors[2] = _blend(2, 3.5 + n * per_sheet)
        elif st == 3:
            priors[3] = _blend(3, 2.5 + (0.045 * n) / r_f)
        elif st == 4:
            priors[4] = _blend(4, 3.5 + (0.055 * n) / r_f)
        elif st == 5:
            priors[5] = _blend(5, (6.0 + 0.065 * n) / r_f)
        elif st == 6:
            priors[6] = _blend(6, 4.5 + 0.035 * n)
        elif st == 7:
            priors[7] = _blend(7, 3.5 + 0.025 * n)
    return priors


def probe_cohort_voucher_count(db_path: Optional[Path], run_dir: Optional[Path], fallback: int = 30) -> int:
    """Inspect Study SQLite or staged CSV to count cohort sheets before Stage 1 begins."""
    if db_path and db_path.is_file():
        try:
            conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
            try:
                row = conn.execute("SELECT COUNT(*) FROM vouchers").fetchone()
                if row and int(row[0]) > 0:
                    return int(row[0])
            finally:
                conn.close()
        except sqlite3.Error:
            pass
    if run_dir:
        csv_p = run_dir / "data/tables/curated_vouchers.csv"
        if csv_p.is_file():
            try:
                lines = max(0, sum(1 for _ in csv_p.open("r", encoding="utf-8", errors="ignore")) - 1)
                if lines > 0:
                    return lines
            except OSError:
                pass
    return max(1, int(fallback))


class PipelineProgressTracker:
    """Thread-safe monotonic work-weighted 0%-100% progress & adaptive EWMA ETA tracker."""

    def __init__(
        self,
        *,
        active_steps: Sequence[int],
        n_vouchers: int,
        hw: HardwareSnapshot,
        compute_plan: ResolvedComputePlan,
        emit_fn: Optional[Callable[[Dict[str, Any]], None]] = None,
        include_preflight: bool = True,
        history: Optional[Mapping[str, float]] = None,
        clock_fn: Callable[[], float] = time.monotonic,
    ) -> None:
        self._lock = threading.RLock()
        self._emit_fn = emit_fn
        self._clock = clock_fn
        self._start_ts = clock_fn()
        self._last_emit_ts = 0.0
        self._max_pct = 0.0
        self.n_vouchers = max(1, int(n_vouchers))
        self.gpu_accelerated = compute_plan.onnx_provider != "CPUExecutionProvider"
        priors = estimate_step_prior_seconds(
            active_steps,
            n_vouchers=self.n_vouchers,
            hw=hw,
            compute_plan=compute_plan,
            include_preflight=include_preflight,
            history=history,
        )
        total_prior = max(1e-6, sum(priors.values()))
        self._steps: Dict[int, Dict[str, Any]] = {}
        self._order: List[int] = list(priors.keys())
        for st, sec in priors.items():
            meta = STEP_META.get(st, {"id": f"step0{st}", "label": f"Step 0{st}", "unit": "items"})
            self._steps[st] = {
                "step": st,
                "id": meta["id"],
                "label": meta["label"],
                "unit": meta["unit"],
                "prior_sec": float(sec),
                "weight": float(sec) / total_prior,
                "fraction": 0.0,
                "status": "pending",
                "done": 0,
                "total": 0,
                "substage": "",
                "started_at": None,
                "finished_at": None,
                "last_item_ts": None,
                "last_item_done": 0,
                "ewma_sec_per_item": None,
            }
        self._active_step: Optional[int] = self._order[0] if self._order else None

    @property
    def weights(self) -> Dict[int, float]:
        with self._lock:
            return {st: float(s["weight"]) for st, s in self._steps.items()}

    def start_step(self, step: int, message: str = "", total_items: int = 0) -> Dict[str, Any]:
        with self._lock:
            now = self._clock()
            st = self._steps.get(step)
            if st is not None:
                st["status"] = "running"
                st["started_at"] = now
                if total_items > 0:
                    st["total"] = int(total_items)
            self._active_step = step
            ev = self._snapshot_locked(step=step, message=message or f"Running {STEP_META.get(step, {}).get('label', f'Step 0{step}')}...")
        self._dispatch(ev, force=True)
        return ev

    def update_items(self, step: int, done: int, total: int, unit: str = "", substage: str = "") -> Dict[str, Any]:
        with self._lock:
            now = self._clock()
            st = self._steps.get(step)
            if st is None:
                return self._snapshot_locked(step=step, message="")
            if st["status"] == "pending":
                st["status"] = "running"
                st["started_at"] = now
            tot = max(1, int(total))
            dn = max(0, min(tot, int(done)))
            prev_dn = int(st["last_item_done"])
            prev_ts = st["last_item_ts"] if st["last_item_ts"] is not None else st["started_at"]
            if dn > prev_dn and prev_ts is not None:
                dt = max(1e-4, now - float(prev_ts))
                inst_spi = dt / float(dn - prev_dn)
                prev_ewma = st["ewma_sec_per_item"]
                st["ewma_sec_per_item"] = inst_spi if prev_ewma is None else (0.65 * float(prev_ewma) + 0.35 * inst_spi)
                st["last_item_ts"] = now
                st["last_item_done"] = dn
            st["done"] = dn
            st["total"] = tot
            if unit:
                st["unit"] = unit
            if substage:
                st["substage"] = substage
            st["fraction"] = max(float(st["fraction"]), min(0.995, float(dn) / float(tot)))
            self._active_step = step
            lbl = st["label"]
            u = st["unit"]
            sub = f" · {substage}" if substage else ""
            msg = f"{lbl}{sub} ({dn:,} / {tot:,} {u})"
            ev = self._snapshot_locked(step=step, message=msg)
        self._dispatch(ev, force=False)
        return ev

    def finish_step(self, step: int, *, cached: bool = False, message: str = "") -> Dict[str, Any]:
        with self._lock:
            now = self._clock()
            st = self._steps.get(step)
            if st is not None:
                st["fraction"] = 1.0
                st["status"] = "cached" if cached else "done"
                st["finished_at"] = now
                if st["total"] > 0:
                    st["done"] = st["total"]
            lbl = STEP_META.get(step, {}).get("label", f"Step 0{step}")
            msg = message or (f"{lbl} reused from verified cache" if cached else f"Completed {lbl}")
            ev = self._snapshot_locked(step=step, message=msg)
        self._dispatch(ev, force=True)
        return ev

    def _estimate_eta_locked(self, now: float) -> tuple[Optional[float], bool]:
        elapsed = max(0.0, now - self._start_ts)
        obs_elapsed = 0.0
        obs_prior = 0.0
        has_item_rate = False
        rem_sec = 0.0
        for st_id in self._order:
            st = self._steps[st_id]
            if st["status"] == "done" and st["started_at"] is not None and st["finished_at"] is not None:
                obs_elapsed += max(0.05, float(st["finished_at"]) - float(st["started_at"]))
                obs_prior += float(st["prior_sec"])
            elif st["status"] == "running" and st["ewma_sec_per_item"] is not None and st["done"] >= 2:
                has_item_rate = True
                est_step_total = float(st["ewma_sec_per_item"]) * max(1, int(st["total"]))
                obs_elapsed += est_step_total
                obs_prior += float(st["prior_sec"])
        hw_scale = max(0.25, min(4.0, obs_elapsed / obs_prior)) if obs_prior > 0.5 else 1.0
        for st_id in self._order:
            st = self._steps[st_id]
            if st["status"] in ("done", "cached"):
                continue
            if st["status"] == "running":
                if st["ewma_sec_per_item"] is not None and st["total"] > 0 and st["done"] >= 2:
                    rem_sec += max(0.0, float(st["total"] - st["done"]) * float(st["ewma_sec_per_item"]))
                else:
                    st_elapsed = max(0.0, now - float(st["started_at"] or now))
                    scaled_prior = float(st["prior_sec"]) * hw_scale
                    rem_sec += max(0.5, scaled_prior * (1.0 - float(st["fraction"])) - min(st_elapsed, scaled_prior * 0.6))
            else:
                rem_sec += float(st["prior_sec"]) * hw_scale
        calibrated = bool(has_item_rate or obs_prior > 0.5 or elapsed >= 2.0)
        return (round(max(0.0, rem_sec), 1), calibrated)

    def _snapshot_locked(self, *, step: Optional[int], message: str) -> Dict[str, Any]:
        now = self._clock()
        raw_pct = 100.0 * sum(float(s["weight"]) * float(s["fraction"]) for s in self._steps.values())
        all_done = all(s["status"] in ("done", "cached") for s in self._steps.values()) if self._steps else False
        pct = 100.0 if all_done else round(max(self._max_pct, min(99.5, raw_pct)), 1)
        self._max_pct = pct
        eta_sec, calibrated = self._estimate_eta_locked(now)
        cur_step = step if step is not None else self._active_step
        cur = self._steps.get(cur_step) if cur_step is not None else None
        breakdown = [
            {
                "step": s["step"],
                "id": s["id"],
                "label": s["label"],
                "weight": round(float(s["weight"]), 3),
                "pct": int(round(float(s["fraction"]) * 100.0)),
                "status": s["status"],
                "done": int(s["done"]),
                "total": int(s["total"]),
                "unit": s["unit"],
            }
            for s in (self._steps[k] for k in self._order)
        ]
        return {
            "type": "progress",
            "stage": f"step0{cur_step}" if cur_step else "preflight",
            "step": cur_step,
            "pct": pct,
            "progress_pct": pct,
            "message": message,
            "elapsed_sec": round(max(0.0, now - self._start_ts), 1),
            "eta_sec": None if all_done else eta_sec,
            "eta_calibrated": calibrated,
            "eta_label": format_eta_label(eta_sec, calibrated, done=all_done),
            "items_done": int(cur["done"]) if cur and cur["total"] > 0 else None,
            "items_total": int(cur["total"]) if cur and cur["total"] > 0 else None,
            "items_unit": str(cur["unit"]) if cur and cur["total"] > 0 else "",
            "stage_breakdown": breakdown,
        }

    def _dispatch(self, ev: Dict[str, Any], *, force: bool) -> None:
        if not callable(self._emit_fn):
            return
        now = self._clock()
        if not force and (now - self._last_emit_ts) < 0.25:
            return
        self._last_emit_ts = now
        self._emit_fn(ev)


def run_subprocess_with_progress(
    cmd: Sequence[str],
    *,
    cwd: str,
    env: Mapping[str, str],
    tracker: Optional[PipelineProgressTracker] = None,
    step_num: Optional[int] = None,
) -> int:
    """Execute a subprocess while streaming `@@PM_PROGRESS@@` markers into `tracker`."""
    if tracker is None:
        return int(subprocess.run(list(cmd), cwd=cwd, env=dict(env), check=False).returncode)
    proc = subprocess.Popen(
        list(cmd),
        cwd=cwd,
        env=dict(env),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        parsed = parse_progress_line(line, default_step=step_num)
        if parsed is not None:
            tracker.update_items(
                parsed["step"],
                parsed["done"],
                parsed["total"],
                unit=parsed.get("unit", ""),
                substage=parsed.get("substage", ""),
            )
            if PROGRESS_MARKER in line:
                continue
        sys.stdout.write(line)
    return int(proc.wait())


def create_dag_progress_tracker(engine: Any) -> PipelineProgressTracker:
    """Create a hardware- and cohort-calibrated `PipelineProgressTracker` for `CrossPlatformDAGEngine`."""
    hw = getattr(engine, "_hw_snapshot", None)
    if hw is None:
        from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot
        hw = detect_hardware_snapshot(storage_path=engine.workspace_root)
    n_v = probe_cohort_voucher_count(engine.db_path, engine.run_dir, fallback=int(engine.limit or 30))
    return PipelineProgressTracker(
        active_steps=engine.plan.active_steps,
        n_vouchers=n_v,
        hw=hw,
        compute_plan=engine.compute_plan,
        emit_fn=engine.progress_callback if callable(engine.progress_callback) else None,
        include_preflight=(1 not in engine.plan.active_steps),
    )

