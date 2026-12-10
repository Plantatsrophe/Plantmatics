#!/usr/bin/env python3
"""LPT work-stealing Wave B2 scheduler, primary-decision figure batching, and timing telemetry."""

from __future__ import annotations

from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from datetime import datetime
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

PRIMARY_MONOGRAPH_STAGE_NAMES = frozenset({
    "02_purified_genus",
    "02_complex_triage",
    "03_intraspecific_clean",
    "06_lineage_diagnosability",
})


def resolve_auto_species_jobs(species_jobs_arg: Optional[int], eff_threads: int, n_items: int) -> int:
    """Resolve `--species-jobs` (`<= 0` or `None` -> auto `min(8, max(1, eff_threads // 8))`)."""
    n_cap = max(1, int(n_items))
    if species_jobs_arg is not None and int(species_jobs_arg) > 0:
        return max(1, min(int(species_jobs_arg), n_cap))
    return max(1, min(8, max(1, int(eff_threads) // 8), n_cap))


def sort_species_lpt(qualifying: Sequence[Tuple[str, int]]) -> List[Tuple[str, int]]:
    """Order `(species, n_otus)` Longest-Processing-Time-first (`(-n_otus, species)`)."""
    return sorted(qualifying, key=lambda kv: (-int(kv[1]), str(kv[0])))


def is_primary_decision_stage(run_id: str) -> bool:
    """Return True iff `run_id` is a primary decision stage receiving default PNG figures."""
    tail = str(run_id or "").rstrip("/").split("/")[-1]
    return tail in PRIMARY_MONOGRAPH_STAGE_NAMES


def is_real_subprocess_run() -> bool:
    return getattr(subprocess.run, "__module__", "") == "subprocess" and not hasattr(subprocess.run, "assert_called")


def _stage_weight_multiplier(stage_label: str) -> float:
    if stage_label == "Stage_3_Intraspecific_Clean":
        return 1.00
    if stage_label == "Stage_4_Spatial_Thin_Field_Audit":
        return 0.65
    if stage_label == "Stage_5_Monographer_Gold_Audit":
        return 0.25
    return 0.05


def execute_flattened_wave_b2(
    *,
    ws: Path,
    run_script: Path,
    parent_run_id: str,
    g1_eff: str,
    g2: str,
    qualifying: Sequence[Tuple[str, int]],
    args: Any,
    eff_threads: int,
    sp_jobs: int,
    statuses: Dict[str, str],
    slugify_fn: Callable[[str], str],
    species_cmds_fn: Callable[..., List[Tuple[str, str, List[str]]]],
    run_batch_fn: Callable[..., int],
    ledger_arg: Optional[str],
    extra_env: Optional[Mapping[str, str]] = None,
) -> int:
    """Run all `(species, Stage 3..5)` tasks in a global LPT pool, launching Stage 6 after all mid-stages finish."""
    ordered_sp = sort_species_lpt(qualifying)
    disc_eff = g2 or g1_eff
    if args.summarize_only:
        for sp_name, _ in ordered_sp:
            sp_pref = f"{parent_run_id}/{slugify_fn(sp_name)}/"
            for lbl, rid, _ in species_cmds_fn(run_script, sp_name, sp_pref, disc_eff, args, None, reassigned_from=ledger_arg, extra_triage_sources=(g1_eff, g2)):
                if lbl != "Stage_2_Complex_Triage":
                    statuses[rid] = "summarize_only"
        return 0

    real_proc = is_real_subprocess_run()
    n_conc = max(1, min(sp_jobs, max(1, len(ordered_sp) * 3))) if sp_jobs > 1 else 1
    t_sub = max(1, eff_threads // n_conc) if n_conc > 1 else args.threads
    pool_workers = n_conc if (n_conc > 1 and real_proc) else 1

    mid_tasks: List[Tuple[float, str, str, str, List[str]]] = []
    stage6_by_sp: Dict[str, Tuple[str, str, List[str]]] = {}
    remaining_mid: Dict[str, set[str]] = {}
    for sp_name, n_otus in ordered_sp:
        sp_pref = f"{parent_run_id}/{slugify_fn(sp_name)}/"
        all_c = species_cmds_fn(
            run_script, sp_name, sp_pref, disc_eff, args, t_sub,
            reassigned_from=ledger_arg, extra_triage_sources=(g1_eff, g2),
        )
        for lbl, rid, cmd in all_c:
            if lbl == "Stage_2_Complex_Triage":
                continue
            if lbl == "Stage_6_Lineage_Diagnosability":
                stage6_by_sp[sp_name] = (lbl, rid, cmd)
            else:
                prio = float(n_otus) * _stage_weight_multiplier(lbl)
                mid_tasks.append((prio, sp_name, lbl, rid, cmd))
                remaining_mid.setdefault(sp_name, set()).add(lbl)

    mid_tasks.sort(key=lambda item: (-item[0], item[1], item[2]))
    base_env: Dict[str, str] = dict(extra_env or {})
    if n_conc > 1:
        base_env.update({
            "PLANTMATICS_NO_LATEST_SYMLINK": "1",
            "PLANTMATICS_OUTER_STAGE_JOBS": str(n_conc),
            "PLANTMATICS_MAX_WORKERS": str(t_sub),
            "PACKERA_MAX_WORKERS": str(t_sub),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "RCPP_PARALLEL_NUM_THREADS": "1",
        })

    def _run_one(sp_name: str, lbl: str, rid: str, cmd: List[str]) -> Tuple[int, Dict[str, str], str, str]:
        st_m: Dict[str, str] = {}
        env_i = dict(base_env)
        if lbl == "Stage_5_Monographer_Gold_Audit":
            env_i["PLANTMATICS_SKIP_SDM_PROJECTION"] = "1"
        rc_i = run_batch_fn(ws, sp_name, [(lbl, rid, cmd)], args, st_m, env_i or None)
        return rc_i, st_m, sp_name, lbl

    if pool_workers <= 1:
        for _, sp_name, lbl, rid, cmd in mid_tasks:
            rc_i, st_m, _, _ = _run_one(sp_name, lbl, rid, cmd)
            statuses.update(st_m)
            if rc_i != 0:
                return rc_i
            remaining_mid.get(sp_name, set()).discard(lbl)
            if not remaining_mid.get(sp_name) and sp_name in stage6_by_sp:
                s6_lbl, s6_rid, s6_cmd = stage6_by_sp.pop(sp_name)
                rc6, st6, _, _ = _run_one(sp_name, s6_lbl, s6_rid, s6_cmd)
                statuses.update(st6)
                if rc6 != 0:
                    return rc6
        for sp_name, (s6_lbl, s6_rid, s6_cmd) in list(stage6_by_sp.items()):
            rc6, st6, _, _ = _run_one(sp_name, s6_lbl, s6_rid, s6_cmd)
            statuses.update(st6)
            if rc6 != 0:
                return rc6
        return 0

    with ThreadPoolExecutor(max_workers=pool_workers) as pool:
        pending_futs: set[Future[Tuple[int, Dict[str, str], str, str]]] = set()
        for _, sp_name, lbl, rid, cmd in mid_tasks:
            pending_futs.add(pool.submit(_run_one, sp_name, lbl, rid, cmd))
        first_err = 0
        while pending_futs:
            done_set, pending_futs = wait(pending_futs, return_when=FIRST_COMPLETED)
            for fut in done_set:
                rc_i, st_m, sp_name, lbl = fut.result()
                statuses.update(st_m)
                if rc_i != 0 and first_err == 0:
                    first_err = rc_i
                elif rc_i == 0 and lbl != "Stage_6_Lineage_Diagnosability":
                    remaining_mid.get(sp_name, set()).discard(lbl)
                    if not remaining_mid.get(sp_name) and sp_name in stage6_by_sp:
                        s6_lbl, s6_rid, s6_cmd = stage6_by_sp.pop(sp_name)
                        pending_futs.add(pool.submit(_run_one, sp_name, s6_lbl, s6_rid, s6_cmd))
        return first_err


def render_primary_monograph_figures_batch(
    *,
    ws: Path,
    parent_dir: Path,
    db_path: Optional[Path],
    eff_threads: int,
    all_stage_figures: bool = False,
    warm_sock: str = "",
) -> Dict[str, Any]:
    """Batch-render 300-DPI PNG plates across primary decision stages (or all stages if requested)."""
    if not is_real_subprocess_run():
        return {"skipped_mock": True}
    from scripts.figures.regenerate_run_figures import discover_regeneration_targets, regenerate_all_figures

    targets = discover_regeneration_targets(parent_dir=parent_dir)
    if not all_stage_figures:
        allowed_stages = [p for p in targets["stages"] if is_primary_decision_stage(p.name)]
    else:
        allowed_stages = list(targets["stages"])

    prev_sock = os.environ.get("PLANTMATICS_WARM_R_SOCK")
    if warm_sock:
        os.environ["PLANTMATICS_WARM_R_SOCK"] = warm_sock
    try:
        return regenerate_all_figures(
            parent_dir=parent_dir,
            db_path=db_path,
            threads=eff_threads,
            stage_jobs=min(8, max(1, eff_threads // 4)),
            r_only=False,
            workspace_root=ws,
            allowed_stage_dirs=allowed_stages,
            skip_monograph_plate=True,
        )
    finally:
        if warm_sock:
            if prev_sock is None:
                os.environ.pop("PLANTMATICS_WARM_R_SOCK", None)
            else:
                os.environ["PLANTMATICS_WARM_R_SOCK"] = prev_sock


def summarize_run_stage_timings(parent_dir: Path) -> Dict[str, Any]:
    """Aggregate wall-clock and per-step timing telemetry from `run_metadata.json` files."""
    stages: List[Dict[str, Any]] = []
    step_totals: Dict[str, float] = {}
    for mp in sorted(Path(parent_dir).rglob("run_metadata.json")):
        try:
            d = json.loads(mp.read_text(encoding="utf-8"))
        except Exception:
            continue
        st = str(d.get("start_timestamp") or "")
        et = str(d.get("end_timestamp") or "")
        dur = 0.0
        if st and et:
            try:
                t0 = datetime.fromisoformat(st.replace("Z", "+00:00"))
                t1 = datetime.fromisoformat(et.replace("Z", "+00:00"))
                dur = max(0.0, (t1 - t0).total_seconds())
            except Exception:
                dur = 0.0
        timings = d.get("step_timings") if isinstance(d.get("step_timings"), dict) else {}
        for k, v in timings.items():
            try:
                step_totals[k] = round(step_totals.get(k, 0.0) + float(v), 2)
            except (TypeError, ValueError):
                pass
        stages.append({
            "run_id": str(d.get("run_id") or mp.parents[2].name),
            "wall_sec": round(dur, 2),
            "step_timings": timings,
        })
    stages.sort(key=lambda r: -float(r["wall_sec"]))
    return {
        "n_stages": len(stages),
        "sum_stage_wall_sec": round(sum(float(r["wall_sec"]) for r in stages), 2),
        "step_totals_sec": step_totals,
        "slowest_stages": stages[:15],
    }


__all__ = (
    "PRIMARY_MONOGRAPH_STAGE_NAMES",
    "resolve_auto_species_jobs",
    "sort_species_lpt",
    "is_primary_decision_stage",
    "is_real_subprocess_run",
    "execute_flattened_wave_b2",
    "render_primary_monograph_figures_batch",
    "summarize_run_stage_timings",
)
