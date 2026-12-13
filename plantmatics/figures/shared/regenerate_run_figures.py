#!/usr/bin/env python3
"""Parallel in-place figure and interactive HTML regenerator for Plantmatics runs."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import cv2

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import get_env_dual

NATIVE_THREAD_ENV: Dict[str, str] = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "RCPP_PARALLEL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}


def _resolve_db_path(ws: Path, db_arg: Optional[Path]) -> Path:
    if db_arg is not None:
        return Path(db_arg).resolve()
    env_db = get_env_dual("DB_PATH")
    if env_db:
        return Path(env_db).resolve()
    return (ws / "data" / "plantmatics.sqlite").resolve()


def _parse_stage_metadata(stage_dir: Path, ws: Path) -> Tuple[str, str, bool]:
    runs_root = (ws / "runs").resolve()
    s_res = stage_dir.resolve()
    rel_id = s_res.relative_to(runs_root).as_posix() if runs_root in s_res.parents else s_res.name
    focal_tx = ""
    is_intra = stage_dir.name in ("03_intraspecific_clean", "04_spatial_thin_field_audit", "05_monographer_gold_audit")
    meta_p = stage_dir / "outputs" / "reports" / "run_metadata.json"
    if meta_p.is_file():
        try:
            meta = json.loads(meta_p.read_text(encoding="utf-8"))
            rel_id = str(meta.get("run_id") or rel_id)
            cli = [str(x) for x in (meta.get("cli_arguments") or [])]
            if "--intraspecific-mode" in cli:
                is_intra = True
            if "--focal-taxon" in cli:
                idx = cli.index("--focal-taxon")
                if idx + 1 < len(cli):
                    focal_tx = cli[idx + 1].strip()
        except Exception:
            pass
    if not focal_tx and "_" in stage_dir.parent.name and stage_dir.parent.name[0].isupper():
        parts_p = stage_dir.parent.name.split("_")
        if len(parts_p) >= 2 and parts_p[0].isalpha() and parts_p[1].islower():
            focal_tx = stage_dir.parent.name.replace("_", " ")
    return rel_id, focal_tx, is_intra


def discover_regeneration_targets(
    run_dir: Optional[Path] = None,
    parent_dir: Optional[Path] = None,
) -> Dict[str, List[Path]]:
    """Discover deterministic ordered lists of stage, Stage 6, orphan-swarm, novel-taxa, and monograph dirs."""
    out: Dict[str, List[Path]] = {"stages": [], "stage06_diag": [], "orphan_swarm": [], "novel_taxa": [], "followup_ranges": [], "monograph": []}
    if run_dir is not None:
        rd = Path(run_dir).resolve()
        if (rd / "Delimited_Taxa_Annotation_Queue.csv").is_file() or (rd / "followup_recruitment_manifest.json").is_file():
            out["followup_ranges"].append(rd)
        elif (rd / "Novel_Taxa_Consensus_Summary.csv").is_file():
            out["novel_taxa"].append(rd)
        elif (rd / "orphan_and_swarm_demes.csv").is_file():
            out["orphan_swarm"].append(rd)
        elif rd.name == "06_lineage_diagnosability" or (rd / "outputs" / "reports" / "candidate_lineage_diagnosability.csv").is_file():
            out["stage06_diag"].append(rd)
        elif (rd / "data" / "tables").is_dir():
            out["stages"].append(rd)
    if parent_dir is not None:
        pd_res = Path(parent_dir).resolve()
        if (pd_res / "Eastern_NA_Packera_Master_Synthesis.csv").is_file() or any(pd_res.glob("*_Master_Synthesis.csv")):
            out["monograph"].append(pd_res)
        orp_d = pd_res / "07_orphan_and_swarm_discovery"
        if (orp_d / "orphan_and_swarm_demes.csv").is_file():
            out["orphan_swarm"].append(orp_d)
        for nov_name in ("08_novel_taxa_evaluation", "01_novel_taxa_evaluation"):
            nov_d = pd_res / nov_name
            if (nov_d / "Novel_Taxa_Consensus_Summary.csv").is_file():
                out["novel_taxa"].append(nov_d)
        for fup_name in ("09_followup_annotation_and_ranges", "07_followup_annotation_and_ranges", "followup_annotation_and_ranges"):
            fup_d = pd_res / fup_name
            if (fup_d / "Delimited_Taxa_Annotation_Queue.csv").is_file() or (fup_d / "followup_recruitment_manifest.json").is_file():
                out["followup_ranges"].append(fup_d)
        for tq in sorted(pd_res.rglob("data/tables/triage_queue.csv")):
            s_dir = tq.parents[2]
            if any(pt.startswith("_") and pt != "_inputs" for pt in s_dir.relative_to(pd_res).parts):
                continue
            if s_dir.name == "06_lineage_diagnosability":
                out["stage06_diag"].append(s_dir)
            else:
                out["stages"].append(s_dir)
    for k in out:
        seen = set()
        dedup: List[Path] = []
        for p in out[k]:
            if p not in seen:
                seen.add(p)
                dedup.append(p)
        out[k] = dedup
    return out


def _prewarm_shared_caches(ws: Path, threads: int, run_fn: Callable[..., Any]) -> None:
    if run_fn is not subprocess.run:
        return
    bm_ok = (ws / "data" / "environmental" / "basemap" / "na_basemap_5070.rds").is_file()
    phy_p = ws / "data" / "genomics" / "snpsaurus_nextrad" / "packera.phylip"
    boot_ok = not phy_p.is_file() or (phy_p.parent / "packera_raxml_boot200_cache.rds").is_file()
    if bm_ok and boot_ok:
        return
    env = {**os.environ, **NATIVE_THREAD_ENV, "PLANTMATICS_MAX_WORKERS": str(threads)}
    r_code = (
        "if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL); "
        "source('plantmatics/core/r_bridge/db_utils.R'); source('plantmatics/figures/shared/theme_plantmatics_pub.R'); "
        "source('plantmatics/figures/eco_geno_plates/step06_tree_tanglegram_utils.R'); "
        "tryCatch(get_canonical_na_basemap_5070(), error = function(e) NULL); "
        "pp <- .find_nextrad_phylip_06a(); "
        "if (nzchar(pp)) tryCatch(.load_or_build_phylip_block_cache_06a(pp, n_blk = 200L), error = function(e) NULL)"
    )
    run_fn(["Rscript", "-e", r_code], cwd=str(ws), env=env, check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _build_r_cmd(ws: Path, py_bin: str, script_path: Path, script_args: Sequence[str], run_fn: Callable[..., Any]) -> List[str]:
    sock = os.environ.get("PLANTMATICS_WARM_R_SOCK", "")
    if run_fn is subprocess.run and sock and os.path.exists(sock) and os.environ.get("PLANTMATICS_NO_WARM_R") != "1":
        return [py_bin, str(ws / "plantmatics" / "core" / "runtime" / "r_stage_daemon.py"), "exec", "--socket", sock, "--script", str(script_path), "--cwd", str(ws), "--", *script_args]
    return ["Rscript", str(script_path), *script_args]


def _regenerate_single_stage(
    stage_dir: Path, ws: Path, db_path: Path, child_threads: int, run_fn: Callable[..., Any], r_only: bool = False,
) -> Dict[str, Any]:
    rel_id, focal_tx, is_intra = _parse_stage_metadata(stage_dir, ws)
    env = {
        **os.environ, **NATIVE_THREAD_ENV,
        "PLANTMATICS_MAX_WORKERS": str(max(1, child_threads)), "PLANTMATICS_MAX_WORKERS": str(max(1, child_threads)),
        "PLANTMATICS_RUN_DIR": str(stage_dir), "PLANTMATICS_DB_PATH": str(db_path),
        "PLANTMATICS_SKIP_FIGURES": "0", "PLANTMATICS_DEFER_FIGURES": "0",
    }
    py_bin = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
    v_csv = stage_dir / "data" / "tables" / "curated_vouchers.csv"
    f_dir = stage_dir / "outputs" / "figures"
    f_dir.mkdir(parents=True, exist_ok=True)
    rc_list: List[int] = []
    if not r_only and v_csv.is_file() and v_csv.stat().st_size > 4:
        p1 = run_fn(
            [py_bin, str(ws / "plantmatics" / "figures" / "vision_plates" / "step01_figures.py"), "--vouchers", str(v_csv), "--output-plot", str(f_dir / "fig01_cohort_biogeography_and_authority.png"), "-j", str(max(1, child_threads))],
            cwd=str(ws), env=env, check=False, capture_output=True, text=True,
        )
        rc_list.append(int(getattr(p1, "returncode", 0)))
    man_csv = stage_dir / "data" / "tables" / "extracted_leaf_manifest.csv"
    if not r_only and man_csv.is_file() and man_csv.stat().st_size > 4:
        cmd02 = [py_bin, str(ws / "plantmatics" / "figures" / "vision_plates" / "step02_figures.py"), "--regenerate-figures-only", "--output-dir", str(stage_dir / "data"), "-j", str(max(1, child_threads))]
        if v_csv.is_file():
            cmd02.extend(["--vouchers-csv", str(v_csv)])
        p2 = run_fn(cmd02, cwd=str(ws), env=env, check=False, capture_output=True, text=True)
        rc_list.append(int(getattr(p2, "returncode", 0)))

    r_args = ["--mode", "stage", "--stage-dir", str(stage_dir), "--run-id", rel_id, "--db", str(db_path), "-j", str(max(1, child_threads))]
    if focal_tx:
        r_args.extend(["--focal-taxon", focal_tx])
    if is_intra:
        r_args.append("--intraspecific-mode")
    cmd_r = _build_r_cmd(ws, py_bin, ws / "plantmatics" / "figures" / "shared" / "regenerate_stage_r_figures.R", r_args, run_fn)
    pr = run_fn(cmd_r, cwd=str(ws), env=env, check=False, capture_output=True, text=True)
    rc_list.append(int(getattr(pr, "returncode", 0)))
    st = "ok" if all(c == 0 for c in rc_list) else "warn"
    if run_fn is subprocess.run:
        print(f"[Regen Stage] {rel_id} -> {st} (rcs={rc_list})", flush=True)
        if st != "ok" and getattr(pr, "stderr", ""):
            print(pr.stderr[-600:], file=sys.stderr, flush=True)
    return {"stage": rel_id, "status": st, "returncodes": rc_list}


def _regenerate_stage06_diag(s6_dir: Path, ws: Path, child_threads: int, run_fn: Callable[..., Any]) -> Dict[str, Any]:
    s3_dir = s6_dir.parent / "03_intraspecific_clean"
    if not (s3_dir / "data" / "tables" / "triage_queue.csv").is_file():
        return {"stage": str(s6_dir), "status": "skipped_missing_s3"}
    rel_id, focal_tx, _ = _parse_stage_metadata(s6_dir, ws)
    py_bin = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
    env = {
        **os.environ, **NATIVE_THREAD_ENV,
        "PLANTMATICS_MAX_WORKERS": str(max(1, child_threads)), "PLANTMATICS_MAX_WORKERS": str(max(1, child_threads)),
        "PLANTMATICS_SKIP_FIGURES": "0", "PLANTMATICS_DEFER_FIGURES": "0",
    }
    r_args = ["--source-run", str(s3_dir), "--run-dir", str(s6_dir), "--run-id", rel_id]
    if focal_tx:
        r_args.extend(["--focal-taxon", focal_tx])
    cmd = _build_r_cmd(ws, py_bin, ws / "plantmatics" / "synthesis" / "discovery" / "step07_lineage_diagnosability.R", r_args, run_fn)
    pr = run_fn(cmd, cwd=str(ws), env=env, check=False, capture_output=True, text=True)
    return {"stage": rel_id, "status": "ok" if getattr(pr, "returncode", 0) == 0 else "warn"}


def regenerate_all_figures(
    *, run_dir: Optional[Path] = None, parent_dir: Optional[Path] = None, db_path: Optional[Path] = None,
    threads: Optional[int] = None, stage_jobs: Optional[int] = None, r_only: bool = False,
    workspace_root: Path = PROJECT_ROOT, subprocess_fn: Callable[..., Any] = subprocess.run,
    allowed_stage_dirs: Optional[Sequence[Path]] = None, skip_monograph_plate: bool = False,
) -> Dict[str, Any]:
    """Regenerate all PNG plates and interactive HTML dashboards deterministically across 1..N workers."""
    ws = Path(workspace_root).resolve()
    eff_db = _resolve_db_path(ws, db_path)
    eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else resolve_max_workers()
    cv2.setNumThreads(1)
    for k, v in NATIVE_THREAD_ENV.items():
        os.environ[k] = v

    targets = discover_regeneration_targets(run_dir=run_dir, parent_dir=parent_dir)
    if allowed_stage_dirs is not None:
        allow_set = {Path(p).resolve() for p in allowed_stage_dirs}
        targets["stages"] = [p for p in targets["stages"] if p.resolve() in allow_set]
    _prewarm_shared_caches(ws, eff_threads, subprocess_fn)

    is_mocked = subprocess_fn is not subprocess.run
    max_conc = 1 if (eff_threads <= 1 or is_mocked) else (int(stage_jobs) if (stage_jobs and stage_jobs >= 1) else min(8, eff_threads))

    stage_list = targets["stages"]
    n_st_jobs = max(1, min(max_conc, max(1, len(stage_list))))
    t_per_stage = max(1, eff_threads // n_st_jobs)
    if n_st_jobs > 1 and len(stage_list) > 1:
        with ThreadPoolExecutor(max_workers=n_st_jobs) as pool:
            stage_results = list(pool.map(lambda sd: _regenerate_single_stage(sd, ws, eff_db, t_per_stage, subprocess_fn, r_only), stage_list))
    else:
        stage_results = [_regenerate_single_stage(sd, ws, eff_db, t_per_stage, subprocess_fn, r_only) for sd in stage_list]

    s6_list = targets["stage06_diag"]
    n_s6_jobs = max(1, min(max_conc, max(1, len(s6_list))))
    t_per_s6 = max(1, eff_threads // n_s6_jobs)
    if n_s6_jobs > 1 and len(s6_list) > 1:
        with ThreadPoolExecutor(max_workers=n_s6_jobs) as pool:
            s6_results = list(pool.map(lambda sd: _regenerate_stage06_diag(sd, ws, t_per_s6, subprocess_fn), s6_list))
    else:
        s6_results = [_regenerate_stage06_diag(sd, ws, t_per_s6, subprocess_fn) for sd in s6_list]

    nov_results: List[str] = []
    orp_results: List[str] = []
    py_bin_n = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
    env_p = {**os.environ, **NATIVE_THREAD_ENV, "PLANTMATICS_MAX_WORKERS": str(eff_threads), "PLANTMATICS_SKIP_FIGURES": "0", "PLANTMATICS_DEFER_FIGURES": "0"}
    for od in targets["orphan_swarm"]:
        cmd_o = _build_r_cmd(ws, py_bin_n, ws / "plantmatics" / "figures" / "synth_plates" / "step07_orphan_swarm_figures.R", ["--stage-dir", str(od)], subprocess_fn)
        po = subprocess_fn(cmd_o, cwd=str(ws), env=env_p, check=False, capture_output=True, text=True)
        orp_results.append("ok" if getattr(po, "returncode", 0) == 0 else "warn")
    for nd in targets["novel_taxa"]:
        cmd_n = _build_r_cmd(ws, py_bin_n, ws / "plantmatics" / "figures" / "shared" / "regenerate_stage_r_figures.R", ["--mode", "novel_taxa", "--stage-dir", str(nd), "-j", str(eff_threads)], subprocess_fn)
        pn = subprocess_fn(cmd_n, cwd=str(ws), env=env_p, check=False, capture_output=True, text=True)
        nov_results.append("ok" if getattr(pn, "returncode", 0) == 0 else "warn")
    fup_results: List[str] = []
    for fd in targets["followup_ranges"]:
        cmd_f = _build_r_cmd(ws, py_bin_n, ws / "plantmatics" / "figures" / "synth_plates" / "step07_delimited_range_maps.R", ["--stage-dir", str(fd)], subprocess_fn)
        pf = subprocess_fn(cmd_f, cwd=str(ws), env=env_p, check=False, capture_output=True, text=True)
        fup_results.append("ok" if getattr(pf, "returncode", 0) == 0 else "warn")

    mono_results: List[str] = []
    if not is_mocked and not skip_monograph_plate:
        from plantmatics.figures.synth_plates.monograph_synthesis_fig import render_monograph_synthesis_png
        for md in targets["monograph"]:
            ms_csv = md / "Eastern_NA_Packera_Master_Synthesis.csv"
            if not ms_csv.is_file():
                cands = sorted(md.glob("*_Master_Synthesis.csv"))
                if not cands:
                    continue
                ms_csv = cands[0]
            with ms_csv.open("r", encoding="utf-8", newline="") as fh:
                rows = list(csv.DictReader(fh))
            rel_p = md.relative_to((ws / "runs").resolve()).as_posix() if (ws / "runs").resolve() in md.parents else md.name
            out_m = render_monograph_synthesis_png(md, rows, g2_run_id=f"{rel_p}/00_genus_wide/02_purified_genus")
            mono_results.append(str(out_m) if out_m is not None else "none")

    return {
        "n_stages": len(stage_results),
        "n_stage06_diag": len(s6_results),
        "n_orphan_swarm": len(orp_results),
        "n_novel_taxa": len(nov_results),
        "n_followup_ranges": len(fup_results),
        "n_monograph": len(mono_results),
        "stages": stage_results,
        "stage06_diag": s6_results,
        "orphan_swarm": orp_results,
        "novel_taxa": nov_results,
        "followup_ranges": fup_results,
        "monograph": mono_results,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Parallel in-place figure and HTML regenerator for Plantmatics runs.")
    p.add_argument("--run-dir", type=Path, default=None, help="Single stage directory to regenerate.")
    p.add_argument("--parent-dir", type=Path, default=None, help="Parent monograph or focal-complex run directory.")
    p.add_argument("--db", type=Path, default=None, help="Read-only SQLite WAL database path.")
    p.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None, help="Total CPU worker budget.")
    p.add_argument("--stage-jobs", type=int, default=None, help="Concurrent stage subprocesses (default: auto <= 8).")
    p.add_argument("--r-only", action="store_true", help="Skip Python Step 01/02 plates and refresh R/Monograph views only.")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.run_dir is None and args.parent_dir is None:
        raise SystemExit("Provide --run-dir and/or --parent-dir.")
    summary = regenerate_all_figures(
        run_dir=args.run_dir, parent_dir=args.parent_dir, db_path=args.db,
        threads=args.threads, stage_jobs=args.stage_jobs, r_only=bool(args.r_only),
    )
    print(json.dumps({k: summary[k] for k in ("n_stages", "n_stage06_diag", "n_orphan_swarm", "n_novel_taxa", "n_monograph")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
