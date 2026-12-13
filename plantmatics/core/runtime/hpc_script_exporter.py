"""One-click HPC cluster batch script exporter (SLURM .sbatch, PBS/Torque .pbs, and study manifest)."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Union


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _safe_job_slug(text: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9_-]+", "_", str(text or "").strip()).strip("_")
    return (slug[:42] or "plantmatics_job")


def _safe_walltime(raw: str) -> str:
    txt = str(raw or "").strip()
    if re.match(r"^\d{1,3}:\d{2}:\d{2}$", txt):
        return txt
    return "12:00:00"


def _build_slurm_script(manifest: Mapping[str, Any], manifest_rel: str) -> str:
    res = manifest["resources"]
    job_name = str(manifest["job_name"])
    cpus = int(res["cpus"])
    mem_gb = int(res["mem_gb"])
    gpus = int(res["gpus"])
    walltime = str(res["walltime"])
    partition = str(res["partition"] or "general")
    account = str(res.get("account") or "").strip()
    email = str(res.get("email") or "").strip()
    mods = ",".join(manifest["modalities"])

    lines = [
        "#!/usr/bin/env bash",
        f"#SBATCH --job-name={job_name}",
        f"#SBATCH --partition={partition}",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        f"#SBATCH --cpus-per-task={cpus}",
        f"#SBATCH --mem={mem_gb}G",
        f"#SBATCH --time={walltime}",
        f"#SBATCH --output={job_name}_%j.out",
        f"#SBATCH --error={job_name}_%j.err",
    ]
    if gpus > 0:
        lines.append(f"#SBATCH --gres=gpu:{gpus}")
    if account:
        lines.append(f"#SBATCH --account={account}")
    if email:
        lines.append(f"#SBATCH --mail-user={email}")
        lines.append("#SBATCH --mail-type=END,FAIL")

    lines.extend([
        "",
        "set -euo pipefail",
        "",
        "# Prevent BLAS / OpenMP / OpenCV oversubscription across bounded Plantmatics worker pools",
        "export OMP_NUM_THREADS=1",
        "export OPENBLAS_NUM_THREADS=1",
        "export MKL_NUM_THREADS=1",
        "export VECLIB_MAXIMUM_THREADS=1",
        "export RCPP_PARALLEL_NUM_THREADS=1",
        'export PLANTMATICS_MAX_WORKERS="${SLURM_CPUS_PER_TASK:-' + str(cpus) + '}"',
        'export PLANTMATICS_HEADLESS="1"',
        f'export PLANTMATICS_HPC_MANIFEST="${{SLURM_SUBMIT_DIR:-$PWD}}/{manifest_rel}"',
        "",
        'echo "[Plantmatics HPC] Starting SLURM job ${SLURM_JOB_ID:-local} with ${PLANTMATICS_MAX_WORKERS} workers"',
        f'echo "[Plantmatics HPC] Genus={manifest["target_genus"]} | Bauplan={manifest["bauplan_id"]} | Modalities={mods}"',
        "",
        'PYTHON_BIN="${PLANTMATICS_PYTHON:-.venv/bin/python}"',
        'if [ ! -x "${PYTHON_BIN}" ]; then PYTHON_BIN="$(command -v python3)"; fi',
        "",
        '"${PYTHON_BIN}" -m plantmatics.pipeline.dag.engine_dag \\',
        f'  --target-genus "{manifest["target_genus"]}" \\',
        f'  --bauplan "{manifest["bauplan_id"]}" \\',
        f'  --evolutionary-mode "{manifest["evolutionary_mode"]}" \\',
        f'  --modalities "{mods}" \\',
        '  --threads "${PLANTMATICS_MAX_WORKERS}" \\',
        '  --manifest "${PLANTMATICS_HPC_MANIFEST}"',
        "",
    ])
    return "\n".join(lines)


def _build_pbs_script(manifest: Mapping[str, Any], manifest_rel: str) -> str:
    res = manifest["resources"]
    job_name = str(manifest["job_name"])
    cpus = int(res["cpus"])
    mem_gb = int(res["mem_gb"])
    gpus = int(res["gpus"])
    walltime = str(res["walltime"])
    queue = str(res["queue"] or "batch")
    account = str(res.get("account") or "").strip()
    email = str(res.get("email") or "").strip()
    mods = ",".join(manifest["modalities"])

    select_spec = f"select=1:ncpus={cpus}:mem={mem_gb}gb"
    if gpus > 0:
        select_spec += f":ngpus={gpus}"

    lines = [
        "#!/usr/bin/env bash",
        f"#PBS -N {job_name[:15]}",
        f"#PBS -q {queue}",
        f"#PBS -l {select_spec}",
        f"#PBS -l walltime={walltime}",
        "#PBS -j oe",
        f"#PBS -o {job_name}.pbs.log",
    ]
    if account:
        lines.append(f"#PBS -A {account}")
    if email:
        lines.append(f"#PBS -M {email}")
        lines.append("#PBS -m abe")

    lines.extend([
        "",
        "set -euo pipefail",
        'cd "${PBS_O_WORKDIR:-$PWD}"',
        "",
        "# Prevent BLAS / OpenMP / OpenCV oversubscription across bounded Plantmatics worker pools",
        "export OMP_NUM_THREADS=1",
        "export OPENBLAS_NUM_THREADS=1",
        "export MKL_NUM_THREADS=1",
        "export VECLIB_MAXIMUM_THREADS=1",
        "export RCPP_PARALLEL_NUM_THREADS=1",
        'export PLANTMATICS_MAX_WORKERS="${NCPUS:-' + str(cpus) + '}"',
        'export PLANTMATICS_HEADLESS="1"',
        f'export PLANTMATICS_HPC_MANIFEST="${{PBS_O_WORKDIR:-$PWD}}/{manifest_rel}"',
        "",
        'echo "[Plantmatics HPC] Starting PBS job ${PBS_JOBID:-local} with ${PLANTMATICS_MAX_WORKERS} workers"',
        f'echo "[Plantmatics HPC] Genus={manifest["target_genus"]} | Bauplan={manifest["bauplan_id"]} | Modalities={mods}"',
        "",
        'PYTHON_BIN="${PLANTMATICS_PYTHON:-.venv/bin/python}"',
        'if [ ! -x "${PYTHON_BIN}" ]; then PYTHON_BIN="$(command -v python3)"; fi',
        "",
        '"${PYTHON_BIN}" -m plantmatics.pipeline.dag.engine_dag \\',
        f'  --target-genus "{manifest["target_genus"]}" \\',
        f'  --bauplan "{manifest["bauplan_id"]}" \\',
        f'  --evolutionary-mode "{manifest["evolutionary_mode"]}" \\',
        f'  --modalities "{mods}" \\',
        '  --threads "${PLANTMATICS_MAX_WORKERS}" \\',
        '  --manifest "${PLANTMATICS_HPC_MANIFEST}"',
        "",
    ])
    return "\n".join(lines)


def export_hpc_cluster_bundle(
    output_dir: Union[str, Path],
    *,
    scheduler: str = "both",
    study_name: str = "Plantmatics Study",
    target_genus: str = "Packera",
    bauplan_id: str = "auto",
    evolutionary_mode: str = "auto",
    modalities: Optional[Sequence[str]] = None,
    cpus: int = 16,
    mem_gb: int = 64,
    gpus: int = 1,
    walltime: str = "12:00:00",
    partition: str = "general",
    queue: str = "batch",
    account: str = "",
    email: str = "",
    job_name: str = "",
    study_dir: str = "",
    db_path: str = "",
    active_plans: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Write ready-to-submit SLURM/PBS batch scripts and a portable HPC manifest JSON."""
    sched = str(scheduler or "both").strip().lower()
    if sched not in {"slurm", "pbs", "both"}:
        raise ValueError(f"Unsupported scheduler '{scheduler}'. Use 'slurm', 'pbs', or 'both'.")

    out_root = Path(output_dir).expanduser().resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    eff_cpus = max(1, min(256, int(cpus)))
    eff_mem = max(4, min(2048, int(mem_gb)))
    eff_gpus = max(0, min(8, int(gpus)))
    eff_wall = _safe_walltime(walltime)
    eff_job = _safe_job_slug(job_name or f"pm_{target_genus}_{study_name}")
    eff_mods: List[str] = [str(m).strip() for m in (modalities or ["morphology", "ecology", "genomics", "synthesis"]) if str(m).strip()]

    manifest: Dict[str, Any] = {
        "schema_version": "plantmatics_hpc_bundle_v1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "job_name": eff_job,
        "scheduler": sched,
        "study_name": str(study_name or "Plantmatics Study").strip(),
        "target_genus": str(target_genus or "Packera").strip(),
        "bauplan_id": str(bauplan_id or "auto").strip(),
        "evolutionary_mode": str(evolutionary_mode or "auto").strip(),
        "modalities": eff_mods,
        "study_dir": str(study_dir or ""),
        "db_path": str(db_path or ""),
        "resources": {
            "cpus": eff_cpus,
            "mem_gb": eff_mem,
            "gpus": eff_gpus,
            "walltime": eff_wall,
            "partition": str(partition or "general").strip(),
            "queue": str(queue or "batch").strip(),
            "account": str(account or "").strip(),
            "email": str(email or "").strip(),
        },
        "thread_env": {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "RCPP_PARALLEL_NUM_THREADS": "1",
            "PLANTMATICS_MAX_WORKERS": str(eff_cpus),
        },
        "active_plans": dict(active_plans or {}),
    }

    manifest_path = out_root / "hpc_study_manifest.json"
    _atomic_write_text(manifest_path, json.dumps(manifest, indent=2) + "\n")

    written_files: List[str] = [str(manifest_path)]
    slurm_path: Optional[Path] = None
    pbs_path: Optional[Path] = None
    slurm_preview = ""
    pbs_preview = ""

    if sched in {"slurm", "both"}:
        slurm_preview = _build_slurm_script(manifest, manifest_path.name)
        slurm_path = out_root / "submit_plantmatics.sbatch"
        _atomic_write_text(slurm_path, slurm_preview)
        os.chmod(slurm_path, 0o755)
        written_files.append(str(slurm_path))

    if sched in {"pbs", "both"}:
        pbs_preview = _build_pbs_script(manifest, manifest_path.name)
        pbs_path = out_root / "submit_plantmatics.pbs"
        _atomic_write_text(pbs_path, pbs_preview)
        os.chmod(pbs_path, 0o755)
        written_files.append(str(pbs_path))

    return {
        "output_dir": str(out_root),
        "scheduler": sched,
        "job_name": eff_job,
        "manifest_path": str(manifest_path),
        "slurm_path": str(slurm_path) if slurm_path else None,
        "pbs_path": str(pbs_path) if pbs_path else None,
        "files": written_files,
        "slurm_preview": slurm_preview,
        "pbs_preview": pbs_preview,
        "manifest": manifest,
    }
