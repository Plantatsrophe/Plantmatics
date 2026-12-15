#!/usr/bin/env python3
"""Unified Plantmatics CLI facade orchestrating Steps 01 to 07 across SQLite WAL and CSV snapshots."""

from __future__ import annotations

import argparse
import importlib
import logging
import os
from pathlib import Path
import shutil
import ssl
import subprocess
import sys

PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def _ensure_relocated_ca_bundle() -> None:
    """Ensure SSL_CERT_FILE / REQUESTS_CA_BUNDLE / CURL_CA_BUNDLE point to a valid CA store in relocated runtimes."""
    existing = str(os.environ.get("SSL_CERT_FILE") or "").strip()
    if existing and Path(existing).is_file():
        return
    default_ca = ssl.get_default_verify_paths().cafile
    if default_ca and Path(default_ca).is_file():
        return
    candidates: list[Path] = []
    prefix = str(os.environ.get("CONDA_PREFIX") or "").strip() or str(Path(sys.prefix))
    if prefix:
        p = Path(prefix)
        candidates.extend([
            p / "ssl" / "cacert.pem",
            p / "ssl" / "cert.pem",
            p / "Library" / "ssl" / "cacert.pem",
            p / "Library" / "ssl" / "cert.pem",
        ])
    try:
        import certifi  # type: ignore
        candidates.append(Path(certifi.where()))
    except Exception:
        pass
    for ca in candidates:
        if ca.is_file():
            ca_str = str(ca)
            os.environ["SSL_CERT_FILE"] = ca_str
            os.environ.setdefault("REQUESTS_CA_BUNDLE", ca_str)
            os.environ.setdefault("CURL_CA_BUNDLE", ca_str)
            return


_ensure_relocated_ca_bundle()

# Canonical Momocs GitHub remediation command referenced by check-env diagnostics
MOMOCS_GITHUB_REMEDIATION = 'Rscript -e \'remotes::install_github("MomX/Momocs")\''

from plantmatics.core.runtime.artifact_manager import ensure_model_weights
from plantmatics.core.config.config import (
    PipelineConfig,
    ensure_run_curated_vouchers_snapshot,
    generate_default_run_id,
    get_active_run_dir,
    initialize_run_directory,
    resolve_canonical_run_id,
    write_run_metadata,
)
from plantmatics.core.db.store.db import purge_runs_only, purge_segments_and_runs
from plantmatics.core.errors import format_cli_error_banner
from plantmatics.pipeline.cli.cli_env_doctor import (
    check_environment,
    run_check_env,
    run_download_weights,
)
from plantmatics.pipeline.cli.cli_parser_subcommands_a import (
    _add_common_subparser_args,
    _add_curation_parity_args,
    register_subcommands_a,
)
from plantmatics.pipeline.cli.cli_parser_subcommands_b import register_subcommands_b
from plantmatics.pipeline.cli.cli_run_context import (
    _COHORT_SYNC_CACHE,
    _apply_explicit_db_arg,
    _attach_run_log_handler,
    _db_has_extracted_contours,
    _resolve_active_run_context,
    _resolve_focal_and_intraspecific,
    _sync_run_cohort_in_db,
    check_gpu_availability,
    logger,
    verify_dir_has_files,
    verify_file_exists,
)
from plantmatics.pipeline.cli.cli_stage_genomics_dl import (
    run_download_public_cytology_cli,
    run_download_public_genomics_cli,
    run_download_taxonomic_backbone_cli,
    run_genomics_cli,
    run_genomics_stream,
    run_skim_organellar_cli,
)
from plantmatics.pipeline.cli.cli_stage_harvest_seg import (
    get_lm3_python_executable,
    run_harvest,
    run_segment,
)
from plantmatics.pipeline.cli.cli_stage_morph_layers import (
    _maybe_ensure_cytology_records,
    _maybe_ensure_environmental_layers,
    _maybe_ensure_taxonomic_backbone,
    run_download_env,
    run_morphometrics,
)
from plantmatics.pipeline.cli.cli_stage_synthesis import (
    run_all,
    run_purge_runs_only,
    run_purge_segments,
    run_synthesis,
)
from plantmatics.pipeline.dag.engine_dag import CrossPlatformDAGEngine


def run_dag_cli(args: argparse.Namespace, _cfg: PipelineConfig) -> None:
    """Dispatch `main.py run-dag` into `CrossPlatformDAGEngine`."""
    import json

    engine = CrossPlatformDAGEngine(
        PROJECT_ROOT,
        run_id=getattr(args, "run_id", None),
        db_path=getattr(args, "db", None),
        modalities=getattr(args, "modalities", None),
        start_step=int(getattr(args, "start_step", 1) or 1),
        skip_harvest=bool(getattr(args, "skip_harvest", False)),
        threads=getattr(args, "threads", None),
        gpu_batch_size=getattr(args, "gpu_batch_size", None),
        focal_taxon=str(getattr(args, "focal_taxon", "") or ""),
        taxa=getattr(args, "taxa", None),
        exclude_taxa=getattr(args, "exclude_taxa", None),
        intraspecific_mode=bool(getattr(args, "intraspecific_mode", False)),
        determiner_tier=str(getattr(args, "determiner_tier", "") or ""),
        gold_only=bool(getattr(args, "gold_only", False)),
        gold_anchors=int(getattr(args, "gold_anchors", 75) or 75),
        exclude_misidentified=bool(getattr(args, "exclude_misidentified", False)),
        triage_source=str(getattr(args, "triage_source", "ALL") or "ALL"),
        reassigned_from=str(getattr(args, "reassigned_from", "") or ""),
        spatial_thin_km=float(getattr(args, "spatial_thin_km", 0.0) or 0.0),
        geographic_scope=str(getattr(args, "geographic_scope", "eastern_na") or "eastern_na"),
        include_western=bool(getattr(args, "include_western", False)),
        countries=getattr(args, "countries", None),
        demo=bool(getattr(args, "demo", False)),
        no_warm_r=bool(getattr(args, "no_warm_r", False)),
        defer_figures=bool(getattr(args, "defer_figures", False)),
        force=bool(getattr(args, "force", False)),
        resegment=bool(getattr(args, "resegment", False)),
        limit=getattr(args, "limit", None),
        skip_env_download=bool(getattr(args, "skip_env_download", False)),
        skip_cytology_download=bool(getattr(args, "skip_cytology_download", False)),
        skip_backbone_download=bool(getattr(args, "skip_backbone_download", False)),
        skip_nwi_network=bool(getattr(args, "skip_nwi_network", False)),
        discover_complexes=bool(getattr(args, "discover_complexes", False)),
        lineage_diagnosability_source=str(getattr(args, "lineage_diagnosability_source", "") or ""),
        cli_args=sys.argv[1:],
    )
    res = engine.execute(dry_run=bool(getattr(args, "dry_run", False)))
    if getattr(args, "dry_run", False):
        sys.stdout.write(json.dumps(res, indent=2) + "\n")


def run_serve_gui_cli(args: argparse.Namespace, _cfg: PipelineConfig) -> None:
    """Dispatch `main.py serve-gui` into the FastAPI/WebSocket GUI backend."""
    from plantmatics.gui_backend.app import run_gui_backend_server

    ws_env = str(os.environ.get("PLANTMATICS_WORKSPACE_ROOT", "")).strip()
    run_gui_backend_server(
        host=str(getattr(args, "host", "127.0.0.1") or "127.0.0.1"),
        port=int(getattr(args, "port", 8765) or 8765),
        workspace_root=Path(ws_env) if ws_env else PROJECT_ROOT,
        db_path=getattr(args, "db", None),
        api_token=getattr(args, "api_token", None),
    )


def run_campaign_cli(args: argparse.Namespace, _cfg: PipelineConfig) -> None:
    """Dispatch `main.py monograph|complex|novel` to pure-Python campaign orchestrators."""
    sub = str(getattr(args, "subcommand", ""))
    rem = list(getattr(args, "campaign_args", []) or [])
    if sub == "monograph":
        from plantmatics.pipeline.campaigns.resolve_genus_monograph import main as camp_main
    elif sub == "complex":
        from plantmatics.pipeline.campaigns.resolve_focal_species_complex import main as camp_main
    else:
        from plantmatics.pipeline.campaigns.evaluate_novel_taxa import main as camp_main
    rc = camp_main(rem)
    if rc:
        sys.exit(int(rc))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="main.py",
        description="Plantmatics Universal Vascular-Plant Systematics Pipeline.",
    )
    parser.add_argument(
        "-c", "--config",
        type=Path,
        default=None,
        help="Path to YAML configuration file (default: config/config.yaml).",
    )
    parser.add_argument(
        "-v", "--verbose",
        action="store_true",
        default=False,
        help="Enable verbose debugging output.",
    )
    parser.add_argument(
        "--run-id",
        type=str,
        default=None,
        help="Optional run identifier for isolated run directory under runs/<run_id>/ (default: run_YYYYMMDD_HHMMSS).",
    )
    parser.add_argument(
        "--db",
        type=Path,
        default=None,
        help="Optional override path to SQLite database (default: data/plantmatics.sqlite).",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        default=False,
        help="Run in ephemeral test isolation mode (PLANTMATICS_DEMO_MODE=1).",
    )
    parser.add_argument(
        "-j", "--threads", "--workers",
        dest="threads",
        type=int,
        default=None,
        help="Maximum CPU worker threads across local Python and R stages (default: auto).",
    )
    parser.add_argument(
        "--gpu-batch-size",
        dest="gpu_batch_size",
        type=int,
        default=None,
        help="GPU inference batch size for LeafMachine3 (YOLO26x / UNet++ v9 / ONNX Runtime) (default: stage-optimal).",
    )
    parser.add_argument(
        "--batch-size",
        dest="gpu_batch_size",
        type=int,
        default=argparse.SUPPRESS,
        help=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--purge-segments",
        "--purge-old-data",
        dest="purge_segments",
        action="store_true",
        default=False,
        help="Purge all previous Step 02 to 07 segments, masks, contours, run directories, and SQLite segmentation tables while preserving Step 01 vouchers and raw images.",
    )
    parser.add_argument(
        "--purge-runs-only",
        "--purge-run-outputs",
        dest="purge_runs_only",
        action="store_true",
        default=False,
        help="Purge only Step 03 to 07 run outputs and Tier B SQLite tables while preserving Step 01 vouchers and Step 02 segmentation.",
    )
    parser.add_argument(
        "--no-purge-runs",
        dest="purge_runs",
        action="store_false",
        default=True,
        help="When purging segments, preserve historical runs/ directories.",
    )

    subparsers = parser.add_subparsers(dest="subcommand", required=False, help="Pipeline phase to execute")
    register_subcommands_a(subparsers)
    register_subcommands_b(subparsers)
    return parser


def main() -> None:
    parser = build_parser()
    raw_argv = list(sys.argv[1:])
    camp_idx = next((i for i, tok in enumerate(raw_argv) if tok in ("monograph", "complex", "novel")), None)
    if camp_idx is not None:
        args = parser.parse_args(raw_argv[: camp_idx + 1])
        args.campaign_args = raw_argv[camp_idx + 1 :]
    else:
        args = parser.parse_args(raw_argv)
    _apply_explicit_db_arg(args)

    if args.verbose:
        logger.setLevel(logging.DEBUG)

    if args.subcommand == "purge":
        if getattr(args, "runs_only", False) and not getattr(args, "segments", False):
            run_purge_runs_only(args)
        elif getattr(args, "segments", False):
            run_purge_segments(args)
        else:
            parser.error("purge requires --runs-only or --segments")
        return

    if args.subcommand in ("purge-runs-only", "purge-run-outputs"):
        run_purge_runs_only(args)
        return

    if getattr(args, "purge_runs_only", False) and not args.subcommand:
        run_purge_runs_only(args)
        return

    if args.subcommand in ("purge-segments", "purge-old-data"):
        run_purge_segments(args)
        return

    if getattr(args, "purge_segments", False) and not args.subcommand:
        run_purge_segments(args)
        return

    if not args.subcommand:
        parser.error("the following arguments are required: subcommand")

    if args.subcommand in ("check-env", "doctor"):
        run_check_env(args)
        return

    if getattr(args, "purge_segments", False) and args.subcommand != "segment":
        run_purge_segments(args)

    try:
        cfg = PipelineConfig.from_yaml(args.config)
    except Exception as exc:
        logger.error(format_cli_error_banner(exc, subcommand=str(args.subcommand or "config")))
        raise

    dispatch = {
        "check-env": run_check_env,
        "download-weights": run_download_weights,
        "download-env": run_download_env,
        "purge-segments": run_purge_segments,
        "purge-old-data": run_purge_segments,
        "purge-runs-only": run_purge_runs_only,
        "purge-run-outputs": run_purge_runs_only,
        "harvest": run_harvest,
        "segment": run_segment,
        "morphometrics": run_morphometrics,
        "genomics": run_genomics_cli,
        "skim-organellar": run_skim_organellar_cli,
        "download-public-genomics": run_download_public_genomics_cli,
        "download-public-cytology": run_download_public_cytology_cli,
        "download-taxonomic-backbone": run_download_taxonomic_backbone_cli,
        "synthesis": run_synthesis,
        "analyze": run_synthesis,
        "run-all": run_all,
        "run-dag": run_dag_cli,
        "monograph": run_campaign_cli,
        "complex": run_campaign_cli,
        "novel": run_campaign_cli,
        "serve-gui": run_serve_gui_cli,
    }

    handler = dispatch.get(args.subcommand)
    if handler:
        try:
            handler(args, cfg)
        except Exception as exc:
            logger.error(format_cli_error_banner(exc, subcommand=str(args.subcommand or "")))
            raise
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
