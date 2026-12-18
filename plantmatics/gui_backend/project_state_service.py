"""Full per-study project state persistence (`project_state.json`), input staging, and session rehydration."""

from __future__ import annotations

import copy
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
from typing import Any, Dict, Mapping, Optional

PROJECT_STATE_SCHEMA = "plantmatics.project_state.v1"
_SAFE_FN_RE = re.compile(r"[^A-Za-z0-9._-]+")
_DEFAULT_MODALITIES = ["harvest", "vision", "morphometrics", "ecology", "genomics", "synthesis"]
_PLAN_KEYS = (
    ("harvester_session", "harvester_plan.json"),
    ("morph_session", "morph_plan.json"),
    ("ecology_session", "ecology_plan.json"),
    ("genomics_session", "genomics_plan.json"),
)


def _iso_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def default_project_state() -> Dict[str, Any]:
    return {
        "schema": PROJECT_STATE_SCHEMA,
        "saved_at": "",
        "selected_recipe_id": "",
        "modalities": list(_DEFAULT_MODALITIES),
        "execution_mode": "live",
        "custom_alpha": "",
        "bench_csv": "",
        "analysis_tier": "preset",
        "stage_options": {
            "eco_engine": "spatial_rf_maxent",
            "bait_kit": "angiosperms353",
            "custom_geotiff": "",
        },
        "authority_roster": None,
        "harvester_session": None,
        "morph_session": None,
        "ecology_session": None,
        "genomics_session": None,
        "active_workspace": "composer",
        "selected_catalog": "",
        "verified_catalogs": [],
        "taxon_color_overrides": {},
        "plate_customizer": None,
        "synced_caption_bundle": None,
        "publication_prefs": {
            "key_style": "fsus",
            "dwc_portal": "symbiota",
            "slip_batch": "all",
        },
    }


def _stage_file_into_study(raw_path: str, study_dir: Path, bucket: str) -> str:
    """Copy an external input file into `study_dir/inputs/<bucket>/` and return its study-relative POSIX path."""
    txt = str(raw_path or "").strip()
    if not txt:
        return ""
    if txt.startswith(("inputs/", "scans/", "plans/", "outputs/", "exports/", "http://", "https://", "/")):
        p = Path(txt)
        if not p.is_absolute():
            return txt
    else:
        return txt

    study_res = study_dir.resolve()
    try:
        src = Path(txt).expanduser().resolve()
    except OSError:
        return txt
    if src.is_relative_to(study_res):
        return src.relative_to(study_res).as_posix()
    if not src.is_file():
        return txt

    safe_name = _SAFE_FN_RE.sub("_", src.name).strip("._") or "input.dat"
    dest_dir = study_res / "inputs" / bucket
    dest_dir.mkdir(parents=True, exist_ok=True)
    dst = dest_dir / safe_name
    if dst.exists() and dst.stat().st_size != src.stat().st_size:
        stem, suf = dst.stem, dst.suffix
        idx = 2
        while (dest_dir / f"{stem}_{idx}{suf}").exists():
            idx += 1
        dst = dest_dir / f"{stem}_{idx}{suf}"
    if not dst.exists():
        shutil.copy2(src, dst)
    return dst.relative_to(study_res).as_posix()


def _resolve_study_rel_path(raw_path: str, study_dir: Path) -> str:
    txt = str(raw_path or "").strip()
    if not txt or txt.startswith(("http://", "https://", "/api/")):
        return txt
    p = Path(txt)
    if p.is_absolute():
        return txt
    cand = (study_dir / p).resolve()
    return str(cand) if cand.is_relative_to(study_dir.resolve()) else txt


def _rewrite_session_paths(obj: Any, study_dir: Path, bucket: str, *, to_relative: bool) -> Any:
    if isinstance(obj, dict):
        out: Dict[str, Any] = {}
        for k, v in obj.items():
            if k in ("path", "file_path", "plan_path", "bench_csv", "custom_geotiff") and isinstance(v, str) and v.strip():
                out[k] = _stage_file_into_study(v, study_dir, bucket) if to_relative else _resolve_study_rel_path(v, study_dir)
            elif k in ("paths", "input_paths", "dwca_paths") and isinstance(v, list):
                out[k] = [
                    (_stage_file_into_study(x, study_dir, bucket) if to_relative else _resolve_study_rel_path(x, study_dir))
                    if isinstance(x, str) else x
                    for x in v
                ]
            else:
                out[k] = _rewrite_session_paths(v, study_dir, bucket, to_relative=to_relative)
        return out
    if isinstance(obj, list):
        return [_rewrite_session_paths(item, study_dir, bucket, to_relative=to_relative) for item in obj]
    return obj


def _persist_compiled_plans(study_dir: Path, rel_state: Dict[str, Any]) -> None:
    plans_dir = study_dir / "plans"
    for sess_key, filename in _PLAN_KEYS:
        sess = rel_state.get(sess_key)
        if not isinstance(sess, dict):
            continue
        plan_obj = sess.get("plan") if isinstance(sess.get("plan"), dict) else (sess if sess_key == "harvester_session" else None)
        if plan_obj:
            _atomic_write_json(plans_dir / filename, plan_obj)


def save_project_state(study_dir: Path, incoming: Mapping[str, Any]) -> Dict[str, Any]:
    """Normalize, stage external files into `study_dir/inputs/`, persist `project_state.json`, and return resolved state."""
    existing = load_project_state(study_dir, resolve_paths=False)
    merged = {**default_project_state(), **existing}
    for k, v in incoming.items():
        if k in merged:
            merged[k] = copy.deepcopy(v)

    for sess_key, bucket in (
        ("harvester_session", "harvester"),
        ("morph_session", "morphometrics"),
        ("ecology_session", "ecology"),
        ("genomics_session", "genomics"),
    ):
        if merged.get(sess_key) is not None:
            merged[sess_key] = _rewrite_session_paths(merged[sess_key], study_dir, bucket, to_relative=True)

    if isinstance(merged.get("bench_csv"), str) and merged["bench_csv"].strip():
        merged["bench_csv"] = _stage_file_into_study(merged["bench_csv"], study_dir, "morphometrics")
    if isinstance(merged.get("stage_options"), dict) and merged["stage_options"].get("custom_geotiff"):
        merged["stage_options"]["custom_geotiff"] = _stage_file_into_study(
            str(merged["stage_options"]["custom_geotiff"]), study_dir, "ecology"
        )

    merged["schema"] = PROJECT_STATE_SCHEMA
    merged["saved_at"] = _iso_now()
    _atomic_write_json(study_dir / "project_state.json", merged)
    _persist_compiled_plans(study_dir, merged)

    meta_p = study_dir / "study.json"
    if meta_p.is_file():
        try:
            meta = json.loads(meta_p.read_text(encoding="utf-8"))
            meta["updated_at"] = merged["saved_at"]
            _atomic_write_json(meta_p, meta)
        except Exception:
            pass
    return load_project_state(study_dir, resolve_paths=True)


def load_project_state(study_dir: Path, *, resolve_paths: bool = True) -> Dict[str, Any]:
    """Read `studies/<id>/project_state.json` (or defaults) and optionally resolve study-relative paths."""
    base = default_project_state()
    state_p = study_dir / "project_state.json"
    if state_p.is_file():
        try:
            raw = json.loads(state_p.read_text(encoding="utf-8"))
            if isinstance(raw, dict):
                for k, v in raw.items():
                    if k in base:
                        base[k] = v
        except Exception:
            pass
    if not resolve_paths:
        return base

    for sess_key, bucket in (
        ("harvester_session", "harvester"),
        ("morph_session", "morphometrics"),
        ("ecology_session", "ecology"),
        ("genomics_session", "genomics"),
    ):
        if base.get(sess_key) is not None:
            base[sess_key] = _rewrite_session_paths(base[sess_key], study_dir, bucket, to_relative=False)
    if isinstance(base.get("bench_csv"), str) and base["bench_csv"].strip():
        base["bench_csv"] = _resolve_study_rel_path(base["bench_csv"], study_dir)
    if isinstance(base.get("stage_options"), dict) and base["stage_options"].get("custom_geotiff"):
        base["stage_options"]["custom_geotiff"] = _resolve_study_rel_path(
            str(base["stage_options"]["custom_geotiff"]), study_dir
        )
    return base


def hydrate_backend_sessions_from_state(app_state: Any, resolved_state: Mapping[str, Any]) -> None:
    """Restore per-study backend modality sessions from saved `project_state.json` on activation."""
    for attr in ("harvester_session", "morph_session", "ecology_session", "genomics_session"):
        val = resolved_state.get(attr)
        setattr(app_state, attr, copy.deepcopy(val) if isinstance(val, dict) else None)


def bind_study_plans_to_job_payload(study_dir: Path, payload: Dict[str, Any]) -> None:
    """Attach saved study `plans/*_plan.json` files to a submitted DAG job payload automatically."""
    plans_dir = study_dir / "plans"
    mapping = (
        ("harvester_plan_path", plans_dir / "harvester_plan.json"),
        ("morph_plan_path", plans_dir / "morph_plan.json"),
        ("ecology_plan_path", plans_dir / "ecology_plan.json"),
        ("genomics_plan_path", plans_dir / "genomics_plan.json"),
    )
    for key, path in mapping:
        if not payload.get(key) and path.is_file():
            payload[key] = str(path)
    legacy_harv = study_dir / "harvester_plan.json"
    if not payload.get("harvester_plan_path") and legacy_harv.is_file():
        payload["harvester_plan_path"] = str(legacy_harv)
