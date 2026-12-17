"""Zero-prebaked Sandbox Mini-Run study materializer, ONNX readiness gate, and modality auto-binder."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
from typing import Any, Dict, List, Optional

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.gui_backend.project_scope_utils import build_study_harvester_plan
from plantmatics.gui_backend.routes_projects_crud import reset_study_scoped_app_sessions
from plantmatics.gui_backend.sandbox_tutorials import PROJECT_ROOT, RAW_BUNDLES_ROOT, get_sandbox_tutorial
from plantmatics.gui_backend.single_sheet_vision import inspect_vision_models_ready
from plantmatics.gui_backend.study_hydration import load_study_vouchers

REQUIRED_LM3_ROLES = ("plant_detector", "archival_detector", "leaf_segmenter", "landmark_pose")


class VisionModelsRequiredError(RuntimeError):
    """Raised when core LeafMachine3 ONNX models are missing or disabled."""

    def __init__(self, missing_assets: List[Dict[str, Any]], message: str = "") -> None:
        self.missing_assets = list(missing_assets)
        names = ", ".join(str(m.get("title") or m.get("asset_id")) for m in self.missing_assets)
        super().__init__(
            message
            or f"PM-VISION-MODELS-REQUIRED: Core LeafMachine3 ONNX vision models are required for real segmentation ({names}). Open the Vision Model Install Wizard to download or enable them."
        )


def ensure_vision_models_ready(*, require_all_core: bool = True) -> Dict[str, Any]:
    """Verify core LeafMachine3 ONNX models are installed and enabled before running real vision."""
    status = inspect_vision_models_ready()
    models = list(status.get("models") or [])
    req_roles = set(REQUIRED_LM3_ROLES) if require_all_core else {"plant_detector", "leaf_segmenter"}
    missing = [m for m in models if str(m.get("role") or "") in req_roles and not bool(m.get("ready"))]
    if missing:
        raise VisionModelsRequiredError(missing)
    return status


def _link_or_copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink(missing_ok=True)
    src_real = src.resolve()
    try:
        os.link(str(src_real), str(dst))
    except OSError:
        shutil.copy2(str(src_real), str(dst))


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _stage_tree_links(src_dir: Path, dst_dir: Path) -> List[str]:
    staged: List[str] = []
    if not src_dir.is_dir():
        return staged
    for item in sorted(src_dir.rglob("*")):
        if item.is_file():
            rel = item.relative_to(src_dir)
            target = dst_dir / rel
            _link_or_copy(item, target)
            staged.append(str(target))
    return staged


def discover_study_modality_files(study_dir: Path) -> Dict[str, List[str]]:
    """Return real staged/extracted files on disk inside `study_dir` for Morph, Ecology, and Genomics."""
    data_dir = study_dir / "data"
    morph_files: List[str] = []
    eco_files: List[str] = []
    geno_files: List[str] = []

    # Morphometrics: only real extracted Step 02/03 contours, .tps landmarks, or measured trait manifests
    for cand in (
        data_dir / "tables" / "extracted_leaf_manifest.csv",
        data_dir / "tables" / "voucher_reproductive_metrics.csv",
    ):
        if cand.is_file() and cand.stat().st_size > 0:
            morph_files.append(str(cand))
    for sub in (data_dir / "contours", data_dir / "landmarks", data_dir / "morphometrics"):
        if sub.is_dir():
            for f in sorted(sub.rglob("*")):
                if f.is_file() and f.suffix.lower() in {".tps", ".csv", ".tsv", ".txt", ".json"}:
                    morph_files.append(str(f))
    # Also scan latest run outputs if Step 02 wrote into runs/<run_id>/data/
    runs_dir = study_dir / "runs"
    if runs_dir.is_dir():
        run_subs = [p for p in sorted(runs_dir.iterdir(), reverse=True) if p.is_dir() and p.name != "latest"]
        if run_subs:
            latest_data = run_subs[0] / "data"
            for cand in (
                latest_data / "tables" / "extracted_leaf_manifest.csv",
                latest_data / "tables" / "leaf_efa_harmonics.csv",
            ):
                if cand.is_file() and str(cand) not in morph_files:
                    morph_files.append(str(cand))
            cdir = latest_data / "contours"
            if cdir.is_dir():
                for f in sorted(cdir.glob("*.csv"))[:60]:
                    if str(f) not in morph_files:
                        morph_files.append(str(f))

    # Ecology: real clipped environmental GeoTIFFs + study occurrences CSV + computed SDM GeoTIFFs
    env_dir = data_dir / "environmental"
    if env_dir.is_dir():
        for f in sorted(env_dir.rglob("*")):
            if f.is_file() and f.suffix.lower() in {".tif", ".tiff", ".asc", ".csv", ".geojson"}:
                eco_files.append(str(f))
    occ_csv = data_dir / "tables" / "study_occurrences.csv"
    if occ_csv.is_file():
        eco_files.append(str(occ_csv))

    # Genomics & Cytology: real staged NCBI FASTA/VCF + CCDB cytology CSVs
    for sub in (data_dir / "genomics", data_dir / "cytology"):
        if sub.is_dir():
            for f in sorted(sub.rglob("*")):
                if f.is_file() and f.suffix.lower() in {".fasta", ".fa", ".fna", ".vcf", ".gz", ".nwk", ".tre", ".csv", ".tsv"}:
                    geno_files.append(str(f))

    return {"morphometrics": morph_files, "ecology": eco_files, "genomics": geno_files}


def _export_study_occurrences_csv(vouchers: List[Dict[str, Any]], dst_csv: Path) -> None:
    import csv

    dst_csv.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "catalogNumber", "species_standardized", "institutionCode",
        "decimalLatitude", "decimalLongitude", "eventDate", "stateProvince", "county", "locality",
    ]
    with dst_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for v in vouchers:
            lat, lon = v.get("decimalLatitude"), v.get("decimalLongitude")
            if lat is None or lon is None or (float(lat) == 0.0 and float(lon) == 0.0):
                continue
            w.writerow({k: v.get(k, "") for k in fields})


def launch_or_reset_sandbox_study(
    tutorial_id: str,
    *,
    studies_root: Path,
    workspace_root: Path = PROJECT_ROOT,
    reset: bool = True,
    require_models: bool = True,
    app_state: Optional[Any] = None,
) -> Dict[str, Any]:
    """Materialize a zero-prebaked isolated Sandbox Mini-Run study from raw archival assets only."""
    tut = get_sandbox_tutorial(tutorial_id)
    vision_status = ensure_vision_models_ready() if require_models else inspect_vision_models_ready()

    study_id = f"_sandbox_{tut['tutorial_id']}"
    study_dir = (Path(studies_root).resolve() / study_id).resolve()
    if reset and study_dir.exists():
        shutil.rmtree(study_dir, ignore_errors=True)

    data_dir = study_dir / "data"
    raw_v_dir = data_dir / "raw_vouchers"
    exports_dir = study_dir / "exports"
    for d in (raw_v_dir, data_dir / "tables", data_dir / "environmental", data_dir / "genomics", data_dir / "cytology", exports_dir):
        d.mkdir(parents=True, exist_ok=True)

    # Stage 15-18 high-resolution real museum scans into study/data/raw_vouchers/
    ws_res = Path(workspace_root).resolve()
    asset_search_roots = [
        ws_res / "gui" / "public",
        ws_res / "gui_dist",
        ws_res.parent / "resources",
        PROJECT_ROOT / "gui" / "public",
        PROJECT_ROOT / "gui_dist",
        PROJECT_ROOT.parent / "resources",
    ]
    db_rows: List[Dict[str, Any]] = []
    for v in tut["vouchers"]:
        cat = str(v["catalogNumber"]).strip()
        rel_asset = str(v.get("sheet_image_uri") or "").lstrip("/")
        src_img = next((r / rel_asset for r in asset_search_roots if (r / rel_asset).is_file()), PROJECT_ROOT / "gui" / "public" / rel_asset)
        rel_study_img = ""
        if src_img.is_file():
            dst_img = raw_v_dir / f"{cat}{src_img.suffix.lower() or '.webp'}"
            _link_or_copy(src_img, dst_img)
            rel_study_img = dst_img.relative_to(study_dir).as_posix()
        lat = v.get("decimalLatitude")
        lon = v.get("decimalLongitude")
        has_coords = lat is not None and lon is not None and not (float(lat) == 0.0 and float(lon) == 0.0)
        db_rows.append({
            "catalogNumber": cat,
            "institutionCode": str(v.get("institutionCode") or "HERB"),
            "scientificName": str(v.get("species_raw") or v.get("species_standardized") or ""),
            "species_raw": str(v.get("species_raw") or v.get("species_standardized") or ""),
            "species_standardized": str(v.get("species_standardized") or ""),
            "determiner_tier": str(v.get("determiner_tier") or "Tier_1_Gold"),
            "identifiedBy": str(v.get("identifiedBy") or ""),
            "recordedBy": str(v.get("recordedBy") or ""),
            "recordNumber": str(v.get("recordNumber") or ""),
            "eventDate": str(v.get("eventDate") or ""),
            "countryCode": str(v.get("countryCode") or "US"),
            "stateProvince": str(v.get("stateProvince") or ""),
            "county": str(v.get("county") or ""),
            "locality": str(v.get("locality") or ""),
            "decimalLatitude": float(lat) if has_coords else None,
            "decimalLongitude": float(lon) if has_coords else None,
            "type_status": str(v.get("type_status") or ""),
            "data_source": "Sandbox_Raw_Museum_Cohort",
            "gbif_key": str(v.get("datasetKey") or ""),
            "image_path": rel_study_img,
            "is_primary_duplicate": 1,
            "duplicate_count": 1,
        })

    # Stage real clipped GeoTIFFs + real NCBI FASTA/VCF + CCDB cytology + raw multi-portal DwC JSON
    shared_env = RAW_BUNDLES_ROOT / "shared_env_eastern_na"
    tut_raw = RAW_BUNDLES_ROOT / tut["tutorial_id"]
    _stage_tree_links(shared_env, data_dir / "environmental")
    _stage_tree_links(tut_raw / "genomics", data_dir / "genomics")
    _stage_tree_links(tut_raw / "cytology", data_dir / "cytology")
    if (tut_raw / "portal_harvest_raw.json").is_file():
        _link_or_copy(tut_raw / "portal_harvest_raw.json", data_dir / "portal_harvest_raw.json")
    _export_study_occurrences_csv(tut["vouchers"], data_dir / "tables" / "study_occurrences.csv")

    # Initialize clean SQLite DB containing ONLY raw vouchers (zero pre-baked Step 02-07 outputs!)
    db_file = study_dir / "plantmatics.sqlite"
    conn = get_db_connection(db_path=db_file, init_schema=True)
    try:
        upsert_vouchers_records(conn, db_rows)
    finally:
        conn.close()

    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meta: Dict[str, Any] = {
        "study_id": study_id,
        "tutorial_id": tut["tutorial_id"],
        "is_sandbox": True,
        "name": tut["title"],
        "taxon_rank_mode": "genus",
        "target_genus": tut["target_genus"],
        "target_genera": [tut["target_genus"]],
        "target_family": None,
        "target_species": [],
        "focal_taxon": tut["target_genus"],
        "auto_recruit_neighbors": False,
        "geographic_scope": "eastern_na",
        "geographic_scope_label": "Eastern & Central North America",
        "countries": ["US"],
        "states_provinces": [],
        "tdwg_regions": [],
        "bbox": [-102.0, 24.0, -68.0, 49.0],
        "bauplan_id": tut["bauplan_id"],
        "evolutionary_mode": tut["evolutionary_mode"],
        "intake_mode": "local",
        "determiner_name": "",
        "determiner_orcid": "",
        "herbarium_header": "",
        "study_dir": str(study_dir),
        "exports_dir": str(exports_dir),
        "db_path": str(db_file),
        "voucher_count": len(db_rows),
        "has_completed_run": False,
        "updated_at": now_iso,
    }
    _atomic_write_json(study_dir / "study.json", meta)
    vault = getattr(app_state, "credential_vault", None) if app_state is not None else None
    _atomic_write_json(study_dir / "harvester_plan.json", build_study_harvester_plan(meta, vault=vault))

    hydrated = load_study_vouchers(study_dir, study_id)
    if app_state is not None:
        app_state.active_study = meta
        app_state.db_path = db_file.resolve()
        app_state.jobs.db_path = db_file.resolve()
        reset_study_scoped_app_sessions(app_state)

    staged_files = discover_study_modality_files(study_dir)
    models_list = list(vision_status.get("models") or [])
    all_core_ready = not any(str(m.get("role") or "") in REQUIRED_LM3_ROLES and not bool(m.get("ready")) for m in models_list)
    return {
        "tutorial": {**tut, "vouchers": hydrated["vouchers"]},
        "study": hydrated["study"],
        "voucher_count": hydrated["voucher_count"],
        "vouchers": hydrated["vouchers"],
        "is_sandbox": True,
        "has_completed_run": False,
        "vision_models": vision_status,
        "vision_models_ready": all_core_ready,
        "staged_modality_files": staged_files,
    }


def sync_launched_study_sessions(request: Any, target_genus: str) -> Dict[str, Any]:
    """Bind Harvester, Ecology, and Genomics studio sessions to the newly staged raw study files."""
    from plantmatics.gui_backend.routes_ecology import EcologyDemoRequest, api_ecology_sync_active_study
    from plantmatics.gui_backend.routes_genomics import GenomicsDemoRequest, api_genomics_sync_active_study
    from plantmatics.gui_backend.routes_harvester import HarvestRunRequest, api_sync_active_study_harvest

    bound: Dict[str, Any] = {}
    calls = (
        ("harvester", lambda: api_sync_active_study_harvest(request, HarvestRunRequest(target_genus=target_genus, persist_to_study=False))),
        ("ecology", lambda: api_ecology_sync_active_study(EcologyDemoRequest(target_genus=target_genus), request)),
        ("genomics", lambda: api_genomics_sync_active_study(GenomicsDemoRequest(target_genus=target_genus), request)),
    )
    for key, fn in calls:
        try:
            fn()
            bound[key] = {"synced": True}
        except Exception as exc:
            bound[key] = {"synced": False, "detail": str(exc)}
    return bound


def execute_sandbox_launch_for_request(tutorial_id: str, request: Any, *, reset: bool, require_models: bool = False) -> Dict[str, Any]:
    """FastAPI helper that launches/resets a Sandbox Tutorial study and binds modality sessions."""
    ws_root = Path(request.app.state.workspace_root)
    env_st = str(os.environ.get("PLANTMATICS_STUDIES_DIR", "")).strip()
    studies_root = Path(env_st).expanduser().resolve() if env_st else (ws_root / "studies")
    res = launch_or_reset_sandbox_study(
        tutorial_id,
        studies_root=studies_root,
        workspace_root=PROJECT_ROOT,
        reset=reset,
        require_models=require_models,
        app_state=request.app.state,
    )
    genus = str((res.get("study") or {}).get("target_genus") or "")
    res["bound_sessions"] = sync_launched_study_sessions(request, genus)
    return res
