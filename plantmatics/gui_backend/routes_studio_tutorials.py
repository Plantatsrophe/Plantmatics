"""FastAPI router for offline real-voucher Tutorials, Sidecar 4-Gate Studio, .pmplugin Hub, Install Wizard, and Authority."""

from __future__ import annotations

from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Optional, Tuple

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.harvest.authority.step01_authority_bootstrap import (
    _http_get_json,
    bootstrap_genus_authority_roster,
)
from plantmatics.gui_backend.install_manager import (
    get_install_status,
    get_regional_packs,
    mark_setup_completed,
    pause_single_download,
    set_asset_enabled,
    start_install_batch,
    start_single_download,
)
from plantmatics.packaging_tools.resumable_downloader import AirGappedNetworkError
from plantmatics.gui_backend.sandbox_study_launcher import (
    VisionModelsRequiredError,
    execute_sandbox_launch_for_request,
)
from plantmatics.gui_backend.sandbox_tutorials import get_sandbox_tutorial, get_workspace_screen_tours, list_sandbox_tutorials
from plantmatics.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_real_study_organ_crops,
    evaluate_sidecar_four_gate_audit,
    inspect_pmplugin_bundle,
    list_community_pmplugin_hub,
)

router = APIRouter(prefix="/api/v2")


class SidecarAuditRequest(BaseModel):
    trait_name: str = "Organ Boundary Metric"
    bauplan_id: str = "herb_rosette_cauline"
    organ_target: str = "capitulum_involucre"
    preset: Optional[str] = None
    samples: Optional[List[Dict[str, Any]]] = None


class PmpluginBuildRequest(BaseModel):
    output_plugin_path: str
    plugin_id: str
    display_name: str
    bauplan_id: str
    organ_target: str
    author_name: str
    author_orcid: Optional[str] = None
    audit_scorecard: Dict[str, Any]
    onnx_weights_path: Optional[str] = None


class PmpluginInspectRequest(BaseModel):
    bundle_path: str


class AuthorityBootstrapRequest(BaseModel):
    target_genus: str
    target_family: Optional[str] = None
    active_investigator: str = ""
    active_investigator_orcid: Optional[str] = None
    determiner_counts: Dict[str, int] = Field(default_factory=dict)
    ipni_authors: List[str] = Field(default_factory=list)
    offline: bool = False
    use_db_corpus: bool = True


class DownloadStartRequest(BaseModel):
    asset_id: str
    title: Optional[str] = None
    category: str = "Community .pmplugin Pack"
    total_mb: float = 48.0


class InstallBatchRequest(BaseModel):
    profile: str = "full"
    asset_ids: Optional[List[str]] = None
    include_gpu_runtime: Optional[bool] = None


class AssetToggleRequest(BaseModel):
    asset_id: str
    enabled: bool


@router.get("/install/status")
def api_install_status() -> Dict[str, Any]:
    return get_install_status()


@router.get("/install/regional-packs")
def api_install_regional_packs() -> Dict[str, Any]:
    return {"regional_data_packs": get_regional_packs()}


@router.post("/install/start-batch")
def api_install_start_batch(body: InstallBatchRequest) -> Dict[str, Any]:
    try:
        return start_install_batch(profile=body.profile, asset_ids=body.asset_ids, include_gpu_runtime=body.include_gpu_runtime)
    except AirGappedNetworkError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc


@router.post("/install/complete")
def api_install_complete() -> Dict[str, Any]:
    return mark_setup_completed(True)


@router.post("/install/toggle")
def api_install_toggle_asset(body: AssetToggleRequest) -> Dict[str, Any]:
    try:
        return set_asset_enabled(body.asset_id, body.enabled)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.get("/downloads")
def api_list_downloads() -> Dict[str, Any]:
    return {"assets": get_install_status()["assets"]}


@router.post("/downloads/start")
def api_start_download(body: DownloadStartRequest) -> Dict[str, Any]:
    try:
        return start_single_download(
            body.asset_id,
            title=body.title,
            category=body.category,
            total_mb=body.total_mb,
        )
    except AirGappedNetworkError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc


@router.post("/downloads/{asset_id}/pause")
def api_pause_download(asset_id: str) -> Dict[str, Any]:
    try:
        return pause_single_download(asset_id)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.get("/tutorials")
def api_list_tutorials() -> Dict[str, Any]:
    return {"tutorials": list_sandbox_tutorials()}

@router.get("/tutorials/screen-tours")
def api_screen_tours() -> Dict[str, Any]:
    return {"screen_tours": get_workspace_screen_tours()}

@router.get("/tutorials/{tutorial_id}")
def api_get_tutorial(tutorial_id: str) -> Dict[str, Any]:
    try:
        return get_sandbox_tutorial(tutorial_id)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


def _run_sandbox_endpoint(tutorial_id: str, request: Request, *, reset: bool) -> Dict[str, Any]:
    try:
        return execute_sandbox_launch_for_request(tutorial_id, request, reset=reset)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except VisionModelsRequiredError as exc:
        raise HTTPException(status_code=428, detail={"error_code": "PM-VISION-MODELS-REQUIRED", "message": str(exc), "missing_models": exc.missing_models}) from exc


@router.post("/tutorials/{tutorial_id}/launch")
def api_launch_tutorial(tutorial_id: str, request: Request) -> Dict[str, Any]:
    return _run_sandbox_endpoint(tutorial_id, request, reset=False)


@router.post("/tutorials/{tutorial_id}/reset")
def api_reset_tutorial(tutorial_id: str, request: Request) -> Dict[str, Any]:
    return _run_sandbox_endpoint(tutorial_id, request, reset=True)


@router.post("/tutorials/{tutorial_id}/seed-db")
def api_seed_tutorial_db(tutorial_id: str, request: Request) -> Dict[str, Any]:
    try:
        tut = get_sandbox_tutorial(tutorial_id)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    db_p = Path(request.app.state.db_path)
    conn = get_db_connection(db_p)
    try:
        rows = [
            {
                "catalogNumber": v["catalogNumber"], "institutionCode": v["institutionCode"],
                "scientificName": v["species_standardized"], "species_raw": v["species_standardized"],
                "species_standardized": v["species_standardized"], "determiner_tier": v["determiner_tier"],
                "recordedBy": v["recordedBy"], "recordNumber": v["recordNumber"], "eventDate": v["eventDate"],
                "countryCode": v["countryCode"], "stateProvince": v["stateProvince"], "county": v["county"],
                "locality": v["locality"], "decimalLatitude": v["decimalLatitude"], "decimalLongitude": v["decimalLongitude"],
                "is_primary_duplicate": 1, "duplicate_count": 1,
            }
            for v in tut["vouchers"]
        ]
        upsert_vouchers_records(conn, rows)
    finally:
        conn.close()
    return {"tutorial_id": tutorial_id, "seeded_vouchers": len(rows), "db_path": str(db_p)}


@router.get("/plugins/hub")
def api_list_plugin_hub() -> Dict[str, Any]:
    return {"plugins": list_community_pmplugin_hub()}


@router.post("/sidecar/audit")
def api_sidecar_audit(body: SidecarAuditRequest, request: Request) -> Dict[str, Any]:
    try:
        act = getattr(request.app.state, "active_study", None)
        permute = str(body.preset or "").strip().lower() in {"permuted_null", "negative_control", "noisy_synthetic"}
        samples = body.samples or evaluate_real_study_organ_crops(
            study_dir=act.get("study_dir") if isinstance(act, dict) else None,
            db_path=Path(request.app.state.db_path),
            organ_target=body.organ_target,
            permute_labels=permute,
        )
        res = evaluate_sidecar_four_gate_audit(samples, trait_name=body.trait_name, bauplan_id=body.bauplan_id, organ_target=body.organ_target)
        res["negative_control_permuted"] = bool(not body.samples and permute)
        return res
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/plugins/build")
def api_build_pmplugin(body: PmpluginBuildRequest) -> Dict[str, Any]:
    try:
        return build_pmplugin_bundle(
            body.output_plugin_path, plugin_id=body.plugin_id, display_name=body.display_name,
            bauplan_id=body.bauplan_id, organ_target=body.organ_target, author_name=body.author_name,
            author_orcid=body.author_orcid, audit_scorecard=body.audit_scorecard, onnx_weights_path=body.onnx_weights_path,
        )
    except (ValueError, KeyError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/plugins/inspect")
def api_inspect_pmplugin(body: PmpluginInspectRequest) -> Dict[str, Any]:
    try:
        return inspect_pmplugin_bundle(body.bundle_path)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


def _load_db_authority_corpus(db_path: Path, target_genus: str) -> Tuple[List[Dict[str, Any]], List[str]]:
    """Read real `vouchers` determinations and local backbone authorship rows for `target_genus`."""
    genus = str(target_genus or "").strip()
    if not genus or not db_path.is_file():
        return [], []
    uri = f"file:{db_path.resolve()}?mode=ro"
    conn = sqlite3.connect(uri, uri=True, timeout=5.0)
    conn.row_factory = sqlite3.Row
    try:
        tables = {
            r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
        }
        v_rows: List[Dict[str, Any]] = []
        if "vouchers" in tables:
            v_cols = {r[1] for r in conn.execute("PRAGMA table_info(vouchers)").fetchall()}
            opt_cols = [c for c in ("exsiccatae_key", "duplicate_count", "exsiccatae_taxonomic_conflict") if c in v_cols]
            sel_cols = ", ".join(["identifiedBy", "institutionCode", "type_status", "species_standardized", "scientificName", *opt_cols])
            like_pat = f"{genus}%"
            cur = conn.execute(
                f"SELECT {sel_cols} FROM vouchers "
                "WHERE (species_standardized LIKE ? OR scientificName LIKE ?) "
                "  AND identifiedBy IS NOT NULL AND TRIM(identifiedBy) != ''",
                (like_pat, like_pat),
            )
            v_rows = [dict(r) for r in cur.fetchall()]
        proto_authors: List[str] = []
        if "taxon_backbone_profiles" in tables:
            cur_bp = conn.execute(
                "SELECT accepted_authorship FROM taxon_backbone_profiles "
                "WHERE LOWER(TRIM(COALESCE(target_genus, ''))) = LOWER(?) "
                "  AND accepted_authorship IS NOT NULL AND TRIM(accepted_authorship) != ''",
                (genus,),
            )
            proto_authors = [str(r[0]).strip() for r in cur_bp.fetchall() if str(r[0] or "").strip()]
        return v_rows, proto_authors
    finally:
        conn.close()


@router.post("/authority/bootstrap")
def api_authority_bootstrap(body: AuthorityBootstrapRequest, request: Request) -> Dict[str, Any]:
    db_p = Path(request.app.state.db_path)
    db_rows, db_proto_authors = (
        _load_db_authority_corpus(db_p, body.target_genus) if body.use_db_corpus else ([], [])
    )

    corpus_rows: List[Dict[str, Any]] = list(db_rows)
    if not corpus_rows and body.determiner_counts:
        for name, cnt in body.determiner_counts.items():
            n_rep = max(1, min(int(cnt), 40))
            for idx in range(n_rep):
                corpus_rows.append({
                    "identifiedBy": name,
                    "institutionCode": "NCU" if idx % 2 == 0 else "NY",
                    "type_status": "",
                })

    manual_ipni = [str(a).strip() for a in body.ipni_authors if str(a).strip()]

    def _offline_http(url: str) -> Any:
        return {"results": [{"authors": a} for a in manual_ipni for _ in range(2)]} if "ipni.org" in url else []

    def _live_with_manual_ipni(url: str) -> Any:
        live = _http_get_json(url)
        if "ipni.org" in url:
            base = list(live.get("results") or []) if isinstance(live, dict) else []
            base.extend({"authors": a} for a in manual_ipni for _ in range(2))
            return {"results": base}
        return live

    http_fn = _offline_http if body.offline else (_live_with_manual_ipni if manual_ipni else None)
    roster = bootstrap_genus_authority_roster(
        body.target_genus, corpus_records=corpus_rows, local_protologue_authors=db_proto_authors,
        active_user_name=body.active_investigator or None, active_user_orcid=body.active_investigator_orcid, http_get_fn=http_fn,
    )
    roster["source_info"] = {
        "db_vouchers_loaded": len(db_rows), "db_backbone_authors": len(db_proto_authors),
        "offline": bool(body.offline), "used_fallback_counts": bool(not db_rows and body.determiner_counts),
    }
    return roster
