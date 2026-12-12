"""FastAPI router for offline real-voucher Tutorials, Sidecar 4-Gate Studio, .pmplugin Hub, Install Wizard, and Authority."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.harvest.authority.step01_authority_bootstrap import bootstrap_genus_authority_roster
from plantmatics.gui_backend.install_manager import (
    get_install_status,
    get_regional_packs,
    mark_setup_completed,
    pause_single_download,
    start_install_batch,
    start_single_download,
)
from plantmatics.packaging_tools.resumable_downloader import AirGappedNetworkError
from plantmatics.gui_backend.sandbox_tutorials import get_sandbox_tutorial, list_sandbox_tutorials
from plantmatics.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_sidecar_four_gate_audit,
    generate_sidecar_benchmark_samples,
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
    offline: bool = True


class DownloadStartRequest(BaseModel):
    asset_id: str
    title: Optional[str] = None
    category: str = "Community .pmplugin Pack"
    total_mb: float = 48.0


class InstallBatchRequest(BaseModel):
    profile: str = "full"
    asset_ids: Optional[List[str]] = None


@router.get("/install/status")
def api_install_status() -> Dict[str, Any]:
    return get_install_status()


@router.get("/install/regional-packs")
def api_install_regional_packs() -> Dict[str, Any]:
    return {"regional_data_packs": get_regional_packs()}


@router.post("/install/start-batch")
def api_install_start_batch(body: InstallBatchRequest) -> Dict[str, Any]:
    try:
        return start_install_batch(profile=body.profile, asset_ids=body.asset_ids)
    except AirGappedNetworkError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc


@router.post("/install/complete")
def api_install_complete() -> Dict[str, Any]:
    return mark_setup_completed(True)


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


@router.get("/tutorials/{tutorial_id}")
def api_get_tutorial(tutorial_id: str) -> Dict[str, Any]:
    try:
        return get_sandbox_tutorial(tutorial_id)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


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
                "catalogNumber": v["catalogNumber"],
                "institutionCode": v["institutionCode"],
                "scientificName": v["species_standardized"],
                "species_raw": v["species_standardized"],
                "species_standardized": v["species_standardized"],
                "determiner_tier": v["determiner_tier"],
                "recordedBy": v["recordedBy"],
                "recordNumber": v["recordNumber"],
                "eventDate": v["eventDate"],
                "countryCode": v["countryCode"],
                "stateProvince": v["stateProvince"],
                "county": v["county"],
                "locality": v["locality"],
                "decimalLatitude": v["decimalLatitude"],
                "decimalLongitude": v["decimalLongitude"],
                "is_primary_duplicate": 1,
                "duplicate_count": 1,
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
def api_sidecar_audit(body: SidecarAuditRequest) -> Dict[str, Any]:
    try:
        if body.samples:
            samples = body.samples
        elif body.preset == "noisy_synthetic":
            samples = generate_sidecar_benchmark_samples(noisy=True)
        else:
            samples = generate_sidecar_benchmark_samples(noisy=False)
        return evaluate_sidecar_four_gate_audit(
            samples,
            trait_name=body.trait_name,
            bauplan_id=body.bauplan_id,
            organ_target=body.organ_target,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/plugins/build")
def api_build_pmplugin(body: PmpluginBuildRequest) -> Dict[str, Any]:
    try:
        return build_pmplugin_bundle(
            body.output_plugin_path,
            plugin_id=body.plugin_id,
            display_name=body.display_name,
            bauplan_id=body.bauplan_id,
            organ_target=body.organ_target,
            author_name=body.author_name,
            author_orcid=body.author_orcid,
            audit_scorecard=body.audit_scorecard,
            onnx_weights_path=body.onnx_weights_path,
        )
    except (ValueError, KeyError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/plugins/inspect")
def api_inspect_pmplugin(body: PmpluginInspectRequest) -> Dict[str, Any]:
    try:
        return inspect_pmplugin_bundle(body.bundle_path)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/authority/bootstrap")
def api_authority_bootstrap(body: AuthorityBootstrapRequest) -> Dict[str, Any]:
    corpus_rows: List[Dict[str, Any]] = []
    for name, cnt in body.determiner_counts.items():
        n_rep = max(1, min(int(cnt), 40))
        for idx in range(n_rep):
            corpus_rows.append({
                "identifiedBy": name,
                "institutionCode": "NCU" if idx % 2 == 0 else "NY",
                "type_status": "isotype" if (idx < 2 and n_rep >= 10) else "",
            })

    def _offline_http(url: str) -> Any:
        if "ipni.org" in url:
            return {"results": [{"authors": a} for a in body.ipni_authors for _ in range(2)]}
        return []

    return bootstrap_genus_authority_roster(
        body.target_genus,
        corpus_records=corpus_rows,
        active_user_name=body.active_investigator or None,
        active_user_orcid=body.active_investigator_orcid,
        http_get_fn=_offline_http if body.offline else None,
    )
