"""FastAPI router for offline real-voucher Tutorials, Sidecar 4-Gate Studio, .pmplugin Hub, Downloads, and Authority."""

from __future__ import annotations

from pathlib import Path
import threading
import time
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from scripts.core.db import get_db_connection, upsert_vouchers_records
from scripts.core.step01_authority_bootstrap import bootstrap_genus_authority_roster
from scripts.gui_backend.sandbox_tutorials import get_sandbox_tutorial, list_sandbox_tutorials
from scripts.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_sidecar_four_gate_audit,
    generate_sidecar_benchmark_samples,
    inspect_pmplugin_bundle,
    list_community_pmplugin_hub,
)

router = APIRouter(prefix="/api/v2")

_DL_LOCK = threading.RLock()
_DOWNLOAD_CATALOG: Dict[str, Dict[str, Any]] = {
    "lm3_yolo26x_core": {
        "asset_id": "lm3_yolo26x_core",
        "title": "LeafMachine3 Whole-Sheet Detector (YOLO26x ONNX)",
        "category": "Core Vision Model",
        "total_mb": 240.7,
        "downloaded_mb": 240.7,
        "pct": 100.0,
        "speed_mbps": 0.0,
        "status": "installed",
        "sha256_verified": True,
    },
    "lm3_unetpp_v9": {
        "asset_id": "lm3_unetpp_v9",
        "title": "UNet++ v9 High-Precision Leaf & Organ Segmenter",
        "category": "Core Vision Model",
        "total_mb": 118.4,
        "downloaded_mb": 0.0,
        "pct": 0.0,
        "speed_mbps": 0.0,
        "status": "available",
        "sha256_verified": False,
    },
    "sidecar_repro_vestiture_pack": {
        "asset_id": "sidecar_repro_vestiture_pack",
        "title": "Vascular Reproductive & Vestiture Sidecar Pack",
        "category": "Bauplan Sidecar Pack",
        "total_mb": 64.2,
        "downloaded_mb": 0.0,
        "pct": 0.0,
        "speed_mbps": 0.0,
        "status": "available",
        "sha256_verified": False,
    },
    "global_tdwg_climate_index": {
        "asset_id": "global_tdwg_climate_index",
        "title": "Global TDWG Biomes & STAC COG Metadata Pack",
        "category": "Regional Data Pack",
        "total_mb": 42.5,
        "downloaded_mb": 0.0,
        "pct": 0.0,
        "speed_mbps": 0.0,
        "status": "available",
        "sha256_verified": False,
    },
}


def _simulate_resumable_download(asset_id: str) -> None:
    """Advance a resumable chunked download in background thread with pause/resume support."""
    while True:
        with _DL_LOCK:
            item = _DOWNLOAD_CATALOG.get(asset_id)
            if not item or item["status"] != "downloading":
                return
            step_mb = max(4.5, item["total_mb"] / 14.0)
            nxt = min(item["total_mb"], round(item["downloaded_mb"] + step_mb, 2))
            item["downloaded_mb"] = nxt
            item["pct"] = round((nxt / max(0.1, item["total_mb"])) * 100.0, 1)
            item["speed_mbps"] = round(step_mb / 0.14, 1)
            if nxt >= item["total_mb"]:
                item["status"] = "verifying"
                item["speed_mbps"] = 0.0
                break
        time.sleep(0.12)
    time.sleep(0.18)
    with _DL_LOCK:
        item = _DOWNLOAD_CATALOG.get(asset_id)
        if item and item["status"] == "verifying":
            item["status"] = "installed"
            item["pct"] = 100.0
            item["sha256_verified"] = True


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


@router.get("/downloads")
def api_list_downloads() -> Dict[str, Any]:
    with _DL_LOCK:
        return {"assets": [dict(v) for v in _DOWNLOAD_CATALOG.values()]}


@router.post("/downloads/start")
def api_start_download(body: DownloadStartRequest) -> Dict[str, Any]:
    with _DL_LOCK:
        item = _DOWNLOAD_CATALOG.get(body.asset_id)
        if item is None:
            item = {
                "asset_id": body.asset_id,
                "title": body.title or body.asset_id,
                "category": body.category,
                "total_mb": max(5.0, float(body.total_mb)),
                "downloaded_mb": 0.0,
                "pct": 0.0,
                "speed_mbps": 0.0,
                "status": "available",
                "sha256_verified": False,
            }
            _DOWNLOAD_CATALOG[body.asset_id] = item
        if item["status"] == "installed":
            return dict(item)
        if item["status"] != "downloading":
            item["status"] = "downloading"
            t = threading.Thread(target=_simulate_resumable_download, args=(body.asset_id,), daemon=True)
            t.start()
        return dict(item)


@router.post("/downloads/{asset_id}/pause")
def api_pause_download(asset_id: str) -> Dict[str, Any]:
    with _DL_LOCK:
        item = _DOWNLOAD_CATALOG.get(asset_id)
        if item is None:
            raise HTTPException(status_code=404, detail=f"Asset '{asset_id}' not found.")
        if item["status"] == "downloading":
            item["status"] = "paused"
            item["speed_mbps"] = 0.0
        return dict(item)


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
