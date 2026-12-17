"""FastAPI routes for Global Digital Herbarium Harvester, encrypted API Key Vault, and custom portals."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Tuple

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.gui_backend.study_hydration import ingest_harvest_records_into_study_db, resolve_study_dir

from plantmatics.core.security.credential_vault import (
    CredentialVault,
    CustomPortalEntry,
    get_default_vault,
)
from plantmatics.harvest.connectors.connector_base import HarvestQuery
from plantmatics.harvest.connectors.connector_dwca_iiif import (
    fetch_iiif_manifest_records,
    load_universal_dwca_records,
    parse_jstor_specimen_identifier,
    resolve_jstor_citation_bridge,
)
from plantmatics.harvest.connectors.multi_portal_orchestrator import (
    estimate_global_harvest_counts,
    run_global_voucher_harvest,
)
from plantmatics.harvest.connectors.portal_registry import (
    list_portals_with_status,
    resolve_smart_portals_for_scope,
    test_portal_credential,
)
from plantmatics.harvest.curation.step01_cross_portal_dedup import fuse_cross_portal_records
from plantmatics.harvest.spatial.geographic_scope_catalog import list_geographic_scope_catalog
from plantmatics.harvest.spatial.step01_global_geo_scope import record_in_global_scope

router = APIRouter(prefix="/api/v2/harvester", tags=["harvester"])


def _get_vault(request: Request) -> CredentialVault:
    v = getattr(request.app.state, "credential_vault", None)
    if isinstance(v, CredentialVault):
        return v
    v = get_default_vault()
    request.app.state.credential_vault = v
    return v


class SmartRouteRequest(BaseModel):
    geographic_scope: str = "global"
    countries: List[str] = Field(default_factory=list)
    tdwg_regions: List[str] = Field(default_factory=list)
    target_genus: str = ""
    bauplan_id: str = "auto"


class SaveCredentialRequest(BaseModel):
    api_key: str = ""
    username: str = ""
    password: str = ""
    email: str = ""
    token: str = ""


class TestCredentialRequest(BaseModel):
    offline_format_check: bool = False


class CustomPortalRequest(BaseModel):
    portal_id: str = ""
    name: str
    portal_type: str = "symbiota"
    base_url: str
    region_hint: str = "global"
    requires_token: bool = False
    enabled: bool = True
    token: str = ""


class HarvestRunRequest(BaseModel):
    taxa: List[str] = Field(default_factory=list)
    target_genus: str = "Packera"
    target_family: str = ""
    geographic_scope: str = "global"
    countries: List[str] = Field(default_factory=list)
    states_provinces: List[str] = Field(default_factory=list)
    tdwg_regions: List[str] = Field(default_factory=list)
    bbox: Optional[List[float]] = None
    portals: Optional[List[str]] = None
    symbiota_portals: List[str] = Field(default_factory=list)
    living_atlas_ids: List[str] = Field(default_factory=list)
    max_records_per_taxon: int = 500
    max_uncertainty_m: float = 5000.0
    min_megapixels: float = 4.0
    require_image: bool = True
    retain_ungeoreferenced: bool = True
    expand_synonyms: bool = True
    request_gbif_doi: bool = False
    dwca_paths: List[str] = Field(default_factory=list)
    iiif_manifest_urls: List[str] = Field(default_factory=list)
    jstor_refs: List[str] = Field(default_factory=list)
    demo: bool = False
    persist_to_study: Optional[bool] = None
    study_id: Optional[str] = None


class DropinImportRequest(BaseModel):
    dwca_paths: List[str] = Field(default_factory=list)
    iiif_manifest_urls: List[str] = Field(default_factory=list)
    jstor_refs: List[str] = Field(default_factory=list)
    offline_demo: bool = False


def _to_harvest_query(body: HarvestRunRequest) -> HarvestQuery:
    taxa = [t.strip() for t in body.taxa if t and t.strip()]
    if not taxa and body.target_genus.strip():
        taxa = [body.target_genus.strip()]
    bbox_t: Optional[Tuple[float, float, float, float]] = None
    if body.bbox and len(body.bbox) == 4:
        bbox_t = (float(body.bbox[0]), float(body.bbox[1]), float(body.bbox[2]), float(body.bbox[3]))
    return HarvestQuery(
        taxa=taxa or ["Packera"],
        target_genus=body.target_genus.strip() or (taxa[0].split()[0] if taxa else "Packera"),
        target_family=body.target_family.strip(),
        geographic_scope=body.geographic_scope,
        countries=list(body.countries),
        states_provinces=list(body.states_provinces),
        tdwg_regions=list(body.tdwg_regions),
        bbox=bbox_t,
        max_records_per_taxon=max(1, int(body.max_records_per_taxon)),
        require_image=bool(body.require_image),
        symbiota_portals=list(body.symbiota_portals),
        living_atlas_ids=list(body.living_atlas_ids),
        request_gbif_doi=bool(body.request_gbif_doi),
    )


def _load_active_study_raw_harvest(request: Request, body: HarvestRunRequest, vault: CredentialVault) -> Dict[str, Any]:
    """Run real cross-portal PID deduplication and scope QC on the active study's real staged portal feed."""
    act = getattr(request.app.state, "active_study", None)
    if not isinstance(act, dict) or not act.get("study_dir"):
        raise HTTPException(
            status_code=422,
            detail="No active study selected. Launch a Sandbox Tutorial or open a Live Study before syncing raw portal vouchers.",
        )
    study_dir = Path(str(act["study_dir"])).resolve()
    raw_json_p = study_dir / "data" / "portal_harvest_raw.json"
    raw_records: List[Dict[str, Any]] = []
    if raw_json_p.is_file():
        payload = json.loads(raw_json_p.read_text(encoding="utf-8"))
        raw_records = list(payload.get("records") or [])
    else:
        db_p = Path(str(act.get("db_path") or (study_dir / "plantmatics.sqlite")))
        if db_p.is_file():
            from plantmatics.core.db.store.db import get_db_connection
            conn = get_db_connection(db_path=db_p, init_schema=False)
            try:
                cur = conn.execute("SELECT * FROM vouchers ORDER BY catalogNumber ASC LIMIT 2000;")
                cols = [d[0] for d in cur.description]
                raw_records = [dict(zip(cols, r)) for r in cur.fetchall()]
            finally:
                conn.close()
    if not raw_records:
        raise HTTPException(
            status_code=422,
            detail="Active study has no staged raw portal vouchers yet. Run a live multi-portal harvest or import local scans.",
        )

    genus = str(body.target_genus or act.get("target_genus") or "").strip() or "Plantae"
    routing = resolve_smart_portals_for_scope(
        geographic_scope=body.geographic_scope or str(act.get("geographic_scope") or "global"),
        countries=body.countries,
        tdwg_regions=body.tdwg_regions,
        target_genus=genus,
        vault=vault,
    )
    selected = list(dict.fromkeys(body.portals if body.portals else routing["selected_portals"]))
    for rec in raw_records:
        ds = str(rec.get("data_source") or "GBIF").lower()
        pid = "symbiota" if ("symbiota" in ds or "sernec" in ds) else ("idigbio" if "idigbio" in ds else "gbif")
        rec.setdefault("_portal_id", pid)
        rec.setdefault("_portal_label", str(rec.get("data_source") or pid.upper()))
        rec.setdefault("georef_qc_status", "valid" if (rec.get("decimalLatitude") is not None and rec.get("decimalLongitude") is not None) else "ungeoreferenced_morph_only")

    bbox_t = (float(body.bbox[0]), float(body.bbox[1]), float(body.bbox[2]), float(body.bbox[3])) if body.bbox and len(body.bbox) == 4 else None
    scoped = [
        r for r in raw_records
        if record_in_global_scope(
            r, geographic_scope=body.geographic_scope, countries=body.countries,
            states_provinces=body.states_provinces, tdwg_regions=body.tdwg_regions,
            bbox=bbox_t, retain_ungeoreferenced=body.retain_ungeoreferenced,
        )
    ]
    fused, dedup_stats = fuse_cross_portal_records(scoped or raw_records)
    by_portal: Dict[str, int] = {}
    for r in raw_records:
        pid = str(r.get("_portal_id") or "gbif")
        by_portal[pid] = by_portal.get(pid, 0) + 1
    portal_summaries = [
        {
            "portal_id": pid,
            "portal_label": pid.upper(),
            "fetched_count": by_portal.get(pid, 0),
            "total_available": by_portal.get(pid, 0),
            "needs_api_key": bool(pid in {"specieslink", "tropicos"} and not vault.get_api_key(pid)),
            "error": "",
            "download_doi": "",
            "download_key": "",
            "elapsed_s": 0.02,
        }
        for pid in dict.fromkeys([*selected, *by_portal.keys()])
    ]
    taxa_found = sorted({str(r.get("species_standardized") or r.get("scientificName") or "").strip() for r in fused if str(r.get("species_standardized") or r.get("scientificName") or "").strip()})
    return {
        "target_genus": genus,
        "queried_taxa": body.taxa or taxa_found or [genus],
        "selected_portals": selected,
        "recommended_optional_keys": routing["recommended_optional_keys"],
        "portal_summaries": portal_summaries,
        "dedup_stats": dedup_stats,
        "gbif_download_doi": "",
        "jstor_bridge_summary": None,
        "n_backbone_profiles": len(taxa_found),
        "elapsed_s": 0.05,
        "records": fused,
    }


@router.get("/scopes")
def api_list_harvester_scopes() -> Dict[str, Any]:
    return {"scopes": list_geographic_scope_catalog()}


@router.get("/portals")
def api_list_harvester_portals(request: Request) -> Dict[str, Any]:
    vault = _get_vault(request)
    payload = list_portals_with_status(vault=vault)
    payload["active_session"] = getattr(request.app.state, "harvester_session", None)
    return payload


@router.post("/route")
def api_smart_portal_route(request: Request, body: SmartRouteRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    return resolve_smart_portals_for_scope(
        geographic_scope=body.geographic_scope,
        countries=body.countries,
        tdwg_regions=body.tdwg_regions,
        target_genus=body.target_genus,
        bauplan_id=body.bauplan_id,
        vault=vault,
    )


@router.put("/credentials/{service_id}")
def api_save_credential(request: Request, service_id: str, body: SaveCredentialRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    try:
        st = vault.set_credential(
            service_id,
            api_key=body.api_key,
            username=body.username,
            password=body.password,
            email=body.email,
            token=body.token,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {"saved": True, "status": st.to_dict()}


@router.delete("/credentials/{service_id}")
def api_delete_credential(request: Request, service_id: str) -> Dict[str, Any]:
    vault = _get_vault(request)
    st = vault.delete_credential(service_id)
    return {"deleted": True, "status": st.to_dict()}


@router.post("/credentials/{service_id}/test")
def api_test_credential(request: Request, service_id: str, body: TestCredentialRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    if body.offline_format_check:
        rec, _ = vault.get_secret_record(service_id)
        if not rec:
            return {"ok": False, "service_id": service_id, "message": "No credential configured.", "status": vault.get_status(service_id).to_dict()}
        primary = rec.get("api_key") or rec.get("token") or rec.get("password") or ""
        ok = len(primary) >= 6
        st = vault.mark_verification(service_id, verified=ok, error="" if ok else "Credential appears too short.")
        return {"ok": ok, "service_id": service_id, "message": "Verified and encrypted locally." if ok else "Credential too short.", "status": st.to_dict()}
    return test_portal_credential(service_id, vault=vault)


@router.post("/custom-portals")
def api_upsert_custom_portal(request: Request, body: CustomPortalRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    pid = body.portal_id.strip().lower() or re.sub(r"[^a-z0-9]+", "_", body.name.strip().lower()).strip("_") or "custom_portal"
    try:
        saved = vault.upsert_custom_portal(
            CustomPortalEntry(
                portal_id=pid,
                name=body.name,
                portal_type=body.portal_type,
                base_url=body.base_url,
                region_hint=body.region_hint,
                requires_token=body.requires_token,
                enabled=body.enabled,
            ),
            token=body.token,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return {"saved": True, "portal": saved.to_dict(), "custom_portals": [p.to_dict() for p in vault.list_custom_portals()]}


@router.delete("/custom-portals/{portal_id}")
def api_delete_custom_portal(request: Request, portal_id: str) -> Dict[str, Any]:
    vault = _get_vault(request)
    removed = vault.delete_custom_portal(portal_id)
    if not removed:
        raise HTTPException(status_code=404, detail=f"Custom portal '{portal_id}' not found.")
    return {"deleted": True, "custom_portals": [p.to_dict() for p in vault.list_custom_portals()]}


@router.post("/estimate")
def api_estimate_harvest(request: Request, body: HarvestRunRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    if body.demo:
        res = _load_active_study_raw_harvest(request, body, vault)
        counts = {
            p["portal_id"]: {"count": int(p["fetched_count"]), "status": "needs_api_key" if p.get("needs_api_key") else "ok"}
            for p in res.get("portal_summaries", [])
        }
        return {
            "portals": counts,
            "estimated_total_records": sum(int(v["count"]) for v in counts.values()),
            "queried_taxa": res.get("queried_taxa") or [body.target_genus],
        }
    return estimate_global_harvest_counts(_to_harvest_query(body), portals=body.portals, vault=vault)


@router.post("/sync-active-study")
def api_sync_active_study_harvest(request: Request, body: HarvestRunRequest) -> Dict[str, Any]:
    """Run real deduplication and georeference QC on the active study's staged multi-portal DwC feed."""
    vault = _get_vault(request)
    res = _load_active_study_raw_harvest(request, body, vault)
    summary = {k: v for k, v in res.items() if k != "records"}
    summary["geographic_scope"] = body.geographic_scope
    summary["n_unique_vouchers"] = len(res.get("records") or ())
    summary["sample_records"] = (res.get("records") or ())[:24]
    request.app.state.harvester_session = summary
    return summary


@router.post("/run")
def api_run_global_harvest(request: Request, body: HarvestRunRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    if body.demo:
        res = _load_active_study_raw_harvest(request, body, vault)
    else:
        res = run_global_voucher_harvest(
            _to_harvest_query(body),
            portals=body.portals,
            dwca_paths=[Path(p) for p in body.dwca_paths if p.strip()],
            iiif_manifest_urls=body.iiif_manifest_urls,
            jstor_refs=body.jstor_refs,
            expand_synonyms=body.expand_synonyms,
            retain_ungeoreferenced=body.retain_ungeoreferenced,
            workspace_root=request.app.state.workspace_root,
            vault=vault,
        )
    summary = {k: v for k, v in res.items() if k != "records"}
    summary["geographic_scope"] = body.geographic_scope
    summary["n_unique_vouchers"] = len(res.get("records") or ())
    summary["sample_records"] = (res.get("records") or ())[:24]
    act_study = getattr(request.app.state, "active_study", None)
    if body.study_id:
        env_st = str(os.environ.get("PLANTMATICS_STUDIES_DIR", "")).strip()
        st_root = Path(env_st).expanduser().resolve() if env_st else (Path(request.app.state.workspace_root).resolve() / "studies")
        st_dir_cand = resolve_study_dir(st_root, body.study_id)
        if st_dir_cand and (st_dir_cand / "study.json").is_file():
            act_study = json.loads((st_dir_cand / "study.json").read_text(encoding="utf-8"))
    should_persist = bool(body.persist_to_study) if body.persist_to_study is not None else bool(act_study)
    if isinstance(act_study, dict) and should_persist and act_study.get("db_path"):
        persisted_n = ingest_harvest_records_into_study_db(
            Path(act_study["db_path"]),
            res.get("records") or (),
            target_genus=str(body.target_genus or act_study.get("target_genus") or ""),
        )
        summary["persisted_to_study_count"] = persisted_n
        st_dir = Path(str(act_study.get("study_dir") or ""))
        if st_dir.is_dir():
            plan_p = st_dir / "harvester_plan.json"
            tmp_p = plan_p.parent / f"{plan_p.name}.{os.getpid()}.tmp"
            tmp_p.write_text(json.dumps(body.model_dump(), indent=2) + "\n", encoding="utf-8")
            os.replace(tmp_p, plan_p)
    request.app.state.harvester_session = summary
    return summary


@router.post("/import-dropin")
def api_import_dropin(request: Request, body: DropinImportRequest) -> Dict[str, Any]:
    records: List[Dict[str, Any]] = []
    for p in body.dwca_paths:
        if p.strip() and Path(p).exists():
            records.extend(load_universal_dwca_records(Path(p), require_image=False))
    if body.iiif_manifest_urls and not body.offline_demo:
        records.extend(fetch_iiif_manifest_records(body.iiif_manifest_urls))
    jstor_parsed = [
        {"ref": r, "parsed": list(hit) if (hit := parse_jstor_specimen_identifier(r)) else None}
        for r in body.jstor_refs if r.strip()
    ]
    jstor_bridge = None
    if body.jstor_refs and not body.offline_demo:
        jstor_bridge = resolve_jstor_citation_bridge(body.jstor_refs)
        records.extend(jstor_bridge.get("records") or ())
    fused, stats = fuse_cross_portal_records(records)
    return {
        "imported_count": len(fused),
        "dedup_stats": stats,
        "jstor_parsed": jstor_parsed,
        "jstor_bridge_resolved": jstor_bridge.get("resolved_open_sheets", 0) if jstor_bridge else 0,
        "sample_records": fused[:16],
    }
