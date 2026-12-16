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


def _build_demo_global_harvest(body: HarvestRunRequest, vault: CredentialVault) -> Dict[str, Any]:
    """Deterministic offline multi-portal preview harvest for instant GUI exploration & E2E."""
    genus = body.target_genus.strip() or (body.taxa[0].split()[0] if body.taxa else "Eucalyptus")
    routing = resolve_smart_portals_for_scope(
        geographic_scope=body.geographic_scope,
        countries=body.countries,
        tdwg_regions=body.tdwg_regions,
        target_genus=genus,
        vault=vault,
    )
    selected = list(dict.fromkeys(body.portals if body.portals else routing["selected_portals"]))
    explicit_sp = [t.strip() for t in body.taxa if t and len(t.strip().split()) >= 2]
    sp1 = explicit_sp[0] if explicit_sp else (f"{genus} globulus" if genus.lower() == "eucalyptus" else f"{genus} dubia")
    sp2 = explicit_sp[1] if len(explicit_sp) > 1 else (explicit_sp[0] if explicit_sp else (f"{genus} regnans" if genus.lower() == "eucalyptus" else f"{genus} aurea"))

    raw_demo: List[Dict[str, Any]] = [
        {
            "catalogNumber": "MEL245102", "institutionCode": "MEL", "scientificName": sp1,
            "persistent_specimen_pid": "https://id.biodiversity.org.au/specimen/mel245102",
            "countryCode": "AU", "stateProvince": "Tasmania", "decimalLatitude": -42.882, "decimalLongitude": 147.327,
            "recordedBy": "R. Brown", "recordNumber": "412", "year": 1804, "typeStatus": "ISOTYPE",
            "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "GBIF", "_portal_id": "gbif", "_portal_label": "GBIF",
            "media": [{"type": "StillImage", "identifier": "https://images.ala.org.au/image/proxyImage/mel245102"}],
            "image_preview": "/tutorial_assets/packera_01_NCU00377925.webp",
        },
        {
            # Overlapping mirror of the exact same MEL sheet returned by AVH / ALA
            "catalogNumber": "MEL245102", "institutionCode": "MEL", "scientificName": sp1,
            "persistent_specimen_pid": "https://id.biodiversity.org.au/specimen/mel245102",
            "countryCode": "AU", "stateProvince": "Tasmania", "locality": "Mount Wellington slopes, 420 m",
            "decimalLatitude": -42.882, "decimalLongitude": 147.327, "recordedBy": "R. Brown", "recordNumber": "412",
            "year": 1804, "typeStatus": "ISOTYPE", "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "AVH / ALA", "_portal_id": "avh_ala", "_portal_label": "AVH / ALA",
            "media": [{"type": "StillImage", "identifier": "https://iiif.rbg.vic.gov.au/mel245102/full/max/0/default.jpg"}],
            "image_preview": "/tutorial_assets/packera_01_NCU00377925.webp",
        },
        {
            "catalogNumber": "K000841299", "institutionCode": "K", "scientificName": sp1,
            "persistent_specimen_pid": "https://specimens.kew.org/herbarium/K000841299",
            "countryCode": "AU", "stateProvince": "Victoria", "decimalLatitude": -37.542, "decimalLongitude": 145.712,
            "recordedBy": "J. D. Hooker", "recordNumber": "889", "year": 1841, "typeStatus": "",
            "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "DiSSCo", "_portal_id": "dissco", "_portal_label": "DiSSCo",
            "media": [{"type": "StillImage", "identifier": "https://iiif.kew.org/K000841299/full/max/0/default.jpg"}],
            "image_preview": "/tutorial_assets/quercus_01_CCUH0007128.webp",
        },
        {
            "catalogNumber": "L.2881044", "institutionCode": "L", "scientificName": sp2,
            "persistent_specimen_pid": "https://data.biodiversitydata.nl/naturalis/specimen/L.2881044",
            "countryCode": "ID", "stateProvince": "Java", "decimalLatitude": None, "decimalLongitude": None,
            "recordedBy": "C. L. Blume", "recordNumber": "1203", "year": 1825, "typeStatus": "HOLOTYPE",
            "tdwg_range_status": "ungeoreferenced_morph_only", "georef_qc_status": "ungeoreferenced_morph_only",
            "data_source": "Naturalis (L/WAG/U)", "_portal_id": "naturalis", "_portal_label": "Naturalis (L/WAG/U)",
            "media": [{"type": "StillImage", "identifier": "https://medialib.naturalis.nl/file/id/L.2881044/format/large"}],
            "image_preview": "/tutorial_assets/asplenium_01_CSUNIV0000620.webp",
        },
        {
            "catalogNumber": "CANB0041288", "institutionCode": "CANB", "scientificName": sp2,
            "persistent_specimen_pid": "https://id.biodiversity.org.au/specimen/canb0041288",
            "countryCode": "AU", "stateProvince": "New South Wales", "decimalLatitude": -35.281, "decimalLongitude": 149.128,
            "recordedBy": "M. Crisp", "recordNumber": "7821", "year": 1998, "typeStatus": "",
            "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "AVH / ALA", "_portal_id": "avh_ala", "_portal_label": "AVH / ALA",
            "media": [{"type": "StillImage", "identifier": "https://images.ala.org.au/image/proxyImage/canb0041288"}],
            "image_preview": "/tutorial_assets/quercus_01_CCUH0007128.webp",
        },
        {
            "catalogNumber": "NCU004512", "institutionCode": "NCU", "scientificName": sp2,
            "persistent_specimen_pid": "https://sernecportal.org/NCU004512",
            "countryCode": "US", "stateProvince": "North Carolina", "decimalLatitude": 35.421, "decimalLongitude": -80.194,
            "recordedBy": "A. Weakley", "recordNumber": "9412", "year": 2019, "typeStatus": "",
            "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "Symbiota:SERNEC", "_portal_id": "symbiota", "_portal_label": "Symbiota:SERNEC",
            "media": [{"type": "StillImage", "identifier": "https://sernecportal.org/imglib/orig/NCU004512_lg.jpg"}],
            "image_preview": "/tutorial_assets/packera_01_NCU00377925.webp",
        },
    ]
    if "specieslink" in selected and vault.get_api_key("specieslink"):
        raw_demo.append({
            "catalogNumber": "RB00612844", "institutionCode": "RB", "scientificName": sp2,
            "persistent_specimen_pid": "https://specieslink.net/col/RB/RB00612844",
            "countryCode": "BR", "stateProvince": "Minas Gerais", "decimalLatitude": -19.245, "decimalLongitude": -43.591,
            "recordedBy": "G. Martinelli", "recordNumber": "17302", "year": 2012, "typeStatus": "",
            "tdwg_range_status": "native_tdwg", "georef_qc_status": "valid",
            "data_source": "speciesLink (CRIA)", "_portal_id": "specieslink", "_portal_label": "speciesLink (CRIA)",
            "media": [{"type": "StillImage", "identifier": "https://images.splink.org.br/large/RB00612844.jpg"}],
            "image_preview": "/tutorial_assets/quercus_01_CCUH0007128.webp",
        })

    bbox_t = (float(body.bbox[0]), float(body.bbox[1]), float(body.bbox[2]), float(body.bbox[3])) if body.bbox and len(body.bbox) == 4 else None
    scoped_demo = [
        r for r in raw_demo
        if record_in_global_scope(
            r, geographic_scope=body.geographic_scope, countries=body.countries,
            states_provinces=body.states_provinces, tdwg_regions=body.tdwg_regions,
            bbox=bbox_t, retain_ungeoreferenced=body.retain_ungeoreferenced,
        )
    ]
    fused, dedup_stats = fuse_cross_portal_records(scoped_demo or raw_demo)
    gbif_doi = "10.15468/dl.pm2demo" if (body.request_gbif_doi and vault.get_status("gbif_downloads").configured) else ""
    portal_summaries = [
        {
            "portal_id": pid,
            "portal_label": pid.upper(),
            "fetched_count": sum(1 for r in raw_demo if r.get("_portal_id") == pid),
            "total_available": 140 if pid == "gbif" else (62 if pid == "idigbio" else 28),
            "needs_api_key": bool(pid in {"specieslink", "tropicos"} and not vault.get_api_key(pid)),
            "error": "",
            "download_doi": gbif_doi if pid == "gbif" else "",
            "download_key": "0000123-demo" if (pid == "gbif" and gbif_doi) else "",
            "elapsed_s": 0.14,
        }
        for pid in selected
    ]
    return {
        "target_genus": genus,
        "queried_taxa": body.taxa or [sp1, sp2],
        "selected_portals": selected,
        "recommended_optional_keys": routing["recommended_optional_keys"],
        "portal_summaries": portal_summaries,
        "dedup_stats": dedup_stats,
        "gbif_download_doi": gbif_doi,
        "jstor_bridge_summary": None,
        "n_backbone_profiles": 2,
        "elapsed_s": 0.28,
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
        routing = resolve_smart_portals_for_scope(
            geographic_scope=body.geographic_scope,
            countries=body.countries,
            tdwg_regions=body.tdwg_regions,
            target_genus=body.target_genus,
            vault=vault,
        )
        sel = list(dict.fromkeys(body.portals if body.portals else routing["selected_portals"]))
        counts = {
            pid: {
                "count": 0 if (pid in {"specieslink", "tropicos"} and not vault.get_api_key(pid)) else (420 if pid == "gbif" else (185 if pid == "idigbio" else 94)),
                "status": "needs_api_key" if (pid in {"specieslink", "tropicos"} and not vault.get_api_key(pid)) else "ok",
            }
            for pid in sel
        }
        return {
            "portals": counts,
            "estimated_total_records": sum(int(v["count"]) for v in counts.values()),
            "queried_taxa": body.taxa or [body.target_genus],
        }
    return estimate_global_harvest_counts(_to_harvest_query(body), portals=body.portals, vault=vault)


@router.post("/run")
def api_run_global_harvest(request: Request, body: HarvestRunRequest) -> Dict[str, Any]:
    vault = _get_vault(request)
    if body.demo:
        res = _build_demo_global_harvest(body, vault)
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
