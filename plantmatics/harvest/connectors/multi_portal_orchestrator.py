"""Parallel multi-portal global voucher harvest orchestrator with deterministic fusion and progress telemetry."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.security.credential_vault import CredentialVault, get_default_vault
from plantmatics.harvest.authority.taxonomic_backbone_universal import synthesize_universal_taxonomic_backbone
from plantmatics.harvest.connectors.connector_base import ConnectorResult, HarvestQuery, clean_str
from plantmatics.harvest.connectors.connector_dwca_iiif import (
    fetch_iiif_manifest_records,
    load_universal_dwca_records,
    resolve_jstor_citation_bridge,
)
from plantmatics.harvest.connectors.connector_global_keyless import (
    estimate_biocache_count,
    estimate_gbif_count,
    estimate_idigbio_count,
    fetch_biocache_occurrences,
    fetch_gbif_occurrences,
    fetch_idigbio_occurrences,
)
from plantmatics.harvest.connectors.connector_keyed_optional import (
    fetch_specieslink_occurrences,
    fetch_tropicos_occurrences,
)
from plantmatics.harvest.connectors.connector_regional_keyless import (
    fetch_dissco_occurrences,
    fetch_jacq_occurrences,
    fetch_naturalis_occurrences,
    fetch_reflora_mnhn_occurrences,
    fetch_symbiota_occurrences,
)
from plantmatics.harvest.connectors.portal_registry import resolve_smart_portals_for_scope
from plantmatics.harvest.curation.step01_cross_portal_dedup import fuse_cross_portal_records
from plantmatics.harvest.spatial.step01_global_geo_scope import (
    classify_tdwg_range_status,
    record_in_global_scope,
    validate_global_coordinates,
)


def _expand_query_taxa_and_tdwg(
    taxa: Sequence[str],
    *,
    target_genus: str = "",
    bauplan_id: Optional[str] = None,
    expand_synonyms: bool = True,
    vault: Optional[CredentialVault] = None,
    backbone_http_fn: Optional[Callable[[str], Any]] = None,
) -> Tuple[List[str], Set[str], Set[str], List[Dict[str, Any]]]:
    """Resolve accepted names, synonyms, and native/introduced TDWG ranges for any vascular genus."""
    clean_taxa = [clean_str(t) for t in taxa if clean_str(t)]
    eff_genus = clean_str(target_genus) or (clean_taxa[0].split()[0] if clean_taxa else "")
    native_tdwg: Set[str] = set()
    intro_tdwg: Set[str] = set()
    profiles: List[Dict[str, Any]] = []
    expanded = list(dict.fromkeys(clean_taxa))

    is_genus_level = all(len(t.split()) == 1 for t in clean_taxa)
    if expand_synonyms and eff_genus:
        v = vault or get_default_vault()
        genera_to_query = list(dict.fromkeys([t for t in clean_taxa if len(t.split()) == 1] or [eff_genus]))[:6]
        for gen_q in genera_to_query:
            try:
                bb = synthesize_universal_taxonomic_backbone(
                    gen_q,
                    bauplan_id=bauplan_id,
                    http_get_fn=backbone_http_fn,
                    tropicos_api_key=v.get_api_key("tropicos"),
                )
                gen_profiles = list(bb.get("profiles") or [])
                profiles.extend(gen_profiles)
                for prof in gen_profiles:
                    sp = clean_str(prof.get("species_standardized"))
                    if is_genus_level and sp and sp not in expanded and len(expanded) < 250:
                        expanded.append(sp)
                    for col, target_set in (("tdwg_native_codes_json", native_tdwg), ("tdwg_introduced_codes_json", intro_tdwg)):
                        raw_j = prof.get(col)
                        if isinstance(raw_j, str) and raw_j.strip().startswith("["):
                            try:
                                target_set.update(str(c).upper() for c in json.loads(raw_j) if c)
                            except Exception:
                                pass
                for syn in bb.get("synonym_rows") or ():
                    cand_sp = clean_str(syn.get("canonical_taxon"))
                    if not clean_taxa or is_genus_level or any(t.lower() == cand_sp.lower() for t in clean_taxa):
                        raw_s = clean_str(syn.get("raw_name_lower"))
                        if raw_s and len(raw_s.split()) >= 2:
                            bin_s = " ".join(raw_s.split()[:2]).capitalize()
                            if bin_s not in expanded and len(expanded) < 250:
                                expanded.append(bin_s)
            except Exception:
                pass
    return expanded or ([eff_genus] if eff_genus else []), native_tdwg, intro_tdwg, profiles


def estimate_global_harvest_counts(
    query: HarvestQuery,
    *,
    portals: Optional[Sequence[str]] = None,
    vault: Optional[CredentialVault] = None,
    http_fn: Optional[Callable[..., Any]] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Run fast limit=0 count probes across selected portals in parallel (bit-exact order)."""
    v = vault or get_default_vault()
    eff_portals = list(portals) if portals else resolve_smart_portals_for_scope(
        geographic_scope=query.geographic_scope,
        countries=query.countries,
        tdwg_regions=query.tdwg_regions,
        target_genus=query.target_genus,
        vault=v,
    )["selected_portals"]

    def _probe_one(pid: str) -> Tuple[str, Dict[str, Any]]:
        try:
            if pid == "gbif":
                return pid, {"count": estimate_gbif_count(query, http_fn=http_fn), "status": "ok"}
            if pid == "idigbio":
                return pid, {"count": estimate_idigbio_count(query, http_fn=http_fn), "status": "ok"}
            if pid == "avh_ala":
                return pid, {"count": estimate_biocache_count(query, http_fn=http_fn), "status": "ok"}
            if pid in {"specieslink", "tropicos"} and not v.get_api_key(pid):
                return pid, {"count": 0, "status": "needs_api_key"}
            return pid, {"count": None, "status": "ready_no_count_api"}
        except Exception as exc:
            return pid, {"count": 0, "status": f"error:{type(exc).__name__}"}

    cap = min(8, len(eff_portals) or 1)
    n_w = resolve_max_workers(default=cap, cap=cap) if max_workers is None else max(1, min(int(max_workers), cap))
    if n_w <= 1 or len(eff_portals) < 2:
        pairs = [_probe_one(p) for p in eff_portals]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            pairs = list(pool.map(_probe_one, eff_portals))

    per_portal = {pid: info for pid, info in pairs}
    total_est = sum(int(info["count"]) for info in per_portal.values() if isinstance(info.get("count"), int))
    return {"portals": per_portal, "estimated_total_records": total_est, "queried_taxa": list(query.taxa)}


def run_global_voucher_harvest(
    query: HarvestQuery,
    *,
    portals: Optional[Sequence[str]] = None,
    dwca_paths: Sequence[Path] = (),
    iiif_manifest_urls: Sequence[str] = (),
    jstor_refs: Sequence[str] = (),
    expand_synonyms: bool = False,
    retain_ungeoreferenced: bool = True,
    workspace_root: Optional[Path] = None,
    vault: Optional[CredentialVault] = None,
    http_fn: Optional[Callable[..., Any]] = None,
    backbone_http_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None,
    on_progress: Optional[Callable[[Dict[str, Any]], None]] = None,
) -> Dict[str, Any]:
    """Fan out across global portals in parallel, apply global geo-hygiene, and fuse duplicates."""
    t0 = time.monotonic()
    v = vault or get_default_vault()
    eff_taxa, native_tdwg, intro_tdwg, backbone_profiles = _expand_query_taxa_and_tdwg(
        query.taxa,
        target_genus=query.target_genus,
        expand_synonyms=expand_synonyms,
        vault=v,
        backbone_http_fn=backbone_http_fn,
    )
    eff_query = HarvestQuery(
        taxa=eff_taxa,
        target_genus=query.target_genus or (eff_taxa[0].split()[0] if eff_taxa else ""),
        target_family=query.target_family,
        geographic_scope=query.geographic_scope,
        countries=list(query.countries),
        states_provinces=list(query.states_provinces),
        tdwg_regions=list(query.tdwg_regions),
        bbox=query.bbox,
        max_records_per_taxon=query.max_records_per_taxon,
        include_types=query.include_types,
        require_image=query.require_image,
        symbiota_portals=list(query.symbiota_portals),
        living_atlas_ids=list(query.living_atlas_ids),
        request_gbif_doi=query.request_gbif_doi,
    )

    routing = resolve_smart_portals_for_scope(
        geographic_scope=eff_query.geographic_scope,
        countries=eff_query.countries,
        tdwg_regions=eff_query.tdwg_regions,
        target_genus=eff_query.target_genus,
        vault=v,
    )
    selected_portals = list(dict.fromkeys(portals if portals is not None else routing["selected_portals"]))

    custom_entries = v.list_custom_portals()
    custom_symbiota = [(c.name, c.base_url) for c in custom_entries if c.enabled and c.portal_type == "symbiota"]
    custom_biocache = [(c.name, c.base_url) for c in custom_entries if c.enabled and c.portal_type == "biocache"]
    custom_iiif = [c.base_url for c in custom_entries if c.enabled and c.portal_type == "iiif_collection"]

    def _emit(stage: str, pct: float, msg: str) -> None:
        if on_progress is not None:
            on_progress({"stage": stage, "percent": round(pct, 1), "message": msg})

    _emit("querying_portals", 10.0, f"Querying {len(selected_portals)} digital herbarium portal(s)...")

    def _dispatch_portal(pid: str) -> ConnectorResult:
        if pid == "gbif":
            return fetch_gbif_occurrences(eff_query, http_fn=http_fn, vault=v)
        if pid == "idigbio":
            return fetch_idigbio_occurrences(eff_query, http_fn=http_fn)
        if pid == "avh_ala":
            return fetch_biocache_occurrences(eff_query, http_fn=http_fn, vault=v, extra_urls=custom_biocache)
        if pid == "symbiota":
            return fetch_symbiota_occurrences(eff_query, http_fn=http_fn, vault=v, extra_urls=custom_symbiota)
        if pid == "naturalis":
            return fetch_naturalis_occurrences(eff_query, http_fn=http_fn)
        if pid == "dissco":
            return fetch_dissco_occurrences(eff_query, http_fn=http_fn)
        if pid == "jacq":
            return fetch_jacq_occurrences(eff_query, http_fn=http_fn)
        if pid == "reflora_mnhn":
            return fetch_reflora_mnhn_occurrences(eff_query, http_fn=http_fn)
        if pid == "specieslink":
            return fetch_specieslink_occurrences(eff_query, vault=v, http_fn=http_fn)
        if pid == "tropicos":
            return fetch_tropicos_occurrences(eff_query, vault=v, http_fn=http_fn)
        return ConnectorResult(portal_id=pid, portal_label=pid, records=[])

    cap = min(8, max(1, len(selected_portals)))
    n_w = resolve_max_workers(default=cap, cap=cap) if max_workers is None else max(1, min(int(max_workers), cap))
    if n_w <= 1 or len(selected_portals) < 2:
        connector_results = [_dispatch_portal(pid) for pid in selected_portals]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            connector_results = list(pool.map(_dispatch_portal, selected_portals))

    # Universal drop-ins: DwC-A archives, IIIF manifests, and JSTOR citation bridge
    all_raw: List[Dict[str, Any]] = []
    gbif_doi = ""
    for cres in connector_results:
        all_raw.extend(cres.records)
        if cres.download_doi and not gbif_doi:
            gbif_doi = cres.download_doi

    for dp in dwca_paths:
        all_raw.extend(load_universal_dwca_records(Path(dp), require_image=eff_query.require_image))

    all_iiif_urls = list(iiif_manifest_urls) + custom_iiif
    if all_iiif_urls:
        all_raw.extend(fetch_iiif_manifest_records(all_iiif_urls, http_fn=http_fn))

    jstor_summary: Optional[Dict[str, Any]] = None
    if jstor_refs:
        jstor_summary = resolve_jstor_citation_bridge(jstor_refs, http_fn=http_fn)
        all_raw.extend(jstor_summary.get("records") or ())

    _emit("geo_hygiene_and_dedup", 65.0, f"Applying global geo-hygiene and 4-layer deduplication across {len(all_raw)} records...")

    # Global coordinate validation + scope filtering + non-destructive TDWG native-range flagging
    cleaned: List[Dict[str, Any]] = []
    for rec in all_raw:
        row = dict(rec)
        geo = validate_global_coordinates(
            row.get("decimalLatitude"),
            row.get("decimalLongitude"),
            country_code=clean_str(row.get("countryCode")),
            issues=row.get("issues") or (),
            workspace_root=workspace_root,
        )
        row["decimalLatitude"] = geo["lat"]
        row["decimalLongitude"] = geo["lon"]
        row["georef_qc_status"] = geo["georef_qc_status"]
        row["is_centroid_or_inst_coord"] = bool(geo["is_rooftop"])
        row["coord_quarantine_reason"] = geo["reason"]
        if not record_in_global_scope(
            row,
            geographic_scope=eff_query.geographic_scope,
            countries=eff_query.countries,
            states_provinces=eff_query.states_provinces,
            tdwg_regions=eff_query.tdwg_regions,
            bbox=eff_query.bbox,
            retain_ungeoreferenced=retain_ungeoreferenced,
        ):
            continue
        row["tdwg_range_status"] = classify_tdwg_range_status(
            clean_str(row.get("countryCode")),
            native_tdwg_codes=native_tdwg,
            introduced_tdwg_codes=intro_tdwg,
            lat=row["decimalLatitude"],
            lon=row["decimalLongitude"],
        )
        if gbif_doi:
            row["gbif_download_doi"] = gbif_doi
        cleaned.append(row)

    fused_records, dedup_stats = fuse_cross_portal_records(cleaned)
    _emit("complete", 100.0, f"Harvested {len(fused_records)} unique vouchers across {len(selected_portals)} portal(s).")

    return {
        "target_genus": eff_query.target_genus,
        "queried_taxa": eff_taxa,
        "selected_portals": selected_portals,
        "recommended_optional_keys": routing["recommended_optional_keys"],
        "portal_summaries": [c.to_summary_dict() for c in connector_results],
        "dedup_stats": dedup_stats,
        "gbif_download_doi": gbif_doi,
        "jstor_bridge_summary": (
            {k: v for k, v in jstor_summary.items() if k != "records"} if jstor_summary else None
        ),
        "n_backbone_profiles": len(backbone_profiles),
        "elapsed_s": round(time.monotonic() - t0, 3),
        "records": fused_records,
    }
