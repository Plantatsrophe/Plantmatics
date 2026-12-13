"""Service layer for ICN type designation persistence, TYPE citation formatting, and Stage 9 refresh."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import threading
from typing import Any, Dict, List, Mapping, Optional, Sequence

import pandas as pd

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.db.store.db_type_designations import (
    format_type_designation_taxon_label,
    format_type_status_badge,
    list_active_type_designations,
    revoke_type_designation,
    save_type_designation_bundle,
)
from plantmatics.core.errors import PlantmaticsError
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows
from plantmatics.gui_backend.curation_service import _retry_sqlite_write
from plantmatics.gui_backend.type_designation_scoring import (
    _nz,
    _parse_set,
    _to_float_opt,
    list_typification_concepts,
    load_study_voucher_rows,
    read_csv_rows,
    resolve_latest_followup_dir,
    score_type_candidates,
)
from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import export_keys_slips_and_report
from plantmatics.publication.monograph.iucn_redlist_redaction import compute_iucn_criterion_b_metrics


def format_icn_type_citation(
    concept: Mapping[str, Any],
    designations: Sequence[Mapping[str, Any]],
    voucher_lookup: Mapping[str, Mapping[str, Any]],
    *,
    redact_locality: bool = True,
) -> str:
    """Format a canonical ICN TYPE paragraph with automatic IUCN CR/EN locality redaction."""
    if not designations:
        return ""
    prim = next((d for d in designations if d.get("is_primary_type")), designations[0])
    cat = _nz(prim.get("catalogNumber"))
    vr = voucher_lookup.get(cat, {})
    country = _nz(vr.get("countryCode") or vr.get("country") or "USA").upper()
    st = _nz(vr.get("stateProvince") or "Unknown State")
    cty = _nz(vr.get("county"))
    loc_txt = _nz(vr.get("locality"))
    dt = _nz(vr.get("eventDate") or vr.get("year") or "s.d.")
    coll = _nz(vr.get("recordedBy") or "s.coll.")
    num = _nz(vr.get("recordNumber") or "s.n.")
    inst = _nz(prim.get("institutionCode") or vr.get("institutionCode") or "HERB").upper()
    ramet = int(prim.get("plant_individual_id") or 0)
    ramet_s = f", plant {ramet}" if ramet > 0 else ""

    p_stat = _nz(prim.get("type_status") or "Holotype")
    p_badge = format_type_status_badge(
        p_stat,
        is_published_name=bool(prim.get("is_published_name")),
        effectively_published=bool(prim.get("effectively_published")),
    ).lower()
    if redact_locality:
        loc_clause = f"{cty} Co. [exact GPS and micro-site redacted for conservation]" if cty else "[exact locality redacted for conservation]"
    else:
        la, lo = _to_float_opt(vr.get("decimalLatitude")), _to_float_opt(vr.get("decimalLongitude"))
        gps = f" ({la:.5f}, {lo:.5f})" if (la is not None and lo is not None) else ""
        loc_clause = f"{cty} Co., {loc_txt}{gps}".strip(", ") if cty else f"{loc_txt}{gps}".strip()

    isos = [d for d in designations if _nz(d.get("type_status")) in {"Isotype", "Isolectotype"} and _nz(d.get("catalogNumber")) != cat]
    paras = [d for d in designations if _nz(d.get("type_status")) == "Paratype" and _nz(d.get("catalogNumber")) != cat]
    iso_lbl = "isolectotypes" if p_stat == "Lectotype" else "isotypes"
    iso_s = f"; {iso_lbl}: " + ", ".join(f"{_nz(x.get('institutionCode')).upper()} [{_nz(x.get('catalogNumber'))}!]" for x in isos) if isos else ""
    ep_ref = _nz(prim.get("interprets_type_catalog"))
    ep_s = f"; interpreting {ep_ref}" if (ep_ref and p_stat == "Epitype") else ""
    base = f"TYPE: {country}. {st}: {loc_clause}, {dt}, {coll} {num} ({p_badge}: {inst} [{cat}!{ramet_s}]{iso_s}{ep_s})."
    if paras:
        p_lbl = "Paratypes" if (bool(prim.get("is_published_name")) or bool(prim.get("effectively_published"))) else "Paratypes [ined.]"
        p_list = "; ".join(f"{_nz(x.get('institutionCode')).upper()} [{_nz(x.get('catalogNumber'))}!]" for x in paras)
        return f"{base} {p_lbl}: {p_list}."
    _ = concept
    return base


def build_concept_type_citation_for_export(
    *,
    db_path: Path,
    workspace_root: Path,
    concept_id: Optional[str],
    focal_taxon: str,
    vouchers: Sequence[Mapping[str, Any]],
    redact_locality_details: bool = False,
    include_verbatim_type_locality: bool = False,
    study_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Resolve active type designations for a protologue export and apply CR/EN locality redaction rules."""
    listing = list_typification_concepts(db_path=db_path, workspace_root=workspace_root, study_dir=study_dir)
    target_c: Optional[Dict[str, Any]] = None
    cid_clean = _nz(concept_id)
    ft_low = _nz(focal_taxon).lower()
    for c in listing["concepts"]:
        if cid_clean and c["concept_id"] == cid_clean:
            target_c = c
            break
    if target_c is None and ft_low:
        for c in listing["concepts"]:
            names = {
                _nz(c.get("concept_id")).lower(),
                _nz(c.get("target_taxon_label")).lower(),
                _nz(c.get("display_taxon_label")).lower(),
                _nz(c.get("working_taxon_name")).lower(),
            }
            if ft_low in names or any(ft_low in nm for nm in names if nm):
                target_c = c
                break

    dlist = list(target_c.get("designations") or []) if target_c else []
    if not dlist:
        return {
            "concept_id": target_c["concept_id"] if target_c else cid_clean,
            "has_primary_type": False,
            "requires_locality_redaction": bool(target_c and target_c.get("requires_locality_redaction")),
            "type_locality_redacted": False,
            "type_citation": "",
        }

    v_lookup: Dict[str, Dict[str, Any]] = {}
    for vr in load_study_voucher_rows(db_path):
        cn = _nz(vr.get("catalogNumber"))
        if cn:
            v_lookup[cn] = vr
    for vr in vouchers:
        cn = _nz(vr.get("catalogNumber"))
        if cn:
            v_lookup.setdefault(cn, {}).update({k: v for k, v in vr.items() if v not in (None, "")})

    iucn_needs_red = bool(target_c and target_c.get("requires_locality_redaction"))
    if not iucn_needs_red and vouchers:
        iucn_m = compute_iucn_criterion_b_metrics(vouchers)
        iucn_needs_red = any(bool(info.get("requires_locality_redaction")) for info in iucn_m.values())
    eff_redact = bool((iucn_needs_red or redact_locality_details) and not include_verbatim_type_locality)
    cit = format_icn_type_citation(target_c or {}, dlist, v_lookup, redact_locality=eff_redact)
    return {
        "concept_id": target_c["concept_id"] if target_c else cid_clean,
        "has_primary_type": any(bool(d.get("is_primary_type")) for d in dlist),
        "requires_locality_redaction": iucn_needs_red,
        "type_locality_redacted": eff_redact,
        "type_citation": cit,
    }


def _launch_background_range_map_refresh(workspace_root: Path, fup_dir: Path) -> bool:
    script_p = Path(workspace_root).resolve() / "plantmatics" / "figures" / "synth_plates" / "step07_delimited_range_maps.R"
    if not script_p.is_file() or not (fup_dir / "_inputs" / "master_for_recruitment.csv").is_file():
        return False

    def _worker() -> None:
        env = {
            **os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "RCPP_PARALLEL_NUM_THREADS": "1",
        }
        try:
            subprocess.run(
                ["Rscript", str(script_p), "--stage-dir", str(fup_dir)],
                cwd=str(Path(workspace_root).resolve()), env=env, capture_output=True, text=True, timeout=180,
            )
        except Exception:
            pass

    threading.Thread(target=_worker, name=f"range_map_refresh_{fup_dir.name}", daemon=True).start()
    return True


def _refresh_followup_exports_sync(
    fup_dir: Path,
    db_path: Path,
    *,
    determiner_name: str,
    determiner_orcid: str,
    herbarium_header: str,
) -> Dict[str, Any]:
    reg_p = fup_dir / "_inputs" / "delimited_concepts_registry.csv"
    m_p = fup_dir / "_inputs" / "master_for_recruitment.csv"
    q_p = fup_dir / "Delimited_Taxa_Annotation_Queue.csv"
    i_p = fup_dir / "Delimited_Taxa_Range_and_IUCN_Summary.csv"
    if not reg_p.is_file() or not m_p.is_file():
        return {"refreshed_slips": False}

    concepts = read_csv_rows(reg_p)
    conn = get_db_connection(db_path, init_schema=True)
    try:
        active = list_active_type_designations(conn)
    finally:
        conn.close()
    by_cid: Dict[str, List[Dict[str, Any]]] = {}
    for d in active:
        by_cid.setdefault(str(d["concept_id"]), []).append(d)

    lbl_by_cid: Dict[str, str] = {}
    for c in concepts:
        cid = _nz(c.get("concept_id"))
        dlist = by_cid.get(cid, [])
        if not dlist:
            c["working_taxon_name"] = ""
            c["proposed_authorship"] = ""
            c["effectively_published"] = False
            c["designated_type_summary"] = ""
            continue
        prim = next((d for d in dlist if d["is_primary_type"]), dlist[0])
        c["working_taxon_name"] = _nz(prim.get("working_taxon_name"))
        c["proposed_authorship"] = _nz(prim.get("proposed_authorship"))
        c["effectively_published"] = bool(prim.get("effectively_published"))
        c["formal_or_provisional_name"] = format_type_designation_taxon_label({**c, **prim})
        c["designated_type_summary"] = "; ".join(f"{d['type_status_badge']}:{d['catalogNumber']}" for d in dlist)
        all_t = sorted(set(_parse_set(c.get("type_catalog_numbers"))) | {str(d["catalogNumber"]) for d in dlist if d["type_status"] != "Paratype"})
        c["type_catalog_numbers"] = ";".join(all_t)
        lbl_by_cid[cid] = c["formal_or_provisional_name"]

    if concepts:
        all_cols = list(dict.fromkeys(k for row in concepts for k in row.keys()))
        atomic_write_csv_rows(reg_p, all_cols, concepts)
    i_rows = read_csv_rows(i_p)
    if i_rows and lbl_by_cid:
        for ir in i_rows:
            cid_i = _nz(ir.get("concept_id"))
            if cid_i in lbl_by_cid:
                ir["formal_or_provisional_name"] = lbl_by_cid[cid_i]
        atomic_write_csv_rows(i_p, list(i_rows[0].keys()), i_rows)

    master_df = pd.read_csv(m_p, low_memory=False)
    q_rows = read_csv_rows(q_p)
    exp = export_keys_slips_and_report(
        concepts, master_df, q_rows, i_rows, fup_dir,
        skip_figures=False, determiner_name=determiner_name, determiner_orcid=determiner_orcid,
        herbarium_header=herbarium_header, type_designations=active,
    )
    return {"refreshed_slips": True, **exp}


def save_designation_and_refresh(
    *,
    db_path: Path,
    workspace_root: Path,
    payload: Mapping[str, Any],
    followup_dir: Optional[str] = None,
    study_dir: Optional[Path] = None,
    herbarium_header: str = "",
    refresh_maps_async: bool = True,
) -> Dict[str, Any]:
    """Validate physical voucher + ICN Art. 8.2/9/40 rules, persist atomically, and refresh slips & maps."""
    cid = _nz(payload.get("concept_id"))
    cat = _nz(payload.get("catalogNumber"))
    pid = int(payload.get("plant_individual_id") or 0)
    ramet_confirmed = bool(payload.get("ramet_confirmed", False))

    cand_info = score_type_candidates(
        db_path=db_path, workspace_root=workspace_root, concept_id=cid,
        followup_dir=followup_dir, study_dir=study_dir, include_all_study_vouchers=True,
        exact_catalog_number=cat, max_results=None,
    )
    v_match = cand_info["candidates"][0] if cand_info["candidates"] else None
    if v_match is None:
        raise PlantmaticsError("PM-PUB-013", f"Physical herbarium voucher '{cat}' was not found in the active study database.")
    if v_match["is_multi_ramet"] and pid <= 0 and not ramet_confirmed:
        raise PlantmaticsError(
            "PM-PUB-011",
            f"Sheet '{cat}' holds multiple plant individuals ({v_match['ramet_ids']}). Select the exact ramet (plant_individual_id) to satisfy ICN Art. 8.2.",
        )

    eff_inst = _nz(payload.get("institutionCode") or v_match.get("institutionCode")).upper()
    concept = cand_info.get("concept") or {}
    is_pub = bool(payload["is_published_name"]) if "is_published_name" in payload and payload["is_published_name"] is not None else bool(concept.get("is_published_name", False))
    db_inst_map = {_nz(r.get("catalogNumber")): _nz(r.get("institutionCode")).upper() for r in load_study_voucher_rows(db_path)}

    def _enrich_sec(items: Sequence[Mapping[str, Any]]) -> List[Dict[str, Any]]:
        return [
            {
                "catalogNumber": _nz(x.get("catalogNumber")),
                "institutionCode": _nz(x.get("institutionCode")).upper() or db_inst_map.get(_nz(x.get("catalogNumber")), "UNSPECIFIED"),
                "plant_individual_id": int(x.get("plant_individual_id") or 0),
            }
            for x in items if _nz(x.get("catalogNumber"))
        ]

    def _tx() -> Dict[str, Any]:
        conn = get_db_connection(db_path, init_schema=True)
        try:
            conn.execute("PRAGMA busy_timeout = 30000;")
            return save_type_designation_bundle(
                conn,
                concept_id=cid,
                target_taxon_label=_nz(payload.get("target_taxon_label") or concept.get("target_taxon_label") or cid),
                source_stage=_nz(payload.get("source_stage") or concept.get("source_stage") or "Phase_C2_Novel"),
                parent_species=_nz(payload.get("parent_species") or concept.get("parent_species")),
                is_published_name=is_pub,
                effectively_published=bool(payload.get("effectively_published", False)),
                working_taxon_name=_nz(payload.get("working_taxon_name")),
                proposed_authorship=_nz(payload.get("proposed_authorship")),
                primary_type_status=_nz(payload.get("type_status") or "Holotype"),
                primary_catalog_number=cat,
                primary_plant_individual_id=pid,
                primary_institution_code=eff_inst,
                interprets_type_catalog=_nz(payload.get("interprets_type_catalog")),
                isotype_vouchers=_enrich_sec(payload.get("isotypes") or ()),
                paratype_vouchers=_enrich_sec(payload.get("paratypes") or ()),
                curator_name=_nz(payload.get("curator_name") or "Curator"),
                curator_orcid=_nz(payload.get("curator_orcid")) or None,
                rationale=_nz(payload.get("rationale")),
                demote_previous_primary_to_paratype=bool(payload.get("demote_previous_primary_to_paratype", True)),
            )
        finally:
            conn.close()

    res = _retry_sqlite_write(_tx)
    fup_d = resolve_latest_followup_dir(workspace_root, followup_dir=followup_dir, study_dir=study_dir)
    sync_info: Dict[str, Any] = {"refreshed_slips": False}
    map_bg = False
    if fup_d is not None:
        sync_info = _refresh_followup_exports_sync(
            fup_d, db_path,
            determiner_name=_nz(payload.get("curator_name") or "Curator"),
            determiner_orcid=_nz(payload.get("curator_orcid")),
            herbarium_header=herbarium_header,
        )
        if refresh_maps_async:
            map_bg = _launch_background_range_map_refresh(workspace_root, fup_d)
    return {**res, "sync_refresh": sync_info, "range_map_refresh_started": map_bg}


def revoke_designation_safe(
    db_path: Path,
    designation_id: int,
    *,
    curator_name: str,
    curator_orcid: Optional[str] = None,
    rationale: str = "",
    workspace_root: Optional[Path] = None,
    followup_dir: Optional[str] = None,
    study_dir: Optional[Path] = None,
    herbarium_header: str = "",
) -> Dict[str, Any]:
    """WAL-safe revocation of one active type specimen designation with optional Stage 9 refresh."""
    def _tx() -> Dict[str, Any]:
        conn = get_db_connection(db_path, init_schema=True)
        try:
            return revoke_type_designation(
                conn, designation_id, curator_name=curator_name, curator_orcid=curator_orcid, rationale=rationale,
            )
        finally:
            conn.close()

    res = _retry_sqlite_write(_tx)
    if workspace_root is not None:
        fup_d = resolve_latest_followup_dir(workspace_root, followup_dir=followup_dir, study_dir=study_dir)
        if fup_d is not None:
            res["sync_refresh"] = _refresh_followup_exports_sync(
                fup_d, db_path, determiner_name=_nz(curator_name) or "Curator",
                determiner_orcid=_nz(curator_orcid), herbarium_header=herbarium_header,
            )
    return res


__all__ = [
    "build_concept_type_citation_for_export",
    "format_icn_type_citation",
    "list_typification_concepts",
    "resolve_latest_followup_dir",
    "revoke_designation_safe",
    "save_designation_and_refresh",
    "score_type_candidates",
]
