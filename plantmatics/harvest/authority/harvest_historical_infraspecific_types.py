#!/usr/bin/env python3
"""Targeted GBIF, iDigBio, and SERNEC DwC-A harvester for missing varietal/heterotypic types and sparse trinomials."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import datetime
import hashlib
import json
import logging
from pathlib import Path
import re
import sqlite3
import sys
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple
from urllib import parse as _uparse

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import PipelineConfig, resolve_max_workers
from plantmatics.core.db.store.db import get_db_connection, reconcile_curated_vouchers_csv_with_db, resolve_db_path, upsert_vouchers_records
from plantmatics.harvest.intake.harvester import VoucherHarvester
from plantmatics.core.runtime.io_utils import default_http_get, to_text
from plantmatics.harvest.curation.step01_catalog_dedup_utils import canonicalize_voucher_catalog_number
from plantmatics.harvest.authority.step01_determiner_surnames import classify_nomenclatural_type_rank
from plantmatics.harvest.intake.step01_sernec_dwca_intake import discover_sernec_dwca_bundles, load_sernec_dwca_occurrence_records
from plantmatics.harvest.authority.taxonomy_authority import apply_corpus_authority_tiers, discover_corpus_authorities, reconcile_cross_taxon_exsiccatae_with_db, setup_logger, stratify_duplicates
from plantmatics.harvest.spatial.usda_plants_ranges import load_us_county_spatial_graph
from plantmatics.harvest.authority.build_historical_infraspecific_registry import sync_historical_registry_and_csv
from plantmatics.harvest.curation.curate_and_harden_sqlite_db import curate_sqlite_database

_USER_AGENT = "Plantmatics-InfraspecificHarvester/1.0 (UNC-Chapel Hill Herbarium)"
_GBIF_TYPE_STATUSES: Tuple[str, ...] = (
    "Holotype", "Isotype", "Lectotype", "Isolectotype", "Neotype", "Isoneotype",
    "Syntype", "Isosyntype", "OriginalMaterial", "Paratype", "Type",
)
_EASTERN_MONOGRAPH_PARENTS: Tuple[str, ...] = (
    "Packera anonyma", "Packera antennariifolia", "Packera aurea", "Packera crawfordii",
    "Packera cymbalaria", "Packera dubia", "Packera glabella", "Packera indecora",
    "Packera insulae-regalis", "Packera memmingeri", "Packera millefolium", "Packera obovata",
    "Packera pauciflora", "Packera paupercula", "Packera plattensis", "Packera pseudaurea",
    "Packera schweinitziana", "Packera serpenticola", "Packera tampicana",
)
_EASTERN_SPECIES_TYPE_SYNONYMS: Tuple[Tuple[str, str], ...] = (
    ("Packera anonyma", "Senecio anonymus"), ("Packera anonyma", "Senecio smallii"), ("Packera anonyma", "Senecio earlei"),
    ("Packera antennariifolia", "Senecio antennariifolius"), ("Packera aurea", "Senecio aureus"),
    ("Packera crawfordii", "Senecio crawfordii"), ("Packera cymbalaria", "Senecio cymbalaria"),
    ("Packera cymbalaria", "Senecio fernaldii"), ("Packera cymbalaria", "Senecio resedifolius"),
    ("Packera glabella", "Senecio glabellus"), ("Packera glabella", "Senecio lobatus"), ("Packera glabella", "Senecio mississipianus"),
    ("Packera indecora", "Senecio indecorus"), ("Packera memmingeri", "Senecio memmingeri"),
    ("Packera millefolium", "Senecio millefolium"), ("Packera obovata", "Senecio obovatus"),
    ("Packera pauciflora", "Senecio pauciflorus"), ("Packera paupercula", "Senecio pauperculus"),
    ("Packera plattensis", "Senecio plattensis"), ("Packera schweinitziana", "Senecio schweinitzianus"),
    ("Packera schweinitziana", "Senecio robbinsii"), ("Packera tampicana", "Senecio tampicanus"), ("Packera tampicana", "Senecio imparipinnatus"),
)
_TRANSCONTINENTAL_ANCHOR_QUERIES: Tuple[Tuple[str, str], ...] = (
    ("Packera pseudaurea", "Senecio pseudaureus"),
    ("Packera pseudaurea", "Packera pseudaurea var. pseudaurea"),
    ("Packera pseudaurea", "Packera pseudaurea var. flavula"),
    ("Packera pseudaurea", "Senecio flavulus"),
    ("Packera paupercula", "Senecio flavovirens"),
)


def _strip_authorship_from_synonym(syn: str) -> str:
    txt = re.sub(r"\s+", " ", str(syn or "").strip())
    m_inf = re.match(r"^([A-Za-z-]+\s+[a-z-]+\s+(?:subsp|ssp|var|f|forma)\.?\s+[a-z-]+)\b", txt, re.IGNORECASE)
    if m_inf:
        return m_inf.group(1)
    m_bin = re.match(r"^([A-Za-z-]+\s+[a-z-]+)\b", txt)
    return m_bin.group(1) if m_bin else txt


def _build_query_plan(
    conn: sqlite3.Connection,
    sparse_threshold: int = 25,
) -> Tuple[List[Tuple[str, str, bool]], Dict[str, Tuple[str, ...]]]:
    """
    Build `(parent_species, query_scientific_name, types_only)` targets:
      - `types_only=True`: query `typeStatus=*` for all Eastern + transcontinental parent species & synonyms.
      - `types_only=False`: query up to 80 StillImage vouchers for sparse concepts (`n_active < sparse_threshold`).
    """
    sync_historical_registry_and_csv(db_path=None, sync_db=True)
    counts = dict(
        conn.execute(
            """
            SELECT concept_id, COUNT(*)
            FROM voucher_historical_concepts
            WHERE is_superseded_by_specialist = 0
            GROUP BY concept_id;
            """
        ).fetchall()
    )
    cur = conn.cursor()
    cur.execute(
        """
        SELECT concept_id, parent_species, canonical_concept, concept_eval_tier,
               basionym_name, synonyms_json, synonym_regex_posix
        FROM historical_infraspecific_concepts
        WHERE parent_species IN ({});
        """.format(", ".join(["?"] * len(_EASTERN_MONOGRAPH_PARENTS))),
        _EASTERN_MONOGRAPH_PARENTS,
    )
    cols = [d[0] for d in cur.description or ()]
    c_rows = [dict(zip(cols, r)) for r in cur.fetchall()]

    queries: List[Tuple[str, str, bool]] = []
    seen_q: Set[Tuple[str, str, bool]] = set()
    ere_by_parent: Dict[str, List[str]] = {}

    for sp in _EASTERN_MONOGRAPH_PARENTS:
        seen_q.add((sp, sp, True))
        queries.append((sp, sp, True))
    for sp, bas_syn in _EASTERN_SPECIES_TYPE_SYNONYMS:
        if (sp, bas_syn, True) not in seen_q:
            seen_q.add((sp, bas_syn, True))
            queries.append((sp, bas_syn, True))
    n_west_ps = int(conn.execute(
        "SELECT COUNT(*) FROM vouchers WHERE species_standardized='Packera pseudaurea' "
        "AND decimalLongitude < -98.0 AND COALESCE(infraspecific_taxon, '') NOT LIKE '%flavul%' "
        "AND COALESCE(infraspecific_taxon, '') NOT LIKE '%semicord%';"
    ).fetchone()[0])
    if n_west_ps < 15:
        for q_auto in ("Packera pseudaurea var. pseudaurea", "Senecio pseudaureus var. pseudaureus", "Packera pseudaurea subsp. pseudaurea"):
            queries.append(("Packera pseudaurea", q_auto, False))

    for row in c_rows:
        parent = str(row["parent_species"])
        cid = str(row["concept_id"])
        n_cur = int(counts.get(cid, 0))
        is_sparse = (row["concept_eval_tier"] == "Full_Resurrection_Test") and (n_cur < sparse_threshold)
        ere_s = str(row.get("synonym_regex_posix") or "")
        if is_sparse and ere_s and ere_s != "^$":
            ere_by_parent.setdefault(parent, []).append(ere_s)

        raw_names: List[str] = []
        if row.get("basionym_name"):
            raw_names.append(_strip_authorship_from_synonym(str(row["basionym_name"])))
        try:
            for s in json.loads(row.get("synonyms_json") or "[]"):
                raw_names.append(_strip_authorship_from_synonym(str(s)))
        except Exception:
            pass
        for q_nm in dict.fromkeys(n for n in raw_names if n):
            k_typ = (parent, q_nm, True)
            if k_typ not in seen_q:
                seen_q.add(k_typ)
                queries.append(k_typ)
            if is_sparse:
                k_sp = (parent, q_nm, False)
                if k_sp not in seen_q:
                    seen_q.add(k_sp)
                    queries.append(k_sp)

    for parent, q_nm in _TRANSCONTINENTAL_ANCHOR_QUERIES:
        for t_flag in (True, False):
            k_tr = (parent, q_nm, t_flag)
            if k_tr not in seen_q:
                seen_q.add(k_tr)
                queries.append(k_tr)

    return queries, {k: tuple(v) for k, v in ere_by_parent.items()}


def _fetch_gbif_query(query_name: str, types_only: bool, limit: int = 100) -> List[Dict[str, Any]]:
    params: List[Tuple[str, Any]] = [
        ("scientificName", query_name), ("basisOfRecord", "PRESERVED_SPECIMEN"),
        ("mediaType", "StillImage"), ("limit", min(300, max(10, limit))),
    ]
    if types_only:
        params.extend(("typeStatus", ts) for ts in _GBIF_TYPE_STATUSES)
    url = f"https://api.gbif.org/v1/occurrence/search?{_uparse.urlencode(params)}"
    allowed_cc = {"US", "CA", "MX", ""} if types_only else {"US", "CA", ""}
    try:
        raw = to_text(default_http_get(url, timeout=20.0, user_agent=_USER_AGENT))
        payload = json.loads(raw) if raw.strip() else {}
        res = payload.get("results") if isinstance(payload, Mapping) else []
        out: List[Dict[str, Any]] = []
        for r in res or []:
            if not isinstance(r, dict) or str(r.get("countryCode") or "").upper() not in allowed_cc:
                continue
            fam = str(r.get("family") or "").strip().lower()
            if fam and fam != "asteraceae":
                continue
            if not r.get("verbatimScientificName"):
                r["verbatimScientificName"] = str(r.get("scientificName") or query_name).strip()
            out.append(r)
        return out
    except Exception:
        return []


def _fetch_idigbio_query(query_name: str, types_only: bool, limit: int = 60) -> List[Dict[str, Any]]:
    rq: Dict[str, Any] = {"scientificname": query_name.lower(), "hasImage": True, **({"typestatus": {"type": "exists"}} if types_only else {})}
    try:
        raw = to_text(default_http_get("https://search.idigbio.org/v2/search/records", timeout=20.0, user_agent=_USER_AGENT, headers={"Accept": "application/json", "Content-Type": "application/json"}, data=json.dumps({"rq": rq, "limit": min(100, max(10, limit))}).encode("utf-8")))
        payload = json.loads(raw) if raw.strip() else {}
    except Exception:
        return []
    out: List[Dict[str, Any]] = []
    for it in (payload.get("items") if isinstance(payload, Mapping) else []) or ():
        if not isinstance(it, Mapping): continue
        idx, dwc = it.get("indexTerms") or {}, it.get("data") or {}
        cc = str(idx.get("iso_country_code") or dwc.get("dwc:countryCode") or "").upper()
        m_ids = idx.get("mediarecords") or []
        if cc not in {"USA", "US", "CAN", "CA", "MEX", "MX", ""} or not m_ids: continue
        gp = idx.get("geopoint") if isinstance(idx.get("geopoint"), Mapping) else {}
        sci_v = str(dwc.get("dwc:scientificName") or idx.get("scientificname") or query_name)
        out.append({
            "key": f"idigbio_{it.get('uuid', '')}", "institutionCode": dwc.get("dwc:institutionCode") or idx.get("institutioncode"),
            "catalogNumber": dwc.get("dwc:catalogNumber") or idx.get("catalognumber"), "scientificName": sci_v,
            "verbatimScientificName": sci_v, "verbatimIdentification": dwc.get("dwc:verbatimIdentification") or query_name,
            "recordedBy": dwc.get("dwc:recordedBy") or idx.get("collector"), "recordNumber": dwc.get("dwc:recordNumber") or idx.get("recordnumber"),
            "identifiedBy": dwc.get("dwc:identifiedBy"), "dateIdentified": dwc.get("dwc:dateIdentified"),
            "typeStatus": dwc.get("dwc:typeStatus") or idx.get("typestatus"), "countryCode": "CA" if cc in {"CAN", "CA"} else ("MX" if cc in {"MEX", "MX"} else "US"),
            "stateProvince": dwc.get("dwc:stateProvince") or idx.get("stateprovince"), "county": dwc.get("dwc:county") or idx.get("county"),
            "locality": dwc.get("dwc:locality") or idx.get("locality"),
            "decimalLatitude": gp.get("lat") if gp.get("lat") is not None else dwc.get("dwc:decimalLatitude"),
            "decimalLongitude": gp.get("lon") if gp.get("lon") is not None else dwc.get("dwc:decimalLongitude"),
            "coordinateUncertaintyInMeters": dwc.get("dwc:coordinateUncertaintyInMeters"), "eventDate": dwc.get("dwc:eventDate") or idx.get("datecollected"),
            "year": dwc.get("dwc:year"), "month": dwc.get("dwc:month"), "day": dwc.get("dwc:day"),
            "media": [{"type": "StillImage", "format": "image/jpeg", "identifier": f"https://api.idigbio.org/v2/media/{m_ids[0]}?size=fullsize"}],
        })
    return out


def _compute_sha256(path: Path) -> Optional[str]:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_targeted_infraspecific_harvest(
    *,
    db_path: Optional[Path] = None,
    sparse_threshold: int = 25,
    concurrency: int = 24,
    download_images: bool = True,
    logger: Optional[logging.Logger] = None,
) -> Dict[str, Any]:
    """Harvest missing varietal/heterotypic types and sparse trinomials across GBIF, iDigBio, and SERNEC."""
    cfg = PipelineConfig.from_yaml()
    log = logger or setup_logger(log_file_path=Path(cfg.paths.summary_log), verbose=False)
    eff_db = resolve_db_path(db_path)
    conn = get_db_connection(eff_db, init_schema=True)
    try:
        queries, ere_by_parent = _build_query_plan(conn, sparse_threshold=sparse_threshold)
        existing_cats: Set[str] = {
            str(r[0]) for r in conn.execute("SELECT catalogNumber FROM vouchers;").fetchall()
        }
        existing_sha: Set[str] = {
            str(r[0]) for r in conn.execute("SELECT image_sha256 FROM vouchers WHERE image_sha256 IS NOT NULL AND image_sha256 != '';").fetchall()
        }
    finally:
        conn.close()

    eff_workers = max(1, min(16, resolve_max_workers(default=concurrency, cap=16)))
    log.info(f"[InfraspecificHarvest] Executing {len(queries)} targeted type/trinomial portal queries (workers={eff_workers})...")
    raw_hits: List[Tuple[str, Dict[str, Any], bool]] = []

    def _run_one(item: Tuple[str, str, bool]) -> List[Tuple[str, Dict[str, Any], bool]]:
        parent, q_nm, t_only = item
        try:
            lim = 100 if t_only else 50
            out_l = [(parent, r, t_only) for r in _fetch_gbif_query(q_nm, t_only, limit=lim)]
            if t_only or ("var." in q_nm.lower() or "subsp." in q_nm.lower() or q_nm.lower().startswith(("senecio ", "cineraria "))):
                out_l.extend((parent, r, t_only) for r in _fetch_idigbio_query(q_nm, t_only, limit=40))
            return out_l
        except Exception:
            return []

    if eff_workers > 1 and len(queries) > 1:
        with ThreadPoolExecutor(max_workers=min(eff_workers, len(queries))) as pool:
            for chunk in pool.map(_run_one, queries):
                raw_hits.extend(chunk)
    else:
        for q in queries:
            raw_hits.extend(_run_one(q))

    # Local SERNEC DwC-A scan for unharvested type specimens & sparse (< 25 sheets) historical epithets
    sparse_toks = (
        "elliottii", "divisifol", "elongat", "umbratilis", "ashei", "intercurs", "aquiloni",
        "intercedens", "fastigiat", "tussilagin", "alabamens", "earlei", "angustifol",
        "lobat", "lyrat", "mississip", "carolinian", "lanceolat", "praelong", "neoscotic",
        "gypsophil", "firmifol", "gaspens", "victorin", "fallax", "burkei", "discoide", "croce", "atropurpure",
    )
    sernec_nontype_cnt: Dict[str, int] = {}
    eastern_set = set(_EASTERN_MONOGRAPH_PARENTS)
    syn_to_eastern = {s.lower(): p for p, s in _EASTERN_SPECIES_TYPE_SYNONYMS}
    for b_path in discover_sernec_dwca_bundles(PROJECT_ROOT):
        for s_rec in load_sernec_dwca_occurrence_records(b_path, require_image=True, logger=log):
            t_st = str(s_rec.get("typeStatus") or "").strip()
            sci_low = " ".join(str(s_rec.get(k) or "") for k in ("scientificName", "verbatimScientificName", "verbatimIdentification", "verbatimIdentificationHistory")).lower()
            if t_st and classify_nomenclatural_type_rank(t_st)[0] >= 1:
                raw_sc = str(s_rec.get("scientificName") or s_rec.get("acceptedScientificName") or "").strip()
                is_inf = bool(re.search(r"\b(?:var|subsp|ssp|f|forma)\b\.?", raw_sc, re.IGNORECASE))
                p_est = None if is_inf else syn_to_eastern.get(" ".join(raw_sc.lower().split()[:2]))
                raw_hits.append((p_est or "Packera", s_rec, True))
            elif not t_st:
                hit_tok = next((tk for tk in sparse_toks if tk in sci_low), None)
                if hit_tok and sernec_nontype_cnt.get(hit_tok, 0) < 35:
                    sernec_nontype_cnt[hit_tok] = sernec_nontype_cnt.get(hit_tok, 0) + 1
                    raw_hits.append(("Packera", s_rec, False))

    harv = VoucherHarvester(
        taxa=list(_EASTERN_MONOGRAPH_PARENTS), geographic_scope="north_america", exclude_western=False, include_western=True,
        countries=["US", "CA", "MX"], expand_synonyms=False, concurrency=concurrency, raw_dir=Path(cfg.paths.raw_vouchers_dir),
        output_csv=Path(cfg.paths.curated_vouchers_csv), db_path=eff_db, usda_county_filter=False,
        include_ungeoreferenced_state_vouchers=True, logger=log,
    )
    try: us_graph = load_us_county_spatial_graph(allow_download=False)
    except Exception: us_graph = {}
    curated_new, seen_cat_keys, seen_gbif, cat_to_inst, counters, cur_year = [], set(), set(), {}, {"harvested": 0, "retained": 0}, datetime.date.today().year + 1

    import plantmatics.harvest.intake.harvester as _hmod
    for parent_hint, raw_rec, req_type in raw_hits:
        rec = dict(raw_rec)
        inst_guess = str(rec.get("institutionCode") or "").strip()
        cat_guess = canonicalize_voucher_catalog_number(rec.get("catalogNumber"), inst_guess)
        if cat_guess and cat_guess in existing_cats:
            continue
        is_dir_genus = (parent_hint == "Packera")
        cand_own = _hmod.standardize_packera_taxon(rec.get("verbatimScientificName") or rec.get("scientificName"))
        if is_dir_genus and req_type:
            cand_std = cand_own or _hmod.standardize_packera_taxon(rec.get("acceptedScientificName"))
            if cand_std not in eastern_set:
                continue
            parent_hint, is_dir_genus = cand_std, False
        elif req_type and cand_own and cand_own != parent_hint and cand_own not in eastern_set:
            continue
        if not is_dir_genus:
            rec["acceptedScientificName"] = parent_hint
            if str(rec.get("species") or "").strip().lower() == "packera tomentosa":
                rec["species"] = parent_hint
        elif str(rec.get("acceptedScientificName") or "").strip().lower() == "packera tomentosa":
            rec["acceptedScientificName"] = "Packera dubia"
        pre_len = len(curated_new)
        _hmod.ingest_gbif_occurrence_record(
            harv, rec, parent_hint, is_dir_genus, cur_year, us_graph,
            curated_new, seen_cat_keys, cat_to_inst, counters,
            require_type=req_type, seen_gbif_keys=seen_gbif,
        )
        if len(curated_new) > pre_len:
            added = curated_new[-1]
            c_clean = canonicalize_voucher_catalog_number(added.get("catalogNumber"), added.get("institutionCode"))
            if not c_clean or c_clean in existing_cats:
                curated_new.pop()
                continue
            if not is_dir_genus and parent_hint in eastern_set:
                added["species_standardized"] = parent_hint
            added["catalogNumber"] = c_clean
            added["image_path"] = f"data/raw_vouchers/{c_clean}.webp"
            existing_cats.add(c_clean)

    log.info(f"[InfraspecificHarvest] Candidate unharvested records passing Gates 0-6: {len(curated_new)}")
    kept_rows: List[Dict[str, Any]] = []
    if curated_new:
        df_new = stratify_duplicates(apply_corpus_authority_tiers(_hmod.pd.DataFrame(curated_new)), home_herbarium=cfg.harvesting.home_herbarium)
        if download_images:
            is_tp_m = df_new["type_status"].map(lambda t: classify_nomenclatural_type_rank(t)[0] >= 1) if "type_status" in df_new.columns else _hmod.pd.Series(False, index=df_new.index)
            parts = []
            if bool(is_tp_m.any()):
                harv_tp = VoucherHarvester(
                    taxa=list(_EASTERN_MONOGRAPH_PARENTS), geographic_scope="north_america", exclude_western=False, include_western=True,
                    countries=["US", "CA", "MX"], expand_synonyms=False, concurrency=concurrency, raw_dir=Path(cfg.paths.raw_vouchers_dir),
                    output_csv=Path(cfg.paths.curated_vouchers_csv), db_path=eff_db, usda_county_filter=False, include_ungeoreferenced_state_vouchers=True,
                    min_megapixels=min(2.5, cfg.thresholds.min_megapixels), min_file_size_kb=min(150.0, cfg.thresholds.min_file_size_kb), logger=log,
                )
                dt_ok, _ = _hmod.download_and_validate_voucher_media(harv_tp, df_new.loc[is_tp_m].reset_index(drop=True))
                if dt_ok is not None and not dt_ok.empty:
                    parts.append(dt_ok)
            if bool((~is_tp_m).any()):
                dn_ok, _ = _hmod.download_and_validate_voucher_media(harv, df_new.loc[~is_tp_m].reset_index(drop=True))
                if dn_ok is not None and not dn_ok.empty:
                    parts.append(dn_ok)
            df_new = _hmod.pd.concat(parts, ignore_index=True) if parts else df_new.iloc[0:0].copy()
        if df_new is not None and not df_new.empty:
            for r_dict in df_new.to_dict(orient="records"):
                rel_img = str(r_dict.get("image_path") or "")
                img_p = (PROJECT_ROOT / rel_img) if rel_img and not Path(rel_img).is_absolute() else Path(rel_img)
                if download_images and not img_p.is_file():
                    continue
                sha = _compute_sha256(img_p) if img_p.is_file() else None
                if sha and sha in existing_sha:
                    img_p.unlink(missing_ok=True)
                    continue
                if sha:
                    existing_sha.add(sha)
                    r_dict["image_sha256"] = sha
                r_dict["data_source"] = "infraspecific_targeted_harvest"
                kept_rows.append(r_dict)

    affected_sp = sorted({str(r.get("species_standardized") or "") for r in kept_rows if r.get("species_standardized")})
    if kept_rows:
        conn = get_db_connection(eff_db, init_schema=True)
        try:
            upsert_vouchers_records(conn, kept_rows)
            reconcile_cross_taxon_exsiccatae_with_db(_hmod.pd.DataFrame(kept_rows), conn)
            reconcile_curated_vouchers_csv_with_db(conn, Path(cfg.paths.curated_vouchers_csv))
        finally:
            conn.close()
        for k_syn, v_syn in (("packera tomentosa", "Packera dubia"), ("senecio tomentosus", "Packera dubia")):
            _hmod._DYNAMIC_SYNONYM_TO_CANONICAL[k_syn] = v_syn
        if download_images:
            curate_sqlite_database(db_path=eff_db, workspace_root=PROJECT_ROOT, prune_old_runs=False)

    from plantmatics.harvest.authority.step01_locus_classicus_topotypes import harvest_missing_locus_classicus_topotypes
    topo_stats = harvest_missing_locus_classicus_topotypes(
        db_path=eff_db, concurrency=min(12, max(1, int(concurrency))), download_images=download_images, logger=log,
    )
    affected_sp = sorted(set(affected_sp) | set(topo_stats.get("affected_species") or ()))
    reg_stats = sync_historical_registry_and_csv(db_path=eff_db, sync_db=True)
    log.info(
        f"[InfraspecificHarvest] Ingested {len(kept_rows)} type/trinomial + {topo_stats.get('n_topotypes_ingested', 0)} topotype vouchers across {len(affected_sp)} species: {affected_sp}"
    )
    return {
        "n_candidates": len(curated_new),
        "n_ingested": len(kept_rows),
        "n_topotypes_ingested": int(topo_stats.get("n_topotypes_ingested", 0)),
        "ingested_topotype_catalogs": list(topo_stats.get("ingested_catalog_numbers") or ()),
        "affected_species": affected_sp,
        **reg_stats,
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    cfg = PipelineConfig.from_yaml()
    p = argparse.ArgumentParser(description="Targeted GBIF/iDigBio/SERNEC harvester for historical infraspecific types & sparse trinomials.")
    p.add_argument("--db", type=Path, default=None, help="Optional SQLite DB path override.")
    p.add_argument("--sparse-threshold", type=int, default=25, help="Minimum active vouchers before skipping non-type trinomial expansion.")
    p.add_argument("--concurrency", type=int, default=resolve_max_workers(default=24, cap=32, cfg=cfg))
    p.add_argument("--download-images", action=argparse.BooleanOptionalAction, default=True)
    args = p.parse_args(list(argv) if argv is not None else None)
    stats = run_targeted_infraspecific_harvest(
        db_path=args.db,
        sparse_threshold=args.sparse_threshold,
        concurrency=args.concurrency,
        download_images=bool(args.download_images),
    )
    print(json.dumps(stats, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
