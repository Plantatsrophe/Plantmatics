"""Native conservation-safe Symbiota / SERNEC Darwin Core Archive (.zip) intake and SQLite hydration."""

from __future__ import annotations

import io
import logging
import math
import re
import sqlite3
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd

from plantmatics.harvest.spatial.coord_hygiene_utils import evaluate_coordinate_centroid_quarantine
from plantmatics.harvest.spatial.epa_ecoregions import infer_regional_group
from plantmatics.harvest.curation.step01_catalog_dedup_utils import resolve_symbiota_prior_physical_determination
from plantmatics.harvest.curation.step01_novel_query_utils import parse_putative_novel_qualifier

DEFAULT_SERNEC_DWCA_DIR = Path("data") / "local_private" / "sernec_dwca"
_VALID_GENERA: Set[str] = {"Packera", "Senecio", "Cineraria"}


def _clean_val(val: Any) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    try:
        if pd.isna(val):
            return ""
    except (TypeError, ValueError):
        pass
    s = re.sub(r"\s+", " ", str(val).strip())
    return "" if s.lower() in {"nan", "none", "null", "na", "n/a"} else s


from plantmatics.core.runtime.io_utils import safe_finite_float as _opt_float


def _opt_int(val: Any) -> Optional[int]:
    fv = _opt_float(val)
    return int(round(fv)) if fv is not None else None


def _read_csv_bytes_resilient(raw: bytes, usecols: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Parse Symbiota DwC-A CSV/TSV bytes handling UTF-8, Windows-1252, and Latin-1 encodings."""
    for enc in ("utf-8-sig", "cp1252", "latin1"):
        try:
            kwargs: Dict[str, Any] = {"low_memory": False, "encoding": enc}
            if usecols is not None:
                kwargs["usecols"] = lambda c: c in set(usecols)
            return pd.read_csv(io.BytesIO(raw), **kwargs)
        except UnicodeDecodeError:
            continue
    kwargs = {"low_memory": False, "encoding": "latin1", "encoding_errors": "replace"}
    if usecols is not None:
        kwargs["usecols"] = lambda c: c in set(usecols)
    return pd.read_csv(io.BytesIO(raw), **kwargs)


def discover_sernec_dwca_bundles(workspace_root: Path, explicit_paths: Optional[Sequence[Path]] = None) -> List[Path]:
    """Return sorted local SERNEC/Symbiota DwC-A `.zip` archives or extracted folders."""
    if explicit_paths:
        return [Path(p) for p in explicit_paths if Path(p).exists()]
    base = Path(workspace_root) / DEFAULT_SERNEC_DWCA_DIR
    if not base.is_dir():
        return []
    found: List[Path] = []
    for p in sorted(base.iterdir()):
        if p.is_file() and p.suffix.lower() == ".zip":
            found.append(p)
        elif p.is_dir() and ((p / "occurrences.csv").is_file() or (p / "occurrence.txt").is_file()):
            found.append(p)
    return found


def _read_dwca_member(source_path: Path, candidates: Sequence[str], usecols: Optional[Sequence[str]] = None) -> pd.DataFrame:
    if source_path.is_dir():
        for name in candidates:
            fp = source_path / name
            if fp.is_file():
                return _read_csv_bytes_resilient(fp.read_bytes(), usecols=usecols)
        return pd.DataFrame()
    with zipfile.ZipFile(source_path, "r") as zf:
        names = {Path(n).name.lower(): n for n in zf.namelist()}
        for cand in candidates:
            hit = names.get(cand.lower())
            if hit:
                return _read_csv_bytes_resilient(zf.read(hit), usecols=usecols)
    return pd.DataFrame()


def _build_multimedia_url_map(mm_df: pd.DataFrame) -> Dict[str, List[Dict[str, str]]]:
    """Map Symbiota `coreid` -> all distinct ordered `StillImage` media dicts (preserving caption/comments)."""
    key_col = "coreid" if (mm_df is not None and "coreid" in mm_df.columns) else ("id" if (mm_df is not None and "id" in mm_df.columns) else None)
    if mm_df is None or mm_df.empty or not key_col:
        return {}
    out: Dict[str, List[Dict[str, str]]] = {}
    seen_by_cid: Dict[str, Set[str]] = {}
    cols = set(mm_df.columns)
    for row in mm_df.to_dict(orient="records"):
        cid = _clean_val(row.get(key_col))
        if not cid: continue
        cand = next((u for c in ("accessURI", "goodQualityAccessURI", "identifier", "thumbnailAccessURI") if c in cols and (u := _clean_val(row.get(c))).startswith(("http://", "https://"))), "")
        if not cand or cand in seen_by_cid.setdefault(cid, set()): continue
        seen_by_cid[cid].add(cand)
        item: Dict[str, str] = {"type": "StillImage", "identifier": cand}
        for mk in ("format", "caption", "comments", "tag"):
            if mk in cols and (mv := _clean_val(row.get(mk))): item[mk] = mv
        out.setdefault(cid, []).append(item)
    return out


def _build_identification_history_maps(
    ident_df: pd.DataFrame,
) -> Tuple[Dict[str, str], Dict[str, List[Dict[str, str]]]]:
    """Map Symbiota `coreid` -> (history_str, structured_rows_list)."""
    if ident_df is None or ident_df.empty:
        return {}, {}
    key_col = "coreid" if "coreid" in ident_df.columns else ("id" if "id" in ident_df.columns else None)
    if not key_col:
        return {}, {}
    buckets: Dict[str, List[str]] = {}
    struct_map: Dict[str, List[Dict[str, str]]] = {}
    for _, row in ident_df.iterrows():
        cid = _clean_val(row.get(key_col))
        if not cid:
            continue
        det, sci = _clean_val(row.get("identifiedBy")), _clean_val(row.get("scientificName"))
        dt, rem = _clean_val(row.get("dateIdentified")), _clean_val(row.get("identificationRemarks"))
        struct_map.setdefault(cid, []).append(
            {"identifiedBy": det, "scientificName": sci, "dateIdentified": dt, "identificationRemarks": rem}
        )
        parts = [p for p in (sci, f"det. {det}" if det else "", dt, rem) if p]
        if parts:
            buckets.setdefault(cid, []).append(" | ".join(parts))
    return {k: "; ".join(v[:12]) for k, v in buckets.items()}, struct_map


def load_sernec_dwca_occurrence_records(
    source_path: Path,
    *,
    require_image: bool = True,
    target_catalog_numbers: Optional[Set[str]] = None,
    logger: Optional[logging.Logger] = None,
) -> List[Dict[str, Any]]:
    """
    Parse a Symbiota/SERNEC DwC-A `.zip` or directory into GBIF-compatible occurrence dicts,
    retaining unredacted coordinates, full-resolution multimedia URLs, determination histories,
    and multi-field `Packera sp. nov.` remarks.
    """
    occ_cols = (
        "id", "institutionCode", "collectionCode", "basisOfRecord", "occurrenceID", "catalogNumber",
        "scientificName", "genus", "specificEpithet", "taxonRank", "identifiedBy", "dateIdentified",
        "identificationRemarks", "taxonRemarks", "identificationQualifier", "acceptedNameUsage",
        "typeStatus", "recordedBy", "recordNumber", "eventDate", "year", "month", "day",
        "occurrenceRemarks", "habitat", "substrate", "informationWithheld", "localitySecurity",
        "country", "countryCode", "stateProvince", "county", "locality", "decimalLatitude",
        "decimalLongitude", "coordinateUncertaintyInMeters", "minimumElevationInMeters",
        "verbatimElevation", "fieldNotes",
    )
    occ_df = _read_dwca_member(source_path, ("occurrences.csv", "occurrence.txt"), usecols=occ_cols)
    if occ_df.empty:
        return []
    mm_df = _read_dwca_member(
        source_path, ("multimedia.csv", "images.csv", "multimedia.txt"),
        usecols=("coreid", "id", "accessURI", "goodQualityAccessURI", "identifier", "thumbnailAccessURI", "format", "caption", "comments", "tag"),
    )
    ident_df = _read_dwca_member(
        source_path, ("identifications.csv", "identification.txt"),
        usecols=("coreid", "id", "identifiedBy", "scientificName", "dateIdentified", "identificationRemarks"),
    )
    mm_map = _build_multimedia_url_map(mm_df)
    hist_map, ident_rows_map = _build_identification_history_maps(ident_df)
    target_up = {c.strip().upper() for c in target_catalog_numbers} if target_catalog_numbers else None

    records: List[Dict[str, Any]] = []
    for _, row in occ_df.iterrows():
        cat = _clean_val(row.get("catalogNumber"))
        if not cat:
            continue
        if target_up is not None and cat.upper() not in target_up:
            continue
        genus = _clean_val(row.get("genus")).capitalize()
        sci = _clean_val(row.get("scientificName"))
        if genus and genus not in _VALID_GENERA:
            if not any(sci.lower().startswith(g.lower()) for g in _VALID_GENERA):
                continue
        cid = _clean_val(row.get("id"))
        media_items = mm_map.get(cid, [])
        if require_image and not media_items:
            continue

        lat_v = _opt_float(row.get("decimalLatitude"))
        lon_v = _opt_float(row.get("decimalLongitude"))
        unc_v = _opt_float(row.get("coordinateUncertaintyInMeters"))
        info_wh = _clean_val(row.get("informationWithheld"))
        loc_sec = _opt_int(row.get("localitySecurity"))
        is_sensitive = int(bool(loc_sec and loc_sec > 0) or bool(info_wh))

        verb_id_by = _clean_val(row.get("identifiedBy"))
        verb_dt_id = _clean_val(row.get("dateIdentified"))
        rec_by = _clean_val(row.get("recordedBy"))
        eff_sci, eff_id_by, eff_dt_id, audit_flag = sci, verb_id_by, verb_dt_id, ""
        rev = resolve_symbiota_prior_physical_determination(
            verb_id_by, verb_dt_id, rec_by, sci, ident_rows_map.get(cid, ())
        )
        if rev is not None:
            eff_sci = rev["scientificName"] or sci
            eff_id_by = rev["identifiedBy"]
            eff_dt_id = rev["dateIdentified"]
            audit_flag = rev["audit_flag"]

        rec: Dict[str, Any] = {
            "key": f"sernec_{cid or cat}", "catalogNumber": cat,
            "institutionCode": _clean_val(row.get("institutionCode")) or "SERNEC",
            "basisOfRecord": _clean_val(row.get("basisOfRecord")) or "PRESERVED_SPECIMEN",
            "occurrenceID": _clean_val(row.get("occurrenceID")), "scientificName": eff_sci,
            "acceptedScientificName": _clean_val(row.get("acceptedNameUsage")),
            "genus": genus, "taxonRank": _clean_val(row.get("taxonRank")),
            "identifiedBy": eff_id_by, "dateIdentified": eff_dt_id,
            "_verbatim_identified_by": verb_id_by, "_date_identified_raw": verb_dt_id,
            "curation_audit_flags": audit_flag,
            "identificationRemarks": _clean_val(row.get("identificationRemarks")),
            "taxonRemarks": _clean_val(row.get("taxonRemarks")),
            "identificationQualifier": _clean_val(row.get("identificationQualifier")),
            "occurrenceRemarks": _clean_val(row.get("occurrenceRemarks")),
            "fieldNotes": _clean_val(row.get("fieldNotes")),
            "typeStatus": _clean_val(row.get("typeStatus")),
            "recordedBy": rec_by, "recordNumber": _clean_val(row.get("recordNumber")),
            "eventDate": _clean_val(row.get("eventDate")),
            "year": _opt_int(row.get("year")), "month": _opt_int(row.get("month")), "day": _opt_int(row.get("day")),
            "habitat": _clean_val(row.get("habitat")),
            "countryCode": _clean_val(row.get("countryCode")) or "US",
            "country": _clean_val(row.get("country")) or "United States",
            "stateProvince": _clean_val(row.get("stateProvince")),
            "county": _clean_val(row.get("county")), "locality": _clean_val(row.get("locality")),
            "decimalLatitude": lat_v, "decimalLongitude": lon_v,
            "coordinateUncertaintyInMeters": unc_v,
            "verbatimIdentificationHistory": hist_map.get(cid, ""),
            "informationWithheld": info_wh, "is_sensitive_locality": is_sensitive,
            "media": list(media_items),
            "_source_bundle": source_path.name,
        }
        records.append(rec)

    if logger:
        logger.info(
            f"Loaded {len(records)} Packera/Senecio records from local SERNEC DwC-A '{source_path.name}' "
            f"(with_gps={sum(r['decimalLatitude'] is not None for r in records)})."
        )
    return records


def hydrate_sqlite_vouchers_from_sernec_dwca(
    db_path: Path,
    workspace_root: Path,
    archive_paths: Optional[Sequence[Path]] = None,
    logger: Optional[logging.Logger] = None,
) -> Dict[str, int]:
    """
    Hydrate missing coordinates, uncertainty, county, locality, and sensitive-locality flags
    onto existing SQLite `vouchers` rows from authorized local SERNEC DwC-A exports without
    discarding existing Step 02 leaf extractions.
    """
    stats = {"archives_read": 0, "coords_hydrated": 0, "counties_hydrated": 0, "novel_tagged": 0}
    db_p = Path(db_path)
    archives = discover_sernec_dwca_bundles(workspace_root, explicit_paths=archive_paths)
    if not db_p.is_file() or not archives:
        return stats

    from plantmatics.harvest.spatial.usda_plants_ranges import load_us_county_spatial_graph

    us_sg = load_us_county_spatial_graph(allow_download=False)
    conn = sqlite3.connect(str(db_p))
    try:
        cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(vouchers)").fetchall()}
        if "is_sensitive_locality" not in cols:
            conn.execute("ALTER TABLE vouchers ADD COLUMN is_sensitive_locality INTEGER DEFAULT 0")
            cols.add("is_sensitive_locality")
        existing = {}
        for row in conn.execute(
            "SELECT catalogNumber, decimalLatitude, decimalLongitude, county, stateProvince, "
            "locality, institutionCode, is_open_or_hybrid_concept, concept_synonymy_status "
            "FROM vouchers"
        ).fetchall():
            cat_s = _clean_val(row[0])
            if cat_s:
                existing[cat_s.upper()] = row
        existing_keys = set(existing.keys())
        if not existing_keys:
            return stats

        for arch in archives:
            stats["archives_read"] += 1
            recs = load_sernec_dwca_occurrence_records(
                arch, require_image=False, target_catalog_numbers=existing_keys, logger=logger
            )
            for rec in recs:
                ck = _clean_val(rec.get("catalogNumber")).upper()
                ex = existing.get(ck)
                if ex is None:
                    continue
                db_cat, db_lat, db_lon, db_cnty, db_st, db_loc, db_inst, db_open, db_cs = ex
                updates: Dict[str, Any] = {}
                if rec.get("verbatimIdentificationHistory") and "verbatim_identification_history" in cols:
                    updates["verbatim_identification_history"] = rec["verbatimIdentificationHistory"]
                if rec.get("_verbatim_identified_by") and "verbatim_identified_by" in cols:
                    updates["verbatim_identified_by"] = rec["_verbatim_identified_by"]
                if rec.get("_date_identified_raw") and "date_identified_raw" in cols:
                    updates["date_identified_raw"] = rec["_date_identified_raw"]

                lat_v, lon_v = rec.get("decimalLatitude"), rec.get("decimalLongitude")
                unc_v = rec.get("coordinateUncertaintyInMeters")
                if (db_lat is None or db_lon is None) and lat_v is not None and lon_v is not None and not (abs(lat_v) < 0.01 and abs(lon_v) < 0.01):
                    is_q, q_reason = evaluate_coordinate_centroid_quarantine(
                        lat=lat_v, lon=lon_v,
                        locality=rec.get("locality") or db_loc or "",
                        habitat=rec.get("habitat") or "",
                        county=rec.get("county") or db_cnty or "",
                        state_prov=rec.get("stateProvince") or db_st or "",
                        uncertainty_m=unc_v, us_spatial_graph=us_sg,
                    )
                    qc_stat = "quarantined_centroid_or_inst" if is_q else ("high_uncertainty_retained" if unc_v is not None and unc_v > 5000.0 else "valid")
                    updates.update({
                        "decimalLatitude": lat_v, "decimalLongitude": lon_v,
                        "georef_qc_status": qc_stat, "is_centroid_or_inst_coord": 1 if is_q else 0,
                        "coord_quarantine_reason": q_reason or "", "is_sensitive_locality": 1,
                        "regional_group": infer_regional_group(
                            lat=lat_v, lon=lon_v, state_province=rec.get("stateProvince") or db_st, county=rec.get("county") or db_cnty
                        ),
                    })
                    if unc_v is not None:
                        updates["coordinateUncertainty"] = unc_v
                    stats["coords_hydrated"] += 1

                if not _clean_val(db_cnty) and _clean_val(rec.get("county")):
                    updates["county"] = _clean_val(rec.get("county"))
                    stats["counties_hydrated"] += 1
                if not _clean_val(db_loc) and _clean_val(rec.get("locality")):
                    updates["locality"] = _clean_val(rec.get("locality"))

                is_nov, _, _ = parse_putative_novel_qualifier(rec)
                if is_nov and str(db_cs or "") != "Putative_Novel_Query":
                    updates["is_open_or_hybrid_concept"] = 1
                    updates["concept_synonymy_status"] = "Putative_Novel_Query"
                    stats["novel_tagged"] += 1

                updates = {k: v for k, v in updates.items() if k in cols}
                if updates:
                    set_sql = ", ".join(f"{k} = ?" for k in updates)
                    conn.execute(
                        f"UPDATE vouchers SET {set_sql} WHERE catalogNumber = ?",
                        (*updates.values(), db_cat),
                    )
        conn.commit()
    finally:
        conn.close()

    if logger:
        logger.info(
            f"SERNEC DwC-A SQLite hydration complete: archives={stats['archives_read']}, "
            f"coords_hydrated={stats['coords_hydrated']}, counties_hydrated={stats['counties_hydrated']}, "
            f"novel_tagged={stats['novel_tagged']}."
        )
    return stats


def run_priority_and_sernec_intake_pass(
    harvester_self: Any,
    is_gbif_mocked: bool,
    current_year: int,
    us_spatial_graph: Dict[str, Any],
    all_curated_records: List[Dict[str, Any]],
    seen_catalog_keys: Set[Tuple[str, str]],
    catalog_to_inst: Dict[str, str],
    seen_gbif_keys: Optional[Set[str]] = None,
) -> Dict[str, int]:
    """Pass 3: fetch priority query/override barcodes via GBIF and merge authorized local SERNEC DwC-A exports."""
    import plantmatics.harvest.intake.harvester as _harv
    from plantmatics.harvest.curation.step01_novel_query_utils import collect_priority_harvest_catalog_numbers

    stats = {"gbif_priority_ingested": 0, "sernec_hydrated": 0, "sernec_ingested": 0}
    counters: Dict[str, int] = {"harvested": 0, "retained": 0, "western_excluded": 0}
    have_cats_up = {str(r.get("catalogNumber") or "").strip().upper() for r in all_curated_records if r.get("catalogNumber")}

    def _ingest_p3(rec: Dict[str, Any]) -> None:
        before_n = len(all_curated_records)
        _harv.ingest_gbif_occurrence_record(
            harvester_self, rec, "Packera", True, current_year,
            us_spatial_graph, all_curated_records, seen_catalog_keys,
            catalog_to_inst, counters, require_type=False, seen_gbif_keys=seen_gbif_keys,
        )
        if len(all_curated_records) > before_n:
            cat_new = str(all_curated_records[-1].get("catalogNumber") or "").strip().upper()
            if cat_new:
                have_cats_up.add(cat_new)

    is_live_gbif = (not is_gbif_mocked) and str(getattr(_harv.occ, "__name__", "")).startswith("pygbif")
    prio_cats = collect_priority_harvest_catalog_numbers(harvester_self.workspace_dir) if is_live_gbif else []
    prio_cats_up = {c.upper() for c in prio_cats}
    if is_live_gbif:
        from plantmatics.harvest.intake.step01_harvester_parallel_fetch import prefetch_priority_gbif_barcodes
        missing_prio = [p_cat for p_cat in prio_cats if p_cat.upper() not in have_cats_up]
        for _p_cat, hits in prefetch_priority_gbif_barcodes(missing_prio, _harv.occ.search):
            for r_hit in hits:
                n0 = len(all_curated_records)
                _ingest_p3(r_hit)
                stats["gbif_priority_ingested"] += max(0, len(all_curated_records) - n0)

    explicit_paths = getattr(harvester_self, "sernec_dwca_paths", None)
    bundles = discover_sernec_dwca_bundles(harvester_self.workspace_dir, explicit_paths=explicit_paths)
    if bundles and (is_live_gbif or explicit_paths):
        raw_taxa = [str(t or "").strip() for t in (getattr(harvester_self, "taxa", None) or [])]
        is_genus_wide = (not raw_taxa) or any(t.lower() == "packera" for t in raw_taxa)
        req_taxa_std = {s for t in raw_taxa if (s := _harv.standardize_packera_taxon(t))}
        by_cat_rec = {
            str(r.get("catalogNumber") or "").strip().upper(): r
            for r in all_curated_records if r.get("catalogNumber")
        }
        for bpath in bundles:
            for srec in load_sernec_dwca_occurrence_records(bpath, require_image=False, logger=harvester_self.logger):
                ck = _clean_val(srec.get("catalogNumber")).upper()
                if not ck:
                    continue
                if ck in by_cat_rec:
                    cur = by_cat_rec[ck]
                    if (cur.get("decimalLatitude") is None or cur.get("decimalLongitude") is None) and srec.get("decimalLatitude") is not None and srec.get("decimalLongitude") is not None:
                        cur["decimalLatitude"], cur["decimalLongitude"] = srec["decimalLatitude"], srec["decimalLongitude"]
                        if srec.get("coordinateUncertaintyInMeters") is not None:
                            cur["coordinateUncertainty"] = srec["coordinateUncertaintyInMeters"]
                        cur["is_sensitive_locality"] = 1
                        stats["sernec_hydrated"] += 1
                    if not _clean_val(cur.get("county")) and _clean_val(srec.get("county")):
                        cur["county"] = _clean_val(srec.get("county"))
                elif srec.get("media"):
                    if not is_genus_wide and ck not in prio_cats_up:
                        sp_s = _harv.standardize_packera_taxon(srec.get("scientificName") or "")
                        if (sp_s not in req_taxa_std) and not parse_putative_novel_qualifier(srec)[0]:
                            continue
                    n0 = len(all_curated_records)
                    _ingest_p3(srec)
                    stats["sernec_ingested"] += max(0, len(all_curated_records) - n0)
    if is_live_gbif or explicit_paths:
        from plantmatics.harvest.authority.step01_locus_classicus_topotypes import fetch_topotype_candidates_for_intake
        for t_rec in fetch_topotype_candidates_for_intake(
            harvester_self.workspace_dir, getattr(harvester_self, "taxa", None),
            is_live_gbif=is_live_gbif, explicit_sernec_paths=explicit_paths,
            existing_cats_up=have_cats_up, logger=harvester_self.logger,
        ):
            n0 = len(all_curated_records)
            _ingest_p3(t_rec)
            stats["topotype_ingested"] = stats.get("topotype_ingested", 0) + max(0, len(all_curated_records) - n0)
    return stats

