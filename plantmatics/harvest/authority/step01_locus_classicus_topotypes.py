"""Targeted locus classicus topotype specs, vectorized filtering, cohort preservation, and multi-portal harvesting."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv, datetime, hashlib, json, logging, math, re
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple
from urllib import parse as _uparse
import numpy as np
import pandas as pd

from plantmatics.core.config.config import PROJECT_ROOT, PipelineConfig, resolve_max_workers
from plantmatics.harvest.spatial.coord_hygiene_utils import _US_STATE_ABBR_TO_FULL
from plantmatics.core.db.store.db import get_db_connection, reconcile_curated_vouchers_csv_with_db, resolve_db_path, upsert_vouchers_records
from plantmatics.core.runtime.io_utils import clean_scalar_text, default_http_get, safe_finite_float, to_text
from plantmatics.harvest.curation.step01_catalog_dedup_utils import canonicalize_voucher_catalog_number
from plantmatics.harvest.authority.step01_concept_authority_utils import _KNOWN_HOMOTYPIC_PAIRS, _norm_county, _norm_state
from plantmatics.harvest.authority.step01_determiner_surnames import classify_nomenclatural_type_rank
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import haversine_distances_meters_vec
from plantmatics.harvest.intake.step01_sernec_dwca_intake import discover_sernec_dwca_bundles, load_sernec_dwca_occurrence_records

_USER_AGENT = "Plantmatics-TopotypeHarvester/1.0 (UNC-Chapel Hill Herbarium)"
_SPEC_CACHE: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {}
_CA_PROV_ABBR_TO_TITLE: Dict[str, str] = {
    "AB": "Alberta", "BC": "British Columbia", "MB": "Manitoba", "NB": "New Brunswick", "NL": "Newfoundland and Labrador",
    "NS": "Nova Scotia", "NT": "Northwest Territories", "NU": "Nunavut", "ON": "Ontario", "PE": "Prince Edward Island",
    "QC": "Quebec", "SK": "Saskatchewan", "YT": "Yukon",
}
_STATE_ABBR_TO_TITLE: Dict[str, str] = {**{k.upper(): v.title() for k, v in _US_STATE_ABBR_TO_FULL.items() if len(k) == 2}, **_CA_PROV_ABBR_TO_TITLE}

def _norm_st_lc(raw: Any) -> str:
    s = clean_scalar_text(raw).lower()
    if s in {"newfoundland & labrador", "newfoundland and labrador", "labrador", "newfoundland"}: return "NL"
    if s in {"québec", "quebec province", "québec (prov.)"}: return "QC"
    return _norm_state(raw)

def _split_sc(raw: Any) -> Tuple[str, ...]:
    return tuple(tok.strip() for tok in clean_scalar_text(raw).split(";") if tok.strip())

def _build_kw_re(keywords: Sequence[str]) -> Optional[re.Pattern[str]]:
    parts: List[str] = []
    for kw in keywords:
        tok = clean_scalar_text(kw).lower()
        if tok == "granite": parts.append(r"\bgranit[a-z]*\b")
        elif tok in {"flatrock", "flat-rock"}: parts.append(r"\bflat[\s-]*rock[s]?\b")
        elif tok in {"forty acre rock", "40 acre rock"}: parts.append(r"\b(?:forty|40)[\s-]+acres?[\s-]+rock\b")
        elif tok and (words := [re.escape(w) for w in re.split(r"[\s-]+", tok) if w]): parts.append(r"\b" + r"[\s-]+".join(words) + r"\b")
    return re.compile("|".join(dict.fromkeys(parts)), re.IGNORECASE) if parts else None

def load_curated_locus_classicus_specs(workspace_root: Optional[Path] = None) -> Dict[str, Dict[str, Any]]:
    """Load structured locus classicus topotype specs from flat `data/taxonomy/curated_locus_classicus.csv`."""
    base = Path(workspace_root) if workspace_root is not None else PROJECT_ROOT
    csv_p = base / "data" / "taxonomy" / "curated_locus_classicus.csv"
    if not csv_p.is_file() and base.resolve() != PROJECT_ROOT.resolve():
        csv_p = PROJECT_ROOT / "data" / "taxonomy" / "curated_locus_classicus.csv"
    if not csv_p.is_file(): return {}
    ck = (str(csv_p.resolve()), csv_p.stat().st_mtime_ns)
    if ck in _SPEC_CACHE: return {k: dict(v) for k, v in _SPEC_CACHE[ck].items()}
    specs: Dict[str, Dict[str, Any]] = {}
    with csv_p.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if not (sp := clean_scalar_text(row.get("species_standardized"))): continue
            st = _norm_st_lc(row.get("locus_classicus_state"))
            excl = tuple((_norm_st_lc(a), _norm_county(b)) for it in _split_sc(row.get("exclude_false_localities")) if ":" in it for a, b in [it.split(":", 1)] if _norm_st_lc(a) and _norm_county(b))
            ctry = clean_scalar_text(row.get("locus_classicus_country")).upper() or ("CA" if st in _CA_PROV_ABBR_TO_TITLE else "US")
            specs[sp] = {
                "species_standardized": sp, "locus_classicus_text": clean_scalar_text(row.get("locus_classicus_text")), "topotype_note": clean_scalar_text(row.get("topotype_note")),
                "locus_classicus_country": ctry, "locus_classicus_state": st, "locus_classicus_state_full": _STATE_ABBR_TO_TITLE.get(st, st),
                "locus_classicus_counties": tuple(_norm_county(c) for c in _split_sc(row.get("locus_classicus_counties")) if _norm_county(c)),
                "locus_classicus_lat": safe_finite_float(row.get("locus_classicus_lat")), "locus_classicus_lon": safe_finite_float(row.get("locus_classicus_lon")),
                "core_radius_km": safe_finite_float(row.get("core_radius_km"), positive_only=True) or 10.0,
                "locus_classicus_radius_km": safe_finite_float(row.get("locus_classicus_radius_km"), positive_only=True) or 28.0,
                "query_synonyms": tuple(dict.fromkeys([sp, *_split_sc(row.get("query_synonyms"))])),
                "locality_keywords": tuple(k.lower() for k in _split_sc(row.get("locality_keywords"))),
                "substrate_keywords": tuple(k.lower() for k in _split_sc(row.get("substrate_keywords"))), "exclude_false_localities": excl,
            }
    _SPEC_CACHE[ck] = specs
    return {k: dict(v) for k, v in specs.items()}

def _bool_col(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns: return pd.Series(False, index=df.index, dtype=bool)
    s = df[col]
    return s.fillna(False).astype(bool) if pd.api.types.is_bool_dtype(s) else s.fillna("").astype(str).str.strip().str.lower().isin({"1", "1.0", "true", "t", "yes"})

def _str_col(df: pd.DataFrame, col: str) -> pd.Series:
    return df[col].fillna("").astype(str).str.strip() if col in df.columns else pd.Series("", index=df.index, dtype=object)

def evaluate_locus_classicus_topotype_mask(df: pd.DataFrame, workspace_root: Optional[Path] = None, allowed_tiers: Optional[Sequence[str]] = None) -> pd.Series:
    """Vectorized topotype classifier excluding types, centroids, open/hybrid rows, >10 km uncertainty, and false localities."""
    if df is None or df.empty: return pd.Series(False, index=(df.index if df is not None else None), dtype=bool)
    f_ser = pd.Series(False, index=df.index, dtype=bool)
    specs = load_curated_locus_classicus_specs(workspace_root=workspace_root)
    sp_col = next((c for c in ("species_standardized", "_species", "scientificName", "species_raw", "taxon") if c in df.columns), None)
    if not specs or sp_col is None: return f_ser.copy()
    sp_low = _str_col(df, sp_col).str.replace(r"\s+", " ", regex=True).str.lower()
    is_type = _bool_col(df, "_is_type") | _bool_col(df, "is_type_specimen")
    for tc in ("type_status", "typeStatus"):
        if tc in df.columns: is_type |= df[tc].map(lambda t: classify_nomenclatural_type_rank(t)[0] >= 1)
    is_cent = _bool_col(df, "is_centroid_or_inst_coord") | _bool_col(df, "_is_centroid")
    if "coord_quarantine_reason" in df.columns: is_cent |= ~_str_col(df, "coord_quarantine_reason").str.lower().isin({"", "none", "nan", "na", "false", "0", "clean", "ok", "pass"})
    if "georef_qc_status" in df.columns: is_cent |= _str_col(df, "georef_qc_status").str.lower().str.contains("centroid|inst|uncertain_coord|quarantine", regex=True)
    t_col = "determiner_tier" if "determiner_tier" in df.columns else ("_auth_tier" if "_auth_tier" in df.columns else None)
    tier_low = _str_col(df, t_col).str.lower() if t_col else pd.Series("", index=df.index)
    is_open = _bool_col(df, "is_open_or_hybrid_concept") | tier_low.str.contains("passive_open", regex=False)
    if "concept_synonymy_status" in df.columns: is_open |= _str_col(df, "concept_synonymy_status").isin({"Open_Nomenclature", "Hybrid_Formula", "Putative_Novel_Query"})
    unc_c = next((c for c in ("coordinateUncertainty", "coordinateUncertaintyInMeters") if c in df.columns), None)
    unc_v = pd.to_numeric(df[unc_c], errors="coerce") if unc_c else pd.Series(np.nan, index=df.index)
    base_ok = (~is_type) & (~is_cent) & (~is_open) & ~(unc_v.notna() & np.isfinite(unc_v) & (unc_v > 10000.0))
    if allowed_tiers is not None: base_ok &= tier_low.isin({str(t).strip().lower() for t in allowed_tiers if str(t).strip()})
    if not bool(base_ok.any()): return f_ser.copy()

    st_norm, cnty_norm = _str_col(df, "stateProvince").map(_norm_st_lc), _str_col(df, "county").map(_norm_county)
    txt_cols = [c for c in ("locality", "habitat", "_raw_locality", "_raw_habitat", "substrate") if c in df.columns]
    loc_hab = df[txt_cols].fillna("").astype(str).agg(" ".join, axis=1).str.lower() if txt_cols else pd.Series("", index=df.index)
    lat_c = next((c for c in ("decimalLatitude", "latitude", "lat") if c in df.columns), None)
    lon_c = next((c for c in ("decimalLongitude", "longitude", "lon") if c in df.columns), None)
    lat_v, lon_v = (pd.to_numeric(df[lat_c], errors="coerce") if lat_c else pd.Series(np.nan, index=df.index)), (pd.to_numeric(df[lon_c], errors="coerce") if lon_c else pd.Series(np.nan, index=df.index))
    has_geo = lat_v.notna() & lon_v.notna() & np.isfinite(lat_v) & np.isfinite(lon_v)
    lith_v = pd.to_numeric(df["lithic_outcrop_index"], errors="coerce") if "lithic_outcrop_index" in df.columns else pd.Series(np.nan, index=df.index)
    has_lith, result = _bool_col(df, "is_rock_outcrop") | (lith_v.notna() & np.isfinite(lith_v) & (lith_v >= 0.35)), f_ser.copy()
    for sp_name, spec in specs.items():
        sp_keys = {sp_name.lower(), *(s.lower() for s in spec["query_synonyms"])}
        sp_m = base_ok & (sp_low.isin(sp_keys) | sp_low.str.startswith(sp_name.lower() + " "))
        for ex_st, ex_cnty in spec["exclude_false_localities"]:
            sp_m &= ~((st_norm == ex_st) & ((cnty_norm == ex_cnty) | loc_hab.str.contains(rf"\b{re.escape(ex_cnty)}\b", regex=True)))
        if not bool(sp_m.any()): continue
        loc_re, sub_re = _build_kw_re(spec["locality_keywords"]), _build_kw_re(spec["substrate_keywords"])
        loc_hit, sub_hit = (loc_hab.str.contains(loc_re, regex=True) if loc_re else f_ser), (loc_hab.str.contains(sub_re, regex=True) if sub_re else f_ser)
        lc_st, lc_cnties = spec["locus_classicus_state"], set(spec["locus_classicus_counties"])
        st_geo_ok = ((st_norm == "") | (st_norm == lc_st)) if lc_st else ~f_ser
        st_strict = (st_norm == lc_st) if lc_st else ~f_ser
        c_re = re.compile(r"\b(?:" + "|".join(re.escape(c) for c in sorted(lc_cnties)) + r")\b", re.IGNORECASE) if lc_cnties else None
        in_cnty = (cnty_norm.isin(lc_cnties) | ((cnty_norm == "") & loc_hab.str.contains(c_re, regex=True))) if c_re else ~f_ser
        crit_a, geo_m = f_ser, sp_m & has_geo & st_geo_ok
        if spec["locus_classicus_lat"] is not None and spec["locus_classicus_lon"] is not None and bool(geo_m.any()):
            d_km = pd.Series(np.inf, index=df.index, dtype=float)
            d_km.loc[geo_m] = haversine_distances_meters_vec(spec["locus_classicus_lat"], spec["locus_classicus_lon"], lat_v.loc[geo_m].to_numpy(float), lon_v.loc[geo_m].to_numpy(float)) * 0.001
            crit_a = geo_m & ((d_km <= float(spec["core_radius_km"])) | ((d_km <= float(spec["locus_classicus_radius_km"])) & (loc_hit | sub_hit | has_lith)))
        crit_b = sp_m & st_strict & in_cnty & (((~has_geo) & (loc_hit | sub_hit)) | (has_geo & loc_hit))
        result |= sp_m & (crit_a | crit_b)
    return result


def resolve_preserved_cohort_catalog_numbers(subset_df: pd.DataFrame, g1_dna_cats_up: Set[str], novel_species_label: str, workspace_root: Optional[Path] = None) -> Optional[List[str]]:
    """Union G1 DNA, putative novel queries, and verified locus classicus topotypes for spatial-thinning preservation."""
    if subset_df is None or subset_df.empty or "catalogNumber" not in subset_df.columns: return None
    cats = _str_col(subset_df, "catalogNumber")
    keep = cats.str.upper().isin({str(c).strip().upper() for c in g1_dna_cats_up}) if g1_dna_cats_up else pd.Series(False, index=subset_df.index, dtype=bool)
    if "species_standardized" in subset_df.columns and novel_species_label: keep |= subset_df["species_standardized"].eq(novel_species_label)
    keep |= evaluate_locus_classicus_topotype_mask(subset_df, workspace_root=workspace_root, allowed_tiers=None)
    return sorted({c for c in cats.loc[keep] if c}) or None

def _is_homotypic_primary_row(row: Mapping[str, Any], sp: str) -> bool:
    if classify_nomenclatural_type_rank(row.get("type_status"))[0] != 2 or clean_scalar_text(row.get("concept_synonymy_status")) in {"Heterotypic_Synonym", "Open_Nomenclature", "Hybrid_Formula", "Infraspecific_Taxon"}:
        return False
    bas, sp_l = clean_scalar_text(row.get("typified_basionym") or row.get("species_raw") or row.get("scientificName")).lower(), sp.lower()
    if not bas or bas.startswith(sp_l) or (" ".join(bas.split()[:2]), sp_l) in _KNOWN_HOMOTYPIC_PAIRS: return True
    toks, sp_ep = bas.split(), sp_l.split()[-1]
    return bool(len(toks) >= 2 and min(len(toks[1]), len(sp_ep)) >= 4 and toks[1][:4] == sp_ep[:4] and " var." not in bas and " subsp." not in bas)

def _record_passes_prefilter(rec: Mapping[str, Any], spec: Mapping[str, Any], require_geo_or_kw: bool = True) -> bool:
    st_n, cnty_n = _norm_st_lc(rec.get("stateProvince")), _norm_county(rec.get("county"))
    txt = " ".join(clean_scalar_text(rec.get(k)) for k in ("locality", "verbatimLocality", "habitat", "substrate")).lower()
    if any(st_n == es and (cnty_n == ec or re.search(rf"\b{re.escape(ec)}\b", txt)) for es, ec in spec["exclude_false_localities"]): return False
    if spec["locus_classicus_state"] and st_n and st_n != spec["locus_classicus_state"]: return False
    if not require_geo_or_kw: return True
    lat_v, lon_v = safe_finite_float(rec.get("decimalLatitude")), safe_finite_float(rec.get("decimalLongitude"))
    if lat_v is not None and lon_v is not None and spec["locus_classicus_lat"] is not None and spec["locus_classicus_lon"] is not None:
        if float(haversine_distances_meters_vec(spec["locus_classicus_lat"], spec["locus_classicus_lon"], np.array([lat_v]), np.array([lon_v]))[0]) * 0.001 <= float(spec["locus_classicus_radius_km"]) * 1.1:
            return True
    if cnty_n and cnty_n in set(spec["locus_classicus_counties"]): return True
    return bool((loc_re := _build_kw_re(spec["locality_keywords"])) and loc_re.search(txt))

def _query_gbif_topotypes(syn: str, spec: Mapping[str, Any], *, ungeoref: bool) -> List[Dict[str, Any]]:
    params: Dict[str, Any] = {"scientificName": syn, "basisOfRecord": "PRESERVED_SPECIMEN", "mediaType": "StillImage", "country": spec.get("locus_classicus_country") or "US", "limit": 300}
    if ungeoref:
        params["hasCoordinate"] = "false"
        if spec["locus_classicus_state_full"]: params["stateProvince"] = spec["locus_classicus_state_full"]
    else:
        lat0, lon0 = spec["locus_classicus_lat"], spec["locus_classicus_lon"]
        if lat0 is None or lon0 is None: return []
        r_km = float(spec["locus_classicus_radius_km"]) * 1.05
        dlat, dlon = max(0.05, r_km / 111.0), max(0.05, r_km / max(10.0, 111.0 * math.cos(math.radians(lat0))))
        params.update({"decimalLatitude": f"{lat0 - dlat:.4f},{lat0 + dlat:.4f}", "decimalLongitude": f"{lon0 - dlon:.4f},{lon0 + dlon:.4f}"})
    out: List[Dict[str, Any]] = []
    for off in (0, 300):
        try: payload = json.loads(to_text(default_http_get(f"https://api.gbif.org/v1/occurrence/search?{_uparse.urlencode({**params, 'offset': off})}", timeout=20.0, user_agent=_USER_AGENT)) or "{}")
        except Exception: break
        page = payload.get("results") if isinstance(payload, Mapping) else []
        for rec in page or ():
            if isinstance(rec, dict) and _record_passes_prefilter(rec, spec, require_geo_or_kw=ungeoref):
                rec.setdefault("verbatimScientificName", syn); out.append(rec)
        if not page or len(page) < 300 or bool(payload.get("endOfRecords")): break
    return out

def _query_idigbio_topotypes(syn: str, spec: Mapping[str, Any]) -> List[Dict[str, Any]]:
    rq = {"scientificname": syn.lower(), "hasImage": True, **({"stateprovince": spec["locus_classicus_state_full"].lower()} if spec["locus_classicus_state_full"] else {})}
    try: payload = json.loads(to_text(default_http_get("https://search.idigbio.org/v2/search/records", timeout=20.0, user_agent=_USER_AGENT, headers={"Accept": "application/json", "Content-Type": "application/json"}, data=json.dumps({"rq": rq, "limit": 500}).encode("utf-8"))) or "{}")
    except Exception: return []
    out: List[Dict[str, Any]] = []
    for it in (payload.get("items") if isinstance(payload, Mapping) else []) or ():
        if not isinstance(it, Mapping) or not (m_ids := (it.get("indexTerms") or {}).get("mediarecords") or []): continue
        idx, dwc = it.get("indexTerms") or {}, it.get("data") or {}
        gp, sci_v = (idx.get("geopoint") if isinstance(idx.get("geopoint"), Mapping) else {}), str(dwc.get("dwc:scientificName") or idx.get("scientificname") or syn)
        rec = {
            "key": f"idigbio_{it.get('uuid', '')}", "institutionCode": dwc.get("dwc:institutionCode") or idx.get("institutioncode"), "catalogNumber": dwc.get("dwc:catalogNumber") or idx.get("catalognumber"),
            "scientificName": sci_v, "verbatimScientificName": sci_v, "recordedBy": dwc.get("dwc:recordedBy") or idx.get("collector"), "recordNumber": dwc.get("dwc:recordNumber") or idx.get("recordnumber"),
            "identifiedBy": dwc.get("dwc:identifiedBy"), "dateIdentified": dwc.get("dwc:dateIdentified"), "typeStatus": dwc.get("dwc:typeStatus") or idx.get("typestatus"), "countryCode": "US",
            "stateProvince": dwc.get("dwc:stateProvince") or idx.get("stateprovince"), "county": dwc.get("dwc:county") or idx.get("county"), "locality": dwc.get("dwc:locality") or idx.get("locality"),
            "habitat": dwc.get("dwc:habitat") or "", "decimalLatitude": gp.get("lat") if gp.get("lat") is not None else dwc.get("dwc:decimalLatitude"), "decimalLongitude": gp.get("lon") if gp.get("lon") is not None else dwc.get("dwc:decimalLongitude"),
            "coordinateUncertaintyInMeters": dwc.get("dwc:coordinateUncertaintyInMeters"), "eventDate": dwc.get("dwc:eventDate") or idx.get("datecollected"), "year": dwc.get("dwc:year"),
            "month": dwc.get("dwc:month"), "day": dwc.get("dwc:day"), "media": [{"type": "StillImage", "format": "image/jpeg", "identifier": f"https://api.idigbio.org/v2/media/{m_ids[0]}?size=fullsize"}],
        }
        if _record_passes_prefilter(rec, spec, require_geo_or_kw=True): out.append(rec)
    return out

def _select_active_specs(workspace_root: Path, target_taxa: Optional[Sequence[str]]) -> Dict[str, Dict[str, Any]]:
    import plantmatics.harvest.intake.harvester as _hmod
    specs, raw_t = load_curated_locus_classicus_specs(workspace_root=workspace_root), [clean_scalar_text(t) for t in (target_taxa or ()) if clean_scalar_text(t)]
    if not raw_t or any(t.lower() == "packera" for t in raw_t): return specs
    syn_to_sp = {s.lower(): sp for sp, sc in specs.items() for s in sc["query_synonyms"]}
    req = {syn_to_sp.get(t.lower()) or syn_to_sp.get((_hmod.standardize_packera_taxon(t) or t).lower()) or (_hmod.standardize_packera_taxon(t) or t) for t in raw_t}
    return {sp: sc for sp, sc in specs.items() if sp in req}

def _collect_portal_and_sernec_hits(active_specs: Dict[str, Dict[str, Any]], *, ws_root: Path, concurrency: int, run_remote: bool, explicit_sernec_paths: Optional[Sequence[Path]] = None, logger: Optional[logging.Logger] = None) -> List[Tuple[str, Dict[str, Any]]]:
    import plantmatics.harvest.intake.harvester as _hmod
    hits: List[Tuple[str, Dict[str, Any]]] = []
    if run_remote:
        jobs = [(k, sp, syn, sc) for sp, sc in sorted(active_specs.items()) for syn in sc["query_synonyms"] for k in ("gbif_bbox", "gbif_ungeo", "idigbio")]
        _run_job = lambda j: [(j[1], r) for r in (_query_idigbio_topotypes(j[2], j[3]) if j[0] == "idigbio" else _query_gbif_topotypes(j[2], j[3], ungeoref=(j[0] == "gbif_ungeo")))]
        is_mock = hasattr(default_http_get, "assert_called") or hasattr(default_http_get, "_mock_name")
        eff_w = 1 if is_mock else min(max(1, int(concurrency)), resolve_max_workers(default=8, cap=12), max(1, len(jobs)))
        if eff_w > 1 and len(jobs) > 1:
            with ThreadPoolExecutor(max_workers=eff_w) as pool:
                for chunk in pool.map(_run_job, jobs): hits.extend(chunk)
        else:
            for j in jobs: hits.extend(_run_job(j))
    syn_map = {s.lower(): sp for sp, sc in active_specs.items() for s in sc["query_synonyms"]}
    for bp in discover_sernec_dwca_bundles(ws_root, explicit_paths=explicit_sernec_paths):
        for sr in load_sernec_dwca_occurrence_records(bp, require_image=True, logger=logger):
            sci = clean_scalar_text(sr.get("scientificName") or sr.get("acceptedScientificName"))
            sp_h = _hmod.standardize_packera_taxon(sci)
            sp_h = sp_h if sp_h in active_specs else syn_map.get(" ".join(sci.lower().split()[:2]))
            if sp_h in active_specs and _record_passes_prefilter(sr, active_specs[sp_h], require_geo_or_kw=True): hits.append((sp_h, sr))
    return hits

def fetch_topotype_candidates_for_intake(workspace_root: Path, target_taxa: Optional[Sequence[str]], *, is_live_gbif: bool, explicit_sernec_paths: Optional[Sequence[Path]] = None, existing_cats_up: Optional[Set[str]] = None, logger: Optional[logging.Logger] = None) -> List[Dict[str, Any]]:
    """Return unharvested locus classicus topotype occurrence dicts for Step 01 Pass 3 intake."""
    if not (active := _select_active_specs(Path(workspace_root), target_taxa)): return []
    have, out = set(existing_cats_up or ()), []
    for sp, rec in _collect_portal_and_sernec_hits(active, ws_root=Path(workspace_root), concurrency=8, run_remote=is_live_gbif, explicit_sernec_paths=explicit_sernec_paths, logger=logger):
        ck = canonicalize_voucher_catalog_number(rec.get("catalogNumber"), rec.get("institutionCode")).upper()
        if ck and ck in have: continue
        if ck: have.add(ck)
        rec["acceptedScientificName"], rec["species"] = sp, sp; out.append(rec)
    return out

def harvest_missing_locus_classicus_topotypes(*, db_path: Optional[Path] = None, target_taxa: Optional[Sequence[str]] = None, min_topotypes: int = 12, concurrency: int = 12, download_images: bool = True, workspace_root: Optional[Path] = None, logger: Optional[logging.Logger] = None) -> Dict[str, Any]:
    """Harvest verified locus classicus topotypes for curated taxa lacking a digitized homotypic primary type."""
    import plantmatics.harvest.intake.harvester as _hmod
    from plantmatics.harvest.authority.taxonomy_authority import apply_corpus_authority_tiers, reconcile_cross_taxon_exsiccatae_with_db, setup_logger, stratify_duplicates
    from plantmatics.harvest.spatial.usda_plants_ranges import load_us_county_spatial_graph
    from plantmatics.harvest.curation.curate_and_harden_sqlite_db import curate_sqlite_database

    ws_root, cfg = (Path(workspace_root).resolve() if workspace_root is not None else PROJECT_ROOT), PipelineConfig.from_yaml()
    log = logger or setup_logger(log_file_path=Path(cfg.paths.summary_log), verbose=False)
    selected, eff_db, needed, skipped = _select_active_specs(ws_root, target_taxa), resolve_db_path(db_path, workspace_root=ws_root), {}, {}
    conn = get_db_connection(eff_db, init_schema=True, workspace_root=ws_root)
    try:
        existing_cats = {str(r[0]).strip().upper() for r in conn.execute("SELECT catalogNumber FROM vouchers;").fetchall() if r[0]}
        existing_sha = {str(r[0]) for r in conn.execute("SELECT image_sha256 FROM vouchers WHERE COALESCE(image_sha256, '') != '';").fetchall()}
        basal_cats: Set[str] = set()
        if "extracted_leaves" in {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}:
            el_c = {str(r[1]) for r in conn.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
            if "contour_xy_json" in el_c:
                z_f = " AND LOWER(COALESCE(leaf_zone, 'basal')) = 'basal'" if "leaf_zone" in el_c else ""
                basal_cats = {str(r[0]).strip().upper() for r in conn.execute(f"SELECT DISTINCT catalogNumber FROM extracted_leaves WHERE COALESCE(contour_xy_json, '') != ''{z_f};").fetchall() if r[0]}
        for sp, sc in selected.items():
            sp_df = pd.read_sql_query("SELECT * FROM vouchers WHERE species_standardized = ?;", conn, params=(sp,))
            has_homo = any(_is_homotypic_primary_row(r, sp) and str(r.get("catalogNumber") or "").strip().upper() in basal_cats for r in sp_df.to_dict(orient="records"))
            tm = evaluate_locus_classicus_topotype_mask(sp_df, workspace_root=ws_root, allowed_tiers=None)
            prim = (~_str_col(sp_df, "is_primary_duplicate").str.lower().isin({"0", "0.0", "false", "f", "no"})) if "is_primary_duplicate" in sp_df.columns else pd.Series(True, index=sp_df.index, dtype=bool)
            n_t, has_core = int((tm & prim).sum()), True
            if int(tm.sum()) > 0 and (sc["locus_classicus_lat"] is not None or sc["locus_classicus_counties"]):
                sub_t, c0 = sp_df.loc[tm], (sc["locus_classicus_counties"][0] if sc["locus_classicus_counties"] else "")
                in_c0, in_r0 = (bool((_str_col(sub_t, "county").map(_norm_county) == c0).any()) if c0 else bool((_str_col(sub_t, "stateProvince").map(_norm_st_lc) == sc["locus_classicus_state"]).any())), False
                if sc["locus_classicus_lat"] is not None and sc["locus_classicus_lon"] is not None:
                    la, lo = pd.to_numeric(sub_t.get("decimalLatitude"), errors="coerce"), pd.to_numeric(sub_t.get("decimalLongitude"), errors="coerce")
                    g = la.notna() & lo.notna() & np.isfinite(la) & np.isfinite(lo)
                    if bool(g.any()): in_r0 = bool((haversine_distances_meters_vec(sc["locus_classicus_lat"], sc["locus_classicus_lon"], la.loc[g].to_numpy(float), lo.loc[g].to_numpy(float)) * 0.001 <= float(sc["core_radius_km"])).any())
                has_core = in_c0 or in_r0
            if has_homo or (n_t >= int(min_topotypes) and has_core): skipped[sp] = {"reason": "homotypic_primary_type_present" if has_homo else "min_topotypes_met", "existing_topotypes": n_t}
            else: needed[sp] = sc
    finally: conn.close()
    empty_res = {"n_candidates": 0, "n_topotypes_ingested": 0, "n_ingested": 0, "ingested_catalog_numbers": [], "affected_species": [], "skipped_taxa": skipped}
    if not needed: return empty_res
    raw_hits = _collect_portal_and_sernec_hits(needed, ws_root=ws_root, concurrency=concurrency, run_remote=True, logger=log)
    raw_dir, out_csv = ((ws_root / "data" / "raw_vouchers") if workspace_root is not None else Path(cfg.paths.raw_vouchers_dir)), ((ws_root / "data" / "tables" / "curated_vouchers.csv") if workspace_root is not None else Path(cfg.paths.curated_vouchers_csv))
    harv = _hmod.VoucherHarvester(
        taxa=list(needed.keys()), geographic_scope="north_america", exclude_western=False, include_western=True, countries=["US", "CA"], expand_synonyms=False,
        concurrency=concurrency, raw_dir=raw_dir, output_csv=out_csv, workspace_dir=ws_root, db_path=eff_db, usda_county_filter=False, include_ungeoreferenced_state_vouchers=True,
        min_megapixels=cfg.thresholds.min_megapixels, min_file_size_kb=cfg.thresholds.min_file_size_kb, check_sharpness=cfg.harvesting.check_sharpness, min_sharpness=cfg.thresholds.min_sharpness_laplacian, logger=log,
    )
    try: us_graph = load_us_county_spatial_graph(allow_download=False)
    except Exception: us_graph = {}
    curated_new, seen_ck, seen_gbif, cat_inst, counters, cur_yr = [], set(), set(), {}, {"harvested": 0, "retained": 0}, datetime.date.today().year + 1
    for sp, rec in raw_hits:
        cg = canonicalize_voucher_catalog_number(rec.get("catalogNumber"), rec.get("institutionCode")).upper()
        if cg and cg in existing_cats: continue
        rc, pre_n = {**rec, "acceptedScientificName": sp, "species": sp}, len(curated_new)
        _hmod.ingest_gbif_occurrence_record(harv, rc, sp, False, cur_yr, us_graph, curated_new, seen_ck, cat_inst, counters, require_type=False, seen_gbif_keys=seen_gbif)
        if len(curated_new) > pre_n:
            add = curated_new[-1]; cc = canonicalize_voucher_catalog_number(add.get("catalogNumber"), add.get("institutionCode"))
            if not cc or cc.upper() in existing_cats: curated_new.pop(); continue
            add["catalogNumber"], add["image_path"], add["species_standardized"], add["scientificName"] = cc, f"data/raw_vouchers/{cc}.webp", sp, sp
            existing_cats.add(cc.upper())
    if not curated_new: return empty_res
    df_new = pd.DataFrame(curated_new)
    df_new = df_new.loc[evaluate_locus_classicus_topotype_mask(df_new, workspace_root=ws_root, allowed_tiers=None)].reset_index(drop=True)
    if df_new.empty: return {**empty_res, "n_candidates": len(curated_new)}
    df_new = stratify_duplicates(apply_corpus_authority_tiers(df_new), home_herbarium=cfg.harvesting.home_herbarium)
    if download_images:
        df_new, _ = _hmod.download_and_validate_voucher_media(harv, df_new)
        if df_new is None or df_new.empty: return {**empty_res, "n_candidates": len(curated_new)}
    kept_rows: List[Dict[str, Any]] = []
    for rd in df_new.to_dict(orient="records"):
        rel = str(rd.get("image_path") or ""); ip = (ws_root / rel) if rel and not Path(rel).is_absolute() else Path(rel)
        if download_images and not ip.is_file(): continue
        sha = hashlib.sha256(ip.read_bytes()).hexdigest() if ip.is_file() else None
        if sha and sha in existing_sha: ip.unlink(missing_ok=True); continue
        if sha: existing_sha.add(sha); rd["image_sha256"] = sha
        rd["data_source"] = "locus_classicus_topotype_harvest"; kept_rows.append(rd)
    aff_sp = sorted({str(r.get("species_standardized") or "") for r in kept_rows if r.get("species_standardized")})
    if kept_rows:
        conn = get_db_connection(eff_db, init_schema=True, workspace_root=ws_root)
        try: upsert_vouchers_records(conn, kept_rows); reconcile_cross_taxon_exsiccatae_with_db(pd.DataFrame(kept_rows), conn); reconcile_curated_vouchers_csv_with_db(conn, out_csv)
        finally: conn.close()
        if download_images: curate_sqlite_database(db_path=eff_db, workspace_root=ws_root, prune_old_runs=False)
    cats_out = sorted(str(r["catalogNumber"]) for r in kept_rows)
    log.info(f"[TopotypeHarvest] Ingested {len(kept_rows)} locus classicus topotypes across {aff_sp}: {cats_out}")
    return {"n_candidates": len(curated_new), "n_topotypes_ingested": len(kept_rows), "n_ingested": len(kept_rows), "ingested_catalog_numbers": cats_out, "affected_species": aff_sp, "skipped_taxa": skipped}
