"""IUCN Criterion B, RFC 7946 GeoJSON, purified dichotomous keys, ICN slips, and reports for delimited taxa."""

from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd
from shapely.geometry import MultiPoint, mapping as shapely_mapping

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db_type_designations import enrich_stage9_slips_and_dwc, format_type_designation_taxon_label
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows, atomic_write_text
from plantmatics.gui_backend.curation_exporters import render_archival_annotation_slips
from plantmatics.publication.monograph.iucn_redlist_redaction import compute_iucn_criterion_b_metrics
from plantmatics.publication.monograph.monograph_keys_and_protologues import (
    build_empirical_po_character_matrix,
    build_generic_dichotomous_leads,
    format_icn_specimens_examined,
    render_multistyle_dichotomous_key,
)

_HIGH_TIER = "High_Confidence_Annotation_Reassign"


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _parse_set(val: Any) -> List[str]:
    s = _nz(val)
    if not s:
        return []
    return list(dict.fromkeys(tok.strip() for tok in re.split(r"[;|,]+", s) if tok.strip()))


def _slugify(val: str) -> str:
    s = re.sub(r"[^A-Za-z0-9]+", "_", _nz(val)).strip("_")
    return s or "delimited_taxon"


def _to_float_opt(val: Any) -> Optional[float]:
    try:
        fv = float(val)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _is_truthy(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)):
        return math.isfinite(float(val)) and float(val) != 0.0
    return _nz(val).lower() in {"1", "true", "t", "yes", "y"}


def format_icn_slip_determination_label(concept: Mapping[str, Any]) -> str:
    """Format an ICN-compliant determination label, stamping provisional 'ined.' on unpublished taxa."""
    if _nz(concept.get("working_taxon_name")):
        return format_type_designation_taxon_label(concept)
    stage = _nz(concept.get("source_stage"))
    cid = _nz(concept.get("concept_id"))
    t_lbl = _nz(concept.get("target_taxon_label"))
    f_nm = _nz(concept.get("formal_or_provisional_name")) or t_lbl
    par_sp = _nz(concept.get("parent_species"))
    verd = _nz(concept.get("taxonomic_verdict"))
    is_pub = _is_truthy(concept.get("is_published_name"))
    nom_act = _nz(concept.get("nomenclatural_action_needed")).lower()

    if stage in {"Stage_6B_Historical", "Phase_C2_Historical_Priority"} and is_pub:
        needs_comb = (
            ("requires" in nom_act or "new_combination" in nom_act or "comb_nov" in nom_act or "ined" in nom_act)
            and "existing" not in nom_act
            and "available" not in nom_act
        )
        if needs_comb and "ined." not in f_nm.lower():
            return f"{f_nm} [comb. nov. ined.]"
        return f_nm
    if stage == "Stage_6A_Untypified":
        if "ined." in f_nm.lower():
            return f_nm
        base_p = par_sp or "Packera"
        return f"{base_p} [untypified segregate: {t_lbl or cid}, ined.]"
    # Phase C2 unpublished novel species or variety
    if "ined." in f_nm.lower():
        return f_nm
    genus = (par_sp.split()[0] if par_sp else (f_nm.split()[0] if f_nm else "Packera"))
    if "variety" in verd.lower() or "infraspecific" in verd.lower():
        base_p = par_sp or genus
        return f"{base_p} var. nov. [ined.: {cid or t_lbl}]"
    return f"{genus} sp. nov. [ined.: {cid or t_lbl}]"


def _aoo_cell_polygons_wgs84(pts_lat_lon: Sequence[Tuple[float, float]], generalized: bool) -> List[List[List[float]]]:
    """Build lightweight WGS84 polygon rings representing 2x2 km AOO cells (or 0.1 deg redacted cells)."""
    half_lat = 0.05 if generalized else (1.0 / 111.32)
    seen: set = set()
    polys: List[List[List[float]]] = []
    for la, lo in pts_lat_lon:
        lat_c = round(la, 1) if generalized else round(la / (2.0 * half_lat)) * (2.0 * half_lat)
        cos_l = max(0.20, math.cos(math.radians(lat_c)))
        half_lon = 0.05 if generalized else (half_lat / cos_l)
        lon_c = round(lo, 1) if generalized else round(lo / (2.0 * half_lon)) * (2.0 * half_lon)
        key = (round(lat_c, 4), round(lon_c, 4))
        if key in seen:
            continue
        seen.add(key)
        ring = [
            [round(lon_c - half_lon, 5), round(lat_c - half_lat, 5)],
            [round(lon_c + half_lon, 5), round(lat_c - half_lat, 5)],
            [round(lon_c + half_lon, 5), round(lat_c + half_lat, 5)],
            [round(lon_c - half_lon, 5), round(lat_c + half_lat, 5)],
            [round(lon_c - half_lon, 5), round(lat_c - half_lat, 5)],
        ]
        polys.append([ring])
    return polys


def _evaluate_one_concept_iucn_and_geo(
    concept: Mapping[str, Any],
    master_by_cat: Mapping[str, Mapping[str, Any]],
    q_rows_concept: Sequence[Mapping[str, Any]],
    figs_dir: Path,
) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    cid = _nz(concept.get("concept_id"))
    t_lbl = _nz(concept.get("target_taxon_label")) or cid
    slip_lbl = format_icn_slip_determination_label(concept)
    anc_cats = _parse_set(concept.get("anchor_catalog_numbers"))
    hi_rows = [r for r in q_rows_concept if _nz(r.get("annotation_tier")) == _HIGH_TIER]
    rev_rows = [r for r in q_rows_concept if _nz(r.get("annotation_tier")) != _HIGH_TIER]

    pre_vouchers: List[Dict[str, Any]] = []
    for cn in anc_cats:
        mr = master_by_cat.get(cn)
        if mr is not None:
            rec = dict(mr)
            rec["species_standardized"] = cid
            pre_vouchers.append(rec)

    post_vouchers: List[Dict[str, Any]] = list(pre_vouchers)
    seen_post = set(anc_cats)
    for r in hi_rows:
        cn = _nz(r.get("catalogNumber"))
        if cn and cn not in seen_post:
            seen_post.add(cn)
            rec = dict(master_by_cat.get(cn, r))
            rec["species_standardized"] = cid
            if not _is_truthy(r.get("enter_verified_eoo")):
                rec["is_centroid_or_inst_coord"] = True
            post_vouchers.append(rec)

    pre_m = compute_iucn_criterion_b_metrics(pre_vouchers).get(cid, {})
    post_m = compute_iucn_criterion_b_metrics(post_vouchers).get(cid, {})
    req_redact = bool(post_m.get("requires_locality_redaction") or pre_m.get("requires_locality_redaction"))

    states: List[str] = []
    counties: List[str] = []
    for rec in post_vouchers:
        st = _nz(rec.get("stateProvince"))
        ct = _nz(rec.get("county"))
        if st:
            states.append(st)
        if st and ct:
            counties.append(f"{st}:{ct}")
    n_county_only = sum(1 for r in hi_rows if _nz(r.get("spatial_gate_status")) in {"Ungeoreferenced_Anchor_County", "Ungeoreferenced_County_Only", "Allopatric_Anchor_County_Verified"})

    # Build RFC 7946 GeoJSON features (Points + EOO hull + AOO grid)
    features: List[Dict[str, Any]] = []
    verified_ll: List[Tuple[float, float]] = []

    def _add_pt(rec: Mapping[str, Any], prov: str, tier: str) -> None:
        if _is_truthy(rec.get("is_centroid_or_inst_coord")):
            return
        la = _to_float_opt(rec.get("decimalLatitude"))
        lo = _to_float_opt(rec.get("decimalLongitude"))
        if la is None or lo is None or not (-90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0):
            return
        if abs(la) < 1e-4 and abs(lo) < 1e-4:
            return
        la_out = round(la, 1) if req_redact else round(la, 5)
        lo_out = round(lo, 1) if req_redact else round(lo, 5)
        if prov in {"Seed_Anchor", "High_Confidence_Recruit"}:
            verified_ll.append((la_out, lo_out))
        features.append({
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [lo_out, la_out]},
            "properties": {
                "feature_kind": "occurrence_point",
                "concept_id": cid,
                "taxon_label": slip_lbl,
                "parent_species": _nz(concept.get("parent_species")),
                "catalogNumber": _nz(rec.get("catalogNumber")),
                "institutionCode": _nz(rec.get("institutionCode")),
                "provenance": prov,
                "annotation_tier": tier,
                "locality_generalized": req_redact,
                "stateProvince": _nz(rec.get("stateProvince")),
                "county": "" if req_redact else _nz(rec.get("county")),
            },
        })

    for rec in pre_vouchers:
        _add_pt(rec, "Seed_Anchor", "Seed_Anchor")
    for r in hi_rows:
        if _is_truthy(r.get("enter_verified_eoo")):
            _add_pt(r, "High_Confidence_Recruit", _HIGH_TIER)
    for r in rev_rows:
        _add_pt(r, "Manual_Review_Candidate", _nz(r.get("annotation_tier")))

    uniq_v = sorted(set(verified_ll))
    if len(uniq_v) >= 3:
        hull = MultiPoint([(lo, la) for la, lo in uniq_v]).convex_hull
        features.append({
            "type": "Feature",
            "geometry": shapely_mapping(hull),
            "properties": {
                "feature_kind": "iucn_eoo_hull",
                "concept_id": cid,
                "taxon_label": slip_lbl,
                "habitat_archetype": _nz(concept.get("habitat_archetype")) or "Zonal_Matrix_Continuum",
                "eoo_km2": float(post_m.get("eoo_km2", 0.0)),
                "locality_generalized": req_redact,
            },
        })
    if uniq_v:
        aoo_polys = _aoo_cell_polygons_wgs84(uniq_v, generalized=req_redact)
        features.append({
            "type": "Feature",
            "geometry": {"type": "MultiPolygon", "coordinates": aoo_polys},
            "properties": {
                "feature_kind": "iucn_aoo_cells",
                "concept_id": cid,
                "taxon_label": slip_lbl,
                "aoo_km2": float(post_m.get("aoo_km2", 0.0)),
                "cell_mode": "0.1_deg_generalized" if req_redact else "2x2_km_grid",
                "locality_generalized": req_redact,
            },
        })

    png_path = figs_dir / f"Figure_Range_Map_{_slugify(t_lbl)}.png"
    summary_row = {
        "concept_id": cid,
        "source_stage": _nz(concept.get("source_stage")),
        "target_taxon_label": t_lbl,
        "formal_or_provisional_name": slip_lbl,
        "parent_species": _nz(concept.get("parent_species")),
        "taxonomic_verdict": _nz(concept.get("taxonomic_verdict")),
        "habitat_archetype": _nz(concept.get("habitat_archetype")) or "Zonal_Matrix_Continuum",
        "n_seed_anchors": len(anc_cats),
        "n_high_confidence_recruits": len(hi_rows),
        "n_manual_review_recruits": len(rev_rows),
        "n_county_only_recruits": n_county_only,
        "pre_unique_localities": int(pre_m.get("n_unique_localities", 0)),
        "post_unique_localities": int(post_m.get("n_unique_localities", 0)),
        "pre_eoo_km2": float(pre_m.get("eoo_km2", 0.0)),
        "post_eoo_km2": float(post_m.get("eoo_km2", 0.0)),
        "pre_aoo_km2": float(pre_m.get("aoo_km2", 0.0)),
        "post_aoo_km2": float(post_m.get("aoo_km2", 0.0)),
        "post_aoo_grid_cells": int(post_m.get("aoo_grid_cells", 0)),
        "iucn_preliminary_category": _nz(post_m.get("iucn_preliminary_category")) or "DD",
        "natureserve_g_rank_est": _nz(post_m.get("natureserve_g_rank_est")) or "GU",
        "requires_locality_redaction": req_redact,
        "occupied_states": "; ".join(sorted(set(states))),
        "occupied_counties": "; ".join(sorted(set(counties))) if not req_redact else "[REDACTED_CR_EN_OR_SENSITIVE]",
        "range_map_png": str(png_path),
    }
    return summary_row, features


def build_iucn_and_geojson_outputs(
    concepts: Sequence[Mapping[str, Any]],
    master_df: pd.DataFrame,
    queue_rows: Sequence[Mapping[str, Any]],
    out_dir: Path,
    threads: Optional[int] = None,
) -> Tuple[List[Dict[str, Any]], Path, Path]:
    """Compute pre/post IUCN EOO/AOO metrics and write CSV + RFC 7946 GeoJSON in parallel."""
    figs_dir = out_dir / "outputs" / "figures"
    master_by_cat: Dict[str, Dict[str, Any]] = {}
    if not master_df.empty and "catalogNumber" in master_df.columns:
        for rec in master_df.to_dict(orient="records"):
            cn = _nz(rec.get("catalogNumber"))
            if cn and cn not in master_by_cat:
                master_by_cat[cn] = rec
    q_by_cid: Dict[str, List[Mapping[str, Any]]] = defaultdict(list)
    for r in queue_rows:
        q_by_cid[_nz(r.get("concept_id"))].append(r)

    nw = min(resolve_max_workers(threads), max(1, len(concepts)))
    if nw > 1 and len(concepts) > 1:
        with ThreadPoolExecutor(max_workers=nw) as pool:
            results = list(pool.map(
                lambda c: _evaluate_one_concept_iucn_and_geo(c, master_by_cat, q_by_cid.get(_nz(c.get("concept_id")), ()), figs_dir),
                concepts,
            ))
    else:
        results = [
            _evaluate_one_concept_iucn_and_geo(c, master_by_cat, q_by_cid.get(_nz(c.get("concept_id")), ()), figs_dir)
            for c in concepts
        ]

    summary_rows = [r[0] for r in results]
    all_features = [f for _, fl in results for f in fl]
    iucn_csv = out_dir / "Delimited_Taxa_Range_and_IUCN_Summary.csv"
    geojson_path = out_dir / "Delimited_Taxa_Range_Features.geojson"
    if summary_rows:
        atomic_write_csv_rows(iucn_csv, list(summary_rows[0].keys()), summary_rows)
    else:
        atomic_write_csv_rows(iucn_csv, ["concept_id", "target_taxon_label", "post_eoo_km2", "post_aoo_km2"], [])
    atomic_write_text(geojson_path, json.dumps({"type": "FeatureCollection", "features": all_features}, indent=2) + "\n")
    return summary_rows, iucn_csv, geojson_path


def export_keys_slips_and_report(
    concepts: Sequence[Mapping[str, Any]],
    master_df: pd.DataFrame,
    queue_rows: Sequence[Mapping[str, Any]],
    iucn_rows: Sequence[Mapping[str, Any]],
    out_dir: Path,
    skip_figures: bool = False,
    determiner_name: str = "Pending Curator Approval",
    determiner_orcid: str = "",
    herbarium_header: str = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP",
    type_designations: Optional[Sequence[Mapping[str, Any]]] = None,
) -> Dict[str, Optional[str]]:
    """Regenerate purified dichotomous keys, ICN Specimens Examined, DwC staging CSVs, 300-DPI PNG slips, and report."""
    hi_rows = [r for r in queue_rows if _nz(r.get("annotation_tier")) == _HIGH_TIER]
    concept_map = {_nz(c.get("concept_id")): c for c in concepts}

    # 1. Re-purify parent sensu stricto and segregate trait pools for keys & Specimens Examined
    purified_records: List[Dict[str, Any]] = []
    if not master_df.empty:
        hi_by_cat = {_nz(r.get("catalogNumber")): _nz(r.get("concept_id")) for r in hi_rows if _nz(r.get("catalogNumber"))}
        anc_to_cid: Dict[str, str] = {}
        for c in concepts:
            cid = _nz(c.get("concept_id"))
            for cn in _parse_set(c.get("anchor_catalog_numbers")):
                anc_to_cid[cn] = cid
        for rec in master_df.to_dict(orient="records"):
            cn = _nz(rec.get("catalogNumber"))
            row_copy = dict(rec)
            assigned_cid = anc_to_cid.get(cn) or hi_by_cat.get(cn)
            if assigned_cid and assigned_cid in concept_map:
                row_copy["species_standardized"] = format_icn_slip_determination_label(concept_map[assigned_cid])
            purified_records.append(row_copy)

    key_md_path = out_dir / "Purified_Delimited_Taxa_Key.md"
    spec_path = out_dir / "ICN_Specimens_Examined.txt"
    if purified_records:
        cmat = build_empirical_po_character_matrix(purified_records)
        leads = build_generic_dichotomous_leads(cmat)
        key_md = render_multistyle_dichotomous_key(leads, style="fsus", title="Post-Recruitment Dichotomous Key to Delimited Taxa")
        atomic_write_text(key_md_path, key_md)
        verified_cats = sorted({_nz(r.get("catalogNumber")) for r in hi_rows if _nz(r.get("catalogNumber"))})
        any_redact = any(bool(ir.get("requires_locality_redaction")) for ir in iucn_rows)
        spec_txt = format_icn_specimens_examined(
            purified_records, verified_catalog_numbers=verified_cats, redact_locality_details=any_redact,
        )
        atomic_write_text(spec_path, spec_txt + "\n")

    # 2. Symbiota / Specify 7 / BRAHMS staging CSVs + 300-DPI PNG archival annotation slips (zero PDFs)
    eff_det = _nz(determiner_name) or "Pending Curator Approval"
    eff_orcid = _nz(determiner_orcid)
    eff_orcid_uri = (f"https://orcid.org/{eff_orcid}" if eff_orcid and not eff_orcid.startswith("http") else eff_orcid)
    eff_hdr = _nz(herbarium_header) or "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"
    relabel_stages = {"Phase_C2_Novel", "Phase_C2_Historical_Priority", "Stage_6A_Untypified"}
    relabel_verdicts = {
        "Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species",
        "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety",
    }
    master_by_cat = {
        _nz(r.get("catalogNumber")): r
        for r in (master_df.to_dict(orient="records") if not master_df.empty and "catalogNumber" in master_df.columns else [])
        if _nz(r.get("catalogNumber"))
    }
    dwc_rows: List[Dict[str, Any]] = []
    slip_entries: List[Dict[str, Any]] = []
    seen_slip_cats: set[str] = set()
    for r in hi_rows:
        cid = _nz(r.get("concept_id"))
        c_obj = concept_map.get(cid, r)
        det_lbl = format_icn_slip_determination_label(c_obj)
        cat = _nz(r.get("catalogNumber"))
        if not cat or cat in seen_slip_cats:
            continue
        seen_slip_cats.add(cat)
        inst = _nz(r.get("institutionCode"))
        orig_tx = _nz(r.get("original_taxon"))
        p_val, bf_val = _to_float_opt(r.get("oof_posterior_prob")), _to_float_opt(r.get("bf_target_vs_given"))
        stat_s = f"P={p_val}, BF={bf_val}" if (p_val is not None and bf_val is not None) else "DNA/Exsiccatae match"
        rem = (
            f"Plantmatics follow-up recruitment ({_nz(r.get('source_stage'))}; "
            f"{stat_s}, gate={_nz(r.get('spatial_gate_status'))})"
        )
        dwc_rows.append({
            "catalogNumber": cat, "institutionCode": inst, "sciname": det_lbl,
            "identifiedBy": eff_det,
            "identifiedByID": eff_orcid_uri, "dateIdentified": "",
            "identificationRemarks": rem, "identificationVerificationStatus": "Draft_High_Confidence_FollowUp",
        })
        slip_entries.append({
            "catalogNumber": cat, "institutionCode": inst, "species_standardized": det_lbl,
            "original_taxon": orig_tx, "identifiedBy": eff_det, "curator_orcid": eff_orcid, "rationale": rem,
        })
    for c in concepts:
        s_st, verd = _nz(c.get("source_stage")), _nz(c.get("taxonomic_verdict"))
        if s_st not in relabel_stages and verd not in relabel_verdicts:
            continue
        det_lbl = format_icn_slip_determination_label(c)
        rem_a = f"Plantmatics delimited taxon voucher ({s_st}; {verd})"
        for cn in sorted(set(_parse_set(c.get("anchor_catalog_numbers")))):
            if not cn or cn in seen_slip_cats:
                continue
            mr = master_by_cat.get(cn, {})
            if _is_truthy(mr.get("is_type_specimen")) and s_st not in {"Stage_6B_Historical", "Phase_C2_Historical_Priority"}:
                continue
            seen_slip_cats.add(cn)
            inst_a = _nz(mr.get("institutionCode"))
            orig_a = _nz(mr.get("species_standardized") or c.get("parent_species"))
            dwc_rows.append({
                "catalogNumber": cn, "institutionCode": inst_a, "sciname": det_lbl,
                "identifiedBy": eff_det, "identifiedByID": eff_orcid_uri, "dateIdentified": "",
                "identificationRemarks": rem_a, "identificationVerificationStatus": "Delimited_Taxon_Seed_Anchor",
            })
            slip_entries.append({
                "catalogNumber": cn, "institutionCode": inst_a, "species_standardized": det_lbl,
                "original_taxon": orig_a, "identifiedBy": eff_det, "curator_orcid": eff_orcid, "rationale": rem_a,
            })
    enrich_stage9_slips_and_dwc(
        dwc_rows, slip_entries, seen_slip_cats, master_by_cat, type_designations,
        eff_det=eff_det, eff_orcid=eff_orcid, eff_orcid_uri=eff_orcid_uri,
    )
    slip_entries.sort(key=lambda e: (_nz(e.get("institutionCode")) or "ZZZ", _nz(e.get("species_standardized")), _nz(e.get("catalogNumber"))))
    dwc_rows.sort(key=lambda e: (_nz(e.get("institutionCode")) or "ZZZ", _nz(e.get("sciname")), _nz(e.get("catalogNumber"))))

    dwc_csv = out_dir / "Symbiota_Delimited_Taxa_Annotations_DwC.csv"
    dwc_cols = [
        "catalogNumber", "institutionCode", "sciname", "identifiedBy",
        "identifiedByID", "dateIdentified", "identificationRemarks", "identificationVerificationStatus", "typeStatus",
    ]
    atomic_write_csv_rows(dwc_csv, dwc_cols, dwc_rows)

    slip_png: Optional[str] = None
    if slip_entries and not skip_figures:
        slip_out = out_dir / "Archival_Annotation_Slips_Preview.png"
        slip_res = render_archival_annotation_slips(
            slip_entries, out_png_path=slip_out, out_pdf_path=None, herbarium_header=eff_hdr, dpi=300,
        )
        if slip_res.get("png_paths"):
            slip_png = str(slip_res["png_paths"][0])

    # 3. Empirical first-person Markdown dossier (zero em/en dashes, zero tricolons)
    n_anchor_slips = max(0, len(slip_entries) - len(hi_rows))
    inst_counts = Counter(_nz(r.get("institutionCode")) or "UNSPECIFIED" for r in slip_entries)
    inst_summary = "; ".join(f"`{k}` ({v})" for k, v in inst_counts.most_common(12)) if inst_counts else "None"
    md_lines: List[str] = [
        "# Post-Delimitation Follow-Up Annotation and Range Dossier", "",
        f"I screened parent herbarium folders alongside complex peers and non-taphonomic quarantines across **{len(concepts)}** delimited taxa. "
        f"This pass flagged **{len(hi_rows)}** newly recruited parent vouchers plus **{n_anchor_slips}** newly delimited or resurrected anchor sheets (**{len(slip_entries)}** total annotation slips) and **{len(queue_rows) - len(hi_rows)}** specimens for manual bench review.", "",
        f"* **Leading Herbaria for Printed Annotation Slips:** {inst_summary}",
        f"* **Purified Dichotomous Key:** `{key_md_path.name}`",
        f"* **Symbiota Staging CSV:** `{dwc_csv.name}`", "",
        "## 1. Taxon Recruitment and Conservation Summary", "",
        "| Taxon Label | Source Stage | Parent | Anchors | High-Conf. Recruits | County-Only | Manual Review | EOO km2 (Pre -> Post) | AOO km2 (Pre -> Post) | IUCN / G-Rank |",
        "| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- | :--- | :--- |",
    ]
    for ir in iucn_rows:
        pre_eoo, post_eoo = (_to_float_opt(ir.get("pre_eoo_km2")) or 0.0), (_to_float_opt(ir.get("post_eoo_km2")) or 0.0)
        pre_aoo, post_aoo = (_to_float_opt(ir.get("pre_aoo_km2")) or 0.0), (_to_float_opt(ir.get("post_aoo_km2")) or 0.0)
        md_lines.append(
            f"| {ir['formal_or_provisional_name']} | `{ir['source_stage']}` | *{ir['parent_species']}* | "
            f"{ir['n_seed_anchors']} | {ir['n_high_confidence_recruits']} | {ir['n_county_only_recruits']} | "
            f"{ir['n_manual_review_recruits']} | {pre_eoo:.1f} -> {post_eoo:.1f} | "
            f"{pre_aoo:.1f} -> {post_aoo:.1f} | "
            f"`{ir['iucn_preliminary_category']}` / `{ir['natureserve_g_rank_est']}` |"
        )
    report_md = out_dir / "Followup_Annotation_and_Range_Report.md"
    atomic_write_text(report_md, "\n".join(md_lines) + "\n")
    return {
        "purified_key_md": str(key_md_path) if key_md_path.is_file() else None,
        "specimens_examined_txt": str(spec_path) if spec_path.is_file() else None,
        "dwc_csv": str(dwc_csv),
        "slip_png": slip_png,
        "report_md": str(report_md),
    }
