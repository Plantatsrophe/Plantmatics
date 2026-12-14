#!/usr/bin/env python3
"""Corpus hydration, Stage 6A/6B/C2 concept collection, and VHC rival loading for Stage 9."""

from __future__ import annotations

from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd

from plantmatics.core.db.store.db_type_designations import format_type_designation_taxon_label, list_active_type_designations
from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import format_icn_slip_determination_label
from plantmatics.pipeline.campaigns.step07_followup_sqlite_supplement import supplement_and_hydrate_tier_a_organs
from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import apply_wave_b1_ledger_evictions

STAGE6B_TRIGGER_VERDICTS = frozenset({
    "Resurrect_as_Distinct_Species",
    "Elevate_to_Distinct_Species",
    "Resurrect_as_Valid_Variety",
    "Recognize_Valid_Variety",
    "Retain_Recognized_Variety",
    "Retain_Recognized_Variety_Pending_Evidence",
})
PHASE_C2_TRIGGER_RANKS = frozenset({
    "Recommended_New_Species",
    "Recommended_Infraspecific_Variety",
    "Recommended_Hybrid_or_Allopolyploid",
    "Candidate_New_Species_Pending_DNA",
    "Candidate_New_Species_Pending_Nuclear_Data",
    "Candidate_New_Variety_Pending_DNA",
    "Candidate_Allopolyploid_Species",
    "Candidate_Apomictic_Microspecies",
    "Resurrect_Historical_Variety",
    "Resurrect_Historical_Species",
})
STAGE6A_TRIGGER_RANKS = frozenset({
    "Distinct_Species_Candidate",
    "Formal_Subspecies_or_Variety",
    "Stage6A_Untypified_Segregate_Candidate",
})
NON_TAPH_QUARANTINE_SUBTYPES = frozenset({
    "Misidentification_Exclude_Ambiguous",
    "Unsequenced_Intergrade_Quarantine",
    "Inbound_Reassignment_Rejected",
    "Mixed_Herbarium_Mount_Quarantine",
})

_EC_HYDRATE_COLS: Tuple[str, ...] = (
    "epa_l4_code", "sgmc_lithology_class", "macrostrat_lith_class", "is_azonal_lithology",
    "azonal_lithology_presence_buffer", "is_rock_outcrop", "outcrop_class",
    "ssurgo_rock_outcrop_pct", "ssurgo_lithic_series_pct", "ssurgo_disk_outcrop_prob",
    "ssurgo_disk_lithic_prob", "outcrop_ler_10km", "dtb_abs_cm_250m", "solus_lithicdpt_q05_cm",
    "r_horizon_prob_250m", "fine_bedrock_depth_cm", "min_bedrock_depth_buffer_cm",
    "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "soil_ca_mg_molar_ratio",
    "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct",
    "is_nwi_wetland", "nwi_wetland_system", "nwi_wetland_dist_m", "ssurgo_disk_hydric_prob",
    "topo_twi_30m", "topo_tpi_30m", "topo_tpi_100m", "topo_tpi_1000m",
    "topo_slope_deg", "topo_tri_500m", "surficial_material_class",
    "bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual",
    "bio15_precip_seasonality", "elevation_m",
)
_V_HYDRATE_COLS: Tuple[str, ...] = (
    "recordedBy", "recordNumber", "exsiccatae_key", "stateProvince", "county",
    "decimalLatitude", "decimalLongitude", "is_centroid_or_inst_coord",
    "is_sensitive_locality", "institutionCode", "determiner_tier",
)


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _read_df(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not Path(path).is_file() or Path(path).stat().st_size <= 4:
        return pd.DataFrame()
    return pd.read_csv(path, low_memory=False)


def _to_bool(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    return _nz(val).lower() in {"1", "true", "t", "yes", "y"}


def _to_float_opt(val: Any) -> Optional[float]:
    try:
        v = float(val)
        return v if v == v else None
    except (TypeError, ValueError):
        return None


def fetch_vhc_maps_and_rivals(
    db_path: Optional[Path],
    confirmed_concept_ids: Sequence[str] = (),
) -> Tuple[Dict[str, Set[str]], Dict[str, Set[str]], Dict[str, Set[str]], pd.DataFrame]:
    """Read anchor, type, autonym sets and non-superseded rival VHC table from SQLite."""
    anc_map: Dict[str, Set[str]] = {}
    typ_map: Dict[str, Set[str]] = {}
    aut_map: Dict[str, Set[str]] = {}
    empty_rv = pd.DataFrame(columns=[
        "catalogNumber", "concept_id", "parent_species", "assignment_role", "authority_tier", "is_recognized_rival",
    ])
    if db_path is None or not Path(db_path).is_file():
        return anc_map, typ_map, aut_map, empty_rv
    con = sqlite3.connect(f"file:{Path(db_path).resolve()}?mode=ro", uri=True)
    try:
        tbls = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "voucher_historical_concepts" not in tbls:
            return anc_map, typ_map, aut_map, empty_rv
        recog_cids: Set[str] = {_nz(x) for x in confirmed_concept_ids if _nz(x)}
        if "historical_infraspecific_concepts" in tbls:
            hc_cols = {r[1] for r in con.execute("PRAGMA table_info(historical_infraspecific_concepts);").fetchall()}
            if "current_taxonomic_status" in hc_cols:
                for cid_h, st_h in con.execute(
                    "SELECT concept_id, current_taxonomic_status FROM historical_infraspecific_concepts;"
                ).fetchall():
                    if "recognized" in _nz(st_h).lower() or "accepted" in _nz(st_h).lower():
                        recog_cids.add(_nz(cid_h))
        vhc_cols = {r[1] for r in con.execute("PRAGMA table_info(voucher_historical_concepts);").fetchall()}
        typ_col = "is_nomenclatural_type" if "is_nomenclatural_type" in vhc_cols else ("is_concept_type" if "is_concept_type" in vhc_cols else "0")
        src_col = "assignment_source" if "assignment_source" in vhc_cols else "''"
        sup_expr = "COALESCE(is_superseded_by_specialist, 0) = 0" if "is_superseded_by_specialist" in vhc_cols else "1 = 1"
        rows = con.execute(
            f"SELECT concept_id, parent_species, catalogNumber, assignment_role, authority_tier, {typ_col}, {src_col} "
            f"FROM voucher_historical_concepts WHERE {sup_expr};"
        ).fetchall()
        rv_rows: List[Dict[str, Any]] = []
        for cid, par, cat, role, tier, is_typ, asrc in rows:
            cid_s, par_s, cat_s, role_s, tier_s, src_s = _nz(cid), _nz(par), _nz(cat), _nz(role), _nz(tier), _nz(asrc)
            if not cat_s or role_s == "Forma_Polymorphism":
                continue
            if role_s in {"Autonym_Control", "Homotypic_Parent_Type"} and par_s:
                if role_s == "Autonym_Control":
                    aut_map.setdefault(par_s, set()).add(cat_s)
                rv_rows.append({
                    "catalogNumber": cat_s, "concept_id": cid_s, "parent_species": par_s,
                    "assignment_role": role_s, "authority_tier": tier_s, "assignment_source": src_s, "is_recognized_rival": True,
                })
            elif cid_s and (not role_s or role_s == "Candidate_Concept"):
                if src_s != "Exsiccatae_Duplicate_Propagation":
                    anc_map.setdefault(cid_s, set()).add(cat_s)
                if int(is_typ or 0) == 1 or tier_s == "Tier_0_Type":
                    typ_map.setdefault(cid_s, set()).add(cat_s)
                rv_rows.append({
                    "catalogNumber": cat_s, "concept_id": cid_s, "parent_species": par_s,
                    "assignment_role": role_s or "Candidate_Concept", "authority_tier": tier_s,
                    "assignment_source": src_s, "is_recognized_rival": cid_s in recog_cids,
                })
        rv_df = pd.DataFrame(rv_rows) if rv_rows else empty_rv
    finally:
        con.close()
    return anc_map, typ_map, aut_map, rv_df


def collect_delimited_taxa_concepts(
    *,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
    stage6_dirs: Optional[Sequence[Path]] = None,
    db_path: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Collect all upstream-promoted Stage 6B varieties, Stage 6A segregates, and Phase C2 novel taxa intact."""
    anc_vhc, typ_vhc, aut_vhc, _ = fetch_vhc_maps_and_rivals(db_path)
    concepts: Dict[str, Dict[str, Any]] = {}
    s6_list: List[Path] = [Path(p) for p in (stage6_dirs or ()) if Path(p).is_dir()]
    if parent_dir is not None and Path(parent_dir).is_dir():
        for d6 in sorted(Path(parent_dir).glob("*/06_lineage_diagnosability")):
            if d6.is_dir() and d6 not in s6_list:
                s6_list.append(d6)
        direct_6 = Path(parent_dir) / "06_lineage_diagnosability"
        if direct_6.is_dir() and direct_6 not in s6_list:
            s6_list.append(direct_6)

    for d6 in s6_list:
        rep_d = d6 / "outputs" / "reports"
        tq_df = _read_df(d6 / "data" / "tables" / "triage_queue.csv")
        aud_df = _read_df(rep_d / "historical_infraspecific_audit.csv")
        det_df = _read_df(rep_d / "curatorial_infraspecific_determinations.csv")
        if det_df.empty:
            det_df = _read_df(rep_d / "curatorial_determination_ledger.csv")
        par_guess = d6.parent.name.replace("_", " ")

        for rec in aud_df.to_dict(orient="records"):
            verd = _nz(rec.get("taxonomic_verdict") or rec.get("audit_verdict"))
            if verd not in STAGE6B_TRIGGER_VERDICTS or _nz(rec.get("merged_into_priority_concept")):
                continue
            cid = _nz(rec.get("concept_id"))
            par_sp = _nz(rec.get("parent_species")) or par_guess
            rec_nm = _nz(rec.get("recommended_packera_var_name") or rec.get("canonical_concept"))
            if verd in {"Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species"} and _nz(rec.get("canonical_concept")):
                rec_nm = _nz(rec.get("canonical_concept"))
            if not cid or not rec_nm:
                continue
            ancs = set(anc_vhc.get(cid, set()))
            if not ancs and not det_df.empty and "catalogNumber" in det_df.columns:
                tx_c = next((c for c in ("recommended_infraspecific_taxon", "recommended_taxon") if c in det_df.columns), None)
                if tx_c:
                    hit = det_df[det_df[tx_c].fillna("").astype(str).str.strip().str.lower() == rec_nm.lower()]
                    ancs.update(_nz(x) for x in hit["catalogNumber"].tolist() if _nz(x))
            c_rec = {
                "concept_id": cid, "source_stage": "Stage_6B_Historical",
                "target_taxon_label": rec_nm, "formal_or_provisional_name": rec_nm,
                "parent_species": par_sp, "taxonomic_verdict": verd,
                "is_published_name": True, "nomenclatural_action_needed": _nz(rec.get("nomenclatural_action_needed")),
                "anchor_catalog_numbers": ";".join(sorted(ancs)),
                "type_catalog_numbers": ";".join(sorted(typ_vhc.get(cid, set()))),
                "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                "entity_cytotype": "", "protologue_ecoregions": _nz(rec.get("protologue_ecoregions")),
                "complex_peer_species": "",
            }
            c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
            concepts[cid] = c_rec

        diag_df = _read_df(rep_d / "candidate_lineage_diagnosability.csv")
        if not diag_df.empty and not tq_df.empty and "candidate_lineage" in tq_df.columns:
            for rec in diag_df.to_dict(orient="records"):
                rk = _nz(rec.get("recommended_rank"))
                bas = _nz(rec.get("available_basionym"))
                lin = _nz(rec.get("candidate_lineage"))
                if rk not in STAGE6A_TRIGGER_RANKS or not lin:
                    continue
                if "untypified" not in bas.lower() and "none_matched" not in bas.lower():
                    continue
                par_sp = _nz(rec.get("focal_taxon") or rec.get("parent_species")) or par_guess
                sub_t = tq_df[tq_df["candidate_lineage"].fillna("").astype(str).str.strip() == lin]
                ancs = sorted({_nz(x) for x in sub_t["catalogNumber"].tolist() if _nz(x)})
                if len(ancs) < 1:
                    continue
                cid = f"stage6a__{par_sp.lower().replace(' ', '_')}__{lin.lower().replace(' ', '_')}"
                c_rec = {
                    "concept_id": cid, "source_stage": "Stage_6A_Untypified",
                    "target_taxon_label": lin, "formal_or_provisional_name": "",
                    "parent_species": par_sp, "taxonomic_verdict": rk,
                    "is_published_name": False, "nomenclatural_action_needed": "Untypified_Lineage_Needs_Description",
                    "anchor_catalog_numbers": ";".join(ancs), "type_catalog_numbers": "",
                    "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                    "entity_cytotype": "", "protologue_ecoregions": "", "complex_peer_species": "",
                }
                c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
                concepts[cid] = c_rec

    cand_nov_dirs: List[Path] = []
    if novel_dir is not None and Path(novel_dir).is_dir():
        cand_nov_dirs.append(Path(novel_dir))
    elif parent_dir is not None:
        for nm in ("08_novel_taxa_evaluation", "01_novel_taxa_evaluation"):
            nd = Path(parent_dir) / nm
            if nd.is_dir():
                cand_nov_dirs.append(nd)
                break

    for nd in cand_nov_dirs:
        sum_df = _read_df(nd / "Novel_Taxa_Consensus_Summary.csv")
        det_v = _read_df(nd / "Novel_Taxa_Voucher_Details.csv")
        for rec in sum_df.to_dict(orient="records"):
            eid = _nz(rec.get("novel_entity_id"))
            rk = _nz(rec.get("recommended_rank"))
            if not eid:
                continue
            v_cats: Set[str] = set()
            if not det_v.empty and {"novel_entity_id", "catalogNumber"}.issubset(det_v.columns):
                sub_v = det_v[det_v["novel_entity_id"].fillna("").astype(str).str.strip() == eid]
                if "membership_role" in sub_v.columns:
                    seed_only = sub_v[sub_v["membership_role"].fillna("").astype(str).str.strip().isin({"", "Seed_Query_Voucher"})]
                    if not seed_only.empty:
                        sub_v = seed_only
                v_cats.update(_nz(x) for x in sub_v["catalogNumber"].tolist() if _nz(x))
            if not v_cats:
                v_cats.update(_nz(x) for x in re.split(r"[;|,]+", _nz(rec.get("catalog_numbers"))) if _nz(x))
            v_cats.update(_nz(x) for x in re.split(r"[;|,]+", _nz(rec.get("codeme_recruited_catalogs"))) if _nz(x))
            m_cid = _nz(rec.get("matched_historical_concept_id"))
            if rk == "Matches_Confirmed_Variety":
                m_var = _nz(rec.get("matched_confirmed_variety")).lower()
                for c_obj in concepts.values():
                    if c_obj["source_stage"] == "Stage_6B_Historical" and (
                        c_obj["target_taxon_label"].lower() == m_var or (m_cid and c_obj["concept_id"] == m_cid)
                    ):
                        c_obj["anchor_catalog_numbers"] = ";".join(sorted(set(c_obj["anchor_catalog_numbers"].split(";")) | v_cats - {""}))
                        c_obj["provenance_novel_entity_id"] = eid
                continue
            if rk not in PHASE_C2_TRIGGER_RANKS or len(v_cats) < 1:
                continue
            par_sp = _nz(rec.get("target_parent_or_sister") or rec.get("morph_nearest_taxon"))
            if rk in {"Resurrect_Historical_Variety", "Resurrect_Historical_Species"} and m_cid:
                if m_cid in concepts:
                    concepts[m_cid]["anchor_catalog_numbers"] = ";".join(sorted(set(concepts[m_cid]["anchor_catalog_numbers"].split(";")) | v_cats - {""}))
                    concepts[m_cid]["provenance_novel_entity_id"] = eid
                    continue
                rec_comb = _nz(rec.get("recommended_packera_comb") or rec.get("matched_historical_basionym")) or eid
                c_rec = {
                    "concept_id": m_cid, "source_stage": "Phase_C2_Historical_Priority",
                    "target_taxon_label": rec_comb, "formal_or_provisional_name": rec_comb,
                    "parent_species": par_sp, "taxonomic_verdict": rk, "is_published_name": True,
                    "nomenclatural_action_needed": _nz(rec.get("nomenclatural_action_needed")) or "Requires_Packera_Comb_Nov",
                    "anchor_catalog_numbers": ";".join(sorted(v_cats | set(anc_vhc.get(m_cid, set())))),
                    "type_catalog_numbers": ";".join(sorted(typ_vhc.get(m_cid, set()))),
                    "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                    "entity_cytotype": _nz(rec.get("entity_cytotype")), "protologue_ecoregions": "",
                    "complex_peer_species": _nz(rec.get("sympatric_congeners")), "provenance_novel_entity_id": eid,
                }
                c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
                concepts[m_cid] = c_rec
                continue
            c_rec = {
                "concept_id": eid, "source_stage": "Phase_C2_Novel",
                "target_taxon_label": eid, "formal_or_provisional_name": "",
                "parent_species": par_sp, "taxonomic_verdict": rk,
                "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required",
                "anchor_catalog_numbers": ";".join(sorted(v_cats)), "type_catalog_numbers": "",
                "post_pub_autonym_catalog_numbers": ";".join(sorted(aut_vhc.get(par_sp, set()))),
                "entity_cytotype": _nz(rec.get("entity_cytotype")),
                "protologue_ecoregions": "",
                "complex_peer_species": _nz(rec.get("sympatric_congeners")),
                "provenance_novel_entity_id": eid,
            }
            c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
            concepts[eid] = c_rec

    if db_path is not None and Path(db_path).is_file():
        con_t = sqlite3.connect(f"file:{Path(db_path).resolve()}?mode=ro", uri=True)
        try:
            tbls_t = {r[0] for r in con_t.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
            if "taxon_type_designations" in tbls_t:
                by_c: Dict[str, List[Dict[str, Any]]] = {}
                for td in list_active_type_designations(con_t):
                    by_c.setdefault(_nz(td.get("concept_id")), []).append(td)
                for cid_t, c_obj in concepts.items():
                    dlist = by_c.get(cid_t) or by_c.get(_nz(c_obj.get("provenance_novel_entity_id")))
                    if not dlist:
                        continue
                    prim = next((d for d in dlist if d.get("is_primary_type")), dlist[0])
                    c_obj["working_taxon_name"] = _nz(prim.get("working_taxon_name"))
                    c_obj["proposed_authorship"] = _nz(prim.get("proposed_authorship"))
                    c_obj["effectively_published"] = bool(prim.get("effectively_published"))
                    c_obj["formal_or_provisional_name"] = format_type_designation_taxon_label({**c_obj, **prim})
                    ex_t = set(re.split(r"[;|,]+", _nz(c_obj.get("type_catalog_numbers")))) - {""}
                    ex_t.update(_nz(d.get("catalogNumber")) for d in dlist if _nz(d.get("type_status")) != "Paratype")
                    c_obj["type_catalog_numbers"] = ";".join(sorted(ex_t))
        finally:
            con_t.close()

    return [concepts[k] for k in sorted(concepts)]


def _fill_missing_series(existing: pd.Series, fill_vals: pd.Series) -> pd.Series:
    """Fill missing/blank cells in `existing` from `fill_vals` without pandas 2.2+ LossySetitemError."""
    miss = existing.isna() | (existing.astype(str).str.strip().isin({"", "NA", "nan", "None"}))
    if not bool(miss.any()):
        return existing
    if pd.api.types.is_bool_dtype(existing):
        return existing.where(~miss, fill_vals.map(_to_bool))
    if pd.api.types.is_numeric_dtype(existing):
        return existing.astype(float).where(~miss, pd.to_numeric(fill_vals, errors="coerce"))
    return existing.astype(object).where(~miss, fill_vals.astype(object))


def hydrate_master_from_sqlite(df: pd.DataFrame, db_path: Optional[Path]) -> pd.DataFrame:
    """Hydrate true EPA Level IV codes, SGMC lithology, climate/soil, and metadata from SQLite."""
    if df.empty or "catalogNumber" not in df.columns or db_path is None or not Path(db_path).is_file():
        return df
    out = df.copy()
    con = sqlite3.connect(f"file:{Path(db_path).resolve()}?mode=ro", uri=True)
    try:
        tbls = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "vouchers" in tbls:
            v_avail = {r[1] for r in con.execute("PRAGMA table_info(vouchers);").fetchall()}
            v_sel = [c for c in _V_HYDRATE_COLS if c in v_avail]
            if v_sel:
                vdf = pd.read_sql_query(f"SELECT catalogNumber, {', '.join(v_sel)} FROM vouchers;", con)
                vdf = vdf.drop_duplicates(subset=["catalogNumber"])
                v_map = vdf.set_index("catalogNumber")
                cats = out["catalogNumber"].astype(str).str.strip()
                for col in v_sel:
                    mapped = cats.map(v_map[col])
                    out[col] = mapped if col not in out.columns else _fill_missing_series(out[col], mapped)
        if "environmental_cache" in tbls:
            ec_avail = {r[1] for r in con.execute("PRAGMA table_info(environmental_cache);").fetchall()}
            ec_sel = [c for c in _EC_HYDRATE_COLS if c in ec_avail]
            if ec_sel:
                key_cols = [c for c in ("catalogNumber", "lat_lon_key") if c in ec_avail]
                ec_df = pd.read_sql_query(f"SELECT {', '.join(key_cols + ec_sel)} FROM environmental_cache;", con)
                cats = out["catalogNumber"].astype(str).str.strip()
                llk_ser = pd.Series("", index=out.index)
                if {"decimalLatitude", "decimalLongitude"}.issubset(out.columns):
                    la = pd.to_numeric(out["decimalLatitude"], errors="coerce")
                    lo = pd.to_numeric(out["decimalLongitude"], errors="coerce")
                    ok = la.notna() & lo.notna()
                    llk_ser.loc[ok] = la[ok].map(lambda x: f"{x:.5f}") + "_" + lo[ok].map(lambda x: f"{x:.5f}")
                by_cat = ec_df.dropna(subset=["catalogNumber"]).drop_duplicates(subset=["catalogNumber"]).set_index("catalogNumber") if "catalogNumber" in ec_df.columns else None
                by_llk = ec_df.dropna(subset=["lat_lon_key"]).drop_duplicates(subset=["lat_lon_key"]).set_index("lat_lon_key") if "lat_lon_key" in ec_df.columns else None
                for col in ec_sel:
                    vals = cats.map(by_cat[col]) if by_cat is not None else pd.Series(float("nan"), index=out.index)
                    if by_llk is not None:
                        v_llk = llk_ser.map(by_llk[col])
                        vals = vals.where(vals.notna() & (vals.astype(str).str.strip() != ""), v_llk)
                    out[col] = vals if col not in out.columns else _fill_missing_series(out[col], vals)
    finally:
        con.close()
    return out


def load_recruitment_search_corpus(
    *,
    source_run_dir: Path,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
    db_path: Optional[Path] = None,
    concepts: Optional[Sequence[Dict[str, Any]]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load purified master cohort hydrated from SQLite, Leiden complex peers, and non-taphonomic quarantines."""
    master_df = pd.DataFrame()
    if novel_dir is not None and (Path(novel_dir) / "_inputs" / "master_with_novel.csv").is_file():
        master_df = _read_df(Path(novel_dir) / "_inputs" / "master_with_novel.csv")
    tdir = Path(source_run_dir) / "data" / "tables"
    tq, mf = _read_df(tdir / "triage_queue.csv"), _read_df(tdir / "morphometric_flags.csv")
    if master_df.empty:
        mc = _read_df(tdir / "multimodal_conflict_flags.csv")
        master_df = tq if not tq.empty else mf
        for aux in (mf, mc):
            if aux.empty or master_df.empty or "catalogNumber" not in aux.columns:
                continue
            add_cols = [c for c in aux.columns if c not in master_df.columns]
            if add_cols:
                master_df = master_df.merge(aux[["catalogNumber", *add_cols]].drop_duplicates(subset=["catalogNumber"]), on="catalogNumber", how="left")
    elif not master_df.empty and "catalogNumber" in master_df.columns:
        pf_cols = ("pf_hgb_predicted_taxon", "pf_lda_predicted_taxon", "cda_predicted_taxon", "bf_prior_free_vs_given", "taxonomic_treatment_subtype")
        for aux in (mf, tq):
            if aux.empty or "catalogNumber" not in aux.columns:
                continue
            jk = ["catalogNumber", "plant_individual_id"] if ("plant_individual_id" in master_df.columns and "plant_individual_id" in aux.columns) else ["catalogNumber"]
            need = [c for c in pf_cols if c in aux.columns and (c not in master_df.columns or master_df[c].isna().all())]
            if need:
                master_df = master_df.drop(columns=[c for c in need if c in master_df.columns]).merge(aux[[*jk, *need]].drop_duplicates(subset=jk), on=jk, how="left")
    eff_nov_dir = Path(novel_dir) if (novel_dir is not None and Path(novel_dir).is_dir()) else None
    if eff_nov_dir is None and parent_dir is not None:
        for nm in ("08_novel_taxa_evaluation", "01_novel_taxa_evaluation"):
            cand_nd = Path(parent_dir) / nm
            if cand_nd.is_dir():
                eff_nov_dir = cand_nd
                break
    if eff_nov_dir is not None and not master_df.empty and "catalogNumber" in master_df.columns:
        det_v = _read_df(eff_nov_dir / "Novel_Taxa_Voucher_Details.csv")
        have_cats = set(master_df["catalogNumber"].fillna("").astype(str).str.strip())
        if not det_v.empty and "catalogNumber" in det_v.columns:
            miss_v = det_v[~det_v["catalogNumber"].fillna("").astype(str).str.strip().isin(have_cats)]
            if not miss_v.empty:
                master_df = pd.concat([master_df, miss_v], ignore_index=True)
    master_df = hydrate_master_from_sqlite(master_df, db_path)

    comp_df = pd.DataFrame()
    for cp in (
        Path(source_run_dir) / "outputs" / "reports" / "empirical_taxon_complexes.csv",
        (Path(parent_dir) / "00_genus_wide" / "02_purified_genus" / "outputs" / "reports" / "empirical_taxon_complexes.csv") if parent_dir else None,
    ):
        if cp is not None and cp.is_file() and cp.stat().st_size > 4:
            comp_df = _read_df(cp)
            break

    quar_frames: List[pd.DataFrame] = []
    if parent_dir is not None and Path(parent_dir).is_dir():
        cand_tqs = list(Path(parent_dir).glob("00_genus_wide/*/data/tables/triage_queue.csv"))
        cand_tqs.extend(Path(parent_dir).glob("*/02_complex_triage/data/tables/triage_queue.csv"))
        for tqp in sorted(set(cand_tqs)):
            qdf = _read_df(tqp)
            if qdf.empty or "taxonomic_treatment_subtype" not in qdf.columns:
                continue
            sub_mask = qdf["taxonomic_treatment_subtype"].fillna("").astype(str).str.strip().isin(NON_TAPH_QUARANTINE_SUBTYPES)
            if sub_mask.any():
                quar_frames.append(qdf.loc[sub_mask].copy())
    quar_df = pd.concat(quar_frames, ignore_index=True) if quar_frames else pd.DataFrame()
    if not quar_df.empty:
        quar_df = hydrate_master_from_sqlite(quar_df, db_path)
    quar_cats: Set[str] = {_nz(x) for x in quar_df["catalogNumber"].tolist() if _nz(x)} if (not quar_df.empty and "catalogNumber" in quar_df.columns) else set()
    tgt_parents = {_nz(c.get("parent_species")) for c in (concepts or ()) if _nz(c.get("parent_species"))}
    anc_cats: Set[str] = set()
    for c in (concepts or ()):
        anc_cats.update(_nz(x) for x in re.split(r"[;|,]+", _nz(c.get("anchor_catalog_numbers"))) if _nz(x))
    master_df = supplement_and_hydrate_tier_a_organs(
        master_df, db_path, target_parents=tgt_parents, anchor_catalogs=anc_cats, quarantine_cats=quar_cats,
    )
    master_df = hydrate_master_from_sqlite(master_df, db_path)
    eff_parent_dir = parent_dir if (parent_dir is not None and Path(parent_dir).is_dir()) else (
        Path(source_run_dir).parent.parent if Path(source_run_dir).parent.name == "00_genus_wide" else None
    )
    master_df = apply_wave_b1_ledger_evictions(master_df, eff_parent_dir)
    return master_df, comp_df, quar_df
