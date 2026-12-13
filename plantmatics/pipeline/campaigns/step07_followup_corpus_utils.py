#!/usr/bin/env python3
"""Corpus hydration, Stage 6A/6B/C2 concept collection, and VHC rival loading for Stage 9."""

from __future__ import annotations

from pathlib import Path
import sqlite3
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd

from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import format_icn_slip_determination_label

STAGE6B_TRIGGER_VERDICTS = frozenset({
    "Resurrect_as_Distinct_Species",
    "Elevate_to_Distinct_Species",
    "Resurrect_as_Valid_Variety",
    "Recognize_Valid_Variety",
    "Retain_Recognized_Variety",
})
PHASE_C2_TRIGGER_RANKS = frozenset({
    "Recommended_New_Species",
    "Recommended_Infraspecific_Variety",
    "Candidate_New_Species_Pending_DNA",
    "Candidate_New_Species_Pending_Nuclear_Data",
    "Candidate_Allopolyploid_Species",
    "Candidate_Apomictic_Microspecies",
})
STAGE6A_TRIGGER_RANKS = frozenset({
    "Distinct_Species_Candidate",
    "Formal_Subspecies_or_Variety",
})
NON_TAPH_QUARANTINE_SUBTYPES = frozenset({
    "Misidentification_Exclude_Ambiguous",
    "Unsequenced_Intergrade_Quarantine",
    "Inbound_Reassignment_Rejected",
})

_EC_HYDRATE_COLS: Tuple[str, ...] = (
    "epa_l4_code", "sgmc_lithology_class", "is_azonal_lithology",
    "dtb_abs_cm_250m", "outcrop_ler_10km", "ssurgo_disk_outcrop_prob",
    "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "fine_bedrock_depth_cm",
    "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "topo_tri_500m",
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
        sup_expr = "COALESCE(is_superseded_by_specialist, 0) = 0" if "is_superseded_by_specialist" in vhc_cols else "1 = 1"
        rows = con.execute(
            f"SELECT concept_id, parent_species, catalogNumber, assignment_role, authority_tier, {typ_col} "
            f"FROM voucher_historical_concepts WHERE {sup_expr};"
        ).fetchall()
        rv_rows: List[Dict[str, Any]] = []
        for cid, par, cat, role, tier, is_typ in rows:
            cid_s, par_s, cat_s, role_s, tier_s = _nz(cid), _nz(par), _nz(cat), _nz(role), _nz(tier)
            if not cat_s or role_s == "Forma_Polymorphism":
                continue
            if role_s in {"Autonym_Control", "Homotypic_Parent_Type"} and par_s:
                aut_map.setdefault(par_s, set()).add(cat_s)
                rv_rows.append({
                    "catalogNumber": cat_s, "concept_id": cid_s, "parent_species": par_s,
                    "assignment_role": role_s, "authority_tier": tier_s, "is_recognized_rival": True,
                })
            elif cid_s and (not role_s or role_s == "Candidate_Concept"):
                anc_map.setdefault(cid_s, set()).add(cat_s)
                if int(is_typ or 0) == 1 or tier_s == "Tier_0_Type":
                    typ_map.setdefault(cid_s, set()).add(cat_s)
                rv_rows.append({
                    "catalogNumber": cat_s, "concept_id": cid_s, "parent_species": par_s,
                    "assignment_role": role_s or "Candidate_Concept", "authority_tier": tier_s,
                    "is_recognized_rival": cid_s in recog_cids,
                })
        rv_df = pd.DataFrame(rv_rows) if rv_rows else empty_rv
    finally:
        con.close()
    return anc_map, typ_map, aut_map, rv_df


def _stage4_thinned_optimal_k(stage6_dir: Path) -> Optional[int]:
    """Read Stage 4 spatial-thin optimal K for the sibling species directory when present."""
    for sub_d in ("04_spatial_thin_field_audit", "04_spatial_thinning_audit"):
        s4_sum = stage6_dir.parent / sub_d / "data" / "tables" / "spatial_thinning_audit_summary.csv"
        sdf = _read_df(s4_sum)
        if not sdf.empty and "thinned_optimal_k" in sdf.columns:
            k_val = _to_float_opt(sdf["thinned_optimal_k"].iloc[0])
            if k_val is not None:
                return int(round(k_val))
        s4_gmm = stage6_dir.parent / sub_d / "data" / "tables" / "gmm_bic_model_selection.csv"
        gdf = _read_df(s4_gmm)
        if gdf.empty:
            continue
        for col in ("is_optimal", "selected", "is_selected"):
            if col in gdf.columns:
                hit = gdf[gdf[col].apply(_to_bool)]
                if not hit.empty and "K" in hit.columns:
                    k_val = _to_float_opt(hit["K"].iloc[0])
                    return int(round(k_val)) if k_val is not None else None
        if {"K", "BIC"}.issubset(gdf.columns):
            sub = gdf.copy()
            sub["_bic"] = pd.to_numeric(sub["BIC"], errors="coerce")
            sub = sub.dropna(subset=["_bic"]).sort_values("_bic", ascending=False)
            if not sub.empty:
                k_val = _to_float_opt(sub["K"].iloc[0])
                return int(round(k_val)) if k_val is not None else None
    return None


def _stage6a_passes_conservative_delimitation_gate(stage6_dir: Path, rec: Dict[str, Any]) -> bool:
    """Require conformal diagnosability plus either (a) verified genomic allopatry or (b) persistent non-plastic ecotype."""
    if "passes_conformal_diagnosability" in rec and not _to_bool(rec.get("passes_conformal_diagnosability")):
        return False
    is_allo = _to_bool(rec.get("is_verified_biological_allopatry"))
    gdi = _to_float_opt(rec.get("median_coalescent_gdi"))
    step_p = _to_float_opt(rec.get("non_clinal_step_p"))
    if is_allo and gdi is not None and gdi >= 0.50 and (step_p is None or step_p < 0.05):
        return True
    eco_gate = _nz(rec.get("ecotype_biological_gate_status")).lower()
    if "plasticity" in eco_gate or "facultative" in eco_gate:
        return False
    s4_k = _stage4_thinned_optimal_k(stage6_dir)
    if s4_k is not None and s4_k < 2:
        return False
    s4_pers = _nz(rec.get("stage4_spatial_persistence")).lower()
    if s4_pers and any(b in s4_pers for b in ("collapse", "fail", "unimodal", "k=1", "k_1")):
        return False
    zj = _to_float_opt(rec.get("zj_tol_sep_50"))
    has_key = _to_bool(rec.get("has_non_overlapping_key_trait"))
    barriers = _nz(rec.get("organismal_corroborating_barriers")).lower()
    has_bar = bool(barriers) and barriers not in {"none", "false", "0"}
    if zj is not None and zj <= 0.0 and not has_key and not has_bar:
        return False
    return True


def collect_delimited_taxa_concepts(
    *,
    parent_dir: Optional[Path] = None,
    novel_dir: Optional[Path] = None,
    stage6_dirs: Optional[Sequence[Path]] = None,
    db_path: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Collect qualifying Stage 6B historical concepts, vetted Stage 6A lineages, and Phase C2 novel taxa."""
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
                if not _stage6a_passes_conservative_delimitation_gate(d6, rec):
                    continue
                par_sp = _nz(rec.get("focal_taxon") or rec.get("parent_species")) or par_guess
                sub_t = tq_df[tq_df["candidate_lineage"].fillna("").astype(str).str.strip() == lin]
                ancs = sorted({_nz(x) for x in sub_t["catalogNumber"].tolist() if _nz(x)})
                if len(ancs) < 2:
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
                v_cats.update(_nz(x) for x in sub_v["catalogNumber"].tolist() if _nz(x))
            if rk == "Matches_Confirmed_Variety":
                m_var = _nz(rec.get("matched_confirmed_variety")).lower()
                for c_obj in concepts.values():
                    if c_obj["source_stage"] == "Stage_6B_Historical" and c_obj["target_taxon_label"].lower() == m_var:
                        merged_anc = sorted(set(c_obj["anchor_catalog_numbers"].split(";")) | v_cats - {""})
                        c_obj["anchor_catalog_numbers"] = ";".join(merged_anc)
                continue
            if rk not in PHASE_C2_TRIGGER_RANKS or len(v_cats) < 2:
                continue
            par_sp = _nz(rec.get("target_parent_or_sister") or rec.get("morph_nearest_taxon"))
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
            }
            c_rec["formal_or_provisional_name"] = format_icn_slip_determination_label(c_rec)
            concepts[eid] = c_rec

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
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load purified master cohort hydrated from SQLite, Leiden complex peers, and non-taphonomic quarantines."""
    master_df = pd.DataFrame()
    if novel_dir is not None and (Path(novel_dir) / "_inputs" / "master_with_novel.csv").is_file():
        master_df = _read_df(Path(novel_dir) / "_inputs" / "master_with_novel.csv")
    if master_df.empty:
        tdir = Path(source_run_dir) / "data" / "tables"
        tq = _read_df(tdir / "triage_queue.csv")
        mf = _read_df(tdir / "morphometric_flags.csv")
        mc = _read_df(tdir / "multimodal_conflict_flags.csv")
        master_df = tq if not tq.empty else mf
        for aux in (mf, mc):
            if aux.empty or master_df.empty or "catalogNumber" not in aux.columns:
                continue
            add_cols = [c for c in aux.columns if c not in master_df.columns]
            if add_cols:
                aux_ded = aux[["catalogNumber", *add_cols]].drop_duplicates(subset=["catalogNumber"])
                master_df = master_df.merge(aux_ded, on="catalogNumber", how="left")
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
    return master_df, comp_df, quar_df
