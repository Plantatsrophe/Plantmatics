"""Tier-A SQLite voucher supplementation and scalar organ-trait hydration for Stage 9 recruitment."""

from __future__ import annotations

import math
from pathlib import Path
import sqlite3
from typing import Any, Collection, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

_V_SUPP_COLS: Tuple[str, ...] = (
    "catalogNumber", "institutionCode", "scientificName", "species_raw", "species_standardized",
    "recordedBy", "recordNumber", "identifiedBy", "determiner_tier", "type_status",
    "county", "stateProvince", "locality", "decimalLatitude", "decimalLongitude",
    "coordinateUncertainty", "year", "month", "day", "eventDate", "doy", "regional_group",
    "exsiccatae_key", "is_primary_duplicate", "exsiccatae_taxonomic_conflict",
    "is_centroid_or_inst_coord", "is_sensitive_locality", "is_calibrated_mm",
    "concept_synonymy_status", "novel_entity_id", "qc_status",
)
_PI_COLS: Tuple[str, ...] = (
    "plant_height_cm", "plant_height_mm", "petiole_length_mm", "blade_length_mm",
    "petiole_to_blade_ratio", "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm",
)
_LEAF_MED_COLS: Tuple[str, ...] = (
    "blade_length_mm", "blade_width_mm", "aspect_ratio", "solidity", "circularity",
    "basal_cordate_index", "margin_serration_index", "petiole_to_blade_ratio",
    "sinus_indentation_ratio", "lateral_lobe_count", "blade_cie_l_q85_sheet_delta",
    "vest_white_wool_frac", "vest_wool_whiteness_idx", "vest_gabor_fine", "is_calibrated_mm",
)
_REPRO_COLS: Tuple[str, ...] = (
    "capitula_count", "total_capitula", "involucre_height_mm", "corymb_span_mm",
    "corymb_flatness_ratio", "phyllary_tip_melanism_l", "is_verified_anthesis",
)


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _is_numbered_exs(val: Any) -> bool:
    s = _nz(val).lower()
    return bool(s and any(ch.isdigit() for ch in s) and "_sn_" not in s and not s.endswith("_sn") and s != "s.n.")


def _fill_missing(existing: pd.Series, fill_vals: pd.Series) -> pd.Series:
    miss = existing.isna() | (existing.astype(str).str.strip().isin({"", "NA", "nan", "None"}))
    if not bool(miss.any()):
        return existing
    if pd.api.types.is_bool_dtype(existing):
        bv = fill_vals.map(lambda v: v if isinstance(v, bool) else _nz(v).lower() in {"1", "true", "t", "yes", "y"})
        return existing.where(~miss, bv)
    if pd.api.types.is_numeric_dtype(existing):
        return existing.astype(float).where(~miss, pd.to_numeric(fill_vals, errors="coerce"))
    return existing.astype(object).where(~miss, fill_vals.astype(object))


def _apply_mapped_cols(out: pd.DataFrame, cats_out: pd.Series, ref_df: pd.DataFrame, cols: Sequence[str]) -> pd.DataFrame:
    """Batch-apply mapped columns onto `out` without pandas column-by-column fragmentation warnings."""
    new_cols: Dict[str, pd.Series] = {}
    for c in cols:
        if c not in ref_df.columns:
            continue
        mapped = cats_out.map(ref_df[c])
        if c in out.columns:
            out[c] = _fill_missing(out[c], mapped)
        else:
            new_cols[c] = mapped
    if new_cols:
        out = pd.concat([out, pd.DataFrame(new_cols, index=out.index)], axis=1)
    return out


def supplement_and_hydrate_tier_a_organs(
    master_df: pd.DataFrame,
    db_path: Optional[Path],
    *,
    target_parents: Collection[str] = (),
    anchor_catalogs: Collection[str] = (),
    quarantine_cats: Collection[str] = (),
) -> pd.DataFrame:
    """
    Append missing Tier-A `qc_status = 'PASS'` parent-species vouchers and non-primary exsiccatae
    duplicates (`is_primary_duplicate = 0`) absent from `triage_queue.csv`, and backfill missing
    scalar organ and reproductive traits from `plant_individuals`, `extracted_leaves`, and
    `voucher_reproductive_phenology` (vectorized; zero `iterrows()`).
    """
    if db_path is None or not Path(db_path).is_file():
        return master_df
    out = master_df.copy() if isinstance(master_df, pd.DataFrame) else pd.DataFrame()
    con = sqlite3.connect(f"file:{Path(db_path).resolve()}?mode=ro", uri=True)
    try:
        tbls = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "vouchers" not in tbls:
            return out
        v_avail = {r[1] for r in con.execute("PRAGMA table_info(vouchers);").fetchall()}
        v_sel = [c for c in _V_SUPP_COLS if c in v_avail]
        if "catalogNumber" not in v_sel:
            return out

        have_cats: Set[str] = (
            {_nz(x) for x in out["catalogNumber"].tolist() if _nz(x)}
            if (not out.empty and "catalogNumber" in out.columns)
            else set()
        )
        par_set = {_nz(p) for p in target_parents if _nz(p)}
        anc_set = {_nz(c) for c in anchor_catalogs if _nz(c)}
        quar_set = {_nz(c) for c in quarantine_cats if _nz(c)}
        exist_exs: Set[str] = set()
        if not out.empty and "exsiccatae_key" in out.columns:
            exist_exs.update(_nz(x) for x in out["exsiccatae_key"].tolist() if _is_numbered_exs(x))

        # Load candidate Tier-A vouchers matching target parents, anchors, or numbered exsiccatae keys
        v_all = pd.read_sql_query(f"SELECT {', '.join(v_sel)} FROM vouchers;", con)
        if not v_all.empty:
            v_all["catalogNumber"] = v_all["catalogNumber"].map(_nz)
            v_all = v_all[v_all["catalogNumber"] != ""].drop_duplicates(subset=["catalogNumber"])
            # Also collect numbered exsiccatae keys belonging to anchor_catalogs or target parents
            if "exsiccatae_key" in v_all.columns and anc_set:
                anc_exs = v_all.loc[v_all["catalogNumber"].isin(anc_set), "exsiccatae_key"].tolist()
                exist_exs.update(_nz(x) for x in anc_exs if _is_numbered_exs(x))

            qc_ok = (
                v_all["qc_status"].fillna("").astype(str).str.upper().eq("PASS")
                if "qc_status" in v_all.columns
                else pd.Series(True, index=v_all.index)
            )
            sp_ok = (
                v_all["species_standardized"].fillna("").astype(str).str.strip().isin(par_set)
                if (par_set and "species_standardized" in v_all.columns)
                else pd.Series(False, index=v_all.index)
            )
            anc_ok = v_all["catalogNumber"].isin(anc_set) if anc_set else pd.Series(False, index=v_all.index)
            exs_conf = (
                pd.to_numeric(v_all["exsiccatae_taxonomic_conflict"], errors="coerce").fillna(0).ne(0)
                if "exsiccatae_taxonomic_conflict" in v_all.columns
                else pd.Series(False, index=v_all.index)
            )
            exs_ok = (
                v_all["exsiccatae_key"].fillna("").astype(str).str.strip().isin(exist_exs) & (~exs_conf)
                if (exist_exs and "exsiccatae_key" in v_all.columns)
                else pd.Series(False, index=v_all.index)
            )
            need_append = (
                (~v_all["catalogNumber"].isin(have_cats))
                & (~v_all["catalogNumber"].isin(quar_set))
                & (anc_ok | (qc_ok & sp_ok) | (exs_ok & (sp_ok | qc_ok)))
            )
            miss_df = v_all.loc[need_append].copy()
            if not miss_df.empty:
                miss_df["plant_individual_id"] = 0
                out = pd.concat([out, miss_df], ignore_index=True) if not out.empty else miss_df

            # Backfill is_primary_duplicate and exsiccatae_taxonomic_conflict on all rows
            v_idx = v_all.set_index("catalogNumber")
            cats_out = out["catalogNumber"].astype(str).str.strip()
            out = _apply_mapped_cols(
                out, cats_out, v_idx,
                ("is_primary_duplicate", "exsiccatae_taxonomic_conflict", "is_calibrated_mm", "doy", "eventDate"),
            )

        if out.empty or "catalogNumber" not in out.columns:
            return out
        cats_out = out["catalogNumber"].astype(str).str.strip()
        keep_cat_set = set(cats_out[cats_out != ""].tolist())

        # Backfill scalar organ traits from plant_individuals
        if "plant_individuals" in tbls and keep_cat_set:
            pi_avail = {r[1] for r in con.execute("PRAGMA table_info(plant_individuals);").fetchall()}
            pi_sel = [c for c in _PI_COLS if c in pi_avail]
            if pi_sel:
                pi_df = pd.read_sql_query(f"SELECT catalogNumber, {', '.join(pi_sel)} FROM plant_individuals;", con)
                pi_df["catalogNumber"] = pi_df["catalogNumber"].map(_nz)
                pi_df = pi_df[pi_df["catalogNumber"].isin(keep_cat_set)]
                if not pi_df.empty:
                    for c in pi_sel:
                        pi_df[c] = pd.to_numeric(pi_df[c], errors="coerce")
                    pi_med = pi_df.groupby("catalogNumber", sort=False)[pi_sel].median()
                    out = _apply_mapped_cols(out, cats_out, pi_med, pi_sel)

        # Backfill basal/lower-zone leaf scalar medians from extracted_leaves
        if "extracted_leaves" in tbls and keep_cat_set:
            el_avail = {r[1] for r in con.execute("PRAGMA table_info(extracted_leaves);").fetchall()}
            el_sel = [c for c in _LEAF_MED_COLS if c in el_avail]
            if el_sel:
                extra_sel = [c for c in ("leaf_zone", "efa_qc_pass") if c in el_avail]
                el_df = pd.read_sql_query(
                    f"SELECT catalogNumber, {', '.join(extra_sel + el_sel)} FROM extracted_leaves;", con
                )
                el_df["catalogNumber"] = el_df["catalogNumber"].map(_nz)
                el_df = el_df[el_df["catalogNumber"].isin(keep_cat_set)]
                if not el_df.empty:
                    for c in el_sel:
                        el_df[c] = pd.to_numeric(el_df[c], errors="coerce")
                    if "leaf_zone" in el_df.columns:
                        lz = el_df["leaf_zone"].fillna("").astype(str).str.lower()
                        basal_df = el_df[lz.isin({"basal", "rosette", "lower_cauline", ""})]
                        if not basal_df.empty:
                            el_med = basal_df.groupby("catalogNumber", sort=False)[el_sel].median()
                            el_fb = el_df.groupby("catalogNumber", sort=False)[el_sel].median()
                            el_med = el_med.combine_first(el_fb)
                        else:
                            el_med = el_df.groupby("catalogNumber", sort=False)[el_sel].median()
                    else:
                        el_med = el_df.groupby("catalogNumber", sort=False)[el_sel].median()
                    out = _apply_mapped_cols(out, cats_out, el_med, el_sel)

        # Backfill reproductive/corymb scalar traits from voucher_reproductive_phenology
        if "voucher_reproductive_phenology" in tbls and keep_cat_set:
            vr_avail = {r[1] for r in con.execute("PRAGMA table_info(voucher_reproductive_phenology);").fetchall()}
            vr_sel = [c for c in _REPRO_COLS if c in vr_avail]
            if vr_sel:
                vr_df = pd.read_sql_query(
                    f"SELECT catalogNumber, {', '.join(vr_sel)} FROM voucher_reproductive_phenology;", con
                )
                vr_df["catalogNumber"] = vr_df["catalogNumber"].map(_nz)
                vr_df = vr_df[vr_df["catalogNumber"].isin(keep_cat_set)]
                if not vr_df.empty:
                    for c in vr_sel:
                        vr_df[c] = pd.to_numeric(vr_df[c], errors="coerce")
                    vr_med = vr_df.groupby("catalogNumber", sort=False)[vr_sel].median()
                    out = _apply_mapped_cols(out, cats_out, vr_med, vr_sel)
                    cap_col = "capitula_count" if "capitula_count" in out.columns else ("total_capitula" if "total_capitula" in out.columns else "")
                    if cap_col:
                        cap_v = pd.to_numeric(out[cap_col], errors="coerce")
                        lcap = pd.Series(np.where(cap_v.notna() & (cap_v >= 1.0), np.log1p(cap_v), np.nan), index=out.index)
                        if "log1p_capitulum_count" in out.columns:
                            out["log1p_capitulum_count"] = _fill_missing(out["log1p_capitulum_count"], lcap)
                        else:
                            out = pd.concat([out, pd.DataFrame({"log1p_capitulum_count": lcap}, index=out.index)], axis=1)
    finally:
        con.close()
    return out


__all__ = ("supplement_and_hydrate_tier_a_organs",)
