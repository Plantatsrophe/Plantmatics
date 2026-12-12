"""In-situ field & lab ecological table adapters: lab soils, microclimate loggers, community plots, & pollinators."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

from plantmatics.ecology.intake.adapters_spatial import parse_doy_from_date


def _read_delim(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)


def _to_float(val: Any) -> Optional[float]:
    s = str(val or "").strip()
    if not s or s.lower() in ("na", "nan", "null", "none"):
        return None
    try:
        fv = float(s)
        return fv if math.isfinite(fv) else None
    except ValueError:
        return None


def parse_lab_soil_chemistry(path: Path) -> List[Dict[str, Any]]:
    """Parse lab soil chemistry assays (pH, Ca, Mg, Ca:Mg serpentine ratio, EC, N/P/K, substrate)."""
    df = _read_delim(path)
    if df.empty:
        return []
    cmap = {str(c).strip().lower(): c for c in df.columns}
    def _pick(*names: str) -> Optional[str]:
        return next((cmap[n] for n in names if n in cmap), None)

    c_id = _pick("catalognumber", "voucher", "site_id", "sample_id", "id") or df.columns[0]
    c_sp = _pick("species_standardized", "taxon", "species", "scientificname")
    c_ph = _pick("soil_ph", "ph", "ph_h2o", "ph_cacl2")
    c_ca = _pick("ca_ppm", "ca", "calcium")
    c_mg = _pick("mg_ppm", "mg", "magnesium")
    c_cm = _pick("ca_mg_ratio", "ca_mg")
    c_ec = _pick("ec_us", "ec_ds", "ec", "salinity")
    c_om = _pick("organic_matter", "om_pct", "soc", "carbon")
    c_moist = _pick("soil_moisture", "moisture_pct", "vwc")
    c_sub = _pick("substrate_type", "substrate", "bedrock", "rock_type", "habitat")

    out: List[Dict[str, Any]] = []
    for rec in df.to_dict("records"):
        cid = str(rec.get(c_id, "")).strip()
        if not cid:
            continue
        ca = _to_float(rec.get(c_ca)) if c_ca else None
        mg = _to_float(rec.get(c_mg)) if c_mg else None
        ratio = _to_float(rec.get(c_cm)) if c_cm else None
        if ratio is None and ca is not None and mg is not None and mg > 1e-6:
            ratio = round(ca / mg, 4)
        out.append({
            "catalogNumber": cid,
            "species_standardized": str(rec.get(c_sp, "")).strip() if c_sp else "",
            "lab_soil_ph": _to_float(rec.get(c_ph)) if c_ph else None,
            "lab_ca_ppm": ca,
            "lab_mg_ppm": mg,
            "lab_ca_mg_ratio": ratio,
            "is_serpentine_ultramafic": (1 if (ratio is not None and ratio < 1.0) else 0),
            "lab_ec_us": _to_float(rec.get(c_ec)) if c_ec else None,
            "lab_organic_matter": _to_float(rec.get(c_om)) if c_om else None,
            "lab_soil_moisture": _to_float(rec.get(c_moist)) if c_moist else None,
            "substrate_type": str(rec.get(c_sub, "")).strip() if c_sub else "",
        })
    return out


def parse_microclimate_logger(path: Path) -> List[Dict[str, Any]]:
    """Aggregate field microclimate/canopy logger tables per voucher/site."""
    df = _read_delim(path)
    if df.empty:
        return []
    cmap = {str(c).strip().lower(): c for c in df.columns}
    def _pick(*names: str) -> Optional[str]:
        return next((cmap[n] for n in names if n in cmap), None)

    c_id = _pick("catalognumber", "site_id", "logger_id", "voucher", "id") or df.columns[0]
    c_sp = _pick("species_standardized", "taxon", "species")
    num_fields = {
        "micro_soil_temp_c": _pick("soil_temp_c", "soil_temp", "t_soil"),
        "micro_air_temp_c": _pick("air_temp_c", "air_temp", "t_air"),
        "micro_vpd_kpa": _pick("vpd_kpa", "vpd"),
        "micro_canopy_openness": _pick("canopy_openness", "canopy_cover", "openness"),
        "micro_par_umol": _pick("par_umol", "par", "light_lux"),
        "micro_snowmelt_doy": _pick("snowmelt_doy"),
    }

    grouped: Dict[str, Dict[str, Any]] = {}
    for rec in df.to_dict("records"):
        cid = str(rec.get(c_id, "")).strip()
        if not cid:
            continue
        bucket = grouped.setdefault(cid, {
            "catalogNumber": cid,
            "species_standardized": str(rec.get(c_sp, "")).strip() if c_sp else "",
            "_vals": {k: [] for k in num_fields},
        })
        if c_sp and rec.get(c_sp) and not bucket["species_standardized"]:
            bucket["species_standardized"] = str(rec[c_sp]).strip()
        for out_k, col_nm in num_fields.items():
            if col_nm:
                fv = _to_float(rec.get(col_nm))
                if fv is not None:
                    bucket["_vals"][out_k].append(fv)

    out: List[Dict[str, Any]] = []
    for bucket in grouped.values():
        row: Dict[str, Any] = {
            "catalogNumber": bucket["catalogNumber"],
            "species_standardized": bucket["species_standardized"],
        }
        for out_k, vals in bucket["_vals"].items():
            row[out_k] = round(sum(vals) / len(vals), 4) if vals else None
        out.append(row)
    return out


def parse_community_plot_matrix(path: Path) -> Tuple[List[str], List[str], pd.DataFrame]:
    """Parse site/voucher x associate-species community matrix cleanly."""
    df = _read_delim(path)
    if df.empty or df.shape[1] < 3:
        return [], [], pd.DataFrame()
    cmap = {str(c).strip().lower(): c for c in df.columns}
    c_id = cmap.get("catalognumber") or cmap.get("site_id") or cmap.get("plot_id") or df.columns[0]
    c_sp = cmap.get("species_standardized") or cmap.get("focal_taxon") or cmap.get("taxon") or cmap.get("species")
    meta_cols = {c_id} | ({c_sp} if c_sp else set())
    assoc_cols = [c for c in df.columns if c not in meta_cols]
    if not assoc_cols:
        return [], [], pd.DataFrame()

    num_df = df[assoc_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    clean_df = pd.DataFrame({
        "catalogNumber": df[c_id].astype(str).str.strip(),
        "species_standardized": df[c_sp].astype(str).str.strip() if c_sp else "",
    })
    clean_df = pd.concat([clean_df, num_df], axis=1)
    return clean_df["catalogNumber"].tolist(), assoc_cols, clean_df


def parse_phenology_pollinator_table(path: Path) -> List[Dict[str, Any]]:
    """Parse field phenology (date/DOY/phenophase) and pollinator guild observation logs."""
    df = _read_delim(path)
    if df.empty:
        return []
    cmap = {str(c).strip().lower(): c for c in df.columns}
    def _pick(*names: str) -> Optional[str]:
        return next((cmap[n] for n in names if n in cmap), None)

    c_id = _pick("catalognumber", "voucher", "obs_id", "site_id", "id") or df.columns[0]
    c_sp = _pick("species_standardized", "taxon", "species", "scientificname")
    c_dt = _pick("eventdate", "flowering_date", "sporulation_date", "date")
    c_doy = _pick("anthesis_doy", "flowering_doy", "doy")
    c_ph = _pick("phenophase", "stage", "reproductive_state")
    c_pol = _pick("pollinator_guild", "pollinator", "visitor_guild", "floral_visitor")

    out: List[Dict[str, Any]] = []
    for rec in df.to_dict("records"):
        cid = str(rec.get(c_id, "")).strip()
        sp = str(rec.get(c_sp, "")).strip() if c_sp else ""
        dt_s = str(rec.get(c_dt, "")).strip() if c_dt else ""
        doy = None
        if c_doy and rec.get(c_doy):
            fv = _to_float(rec.get(c_doy))
            if fv is not None and 1 <= int(round(fv)) <= 366:
                doy = int(round(fv))
        if doy is None and dt_s:
            doy = parse_doy_from_date(dt_s)
        if cid or sp:
            out.append({
                "catalogNumber": cid,
                "species_standardized": sp,
                "eventDate": dt_s,
                "doy": doy,
                "phenophase": str(rec.get(c_ph, "")).strip() if c_ph else "",
                "pollinator_guild": str(rec.get(c_pol, "")).strip() if c_pol else "",
            })
    return out
