"""Named candidate entity identity (`novel_entity_id`) and sympatric context detection for Putative Novel Queries."""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from scripts.core.step01_novel_query_utils import (
    NOVEL_CONCEPT_STATUS,
    NOVEL_SPECIES_LABEL,
    load_user_query_vouchers,
)

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]


def _clean_str(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, float) and math.isnan(val):
        return ""
    s = re.sub(r"\s+", " ", str(val).strip())
    return "" if s.lower() in {"nan", "none", "null", "na", "n/a"} else s


def _norm_cat(val: Any) -> str:
    return _clean_str(val).upper()


def _haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r_km = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp * 0.5) ** 2 + math.cos(p1) * math.cos(p2) * (math.sin(dl * 0.5) ** 2)
    return 2.0 * r_km * math.asin(min(1.0, math.sqrt(max(0.0, a))))


def _safe_float(val: Any) -> Optional[float]:
    if val is None or isinstance(val, bool):
        return None
    try:
        f = float(val)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def is_putative_novel_row(rec: Mapping[str, Any], user_q_map: Optional[Mapping[str, Mapping[str, str]]] = None) -> bool:
    """Return True when a voucher or genomic row represents a Putative Novel Query (`Packera sp. nov.`)."""
    sp = _clean_str(rec.get("species_standardized")).lower()
    cs = _clean_str(rec.get("concept_synonymy_status"))
    cat_u = _norm_cat(rec.get("catalogNumber"))
    if sp == NOVEL_SPECIES_LABEL.lower() or cs == NOVEL_CONCEPT_STATUS:
        return True
    if user_q_map and cat_u and cat_u in user_q_map:
        return True
    return False


def resolve_novel_population_override(
    catalog_number: Any,
    user_q_map: Optional[Mapping[str, Mapping[str, str]]],
) -> Optional[str]:
    """Return the authoritative curated `population_id` from `user_query_vouchers.csv`, overriding sample-ID tokens."""
    if not user_q_map:
        return None
    cat_u = _norm_cat(catalog_number)
    if not cat_u or cat_u not in user_q_map:
        return None
    pop = _clean_str(user_q_map[cat_u].get("population_id"))
    return pop or None


def resolve_novel_entity_id(
    catalog_number: Any,
    user_q_map: Optional[Mapping[str, Mapping[str, str]]] = None,
    *,
    exsiccatae_key: Any = "",
    shared_exsiccatae_keys: Optional[Set[str]] = None,
    replicate_pair_id: Any = "",
    shared_replicate_ids: Optional[Set[str]] = None,
    explicit_entity_id: Any = "",
) -> str:
    """
    Resolve deterministic `novel_entity_id` with explicit opt-in grouping ONLY (zero geographic auto-merging).

    Precedence:
      1. Explicit curated `population_id` from `data/taxonomy/user_query_vouchers.csv` (matching Brandon's project/sequencing IDs such as PACAURFK1, PACPAUPAR1, PACPAUVAL1, PACMILVAL1).
      2. Pre-populated explicit `novel_entity_id` (if not a generic placeholder).
      3. Shared numbered `exsiccatae_key` when >= 2 novel sheets belong to the exact same exsiccatae gathering.
      4. Shared `replicate_pair_id` when >= 2 rows represent sequencing replicates of the same voucher/individual.
      5. Individual per-sheet herbarium `catalogNumber` (e.g., NCU00441996) so sympatric convergence / hybrid-swarm sheets are never merged.
    """
    cat_raw = _clean_str(catalog_number)
    curated_pop = resolve_novel_population_override(cat_raw, user_q_map)
    if curated_pop:
        return curated_pop

    exp = _clean_str(explicit_entity_id)
    if exp.startswith("SOLO_"):
        exp = exp[5:]
    if exp and exp.lower() not in {"packera sp. nov.", "unknown", "putative_novel_query"}:
        return exp

    ex_k = _clean_str(exsiccatae_key)
    if ex_k and shared_exsiccatae_keys and ex_k.lower() in shared_exsiccatae_keys:
        tok = re.sub(r"[^A-Za-z0-9]+", "_", ex_k).strip("_").upper()
        if tok:
            return f"EXS_{tok[:40]}"

    rep_k = _clean_str(replicate_pair_id)
    if rep_k and shared_replicate_ids and rep_k.upper() in shared_replicate_ids:
        tok = re.sub(r"[^A-Za-z0-9]+", "_", rep_k).strip("_").upper()
        if tok:
            return f"{tok[:40]}"

    cat_tok = re.sub(r"[^A-Za-z0-9_+-]+", "", cat_raw) or "UNKNOWN"
    return cat_tok


def assign_novel_entity_ids(
    df: Any,
    workspace_root: Optional[Path] = None,
    user_q_map: Optional[Mapping[str, Mapping[str, str]]] = None,
) -> Any:
    """Annotate `Putative_Novel_Query` rows in `df` with deterministic `novel_entity_id` (zero geographic merging)."""
    if pd is None or df is None or df.empty:
        return df
    out = df.copy()
    if user_q_map is None and workspace_root is not None:
        user_q_map = load_user_query_vouchers(workspace_root)
    uq = user_q_map or {}

    if "novel_entity_id" not in out.columns:
        out["novel_entity_id"] = ""

    novel_indices: List[Any] = []
    ex_counts: Dict[str, Set[str]] = {}
    rep_counts: Dict[str, Set[str]] = {}

    for idx, row in out.iterrows():
        rec = row.to_dict()
        if not is_putative_novel_row(rec, uq):
            continue
        novel_indices.append(idx)
        cat_u = _norm_cat(rec.get("catalogNumber"))
        if resolve_novel_population_override(cat_u, uq):
            continue
        ex_k = _clean_str(rec.get("exsiccatae_key")).lower()
        if ex_k and "|" in ex_k and cat_u:
            ex_counts.setdefault(ex_k, set()).add(cat_u)
        rep_k = _clean_str(rec.get("replicate_pair_id") or rec.get("geno_replicate_pair_id")).upper()
        if rep_k and cat_u:
            rep_counts.setdefault(rep_k, set()).add(cat_u)

    shared_ex = {k for k, cats in ex_counts.items() if len(cats) >= 2}
    shared_rep = {k for k, cats in rep_counts.items() if len(cats) >= 2}

    for idx in novel_indices:
        row = out.loc[idx]
        eid = resolve_novel_entity_id(
            row.get("catalogNumber"),
            uq,
            exsiccatae_key=row.get("exsiccatae_key", ""),
            shared_exsiccatae_keys=shared_ex,
            replicate_pair_id=row.get("replicate_pair_id", row.get("geno_replicate_pair_id", "")),
            shared_replicate_ids=shared_rep,
            explicit_entity_id=row.get("novel_entity_id", ""),
        )
        out.at[idx, "novel_entity_id"] = eid
    return out


def detect_sympatric_novel_context(
    df: Any,
    *,
    max_km: float = 5.0,
    genomic_samples: Optional[Sequence[Mapping[str, Any]]] = None,
    workspace_root: Optional[Path] = None,
    user_q_map: Optional[Mapping[str, Mapping[str, str]]] = None,
) -> Any:
    """
    Flag putative novel sheets occurring within `max_km` of other novel entities or sympatric congeners
    (e.g., Joe Mountain convergence/hybrid swarm or Lee Co. VA limestone barrens).
    """
    if pd is None or df is None or df.empty:
        return df
    out = assign_novel_entity_ids(df, workspace_root=workspace_root, user_q_map=user_q_map)
    if user_q_map is None and workspace_root is not None:
        user_q_map = load_user_query_vouchers(workspace_root)
    uq = user_q_map or {}

    out["sympatric_context_flag"] = False
    out["sympatric_novel_entities"] = ""
    out["sympatric_congeners"] = ""

    novel_pts: List[Tuple[Any, str, str, float, float]] = []
    ref_pts: List[Tuple[str, float, float]] = []

    for idx, row in out.iterrows():
        lat = _safe_float(row.get("decimalLatitude", row.get("latitude")))
        lon = _safe_float(row.get("decimalLongitude", row.get("longitude")))
        if lat is None or lon is None:
            continue
        is_cent = str(row.get("is_centroid_or_inst_coord", "")).strip().lower() in {"1", "true", "t", "yes"}
        if is_cent:
            continue
        rec = row.to_dict()
        if is_putative_novel_row(rec, uq):
            novel_pts.append((idx, _norm_cat(row.get("catalogNumber")), _clean_str(row.get("novel_entity_id")), lat, lon))
        else:
            sp = _clean_str(row.get("species_standardized"))
            if sp and sp.lower() not in {NOVEL_SPECIES_LABEL.lower(), "unknown", "unassigned"}:
                ref_pts.append((sp, lat, lon))

    if genomic_samples:
        for gs in genomic_samples:
            lat = _safe_float(gs.get("decimalLatitude"))
            lon = _safe_float(gs.get("decimalLongitude"))
            if lat is None or lon is None:
                continue
            sp = _clean_str(gs.get("species_standardized"))
            is_q = str(gs.get("is_putative_novel_or_hybrid_query", "")).strip().lower() in {"1", "true", "t", "yes"}
            if not is_q and sp and sp.lower() not in {NOVEL_SPECIES_LABEL.lower(), "unknown", "unassigned"}:
                ref_pts.append((sp, lat, lon))

    for idx, cat_u, eid, lat1, lon1 in novel_pts:
        near_nov: Set[str] = set()
        near_ref: Set[str] = set()
        for _, cat2, eid2, lat2, lon2 in novel_pts:
            if cat2 == cat_u or (eid and eid2 == eid):
                continue
            if _haversine_km(lat1, lon1, lat2, lon2) <= max_km:
                near_nov.add(eid2 or f"SOLO_{cat2}")
        for sp_r, lat2, lon2 in ref_pts:
            if _haversine_km(lat1, lon1, lat2, lon2) <= max_km:
                near_ref.add(sp_r)
        if near_nov or near_ref:
            out.at[idx, "sympatric_context_flag"] = True
            out.at[idx, "sympatric_novel_entities"] = ";".join(sorted(near_nov))
            out.at[idx, "sympatric_congeners"] = ";".join(sorted(near_ref))
    return out
