"""step01_corpus_authority_tiers.py - 3-layer determiner tier scoring and corpus-level authority application."""

from __future__ import annotations

import math
from pathlib import Path
import re
from typing import Dict, Iterable, List, Optional, Set, Tuple, Union

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]

from scripts.core.config import MAJOR_HERBARIA_CODES
from scripts.core.step01_concept_authority_utils import (
    AUTHOR_HYPOTHESIS_REGEXES,
    _has_author_hypothesis_match,
    apply_concept_and_segregate_recency_caps,
)
from scripts.core.step01_corpus_authority_discovery import discover_corpus_authorities
from scripts.core.step01_determiner_surnames import (
    GENERIC_DETERMINER_TOKENS,
    PACKERA_SPECIALISTS,
    _AMBIGUOUS_COMMON_SURNAMES,
    _INVALID_INSTITUTION_CODES,
    _fold_ascii,
    _has_core_monographer_match,
    _has_non_person_determination_token,
    _has_regional_or_historical_specialist_match,
    _has_specialist_match,
    _is_explicit_collector_reference,
    _is_missing_identified_by,
    _should_fallback_to_collector,  # noqa: F401
    classify_nomenclatural_type_rank,
    normalize_determiner_surnames,
)
from scripts.core.step01_exsiccatae_fingerprint import (
    _as_bool_flag,
    _resolve_row_standardized_packera,
    normalize_collector,
)

_COLLECTOR_REF_SUB_RE = re.compile(
    r"\b(?:(?:id(?:entified)?|det(?:ermined)?|annot(?:ated)?|ver(?:ified)?|conf(?:irmed)?)\.?\s+by\s+(?:the\s+)?collector(?:s)?|same\s+as\s+collector(?:s)?)\b",
    re.IGNORECASE,
)


def parse_determiner_tier(
    type_status_raw: Optional[str],
    identified_by_raw: Optional[str],
    recorded_by_raw: Optional[str],
    history_raw: Optional[str],
    institution_code_raw: Optional[str],
    locality_raw: Optional[str],
    habitat_raw: Optional[str],
    dynamic_specialists: Optional[Iterable[str]] = None,
    dynamic_herbaria: Optional[Iterable[str]] = None,
    is_open_or_hybrid: bool = False,
) -> Tuple[str, str, str]:
    """
    Evaluates Darwin Core fields to assign a taxonomic determination credibility tier:
      - Tier_0_Type_Anchor: Nomenclatural types bearing a study-author hypothesis determination.
      - Tier_1_Gold: Primary/secondary nomenclatural types or core Packera monographers.
      - Tier_1b_Author_Hypothesis: Study-author (J. Brandon Fuller) explicit determinations.
      - Tier_2_Silver: Regional/historical Senecioneae specialists, corpus-verified multi-herbarium
        specialists, or major/dynamic research herbaria with rich locality and attributed determiner.
      - Tier_3_Bronze: Unverified candidate collections, blank-identifiedBy sheets, or open/hybrid concepts.
    """
    type_status = "" if (type_status_raw is None or (isinstance(type_status_raw, float) and math.isnan(type_status_raw))) else str(type_status_raw).strip()
    identified_by = "" if (identified_by_raw is None or (isinstance(identified_by_raw, float) and math.isnan(identified_by_raw))) else str(identified_by_raw).strip()
    recorded_by = "" if (recorded_by_raw is None or (isinstance(recorded_by_raw, float) and math.isnan(recorded_by_raw))) else str(recorded_by_raw).strip()
    history = "" if (history_raw is None or (isinstance(history_raw, float) and math.isnan(history_raw))) else str(history_raw).strip()
    institution = "" if (institution_code_raw is None or (isinstance(institution_code_raw, float) and math.isnan(institution_code_raw))) else str(institution_code_raw).strip().upper()
    locality = "" if (locality_raw is None or (isinstance(locality_raw, float) and math.isnan(locality_raw))) else str(locality_raw).strip()
    habitat = "" if (habitat_raw is None or (isinstance(habitat_raw, float) and math.isnan(habitat_raw))) else str(habitat_raw).strip()

    type_rank, type_status_clean = classify_nomenclatural_type_rank(type_status)
    is_type = type_rank > 0

    is_non_person_det = _has_non_person_determination_token(identified_by)
    id_is_coll_ref = False if is_non_person_det else (_is_explicit_collector_reference(identified_by) or bool(_COLLECTOR_REF_SUB_RE.search(identified_by)))
    has_explicit_det = bool(
        not is_non_person_det
        and identified_by
        and not _is_missing_identified_by(identified_by)
        and not id_is_coll_ref
    )
    hist_is_coll_ref = bool(
        not has_explicit_det
        and history
        and not _has_non_person_determination_token(history)
        and (_is_explicit_collector_reference(history) or bool(_COLLECTOR_REF_SUB_RE.search(history)))
    )
    has_collector_ref = id_is_coll_ref or hist_is_coll_ref

    if has_collector_ref and recorded_by:
        identified_by_combined = recorded_by
    elif has_explicit_det:
        identified_by_combined = identified_by
    else:
        identified_by_combined = ""

    if is_open_or_hybrid and not is_type:
        return "Tier_3_Bronze", type_status_clean, identified_by_combined

    eff_id_for_specialist = "" if (is_non_person_det or id_is_coll_ref) else identified_by
    eff_hist_for_specialist = (
        ""
        if (has_explicit_det or hist_is_coll_ref or _has_non_person_determination_token(history))
        else history
    )

    is_core_monographer = False
    is_author_hypothesis = False
    is_regional_specialist_silver = False
    if not (is_non_person_det and not eff_hist_for_specialist and type_rank <= 0):
        explicit_det_text = f"{eff_id_for_specialist} | {eff_hist_for_specialist}".strip(" |")
        if explicit_det_text and _has_core_monographer_match(explicit_det_text):
            is_core_monographer = True
        elif explicit_det_text and _has_author_hypothesis_match(explicit_det_text):
            is_author_hypothesis = True
        elif explicit_det_text and (
            _has_regional_or_historical_specialist_match(explicit_det_text)
            or _has_specialist_match(explicit_det_text)
        ):
            is_regional_specialist_silver = True
        elif has_collector_ref and recorded_by:
            if _has_core_monographer_match(recorded_by):
                is_core_monographer = True
            elif _has_author_hypothesis_match(recorded_by):
                is_author_hypothesis = True
            elif _has_regional_or_historical_specialist_match(recorded_by) or _has_specialist_match(recorded_by):
                is_regional_specialist_silver = True

    is_dynamic_corpus_specialist_silver = False
    if not (is_core_monographer or is_author_hypothesis or is_regional_specialist_silver) and dynamic_specialists and (has_explicit_det or eff_hist_for_specialist):
        dyn_spec_set: Set[str] = set()
        for item in dynamic_specialists:
            if item is None:
                continue
            s_tok = str(item).strip().lower()
            if len(s_tok) >= 3 and s_tok not in _AMBIGUOUS_COMMON_SURNAMES:
                dyn_spec_set.add(s_tok)
                dyn_spec_set.add(_fold_ascii(s_tok))
        if dyn_spec_set:
            det_sources = [eff_id_for_specialist if has_explicit_det else "", eff_hist_for_specialist]
            det_surnames: Set[str] = set()
            for src in det_sources:
                det_surnames.update(normalize_determiner_surnames(src))
            if det_surnames & dyn_spec_set:
                is_dynamic_corpus_specialist_silver = True
            else:
                det_audit_raw = " | ".join(det_sources).lower()
                det_audit_ascii = _fold_ascii(det_audit_raw)
                for spec_tok in dyn_spec_set:
                    pat = rf"(?<![a-zA-ZÀ-ÿ]){re.escape(spec_tok)}(?![a-zA-ZÀ-ÿ])"
                    if re.search(pat, det_audit_raw) or re.search(pat, det_audit_ascii):
                        is_dynamic_corpus_specialist_silver = True
                        break

    if is_author_hypothesis:
        return ("Tier_0_Type_Anchor" if is_type else "Tier_1b_Author_Hypothesis"), type_status_clean, identified_by_combined

    if is_type or is_core_monographer:
        return "Tier_1_Gold", type_status_clean, identified_by_combined

    if is_regional_specialist_silver or is_dynamic_corpus_specialist_silver:
        return "Tier_2_Silver", type_status_clean, identified_by_combined

    if "[exsiccatae " in identified_by.lower():
        return "Tier_2_Silver", type_status_clean, identified_by_combined

    dyn_herb_set = {str(h).strip().upper() for h in dynamic_herbaria if h} if dynamic_herbaria else set()
    is_major_herbarium = (institution in MAJOR_HERBARIA_CODES) or (institution in dyn_herb_set)
    has_rich_locality = len(locality) > 5 or len(habitat) > 3
    eff_silver_det = "" if is_non_person_det else (recorded_by if (has_collector_ref and recorded_by) else identified_by)
    silver_low = eff_silver_det.lower()
    is_student_or_intern = bool(re.search(r"\b(?:student|undergrad(?:uate)?|intern|class|volunteer)\b", silver_low))
    has_determiner = bool(
        eff_silver_det
        and not is_student_or_intern
        and silver_low not in GENERIC_DETERMINER_TOKENS
        and not _has_non_person_determination_token(eff_silver_det)
        and len(normalize_determiner_surnames(eff_silver_det)) > 0
    )

    if is_major_herbarium and has_rich_locality and has_determiner:
        return "Tier_2_Silver", type_status_clean, identified_by_combined

    return "Tier_3_Bronze", type_status_clean, identified_by_combined


def apply_corpus_authority_tiers(
    df: pd.DataFrame,
    dynamic_specialists: Optional[Set[str]] = None,
    dynamic_herbaria: Optional[Set[str]] = None,
    db_path: Optional[Union[str, Path]] = None,
    workspace_dir: Optional[Path] = None,
) -> pd.DataFrame:
    """
    Applies the 3-Layer Dynamic Authority Engine across an assembled DataFrame:
      - Discovers corpus-level multi-herbarium specialists and dynamic regional herbaria.
      - Audits per-institution `(institutionCode, identifiedBy)` undated or mass-stamped blocks
        (`>= 25` sheets across `>= 10` collectors at that institution, without exempting determiners
        appearing at multiple herbaria globally) and demotes undated historical transfers to
        `Tier_2_Silver` while preserving dated specialist annotations and personal collections.
      - Applies concept and post-1980 segregate recency caps cleanly.
    """
    if df is None or df.empty:
        return df

    out = df.copy()
    if dynamic_specialists is None or dynamic_herbaria is None:
        disc_specs, disc_herbs = discover_corpus_authorities(out)
        eff_specs = disc_specs if dynamic_specialists is None else (set(dynamic_specialists) | disc_specs)
        eff_herbs = disc_herbs if dynamic_herbaria is None else (set(dynamic_herbaria) | disc_herbs)
    else:
        eff_specs = set(dynamic_specialists)
        eff_herbs = set(dynamic_herbaria)

    from scripts.core.harvester import standardize_packera_taxon

    # Audit per-(institutionCode, determiner) undated and mass-stamped blocks independently per institution
    undated_counts: Dict[Tuple[str, str], int] = {}
    undated_collectors: Dict[Tuple[str, str], Set[str]] = {}
    undated_species: Dict[Tuple[str, str], Dict[str, int]] = {}
    stamped_counts: Dict[Tuple[str, str, str], int] = {}
    stamped_collectors: Dict[Tuple[str, str, str], Set[str]] = {}
    stamped_species: Dict[Tuple[str, str, str], Dict[str, int]] = {}

    for _, row in out.iterrows():
        std_sp = standardize_packera_taxon(row.get("scientificName")) or standardize_packera_taxon(row.get("species_raw")) or _resolve_row_standardized_packera(row)
        inst_r = row.get("institutionCode")
        inst_key = "" if (inst_r is None or pd.isna(inst_r)) else str(inst_r).strip().upper()
        id_r = row.get("_raw_identified_by") if "_raw_identified_by" in out.columns else row.get("identifiedBy")
        id_str_clean = "" if (id_r is None or pd.isna(id_r)) else str(id_r).strip()
        id_key = re.sub(r"\s+", " ", id_str_clean.lower()) if id_str_clean else ""
        if not (
            inst_key
            and inst_key not in _INVALID_INSTITUTION_CODES
            and id_key
            and not _is_missing_identified_by(id_key)
            and not _is_explicit_collector_reference(id_key)
            and not _has_non_person_determination_token(id_key)
        ):
            continue
        b_key = (inst_key, id_key)
        rec_r = row.get("recordedBy")
        col_norm = normalize_collector("" if (rec_r is None or pd.isna(rec_r)) else str(rec_r))
        sp_val = str(std_sp or "").strip().lower()
        dt_id_r = (
            row.get("_raw_date_identified")
            if "_raw_date_identified" in out.columns
            else (row.get("dateIdentified") if "dateIdentified" in out.columns else row.get("date_identified_raw"))
        )
        dt_id_str = "" if (dt_id_r is None or pd.isna(dt_id_r)) else str(dt_id_r).strip()
        is_zero_stamp = bool(re.match(r"^\s*(?:1[89]\d{2}|20\d{2})-00-00\s*$", dt_id_str))
        id_yr_r = row.get("identification_year") if "identification_year" in out.columns else None
        has_emb_yr = bool(re.search(r"\b(1[89]|20)\d{2}\b", id_str_clean))
        has_fld_yr = (not is_zero_stamp) and (
            bool(dt_id_str and re.search(r"\b(1[89]|20)\d{2}\b", dt_id_str))
            or bool(id_yr_r is not None and not pd.isna(id_yr_r) and re.search(r"\b(1[89]|20)\d{2}\b", str(id_yr_r)))
        )
        if not has_emb_yr and not has_fld_yr:
            undated_counts[b_key] = undated_counts.get(b_key, 0) + 1
            if col_norm and col_norm != "unknown":
                undated_collectors.setdefault(b_key, set()).add(col_norm)
            if sp_val:
                sp_map = undated_species.setdefault(b_key, {})
                sp_map[sp_val] = sp_map.get(sp_val, 0) + 1
        if not has_emb_yr and dt_id_str:
            s_key = (inst_key, id_key, dt_id_str)
            stamped_counts[s_key] = stamped_counts.get(s_key, 0) + 1
            if col_norm and col_norm != "unknown":
                stamped_collectors.setdefault(s_key, set()).add(col_norm)
            if sp_val:
                sp_map_s = stamped_species.setdefault(s_key, {})
                sp_map_s[sp_val] = sp_map_s.get(sp_val, 0) + 1

    def _is_multi_species_loan_block(_id_k: str, sp_counts: Dict[str, int]) -> bool:
        if not _has_specialist_match(_id_k) or len(sp_counts) < 2:
            return False
        return (max(sp_counts.values()) / max(1, sum(sp_counts.values()))) < 0.85

    flagged_undated_keys: Set[Tuple[str, str]] = {
        b_key for b_key, v_cnt in undated_counts.items()
        if v_cnt >= 25 and len(undated_collectors.get(b_key, set())) >= 10 and not _is_multi_species_loan_block(b_key[1], undated_species.get(b_key, {}))
    }
    flagged_stamped_keys: Set[Tuple[str, str, str]] = {
        s_key for s_key, v_cnt in stamped_counts.items()
        if v_cnt >= 25 and len(stamped_collectors.get(s_key, set())) >= 10 and not _is_multi_species_loan_block(s_key[1], stamped_species.get(s_key, {}))
    }

    has_determiner_cols = any(
        c in out.columns
        for c in ("_raw_identified_by", "identifiedBy", "recordedBy", "_raw_type_status", "type_status", "typeStatus", "_raw_history", "verbatimIdentificationHistory")
    )
    if not has_determiner_cols and "determiner_tier" in out.columns:
        return out

    has_locality_cols = (
        any(c in out.columns for c in ("_raw_locality", "locality", "verbatimLocality"))
        and any(c in out.columns for c in ("_raw_habitat", "habitat"))
    )
    has_date_id_cols = any(c in out.columns for c in ("_raw_date_identified", "dateIdentified", "date_identified_raw", "identification_year"))

    new_tiers: List[str] = []
    new_types: List[str] = []
    update_type_col = "type_status" in out.columns

    for _, row in out.iterrows():
        t_raw = row.get("_raw_type_status") if "_raw_type_status" in out.columns else row.get("type_status", row.get("typeStatus"))
        id_raw = row.get("_raw_identified_by") if "_raw_identified_by" in out.columns else row.get("identifiedBy")
        rec_raw = row.get("recordedBy")
        hist_raw = row.get("_raw_history") if "_raw_history" in out.columns else row.get("verbatimIdentificationHistory")
        inst_raw = row.get("institutionCode")
        loc_raw = row.get("_raw_locality") if "_raw_locality" in out.columns else (row.get("locality") if "locality" in out.columns else row.get("verbatimLocality"))
        hab_raw = row.get("_raw_habitat") if "_raw_habitat" in out.columns else row.get("habitat")

        raw_sci = row.get("scientificName") or row.get("species_raw")
        std_sp = standardize_packera_taxon(raw_sci) or _resolve_row_standardized_packera(row)
        c_stat_r = str(row.get("concept_synonymy_status", "") if not pd.isna(row.get("concept_synonymy_status", "")) else "").strip()
        row_open_hyb = _as_bool_flag(row.get("is_open_or_hybrid_concept")) or (c_stat_r in {"Open_Nomenclature", "Hybrid_Formula"})

        tier_eval, type_clean, _ = parse_determiner_tier(
            type_status_raw=t_raw,
            identified_by_raw=id_raw,
            recorded_by_raw=rec_raw,
            history_raw=hist_raw,
            institution_code_raw=inst_raw,
            locality_raw=loc_raw,
            habitat_raw=hab_raw,
            dynamic_specialists=eff_specs,
            dynamic_herbaria=eff_herbs,
            is_open_or_hybrid=row_open_hyb,
        )

        prev_tier = str(row.get("determiner_tier", "") if not pd.isna(row.get("determiner_tier", "")) else "").strip()
        ex_gold = str(row.get("exsiccatae_gold_taxon", "") if not pd.isna(row.get("exsiccatae_gold_taxon", "")) else "").strip()
        is_exsiccatae_transfer = "[exsiccatae " in str(id_raw or "").lower()
        t_rank_row, _ = classify_nomenclatural_type_rank(t_raw)
        if row_open_hyb and t_rank_row == 0:
            tier_eval = "Tier_3_Bronze"
        elif is_exsiccatae_transfer:
            tier_eval = "Tier_2_Silver"
        elif prev_tier in {"Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"} and ex_gold and std_sp == ex_gold and tier_eval == "Tier_3_Bronze":
            tier_eval = prev_tier
        elif (
            not has_locality_cols
            and prev_tier == "Tier_2_Silver"
            and tier_eval == "Tier_3_Bronze"
            and not _is_missing_identified_by(id_raw)
            and not _has_non_person_determination_token(id_raw)
            and len(normalize_determiner_surnames(id_raw)) > 0
        ):
            tier_eval = "Tier_2_Silver"

        if has_date_id_cols and tier_eval in {"Tier_1_Gold", "Tier_1b_Author_Hypothesis"} and not (ex_gold and std_sp == ex_gold) and t_rank_row == 0:
            inst_key = "" if (inst_raw is None or pd.isna(inst_raw)) else str(inst_raw).strip().upper()
            id_str_row = "" if (id_raw is None or pd.isna(id_raw)) else str(id_raw).strip()
            id_key = re.sub(r"\s+", " ", id_str_row.lower()) if id_str_row else ""
            b_key = (inst_key, id_key)
            dt_id_r = (
                row.get("_raw_date_identified")
                if "_raw_date_identified" in out.columns
                else (row.get("dateIdentified") if "dateIdentified" in out.columns else row.get("date_identified_raw"))
            )
            dt_id_str = "" if (dt_id_r is None or pd.isna(dt_id_r)) else str(dt_id_r).strip()
            is_zero_stamp = bool(re.match(r"^\s*(?:1[89]\d{2}|20\d{2})-00-00\s*$", dt_id_str))
            id_yr_r = row.get("identification_year") if "identification_year" in out.columns else None
            has_emb_yr = bool(id_str_row and re.search(r"\b(1[89]|20)\d{2}\b", id_str_row))
            has_fld_yr = (not is_zero_stamp) and (
                bool(dt_id_str and re.search(r"\b(1[89]|20)\d{2}\b", dt_id_str))
                or bool(id_yr_r is not None and not pd.isna(id_yr_r) and re.search(r"\b(1[89]|20)\d{2}\b", str(id_yr_r)))
            )
            is_flagged_row = (
                (tier_eval == "Tier_1b_Author_Hypothesis" and is_zero_stamp)
                or (not has_emb_yr and not has_fld_yr and b_key in flagged_undated_keys)
                or (not has_emb_yr and bool(dt_id_str) and (inst_key, id_key, dt_id_str) in flagged_stamped_keys)
            )
            if is_flagged_row:
                det_surnames = set(normalize_determiner_surnames(id_raw))
                rec_str = "" if (rec_raw is None or pd.isna(rec_raw)) else str(rec_raw)
                rec_surnames = set(normalize_determiner_surnames(rec_str))
                rec_primary = normalize_collector(rec_str)
                if rec_primary and rec_primary != "unknown":
                    rec_surnames.add(rec_primary)
                rec_ascii = _fold_ascii(rec_str)
                collector_matches_det = bool(det_surnames & rec_surnames) or any(
                    bool(re.search(rf"(?<![a-zA-ZÀ-ÿ]){re.escape(ds)}(?![a-zA-ZÀ-ÿ])", rec_ascii))
                    for ds in det_surnames
                )
                if not collector_matches_det:
                    tier_eval = "Tier_3_Bronze" if tier_eval == "Tier_1b_Author_Hypothesis" else "Tier_2_Silver"

        new_tiers.append(tier_eval)
        prev_type = str(row.get("type_status", "") if not pd.isna(row.get("type_status", "")) else "").strip()
        new_types.append(type_clean if (type_clean != "None" or not prev_type) else prev_type)

    out["determiner_tier"] = new_tiers
    if update_type_col:
        out["type_status"] = new_types
    return apply_concept_and_segregate_recency_caps(out, db_path=db_path, workspace_dir=workspace_dir)
