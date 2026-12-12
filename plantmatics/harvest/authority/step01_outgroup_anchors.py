"""step01_outgroup_anchors.py - Cascading type-, authority-, and geography-stratified outgroup anchor selection."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]

from plantmatics.core.config.config import PROJECT_ROOT
from plantmatics.harvest.authority.step01_determiner_surnames import (
    classify_nomenclatural_type_rank,
    classify_nomenclatural_type_subrank,
)
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import (
    _as_bool_flag,
    _is_extralimital_status,
    get_image_resolution_score,
    resolve_voucher_image_path,
)


def select_cascading_outgroup_anchors(
    df: pd.DataFrame,
    outgroup_taxa: List[str],
    max_anchors: int = 30,
    workspace_dir: Optional[Path] = None,
    focal_df: Optional[pd.DataFrame] = None,
) -> Tuple[List[pd.DataFrame], Dict[str, int], Dict[str, Dict[str, int]]]:
    """
    Selects up to `max_anchors` reference sheets per outgroup taxon by cascading across
    nomenclatural types, range-clean standing, and determiner authority tiers
    (`Tier_1_Gold` -> `Tier_2_Silver` -> `Tier_3_Bronze`), with geographic round-robin
    stratification across `(stateProvince, regional_group)` within each stratum
    prioritizing regions overlapping `focal_df`.
    """
    outgroup_dfs: List[pd.DataFrame] = []
    outgroup_counts: Dict[str, int] = {}
    outgroup_tier_breakdown: Dict[str, Dict[str, int]] = {}

    if df is None or df.empty or not outgroup_taxa or max_anchors <= 0:
        for tx in outgroup_taxa or []:
            outgroup_counts[tx] = 0
            outgroup_tier_breakdown[tx] = {}
        return outgroup_dfs, outgroup_counts, outgroup_tier_breakdown

    tier_rank = {"Tier_1_Gold": 3, "Tier_2_Silver": 2, "Tier_3_Bronze": 1}
    ws_root = Path(workspace_dir).resolve() if workspace_dir is not None else PROJECT_ROOT

    def _norm_tok(v: Any) -> str:
        if v is None or (pd is not None and pd.isna(v)):
            return ""
        return str(v).strip().lower()

    focal_states: Set[str] = set()
    focal_regions: Set[str] = set()
    if focal_df is not None and not focal_df.empty:
        if "stateProvince" in focal_df.columns:
            focal_states = {_norm_tok(v) for v in focal_df["stateProvince"].tolist()} - {""}
        if "regional_group" in focal_df.columns:
            focal_regions = {_norm_tok(v) for v in focal_df["regional_group"].tolist()} - {""}

    for tx in outgroup_taxa:
        tx_df = df[df["species_standardized"] == tx].copy()
        if tx_df.empty:
            outgroup_counts[tx] = 0
            outgroup_tier_breakdown[tx] = {}
            continue

        tx_recs_0 = tx_df.to_dict(orient="records")
        has_local_l: List[int] = []
        has_valid_l: List[bool] = []
        for r in tx_recs_0:
            v_ip, v_cat = r.get("image_path", ""), r.get("catalogNumber", "")
            img_p = "" if (v_ip is None or pd.isna(v_ip)) else str(v_ip).strip()
            cat_str = "" if (v_cat is None or pd.isna(v_cat)) else str(v_cat).strip()
            cat_rel = f"data/raw_vouchers/{cat_str}.webp" if cat_str else ""
            hl = 1 if ((img_p and resolve_voucher_image_path(img_p, workspace_dir=ws_root).is_file()) or (cat_rel and resolve_voucher_image_path(cat_rel, workspace_dir=ws_root).is_file())) else 0
            has_local_l.append(hl)
            if hl > 0:
                has_valid_l.append(True)
            else:
                has_valid_l.append(any(r.get(c) is not None and not pd.isna(r.get(c)) and str(r.get(c)).strip() for c in ("image_path", "_image_url", "image_url", "identifier", "good_quality_AccessURI")))

        tx_df["_has_local"] = has_local_l
        tx_df["_has_valid"] = has_valid_l
        tx_df = tx_df[tx_df["_has_valid"]].copy()
        if tx_df.empty:
            outgroup_counts[tx] = 0
            outgroup_tier_breakdown[tx] = {}
            continue

        tx_recs = tx_df.to_dict(orient="records")
        ts_col = "type_status" if "type_status" in tx_df.columns else ("typeStatus" if "typeStatus" in tx_df.columns else None)
        has_prim_col = "is_primary_duplicate" in tx_df.columns
        tx_df["_type_rank"] = [classify_nomenclatural_type_rank(r.get(ts_col))[0] for r in tx_recs] if ts_col else 0
        tx_df["_type_subrank"] = [classify_nomenclatural_type_subrank(r.get(ts_col)) for r in tx_recs] if ts_col else 0.0
        tx_df["_tier_rank"] = [tier_rank.get("" if (r.get("determiner_tier") is None or pd.isna(r.get("determiner_tier"))) else str(r.get("determiner_tier")).strip(), 0) for r in tx_recs] if "determiner_tier" in tx_df.columns else 0
        tx_df["_is_prim"] = [
            1 if (not has_prim_col or r.get("is_primary_duplicate") is None or pd.isna(r.get("is_primary_duplicate")) or r.get("is_primary_duplicate") is True or str(r.get("is_primary_duplicate")).strip().lower() in {"true", "1", "t", "yes"}) else 0
            for r in tx_recs
        ]
        tx_df["_range_clean_rank"] = [
            0 if (_is_extralimital_status(r) or _as_bool_flag(r.get("exsiccatae_taxonomic_conflict"))) else 1
            for r in tx_recs
        ]
        tx_df["_img_res"] = [
            get_image_resolution_score("" if (r.get("image_path") is None or pd.isna(r.get("image_path"))) else str(r.get("image_path")), workspace_dir=ws_root)
            for r in tx_recs
        ] if "image_path" in tx_df.columns else 0.0

        tx_df = tx_df.sort_values(
            by=["_type_rank", "_type_subrank", "_range_clean_rank", "_tier_rank", "_is_prim", "_has_local", "_img_res"],
            ascending=[False, False, False, False, False, False, False],
            kind="mergesort",
        )

        # Within each (type_rank, range_clean_rank, tier_rank) cascade stratum, round-robin
        # across (stateProvince, regional_group) buckets with focal-overlapping buckets first
        selected_positions: List[int] = []
        cap_n = int(max_anchors)
        strata_groups: Dict[Tuple[int, int, int], List[int]] = {}
        strata_order: List[Tuple[int, int, int]] = []
        tr_l = tx_df["_type_rank"].tolist()
        rc_l = tx_df["_range_clean_rank"].tolist()
        ti_l = tx_df["_tier_rank"].tolist()
        st_l = tx_df["stateProvince"].tolist() if "stateProvince" in tx_df.columns else [None] * len(tx_df)
        rg_l = tx_df["regional_group"].tolist() if "regional_group" in tx_df.columns else [None] * len(tx_df)
        for pos_i, (tr_v, rc_v, ti_v) in enumerate(zip(tr_l, rc_l, ti_l)):
            s_key = (int(tr_v), int(rc_v), int(ti_v))
            if s_key not in strata_groups:
                strata_groups[s_key] = []
                strata_order.append(s_key)
            strata_groups[s_key].append(pos_i)

        for s_key in strata_order:
            if len(selected_positions) >= cap_n:
                break
            stratum_positions = strata_groups[s_key]
            buckets: Dict[Tuple[str, str], List[int]] = {}
            bucket_order: List[Tuple[str, str]] = []
            for p_i in stratum_positions:
                b_key = (_norm_tok(st_l[p_i]), _norm_tok(rg_l[p_i]))
                if b_key not in buckets:
                    buckets[b_key] = []
                    bucket_order.append(b_key)
                buckets[b_key].append(p_i)
            if focal_states or focal_regions:
                focal_buckets = [
                    bk for bk in bucket_order
                    if (bk[0] and bk[0] in focal_states) or (bk[1] and bk[1] in focal_regions)
                ]
                other_buckets = [bk for bk in bucket_order if bk not in focal_buckets]
                bucket_order = focal_buckets + other_buckets
            wave_idx = 0
            while len(selected_positions) < cap_n:
                added_wave = False
                for bk in bucket_order:
                    b_list = buckets[bk]
                    if wave_idx < len(b_list):
                        selected_positions.append(b_list[wave_idx])
                        added_wave = True
                        if len(selected_positions) >= cap_n:
                            break
                if not added_wave:
                    break
                wave_idx += 1

        tx_head = tx_df.iloc[selected_positions]
        n_type_sel = int((tx_head["_type_rank"] >= 1).sum())
        n_prim_type_sel = int((tx_head["_type_rank"] == 2).sum())
        n_sec_type_sel = int((tx_head["_type_rank"] == 1).sum())
        tx_sel = tx_head.drop(
            columns=["_has_local", "_has_valid", "_type_rank", "_type_subrank", "_range_clean_rank", "_tier_rank", "_is_prim", "_img_res"]
        )
        outgroup_dfs.append(tx_sel)
        outgroup_counts[tx] = len(tx_sel)
        if "determiner_tier" in tx_sel.columns:
            breakdown = {
                str(k): int(v) for k, v in tx_sel["determiner_tier"].astype(str).value_counts().items()
            }
        else:
            breakdown = {"Unspecified": len(tx_sel)}
        breakdown["Type_Specimens"] = n_type_sel
        if n_prim_type_sel > 0:
            breakdown["Tier_0_Primary_Type"] = n_prim_type_sel
        if n_sec_type_sel > 0:
            breakdown["Tier_0_Secondary_Type"] = n_sec_type_sel
        outgroup_tier_breakdown[tx] = breakdown

    return outgroup_dfs, outgroup_counts, outgroup_tier_breakdown
