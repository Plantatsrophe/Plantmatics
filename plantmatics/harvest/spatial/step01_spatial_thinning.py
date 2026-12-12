"""step01_spatial_thinning.py - Spatial balancing, quota thinning, and inverse geodesic density weights."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

from plantmatics.core.config.config import resolve_max_workers

try:
    import numpy as np
except ImportError:
    np = None  # type: ignore[assignment]
try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]

from plantmatics.harvest.authority.step01_determiner_surnames import classify_nomenclatural_type_rank, classify_nomenclatural_type_subrank
from plantmatics.harvest.curation.step01_duplicate_stratifier import stratify_duplicates
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import (
    _as_bool_flag, get_image_resolution_score,
    haversine_distances_meters_vec, resolve_voucher_image_path,
)


def spatially_balance_and_thin_vouchers(
    df: pd.DataFrame,
    spatial_thin_km: float = 0.0,
    max_per_state: Optional[int] = None,
    max_per_region: Optional[int] = None,
    primary_duplicates_only: bool = True,
    preserve_all_gold: bool = True,
    manifest_df: Optional[pd.DataFrame] = None,
    workspace_dir: Optional[Path] = None,
    preserve_catalog_numbers: Optional[Iterable[str]] = None,
    azonal_thin_km: Optional[float] = None,
    max_ungeoref_per_county: Optional[int] = None,
) -> pd.DataFrame:
    """
    Stratifies, deduplicates, spatially thins, and computes continuous inverse
    spatial-density weights (`spatial_balance_weight`) for botanical vouchers.
    """
    if df is None:
        from plantmatics.harvest.authority.taxonomy_authority import EXPORT_COLUMNS
        return pd.DataFrame(columns=EXPORT_COLUMNS + ["spatial_balance_weight"])
    if df.empty:
        out_empty = df.copy()
        out_empty["spatial_balance_weight"] = pd.Series(dtype=float)
        return out_empty

    from plantmatics.harvest.intake.harvester import standardize_packera_taxon

    out_df = df.copy()

    # Ensure standardized taxon column exists
    if "species_standardized" not in out_df.columns:
        src_col = "scientificName" if "scientificName" in out_df.columns else (
            "species_raw" if "species_raw" in out_df.columns else None
        )
        if src_col is not None:
            out_df["species_standardized"] = out_df[src_col].map(
                lambda x: standardize_packera_taxon(str(x)) or str(x).strip() or "Unknown"
                if not pd.isna(x) else "Unknown"
            )
        else:
            out_df["species_standardized"] = "Unknown"
    else:
        src_col = "scientificName" if "scientificName" in out_df.columns else (
            "species_raw" if "species_raw" in out_df.columns else None
        )
        def _fill_sp(row: pd.Series) -> str:
            val = row.get("species_standardized")
            if val is not None and not pd.isna(val) and str(val).strip():
                return str(val).strip()
            if src_col is not None:
                raw_v = row.get(src_col)
                if raw_v is not None and not pd.isna(raw_v) and str(raw_v).strip():
                    return standardize_packera_taxon(str(raw_v)) or str(raw_v).strip()
            return "Unknown"
        out_df["species_standardized"] = out_df.apply(_fill_sp, axis=1)

    preserve_cats_set: Set[str] = {
        str(c).strip() for c in (preserve_catalog_numbers or [])
        if c is not None and str(c).strip()
    }

    # Step A: Exsiccatae Deduplication (unconditionally retaining all nomenclatural type specimens and preserved vouchers)
    if primary_duplicates_only:
        if "is_primary_duplicate" not in out_df.columns:
            if any(c in out_df.columns for c in ("recordedBy", "recordNumber", "exsiccatae_key")):
                out_df = stratify_duplicates(out_df, workspace_dir=workspace_dir)
            else:
                out_df["is_primary_duplicate"] = True
        prim_mask = out_df["is_primary_duplicate"].map(
            lambda v: v is True or str(v).strip().lower() in {"true", "1", "t", "yes"}
        )
        pres_mask_a = (
            out_df["catalogNumber"].astype(str).str.strip().isin(preserve_cats_set)
            if (preserve_cats_set and "catalogNumber" in out_df.columns)
            else pd.Series(False, index=out_df.index)
        )
        ts_col_a = "type_status" if "type_status" in out_df.columns else (
            "typeStatus" if "typeStatus" in out_df.columns else None
        )
        if ts_col_a is not None:
            type_mask_a = out_df[ts_col_a].map(lambda t: classify_nomenclatural_type_rank(t)[0] >= 1)
            keep_mask = prim_mask | type_mask_a | pres_mask_a
        else:
            keep_mask = prim_mask | pres_mask_a
        out_df = out_df.loc[keep_mask].reset_index(drop=True)
        if out_df.empty:
            out_df["spatial_balance_weight"] = pd.Series(dtype=float)
            return out_df

    # Step B: Candidate Priority Ranking
    t1_leaf_counts: Dict[str, int] = {}
    if manifest_df is not None and not manifest_df.empty and "catalogNumber" in manifest_df.columns:
        for cat_k, cnt in manifest_df["catalogNumber"].astype(str).value_counts().items():
            t1_leaf_counts[str(cat_k)] = int(cnt)

    lat_col = "decimalLatitude" if "decimalLatitude" in out_df.columns else None
    lon_col = "decimalLongitude" if "decimalLongitude" in out_df.columns else None

    n_rows = len(out_df)
    raw_img_paths = [str(v) if (v is not None and not pd.isna(v)) else "" for v in (out_df["image_path"] if "image_path" in out_df.columns else [""] * n_rows)]
    u_paths = sorted({p for p in raw_img_paths if p})
    def _score_img(p: str) -> float:
        return get_image_resolution_score(str(resolve_voucher_image_path(p, workspace_dir=workspace_dir)), workspace_dir=workspace_dir)
    w_img = min(resolve_max_workers(default=16, cap=16), len(u_paths)) if len(u_paths) > 1 else 1
    if w_img > 1:
        with ThreadPoolExecutor(max_workers=w_img) as img_pool: img_res_map = dict(zip(u_paths, img_pool.map(_score_img, u_paths)))
    else: img_res_map = {p: _score_img(p) for p in u_paths}
    lats: List[Optional[float]] = [None] * n_rows
    lons: List[Optional[float]] = [None] * n_rows
    priority_tuples: List[Tuple[int, float, int, int, float, float, str]] = []
    is_gold_flags: List[bool] = []
    is_type_flags: List[bool] = []
    is_preserved_flags: List[bool] = []

    for i in range(n_rows):
        row = out_df.iloc[i]
        cat_str = str(row.get("catalogNumber", i))
        is_preserved_flags.append(cat_str.strip() in preserve_cats_set)

        # 1. Nomenclatural type rank (2 = Primary Type, 1 = Secondary Type, 0 = Non-type) + ICN Art. 9.6 sub-rank
        raw_ts = row.get("type_status")
        if raw_ts is None or (pd is not None and pd.isna(raw_ts)) or not str(raw_ts).strip():
            raw_ts = row.get("typeStatus")
        has_type, _ = classify_nomenclatural_type_rank(raw_ts)
        t_subrank = classify_nomenclatural_type_subrank(raw_ts)
        is_type_flags.append(has_type >= 1)

        # 2. determiner_tier
        tier_str = str(row.get("determiner_tier", "") if not pd.isna(row.get("determiner_tier", "")) else "").strip()
        tier_score = 3 if (tier_str == "Tier_1_Gold" or has_type >= 1) else (2 if tier_str in ("Tier_2_Silver", "Tier_1b_Author_Hypothesis") else 1)
        is_gold_flags.append(tier_str == "Tier_1_Gold" or has_type >= 1)

        # 3. Extracted leaf count
        if cat_str in t1_leaf_counts:
            n_t1 = t1_leaf_counts[cat_str]
        elif "leaf_count" in out_df.columns and not pd.isna(row.get("leaf_count")):
            try:
                n_t1 = int(float(row.get("leaf_count", 0)))
            except (ValueError, TypeError):
                n_t1 = 0
        else:
            n_t1 = 0

        # Coordinates & 4. coordinate_precision
        lat_v: Optional[float] = None
        lon_v: Optional[float] = None
        if lat_col and lon_col:
            try:
                lv = float(row.get(lat_col))
                lnv = float(row.get(lon_col))
                if math.isfinite(lv) and math.isfinite(lnv):
                    lat_v, lon_v = lv, lnv
            except (ValueError, TypeError):
                pass
        lats[i] = lat_v
        lons[i] = lon_v

        coord_prec = 0.0
        if lat_v is not None and lon_v is not None:
            unc_raw = row.get("coordinateUncertainty")
            try:
                unc_f = float(unc_raw)
                if math.isfinite(unc_f) and unc_f >= 0.0:
                    coord_prec = 1.0 / (1.0 + unc_f)
                else:
                    coord_prec = 1.0 / (1.0 + 1000.0)
            except (ValueError, TypeError):
                coord_prec = 1.0 / (1.0 + 1000.0)

        # 5. image_resolution_score (pre-read concurrently across unique sheet paths)
        res_score = img_res_map.get(raw_img_paths[i], 0.0) if raw_img_paths[i] else 0.0

        priority_tuples.append((has_type, t_subrank, tier_score, n_t1, round(coord_prec, 8), round(res_score, 4), cat_str))

    active_indices = list(range(n_rows))

    # Step C: Parallel cKDTree Patch-Aware Thinning (spatial_thin_km > 0) + County Ungeoreferenced Cap
    if spatial_thin_km is not None and float(spatial_thin_km) > 0.0:
        thin_m = float(spatial_thin_km) * 1000.0
        az_thin_m = min(thin_m, float(azonal_thin_km) * 1000.0) if (azonal_thin_km is not None and float(azonal_thin_km) > 0.0) else thin_m
        sp_geo_groups: Dict[str, List[int]] = {}
        non_geo_indices: List[int] = []
        has_hab_cols = any(
            c in out_df.columns
            for c in ("_thin_substrate_stratum", "is_rock_outcrop", "lithic_outcrop_index", "ssurgo_rock_outcrop_pct", "stream_b_ecotype_regime", "ecotype_regime", "sgmc_lithology_class", "is_nwi_wetland")
        )
        records_c = out_df.to_dict(orient="records")

        def _row_hab_stratum(r_idx: int) -> str:
            if not has_hab_cols:
                return ""
            r_sub = records_c[r_idx]
            raw_s = str(r_sub.get("_thin_substrate_stratum", "") or "").strip()
            if raw_s and raw_s.lower() not in ("nan", "none", "na"):
                return raw_s
            for ec_k in ("stream_b_ecotype_regime", "ecotype_regime"):
                er_s = str(r_sub.get(ec_k, "") or "").strip()
                if er_s and er_s.startswith("Ecotype_"):
                    return er_s
            ro_v = r_sub.get("is_rock_outcrop")
            if ro_v is True or str(ro_v).strip().lower() in ("true", "1", "t", "yes"):
                return "azonal_outcrop"
            if _as_bool_flag(r_sub.get("is_nwi_wetland")):
                return "azonal_fen"
            sg_v = str(r_sub.get("sgmc_lithology_class", "") or "").lower()
            if any(tok in sg_v for tok in ("ultramafic", "serpentine", "carbonate", "shale")):
                return "azonal_outcrop"
            for nc_h, thr_h in (("lithic_outcrop_index", 0.45), ("ssurgo_rock_outcrop_pct", 15.0)):
                if nc_h in out_df.columns:
                    try:
                        fv = float(r_sub.get(nc_h))
                        if math.isfinite(fv):
                            return "azonal_outcrop" if fv >= thr_h else "zonal_matrix"
                    except (TypeError, ValueError):
                        pass
            return "zonal_matrix" if "is_rock_outcrop" in out_df.columns and str(ro_v).strip().lower() in ("false", "0", "f", "no") else ""

        for idx in active_indices:
            lat_v, lon_v = lats[idx], lons[idx]
            sp_val = str(records_c[idx].get("species_standardized", "Unknown"))
            if lat_v is None or lon_v is None:
                non_geo_indices.append(idx)
            else:
                hab_k = _row_hab_stratum(idx)
                grp_k = f"{sp_val}||{hab_k}" if hab_k else sp_val
                sp_geo_groups.setdefault(grp_k, []).append(idx)

        def _thin_group(item: Tuple[str, List[int]]) -> List[int]:
            grp_k, sp_idxs = item
            hab_part = grp_k.split("||", 1)[1] if "||" in grp_k else ""
            eff_m = az_thin_m if (hab_part.startswith("azonal_") or hab_part.startswith("Ecotype_")) else thin_m
            sp_sorted = sorted(sp_idxs, key=lambda i: priority_tuples[i], reverse=True)
            n_g = len(sp_sorted)
            if n_g <= 1:
                return sp_sorted
            try:
                from scipy.spatial import cKDTree
                rad_lat = np.radians(np.fromiter((float(lats[i]) for i in sp_sorted), dtype=float, count=n_g))
                rad_lon = np.radians(np.fromiter((float(lons[i]) for i in sp_sorted), dtype=float, count=n_g))
                cos_lat = np.cos(rad_lat)
                xyz = np.column_stack((cos_lat * np.cos(rad_lon), cos_lat * np.sin(rad_lon), np.sin(rad_lat)))
                nbs_list = cKDTree(xyz).query_ball_point(xyz, r=2.0 * math.sin(min(math.pi, eff_m / 6371008.8) * 0.5))
                suppressed, kept_sp = [False] * n_g, []
                for pos, cand_i in enumerate(sp_sorted):
                    exempt = is_type_flags[cand_i] or is_preserved_flags[cand_i] or (preserve_all_gold and is_gold_flags[cand_i])
                    if exempt or not suppressed[pos]:
                        kept_sp.append(cand_i)
                        for nb in nbs_list[pos]:
                            if nb > pos: suppressed[nb] = True
                return kept_sp
            except Exception:
                kept_fb, k_lat, k_lon, n_k = [], np.empty(n_g, dtype=float), np.empty(n_g, dtype=float), 0
                for cand_i in sp_sorted:
                    c_lat, c_lon = float(lats[cand_i]), float(lons[cand_i])
                    exempt = is_type_flags[cand_i] or is_preserved_flags[cand_i] or (preserve_all_gold and is_gold_flags[cand_i])
                    if exempt or n_k == 0 or not bool(np.any(haversine_distances_meters_vec(c_lat, c_lon, k_lat[:n_k], k_lon[:n_k]) < eff_m)):
                        kept_fb.append(cand_i); k_lat[n_k], k_lon[n_k] = c_lat, c_lon; n_k += 1
                return kept_fb

        grp_items = sorted(sp_geo_groups.items(), key=lambda kv: kv[0])
        w_c = min(resolve_max_workers(cap=16), len(grp_items)) if len(grp_items) > 1 else 1
        if w_c > 1:
            with ThreadPoolExecutor(max_workers=w_c) as c_pool: thinned_chunks = list(c_pool.map(_thin_group, grp_items))
        else: thinned_chunks = [_thin_group(it) for it in grp_items]
        thinned_indices = [idx for ch in thinned_chunks for idx in ch]

        if max_ungeoref_per_county is not None and int(max_ungeoref_per_county) > 0 and non_geo_indices:
            u_cap = int(max_ungeoref_per_county)
            ng_buckets: Dict[Tuple[str, str, str], List[int]] = {}
            for idx in non_geo_indices:
                r_ng = records_c[idx]
                sp_ng = str(r_ng.get("species_standardized", "Unknown"))
                st_ng = str(r_ng.get("stateProvince", "") or "").strip().upper() or "UNK_STATE"
                ct_ng = str(r_ng.get("county", "") or "").strip().upper() or "UNK_COUNTY"
                ng_buckets.setdefault((sp_ng, st_ng, ct_ng), []).append(idx)
            for b_key in sorted(ng_buckets.keys()):
                cand_ng = sorted(ng_buckets[b_key], key=lambda i: priority_tuples[i], reverse=True)
                non_ex_kept = 0
                seen_gath: Set[str] = set()
                deferred_ng: List[int] = []
                for i_ng in cand_ng:
                    if is_type_flags[i_ng] or is_preserved_flags[i_ng] or (preserve_all_gold and is_gold_flags[i_ng]):
                        thinned_indices.append(i_ng); continue
                    r_ng = records_c[i_ng]
                    gk_ng = f"{str(r_ng.get('recordedBy', '') or '').strip().lower()}::{str(r_ng.get('recordNumber', '') or '').strip().lower()}"
                    if gk_ng != "::" and gk_ng in seen_gath:
                        deferred_ng.append(i_ng); continue
                    if non_ex_kept < u_cap:
                        thinned_indices.append(i_ng); non_ex_kept += 1
                        if gk_ng != "::": seen_gath.add(gk_ng)
                for i_ng in deferred_ng:
                    if non_ex_kept < u_cap:
                        thinned_indices.append(i_ng); non_ex_kept += 1
        else:
            thinned_indices.extend(non_geo_indices)
        active_indices = sorted(set(thinned_indices))

    def _select_spatially_spread_quota(
        cand_pool: List[int],
        quota: int,
        stratum_values: Dict[int, str],
    ) -> List[int]:
        """Select up to `quota` indices preserving types/Gold and spreading across strata and farthest Haversine distance."""
        if len(cand_pool) <= quota:
            return sorted(cand_pool)

        if preserve_all_gold:
            gold_idxs = [i for i in cand_pool if is_gold_flags[i] or is_preserved_flags[i]]
            rem_pool = [i for i in cand_pool if not (is_gold_flags[i] or is_preserved_flags[i])]
        else:
            gold_idxs = [i for i in cand_pool if is_type_flags[i] or is_preserved_flags[i]]
            rem_pool = [i for i in cand_pool if not (is_type_flags[i] or is_preserved_flags[i])]

        rem_pool.sort(key=lambda i: priority_tuples[i], reverse=True)
        selected: List[int] = list(gold_idxs)
        if len(selected) >= quota:
            return (
                sorted(selected)
                if (preserve_all_gold or any(is_type_flags[i] or is_preserved_flags[i] for i in selected))
                else sorted(selected[:quota])
            )

        stratum_counts: Dict[str, int] = {}
        for i in selected:
            st_key = stratum_values[i]
            stratum_counts[st_key] = stratum_counts.get(st_key, 0) + 1

        avail = np.ones(len(rem_pool), dtype=bool)
        rem_lats = np.array([lats[i] if lats[i] is not None else np.nan for i in rem_pool], dtype=float)
        rem_lons = np.array([lons[i] if lons[i] is not None else np.nan for i in rem_pool], dtype=float)
        rem_geo = np.isfinite(rem_lats) & np.isfinite(rem_lons)
        min_d_km = np.where(rem_geo, np.inf, 0.0)
        init_sel_geo = [i for i in selected if lats[i] is not None and lons[i] is not None]
        has_sel_geo = bool(init_sel_geo)
        if has_sel_geo and bool(rem_geo.any()):
            for s_i in init_sel_geo:
                min_d_km[rem_geo] = np.minimum(min_d_km[rem_geo], haversine_distances_meters_vec(lats[s_i], lons[s_i], rem_lats[rem_geo], rem_lons[rem_geo]) * 0.001)

        while len(selected) < quota:
            avail_pos = np.flatnonzero(avail).tolist()
            if not avail_pos:
                break
            min_cnt = min(stratum_counts.get(stratum_values[rem_pool[p]], 0) for p in avail_pos)
            elig_pos = [p for p in avail_pos if stratum_counts.get(stratum_values[rem_pool[p]], 0) == min_cnt]
            best_pos = elig_pos[0] if not has_sel_geo else max(elig_pos, key=lambda p: (round(float(min_d_km[p]), 2), priority_tuples[rem_pool[p]]))
            avail[best_pos] = False
            best_i = rem_pool[best_pos]
            selected.append(best_i)
            st_key = stratum_values[best_i]
            stratum_counts[st_key] = stratum_counts.get(st_key, 0) + 1
            if bool(rem_geo[best_pos]):
                has_sel_geo = True
                upd = avail & rem_geo
                if bool(upd.any()):
                    min_d_km[upd] = np.minimum(min_d_km[upd], haversine_distances_meters_vec(lats[best_i], lons[best_i], rem_lats[upd], rem_lons[upd]) * 0.001)

        return sorted(selected)

    # Step D.1: Per-State Quota Balancing (max_per_state > 0)
    recs_d = out_df.to_dict(orient="records")
    if max_per_state is not None and int(max_per_state) > 0:
        state_quota, state_groups, county_labels = int(max_per_state), {}, {}
        for idx in active_indices:
            row = recs_d[idx]
            sp_val = str(row["species_standardized"])
            st_raw = row.get("stateProvince", "")
            st_val = str(st_raw if not pd.isna(st_raw) else "").strip().upper() or "UNKNOWN_STATE"
            cnty_raw = row.get("county", "")
            cnty_val = str(cnty_raw if not pd.isna(cnty_raw) else "").strip().upper() or (f"GRID_{int(round(lats[idx] * 4.0))}_{int(round(lons[idx] * 4.0))}" if (lats[idx] is not None and lons[idx] is not None) else f"UNSPECIFIED_{idx}")
            county_labels[idx] = cnty_val
            state_groups.setdefault((sp_val, st_val), []).append(idx)
        active_indices = sorted({i for g in state_groups.values() for i in _select_spatially_spread_quota(g, state_quota, county_labels)})

    # Step D.2: Per-Biogeographic-Region Quota Balancing (max_per_region > 0)
    if max_per_region is not None and int(max_per_region) > 0:
        region_quota, region_groups, state_labels = int(max_per_region), {}, {}
        for idx in active_indices:
            row = recs_d[idx]
            sp_val = str(row["species_standardized"])
            reg_raw, st_raw = row.get("regional_group", ""), row.get("stateProvince", "")
            reg_val = str(reg_raw if not pd.isna(reg_raw) else "").strip() or "Unassigned_NA"
            state_labels[idx] = str(st_raw if not pd.isna(st_raw) else "").strip().upper() or "UNKNOWN_STATE"
            region_groups.setdefault((sp_val, reg_val), []).append(idx)
        active_indices = sorted({i for g in region_groups.values() for i in _select_spatially_spread_quota(g, region_quota, state_labels)})

    out_df = out_df.iloc[active_indices].reset_index(drop=True)
    if out_df.empty:
        out_df["spatial_balance_weight"] = pd.Series(dtype=float)
        return out_df

    # Step E: Compute Continuous `spatial_balance_weight` strictly over non-quarantined active anchors
    ret_lats = np.array([lats[i] if lats[i] is not None else np.nan for i in active_indices], dtype=float)
    ret_lons = np.array([lons[i] if lons[i] is not None else np.nan for i in active_indices], dtype=float)
    ret_taxa = out_df["species_standardized"].astype(str).tolist()
    has_auth_wt, eligible_anchor_mask = "authority_weight" in out_df.columns, np.ones(len(out_df), dtype=bool)
    for k, row_k in enumerate(out_df.to_dict(orient="records")):
        if _as_bool_flag(row_k.get("is_centroid_or_inst_coord")):
            eligible_anchor_mask[k] = False; continue
        raw_ts_k = row_k.get("type_status") if not pd.isna(row_k.get("type_status", "")) else row_k.get("typeStatus")
        if classify_nomenclatural_type_rank(raw_ts_k)[0] >= 1:
            continue
        if has_auth_wt and not pd.isna(row_k.get("authority_weight")):
            try:
                if float(row_k.get("authority_weight")) <= 0.0:
                    eligible_anchor_mask[k] = False; continue
            except (ValueError, TypeError): pass
        tier_k = str(row_k.get("determiner_tier", "") if not pd.isna(row_k.get("determiner_tier", "")) else "").strip()
        if tier_k == "Tier_3_Bronze" and not _as_bool_flag(row_k.get("is_promoted_bronze")):
            eligible_anchor_mask[k] = False

    spatial_weights = np.ones(len(out_df), dtype=float)
    bandwidth_km = 25.0

    taxon_to_rows: Dict[str, List[int]] = {}
    for k, sp_name in enumerate(ret_taxa):
        taxon_to_rows.setdefault(sp_name, []).append(k)

    def _taxon_kde_weights(t_idxs: List[int]) -> Tuple[np.ndarray, np.ndarray]:
        t_arr = np.array(t_idxs, dtype=int)
        geo_idxs = t_arr[np.isfinite(ret_lats[t_arr]) & np.isfinite(ret_lons[t_arr]) & eligible_anchor_mask[t_arr]]
        if len(geo_idxs) == 0: return geo_idxs, np.empty(0, dtype=float)
        rad_lat, rad_lon = np.radians(ret_lats[geo_idxs]), np.radians(ret_lons[geo_idxs])
        dlat_mat, dlon_mat = rad_lat[:, None] - rad_lat[None, :], rad_lon[:, None] - rad_lon[None, :]
        a_mat = np.sin(dlat_mat / 2.0) ** 2 + np.cos(rad_lat[:, None]) * np.cos(rad_lat[None, :]) * (np.sin(dlon_mat / 2.0) ** 2)
        dist_km_mat = 2.0 * 6371.0 * np.arcsin(np.clip(np.sqrt(a_mat), 0.0, 1.0))
        kern_mat = np.exp(-(dist_km_mat ** 2) / (2.0 * (bandwidth_km ** 2))) + 0.35 * np.exp(-(dist_km_mat ** 2) / (2.0 * ((3.0 * bandwidth_km) ** 2)))
        np.fill_diagonal(kern_mat, 0.0)
        w_raw = 1.0 / np.sqrt(np.maximum(1.0 + np.sum(kern_mat, axis=1), 1e-8))
        mean_raw = float(np.mean(w_raw))
        w_spatial = np.clip((w_raw / mean_raw) if mean_raw > 0.0 else np.ones_like(w_raw), 0.20, 3.00)
        for _ in range(3):
            if (m_cur := float(np.mean(w_spatial))) > 0.0: w_spatial = np.clip(w_spatial / m_cur, 0.20, 3.00)
        return geo_idxs, np.round(w_spatial, 6)

    tx_grps = list(taxon_to_rows.values())
    w_e = min(resolve_max_workers(cap=8), len(tx_grps)) if len(tx_grps) > 1 else 1
    if w_e > 1:
        with ThreadPoolExecutor(max_workers=w_e) as e_pool: kde_res = list(e_pool.map(_taxon_kde_weights, tx_grps))
    else: kde_res = [_taxon_kde_weights(g) for g in tx_grps]
    for geo_idxs, w_vals in kde_res:
        if len(geo_idxs) > 0: spatial_weights[geo_idxs] = w_vals

    out_df["spatial_balance_weight"] = spatial_weights
    return out_df
