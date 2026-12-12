#!/usr/bin/env python3
"""Step 02 figure cohort prep, quantile exemplar selection, and Plate 02A (`fig02a_lm3_organ_and_ect_exemplars.png`)."""

from __future__ import annotations

import logging, re, sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple
import numpy as np, pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.figures.shared.taxon_palette_py import get_fixed_taxon_style_py
from plantmatics.figures.vision_plates.step02_fig_ect_exemplars import (
    _render_lm3_ect_rgb, _render_lm3_silhouette_card, export_taxon_ect_exemplars, filter_canonical_cauline_exemplar_pool,
)
from plantmatics.figures.vision_plates.step02_fig_parallel_utils import batch_screen_smooth_closed_masks, prepare_plate02a_tile_cards
from plantmatics.figures.vision_plates.step02_fig_plate02a_cards import (
    build_leaf_tile_entry, draw_bottom_landmark_legend, draw_tile_ax, evict_taped_or_clipped_exemplar,
)
from plantmatics.figures.vision_plates.step02_fig_style_assets import (
    _atomic_save_matplotlib_fig, _discover_downstream_table, _is_valid_smooth_closed_mask,
    _load_mask_or_contour_u8, _parse_bool_val, _resolve_asset_path, _resolve_facade_hook,
    _standardize_packera_species_py, format_icn_taxon_mathtext, get_combinatorial_taxon_style,
)

logger = logging.getLogger("SegmentAndExtract")

_ORIG_ATOMIC_SAVE, _ORIG_DISCOVER_TABLE = _atomic_save_matplotlib_fig, _discover_downstream_table
_ORIG_IS_VALID_MASK, _ORIG_LOAD_MASK = _is_valid_smooth_closed_mask, _load_mask_or_contour_u8
_ORIG_RESOLVE_ASSET_PATH, _ORIG_EXPORT_ECT = _resolve_asset_path, export_taxon_ect_exemplars
_ORIG_RENDER_ECT, _ORIG_RENDER_SIL = _render_lm3_ect_rgb, _render_lm3_silhouette_card

_LEGACY_STEP02_STEMS: Tuple[str, ...] = (
    "fig02a_segmentation_qc_distributions", "fig02b_silhouette_montage",
    "fig02b_silhouette_montage_supplement", "fig02c_cauline_silhouette_montage",
    "fig02c_cauline_silhouette_montage_supplement", "fig02d_basal_ect_radial_montage",
    "fig02e_cauline_ect_radial_montage",
)


def _cleanup_legacy_step02_artifacts(out_dir: Path) -> None:
    """Remove legacy multi-page or duplicate Step 02 PDF/PNG remnants from prior pipeline versions."""
    for legacy_stem in _LEGACY_STEP02_STEMS:
        for ext in (".pdf", ".png"):
            (out_dir / f"{legacy_stem}{ext}").unlink(missing_ok=True)


def _resolve_atomic_fig_saver() -> Any:
    """Resolve atomic figure saver, honoring monkeypatches on Step 02 pipeline or figures facades."""
    for mod_name in ("plantmatics.pipeline.cli.02_segment_and_extract", "plantmatics.figures.vision_plates.step02_figures", "plantmatics.figures.vision_plates.step02_fig_style_assets"):
        if (mod := sys.modules.get(mod_name)) is not None:
            if (patched := getattr(mod, "_atomic_save_matplotlib_fig", None)) is not None and patched is not _ORIG_ATOMIC_SAVE:
                return patched
    return _atomic_save_matplotlib_fig


def _is_exemplar_eligible(row: pd.Series, out_dir: Path, misid_cats: Set[str], outlier_cats: Set[str], outlier_leaf_keys: Set[Tuple[str, int]]) -> bool:
    """Check whether a segmented leaf passes downstream outlier, misid, EFA QC, LM3 gate, and closed-mask checks."""
    c_s, lid = str(row.get("cat_clean", "")).strip(), (int(float(row.get("leaf_id", 1))) if pd.notna(row.get("leaf_id", 1)) else 1)
    if c_s in misid_cats or c_s in outlier_cats or (c_s, lid) in outlier_leaf_keys:
        return False
    if "efa_qc_pass" in row and pd.notna(row.get("efa_qc_pass")) and not _parse_bool_val(row.get("efa_qc_pass", True), default=True):
        return False
    if str(row.get("qc_flag_reason", "PASS") or "PASS").strip().upper() not in {"", "PASS", "OK", "NONE", "NA", "NAN"}:
        return False
    is_dis = _parse_bool_val(row.get("bilateral_lobe_symmetry", False), default=False)
    is_caul = str(row.get("zone_clean", row.get("leaf_zone", "basal"))).strip().lower() == "cauline"
    if not is_dis and "lm3_gates_pass" in row and pd.notna(row.get("lm3_gates_pass")) and not _parse_bool_val(row.get("lm3_gates_pass", True), default=True):
        return False
    arch_v = pd.to_numeric(row.get("archetype_score"), errors="coerce")
    min_arch = 0.15 if is_dis else (0.25 if is_caul else 0.72)
    if pd.notna(arch_v) and float(arch_v) < min_arch:
        return False
    return _resolve_facade_hook("_is_valid_smooth_closed_mask", _is_valid_smooth_closed_mask, _ORIG_IS_VALID_MASK)(row.get("mask_path", ""), out_dir)


_ORIG_IS_EXEMPLAR_ELIGIBLE = _is_exemplar_eligible


def _pick_distinct_quantile_rows(cand_df: pd.DataFrame, quantiles: Sequence[float], window: float = 0.10, max_ar: float = 8.5, min_sol: float = 0.42) -> List[Optional[pd.Series]]:
    """Select distinct authority-, archetype-, and calibration-prioritized leaves near target shape quantiles."""
    if len(cand_df) == 0:
        return [None] * len(quantiles)
    work = cand_df
    if "ar_clean" in work.columns:
        non_sliver = work[work["ar_clean"].isna() | (work["ar_clean"] <= max_ar)]
        if len(non_sliver) > 0:
            work = non_sliver
    if "solidity_clean" in work.columns and min_sol > 0:
        cohesive = work[work["solidity_clean"].isna() | (work["solidity_clean"] >= min_sol)]
        if len(cohesive) >= len(quantiles):
            work = cohesive
    if "is_crop_clipped" in work.columns:
        unclipped = work[~work["is_crop_clipped"].apply(_parse_bool_val)]
        if len(unclipped) > 0:
            work = unclipped

    ranked = work.assign(
        _ar=work["ar_clean"].fillna(work["ar_clean"].median() if work["ar_clean"].notna().any() else 1.8),
        _sol=work["solidity_clean"].fillna(0.85),
    ).sort_values(by=["_ar", "_sol"], ascending=[True, False])
    n_r = len(ranked)
    q_pos = [p / max(1, n_r - 1) if n_r > 1 else 0.5 for p in range(n_r)]
    meta_scores: List[Tuple[int, int, int, int, float]] = []
    for p in range(n_r):
        r_p = ranked.iloc[p]
        is_t, t_str = (1 if _parse_bool_val(r_p.get("is_type_specimen", False)) else 0), str(r_p.get("determiner_tier", "")).strip()
        t_rk = 3 if ("Tier_1" in t_str or "Gold" in t_str) else (2 if ("Tier_2" in t_str or "Silver" in t_str) else (1 if ("Tier_3" in t_str or "Bronze" in t_str) else 0))
        is_c = 1 if (_parse_bool_val(r_p.get("is_calibrated_mm", False)) and str(r_p.get("scale_source", "")).strip().lower() not in {"mp_estimated", "predicted_from_megapixels", "uncalibrated"}) else 0
        arch_num = pd.to_numeric(r_p.get("archetype_score", None), errors="coerce")
        lqw_v = pd.to_numeric(r_p.get("leaf_quality_weight", r_p.get("archetype_score", 0.5)), errors="coerce")
        meta_scores.append((is_t, 1 if (pd.notna(arch_num) and float(arch_num) >= 0.85) else 0, t_rk, is_c, round(float(lqw_v), 4) if pd.notna(lqw_v) else 0.5))

    used_idx: Set[Any] = set()
    used_cats: Set[str] = set()
    picked: List[Optional[pd.Series]] = []
    for q in quantiles:
        avail = [p for p in range(n_r) if ranked.index[p] not in used_idx]
        if not avail:
            picked.append(None)
            continue
        win = [p for p in avail if abs(q_pos[p] - q) <= window]
        if win:
            chosen_pos = max(win, key=lambda p: (0 if str(ranked.iloc[p].get("cat_clean", "")) in used_cats else 1, *meta_scores[p], -abs(q_pos[p] - q)))
        else:
            chosen_pos = min(avail, key=lambda p: (round(abs(q_pos[p] - q), 6), 1 if str(ranked.iloc[p].get("cat_clean", "")) in used_cats else 0, *(-x for x in meta_scores[p])))
        used_idx.add(ranked.index[chosen_pos])
        used_cats.add(str(ranked.iloc[chosen_pos].get("cat_clean", "")))
        picked.append(ranked.iloc[chosen_pos])
    return picked


def prepare_step02_figure_context(
    extracted_df: pd.DataFrame, out_dir: Path, vouchers_df: Optional[pd.DataFrame] = None
) -> Dict[str, Any]:
    """Clean stale legacy artifacts, enrich Step 02 manifests with voucher/QC flags, and build shared plate context."""
    discover_fn = _resolve_facade_hook("_discover_downstream_table", _discover_downstream_table, _ORIG_DISCOVER_TABLE)
    _cleanup_legacy_step02_artifacts(out_dir)

    df = extracted_df.copy()
    if "catalogNumber" not in df.columns:
        df["catalogNumber"] = [f"SPEC_{i:04d}" for i in range(len(df))]
    df["cat_clean"] = df["catalogNumber"].astype(str).str.strip()
    active_cats: Set[str] = set(df["cat_clean"].unique()) - {"", "nan", "None"}

    if vouchers_df is None and (v_cand := discover_fn("curated_vouchers.csv", out_dir, active_cats)) is not None:
        try:
            vouchers_df = pd.read_csv(v_cand, low_memory=False)
        except Exception:
            vouchers_df = None

    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        v_sub = vouchers_df.drop_duplicates(subset=["catalogNumber"]).copy()
        v_sub["cat_clean"] = v_sub["catalogNumber"].astype(str).str.strip()
        matched_vcats = set(v_sub["cat_clean"]) & active_cats
        if matched_vcats:
            df = df[df["cat_clean"].isin(matched_vcats)].copy()
            active_cats = matched_vcats
        for v_col in ("species_standardized", "scientificName", "infraspecific_taxon", "determiner_tier", "is_type_specimen", "type_status", "image_path"):
            if v_col in v_sub.columns and v_col not in df.columns:
                df[v_col] = df["cat_clean"].map(dict(zip(v_sub["cat_clean"], v_sub[v_col])))

    sp_col = next((c for c in ("species_standardized", "scientificName", "species_name", "species_raw", "taxon") if c in df.columns), None)
    inf_col = "infraspecific_taxon" if "infraspecific_taxon" in df.columns else None
    if sp_col is not None:
        base_sp = df[sp_col].apply(_standardize_packera_species_py)
        use_inf = inf_col is not None and int(base_sp.nunique()) <= 2
        df["species_clean"] = [_standardize_packera_species_py(s, inf) for s, inf in zip(df[sp_col], df[inf_col])] if use_inf else base_sp
    else:
        df["species_clean"] = "Unassigned_Packera"

    df["solidity_clean"] = pd.to_numeric(df.get("solidity", df.get("sol_val", np.nan)), errors="coerce")
    df["ar_clean"] = pd.to_numeric(df.get("aspect_ratio", df.get("ar_val", np.nan)), errors="coerce")
    df["zone_clean"] = df["leaf_zone"].astype(str).str.strip().str.lower() if "leaf_zone" in df.columns else pd.Series("basal", index=df.index)
    df["zone_clean"] = df["zone_clean"].where(df["zone_clean"].isin({"basal", "cauline"}), "basal")

    outlier_leaf_keys: Set[Tuple[str, int]] = set()
    outlier_cats: Set[str] = set()
    misid_cats: Set[str] = set()

    if (ind_efa_p := discover_fn("leaf_efa_harmonics_individual.csv", out_dir, active_cats)) is not None:
        try:
            ind_df = pd.read_csv(ind_efa_p, low_memory=False)
            if {"catalogNumber", "is_contour_outlier"}.issubset(ind_df.columns):
                o_sub = ind_df.loc[ind_df["is_contour_outlier"].apply(_parse_bool_val)]
                if "leaf_id" in o_sub.columns:
                    has_lid = o_sub["leaf_id"].notna()
                    outlier_leaf_keys.update(zip(o_sub.loc[has_lid, "catalogNumber"].astype(str).str.strip(), o_sub.loc[has_lid, "leaf_id"].astype(float).astype(int)))
                    outlier_cats.update(o_sub.loc[~has_lid, "catalogNumber"].astype(str).str.strip())
                else:
                    outlier_cats.update(o_sub["catalogNumber"].astype(str).str.strip())
            if "leaf_quality_weight" in ind_df.columns and "leaf_quality_weight" not in df.columns and "catalogNumber" in ind_df.columns:
                w_num = pd.to_numeric(ind_df["leaf_quality_weight"], errors="coerce")
                w_ok = w_num.notna()
                c_w = ind_df.loc[w_ok, "catalogNumber"].astype(str).str.strip()
                l_w = pd.to_numeric(ind_df.loc[w_ok, "leaf_id"], errors="coerce").fillna(1).astype(int) if "leaf_id" in ind_df.columns else pd.Series(1, index=c_w.index)
                lqw_map: Dict[Tuple[str, int], float] = dict(zip(zip(c_w, l_w), w_num.loc[w_ok].astype(float)))
                lqw_fb: Dict[str, float] = dict(zip(c_w, w_num.loc[w_ok].astype(float)))
                lids_df = pd.to_numeric(df["leaf_id"], errors="coerce").fillna(1).astype(int) if "leaf_id" in df.columns else pd.Series(1, index=df.index)
                df["leaf_quality_weight"] = [lqw_map.get((c, l), lqw_fb.get(c, float("nan"))) for c, l in zip(df["cat_clean"], lids_df)]
        except Exception:
            pass

    if (otu_efa_p := discover_fn("leaf_efa_harmonics.csv", out_dir, active_cats)) is not None:
        try:
            otu_df = pd.read_csv(otu_efa_p, low_memory=False)
            if {"catalogNumber", "is_contour_outlier"}.issubset(otu_df.columns):
                outlier_cats.update(otu_df.loc[otu_df["is_contour_outlier"].apply(_parse_bool_val), "catalogNumber"].astype(str).str.strip())
        except Exception:
            pass

    if (mflags_p := discover_fn("morphometric_flags.csv", out_dir, active_cats)) is not None:
        try:
            mf_df = pd.read_csv(mflags_p, low_memory=False)
            if "catalogNumber" in mf_df.columns:
                mf_m = (mf_df["misidentification_flag"].apply(_parse_bool_val) if "misidentification_flag" in mf_df.columns else pd.Series(False, index=mf_df.index)) | (
                    mf_df["is_confident_label_noise"].apply(_parse_bool_val) if "is_confident_label_noise" in mf_df.columns else pd.Series(False, index=mf_df.index)
                )
                misid_cats.update(mf_df.loc[mf_m, "catalogNumber"].astype(str).str.strip())
        except Exception:
            pass

    elig_fn = _resolve_facade_hook("_is_exemplar_eligible", _is_exemplar_eligible, _ORIG_IS_EXEMPLAR_ELIGIBLE)
    if elig_fn is not _ORIG_IS_EXEMPLAR_ELIGIBLE:
        df["exemplar_ok"] = [elig_fn(r, out_dir, misid_cats, outlier_cats, outlier_leaf_keys) for _, r in df.iterrows()]
    else:
        is_vm_fn = _resolve_facade_hook("_is_valid_smooth_closed_mask", _is_valid_smooth_closed_mask, _ORIG_IS_VALID_MASK)
        res_a_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
        lids_i = pd.to_numeric(df["leaf_id"], errors="coerce").fillna(1).astype(int) if "leaf_id" in df.columns else pd.Series(1, index=df.index)
        pre_ok = ~df["cat_clean"].isin(misid_cats | outlier_cats)
        if outlier_leaf_keys:
            pre_ok &= pd.Series([(c, l) not in outlier_leaf_keys for c, l in zip(df["cat_clean"], lids_i)], index=df.index, dtype=bool)
        if "efa_qc_pass" in df.columns:
            pre_ok &= pd.Series([_parse_bool_val(v, default=True) if pd.notna(v) else True for v in df["efa_qc_pass"]], index=df.index, dtype=bool)
        if "qc_flag_reason" in df.columns:
            pre_ok &= df["qc_flag_reason"].fillna("PASS").astype(str).str.strip().str.upper().isin({"", "PASS", "OK", "NONE", "NA", "NAN"})
        is_dis_s = df["bilateral_lobe_symmetry"].apply(_parse_bool_val) if "bilateral_lobe_symmetry" in df.columns else pd.Series(False, index=df.index, dtype=bool)
        is_caul_s = df["zone_clean"] == "cauline"
        if "lm3_gates_pass" in df.columns:
            lm3_ok = pd.Series([_parse_bool_val(v, default=True) if pd.notna(v) else True for v in df["lm3_gates_pass"]], index=df.index, dtype=bool)
            pre_ok &= is_dis_s | lm3_ok
        if "archetype_score" in df.columns:
            arch_s = pd.to_numeric(df["archetype_score"], errors="coerce")
            min_arch = np.where(is_dis_s.to_numpy(bool), 0.15, np.where(is_caul_s.to_numpy(bool), 0.25, 0.72))
            pre_ok &= arch_s.isna() | (arch_s >= min_arch)
        m_series = df["mask_path"] if "mask_path" in df.columns else pd.Series("", index=df.index)
        m_map = batch_screen_smooth_closed_masks(m_series.loc[pre_ok].tolist(), out_dir, is_vm_fn, _ORIG_IS_VALID_MASK, res_a_fn, _ORIG_RESOLVE_ASSET_PATH)
        valid_m = pd.Series([m_map.get("" if p is None else str(p).strip(), False) for p in m_series], index=df.index, dtype=bool)
        if is_vm_fn is _ORIG_IS_VALID_MASK and res_a_fn is _ORIG_RESOLVE_ASSET_PATH:
            df["_valid_closed_mask"] = valid_m
        df["exemplar_ok"] = pre_ok & valid_m

    sp_counts = df["species_clean"].value_counts()
    valid_taxa = [s for s in sp_counts.index if s not in {"Unassigned_Packera", "Unknown", ""} and pd.notna(s)]
    active_taxa = sorted(valid_taxa if valid_taxa else [str(s) for s in sp_counts.index if str(s).strip()])
    return {
        "df": df, "vouchers_df": vouchers_df, "active_taxa": active_taxa,
        "style_map": get_combinatorial_taxon_style(active_taxa),
        "has_cauline_any": bool((df["zone_clean"] == "cauline").any()),
        "misid_cats": misid_cats, "outlier_cats": outlier_cats, "outlier_leaf_keys": outlier_leaf_keys,
    }


def _filter_high_conf_zone(pool_df: pd.DataFrame, strict_archetype: bool = True) -> pd.DataFrame:
    """Prefer confident zone assignments (>= 0.72) and archetypal intact leaves for medoids."""
    out = pool_df
    if len(out) >= 2 and "leaf_zone_confidence" in out.columns:
        hi = out[pd.to_numeric(out["leaf_zone_confidence"], errors="coerce").fillna(1.0) >= 0.72]
        if len(hi) >= 2:
            out = hi
    if strict_archetype and len(out) >= 5 and "archetype_score" in out.columns:
        ha = out[pd.to_numeric(out["archetype_score"], errors="coerce").fillna(0.85) >= 0.78]
        if len(ha) >= 4:
            out = ha
    return out


def render_plate02a_and_ect_cache(ctx: Dict[str, Any], out_dir: Path, save_fig_fn: Optional[Any] = None) -> Path:
    """Export native LM3/ECT exemplar caches and render Plate 02A (`fig02a_lm3_organ_and_ect_exemplars.png`)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    df, active_taxa = ctx["df"], ctx["active_taxa"]
    has_cauline_any, misid_cats, outlier_cats = ctx["has_cauline_any"], ctx["misid_cats"], ctx["outlier_cats"]
    export_ect_fn = _resolve_facade_hook("export_taxon_ect_exemplars", export_taxon_ect_exemplars, _ORIG_EXPORT_ECT)
    resolve_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
    load_mask_fn = _resolve_facade_hook("_load_mask_or_contour_u8", _load_mask_or_contour_u8, _ORIG_LOAD_MASK)
    render_ect_fn = _resolve_facade_hook("_render_lm3_ect_rgb", _render_lm3_ect_rgb, _ORIG_RENDER_ECT)
    render_sil_fn = _resolve_facade_hook("_render_lm3_silhouette_card", _render_lm3_silhouette_card, _ORIG_RENDER_SIL)
    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()

    clean_for_ect = df[df["exemplar_ok"]].copy() if df["exemplar_ok"].any() else df
    try:
        export_ect_fn(extracted_df=clean_for_ect, figures_dir=out_dir, zone="basal", max_taxa=None)
        if has_cauline_any:
            export_ect_fn(extracted_df=clean_for_ect, figures_dir=out_dir, zone="cauline", max_taxa=None)
    except Exception as exc_ect:
        logger.warning(f"Could not export taxon LM3/ECT exemplars: {exc_ect}")

    hooks_unpatched = (resolve_fn is _ORIG_RESOLVE_ASSET_PATH and load_mask_fn is _ORIG_LOAD_MASK and render_ect_fn is _ORIG_RENDER_ECT and render_sil_fn is _ORIG_RENDER_SIL)
    single_taxon_mode = len(active_taxa) == 1

    def _prepare_taxon_tiles(item: Tuple[int, str]) -> Tuple[int, str, int, int, int, Optional[str], List[Any], List[Any]]:
        r_idx, sp_name = item
        sp_all = df[df["species_clean"] == sp_name]
        sp_clean = sp_all[sp_all["exemplar_ok"]]
        warn_msg: Optional[str] = None
        if len(sp_clean) == 0:
            n_miss = sum(1 for _, r_chk in sp_all.iterrows() if resolve_fn(r_chk.get("mask_path", ""), out_dir) is None)
            if n_miss > 0:
                warn_msg = f"fig02a: {n_miss} / {len(sp_all)} {sp_name} extracted leaves have no resolvable mask/contour asset on disk."
        col_hex, _ = get_fixed_taxon_style_py(sp_name)
        basal_raw = sp_clean[sp_clean["zone_clean"] == "basal"]
        if len(basal_raw) == 0 and len(sp_all[sp_all["zone_clean"] == "basal"]) > 0:
            sp_b = sp_all[sp_all["zone_clean"] == "basal"]
            empty_m = pd.Series([not bool(str(pv or "").strip()) for pv in sp_b.get("mask_path", pd.Series("", index=sp_b.index))], index=sp_b.index, dtype=bool)
            basal_raw = sp_b[(~sp_b["cat_clean"].isin(misid_cats | outlier_cats)) & empty_m]
        basal_med_pool = _filter_high_conf_zone(basal_raw, strict_archetype=True)
        basal_full_pool = _filter_high_conf_zone(basal_raw, strict_archetype=False)
        cauline_pool = filter_canonical_cauline_exemplar_pool(sp_clean[sp_clean["zone_clean"] == "cauline"], basal_med_pool)
        n_b_tot, n_c_tot = int((sp_all["zone_clean"] == "basal").sum()), int((sp_all["zone_clean"] == "cauline").sum())
        tile_cache: Dict[Any, Tuple[Optional[np.ndarray], Optional[np.ndarray]]] = {}

        if single_taxon_mode:
            b_rows = _pick_distinct_quantile_rows(basal_med_pool, [0.20, 0.50, 0.80], max_ar=8.0, min_sol=0.55)
            used_b: Set[Any] = set()
            b_entries = []
            for r_b in b_rows:
                rb_c = evict_taped_or_clipped_exemplar(r_b, basal_med_pool, out_dir, load_mask_fn, used_b)
                if rb_c is not None:
                    used_b.add(rb_c.name)
                b_entries.append(build_leaf_tile_entry(rb_c, col_hex, out_dir, load_mask_fn, render_sil_fn, tile_cache, "Insufficient\nbasal leaves"))
            c_entries: List[Any] = []
            if has_cauline_any and len(cauline_pool) > 0:
                c_rows = _pick_distinct_quantile_rows(cauline_pool, [0.20, 0.50, 0.80], max_ar=7.0, min_sol=0.45)
                used_c: Set[Any] = set()
                for r_c in c_rows:
                    rc_c = evict_taped_or_clipped_exemplar(r_c, cauline_pool, out_dir, load_mask_fn, used_c)
                    if rc_c is not None:
                        used_c.add(rc_c.name)
                    c_entries.append(build_leaf_tile_entry(rc_c, col_hex, out_dir, load_mask_fn, render_sil_fn, tile_cache, "No cauline leaves\npassing QC"))
            return r_idx, sp_name, len(sp_all), n_b_tot, n_c_tot, warn_msg, b_entries, c_entries

        if not has_cauline_any:
            q_rows = _pick_distinct_quantile_rows(basal_med_pool, [0.20, 0.50, 0.80], max_ar=8.0, min_sol=0.55)
            specs = [(q_rows[0], basal_med_pool, "Single basal\nleaf in cohort"), (q_rows[1], basal_med_pool, "No basal leaves\npassing QC"), (q_rows[2], basal_med_pool, "Single basal\nleaf in cohort")]
        else:
            b_med_r = _pick_distinct_quantile_rows(basal_med_pool, [0.50], max_ar=8.0, min_sol=0.55)[0]
            b_alt_pool = basal_full_pool.loc[basal_full_pool.index != b_med_r.name] if b_med_r is not None else basal_full_pool
            b_80_r = _pick_distinct_quantile_rows(b_alt_pool, [0.80], max_ar=8.0, min_sol=0.50)[0]
            c_med_r = _pick_distinct_quantile_rows(cauline_pool, [0.50], max_ar=7.0, min_sol=0.48)[0]
            specs = [(b_med_r, basal_med_pool, "No basal leaves\npassing QC"), (b_80_r, b_alt_pool, "Single basal\nleaf in cohort"), (c_med_r, cauline_pool, "No cauline leaves\npassing QC")]
        used_ids: Set[Any] = set()
        entries = []
        for r_sel, pool_ref, emp_lbl in specs:
            r_clean = evict_taped_or_clipped_exemplar(r_sel, pool_ref, out_dir, load_mask_fn, used_ids)
            if r_clean is not None:
                used_ids.add(r_clean.name)
            entries.append(build_leaf_tile_entry(r_clean, col_hex, out_dir, load_mask_fn, render_sil_fn, tile_cache, emp_lbl))
        return r_idx, sp_name, len(sp_all), n_b_tot, n_c_tot, warn_msg, entries, []

    all_tiles = prepare_plate02a_tile_cards(list(enumerate(active_taxa)), _prepare_taxon_tiles, hooks_unpatched=hooks_unpatched)
    for t in all_tiles:
        if t[5]:
            logger.warning(t[5])
    qual_tiles = [t for t in all_tiles if any(p[0] is not None for p in (t[6] + t[7]))]
    zero_tiles = [t for t in all_tiles if not any(p[0] is not None for p in (t[6] + t[7]))]
    plot_tiles = qual_tiles if qual_tiles else all_tiles

    if single_taxon_mode and len(plot_tiles) == 1:
        _oi, sp_name, n_all, n_b, n_c, _wm, b_ent, c_ent = plot_tiles[0]
        rows_spec = [("Basal Rosette", n_b, b_ent)] + ([("Cauline Stem", n_c, c_ent)] if c_ent else [])
        banners = ["20th %ile (Compact RGB)", "50th %ile (Medoid RGB)", "80th %ile (Elongated RGB)"]
        fig_a = plt.figure(figsize=(11.6, 4.35 * len(rows_spec) + 1.15), dpi=300)
        gs = GridSpec(len(rows_spec), 3, figure=fig_a, left=0.145, right=0.98, top=0.84 if len(rows_spec) == 2 else 0.74, bottom=0.09 if len(rows_spec) == 2 else 0.14, wspace=0.08, hspace=0.22)
        for r_i, (z_lbl, z_n, r_entries) in enumerate(rows_spec):
            for c_i, ent in enumerate(r_entries):
                ax = fig_a.add_subplot(gs[r_i, c_i])
                if c_i == 0:
                    ax.set_ylabel(f"{z_lbl}\n({z_n:,} leaves)", fontsize=10.2, fontweight="bold", color="#0f172a", rotation=0, ha="right", va="center", labelpad=10)
                draw_tile_ax(ax, ent, banners[c_i] if r_i == 0 else "", small_font=False)
        fig_a.suptitle(f"{format_icn_taxon_mathtext(sp_name, abbreviate_genus=False)}: LeafMachine3 Organ Exemplars ({n_all:,} leaves)", fontsize=13.0, fontweight="bold", color="#0f172a", y=0.965)
        draw_bottom_landmark_legend(fig_a, include_row_glyph_note=False)
        fig02a_png = saver(fig_a, out_dir / "fig02a_lm3_organ_and_ect_exemplars", dpi=300)
        plt.close(fig_a)
        return fig02a_png[1] if isinstance(fig02a_png, tuple) else Path(fig02a_png)

    col_headers = ["Basal 20th %ile (RGB)", "Basal Medoid (50% RGB)", "Basal 80th %ile (RGB)"] if not has_cauline_any else ["Basal Medoid (50% RGB)", "Basal 80th %ile (RGB)", "Cauline Medoid (50% RGB)"]
    n_plot = max(1, len(plot_tiles))
    n_macro_cols = 3 if n_plot > 18 else (2 if n_plot >= 9 else 1)
    n_grid_rows = int(np.ceil(n_plot / float(n_macro_cols)))
    fig_w = 15.6 if n_macro_cols >= 2 else 11.0
    fig_h = max(4.8, min(17.6, 2.04 * n_grid_rows + 1.55))
    fig_a = plt.figure(figsize=(fig_w, fig_h), dpi=300)
    outer_gs = GridSpec(n_grid_rows, n_macro_cols, figure=fig_a, left=0.115 if n_macro_cols >= 2 else 0.16, right=0.985, top=0.922, bottom=0.058, wspace=0.28, hspace=0.26)

    for idx_p, (_oi, sp_name, n_all, _nb, _nc, _wm, entries, _) in enumerate(plot_tiles):
        g_row, g_col = idx_p // n_macro_cols, idx_p % n_macro_cols
        sub_gs = outer_gs[g_row, g_col].subgridspec(1, 3, wspace=0.06)
        sp_col, sp_mk = get_fixed_taxon_style_py(sp_name)
        for c_idx, ent in enumerate(entries):
            ax = fig_a.add_subplot(sub_gs[0, c_idx])
            if c_idx == 0:
                from matplotlib.transforms import offset_copy
                wrapped_sp = re.sub(r"\s+(subsp\.|var\.|f\.)\s+", r"\n\1 ", format_icn_taxon_mathtext(sp_name, abbreviate_genus=True))
                ax.set_ylabel(f"{wrapped_sp}\n({n_all:,} leaves)", fontsize=8.8 if n_macro_cols >= 2 else 9.5, color="#0f172a", rotation=0, ha="right", va="center", labelpad=20)
                ax.scatter([0.0], [0.50], transform=offset_copy(ax.transAxes, fig=fig_a, x=-10, y=0, units="points"), s=42, marker=sp_mk, facecolors="none", edgecolors=sp_col, linewidths=1.7, clip_on=False, zorder=8)
            draw_tile_ax(ax, ent, col_headers[c_idx] if g_row == 0 else "", small_font=(n_macro_cols >= 2))

    foot = ""
    if zero_tiles and qual_tiles:
        om_txt = ", ".join(f"{format_icn_taxon_mathtext(t[1], abbreviate_genus=True)} ({t[2]} leaves)" for t in zero_tiles)
        foot = f"Excluded (zero clean cutouts passing QC): {om_txt}"
    fig_a.suptitle(f"LeafMachine3 Basal & Cauline Organ Exemplars ({len(plot_tiles)} {'Taxon' if len(plot_tiles) == 1 else 'Taxa'})", fontsize=13.2, fontweight="bold", color="#0f172a", y=0.985)
    draw_bottom_landmark_legend(fig_a, footnote_txt=foot, include_row_glyph_note=True)
    fig02a_png = saver(fig_a, out_dir / "fig02a_lm3_organ_and_ect_exemplars", dpi=300)
    plt.close(fig_a)
    return fig02a_png[1] if isinstance(fig02a_png, tuple) else Path(fig02a_png)


__all__ = [
    "_LEGACY_STEP02_STEMS", "_cleanup_legacy_step02_artifacts", "_resolve_atomic_fig_saver",
    "_is_exemplar_eligible", "_pick_distinct_quantile_rows",
    "prepare_step02_figure_context", "render_plate02a_and_ect_cache",
]
