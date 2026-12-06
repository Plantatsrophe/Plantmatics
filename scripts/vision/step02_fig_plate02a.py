#!/usr/bin/env python3
"""Step 02 figure cohort prep, quantile exemplar selection, and Plate 02A (`fig02a_lm3_organ_and_ect_exemplars.png`)."""

from __future__ import annotations

import logging, re, sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple
import numpy as np, pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_fig_ect_exemplars import (
    _render_lm3_ect_rgb, _render_lm3_silhouette_card, export_taxon_ect_exemplars, filter_canonical_cauline_exemplar_pool,
)
from scripts.vision.step02_fig_parallel_utils import batch_screen_smooth_closed_masks, prepare_plate02a_tile_cards
from scripts.vision.step02_fig_style_assets import (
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
    for mod_name in ("scripts.pipeline.02_segment_and_extract", "scripts.vision.step02_figures", "scripts.vision.step02_fig_style_assets"):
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
    if not is_dis and "lm3_gates_pass" in row and pd.notna(row.get("lm3_gates_pass")) and not _parse_bool_val(row.get("lm3_gates_pass", True), default=True):
        return False
    arch_v = pd.to_numeric(row.get("archetype_score"), errors="coerce")
    if pd.notna(arch_v) and float(arch_v) < (0.15 if is_dis else 0.72):
        return False
    return _resolve_facade_hook("_is_valid_smooth_closed_mask", _is_valid_smooth_closed_mask, _ORIG_IS_VALID_MASK)(row.get("mask_path", ""), out_dir)


_ORIG_IS_EXEMPLAR_ELIGIBLE = _is_exemplar_eligible


def _pick_distinct_quantile_rows(cand_df: pd.DataFrame, quantiles: Sequence[float], window: float = 0.10) -> List[Optional[pd.Series]]:
    """Select distinct authority-, archetype-, and calibration-prioritized leaves near target shape quantiles."""
    if len(cand_df) == 0:
        return [None] * len(quantiles)
    ranked = cand_df.assign(
        _ar=cand_df["ar_clean"].fillna(cand_df["ar_clean"].median() if cand_df["ar_clean"].notna().any() else 1.8),
        _sol=cand_df["solidity_clean"].fillna(0.85),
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
    picked: List[Optional[pd.Series]] = []
    for q in quantiles:
        avail = [p for p in range(n_r) if ranked.index[p] not in used_idx]
        if not avail:
            picked.append(None)
            continue
        win = [p for p in avail if abs(q_pos[p] - q) <= window]
        if win:
            chosen_pos = max(win, key=lambda p: (*meta_scores[p], -abs(q_pos[p] - q)))
        else:
            chosen_pos = min(avail, key=lambda p: (round(abs(q_pos[p] - q), 6), *(-x for x in meta_scores[p])))
        used_idx.add(ranked.index[chosen_pos])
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

    # Enrich taxon, infraspecific rank, ruler scale, and scan paths from curated_vouchers.csv if available
    if vouchers_df is None and (v_cand := discover_fn("curated_vouchers.csv", out_dir, active_cats)) is not None:
        try:
            vouchers_df = pd.read_csv(v_cand, low_memory=False)
        except Exception:
            vouchers_df = None

    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        v_sub = vouchers_df.drop_duplicates(subset=["catalogNumber"]).copy()
        v_sub["cat_clean"] = v_sub["catalogNumber"].astype(str).str.strip()
        # Restrict active species strictly to vouchers present in curated_vouchers.csv when matched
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

    # Discover downstream Step 03 contour outlier flags and Step 04 misidentification flags so exemplars are 100% clean
    outlier_leaf_keys: Set[Tuple[str, int]] = set()
    outlier_cats: Set[str] = set()
    misid_cats: Set[str] = set()

    if (ind_efa_p := discover_fn("leaf_efa_harmonics_individual.csv", out_dir, active_cats)) is not None:
        try:
            ind_df = pd.read_csv(ind_efa_p, low_memory=False)
            if {"catalogNumber", "is_contour_outlier"}.issubset(ind_df.columns):
                for _, r_i in ind_df.iterrows():
                    if _parse_bool_val(r_i.get("is_contour_outlier", False)):
                        c_s = str(r_i["catalogNumber"]).strip()
                        outlier_leaf_keys.add((c_s, int(float(r_i["leaf_id"])))) if ("leaf_id" in ind_df.columns and pd.notna(r_i.get("leaf_id"))) else outlier_cats.add(c_s)
            if "leaf_quality_weight" in ind_df.columns and "leaf_quality_weight" not in df.columns and "catalogNumber" in ind_df.columns:
                lqw_map: Dict[Tuple[str, int], float] = {}
                for _, r_w in ind_df.iterrows():
                    c_w, lid_w = str(r_w.get("catalogNumber", "")).strip(), (int(float(r_w.get("leaf_id", 1))) if pd.notna(r_w.get("leaf_id", 1)) else 1)
                    w_v = pd.to_numeric(r_w.get("leaf_quality_weight", None), errors="coerce")
                    if c_w and pd.notna(w_v):
                        lqw_map[(c_w, lid_w)] = float(w_v)
                        lqw_map.setdefault((c_w, -1), float(w_v))
                if lqw_map:
                    lids_df = pd.to_numeric(df["leaf_id"], errors="coerce").fillna(1).astype(int) if "leaf_id" in df.columns else pd.Series(1, index=df.index)
                    df["leaf_quality_weight"] = [lqw_map.get((c, l), lqw_map.get((c, -1), float("nan"))) for c, l in zip(df["cat_clean"], lids_df)]
        except Exception:
            pass

    if (otu_efa_p := discover_fn("leaf_efa_harmonics.csv", out_dir, active_cats)) is not None:
        try:
            otu_df = pd.read_csv(otu_efa_p, low_memory=False)
            if {"catalogNumber", "is_contour_outlier"}.issubset(otu_df.columns):
                outlier_cats.update(str(r_o["catalogNumber"]).strip() for _, r_o in otu_df.iterrows() if _parse_bool_val(r_o.get("is_contour_outlier", False)))
        except Exception:
            pass

    if (mflags_p := discover_fn("morphometric_flags.csv", out_dir, active_cats)) is not None:
        try:
            mf_df = pd.read_csv(mflags_p, low_memory=False)
            if "catalogNumber" in mf_df.columns:
                misid_cats.update(
                    str(r_m["catalogNumber"]).strip() for _, r_m in mf_df.iterrows()
                    if _parse_bool_val(r_m.get("misidentification_flag", False)) or _parse_bool_val(r_m.get("is_confident_label_noise", False))
                )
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
        if "lm3_gates_pass" in df.columns:
            pre_ok &= pd.Series([_parse_bool_val(v, default=True) if pd.notna(v) else True for v in df["lm3_gates_pass"]], index=df.index, dtype=bool)
        if "archetype_score" in df.columns:
            arch_s = pd.to_numeric(df["archetype_score"], errors="coerce")
            pre_ok &= arch_s.isna() | (arch_s >= 0.72)
        m_series = df["mask_path"] if "mask_path" in df.columns else pd.Series("", index=df.index)
        m_map = batch_screen_smooth_closed_masks(m_series.loc[pre_ok].tolist(), out_dir, is_vm_fn, _ORIG_IS_VALID_MASK, res_a_fn, _ORIG_RESOLVE_ASSET_PATH)
        valid_m = pd.Series([m_map.get("" if p is None else str(p).strip(), False) for p in m_series], index=df.index, dtype=bool)
        if is_vm_fn is _ORIG_IS_VALID_MASK and res_a_fn is _ORIG_RESOLVE_ASSET_PATH:
            df["_valid_closed_mask"] = valid_m
        df["exemplar_ok"] = pre_ok & valid_m
    sp_counts = df["species_clean"].value_counts()
    valid_taxa = [s for s in sp_counts.index if s not in {"Unassigned_Packera", "Unknown", ""} and pd.notna(s)]
    if not valid_taxa:
        valid_taxa = [str(s) for s in sp_counts.index if str(s).strip()]
    active_taxa = sorted(valid_taxa)

    return {
        "df": df, "vouchers_df": vouchers_df, "active_taxa": active_taxa,
        "style_map": get_combinatorial_taxon_style(active_taxa),
        "has_cauline_any": bool((df["zone_clean"] == "cauline").any()),
        "misid_cats": misid_cats, "outlier_cats": outlier_cats, "outlier_leaf_keys": outlier_leaf_keys,
    }


def _filter_high_conf_zone(pool_df: pd.DataFrame) -> pd.DataFrame:
    """Prefer high-confidence zone assignments (>= 0.72) and high archetype_score (>= 0.80) when candidates remain."""
    out = pool_df
    if len(out) >= 2 and "leaf_zone_confidence" in out.columns:
        hi = out[pd.to_numeric(out["leaf_zone_confidence"], errors="coerce").fillna(1.0) >= 0.72]
        if len(hi) >= 2:
            out = hi
    if len(out) >= 2 and "archetype_score" in out.columns:
        ha = out[pd.to_numeric(out["archetype_score"], errors="coerce").fillna(0.85) >= 0.80]
        if len(ha) >= 1:
            out = ha
    return out


def _evict_taped_medoid_if_needed(cand_row: Optional[pd.Series], pool_df: pd.DataFrame, out_dir: Path, load_mask_fn: Any) -> Optional[pd.Series]:
    """Skip exemplars with `> 4%` white paper/mounting-tape bleed when an untaped candidate exists in `pool_df`."""
    if cand_row is None or len(pool_df) <= 1 or load_mask_fn is not _ORIG_LOAD_MASK:
        return cand_row
    from scripts.vision.lm3_compat import measure_lm3_white_peak_and_roughness
    m0, rgb0 = load_mask_fn(cand_row, out_dir)
    if rgb0 is None or m0 is None or measure_lm3_white_peak_and_roughness(m0, rgb0)["white_excl_frac"] <= 0.04:
        return cand_row
    ar_t = float(cand_row.get("ar_clean") or 2.0)
    alts = pool_df.loc[pool_df.index != cand_row.name].assign(_d=(pool_df["ar_clean"].fillna(ar_t) - ar_t).abs()).sort_values("_d").head(8)
    for _, r_a in alts.iterrows():
        ma, rgba = load_mask_fn(r_a, out_dir)
        if ma is not None and (rgba is None or measure_lm3_white_peak_and_roughness(ma, rgba)["white_excl_frac"] <= 0.04):
            return r_a
    return cand_row


def render_plate02a_and_ect_cache(ctx: Dict[str, Any], out_dir: Path, save_fig_fn: Optional[Any] = None) -> Path:
    """Export native LM3/ECT exemplar caches and render Plate 02A (`fig02a_lm3_organ_and_ect_exemplars.png`)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    df, active_taxa, style_map = ctx["df"], ctx["active_taxa"], ctx["style_map"]
    has_cauline_any, misid_cats, outlier_cats = ctx["has_cauline_any"], ctx["misid_cats"], ctx["outlier_cats"]

    export_ect_fn = _resolve_facade_hook("export_taxon_ect_exemplars", export_taxon_ect_exemplars, _ORIG_EXPORT_ECT)
    resolve_fn = _resolve_facade_hook("_resolve_asset_path", _resolve_asset_path, _ORIG_RESOLVE_ASSET_PATH)
    load_mask_fn = _resolve_facade_hook("_load_mask_or_contour_u8", _load_mask_or_contour_u8, _ORIG_LOAD_MASK)
    render_ect_fn = _resolve_facade_hook("_render_lm3_ect_rgb", _render_lm3_ect_rgb, _ORIG_RENDER_ECT)
    render_sil_fn = _resolve_facade_hook("_render_lm3_silhouette_card", _render_lm3_silhouette_card, _ORIG_RENDER_SIL)
    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()

    # 1. Export Native LeafMachine3 Asset Cache (`ect_overlays/` & `lm3_assets/`)
    clean_for_ect = df[df["exemplar_ok"]].copy() if df["exemplar_ok"].any() else df
    try:
        export_ect_fn(extracted_df=clean_for_ect, figures_dir=out_dir, zone="basal", max_taxa=None)
        if has_cauline_any:
            export_ect_fn(extracted_df=clean_for_ect, figures_dir=out_dir, zone="cauline", max_taxa=None)
    except Exception as exc_ect:
        logger.warning(f"Could not export taxon LM3/ECT exemplars: {exc_ect}")

    # 2. Plate 02A: wrapped multi-column 3-organ botanical grid (Radial ECT lives on fig03b)
    col_headers = (
        ["20th %ile (Compact)", "50th %ile (Medoid RGB)", "80th %ile (Dissected)"]
        if not has_cauline_any
        else ["Basal Medoid (RGB)", "Basal Silhouette", "Cauline Medoid (RGB)"]
    )
    hooks_unpatched = (
        resolve_fn is _ORIG_RESOLVE_ASSET_PATH and load_mask_fn is _ORIG_LOAD_MASK
        and render_ect_fn is _ORIG_RENDER_ECT and render_sil_fn is _ORIG_RENDER_SIL
    )

    def _prepare_taxon_tiles(item: Tuple[int, str]) -> Tuple[int, str, int, Optional[str], List[Tuple[str, Optional[np.ndarray], str, str, str, Optional[Tuple[int, float]], bool]]]:
        r_idx, sp_name = item
        sp_all = df[df["species_clean"] == sp_name]
        sp_clean = sp_all[sp_all["exemplar_ok"]]
        warn_msg: Optional[str] = None
        if len(sp_clean) == 0:
            n_missing = sum(1 for _, r_chk in sp_all.iterrows() if resolve_fn(r_chk.get("mask_path", ""), out_dir) is None)
            if n_missing > 0:
                warn_msg = f"fig02a: {n_missing} / {len(sp_all)} {sp_name} extracted leaves have no resolvable mask/contour asset on disk."
        col_hex, _ = style_map[sp_name]

        basal_pool = sp_clean[sp_clean["zone_clean"] == "basal"]
        if len(basal_pool) == 0 and len(sp_all[sp_all["zone_clean"] == "basal"]) > 0:
            sp_basal_only = sp_all[sp_all["zone_clean"] == "basal"]
            empty_mask_flags = pd.Series(
                [not bool(str(pv or "").strip()) for pv in sp_basal_only.get("mask_path", pd.Series("", index=sp_basal_only.index))],
                index=sp_basal_only.index, dtype=bool,
            )
            basal_pool = sp_basal_only[(~sp_basal_only["cat_clean"].isin(misid_cats | outlier_cats)) & empty_mask_flags]
        basal_pool = _filter_high_conf_zone(basal_pool)
        cauline_pool = filter_canonical_cauline_exemplar_pool(sp_clean[sp_clean["zone_clean"] == "cauline"], basal_pool)

        if not has_cauline_any:
            q_rows = _pick_distinct_quantile_rows(basal_pool, [0.24, 0.50, 0.80])
            tile_specs = [("leaf", q_rows[0], False), ("leaf", q_rows[1], True), ("leaf", q_rows[2], False)]
        else:
            b_rows = _pick_distinct_quantile_rows(basal_pool, [0.50, 0.80])
            c_rows = _pick_distinct_quantile_rows(cauline_pool, [0.50])
            b_med = _evict_taped_medoid_if_needed(b_rows[0], basal_pool, out_dir, load_mask_fn)
            c_med = _evict_taped_medoid_if_needed(c_rows[0], cauline_pool, out_dir, load_mask_fn)
            tile_specs = [("leaf", b_med, True), ("leaf", b_rows[1] if b_rows[1] is not None else b_med, False), ("leaf", c_med, True)]

        tile_cache: Dict[Tuple[Any, bool], Tuple[Optional[np.ndarray], Optional[np.ndarray]]] = {}
        prepared: List[Tuple[str, Optional[np.ndarray], str, str, str, Optional[Tuple[int, float]], bool]] = []
        for c_idx, (kind, row_sel, prefer_rgb) in enumerate(tile_specs):
            if row_sel is None:
                prepared.append((kind, None, "Absent in\ncohort", "N/A", "#6b7280", None, False))
                continue
            cat_lbl = str(row_sel.get("cat_clean", row_sel.get("catalogNumber", "")))
            lid_lbl = int(float(row_sel.get("leaf_id", 1))) if pd.notna(row_sel.get("leaf_id", 1)) else 1
            need_rgb = bool(kind != "ect" and prefer_rgb)
            if (row_sel.name, need_rgb) in tile_cache:
                mask_u8, rgb_patch = tile_cache[(row_sel.name, need_rgb)]
            elif not need_rgb and (row_sel.name, True) in tile_cache:
                mask_u8, rgb_patch = tile_cache[(row_sel.name, True)][0], None
            else:
                mask_u8, rgb_patch = load_mask_fn(row_sel, out_dir, want_rgb=need_rgb) if load_mask_fn is _ORIG_LOAD_MASK else load_mask_fn(row_sel, out_dir)
                tile_cache[(row_sel.name, need_rgb)] = (mask_u8, rgb_patch)
            if mask_u8 is None or int(np.count_nonzero(mask_u8)) == 0:
                prepared.append((kind, None, f"{cat_lbl}\n(mask unavailable)", f"{cat_lbl} (L{lid_lbl})", "#374151", None, False))
                continue
            ar_v, sol_v = pd.to_numeric(row_sel.get("ar_clean", np.nan), errors="coerce"), pd.to_numeric(row_sel.get("solidity_clean", np.nan), errors="coerce")
            stat_s = f"L/W={float(ar_v):.2f}, Sol={float(sol_v):.2f}" if (pd.notna(ar_v) and pd.notna(sol_v)) else f"L{lid_lbl}"
            sub_s = f"{cat_lbl}\n({stat_s})"
            px_mm = pd.to_numeric(row_sel.get("pixels_per_mm", np.nan), errors="coerce")
            is_cal = _parse_bool_val(row_sel.get("is_calibrated_mm", False)) and str(row_sel.get("scale_source", "")).strip().lower() not in {"mp_estimated", "predicted_from_megapixels", "uncalibrated", "tick_lattice_unboxed"}
            is_type_row = _parse_bool_val(row_sel.get("is_type_specimen", False)) or (str(row_sel.get("type_status", "")).strip().lower() not in {"", "none", "nan", "na", "not a type"})
            scale_spec: Optional[Tuple[int, float]] = None
            if is_cal and pd.notna(px_mm) and float(px_mm) > 0:
                card_sc = 256.0 / float(max(mask_u8.shape[0], mask_u8.shape[1], 1))
                b_mm = 5 if (10.0 * float(px_mm) * card_sc > 144.0) else 10
                b_px = float(b_mm) * float(px_mm) * card_sc
                if 12.0 <= b_px <= 192.0:
                    scale_spec = (b_mm, b_px / 320.0)
            try:
                leaf_card = render_sil_fn(mask_u8, rgb_patch, accent_hex=col_hex, pixels_per_mm=float(px_mm) if pd.notna(px_mm) else None, is_calibrated=is_cal, card_size=320, prefer_rgb=prefer_rgb, is_type=is_type_row, draw_text_badges=False)
            except TypeError:
                leaf_card = render_sil_fn(mask_u8, rgb_patch, accent_hex=col_hex, pixels_per_mm=float(px_mm) if pd.notna(px_mm) else None, is_calibrated=is_cal, card_size=320, prefer_rgb=prefer_rgb)
            prepared.append((kind, leaf_card, "", sub_s, "#1f2937", scale_spec, is_type_row))
        return r_idx, sp_name, len(sp_all), warn_msg, prepared

    all_tiles = prepare_plate02a_tile_cards(list(enumerate(active_taxa)), _prepare_taxon_tiles, hooks_unpatched=hooks_unpatched)
    for _, _, _, warn_msg, _ in all_tiles:
        if warn_msg:
            logger.warning(warn_msg)
    qual_tiles = [t for t in all_tiles if any(p[1] is not None for p in t[4])]
    zero_tiles = [t for t in all_tiles if not any(p[1] is not None for p in t[4])]
    plot_tiles = qual_tiles if qual_tiles else all_tiles

    n_plot = max(1, len(plot_tiles))
    n_macro_cols = 3 if n_plot > 18 else (2 if n_plot >= 9 else 1)
    n_grid_rows = int(np.ceil(n_plot / float(n_macro_cols)))
    fig_w = 14.2 if n_macro_cols >= 2 else 10.6
    fig_h = max(4.2, min(16.8, 1.82 * n_grid_rows + (1.35 if zero_tiles and qual_tiles else 1.0)))
    fig_a = plt.figure(figsize=(fig_w, fig_h), dpi=300, layout="constrained")
    outer_gs = GridSpec(n_grid_rows, n_macro_cols, figure=fig_a, wspace=0.14, hspace=0.18)

    for idx_p, (_orig_i, sp_name, n_all, _wmsg, prepared) in enumerate(plot_tiles):
        g_row, g_col = idx_p // n_macro_cols, idx_p % n_macro_cols
        sub_gs = outer_gs[g_row, g_col].subgridspec(1, 3, wspace=0.05)
        for c_idx, (_kind, card_rgb, empty_msg, sub_s, title_col, scale_spec, is_t) in enumerate(prepared):
            ax = fig_a.add_subplot(sub_gs[0, c_idx])
            ax.set_xticks([]); ax.set_yticks([])
            for sp_edge in ax.spines.values():
                sp_edge.set_edgecolor("#cbd5e1"); sp_edge.set_linewidth(0.8)
            if c_idx == 0:
                wrapped_sp = re.sub(r"\s+(subsp\.|var\.|f\.)\s+", r"\n\1 ", format_icn_taxon_mathtext(sp_name, abbreviate_genus=True))
                ax.set_ylabel(f"{wrapped_sp}\n(n={n_all:,})", fontsize=9.0 if n_macro_cols >= 2 else 9.6, color="#0f172a", rotation=0, ha="right", va="center", labelpad=8)
            if card_rgb is not None:
                ax.imshow(card_rgb)
                if scale_spec is not None:
                    b_mm, frac_w = scale_spec
                    x1_f, x0_f, y_f = 0.94, max(0.08, 0.94 - frac_w), 0.08
                    ax.plot([x0_f, x1_f], [y_f, y_f], transform=ax.transAxes, color="white", lw=3.4, solid_capstyle="butt", zorder=5)
                    ax.plot([x0_f, x1_f], [y_f, y_f], transform=ax.transAxes, color="#111827", lw=1.6, solid_capstyle="butt", zorder=6)
                    ax.text(0.5 * (x0_f + x1_f), y_f + 0.035, f"{b_mm} mm", transform=ax.transAxes, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#111827", bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.86), zorder=7)
                if is_t:
                    ax.text(0.05, 0.94, "TYPE", transform=ax.transAxes, ha="left", va="top", fontsize=7.6, fontweight="bold", color="white", bbox=dict(boxstyle="round,pad=0.16", fc="#332288", ec="white", lw=0.6), zorder=7)
            else:
                ax.set_facecolor("#f8fafc")
                ax.text(0.5, 0.5, empty_msg, ha="center", va="center", fontsize=8.4, color="#64748b", transform=ax.transAxes)
            hdr_line = f"{col_headers[c_idx]}\n{sub_s}" if g_row == 0 else sub_s
            ax.set_title(hdr_line, fontsize=8.0 if n_macro_cols >= 2 else 8.6, fontweight=("bold" if g_row == 0 else "normal"), color=title_col, pad=2.5)

    if zero_tiles and qual_tiles:
        om_txt = ", ".join(f"{format_icn_taxon_mathtext(t[1], abbreviate_genus=True)} (n={t[2]})" for t in zero_tiles)
        fig_a.suptitle(f"Step 02: Native LeafMachine3 Basal & Cauline Organ Exemplars ({len(plot_tiles)} Taxa)\n[Zero clean organ cutouts in cohort: {om_txt}]", fontsize=12.4, fontweight="bold")
    else:
        fig_a.suptitle("Step 02: Native LeafMachine3 Basal & Cauline Organ Exemplars", fontsize=13.0, fontweight="bold")
    fig02a_png = saver(fig_a, out_dir / "fig02a_lm3_organ_and_ect_exemplars", dpi=300)
    plt.close(fig_a)
    return fig02a_png[1] if isinstance(fig02a_png, tuple) else Path(fig02a_png)


__all__ = [
    "_LEGACY_STEP02_STEMS", "_cleanup_legacy_step02_artifacts", "_resolve_atomic_fig_saver",
    "_is_exemplar_eligible", "_pick_distinct_quantile_rows",
    "prepare_step02_figure_context", "render_plate02a_and_ect_cache",
]
