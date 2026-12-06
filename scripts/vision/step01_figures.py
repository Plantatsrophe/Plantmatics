#!/usr/bin/env python3
"""
Step 01 publication-grade cohort biogeography, determiner authority, EPA Level III
ecoregion, and temporal/optical QC audit figure (`fig01_cohort_biogeography_and_authority.png`).
"""

from __future__ import annotations

import os
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.figures.pub_basemap_py import draw_na_basemap_py, project_albers_5070_km as _project_epsg5070_km
from scripts.vision.step02_fig_style_assets import (
    _atomic_save_matplotlib_fig,
    _parse_bool_val,
    _standardize_packera_species_py,
    format_icn_taxon_mathtext,
    get_combinatorial_taxon_style,
)

DEFAULT_FIG01_PNG = "outputs/figures/fig01_cohort_biogeography_and_authority.png"


def _load_vouchers_input(vouchers_input: Union[pd.DataFrame, str, Path]) -> Optional[pd.DataFrame]:
    """Load Step 01 vouchers from a DataFrame, CSV file, or SQLite database."""
    if isinstance(vouchers_input, pd.DataFrame):
        return vouchers_input.copy()
    p = Path(vouchers_input)
    if not p.exists() or p.stat().st_size == 0:
        return None
    if p.suffix.lower() in {".sqlite", ".db", ".sqlite3"}:
        conn = sqlite3.connect(str(p))
        try:
            return pd.read_sql_query("SELECT * FROM vouchers;", conn)
        except Exception:
            return None
        finally:
            conn.close()
    return pd.read_csv(p, low_memory=False)


def _resolve_fig01_output_path(vouchers_input: Union[pd.DataFrame, str, Path], output_png: Union[str, Path]) -> Path:
    """Auto-resolve run-scoped fig01 path when vouchers live under <run_dir>/data/tables/."""
    if str(output_png) == DEFAULT_FIG01_PNG and not isinstance(vouchers_input, pd.DataFrame):
        vp = Path(vouchers_input)
        if len(vp.parents) >= 3 and vp.parent.name == "tables" and vp.parents[1].name == "data":
            return vp.parents[2] / "outputs" / "figures" / Path(DEFAULT_FIG01_PNG).name
    return Path(output_png)


def _prepare_cohort_flags(df: pd.DataFrame) -> pd.DataFrame:
    """Attach standardized species, centroid quarantine, type, and 6-tier authority columns."""
    sp_col = next((c for c in ("species_standardized", "scientificName", "species_raw", "taxon") if c in df.columns), None)
    inf_col = "infraspecific_taxon" if "infraspecific_taxon" in df.columns else None
    if sp_col is not None:
        base_sp = df[sp_col].apply(_standardize_packera_species_py)
        use_inf = inf_col is not None and int(base_sp.nunique()) <= 2
        df["_species"] = [_standardize_packera_species_py(s, inf) for s, inf in zip(df[sp_col], df[inf_col])] if use_inf else base_sp
    else:
        df["_species"] = "Unassigned_Packera"
    c_mask = df["is_centroid_or_inst_coord"].apply(_parse_bool_val) if "is_centroid_or_inst_coord" in df.columns else pd.Series(False, index=df.index, dtype=bool)
    if "coord_quarantine_reason" in df.columns:
        c_mask |= ~df["coord_quarantine_reason"].fillna("").astype(str).str.strip().str.lower().isin({"", "none", "nan", "na", "false", "0", "clean", "ok", "pass"})
    if "georef_qc_status" in df.columns:
        c_mask |= df["georef_qc_status"].fillna("").astype(str).str.strip().str.lower().str.contains("centroid|inst|uncertain_coord|quarantine", regex=True)
    df["_is_centroid"] = c_mask

    t_mask = df["is_type_specimen"].apply(_parse_bool_val) if "is_type_specimen" in df.columns else pd.Series(False, index=df.index, dtype=bool)
    if "type_status" in df.columns:
        t_mask |= ~df["type_status"].fillna("").astype(str).str.strip().str.lower().isin({"", "none", "nan", "na", "not a type", "non-type", "standard", "false", "0"})
    df["_is_type"] = t_mask

    def _tier_of(row: pd.Series, is_t: bool) -> str:
        t_raw = str(row.get("determiner_tier", "")).strip()
        t_low = t_raw.lower()
        if is_t:
            return "Tier_0_Type_Anchor"
        if _parse_bool_val(row.get("is_open_or_hybrid_concept", False)) or "passive_open" in t_low:
            return "Passive_Open_or_Hybrid_Concept"
        if "tier_1b" in t_low or "author_hypothesis" in t_low:
            return "Tier_1b_Author_Hypothesis"
        if "tier_1" in t_low or "gold" in t_low:
            return "Tier_1_Gold"
        if "tier_2" in t_low or "silver" in t_low:
            return "Tier_2_Silver"
        if "tier_4" in t_low or "unverified" in t_low:
            return "Tier_4_Unverified"
        return "Tier_3_Bronze"

    df["_auth_tier"] = [_tier_of(row, bool(is_t)) for (_, row), is_t in zip(df.iterrows(), t_mask)]
    return df


def _draw_panel_a_map(ax: Any, df: pd.DataFrame, active_taxa: List[str], style_map: Dict[str, Tuple[str, str]]) -> None:
    """Panel A: EPSG:5070 US + Canada + Great Lakes map with Eastern NA framing and locator inset."""
    from matplotlib.lines import Line2D

    ax.set_facecolor("#EEF4F8")
    lat_col = next((c for c in ("decimalLatitude", "latitude", "lat") if c in df.columns), None)
    lon_col = next((c for c in ("decimalLongitude", "longitude", "lon") if c in df.columns), None)
    n_quar = 0
    plot_df = df.iloc[0:0].copy()
    if lat_col is not None and lon_col is not None:
        lat, lon = pd.to_numeric(df[lat_col], errors="coerce"), pd.to_numeric(df[lon_col], errors="coerce")
        valid = lat.notna() & lon.notna() & np.isfinite(lat) & np.isfinite(lon) & (lat.abs() <= 85.0) & (lon.abs() <= 180.0)
        sub = df.loc[valid].assign(_lat=lat.loc[valid].to_numpy(dtype=float), _lon=lon.loc[valid].to_numpy(dtype=float))
        n_quar = int(((~sub["_is_type"]) & sub["_is_centroid"]).sum())
        plot_df = sub[~((~sub["_is_type"]) & sub["_is_centroid"])].copy()
    if len(plot_df) == 0:
        msg = "No geographic coordinates\nin cohort" if (lat_col is None or lon_col is None) else f"No clean georeferenced records\n({n_quar} centroid/inst. quarantined)"
        ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("A. Cohort Biogeography (EPSG:5070)", fontsize=11.6, fontweight="bold", loc="left")
        return

    geo_scope = os.environ.get("PLANTMATICS_GEOGRAPHIC_SCOPE") or os.environ.get("GEOGRAPHIC_SCOPE") or "auto"
    draw_na_basemap_py(ax, plot_df["_lon"].tolist(), plot_df["_lat"].tolist(), geographic_scope=geo_scope, add_locator_inset=True)
    px, py = _project_epsg5070_km(plot_df["_lon"], plot_df["_lat"])
    plot_df["_x"], plot_df["_y"] = px, py

    non_t = plot_df[~plot_df["_is_type"]]
    if len(non_t) > 400:
        hb = ax.hexbin(non_t["_x"], non_t["_y"], gridsize=34, cmap="Blues", mincnt=1, alpha=0.62, linewidths=0.18, edgecolors="#94A3B8", zorder=3)
        cb = ax.figure.colorbar(hb, ax=ax, fraction=0.038, pad=0.02, shrink=0.76)
        cb.set_label("Vouchers / Hex", fontsize=9.6, fontweight="bold")
        cb.ax.tick_params(labelsize=9.0)
    for tx in active_taxa:
        tr = non_t[non_t["_species"] == tx]
        if len(tr) == 0:
            continue
        col, mk = style_map[tx]
        if len(non_t) <= 400 or len(tr) <= 40:
            ax.scatter(tr["_x"], tr["_y"], s=34, marker=mk, facecolors="none", edgecolors=col, linewidths=1.0, alpha=0.82, zorder=4)
        if len(non_t) > 400:
            cx, cy = float(tr["_x"].median()), float(tr["_y"].median())
            ax.scatter([cx], [cy], s=90, marker="o", facecolors="white", edgecolors="none", alpha=0.92, zorder=5)
            ax.scatter([cx], [cy], s=60, marker=mk, facecolors="none", edgecolors=col, linewidths=1.5, zorder=5.2)

    flags = {"conf": False, "syn": False, "unc": False}
    for _, tr in plot_df[plot_df["_is_type"]].iterrows():
        s_blob = " ".join(str(tr.get(c, "")) for c in ("type_control_status", "concept_synonymy_status", "taxonomic_treatment_subtype", "determiner_tier")).lower()
        if bool(tr["_is_centroid"]) or "passive_type_uncertain_coord" in s_blob:
            flags["unc"] = True
            ax.scatter([tr["_x"]], [tr["_y"]], s=88, marker="o", facecolors="none", edgecolors="#64748B", linewidths=1.4, zorder=6)
            ax.scatter([tr["_x"]], [tr["_y"]], s=40, marker="D", facecolors="none", edgecolors="#64748B", linewidths=1.1, zorder=6.5)
        elif "synonymy" in s_blob or "heterotypic" in s_blob:
            flags["syn"] = True
            ax.scatter([tr["_x"]], [tr["_y"]], s=88, marker="^", facecolors="none", edgecolors="#882255", linewidths=1.6, zorder=6.5)
        else:
            flags["conf"] = True
            ax.scatter([tr["_x"]], [tr["_y"]], s=96, marker="D", facecolors="none", edgecolors="#332288", linewidths=1.6, zorder=6)
            ax.scatter([tr["_x"]], [tr["_y"]], s=34, marker="D", facecolors="none", edgecolors="#111827", linewidths=1.1, zorder=6.5)

    leg_specs = [("conf", "D", "#332288", "Confirmed Type Control"), ("syn", "^", "#882255", "Type Synonymy Candidate"), ("unc", "o", "#64748B", "Type (Uncertain Coord)")]
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor="none", markeredgecolor="#0072B2", markeredgewidth=1.3, markersize=6.6, label="Species Medoid / Rare Rec.")] + [
        Line2D([0], [0], marker=m, color="none", markerfacecolor="none", markeredgecolor=c, markeredgewidth=1.5, markersize=6.8, label=lb) for k, m, c, lb in leg_specs if flags[k]
    ]
    ax.legend(handles=handles, loc="lower left", fontsize=8.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CBD5E1")
    ax.set_title(f"A. Cohort Biogeography (EPSG:5070)\n(n = {len(plot_df):,} mapped | {n_quar:,} non-type centroids quarantined)", fontsize=11.4, fontweight="bold", loc="left")


def _draw_panel_b_authority(ax: Any, df: pd.DataFrame) -> None:
    """Panel B: Taxon-stratified stacked horizontal bars of authority and concept tiers."""
    sp_counts = df["_species"].value_counts()
    top_taxa = list(sp_counts.head(18).index)
    tiers = [
        ("Tier_0_Type_Anchor", "Type Anchor", "#332288"),
        ("Tier_1_Gold", "Tier 1 Gold", "#E69F00"),
        ("Tier_1b_Author_Hypothesis", "Tier 1b Author Hyp.", "#D55E00"),
        ("Tier_2_Silver", "Tier 2 Silver", "#56B4E9"),
        ("Tier_3_Bronze", "Tier 3 Bronze", "#94A3B8"),
        ("Tier_4_Unverified", "Tier 4 Unverified", "#CBD5E1"),
        ("Passive_Open_or_Hybrid_Concept", "Passive Open/Hybrid", "#CC79A7"),
    ]
    y_pos, left_acc = np.arange(len(top_taxa)), np.zeros(len(top_taxa), dtype=float)
    for t_key, t_lbl, t_col in tiers:
        vals = np.array([int(((df["_species"] == tx) & (df["_auth_tier"] == t_key)).sum()) for tx in top_taxa], dtype=float)
        if vals.sum() > 0:
            ax.barh(y_pos, vals, left=left_acc, height=0.66, color=t_col, alpha=0.92, label=t_lbl)
            left_acc += vals
    ax.set_yticks(y_pos)
    ax.set_xlabel("Curated Voucher Count (n)", fontsize=10.6, fontweight="bold")
    ax.set_yticklabels([f"{format_icn_taxon_mathtext(tx, abbreviate_genus=(len(top_taxa) > 5))} (n={int(sp_counts[tx]):,})" for tx in top_taxa], fontsize=9.6)
    ax.tick_params(axis="x", labelsize=9.5)
    ax.invert_yaxis()
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, fontsize=8.8, frameon=False)
    ax.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)
    ax.set_title(f"B. Taxon Authority & Concept Tiers (N = {len(df):,})", fontsize=11.4, fontweight="bold", loc="left", pad=36)


def _draw_panel_c_ecoregions(ax: Any, df: pd.DataFrame) -> None:
    """Panel C: Top 12 US EPA Level III Ecoregion (regional_group) voucher counts."""
    col = "regional_group" if "regional_group" in df.columns else ("stateProvince" if "stateProvince" in df.columns else None)
    vals = df[col].astype(str).str.strip() if col is not None else pd.Series(dtype=str)
    vals = vals[~vals.str.lower().isin({"", "nan", "none", "na", "unknown"})]
    if col is None or len(vals) == 0:
        ax.text(0.5, 0.5, "No populated EPA Level III\necoregions in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("C. Top US EPA Level III Ecoregions", fontsize=11.4, fontweight="bold", loc="left")
        return
    top_eco = vals.value_counts().head(12)
    y_pos, max_v = np.arange(len(top_eco)), max(1.0, float(top_eco.max()))
    ax.barh(y_pos, top_eco.to_numpy(dtype=float), height=0.64, color="#44AA99", alpha=0.88)
    for idx_e, cnt in enumerate(top_eco.to_numpy()):
        ax.text(float(cnt) + 0.015 * max_v, idx_e, f"{int(cnt):,}", va="center", ha="left", fontsize=9.2, color="#1F2937")
    ax.set_yticks(y_pos)
    ax.set_xlim(0, max_v * 1.16)
    ax.set_xlabel("Voucher Count (n)", fontsize=10.6, fontweight="bold")
    ax.set_yticklabels([str(lb).replace("_", " ")[:34] + ("..." if len(str(lb)) > 34 else "") for lb in top_eco.index], fontsize=9.5)
    ax.tick_params(axis="x", labelsize=9.5)
    ax.invert_yaxis()
    ax.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)
    ax.set_title(f"C. Top {len(top_eco)} {'EPA Level III Ecoregions' if col == 'regional_group' else 'States / Provinces'}", fontsize=11.4, fontweight="bold", loc="left")


def _draw_panel_d_temporal_qc(ax: Any, df: pd.DataFrame) -> None:
    """Panel D: Collection-year and/or P90 Laplacian sharpness optical QC distribution."""
    yr_s = pd.to_numeric(df["year"], errors="coerce") if "year" in df.columns else pd.Series(np.nan, index=df.index)
    if yr_s.isna().all() and "eventDate" in df.columns:
        yr_s = pd.to_numeric(df["eventDate"].astype(str).str.extract(r"(\d{4})", expand=False), errors="coerce")
    yr_s = yr_s.where((yr_s >= 1750) & (yr_s <= 2035))
    sh_col = next((c for c in ("sharpness_score", "laplacian_sharpness", "p90_sharpness") if c in df.columns), None)
    sh_s = pd.to_numeric(df[sh_col], errors="coerce") if sh_col is not None else pd.Series(np.nan, index=df.index)
    both = yr_s.notna() & sh_s.notna() & np.isfinite(yr_s) & np.isfinite(sh_s)

    if int(both.sum()) >= 3:
        t_pal = {"Tier_0_Type_Anchor": "#332288", "Tier_1_Gold": "#E69F00", "Tier_1b_Author_Hypothesis": "#D55E00", "Tier_2_Silver": "#56B4E9", "Tier_3_Bronze": "#64748B", "Tier_4_Unverified": "#94A3B8", "Passive_Open_or_Hybrid_Concept": "#CC79A7"}
        if int(both.sum()) > 400:
            yr_v, sh_v = yr_s[both].to_numpy(dtype=float), sh_s[both].to_numpy(dtype=float)
            y_hi = max(float(np.nanpercentile(sh_v, 99.0)), float(np.nanmedian(sh_v)) * 1.5, 10.0)
            ax.hexbin(yr_v[sh_v <= y_hi], sh_v[sh_v <= y_hi], gridsize=30, cmap="Greys", mincnt=1, alpha=0.80, zorder=2)
            tm = both & (df["_auth_tier"] == "Tier_0_Type_Anchor")
            if tm.any():
                ax.scatter(yr_s[tm], np.minimum(sh_s[tm], y_hi), s=52, marker="D", facecolors="none", edgecolors="#332288", linewidths=1.35, zorder=5)
            ax.set_ylim(bottom=0.0, top=y_hi * 1.06)
        else:
            for tk, col in t_pal.items():
                m = both & (df["_auth_tier"] == tk)
                if m.any():
                    ax.scatter(yr_s[m], sh_s[m], s=34, marker="o", facecolors="none", edgecolors=col, linewidths=1.05, alpha=0.82)
        ax.axvline(float(yr_s[both].median()), color="#475569", ls="--", lw=0.9)
        ax.axhline(float(sh_s[both].median()), color="#475569", ls=":", lw=0.9)
        ax.set_xlabel("Collection Year", fontsize=10.6, fontweight="bold")
        ax.set_ylabel("P90 Laplacian Sharpness", fontsize=10.6, fontweight="bold")
        ax.set_title(f"D. Temporal & Optical Sharpness QC (med yr = {int(round(float(yr_s[both].median())))}, P90 = {float(sh_s[both].median()):.1f})", fontsize=11.0, fontweight="bold", loc="left")
    elif int(sh_s.notna().sum()) >= 2:
        vals = sh_s.dropna().to_numpy(dtype=float)
        bp = ax.boxplot([vals], orientation="horizontal", widths=0.45, patch_artist=True, showfliers=False, medianprops=dict(color="#111827", lw=1.5))
        for b in bp["boxes"]:
            b.set(facecolor="none", edgecolor="#475569")
        ax.scatter(vals, np.ones(len(vals)) + np.random.default_rng(42).uniform(-0.15, 0.15, len(vals)), s=32, marker="o", facecolors="none", edgecolors="#0072B2", linewidths=1.0, alpha=0.82)
        ax.set_yticks([1])
        ax.set_yticklabels([f"Cohort\n(n={len(vals):,})"], fontsize=9.8)
        ax.set_xlabel("P90 Laplacian Sharpness", fontsize=10.6, fontweight="bold")
        ax.set_title(f"D. Optical Sharpness QC Distribution (med = {float(np.median(vals)):.1f})", fontsize=11.2, fontweight="bold", loc="left")
    elif int(yr_s.notna().sum()) >= 2:
        vals = yr_s.dropna().to_numpy(dtype=float)
        ax.hist(vals, bins=min(24, max(6, int(np.sqrt(len(vals))))), color="#0072B2", alpha=0.80, edgecolor="white")
        ax.axvline(float(np.median(vals)), color="#D55E00", ls="--", lw=1.4, label=f"Median ({int(round(float(np.median(vals))))})")
        ax.legend(loc="upper left", fontsize=9.2, frameon=True, facecolor="white")
        ax.set_xlabel("Collection Year", fontsize=10.6, fontweight="bold")
        ax.set_ylabel("Voucher Count (n)", fontsize=10.6, fontweight="bold")
        ax.set_title(f"D. Historical Collection Year Distribution (n = {len(vals):,})", fontsize=11.2, fontweight="bold", loc="left")
    else:
        ax.text(0.5, 0.5, "No collection-year or P90 sharpness\nrecords available in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set(xticks=[], yticks=[])
        ax.set_title("D. Collection Year & Optical Sharpness QC", fontsize=11.2, fontweight="bold", loc="left")
        return
    ax.tick_params(labelsize=9.5)
    ax.grid(True, linestyle=":", lw=0.5, alpha=0.55)


def generate_step01_cohort_audit_figure(
    vouchers_input: Union[pd.DataFrame, str, Path], output_png: Union[str, Path] = DEFAULT_FIG01_PNG, dpi: int = 300,
) -> Optional[Path]:
    """Render 300-DPI 2x2 Step 01 cohort biogeography, authority, ecoregion, and optical QC figure."""
    if os.environ.get("PLANTMATICS_SKIP_FIGURES") == "1" or os.environ.get("PACKERA_SKIP_FIGURES") == "1":
        return None
    df = _load_vouchers_input(vouchers_input)
    if df is None or len(df) == 0:
        return None
    import matplotlib
    if "matplotlib.pyplot" not in sys.modules:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    df = _prepare_cohort_flags(df)
    active_taxa = sorted(t for t in df["_species"].unique() if str(t).strip())
    fig = plt.figure(figsize=(14.0, 10.4), dpi=int(dpi), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    _draw_panel_a_map(fig.add_subplot(gs[0, 0]), df, active_taxa, get_combinatorial_taxon_style(active_taxa))
    _draw_panel_b_authority(fig.add_subplot(gs[0, 1]), df)
    _draw_panel_c_ecoregions(fig.add_subplot(gs[1, 0]), df)
    _draw_panel_d_temporal_qc(fig.add_subplot(gs[1, 1]), df)
    fig.suptitle(f"Step 01: Curated Herbarium Cohort Biogeography, Determiner Authority & QC Audit (N = {len(df):,} vouchers, {len(active_taxa)} taxa)", fontsize=13.0, fontweight="bold")
    saved = _atomic_save_matplotlib_fig(fig, _resolve_fig01_output_path(vouchers_input, output_png), dpi=int(dpi))
    plt.close(fig)
    return saved


__all__ = ["DEFAULT_FIG01_PNG", "generate_step01_cohort_audit_figure", "_project_epsg5070_km"]

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Render Step 01 300-DPI PNG cohort biogeography and authority plate.")
    ap.add_argument("--vouchers", "--input-csv", dest="vouchers", required=True)
    ap.add_argument("--output-plot", default=DEFAULT_FIG01_PNG)
    ap.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None)
    ns = ap.parse_args()
    generate_step01_cohort_audit_figure(ns.vouchers, ns.output_plot)

