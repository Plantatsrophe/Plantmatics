#!/usr/bin/env python3
"""
Publication-grade cohort biogeography, determiner authority, EPA Level III
ecoregion, and temporal/optical QC audit figure (`fig01_cohort_biogeography_and_authority.png`).
"""

from __future__ import annotations

import os
import sqlite3
import sys
from pathlib import Path
from typing import Any, List, Optional, Tuple, Union

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.figures.pub_basemap_py import draw_na_basemap_py, project_albers_5070_km as _project_epsg5070_km
from scripts.figures.taxon_palette_py import get_fixed_taxon_style_py
from scripts.vision.step02_fig_plate02b_panels import (
    set_panel_header as _shared_panel_header,
    style_open_ax as _shared_style_open_ax,
)
from scripts.vision.step02_fig_style_assets import (
    _atomic_save_matplotlib_fig,
    _parse_bool_val,
    _standardize_packera_species_py,
    format_icn_taxon_mathtext,
)

DEFAULT_FIG01_PNG = "outputs/figures/fig01_cohort_biogeography_and_authority.png"

_AUTH_TIERS: Tuple[Tuple[str, str, str, str], ...] = (
    ("Tier_0_Type_Anchor", "Type Anchor", "#332288", "#332288"),
    ("Tier_1_Gold", "Tier 1 Gold", "#E69F00", "#E69F00"),
    ("Tier_1b_Author_Hypothesis", "Tier 1b Author Hyp.", "#D55E00", "#D55E00"),
    ("Tier_2_Silver", "Tier 2 Silver", "#56B4E9", "#56B4E9"),
    ("Tier_3_Bronze", "Tier 3 Bronze", "#64748B", "#64748B"),
    ("Tier_4_Unverified", "Tier 4 Unverified", "#CBD5E1", "#94A3B8"),
    ("Passive_Open_or_Hybrid_Concept", "Passive Open/Hybrid", "#CC79A7", "#CC79A7"),
)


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
    """Attach standardized species, centroid quarantine, type, and 7-tier authority columns."""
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

    t_low = df["determiner_tier"].fillna("").astype(str).str.strip().str.lower() if "determiner_tier" in df.columns else pd.Series("", index=df.index)
    open_m = (df["is_open_or_hybrid_concept"].apply(_parse_bool_val) if "is_open_or_hybrid_concept" in df.columns else pd.Series(False, index=df.index, dtype=bool)) | t_low.str.contains("passive_open", regex=False)
    df["_auth_tier"] = np.select(
        [t_mask.to_numpy(bool), open_m.to_numpy(bool), t_low.str.contains("tier_1b|author_hypothesis", regex=True).to_numpy(bool),
         t_low.str.contains("tier_1|gold", regex=True).to_numpy(bool), t_low.str.contains("tier_2|silver", regex=True).to_numpy(bool),
         t_low.str.contains("tier_4|unverified", regex=True).to_numpy(bool)],
        ["Tier_0_Type_Anchor", "Passive_Open_or_Hybrid_Concept", "Tier_1b_Author_Hypothesis", "Tier_1_Gold", "Tier_2_Silver", "Tier_4_Unverified"],
        default="Tier_3_Bronze",
    )
    return df


def _style_cartesian_ax(ax: Any, grid_axis: str = "x") -> None:
    _shared_style_open_ax(ax, grid_axis=grid_axis, labelsize=9.2)


def _set_panel_header(ax: Any, title: str, subtitle: str = "") -> None:
    _shared_panel_header(ax, title, subtitle, title_size=11.4, subtitle_size=8.8, pad_sub=17.0, pad_plain=8.0, sub_y=1.014)


def _plot_stacked_barh_tiers(ax: Any, y_pos: np.ndarray, ctab: pd.DataFrame, height: float = 0.66, normalize: Optional[np.ndarray] = None) -> None:
    """Plot horizontal bars stacked across canonical Authority Tiers."""
    left_acc = np.zeros(len(y_pos), dtype=float)
    for t_key, _, t_col, _ in _AUTH_TIERS:
        if t_key in ctab.columns:
            vals = ctab[t_key].to_numpy(dtype=float)
            if normalize is not None:
                vals = 100.0 * vals / normalize
            if vals.sum() > 0:
                ax.barh(y_pos, vals, left=left_acc, height=height, color=t_col, edgecolor="white", linewidth=0.35, alpha=0.95)
                left_acc += vals


def _draw_shared_tier_legend(ax: Any, df: pd.DataFrame) -> None:
    """Draw one horizontal Authority Tier legend strip shared across Panels A-D."""
    from matplotlib.patches import Patch

    ax.axis("off")
    present = set(df["_auth_tier"].unique())
    handles = [Patch(facecolor=c, edgecolor="#94A3B8" if k == "Tier_4_Unverified" else "none", linewidth=0.75, label=lb) for k, lb, c, _ in _AUTH_TIERS if k in present]
    if not handles:
        return
    leg = ax.legend(
        handles=handles, loc="center", ncol=len(handles), fontsize=8.9, frameon=True,
        facecolor="#F8FAFC", edgecolor="#E2E8F0", framealpha=1.0, handlelength=1.25,
        handleheight=0.95, columnspacing=1.25, handletextpad=0.50,
        title="Authority & Concept Tier", title_fontsize=8.8,
    )
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_color("#334155")


def _draw_panel_a_map(ax: Any, df: pd.DataFrame) -> None:
    """Panel A: EPSG:5070 log-hexbin (high-N) or Authority-Tier scatter (low-N) plus Type Controls."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, LogNorm
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter

    ax.set_facecolor("#EBF2F7")
    lat_col = next((c for c in ("decimalLatitude", "latitude", "lat") if c in df.columns), None)
    lon_col = next((c for c in ("decimalLongitude", "longitude", "lon") if c in df.columns), None)
    n_quar, plot_df = 0, df.iloc[0:0].copy()
    if lat_col is not None and lon_col is not None:
        lat, lon = pd.to_numeric(df[lat_col], errors="coerce"), pd.to_numeric(df[lon_col], errors="coerce")
        valid = lat.notna() & lon.notna() & np.isfinite(lat) & np.isfinite(lon) & (lat.abs() <= 85.0) & (lon.abs() <= 180.0)
        sub = df.loc[valid].assign(_lat=lat.loc[valid].to_numpy(float), _lon=lon.loc[valid].to_numpy(float))
        n_quar = int(((~sub["_is_type"]) & sub["_is_centroid"]).sum())
        plot_df = sub[~((~sub["_is_type"]) & sub["_is_centroid"])].copy()
    if len(plot_df) == 0:
        msg = "No geographic coordinates\nin cohort" if (lat_col is None or lon_col is None) else f"No clean georeferenced records\n({n_quar} centroid/inst. quarantined)"
        ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes, fontsize=10.0, color="#64748B")
        _set_panel_header(ax, "A. Cohort Biogeography (EPSG:5070)")
        return

    geo_scope = os.environ.get("PLANTMATICS_GEOGRAPHIC_SCOPE") or os.environ.get("GEOGRAPHIC_SCOPE") or "auto"
    xlim_km, ylim_km = draw_na_basemap_py(ax, plot_df["_lon"].tolist(), plot_df["_lat"].tolist(), geographic_scope=geo_scope, add_locator_inset=True)
    ax.set_anchor("W")
    plot_df["_x"], plot_df["_y"] = _project_epsg5070_km(plot_df["_lon"], plot_df["_lat"])

    non_t = plot_df[~plot_df["_is_type"]]
    if len(non_t) > 400:
        trim_cmap = ListedColormap(plt.get_cmap("YlGnBu")(np.linspace(0.14, 0.96, 256)))
        hb = ax.hexbin(non_t["_x"], non_t["_y"], gridsize=34, extent=(xlim_km[0], xlim_km[1], ylim_km[0], ylim_km[1]), cmap=trim_cmap, mincnt=1, alpha=0.88, linewidths=0.22, edgecolors="white", zorder=3)
        arr = hb.get_array()
        vmax = max(2.0, float(np.nanmax(arr))) if arr is not None and len(arr) > 0 else 10.0
        hb.set_norm(LogNorm(vmin=1.0, vmax=vmax))
        cb = ax.figure.colorbar(hb, ax=ax, fraction=0.042, pad=0.02, shrink=0.82)
        ticks = [t for t in (1, 2, 5, 10, 25, 50, 100, 200, 500, 1000) if t <= vmax * 1.01]
        cb.set_ticks(ticks if len(ticks) >= 2 else [1, int(round(vmax))])
        cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v)):,}"))
        cb.ax.minorticks_off()
        cb.set_label("Vouchers / Hex (log)", fontsize=9.2, fontweight="bold", color="#1E293B")
        cb.ax.tick_params(labelsize=8.6, colors="#334155")
        cb.outline.set_edgecolor("#94A3B8")
        cb.outline.set_linewidth(0.7)
    else:
        for t_key, _, _, sc_col in reversed(_AUTH_TIERS):
            sub_t = non_t[non_t["_auth_tier"] == t_key]
            if len(sub_t) > 0:
                ax.scatter(sub_t["_x"], sub_t["_y"], s=32, marker="o", facecolors="none", edgecolors=sc_col, linewidths=1.1, alpha=0.86, zorder=4)

    type_df = plot_df[plot_df["_is_type"]]
    handles, labels = [], []
    if len(type_df) > 0:
        bcols = [c for c in ("type_control_status", "concept_synonymy_status", "taxonomic_treatment_subtype", "determiner_tier") if c in type_df.columns]
        s_blob = type_df[bcols].fillna("").astype(str).agg(" ".join, axis=1).str.lower() if bcols else pd.Series("", index=type_df.index)
        unc_m = type_df["_is_centroid"].to_numpy(bool) | s_blob.str.contains("passive_type_uncertain_coord", regex=False).to_numpy(bool)
        syn_m = (~unc_m) & s_blob.str.contains("synonymy|heterotypic", regex=True).to_numpy(bool)
        conf_m = ~(unc_m | syn_m)
        if np.any(conf_m):
            tx, ty = type_df.loc[conf_m, "_x"], type_df.loc[conf_m, "_y"]
            ax.scatter(tx, ty, s=112, marker="D", facecolors="white", edgecolors="none", alpha=0.78, zorder=5.8)
            ax.scatter(tx, ty, s=94, marker="D", facecolors="none", edgecolors="#332288", linewidths=1.65, zorder=6.1)
            ax.scatter(tx, ty, s=30, marker="D", facecolors="none", edgecolors="#111827", linewidths=1.15, zorder=6.4)
            handles.append((Line2D([0], [0], marker="D", color="none", mfc="none", mec="#332288", mew=1.55, ms=7.8), Line2D([0], [0], marker="D", color="none", mfc="none", mec="#111827", mew=1.10, ms=3.8)))
            labels.append("Confirmed Type Control")
        if np.any(syn_m):
            tx, ty = type_df.loc[syn_m, "_x"], type_df.loc[syn_m, "_y"]
            ax.scatter(tx, ty, s=110, marker="^", facecolors="white", edgecolors="none", alpha=0.78, zorder=5.8)
            ax.scatter(tx, ty, s=88, marker="^", facecolors="none", edgecolors="#882255", linewidths=1.65, zorder=6.3)
            handles.append(Line2D([0], [0], marker="^", color="none", mfc="none", mec="#882255", mew=1.55, ms=7.4))
            labels.append("Type Synonymy Candidate")
        if np.any(unc_m):
            tx, ty = type_df.loc[unc_m, "_x"], type_df.loc[unc_m, "_y"]
            ax.scatter(tx, ty, s=108, marker="o", facecolors="white", edgecolors="none", alpha=0.75, zorder=5.8)
            ax.scatter(tx, ty, s=88, marker="o", facecolors="none", edgecolors="#475569", linewidths=1.45, zorder=6.1)
            ax.scatter(tx, ty, s=34, marker="D", facecolors="none", edgecolors="#475569", linewidths=1.10, zorder=6.4)
            handles.append((Line2D([0], [0], marker="o", color="none", mfc="none", mec="#475569", mew=1.35, ms=7.6), Line2D([0], [0], marker="D", color="none", mfc="none", mec="#475569", mew=1.05, ms=3.8)))
            labels.append("Type (Uncertain Coord)")

    sp_dub = plot_df["_species"].fillna("").astype(str).str.strip().str.lower().str.match(r"^packera\s+dubia(?:\s|$)")
    topo_flag = plot_df["is_locus_classicus_topotype"].apply(_parse_bool_val) if "is_locus_classicus_topotype" in plot_df.columns else pd.Series(False, index=plot_df.index, dtype=bool)
    tier_g = plot_df["determiner_tier"].fillna("").astype(str).str.strip().eq("Tier_1_Gold") if "determiner_tier" in plot_df.columns else pd.Series(False, index=plot_df.index, dtype=bool)
    loc_s = plot_df["locality"].fillna("").astype(str) if "locality" in plot_df.columns else pd.Series("", index=plot_df.index)
    cnty_s = plot_df["county"].fillna("").astype(str) if "county" in plot_df.columns else pd.Series("", index=plot_df.index)
    st_s = plot_df["stateProvince"].fillna("").astype(str).str.strip() if "stateProvince" in plot_df.columns else pd.Series("", index=plot_df.index)
    far_m = (
        tier_g
        & (loc_s + " " + cnty_s).str.contains(r"(?:forty|40)[\s-]+acre[\s-]+rock|flat[\s-]+rock", case=False, regex=True)
        & cnty_s.where(cnty_s.str.strip().ne(""), loc_s).str.contains(r"lancaster|kershaw", case=False, regex=True)
        & (st_s.eq("") | st_s.str.contains(r"south\s+carolina|^sc$", case=False, regex=True))
    )
    topo_df = plot_df[sp_dub & (~plot_df["_is_type"]) & (~plot_df["_is_centroid"]) & (topo_flag | far_m)]
    if len(topo_df) > 0:
        tx, ty = topo_df["_x"], topo_df["_y"]
        ax.scatter(tx, ty, s=112, marker="s", facecolors="white", edgecolors="none", alpha=0.85, zorder=6.0)
        ax.scatter(tx, ty, s=78, marker="s", facecolors="none", edgecolors="#0F766E", linewidths=1.55, zorder=6.2)
        ax.scatter(tx, ty, s=68, marker="+", color="#0F766E", linewidths=1.30, zorder=6.2)
        handles.append((Line2D([0], [0], marker="s", color="none", mfc="none", mec="#0F766E", mew=1.45, ms=7.2), Line2D([0], [0], marker="+", color="none", mec="#0F766E", mew=1.25, ms=6.6)))
        labels.append("Locus Classicus Topotype")

    if handles:
        ax.legend(handles, labels, handler_map={tuple: HandlerTuple(ndivide=1)}, loc="lower left", fontsize=8.3, frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CBD5E1")
    sub_lbl = f"n = {len(plot_df):,} mapped | {n_quar:,} non-type centroids quarantined" + (" | Points colored by Authority Tier" if len(non_t) <= 400 else "")
    _set_panel_header(ax, "A. Cohort Biogeography (EPSG:5070)", sub_lbl)


def _draw_panel_b_authority(ax: Any, df: pd.DataFrame) -> None:
    """Panel B: 100% proportional Authority Tier bars by taxon (multi-species) or Top 12 Herbaria (single-species)."""
    sp_counts = df["_species"].value_counts()
    use_herbaria = len(sp_counts) <= 2 and "institutionCode" in df.columns
    if use_herbaria:
        inst_s = df["institutionCode"].fillna("").astype(str).str.strip()
        valid_i = ~inst_s.str.lower().isin({"", "nan", "none", "na", "unknown"})
        inst_counts = inst_s[valid_i].value_counts()
        use_herbaria = len(inst_counts) >= 2

    if use_herbaria:
        top_inst, n_coded = inst_counts.head(12), int(valid_i.sum())
        y_pos = np.arange(len(top_inst))
        ctab = pd.crosstab(inst_s[valid_i], df.loc[valid_i, "_auth_tier"]).reindex(index=top_inst.index, fill_value=0)
        _plot_stacked_barh_tiers(ax, y_pos, ctab, height=0.66)
        max_v = max(1.0, float(top_inst.max()))
        for idx_i, cnt in enumerate(top_inst.to_numpy()):
            ax.text(float(cnt) + 0.016 * max_v, idx_i, f"{int(cnt):,} ({100.0 * cnt / n_coded:.1f}%)", va="center", ha="left", fontsize=8.8, color="#1E293B")
        ax.set_yticks(y_pos)
        ax.set_yticklabels([str(lb)[:22] + ("..." if len(str(lb)) > 22 else "") for lb in top_inst.index], fontsize=9.3, fontweight="bold", color="#1E293B")
        ax.set_xlim(0.0, max_v * 1.28)
        ax.set_xlabel("Curated Voucher Count (n)", fontsize=10.2, fontweight="bold", color="#1E293B")
        ax.invert_yaxis()
        _style_cartesian_ax(ax, grid_axis="x")
        _set_panel_header(ax, "B. Top Contributing Herbaria by Authority", f"{len(inst_counts):,} contributing herbaria | Top {len(top_inst)} shown ({n_coded:,} / {len(df):,} coded)")
        return

    top_taxa = list(sp_counts.head(18).index)
    y_pos = np.arange(len(top_taxa))
    totals = np.array([max(1.0, float(sp_counts[tx])) for tx in top_taxa], dtype=float)
    ctab = pd.crosstab(df["_species"], df["_auth_tier"]).reindex(index=top_taxa, fill_value=0)
    _plot_stacked_barh_tiers(ax, y_pos, ctab, height=0.68, normalize=totals)
    for idx_t, tx in enumerate(top_taxa):
        ax.text(101.6, idx_t, f"n = {int(sp_counts[tx]):,}", va="center", ha="left", fontsize=8.7, color="#1E293B")
        sp_col, sp_mk = get_fixed_taxon_style_py(tx)
        ax.scatter(
            [-0.026], [idx_t], transform=ax.get_yaxis_transform(), s=38, marker=sp_mk,
            facecolors="none", edgecolors=sp_col, linewidths=1.65, clip_on=False, zorder=5,
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([format_icn_taxon_mathtext(tx, abbreviate_genus=(len(top_taxa) > 5)) for tx in top_taxa], fontsize=9.3, color="#1E293B")
    ax.tick_params(axis="y", pad=17)
    ax.set_xlim(0.0, 123.5)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Authority Tier Composition (%)", fontsize=10.2, fontweight="bold", color="#1E293B")
    ax.invert_yaxis()
    _style_cartesian_ax(ax, grid_axis="x")
    sub_b = (
        f"N = {len(df):,} across {len(sp_counts)} taxa (sorted by n) | Glyphs = fixed species key"
        if len(sp_counts) <= 18
        else f"Top 18 of {len(sp_counts)} taxa (N = {len(df):,}) | Glyphs = fixed species key"
    )
    _set_panel_header(ax, "B. Determiner Authority by Taxon", sub_b)


def _draw_panel_c_ecoregions(ax: Any, df: pd.DataFrame) -> None:
    """Panel C: Top 12 EPA Level III Ecoregion (or State/Province) counts stacked by Authority Tier."""
    col = "regional_group" if "regional_group" in df.columns else ("stateProvince" if "stateProvince" in df.columns else None)
    raw = df[col].fillna("").astype(str).str.strip() if col is not None else pd.Series("", index=df.index)
    valid = ~raw.str.lower().isin({"", "nan", "none", "na", "unknown"})
    if col is None or not bool(valid.any()):
        ax.text(0.5, 0.5, "No populated EPA Level III\necoregions in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=10.0, color="#64748B")
        _style_cartesian_ax(ax, grid_axis="x")
        _set_panel_header(ax, "C. Top US EPA Level III Ecoregions")
        return

    n_eco = int(valid.sum())
    top_eco = raw[valid].value_counts().head(12)
    y_pos = np.arange(len(top_eco))
    ctab = pd.crosstab(raw[valid], df.loc[valid, "_auth_tier"]).reindex(index=top_eco.index, fill_value=0)
    _plot_stacked_barh_tiers(ax, y_pos, ctab, height=0.34 if len(top_eco) == 1 else 0.66)
    max_v = max(1.0, float(top_eco.max()))
    for idx_e, cnt in enumerate(top_eco.to_numpy()):
        ax.text(float(cnt) + 0.015 * max_v, idx_e, f"{int(cnt):,} ({100.0 * cnt / n_eco:.1f}%)", va="center", ha="left", fontsize=8.8, color="#1E293B")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([str(lb).replace("_", " ")[:32] + ("..." if len(str(lb)) > 32 else "") for lb in top_eco.index], fontsize=9.2, color="#1E293B")
    ax.set_xlim(0.0, max_v * 1.28)
    ax.set_xlabel("Curated Voucher Count (n)", fontsize=10.2, fontweight="bold", color="#1E293B")
    ax.set_ylim(0.65, -0.65) if len(top_eco) == 1 else ax.invert_yaxis()
    _style_cartesian_ax(ax, grid_axis="x")
    lbl_kind = ("EPA Level III Ecoregion" if len(top_eco) == 1 else "EPA Level III Ecoregions") if col == "regional_group" else ("State / Province" if len(top_eco) == 1 else "States / Provinces")
    _set_panel_header(ax, f"C. Top {len(top_eco)} {lbl_kind}", f"{n_eco:,} / {len(df):,} vouchers assigned ({100.0 * n_eco / len(df):.1f}% coverage)")


def _draw_panel_d_temporal_qc(ax: Any, df: pd.DataFrame) -> None:
    """Panel D: Decadal Authority-stacked timeline with DNA-viable era band, or Optical Sharpness QC."""
    yr_s = pd.to_numeric(df["year"], errors="coerce") if "year" in df.columns else pd.Series(np.nan, index=df.index)
    if yr_s.isna().all() and "eventDate" in df.columns:
        yr_s = pd.to_numeric(df["eventDate"].astype(str).str.extract(r"(\d{4})", expand=False), errors="coerce")
    yr_s = yr_s.where((yr_s >= 1750) & (yr_s <= 2035))
    sh_col = next((c for c in ("sharpness_score", "laplacian_sharpness", "p90_sharpness") if c in df.columns), None)
    sh_s = pd.to_numeric(df[sh_col], errors="coerce") if sh_col is not None else pd.Series(np.nan, index=df.index)
    both = yr_s.notna() & sh_s.notna() & np.isfinite(yr_s) & np.isfinite(sh_s)

    if int(both.sum()) >= 3:
        if int(both.sum()) > 400:
            yr_v, sh_v = yr_s[both].to_numpy(float), sh_s[both].to_numpy(float)
            y_hi = max(float(np.nanpercentile(sh_v, 99.0)), float(np.nanmedian(sh_v)) * 1.5, 10.0)
            ax.hexbin(yr_v[sh_v <= y_hi], sh_v[sh_v <= y_hi], gridsize=30, cmap="Greys", mincnt=1, alpha=0.80, zorder=2)
            tm = both & (df["_auth_tier"] == "Tier_0_Type_Anchor")
            if tm.any():
                ax.scatter(yr_s[tm], np.minimum(sh_s[tm], y_hi), s=52, marker="D", facecolors="none", edgecolors="#332288", linewidths=1.35, zorder=5)
            ax.set_ylim(bottom=0.0, top=y_hi * 1.06)
        else:
            for tk, _, _, sc_col in reversed(_AUTH_TIERS):
                m = both & (df["_auth_tier"] == tk)
                if m.any():
                    ax.scatter(yr_s[m], sh_s[m], s=34, marker="o", facecolors="none", edgecolors=sc_col, linewidths=1.1, alpha=0.85)
        ax.axvline(float(yr_s[both].median()), color="#334155", ls="--", lw=1.0)
        ax.axhline(float(sh_s[both].median()), color="#334155", ls=":", lw=1.0)
        ax.set_xlabel("Collection Year", fontsize=10.2, fontweight="bold", color="#1E293B")
        ax.set_ylabel("P90 Laplacian Sharpness", fontsize=10.2, fontweight="bold", color="#1E293B")
        _style_cartesian_ax(ax, grid_axis="both")
        _set_panel_header(ax, "D. Temporal & Optical Sharpness QC", f"Median year = {int(round(float(yr_s[both].median())))} | Median P90 = {float(sh_s[both].median()):.1f}")
        return

    if int(sh_s.notna().sum()) >= 2:
        vals = sh_s.dropna().to_numpy(float)
        bp = ax.boxplot([vals], orientation="horizontal", widths=0.45, patch_artist=True, showfliers=False, medianprops=dict(color="#111827", lw=1.5))
        for b in bp["boxes"]:
            b.set(facecolor="none", edgecolor="#475569")
        ax.scatter(vals, np.ones(len(vals)) + np.random.default_rng(42).uniform(-0.15, 0.15, len(vals)), s=32, marker="o", facecolors="none", edgecolors="#0072B2", linewidths=1.0, alpha=0.82)
        ax.set_yticks([1])
        ax.set_yticklabels([f"Cohort\n(n={len(vals):,})"], fontsize=9.5)
        ax.set_xlabel("P90 Laplacian Sharpness", fontsize=10.2, fontweight="bold", color="#1E293B")
        _style_cartesian_ax(ax, grid_axis="x")
        _set_panel_header(ax, "D. Optical Sharpness QC Distribution", f"n = {len(vals):,} | Median P90 = {float(np.median(vals)):.1f}")
        return

    if int(yr_s.notna().sum()) >= 2:
        valid_y = yr_s.notna()
        vals = yr_s[valid_y].to_numpy(float)
        dec_s = (yr_s[valid_y].astype(int) // 10) * 10
        min_dec, max_dec = int(dec_s.min()), max(int(dec_s.max()), 2020)
        decades = np.arange(min_dec, max_dec + 10, 10, dtype=int)
        ctab = pd.crosstab(dec_s, df.loc[valid_y, "_auth_tier"]).reindex(index=decades, fill_value=0)
        bottom_acc = np.zeros(len(decades), dtype=float)
        for t_key, _, t_col, _ in _AUTH_TIERS:
            if t_key in ctab.columns:
                cnts = ctab[t_key].to_numpy(float)
                if cnts.sum() > 0:
                    ax.bar(decades + 5.0, cnts, width=8.4, bottom=bottom_acc, color=t_col, edgecolor="white", linewidth=0.35, alpha=0.95, zorder=3)
                    bottom_acc += cnts
        max_bar, x_hi = max(1.0, float(bottom_acc.max())), float(max_dec + 10)
        ax.axvspan(1995.0, x_hi, facecolor="#009E73", alpha=0.11, zorder=1)
        ax.axvline(1995.0, color="#009E73", ls=":", lw=1.10, zorder=2.5)
        q25, med_yr, q75 = [float(v) for v in np.percentile(vals, [25, 50, 75])]
        ax.axvline(med_yr, color="#0F172A", ls="--", lw=1.35, zorder=5)
        n_dna, pct_dna = int((vals >= 1995.0).sum()), 100.0 * float((vals >= 1995.0).sum()) / float(len(vals))
        ax.set_xlim(float(min_dec) - 2.0, x_hi + 2.0)
        ax.set_ylim(0.0, max_bar * 1.24)
        ax.text(0.025, 0.95, f"Median: {int(round(med_yr))} (IQR {int(round(q25))}-{int(round(q75))})\nDNA-viable (\u22651995): {n_dna:,} ({pct_dna:.1f}%)",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.6, color="#0F172A",
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#CBD5E1", alpha=0.94, lw=0.75), zorder=6)
        if (1995.0 - float(min_dec)) / max(1.0, x_hi - float(min_dec)) >= 0.45:
            dna_x, dna_ha = (1996.5, "left") if med_yr > 2006.0 else ((x_hi - 0.8, "right") if med_yr >= 1994.0 else (0.5 * (1995.0 + x_hi), "center"))
            ax.text(dna_x, max_bar * 1.19, "DNA era\n(\u22651995)", ha=dna_ha, va="top", fontsize=8.0, fontweight="bold", color="#006B4F", bbox=dict(boxstyle="round,pad=0.18", fc="#E8F6F1", ec="none", alpha=0.88), zorder=6)
        ax.set_xlabel("Collection Decade", fontsize=10.2, fontweight="bold", color="#1E293B")
        ax.set_ylabel("Curated Voucher Count (n)", fontsize=10.2, fontweight="bold", color="#1E293B")
        _style_cartesian_ax(ax, grid_axis="y")
        _set_panel_header(ax, "D. Historical Collection Timeline", f"n = {len(vals):,} dated vouchers ({int(vals.min())}-{int(vals.max())}) | 10-year bins")
        return

    ax.text(0.5, 0.5, "No collection-year or P90 sharpness\nrecords available in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=10.0, color="#64748B")
    ax.set(xticks=[], yticks=[])
    _style_cartesian_ax(ax, grid_axis="y")
    _set_panel_header(ax, "D. Historical Collection Timeline & QC")


def generate_step01_cohort_audit_figure(
    vouchers_input: Union[pd.DataFrame, str, Path], output_png: Union[str, Path] = DEFAULT_FIG01_PNG, dpi: int = 300,
) -> Optional[Path]:
    """Render 300-DPI publication cohort biogeography, authority, ecoregion, and temporal/optical QC plate."""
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
    _nov = {"packera sp. nov.", "packera sp.", "packera sp", "packera sp. nov"}
    if sum(bool(str(t).strip()) and str(t).strip().lower() not in _nov for t in df["_species"].unique()) >= 2:
        df = df[~df["_species"].astype(str).str.strip().str.lower().isin(_nov)].copy()
    active_taxa = sorted(t for t in df["_species"].unique() if str(t).strip())
    fig = plt.figure(figsize=(14.8, 10.8), dpi=int(dpi), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.12, hspace=0.05, wspace=0.08)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.05, 0.11, 0.95])
    _draw_panel_a_map(fig.add_subplot(gs[0, 0]), df)
    _draw_panel_b_authority(fig.add_subplot(gs[0, 1]), df)
    _draw_shared_tier_legend(fig.add_subplot(gs[1, :]), df)
    _draw_panel_c_ecoregions(fig.add_subplot(gs[2, 0]), df)
    _draw_panel_d_temporal_qc(fig.add_subplot(gs[2, 1]), df)
    if len(active_taxa) == 1:
        sup = f"{format_icn_taxon_mathtext(active_taxa[0], abbreviate_genus=False)}: Curated Cohort Biogeography, Authority & Sampling Coverage (N = {len(df):,} vouchers)"
    else:
        tx_lbl = "1 taxon" if len(active_taxa) == 1 else f"{len(active_taxa)} taxa"
        sup = f"Curated Herbarium Cohort Biogeography, Authority & Sampling Coverage (N = {len(df):,} vouchers, {tx_lbl})"
    fig.suptitle(sup, fontsize=13.2, fontweight="bold", color="#0F172A")
    saved = _atomic_save_matplotlib_fig(fig, _resolve_fig01_output_path(vouchers_input, output_png), dpi=int(dpi))
    plt.close(fig)
    return saved


__all__ = ["DEFAULT_FIG01_PNG", "generate_step01_cohort_audit_figure", "_project_epsg5070_km"]

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Render 300-DPI PNG cohort biogeography and authority plate.")
    ap.add_argument("--vouchers", "--input-csv", dest="vouchers", required=True)
    ap.add_argument("--output-plot", default=DEFAULT_FIG01_PNG)
    ap.add_argument("-j", "--threads", "--workers", dest="threads", type=int, default=None)
    ns = ap.parse_args()
    generate_step01_cohort_audit_figure(ns.vouchers, ns.output_plot)
