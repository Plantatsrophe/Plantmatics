#!/usr/bin/env python3
"""
Plate 02C (`fig02c_multiorgan_diagnostic_anatomy.png`):
Multi-organ botanical anatomy plate covering Model-B-verified involucre cup
dimensions with native single-head cutouts, underground habit and clonal
stolon prevalence, geodesic plant height and basal petiole length, and
hydrated leaf margin/sinus dissection. Uses fixed CVD-safe species styling
from `taxon_palette_registry.json`. 300-DPI PNG-only.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_fig_plate02a import _resolve_atomic_fig_saver
from scripts.vision.step02_fig_plate02c_helpers import (
    draw_capitulum_inset_strip,
    fmt_grp_lbl,
    hydrate_tier2_tables_ro,
    resolve_grouping_02c,
)
from scripts.vision.step02_fig_sheet_overlays import _repel_medoid_annotations
from scripts.vision.step02_fig_style_assets import format_icn_taxon_mathtext


def _style_open_ax(ax: Any, grid_axis: str = "both") -> None:
    """Apply clean journal open-spine styling and recessed dotted gridlines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#475569")
        ax.spines[side].set_linewidth(0.85)
    ax.tick_params(labelsize=9.0, colors="#1E293B")
    ax.grid(True, axis=grid_axis, linestyle=":", lw=0.55, color="#CBD5E1", alpha=0.85)
    ax.set_axisbelow(True)


def _set_hdr(ax: Any, title: str, subtitle: str = "") -> None:
    """Render bold left-aligned panel title with a subtle regular-weight subtitle beneath."""
    ax.set_title(title, fontsize=11.0, fontweight="bold", color="#0F172A", loc="left", pad=16 if subtitle else 7)
    if subtitle:
        ax.text(0.0, 1.015, subtitle, transform=ax.transAxes, fontsize=8.6, color="#475569", ha="left", va="bottom")


def _median_ci95_halfwidth(arr: np.ndarray) -> float:
    """Asymptotic 95% CI half-width for the sample median, bounded cleanly at <= 0.65 * IQR."""
    n = len(arr)
    if n < 3:
        return 0.0
    q25, q75 = np.nanpercentile(arr, [25, 75])
    iqr = float(q75 - q25)
    se = 1.2533 * (iqr / 1.34898) / np.sqrt(float(n))
    if se <= 1e-9:
        se = float(np.nanstd(arr, ddof=1)) / np.sqrt(float(n))
    return float(min(1.96 * se, max(0.65 * iqr, 1.96 * float(np.nanstd(arr, ddof=1)) / np.sqrt(float(n)))))


def _wilson_ci95_pct(k: int, n: int) -> Tuple[float, float, float]:
    """Return `(pct, lo_pct, hi_pct)` using the 95% Wilson binomial score interval."""
    if n <= 0:
        return 0.0, 0.0, 0.0
    z = 1.95996
    p = float(k) / float(n)
    den = 1.0 + z * z / float(n)
    center = (p + z * z / (2.0 * float(n))) / den
    half = (z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * float(n))) / float(n))) / den
    return 100.0 * p, 100.0 * max(0.0, center - half), 100.0 * min(1.0, center + half)


def _draw_1d_intervals_py(
    ax: Any, df: pd.DataFrame, grp_col: str, val_col: str, groups: List[str],
    style_map: Dict[str, Tuple[str, str]], is_focal: bool, title: str, xlabel: str,
    fixed_order: Optional[List[str]] = None, hide_yticklabels: bool = False,
) -> List[str]:
    """Render clean horizontal 10-90% whisker + 25-75% IQR bar + locked-shape median glyph."""
    if df is None or len(df) == 0 or grp_col not in df.columns or val_col not in df.columns:
        ax.text(0.5, 0.5, f"{val_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set(xticks=[], yticks=[]); _style_open_ax(ax, "x"); _set_hdr(ax, title)
        return []
    valid = df.assign(_v=pd.to_numeric(df[val_col], errors="coerce")).dropna(subset=["_v"])
    valid = valid[valid[grp_col].isin(groups)]
    if len(valid) < 2:
        ax.text(0.5, 0.5, f"{val_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set(xticks=[], yticks=[]); _style_open_ax(ax, "x"); _set_hdr(ax, title)
        return []
    stats_map: Dict[str, Tuple[int, float, float, float, float, float]] = {}
    for g in groups:
        arr = valid.loc[valid[grp_col] == g, "_v"].to_numpy(float)
        if len(arr) >= 2:
            q10, q25, med, q75, q90 = np.nanpercentile(arr, [10, 25, 50, 75, 90])
            stats_map[g] = (len(arr), float(q10), float(q25), float(med), float(q75), float(q90))
    ord_g = [g for g in fixed_order if g in stats_map] if fixed_order else sorted(stats_map.keys(), key=lambda g: stats_map[g][3], reverse=True)
    ypos = np.arange(len(ord_g))
    max_q90 = max((stats_map[g][5] for g in ord_g if g in stats_map), default=1.0)
    for i, g in enumerate(ord_g):
        ax.axhline(i, color="#E2E8F0", ls=":", lw=0.65, zorder=1)
        if g not in stats_map:
            continue
        _n, q10, q25, med, q75, q90 = stats_map[g]
        col, mk = style_map.get(g, ("#0072B2", "o"))
        ax.plot([q10, q90], [i, i], color="#94A3B8", lw=1.35, solid_capstyle="round", zorder=2)
        ax.plot([q25, q75], [i, i], color=col, lw=4.3, alpha=0.88, solid_capstyle="round", zorder=3)
        ax.scatter([med], [i], s=44, marker=mk, facecolors="white", edgecolors=col, linewidths=1.55, zorder=4)
    ax.set_yticks(ypos)
    if hide_yticklabels:
        ax.tick_params(axis="y", labelleft=False)
    else:
        ax.set_yticklabels([f"{re.sub(r' (var\\.|subsp\\.|f\\.) ', chr(10) + r'\\1 ', fmt_grp_lbl(g, is_focal, abbr=True, compact=True))} (n={stats_map[g][0]:,})" for g in ord_g], fontsize=8.4)
        ax.invert_yaxis()
    if max_q90 > 0:
        ax.set_xlim(left=0.0 if min((stats_map[g][1] for g in ord_g), default=0.0) >= 0 else None, right=max_q90 * 1.12)
    ax.set_xlabel(xlabel, fontsize=9.8, fontweight="bold", color="#1E293B")
    _style_open_ax(ax, "x")
    _set_hdr(ax, title, f"Med, IQR & 10-90% (n = {len(valid):,})")
    return ord_g


def _draw_2d_ci_centroids_py(
    ax: Any, df: pd.DataFrame, grp_col: str, x_col: str, y_col: str, groups: List[str],
    style_map: Dict[str, Tuple[str, str]], is_focal: bool, title: str, xlabel: str, ylabel: str,
    use_mean_y: bool = False, y_binary_prevalence: bool = False, subtitle_unit: str = "records",
) -> None:
    """Render clean 2D group centroids +/- 95% CI crosshairs with locked shapes over light backdrop."""
    if df is None or len(df) == 0 or grp_col not in df.columns or x_col not in df.columns or y_col not in df.columns:
        ax.text(0.5, 0.5, f"{x_col} / {y_col}\nunavailable in cohort", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set(xticks=[], yticks=[]); _style_open_ax(ax, "both"); _set_hdr(ax, title)
        return
    sub = df.assign(_x=pd.to_numeric(df[x_col], errors="coerce"), _y=pd.to_numeric(df[y_col], errors="coerce")).dropna(subset=["_x", "_y"])
    sub = sub[sub[grp_col].isin(groups)]
    if len(sub) < 3:
        ax.text(0.5, 0.5, "Insufficient finite records", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set(xticks=[], yticks=[]); _style_open_ax(ax, "both"); _set_hdr(ax, title)
        return

    if not y_binary_prevalence:
        if len(sub) <= 400:
            for g in groups:
                sg = sub[sub[grp_col] == g]
                if len(sg) == 0:
                    continue
                col, mk = style_map.get(g, ("#0072B2", "o"))
                ax.scatter(sg["_x"], sg["_y"], s=20, marker=mk, facecolors="none", edgecolors=col, linewidths=0.75, alpha=0.48, zorder=2)
        else:
            x_lo, x_hi = np.nanpercentile(sub["_x"], [1, 99])
            y_lo, y_hi = np.nanpercentile(sub["_y"], [1, 99])
            in_b = sub["_x"].between(x_lo, x_hi) & sub["_y"].between(y_lo, y_hi)
            if int(in_b.sum()) >= 20:
                ax.hexbin(sub.loc[in_b, "_x"], sub.loc[in_b, "_y"], gridsize=28, cmap="Greys", mincnt=1, alpha=0.22, linewidths=0.1, zorder=1)

    cent_pts: List[Tuple[float, float, str, str]] = []
    span_xs, span_ys = [], []
    for g in groups:
        sg = sub[sub[grp_col] == g]
        if len(sg) < 2:
            continue
        col, mk = style_map.get(g, ("#0072B2", "o"))
        x_arr, y_arr = sg["_x"].to_numpy(float), sg["_y"].to_numpy(float)
        x_c = float(np.nanmedian(x_arr))
        x_hw = _median_ci95_halfwidth(x_arr)
        x_lo_ci, x_hi_ci = x_c - x_hw, x_c + x_hw

        if y_binary_prevalence:
            y_c, y_lo_ci, y_hi_ci = _wilson_ci95_pct(int((y_arr >= 0.50).sum()), len(y_arr))
        elif use_mean_y:
            y_c = float(np.nanmean(y_arr))
            y_hw = 1.96 * float(np.nanstd(y_arr, ddof=1)) / np.sqrt(float(len(y_arr))) if len(y_arr) >= 3 else 0.0
            y_lo_ci, y_hi_ci = max(0.0, y_c - y_hw), y_c + y_hw
        else:
            y_c = float(np.nanmedian(y_arr))
            y_hw = _median_ci95_halfwidth(y_arr)
            y_lo_ci, y_hi_ci = y_c - y_hw, y_c + y_hw

        span_xs.extend([x_lo_ci, x_hi_ci, x_c])
        span_ys.extend([y_lo_ci, y_hi_ci, y_c])
        ax.plot([x_lo_ci, x_hi_ci], [y_c, y_c], color=col, lw=1.6, alpha=0.82, zorder=3)
        ax.plot([x_c, x_c], [y_lo_ci, y_hi_ci], color=col, lw=1.6, alpha=0.82, zorder=3)
        ax.scatter([x_c], [y_c], s=92, marker="o", facecolors="white", edgecolors="none", alpha=0.92, zorder=4)
        ax.scatter([x_c], [y_c], s=60, marker=mk, facecolors="none", edgecolors=col, linewidths=1.75, zorder=5)
        cent_pts.append((x_c, y_c, fmt_grp_lbl(g, is_focal, abbr=True, compact=True), col))

    if span_xs and span_ys:
        x_lo_i, x_hi_i = min(span_xs), max(span_xs)
        y_lo_i, y_hi_i = min(span_ys), max(span_ys)
        x_sp = max(x_hi_i - x_lo_i, 0.10 * max(abs(x_hi_i), 1.0))
        y_sp = max(y_hi_i - y_lo_i, 0.12 * max(abs(y_hi_i), 1.0))
        ax.set_xlim(x_lo_i - 0.22 * x_sp, x_hi_i + 0.26 * x_sp)
        if y_binary_prevalence:
            ax.set_ylim(max(0.0, y_lo_i - 0.20 * y_sp), min(104.0, y_hi_i + 0.24 * y_sp))
            ax.axhline(50.0, color="#CBD5E1", ls="--", lw=0.85, zorder=1)
            ax.text(0.018, 51.4, "\u2191 Stoloniferous / Rhizomatous", transform=ax.get_yaxis_transform(), fontsize=7.6, style="italic", color="#64748B", ha="left", va="bottom", zorder=1.5)
            ax.text(0.018, 48.6, "\u2193 Caespitose / Taproot", transform=ax.get_yaxis_transform(), fontsize=7.6, style="italic", color="#64748B", ha="left", va="top", zorder=1.5)
        else:
            ax.set_ylim(y_lo_i - 0.20 * y_sp, y_hi_i + 0.24 * y_sp)

    scat_xy = None if y_binary_prevalence else sub[["_x", "_y"]].to_numpy(float)
    _repel_medoid_annotations(ax, cent_pts, ax.get_xlim(), ax.get_ylim(), scatter_xy=scat_xy)
    ax.set_xlabel(xlabel, fontsize=9.8, fontweight="bold", color="#1E293B")
    ax.set_ylabel(ylabel, fontsize=9.8, fontweight="bold", color="#1E293B")
    _style_open_ax(ax, "both")
    ci_desc = "Stolon prevalence (\u00b195% Wilson CI) vs. median root spread" if y_binary_prevalence else (
        "Mean lobes vs. median sinus (\u00b195% CI)" if use_mean_y else "Group medians \u00b1 95% CI"
    )
    _set_hdr(ax, title, f"{ci_desc} | n = {len(sub):,} {subtitle_unit}")


def _filter_active_groups(groups: List[str], frames_cols: List[Tuple[pd.DataFrame, Tuple[str, ...]]]) -> List[str]:
    """Drop zero-data groups (e.g., taxa lacking Tier-2 metrics) from legend and plots."""
    kept: List[str] = []
    for g in groups:
        has_any = False
        for frm, cols in frames_cols:
            if frm is None or len(frm) == 0 or "_grp" not in frm.columns:
                continue
            sg = frm[frm["_grp"] == g]
            if len(sg) < 2:
                continue
            for c in cols:
                if c in sg.columns and int(pd.to_numeric(sg[c], errors="coerce").notna().sum()) >= 2:
                    has_any = True; break
            if has_any:
                break
        if has_any:
            kept.append(g)
    return kept if kept else groups


def render_plate02c_multiorgan_anatomy(
    ctx: Dict[str, Any], repro_df: Optional[pd.DataFrame], out_dir: Path, save_fig_fn: Optional[Any] = None,
) -> Path:
    """Render Plate 02C (`fig02c_multiorgan_diagnostic_anatomy.png`) at 300 DPI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D

    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()
    leaf_df, plant_df, repro_h = hydrate_tier2_tables_ro(ctx["df"], repro_df, out_dir)
    grp_s, groups_raw, style_map, is_focal = resolve_grouping_02c(leaf_df, ctx.get("vouchers_df"), ctx["active_taxa"])
    named_02c = [g for g in groups_raw if not re.match(r"^Packera\s+sp\.?(\s+nov\.?)?$", str(g).strip(), re.I)]
    if not is_focal and len(named_02c) >= 2:
        groups_raw = named_02c
    leaf_df = leaf_df.assign(_grp=grp_s)
    cat_to_grp = dict(zip(leaf_df["cat_clean"], leaf_df["_grp"]))
    if len(plant_df) > 0:
        plant_df = plant_df.assign(_grp=plant_df["cat_clean"].map(cat_to_grp))
    if len(repro_h) > 0:
        if "cat_clean" not in repro_h.columns and "catalogNumber" in repro_h.columns:
            repro_h["cat_clean"] = repro_h["catalogNumber"].astype(str).str.strip()
        repro_h = repro_h.assign(_grp=repro_h["cat_clean"].map(cat_to_grp))

    bas_leaf_df = leaf_df[leaf_df["zone_clean"] == "basal"] if ("zone_clean" in leaf_df.columns and (leaf_df["zone_clean"] == "basal").any()) else leaf_df
    groups = _filter_active_groups(groups_raw, [
        (repro_h, ("involucre_height_mm", "involucre_width_mm")),
        (plant_df, ("root_spread_ar", "stolon_bridge_score", "plant_height_cm", "petiole_length_mm")),
        (bas_leaf_df, ("sinus_indentation_ratio", "lateral_lobe_count")),
    ])

    has_cap_strip = len(repro_h) > 0 and "involucre_height_mm" in repro_h.columns and pd.to_numeric(repro_h["involucre_height_mm"], errors="coerce").notna().sum() >= 3
    extra_h = max(0.0, 0.18 * max(0, len(groups) - 10))
    fig = plt.figure(figsize=(15.0, 12.6 + extra_h), dpi=300, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.12, hspace=0.06, wspace=0.08)
    gs = GridSpec(3, 2, figure=fig, height_ratios=[1.28, 0.17, 1.05])

    if has_cap_strip:
        gs_a = gs[0, 0].subgridspec(2, 1, height_ratios=[3.2, 1.12], hspace=0.22)
        _draw_2d_ci_centroids_py(
            fig.add_subplot(gs_a[0, 0]), repro_h, "_grp", "involucre_height_mm", "involucre_width_mm",
            groups, style_map, is_focal, "A. Involucre Cup Dimensions",
            "Principal Phyllary Length / Involucre Height (mm)", "Involucre Width (mm)", subtitle_unit="capitula",
        )
        draw_capitulum_inset_strip(fig, gs_a[1, 0], repro_h, out_dir, is_focal, groups=groups)
    else:
        _draw_2d_ci_centroids_py(
            fig.add_subplot(gs[0, 0]), repro_h, "_grp", "involucre_height_mm", "involucre_width_mm",
            groups, style_map, is_focal, "A. Involucre Cup Dimensions",
            "Principal Phyllary Length / Involucre Height (mm)", "Involucre Width (mm)", subtitle_unit="capitula",
        )

    _draw_2d_ci_centroids_py(
        fig.add_subplot(gs[0, 1]), plant_df if len(plant_df) > 0 else leaf_df, "_grp",
        "root_spread_ar", "stolon_bridge_score", groups, style_map, is_focal,
        "B. Underground Habit & Clonality",
        "Underground Clonality Index", "Clonal / Stolon Detection Rate (%)",
        y_binary_prevalence=True, subtitle_unit="plants",
    )

    ax_leg = fig.add_subplot(gs[1, :])
    ax_leg.axis("off")
    leg_h = [
        Line2D([0], [0], marker=style_map.get(g, ("#0072B2", "o"))[1], color=style_map.get(g, ("#0072B2", "o"))[0],
               lw=2.4, markerfacecolor="white", markeredgewidth=1.45, markersize=6.2, label=fmt_grp_lbl(g, is_focal, abbr=True, compact=False))
        for g in groups
    ] + [
        Line2D([0], [0], marker="o", color="#94A3B8", lw=1.3, markerfacecolor="white", markeredgecolor="#0F172A", markersize=5.6, label="C1/C2: Glyph=Median | Bar=IQR | Whisker=10-90%"),
    ]
    n_col_l = min(6, max(3, int(np.ceil(len(leg_h) / (2.0 if len(leg_h) <= 10 else 3.0)))))
    leg = ax_leg.legend(
        handles=leg_h, loc="center", ncol=n_col_l, fontsize=8.5, frameon=True,
        facecolor="#F8FAFC", edgecolor="#E2E8F0", title="Fixed Species / Region Key (Shared Across Panels A-D)", title_fontsize=8.9,
    )
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_color("#334155")

    gs_c = gs[2, 0].subgridspec(1, 2, wspace=0.08)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    has_pht = len(plant_df) > 0 and "plant_height_cm" in plant_df.columns and pd.to_numeric(plant_df["plant_height_cm"], errors="coerce").notna().sum() >= 3
    if has_pht:
        ord_c = _draw_1d_intervals_py(ax_c1, plant_df, "_grp", "plant_height_cm", groups, style_map, is_focal, "C1. Plant Height", "Height (cm)")
        pet_src = plant_df if ("petiole_length_mm" in plant_df.columns and pd.to_numeric(plant_df["petiole_length_mm"], errors="coerce").notna().sum() >= 3) else bas_leaf_df
        _draw_1d_intervals_py(
            fig.add_subplot(gs_c[0, 1], sharey=ax_c1), pet_src, "_grp", "petiole_length_mm", groups, style_map, is_focal,
            "C2. Petiole Length", "Petiole (mm)", fixed_order=(ord_c if ord_c else None), hide_yticklabels=bool(ord_c),
        )
    else:
        ord_c = _draw_1d_intervals_py(ax_c1, repro_h, "_grp", "involucre_height_mm", groups, style_map, is_focal, "C1. Involucre Height", "Height (mm)")
        _draw_1d_intervals_py(
            fig.add_subplot(gs_c[0, 1], sharey=ax_c1), repro_h, "_grp", "corymb_peduncle_spacing_mm", groups, style_map, is_focal,
            "C2. Corymb Spacing", "Peduncle Spacing (mm)", fixed_order=(ord_c if ord_c else None), hide_yticklabels=bool(ord_c),
        )

    _draw_2d_ci_centroids_py(
        fig.add_subplot(gs[2, 1]), bas_leaf_df, "_grp", "sinus_indentation_ratio", "lateral_lobe_count",
        groups, style_map, is_focal, "D. Leaf Margin & Sinus Dissection",
        "Sinus Indentation Ratio (0 = Entire, 1 = Deeply Pinnatifid)", "Mean Lateral Lobe Count",
        use_mean_y=True, subtitle_unit="basal leaves",
    )

    if is_focal and ctx["active_taxa"]:
        sup = f"{format_icn_taxon_mathtext(ctx['active_taxa'][0], abbreviate_genus=False)}: Multi-Organ Diagnostic Botanical Anatomy (By EPA Ecoregion)"
    else:
        sup = f"Multi-Organ Diagnostic Botanical Anatomy ({len(groups)} Taxa)"
    fig.suptitle(sup, fontsize=13.2, fontweight="bold", color="#0F172A")
    out_png = saver(fig, out_dir / "fig02c_multiorgan_diagnostic_anatomy", dpi=300)
    plt.close(fig)
    return out_png[1] if isinstance(out_png, tuple) else Path(out_png)


__all__ = ["render_plate02c_multiorgan_anatomy"]
