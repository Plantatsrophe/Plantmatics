#!/usr/bin/env python3
"""
Phase C Monograph Master Synthesis Plate (`Figure_Monograph_Eastern_NA_Synthesis.png`):
  Panel A: Eastern NA EPSG:5070 Species Richness & Verified Hybrid-Zone Hotspot Map.
  Panel B: Cross-Species Integrative Monograph Delimitation Scorecard.
  Panel C: Multi-Organ Visual Field Key (15 Species x 14 Key Botanical Characters,
           Z-scored heatmap with raw species medians, clustered by sibling complex).
Strictly 300-DPI PNG-only.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step01_figures import _NA_LAND_LONLAT, _project_epsg5070_km
from scripts.vision.step02_fig_style_assets import (
    _atomic_save_matplotlib_fig,
    _parse_bool_val,
    format_icn_taxon_mathtext,
)

_FIELD_KEY_SPECS: Tuple[Tuple[str, str, str], ...] = (
    ("blade_width_mm", "Blade Wid\n(mm)", "{:.0f}"),
    ("basal_cordate_index", "Cordate\nIndex", "{:.2f}"),
    ("petiole_to_blade_ratio", "Petiole /\nBlade", "{:.2f}"),
    ("sinus_indentation_ratio", "Sinus\nIndent", "{:.2f}"),
    ("lateral_lobe_count", "Lobe\nCount", "{:.1f}"),
    ("ray_corona_protrusion", "Ray\nCorona", "{:.2f}"),
    ("phyllary_tip_melanism_l", "Phyllary\nMelanism", "{:.1f}"),
    ("heteroblasty_ect_distance", "Hetero-\nblasty", "{:.1f}"),
    ("involucre_height_mm", "Involucre\n(mm)", "{:.1f}"),
    ("corymb_peduncle_spacing_mm", "Corymb\nSpace", "{:.0f}"),
    ("root_spread_ar", "Root\nSpread", "{:.2f}"),
    ("fine_soil_ph", "Soil\npH", "{:.1f}"),
    ("soil_ca_mg_molar_ratio", "Ca:Mg\nRatio", "{:.1f}"),
    ("hopkins_adjusted_doy", "Anthesis\nDOY", "{:.0f}"),
)

_VERDICT_COLORS: Dict[str, str] = {
    "Candidate cryptic lineage detected": "#CC79A7",
    "Intraspecific ecotypic substructure detected": "#009E73",
    "Single cohesive evolutionary lineage": "#0072B2",
    "Genus baseline only (intraspecific sweep skipped)": "#64748B",
}


def _load_g2_triage_and_morph(parent_dir: Path, g2_run_id: Optional[str] = None) -> pd.DataFrame:
    """Load merged G2 purified genus triage + morphometrics + ecology table for map & visual key."""
    cands: List[Path] = []
    if g2_run_id:
        cands.append(PROJECT_ROOT / "runs" / g2_run_id / "data" / "tables")
    cands.extend([
        parent_dir / "00_genus_wide" / "02_purified_genus" / "data" / "tables",
        parent_dir / "00_genus_wide" / "01_raw_discovery" / "data" / "tables",
        parent_dir / "data" / "tables",
    ])
    tdir = next((p for p in cands if p.is_dir() and any((p / f).is_file() for f in ("triage_queue.csv", "morphometric_flags.csv"))), None)
    if tdir is None:
        return pd.DataFrame()
    base = pd.DataFrame()
    for fn in ("triage_queue.csv", "morphometric_flags.csv", "environmental_niche_matrix.csv"):
        fp = tdir / fn
        if not fp.is_file() or fp.stat().st_size == 0:
            continue
        try:
            d = pd.read_csv(fp, low_memory=False)
        except Exception:
            continue
        if len(base) == 0:
            base = d
        elif "catalogNumber" in base.columns and "catalogNumber" in d.columns:
            new_c = [c for c in d.columns if c not in base.columns]
            if new_c:
                key_cols = ["catalogNumber", "plant_individual_id"] if ("plant_individual_id" in base.columns and "plant_individual_id" in d.columns) else ["catalogNumber"]
                d_sub = d.drop_duplicates(subset=key_cols)[[*key_cols, *new_c]]
                base = base.merge(d_sub, on=key_cols, how="left")
    return base


def _draw_panel_a_richness_map(ax: Any, g2_df: pd.DataFrame) -> None:
    """Panel A: EPSG:5070 Species Richness Hexbin + Verified Hybrid-Zone Hotspots."""
    ax.set_facecolor("#EEF4F8")
    lat_c = next((c for c in ("decimalLatitude", "latitude") if c in g2_df.columns), None)
    lon_c = next((c for c in ("decimalLongitude", "longitude") if c in g2_df.columns), None)
    if len(g2_df) == 0 or lat_c is None or lon_c is None:
        ax.text(0.5, 0.5, "Georeferenced G2 genus table\nunavailable for richness map", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set_title("A. Eastern NA Packera Richness & Hybrid Hotspots", fontsize=9.8, fontweight="bold", loc="left")
        return
    lat = pd.to_numeric(g2_df[lat_c], errors="coerce")
    lon = pd.to_numeric(g2_df[lon_c], errors="coerce")
    is_c = g2_df["is_centroid_or_inst_coord"].apply(_parse_bool_val) if "is_centroid_or_inst_coord" in g2_df.columns else pd.Series(False, index=g2_df.index)
    ok = lat.notna() & lon.notna() & (lat >= 20.0) & (lat <= 65.0) & (lon >= -108.0) & (lon <= -52.0) & (~is_c)
    sub = g2_df.loc[ok].copy()
    if len(sub) < 5:
        ax.text(0.5, 0.5, "Insufficient clean occurrences", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set_title("A. Eastern NA Packera Richness & Hybrid Hotspots", fontsize=9.8, fontweight="bold", loc="left")
        return

    px, py = _project_epsg5070_km(lon.loc[ok], lat.loc[ok])
    sub["_x"], sub["_y"] = px, py
    sp_col = "species_standardized" if "species_standardized" in sub.columns else "scientificName"
    sp_codes = pd.Categorical(sub[sp_col].astype(str)).codes.astype(float)

    ax.fill(*_project_epsg5070_km(*zip(*_NA_LAND_LONLAT)), facecolor="#FAFAF8", edgecolor="#94A3B8", lw=0.8, zorder=1)
    hb = ax.hexbin(
        px, py, C=sp_codes, reduce_C_function=lambda vals: float(len(set(vals))),
        gridsize=26, cmap="YlGnBu", mincnt=1, linewidths=0.25, edgecolors="#CBD5E1", alpha=0.90, zorder=3,
    )
    cb = ax.figure.colorbar(hb, ax=ax, fraction=0.042, pad=0.02)
    cb.set_label("Species / Hex Cell", fontsize=7.6)
    cb.ax.tick_params(labelsize=7.2)

    sub_call = sub["taxonomic_treatment_subtype"].astype(str) if "taxonomic_treatment_subtype" in sub.columns else pd.Series("", index=sub.index)
    hyb = sub[sub_call == "Hybrid_Introgressant"]
    if len(hyb) > 0:
        ax.scatter(hyb["_x"], hyb["_y"], s=34, marker="D", facecolors="none", edgecolors="#D97706", linewidths=1.15, alpha=0.88, zorder=6, label=f"Hybrid Introgressants (n={len(hyb)})")
        ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CBD5E1")

    x_lo, x_hi = float(np.percentile(px, 0.5)), float(np.percentile(px, 99.5))
    y_lo, y_hi = float(np.percentile(py, 0.5)), float(np.percentile(py, 99.5))
    xp, yp = max(160.0, 0.12 * (x_hi - x_lo)), max(160.0, 0.12 * (y_hi - y_lo))
    ax.set(xlim=(x_lo - xp, x_hi + xp), ylim=(y_lo - yp, y_hi + yp), xlabel="Albers Easting (km, EPSG:5070)", ylabel="Albers Northing (km, EPSG:5070)")
    ax.set_aspect("equal", adjustable="box")
    ax.annotate("N", xy=(0.94, 0.94), xytext=(0.94, 0.83), xycoords="axes fraction", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#111827", arrowprops=dict(arrowstyle="-|>", color="#111827", lw=1.2), zorder=9)
    ax.set_title(f"A. Eastern NA Species Richness & Hybrid Hotspots (n={len(sub)} sheets)", fontsize=9.8, fontweight="bold", loc="left")


def _draw_panel_b_scorecard(ax: Any, master_df: pd.DataFrame) -> List[str]:
    """Panel B: Visual 15-Species Monograph Delimitation Scorecard returning ordered species list."""
    if len(master_df) == 0:
        ax.axis("off")
        ax.set_title("B. Monograph Delimitation Scorecard", fontsize=9.8, fontweight="bold", loc="left")
        return []
    mdf = master_df.copy()
    mdf["_cid"] = mdf.get("leiden_complex_id", pd.Series("", index=mdf.index)).astype(str)
    mdf["_raw_n"] = pd.to_numeric(mdf.get("n_raw_otus", 0), errors="coerce").fillna(0)
    mdf = mdf.sort_values(by=["_cid", "_raw_n"], ascending=[True, False]).reset_index(drop=True)
    sp_order = list(mdf["species_standardized"].astype(str))

    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(-0.6, len(mdf) + 0.5)
    ax.invert_yaxis()
    ax.axis("off")
    cols_x = [(0.05, "Species", "left"), (2.65, "Clean", "right"), (3.55, "Misid%", "right"),
              (4.35, "Hyb", "right"), (5.05, "K*", "center"), (5.85, "gdi", "right"),
              (6.65, "2n / Ploidy", "left"), (8.15, "Monograph Verdict", "left")]
    for cx, hdr, ha in cols_x:
        ax.text(cx, -0.35, hdr, fontsize=7.6, fontweight="bold", color="#0F172A", ha=ha, va="center")
    ax.plot([0.0, 10.0], [-0.02, -0.02], color="#334155", lw=1.0)

    for i, r in mdf.iterrows():
        y = float(i) + 0.42
        if i % 2 == 1:
            ax.axhspan(y - 0.45, y + 0.45, color="#F8FAFC", zorder=0)
        sp_lbl = format_icn_taxon_mathtext(str(r["species_standardized"]), abbreviate_genus=True)
        n_cln = int(pd.to_numeric(r.get("n_purified_intraspecific_otus", r.get("n_raw_otus", 0)), errors="coerce") or 0)
        def _clean_cell(val: Any, fallback: str = "-") -> str:
            s = "" if (val is None or pd.isna(val)) else str(val).strip()
            return fallback if (not s or s.lower() in {"nan", "none", "na", "null"}) else s
        mis_p = _clean_cell(r.get("pct_misid_purged"), "0.0")
        hyb_n = int(pd.to_numeric(r.get("n_hybrids_stage2", 0), errors="coerce") or 0)
        opt_k = _clean_cell(r.get("intraspecific_optimal_k"), "-")
        gdi_s = _clean_cell(r.get("median_coalescent_gdi"), "-")
        cyto_s = _clean_cell(r.get("reported_cytotypes"), "-")[:14]
        verd = str(r.get("primary_verdict", "")).strip()
        v_col = _VERDICT_COLORS.get(verd, "#334155")
        v_short = verd.replace("Single cohesive evolutionary lineage", "Cohesive Species").replace("Intraspecific ecotypic substructure detected", "Ecotypic Substructure").replace("Candidate cryptic lineage detected", "Cryptic Candidate").replace("Genus baseline only (intraspecific sweep skipped)", "Baseline Only")

        ax.text(0.05, y, sp_lbl, fontsize=7.6, ha="left", va="center", color="#0F172A")
        ax.text(2.65, y, str(n_cln), fontsize=7.4, ha="right", va="center", color="#1E293B")
        ax.text(3.55, y, f"{float(mis_p):.1f}%" if mis_p.replace(".", "", 1).isdigit() else mis_p, fontsize=7.4, ha="right", va="center", color="#B45309" if (mis_p.replace(".", "", 1).isdigit() and float(mis_p) >= 10.0) else "#334155")
        ax.text(4.35, y, str(hyb_n), fontsize=7.4, ha="right", va="center", color="#1E293B")
        ax.text(5.05, y, opt_k, fontsize=7.5, fontweight="bold", ha="center", va="center", color="#CC79A7" if opt_k not in {"1", "-", "N/A", ""} else "#334155")
        ax.text(5.85, y, gdi_s[:5], fontsize=7.3, ha="right", va="center", color="#1E293B")
        ax.text(6.65, y, cyto_s, fontsize=7.0, ha="left", va="center", color="#475569")
        ax.text(8.15, y, v_short, fontsize=7.2, fontweight="bold", ha="left", va="center", color="white",
                bbox=dict(boxstyle="round,pad=0.18", fc=v_col, ec="none", alpha=0.92))
    ax.set_title(f"B. Integrative Monograph Delimitation Scorecard ({len(mdf)} Qualifying Species)", fontsize=9.8, fontweight="bold", loc="left")
    return sp_order


def _draw_panel_c_visual_field_key(ax: Any, g2_df: pd.DataFrame, sp_order: Sequence[str]) -> None:
    """Panel C: Z-scored Multi-Organ Visual Field Key with raw physical/botanical medians."""
    sp_col = "species_standardized" if "species_standardized" in g2_df.columns else None
    if len(g2_df) == 0 or sp_col is None:
        ax.text(0.5, 0.5, "G2 multi-organ traits unavailable\nfor visual field key", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set_title("C. Multi-Organ Diagnostic Character Matrix (Visual Field Key)", fontsize=9.8, fontweight="bold", loc="left")
        return

    avail_specs = [sp for sp in _FIELD_KEY_SPECS if sp[0] in g2_df.columns and pd.to_numeric(g2_df[sp[0]], errors="coerce").notna().sum() >= 10]
    if not avail_specs:
        ax.text(0.5, 0.5, "No diagnostic multi-organ trait columns populated", ha="center", va="center", transform=ax.transAxes, fontsize=8.8, color="#64748B")
        ax.set_title("C. Multi-Organ Diagnostic Character Matrix", fontsize=9.8, fontweight="bold", loc="left")
        return

    taxa_all = [s for s in sp_order if (g2_df[sp_col] == s).any()]
    if not taxa_all:
        taxa_all = sorted(g2_df[sp_col].dropna().astype(str).unique())

    raw_mat = np.full((len(taxa_all), len(avail_specs)), np.nan, dtype=float)
    z_mat = np.full_like(raw_mat, np.nan)
    for j, (col_nm, _, _) in enumerate(avail_specs):
        v_all = pd.to_numeric(g2_df[col_nm], errors="coerce")
        if col_nm == "soil_ca_mg_molar_ratio":
            v_all = np.log10(v_all.where(v_all > 0))
        for i, sp in enumerate(taxa_all):
            vals = v_all[g2_df[sp_col] == sp].dropna().to_numpy(dtype=float)
            if len(vals) >= 2:
                raw_mat[i, j] = float(np.nanmedian(vals))
        col_fin = raw_mat[:, j]
        if np.sum(np.isfinite(col_fin)) >= 2 and float(np.nanstd(col_fin)) > 1e-8:
            z_mat[:, j] = np.clip((col_fin - float(np.nanmean(col_fin))) / float(np.nanstd(col_fin)), -2.2, 2.2)

    im = ax.imshow(z_mat, cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    cb = ax.figure.colorbar(im, ax=ax, fraction=0.022, pad=0.015)
    cb.set_label("Trait Z-Score", fontsize=7.6)
    cb.ax.tick_params(labelsize=7.2)

    for i in range(len(taxa_all)):
        for j, (col_nm, _, fmt_s) in enumerate(avail_specs):
            rv, zv = raw_mat[i, j], z_mat[i, j]
            if np.isfinite(rv):
                disp_v = (10.0 ** rv) if col_nm == "soil_ca_mg_molar_ratio" else rv
                txt_col = "white" if (np.isfinite(zv) and abs(zv) > 1.25) else "#111827"
                ax.text(j, i, fmt_s.format(disp_v), ha="center", va="center", fontsize=6.7, color=txt_col, fontweight="bold" if (np.isfinite(zv) and abs(zv) > 1.25) else "normal")

    ax.set_xticks(np.arange(len(avail_specs)))
    ax.set_xticklabels([s[1] for s in avail_specs], fontsize=7.4, fontweight="bold")
    ax.set_yticks(np.arange(len(taxa_all)))
    ax.set_yticklabels([format_icn_taxon_mathtext(s, abbreviate_genus=True) for s in taxa_all], fontsize=7.6)
    ax.set_xticks(np.arange(-0.5, len(avail_specs), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(taxa_all), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title("C. Multi-Organ Diagnostic Character Matrix (Visual Field Key: Cell = Species Median, Fill = Z-Score)", fontsize=9.8, fontweight="bold", loc="left")


def render_monograph_eastern_na_synthesis_png(
    parent_dir: Path,
    master_rows: Sequence[Dict[str, Any]],
    g2_run_id: Optional[str] = None,
    out_png: Optional[Path] = None,
    dpi: int = 300,
) -> Optional[Path]:
    """Render Phase C master monograph plate (`Figure_Monograph_Eastern_NA_Synthesis.png`) at 300 DPI."""
    if os.environ.get("PLANTMATICS_SKIP_FIGURES") == "1" or os.environ.get("PACKERA_SKIP_FIGURES") == "1":
        return None
    import matplotlib
    if "matplotlib.pyplot" not in sys.modules:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    parent_dir = Path(parent_dir)
    target_png = Path(out_png) if out_png is not None else (parent_dir / "Figure_Monograph_Eastern_NA_Synthesis.png")
    master_df = pd.DataFrame(list(master_rows))
    g2_df = _load_g2_triage_and_morph(parent_dir, g2_run_id=g2_run_id)
    if len(master_df) == 0 and len(g2_df) == 0:
        return None

    n_sp = len(master_df) if len(master_df) > 0 else (int(g2_df["species_standardized"].nunique()) if "species_standardized" in g2_df.columns else 1)
    fig = plt.figure(figsize=(16.0, max(11.2, 7.6 + 0.32 * n_sp)), dpi=int(dpi), layout="constrained")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.05], width_ratios=[1.0, 1.25])
    _draw_panel_a_richness_map(fig.add_subplot(gs[0, 0]), g2_df)
    sp_ord = _draw_panel_b_scorecard(fig.add_subplot(gs[0, 1]), master_df)
    _draw_panel_c_visual_field_key(fig.add_subplot(gs[1, :]), g2_df, sp_ord)

    fig.suptitle(f"Eastern North American Packera Monograph: Integrative Delimitation, Richness & Multi-Organ Field Key ({n_sp} Species)", fontsize=12.0, fontweight="bold")
    saved = _atomic_save_matplotlib_fig(fig, target_png, dpi=int(dpi))
    plt.close(fig)
    return saved


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Render Phase C Master Monograph Synthesis Plate (300-DPI PNG)")
    ap.add_argument("--parent-dir", type=Path, required=True, help="Monograph parent run directory")
    ap.add_argument("--out-png", type=Path, default=None, help="Output PNG path")
    cli = ap.parse_args()
    csv_p = cli.parent_dir / "Eastern_NA_Packera_Master_Synthesis.csv"
    rows = pd.read_csv(csv_p, low_memory=False).to_dict(orient="records") if csv_p.is_file() else []
    res = render_monograph_eastern_na_synthesis_png(cli.parent_dir, rows, out_png=cli.out_png)
    print(f"Saved: {res}")
