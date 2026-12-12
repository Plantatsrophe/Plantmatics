#!/usr/bin/env python3
"""
Phase C Monograph Master Synthesis Plate (`Figure_Monograph_Eastern_NA_Synthesis.png`):
  Panel A: Eastern NA EPSG:5070 Species Richness & Verified Hybrid-Zone Hotspot Map.
  Panel B: Cross-Species Integrative Monograph Delimitation Scorecard (K* Full -> Thinned).
  Panel C: Multi-Organ Visual Field Key (Z-scored heatmap with raw species medians,
           cross-hatched NaN cells, and Leiden complex dividers).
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

from scripts.figures.pub_basemap_py import draw_na_basemap_py, project_albers_5070_km as _project_epsg5070_km
from scripts.figures.taxon_palette_py import get_fixed_taxon_style_py
from plantmatics.figures.vision_plates.step02_fig_style_assets import (
    _atomic_save_matplotlib_fig,
    _parse_bool_val,
    format_icn_taxon_mathtext,
)

_FIELD_KEY_SPECS: Tuple[Tuple[str, str, str], ...] = (
    ("blade_width_mm", "Blade Wid.\n(mm)", "{:.0f}"),
    ("basal_cordate_index", "Cordate\nIndex", "{:.2f}"),
    ("petiole_to_blade_ratio", "Petiole /\nBlade Ratio", "{:.2f}"),
    ("sinus_indentation_ratio", "Sinus Depth\nRatio (0-1)", "{:.2f}"),
    ("lateral_lobe_count", "Lateral\nLobes (n)", "{:.1f}"),
    ("phyllary_tip_melanism_l", "Phyllary\nMelanism (\u0394L*)", "{:.1f}"),
    ("heteroblasty_ect_distance", "Heteroblasty\n(ECT Dist.)", "{:.2f}"),
    ("involucre_height_mm", "Involucre\nHeight (mm)", "{:.1f}"),
    ("corymb_peduncle_spacing_mm", "Corymb\nSpace (mm)", "{:.0f}"),
    ("vest_wool_whiteness_idx", "Leaf Wool\nWhiteness", "{:.2f}"),
    ("root_spread_ar", "Underground\nClonality", "{:.2f}"),
    ("fine_soil_ph", "Soil pH\n(H\u2082O)", "{:.1f}"),
    ("_sgmc_azonal_pct", "Azonal\nBedrock (%)", "{:.0f}%"),
    ("hopkins_adjusted_doy", "Anthesis\n(DOY)", "{:.0f}"),
)

_AZONAL_LITH_SET = {"ultramafic_serpentine", "carbonate_calcareous", "felsic_granitic_gneiss", "mafic_igneous_metamorphic"}
_INVALID_LITH_SET = {"", "na", "nan", "none", "unknown", "unknown_lithology", "outside_us", "unassigned", "water"}

_VERDICT_COLORS: Dict[str, str] = {
    "Candidate species elevation/resurrection (Stage 6B)": "#882255",
    "Candidate cryptic lineage detected": "#882255",
    "Confirmed infraspecific varieties + allopatric disjunction": "#0F766E",
    "Confirmed infraspecific varieties (Stage 6B)": "#0F766E",
    "Intraspecific ecotypic substructure detected": "#009E73",
    "Intraspecific ecotypic substructure + allopatric disjunction": "#009E73",
    "Allopatric disjunction (morphologically undifferentiated)": "#0284C7",
    "Edaphic variation detected (pending genomic test)": "#B45309",
    "Edaphic ecotypic substructure + allopatric disjunction (pending genomic test)": "#B45309",
    "Recognized varieties retained (pending additional evidence)": "#B45309",
    "Facultative edaphic breadth (organismally cohesive, K = 1)": "#475569",
    "Single cohesive evolutionary lineage": "#0072B2",
    "Genus baseline only (intraspecific sweep skipped)": "#64748B",
    "Low_N_Regional_Endemic_Dossier": "#64748B",
    "Low_N_Nothotaxon_Dossier": "#64748B",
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
    for fn in ("triage_queue.csv", "morphometric_flags.csv", "multimodal_conflict_flags.csv", "environmental_niche_matrix.csv"):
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
                base = base.merge(d.drop_duplicates(subset=key_cols)[[*key_cols, *new_c]], on=key_cols, how="left")
    return base


def _draw_panel_a_richness_map(ax: Any, g2_df: pd.DataFrame) -> None:
    """Panel A: EPSG:5070 Species Richness Hexbin on US + Canada + Great Lakes basemap."""
    from matplotlib.colors import BoundaryNorm

    ax.set_facecolor("#EEF4F8")
    lat_c = next((c for c in ("decimalLatitude", "latitude") if c in g2_df.columns), None)
    lon_c = next((c for c in ("decimalLongitude", "longitude") if c in g2_df.columns), None)
    if len(g2_df) == 0 or lat_c is None or lon_c is None:
        ax.text(0.5, 0.5, "Georeferenced G2 genus table\nunavailable for richness map", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("A. Eastern NA Species Richness", fontsize=11.4, fontweight="bold", loc="left")
        return
    lat = pd.to_numeric(g2_df[lat_c], errors="coerce")
    lon = pd.to_numeric(g2_df[lon_c], errors="coerce")
    is_c = g2_df["is_centroid_or_inst_coord"].apply(_parse_bool_val) if "is_centroid_or_inst_coord" in g2_df.columns else pd.Series(False, index=g2_df.index)
    sp_col_a = "species_standardized" if "species_standardized" in g2_df.columns else "scientificName"
    not_nov = g2_df[sp_col_a].fillna("").astype(str).str.strip().str.lower() != "packera sp. nov." if sp_col_a in g2_df.columns else pd.Series(True, index=g2_df.index)
    ok = lat.notna() & lon.notna() & (lat >= 18.0) & (lat <= 70.0) & (lon >= -168.0) & (lon <= -52.0) & (~is_c) & not_nov
    sub = g2_df.loc[ok].copy()
    if len(sub) < 5:
        ax.text(0.5, 0.5, "Insufficient clean occurrences", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("A. Eastern NA Species Richness", fontsize=11.4, fontweight="bold", loc="left")
        return

    draw_na_basemap_py(ax, lon.loc[ok].tolist(), lat.loc[ok].tolist(), geographic_scope="eastern_na", add_locator_inset=False)
    ax.set_anchor("N")
    east_m = (lon.loc[ok] >= -104.5) & (lat.loc[ok] <= 60.5)
    sub_e = sub.loc[east_m].copy() if bool(east_m.any()) else sub
    px, py = _project_epsg5070_km(lon.loc[sub_e.index], lat.loc[sub_e.index])
    sub_e["_x"], sub_e["_y"] = px, py
    sp_col = "species_standardized" if "species_standardized" in sub_e.columns else "scientificName"
    sp_codes = pd.Categorical(sub_e[sp_col].astype(str)).codes.astype(float)

    hb = ax.hexbin(
        px, py, C=sp_codes, reduce_C_function=lambda vals: float(len(set(vals))),
        gridsize=26, cmap="YlGnBu", mincnt=1, linewidths=0.25, edgecolors="#CBD5E1", alpha=0.90, zorder=3,
    )
    arr_hb = hb.get_array()
    max_r = max(2, int(np.nanmax(arr_hb))) if arr_hb is not None and np.any(np.isfinite(arr_hb)) else 7
    hb.set_norm(BoundaryNorm(np.arange(0.5, float(max_r) + 1.5, 1.0), ncolors=hb.cmap.N))
    cb = ax.figure.colorbar(hb, ax=ax, ticks=np.arange(1, max_r + 1), fraction=0.042, pad=0.02, shrink=0.84)
    cb.set_label("Species / Hex Cell", fontsize=9.6, fontweight="bold")
    cb.ax.tick_params(labelsize=9.0)
    hex_km = max(50, int(round((float(ax.get_xlim()[1] - ax.get_xlim()[0]) / 26.0) / 10.0) * 10))

    sub_call = sub_e["taxonomic_treatment_subtype"].astype(str) if "taxonomic_treatment_subtype" in sub_e.columns else pd.Series("", index=sub_e.index)
    hyb = sub_e[sub_call == "Hybrid_Introgressant"]
    if len(hyb) > 0:
        ax.scatter(hyb["_x"], hyb["_y"], s=44, marker="D", facecolors="none", edgecolors="#D97706", linewidths=1.3, alpha=0.92, zorder=6, label=f"Hybrid Introgressants (n={len(hyb)})")
        ax.legend(loc="lower left", fontsize=8.8, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CBD5E1")
        ttl_a = f"A. Eastern NA Species Richness & Hybrid Hotspots\n(n = {len(sub_e):,} sheets; ~{hex_km} km EPSG:5070 hex cells)"
    else:
        ttl_a = f"A. Eastern NA Species Richness\n(n = {len(sub_e):,} sheets; ~{hex_km} km EPSG:5070 hex cells)"
    ax.set_title(ttl_a, fontsize=10.6, fontweight="bold", loc="left")


def _draw_panel_b_scorecard(ax: Any, master_df: pd.DataFrame) -> Tuple[List[str], List[int]]:
    """Panel B: Visual Monograph Delimitation Scorecard returning ordered species and complex break indices."""
    if len(master_df) == 0:
        ax.axis("off")
        ax.set_title("B. Monograph Delimitation Scorecard", fontsize=11.4, fontweight="bold", loc="left")
        return [], []
    mdf = master_df.copy()
    mdf["_cid"] = mdf.get("leiden_complex_id", pd.Series("", index=mdf.index)).astype(str)
    mdf["_raw_n"] = pd.to_numeric(mdf.get("n_raw_otus", 0), errors="coerce").fillna(0)
    mdf = mdf.sort_values(by=["_cid", "_raw_n"], ascending=[True, False]).reset_index(drop=True)
    sp_order = list(mdf["species_standardized"].astype(str))
    cids = list(mdf["_cid"])
    breaks = [i for i in range(1, len(cids)) if cids[i] != cids[i - 1]]
    has_hyb = bool((pd.to_numeric(mdf.get("n_hybrids_stage2", 0), errors="coerce").fillna(0) > 0).any())
    show_types = (not has_hyb) and ("n_confirmed_type_control" in mdf.columns)

    ax.set_xlim(0.0, 15.85)
    ax.set_ylim(-0.65, len(mdf) + 0.90)
    ax.invert_yaxis()
    ax.axis("off")
    cols_x = [
        (0.06, "Species [Complex]", "left"), (4.20, "Clean", "right"), (5.45, "Misid%", "right"),
        (6.45, "Types" if show_types else "Hyb", "right"), (7.90, "K* (Full\u2192Thin)", "center"),
        (9.75, "gdi", "right"), (10.15, "2n / Ploidy", "left"), (12.00, "Monograph Verdict", "left"),
    ]
    for cx, hdr, ha in cols_x:
        ax.text(cx, -0.35, hdr, fontsize=8.8, fontweight="bold", color="#0F172A", ha=ha, va="center")
    ax.plot([0.0, 15.85], [-0.02, -0.02], color="#334155", lw=1.1)
    for bi in breaks:
        ax.plot([0.0, 15.85], [float(bi) - 0.05, float(bi) - 0.05], color="#94A3B8", lw=0.75, ls="--")

    def _clean_cell(val: Any, fallback: str = "\u00b7") -> str:
        s = "" if (val is None or pd.isna(val)) else str(val).strip()
        return fallback if (not s or s.lower() in {"nan", "none", "na", "null"}) else s

    for i, r in mdf.iterrows():
        y = float(i) + 0.44
        if i % 2 == 1:
            ax.axhspan(y - 0.46, y + 0.46, color="#F8FAFC", zorder=0)
        sp_name = str(r["species_standardized"])
        tx_col, tx_mk = get_fixed_taxon_style_py(sp_name)
        ax.scatter([0.16], [y], s=40, marker=tx_mk, facecolors="none", edgecolors=tx_col, linewidths=1.35, zorder=4)
        cid_s = _clean_cell(r.get("leiden_complex_id"), "")
        sp_lbl = format_icn_taxon_mathtext(sp_name, abbreviate_genus=True) + (f" [C{cid_s}]" if cid_s else "")
        n_cln = int(pd.to_numeric(r.get("n_purified_intraspecific_otus", r.get("n_raw_otus", 0)), errors="coerce") or 0)
        mis_p = _clean_cell(r.get("pct_misid_purged"), "0.0")
        c4_v = int(pd.to_numeric(r.get("n_confirmed_type_control" if show_types else "n_hybrids_stage2", 0), errors="coerce") or 0)
        opt_k = _clean_cell(r.get("intraspecific_optimal_k"), "\u00b7")
        thin_k = _clean_cell(r.get("thinned_optimal_k"), opt_k)
        k_disp = f"{opt_k}\u2192{thin_k}" if (opt_k not in {"\u00b7", ""} and thin_k not in {"\u00b7", ""} and opt_k != thin_k) else opt_k
        k_persists = thin_k not in {"1", "\u00b7", "N/A", ""}
        gdi_num = pd.to_numeric(r.get("median_coalescent_gdi"), errors="coerce")
        gdi_s = f"{float(gdi_num):.3f}" if pd.notna(gdi_num) and np.isfinite(float(gdi_num)) else "\u00b7"
        cyto_s = _clean_cell(r.get("reported_cytotypes"), "\u00b7")[:14]
        verd = str(r.get("primary_verdict", "")).strip()
        v_col = _VERDICT_COLORS.get(verd, "#334155")
        v_short = (
            verd.replace("Single cohesive evolutionary lineage", "Cohesive Species")
            .replace("Candidate species elevation/resurrection (Stage 6B)", "Species Elevation")
            .replace("Confirmed infraspecific varieties + allopatric disjunction", "Confirmed Varieties + Disjunct")
            .replace("Confirmed infraspecific varieties (Stage 6B)", "Confirmed Varieties")
            .replace("Low_N_Regional_Endemic_Dossier", "Regional Endemic (Low N)")
            .replace("Low_N_Nothotaxon_Dossier", "Hybrid Nothotaxon (Low N)")
            .replace("Recognized varieties retained (pending additional evidence)", "Varieties Retained (Pending)")
            .replace("Intraspecific ecotypic substructure + allopatric disjunction", "Ecotypic + Disjunct")
            .replace("Intraspecific ecotypic substructure detected", "Ecotypic Substructure")
            .replace("Edaphic ecotypic substructure + allopatric disjunction (pending genomic test)", "Edaphic + Disjunct (Pending DNA)")
            .replace("Allopatric disjunction (morphologically undifferentiated)", "Allopatric Disjunction")
            .replace("Edaphic variation detected (pending genomic test)", "Edaphic (Pending DNA)")
            .replace("Facultative edaphic breadth (organismally cohesive, K = 1)", "Facultative Edaphic Breadth (K=1)")
            .replace("Candidate cryptic lineage detected", "Cryptic Candidate")
            .replace("Genus baseline only (intraspecific sweep skipped)", "Baseline Only")
            .replace("_", " ")
        )
        ax.text(0.42, y, sp_lbl, fontsize=8.8, ha="left", va="center", color="#0F172A")
        ax.text(4.20, y, f"{n_cln:,}", fontsize=8.6, ha="right", va="center", color="#1E293B")
        ax.text(5.45, y, f"{float(mis_p):.1f}%" if mis_p.replace(".", "", 1).isdigit() else mis_p, fontsize=8.6, ha="right", va="center", color="#B45309" if (mis_p.replace(".", "", 1).isdigit() and float(mis_p) >= 10.0) else "#334155")
        ax.text(6.45, y, str(c4_v) if c4_v > 0 else "\u00b7", fontsize=8.6, fontweight="bold" if (show_types and c4_v > 0) else "normal", ha="right", va="center", color="#0F766E" if (show_types and c4_v > 0) else ("#94A3B8" if c4_v == 0 else "#1E293B"))
        ax.text(7.90, y, k_disp, fontsize=8.6, fontweight="bold", ha="center", va="center", color="#882255" if k_persists else ("#B45309" if "\u2192" in k_disp else "#334155"))
        ax.text(9.75, y, gdi_s, fontsize=8.5, ha="right", va="center", color="#1E293B" if gdi_s != "\u00b7" else "#94A3B8")
        ax.text(10.15, y, cyto_s, fontsize=8.2, ha="left", va="center", color="#475569" if cyto_s != "\u00b7" else "#94A3B8")
        ax.text(12.00, y, v_short, fontsize=8.1, fontweight="bold", ha="left", va="center", color="white", bbox=dict(boxstyle="round,pad=0.20", fc=v_col, ec="none", alpha=0.95))
    ax.text(0.06, float(len(mdf)) + 0.48, "Note: K* = Full \u2192 15 km thinned morphotypes (wine = K \u2265 2 persists; amber = resolves to K = 1); left markers match locked monograph taxon palette.", fontsize=8.1, color="#475569", ha="left", va="center")
    ax.set_title(f"B. Integrative Monograph Delimitation Scorecard ({len(mdf)} Qualifying Species)", fontsize=11.4, fontweight="bold", loc="left")
    return sp_order, breaks


def _draw_panel_c_visual_field_key(ax: Any, g2_df: pd.DataFrame, sp_order: Sequence[str], complex_breaks: Sequence[int]) -> None:
    """Panel C: Z-scored Multi-Organ Visual Field Key with hatched NaN cells and complex dividers."""
    from matplotlib.patches import Rectangle

    sp_col = "species_standardized" if "species_standardized" in g2_df.columns else None
    if len(g2_df) == 0 or sp_col is None:
        ax.text(0.5, 0.5, "G2 multi-organ traits unavailable\nfor visual field key", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("C. Multi-Organ Diagnostic Character Matrix (Visual Field Key)", fontsize=11.4, fontweight="bold", loc="left")
        return

    g2_c = g2_df[g2_df[sp_col].fillna("").astype(str).str.strip().str.lower() != "packera sp. nov."].copy()
    has_lith_c = "sgmc_lithology_class" in g2_c.columns
    if has_lith_c:
        l_norm = g2_c["sgmc_lithology_class"].fillna("").astype(str).str.strip().str.lower().str.replace(" ", "_", regex=False)
        mapped_m = ~l_norm.isin(_INVALID_LITH_SET)
        g2_c["_sgmc_azonal_pct"] = np.where(mapped_m, np.where(l_norm.isin(_AZONAL_LITH_SET), 100.0, 0.0), np.nan)
    avail_specs = [sp for sp in _FIELD_KEY_SPECS if sp[0] in g2_c.columns and pd.to_numeric(g2_c[sp[0]], errors="coerce").notna().sum() >= 10]
    if not avail_specs:
        ax.text(0.5, 0.5, "No diagnostic multi-organ trait columns populated", ha="center", va="center", transform=ax.transAxes, fontsize=10.2, color="#64748B")
        ax.set_title("C. Multi-Organ Diagnostic Character Matrix", fontsize=11.4, fontweight="bold", loc="left")
        return

    taxa_all = [s for s in sp_order if (g2_c[sp_col] == s).any()] or sorted(g2_c[sp_col].dropna().astype(str).unique())
    raw_mat = np.full((len(taxa_all), len(avail_specs)), np.nan, dtype=float)
    z_mat = np.full_like(raw_mat, np.nan)
    for j, (col_nm, _, _) in enumerate(avail_specs):
        v_all = pd.to_numeric(g2_c[col_nm], errors="coerce")
        for i, sp in enumerate(taxa_all):
            vals = v_all[g2_c[sp_col] == sp].dropna().to_numpy(dtype=float)
            if col_nm == "_sgmc_azonal_pct":
                if len(vals) >= 3:
                    raw_mat[i, j] = float(np.nanmean(vals))
            elif len(vals) >= 2:
                raw_mat[i, j] = float(np.nanmedian(vals))
        col_fin = raw_mat[:, j]
        if np.sum(np.isfinite(col_fin)) >= 2 and float(np.nanstd(col_fin)) > 1e-8:
            z_mat[:, j] = np.clip((col_fin - float(np.nanmean(col_fin))) / float(np.nanstd(col_fin)), -2.2, 2.2)

    cmap_use = ax.imshow(np.ma.masked_invalid(z_mat), cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    cb = ax.figure.colorbar(cmap_use, ax=ax, fraction=0.018, pad=0.010)
    cb.set_label("Standardized Trait Z-Score", fontsize=9.6, fontweight="bold")
    cb.ax.tick_params(labelsize=9.0)

    for i in range(len(taxa_all)):
        for j, (col_nm, _, fmt_s) in enumerate(avail_specs):
            rv, zv = raw_mat[i, j], z_mat[i, j]
            if np.isfinite(rv):
                cell_txt = fmt_s.format(rv)
                if cell_txt in {"-0.0", "-0.00"}:
                    cell_txt = cell_txt[1:]
                txt_col = "white" if (np.isfinite(zv) and abs(zv) > 1.25) else "#0F172A"
                ax.text(j, i, cell_txt, ha="center", va="center", fontsize=8.4, color=txt_col, fontweight="bold" if (np.isfinite(zv) and abs(zv) > 1.25) else "normal")
            else:
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, facecolor="#F1F5F9", edgecolor="#CBD5E1", hatch="///", lw=0.5))
                ax.text(j, i, "N/A", ha="center", va="center", fontsize=7.6, color="#64748B")

    for bi in complex_breaks:
        if 0 < bi < len(taxa_all):
            ax.axhline(float(bi) - 0.5, color="#1E293B", lw=1.5, zorder=5)

    ax.set_xticks(np.arange(len(avail_specs)))
    ax.set_xticklabels([s[1] for s in avail_specs], fontsize=8.2, fontweight="bold", color="#0F172A")
    ax.set_yticks(np.arange(len(taxa_all)))
    ax.set_yticklabels([format_icn_taxon_mathtext(s, abbreviate_genus=True) for s in taxa_all], fontsize=9.4, color="#0F172A")
    ax.set_xticks(np.arange(-0.5, len(avail_specs), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(taxa_all), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    for sp_edge in ax.spines.values():
        sp_edge.set_visible(False)
    n_red_s = int(g2_c["is_sensitive_locality"].apply(_parse_bool_val).sum()) if "is_sensitive_locality" in g2_c.columns else 0
    red_note = f"; {n_red_s} SERNEC sensitive localities redacted" if n_red_s > 0 else ""
    ax.set_title(f"C. Multi-Organ Diagnostic Character Matrix (Cell = Median / SGMC Azonal %, Fill = Z-Score, Hatched = N/A{red_note})", fontsize=11.0, fontweight="bold", loc="left")


def render_monograph_eastern_na_synthesis_png(
    parent_dir: Path, master_rows: Sequence[Dict[str, Any]], g2_run_id: Optional[str] = None,
    out_png: Optional[Path] = None, dpi: int = 300,
) -> Optional[Path]:
    """Render Phase C master monograph plate (`Figure_Monograph_Eastern_NA_Synthesis.png`) at 300 DPI."""
    if os.environ.get("PLANTMATICS_SKIP_FIGURES") == "1" or os.environ.get("PLANTMATICS_SKIP_FIGURES") == "1":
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
    fig = plt.figure(figsize=(16.6, max(11.6, 8.2 + 0.30 * n_sp)), dpi=int(dpi), layout="constrained")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.14, 1.04], width_ratios=[0.96, 1.48])
    _draw_panel_a_richness_map(fig.add_subplot(gs[0, 0]), g2_df)
    sp_ord, c_breaks = _draw_panel_b_scorecard(fig.add_subplot(gs[0, 1]), master_df)
    _draw_panel_c_visual_field_key(fig.add_subplot(gs[1, :]), g2_df, sp_ord, c_breaks)

    fig.suptitle(f"Eastern North American $\\mathbfit{{Packera}}$ Monograph: Integrative Delimitation, Richness & Multi-Organ Field Key ({n_sp} Species)", fontsize=13.2, fontweight="bold")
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
