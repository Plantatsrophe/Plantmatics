#!/usr/bin/env python3
"""
Multi-species and adaptive single-species panel renderers for Plate 02B
(`fig02b_segmentation_qc_and_phenophase.png`). All palettes strictly follow
Okabe-Ito / Paul Tol CVD-safe colors and lock species glyphs via
`taxon_palette_registry.json`.
"""

from __future__ import annotations

from typing import Any, List, Optional, Tuple

import numpy as np
import pandas as pd

from plantmatics.figures.shared.taxon_palette_py import get_fixed_taxon_style_py
from plantmatics.figures.vision_plates.step02_fig_style_assets import _parse_bool_val, format_icn_taxon_mathtext

_QC_BUCKETS: Tuple[Tuple[str, str], ...] = (
    ("EFA/LM3 Pass", "#009E73"),
    ("Degraded / Torn / Clumped", "#D55E00"),
    ("Folded / Creased", "#56B4E9"),
    ("Paper / Tape Bleed", "#CC79A7"),
    ("Micro / Low-Res / Other", "#94A3B8"),
)
_PHENO_CATS: Tuple[Tuple[str, str], ...] = (
    ("Anthesis", "#E69F00"),
    ("Bud", "#56B4E9"),
    ("Fruiting", "#009E73"),
    ("Sterile / Senescent", "#94A3B8"),
)
_SCALE_CATS: Tuple[Tuple[str, str], ...] = (
    ("Ruler-Calibrated (mm)", "#0072B2"),
    ("MP-Estimated (mm masked)", "#E69F00"),
    ("Uncalibrated (px)", "#CBD5E1"),
)
_MONTH_ABBR: Tuple[str, ...] = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")


def style_open_ax(ax: Any, grid_axis: str = "x", labelsize: float = 9.0) -> None:
    """Apply journal open-spine styling and recessed dotted gridlines."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#475569")
        ax.spines[side].set_linewidth(0.85)
    ax.tick_params(labelsize=labelsize, colors="#1E293B")
    ax.grid(True, axis=grid_axis, linestyle=":", lw=0.55, color="#CBD5E1", alpha=0.85)
    ax.set_axisbelow(True)


def set_panel_header(
    ax: Any,
    title: str,
    subtitle: str = "",
    *,
    title_size: float = 11.0,
    subtitle_size: float = 8.6,
    pad_sub: float = 16.0,
    pad_plain: float = 7.0,
    sub_y: float = 1.015,
) -> None:
    """Render bold left-aligned panel title with a subtle regular-weight subtitle beneath."""
    ax.set_title(title, fontsize=title_size, fontweight="bold", color="#0F172A", loc="left", pad=pad_sub if subtitle else pad_plain)
    if subtitle:
        ax.text(0.0, sub_y, subtitle, transform=ax.transAxes, fontsize=subtitle_size, color="#475569", ha="left", va="bottom")


def set_panel_hdr_with_legend(ax: Any, title: str, subtitle: str, leg_rows: int = 1, ncol: int = 3, handles: Any = None) -> None:
    """Place collision-free horizontal legend, muted subtitle, and bold title using point offsets."""
    from matplotlib.transforms import offset_copy

    eff_rows = leg_rows
    if leg_rows > 0:
        h_list = handles if handles is not None else ax.get_legend_handles_labels()[0]
        eff_rows = max(1, int(np.ceil(len(h_list) / float(max(1, ncol))))) if h_list else 0
    leg_h_pt = 15.0 if eff_rows == 1 else (28.0 if eff_rows == 2 else 0.0)
    if eff_rows > 0:
        kw = dict(loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=ncol, fontsize=8.2, frameon=False, handlelength=1.2, columnspacing=1.0, handletextpad=0.4)
        if handles is not None:
            ax.legend(handles=handles, **kw)
        else:
            ax.legend(**kw)
    if subtitle:
        tr = offset_copy(ax.transAxes, fig=ax.figure, y=leg_h_pt + 4.0, units="points")
        ax.text(0.0, 1.0, subtitle, transform=tr, fontsize=8.6, color="#475569", ha="left", va="bottom")
        ax.set_title(title, fontsize=11.0, fontweight="bold", color="#0F172A", loc="left", pad=leg_h_pt + 18.0)
    else:
        ax.set_title(title, fontsize=11.0, fontweight="bold", color="#0F172A", loc="left", pad=leg_h_pt + 6.0)


def classify_scale_source(df: pd.DataFrame) -> pd.Series:
    """Classify each leaf row into mutually exclusive calibration categories."""
    sc_raw = df.get("scale_source", pd.Series("", index=df.index)).fillna("").astype(str).str.strip().str.lower()
    cal_b = df["is_calibrated_mm"].apply(_parse_bool_val) if "is_calibrated_mm" in df.columns else pd.Series(False, index=df.index)
    is_mp = (sc_raw == "tick_lattice_unboxed") | ((~cal_b) & sc_raw.str.contains("lattice|mp_estimated|predicted_from_megapixels", regex=True))
    is_rul = (cal_b & (~is_mp)) | sc_raw.isin({"measured_from_ruler", "measured_from_fieldprism", "ruler_calibrated", "manual_landmark_calibrated"})
    return pd.Series(np.where(is_rul, _SCALE_CATS[0][0], np.where(is_mp, _SCALE_CATS[1][0], _SCALE_CATS[2][0])), index=df.index)


def classify_leaf_qc_bucket(df: pd.DataFrame) -> pd.Series:
    """Classify every leaf into strictly mutually exclusive QC outcome buckets (sums to 100%)."""
    qcr = df.get("qc_flag_reason", pd.Series("PASS", index=df.index)).fillna("PASS").astype(str).str.strip().str.upper()
    eqc = df["efa_qc_pass"].apply(lambda v: _parse_bool_val(v, default=True)) if "efa_qc_pass" in df.columns else pd.Series(True, index=df.index)
    m_pass = eqc.to_numpy(bool) & qcr.isin({"", "PASS", "OK", "NONE", "NA", "NAN"}).to_numpy(bool)
    m_deg = (~m_pass) & qcr.str.contains("DEGRADED|TATTER|ROUGH|BROKEN|TEAR|CLUMP|ASYM", regex=True).to_numpy(bool)
    m_fold = (~m_pass) & (~m_deg) & qcr.str.contains("FOLD|CREASE|MIDVEIN|CURV", regex=True).to_numpy(bool)
    m_tape = (~m_pass) & (~m_deg) & (~m_fold) & qcr.str.contains("PAPER|TAPE|BLEED|WHITE", regex=True).to_numpy(bool)
    out = np.select([m_pass, m_deg, m_fold, m_tape], [b[0] for b in _QC_BUCKETS[:4]], default=_QC_BUCKETS[4][0])
    return pd.Series(out, index=df.index)


def classify_pheno_state(pheno_df: Optional[pd.DataFrame], df: pd.DataFrame, active_taxa: List[str]) -> pd.DataFrame:
    """Standardize plant-individual phenological states and map species cleanly."""
    if pheno_df is None or len(pheno_df) == 0:
        return pd.DataFrame()
    ph = pheno_df.copy()
    st_col = next((c for c in ("voucher_phenological_state", "phenological_state", "pheno_state") if c in ph.columns), None)
    if st_col is None:
        return pd.DataFrame()
    if "catalogNumber" in ph.columns:
        ph["cat_clean"] = ph["catalogNumber"].astype(str).str.strip()
        if "species_clean" not in ph.columns:
            ph["species_clean"] = ph["cat_clean"].map(dict(zip(df["cat_clean"], df["species_clean"])))
    if "species_clean" not in ph.columns:
        return pd.DataFrame()
    ph = ph[ph["species_clean"].isin(active_taxa)].copy()
    if len(ph) == 0:
        return ph
    s = ph[st_col].fillna("").astype(str).str.strip().str.lower()
    m_ant = s.str.contains("anthesis|flower|bloom", regex=True).to_numpy(bool)
    m_bud = (~m_ant) & s.str.contains("bud", regex=True).to_numpy(bool)
    m_frt = (~m_ant) & (~m_bud) & s.str.contains("fruit|pappus", regex=True).to_numpy(bool)
    ph["_pheno_cat"] = np.select([m_ant, m_bud, m_frt], [c[0] for c in _PHENO_CATS[:3]], default=_PHENO_CATS[3][0])
    return ph


def _draw_taxon_glyphs(ax: Any, taxa: List[str]) -> None:
    """Draw each taxon's locked CVD-safe hollow glyph beside its y-axis label."""
    for idx_t, tx in enumerate(taxa):
        col, mk = get_fixed_taxon_style_py(tx)
        ax.scatter([-0.028], [idx_t], transform=ax.get_yaxis_transform(), s=36, marker=mk, facecolors="none", edgecolors=col, linewidths=1.6, clip_on=False, zorder=6)
    ax.tick_params(axis="y", pad=17)


def render_multispecies_plate02b(
    fig: Any, df: pd.DataFrame, active_taxa: List[str], failed_df: Optional[pd.DataFrame], pheno_df: Optional[pd.DataFrame],
) -> None:
    """Render 2x2 multi-species QC, scale calibration, organ yield, and phenophase plate."""
    from matplotlib.gridspec import GridSpec
    from matplotlib.ticker import FuncFormatter

    gs = GridSpec(2, 2, figure=fig, left=0.145, right=0.98, top=0.895, bottom=0.055, wspace=0.34, hspace=0.30)
    ax_a, ax_b, ax_c, ax_d = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    y_pos = np.arange(len(active_taxa))
    sp_lbls = [format_icn_taxon_mathtext(tx, abbreviate_genus=(len(active_taxa) > 4)) for tx in active_taxa]
    sp_totals = np.array([max(1, int((df["species_clean"] == tx).sum())) for tx in active_taxa], dtype=float)

    # Panel A: Ruler Scale Calibration Coverage
    sc_ser = classify_scale_source(df)
    ct_sc = pd.crosstab(df["species_clean"], sc_ser).reindex(index=active_taxa, fill_value=0)
    left_a = np.zeros(len(active_taxa), dtype=float)
    for lbl_s, col_s in _SCALE_CATS:
        vals = 100.0 * ct_sc[lbl_s].to_numpy(float) / sp_totals if lbl_s in ct_sc.columns else np.zeros(len(active_taxa))
        if vals.sum() > 0 or lbl_s == _SCALE_CATS[0][0]:
            ax_a.barh(y_pos, vals, left=left_a, height=0.66, color=col_s, edgecolor="white", linewidth=0.35, alpha=0.95, label=lbl_s)
            left_a += vals
    for i, tot in enumerate(sp_totals):
        ax_a.text(101.6, i, f"n = {int(tot):,}", va="center", ha="left", fontsize=8.4, color="#1E293B")
    ax_a.set_yticks(y_pos); ax_a.set_yticklabels(sp_lbls, fontsize=9.0); _draw_taxon_glyphs(ax_a, active_taxa)
    ax_a.set_xlim(0.0, 125.0); ax_a.set_xticks([0, 25, 50, 75, 100]); ax_a.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_a.set_xlabel("Extracted Leaf Share (%)", fontsize=10.0, fontweight="bold", color="#1E293B")
    ax_a.invert_yaxis(); style_open_ax(ax_a, "x")
    n_cal = int((sc_ser == _SCALE_CATS[0][0]).sum())
    n_fail = len(failed_df) if failed_df is not None else 0
    set_panel_hdr_with_legend(ax_a, "A. Ruler Scale Calibration Coverage", f"{n_cal:,} / {len(df):,} ruler-calibrated ({100.0 * n_cal / len(df):.1f}%) | Failed sheets: {n_fail:,}", leg_rows=2, ncol=2)

    # Panel B: Basal Rosette vs. Cauline Stem Leaf Yield
    b_cnts = np.array([int(((df["species_clean"] == tx) & (df["zone_clean"] == "basal")).sum()) for tx in active_taxa], dtype=int)
    c_cnts = np.array([int(((df["species_clean"] == tx) & (df["zone_clean"] == "cauline")).sum()) for tx in active_taxa], dtype=int)
    ax_b.barh(y_pos - 0.18, b_cnts, height=0.34, color="#0072B2", edgecolor="white", linewidth=0.3, alpha=0.92, label="Basal Rosette")
    ax_b.barh(y_pos + 0.18, c_cnts, height=0.34, color="#009E73", edgecolor="white", linewidth=0.3, alpha=0.92, label="Cauline Stem")
    max_cnt = max(1, int(b_cnts.max()), int(c_cnts.max()))
    pos_vals = [int(v) for v in list(b_cnts) + list(c_cnts) if v > 0]
    use_symlog = max_cnt >= 250 and (min(pos_vals) if pos_vals else 1) <= 40
    if use_symlog:
        ax_b.set_xscale("symlog", linthresh=10.0)
        ax_b.set_xlim(0.0, max_cnt * 7.5)
        ax_b.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "0" if v == 0 else (f"{int(v // 1000)}k" if v >= 1000 else f"{int(v)}")))
        ax_b.set_xlabel("Extracted Leaf Count (n, symlog scale)", fontsize=10.0, fontweight="bold", color="#1E293B")
    else:
        ax_b.set_xlim(0.0, max_cnt * 1.38)
        ax_b.set_xlabel("Extracted Leaf Count (n)", fontsize=10.0, fontweight="bold", color="#1E293B")
    for i in range(len(active_taxa)):
        mx_i = max(int(b_cnts[i]), int(c_cnts[i]))
        x_txt = (mx_i * 1.18 if mx_i >= 10 else mx_i + 1.5) if use_symlog else (mx_i + 0.02 * max_cnt)
        ax_b.text(x_txt, i, f"{int(b_cnts[i]):,} / {int(c_cnts[i]):,}", va="center", ha="left", fontsize=8.0, color="#334155")
    ax_b.set_yticks(y_pos); ax_b.set_yticklabels(sp_lbls, fontsize=9.0); _draw_taxon_glyphs(ax_b, active_taxa)
    ax_b.invert_yaxis(); style_open_ax(ax_b, "x")
    tot_b, tot_c = int(b_cnts.sum()), int(c_cnts.sum())
    set_panel_hdr_with_legend(ax_b, "B. Basal Rosette vs. Cauline Stem Yield", f"Basal: {tot_b:,} ({100.0 * tot_b / len(df):.1f}%) | Cauline: {tot_c:,} ({100.0 * tot_c / len(df):.1f}%) | Labels = B / C", leg_rows=1, ncol=2)

    # Panel C: Determinate Cyme Phenophase Stratification (Plant Individuals / Ramets)
    ph = classify_pheno_state(pheno_df, df, active_taxa)
    if len(ph) > 0:
        taxa_ph = [tx for tx in active_taxa if (ph["species_clean"] == tx).any()]
        pos_p = np.arange(len(taxa_ph))
        ph_tots = np.array([max(1, int((ph["species_clean"] == tx).sum())) for tx in taxa_ph], dtype=float)
        ct_ph = pd.crosstab(ph["species_clean"], ph["_pheno_cat"]).reindex(index=taxa_ph, fill_value=0)
        left_p = np.zeros(len(taxa_ph), dtype=float)
        for lbl_p, col_p in _PHENO_CATS:
            arr_p = 100.0 * ct_ph[lbl_p].to_numpy(float) / ph_tots if lbl_p in ct_ph.columns else np.zeros(len(taxa_ph))
            if arr_p.sum() > 0:
                ax_c.barh(pos_p, arr_p, left=left_p, height=0.66, color=col_p, edgecolor="white", linewidth=0.35, alpha=0.95, label=lbl_p)
                left_p += arr_p
        for i, cnt in enumerate(ph_tots):
            ax_c.text(101.6, i, f"n = {int(cnt):,}", va="center", ha="left", fontsize=8.4, color="#1E293B")
        ax_c.set_yticks(pos_p); ax_c.set_yticklabels([format_icn_taxon_mathtext(tx, abbreviate_genus=(len(taxa_ph) > 4)) for tx in taxa_ph], fontsize=9.0)
        _draw_taxon_glyphs(ax_c, taxa_ph)
        ax_c.set_xlim(0.0, 124.0); ax_c.set_xticks([0, 25, 50, 75, 100]); ax_c.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
        ax_c.set_xlabel("Plant Individual Proportion (%)", fontsize=10.0, fontweight="bold", color="#1E293B")
        ax_c.invert_yaxis(); style_open_ax(ax_c, "x")
        n_v_ph = int(ph["cat_clean"].nunique()) if "cat_clean" in ph.columns else len(ph)
        set_panel_hdr_with_legend(ax_c, "C. Determinate Cyme Phenophase by Taxon", f"n = {len(ph):,} plant individuals (ramets) across {n_v_ph:,} vouchers", leg_rows=2, ncol=2)
    else:
        ax_c.text(0.5, 0.5, "No capitulum phenology\nrecords in cohort", ha="center", va="center", fontsize=10.0, color="#64748B", transform=ax_c.transAxes)
        ax_c.set(xticks=[], yticks=[]); style_open_ax(ax_c, "x")
        set_panel_hdr_with_legend(ax_c, "C. Determinate Cyme Phenophase by Taxon", "", leg_rows=0)

    # Panel D: Mutually Exclusive 5-Category Leaf QC Outcome Breakdown
    qc_ser = classify_leaf_qc_bucket(df)
    ct_qc = pd.crosstab(df["species_clean"], qc_ser).reindex(index=active_taxa, fill_value=0)
    left_q = np.zeros(len(active_taxa), dtype=float)
    pass_pcts = 100.0 * (ct_qc[_QC_BUCKETS[0][0]].to_numpy(float) if _QC_BUCKETS[0][0] in ct_qc.columns else np.zeros(len(active_taxa))) / sp_totals
    for lbl_q, col_q in _QC_BUCKETS:
        arr_q = 100.0 * ct_qc[lbl_q].to_numpy(float) / sp_totals if lbl_q in ct_qc.columns else np.zeros(len(active_taxa))
        if arr_q.sum() > 0:
            ax_d.barh(y_pos, arr_q, left=left_q, height=0.66, color=col_q, edgecolor="white", linewidth=0.35, alpha=0.95, label=lbl_q)
            left_q += arr_q
    for i, pp in enumerate(pass_pcts):
        ax_d.text(101.6, i, f"{pp:.0f}% pass", va="center", ha="left", fontsize=8.4, color="#1E293B")
    ax_d.set_yticks(y_pos); ax_d.set_yticklabels(sp_lbls, fontsize=9.0); _draw_taxon_glyphs(ax_d, active_taxa)
    ax_d.set_xlim(0.0, 124.0); ax_d.set_xticks([0, 25, 50, 75, 100]); ax_d.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_d.set_xlabel("Segmented Leaf Share (%)", fontsize=10.0, fontweight="bold", color="#1E293B")
    ax_d.invert_yaxis(); style_open_ax(ax_d, "x")
    n_pass = int((qc_ser == _QC_BUCKETS[0][0]).sum())
    set_panel_hdr_with_legend(ax_d, "D. Leaf Segmentation QC Pass vs. Rejection Reasons", f"{n_pass:,} / {len(df):,} leaves pass EFA/LM3 QC ({100.0 * n_pass / len(df):.1f}%)", leg_rows=2, ncol=3)
    fig.suptitle(f"Segmentation QC, Scale Calibration, Organ Yield & Phenophase (N = {len(df):,} leaves, {len(active_taxa)} taxa)", fontsize=13.0, fontweight="bold", color="#0F172A", y=0.975)


def render_singlespecies_plate02b(
    fig: Any, df: pd.DataFrame, active_taxa: List[str], failed_df: Optional[pd.DataFrame],
    pheno_df: Optional[pd.DataFrame], vouchers_df: Optional[pd.DataFrame],
) -> None:
    """Render adaptive 2x2 single-species Plate 02B (Herbaria QC, Leaves/Voucher, Monthly Phenophase, Zone QC)."""
    from matplotlib.gridspec import GridSpec
    from matplotlib.lines import Line2D

    gs = GridSpec(2, 2, figure=fig, left=0.115, right=0.975, top=0.875, bottom=0.075, wspace=0.28, hspace=0.38)
    ax_a, ax_b, ax_c, ax_d = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    v_inst_map, v_month_map = {}, {}
    if vouchers_df is not None and len(vouchers_df) > 0 and "catalogNumber" in vouchers_df.columns:
        v_sub = vouchers_df.drop_duplicates(subset=["catalogNumber"]).copy()
        v_cats = v_sub["catalogNumber"].astype(str).str.strip()
        if "institutionCode" in v_sub.columns:
            v_inst_map = dict(zip(v_cats, v_sub["institutionCode"].fillna("").astype(str).str.strip()))
        m_s = pd.to_numeric(v_sub["month"], errors="coerce") if "month" in v_sub.columns else pd.Series(np.nan, index=v_sub.index)
        if m_s.isna().all() and "eventDate" in v_sub.columns:
            m_s = pd.to_numeric(v_sub["eventDate"].astype(str).str.extract(r"^\d{4}-(\d{2})", expand=False), errors="coerce")
        m_s = m_s.where((m_s >= 1) & (m_s <= 12))
        v_month_map = {c: int(m) for c, m in zip(v_cats, m_s) if pd.notna(m)}

    sc_ser, qc_ser = classify_scale_source(df), classify_leaf_qc_bucket(df)
    n_cal, n_pass = int((sc_ser == _SCALE_CATS[0][0]).sum()), int((qc_ser == _QC_BUCKETS[0][0]).sum())
    n_fail = len(failed_df) if failed_df is not None else 0

    # Panel A: Scale Calibration & QC Pass by Top 12 Contributing Herbaria (fallback: Basal vs Cauline)
    inst_s = df["cat_clean"].map(v_inst_map).fillna("") if v_inst_map else pd.Series("", index=df.index)
    valid_i = ~inst_s.str.lower().isin({"", "nan", "none", "na", "unknown"})
    inst_cnts = inst_s[valid_i].value_counts() if bool(valid_i.any()) else pd.Series(dtype=int)
    if len(inst_cnts) >= 2:
        grp_lbls = list(inst_cnts.head(12).index)
        grp_ser = inst_s
        sub_a_title = f"{n_cal:,} / {len(df):,} ruler-calibrated ({100.0 * n_cal / len(df):.1f}%) | Top {len(grp_lbls)} of {len(inst_cnts)} herbaria"
        ttl_a = "A. Scale Calibration & QC Pass by Herbarium"
    else:
        grp_lbls = [z for z in ("basal", "cauline") if (df["zone_clean"] == z).any()]
        grp_ser = df["zone_clean"]
        sub_a_title = f"{n_cal:,} / {len(df):,} ruler-calibrated ({100.0 * n_cal / len(df):.1f}%) | Failed sheets: {n_fail:,}"
        ttl_a = "A. Scale Calibration & QC Pass by Zone"

    y_a = np.arange(len(grp_lbls))
    g_tots = np.array([max(1, int((grp_ser == g).sum())) for g in grp_lbls], dtype=float)
    ct_a = pd.crosstab(grp_ser, sc_ser).reindex(index=grp_lbls, fill_value=0)
    left_a = np.zeros(len(grp_lbls), dtype=float)
    for lbl_s, col_s in _SCALE_CATS:
        vals = 100.0 * ct_a[lbl_s].to_numpy(float) / g_tots if lbl_s in ct_a.columns else np.zeros(len(grp_lbls))
        if vals.sum() > 0 or lbl_s == _SCALE_CATS[0][0]:
            ax_a.barh(y_a, vals, left=left_a, height=0.64, color=col_s, edgecolor="white", linewidth=0.35, alpha=0.92, label=lbl_s)
            left_a += vals
    qc_by_g = [100.0 * float(((grp_ser == g) & (qc_ser == _QC_BUCKETS[0][0])).sum()) / g_tots[i] for i, g in enumerate(grp_lbls)]
    ax_a.scatter(qc_by_g, y_a, s=46, marker="D", facecolors="white", edgecolors="#0F172A", linewidths=1.4, zorder=5, label="EFA/LM3 Pass %")
    for i, tot in enumerate(g_tots):
        ax_a.text(101.6, i, f"n = {int(tot):,}", va="center", ha="left", fontsize=8.4, color="#1E293B")
    ax_a.set_yticks(y_a); ax_a.set_yticklabels([str(g).title() if g in {"basal", "cauline"} else str(g)[:18] for g in grp_lbls], fontsize=9.1, fontweight="bold" if len(inst_cnts) >= 2 else "normal")
    ax_a.set_xlim(0.0, 125.0); ax_a.set_xticks([0, 25, 50, 75, 100]); ax_a.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax_a.set_xlabel("Extracted Leaf Share (%)", fontsize=10.0, fontweight="bold", color="#1E293B")
    ax_a.invert_yaxis(); style_open_ax(ax_a, "x")
    set_panel_hdr_with_legend(ax_a, ttl_a, sub_a_title, leg_rows=2, ncol=2)

    # Panel B: Basal vs. Cauline Leaf Yield per Voucher Distribution
    b_per_v = df[df["zone_clean"] == "basal"].groupby("cat_clean").size()
    c_per_v = df[df["zone_clean"] == "cauline"].groupby("cat_clean").size()
    bins_x = np.arange(1, 11)
    b_hist = np.array([int((b_per_v == k).sum()) if k < 10 else int((b_per_v >= 10).sum()) for k in bins_x], dtype=float)
    c_hist = np.array([int((c_per_v == k).sum()) if k < 10 else int((c_per_v >= 10).sum()) for k in bins_x], dtype=float)
    ax_b.bar(bins_x - 0.19, b_hist, width=0.36, color="#0072B2", edgecolor="white", linewidth=0.35, alpha=0.92, label=f"Basal Rosette ({int((df['zone_clean'] == 'basal').sum()):,} leaves)")
    ax_b.bar(bins_x + 0.19, c_hist, width=0.36, color="#009E73", edgecolor="white", linewidth=0.35, alpha=0.92, label=f"Cauline Stem ({int((df['zone_clean'] == 'cauline').sum()):,} leaves)")
    ax_b.set_xticks(bins_x); ax_b.set_xticklabels([str(k) if k < 10 else "10+" for k in bins_x])
    ax_b.set_xlabel("Extracted Leaves per Voucher Sheet (n)", fontsize=10.0, fontweight="bold", color="#1E293B")
    ax_b.set_ylabel("Voucher Sheet Count", fontsize=10.0, fontweight="bold", color="#1E293B")
    max_h = max(1.0, float(b_hist.max()), float(c_hist.max()))
    ax_b.set_ylim(0.0, max_h * 1.18)
    n_v_tot = max(1, int(df["cat_clean"].nunique()))
    med_b = float(b_per_v.median()) if len(b_per_v) else 0.0
    med_c = float(c_per_v.median()) if len(c_per_v) else 0.0
    ax_b.text(0.97, 0.94, f"Basal on {len(b_per_v):,}/{n_v_tot:,} sheets (med {med_b:.0f})\nCauline on {len(c_per_v):,}/{n_v_tot:,} sheets (med {med_c:.0f})",
              transform=ax_b.transAxes, ha="right", va="top", fontsize=8.4, color="#0F172A", bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#CBD5E1", alpha=0.94))
    style_open_ax(ax_b, "y")
    set_panel_hdr_with_legend(ax_b, "B. Basal vs. Cauline Organ Yield per Voucher", f"{n_v_tot:,} segmented vouchers | Total: {len(df):,} leaves", leg_rows=1, ncol=2)

    # Panel C: Monthly Seasonal Cyme Phenophase Progression
    ph = classify_pheno_state(pheno_df, df, active_taxa)
    if len(ph) > 0 and v_month_map and "cat_clean" in ph.columns:
        ph["_month"] = ph["cat_clean"].map(v_month_map)
        ph_m = ph[ph["_month"].notna()].copy()
        ph_m["_month"] = ph_m["_month"].astype(int)
    else:
        ph_m = pd.DataFrame()
    if len(ph_m) >= 5 and int(ph_m["_month"].nunique()) >= 2:
        m_counts = ph_m["_month"].value_counts()
        act_months = sorted(int(m) for m, cnt in m_counts.items() if cnt >= 1)
        x_m = np.arange(len(act_months))
        m_tots = np.array([max(1, int((ph_m["_month"] == m).sum())) for m in act_months], dtype=float)
        ct_m = pd.crosstab(ph_m["_month"], ph_m["_pheno_cat"]).reindex(index=act_months, fill_value=0)
        bot_m = np.zeros(len(act_months), dtype=float)
        for lbl_p, col_p in _PHENO_CATS:
            vals = 100.0 * ct_m[lbl_p].to_numpy(float) / m_tots if lbl_p in ct_m.columns else np.zeros(len(act_months))
            if vals.sum() > 0:
                ax_c.bar(x_m, vals, width=0.68, bottom=bot_m, color=col_p, edgecolor="white", linewidth=0.35, alpha=0.95, label=lbl_p)
                bot_m += vals
        for i, cnt in enumerate(m_tots):
            ax_c.text(i, 102.0, f"{int(cnt)}", ha="center", va="bottom", fontsize=8.2, color="#334155")
        ax_c.set_xticks(x_m); ax_c.set_xticklabels([_MONTH_ABBR[m - 1] for m in act_months])
        ax_c.set_ylim(0.0, 114.0); ax_c.set_yticks([0, 25, 50, 75, 100]); ax_c.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
        ax_c.set_xlabel("Collection Month (n ramets above bars)", fontsize=10.0, fontweight="bold", color="#1E293B")
        ax_c.set_ylabel("Plant Individual Share (%)", fontsize=10.0, fontweight="bold", color="#1E293B")
        style_open_ax(ax_c, "y")
        set_panel_hdr_with_legend(ax_c, "C. Seasonal Cyme Phenophase Progression", f"n = {len(ph_m):,} dated plant individuals across {int(ph_m['cat_clean'].nunique()):,} vouchers", leg_rows=2, ncol=2)
    elif len(ph) > 0:
        cnts_ph = [int((ph["_pheno_cat"] == c[0]).sum()) for c in _PHENO_CATS]
        y_ph = np.arange(len(_PHENO_CATS))
        ax_c.barh(y_ph, cnts_ph, height=0.60, color=[c[1] for c in _PHENO_CATS], edgecolor="white", linewidth=0.35)
        mx_p = max(1, max(cnts_ph))
        for i, cnt in enumerate(cnts_ph):
            ax_c.text(cnt + 0.02 * mx_p, i, f"{cnt:,} ({100.0 * cnt / len(ph):.1f}%)", va="center", ha="left", fontsize=8.6, color="#1E293B")
        ax_c.set_yticks(y_ph); ax_c.set_yticklabels([c[0] for c in _PHENO_CATS], fontsize=9.2)
        ax_c.set_xlim(0.0, mx_p * 1.30); ax_c.set_xlabel("Plant Individual Count (n)", fontsize=10.0, fontweight="bold", color="#1E293B")
        ax_c.invert_yaxis(); style_open_ax(ax_c, "x")
        set_panel_hdr_with_legend(ax_c, "C. Determinate Cyme Phenophase Summary", f"n = {len(ph):,} plant individuals", leg_rows=0)
    else:
        ax_c.text(0.5, 0.5, "No capitulum phenology\nrecords in cohort", ha="center", va="center", fontsize=10.0, color="#64748B", transform=ax_c.transAxes)
        ax_c.set(xticks=[], yticks=[]); style_open_ax(ax_c, "x")
        set_panel_hdr_with_legend(ax_c, "C. Seasonal Cyme Phenophase Progression", "", leg_rows=0)

    # Panel D: Exact Leaf QC Outcomes Stacked by Basal Rosette vs. Cauline Stem
    b_qc = np.array([int(((qc_ser == b[0]) & (df["zone_clean"] == "basal")).sum()) for b in _QC_BUCKETS], dtype=float)
    c_qc = np.array([int(((qc_ser == b[0]) & (df["zone_clean"] == "cauline")).sum()) for b in _QC_BUCKETS], dtype=float)
    tot_qc = b_qc + c_qc
    y_d = np.arange(len(_QC_BUCKETS))
    ax_d.barh(y_d, b_qc, height=0.62, color="#0072B2", edgecolor="white", linewidth=0.35, alpha=0.92, label="Basal Rosette")
    ax_d.barh(y_d, c_qc, left=b_qc, height=0.62, color="#009E73", edgecolor="white", linewidth=0.35, alpha=0.92, label="Cauline Stem")
    mx_q = max(1.0, float(tot_qc.max()))
    for i, cnt in enumerate(tot_qc):
        ax_d.text(cnt + 0.018 * mx_q, i, f"{int(cnt):,} ({100.0 * cnt / len(df):.1f}%)", va="center", ha="left", fontsize=8.6, color="#1E293B")
    ax_d.set_yticks(y_d); ax_d.set_yticklabels([b[0] for b in _QC_BUCKETS], fontsize=9.1)
    ax_d.set_xlim(0.0, mx_q * 1.32); ax_d.set_xlabel("Segmented Leaf Count (n)", fontsize=10.0, fontweight="bold", color="#1E293B")
    ax_d.invert_yaxis(); style_open_ax(ax_d, "x")
    set_panel_hdr_with_legend(ax_d, "D. Leaf QC Retention & Rejection by Zone", f"{n_pass:,} / {len(df):,} leaves pass EFA/LM3 QC ({100.0 * n_pass / len(df):.1f}%)", leg_rows=1, ncol=2)

    if len(active_taxa) == 1:
        sup = f"{format_icn_taxon_mathtext(active_taxa[0], abbreviate_genus=False)}: Segmentation QC, Scale Calibration, Organ Yield & Phenophase (n = {len(df):,} leaves)"
    else:
        sup = f"Segmentation QC, Scale Calibration, Organ Yield & Phenophase (n = {len(df):,} leaves, {len(active_taxa)} taxa)"
    fig.suptitle(sup, fontsize=12.8, fontweight="bold", color="#0F172A", y=0.975)


__all__ = [
    "classify_leaf_qc_bucket", "classify_pheno_state", "classify_scale_source",
    "render_multispecies_plate02b", "render_singlespecies_plate02b",
]
