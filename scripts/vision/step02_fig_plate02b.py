#!/usr/bin/env python3
"""
Step 02 Plate 02B (`fig02b_segmentation_qc_and_phenophase.png`, clean 2x2 QC,
scale calibration, organ yield, and phenophase audit), Plate 02C dispatch,
capped whole-sheet overlay dispatch, and top-level Step 02 figure orchestration.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_fig_plate02a import (
    _resolve_atomic_fig_saver,
    prepare_step02_figure_context,
    render_plate02a_and_ect_cache,
)
from scripts.vision.step02_fig_plate02c import render_plate02c_multiorgan_anatomy
from scripts.vision.step02_fig_sheet_overlays import export_lm3_sheet_diagnostic_overlays
from scripts.vision.step02_fig_style_assets import (
    _parse_bool_val,
    _resolve_facade_hook,
    format_icn_taxon_mathtext,
)

logger = logging.getLogger("SegmentAndExtract")
_ORIG_EXPORT_SHEET_OVERLAYS = export_lm3_sheet_diagnostic_overlays


def render_plate02b_qc_and_phenophase(
    ctx: Dict[str, Any],
    failed_df: pd.DataFrame,
    repro_df: pd.DataFrame,
    pheno_df: pd.DataFrame,
    out_dir: Path,
    save_fig_fn: Optional[Any] = None,
) -> Path:
    """Render clean 2x2 Plate 02B (`fig02b_segmentation_qc_and_phenophase.png`) at 300 DPI."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    df: pd.DataFrame = ctx["df"]
    active_taxa: List[str] = sorted(ctx["active_taxa"], key=lambda tx: int((df["species_clean"] == tx).sum()), reverse=True)
    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()

    extra_h = max(0.0, 0.22 * max(0, len(active_taxa) - 8))
    fig_b = plt.figure(figsize=(14.2, min(15.2, 10.2 + extra_h)), dpi=300, layout="constrained")
    gs_b = GridSpec(2, 2, figure=fig_b)
    ax_qc = fig_b.add_subplot(gs_b[0, 0])
    ax_yield = fig_b.add_subplot(gs_b[0, 1])
    ax_pheno = fig_b.add_subplot(gs_b[1, 0])
    ax_flags = fig_b.add_subplot(gs_b[1, 1])

    # Panel A: Ruler Calibration & Clean LM3 Gate Yield
    y_pos = np.arange(len(active_taxa))
    pct_ruler, pct_unboxed, pct_uncal, qc_pass_pct, counts_lbl = [], [], [], [], []
    for tx in active_taxa:
        sub_tx = df[df["species_clean"] == tx]
        n_t = max(1, len(sub_tx))
        sc_raw = sub_tx.get("scale_source", pd.Series("", index=sub_tx.index)).astype(str).str.strip().str.lower()
        cal_b = sub_tx["is_calibrated_mm"].apply(_parse_bool_val) if "is_calibrated_mm" in sub_tx.columns else pd.Series(False, index=sub_tx.index)
        is_unboxed = (sc_raw == "tick_lattice_unboxed") | ((~cal_b) & sc_raw.str.contains("lattice|mp_estimated|predicted_from_megapixels", regex=True))
        is_rul = (cal_b & (~is_unboxed)) | sc_raw.isin({"measured_from_ruler", "measured_from_fieldprism", "ruler_calibrated"})
        is_unc = ~(is_rul | is_unboxed)
        pct_ruler.append(100.0 * float(is_rul.sum()) / n_t)
        pct_unboxed.append(100.0 * float(is_unboxed.sum()) / n_t)
        pct_uncal.append(100.0 * float(is_unc.sum()) / n_t)
        eqc_tx = sub_tx["efa_qc_pass"].apply(lambda v: _parse_bool_val(v, default=True)) if "efa_qc_pass" in sub_tx.columns else sub_tx["exemplar_ok"]
        qc_pass_pct.append(100.0 * float(eqc_tx.sum()) / n_t)
        counts_lbl.append(f"{format_icn_taxon_mathtext(tx, abbreviate_genus=(len(active_taxa) > 4))} (n={len(sub_tx):,})")

    b1, b2, b3 = np.array(pct_ruler), np.array(pct_unboxed), np.array(pct_uncal)
    ax_qc.barh(y_pos, b1, height=0.62, color="#0072B2", alpha=0.86, label="Ruler / FieldPrism (mm)")
    ax_qc.barh(y_pos, b2, left=b1, height=0.62, color="#E69F00", alpha=0.86, label="Unboxed Tick-Lattice (mm masked)")
    ax_qc.barh(y_pos, b3, left=b1 + b2, height=0.62, color="#d1d5db", alpha=0.90, label="Uncalibrated (px)")
    ax_qc.scatter(qc_pass_pct, y_pos, s=50, marker="D", facecolors="white", edgecolors="#111827", linewidths=1.35, zorder=5, label="Clean EFA/LM3 QC %")
    ax_qc.set_yticks(y_pos)
    ax_qc.set_xlim(-3.8, 108.5)
    ax_qc.set_xlabel("Percentage of Extracted Leaves (%)", fontsize=10.4, fontweight="bold")
    ax_qc.set_yticklabels(counts_lbl, fontsize=9.2)
    ax_qc.tick_params(axis="x", labelsize=9.4)
    ax_qc.invert_yaxis()
    n_fail_sheets = len(failed_df) if failed_df is not None else 0
    ax_qc.set_title(f"A. Ruler Calibration & Clean LM3 Gate Yield (Failed Sheets: {n_fail_sheets})", fontsize=11.2, fontweight="bold", loc="left", pad=36)
    ax_qc.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8, frameon=False)
    ax_qc.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)

    # Panel B: Basal Rosette vs. Cauline Stem Leaf Yield (symlog scale for rare vs. abundant taxa)
    b_cnts = [int(((df["species_clean"] == tx) & (df["zone_clean"] == "basal")).sum()) for tx in active_taxa]
    c_cnts = [int(((df["species_clean"] == tx) & (df["zone_clean"] == "cauline")).sum()) for tx in active_taxa]
    ax_yield.barh(y_pos - 0.17, b_cnts, height=0.33, color="#0072B2", alpha=0.88, label="Basal Rosette Leaves")
    ax_yield.barh(y_pos + 0.17, c_cnts, height=0.33, color="#009E73", alpha=0.88, label="Cauline Stem Leaves")
    max_cnt = max([1, *b_cnts, *c_cnts])
    if max_cnt >= 250 and min([c for c in (b_cnts + c_cnts) if c > 0] or [1]) <= 40:
        ax_yield.set_xscale("symlog", linthresh=10.0)
        ax_yield.set_xlim(0.0, max_cnt * 2.3)
        ax_yield.set_xlabel("Extracted Leaf Count (n, symlog scale)", fontsize=10.4, fontweight="bold")
    else:
        ax_yield.set_xlim(0.0, max_cnt * 1.18)
        ax_yield.set_xlabel("Extracted Leaf Count (n)", fontsize=10.4, fontweight="bold")
    ax_yield.set_yticks(y_pos)
    ax_yield.set_yticklabels([f"{format_icn_taxon_mathtext(tx, abbreviate_genus=True)} ({b_cnts[i]:,}/{c_cnts[i]:,})" for i, tx in enumerate(active_taxa)], fontsize=9.2)
    ax_yield.tick_params(axis="x", labelsize=9.2)
    ax_yield.invert_yaxis()
    cie_parts: List[str] = []
    if "blade_cie_l_sheet_delta" in df.columns:
        adax_s = pd.to_numeric(df["blade_cie_l_sheet_delta"], errors="coerce")
        if adax_s.notna().any():
            cie_parts.append(f"Adaxial med \u0394L*={float(adax_s.dropna().median()):+.1f}")
    if "abaxial_cie_l_sheet_delta" in df.columns:
        ab_v = pd.to_numeric(df["abaxial_cie_l_sheet_delta"], errors="coerce").dropna()
        if len(ab_v) > 0:
            cie_parts.append(f"Abaxial med \u0394L*={float(ab_v.median()):+.1f}")
    b_ttl = "B. Basal Rosette vs. Cauline Stem Organ Yield" + (f"\n({' | '.join(cie_parts)})" if cie_parts else "")
    ax_yield.set_title(b_ttl, fontsize=10.8 if cie_parts else 11.2, fontweight="bold", loc="left", pad=32 if not cie_parts else 24)
    ax_yield.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8, frameon=False)
    ax_yield.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)

    # Panel C: Determinate Cyme Phenophase Stratification
    ph_work = pd.DataFrame()
    if pheno_df is not None and len(pheno_df) > 0:
        ph_work = pheno_df.copy()
        st_col = next((c for c in ("voucher_phenological_state", "phenological_state", "pheno_state") if c in ph_work.columns), None)
        if st_col is not None:
            if "species_clean" not in ph_work.columns and "catalogNumber" in ph_work.columns:
                ph_work["species_clean"] = ph_work["catalogNumber"].astype(str).str.strip().map(dict(zip(df["cat_clean"], df["species_clean"])))
            ph_work["state_norm"] = ph_work[st_col].astype(str).str.strip().str.lower()
            ph_work = ph_work[ph_work["species_clean"].isin(active_taxa)]
        else:
            ph_work = pd.DataFrame()

    if len(ph_work) > 0:
        taxa_ph = [tx for tx in active_taxa if (ph_work["species_clean"] == tx).any()]
        pos_p = np.arange(len(taxa_ph))
        cats_ph = [
            ("Anthesis", lambda s: s.str.contains("anthesis|flower|bloom", regex=True), "#E69F00"),
            ("Bud", lambda s: s.str.contains("bud", regex=True) & ~s.str.contains("anthesis", regex=True), "#56B4E9"),
            ("Fruiting", lambda s: s.str.contains("fruit|pappus", regex=True) & ~s.str.contains("anthesis", regex=True), "#009E73"),
            ("Sterile / Senescent", lambda s: ~(s.str.contains("anthesis|flower|bloom|bud|fruit|pappus", regex=True)), "#9ca3af"),
        ]
        left_acc = np.zeros(len(taxa_ph), dtype=float)
        for lbl_p, pred_fn, col_p in cats_ph:
            arr_p = np.array([100.0 * float(pred_fn(ph_work.loc[ph_work["species_clean"] == tx, "state_norm"]).sum()) / max(1, int((ph_work["species_clean"] == tx).sum())) for tx in taxa_ph])
            ax_pheno.barh(pos_p, arr_p, left=left_acc, height=0.60, color=col_p, alpha=0.88, label=lbl_p)
            left_acc += arr_p
        ax_pheno.set_yticks(pos_p); ax_pheno.set_xlim(0, 100)
        ax_pheno.set_xlabel("Voucher Proportion (%)", fontsize=10.4, fontweight="bold")
        ax_pheno.set_yticklabels([f"{format_icn_taxon_mathtext(tx, abbreviate_genus=True)} (n={int((ph_work['species_clean'] == tx).sum()):,})" for tx in taxa_ph], fontsize=9.2)
        ax_pheno.tick_params(axis="x", labelsize=9.4)
        ax_pheno.invert_yaxis()
        ax_pheno.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8, frameon=False)
        ax_pheno.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)
    else:
        ax_pheno.text(0.5, 0.5, "No capitulum phenology\nrecords in cohort", ha="center", va="center", fontsize=10.2, color="#6b7280", transform=ax_pheno.transAxes)
        ax_pheno.set(xticks=[], yticks=[])
    ax_pheno.set_title("C. Determinate Cyme Phenophase Stratification", fontsize=11.2, fontweight="bold", loc="left", pad=36)

    # Panel D: Leaf QC Rejection / Retention Diagnostics (replaces cluttered A1/A2 scatter blobs)
    qcr = df.get("qc_flag_reason", pd.Series("PASS", index=df.index)).fillna("PASS").astype(str).str.strip().str.upper()
    eqc = df["efa_qc_pass"].apply(lambda v: _parse_bool_val(v, default=True)) if "efa_qc_pass" in df.columns else pd.Series(True, index=df.index)
    qc_cats = [
        ("EFA/LM3 Pass", lambda m: eqc[m] & qcr[m].isin({"", "PASS", "OK", "NONE", "NA", "NAN"}), "#009E73"),
        ("Paper / Tape Bleed", lambda m: qcr[m].str.contains("PAPER|TAPE|BLEED", regex=True), "#E69F00"),
        ("Degraded / Tattered", lambda m: qcr[m].str.contains("DEGRADED|TATTER|ROUGH|BROKEN", regex=True), "#D55E00"),
        ("Micro / Archival / Other", lambda m: ~(eqc[m] & qcr[m].isin({"", "PASS", "OK", "NONE", "NA", "NAN"})) & ~qcr[m].str.contains("PAPER|TAPE|BLEED|DEGRADED|TATTER|ROUGH|BROKEN", regex=True), "#94A3B8"),
    ]
    left_q = np.zeros(len(active_taxa), dtype=float)
    for lbl_q, fn_q, col_q in qc_cats:
        arr_q = np.array([100.0 * float(fn_q(df["species_clean"] == tx).sum()) / max(1, int((df["species_clean"] == tx).sum())) for tx in active_taxa])
        if arr_q.sum() > 0:
            ax_flags.barh(y_pos, arr_q, left=left_q, height=0.60, color=col_q, alpha=0.88, label=lbl_q)
            left_q += arr_q
    ax_flags.set_yticks(y_pos); ax_flags.set_xlim(0, 100)
    ax_flags.set_xlabel("Percentage of Segmented Leaves (%)", fontsize=10.4, fontweight="bold")
    ax_flags.set_yticklabels([format_icn_taxon_mathtext(tx, abbreviate_genus=True) for tx in active_taxa], fontsize=9.2)
    ax_flags.tick_params(axis="x", labelsize=9.4)
    ax_flags.invert_yaxis()
    ax_flags.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=8.8, frameon=False)
    ax_flags.grid(True, axis="x", linestyle=":", lw=0.5, alpha=0.55)
    ax_flags.set_title("D. Leaf Segmentation QC Pass vs. Rejection Reasons", fontsize=11.2, fontweight="bold", loc="left", pad=36)

    fig_b.suptitle("Step 02: Segmentation Quality Control, Ruler Calibration, Organ Yield & Phenophase", fontsize=13.0, fontweight="bold")
    fig02b_png = saver(fig_b, out_dir / "fig02b_segmentation_qc_and_phenophase", dpi=300)
    plt.close(fig_b)
    return fig02b_png[1] if isinstance(fig02b_png, tuple) else Path(fig02b_png)


def generate_step02_publication_figures(
    extracted_df: pd.DataFrame,
    failed_df: pd.DataFrame,
    repro_df: pd.DataFrame,
    pheno_df: pd.DataFrame,
    figures_dir: Union[str, Path],
    vouchers_df: Optional[pd.DataFrame] = None,
) -> Dict[str, Path]:
    """Generate Step 02 300-DPI PNG plates (02a, 02b, 02c) + native LM3 asset and sheet-overlay caches."""
    out_dir = Path(figures_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    saved_paths: Dict[str, Path] = {}
    if extracted_df is None or len(extracted_df) == 0:
        return saved_paths

    save_fig_fn = _resolve_atomic_fig_saver()
    ctx = prepare_step02_figure_context(extracted_df, out_dir, vouchers_df=vouchers_df)
    saved_paths["fig02a_png"] = render_plate02a_and_ect_cache(ctx, out_dir, save_fig_fn=save_fig_fn)
    saved_paths["fig02b_png"] = render_plate02b_qc_and_phenophase(ctx, failed_df, repro_df, pheno_df, out_dir, save_fig_fn=save_fig_fn)
    try:
        saved_paths["fig02c_png"] = render_plate02c_multiorgan_anatomy(ctx, repro_df, out_dir, save_fig_fn=save_fig_fn)
    except Exception as exc_02c:
        logger.warning(f"Step 02 Plate 02C multi-organ anatomy render note: {exc_02c}")

    export_sheets_fn = _resolve_facade_hook("export_lm3_sheet_diagnostic_overlays", export_lm3_sheet_diagnostic_overlays, _ORIG_EXPORT_SHEET_OVERLAYS)
    try:
        overlays_written = export_sheets_fn(
            extracted_df=ctx["df"], repro_df=repro_df, pheno_df=pheno_df,
            figures_dir=out_dir, vouchers_df=ctx["vouchers_df"], max_sheets=24,
        )
        if overlays_written:
            saved_paths["sheet_overlays_dir"] = out_dir / "lm3_sheet_overlays"
    except Exception as exc_sh:
        logger.warning(f"Whole-sheet LeafMachine3 diagnostic overlay export note: {exc_sh}")

    logger.info(f"Step 02 publication figures exported (300-DPI PNG) to: {out_dir}")
    return saved_paths


_ORIG_GEN_STEP02_FIGS = generate_step02_publication_figures
generate_step02_publication_figures_impl = generate_step02_publication_figures


def regenerate_step02_figures_from_tables(
    output_dir: Union[str, Path],
    vouchers_csv: Optional[Union[str, Path]] = None,
) -> Dict[str, Path]:
    """Reload Step 02 + downstream QC tables and regenerate 300-DPI PNG Step 02 plates."""
    out_data_dir = Path(output_dir)
    tables_dir = out_data_dir / "tables" if (out_data_dir / "tables").exists() else out_data_dir
    figures_dir = out_data_dir.parent / "outputs" / "figures"

    def _safe_read_csv(p: Path) -> pd.DataFrame:
        if p.exists() and p.stat().st_size > 0:
            try:
                return pd.read_csv(p, low_memory=False)
            except Exception as e_csv:
                logger.warning(f"Failed to read {p}: {e_csv}")
        return pd.DataFrame()

    extracted_df = _safe_read_csv(tables_dir / "extracted_leaf_manifest.csv")
    failed_df = _safe_read_csv(tables_dir / "failed_qc_vouchers.csv")
    repro_df = _safe_read_csv(tables_dir / "voucher_reproductive_metrics.csv")
    pheno_df = _safe_read_csv(tables_dir / "voucher_phenological_states.csv")
    vouchers_df: Optional[pd.DataFrame] = None

    if vouchers_csv is not None and Path(vouchers_csv).exists() and len(extracted_df) > 0:
        try:
            vouchers_df = pd.read_csv(vouchers_csv, low_memory=False)
            if "catalogNumber" in vouchers_df.columns and "catalogNumber" in extracted_df.columns:
                active_vcats = set(vouchers_df["catalogNumber"].astype(str).str.strip())
                extracted_df = extracted_df[extracted_df["catalogNumber"].astype(str).str.strip().isin(active_vcats)].copy()
        except Exception:
            vouchers_df = None

    gen_fn = _resolve_facade_hook("generate_step02_publication_figures", generate_step02_publication_figures, _ORIG_GEN_STEP02_FIGS)
    return gen_fn(
        extracted_df=extracted_df, failed_df=failed_df, repro_df=repro_df,
        pheno_df=pheno_df, figures_dir=figures_dir, vouchers_df=vouchers_df,
    )


regenerate_step02_figures_from_tables_impl = regenerate_step02_figures_from_tables

__all__ = [
    "render_plate02b_qc_and_phenophase", "render_plate02c_multiorgan_anatomy",
    "generate_step02_publication_figures", "generate_step02_publication_figures_impl",
    "regenerate_step02_figures_from_tables", "regenerate_step02_figures_from_tables_impl",
]
