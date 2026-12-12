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

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.figures.vision_plates.step02_fig_plate02a import (
    _resolve_atomic_fig_saver,
    prepare_step02_figure_context,
    render_plate02a_and_ect_cache,
)
from plantmatics.figures.vision_plates.step02_fig_plate02b_panels import (
    render_multispecies_plate02b,
    render_singlespecies_plate02b,
)
from plantmatics.figures.vision_plates.step02_fig_plate02c import render_plate02c_multiorgan_anatomy
from plantmatics.figures.vision_plates.step02_fig_sheet_overlays import export_lm3_sheet_diagnostic_overlays
from plantmatics.figures.vision_plates.step02_fig_style_assets import (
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

    _ = repro_df
    df: pd.DataFrame = ctx["df"]
    active_taxa: List[str] = sorted(ctx["active_taxa"], key=lambda tx: int((df["species_clean"] == tx).sum()), reverse=True)
    saver = save_fig_fn if save_fig_fn is not None else _resolve_atomic_fig_saver()

    if len(active_taxa) <= 2:
        fig_b = plt.figure(figsize=(14.6, 10.6), dpi=300)
        render_singlespecies_plate02b(fig_b, df, active_taxa, failed_df, pheno_df, ctx.get("vouchers_df"))
    else:
        extra_h = max(0.0, 0.24 * max(0, len(active_taxa) - 8))
        fig_b = plt.figure(figsize=(15.0, min(15.6, 10.6 + extra_h)), dpi=300)
        render_multispecies_plate02b(fig_b, df, active_taxa, failed_df, pheno_df)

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
