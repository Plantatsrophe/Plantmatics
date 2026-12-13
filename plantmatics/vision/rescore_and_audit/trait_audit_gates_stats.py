#!/usr/bin/env python3
"""Gates 1, 2, and 4 statistical morphological trait audit against `data/plantmatics.sqlite`."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re, sqlite3
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple
import numpy as np, pandas as pd
from scipy import stats
from plantmatics.core.config.config import resolve_max_workers

TRAIT_SPECS: Tuple[Tuple[str, str, bool, str, Tuple[str, ...], Tuple[str, ...], int], ...] = (
    # (trait, family, requires_mm_cal, fna_label, high_taxa, low_taxa, expected_sign)
    ("pixels_per_mm", "1_Ruler_Scale", False, "Ruler Scale Factor (Calibration Diagnostic)", ("Packera aurea",), ("Packera obovata",), 0),
    ("blade_length_mm", "1_Ruler_Scale", True, "Basal Blade Length (P. glabella/aurea > P. antennariifolia/crawfordii)", ("Packera glabella", "Packera aurea"), ("Packera antennariifolia", "Packera crawfordii"), 1),
    ("blade_width_mm", "1_Ruler_Scale", True, "Basal Blade Width (P. aurea > P. paupercula/antennariifolia)", ("Packera aurea", "Packera schweinitziana"), ("Packera paupercula", "Packera antennariifolia"), 1),
    ("lamina_trace_length_mm", "1_Ruler_Scale", True, "Lamina Trace Length (P. glabella/millefolium > P. antennariifolia)", ("Packera glabella", "Packera millefolium"), ("Packera antennariifolia", "Packera pauciflora"), 1),
    ("area_mm2", "1_Ruler_Scale", True, "Basal Blade Area (P. aurea/glabella > P. antennariifolia/pauciflora)", ("Packera aurea", "Packera glabella"), ("Packera antennariifolia", "Packera pauciflora"), 1),
    ("log_centsize", "1_Ruler_Scale", True, "Log EFA Centroid Size (P. aurea/glabella > P. antennariifolia)", ("Packera aurea", "Packera glabella"), ("Packera antennariifolia", "Packera pauciflora"), 1),
    ("cauline_blade_length_mm", "1_Ruler_Scale", True, "Cauline Blade Length (P. glabella > P. obovata/pauciflora)", ("Packera glabella", "Packera millefolium"), ("Packera obovata", "Packera pauciflora"), 1),
    ("petiole_length_mm", "1_Ruler_Scale", True, "Basal Petiole Length (Long-petiolate P. aurea > tapering P. obovata)", ("Packera aurea", "Packera schweinitziana"), ("Packera obovata", "Packera glabella"), 1),
    ("petiole_width_mm", "1_Ruler_Scale", True, "Petiole Width (Fleshy/winged P. glabella > slender P. antennariifolia)", ("Packera glabella", "Packera obovata"), ("Packera antennariifolia", "Packera paupercula"), 1),
    ("plant_height_cm", "1_Ruler_Scale", True, "Flowering Scape Height (Tall P. glabella/anonyma > dwarf P. antennariifolia)", ("Packera glabella", "Packera anonyma"), ("Packera antennariifolia", "Packera pauciflora"), 1),
    ("involucre_height_mm", "1_Ruler_Scale", True, "Involucre Height (Larger P. pauciflora/crawfordii > small P. glabella/anonyma)", ("Packera crawfordii", "Packera pauciflora", "Packera plattensis"), ("Packera anonyma", "Packera glabella"), 1),
    ("PC1", "2_Outline_ECT", False, "Symmetric EFA PC1 (Broad/cordate P. aurea vs narrow/dissected)", ("Packera aurea", "Packera obovata"), ("Packera millefolium", "Packera paupercula"), 0),
    ("PC2", "2_Outline_ECT", False, "Symmetric EFA PC2 (Secondary Outline Axis)", ("Packera aurea", "Packera schweinitziana"), ("Packera obovata", "Packera paupercula"), 0),
    ("PC3", "2_Outline_ECT", False, "Symmetric EFA PC3 (Tertiary Outline Axis)", ("Packera anonyma", "Packera plattensis"), ("Packera obovata", "Packera aurea"), 0),
    ("ECT_PC1", "2_Outline_ECT", False, "Radial ECT PC1 (Lobe Complexity Axis)", ("Packera millefolium", "Packera glabella", "Packera plattensis"), ("Packera obovata", "Packera aurea"), 1),
    ("ECT_PC2", "2_Outline_ECT", False, "Radial ECT PC2 (Topological Base/Apex Balance)", ("Packera aurea", "Packera schweinitziana"), ("Packera obovata", "Packera paupercula"), 0),
    ("ECT_PC3", "2_Outline_ECT", False, "Radial ECT PC3 (Tertiary Topological Axis)", ("Packera millefolium", "Packera anonyma"), ("Packera aurea", "Packera obovata"), 0),
    ("ect_lobe_complexity", "2_Outline_ECT", False, "ECT Lobe Complexity (Pinnatisect P. millefolium/glabella > entire P. obovata)", ("Packera millefolium", "Packera glabella", "Packera plattensis"), ("Packera obovata", "Packera aurea"), 1),
    ("solidity", "2_Outline_ECT", False, "Lamina Solidity (Entire P. obovata/aurea > dissected P. millefolium/plattensis)", ("Packera obovata", "Packera aurea"), ("Packera millefolium", "Packera plattensis", "Packera glabella"), 1),
    ("q25_solidity", "2_Outline_ECT", False, "Lower-Quartile Solidity (Entire P. obovata/aurea > dissected P. millefolium)", ("Packera obovata", "Packera aurea"), ("Packera millefolium", "Packera plattensis", "Packera glabella"), 1),
    ("dissection_index", "2_Outline_ECT", False, "Perimeter Dissection Index (Dissected P. millefolium/plattensis > entire P. obovata)", ("Packera millefolium", "Packera plattensis", "Packera glabella"), ("Packera obovata", "Packera aurea"), 1),
    ("dissected_leaf_fraction", "2_Outline_ECT", False, "Dissected Leaf Fraction (P. millefolium/plattensis > P. obovata/aurea)", ("Packera millefolium", "Packera plattensis", "Packera glabella"), ("Packera obovata", "Packera aurea"), 1),
    ("aspect_ratio", "2_Outline_ECT", False, "Basal Blade Aspect Ratio (Narrow P. paupercula/anonyma > orbicular P. aurea)", ("Packera paupercula", "Packera anonyma", "Packera millefolium"), ("Packera aurea", "Packera obovata"), 1),
    ("within_rosette_efa_dispersion", "2_Outline_ECT", False, "Within-Rosette Heterophylly Dispersion (Heterophyllous P. plattensis/glabella > uniform P. obovata)", ("Packera plattensis", "Packera glabella"), ("Packera obovata", "Packera pauciflora"), 1),
    ("petiole_to_blade_ratio", "3_Keypoint_Geom", False, "Petiole-to-Blade Ratio (Long-stalked P. aurea/antennariifolia > tapering P. obovata/glabella)", ("Packera aurea", "Packera antennariifolia", "Packera schweinitziana"), ("Packera obovata", "Packera glabella"), 1),
    ("scape_to_basal_leaf_ratio", "3_Keypoint_Geom", False, "Scape-to-Basal-Leaf Ratio (Tall P. anonyma/paupercula > robust basal P. aurea)", ("Packera anonyma", "Packera paupercula"), ("Packera aurea", "Packera antennariifolia"), 1),
    ("base_angle_deg", "3_Keypoint_Geom", False, "Lamina Base Angle (Cordate/truncate P. aurea/schweinitziana > tapering P. obovata/paupercula)", ("Packera aurea", "Packera schweinitziana"), ("Packera obovata", "Packera paupercula", "Packera dubia"), 1),
    ("apex_angle_deg", "3_Keypoint_Geom", False, "Lamina Apex Angle (Rounded-obtuse P. obovata/aurea > acute P. schweinitziana/millefolium)", ("Packera obovata", "Packera aurea"), ("Packera schweinitziana", "Packera millefolium"), 1),
    ("basal_cordate_index", "3_Keypoint_Geom", False, "Basal Cordate Sinus Index (Cordate P. aurea/schweinitziana > cuneate P. obovata/paupercula)", ("Packera aurea", "Packera schweinitziana"), ("Packera obovata", "Packera paupercula", "Packera dubia"), 1),
    ("lamina_curvature", "3_Keypoint_Geom", False, "Midrib Lamina Curvature (Curved/flexuous vs straight)", ("Packera millefolium", "Packera glabella"), ("Packera obovata", "Packera pauciflora"), 0),
    ("margin_serration_index", "3_Keypoint_Geom", False, "Margin Serration Index (Pinnatifid/serrate P. millefolium/plattensis > subentire P. obovata/dubia)", ("Packera millefolium", "Packera plattensis", "Packera glabella"), ("Packera obovata", "Packera dubia"), 1),
    ("margin_tooth_acuteness", "3_Keypoint_Geom", False, "Margin Tooth Acuteness (Sharp teeth P. schweinitziana/plattensis > crenate P. obovata/aurea)", ("Packera schweinitziana", "Packera plattensis", "Packera millefolium"), ("Packera obovata", "Packera aurea"), 1),
    ("terminal_lobe_area_frac", "3_Keypoint_Geom", False, "Terminal Lobe Area Fraction (Entire/unlobed P. obovata/aurea > dissected P. millefolium/glabella)", ("Packera obovata", "Packera aurea"), ("Packera millefolium", "Packera glabella", "Packera plattensis"), 1),
    ("sinus_indentation_ratio", "3_Keypoint_Geom", False, "Sinus Indentation Ratio (Pinnatisect P. millefolium/plattensis > entire P. obovata)", ("Packera millefolium", "Packera plattensis", "Packera glabella"), ("Packera obovata", "Packera aurea"), 1),
    ("tooth_freq_per_cm", "1_Ruler_Scale", True, "Margin Tooth Frequency per cm (Finely serrate vs entire)", ("Packera schweinitziana", "Packera aurea"), ("Packera obovata", "Packera dubia"), 1),
    ("cauline_solidity_med", "4_Heteroblasty", False, "Cauline Leaf Solidity (Subentire cauline P. obovata > pinnatisect cauline P. millefolium/anonyma)", ("Packera obovata", "Packera pauciflora"), ("Packera millefolium", "Packera anonyma", "Packera plattensis"), 1),
    ("cauline_dissection_index_med", "4_Heteroblasty", False, "Cauline Dissection Index (Pinnatifid cauline P. millefolium/anonyma > P. obovata)", ("Packera millefolium", "Packera anonyma", "Packera plattensis"), ("Packera obovata", "Packera pauciflora"), 1),
    ("cauline_aspect_ratio_med", "4_Heteroblasty", False, "Cauline Aspect Ratio (Linear-pinnatifid cauline P. anonyma/paupercula > clasping P. obovata/glabella)", ("Packera anonyma", "Packera paupercula"), ("Packera obovata", "Packera glabella"), 1),
    ("Cauline_PC1", "4_Heteroblasty", False, "Cauline Symmetric EFA PC1", ("Packera obovata", "Packera glabella"), ("Packera anonyma", "Packera millefolium"), 0),
    ("Cauline_ECT_PC1", "4_Heteroblasty", False, "Cauline Radial ECT PC1", ("Packera millefolium", "Packera anonyma"), ("Packera obovata", "Packera pauciflora"), 0),
    ("basal_vs_cauline_solidity_delta", "4_Heteroblasty", False, "Basal-minus-Cauline Solidity Heteroblasty (Entire basal + pinnatifid cauline P. aurea/paupercula > uniform P. millefolium/glabella)", ("Packera aurea", "Packera paupercula", "Packera anonyma"), ("Packera glabella", "Packera millefolium"), 1),
    ("heteroblasty_efa_distance", "4_Heteroblasty", False, "Basal-to-Cauline EFA Shape Divergence (Dimorphic P. aurea/anonyma > uniform P. millefolium)", ("Packera aurea", "Packera anonyma"), ("Packera millefolium", "Packera obovata"), 1),
    ("heteroblasty_ect_distance", "4_Heteroblasty", False, "Basal-to-Cauline ECT Divergence", ("Packera aurea", "Packera anonyma"), ("Packera millefolium", "Packera obovata"), 1),
    ("blade_cie_l_q85_sheet_delta", "5_Photometry_Wool", False, "Basal Leaf Q85 Wool Lightness Delta (Tomentose P. antennariifolia/dubia/plattensis > glabrous P. aurea/schweinitziana)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera schweinitziana", "Packera glabella"), 1),
    ("blade_cie_l_sheet_delta", "5_Photometry_Wool", False, "Basal Leaf Median Lightness Delta (Tomentose P. antennariifolia/dubia/plattensis > glabrous P. aurea/schweinitziana)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera schweinitziana"), 1),
    ("basal_zone_cie_l_delta", "5_Photometry_Wool", False, "Proximal Leaf-Base Floccose Wool Enrichment (Base-tufted P. plattensis/dubia > glabrous P. glabella/aurea)", ("Packera plattensis", "Packera dubia", "Packera paupercula"), ("Packera glabella", "Packera schweinitziana"), 1),
    ("abaxial_cie_l_sheet_delta", "5_Photometry_Wool", False, "Abaxial Underside White-Felt Delta (White-felted P. antennariifolia/dubia > green P. aurea/glabella)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera glabella"), 1),
    ("cauline_cie_l_q85_sheet_delta", "5_Photometry_Wool", False, "Cauline Leaf Q85 Wool Lightness Delta (Woolly P. dubia/plattensis > glabrous P. aurea/glabella)", ("Packera dubia", "Packera plattensis", "Packera antennariifolia"), ("Packera aurea", "Packera glabella", "Packera schweinitziana"), 1),
    ("basal_to_cauline_wool_delta", "5_Photometry_Wool", False, "Basal-to-Cauline Wool Retention (Persistent stem wool P. plattensis/dubia > glabrous P. aurea/glabella)", ("Packera plattensis", "Packera dubia", "Packera antennariifolia"), ("Packera aurea", "Packera glabella", "Packera schweinitziana"), 1),
    ("blade_cie_l_norm", "5_Photometry_Wool", False, "Unreferenced Raw Blade Lightness L* (Diagnostic Control for Scanner Drift)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera schweinitziana"), 1),
    ("vest_wool_whiteness_idx", "5_Photometry_Wool", False, "Resolution-Gated Interior Wool Whiteness Index (Tomentose P. antennariifolia/dubia > glabrous P. aurea)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera glabella"), 1),
    ("vest_white_wool_frac", "5_Photometry_Wool", False, "Resolution-Gated Interior White Wool Fraction (Tomentose P. antennariifolia/dubia > glabrous P. aurea)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis"), ("Packera aurea", "Packera glabella"), 1),
    ("capitula_count", "6_Reproductive", False, "Fertile Capitula per Plant (Many-headed P. glabella/anonyma > few-headed P. pauciflora/crawfordii)", ("Packera glabella", "Packera anonyma", "Packera millefolium"), ("Packera pauciflora", "Packera crawfordii"), 1),
    ("log1p_capitulum_count", "6_Reproductive", False, "Log1p Fertile Capitula per Plant (P. glabella/anonyma > P. pauciflora/crawfordii)", ("Packera glabella", "Packera anonyma", "Packera millefolium"), ("Packera pauciflora", "Packera crawfordii"), 1),
    ("corymb_head_count_est", "6_Reproductive", False, "Cluster-Deconvolved Extra Capitula (Dense corymbs P. anonyma/glabella > lax P. pauciflora/crawfordii)", ("Packera anonyma", "Packera glabella"), ("Packera pauciflora", "Packera crawfordii"), 1),
    ("corymb_span_mm", "6_Reproductive", True, "Corymb Span Width (Broad corymbs P. glabella/anonyma > compact P. pauciflora)", ("Packera glabella", "Packera anonyma"), ("Packera pauciflora", "Packera antennariifolia"), 1),
    ("corymb_peduncle_spacing_mm", "6_Reproductive", True, "Corymb Peduncle Spacing (Lax P. crawfordii/pauciflora > congested P. anonyma)", ("Packera crawfordii", "Packera pauciflora"), ("Packera anonyma", "Packera glabella"), 1),
    ("phyllary_tip_melanism_a", "6_Reproductive", False, "Phyllary Tip Anthocyanin/Melanism CIE a* (Purplish P. pauciflora/indecora vs green)", ("Packera pauciflora", "Packera indecora"), ("Packera glabella", "Packera obovata"), 0),
    ("stolon_bridge_score", "3_Keypoint_Geom", False, "Stoloniferous Rhizome Bridge Score (Stoloniferous P. obovata/aurea > taprooted/fibrous P. glabella/dubia)", ("Packera obovata", "Packera aurea"), ("Packera glabella", "Packera dubia"), 1),
    ("root_spread_ar", "3_Keypoint_Geom", False, "Model C Underground Clonality Index (Stolon/Rhizome P. obovata/aurea > Taproot P. glabella/tampicana)", ("Packera obovata", "Packera aurea"), ("Packera glabella", "Packera tampicana", "Packera dubia"), 1),
    ("axil_wool_gabor_aniso", "5_Photometry_Wool", False, "Model D Basal-Axil Wool Score (Woolly-axil P. antennariifolia/dubia/plattensis/anonyma > glabrous P. glabella/aurea)", ("Packera antennariifolia", "Packera dubia", "Packera plattensis", "Packera anonyma"), ("Packera glabella", "Packera aurea"), 1),
    ("root_branching_density", "3_Keypoint_Geom", False, "Root/Rhizome Branching Density (Fibrous vs simple crown)", ("Packera aurea", "Packera obovata"), ("Packera glabella", "Packera dubia"), 0),
)


def _resolve_latest_discovery_run_id(conn: sqlite3.Connection) -> Optional[str]:
    """Resolve the most recent Eastern discovery or Step 04 OTU run_id from SQLite."""
    for sql in (
        "SELECT pr.run_id FROM pipeline_runs pr WHERE (pr.run_id LIKE '%/00_genus_wide/01_raw_discovery' OR pr.run_id LIKE '%/01_eastern_discovery') AND EXISTS (SELECT 1 FROM otu_morphometrics om WHERE om.run_id = pr.run_id) ORDER BY pr.rowid DESC LIMIT 1",
        "SELECT om.run_id FROM otu_morphometrics om ORDER BY om.rowid DESC LIMIT 1",
        "SELECT run_id FROM pipeline_runs ORDER BY rowid DESC LIMIT 1",
    ):
        try:
            row = conn.execute(sql).fetchone()
            if row and str(row[0] or "").strip():
                return str(row[0]).strip()
        except sqlite3.Error:
            continue
    return None


def load_canonical_trait_audit_dataframe(db_path: Path, discovery_run_id: Optional[str] = None) -> pd.DataFrame:
    if not Path(db_path).is_file():
        return pd.DataFrame()
    conn = sqlite3.connect(str(db_path))
    eff_run_id = str(discovery_run_id).strip() if discovery_run_id else _resolve_latest_discovery_run_id(conn)
    if not eff_run_id:
        conn.close()
        return pd.DataFrame()
    df = pd.read_sql_query(
        "SELECT om.*, v.institutionCode, v.recordedBy, v.recordNumber, v.year AS collection_year, "
        "v.determiner_tier AS voucher_tier, v.type_status AS voucher_type_status, pi.plant_height_cm, pi.scape_to_basal_leaf_ratio, pi.is_bent_stem, "
        "vrp.capitula_count, vrp.corymb_head_count_est, vrp.involucre_height_mm, vrp.involucre_width_mm, vrp.AR_inv AS vrp_ar_inv, vrp.radiate_head_fraction, vrp.voucher_phenological_state "
        "FROM otu_morphometrics om JOIN vouchers v ON v.catalogNumber = om.catalogNumber "
        "LEFT JOIN plant_individuals pi ON pi.catalogNumber = om.catalogNumber AND pi.plant_individual_id = om.plant_individual_id "
        "LEFT JOIN voucher_reproductive_phenology vrp ON vrp.catalogNumber = om.catalogNumber AND vrp.plant_individual_id = om.plant_individual_id "
        "WHERE om.run_id = ? AND v.qc_status = 'PASS'", conn, params=(eff_run_id,),
    )
    df = df.loc[:, ~df.columns.duplicated()].copy()
    el = pd.read_sql_query(
        "SELECT catalogNumber, plant_individual_id, leaf_zone, blade_cie_l_q85_sheet_delta FROM extracted_leaves "
        "WHERE efa_qc_pass = 1 AND COALESCE(is_abaxial_pressed_leaf, 0) = 0 AND blade_cie_l_q85_sheet_delta IS NOT NULL", conn,
    )
    conn.close()
    if not el.empty:
        el["lz"] = el["leaf_zone"].astype(str).str.strip().str.lower()
        b_med = el[el["lz"] == "basal"].groupby(["catalogNumber", "plant_individual_id"])["blade_cie_l_q85_sheet_delta"].median()
        c_med = el[el["lz"] == "cauline"].groupby(["catalogNumber", "plant_individual_id"])["blade_cie_l_q85_sheet_delta"].median()
        idx_tups = list(zip(df["catalogNumber"], df["plant_individual_id"]))
        c_vals, b_vals = np.array([c_med.get(k, np.nan) for k in idx_tups], dtype=float), np.array([b_med.get(k, np.nan) for k in idx_tups], dtype=float)
        df["cauline_cie_l_q85_sheet_delta"] = c_vals
        df["basal_to_cauline_wool_delta"] = np.where(np.isfinite(c_vals) & np.isfinite(b_vals), c_vals - b_vals, np.nan)
    df["AR_inv"] = pd.to_numeric(df["AR_inv"], errors="coerce").combine_first(pd.to_numeric(df["vrp_ar_inv"], errors="coerce"))
    cc = pd.to_numeric(df["capitula_count"], errors="coerce")
    df["capitula_count"], df["log1p_capitulum_count"] = np.where(cc >= 1.0, cc, np.nan), np.where(cc >= 1.0, np.log1p(cc), np.nan)
    df["corymb_head_count_est"] = np.where(cc >= 1.0, pd.to_numeric(df["corymb_head_count_est"], errors="coerce"), np.nan)
    cal_mask = df["is_calibrated_mm"].astype(str).str.strip().str.lower().isin(["1", "1.0", "true", "t", "yes"]) & (
        ~df["scale_source"].astype(str).str.lower().isin(["uncalibrated_px", "uncalibrated", "default_dpi_prior", "none", ""])
    )
    df["_is_strict_mm"] = cal_mask
    for tr, _, req_mm, *_ in TRAIT_SPECS:
        if tr in df.columns:
            vals = pd.to_numeric(df[tr], errors="coerce")
            df[tr] = vals.where(cal_mask, np.nan) if req_mm else vals
    iso_keys: List[str] = []
    stop_w = {"and", "with", "jr", "sr", "iii", "dr", "prof", "collector", "unknown", "et", "al"}
    for sp, rb, rn, yr in zip(df["species_standardized"], df["recordedBy"], df["recordNumber"], df["collection_year"]):
        if not rb or not rn or pd.isna(yr):
            iso_keys.append(""); continue
        m = re.search(r"[1-9][0-9]{2,6}", str(rn))
        words = [w.lower() for w in re.findall(r"[A-Za-z]{3,}", str(rb)) if w.lower() not in stop_w]
        iso_keys.append(f"{sp}||{words[0] if ',' in str(rb) else words[-1]}||{m.group(0)}||{int(yr)}" if (m and words) else "")
    df["_iso_key"] = iso_keys
    return df


def _oneway_icc_wolak(
    groups: List[np.ndarray], df_b: Optional[float] = None, k0_override: Optional[float] = None, zero_mean: bool = False,
) -> Tuple[float, float, float, float, int]:
    """One-way random-effects ICC(1,1) with Wolak et al. (2012) exact 90% F confidence interval."""
    valid = [g[np.isfinite(g)] for g in groups if np.sum(np.isfinite(g)) >= 2]
    k_grp = len(valid)
    if k_grp < 5:
        return np.nan, np.nan, np.nan, np.nan, k_grp
    ns = np.array([len(g) for g in valid], dtype=float); n_tot = float(np.sum(ns))
    eff_dfb = float(df_b) if df_b is not None else float(k_grp - 1.0); eff_dfw = float(n_tot - k_grp)
    if eff_dfb < 1.0 or eff_dfw < 1.0:
        return np.nan, np.nan, np.nan, np.nan, k_grp
    grand_m = 0.0 if zero_mean else float(np.mean(np.concatenate(valid)))
    ss_b = float(np.sum([len(g) * (float(np.mean(g)) - grand_m) ** 2 for g in valid]))
    ss_w = float(np.sum([np.sum((g - float(np.mean(g))) ** 2) for g in valid]))
    ms_b, ms_w = ss_b / eff_dfb, ss_w / eff_dfw
    k0 = float(k0_override) if k0_override is not None else (n_tot - float(np.sum(ns ** 2)) / n_tot) / eff_dfb
    denom = ms_b + (k0 - 1.0) * ms_w
    icc = (ms_b - ms_w) / denom if denom > 1e-12 else np.nan
    f_stat = ms_b / ms_w if ms_w > 1e-12 else np.nan
    if np.isfinite(f_stat) and f_stat > 0.0:
        p_val = float(1.0 - stats.f.cdf(f_stat, eff_dfb, eff_dfw))
        f_l, f_u = f_stat / float(stats.f.ppf(0.95, eff_dfb, eff_dfw)), f_stat * float(stats.f.ppf(0.95, eff_dfw, eff_dfb))
        ci_lo, ci_hi = round(float((f_l - 1.0) / max(1e-12, f_l + k0 - 1.0)), 4), round(float((f_u - 1.0) / max(1e-12, f_u + k0 - 1.0)), 4)
    else:
        p_val, ci_lo, ci_hi = np.nan, np.nan, np.nan
    return (round(float(icc), 4) if np.isfinite(icc) else np.nan), ci_lo, ci_hi, signif_f(p_val), k_grp


def _oneway_icc(groups: List[np.ndarray]) -> Tuple[float, float, int]:
    icc, _lo, _hi, p_val, k_grp = _oneway_icc_wolak(groups)
    return icc, p_val, k_grp


def _taxon_adjusted_icc(
    sub_df: pd.DataFrame, grp_col: str, tr: str, exclude_zero_spread: bool = False,
) -> Tuple[float, float, float, float, int]:
    """Taxon-residualized ICC (y* = y - y_bar_taxon) within multi-group species with df_B = k - G_taxa."""
    if sub_df.empty or "species_standardized" not in sub_df.columns:
        return np.nan, np.nan, np.nan, np.nan, 0
    resid_groups: List[np.ndarray] = []
    n_taxa, k0_num = 0, 0.0
    for _sp, sp_df in sub_df.groupby("species_standardized", sort=False):
        sp_grps = [
            arr for _gk, g_df in sp_df.groupby(grp_col, sort=False)
            for arr in [g_df[tr].to_numpy(dtype=float)[np.isfinite(g_df[tr].to_numpy(dtype=float))]]
            if len(arr) >= 2 and not (exclude_zero_spread and float(np.ptp(arr)) <= 1e-9)
        ]
        if len(sp_grps) < 2:
            continue
        n_taxa += 1
        sp_mean = float(np.mean(np.concatenate(sp_grps)))
        ns_t = np.array([len(a) for a in sp_grps], dtype=float); nt_sum = float(np.sum(ns_t))
        k0_num += nt_sum - float(np.sum(ns_t ** 2)) / nt_sum
        resid_groups.extend([a - sp_mean for a in sp_grps])
    k_tot = len(resid_groups); df_b = float(k_tot - n_taxa)
    if k_tot < 5 or n_taxa < 1 or df_b < 1.0:
        return np.nan, np.nan, np.nan, np.nan, k_tot
    return _oneway_icc_wolak(resid_groups, df_b=df_b, k0_override=k0_num / df_b, zero_mean=True)


def signif_f(val: float) -> float:
    return float(f"{val:.4g}") if (val is not None and np.isfinite(val)) else np.nan


def _map_trait_specs(fn: Callable[[Any], Optional[Dict[str, Any]]], specs: Sequence[Any]) -> List[Dict[str, Any]]:
    n_w = min(resolve_max_workers(), len(specs)) if len(specs) >= 2 else 1
    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            res = list(pool.map(fn, specs))
    else:
        res = [fn(sp) for sp in specs]
    return [r for r in res if r is not None]


_NON_BASAL_TRAITS = {
    "pixels_per_mm", "cauline_blade_length_mm", "plant_height_cm", "involucre_height_mm", "auriculate_clasping_score",
    "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta", "stolon_bridge_score", "root_branching_density", "root_spread_ar", "root_crown_width_mm", "axil_wool_gabor_aniso",
}
_CLONED_HEIGHT_TRAITS = {"plant_height_cm", "scape_to_basal_leaf_ratio"}


def _src_for_trait(df: pd.DataFrame, tr: str, fam: str) -> pd.DataFrame:
    if fam in ("4_Heteroblasty", "6_Reproductive") or tr in _NON_BASAL_TRAITS or "morph_tier_source" not in df.columns:
        return df
    return df[df["morph_tier_source"].fillna("Basal_Rosette").astype(str) == "Basal_Rosette"]


def run_gate1_repeatability(df: pd.DataFrame) -> pd.DataFrame:
    def _one(spec: Tuple[Any, ...]) -> Optional[Dict[str, Any]]:
        tr, fam = spec[0], spec[1]
        if tr not in df.columns:
            return None
        d_use = _src_for_trait(df, tr, fam)
        valid_iso = d_use[d_use["_iso_key"] != ""]
        cross_keys = set(valid_iso.groupby("_iso_key")["institutionCode"].nunique().loc[lambda s: s >= 2].index)
        s_med = d_use[d_use["_iso_key"].isin(cross_keys)].groupby(["_iso_key", "catalogNumber", "species_standardized"])[tr].median().reset_index()
        icc_pool, p_pool, n_pool = _oneway_icc([g[tr].to_numpy(dtype=float) for _, g in s_med.groupby("_iso_key")])
        icc_adj, ci_lo, ci_hi, p_adj, n_adj = _taxon_adjusted_icc(s_med, "_iso_key", tr, exclude_zero_spread=False)
        excl_cloned = tr in _CLONED_HEIGHT_TRAITS
        multi_cats = set(d_use.groupby("catalogNumber")["plant_individual_id"].nunique().loc[lambda s: s >= 2].index)
        ram_df = d_use[d_use["catalogNumber"].isin(multi_cats)]
        ramet_groups = [
            arr for _, g in ram_df.groupby("catalogNumber") for arr in [g[tr].to_numpy(dtype=float)]
            if np.sum(np.isfinite(arr)) >= 2 and not (excl_cloned and float(np.ptp(arr[np.isfinite(arr)])) <= 1e-9)
        ]
        icc_r_pool, _p_rp, n_r_pool = _oneway_icc(ramet_groups)
        icc_r_adj, r_lo, r_hi, p_r_adj, n_r_adj = _taxon_adjusted_icc(ram_df, "catalogNumber", tr, exclude_zero_spread=excl_cloned)
        return {
            "trait_name": tr, "family": fam, "n_cross_herbarium_sets": n_adj if n_adj >= 5 else n_pool,
            "icc_cross_herbarium": icc_adj, "p_cross_herbarium": p_adj,
            "icc_within_taxon_adj": icc_adj, "icc_within_taxon_ci90_lo": ci_lo, "icc_within_taxon_ci90_hi": ci_hi,
            "icc_genus_pooled": icc_pool, "p_genus_pooled": p_pool,
            "n_sister_ramet_sheets": n_r_adj if n_r_adj >= 5 else n_r_pool,
            "icc_sister_ramets": icc_r_adj, "p_sister_ramets": p_r_adj,
            "icc_ramet_within_taxon_adj": icc_r_adj, "icc_ramet_ci90_lo": r_lo, "icc_ramet_ci90_hi": r_hi,
            "icc_ramet_genus_pooled": icc_r_pool, "gate1_pass": bool(np.isfinite(icc_adj) and icc_adj >= 0.40),
        }
    return pd.DataFrame(_map_trait_specs(_one, TRAIT_SPECS))


def _type2_partial_eta2(y: np.ndarray, blocks: Dict[str, np.ndarray]) -> Dict[str, float]:
    X_full = np.column_stack([np.ones(len(y))] + list(blocks.values()))
    sse_full = float(np.sum((y - X_full @ np.linalg.lstsq(X_full, y, rcond=None)[0]) ** 2))
    out: Dict[str, float] = {}
    for k_drop in blocks:
        X_red = np.column_stack([np.ones(len(y))] + [v for k, v in blocks.items() if k != k_drop])
        ssr_drop = max(0.0, float(np.sum((y - X_red @ np.linalg.lstsq(X_red, y, rcond=None)[0]) ** 2)) - sse_full)
        out[k_drop] = round(ssr_drop / max(1e-12, ssr_drop + sse_full), 4)
    return out


def _joint_tech_partial_eps2(y: np.ndarray, blocks: Dict[str, np.ndarray]) -> float:
    """Joint-block unbiased partial epsilon^2_p for (inst + dpi + year) given taxon."""
    X_tax = np.column_stack([np.ones(len(y)), blocks["taxon"]])
    tech_mats = [blocks[k] for k in ("institution", "dpi", "year") if k in blocks]
    if not tech_mats:
        return 0.0
    X_full = np.column_stack([X_tax] + tech_mats)
    ss_res_tax = float(np.sum((y - X_tax @ np.linalg.lstsq(X_tax, y, rcond=None)[0]) ** 2))
    ss_res = float(np.sum((y - X_full @ np.linalg.lstsq(X_full, y, rcond=None)[0]) ** 2))
    rk_tax, rk_full = int(np.linalg.matrix_rank(X_tax)), int(np.linalg.matrix_rank(X_full))
    df_tech, ms_res = max(1, rk_full - rk_tax), ss_res / float(max(1, len(y) - rk_full))
    ss_tech = max(0.0, ss_res_tax - ss_res)
    return round(max(0.0, (ss_tech - float(df_tech) * ms_res) / max(1e-12, ss_tech + ss_res)), 4)


def run_gate2_nuisance_variance(df: pd.DataFrame) -> pd.DataFrame:
    gs = df[df["voucher_tier"].isin(["Tier_0_Type_Anchor", "Tier_0_Type", "Tier_1_Gold", "Tier_2_Silver"]) | (df["voucher_type_status"].fillna("").astype(str).str.strip() != "")].copy()
    top_inst = set(gs["institutionCode"].value_counts().head(20).index)
    gs["inst_grp"] = np.where(gs["institutionCode"].isin(top_inst), gs["institutionCode"].astype(str), "OTHER")
    gs["pheno_grp"] = gs["voucher_phenological_state"].fillna("unknown").astype(str)
    gs["log_ppm"] = np.log(pd.to_numeric(gs["pixels_per_mm"], errors="coerce").clip(lower=1.0))
    gs["yr_num"] = pd.to_numeric(gs["collection_year"], errors="coerce")

    def _one(spec: Tuple[Any, ...]) -> Optional[Dict[str, Any]]:
        tr, fam = spec[0], spec[1]
        if tr not in gs.columns:
            return None
        sub = _src_for_trait(gs, tr, fam)[[tr, "species_standardized", "inst_grp", "pheno_grp", "log_ppm", "yr_num"]].dropna()
        sp_cnts = sub["species_standardized"].value_counts()
        sub = sub[sub["species_standardized"].isin(sp_cnts[sp_cnts >= 8].index)]
        if len(sub) < 80 or sub["species_standardized"].nunique() < 4:
            return None
        yv = sub[tr].to_numpy(dtype=float)
        if np.std(yv) < 1e-8:
            return None
        yz = (yv - np.mean(yv)) / np.std(yv)
        blocks: Dict[str, np.ndarray] = {
            "taxon": pd.get_dummies(sub["species_standardized"], drop_first=True, dtype=float).to_numpy(),
            "institution": pd.get_dummies(sub["inst_grp"], drop_first=True, dtype=float).to_numpy(),
            "phenophase": pd.get_dummies(sub["pheno_grp"], drop_first=True, dtype=float).to_numpy(),
            "year": ((sub["yr_num"] - sub["yr_num"].mean()) / max(1e-6, sub["yr_num"].std())).to_numpy(dtype=float)[:, None],
        }
        if tr != "pixels_per_mm":
            blocks["dpi"] = ((sub["log_ppm"] - sub["log_ppm"].mean()) / max(1e-6, sub["log_ppm"].std())).to_numpy(dtype=float)[:, None]
        etas = _type2_partial_eta2(yz, blocks)
        e_tax, e_dpi, e_inst, e_yr, e_phe = etas.get("taxon", 0.0), etas.get("dpi", 0.0), etas.get("institution", 0.0), etas.get("year", 0.0), etas.get("phenophase", 0.0)
        eps2_p = _joint_tech_partial_eps2(yz, blocks)
        return {
            "trait_name": tr, "family": fam, "n_gold_silver": len(sub), "eta2_taxon": e_tax, "eta2_institution": e_inst,
            "eta2_dpi": e_dpi, "eta2_year": e_yr, "eta2_phenophase": e_phe, "eps2_tech_joint": eps2_p,
            "eta2_tech_total": eps2_p, "signal_to_tech_ratio": round(e_tax / max(0.002, eps2_p), 2),
        }
    return pd.DataFrame(_map_trait_specs(_one, TRAIT_SPECS))


def run_gate4_fna_positive_controls(df: pd.DataFrame) -> pd.DataFrame:
    gs = df[df["voucher_tier"].isin(["Tier_0_Type_Anchor", "Tier_0_Type", "Tier_1_Gold", "Tier_2_Silver"]) | (df["voucher_type_status"].fillna("").astype(str).str.strip() != "")].copy()
    def _one(spec: Tuple[Any, ...]) -> Optional[Dict[str, Any]]:
        tr, fam, _, fna_lbl, hi_taxa, lo_taxa, exp_sign = spec
        if tr not in gs.columns:
            return None
        sub = _src_for_trait(gs, tr, fam)[["species_standardized", tr]].dropna()
        sp_vc = sub["species_standardized"].value_counts(); keep_sp = sp_vc[sp_vc >= 8].index
        sub_kw = sub[sub["species_standardized"].isin(keep_sp)]
        if len(keep_sp) >= 3:
            grp_arrays = [g[tr].to_numpy(dtype=float) for _, g in sub_kw.groupby("species_standardized")]
            kw_h, kw_p = stats.kruskal(*grp_arrays)
            kw_eta2 = max(0.0, (float(kw_h) - len(grp_arrays) + 1.0) / max(1.0, len(sub_kw) - len(grp_arrays)))
        else:
            kw_h, kw_p, kw_eta2 = np.nan, np.nan, np.nan
        hi_v, lo_v = sub[sub["species_standardized"].isin(hi_taxa)][tr].to_numpy(dtype=float), sub[sub["species_standardized"].isin(lo_taxa)][tr].to_numpy(dtype=float)
        if len(hi_v) >= 5 and len(lo_v) >= 5:
            u_stat, mw_p = stats.mannwhitneyu(hi_v, lo_v, alternative="two-sided")
            r_rb = (2.0 * float(u_stat)) / (len(hi_v) * len(lo_v)) - 1.0
            med_hi, med_lo = float(np.median(hi_v)), float(np.median(lo_v))
            dir_ok = True if exp_sign == 0 else ((med_hi > med_lo) if exp_sign > 0 else (med_hi < med_lo))
        else:
            mw_p, r_rb, med_hi, med_lo, dir_ok = np.nan, np.nan, np.nan, np.nan, False
        return {
            "trait_name": tr, "family": fam, "fna_hypothesis": fna_lbl, "fna_expected_sign": int(exp_sign),
            "n_measured_gs": len(sub), "kw_h_15sp": round(float(kw_h), 2) if np.isfinite(kw_h) else np.nan,
            "kw_p_15sp": signif_f(kw_p), "kw_eta2_15sp": round(float(kw_eta2), 4) if np.isfinite(kw_eta2) else np.nan,
            "fna_high_med": round(med_hi, 3) if np.isfinite(med_hi) else np.nan, "fna_low_med": round(med_lo, 3) if np.isfinite(med_lo) else np.nan,
            "fna_rank_biserial_r": round(float(r_rb), 3) if np.isfinite(r_rb) else np.nan, "fna_mw_p": signif_f(mw_p), "fna_direction_matches": bool(dir_ok),
        }
    out = pd.DataFrame(_map_trait_specs(_one, TRAIT_SPECS))
    if not out.empty:
        valid_p = out["fna_mw_p"].fillna(1.0).to_numpy(dtype=float)
        n_m = len(valid_p); order = np.argsort(valid_p); q_vals = np.empty(n_m, dtype=float); prev = 1.0
        for rank_idx in range(n_m - 1, -1, -1):
            orig_i = order[rank_idx]; q_i = min(prev, valid_p[orig_i] * n_m / float(rank_idx + 1))
            q_vals[orig_i] = signif_f(q_i); prev = q_i
        out["fna_bh_q"] = q_vals
    return out


_DYNAMIC_SKIP_COLS = frozenset({
    "catalognumber", "plant_individual_id", "leaf_id", "species_standardized",
    "scientificname", "institutioncode", "decimallatitude", "decimallongitude",
    "collection_year", "year", "month", "day", "pixels_per_mm", "is_calibrated_mm",
    "efa_qc_pass", "ect_qc_pass", "bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2",
    "detector_class_id", "is_primary_duplicate", "duplicate_count",
})


def audit_dynamic_study_traits(
    df: pd.DataFrame,
    *,
    trait_columns: Optional[Sequence[str]] = None,
    species_col: str = "species_standardized",
    specimen_col: str = "catalogNumber",
    scale_col: str = "pixels_per_mm",
) -> Dict[str, Any]:
    """Run genus-agnostic 4-Gate Trait Validity Audit across any study's trait columns."""
    if df is None or df.empty:
        return {"n_rows": 0, "n_traits_audited": 0, "n_passed": 0, "traits": []}
    if trait_columns is not None:
        cand_cols = [str(c) for c in trait_columns if str(c) in df.columns]
    else:
        cand_cols = [
            str(c) for c in df.columns
            if str(c).lower() not in _DYNAMIC_SKIP_COLS and pd.api.types.is_numeric_dtype(df[c])
        ]
    results: List[Dict[str, Any]] = []
    log_ppm = (
        np.log(pd.to_numeric(df[scale_col], errors="coerce").clip(lower=1.0))
        if scale_col in df.columns else pd.Series(np.nan, index=df.index)
    )
    for col in cand_cols:
        vals = pd.to_numeric(df[col], errors="coerce")
        valid_mask = vals.notna() & np.isfinite(vals)
        n_obs = int(valid_mask.sum())
        if n_obs < 6:
            continue
        sub_vals = vals[valid_mask].to_numpy(dtype=float)
        if float(np.std(sub_vals)) < 1e-9:
            continue
        # Gate 1: Within-specimen repeatability (ICC when replicates exist, else coverage floor)
        icc_val = np.nan
        if specimen_col in df.columns:
            rep = df.loc[valid_mask, [specimen_col]].copy()
            rep["_v"] = sub_vals
            multi = rep.groupby(specimen_col).filter(lambda g: len(g) >= 2)
            if multi[specimen_col].nunique() >= 3:
                groups = [g["_v"].to_numpy(dtype=float) for _, g in multi.groupby(specimen_col)]
                k_bar = float(np.mean([len(g) for g in groups]))
                grand = float(np.mean(multi["_v"]))
                ss_b = sum(len(g) * (float(np.mean(g)) - grand) ** 2 for g in groups)
                ss_w = sum(float(np.sum((g - float(np.mean(g))) ** 2)) for g in groups)
                ms_b = ss_b / max(1.0, len(groups) - 1.0)
                ms_w = ss_w / max(1.0, len(multi) - len(groups))
                icc_val = max(0.0, min(1.0, (ms_b - ms_w) / max(1e-9, ms_b + (k_bar - 1.0) * ms_w)))
        coverage = n_obs / max(1, len(df))
        g1_pass = bool((np.isfinite(icc_val) and icc_val >= 0.50) or (not np.isfinite(icc_val) and coverage >= 0.70))
        # Gate 2: Range & extreme-outlier sanity (IQR-fence outlier rate <= 15%)
        q25, q75 = float(np.percentile(sub_vals, 25)), float(np.percentile(sub_vals, 75))
        iqr = max(1e-9, q75 - q25)
        out_rate = float(np.mean((sub_vals < q25 - 3.0 * iqr) | (sub_vals > q75 + 3.0 * iqr)))
        g2_pass = bool(out_rate <= 0.15)
        # Gate 3: Between-taxon biological signal (Kruskal-Wallis eta^2 across any species present)
        kw_eta2, kw_p = np.nan, np.nan
        if species_col in df.columns:
            sp_df = pd.DataFrame({"sp": df.loc[valid_mask, species_col].astype(str), "v": sub_vals})
            vc = sp_df["sp"].value_counts()
            keep_sp = vc[vc >= 3].index
            if len(keep_sp) >= 2:
                sp_sub = sp_df[sp_df["sp"].isin(keep_sp)]
                grps = [g["v"].to_numpy(dtype=float) for _, g in sp_sub.groupby("sp")]
                h_stat, p_val = stats.kruskal(*grps)
                kw_eta2 = max(0.0, (float(h_stat) - len(grps) + 1.0) / max(1.0, len(sp_sub) - len(grps)))
                kw_p = float(p_val)
        g3_pass = bool(not np.isfinite(kw_eta2) or kw_eta2 >= 0.05)
        # Gate 4: Scale/DPI invariance (|Spearman rho| vs log(pixels_per_mm) <= 0.35)
        dpi_rho = np.nan
        both_m = valid_mask & log_ppm.notna() & np.isfinite(log_ppm)
        if int(both_m.sum()) >= 6 and float(np.std(log_ppm[both_m])) > 1e-6:
            r_res = stats.spearmanr(vals[both_m], log_ppm[both_m])
            dpi_rho = float(r_res.statistic) if np.isfinite(r_res.statistic) else 0.0
        g4_pass = bool(not np.isfinite(dpi_rho) or abs(dpi_rho) <= 0.35)
        passed = bool(g1_pass and g2_pass and g3_pass and g4_pass)
        results.append({
            "trait_name": col,
            "n_obs": n_obs,
            "coverage": round(coverage, 4),
            "gate1_icc": round(float(icc_val), 4) if np.isfinite(icc_val) else None,
            "gate1_pass": g1_pass,
            "gate2_extreme_outlier_rate": round(out_rate, 4),
            "gate2_pass": g2_pass,
            "gate3_kw_eta2": round(float(kw_eta2), 4) if np.isfinite(kw_eta2) else None,
            "gate3_kw_p": signif_f(kw_p) if np.isfinite(kw_p) else None,
            "gate3_pass": g3_pass,
            "gate4_dpi_spearman_r": round(float(dpi_rho), 4) if np.isfinite(dpi_rho) else None,
            "gate4_pass": g4_pass,
            "passed_all_gates": passed,
        })
    return {
        "n_rows": int(len(df)),
        "n_traits_audited": len(results),
        "n_passed": sum(1 for r in results if r["passed_all_gates"]),
        "traits": results,
    }


