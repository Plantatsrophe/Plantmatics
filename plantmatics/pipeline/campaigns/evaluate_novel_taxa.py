#!/usr/bin/env python3
"""
Standalone & Phase-integrated independent evaluation orchestrator for putative
novel Packera taxa (`Packera sp. nov.` / `Putative_Novel_Query`).

Reads the purified genus-wide Eastern NA reference library (`00_genus_wide/02_purified_genus`
or explicit `--source-run`), ensures zero-drop retention of every candidate voucher
(including leafless, unsequenced, sterile, or ungeoreferenced sheets), resolves
explicit opt-in `novel_entity_id` groups without geographic auto-merging, runs
per-entity Step 06 coalescent divergence diagnostics when needed, executes the
5-stream dynamic-denominator consensus adjudicator, and exports:
  - Novel_Taxa_Consensus_Summary.csv
  - Novel_Taxa_Voucher_Details.csv
  - Novel_Taxa_Evaluation_Report.md
  - Figure_Novel_Taxa_Consensus_Evaluation.png (300-DPI PNG-only)
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_canonical_run_id, resolve_max_workers
from plantmatics.core.runtime.io_utils import open_sqlite_readonly
from plantmatics.harvest.curation.step01_novel_entity_utils import (
    assign_novel_entity_ids,
    detect_sympatric_novel_context,
    resolve_novel_population_override,
)
from plantmatics.harvest.curation.step01_novel_query_utils import (
    NOVEL_CONCEPT_STATUS,
    NOVEL_SPECIES_LABEL,
    load_user_query_vouchers,
)
from plantmatics.pipeline.campaigns.step07_phase_c_orchestrator import (
    collect_stage6b_varieties_and_complexes as _collect_stage6b_varieties_and_complexes,
    merge_promoted_orphan_demes as _merge_promoted_orphan_demes,
)


def _discover_latest_genus_reference_run(workspace_root: Path) -> Optional[Path]:
    runs_dir = workspace_root / "runs"
    if not runs_dir.is_dir():
        return None
    cands: List[Path] = []
    for pat in (
        "eastern_na_*/00_genus_wide/02_purified_genus",
        "eastern_na_*/00_genus_wide/01_eastern_discovery",
        "*/01_eastern_discovery",
    ):
        for p in sorted(runs_dir.glob(pat), reverse=True):
            if (p / "data" / "tables" / "triage_queue.csv").is_file() or (p / "data" / "tables" / "curated_vouchers.csv").is_file():
                cands.append(p)
    return cands[0] if cands else None


def _resolve_source_run_dir(source_run: Optional[str], workspace_root: Path) -> Path:
    if source_run and str(source_run).strip():
        raw = Path(str(source_run).strip())
        if raw.is_dir():
            return raw.resolve()
        rel = workspace_root / "runs" / str(source_run).strip()
        if rel.is_dir():
            return rel.resolve()
        raise FileNotFoundError(f"Source genus reference run not found: {source_run}")
    found = _discover_latest_genus_reference_run(workspace_root)
    if found is None:
        raise FileNotFoundError("Could not auto-discover a genus-wide reference run under runs/. Pass --source-run explicitly.")
    return found.resolve()


def _load_master_and_zero_drop_novel_vouchers(
    source_dir: Path,
    db_path: Path,
    workspace_root: Path,
    orphan_vouchers_csv: Optional[Path] = None,
) -> Dict[str, pd.DataFrame]:
    """Load purified genus-wide reference data plus 100% of `Packera sp. nov.` sheets (zero-drop)."""
    run_id = resolve_canonical_run_id(run_dir=source_dir, workspace_root=workspace_root)
    uq_map = load_user_query_vouchers(workspace_root)
    master_df, cyto_sum_df, geno_samp_df = pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    hist_c_df, vhc_df = pd.DataFrame(), pd.DataFrame()
    emp_cyto_by_cat: Dict[str, int] = {}

    if db_path.is_file():
        conn = open_sqlite_readonly(db_path)
        try:
            tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type IN ('table', 'view')").fetchall()}
            if "v_integrative_triage_master" in tbls:
                from plantmatics.core.db.store.db import build_run_scoped_master_view_sql_py
                mv_sql = build_run_scoped_master_view_sql_py(conn) or "SELECT * FROM v_integrative_triage_master WHERE run_id = :run_id"
                master_df = pd.read_sql_query(mv_sql, conn, params={"run_id": run_id})
            if "taxon_cytology_summary" in tbls:
                cyto_sum_df = pd.read_sql_query("SELECT * FROM taxon_cytology_summary", conn)
            if "cytological_records" in tbls:
                for cat_c, pl_c, tr_c in conn.execute("SELECT catalogNumber, ploidy_level, cytology_linkage_tier FROM cytological_records WHERE catalogNumber IS NOT NULL AND ploidy_level IS NOT NULL").fetchall():
                    if (not str(tr_c or "").strip() or str(tr_c).strip().upper().startswith(("C1_", "C2_"))) and str(cat_c or "").strip():
                        emp_cyto_by_cat[str(cat_c).strip().upper()] = int(pl_c)
            if "genomic_samples" in tbls:
                geno_samp_df = pd.read_sql_query("SELECT * FROM genomic_samples", conn)
            if "historical_infraspecific_concepts" in tbls:
                hist_c_df = pd.read_sql_query("SELECT * FROM historical_infraspecific_concepts", conn)
            if "voucher_historical_concepts" in tbls:
                vhc_df = pd.read_sql_query("SELECT * FROM voucher_historical_concepts WHERE COALESCE(is_superseded_by_specialist, 0) = 0", conn)
            # Zero-drop recovery: append any Putative_Novel_Query voucher in Tier A `vouchers` missing from `master_df`
            if "vouchers" in tbls:
                nov_v = pd.read_sql_query(
                    "SELECT v.*, ec.fine_soil_ph, ec.fine_soil_sand, ec.fine_soil_clay, ec.soil_silt_pct, "
                    "ec.fine_soil_cec, ec.fine_cfvo_pct, ec.fine_bedrock_depth_cm, ec.elevation_m, "
                    "ec.topo_slope_deg, ec.topo_tri_500m, ec.sgmc_lithology_class, ec.is_rock_outcrop, "
                    "ec.is_nwi_wetland, ec.soil_ca_mg_molar_ratio, ec.soil_carbonate_c_pct, "
                    "ec.bio1_temp_mean, ec.bio5_max_temp_warmest_month, ec.bio6_min_temp_coldest_month, "
                    "ec.bio12_precip_annual, ec.bio15_precip_seasonality, ec.bio18_precip_warmest_qtr "
                    "FROM vouchers v LEFT JOIN environmental_cache ec "
                    "ON ec.lat_lon_key = COALESCE("
                    "CASE WHEN v.decimalLatitude IS NOT NULL AND v.decimalLongitude IS NOT NULL "
                    "THEN printf('%.5f_%.5f', v.decimalLatitude, v.decimalLongitude) ELSE NULL END, "
                    "(SELECT ec2.lat_lon_key FROM environmental_cache ec2 WHERE ec2.catalogNumber = v.catalogNumber LIMIT 1)) "
                    "WHERE v.species_standardized = ? OR v.concept_synonymy_status = ?",
                    conn,
                    params=(NOVEL_SPECIES_LABEL, NOVEL_CONCEPT_STATUS),
                )
                if not nov_v.empty and "genetic_lineage_assignments" in tbls and "genomic_samples" in tbls:
                    gla_nov = pd.read_sql_query(
                        "SELECT COALESCE(gla.catalogNumber, gs.catalogNumber) AS catalogNumber, "
                        "gs.geno_quality_pass, gs.inferred_cytotype, gs.ploidy_level AS geno_ploidy_level, "
                        "gla.geno_predicted_taxon, gla.geno_posterior_prob, gla.is_geno_admixed, "
                        "gla.geno_parent_1, gla.geno_parent_2, gla.nearest_tree_sister_taxon, "
                        "gla.interspecific_ancestry_q12, gla.hybrid_generation_class, "
                        "gla.coancestry_cluster, gla.f_branch_max, gla.coalescent_gdi "
                        "FROM genetic_lineage_assignments gla "
                        "JOIN genomic_samples gs ON gs.genetic_sample_id = gla.genetic_sample_id "
                        "WHERE gla.run_id = ? AND COALESCE(gla.catalogNumber, gs.catalogNumber) IS NOT NULL",
                        conn,
                        params=(run_id,),
                    )
                    if not gla_nov.empty:
                        gla_nov = gla_nov.drop_duplicates(subset=["catalogNumber"], keep="first")
                        nov_v = nov_v.drop(columns=[c for c in gla_nov.columns if c != "catalogNumber" and c in nov_v.columns], errors="ignore")
                        nov_v = nov_v.merge(gla_nov, on="catalogNumber", how="left")
            else:
                nov_v = pd.DataFrame()
        finally:
            conn.close()
    else:
        nov_v = pd.DataFrame()

    if master_df.empty:
        for rel in ("data/tables/triage_queue.csv", "data/tables/multimodal_conflict_flags.csv", "data/tables/morphometric_flags.csv", "data/tables/curated_vouchers.csv"):
            cp = source_dir / rel
            if cp.is_file() and cp.stat().st_size > 0:
                master_df = pd.read_csv(cp, low_memory=False)
                break
    if master_df.empty:
        raise RuntimeError(f"No reference voucher table found for source run {source_dir} (run_id={run_id}).")

    # Left-join any CSV-only Step 05/07 columns (e.g., habitat_text_class, conformal_prediction_set) when missing in SQLite
    for rel in ("data/tables/morphometric_flags.csv", "data/tables/multimodal_conflict_flags.csv", "data/tables/triage_queue.csv"):
        cp = source_dir / rel
        if not (cp.is_file() and cp.stat().st_size > 0):
            continue
        cdf = pd.read_csv(cp, low_memory=False)
        if "catalogNumber" not in cdf.columns:
            continue
        add_cols = [c for c in ("conformal_prediction_set", "habitat_text_class", "is_active_anthesis", "lithic_outcrop_index", "wetland_seepage_index", "summer_moisture_deficit_idx") if c in cdf.columns and (c not in master_df.columns or master_df[c].isna().all())]
        if add_cols:
            cdf_dedup = cdf.drop_duplicates(subset=["catalogNumber"], keep="first")[["catalogNumber", *add_cols]]
            master_df = master_df.drop(columns=[c for c in add_cols if c in master_df.columns], errors="ignore")
            master_df = master_df.merge(cdf_dedup, on="catalogNumber", how="left")

    # Zero-drop recovery for missing novel vouchers (e.g., leafless NCU00445858 / VAL2)
    if not nov_v.empty and "catalogNumber" in master_df.columns:
        have_cats = set(master_df["catalogNumber"].astype(str).str.strip().str.upper())
        miss_nov = nov_v[~nov_v["catalogNumber"].astype(str).str.strip().str.upper().isin(have_cats)].copy()
        if not miss_nov.empty:
            master_df = pd.concat([master_df, miss_nov], ignore_index=True)

    # Restore Packera sp. nov. label for any voucher in user_query_vouchers.csv or Putative_Novel_Query
    if "catalogNumber" in master_df.columns:
        cat_u = master_df["catalogNumber"].astype(str).str.strip().str.upper()
        is_uq = cat_u.isin(set(uq_map.keys()))
        cs_s = master_df["concept_synonymy_status"].fillna("").astype(str).str.strip() if "concept_synonymy_status" in master_df.columns else pd.Series("", index=master_df.index)
        nov_m = is_uq | (cs_s == NOVEL_CONCEPT_STATUS)
        if "species_standardized" not in master_df.columns:
            master_df["species_standardized"] = ""
        master_df.loc[nov_m, "species_standardized"] = NOVEL_SPECIES_LABEL
        master_df.loc[nov_m, "concept_synonymy_status"] = NOVEL_CONCEPT_STATUS
        if "is_type_specimen" in master_df.columns:
            if pd.api.types.is_numeric_dtype(master_df["is_type_specimen"]):
                master_df.loc[nov_m, "is_type_specimen"] = 0
            else:
                master_df["is_type_specimen"] = master_df["is_type_specimen"].astype("object")
                master_df.loc[nov_m, "is_type_specimen"] = False
        if "type_status" in master_df.columns:
            master_df["type_status"] = master_df["type_status"].astype("object")
            master_df.loc[nov_m, "type_status"] = None
        for pc in ("voucher_ploidy_level", "geno_ploidy_level", "voucher_sporophytic_2n"):
            if pc in master_df.columns: master_df.loc[nov_m, pc] = pd.NA
        for sc in ("cytology_linkage_tier", "taxon_reported_cytotypes"):
            if sc in master_df.columns:
                master_df[sc] = master_df[sc].astype("object"); master_df.loc[nov_m, sc] = None
        if emp_cyto_by_cat and "voucher_ploidy_level" in master_df.columns:
            for ridx in master_df.index[nov_m]:
                if (cu := str(master_df.at[ridx, "catalogNumber"] or "").strip().upper()) in emp_cyto_by_cat:
                    master_df.at[ridx, "voucher_ploidy_level"] = emp_cyto_by_cat[cu]
                    if "cytology_linkage_tier" in master_df.columns: master_df.at[ridx, "cytology_linkage_tier"] = "C1_Direct_Cytovoucher"

    # Enforce authoritative VAL1 vs VAL2 population_id on genomic_samples in memory
    if not geno_samp_df.empty and "catalogNumber" in geno_samp_df.columns:
        ov_s = geno_samp_df["catalogNumber"].map(lambda c: resolve_novel_population_override(c, uq_map))
        has_ov = ov_s.notna() & (ov_s.astype(str).str.len() > 0)
        if has_ov.any():
            geno_samp_df.loc[has_ov, "population_id"] = ov_s[has_ov]

    master_df = _merge_promoted_orphan_demes(master_df, orphan_vouchers_csv)
    eff_pdir = source_dir.parent.parent if source_dir.parent.name == "00_genus_wide" else None
    if eff_pdir is not None:
        from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import apply_wave_b1_ledger_evictions
        master_df = apply_wave_b1_ledger_evictions(master_df, eff_pdir)
    master_df = assign_novel_entity_ids(master_df, workspace_root=workspace_root, user_q_map=uq_map)
    master_df = detect_sympatric_novel_context(master_df, max_km=5.0, genomic_samples=geno_samp_df.to_dict(orient="records") if not geno_samp_df.empty else None, workspace_root=workspace_root, user_q_map=uq_map)
    return {"master_df": master_df, "cyto_sum_df": cyto_sum_df, "geno_samp_df": geno_samp_df, "hist_c_df": hist_c_df, "vhc_df": vhc_df}


def _ensure_per_entity_gdi_table(
    source_dir: Path,
    out_dir: Path,
    workspace_root: Path,
    geno_samp_df: pd.DataFrame,
    threads: int,
) -> Optional[Path]:
    """Return a per-entity `coalescent_gdi_delimitation.csv` with VAL1/VAL2 separated and sister-theta proxies."""
    src_gdi = source_dir / "outputs" / "genomics" / "coalescent_gdi_delimitation.csv"
    if src_gdi.is_file() and src_gdi.stat().st_size > 0:
        try:
            gdf = pd.read_csv(src_gdi)
            taxa_g = set(gdf["taxon"].astype(str).tolist()) if "taxon" in gdf.columns else set()
            if "sister_theta_gdi_proxy" in gdf.columns and any(t.startswith("Packera sp. nov._PAC") for t in taxa_g):
                return src_gdi
        except Exception:
            pass

    parsed_src = source_dir / "outputs" / "reports" / "parsed_genomic_samples.csv"
    dosage_src = source_dir / "outputs" / "reports" / "allele_dosage_matrix.tsv"
    genomics_dir = workspace_root / "data" / "genomics"
    if not (parsed_src.is_file() and (dosage_src.is_file() or any(genomics_dir.rglob("*.phy")))):
        return src_gdi if src_gdi.is_file() else None

    coal_dir = out_dir / "coalescent_audit"
    coal_dir.mkdir(parents=True, exist_ok=True)
    # Build refreshed parsed_genomic_samples.csv with authoritative VAL1/VAL2 population_ids
    uq_map = load_user_query_vouchers(workspace_root)
    ps_df = pd.read_csv(parsed_src, low_memory=False)
    if "catalogNumber" in ps_df.columns:
        ov_ps = ps_df["catalogNumber"].map(lambda c: resolve_novel_population_override(c, uq_map))
        has_ps = ov_ps.notna() & (ov_ps.astype(str).str.len() > 0)
        if has_ps.any():
            ps_df.loc[has_ps, "population_id"] = ov_ps[has_ps]
    refreshed_ps = coal_dir / "parsed_genomic_samples_entities.csv"
    ps_df.to_csv(refreshed_ps, index=False)

    env = os.environ.copy()
    env["PLANTMATICS_MAX_WORKERS"] = str(max(1, int(threads)))
    env["PLANTMATICS_SKIP_BPP"] = "1"
    for _bk in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[_bk] = "1"
    cmd = [
        sys.executable,
        str(workspace_root / "plantmatics" / "genomics" / "coalescent" / "step06_coalescent_delimitation.py"),
        "--genomics-dir", str(genomics_dir),
        "--out-dir", str(coal_dir),
        "--parsed-samples", str(refreshed_ps),
        "--n-boot", "200",
    ]
    if dosage_src.is_file():
        cmd.extend(["--dosage-tsv", str(dosage_src)])
    res = subprocess.run(cmd, cwd=str(workspace_root), env=env, capture_output=True, text=True)
    out_gdi = coal_dir / "coalescent_gdi_delimitation.csv"
    if res.returncode == 0 and out_gdi.is_file():
        return out_gdi
    return src_gdi if src_gdi.is_file() else None


def _write_novel_taxa_markdown_report(
    ent_df: pd.DataFrame, out_md: Path, source_dir: Path, voucher_csv: Optional[Path] = None, threads: Optional[int] = None,
) -> Path:
    """Write plain-language empirical evaluation dossier and provisional FSUS diagnostic key."""
    from plantmatics.publication.keys.fsus_key_formatter import build_novel_taxa_fsus_key_section, read_csv_dicts
    lines: List[str] = [
        "# Independent Evaluation of Putative Novel *Packera* Taxa (*Packera sp. nov.*)", "",
        f"I evaluated **{len(ent_df)}** putative novel candidate entities spanning **{int(ent_df['n_vouchers'].sum())}** herbarium vouchers independently against the purified Eastern North America reference library in `{source_dir.name}`.",
        "Every voucher remains explicitly designated as a non-type (`is_type_specimen = FALSE`) in tables and figures; catalog numbers below are listed strictly as candidate potential type vouchers pending formal publication.",
        "No voucher was dropped for missing evidence. Dynamic-denominator scoring divides divergent stream counts strictly by evaluable streams (`n_divergent / n_evaluable`), and ungrouped sympatric sheets stay individual per-voucher evaluations (labeled by herbarium catalogNumber) with zero geographic auto-merging.",
        "", "## Executive Consensus Summary", "",
        "| Entity ID | Vouchers | Geography | Morph | Eco | Pheno | Geno | Cyto | Consensus | Recommended Rank | Target Sister or Parent |",
        "| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |",
    ]
    ent_records = ent_df.to_dict(orient="records")
    for r in ent_records:
        lines.append(
            f"| `{r['novel_entity_id']}` | {int(r['n_vouchers'])} | {r['states_counties']} | {r['stream_morphology']} | "
            f"{r['stream_ecology']} | {r['stream_phenology']} | {r['stream_phylogenomics']} | {r['stream_cytology']} | "
            f"`{r['consensus_fraction']}` | **{r['recommended_rank']}** | {r['target_parent_or_sister']} |"
        )

    def _fv(val: Any, default: str = "NA") -> str:
        if val is None or (isinstance(val, float) and pd.isna(val)):
            return default
        s = str(val).strip()
        return default if (not s or s.lower() in ("nan", "none", "null")) else s

    ref_tq = source_dir / "data" / "tables" / "triage_queue.csv"
    v_rows = read_csv_dicts(voucher_csv) if voucher_csv else []
    fsus_key_md = build_novel_taxa_fsus_key_section(
        ent_df.to_dict(orient="records"), v_rows, ref_tq,
        out_md=out_md.parent / "Novel_Taxa_FSUS_Key.md", threads=threads,
    ).strip() if ref_tq.is_file() else ""
    if fsus_key_md:
        lines.extend(["", fsus_key_md])

    lines.extend(["", "## Per-Entity Taxonomic Dossiers", ""])
    for r in ent_records:
        lines.append(f"### `{r['novel_entity_id']}`: {r['recommended_label']}")
        v_rec = _fv(r.get("voucher_record_numbers"), "")
        rec_sfx = f" | Field / Project Voucher No.: `{v_rec}`" if v_rec else ""
        lines.append(f"* **Candidate Potential Type Vouchers (Not Published Types):** `{r['catalog_numbers']}`{rec_sfx} ({r['states_counties']})")
        if g_cav := _fv(r.get("geno_sampling_caveat"), ""):
            lines.append(f"* **Genomic Reference Library Note:** {g_cav}.")
        lines.append(f"* **Consensus Score:** `{r['consensus_fraction']}` divergent streams across {int(r['n_evaluable_streams'])}/5 evaluable streams (missing: `{_fv(r.get('missing_streams_list'), 'None')}`).")
        sz_sfx = f", basal blade = `{_fv(r.get('basal_blade_length_mm_med'))} mm`, size Z vs. sister = `{_fv(r.get('size_z_vs_sister'))}`" if _fv(r.get("basal_blade_length_mm_med"), "") else ""
        mt_sfx = f" [tier: `{_fv(r.get('morph_evidence_tier'))}`]" if _fv(r.get("morph_evidence_tier"), "") else ""
        mv_sfx = f"; matched Stage 6B variety = `{_fv(r.get('matched_confirmed_variety'))}`" if _fv(r.get("matched_confirmed_variety"), "") else ""
        lines.append(f"* **Morphology ({r['stream_morphology']}{mt_sfx}):** nearest congener = `{_fv(r.get('morph_nearest_taxon'))}`, conformal prediction set = `{_fv(r.get('conformal_prediction_set'))}`, local complex set = `{_fv(r.get('local_complex_conformal_set'))}`, OSR p = `{_fv(r.get('open_set_novelty_p'))}`, pairwise sister D = `{_fv(r.get('morph_D_vs_sister'))}`{sz_sfx}{mv_sfx}.")
        lines.append(f"* **Ecology & Substrate ({r['stream_ecology']}):** `edaphic_z_vs_sister = {_fv(r.get('edaphic_z_vs_sister'))}`, `min_congener_edaphic_z = {_fv(r.get('min_congener_edaphic_z'))}` (nearest eco: `{_fv(r.get('nearest_eco_congener'))}`), `clim_z_vs_sister = {_fv(r.get('clim_z_vs_sister'))}`, substrate note: `{_fv(r.get('substrate_contrast_note'))}`.")
        lines.append(f"* **Phenology ({r['stream_phenology']}):** circular Hopkins offset vs. sister = `{_fv(r.get('delta_doy_vs_sister'))}` days.")
        lines.append(f"* **Phylogenomics ({r['stream_phylogenomics']}):** sister = `{_fv(r.get('geno_sister_taxon'))}`, `d_xy = {_fv(r.get('geno_d_xy'))}`, `coalescent_gdi = {_fv(r.get('coalescent_gdi'))}`, `sister_theta_gdi_proxy = {_fv(r.get('sister_theta_gdi_proxy'))}`, `dxy / theta_sister = {_fv(r.get('dxy_to_sister_theta_ratio'))}`, `Q12 = {_fv(r.get('interspecific_ancestry_q12'))}`, coancestry cluster = `{_fv(r.get('coancestry_cluster'))}` (exclusive = `{r['coancestry_exclusive']}`).")
        lines.append(f"* **Cytology ({r['stream_cytology']}):** empirical voucher count = `{_fv(r.get('entity_cytotype'), 'uncounted (NA)')}`; target species *sensu stricto* literature reference = `{_fv(r.get('sister_cytotype'))}`.")
        if bool(r.get("sympatric_context_flag")):
            lines.append(f"* **Sympatric Contact / Convergence Alert:** Co-occurs within 5 km of congeners (`{_fv(r.get('sympatric_congeners'), 'None')}`) and other candidate entities (`{_fv(r.get('sympatric_novel_entities'), 'None')}`). Morphospace intermediacy flag = `{r['sympatric_morph_intermediate']}`.")
        lines.append(f"* **Required Follow-Up Checklist:** {_fv(r.get('follow_up_checklist'), 'Ready for formal taxonomic manuscript preparation.')}")
        lines.append("")
    out_md.write_text("\n".join(lines), encoding="utf-8")
    return out_md


def run_novel_taxa_evaluation(
    source_run: Optional[str] = None,
    out_dir: Optional[Path] = None,
    db_path: Optional[Path] = None,
    workspace_root: Path = PROJECT_ROOT,
    threads: Optional[int] = None,
    parent_dir: Optional[Path] = None,
    orphan_demes_csv: Optional[Path] = None,
    orphan_vouchers_csv: Optional[Path] = None,
    warm_sock: str = "",
) -> Dict[str, Any]:
    """Execute independent 5-stream evaluation for all putative novel entities."""
    eff_threads = int(threads) if (threads is not None and int(threads) >= 1) else resolve_max_workers()
    ws = Path(workspace_root).resolve()
    src_dir = _resolve_source_run_dir(source_run, ws)
    eff_db = Path(db_path).resolve() if db_path else (ws / "data" / "plantmatics.sqlite")
    if out_dir is None:
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        out_dir = ws / "runs" / f"novel_taxa_{stamp}"
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_dir / "_inputs"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    loaded = _load_master_and_zero_drop_novel_vouchers(src_dir, eff_db, ws, orphan_vouchers_csv=orphan_vouchers_csv)
    s6b_df, comp_df = _collect_stage6b_varieties_and_complexes(parent_dir, src_dir)
    master_csv, cyto_csv, geno_csv = tmp_dir / "master_with_novel.csv", tmp_dir / "taxon_cytology_summary.csv", tmp_dir / "genomic_samples.csv"
    s6b_csv, comp_csv = tmp_dir / "stage6b_varieties.csv", tmp_dir / "complex_peers.csv"
    hc_csv, vhc_csv = tmp_dir / "historical_concepts.csv", tmp_dir / "voucher_historical_concepts.csv"
    loaded["master_df"].to_csv(master_csv, index=False)
    loaded["cyto_sum_df"].to_csv(cyto_csv, index=False)
    loaded["geno_samp_df"].to_csv(geno_csv, index=False)
    s6b_df.to_csv(s6b_csv, index=False); comp_df.to_csv(comp_csv, index=False)
    loaded["hist_c_df"].to_csv(hc_csv, index=False); loaded["vhc_df"].to_csv(vhc_csv, index=False)

    gdi_csv = _ensure_per_entity_gdi_table(src_dir, out_dir, ws, loaded["geno_samp_df"], threads=eff_threads)
    summary_csv, voucher_csv = out_dir / "Novel_Taxa_Consensus_Summary.csv", out_dir / "Novel_Taxa_Voucher_Details.csv"
    plate_png, report_md = out_dir / "Figure_Novel_Taxa_Consensus_Evaluation.png", out_dir / "Novel_Taxa_Evaluation_Report.md"

    defer_figs = os.environ.get("PLANTMATICS_DEFER_FIGURES", "0") == "1" or os.environ.get("PLANTMATICS_SKIP_FIGURES", "0") == "1"
    r_driver = tmp_dir / "run_novel_eval.R"
    r_driver.write_text(
        "\n".join([
            'if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)',
            'source("plantmatics/figures/shared/theme_plantmatics_pub.R")',
            'source("plantmatics/synthesis/discovery/step07_novel_entity_consensus.R")',
            'source("plantmatics/figures/synth_plates/step07_novel_taxa_figures.R")',
            '.rc <- function(p) if (nzchar(p) && file.exists(p) && file.info(p)$size > 5L) utils::read.csv(p, stringsAsFactors = FALSE) else NULL',
            f'master_df <- utils::read.csv({json.dumps(str(master_csv))}, stringsAsFactors = FALSE)',
            f'cyto_df <- .rc({json.dumps(str(cyto_csv))}); geno_df <- .rc({json.dumps(str(geno_csv))})',
            f'gdi_df <- .rc({json.dumps(str(gdi_csv) if gdi_csv else "")}); s6b_df <- .rc({json.dumps(str(s6b_csv))}); cmp_df <- .rc({json.dumps(str(comp_csv))})',
            f'hc_df <- .rc({json.dumps(str(hc_csv))}); vhc_df <- .rc({json.dumps(str(vhc_csv))})',
            f'res <- evaluate_novel_entity_consensus(master_df, user_q_csv = {json.dumps(str(ws / "data" / "taxonomy" / "user_query_vouchers.csv"))}, cytology_summary_df = cyto_df, genomic_samples_df = geno_df, gdi_delim_df = gdi_df, stage6b_varieties_df = s6b_df, complex_peers_df = cmp_df, historical_concepts_df = hc_df, vhc_df = vhc_df)',
            f'utils::write.csv(res$entity_summary, {json.dumps(str(summary_csv))}, row.names = FALSE)',
            f'utils::write.csv(res$voucher_details, {json.dumps(str(voucher_csv))}, row.names = FALSE)',
            'nov_cats <- if (nrow(res$voucher_details) > 0L) unique(as.character(res$voucher_details$catalogNumber)) else character(0)',
            'ref_df <- master_df[!(as.character(master_df$catalogNumber) %in% nov_cats), , drop = FALSE]',
            f'if (!{ "TRUE" if defer_figs else "FALSE" } && nrow(res$entity_summary) > 0L) render_novel_taxa_consensus_plate_png(ref_df, res$voucher_details, res$entity_summary, out_png = {json.dumps(str(plate_png))})',
            'cat(sprintf("NOVEL_EVAL_DONE n_entities=%d n_vouchers=%d\\n", nrow(res$entity_summary), nrow(res$voucher_details)))',
        ]) + "\n",
        encoding="utf-8",
    )

    env = os.environ.copy()
    env["PLANTMATICS_MAX_WORKERS"] = str(eff_threads)
    for _bk in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[_bk] = "1"
    eff_sock = warm_sock or env.get("PLANTMATICS_WARM_R_SOCK", "")
    if eff_sock and os.path.exists(eff_sock) and env.get("PLANTMATICS_NO_WARM_R") != "1":
        py_bin = str(ws / ".venv" / "bin" / "python") if (ws / ".venv" / "bin" / "python").is_file() else sys.executable
        r_cmd = [py_bin, str(ws / "plantmatics" / "core" / "runtime" / "r_stage_daemon.py"), "exec", "--socket", eff_sock, "--script", str(r_driver), "--cwd", str(ws)]
    else:
        r_cmd = ["Rscript", str(r_driver)]
    proc = subprocess.run(r_cmd, cwd=str(ws), env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"R novel taxa evaluation failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    ent_df = pd.read_csv(summary_csv) if summary_csv.is_file() and summary_csv.stat().st_size > 0 else pd.DataFrame()
    if not ent_df.empty:
        _write_novel_taxa_markdown_report(ent_df, report_md, src_dir, voucher_csv=voucher_csv, threads=eff_threads)

    followup_manifest: Optional[Dict[str, Any]] = None
    if not ent_df.empty and os.environ.get("PLANTMATICS_SKIP_FOLLOWUP_RECRUITMENT") != "1":
        from plantmatics.pipeline.campaigns.recruit_and_map_delimited_taxa import (
            PHASE_C2_TRIGGER_RANKS,
            run_followup_recruitment_and_mapping,
        )
        has_trig = "recommended_rank" in ent_df.columns and ent_df["recommended_rank"].fillna("").astype(str).isin(PHASE_C2_TRIGGER_RANKS).any()
        if has_trig and parent_dir is None:
            try:
                followup_manifest = run_followup_recruitment_and_mapping(
                    source_run_dir=src_dir, out_dir=out_dir / "followup_annotation_and_ranges",
                    novel_dir=out_dir, db_path=eff_db, workspace_root=ws, threads=eff_threads,
                    warm_sock=eff_sock, skip_figures=defer_figs, sync_tier_b_db=False,
                )
            except Exception as exc_f:
                followup_manifest = {"warning": f"{type(exc_f).__name__}: {exc_f}"}

    manifest = {
        "source_run": str(src_dir),
        "out_dir": str(out_dir),
        "n_entities": int(len(ent_df)),
        "n_vouchers": int(ent_df["n_vouchers"].sum()) if (not ent_df.empty and "n_vouchers" in ent_df.columns) else 0,
        "summary_csv": str(summary_csv),
        "voucher_csv": str(voucher_csv),
        "report_md": str(report_md),
        "plate_png": str(plate_png) if plate_png.is_file() else None,
        "gdi_csv": str(gdi_csv) if gdi_csv else None,
        "orphan_demes_csv": str(orphan_demes_csv) if orphan_demes_csv else None,
        "followup_manifest": followup_manifest,
    }
    (out_dir / "novel_taxa_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Independent 5-stream evaluation of Packera sp. nov. candidate taxa.")
    parser.add_argument("--source-run", type=str, default=None, help="Purified genus-wide reference run path or ID under runs/.")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory (default: runs/novel_taxa_YYYYMMDD_HHMMSS/).")
    parser.add_argument("--db", type=Path, default=None, help="Path to SQLite WAL database (default: data/plantmatics.sqlite).")
    parser.add_argument("--parent-dir", type=Path, default=None, help="Parent monograph dir for Stage 6B variety contrasts.")
    parser.add_argument("--orphan-demes-csv", type=Path, default=None, help="Phase C1 orphan_and_swarm_demes.csv path.")
    parser.add_argument("--orphan-vouchers-csv", type=Path, default=None, help="Phase C1 orphan_and_swarm_vouchers.csv path.")
    parser.add_argument("--threads", "-j", type=int, default=None, help="Worker thread count (default: auto).")
    args = parser.parse_args(list(argv) if argv is not None else None)
    res = run_novel_taxa_evaluation(
        source_run=args.source_run, out_dir=args.out_dir, db_path=args.db, threads=args.threads,
        parent_dir=args.parent_dir, orphan_demes_csv=args.orphan_demes_csv, orphan_vouchers_csv=args.orphan_vouchers_csv,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
