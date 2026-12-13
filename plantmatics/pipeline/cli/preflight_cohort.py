#!/usr/bin/env python3
"""Unified preflight cohort balancing, filtering, and SQLite sync entrypoint."""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Optional, Sequence, Set

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_canonical_run_id, resolve_target_genus
from plantmatics.core.db.store.db import get_db_connection, reconcile_curated_vouchers_csv_with_db
from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.harvest.intake.universal_taxon_standardizer import standardize_vascular_taxon
from plantmatics.core.runtime.io_utils import open_sqlite_readonly
from plantmatics.harvest.authority.step01_locus_classicus_topotypes import resolve_preserved_cohort_catalog_numbers
from plantmatics.harvest.spatial.step01_neighbor_calibration import select_calibrated_complex_neighbors
from plantmatics.harvest.curation.step01_novel_query_utils import NOVEL_SPECIES_LABEL, apply_curated_overrides_and_g1_rerouting, attach_routed_novel_queries
from plantmatics.harvest.authority.taxonomy_authority import (
    apply_corpus_authority_tiers,
    evaluate_eastern_na_cohort_filter,
    select_cascading_outgroup_anchors,
    spatially_balance_and_thin_vouchers,
)
from plantmatics.harvest.spatial.usda_plants_ranges import filter_vouchers_by_usda_county_range
from plantmatics.pipeline.cli.preflight_cohort_helpers import (
    build_habitat_stratum_map,
    commit_preflight_sqlite_state,
    compute_voucher_sync_updates,
    hydrate_voucher_cols_from_db,
    link_cropped_capitula_patches,
    load_g1_dna_catalogs,
    load_sqlite_usda_meta,
    norm_pid,
    resolve_preflight_taxon,
    write_df_atomic,
)
from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import (
    inject_passive_reassigned_vouchers,
    resolve_triage_evictions,
)

_TIER_MAP = {
    "tier_1_gold": "Tier_1_Gold", "gold": "Tier_1_Gold", "tier_1": "Tier_1_Gold", "tier1": "Tier_1_Gold", "1": "Tier_1_Gold",
    "tier_1_2_gold_silver": "Tier_1_2_Gold_Silver", "gold_silver": "Tier_1_2_Gold_Silver", "gold+silver": "Tier_1_2_Gold_Silver",
    "tier_2_silver": "Tier_2_Silver", "silver": "Tier_2_Silver", "tier_2": "Tier_2_Silver", "tier2": "Tier_2_Silver", "2": "Tier_2_Silver",
    "tier_3_bronze": "Tier_3_Bronze", "bronze": "Tier_3_Bronze", "tier_3": "Tier_3_Bronze", "tier3": "Tier_3_Bronze", "3": "Tier_3_Bronze",
}


def _arg(argv: Sequence[str], idx: int, default: str = "") -> str:
    return argv[idx] if len(argv) > idx else default


def _parse_taxa_csv(raw_csv: str) -> Set[str]:
    out: Set[str] = set()
    active_g = resolve_target_genus()
    allow_any = active_g.lower() != "packera"
    for item in (raw_csv or "").split(","):
        tok = item.strip()
        if tok and (std := standardize_vascular_taxon(tok, target_genus=active_g, allow_any_genus=allow_any)):
            out.add(std)
    return out


def run_preflight_cohort(argv: Sequence[str]) -> int:
    """Execute preflight cohort subsetting, authority tiering, USDA audit, thinning, and SQLite registration."""
    run_dir = Path(_arg(argv, 0)).resolve()
    root_data = Path(_arg(argv, 1)).resolve()
    focal_raw = _arg(argv, 2).strip()
    exclude_csv = _arg(argv, 3).strip()
    intraspecific_mode = _arg(argv, 4).lower() == "true"
    gold_anchors = int(_arg(argv, 5, "75") or 75)
    determiner_tier_raw = _arg(argv, 6).strip()
    exclude_misidentified = _arg(argv, 7, "false").lower() == "true"
    triage_source_raw = _arg(argv, 8, "ALL").strip() or "ALL"
    auto_neighbors_flag = _arg(argv, 9, "false").lower() == "true"
    min_affinity_val = float(_arg(argv, 10, "0.03") or 0.03)
    spatial_thin_km = float(_arg(argv, 11, "0") or 0.0)
    max_per_state = int(_arg(argv, 12).strip()) if _arg(argv, 12).strip() else None
    max_per_region = int(_arg(argv, 13).strip()) if _arg(argv, 13).strip() else None
    no_spatial_weights = _arg(argv, 14, "false").lower() == "true"
    reuse_canonical = _arg(argv, 15, "false").lower() == "true"
    custom_taxa_csv = _arg(argv, 16).strip()
    seed_data = Path(_arg(argv, 17).strip()).resolve() if _arg(argv, 17).strip() else root_data
    start_step_val = int(_arg(argv, 18).strip()) if _arg(argv, 18).strip().isdigit() else 1
    usda_filter_arg = _arg(argv, 19).strip().lower()
    usda_buffer_arg = float(_arg(argv, 20, "50.0") or 50.0)
    usda_exempt_gold_arg = _arg(argv, 21, "true").strip().lower() != "false"
    proj_root_arg = Path(_arg(argv, 22).strip()).resolve() if _arg(argv, 22).strip() else root_data.parent
    eff_geo_scope = _arg(argv, 23, "eastern_na").strip().lower() or "eastern_na"
    inc_west_pf = _arg(argv, 24, "false").strip().lower() == "true"
    reassigned_from_raw = _arg(argv, 25).strip()

    target_tier = _TIER_MAP.get(determiner_tier_raw.lower(), determiner_tier_raw) if determiner_tier_raw else ""
    custom_taxa = _parse_taxa_csv(custom_taxa_csv)
    exclude_taxa = _parse_taxa_csv(exclude_csv)
    active_g = resolve_target_genus()
    focal_std_req = (
        standardize_vascular_taxon(focal_raw, target_genus=active_g, allow_any_genus=(active_g.lower() != "packera"))
        if focal_raw else None
    )
    requested_taxa = set(custom_taxa)
    if focal_std_req:
        requested_taxa.add(focal_std_req)

    tables_dir = run_dir / "data" / "tables"
    csv_path = tables_dir / "curated_vouchers.csv"
    non_demo_pf = os.environ.get("PLANTMATICS_DEMO_MODE") != "1" and os.environ.get("PLANTMATICS_DEMO_MODE") != "1"
    target_db_path = os.environ.get("PLANTMATICS_DB_PATH") or os.environ.get("PLANTMATICS_DB_PATH") or str(root_data / "plantmatics.sqlite")

    # Single shared read-only SQLite connection across voucher sync, hydration, G1 DNA lookup, synonyms, & exsiccatae check
    ro_conn = None
    if non_demo_pf and Path(target_db_path).is_file():
        try:
            ro_conn = get_db_connection(db_path=target_db_path, init_schema=False, read_only=True, workspace_root=root_data.parent)
        except Exception:
            ro_conn = None

    sync_cols: list[str] = []
    upd_rows: list[tuple] = []
    try:
        if ro_conn is not None and seed_data == root_data:
            n_synced = reconcile_curated_vouchers_csv_with_db(
                ro_conn, csv_path, taxa=(requested_taxa or None), taxon_resolver=resolve_preflight_taxon
            )
            if n_synced:
                print(
                    f"[Preflight: SQLite Voucher Sync] Restored {n_synced} vouchers for requested taxa "
                    f'{sorted(requested_taxa) or "ALL"} from SQLite vouchers that were missing from curated_vouchers.csv.'
                )

        df = pd.read_csv(csv_path, low_memory=False)
        initial_voucher_count = len(df)
        if ro_conn is not None and not df.empty:
            try:
                df = hydrate_voucher_cols_from_db(ro_conn, df)
            except Exception:
                pass

        sn_vals = df["scientificName"] if "scientificName" in df.columns else [None] * len(df)
        sr_vals = df["species_raw"] if "species_raw" in df.columns else [None] * len(df)
        ss_vals = df["species_standardized"] if "species_standardized" in df.columns else (df["species"] if "species" in df.columns else [None] * len(df))
        cs_vals = df["concept_synonymy_status"] if "concept_synonymy_status" in df.columns else [""] * len(df)
        df["species_standardized"] = [resolve_preflight_taxon(sn, sr, ss, cs) for sn, sr, ss, cs in zip(sn_vals, sr_vals, ss_vals, cs_vals)]
        unres_mask = df["species_standardized"].isna() | df["species_standardized"].astype(str).str.strip().isin({"", "None", "nan"})
        if unres_mask.any():
            n_unres = int(unres_mask.sum())
            df = df[~unres_mask].copy()
            print(f"[Preflight: Taxon Hygiene] Dropped {n_unres} vouchers with unresolvable or open-nomenclature taxon strings.")

        ws_tax_root = root_data.parent if (root_data.parent / "data" / "taxonomy").is_dir() else proj_root_arg
        df, ovr_stats = apply_curated_overrides_and_g1_rerouting(
            df, workspace_root=ws_tax_root, db_path=(Path(target_db_path) if non_demo_pf else None), focal_taxon=(focal_std_req or "")
        )
        rerouted_cats_up = (
            set(df.loc[df["portal_metadata_lag_flag"].fillna(False).astype(bool), "catalogNumber"].astype(str).str.strip().str.upper())
            if ("portal_metadata_lag_flag" in df.columns and "catalogNumber" in df.columns)
            else set()
        )
        if ovr_stats.get("curated_overrides") or ovr_stats.get("g1_rerouted"):
            print(f"[Preflight: Overrides & G1 Re-Routing] Applied {ovr_stats['curated_overrides']} curated overrides and {ovr_stats['g1_rerouted']} G1 DNA re-routes.")

        df = apply_corpus_authority_tiers(df)
        if intraspecific_mode and focal_std_req and not custom_taxa:
            df = df[df["species_standardized"] == focal_std_req].copy()

        has_geo_cols = (
            ("stateProvince" in df.columns and df["stateProvince"].astype(str).str.strip().replace({"nan": "", "None": ""}).ne("").any())
            or ("countryCode" in df.columns and df["countryCode"].astype(str).str.strip().replace({"nan": "", "None": ""}).ne("").any())
            or ("decimalLongitude" in df.columns and pd.to_numeric(df["decimalLongitude"], errors="coerce").notna().any())
        )
        if eff_geo_scope == "eastern_na" and not inc_west_pf and not custom_taxa and has_geo_cols and active_g.lower() == "packera":
            keep_east_pf, east_pf_stats = evaluate_eastern_na_cohort_filter(df, standardize_packera_taxon)
            if not keep_east_pf.all():
                before_east_pf = len(df)
                df = df.loc[keep_east_pf].reset_index(drop=True)
                print(
                    f"[Preflight: Cis-Mississippi Eastern NA Scope] Retained {len(df)} / {before_east_pf} vouchers "
                    f"across {len(east_pf_stats.get('retained_species', []))} cis-Mississippi Eastern species "
                    f"(dropped non-Eastern/western species: {east_pf_stats.get('dropped_species', [])})."
                )
        else:
            pf_cc = [c.strip() for c in os.environ.get("PLANTMATICS_COUNTRIES", "").split(",") if c.strip()]
            pf_st = [s.strip() for s in os.environ.get("PLANTMATICS_STATES", "").split(",") if s.strip()]
            pf_td = [t.strip() for t in os.environ.get("PLANTMATICS_TDWG", "").split(",") if t.strip()]
            pf_bb_raw = [x.strip() for x in os.environ.get("PLANTMATICS_BBOX", "").split(",") if x.strip()]
            pf_bb = tuple(float(x) for x in pf_bb_raw) if len(pf_bb_raw) == 4 else None
            if has_geo_cols and (eff_geo_scope not in {"global", "auto"} or pf_cc or pf_st or pf_td or pf_bb):
                from plantmatics.harvest.spatial.step01_global_geo_scope import record_in_global_scope
                keep_geo = [record_in_global_scope(r, geographic_scope=eff_geo_scope, countries=pf_cc, states_provinces=pf_st, tdwg_regions=pf_td, bbox=pf_bb) for r in df.to_dict("records")]
                if not all(keep_geo):
                    before_g = len(df)
                    df = df.loc[keep_geo].reset_index(drop=True)
                    print(f"[Preflight: Global Geographic Scope ({eff_geo_scope})] Retained {len(df)} / {before_g} vouchers.")

        if custom_taxa:
            before_custom_n = len(df)
            df = df[df["species_standardized"].isin(custom_taxa)].copy()
            print(f"[Preflight: Custom Taxa] Restricted strictly to {sorted(custom_taxa)}: retained {len(df)} / {before_custom_n} vouchers.")

        if requested_taxa:
            present_taxa_all = set(df["species_standardized"].dropna().astype(str).str.strip())
            missing_requested = sorted(t for t in requested_taxa if t not in present_taxa_all)
            if missing_requested:
                print(
                    f"[ERROR] Requested taxa {missing_requested} have zero vouchers in {csv_path} or the SQLite vouchers table. "
                    "Harvest them first (re-run without --skip-harvest using a new --run-id or --force), or remove them from --taxon / --focal-taxon.",
                    file=sys.stderr,
                )
                return 1

        _, g1_dna_cats_up = load_g1_dna_catalogs(ro_conn, df)
        misidentified_cats: Set[str] = set()
        flagged_ramets: Set[tuple[str, int]] = set()
        rejected_inbound_cats_up: Set[str] = set()
        triage_files: list[Path] = []
        if exclude_misidentified:
            self_run_id = resolve_canonical_run_id(run_dir=run_dir, explicit_run_id=os.environ.get("RUN_ID") or None, workspace_root=root_data.parent)
            try:
                misidentified_cats, flagged_ramets, rejected_inbound_cats_up, db_run_count, triage_files = resolve_triage_evictions(
                    triage_source_raw=triage_source_raw, run_dir=run_dir, root_data=root_data,
                    target_db_path=target_db_path, non_demo_pf=non_demo_pf, self_run_id=self_run_id,
                )
            except (FileNotFoundError, ValueError) as exc_tri:
                print(f"[ERROR] {exc_tri}", file=sys.stderr)
                return 1
            before_misid_n = len(df)
            misid_up = {c.upper() for c in misidentified_cats} - rerouted_cats_up
            df = df[~df["catalogNumber"].astype(str).str.strip().str.upper().isin(misid_up)].copy()
            print(
                f"[Preflight: Exclude Misidentified] Source={triage_source_raw!r} (SQLite runs={db_run_count}, CSV reports={len(triage_files)}): "
                f"evicted {before_misid_n - len(df)} sheets where 100% of triaged ramets or whole-sheet mounts were flagged "
                f"({len(misidentified_cats)} full sheets, {len(flagged_ramets)} flagged (catalogNumber, plant_individual_id) ramets): "
                f"retained {len(df)} / {before_misid_n} sheets."
            )

        if target_tier and "determiner_tier" in df.columns:
            before_tier_n = len(df)
            tier_vals = df["determiner_tier"].astype(str).str.strip()
            is_g1_df = df["catalogNumber"].astype(str).str.strip().str.upper().isin(g1_dna_cats_up) if (g1_dna_cats_up and "catalogNumber" in df.columns) else False
            is_nov_df = df["species_standardized"].eq(NOVEL_SPECIES_LABEL) if "species_standardized" in df.columns else False
            if target_tier in ("Tier_1_Gold", "Tier_1_2_Gold_Silver"):
                is_type_col = df["is_type_specimen"].fillna(False).astype(bool) if "is_type_specimen" in df.columns else False
                allow_t = ["Tier_1_Gold", "Tier_0_Type"] + (["Tier_2_Silver"] if target_tier == "Tier_1_2_Gold_Silver" else [])
                df = df[tier_vals.isin(allow_t) | is_type_col | is_g1_df | is_nov_df].copy()
            else:
                df = df[(tier_vals == target_tier) | is_nov_df].copy()
            print(f"[Preflight: Determiner Tier] Filtered to determiner_tier == {target_tier!r} (+ types, G1 DNA, and novel queries): retained {len(df)} / {before_tier_n} vouchers.")

        if exclude_taxa:
            before_n = len(df)
            df = df[~df["species_standardized"].isin(exclude_taxa)].copy()
            retained_taxa = sorted(str(t).strip() for t in df["species_standardized"].dropna().unique().tolist() if str(t).strip())
            print(f"[Preflight: Exclude Taxa] Excluded {sorted(str(t) for t in exclude_taxa if t)}: retained {len(df)} / {before_n} vouchers across {retained_taxa}.")

        default_usda_cache = root_data / "environmental" / "usda_plants"
        has_local_usda = (default_usda_cache / "plantlst.txt").is_file() or (default_usda_cache / "distributions").is_dir()
        syn_map_pf, has_sqlite_usda = load_sqlite_usda_meta(ro_conn)
        has_us_rows = (
            ("countryCode" in df.columns and df["countryCode"].fillna("").astype(str).str.upper().str.strip().isin({"US", "USA"}).any())
            or ("countryCode" not in df.columns and eff_geo_scope in ("eastern_na", "north_america"))
        )
        if has_us_rows and (reuse_canonical or start_step_val >= 2) and (usda_filter_arg == "true" or has_local_usda or has_sqlite_usda):
            before_usda_n = len(df)
            drop_flag = usda_filter_arg == "true"
            df, usda_pf_stats = filter_vouchers_by_usda_county_range(
                df=df, standardize_taxon_fn=standardize_packera_taxon, synonym_to_canonical=syn_map_pf,
                county_buffer_km=usda_buffer_arg, exempt_gold=usda_exempt_gold_arg,
                db_path=target_db_path if non_demo_pf else None, workspace_dir=root_data.parent,
                allow_network=(drop_flag and non_demo_pf), drop_out_of_range=drop_flag, conn=ro_conn,
            )
            print(
                f"[Preflight: USDA County Range Audit/Filter (drop_out_of_range={drop_flag})] "
                f"Retained {len(df)} / {before_usda_n} vouchers "
                f"(buffer={usda_buffer_arg:.1f} km, exempt_gold={usda_exempt_gold_arg}; stats={usda_pf_stats})."
            )

        if ro_conn is not None and not df.empty:
            try:
                df, sync_cols, upd_rows = compute_voucher_sync_updates(ro_conn, df)
            except Exception:
                pass
    finally:
        if ro_conn is not None:
            ro_conn.close()

    inbound_cats_up: Set[str] = set()
    if focal_raw and reassigned_from_raw and not target_tier:
        df, n_inb, inbound_cats_up = inject_passive_reassigned_vouchers(
            df, focal_taxon=focal_raw, reassigned_from=reassigned_from_raw,
            db_path=(Path(target_db_path) if non_demo_pf else None),
            workspace_root=root_data.parent, root_data=root_data, rejected_cats_up=rejected_inbound_cats_up,
        )
        if n_inb:
            print(f"[Preflight: Reassigned Passive Inbound] Injected {n_inb} verified inbound sheet(s) into {focal_raw} with authority_weight=0.0.")

    if focal_raw:
        focal_taxon = standardize_vascular_taxon(focal_raw, target_genus=active_g, allow_any_genus=(active_g.lower() != "packera")) or focal_raw
        focal_df = df[df["species_standardized"] == focal_taxon].copy()
        ts_reports: Optional[Path] = None
        ts_norm: Optional[str] = None
        if intraspecific_mode:
            subset_df = focal_df
            print(f"[Strategy 2: Pure Intraspecific] Retained {len(subset_df)} {focal_taxon} vouchers (0 outgroup anchors).")
        else:
            genus_pref = f"{resolve_target_genus()} "
            present_taxa = sorted(t for t in df["species_standardized"].dropna().unique().tolist() if str(t).startswith(genus_pref) and str(t) != NOVEL_SPECIES_LABEL)
            outgroup_taxa = [t for t in present_taxa if t != focal_taxon and t not in exclude_taxa]
            if auto_neighbors_flag:
                runs_search_root = next((c for c in (root_data.parent / "runs", Path.cwd() / "runs") if c.is_dir() and c in run_dir.parents), None)
                if runs_search_root is None:
                    runs_search_root = next((p for p in run_dir.parents if p.name == "runs"), run_dir.parent)
                if triage_source_raw and triage_source_raw.upper() not in ("ALL", "*"):
                    ts_tokens = [tok.strip() for tok in triage_source_raw.split(",") if tok.strip()]
                    for tok_ts in reversed(ts_tokens):
                        ts_norm = resolve_canonical_run_id(explicit_run_id=tok_ts, workspace_root=root_data.parent)
                        ts_reports = next((p for p in (runs_search_root / ts_norm / "outputs" / "reports", Path(tok_ts) / "outputs" / "reports", root_data.parent / "runs" / ts_norm / "outputs" / "reports") if p.is_dir()), None)
                        if ts_reports is not None:
                            break
                if ts_reports is not None:
                    neigh_c = [run_dir / "outputs" / "reports" / "focal_auto_neighbors.txt", ts_reports / "focal_auto_neighbors.txt"]
                    comp_c = [run_dir / "outputs" / "reports" / "empirical_taxon_complexes.csv", ts_reports / "empirical_taxon_complexes.csv"]
                    aff_c = [run_dir / "outputs" / "reports" / "pairwise_taxon_affinity_matrix.csv", ts_reports / "pairwise_taxon_affinity_matrix.csv"]
                else:
                    neigh_c = [run_dir / "outputs" / "reports" / "focal_auto_neighbors.txt", runs_search_root / "latest" / "outputs" / "reports" / "focal_auto_neighbors.txt"] + sorted(runs_search_root.glob("**/outputs/reports/focal_auto_neighbors.txt"), reverse=True)
                    comp_c = [run_dir / "outputs" / "reports" / "empirical_taxon_complexes.csv", runs_search_root / "latest" / "outputs" / "reports" / "empirical_taxon_complexes.csv"] + sorted(runs_search_root.glob("**/outputs/reports/empirical_taxon_complexes.csv"), reverse=True)
                    aff_c = [run_dir / "outputs" / "reports" / "pairwise_taxon_affinity_matrix.csv", runs_search_root / "latest" / "outputs" / "reports" / "pairwise_taxon_affinity_matrix.csv"] + sorted(runs_search_root.glob("**/outputs/reports/pairwise_taxon_affinity_matrix.csv"), reverse=True)
                ledger_p = Path(reassigned_from_raw) if (reassigned_from_raw and Path(reassigned_from_raw).is_file()) else None
                discovered = select_calibrated_complex_neighbors(
                    focal_taxon,
                    aff_file=next((p for p in aff_c if p.is_file() and p.stat().st_size > 0), None),
                    comp_file=next((p for p in comp_c if p.is_file() and p.stat().st_size > 0), None),
                    neigh_file=next((p for p in neigh_c if p.is_file() and p.stat().st_size > 0), None),
                    reassignment_ledger=ledger_p,
                    triage_files=triage_files,
                    min_affinity_val=min_affinity_val, exclude_taxa=exclude_taxa,
                    max_auto_neighbors=int(os.environ.get("PLANTMATICS_MAX_AUTO_NEIGHBORS", "6") or 6),
                    standardize_fn=standardize_packera_taxon,
                )
                if discovered:
                    outgroup_taxa = [t for t in discovered if t in set(outgroup_taxa)] or list(discovered)
                    print(f"[Auto-Neighbors] Empirical complex & affinity neighbors for {focal_taxon}: {outgroup_taxa}")
            outgroup_dfs, outgroup_counts, outgroup_tiers = select_cascading_outgroup_anchors(
                df, outgroup_taxa, max_anchors=gold_anchors, workspace_dir=root_data.parent, focal_df=focal_df
            )
            subset_df = pd.concat([focal_df] + outgroup_dfs, ignore_index=True) if outgroup_dfs else focal_df
            print(f"[Strategy 1: Focal + Outgroup Cascading Anchors] Focal {focal_taxon}: {len(focal_df)} | Outgroup anchors (Gold->Silver->Bronze): {outgroup_counts} | Tier breakdown: {outgroup_tiers} (Total: {len(subset_df)})")
        if (not intraspecific_mode) and os.environ.get("PLANTMATICS_INCLUDE_NOVEL_QUERIES", "0") == "1":
            subset_df, n_nov = attach_routed_novel_queries(
                subset_df, df, focal_taxon, ws_tax_root, db_path=(Path(target_db_path) if non_demo_pf else None),
                phase_a_reports_dir=ts_reports, source_run_id=ts_norm,
            )
            if n_nov:
                print(f"[Preflight: Putative Novel Queries] Routed {n_nov} Packera sp. nov. query sheet(s) passively to {focal_taxon}.")
    else:
        subset_df = df

    if inbound_cats_up and flagged_ramets:
        flagged_ramets = {(c_f, p_f) for (c_f, p_f) in flagged_ramets if c_f.upper() not in inbound_cats_up}

    manifest_path = tables_dir / "extracted_leaf_manifest.csv"
    manifest_df = pd.read_csv(manifest_path, low_memory=False) if manifest_path.exists() and manifest_path.stat().st_size > 0 else None
    if manifest_df is not None and flagged_ramets and {"catalogNumber", "plant_individual_id"}.issubset(manifest_df.columns):
        mc = manifest_df["catalogNumber"].fillna("").astype(str).str.strip()
        mp = manifest_df["plant_individual_id"].map(norm_pid)
        manifest_df = manifest_df.loc[[((c_m, p_m) not in flagged_ramets) for c_m, p_m in zip(mc, mp)]].copy()

    pre_balance_n = len(subset_df)
    if spatial_thin_km > 0.0 and "catalogNumber" in subset_df.columns:
        ro_hab = None
        if non_demo_pf and Path(target_db_path).is_file():
            try:
                ro_hab = open_sqlite_readonly(Path(target_db_path))
            except Exception:
                ro_hab = None
        try:
            hab_map = build_habitat_stratum_map(triage_files if exclude_misidentified else (), ro_conn=ro_hab, sibling_s3_dir=(run_dir.parent / "03_intraspecific_clean"))
        finally:
            if ro_hab is not None:
                ro_hab.close()
        if hab_map:
            subset_df["_thin_substrate_stratum"] = subset_df["catalogNumber"].astype(str).str.strip().map(lambda c: hab_map.get(c, ""))
    pres_gold_thin = not ((intraspecific_mode or target_tier in ("Tier_1_Gold", "Tier_1_2_Gold_Silver")) and spatial_thin_km > 0.0)
    subset_df = spatially_balance_and_thin_vouchers(
        subset_df, spatial_thin_km=spatial_thin_km, max_per_state=max_per_state, max_per_region=max_per_region,
        primary_duplicates_only=True, preserve_all_gold=pres_gold_thin,
        preserve_catalog_numbers=resolve_preserved_cohort_catalog_numbers(subset_df, g1_dna_cats_up, NOVEL_SPECIES_LABEL, root_data.parent),
        manifest_df=manifest_df, workspace_dir=root_data.parent,
        azonal_thin_km=(min(5.0, spatial_thin_km) if spatial_thin_km > 0.0 else None),
        max_ungeoref_per_county=(2 if spatial_thin_km > 0.0 else None),
    )
    if "_thin_substrate_stratum" in subset_df.columns:
        subset_df = subset_df.drop(columns=["_thin_substrate_stratum"])
    if no_spatial_weights:
        subset_df["spatial_balance_weight"] = 1.0

    has_spatial_thin_or_quota = spatial_thin_km > 0.0 or (max_per_state is not None and max_per_state > 0) or (max_per_region is not None and max_per_region > 0)
    if has_spatial_thin_or_quota or len(subset_df) < pre_balance_n:
        print(f"[Preflight: Spatial Balancing & Deduplication] Retained {len(subset_df)} / {pre_balance_n} vouchers (spatial_thin_km={spatial_thin_km}, max_per_state={max_per_state}, max_per_region={max_per_region}).")
    if has_spatial_thin_or_quota and not subset_df.empty:
        if "stateProvince" in subset_df.columns:
            print(f"  Retained counts per stateProvince: {subset_df['stateProvince'].fillna('UNKNOWN').astype(str).value_counts().to_dict()}")
        if "regional_group" in subset_df.columns:
            print(f"  Retained counts per regional_group: {subset_df['regional_group'].fillna('NA').astype(str).value_counts().to_dict()}")

    write_df_atomic(subset_df, csv_path, normalize_voucher_bools=True)
    keep_cats = set(subset_df["catalogNumber"].astype(str).str.strip())
    has_subset_filter = bool(custom_taxa_csv or focal_raw or exclude_csv or target_tier or exclude_misidentified or has_spatial_thin_or_quota or len(subset_df) < initial_voucher_count)
    if has_subset_filter:
        core_tbls = ["extracted_leaf_manifest.csv", "failed_qc_vouchers.csv", "voucher_reproductive_metrics.csv", "voucher_phenological_states.csv"]
        extra_tbls = sorted(p.name for p in tables_dir.glob("*.csv") if p.name not in core_tbls and p.name != "curated_vouchers.csv")
        for tbl_name in core_tbls + extra_tbls:
            tp = tables_dir / tbl_name
            if tbl_name == "extracted_leaf_manifest.csv" and manifest_df is not None:
                tdf = manifest_df
            elif tp.exists() and tp.stat().st_size > 0:
                tdf = pd.read_csv(tp, low_memory=False)
            else:
                continue
            if "catalogNumber" in tdf.columns:
                t_cats = tdf["catalogNumber"].fillna("").astype(str).str.strip()
                keep_row_mask = t_cats.isin(keep_cats)
                if flagged_ramets and "plant_individual_id" in tdf.columns and tbl_name != "extracted_leaf_manifest.csv":
                    t_pids = tdf["plant_individual_id"].map(norm_pid)
                    keep_row_mask = keep_row_mask & pd.Series([((c_r, p_r) not in flagged_ramets) for c_r, p_r in zip(t_cats, t_pids)], index=tdf.index)
                tdf_sub = tdf.loc[keep_row_mask].copy()
                write_df_atomic(tdf_sub, tp)
                print(f"  Filtered {tbl_name}: {len(tdf_sub)} / {len(tdf)} rows")

    if non_demo_pf:
        commit_preflight_sqlite_state(
            target_db_path=target_db_path, root_data=root_data, run_dir=run_dir,
            focal_raw=focal_raw, intraspecific_mode=intraspecific_mode, subset_df=subset_df,
            exclude_misidentified=exclude_misidentified, flagged_ramets=flagged_ramets,
            sync_cols=sync_cols, upd_rows=upd_rows,
        )
    if reuse_canonical or start_step_val >= 3:
        link_cropped_capitula_patches(run_dir, seed_data, root_data)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    return run_preflight_cohort(list(argv) if argv is not None else sys.argv[1:])


if __name__ == "__main__":
    raise SystemExit(main())
