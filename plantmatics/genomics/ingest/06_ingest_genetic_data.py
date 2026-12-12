#!/usr/bin/env python3
"""
Module: plantmatics/genomics/ingest/06_ingest_genetic_data.py
Project: Packera Species Delimitation & Morphometrics Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
  Independent Step 06 Tier A Genomic Evidence Stream ingestion, HDplot paralog
  filter, taxon-stratified Empirical Bayes polyploid dosage estimation, nQuire
  cytotype mixture scoring, organellar/cytonuclear ingestion, and 4-tier voucher linker.
"""

from __future__ import annotations

import argparse, hashlib, json, os, pickle, sys, tempfile, threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple
import numpy as np, pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_genomics_config, resolve_max_workers
from plantmatics.core.db.store.db import get_db_connection, upsert_genomic_samples
from plantmatics.core.runtime.io_utils import safe_finite_float as _opt_float_val
from plantmatics.core.runtime.logger import setup_logging
from plantmatics.harvest.curation.step01_novel_entity_utils import resolve_novel_population_override
from plantmatics.harvest.curation.step01_novel_query_utils import load_user_query_vouchers
from plantmatics.genomics.ingest.step06_public_cohort_ingestor import has_valid_public_genomic_records, resolve_and_stage_dynamic_genomic_cohort
from plantmatics.genomics.ingest.step06_ploidy_hdplot_utils import (
    _CYTO_TO_PLOIDY, _compute_eb_polyrad_dosage, _evaluate_hdplot_loci,
    _fit_nquire_em_models, _infer_sample_cytotype, _load_paraloss1272_catalog,  # noqa: F401
)
from plantmatics.genomics.ingest.step06_sample_metadata_utils import (
    StagedGenomicAssets, _NON_TYPE_STATUS_TOKENS, _canonical_taxon_equiv_key, _normalize_event_date_part,  # noqa: F401
    _parse_field_metadata, _parse_key_samples, _parse_stats_file, _safe_text, clean_sample_id, discover_genomic_inputs,
    evaluate_step06_sample_coordinates, normalize_taxon_name, parse_sample_code, sanitize_step06_sample_coordinates,
)
from plantmatics.genomics.ingest.step06_vcf_dosage_utils import (
    _extract_cell_depths, _load_organellar_metadata, _parse_dosage_table, _parse_vcf_with_depths, align_vcf_depths_to_dosage_grid,  # noqa: F401
)
from plantmatics.genomics.ingest.step06_voucher_linker_utils import (
    _build_exsiccatae_index, _coerce_flag_int, _extract_meta_exsiccatae_keys, _link_sample_to_voucher, _load_db_cytology_priors,  # noqa: F401
    _load_db_vouchers, _match_field_record, _normalize_exsiccatae_lookup_key, _parse_int_ploidy,
)

logger = setup_logging(name="plantmatics.genomics.ingest")


def _resolve_sample_record(
    sid: str, vouchers: Sequence[Dict[str, Any]], exsiccatae_index: Dict[str, List[Dict[str, Any]]],
    field_rows: Sequence[Dict[str, Any]], direct_user_meta: Dict[str, Dict[str, Any]],
    stats_map: Dict[str, Dict[str, Any]], organellar_map: Dict[str, Dict[str, Any]],
    db_priors: Dict[str, Dict[str, Any]], ex_prior_lc: Dict[str, int],
    dosage_mat: np.ndarray, ref_depth_mat: np.ndarray, alt_depth_mat: np.ndarray,
    sample_idx_map: Dict[str, int], n_loci_raw: int, marker_platform: str,
    min_hq_reads: int, max_missing_rate: float,
    cyto_ctx_out: Optional[Dict[str, Tuple[Optional[int], Optional[int], bool, bool]]] = None,
    ref_holdout_out: Optional[set] = None,
    user_q_map: Optional[Dict[str, Dict[str, str]]] = None,
) -> Tuple[Dict[str, Any], Optional[int]]:
    parsed, u_meta = parse_sample_code(sid), direct_user_meta.get(sid)
    f_row, st, org = _match_field_record(sid, parsed, field_rows), stats_map.get(sid, {}), organellar_map.get(sid, {})
    raw_t, sp_std, code_up = parsed.get("taxon_raw"), parsed.get("species_standardized"), (parsed.get("taxon_code") or "").upper()
    is_nov_code = code_up == "NOV"
    f_same_taxon = bool(f_row is not None and (not code_up or (f_row.get("taxon_code") or "").upper() == code_up))
    is_query = is_nov_code
    if f_row is not None:
        if is_nov_code or (f_same_taxon and f_row.get("is_putative_novel_or_hybrid_query")):
            raw_t, sp_std = f_row.get("taxon_raw") or raw_t, f_row.get("species_standardized") or sp_std
            is_query = is_query or bool(f_row.get("is_putative_novel_or_hybrid_query"))
        elif not sp_std and f_same_taxon:
            raw_t, sp_std, is_query = f_row.get("taxon_raw"), f_row.get("species_standardized"), bool(f_row.get("is_putative_novel_or_hybrid_query"))
    if is_nov_code:
        raw_t = raw_t or (f_row or {}).get("taxon_raw") or "Packera sp. nov."
        sp_std = sp_std or (f_row or {}).get("species_standardized") or raw_t
    if u_meta is not None:
        if u_meta.get("taxon_raw") or u_meta.get("species_standardized"):
            ut_raw, ut_std, ut_q = normalize_taxon_name(u_meta.get("taxon_raw") or u_meta.get("species_standardized"))
            raw_t, sp_std, is_query = ut_raw or raw_t, ut_std or sp_std, is_query or ut_q
        if str(u_meta.get("is_putative_novel_or_hybrid_query", "")).strip().lower() in ("1", "true", "yes"):
            is_query = True

    hq_reads, mapped_reads, pct_rep = st.get("hq_reads"), st.get("mapped_reads"), st.get("pct_repetitive")
    n_called, miss_rate, obs_het = st.get("n_called_loci"), st.get("missing_genotype_rate"), st.get("observed_het")
    link = _link_sample_to_voucher(sid, parsed, u_meta, f_row, vouchers, exsiccatae_index=exsiccatae_index)
    v_rec = link.get("voucher") or {}

    typ_bas = _safe_text((u_meta or {}).get("typified_basionym") or link.get("typified_basionym") or v_rec.get("typified_basionym")) or None
    con_stat = _safe_text((u_meta or {}).get("concept_synonymy_status") or link.get("concept_synonymy_status") or v_rec.get("concept_synonymy_status")) or None
    raw_open = bool((raw_t and normalize_taxon_name(raw_t)[2]) or (not raw_t and v_rec.get("scientificName") and normalize_taxon_name(v_rec.get("scientificName"))[2]))
    is_open_hybrid = 1 if (
        raw_open or _coerce_flag_int(link.get("is_open_or_hybrid_concept")) == 1
        or _coerce_flag_int(v_rec.get("is_open_or_hybrid_concept")) == 1 or _coerce_flag_int((u_meta or {}).get("is_open_or_hybrid_concept")) == 1
        or str(con_stat or "").strip().lower() in ("open_nomenclature", "hybrid_formula")
    ) else 0
    if is_open_hybrid == 1:
        is_query = True
    v_type_raw = str((u_meta or {}).get("type_status") or v_rec.get("type_status") or "").strip().upper()
    is_verified_type = bool(v_type_raw and v_type_raw not in _NON_TYPE_STATUS_TOKENS and "NOT A TYPE" not in v_type_raw and "NON-TYPE" not in v_type_raw and "NON TYPE" not in v_type_raw)
    is_heterotypic_type = (str(con_stat or "").strip().lower() == "heterotypic_synonym") and is_verified_type
    if ref_holdout_out is not None and (is_open_hybrid == 1 or is_heterotypic_type):
        ref_holdout_out.add(sid)

    gb_acc = str((u_meta or {}).get("genbank_accession") or (u_meta or {}).get("genbank") or parsed.get("genbank_accession") or (f_row or {}).get("genbank_accession") or "").strip() or None
    ploidy = _parse_int_ploidy(u_meta.get("ploidy_level")) if u_meta else None
    if ploidy is None and (cat_link := str(link.get("catalogNumber") or "").strip()):
        ploidy = db_priors["by_catalog"].get(cat_link)
    if ploidy is None and (ex_link := _normalize_exsiccatae_lookup_key(link.get("exsiccatae_key")).lower()):
        ploidy = ex_prior_lc.get(ex_link)
    if ploidy is None and gb_acc:
        ploidy = db_priors["by_genbank"].get(gb_acc)

    tax_sp = str(sp_std or v_rec.get("species_standardized") or "").strip()
    tax_info = None
    if not is_query and not is_heterotypic_type and tax_sp:
        tax_info = db_priors["by_taxon"].get(tax_sp)
        if tax_info is None:
            eq = _canonical_taxon_equiv_key(tax_sp)
            tax_info = next((v for k, v in db_priors["by_taxon"].items() if _canonical_taxon_equiv_key(k) == eq), None)
    sp_modal = tax_info.get("modal_ploidy_level") if tax_info else None
    sp_multi = bool(tax_info.get("is_multi_cytotype_taxon", 0)) if tax_info else False

    inf_cyto = f"{ploidy}x" if ploidy in (2, 3, 4, 6, 8) else (f"{sp_modal}x" if (sp_modal in (2, 3, 4, 6, 8) and not sp_multi) else "mixed/uncertain")
    nq_delta: Optional[float] = None
    has_user_cyto = bool(str((u_meta or {}).get("inferred_cytotype") or "").strip())
    if cyto_ctx_out is not None:
        cyto_ctx_out[sid] = (ploidy, sp_modal, sp_multi, has_user_cyto)
    if sid in sample_idx_map and n_loci_raw > 0:
        sidx = sample_idx_map[sid]
        vec = dosage_mat[sidx, :]
        called_mask = np.isfinite(vec)
        n_called = int(np.sum(called_mask))
        miss_rate = float(1.0 - (n_called / float(n_loci_raw)))
        obs_het = float(np.mean((vec[called_mask] > 0.05) & (vec[called_mask] < 0.95))) if n_called > 0 else None

    fb_ploidy = ploidy if ploidy in (2, 3, 4, 6, 8) else (sp_modal if sp_modal in (2, 3, 4, 6, 8) else None)
    if hq_reads is not None:
        qc_pass = (hq_reads >= int(min_hq_reads)) and (miss_rate is None or miss_rate <= float(max_missing_rate))
    elif n_loci_raw > 0:
        qc_pass = (miss_rate is not None and miss_rate <= float(max_missing_rate)) and ((n_called or 0) > 0)
    else:
        qc_pass = True

    lat = lon = state = county = ev_date = None
    coord_from_v = False
    if u_meta and u_meta.get("decimalLatitude") and u_meta.get("decimalLongitude"):
        try:
            lat, lon = float(u_meta["decimalLatitude"]), float(u_meta["decimalLongitude"])
        except ValueError:
            lat = lon = None
    if lat is None and f_row is not None:
        lat, lon = f_row.get("decimalLatitude"), f_row.get("decimalLongitude")
        state, county, ev_date = f_row.get("stateProvince"), f_row.get("county"), f_row.get("eventDate")
    if lat is None and v_rec:
        lat, lon = v_rec.get("decimalLatitude"), v_rec.get("decimalLongitude")
        coord_from_v = lat is not None and lon is not None
    if state is None and v_rec: state = v_rec.get("stateProvince")
    if county is None and v_rec: county = v_rec.get("county")
    if ev_date is None and v_rec: ev_date = v_rec.get("eventDate")
    if u_meta:
        state = u_meta.get("stateProvince") or state
        county = u_meta.get("county") or county
        ev_date = u_meta.get("eventDate") or ev_date

    v_lat, v_lon = _opt_float_val(v_rec.get("decimalLatitude")), _opt_float_val(v_rec.get("decimalLongitude"))
    same_v_coord = bool(coord_from_v or (lat is None) or (v_lat is not None and v_lon is not None and lat is not None and lon is not None and abs(float(lat) - v_lat) < 1e-4 and abs(float(lon) - v_lon) < 1e-4))
    u_unc_raw = (u_meta or {}).get("coordinateUncertainty") if (u_meta and u_meta.get("coordinateUncertainty") is not None) else (u_meta or {}).get("coordinateUncertaintyInMeters")
    coord_unc = _opt_float_val(u_unc_raw) if u_unc_raw is not None else (_opt_float_val((f_row or {}).get("coordinateUncertainty")) if (f_row and f_row.get("coordinateUncertainty") is not None) else (_opt_float_val(link.get("coordinateUncertainty") if link.get("coordinateUncertainty") is not None else v_rec.get("coordinateUncertainty")) if same_v_coord else None))
    u_cent = _coerce_flag_int((u_meta or {}).get("is_centroid_or_inst_coord")) == 1
    v_cent = same_v_coord and (_coerce_flag_int(link.get("is_centroid_or_inst_coord")) == 1 or _coerce_flag_int(v_rec.get("is_centroid_or_inst_coord")) == 1)
    v_cent_reason = _safe_text((u_meta or {}).get("coord_quarantine_reason")) or (_safe_text(link.get("coord_quarantine_reason") or v_rec.get("coord_quarantine_reason")) if same_v_coord else "")

    is_vouchered = bool(link.get("catalogNumber"))
    loc_txt = (u_meta or {}).get("locality") or (f_row or {}).get("notes") or v_rec.get("locality") or ""
    lat, lon, was_nullified, is_cent_flag, cent_reason = evaluate_step06_sample_coordinates(
        lat, lon, state_prov=state or "", county=county or "", locality=loc_txt,
        uncertainty_m=coord_unc, is_type_specimen=is_verified_type,
        voucher_flagged=(u_cent or v_cent), voucher_reason=v_cent_reason,
    )
    if not is_vouchered and was_nullified and link.get("linkage_tier") == "G3_Georeferenced_Unvouchered":
        link["linkage_tier"] = "G4_Ungeoreferenced_Tip"

    rec = {
        "genetic_sample_id": sid, "catalogNumber": link.get("catalogNumber"), "exsiccatae_key": link.get("exsiccatae_key"),
        "genbank_accession": gb_acc,
        "project_id": (u_meta or {}).get("project_id") or ((f_row or {}).get("project_id") if (f_same_taxon or is_nov_code) else None) or parsed.get("replicate_pair_id"),
        "population_id": resolve_novel_population_override(link.get("catalogNumber"), user_q_map) or (u_meta or {}).get("population_id") or parsed.get("population_id"),
        "replicate_pair_id": (u_meta or {}).get("replicate_pair_id") or parsed.get("replicate_pair_id"),
        "taxon_raw": raw_t, "species_standardized": sp_std, "is_putative_novel_or_hybrid_query": 1 if is_query else 0,
        "ploidy_level": ploidy, "marker_platform": (u_meta or {}).get("marker_platform") or marker_platform,
        "decimalLatitude": lat, "decimalLongitude": lon, "coordinateUncertainty": coord_unc,
        "is_centroid_or_inst_coord": is_cent_flag, "coord_quarantine_reason": cent_reason,
        "typified_basionym": typ_bas, "concept_synonymy_status": con_stat, "is_open_or_hybrid_concept": is_open_hybrid,
        "stateProvince": state, "county": county, "eventDate": ev_date,
        "hq_reads": hq_reads, "mapped_reads": mapped_reads, "pct_repetitive": pct_rep,
        "n_called_loci": n_called, "missing_genotype_rate": miss_rate, "observed_het": obs_het,
        "geno_quality_pass": 1 if qc_pass else 0, "linkage_tier": link.get("linkage_tier"),
        "hdplot_retained_loci": 0, "inferred_cytotype": (u_meta or {}).get("inferred_cytotype") or inf_cyto,
        "nquire_delta_logl": nq_delta, "plastid_clade": (u_meta or {}).get("plastid_clade") or org.get("plastid_clade"),
        "its_ribotype": (u_meta or {}).get("its_ribotype") or org.get("its_ribotype"), "cytonuclear_discordant": org.get("cytonuclear_discordant"),
        "public_plastome_match": org.get("public_plastome_match"), "public_its_match": org.get("public_its_match"),
        "waxy_lineage_match": org.get("waxy_lineage_match"),
    }
    return rec, fb_ploidy


_EMPTY_SAMPLE_COLS = (
    "genetic_sample_id", "catalogNumber", "exsiccatae_key", "genbank_accession", "project_id", "population_id",
    "replicate_pair_id", "taxon_raw", "species_standardized", "is_putative_novel_or_hybrid_query", "ploidy_level",
    "marker_platform", "decimalLatitude", "decimalLongitude", "coordinateUncertainty", "is_centroid_or_inst_coord",
    "coord_quarantine_reason", "typified_basionym", "concept_synonymy_status", "is_open_or_hybrid_concept",
    "stateProvince", "county", "eventDate", "hq_reads", "mapped_reads", "pct_repetitive", "n_called_loci",
    "missing_genotype_rate", "observed_het", "geno_quality_pass", "linkage_tier", "hdplot_retained_loci",
    "inferred_cytotype", "nquire_delta_logl", "plastid_clade", "its_ribotype", "cytonuclear_discordant",
    "public_plastome_match", "public_its_match", "waxy_lineage_match", "role_in_run",
)


def _global_vcf_cache_path(
    assets: StagedGenomicAssets, vouchers: Sequence[Dict[str, Any]], db_priors: Dict[str, Dict[str, Any]],
    min_hq_reads: int, max_missing_rate: float, paralog_ho_threshold: float, hdplot_d_threshold: float,
) -> Optional[Path]:
    uq_csv_p = PROJECT_ROOT / "data" / "taxonomy" / "user_query_vouchers.csv"
    sig_files = [*assets.variant_files[:1], *assets.dosage_files[:1], *assets.stats_files, *assets.key_files, *assets.metadata_csvs, *assets.organellar_files, *([uq_csv_p] if uq_csv_p.is_file() else [])]
    if not (assets.variant_files or assets.dosage_files): return None
    h = hashlib.sha256()
    for p in sig_files:
        try: st = p.stat(); h.update(f"{p.resolve()}|{st.st_mtime_ns}|{st.st_size}|".encode("utf-8"))
        except OSError: return None
    v_sig = "|".join(f"{v.get('catalogNumber','')}:{v.get('species_standardized','')}:{v.get('is_centroid_or_inst_coord','')}:{v.get('coord_quarantine_reason','')}:{v.get('concept_synonymy_status','')}:{v.get('is_open_or_hybrid_concept','')}:{v.get('type_status','')}:{v.get('typified_basionym','')}:{v.get('coordinateUncertainty','')}" for v in vouchers[:200])
    h.update(f"step06_v8|{min_hq_reads}|{max_missing_rate}|{paralog_ho_threshold}|{hdplot_d_threshold}|{len(vouchers)}|{len(db_priors.get('by_taxon', {}))}|{v_sig}".encode("utf-8"))
    return ((PROJECT_ROOT / "data" / ".pipeline_cache" / "genomics_supermatrix") if str(sig_files[0].resolve()).startswith(str((PROJECT_ROOT / "data").resolve())) else (Path(tempfile.gettempdir()) / "plantmatics_step06_vcf_cache")) / f"vcf_{h.hexdigest()[:24]}.pkl"


def run_genomic_ingestion(
    genomics_dir: Path, out_dir: Path, db_path: Optional[Path] = None, min_hq_reads: int = 50000,
    max_missing_rate: float = 0.80, paralog_ho_threshold: float = 0.60, hdplot_d_threshold: float = 4.0,
    demo: bool = False, vouchers_csv: Optional[Path] = None, focal_taxon: Optional[str] = None,
    intraspecific_mode: bool = False, genomic_tier: str = "legacy",
) -> Dict[str, Any]:
    """Ingest staged genomic assets, apply HDplot & taxon-stratified EB dosage estimation, link vouchers, and upsert Tier A SQLite."""
    gen_res, out_res = genomics_dir.resolve(), out_dir.resolve()
    if out_res != gen_res and gen_res in out_res.parents:
        raise ValueError(f"Refusing to write Tier B parsed outputs {out_dir} inside Tier A genomics directory {genomics_dir}")

    assets = discover_genomic_inputs(genomics_dir)
    eff_tier_req = str(genomic_tier or "legacy").strip().lower()
    if eff_tier_req == "legacy" and (vouchers_csv is not None or (focal_taxon and str(focal_taxon).strip())):
        eff_tier_req = "auto"
    has_dyn_inputs = assets.has_genetic_payload or (
        eff_tier_req != "legacy" and (has_valid_public_genomic_records(assets) or bool(focal_taxon and str(focal_taxon).strip()) or (vouchers_csv is not None and Path(vouchers_csv).is_file()))
    )
    if not has_dyn_inputs:
        logger.info("No active genomic payloads found in %s; skipping genomic ingestion (no-op).", genomics_dir)
        return {"status": "skipped_empty", "n_samples_total": 0, "n_samples_pass": 0, "n_loci_raw": 0, "n_loci_retained": 0}

    db_arg, vouchers, db_priors, existing_gs_ids = (str(db_path) if db_path else None), [], _load_db_cytology_priors(None), None
    try:
        ro_c = get_db_connection(db_path=db_arg, read_only=True, demo=False, init_schema=False, workspace_root=PROJECT_ROOT)
        try:
            vouchers, db_priors = _load_db_vouchers(ro_c), _load_db_cytology_priors(ro_c)
            if ro_c.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='genomic_samples'").fetchone():
                existing_gs_ids = {str(r[0]).strip() for r in ro_c.execute("SELECT genetic_sample_id FROM genomic_samples").fetchall() if r[0]}
        finally: ro_c.close()
    except Exception as exc:
        logger.warning("SQLite voucher lookup unavailable (%s); continuing with standalone linking.", exc)
        vouchers, db_priors = [], _load_db_cytology_priors(None)

    out_dir.mkdir(parents=True, exist_ok=True)
    dosage_out_path, hdplot_out_path, weights_out_path = out_dir / "allele_dosage_matrix.tsv", out_dir / "hdplot_locus_diagnostics.tsv", out_dir / "locus_weights.tsv"
    exsiccatae_index, records, dos_df, n_loci_raw, n_loci_retained = _build_exsiccatae_index(vouchers), [], None, 0, 0
    cache_p = _global_vcf_cache_path(assets, vouchers, db_priors, min_hq_reads, max_missing_rate, paralog_ho_threshold, hdplot_d_threshold) if assets.has_genetic_payload else None
    loaded_cache = False
    if cache_p is not None and cache_p.is_file():
        try:
            with cache_p.open("rb") as fh: c_obj = pickle.load(fh)
            records, dos_df, hd_df, weights_df = [dict(r) for r in c_obj["records"]], c_obj["dos_df"], c_obj["hd_df"], c_obj["weights_df"]
            n_loci_raw, n_loci_retained = int(c_obj["n_loci_raw"]), int(c_obj["n_loci_retained"])
            if hd_df is not None: hd_df.to_csv(hdplot_out_path, sep="\t", index=False, na_rep="NA")
            if weights_df is not None: weights_df.to_csv(weights_out_path, sep="\t", index=False, na_rep="NA")
            loaded_cache = True
        except Exception: loaded_cache = False

    if not loaded_cache and assets.has_genetic_payload:
        field_rows, direct_user_meta = _parse_field_metadata(assets.metadata_csvs)
        organellar_map = _load_organellar_metadata(assets.organellar_files)
        stats_map: Dict[str, Dict[str, Any]] = {}
        for sp in assets.stats_files:
            stats_map.update(_parse_stats_file(sp))
        dosage_samples, locus_ids, dosage_mat, ref_depth_mat, alt_depth_mat = [], [], np.empty((0, 0), dtype=np.float32), np.empty((0, 0), dtype=np.float32), np.empty((0, 0), dtype=np.float32)
        from_precomputed_dosage, marker_platform = False, "nextRAD"
        if assets.variant_files:
            primary_vcf = assets.variant_files[0]
            if "hifi" in primary_vcf.name.lower() or "pacbio" in primary_vcf.name.lower(): marker_platform = "PacBio_HiFi"
            elif "ddrad" in primary_vcf.name.lower(): marker_platform = "ddRAD"
            dosage_samples, locus_ids, dosage_mat, ref_depth_mat, alt_depth_mat = _parse_vcf_with_depths(primary_vcf)
        if assets.dosage_files:
            d_sids, d_loci, d_mat = _parse_dosage_table(assets.dosage_files[0])
            if d_sids and d_loci:
                marker_platform = "PacBio_HiFi" if not assets.variant_files else marker_platform
                if ref_depth_mat.size > 0 and alt_depth_mat.size > 0:
                    ref_depth_mat, alt_depth_mat = align_vcf_depths_to_dosage_grid(d_sids, d_loci, dosage_samples, locus_ids, ref_depth_mat, alt_depth_mat)
                else:
                    ref_depth_mat, alt_depth_mat = np.empty((0, 0), dtype=np.float32), np.empty((0, 0), dtype=np.float32)
                dosage_samples, locus_ids, dosage_mat, from_precomputed_dosage = d_sids, d_loci, d_mat, True
        all_sample_ids = list(dict.fromkeys(sid for src in (dosage_samples, list(stats_map.keys()), _parse_key_samples(assets.key_files), list(direct_user_meta.keys())) for sid in src if sid))
        gcfg = resolve_genomics_config() or {}
        min_het_cfg, strong_bic_cfg, min_logl_per_locus_cfg = int(gcfg.get("nquire_min_het_loci", 60)), float(gcfg.get("nquire_strong_delta_bic", 25.0)), float(gcfg.get("nquire_min_delta_logl_per_locus", 0.15))
        sample_idx_map, n_loci_raw = {sid: i for i, sid in enumerate(dosage_samples)}, (int(dosage_mat.shape[1]) if dosage_mat.ndim == 2 else 0)
        ex_prior_lc = {_normalize_exsiccatae_lookup_key(k).lower(): v for k, v in db_priors["by_exsiccatae"].items()}
        fallback_ploidy_by_sid, cyto_ctx_by_sid, ref_holdout_sids = {}, {}, set()
        user_q_map = load_user_query_vouchers(PROJECT_ROOT)
        for sid in all_sample_ids:
            rec, fb_pl = _resolve_sample_record(sid, vouchers, exsiccatae_index, field_rows, direct_user_meta, stats_map, organellar_map, db_priors, ex_prior_lc, dosage_mat, ref_depth_mat, alt_depth_mat, sample_idx_map, n_loci_raw, marker_platform, min_hq_reads, max_missing_rate, cyto_ctx_out=cyto_ctx_by_sid, ref_holdout_out=ref_holdout_sids, user_q_map=user_q_map)
            records.append(rec); fallback_ploidy_by_sid[sid] = fb_pl
        if unvouch_sids := [r["genetic_sample_id"] for r in records if not r.get("catalogNumber")]:
            logger.warning("Sequenced sample(s) lack herbarium voucher accession (%d unvouchered; deposit voucher to upgrade from G3/G4): %s", len(unvouch_sids), ", ".join(unvouch_sids))
        paraloss_catalog = _load_paraloss1272_catalog(genomics_dir)
        hd_df, weights_df = None, None
        if dosage_samples and n_loci_raw > 0:
            pass_recs = [r for r in records if r["geno_quality_pass"] == 1 and r["genetic_sample_id"] in sample_idx_map]
            pass_ids = [r["genetic_sample_id"] for r in pass_recs]
            ref_pass_recs = [r for r in pass_recs if r["is_putative_novel_or_hybrid_query"] == 0 and r.get("is_open_or_hybrid_concept", 0) == 0 and r["genetic_sample_id"] not in ref_holdout_sids]
            pass_rows = [sample_idx_map[s] for s in pass_ids]
            ref_recs_eff = ref_pass_recs if ref_pass_recs else pass_recs
            ref_rows = [sample_idx_map[r["genetic_sample_id"]] for r in ref_recs_eff]
            if pass_rows:
                rep_sidxs: Dict[str, List[int]] = {}
                for pr in pass_recs:
                    if rpid := str(pr.get("replicate_pair_id") or "").strip():
                        rep_sidxs.setdefault(rpid, []).append(sample_idx_map[pr["genetic_sample_id"]])
                def _pool_vecs(sidx_c: int, rpid_c: str, idx_sl: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
                    grp = rep_sidxs.get(rpid_c) if rpid_c else None
                    if not grp or len(grp) < 2:
                        return ref_depth_mat[sidx_c, idx_sl], alt_depth_mat[sidx_c, idx_sl], dosage_mat[sidx_c, idx_sl]
                    rm, am, dm = ref_depth_mat[grp, :][:, idx_sl], alt_depth_mat[grp, :][:, idx_sl], dosage_mat[grp, :][:, idx_sl]
                    fin_d, fin_g = np.isfinite(rm) & np.isfinite(am), np.isfinite(dm)
                    rv_p = np.where(np.any(fin_d, axis=0), np.sum(np.where(fin_d, rm, 0.0), axis=0), np.nan)
                    av_p = np.where(np.any(fin_d, axis=0), np.sum(np.where(fin_d, am, 0.0), axis=0), np.nan)
                    dv_p = np.divide(np.sum(np.where(fin_g, dm, 0.0), axis=0), np.maximum(1, np.sum(fin_g, axis=0)), out=np.full(dm.shape[1], np.nan), where=np.any(fin_g, axis=0))
                    return rv_p, av_p, dv_p
                cyto_cache, cyto_lock = {}, threading.Lock()
                def _cached_cyto(sidx_c: int, rpid_c: str, idx_sl: Any, u_p: Any, sp_m: Any, sp_mu: bool, is_q: bool) -> Tuple[str, Any]:
                    rv, av, dv = _pool_vecs(sidx_c, rpid_c, idx_sl)
                    hm = np.isfinite(rv) & np.isfinite(av) & np.isfinite(dv) & ((rv + av) >= 10.0) & (dv > 0.05) & (dv < 0.95)
                    ck = (rpid_c or sidx_c, u_p, sp_m, bool(sp_mu), bool(is_q), rv[hm].tobytes(), av[hm].tobytes())
                    with cyto_lock: hit_c = cyto_cache.get(ck)
                    if hit_c is None:
                        hit_c = _infer_sample_cytotype(rv, av, dv, u_p, species_modal_ploidy=sp_m, is_multi_cytotype=sp_mu, min_het_loci=min_het_cfg, strong_delta_bic=strong_bic_cfg, min_delta_logl_per_locus=min_logl_per_locus_cfg, is_query=is_q)
                        with cyto_lock: cyto_cache[ck] = hit_c
                    return hit_c
                # Empirical-prior-only diploid anchor selection BEFORE HDplot (zero circular pre-HDplot ploidy inference)
                ref_cytos, ref_plds, ref_taxa_l = [], [], []
                for r_item in ref_recs_eff:
                    sid_r, cur_c = r_item["genetic_sample_id"], str(r_item.get("inferred_cytotype") or "").strip()
                    u_pl, sp_m, sp_mu, _ = cyto_ctx_by_sid.get(sid_r, (r_item.get("ploidy_level"), None, False, False))
                    ref_cytos.append(cur_c); ref_plds.append(u_pl if u_pl is not None else (sp_m if not sp_mu else None))
                    ref_taxa_l.append(str(r_item.get("species_standardized") or "").strip())
                rd_ref = ref_depth_mat[ref_rows, :] if ref_depth_mat.size > 0 else np.empty((0, 0), dtype=np.float32)
                ad_ref = alt_depth_mat[ref_rows, :] if alt_depth_mat.size > 0 else np.empty((0, 0), dtype=np.float32)
                keep_mask, hd_df = _evaluate_hdplot_loci(dosage_mat[pass_rows, :], dosage_mat[ref_rows, :], rd_ref, ad_ref, locus_ids, h_max=paralog_ho_threshold, d_max=hdplot_d_threshold, paraloss_catalog=paraloss_catalog, ref_cytotypes=ref_cytos, ref_ploidies=ref_plds, ref_taxa=ref_taxa_l)
                hd_df.to_csv(hdplot_out_path, sep="\t", index=False, na_rep="NA")
                kept_indices = np.where(keep_mask)[0]
                n_loci_retained = int(kept_indices.size)
                kept_loci, kept_dosage = [locus_ids[int(j)] for j in kept_indices], dosage_mat[pass_rows, :][:, kept_indices]
                if ref_depth_mat.size > 0 and alt_depth_mat.size > 0 and n_loci_retained > 0:
                    sc_indices = np.where(keep_mask & (hd_df["is_paraloss1272_single_copy"].to_numpy(dtype=int) == 1))[0]
                    clean_cyto_idx = np.where(keep_mask & (hd_df["paraloss_status"].astype(str).to_numpy() != "multi_copy"))[0]
                    base_cyto_idx = clean_cyto_idx if clean_cyto_idx.size >= 15 else kept_indices
                    def _fit_cyto_one(r_item: Dict[str, Any]) -> Tuple[Dict[str, Any], str, Any, str, bool]:
                        sid, rpid = r_item["genetic_sample_id"], str(r_item.get("replicate_pair_id") or "").strip()
                        sidx, use_idx, is_q = sample_idx_map[sid], base_cyto_idx, bool(r_item.get("is_putative_novel_or_hybrid_query"))
                        if sc_indices.size >= min_het_cfg:
                            rv_sc, av_sc, dv_sc = _pool_vecs(sidx, rpid, sc_indices); dp_sc = rv_sc + av_sc
                            hm_sc = np.isfinite(rv_sc) & np.isfinite(av_sc) & np.isfinite(dv_sc) & (dp_sc >= 10.0) & (dv_sc > 0.05) & (dv_sc < 0.95)
                            if np.any(hm_sc) and int(np.sum(((av_sc[hm_sc] / np.maximum(1.0, dp_sc[hm_sc])) >= 0.10) & ((av_sc[hm_sc] / np.maximum(1.0, dp_sc[hm_sc])) <= 0.90))) >= min_het_cfg:
                                use_idx = sc_indices
                        u_pl, sp_m, sp_mu, has_u_cyto = cyto_ctx_by_sid.get(sid, (r_item.get("ploidy_level"), None, False, False))
                        inf_c, nq_d = _cached_cyto(sidx, rpid, use_idx, u_pl, sp_m, sp_mu, is_q)
                        return r_item, sid, inf_c, nq_d, has_u_cyto
                    n_cw = min(resolve_max_workers(), len(pass_recs)) if len(pass_recs) >= 8 else 1
                    if n_cw > 1:
                        with ThreadPoolExecutor(max_workers=n_cw) as cyto_pool: cyto_results = list(cyto_pool.map(_fit_cyto_one, pass_recs))
                    else: cyto_results = [_fit_cyto_one(r_item) for r_item in pass_recs]
                    for r_item, sid, inf_c, nq_d, has_u_cyto in cyto_results:
                        if not has_u_cyto: r_item["inferred_cytotype"] = inf_c
                        r_item["nquire_delta_logl"] = nq_d
                        if str(r_item.get("inferred_cytotype") or "") in _CYTO_TO_PLOIDY: fallback_ploidy_by_sid[sid] = _CYTO_TO_PLOIDY[str(r_item["inferred_cytotype"])]
                if not from_precomputed_dosage and ref_depth_mat.size > 0 and n_loci_retained > 0:
                    kept_dosage = _compute_eb_polyrad_dosage(kept_dosage, ref_depth_mat[pass_rows, :][:, kept_indices], alt_depth_mat[pass_rows, :][:, kept_indices], [str(r["inferred_cytotype"]) for r in pass_recs], fallback_ploidies=[fallback_ploidy_by_sid.get(r["genetic_sample_id"]) for r in pass_recs])
                for pos_i, r in enumerate(pass_recs):
                    r["hdplot_retained_loci"] = int(np.sum(np.isfinite(kept_dosage[pos_i, :]))) if n_loci_retained > 0 else 0
                dos_df = pd.DataFrame(np.round(kept_dosage, 4), columns=kept_loci); dos_df.insert(0, "genetic_sample_id", pass_ids)
                if n_loci_retained > 0:
                    weights_df = hd_df.loc[hd_df["hdplot_keep"] == 1, ["locus_id", "paraloss_status", "locus_paralogy_weight", "is_paraloss1272_single_copy"]].reset_index(drop=True)
                    weights_df.to_csv(weights_out_path, sep="\t", index=False, na_rep="NA")
        if cache_p is not None and not demo:
            try:
                cache_p.parent.mkdir(parents=True, exist_ok=True)
                tmp_cp = cache_p.with_name(f"{cache_p.name}.{os.getpid()}.tmp")
                with tmp_cp.open("wb") as fh:
                    pickle.dump({"records": records, "dos_df": dos_df, "hd_df": hd_df, "weights_df": weights_df, "n_loci_raw": n_loci_raw, "n_loci_retained": n_loci_retained}, fh)
                os.replace(tmp_cp, cache_p)
            except Exception: pass

    active_tier = "Tier_1_NextRAD_PopGen"
    tier_manifest_path: Optional[Path] = None
    if eff_tier_req != "legacy":
        cohort = resolve_and_stage_dynamic_genomic_cohort(
            genomics_dir=genomics_dir, out_dir=out_dir, assets=assets, global_records=records, global_dosage_df=dos_df,
            vouchers=vouchers, exsiccatae_index=exsiccatae_index, db_priors=db_priors, vouchers_csv=vouchers_csv,
            focal_taxon=focal_taxon, intraspecific_mode=bool(intraspecific_mode), genomic_tier=eff_tier_req,
        )
        records, dos_df = cohort["records"], cohort["dosage_df"]
        active_tier = str(cohort["manifest"]["active_genomic_tier"])
        tier_manifest_path = out_dir / "genomic_tier_manifest.json"
    if dos_df is not None and not dos_df.empty:
        dos_df.to_csv(dosage_out_path, sep="\t", index=False, na_rep="NA")

    samples_csv = out_dir / "parsed_genomic_samples.csv"
    (pd.DataFrame(records) if records else pd.DataFrame(columns=list(_EMPTY_SAMPLE_COLS))).to_csv(samples_csv, index=False)
    if assets.has_genetic_payload and records:
        try:
            from plantmatics.genomics.ingest.step06_rad_paraloss_homology import place_unrepresented_nextrad_taxa_on_backbone
            place_unrepresented_nextrad_taxa_on_backbone(genomics_dir, out_dir, parsed_samples_csv=samples_csv)
        except Exception: pass
        try:
            from plantmatics.genomics.ingest.step06_query_paraloss_affinity import compute_query_paraloss_nuclear_affinity
            compute_query_paraloss_nuclear_affinity(genomics_dir, out_dir, parsed_samples_csv=samples_csv)
        except Exception: pass
    manifest = {
        "genomics_dir": str(genomics_dir), "out_dir": str(out_dir), "parsed_samples_csv": str(samples_csv),
        "allele_dosage_tsv": str(dosage_out_path) if dosage_out_path.exists() else None,
        "hdplot_diagnostics_tsv": str(hdplot_out_path) if hdplot_out_path.exists() else None,
        "locus_weights_tsv": str(weights_out_path) if weights_out_path.exists() else None,
        "tier_manifest_json": str(tier_manifest_path) if tier_manifest_path and tier_manifest_path.exists() else None,
        "active_genomic_tier": active_tier, "tree_files": [str(p) for p in assets.tree_files],
        "alignment_files": [str(p) for p in assets.alignment_files], "organellar_files": [str(p) for p in assets.organellar_files],
        "public_reference_files": [str(p) for p in assets.public_reference_files], "admixture_q_files": [str(p) for p in assets.admixture_q_files],
        "n_samples_total": len(records), "n_samples_pass": int(sum(1 for r in records if r.get("geno_quality_pass") == 1)),
        "n_loci_raw": n_loci_raw, "n_loci_retained": n_loci_retained,
    }
    (out_dir / "genomic_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    rec_sids = {str(r.get("genetic_sample_id") or "").strip() for r in records if r.get("genetic_sample_id")}
    need_upsert = (not demo) and bool(records) and (not loaded_cache or existing_gs_ids is None or not rec_sids.issubset(existing_gs_ids))
    if need_upsert:
        try:
            w_conn = get_db_connection(db_path=db_arg, read_only=False, demo=False, init_schema=(existing_gs_ids is None), workspace_root=PROJECT_ROOT)
            try: upsert_genomic_samples(w_conn, records, preserve_existing_on_null=True)
            finally: w_conn.close()
        except Exception as exc: logger.warning("SQLite genomic upsert note: %s", exc)
    logger.info("Ingested %d genomic samples (%d QC-passing, %d/%d singleton loci retained after HDplot H<=%.2f, |D|<=%.1f).", manifest["n_samples_total"], manifest["n_samples_pass"], n_loci_retained, n_loci_raw, paralog_ho_threshold, hdplot_d_threshold)
    return {"status": "ingested", **manifest}


def main(argv: Optional[Sequence[str]] = None) -> int:
    gcfg = resolve_genomics_config()
    p = argparse.ArgumentParser(description="Ingest staged genomic data into Packera Tier A SQLite.")
    p.add_argument("--genomics-dir", type=Path, default=PROJECT_ROOT / "data" / "genomics")
    p.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "outputs" / "reports")
    p.add_argument("--db-path", "--db", dest="db_path", type=Path, default=None)
    p.add_argument("--vouchers", type=Path, default=None); p.add_argument("--focal-taxon", type=str, default=None)
    p.add_argument("--intraspecific-mode", action="store_true", default=False)
    p.add_argument("--genomic-tier", default="legacy", choices=("legacy", "auto", "tier1", "tier2", "tier3", "tier4"))
    p.add_argument("--min-hq-reads", type=int, default=int(gcfg["min_hq_reads"])); p.add_argument("--max-missing", type=float, default=float(gcfg["max_missing_rate"]))
    p.add_argument("--paralog-ho", type=float, default=float(gcfg["paralog_ho_threshold"])); p.add_argument("--hdplot-d", type=float, default=float(gcfg["hdplot_d_threshold"]))
    p.add_argument("--demo", action="store_true"); p.add_argument("--check-only", action="store_true"); p.add_argument("--check-dynamic", action="store_true")
    p.add_argument("--auto-skip-if-empty", action="store_true"); p.add_argument("--emit-status-json", type=Path, default=None)
    args = p.parse_args(list(argv) if argv is not None else None)
    if args.check_only: print(f"HAS_GENOMIC_INPUTS={1 if discover_genomic_inputs(args.genomics_dir).has_genetic_payload else 0}"); return 0
    if args.check_dynamic:
        assets = discover_genomic_inputs(args.genomics_dir)
        print(f"HAS_DYNAMIC_GENOMIC_INPUTS={1 if (assets.has_genetic_payload or has_valid_public_genomic_records(assets) or bool(args.focal_taxon) or bool(args.vouchers and Path(args.vouchers).is_file())) else 0}"); return 0
    if args.auto_skip_if_empty:
        assets_c = discover_genomic_inputs(args.genomics_dir)
        has_any = bool(assets_c.has_genetic_payload or has_valid_public_genomic_records(assets_c) or bool(args.focal_taxon) or bool(args.vouchers and Path(args.vouchers).is_file()))
        if not has_any:
            if args.emit_status_json: args.emit_status_json.parent.mkdir(parents=True, exist_ok=True); args.emit_status_json.write_text(json.dumps({"has_geno": False, "status": "skipped"}), encoding="utf-8")
            return 0
    res_ing = run_genomic_ingestion(args.genomics_dir, args.out_dir, db_path=args.db_path, min_hq_reads=args.min_hq_reads, max_missing_rate=args.max_missing, paralog_ho_threshold=args.paralog_ho, hdplot_d_threshold=args.hdplot_d, demo=bool(args.demo), vouchers_csv=args.vouchers, focal_taxon=args.focal_taxon, intraspecific_mode=bool(args.intraspecific_mode), genomic_tier=args.genomic_tier)
    if args.emit_status_json:
        args.emit_status_json.parent.mkdir(parents=True, exist_ok=True); args.emit_status_json.write_text(json.dumps({"has_geno": True, "status": str(res_ing.get("status", "ingested")), "active_genomic_tier": str(res_ing.get("active_genomic_tier", ""))}), encoding="utf-8")
    return 0

if __name__ == "__main__": raise SystemExit(main())
