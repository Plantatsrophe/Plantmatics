"""Global-default geographic scope resolver plus Step 01 multi-portal and Step 07 adaptive plate bridges."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

from plantmatics.core.config.config import resolve_target_genus
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.runtime.io_utils import safe_finite_float
from plantmatics.gui_backend.study_hydration import ingest_harvest_records_into_study_db
from plantmatics.harvest.connectors.connector_base import HarvestQuery
from plantmatics.harvest.connectors.multi_portal_orchestrator import run_global_voucher_harvest
from plantmatics.synthesis.adaptive.evidence_manifest import (
    build_step07_evidence_manifest,
    write_evidence_manifest_atomic,
)
from plantmatics.synthesis.adaptive.synthesis_registry import plan_adaptive_figure_slots

_EASTERN_NA_LON = (-104.0, -52.0)
_EASTERN_NA_LAT = (24.0, 52.0)
_NORTH_AMERICA_COUNTRIES = frozenset({"US", "USA", "CA", "CAN", "MX", "MEX"})


def _read_lonlat_from_db_or_csv(db_path: Path, csv_path: Optional[Path] = None) -> Tuple[List[float], List[float]]:
    lons: List[float] = []
    lats: List[float] = []
    if csv_path and csv_path.is_file():
        try:
            with csv_path.open("r", encoding="utf-8-sig", newline="") as fh:
                for row in csv.DictReader(fh):
                    lo = safe_finite_float(row.get("decimalLongitude"))
                    la = safe_finite_float(row.get("decimalLatitude"))
                    if lo is not None and la is not None and not (abs(lo) < 0.01 and abs(la) < 0.01):
                        lons.append(lo)
                        lats.append(la)
            if lons:
                return lons, lats
        except Exception:
            pass
    if db_path.is_file():
        try:
            conn = get_db_connection(db_path=db_path, init_schema=False)
            try:
                rows = conn.execute(
                    "SELECT decimalLongitude, decimalLatitude FROM vouchers "
                    "WHERE decimalLongitude IS NOT NULL AND decimalLatitude IS NOT NULL LIMIT 5000;"
                ).fetchall()
            finally:
                conn.close()
            for lo_r, la_r in rows:
                lo, la = safe_finite_float(lo_r), safe_finite_float(la_r)
                if lo is not None and la is not None and not (abs(lo) < 0.01 and abs(la) < 0.01):
                    lons.append(lo)
                    lats.append(la)
        except Exception:
            pass
    return lons, lats


def resolve_auto_geographic_scope(engine: Any) -> str:
    """Resolve `geographic_scope='auto'` from harvester settings, countries, or voucher coordinates."""
    raw_scope = str(getattr(engine, "geographic_scope", "auto") or "auto").strip().lower()
    if raw_scope and raw_scope != "auto":
        return raw_scope

    h_cfg = getattr(engine, "harvester_config", None)
    if isinstance(h_cfg, Mapping):
        h_scope = str(h_cfg.get("geographic_scope") or "").strip().lower()
        if h_scope and h_scope != "auto":
            return h_scope

    countries = [str(c).strip().upper() for c in (getattr(engine, "countries", ()) or ()) if str(c).strip()]
    if countries:
        return "north_america" if all(c in _NORTH_AMERICA_COUNTRIES for c in countries) else "global"

    target_g = str(getattr(engine, "focal_taxon", "") or resolve_target_genus()).strip().split()[0].lower()
    run_csv = Path(engine.run_dir) / "data/tables/curated_vouchers.csv"
    lons, lats = _read_lonlat_from_db_or_csv(Path(engine.db_path), run_csv)
    if lons:
        in_ena = all(_EASTERN_NA_LON[0] <= lo <= _EASTERN_NA_LON[1] and _EASTERN_NA_LAT[0] <= la <= _EASTERN_NA_LAT[1] for lo, la in zip(lons, lats))
        if in_ena and target_g == "packera":
            return "eastern_na"
        in_na = all(-170.0 <= lo <= -50.0 and 14.0 <= la <= 75.0 for lo, la in zip(lons, lats))
        return "north_america" if in_na else "global"

    return "global"


def should_use_global_multi_portal_step01(engine: Any) -> bool:
    """Route Step 01 through `multi_portal_orchestrator` for Harvester Studio plans or global scopes."""
    if getattr(engine, "harvester_config", None) or str(getattr(engine, "harvester_plan_path", "") or "").strip():
        return True
    eff_scope = resolve_auto_geographic_scope(engine)
    if eff_scope != "eastern_na":
        return True
    target_g = str(getattr(engine, "focal_taxon", "") or resolve_target_genus()).strip().split()[0].lower()
    return target_g != "packera"


def run_global_step01_bridge(engine: Any, env: Mapping[str, str]) -> Dict[str, Any]:
    """Execute global multi-portal Step 01 harvest and persist vouchers + GBIF DOI to Study SQLite."""
    h_cfg: Dict[str, Any] = dict(getattr(engine, "harvester_config", None) or {})
    plan_p_str = str(getattr(engine, "harvester_plan_path", "") or env.get("PLANTMATICS_HARVESTER_PLAN") or "").strip()
    if plan_p_str and Path(plan_p_str).is_file():
        try:
            loaded = json.loads(Path(plan_p_str).read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                h_cfg = {**loaded, **h_cfg}
        except Exception:
            pass

    eff_scope = resolve_auto_geographic_scope(engine)
    taxa = list(h_cfg.get("taxa") or engine.taxa or ([engine.focal_taxon] if engine.focal_taxon else [resolve_target_genus()]))
    target_genus = str(h_cfg.get("target_genus") or (taxa[0].split()[0] if taxa else resolve_target_genus())).strip()
    raw_bbox = h_cfg.get("bbox") or getattr(engine, "bbox", None)
    bbox_t = (float(raw_bbox[0]), float(raw_bbox[1]), float(raw_bbox[2]), float(raw_bbox[3])) if raw_bbox and len(raw_bbox) == 4 else None
    query = HarvestQuery(
        taxa=taxa,
        target_genus=target_genus,
        target_family=str(h_cfg.get("target_family") or ""),
        geographic_scope=eff_scope,
        countries=list(h_cfg.get("countries") or engine.countries or ()),
        states_provinces=list(h_cfg.get("states_provinces") or getattr(engine, "states_provinces", ()) or ()),
        tdwg_regions=list(h_cfg.get("tdwg_regions") or getattr(engine, "tdwg_regions", ()) or ()),
        bbox=bbox_t,
        max_records_per_taxon=int(h_cfg.get("max_records_per_taxon") or (engine.limit or 500)),
        require_image=bool(h_cfg.get("require_image", True)),
        request_gbif_doi=bool(h_cfg.get("request_gbif_doi", False)),
    )
    res = run_global_voucher_harvest(
        query,
        portals=h_cfg.get("portals"),
        dwca_paths=[Path(p) for p in (h_cfg.get("dwca_paths") or ()) if str(p).strip()],
        iiif_manifest_urls=list(h_cfg.get("iiif_manifest_urls") or ()),
        jstor_refs=list(h_cfg.get("jstor_refs") or ()),
        expand_synonyms=bool(h_cfg.get("expand_synonyms", True)),
        retain_ungeoreferenced=bool(h_cfg.get("retain_ungeoreferenced", True)),
        workspace_root=engine.workspace_root,
        max_workers=min(8, max(1, int(engine.eff_threads))),
    )
    records: List[Dict[str, Any]] = list(res.get("records") or [])
    ingest_harvest_records_into_study_db(Path(engine.db_path), records, target_genus=target_genus)

    out_csv = Path(engine.run_dir) / "data/tables/curated_vouchers.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "catalogNumber", "institutionCode", "scientificName", "species_standardized",
        "recordedBy", "recordNumber", "eventDate", "year", "countryCode", "stateProvince",
        "county", "locality", "decimalLatitude", "decimalLongitude", "type_status",
        "georef_qc_status", "tdwg_range_status", "data_source", "gbif_download_doi", "image_path",
    ]
    tmp_csv = out_csv.parent / f"{out_csv.name}.{os.getpid()}.tmp"
    with tmp_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in records:
            img_p = str(r.get("image_path") or r.get("image_preview") or "").strip()
            if not img_p and isinstance(r.get("media"), list) and r["media"]:
                m0 = r["media"][0]
                if isinstance(m0, Mapping):
                    img_p = str(m0.get("identifier") or "").strip()
            w.writerow({
                "catalogNumber": r.get("catalogNumber", ""),
                "institutionCode": r.get("institutionCode", ""),
                "scientificName": r.get("scientificName", ""),
                "species_standardized": r.get("species_standardized") or r.get("scientificName", ""),
                "recordedBy": r.get("recordedBy", ""),
                "recordNumber": r.get("recordNumber", ""),
                "eventDate": r.get("eventDate", ""),
                "year": r.get("year", ""),
                "countryCode": r.get("countryCode", ""),
                "stateProvince": r.get("stateProvince", ""),
                "county": r.get("county", ""),
                "locality": r.get("locality", ""),
                "decimalLatitude": r.get("decimalLatitude", ""),
                "decimalLongitude": r.get("decimalLongitude", ""),
                "type_status": r.get("typeStatus") or r.get("type_status", ""),
                "georef_qc_status": r.get("georef_qc_status", "valid"),
                "tdwg_range_status": r.get("tdwg_range_status", ""),
                "data_source": r.get("data_source") or r.get("_portal_label", ""),
                "gbif_download_doi": r.get("gbif_download_doi") or res.get("gbif_download_doi", ""),
                "image_path": img_p,
            })
    os.replace(tmp_csv, out_csv)

    summary = {k: v for k, v in res.items() if k != "records"}
    summary["n_unique_vouchers"] = len(records)
    rep_p = Path(engine.run_dir) / "outputs/reports/harvester_session_summary.json"
    rep_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_j = rep_p.parent / f"{rep_p.name}.{os.getpid()}.tmp"
    tmp_j.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_j, rep_p)
    return summary


def _read_csv_rows_limited(path: Path, limit: int = 800) -> List[Dict[str, Any]]:
    if not path.is_file():
        return []
    out: List[Dict[str, Any]] = []
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            for idx, row in enumerate(csv.DictReader(fh)):
                if idx >= limit:
                    break
                out.append(dict(row))
    except Exception:
        return []
    return out


def emit_step07_manifest_and_adaptive_plate(engine: Any, env: Mapping[str, str], warm_r_sock: str) -> Dict[str, Any]:
    """Write `step07_evidence_manifest.json` and invoke `step07_adaptive_plate_router.R` when adaptive."""
    rdir = Path(engine.run_dir)
    v_csv = rdir / "data/tables/curated_vouchers.csv"
    lons, lats = _read_lonlat_from_db_or_csv(Path(engine.db_path), v_csv)

    harv_sum: Optional[Dict[str, Any]] = None
    harv_p = rdir / "outputs/reports/harvester_session_summary.json"
    if harv_p.is_file():
        try:
            harv_sum = json.loads(harv_p.read_text(encoding="utf-8"))
        except Exception:
            harv_sum = None

    target_g = str(engine.focal_taxon or resolve_target_genus()).strip().split()[0] or "Packera"
    manifest = build_step07_evidence_manifest(
        target_genus=target_g,
        bauplan_id=str(engine.bauplan_id or "auto"),
        evolutionary_mode=str(engine.evolutionary_mode or "auto"),
        run_dir=rdir,
        harvester_summary=harv_sum,
        lons=lons,
        lats=lats,
    )
    man_path = write_evidence_manifest_atomic(manifest, rdir / "outputs/reports/step07_evidence_manifest.json")

    region_code = str((manifest.get("map_projection") or {}).get("region_code") or "global")
    is_non_classic = bool(
        region_code != "north_america"
        or manifest.get("bauplan_id") != "herb_rosette_cauline"
        or manifest.get("evolutionary_mode") != "bifurcating_sexual_msc"
        or bool(engine.morph_plan_path or engine.ecology_plan_path or engine.genomics_plan_path)
        or not engine.plan.formal_species_split_eligible
    )
    if is_non_classic and not engine.defer_figures:
        ref_rows = _read_csv_rows_limited(rdir / "data/tables/morphometric_flags.csv") or _read_csv_rows_limited(v_csv)
        ent_rows = _read_csv_rows_limited(rdir / "outputs/reports/novel_taxa_consensus_summary.csv")
        taxa = sorted({str(r.get("species_standardized") or "").strip() for r in ref_rows if str(r.get("species_standardized") or "").strip()})
        fig_plan = plan_adaptive_figure_slots(manifest, taxa=taxa)
        out_png = rdir / "outputs/figures/Figure_Adaptive_Integrative_Synthesis.png"
        spec_path = rdir / "outputs/reports/step07_adaptive_plate_spec.json"
        spec_payload = {
            "out_path": str(out_png),
            "format": "png",
            "manifest": manifest,
            "figure_plan": fig_plan,
            "ref_rows": ref_rows,
            "entity_rows": ent_rows,
            "key_chars_rows": _read_csv_rows_limited(rdir / "outputs/reports/diagnostic_character_ranking.csv"),
            "barcode_rows": _read_csv_rows_limited(rdir / "outputs/reports/single_locus_delimitation.csv"),
            "fst_rows": _read_csv_rows_limited(rdir / "outputs/reports/popgen_diversity_fst.csv"),
            "soil_rows": _read_csv_rows_limited(rdir / "outputs/reports/soil_habitat_contrast.csv"),
        }
        tmp_sp = spec_path.parent / f"{spec_path.name}.{os.getpid()}.tmp"
        tmp_sp.write_text(json.dumps(spec_payload, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp_sp, spec_path)
        if ref_rows or ent_rows:
            engine.run_r(
                "plantmatics/figures/synth_plates/step07_adaptive_plate_router.R",
                ["--spec-json", str(spec_path)],
                env,
                warm_r_sock,
            )
    return {"manifest_path": str(man_path), "manifest": manifest, "adaptive_plate_triggered": is_non_classic}
