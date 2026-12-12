"""Unified Step 07 Evidence Manifest builder and global equal-area map projection auto-selector."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.runtime.io_utils import safe_finite_float
from plantmatics.synthesis.adaptive.synthesis_registry import (
    BAUPLAN_COLLECTION_CHECKLISTS,
    EVOLUTIONARY_MODES_SPEC,
)


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _read_json_safe(path: Path) -> Dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
        return raw if isinstance(raw, dict) else {}
    except Exception:
        return {}


def resolve_global_projection_spec(
    lons: Sequence[Any] = (),
    lats: Sequence[Any] = (),
    *,
    geographic_scope: str = "auto",
) -> Dict[str, Any]:
    """Select an optimal equal-area projection anywhere on Earth from occurrence coordinates."""
    valid_pts: List[tuple[float, float]] = []
    for lo, la in zip(lons, lats):
        lof, laf = safe_finite_float(lo), safe_finite_float(la)
        if lof is not None and laf is not None and -180.0 <= lof <= 180.0 and -90.0 <= laf <= 90.0:
            if not (abs(lof) < 0.01 and abs(laf) < 0.01):
                valid_pts.append((lof, laf))

    if not valid_pts:
        return {
            "region_code": "north_america" if geographic_scope in {"eastern_na", "north_america"} else "global",
            "crs_epsg": 5070 if geographic_scope in {"eastern_na", "north_america"} else None,
            "proj4": "+proj=eqearth +datum=WGS84 +units=m +no_defs",
            "crs_label": "EPSG:5070 Albers" if geographic_scope in {"eastern_na", "north_america"} else "Equal Earth Global",
            "center_lon": -84.0 if geographic_scope in {"eastern_na", "north_america"} else 0.0,
            "center_lat": 37.0 if geographic_scope in {"eastern_na", "north_america"} else 0.0,
            "bbox_lonlat": [-105.0, 24.0, -66.0, 50.0] if geographic_scope in {"eastern_na", "north_america"} else [-175.0, -56.0, 175.0, 72.0],
        }

    lo_vals = [p[0] for p in valid_pts]
    la_vals = [p[1] for p in valid_pts]
    min_lo, max_lo = min(lo_vals), max(lo_vals)
    min_la, max_la = min(la_vals), max(la_vals)
    mid_lo = round((min_lo + max_lo) / 2.0, 3)
    mid_la = round((min_la + max_la) / 2.0, 3)
    span_lo = max_lo - min_lo
    span_la = max_la - min_la

    # 1. North America (preserves canonical EPSG:5070 Albers bit-compatibility)
    if min_lo >= -170.0 and max_lo <= -50.0 and min_la >= 14.0 and max_la <= 75.0:
        return {
            "region_code": "north_america",
            "crs_epsg": 5070,
            "proj4": "EPSG:5070",
            "crs_label": "EPSG:5070 NAD83 / Conus Albers",
            "center_lon": mid_lo,
            "center_lat": mid_la,
            "bbox_lonlat": [round(min_lo, 3), round(min_la, 3), round(max_lo, 3), round(max_la, 3)],
        }

    # 2. Australia / New Zealand / Oceania
    if min_lo >= 110.0 and max_lo <= 180.0 and min_la >= -50.0 and max_la <= -8.0:
        return {
            "region_code": "oceania",
            "crs_epsg": 3577,
            "proj4": "EPSG:3577",
            "crs_label": "EPSG:3577 GDA94 / Australian Albers",
            "center_lon": mid_lo,
            "center_lat": mid_la,
            "bbox_lonlat": [round(min_lo, 3), round(min_la, 3), round(max_lo, 3), round(max_la, 3)],
        }

    # 3. Europe & Mediterranean
    if min_lo >= -25.0 and max_lo <= 45.0 and min_la >= 34.0 and max_la <= 72.0:
        return {
            "region_code": "europe",
            "crs_epsg": 3035,
            "proj4": "EPSG:3035",
            "crs_label": "EPSG:3035 ETRS89 / LAEA Europe",
            "center_lon": mid_lo,
            "center_lat": mid_la,
            "bbox_lonlat": [round(min_lo, 3), round(min_la, 3), round(max_lo, 3), round(max_la, 3)],
        }

    # 4. Transcontinental Global Span -> Equal Earth; Regional Non-NA/EU/AU -> Centered Local LAEA
    if span_lo > 120.0 or span_la > 80.0:
        return {
            "region_code": "global",
            "crs_epsg": None,
            "proj4": "+proj=eqearth +datum=WGS84 +units=m +no_defs",
            "crs_label": "Equal Earth Global Projection",
            "center_lon": mid_lo,
            "center_lat": mid_la,
            "bbox_lonlat": [round(min_lo, 3), round(min_la, 3), round(max_lo, 3), round(max_la, 3)],
        }

    region_guess = "south_america" if max_lo <= -30.0 else ("africa" if max_lo <= 55.0 else "asia_malesia")
    laea_str = f"+proj=laea +lat_0={mid_la:.3f} +lon_0={mid_lo:.3f} +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
    return {
        "region_code": region_guess,
        "crs_epsg": None,
        "proj4": laea_str,
        "crs_label": f"Local Equal-Area LAEA ({mid_la:.1f}°, {mid_lo:.1f}°)",
        "center_lon": mid_lo,
        "center_lat": mid_la,
        "bbox_lonlat": [round(min_lo, 3), round(min_la, 3), round(max_lo, 3), round(max_la, 3)],
    }


def _infer_primary_morph_source(morph_exec: Mapping[str, Any], run_dir: Optional[Path]) -> str:
    done = set(morph_exec.get("executed_analyses") or morph_exec.get("selected_analyses") or ())
    if "supervised_oof_cda_osr" in done or (run_dir and (run_dir / "data" / "tables" / "morphometric_flags.csv").is_file()):
        if "procrustes_gpa_landmarks" in done and "supervised_oof_cda_osr" not in done:
            return "procrustes_gpa"
        return "supervised_cda"
    if "procrustes_gpa_landmarks" in done or (run_dir and (run_dir / "data" / "tables" / "procrustes_gpa_scores.csv").is_file()):
        return "procrustes_gpa"
    if "mixed_famd_gower_ordination" in done or (run_dir and (run_dir / "data" / "tables" / "famd_gower_coords.csv").is_file()):
        return "mixed_famd_gower"
    if "efa_closed_contour_harmonics" in done or (run_dir and (run_dir / "data" / "tables" / "leaf_efa_harmonics.csv").is_file()):
        return "efa_harmonics"
    if "ect_topological_descriptors" in done:
        return "ect_topology"
    if "diagnostic_character_ranking" in done or (run_dir and (run_dir / "outputs" / "reports" / "diagnostic_character_ranking.csv").is_file()):
        return "discrete_key_only"
    return "none"


def _infer_primary_eco_source(eco_exec: Mapping[str, Any], run_dir: Optional[Path]) -> str:
    done = set(eco_exec.get("executed_analyses") or eco_exec.get("selected_analyses") or ())
    if "spatial_rf_niche_cv" in done or "sdm_maxent_projection" in done or (run_dir and (run_dir / "data" / "tables" / "multimodal_conflict_flags.csv").is_file()):
        return "spatial_rf_edaphic"
    if "soil_habitat_contrast_permanova" in done or "community_nmds_permanova" in done or (run_dir and (run_dir / "outputs" / "reports" / "soil_habitat_contrast.csv").is_file()):
        return "custom_soil_permanova"
    if "iucn_eoo_aoo_range" in done or (run_dir and (run_dir / "outputs" / "reports" / "iucn_range_metrics.csv").is_file()):
        return "iucn_eoo_aoo"
    if "hypervolume_niche_overlap" in done:
        return "hypervolume_niche"
    return "none"


def _infer_molecular_tier(geno_exec: Mapping[str, Any], run_dir: Optional[Path]) -> str:
    done = set(geno_exec.get("executed_analyses") or geno_exec.get("selected_analyses") or ())
    if done & {"bpp_msc_gdi_delimitation", "astral_species_tree", "dsuite_abba_baba", "admixture_ancestry_q12"} or (
        run_dir and (run_dir / "outputs" / "reports" / "coalescent_gdi.csv").is_file()
    ):
        return "multilocus_coalescent_gdi"
    if done & {"popgen_diversity_fst", "ssr_aflp_amova_distances", "dapc_genetic_clusters"} or (
        run_dir and (
            (run_dir / "outputs" / "reports" / "popgen_diversity_fst.csv").is_file()
            or (run_dir / "outputs" / "reports" / "ssr_aflp_distances.csv").is_file()
        )
    ):
        return "popgen_fst_ssr_aflp"
    if done & {"single_locus_asap_abgd_ptp", "barcode_gap_k2p"} or (
        run_dir and (run_dir / "outputs" / "reports" / "single_locus_delimitation.csv").is_file()
    ):
        return "single_locus_barcode_asap_ptp"
    if "organellar_cytonuclear_discordance" in done:
        return "organellar_discordance"
    return "none"


def build_step07_evidence_manifest(
    *,
    target_genus: str = "Packera",
    bauplan_id: str = "auto",
    evolutionary_mode: str = "auto",
    run_dir: Optional[Path] = None,
    morph_summary: Optional[Mapping[str, Any]] = None,
    eco_summary: Optional[Mapping[str, Any]] = None,
    geno_summary: Optional[Mapping[str, Any]] = None,
    harvester_summary: Optional[Mapping[str, Any]] = None,
    lons: Sequence[Any] = (),
    lats: Sequence[Any] = (),
    has_cytology: bool = False,
    has_phenology: Optional[bool] = None,
    scale_calibrated_mm: Optional[bool] = None,
) -> Dict[str, Any]:
    """Build the unified machine-readable Step 07 evidence manifest across all dynamic upstream studios."""
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus)
    eff_evo = prof.default_evolutionary_mode if evolutionary_mode in {"", "auto"} else evolutionary_mode
    if eff_evo not in EVOLUTIONARY_MODES_SPEC:
        eff_evo = "bifurcating_sexual_msc"

    rd = Path(run_dir) if run_dir is not None else None
    m_exec = dict(morph_summary or (_read_json_safe(rd / "outputs" / "reports" / "step04_selected_execution_summary.json") if rd else {}))
    e_exec = dict(eco_summary or (_read_json_safe(rd / "outputs" / "reports" / "step05_selected_execution_summary.json") if rd else {}))
    g_exec = dict(geno_summary or (_read_json_safe(rd / "outputs" / "reports" / "step06_selected_execution_summary.json") if rd else {}))

    primary_morph = _infer_primary_morph_source(m_exec, rd)
    primary_eco = _infer_primary_eco_source(e_exec, rd)
    molecular_tier = _infer_molecular_tier(g_exec, rd)

    if scale_calibrated_mm is not None:
        eff_scale_mm = bool(scale_calibrated_mm)
    elif "scale_calibrated_mm" in m_exec:
        eff_scale_mm = bool(m_exec["scale_calibrated_mm"])
    elif "n_calibrated_mm" in m_exec:
        eff_scale_mm = int(m_exec.get("n_calibrated_mm") or 0) >= 6
    else:
        eff_scale_mm = True

    e_done = set(e_exec.get("executed_analyses") or e_exec.get("selected_analyses") or ())
    eff_pheno = bool(has_phenology) if has_phenology is not None else bool(
        "allochrony_circular_phenology" in e_done
        or (rd and (rd / "outputs" / "reports" / "allochrony_circular.csv").is_file())
    )
    has_key_rank = bool(
        "diagnostic_character_ranking" in set(m_exec.get("executed_analyses") or m_exec.get("selected_analyses") or ())
        or (rd and (rd / "outputs" / "reports" / "diagnostic_character_ranking.csv").is_file())
        or primary_morph in {"supervised_cda", "mixed_famd_gower", "procrustes_gpa", "discrete_key_only"}
    )

    valid_geo_n = sum(
        1
        for lo, la in zip(lons, lats)
        if safe_finite_float(lo) is not None and safe_finite_float(la) is not None
        and not (abs(float(lo)) < 0.01 and abs(float(la)) < 0.01)
    )
    has_geo = valid_geo_n >= 1
    proj_spec = resolve_global_projection_spec(lons, lats)

    active_streams: List[str] = []
    if primary_morph != "none":
        active_streams.append("Morphology")
    if primary_eco != "none":
        active_streams.append("Ecology")
    if eff_pheno:
        active_streams.append("Phenology")
    if molecular_tier != "none":
        active_streams.append("Genomics")
    if has_cytology:
        active_streams.append("Cytology")

    checklist = BAUPLAN_COLLECTION_CHECKLISTS.get(prof.bauplan_id) or BAUPLAN_COLLECTION_CHECKLISTS["herb_rosette_cauline"]
    evo_spec = EVOLUTIONARY_MODES_SPEC[eff_evo]

    return {
        "schema": "plantmatics.step07_evidence_manifest.v2",
        "generated_at": _now_iso(),
        "target_genus": str(target_genus or "Packera").strip(),
        "bauplan_id": prof.bauplan_id,
        "bauplan_display_name": prof.display_name,
        "primary_organ_label": checklist["organ"],
        "bauplan_checklist": checklist,
        "evolutionary_mode": eff_evo,
        "evolutionary_mode_spec": evo_spec,
        "active_streams": active_streams,
        "n_active_streams": len(active_streams),
        "primary_morph_source": primary_morph,
        "primary_eco_source": primary_eco,
        "molecular_tier": molecular_tier,
        "scale_calibrated_mm": eff_scale_mm,
        "single_locus_cap_active": molecular_tier == "single_locus_barcode_asap_ptp",
        "has_diagnostic_key_ranking": has_key_rank,
        "has_phenology": eff_pheno,
        "has_cytology": bool(has_cytology),
        "has_georeferenced_points": has_geo,
        "n_georeferenced_points": valid_geo_n,
        "map_projection": proj_spec,
        "gbif_download_doi": str((harvester_summary or {}).get("gbif_download_doi") or ""),
        "upstream_analyses": {
            "morphometrics": list(m_exec.get("executed_analyses") or m_exec.get("selected_analyses") or ()),
            "ecology": list(e_exec.get("executed_analyses") or e_exec.get("selected_analyses") or ()),
            "genomics": list(g_exec.get("executed_analyses") or g_exec.get("selected_analyses") or ()),
        },
    }


def write_evidence_manifest_atomic(manifest: Mapping[str, Any], out_path: Path) -> Path:
    """Persist `step07_evidence_manifest.json` atomically using PID-suffixed temp file."""
    dst = Path(out_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.parent / f"{dst.name}.{os.getpid()}.tmp"
    tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, dst)
    return dst
