"""Canonical 5-layer Ecological IR (`EcologicalDatasetBundle`) and global/scenario layer planner (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple, Union

import pandas as pd

from plantmatics.core.config.bauplan_registry import infer_rhizosphere_depth_profile, resolve_bauplan_profile
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.ecology.intake.adapters_field_tables import (
    parse_community_plot_matrix,
    parse_lab_soil_chemistry,
    parse_microclimate_logger,
    parse_phenology_pollinator_table,
)
from plantmatics.ecology.intake.adapters_spatial import (
    OccurrenceRecord,
    audit_occurrence_coordinates,
    compute_bbox_overlap_pct,
    inspect_raster_spatial_bounds,
    parse_doy_from_date,
    parse_occurrence_file,
)
from plantmatics.ecology.intake.eco_format_sniffer import DetectedEcologicalFile, scan_ecological_inputs
from plantmatics.ecology.layers.env_global_cog_stac import (
    compute_cohort_accessible_m_bbox,
    recommend_regional_data_packs,
)

GLOBAL_ECO_LAYER_DOMAINS: Tuple[Dict[str, Any], ...] = (
    {"domain_id": "climate", "title": "CHELSA v2.1 Macroclimate (1 km)", "default_enabled": True, "var_type": "continuous"},
    {"domain_id": "soil", "title": "SoilGrids 2.0 Rhizosphere (0-200 cm)", "default_enabled": True, "var_type": "continuous"},
    {"domain_id": "terrain", "title": "FABDEM 30m Topography & Hydro", "default_enabled": True, "var_type": "continuous"},
    {"domain_id": "lithology", "title": "GLiM / Macrostrat Bedrock Lithology", "default_enabled": True, "var_type": "categorical"},
    {"domain_id": "wetland", "title": "Hydro-Edaphic & Wetland Indices", "default_enabled": False, "var_type": "categorical"},
)

CLIMATE_SCENARIO_PRESETS: Tuple[Dict[str, Any], ...] = (
    {
        "scenario_id": "chelsa_cmip6_ssp245_2070",
        "title": "Future 2070 Moderate Warming (CHELSA CMIP6 SSP2-4.5)",
        "domain": "future_climate",
        "epoch": "2041-2070",
        "ssp": "SSP2-4.5",
    },
    {
        "scenario_id": "chelsa_cmip6_ssp585_2070",
        "title": "Future 2070 High Emissions (CHELSA CMIP6 SSP5-8.5)",
        "domain": "future_climate",
        "epoch": "2041-2070",
        "ssp": "SSP5-8.5",
    },
    {
        "scenario_id": "chelsa_lgm_21k",
        "title": "Last Glacial Maximum Paleo Refugia (CHELSA TraCE-21k)",
        "domain": "paleo_climate",
        "epoch": "21 ka BP",
        "ssp": "LGM",
    },
)


@dataclass
class EcologicalDatasetProfile:
    """Capability-rich profile driving the 20-analysis ecological compatibility gate and Ecology Studio."""

    files: List[Dict[str, Any]]
    n_occurrences_total: int
    n_clean_georef: int
    n_quarantined: int
    n_ungeoreferenced: int
    n_taxa: int
    min_unique_per_taxon: int
    n_with_dates: int
    n_type_specimens: int
    cohort_bbox: Optional[List[float]]
    hemisphere_biome: str
    bauplan_root_depth_regime: str
    root_depth_cm: str
    enabled_global_domains: List[str]
    enabled_scenarios: List[str]
    recommended_regional_packs: List[Dict[str, Any]]
    custom_layers: List[Dict[str, Any]]
    zero_overlap_layers: List[str]
    n_lab_soil_rows: int
    n_microclimate_rows: int
    n_community_plots: int
    n_community_associates: int
    n_pollinator_rows: int
    capabilities: List[str]
    hygiene_settings: Dict[str, Any]
    hygiene_stats: Dict[str, int]
    warnings: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class EcologicalDatasetBundle:
    """Unified 5-layer canonical ecological container."""

    detected_files: List[DetectedEcologicalFile]
    profile: EcologicalDatasetProfile
    occurrences: List[OccurrenceRecord]
    lab_soils: List[Dict[str, Any]] = field(default_factory=list)
    microclimate: List[Dict[str, Any]] = field(default_factory=list)
    community_df: Optional[pd.DataFrame] = None
    phenology_pollinators: List[Dict[str, Any]] = field(default_factory=list)


def _load_db_occurrences(db_path: Optional[Path]) -> List[OccurrenceRecord]:
    if not db_path or not db_path.is_file():
        return []
    out: List[OccurrenceRecord] = []
    try:
        conn = get_db_connection(db_path)
        try:
            cur = conn.execute(
                "SELECT catalogNumber, species_standardized, decimalLatitude, decimalLongitude, "
                "coordinateUncertainty, eventDate, type_status FROM vouchers LIMIT 15000;"
            )
            cols = [d[0] for d in cur.description]
            for idx, tup in enumerate(cur.fetchall(), start=1):
                r = dict(zip(cols, tup))
                cat = str(r.get("catalogNumber") or f"DB_{idx:04d}")
                la = float(r["decimalLatitude"]) if r.get("decimalLatitude") is not None else None
                lo = float(r["decimalLongitude"]) if r.get("decimalLongitude") is not None else None
                unc = float(r["coordinateUncertainty"]) if r.get("coordinateUncertainty") is not None else None
                ev = str(r.get("eventDate") or "")
                out.append(OccurrenceRecord(
                    record_id=cat, catalogNumber=cat, species_standardized=str(r.get("species_standardized") or ""),
                    decimalLatitude=la, decimalLongitude=lo, coordinateUncertaintyInMeters=unc,
                    eventDate=ev, doy=parse_doy_from_date(ev), type_status=str(r.get("type_status") or ""),
                ))
        finally:
            conn.close()
    except Exception:
        return []
    return out


def build_ecological_bundle(
    inputs: Sequence[Union[str, Path]] = (),
    *,
    target_genus: str = "",
    bauplan_id: str = "auto",
    db_path: Optional[Path] = None,
    enabled_global_domains: Optional[Sequence[str]] = None,
    enabled_scenarios: Sequence[str] = (),
    root_depth_override: str = "auto",
    max_uncertainty_m: float = 5000.0,
    spatial_thin_km: float = 5.0,
    accessible_m_method: str = "buffered_hull",
    accessible_m_buffer_km: float = 150.0,
    max_abs_r: float = 0.70,
    max_vif: float = 5.0,
    auto_quarantine: bool = True,
    point_overrides: Optional[Mapping[str, str]] = None,
    layer_var_type_overrides: Optional[Mapping[str, str]] = None,
    stage_dir: Optional[Path] = None,
) -> EcologicalDatasetBundle:
    """Sniff, parse, audit, and merge spatial rasters/vectors, occurrences, and field/lab tables."""
    detected = scan_ecological_inputs(inputs)
    occurrences: List[OccurrenceRecord] = []
    lab_soils: List[Dict[str, Any]] = []
    microclimate: List[Dict[str, Any]] = []
    community_df: Optional[pd.DataFrame] = None
    community_associates: List[str] = []
    pheno_pol: List[Dict[str, Any]] = []
    raw_layers: List[Dict[str, Any]] = []
    warnings: List[str] = []
    vtype_ov = {str(k): str(v) for k, v in (layer_var_type_overrides or {}).items()}

    for df_rec in detected:
        p = Path(df_rec.path)
        try:
            if df_rec.family == "occurrences":
                occurrences.extend(parse_occurrence_file(p, df_rec.format_id))
            elif df_rec.family in ("raster", "scenario_raster", "vector"):
                sp_info = inspect_raster_spatial_bounds(p, df_rec.format_id) if df_rec.family != "vector" else {"crs": df_rec.crs or "EPSG:4326", "bbox": df_rec.bbox, "resolution_m": None, "n_bands": 1}
                raw_layers.append({
                    "path": df_rec.path,
                    "filename": df_rec.filename,
                    "format_id": df_rec.format_id,
                    "family": df_rec.family,
                    "domain": df_rec.domain,
                    "var_type": vtype_ov.get(df_rec.path) or vtype_ov.get(df_rec.filename) or df_rec.var_type,
                    "crs": sp_info.get("crs") or df_rec.crs or "EPSG:4326",
                    "bbox": list(sp_info["bbox"]) if sp_info.get("bbox") else None,
                    "resolution_m": sp_info.get("resolution_m"),
                    "n_bands": sp_info.get("n_bands", 1),
                    "overlap_pct": None,
                })
            elif df_rec.family == "field_soil":
                lab_soils.extend(parse_lab_soil_chemistry(p))
            elif df_rec.family == "microclimate":
                microclimate.extend(parse_microclimate_logger(p))
            elif df_rec.family == "community":
                _, assoc, cdf = parse_community_plot_matrix(p)
                if not cdf.empty:
                    community_df = cdf
                    community_associates = assoc
            elif df_rec.family == "phenology_pollinator":
                pheno_pol.extend(parse_phenology_pollinator_table(p))
        except Exception as exc:
            warnings.append(f"Could not parse {df_rec.filename} ({df_rec.format_id}): {exc}")

    if not occurrences and db_path is not None:
        occurrences = _load_db_occurrences(db_path)

    audited_occ, h_stats = audit_occurrence_coordinates(
        occurrences,
        max_uncertainty_m=max_uncertainty_m,
        auto_quarantine=auto_quarantine,
        point_overrides=point_overrides,
    )
    clean_occ = [o for o in audited_occ if not o.quarantined and o.decimalLatitude is not None and o.decimalLongitude is not None]
    coords = [(float(o.decimalLatitude), float(o.decimalLongitude)) for o in clean_occ]

    cohort_bbox: Optional[List[float]] = None
    hemi_biome = "north_temperate"
    reg_packs: List[Dict[str, Any]] = []
    if coords:
        bb_info = compute_cohort_accessible_m_bbox(coords, buffer_km=accessible_m_buffer_km)
        cohort_bbox = list(bb_info["bbox"])
        hemi = str(bb_info["hemisphere"])
        hemi_biome = "south_temperate_austral" if hemi == "southern" else ("tropical_bimodal_monsoon" if hemi == "tropical" else "north_temperate")
        reg_packs = recommend_regional_data_packs(cohort_bbox)

    # Verify spatial overlap of every custom raster against cohort bbox!
    zero_overlap: List[str] = []
    for lyr in raw_layers:
        ov_pct = compute_bbox_overlap_pct(cohort_bbox, lyr.get("bbox"))
        lyr["overlap_pct"] = ov_pct
        if ov_pct is not None and ov_pct <= 0.0:
            zero_overlap.append(lyr["filename"])
            warnings.append(f"Spatial mismatch: raster '{lyr['filename']}' has 0% overlap with cohort bounding box.")

    # Resolve Bauplan root-depth profile
    prof_bp = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus or None)
    rhizo = infer_rhizosphere_depth_profile(bauplan_id=prof_bp.bauplan_id)
    depth_cm = root_depth_override if root_depth_override != "auto" else f"0-{int(rhizo.depth_max_cm)}cm"

    eff_domains = list(enabled_global_domains) if enabled_global_domains is not None else [d["domain_id"] for d in GLOBAL_ECO_LAYER_DOMAINS if d["default_enabled"]]
    eff_scenarios = [str(s) for s in enabled_scenarios if str(s).strip()]

    # Taxon sample counts (unique rounded localities per taxon for low-N SDM safety lock)
    by_taxon_locs: Dict[str, Set[Tuple[float, float]]] = {}
    for o in clean_occ:
        tx = o.species_standardized or "Unknown"
        by_taxon_locs.setdefault(tx, set()).add((round(float(o.decimalLatitude), 3), round(float(o.decimalLongitude), 3)))
    n_taxa = len(by_taxon_locs)
    min_uniq = min((len(v) for v in by_taxon_locs.values()), default=0)

    n_dates = h_stats["with_dates"] + sum(1 for r in pheno_pol if r.get("doy") is not None)
    n_types = sum(1 for o in clean_occ if o.type_status and o.type_status.upper() not in ("NONE", "NOT A TYPE"))

    caps: Set[str] = set()
    if len(clean_occ) >= 3:
        caps.add("georef_occurrences")
    if eff_domains:
        caps.add("global_layers")
        caps.add("spatial_rasters")
        caps.add("extracted_predictors")
        caps.add("env_matrix")
        if "lithology" in eff_domains or "wetland" in eff_domains:
            caps.add("categorical_substrate")
    valid_custom_rasters = [r for r in raw_layers if r["family"] == "raster" and r["filename"] not in zero_overlap]
    if valid_custom_rasters:
        caps.add("spatial_rasters")
        caps.add("custom_rasters")
        caps.add("extracted_predictors")
        caps.add("env_matrix")
    if any(r["family"] == "vector" for r in raw_layers):
        caps.add("vector_layers")
        caps.add("categorical_substrate")
    if any(r["family"] == "scenario_raster" and r["filename"] not in zero_overlap for r in raw_layers) or eff_scenarios:
        caps.add("scenario_rasters")
    if lab_soils:
        caps.add("lab_soil_chemistry")
        caps.add("in_situ_env")
        caps.add("env_matrix")
        if any(r.get("substrate_type") for r in lab_soils):
            caps.add("categorical_substrate")
    if microclimate:
        caps.add("microclimate_loggers")
        caps.add("in_situ_env")
        caps.add("env_matrix")
    if community_df is not None and not community_df.empty:
        caps.add("community_matrix")
    if any(r.get("pollinator_guild") for r in pheno_pol):
        caps.add("pollinator_table")
    if n_dates >= 8:
        caps.add("phenology_dates")
    if n_types >= 1:
        caps.add("type_specimens")
    if min_uniq >= 10:
        caps.add("sdm_sample_floor_met")

    profile = EcologicalDatasetProfile(
        files=[d.to_dict() for d in detected],
        n_occurrences_total=len(audited_occ),
        n_clean_georef=len(clean_occ),
        n_quarantined=h_stats["quarantined_centroid"] + h_stats["quarantined_uncertainty"],
        n_ungeoreferenced=h_stats["ungeoreferenced"],
        n_taxa=n_taxa,
        min_unique_per_taxon=min_uniq,
        n_with_dates=n_dates,
        n_type_specimens=n_types,
        cohort_bbox=cohort_bbox,
        hemisphere_biome=hemi_biome,
        bauplan_root_depth_regime=rhizo.regime,
        root_depth_cm=depth_cm,
        enabled_global_domains=eff_domains,
        enabled_scenarios=eff_scenarios,
        recommended_regional_packs=reg_packs,
        custom_layers=raw_layers,
        zero_overlap_layers=zero_overlap,
        n_lab_soil_rows=len(lab_soils),
        n_microclimate_rows=len(microclimate),
        n_community_plots=int(len(community_df)) if community_df is not None else 0,
        n_community_associates=len(community_associates),
        n_pollinator_rows=sum(1 for r in pheno_pol if r.get("pollinator_guild")),
        capabilities=sorted(caps),
        hygiene_settings={
            "max_uncertainty_m": float(max_uncertainty_m),
            "spatial_thin_km": float(spatial_thin_km),
            "accessible_m_method": accessible_m_method,
            "accessible_m_buffer_km": float(accessible_m_buffer_km),
            "max_abs_r": float(max_abs_r),
            "max_vif": float(max_vif),
            "auto_quarantine": bool(auto_quarantine),
            "root_depth_override": root_depth_override,
        },
        hygiene_stats=h_stats,
        warnings=warnings,
    )
    bundle = EcologicalDatasetBundle(
        detected_files=detected, profile=profile, occurrences=audited_occ,
        lab_soils=lab_soils, microclimate=microclimate, community_df=community_df,
        phenology_pollinators=pheno_pol,
    )
    if stage_dir is not None:
        stage_ecological_bundle(bundle, stage_dir)
    return bundle


def stage_ecological_bundle(bundle: EcologicalDatasetBundle, stage_dir: Path) -> Dict[str, str]:
    """Write canonical Step 05 staged files for selective R ecological execution."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    out: Dict[str, str] = {}
    prof_p = stage_dir / "ecological_dataset_profile.json"
    atomic_write_text(prof_p, json.dumps(bundle.profile.to_dict(), indent=2) + "\n")
    out["profile"] = str(prof_p)

    occ_rows = [o.to_dict() for o in bundle.occurrences if not o.quarantined]
    occ_p = stage_dir / "staged_occurrences.csv"
    pd.DataFrame(occ_rows).to_csv(occ_p, index=False)
    out["occurrences"] = str(occ_p)

    if bundle.lab_soils:
        sp = stage_dir / "staged_lab_soils.csv"
        pd.DataFrame(bundle.lab_soils).to_csv(sp, index=False)
        out["lab_soils"] = str(sp)
    if bundle.microclimate:
        mp = stage_dir / "staged_microclimate.csv"
        pd.DataFrame(bundle.microclimate).to_csv(mp, index=False)
        out["microclimate"] = str(mp)
    if bundle.community_df is not None and not bundle.community_df.empty:
        cp = stage_dir / "staged_community_matrix.csv"
        bundle.community_df.to_csv(cp, index=False)
        out["community"] = str(cp)
    if bundle.phenology_pollinators:
        pp = stage_dir / "staged_phenology_pollinators.csv"
        pd.DataFrame(bundle.phenology_pollinators).to_csv(pp, index=False)
        out["phenology_pollinators"] = str(pp)

    lyr_p = stage_dir / "eco_layers_manifest.json"
    atomic_write_text(lyr_p, json.dumps({
        "enabled_global_domains": bundle.profile.enabled_global_domains,
        "enabled_scenarios": bundle.profile.enabled_scenarios,
        "root_depth_cm": bundle.profile.root_depth_cm,
        "custom_layers": bundle.profile.custom_layers,
        "zero_overlap_layers": bundle.profile.zero_overlap_layers,
    }, indent=2) + "\n")
    out["layers_manifest"] = str(lyr_p)
    return out


def inspect_ecological_inputs(
    inputs: Sequence[Union[str, Path]] = (),
    **kwargs: Any,
) -> Dict[str, Any]:
    """Fast inspection entrypoint returning profile + occurrence preview for Ecology Studio."""
    bundle = build_ecological_bundle(inputs, **kwargs)
    return {
        "profile": bundle.profile.to_dict(),
        "occurrences": [o.to_dict() for o in bundle.occurrences[:250]],
    }
