"""Canonical multi-block Morphometric IR (`MorphometricDatasetBundle`) and Scale Calibration Firewall."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Union

import pandas as pd

from plantmatics.core.config.bauplan_registry import VALID_SYMMETRY_MODES, resolve_bauplan_profile
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.morphometrics.intake.adapters_landmarks_outlines import (
    LandmarkSpecimen,
    OutlineSpecimen,
    extract_contour_from_binary_mask,
    parse_landmark_csv,
    parse_nts_landmarks,
    parse_outline_contour_csv,
    parse_tps_landmarks,
)
from plantmatics.morphometrics.intake.adapters_trait_tables import (
    parse_morph_nexus_matrix,
    parse_morph_trait_table,
)
from plantmatics.morphometrics.intake.morph_format_sniffer import (
    DetectedMorphFile,
    scan_morphometric_inputs,
)
from plantmatics.vision.sidecars.step02_micro_organ_pipeline import extract_micro_organ_morphology


@dataclass
class MorphometricDatasetProfile:
    """Capability-rich morphometric profile driving the 22-analysis gate and Morphometrics Studio."""

    files: List[Dict[str, Any]]
    bauplan_id: str
    bauplan_display_name: str
    major_clade: str
    symmetry_mode: str
    primary_organ_zone: str
    organ_zone_schema: List[str]
    isolate_organ_zones: bool
    allow_cut_branch_sheets: bool
    treat_leaflet_as_leaf_whole: bool
    use_closed_efa_primary: bool
    use_ect_primary: bool
    strict_scale_firewall: bool
    active_mfa_blocks: List[str]
    available_mfa_blocks: List[str]
    n_specimens: int
    n_taxa: int
    min_specimens_per_taxon: int
    n_calibrated_mm: int
    n_uncalibrated: int
    calibration_pct: float
    n_vision_sheets: int
    n_micro_organ_images: int
    n_outlines: int
    n_landmark_specimens: int
    n_landmarks_per_specimen: int
    landmark_dim: int
    n_continuous_traits: int
    n_discrete_traits: int
    n_institutions: int
    n_type_specimens: int
    detected_organ_zones: List[str]
    zero_vision_mode: bool
    capabilities: List[str]
    warnings: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class MorphometricDatasetBundle:
    """Unified multi-block morphometric container staged for Steps 02 to 04."""

    detected_files: List[DetectedMorphFile]
    profile: MorphometricDatasetProfile
    specimens: List[Dict[str, Any]]
    landmarks: List[LandmarkSpecimen] = field(default_factory=list)
    outlines: List[OutlineSpecimen] = field(default_factory=list)
    continuous_rows: List[Dict[str, Any]] = field(default_factory=list)
    discrete_rows: List[Dict[str, Any]] = field(default_factory=list)
    micro_records: List[Dict[str, Any]] = field(default_factory=list)
    routing_config: Dict[str, Any] = field(default_factory=dict)


def _merge_specimen_meta(
    registry: Dict[str, Dict[str, Any]],
    *,
    catalog_number: str,
    species: str = "",
    institution: str = "",
    organ_zone: str = "",
    type_status: str = "",
    pixels_per_mm: Optional[float] = None,
    is_calibrated_mm: bool = False,
    scale_source: str = "uncalibrated",
) -> None:
    cat = str(catalog_number or "").strip()
    if not cat:
        return
    cur = registry.get(cat)
    if cur is None:
        registry[cat] = {
            "specimen_id": cat,
            "catalogNumber": cat,
            "species_standardized": species,
            "institutionCode": institution,
            "organ_zone": organ_zone,
            "_zone_is_default": not bool(organ_zone),
            "type_status": type_status,
            "pixels_per_mm": pixels_per_mm,
            "is_calibrated_mm": bool(is_calibrated_mm),
            "scale_source": scale_source if is_calibrated_mm else "uncalibrated",
        }
        return
    if species and not cur["species_standardized"]:
        cur["species_standardized"] = species
    if institution and not cur["institutionCode"]:
        cur["institutionCode"] = institution
    if organ_zone and (not cur["organ_zone"] or cur.get("_zone_is_default")):
        cur["organ_zone"] = organ_zone
        cur["_zone_is_default"] = False
    if type_status and not cur["type_status"]:
        cur["type_status"] = type_status
    if is_calibrated_mm:
        cur["is_calibrated_mm"] = True
        if pixels_per_mm is not None and pixels_per_mm > 0:
            cur["pixels_per_mm"] = pixels_per_mm
        if cur["scale_source"] == "uncalibrated" and scale_source:
            cur["scale_source"] = scale_source


def build_morphometric_bundle(
    inputs: Sequence[Union[str, Path]] = (),
    *,
    target_genus: str = "",
    target_family: str = "",
    bauplan_id: str = "auto",
    symmetry_mode: Optional[str] = None,
    primary_organ_zone: Optional[str] = None,
    isolate_organ_zones: bool = True,
    allow_cut_branch_sheets: Optional[bool] = None,
    treat_leaflet_as_leaf_whole: Optional[bool] = None,
    use_closed_efa_primary: Optional[bool] = None,
    use_ect_primary: Optional[bool] = None,
    strict_scale_firewall: bool = True,
    active_mfa_blocks: Optional[Sequence[str]] = None,
    file_block_overrides: Optional[Mapping[str, str]] = None,
    stage_dir: Optional[Path] = None,
) -> MorphometricDatasetBundle:
    """Sniff, parse, calibrate, and merge arbitrary visual and tabular botanical morphometrics."""
    prof_bp = resolve_bauplan_profile(
        bauplan_id=bauplan_id,
        target_genus=target_genus or None,
        target_family=target_family or None,
    )
    vr = prof_bp.vision_routing
    eff_sym = str(symmetry_mode or vr.symmetry_mode).strip().lower()
    if eff_sym not in VALID_SYMMETRY_MODES:
        eff_sym = vr.symmetry_mode
    eff_zone = str(primary_organ_zone or vr.primary_organ_zone or (vr.organ_zone_schema[0] if vr.organ_zone_schema else "basal")).strip()
    eff_cut = vr.allow_cut_branch_sheets if allow_cut_branch_sheets is None else bool(allow_cut_branch_sheets)
    eff_leaflet = vr.treat_leaflet_as_leaf_whole if treat_leaflet_as_leaf_whole is None else bool(treat_leaflet_as_leaf_whole)
    eff_efa_ok = vr.use_closed_efa_primary if use_closed_efa_primary is None else bool(use_closed_efa_primary)
    eff_ect_ok = vr.use_ect_primary if use_ect_primary is None else bool(use_ect_primary)

    detected = scan_morphometric_inputs(inputs)
    blk_ov = {str(k): str(v) for k, v in (file_block_overrides or {}).items()}
    spec_reg: Dict[str, Dict[str, Any]] = {}
    landmarks: List[LandmarkSpecimen] = []
    outlines: List[OutlineSpecimen] = []
    cont_rows: List[Dict[str, Any]] = []
    disc_rows: List[Dict[str, Any]] = []
    micro_recs: List[Dict[str, Any]] = []
    cont_cols: Set[str] = set()
    disc_cols: Set[str] = set()
    warnings: List[str] = []
    n_sheets = 0
    n_micro_imgs = 0

    for df_rec in detected:
        p = Path(df_rec.path)
        try:
            if df_rec.family == "image":
                n_sheets += 1
                _merge_specimen_meta(spec_reg, catalog_number=p.stem)
            elif df_rec.family == "micro_organ":
                n_micro_imgs += 1
                m_res = extract_micro_organ_morphology(
                    p, catalog_number=p.stem, micro_image_id=p.stem,
                    organ_class=prof_bp.micro_organ_targets[0] if prof_bp.micro_organ_targets else "micro_organ",
                    bauplan_id=prof_bp.bauplan_id,
                )
                micro_recs.append(m_res)
                _merge_specimen_meta(
                    spec_reg, catalog_number=p.stem, organ_zone="micro_organ",
                    is_calibrated_mm=bool(m_res.get("is_calibrated_mm")),
                    scale_source=str(m_res.get("scale_source") or "uncalibrated"),
                )
            elif df_rec.family == "mask":
                ol = extract_contour_from_binary_mask(p)
                if ol is not None:
                    outlines.append(ol)
                    _merge_specimen_meta(spec_reg, catalog_number=ol.catalogNumber, species=ol.species_standardized, organ_zone=ol.organ_zone)
            elif df_rec.family == "outline":
                ol = parse_outline_contour_csv(p)
                if ol is not None:
                    outlines.append(ol)
                    _merge_specimen_meta(spec_reg, catalog_number=ol.catalogNumber, species=ol.species_standardized, organ_zone=ol.organ_zone)
            elif df_rec.family == "landmarks":
                parsed_lm = (
                    parse_tps_landmarks(p) if df_rec.format_id == "landmarks_tps"
                    else (parse_nts_landmarks(p) if df_rec.format_id == "landmarks_nts" else parse_landmark_csv(p))
                )
                landmarks.extend(parsed_lm)
                for lm in parsed_lm:
                    _merge_specimen_meta(
                        spec_reg, catalog_number=lm.catalogNumber, species=lm.species_standardized,
                        institution=lm.institutionCode, organ_zone=lm.organ_zone,
                        type_status=lm.type_status, pixels_per_mm=lm.scale_units_per_px,
                        is_calibrated_mm=lm.is_calibrated_mm,
                        scale_source="tps_scale" if lm.is_calibrated_mm else "uncalibrated",
                    )
            elif df_rec.format_id == "morph_nexus_matrix":
                pt = parse_morph_nexus_matrix(p)
                cont_rows.extend(pt.continuous_rows)
                disc_rows.extend(pt.discrete_rows)
                cont_cols.update(pt.continuous_cols)
                disc_cols.update(pt.discrete_cols)
                for s in pt.specimens:
                    _merge_specimen_meta(
                        spec_reg, catalog_number=s["catalogNumber"], species=s["species_standardized"],
                        is_calibrated_mm=bool(s["is_calibrated_mm"]), scale_source=s["scale_source"],
                    )
            else:
                pt = parse_morph_trait_table(p)
                cont_rows.extend(pt.continuous_rows)
                disc_rows.extend(pt.discrete_rows)
                cont_cols.update(pt.continuous_cols)
                disc_cols.update(pt.discrete_cols)
                for s in pt.specimens:
                    _merge_specimen_meta(
                        spec_reg, catalog_number=s["catalogNumber"], species=s["species_standardized"],
                        institution=s["institutionCode"], organ_zone=s["organ_zone"] or eff_zone,
                        type_status=s["type_status"], pixels_per_mm=s["pixels_per_mm"],
                        is_calibrated_mm=bool(s["is_calibrated_mm"]), scale_source=s["scale_source"],
                    )
        except Exception as exc:
            warnings.append(f"Could not parse {df_rec.filename} ({df_rec.format_id}): {exc}")

    # Harmonize species and calibration metadata across outlines and landmarks from merged registry
    for lm in landmarks:
        m = spec_reg.get(lm.catalogNumber)
        if m:
            if not lm.species_standardized and m["species_standardized"]:
                lm.species_standardized = m["species_standardized"]
            if m["is_calibrated_mm"] and not lm.is_calibrated_mm:
                lm.is_calibrated_mm = True
    for ol in outlines:
        m = spec_reg.get(ol.catalogNumber)
        if m:
            if not ol.species_standardized and m["species_standardized"]:
                ol.species_standardized = m["species_standardized"]
            if m["is_calibrated_mm"]:
                ol.is_calibrated_mm = True
                ol.pixels_per_mm = m["pixels_per_mm"]

    specimens = []
    for k in sorted(spec_reg):
        s_clean = {sk: sv for sk, sv in spec_reg[k].items() if sk != "_zone_is_default"}
        if not s_clean.get("organ_zone"):
            s_clean["organ_zone"] = eff_zone
        specimens.append(s_clean)
    taxa_counts: Dict[str, int] = {}
    insts: Set[str] = set()
    zones_seen: Set[str] = set()
    n_cal = 0
    n_types = 0
    for s in specimens:
        tx = str(s.get("species_standardized") or "").strip()
        if tx:
            taxa_counts[tx] = taxa_counts.get(tx, 0) + 1
        ic = str(s.get("institutionCode") or "").strip()
        if ic:
            insts.add(ic)
        oz = str(s.get("organ_zone") or "").strip()
        if oz:
            zones_seen.add(oz)
        if s.get("is_calibrated_mm"):
            n_cal += 1
        ts = str(s.get("type_status") or "").strip().upper()
        if ts and ts not in ("NONE", "NOT A TYPE"):
            n_types += 1

    n_spec = len(specimens)
    n_uncal = max(0, n_spec - n_cal)
    cal_pct = round((100.0 * n_cal / n_spec), 1) if n_spec > 0 else 0.0
    n_taxa = len(taxa_counts)
    min_per_tx = min(taxa_counts.values()) if taxa_counts else 0
    n_lm_pts = len(landmarks[0].coords) if landmarks else 0
    lm_dim = int(landmarks[0].dim) if landmarks else 2

    avail_blocks: List[str] = []
    if outlines and eff_efa_ok:
        avail_blocks.append("Outline")
    if (outlines or n_sheets > 0) and eff_ect_ok:
        avail_blocks.append("ECT")
    if landmarks:
        avail_blocks.append("Landmarks")
    if n_cal >= 3:
        avail_blocks.append("Size")
    if n_micro_imgs > 0:
        avail_blocks.append("Micro_Organ")
    if cont_cols:
        avail_blocks.append("Bench_Anatomy")
    if disc_cols:
        avail_blocks.append("Discrete_Traits")

    eff_blocks = (
        [b for b in active_mfa_blocks if b in avail_blocks]
        if active_mfa_blocks is not None
        else list(avail_blocks)
    )
    if not eff_blocks and avail_blocks:
        eff_blocks = list(avail_blocks)

    caps: Set[str] = set()
    if n_sheets > 0:
        caps.add("vision_sheets")
    if n_micro_imgs > 0:
        caps.add("micro_organ_images")
    if outlines:
        caps.add("outlines")
        if eff_efa_ok:
            caps.add("efa_eligible")
    if (outlines or n_sheets > 0) and eff_ect_ok:
        caps.add("ect_eligible")
    if len(landmarks) >= 3 and n_lm_pts >= 3:
        caps.add("landmarks_2d_3d")
    if cont_cols:
        caps.add("continuous_traits")
    if disc_cols:
        caps.add("discrete_traits")
    if cont_cols and disc_cols:
        caps.add("mixed_traits")
    if (n_cal >= 6) or (not strict_scale_firewall and n_spec >= 6):
        caps.add("calibrated_mm_scale")
    if len(eff_blocks) >= 2:
        caps.add("multi_block_mfa")
    if len(insts) >= 2:
        caps.add("multi_institution")
    if len(zones_seen) >= 2:
        caps.add("multi_zone_heteroblasty")
    if n_types >= 1:
        caps.add("type_specimens")
    if any(c in caps for c in ("outlines", "landmarks_2d_3d", "continuous_traits", "discrete_traits", "micro_organ_images")):
        caps.add("any_morph_matrix")
    zero_vis = bool(n_sheets == 0 and "any_morph_matrix" in caps)
    if zero_vis:
        caps.add("zero_vision_ready")

    if strict_scale_firewall and n_spec > 0 and n_cal < 6 and ("continuous_traits" in caps or "outlines" in caps or "landmarks_2d_3d" in caps):
        warnings.append(
            f"Scale Calibration Firewall: only {n_cal}/{n_spec} specimen(s) have verified mm calibration; physical size and size-shape allometry are locked while scale-free shape remains unlocked."
        )
    if outlines and not eff_efa_ok:
        warnings.append(
            f"Active Bauplan '{prof_bp.display_name}' marks closed-outline EFA secondary; ECT, Landmarks, and Bench/Discrete blocks are prioritized."
        )

    files_out = []
    for d in detected:
        dd = d.to_dict()
        if d.path in blk_ov:
            dd["mfa_block"] = blk_ov[d.path]
        files_out.append(dd)

    routing_cfg = {
        "bauplan_id": prof_bp.bauplan_id,
        "symmetry_mode": eff_sym,
        "primary_organ_zone": eff_zone,
        "organ_zone_schema": list(vr.organ_zone_schema),
        "isolate_organ_zones": bool(isolate_organ_zones),
        "allow_cut_branch_sheets": eff_cut,
        "treat_leaflet_as_leaf_whole": eff_leaflet,
        "use_closed_efa_primary": eff_efa_ok,
        "use_ect_primary": eff_ect_ok,
        "strict_scale_firewall": bool(strict_scale_firewall),
        "active_mfa_blocks": eff_blocks,
        "repro_phenophase_modality": prof_bp.repro_phenophase_modality,
    }
    profile = MorphometricDatasetProfile(
        files=files_out,
        bauplan_id=prof_bp.bauplan_id,
        bauplan_display_name=prof_bp.display_name,
        major_clade=prof_bp.major_clade,
        symmetry_mode=eff_sym,
        primary_organ_zone=eff_zone,
        organ_zone_schema=list(vr.organ_zone_schema),
        isolate_organ_zones=bool(isolate_organ_zones),
        allow_cut_branch_sheets=eff_cut,
        treat_leaflet_as_leaf_whole=eff_leaflet,
        use_closed_efa_primary=eff_efa_ok,
        use_ect_primary=eff_ect_ok,
        strict_scale_firewall=bool(strict_scale_firewall),
        active_mfa_blocks=eff_blocks,
        available_mfa_blocks=avail_blocks,
        n_specimens=n_spec,
        n_taxa=n_taxa,
        min_specimens_per_taxon=min_per_tx,
        n_calibrated_mm=n_cal,
        n_uncalibrated=n_uncal,
        calibration_pct=cal_pct,
        n_vision_sheets=n_sheets,
        n_micro_organ_images=n_micro_imgs,
        n_outlines=len(outlines),
        n_landmark_specimens=len(landmarks),
        n_landmarks_per_specimen=n_lm_pts,
        landmark_dim=lm_dim,
        n_continuous_traits=len(cont_cols),
        n_discrete_traits=len(disc_cols),
        n_institutions=len(insts),
        n_type_specimens=n_types,
        detected_organ_zones=sorted(zones_seen),
        zero_vision_mode=zero_vis,
        capabilities=sorted(caps),
        warnings=warnings,
    )
    bundle = MorphometricDatasetBundle(
        detected_files=detected, profile=profile, specimens=specimens,
        landmarks=landmarks, outlines=outlines, continuous_rows=cont_rows,
        discrete_rows=disc_rows, micro_records=micro_recs, routing_config=routing_cfg,
    )
    if stage_dir is not None:
        stage_morphometric_bundle(bundle, stage_dir)
    return bundle


def stage_morphometric_bundle(bundle: MorphometricDatasetBundle, stage_dir: Path) -> Dict[str, str]:
    """Write canonical Step 03/04 staged files for selective R morphometric execution."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    out: Dict[str, str] = {}
    prof_p = stage_dir / "morph_dataset_profile.json"
    atomic_write_text(prof_p, json.dumps(bundle.profile.to_dict(), indent=2) + "\n")
    out["profile"] = str(prof_p)

    rc_p = stage_dir / "morph_routing_config.json"
    atomic_write_text(rc_p, json.dumps(bundle.routing_config, indent=2) + "\n")
    out["routing_config"] = str(rc_p)

    if bundle.specimens:
        sp = stage_dir / "staged_specimens.csv"
        pd.DataFrame(bundle.specimens).to_csv(sp, index=False)
        out["specimens"] = str(sp)
    if bundle.continuous_rows:
        cp = stage_dir / "staged_continuous_traits.csv"
        pd.DataFrame(bundle.continuous_rows).to_csv(cp, index=False)
        out["continuous_traits"] = str(cp)
    if bundle.discrete_rows:
        dp = stage_dir / "staged_discrete_traits.csv"
        pd.DataFrame(bundle.discrete_rows).to_csv(dp, index=False)
        out["discrete_traits"] = str(dp)
    if bundle.landmarks:
        lp = stage_dir / "staged_landmarks.json"
        atomic_write_text(lp, json.dumps([lm.to_dict() for lm in bundle.landmarks], indent=2) + "\n")
        out["landmarks"] = str(lp)
    if bundle.outlines:
        op = stage_dir / "staged_outlines.json"
        atomic_write_text(op, json.dumps([ol.to_dict() for ol in bundle.outlines], indent=2) + "\n")
        out["outlines"] = str(op)
    return out


def inspect_morphometric_inputs(
    inputs: Sequence[Union[str, Path]] = (),
    **kwargs: Any,
) -> Dict[str, Any]:
    """Fast inspection entrypoint returning profile + specimen audit preview for Morphometrics Studio."""
    bundle = build_morphometric_bundle(inputs, **kwargs)
    return {
        "profile": bundle.profile.to_dict(),
        "specimens": bundle.specimens[:250],
        "routing_config": bundle.routing_config,
    }
