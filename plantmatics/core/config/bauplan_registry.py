"""Declarative vascular-plant BauplanProfile loader, validator, and clade resolver."""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Tuple

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[3]
BAUPLANS_DIR = PROJECT_ROOT / "config" / "bauplans"

CANONICAL_BAUPLAN_IDS: Tuple[str, ...] = (
    "herb_rosette_cauline",
    "herb_cauline_only",
    "woody_simple_branch",
    "compound_leaf_eudicot",
    "graminoid_cyperoid_culm",
    "petaloid_geophyte_monocot",
    "lycophyte_monilophyte_frond",
    "gymnosperm_shoot_cone",
    "succulent_stem_cladode",
    "vine_liana_twiner",
    "aquatic_macrophyte",
    "epiphyte_parasite_reduced",
)

VALID_SYMMETRY_MODES: Tuple[str, ...] = (
    "bilateral_symmetrized",
    "preserve_asymmetry",
    "radial_rotational",
)

VALID_REPRO_MODALITIES: Tuple[str, ...] = (
    "capitulum_asteraceae",
    "angiosperm_flower_fruit",
    "graminoid_spikelet",
    "fern_sori_sporangia",
    "gymnosperm_cone",
)

VALID_EVOLUTIONARY_MODES: Tuple[str, ...] = (
    "auto",
    "bifurcating_sexual_msc",
    "allopolyploid_subgenome_reticulation",
    "apomictic_clonal_microspecies",
    "homoploid_syngameon",
)


@dataclass(frozen=True)
class RhizosphereDepthProfile:
    """Growth-form-driven SoilGrids horizon integration specification."""

    regime: str
    depth_min_cm: int
    depth_max_cm: int
    soilgrids_horizons: Tuple[str, ...]
    trapezoidal_weights: Dict[str, float] = field(default_factory=dict)

    def integrate(self, horizon_values: Mapping[str, Optional[float]]) -> Optional[float]:
        """Integrate available soil horizons with trapezoidal depth weights."""
        num = 0.0
        den = 0.0
        for h_key in self.soilgrids_horizons:
            raw = horizon_values.get(h_key)
            if raw is None:
                continue
            try:
                val = float(raw)
            except (TypeError, ValueError):
                continue
            if val != val:
                continue
            w = float(self.trapezoidal_weights.get(h_key, 1.0))
            if w > 0.0:
                num += w * val
                den += w
        return (num / den) if den > 0.0 else None


@dataclass(frozen=True)
class VisionRoutingSpec:
    """Organismal vision and geometric gate routing rules for one bauplan."""

    allow_cut_branch_sheets: bool = False
    require_basal_rosette: bool = True
    treat_leaflet_as_leaf_whole: bool = False
    use_closed_efa_primary: bool = True
    use_ect_primary: bool = True
    symmetry_mode: str = "bilateral_symmetrized"
    primary_organ_zone: str = "basal"
    organ_zone_schema: Tuple[str, ...] = ("basal", "transitional", "cauline")
    min_blade_solidity: float = 0.18
    enable_root_stolon_sidecar: bool = True
    enable_stem_field_sidecar: bool = True


@dataclass(frozen=True)
class BauplanProfile:
    """Strongly typed vascular-plant bauplan profile loaded from `config/bauplans/*.yaml`."""

    bauplan_id: str
    display_name: str
    major_clade: str
    exemplar_genera: Tuple[str, ...]
    exemplar_families: Tuple[str, ...]
    vision_routing: VisionRoutingSpec
    repro_phenophase_modality: str
    micro_organ_targets: Tuple[str, ...]
    rhizosphere_depth_profile: RhizosphereDepthProfile
    default_bait_kits: Tuple[str, ...]
    default_evolutionary_mode: str
    default_mfa_blocks: Tuple[str, ...]

    def to_dict(self) -> Dict[str, Any]:
        """Serialize profile into JSON-friendly dictionary for SQLite, R, or API bridges."""
        return {
            "bauplan_id": self.bauplan_id,
            "display_name": self.display_name,
            "major_clade": self.major_clade,
            "exemplar_genera": list(self.exemplar_genera),
            "exemplar_families": list(self.exemplar_families),
            "vision_routing": {
                "allow_cut_branch_sheets": self.vision_routing.allow_cut_branch_sheets,
                "require_basal_rosette": self.vision_routing.require_basal_rosette,
                "treat_leaflet_as_leaf_whole": self.vision_routing.treat_leaflet_as_leaf_whole,
                "use_closed_efa_primary": self.vision_routing.use_closed_efa_primary,
                "use_ect_primary": self.vision_routing.use_ect_primary,
                "symmetry_mode": self.vision_routing.symmetry_mode,
                "primary_organ_zone": self.vision_routing.primary_organ_zone,
                "organ_zone_schema": list(self.vision_routing.organ_zone_schema),
                "min_blade_solidity": self.vision_routing.min_blade_solidity,
                "enable_root_stolon_sidecar": self.vision_routing.enable_root_stolon_sidecar,
                "enable_stem_field_sidecar": self.vision_routing.enable_stem_field_sidecar,
            },
            "repro_phenophase_modality": self.repro_phenophase_modality,
            "micro_organ_targets": list(self.micro_organ_targets),
            "rhizosphere_depth_profile": {
                "regime": self.rhizosphere_depth_profile.regime,
                "depth_min_cm": self.rhizosphere_depth_profile.depth_min_cm,
                "depth_max_cm": self.rhizosphere_depth_profile.depth_max_cm,
                "soilgrids_horizons": list(self.rhizosphere_depth_profile.soilgrids_horizons),
                "trapezoidal_weights": dict(self.rhizosphere_depth_profile.trapezoidal_weights),
            },
            "default_bait_kits": list(self.default_bait_kits),
            "default_evolutionary_mode": self.default_evolutionary_mode,
            "default_mfa_blocks": list(self.default_mfa_blocks),
        }


def _parse_bauplan_dict(raw: Mapping[str, Any], source_label: str) -> BauplanProfile:
    bid = str(raw.get("bauplan_id") or "").strip()
    if not bid:
        raise ValueError(f"Missing bauplan_id in {source_label}")
    repro = str(raw.get("repro_phenophase_modality") or "angiosperm_flower_fruit").strip()
    if repro not in VALID_REPRO_MODALITIES:
        raise ValueError(f"Invalid repro_phenophase_modality '{repro}' in {source_label}")
    evo = str(raw.get("default_evolutionary_mode") or "bifurcating_sexual_msc").strip()
    if evo not in VALID_EVOLUTIONARY_MODES:
        raise ValueError(f"Invalid default_evolutionary_mode '{evo}' in {source_label}")
    vr = raw.get("vision_routing") or {}
    zones = tuple(str(z).strip() for z in (vr.get("organ_zone_schema") or ()) if str(z).strip())
    sym_m = str(vr.get("symmetry_mode") or "bilateral_symmetrized").strip().lower()
    if sym_m not in VALID_SYMMETRY_MODES:
        sym_m = "bilateral_symmetrized"
    prim_z = str(vr.get("primary_organ_zone") or (zones[0] if zones else "basal")).strip()
    vision_spec = VisionRoutingSpec(
        allow_cut_branch_sheets=bool(vr.get("allow_cut_branch_sheets", False)),
        require_basal_rosette=bool(vr.get("require_basal_rosette", False)),
        treat_leaflet_as_leaf_whole=bool(vr.get("treat_leaflet_as_leaf_whole", False)),
        use_closed_efa_primary=bool(vr.get("use_closed_efa_primary", True)),
        use_ect_primary=bool(vr.get("use_ect_primary", True)),
        symmetry_mode=sym_m,
        primary_organ_zone=prim_z,
        organ_zone_schema=zones,
        min_blade_solidity=float(vr.get("min_blade_solidity", 0.18)),
        enable_root_stolon_sidecar=bool(vr.get("enable_root_stolon_sidecar", True)),
        enable_stem_field_sidecar=bool(vr.get("enable_stem_field_sidecar", True)),
    )
    rd = raw.get("rhizosphere_depth_profile") or {}
    horizons = tuple(str(h).strip() for h in (rd.get("soilgrids_horizons") or ("0-5cm", "5-15cm")) if str(h).strip())
    weights = {str(k): float(v) for k, v in (rd.get("trapezoidal_weights") or {"0-5cm": 5.0, "5-15cm": 10.0}).items()}
    rhizo = RhizosphereDepthProfile(
        regime=str(rd.get("regime") or "shallow_fibrous_0_15cm").strip(),
        depth_min_cm=int(rd.get("depth_min_cm", 0)),
        depth_max_cm=int(rd.get("depth_max_cm", 15)),
        soilgrids_horizons=horizons,
        trapezoidal_weights=weights,
    )
    return BauplanProfile(
        bauplan_id=bid,
        display_name=str(raw.get("display_name") or bid).strip(),
        major_clade=str(raw.get("major_clade") or "tracheophyta").strip(),
        exemplar_genera=tuple(str(g).strip() for g in (raw.get("exemplar_genera") or ()) if str(g).strip()),
        exemplar_families=tuple(str(f).strip() for f in (raw.get("exemplar_families") or ()) if str(f).strip()),
        vision_routing=vision_spec,
        repro_phenophase_modality=repro,
        micro_organ_targets=tuple(str(m).strip() for m in (raw.get("micro_organ_targets") or ()) if str(m).strip()),
        rhizosphere_depth_profile=rhizo,
        default_bait_kits=tuple(str(k).strip() for k in (raw.get("default_bait_kits") or ("Angiosperms353",)) if str(k).strip()),
        default_evolutionary_mode=evo,
        default_mfa_blocks=tuple(str(b).strip() for b in (raw.get("default_mfa_blocks") or ("Outline", "ECT", "Size")) if str(b).strip()),
    )


@lru_cache(maxsize=4)
def load_bauplan_registry(bauplans_dir: Optional[str] = None) -> Dict[str, BauplanProfile]:
    """Load and validate all YAML BauplanProfiles from `config/bauplans/`."""
    bdir = Path(bauplans_dir) if bauplans_dir else BAUPLANS_DIR
    if not bdir.is_dir():
        raise FileNotFoundError(f"Bauplans directory not found: {bdir}")
    out: Dict[str, BauplanProfile] = {}
    for yml in sorted(bdir.glob("*.yaml")):
        raw = yaml.safe_load(yml.read_text(encoding="utf-8"))
        if not isinstance(raw, Mapping):
            continue
        prof = _parse_bauplan_dict(raw, str(yml))
        out[prof.bauplan_id] = prof
    return out


def list_bauplan_profiles(bauplans_dir: Optional[str] = None) -> List[BauplanProfile]:
    """Return all registered BauplanProfiles in canonical order."""
    reg = load_bauplan_registry(bauplans_dir)
    ordered = [reg[bid] for bid in CANONICAL_BAUPLAN_IDS if bid in reg]
    extras = [reg[k] for k in sorted(reg) if k not in CANONICAL_BAUPLAN_IDS]
    return ordered + extras


def resolve_bauplan_profile(
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
    bauplans_dir: Optional[str] = None,
) -> BauplanProfile:
    """Resolve the active BauplanProfile by explicit ID, genus, or family match."""
    reg = load_bauplan_registry(bauplans_dir)
    bid = str(bauplan_id or "").strip().lower()
    if bid and bid != "auto":
        if bid in reg:
            return reg[bid]
        raise KeyError(f"Unknown bauplan_id '{bauplan_id}'; valid IDs: {sorted(reg)}")
    g_low = str(target_genus or "").strip().lower()
    f_low = str(target_family or "").strip().lower()
    if g_low:
        for prof in list_bauplan_profiles(bauplans_dir):
            if any(g.lower() == g_low for g in prof.exemplar_genera):
                return prof
    if f_low:
        for prof in list_bauplan_profiles(bauplans_dir):
            if any(f.lower() == f_low for f in prof.exemplar_families):
                return prof
    return reg.get("herb_rosette_cauline", next(iter(reg.values())))


def infer_rhizosphere_depth_profile(
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
) -> RhizosphereDepthProfile:
    """Convenience helper returning the active bauplan's SoilGrids depth curve."""
    return resolve_bauplan_profile(
        bauplan_id=bauplan_id,
        target_genus=target_genus,
        target_family=target_family,
    ).rhizosphere_depth_profile


def iter_exemplar_genera(bauplans_dir: Optional[str] = None) -> Iterable[Tuple[str, str]]:
    """Yield `(genus, bauplan_id)` pairs across the entire registry."""
    for prof in list_bauplan_profiles(bauplans_dir):
        for gen in prof.exemplar_genera:
            yield gen, prof.bauplan_id
