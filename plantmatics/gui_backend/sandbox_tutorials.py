"""Offline real-voucher Sandbox Tutorial cohort definitions and full-loop guided coach marks.

Zero synthetic traits, zero fabricated organ boxes, zero hardcoded scale factors, and zero
tampered type/MisID labels. All quantitative measurements, masks, landmarks, rasters,
genomic ordinations, triage calls, and 300-DPI plates are computed live when the user runs
the isolated Sandbox Mini-Run study (`studies/_sandbox_<tutorial_id>/`).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

from plantmatics.gui_backend.tutorial_curriculum_cohorts import (
    assemble_tutorial_curriculum,
    build_workspace_screen_tours,
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REAL_MANIFEST_PATH = PROJECT_ROOT / "gui" / "public" / "tutorial_assets" / "tutorials_real_manifest.json"
RAW_BUNDLES_ROOT = PROJECT_ROOT / "data" / "tutorial_raw_inputs"


def _load_real_manifest() -> Dict[str, List[Dict[str, Any]]]:
    candidates = [REAL_MANIFEST_PATH]
    env_dir = str(os.environ.get("PLANTMATICS_TUTORIAL_ASSETS_DIR", "")).strip()
    if env_dir:
        candidates.append(Path(env_dir) / "tutorials_real_manifest.json")
    candidates.extend([
        PROJECT_ROOT / "gui_dist" / "tutorial_assets" / "tutorials_real_manifest.json",
        PROJECT_ROOT / "resources" / "tutorial_assets" / "tutorials_real_manifest.json",
        PROJECT_ROOT.parent / "resources" / "tutorial_assets" / "tutorials_real_manifest.json",
    ])
    for cand in candidates:
        if cand.is_file():
            return json.loads(cand.read_text(encoding="utf-8"))
    return {"packera_flatrock": [], "quercus_syngameon": [], "asplenium_polyploid": []}


def _build_raw_vouchers(raw_items: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build strictly raw, uncomputed museum voucher metadata rows (no spoofed metrics)."""
    vouchers: List[Dict[str, Any]] = []
    for raw in raw_items:
        sp = str(raw.get("species") or "").strip()
        sp_raw = str(raw.get("species_raw") or sp).strip()
        ts = str(raw.get("type_status") or "").strip()
        is_type = bool(raw.get("is_type_specimen")) or bool(ts and ts.lower() not in {"none", "not a type", "notatype"})
        sheet_uri = str(raw.get("sheet_image_uri") or "")
        lat = raw.get("decimalLatitude")
        lon = raw.get("decimalLongitude")
        vouchers.append({
            "catalogNumber": str(raw["catalogNumber"]).strip(),
            "plant_individual_id": 0,
            "institutionCode": str(raw.get("institutionCode") or "HERB").strip(),
            "species_standardized": sp,
            "species_raw": sp_raw,
            "recommended_taxon": sp,
            "triage_status": "Pending_Run",
            "determiner_tier": "Tier_0_Type_Anchor" if is_type else str(raw.get("determiner_tier") or "Tier_1_Gold"),
            "is_type_specimen": is_type,
            "type_status": ts if is_type else "",
            "recordedBy": str(raw.get("recordedBy") or "Herbarium Collector").strip(),
            "recordNumber": str(raw.get("recordNumber") or "s.n.").strip(),
            "eventDate": str(raw.get("eventDate") or "s.d.").strip(),
            "identifiedBy": str(raw.get("identifiedBy") or "").strip(),
            "countryCode": str(raw.get("countryCode") or "US").strip(),
            "stateProvince": str(raw.get("stateProvince") or "").strip(),
            "county": str(raw.get("county") or "").strip(),
            "locality": str(raw.get("locality") or "").strip(),
            "decimalLatitude": float(lat) if lat is not None else 0.0,
            "decimalLongitude": float(lon) if lon is not None else 0.0,
            "datasetKey": str(raw.get("datasetKey") or "").strip(),
            "width": int(raw.get("width") or 0),
            "height": int(raw.get("height") or 0),
            "PC1": 0.0,
            "PC2": 0.0,
            "blade_length_cm": 0.0,
            "blade_width_cm": 0.0,
            "lobe_depth_ratio": 0.0,
            "vest_density": 0.0,
            "capitula_count": 0.0,
            "pixels_per_mm": None,
            "is_calibrated_mm": False,
            "sheet_image_uri": sheet_uri,
            "thumb_image_uri": sheet_uri,
            "micro_images": [],
            "organ_regions": [],
            "landmarks": [],
            "pills": [],
            "pill_states": {},
        })
    return vouchers


def _build_all_tutorials() -> Dict[str, Dict[str, Any]]:
    manifest = _load_real_manifest()
    p_vouchers = _build_raw_vouchers(manifest.get("packera_flatrock", []))
    q_vouchers = _build_raw_vouchers(manifest.get("quercus_syngameon", []))
    a_vouchers = _build_raw_vouchers(manifest.get("asplenium_polyploid", []))
    p_curr = assemble_tutorial_curriculum("packera_flatrock")
    q_curr = assemble_tutorial_curriculum("quercus_syngameon")
    a_curr = assemble_tutorial_curriculum("asplenium_polyploid")

    return {
        "packera_flatrock": {
            "tutorial_id": "packera_flatrock",
            "study_id": "_sandbox_packera_flatrock",
            "title": "Granite Flatrock Delimitation (Packera)",
            "subtitle": "Live mini-run on real NCU/NY/WIS/MICH/BAYLU sheets: Holotypes, 40-Acre Rock discordance, WorldClim/SOLUS rasters & NCBI ITS/ETS",
            "target_genus": "Packera",
            "bauplan_id": "herb_rosette_cauline",
            "evolutionary_mode": "bifurcating_sexual_msc",
            "estimated_minutes": 10,
            "cover_image_uri": p_vouchers[0]["sheet_image_uri"] if p_vouchers else "",
            "vouchers": p_vouchers,
            "chapters": p_curr["chapters"],
            "coach_marks": p_curr["coach_marks"],
        },
        "quercus_syngameon": {
            "tutorial_id": "quercus_syngameon",
            "study_id": "_sandbox_quercus_syngameon",
            "title": "Woody Syngameon Complex (Quercus)",
            "subtitle": "Live mini-run on real museum white oaks: woody cut-branch bauplan, digitized Types, SOLUS soil horizons & NCBI ITS/cpDNA",
            "target_genus": "Quercus",
            "bauplan_id": "woody_simple_branch",
            "evolutionary_mode": "homoploid_syngameon",
            "estimated_minutes": 10,
            "cover_image_uri": q_vouchers[0]["sheet_image_uri"] if q_vouchers else "",
            "vouchers": q_vouchers,
            "chapters": q_curr["chapters"],
            "coach_marks": q_curr["coach_marks"],
        },
        "asplenium_polyploid": {
            "tutorial_id": "asplenium_polyploid",
            "study_id": "_sandbox_asplenium_polyploid",
            "title": "Allopolyploid Fern Complex (Asplenium)",
            "subtitle": "Live mini-run on real Appalachian Asplenium sheets: diploid parents, fertile allotetraploid A. x ebenoides, Types & NCBI rbcL/trnL",
            "target_genus": "Asplenium",
            "bauplan_id": "lycophyte_monilophyte_frond",
            "evolutionary_mode": "allopolyploid_subgenome_reticulation",
            "estimated_minutes": 10,
            "cover_image_uri": a_vouchers[0]["sheet_image_uri"] if a_vouchers else "",
            "vouchers": a_vouchers,
            "chapters": a_curr["chapters"],
            "coach_marks": a_curr["coach_marks"],
        },
    }


_TUTORIALS_CACHE: Optional[Dict[str, Dict[str, Any]]] = None
_SCREEN_TOURS_CACHE: Optional[Dict[str, List[Dict[str, Any]]]] = None


def invalidate_tutorials_cache() -> None:
    global _TUTORIALS_CACHE, _SCREEN_TOURS_CACHE
    _TUTORIALS_CACHE = None
    _SCREEN_TOURS_CACHE = None


def get_workspace_screen_tours() -> Dict[str, List[Dict[str, Any]]]:
    """Return on-demand multi-pin component tours indexed by workspace ID for Live Studies."""
    global _SCREEN_TOURS_CACHE
    if _SCREEN_TOURS_CACHE is None:
        _SCREEN_TOURS_CACHE = build_workspace_screen_tours()
    return _SCREEN_TOURS_CACHE


def list_sandbox_tutorials() -> List[Dict[str, Any]]:
    """Return compact metadata cards (with real cover voucher photo) for all 3 offline tutorials."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    return [
        {
            "tutorial_id": t["tutorial_id"],
            "study_id": t["study_id"],
            "title": t["title"],
            "subtitle": t["subtitle"],
            "target_genus": t["target_genus"],
            "bauplan_id": t["bauplan_id"],
            "evolutionary_mode": t["evolutionary_mode"],
            "estimated_minutes": t["estimated_minutes"],
            "cover_image_uri": t["cover_image_uri"],
            "n_vouchers": len(t["vouchers"]),
            "n_steps": len(t["coach_marks"]),
            "n_chapters": len(t.get("chapters") or []),
        }
        for t in _TUTORIALS_CACHE.values()
    ]


def get_sandbox_tutorial(tutorial_id: str) -> Dict[str, Any]:
    """Return raw real-voucher cohort metadata and full-loop coach marks for one tutorial."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    key = str(tutorial_id or "").strip().lower()
    if key not in _TUTORIALS_CACHE:
        raise KeyError(f"Unknown sandbox tutorial '{tutorial_id}'; valid IDs: {sorted(_TUTORIALS_CACHE)}")
    return _TUTORIALS_CACHE[key]
