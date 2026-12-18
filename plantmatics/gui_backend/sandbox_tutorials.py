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

    return {
        "packera_flatrock": {
            "tutorial_id": "packera_flatrock",
            "study_id": "_sandbox_packera_flatrock",
            "title": "Granite Flatrock Delimitation (Packera)",
            "subtitle": "Live mini-run on real NCU/NY/WIS/MICH/BAYLU sheets: Holotypes, 40-Acre Rock discordance, WorldClim/SOLUS rasters & NCBI ITS/ETS",
            "target_genus": "Packera",
            "bauplan_id": "herb_rosette_cauline",
            "evolutionary_mode": "bifurcating_sexual_msc",
            "estimated_minutes": 4,
            "cover_image_uri": p_vouchers[0]["sheet_image_uri"] if p_vouchers else "",
            "vouchers": p_vouchers,
            "coach_marks": [
                {
                    "step": 1,
                    "workspace": "voucher_harvester",
                    "target": "harvester-sync-study-btn",
                    "title": "Inspect Real Multi-Portal Deduplication & QC",
                    "body": "Review the raw GBIF/SERNEC/iDigBio Darwin Core records for these 18 Packera sheets, including cross-herbarium duplicates (Chapman #29 at NCU & BAYLU, Kowal #3197 Holotype/Isotype) and real Holotypes.",
                },
                {
                    "step": 2,
                    "workspace": "ecology_studio",
                    "target": "ecology-sync-study-btn",
                    "title": "Verify Auto-Synced GeoTIFF Rasters & NCBI Molecular Inputs",
                    "body": "Inspect the clipped WorldClim v2.1 and SOLUS soil GeoTIFF layers auto-bound to this sandbox study (plus NCBI ITS/ETS alignments and CCDB chromosome counts in Genomics Studio).",
                },
                {
                    "step": 3,
                    "workspace": "composer",
                    "target": "launch-pipeline-btn",
                    "requires_run_complete": True,
                    "title": "Execute Real Live Mini-Run (Steps 02 to 07)",
                    "body": "Click Run Full Analysis to execute LeafMachine3 ONNX segmentation, ruler calibration, dynamic organ cropping, Warm-R EFA/CDA, Spatial RF SDM, genomics, and 300-DPI synthesis live on your machine.",
                },
                {
                    "step": 4,
                    "workspace": "specimen_bench_3col",
                    "target": "voucher-filmstrip",
                    "title": "Inspect Real ONNX Polygons, Ruler Scale & 5-Stream Pills",
                    "body": "Explore real polygon organ masks, pose landmarks, dynamically cropped reproductive organs, and empirical 5-stream triage calls (including NCU00377925 labeled Packera tomentosa on 40-Acre Rock).",
                },
                {
                    "step": 5,
                    "workspace": "triage_maps",
                    "target": "brushing-plot",
                    "title": "Explore Empirical Morphospace, terra SDM & 300-DPI Plates",
                    "body": "Brush across empirical PCA covariance ellipses and Equal-Area map points, overlay the computed terra SDM suitability raster, and inspect the R-rendered 300-DPI publication plates.",
                },
                {
                    "step": 6,
                    "workspace": "sidecar_studio",
                    "target": "sidecar-audit-real-btn",
                    "title": "Audit Real Organ Crops With the 4-Gate Firewall",
                    "body": "Evaluate real Step 02 organ crops and archival hard negatives on actual image pixels, then run the Label-Permutation Negative Control to verify 4-Gate Firewall rejection.",
                },
                {
                    "step": 7,
                    "workspace": "publication_studio",
                    "target": "export-monograph-btn",
                    "title": "Compile Empirical Keys, Type Citations & RO-Crate",
                    "body": "Generate dichotomous keys from measured leaf/organ traits, inspect genuine Holotype/Isotype citations and IUCN redaction, and package a .plantmatics Reviewer Reader archive.",
                },
            ],
        },
        "quercus_syngameon": {
            "tutorial_id": "quercus_syngameon",
            "study_id": "_sandbox_quercus_syngameon",
            "title": "Woody Syngameon Complex (Quercus)",
            "subtitle": "Live mini-run on real museum white oaks: woody cut-branch bauplan, digitized Types, SOLUS soil horizons & NCBI ITS/cpDNA",
            "target_genus": "Quercus",
            "bauplan_id": "woody_simple_branch",
            "evolutionary_mode": "homoploid_syngameon",
            "estimated_minutes": 4,
            "cover_image_uri": q_vouchers[0]["sheet_image_uri"] if q_vouchers else "",
            "vouchers": q_vouchers,
            "coach_marks": [
                {
                    "step": 1,
                    "workspace": "voucher_harvester",
                    "target": "harvester-sync-study-btn",
                    "title": "Inspect Real Oak Multi-Portal Vouchers & Types",
                    "body": "Audit genuine GBIF/SERNEC/iDigBio white-oak records across Q. alba, Q. stellata, and Q. margaretta, including digitized Type specimens and duplicate collections (TEX00218507/TEX00218509).",
                },
                {
                    "step": 2,
                    "workspace": "ecology_studio",
                    "target": "ecology-sync-study-btn",
                    "title": "Inspect Woody Soil Horizon Rasters & NCBI Sequences",
                    "body": "Review the real clipped WorldClim and SOLUS soil GeoTIFFs alongside NCBI GenBank ITS/cpDNA alignments and diploid 2n=24 CCDB records auto-bound to this study.",
                },
                {
                    "step": 3,
                    "workspace": "composer",
                    "target": "launch-pipeline-btn",
                    "requires_run_complete": True,
                    "title": "Execute Live Woody Syngameon Mini-Run",
                    "body": "Run Steps 02 to 07 live with woody_simple_branch and homoploid_syngameon active to segment real oak leaves, calibrate scales, and fit real morpho-edaphic and molecular models.",
                },
                {
                    "step": 4,
                    "workspace": "specimen_bench_3col",
                    "target": "voucher-filmstrip",
                    "title": "Inspect Real Oak Leaf Polygons & Syngameon Evidence",
                    "body": "Verify LeafMachine3 polygon contours on lobed oak blades, calibrate scale with the 2-click caliper, and review empirical 5-stream concordance pills.",
                },
                {
                    "step": 5,
                    "workspace": "triage_maps",
                    "target": "brushing-plot",
                    "title": "Cross-Filter Sandhills vs. Mesic Oak Morphospace",
                    "body": "Link empirical PC1/PC2 covariance ellipses to the Equal-Area distribution map and inspect the real Step 05/07 R synthesis plates.",
                },
                {
                    "step": 6,
                    "workspace": "sidecar_studio",
                    "target": "sidecar-audit-real-btn",
                    "title": "Test 4-Gate Sidecar Quality on Real Oak Crops",
                    "body": "Run real pixel feature cross-validation on Step 02 oak leaf crops and test firewall rejection with the real Label-Permutation Negative Control.",
                },
                {
                    "step": 7,
                    "workspace": "publication_studio",
                    "target": "export-monograph-btn",
                    "title": "Compile an Empirical FNA / PhytoKeys Monograph",
                    "body": "Generate empirical oak keys, Specimens Examined (!), and a self-contained .plantmatics RO-Crate archive.",
                },
            ],
        },
        "asplenium_polyploid": {
            "tutorial_id": "asplenium_polyploid",
            "study_id": "_sandbox_asplenium_polyploid",
            "title": "Allopolyploid Fern Complex (Asplenium)",
            "subtitle": "Live mini-run on real Appalachian Asplenium sheets: diploid parents, fertile allotetraploid A. x ebenoides, Types & NCBI rbcL/trnL",
            "target_genus": "Asplenium",
            "bauplan_id": "lycophyte_monilophyte_frond",
            "evolutionary_mode": "allopolyploid_subgenome_reticulation",
            "estimated_minutes": 4,
            "cover_image_uri": a_vouchers[0]["sheet_image_uri"] if a_vouchers else "",
            "vouchers": a_vouchers,
            "coach_marks": [
                {
                    "step": 1,
                    "workspace": "voucher_harvester",
                    "target": "harvester-sync-study-btn",
                    "title": "Inspect Diploid & Allotetraploid Fern Vouchers",
                    "body": "Audit real digitized museum records for diploid A. platyneuron, diploid A. rhizophyllum, and allotetraploid nothospecies Asplenium x ebenoides including real Type specimens.",
                },
                {
                    "step": 2,
                    "workspace": "genomics_studio",
                    "target": "genomics-sync-study-btn",
                    "title": "Verify Real NCBI rbcL/trnL Alignments & 2n=72/144 Cytology",
                    "body": "Inspect the auto-synced NCBI GenBank fern alignments, empirical polymorphic SNP VCF, and Wagner/CCDB cytotype table (2n=72 vs. 2n=144).",
                },
                {
                    "step": 3,
                    "workspace": "composer",
                    "target": "launch-pipeline-btn",
                    "requires_run_complete": True,
                    "title": "Execute Live Allopolyploid Fern Mini-Run",
                    "body": "Run Steps 02 to 07 live with lycophyte_monilophyte_frond and allopolyploid_subgenome_reticulation active to extract real frond polygons, ecological niches, and reticulate synthesis plates.",
                },
                {
                    "step": 4,
                    "workspace": "specimen_bench_3col",
                    "target": "voucher-filmstrip",
                    "title": "Compare Real Parent & Nothospecies Frond Masks",
                    "body": "Inspect real segmented pinnae/fronds, dynamically cropped sori/blade details, calibrated scale bars, and 5-stream ploidy/morphological evidence pills.",
                },
                {
                    "step": 5,
                    "workspace": "triage_maps",
                    "target": "brushing-plot",
                    "title": "Visualize Reticulate Morphospace & R 300-DPI Plates",
                    "body": "Examine how allotetraploid Asplenium x ebenoides bridges diploid parents in empirical PCA space and across calcareous cliff habitats.",
                },
                {
                    "step": 6,
                    "workspace": "sidecar_studio",
                    "target": "sidecar-audit-real-btn",
                    "title": "Audit Real Fern Organ Crops & Label Permutation Control",
                    "body": "Verify real pixel feature cross-validation on Step 02 fern organ detections and inspect 4-Gate rejection under real label permutation.",
                },
                {
                    "step": 7,
                    "workspace": "publication_studio",
                    "target": "export-monograph-btn",
                    "title": "Generate Empirical ICN Nothospecies Treatment & RO-Crate",
                    "body": "Compile keys with flush multiplication signs, ICN exclamation marks (!) on examined vouchers, and verify the .plantmatics RO-Crate bundle.",
                },
            ],
        },
    }


_TUTORIALS_CACHE: Optional[Dict[str, Dict[str, Any]]] = None


def invalidate_tutorials_cache() -> None:
    global _TUTORIALS_CACHE
    _TUTORIALS_CACHE = None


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
