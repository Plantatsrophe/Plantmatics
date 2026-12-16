"""Offline 3-minute Sandbox Tutorial micro-cohorts backed by 45 real museum herbarium photographs."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REAL_MANIFEST_PATH = PROJECT_ROOT / "gui" / "public" / "tutorial_assets" / "tutorials_real_manifest.json"

_TRAIT_PROFILES: Dict[str, Dict[str, Any]] = {
    "Packera dubia": {"pc1": -2.25, "pc2": 1.1, "bl": 3.5, "bw": 1.65, "ld": 0.50, "vd": 0.14, "rc": 11.5, "rationale": "Granite flatrock voucher aligns with Packera dubia shallow lithic niche, deeply pinnatifid basal leaves, and April peak anthesis."},
    "Packera anonyma": {"pc1": 2.35, "pc2": -0.9, "bl": 8.0, "bw": 3.4, "ld": 0.15, "vd": 0.65, "rc": 30.0, "rationale": "Concordant Piedmont upland Packera anonyma sheet with dense arachnoid tomentum and late-May phenophase."},
    "Packera paupercula": {"pc1": 0.1, "pc2": 2.25, "bl": 5.3, "bw": 1.9, "ld": 0.29, "vd": 0.25, "rc": 17.0, "rationale": "Calcareous seepage/scour-bar voucher matching Packera paupercula oblanceolate basal blades."},
    "Quercus alba": {"pc1": -2.1, "pc2": 0.75, "bl": 14.0, "bw": 8.3, "ld": 0.57, "vd": 0.08, "rc": 4.0, "rationale": "Deeply sinuate glabrous blades and 0-200 cm mesic soil horizon profile confirm Quercus alba in homoploid syngameon mode."},
    "Quercus stellata": {"pc1": 2.25, "pc2": -0.7, "bl": 11.3, "bw": 9.1, "ld": 0.41, "vd": 0.73, "rc": 4.8, "rationale": "Cruciform upper lobes and dense abaxial stellate trichomes confirm Quercus stellata despite localized neutral introgression."},
    "Quercus margaretta": {"pc1": 0.55, "pc2": 2.2, "bl": 7.4, "bw": 4.9, "ld": 0.34, "vd": 0.46, "rc": 3.1, "rationale": "Compact rounded lobes and xeric coarse-sand 0-200 cm rhizosphere isolate Quercus margaretta cleanly."},
    "Asplenium platyneuron": {"pc1": -2.4, "pc2": -0.4, "bl": 23.5, "bw": 3.1, "ld": 0.87, "vd": 0.04, "rc": 40.0, "rationale": "Pinnate dark-rachis diploid progenitor (2n=72) confirmed by frond dissection and GoFlag 451 loci."},
    "Asplenium rhizophyllum": {"pc1": 2.5, "pc2": -0.35, "bl": 18.8, "bw": 2.4, "ld": 0.04, "vd": 0.02, "rc": 26.5, "rationale": "Entire long-attenuate walking-fern diploid progenitor (2n=72) anchored on calcareous rock."},
    "Asplenium × ebenoides": {"pc1": 0.15, "pc2": 2.35, "bl": 20.8, "bw": 2.85, "ld": 0.45, "vd": 0.03, "rc": 33.5, "rationale": "Allotetraploid (2n=144) combining subgenomes of A. platyneuron and A. rhizophyllum with irregular basal pinnae."},
}


def _make_pills(morph: str, niche: str, pheno: str, dna: str, type_s: str, summary: str) -> List[Dict[str, Any]]:
    return [
        {"stream": "Morph", "status": morph, "color": "#009E73" if morph == "pass" else ("#D55E00" if morph == "conflict" else "#E69F00"), "metric_label": "Mahalanobis D2 / MFA", "metric_value": "2.14" if morph == "pass" else "11.84", "cutoff": "chi2 p < 0.01", "explanation": summary, "target_plate": "fig04b_gmm_cda_morphometrics.png"},
        {"stream": "Niche", "status": niche, "color": "#009E73" if niche == "pass" else ("#D55E00" if niche == "conflict" else "#E69F00"), "metric_label": "Schoener D / Soil", "metric_value": "0.18" if niche == "conflict" else "0.74", "cutoff": "Nunes-Pearson p < 0.05", "explanation": "Rhizosphere horizon depth and climate envelope tested against local background null.", "target_plate": "fig05a_ecological_niche_and_rf_importance.png"},
        {"stream": "Pheno", "status": pheno, "color": "#009E73" if pheno == "pass" else ("#E69F00" if pheno == "caution" else "#7F8C99"), "metric_label": "Circular Offset (d)", "metric_value": "4.2 d" if pheno == "pass" else "26.5 d", "cutoff": "Hopkins-adjusted alpha=0.05", "explanation": "Circular reproductive phenophase offset after latitude and elevation adjustment.", "target_plate": "fig05b_hopkins_circular_phenology.png"},
        {"stream": "DNA", "status": dna, "color": "#009E73" if dna == "pass" else ("#56B4E9" if dna == "info" else "#7F8C99"), "metric_label": "Coalescent / Ploidy", "metric_value": "gdi=0.79" if dna == "pass" else "f_b=0.14", "cutoff": "gdi > 0.70 or phylo tier", "explanation": "Target-capture and ploidy diagnostics from the active evolutionary mode.", "target_plate": "fig06a_phylogenomic_species_tree.png"},
        {"stream": "Type", "status": type_s, "color": "#D4A359" if type_s == "pass" else "#7F8C99", "metric_label": "Type Distance", "metric_value": "Type / Topotype Anchor" if type_s == "pass" else "Verified Reference", "cutoff": "ICN basionym priority", "explanation": "Direct morphometric distance to nomenclatural type and topotype reference anchors.", "target_plate": "fig07a_integrative_taxonomic_synthesis.png"},
    ]


def _resolve_real_manifest_path() -> Optional[Path]:
    candidates: List[Path] = []
    fe_dir = str(os.environ.get("PLANTMATICS_FRONTEND_OVERRIDE_DIR", "")).strip()
    if fe_dir:
        candidates.append(Path(fe_dir) / "tutorial_assets" / "tutorials_real_manifest.json")
    env_dir = str(os.environ.get("PLANTMATICS_TUTORIAL_ASSETS_DIR", "")).strip()
    if env_dir:
        candidates.append(Path(env_dir) / "tutorials_real_manifest.json")
    candidates.extend([
        PROJECT_ROOT / "gui_dist" / "tutorial_assets" / "tutorials_real_manifest.json",
        REAL_MANIFEST_PATH,
        PROJECT_ROOT / "resources" / "tutorial_assets" / "tutorials_real_manifest.json",
        PROJECT_ROOT.parent / "resources" / "tutorial_assets" / "tutorials_real_manifest.json",
        PROJECT_ROOT.parent / "tutorial_assets" / "tutorials_real_manifest.json",
    ])
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def _load_real_manifest() -> Dict[str, List[Dict[str, Any]]]:
    manifest_p = _resolve_real_manifest_path()
    if manifest_p is not None:
        return json.loads(manifest_p.read_text(encoding="utf-8"))
    return {"packera_flatrock": [], "quercus_syngameon": [], "asplenium_polyploid": []}


def _enrich_real_vouchers(
    raw_rows: List[Dict[str, Any]],
    *,
    micro_label: str,
    misid_idx: int,
    misid_from: str,
    misid_to: str,
    dna_default: str = "pass",
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for idx, r in enumerate(raw_rows):
        true_sp = str(r["species"])
        is_misid = idx == misid_idx
        shown_sp = misid_from if is_misid else true_sp
        rec_sp = misid_to if is_misid else true_sp
        prof = _TRAIT_PROFILES.get(rec_sp, _TRAIT_PROFILES["Packera dubia"])
        jitter = ((idx % 5) - 2) * 0.14
        is_type = bool(r.get("is_type_specimen")) or (idx == 0)
        rationale = (
            f"Misidentification flagged: morphospace outline, vestiture/organ metrics, and substrate align strongly with {misid_to} rather than {misid_from}."
            if is_misid
            else prof["rationale"]
        )
        pills = _make_pills(
            "conflict" if is_misid else "pass",
            "conflict" if is_misid else "pass",
            "caution" if (is_misid or "×" in rec_sp) else "pass",
            dna_default,
            "pass" if is_type else "neutral",
            rationale,
        )
        rows.append({
            "catalogNumber": str(r["catalogNumber"]),
            "plant_individual_id": 0,
            "institutionCode": str(r.get("institutionCode") or "NCU"),
            "species_standardized": shown_sp,
            "recommended_taxon": rec_sp,
            "triage_status": "Likely_Misidentification" if is_misid else ("Type_Anchor_Confirmed" if is_type else "Confirmed_Concordant"),
            "determiner_tier": "Tier_0_Type_Anchor" if is_type else str(r.get("determiner_tier") or "Tier_1_Gold"),
            "is_type_specimen": is_type,
            "recordedBy": str(r.get("recordedBy") or "Herbarium Collector"),
            "recordNumber": str(r.get("recordNumber") or "s.n."),
            "eventDate": str(r.get("eventDate") or "s.d."),
            "countryCode": str(r.get("countryCode") or "US"),
            "stateProvince": str(r.get("stateProvince") or ""),
            "county": str(r.get("county") or ""),
            "locality": str(r.get("locality") or "Verified herbarium sheet"),
            "decimalLatitude": float(r["decimalLatitude"]),
            "decimalLongitude": float(r["decimalLongitude"]),
            "datasetKey": str(r.get("datasetKey") or "ds-real-herbarium"),
            "PC1": round(prof["pc1"] + jitter, 3),
            "PC2": round(prof["pc2"] - jitter * 0.7, 3),
            "blade_length_cm": round(prof["bl"] + jitter * 0.6, 2),
            "blade_width_cm": round(prof["bw"] + jitter * 0.25, 2),
            "lobe_depth_ratio": round(max(0.02, prof["ld"] + jitter * 0.04), 3),
            "vest_density": round(max(0.01, prof["vd"] + jitter * 0.03), 3),
            "capitula_count": round(max(1.0, prof["rc"] + jitter * 2.0), 1),
            "pixels_per_mm": 24.0,
            "sheet_image_uri": str(r["sheet_image_uri"]),
            "micro_images": [
                {
                    "organ": micro_label,
                    "magnification": "40x detail crop",
                    "image_uri": str(r["detail_image_uri"]),
                }
            ],
            "pills": pills,
            "pill_states": {p["stream"]: p["status"] for p in pills},
        })
    return rows


def _build_all_tutorials() -> Dict[str, Dict[str, Any]]:
    manifest = _load_real_manifest()
    p_vouchers = _enrich_real_vouchers(
        manifest.get("packera_flatrock", []),
        micro_label="Capitulum & Foliar Detail",
        misid_idx=5,
        misid_from="Packera dubia",
        misid_to="Packera anonyma",
    )
    q_vouchers = _enrich_real_vouchers(
        manifest.get("quercus_syngameon", []),
        micro_label="Foliage & Cupule Detail",
        misid_idx=10,
        misid_from="Quercus alba",
        misid_to="Quercus margaretta",
        dna_default="info",
    )
    a_vouchers = _enrich_real_vouchers(
        manifest.get("asplenium_polyploid", []),
        micro_label="Frond Pinnae & Sori Detail",
        misid_idx=10,
        misid_from="Asplenium platyneuron",
        misid_to="Asplenium × ebenoides",
    )
    p_misid = p_vouchers[5]["catalogNumber"] if len(p_vouchers) > 5 else "NCU001"
    q_misid = q_vouchers[10]["catalogNumber"] if len(q_vouchers) > 10 else "UNCC01"
    a_misid = a_vouchers[10]["catalogNumber"] if len(a_vouchers) > 10 else "TENN01"

    return {
        "packera_flatrock": {
            "tutorial_id": "packera_flatrock",
            "title": "Granite Flatrock Delimitation (Packera)",
            "subtitle": "Real NCU/herbarium sheets: rosette + cauline bauplan, MisID rescue, 2-click caliper, & IUCN CR redaction",
            "target_genus": "Packera",
            "bauplan_id": "herb_rosette_cauline",
            "evolutionary_mode": "bifurcating_sexual_msc",
            "estimated_minutes": 3,
            "cover_image_uri": p_vouchers[0]["sheet_image_uri"] if p_vouchers else "",
            "vouchers": p_vouchers,
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Configure Active Modalities & Guardrails", "body": "Toggle Vision, Morphometrics, Ecology, and DNA cards. Plantmatics updates denominators automatically and blocks data-leakage overrides."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Filter Flagged MisIDs on Real Herbarium Sheets", "body": f"Click the MisID filter chip to jump straight to {p_misid} on the dark-room Specimen Bench."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "caliper-tool-btn", "title": "Measure Scale With the 2-Click Caliper", "body": "Activate the 2-Click Caliper tool on the floating HUD to click across the mounted herbarium scale bar."},
                {"step": 4, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Inspect 5-Stream Evidence Pills & Curate", "body": "Click any colored Evidence Pill to read plain-English statistics and save an ORCID-attributed determination."},
                {"step": 5, "workspace": "triage_maps", "target": "brushing-plot", "title": "Explore Linked Brushing & 300-DPI Plate", "body": "Click any point in morphospace or the Equal-Area map to cross-filter rows, then preview the 300-DPI Publication Plate."},
                {"step": 6, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Export Keys, IUCN Vault & RO-Crate", "body": "Compile dichotomous keys on the warm-paper reading surface and verify a redacted .plantmatics Reviewer Reader archive."},
            ],
        },
        "quercus_syngameon": {
            "tutorial_id": "quercus_syngameon",
            "title": "Woody Syngameon Complex (Quercus)",
            "subtitle": "Real museum oak sheets: cut-branch woody bauplan, 0–200 cm soils, & homoploid introgression",
            "target_genus": "Quercus",
            "bauplan_id": "woody_simple_branch",
            "evolutionary_mode": "homoploid_syngameon",
            "estimated_minutes": 3,
            "cover_image_uri": q_vouchers[0]["sheet_image_uri"] if q_vouchers else "",
            "vouchers": q_vouchers,
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Woody Bauplan & Syngameon Auto-Routing", "body": "Quercus activates woody_simple_branch (permitting cut branches), 0–200 cm SoilGrids horizons, and homoploid_syngameon."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Inspect Real Cut-Branch Oak Sheets", "body": f"Select {q_misid} in the filmstrip to examine foliar lobing and Sandhills ecological cues against sister oaks."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Separate Syngameon Introgression From MisID", "body": "Review how localized neutral introgression (f_b > 0) stays informative without collapsing cohesive morpho-edaphic species."},
                {"step": 4, "workspace": "triage_maps", "target": "brushing-plot", "title": "Cross-Filter Sandhills vs. Mesic Oaks", "body": "Click points across clusters to link foliar morphospace directly to the Equal-Area distribution map."},
                {"step": 5, "workspace": "sidecar_studio", "target": "sidecar-audit-clean-btn", "title": "Test the 4-Gate Sidecar Firewall", "body": "Run both the noisy synthetic stress test and calibrated audit to inspect how Plantmatics guards .pmplugin quality."},
                {"step": 6, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Compile an FNA / PhytoKeys Monograph", "body": "Switch key formats inside the warm-paper reading sheet and export publication-ready drafts."},
            ],
        },
        "asplenium_polyploid": {
            "tutorial_id": "asplenium_polyploid",
            "title": "Allopolyploid Fern Complex (Asplenium)",
            "subtitle": "Real fern sheets: monilophyte frond bauplan, sori/pinnae crops, & diploid-tetraploid phasing",
            "target_genus": "Asplenium",
            "bauplan_id": "lycophyte_monilophyte_frond",
            "evolutionary_mode": "allopolyploid_subgenome_reticulation",
            "estimated_minutes": 3,
            "cover_image_uri": a_vouchers[0]["sheet_image_uri"] if a_vouchers else "",
            "vouchers": a_vouchers,
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Pteridophyte Frond Bauplan & GoFlag 451", "body": "Asplenium enables lycophyte_monilophyte_frond, fern sori phenophase scoring, and allopolyploid subgenome reticulation."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Compare Diploid Parents & Allotetraploid", "body": f"Inspect real museum sheets of A. platyneuron, A. rhizophyllum, and flagged allotetraploid {a_misid}."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Review Subgenome Phasing & Ploidy Evidence", "body": "Expand the DNA and Morph pills to inspect diploid vs. tetraploid cytotype barriers."},
                {"step": 4, "workspace": "triage_maps", "target": "brushing-plot", "title": "Visualize Reticulate Intermediate Morphospace", "body": "See allotetraploid specimens bridging diploid parents across morphospace and calcareous cliff habitats."},
                {"step": 5, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Generate ICN Nothospecies Treatment", "body": "Compile keys with flush multiplication signs and ICN exclamation marks (!) on verified vouchers."},
                {"step": 6, "workspace": "publication_studio", "target": "reader-inspect-btn", "title": "Verify Zero-Compute Reviewer Reader Bundle", "body": "Build and inspect a self-contained .plantmatics RO-Crate archive for peer review."},
            ],
        },
    }


_TUTORIALS_CACHE: Optional[Dict[str, Dict[str, Any]]] = None


def list_sandbox_tutorials() -> List[Dict[str, Any]]:
    """Return compact metadata cards (with real cover voucher photo) for all 3 offline tutorials."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    return [
        {
            "tutorial_id": t["tutorial_id"],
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
    """Return full real-voucher cohort and coach marks for one offline tutorial."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    key = str(tutorial_id or "").strip().lower()
    if key not in _TUTORIALS_CACHE:
        raise KeyError(f"Unknown sandbox tutorial '{tutorial_id}'; valid IDs: {sorted(_TUTORIALS_CACHE)}")
    return _TUTORIALS_CACHE[key]
