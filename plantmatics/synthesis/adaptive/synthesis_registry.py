"""Canonical registries for evolutionary synthesis modes, journal presets, palettes, and adaptive figure slots."""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Sequence

_HEX_COLOR_RE = re.compile(r"^#[0-9a-fA-F]{6}$")

EVOLUTIONARY_MODES_SPEC: Dict[str, Dict[str, Any]] = {
    "bifurcating_sexual_msc": {
        "mode_id": "bifurcating_sexual_msc",
        "label": "Bifurcating Sexual MSC",
        "description": "Standard multispecies coalescent delimitation expecting low admixture and multi-stream divergence.",
        "gdi_distinct_threshold": 0.70,
        "fst_distinct_threshold": 0.25,
        "q12_hybrid_threshold": 0.35,
        "tolerate_syngameon_introgression": False,
        "elevate_stabilized_allopolyploid": True,
        "cap_single_locus_barcode": True,
    },
    "allopolyploid_subgenome_reticulation": {
        "mode_id": "allopolyploid_subgenome_reticulation",
        "label": "Allopolyploid Subgenome Reticulation",
        "description": "Recognizes stabilized polyploid lineages (4x/6x/8x) with subgenome reticulation as Candidate_Allopolyploid_Species.",
        "gdi_distinct_threshold": 0.60,
        "fst_distinct_threshold": 0.22,
        "q12_hybrid_threshold": 0.40,
        "tolerate_syngameon_introgression": False,
        "elevate_stabilized_allopolyploid": True,
        "cap_single_locus_barcode": True,
    },
    "apomictic_clonal_microspecies": {
        "mode_id": "apomictic_clonal_microspecies",
        "label": "Apomictic Clonal Microspecies",
        "description": "Evaluates agamospermous or odd-ploid clonal lineages by cohesive morpho-ecotype stability rather than HWE panmixia.",
        "gdi_distinct_threshold": 0.55,
        "fst_distinct_threshold": 0.20,
        "q12_hybrid_threshold": 0.50,
        "tolerate_syngameon_introgression": False,
        "elevate_stabilized_allopolyploid": True,
        "cap_single_locus_barcode": True,
    },
    "homoploid_syngameon": {
        "mode_id": "homoploid_syngameon",
        "label": "Homoploid Syngameon (Quercus / Salix / Eucalyptus)",
        "description": "Permits localized introgression when phenotypic and ecological cohesion remain distinctly partitioned.",
        "gdi_distinct_threshold": 0.50,
        "fst_distinct_threshold": 0.18,
        "q12_hybrid_threshold": 0.45,
        "tolerate_syngameon_introgression": True,
        "elevate_stabilized_allopolyploid": True,
        "cap_single_locus_barcode": True,
    },
}

# Bauplan-aware primary organ and reproductive checklist instructions (exact 12 canonical bauplan_registry keys)
BAUPLAN_COLLECTION_CHECKLISTS: Dict[str, Dict[str, str]] = {
    "herb_rosette_cauline": {
        "organ": "basal rosette & stem leaves",
        "morph_todo": "Collect well-pressed basal rosette and mid-cauline leaf voucher",
        "pheno_todo": "Collect active-anthesis flowering voucher",
    },
    "herb_cauline_only": {
        "organ": "mid-cauline stem leaves & nodes",
        "morph_todo": "Collect mid-stem herbaceous shoot with intact cauline leaves and petioles",
        "pheno_todo": "Collect active-anthesis flowering voucher",
    },
    "graminoid_cyperoid_culm": {
        "organ": "culm, sheath & spikelets/perigynia",
        "morph_todo": "Collect mature culm with intact leaf sheath, ligule, and mature perigynia/spikelets",
        "pheno_todo": "Collect fruiting spikelet or perigynium maturity voucher",
    },
    "woody_simple_branch": {
        "organ": "mature sun-branch foliage & fruit/cupule",
        "morph_todo": "Collect mature sun-exposed branchlet with intact lamina, petiole, and winter buds/fruit",
        "pheno_todo": "Collect flowering catkin/inflorescence or mature fruiting voucher",
    },
    "lycophyte_monilophyte_frond": {
        "organ": "fertile frond, stipe & sori",
        "morph_todo": "Collect complete fertile frond including rhizome scales, stipe, pinnae, and intact sori/indusia",
        "pheno_todo": "Collect fertile sporulating frond with mature sporangia",
    },
    "gymnosperm_shoot_cone": {
        "organ": "needle fascicles & seed cones",
        "morph_todo": "Collect mature needle fascicles/shoot scales paired with intact seed cone",
        "pheno_todo": "Collect pollen-cone shedding or seed-cone maturation voucher",
    },
    "compound_leaf_eudicot": {
        "organ": "complete compound leaf & rachis",
        "morph_todo": "Collect complete compound leaf with intact rachis, stipules, and terminal/lateral leaflets",
        "pheno_todo": "Collect active-anthesis flowering or mature pod/fruit voucher",
    },
    "petaloid_geophyte_monocot": {
        "organ": "bulb/corm, linear blade & perianth",
        "morph_todo": "Collect intact subterranean bulb/corm with complete leaf blade and pressed perianth",
        "pheno_todo": "Collect peak-anthesis perianth voucher",
    },
    "succulent_stem_cladode": {
        "organ": "stem cladode, areoles & spines",
        "morph_todo": "Collect calibrated photograph and longitudinal/cross-section of mature cladode with areoles and spines",
        "pheno_todo": "Collect open flower or mature pericarpel/fruit voucher",
    },
    "vine_liana_twiner": {
        "organ": "mature climbing node, tendril & heteroblastic blade",
        "morph_todo": "Collect adult sun-climbing stem node with intact tendrils and mature lamina (avoid shade-only juvenile shoots)",
        "pheno_todo": "Collect flowering raceme/cyme or mature fruiting liana voucher",
    },
    "aquatic_macrophyte": {
        "organ": "isolated floating & submerged leaf zones",
        "morph_todo": "Collect and label floating and submerged leaves separately on calibrated archival sheets",
        "pheno_todo": "Collect emergent flowering spike or turion/fruiting voucher",
    },
    "epiphyte_parasite_reduced": {
        "organ": "haustorium/pseudobulb & floral bract",
        "morph_todo": "Collect host-tagged floral/bract specimen with intact pseudobulb or scale-leaf stem and calibrated scale bar",
        "pheno_todo": "Collect peak-anthesis floral voucher documenting host taxon",
    },
}

JOURNAL_SIZE_PRESETS: Dict[str, Dict[str, Any]] = {
    "journal_single_85mm": {
        "preset_id": "journal_single_85mm",
        "label": "Single Column (85 mm)",
        "width_in": 3.35,
        "height_in": 4.8,
        "base_font_pt": 7.6,
        "dpi": 300,
    },
    "journal_1p5_120mm": {
        "preset_id": "journal_1p5_120mm",
        "label": "1.5 Column (120 mm)",
        "width_in": 4.72,
        "height_in": 6.2,
        "base_font_pt": 8.6,
        "dpi": 300,
    },
    "journal_double_175mm": {
        "preset_id": "journal_double_175mm",
        "label": "Double Column (175 mm / Taxon / Syst. Bot.)",
        "width_in": 6.89,
        "height_in": 6.0,
        "base_font_pt": 9.4,
        "dpi": 300,
    },
    "monograph_full_page": {
        "preset_id": "monograph_full_page",
        "label": "Full Monograph Plate (15.4 x 11 in)",
        "width_in": 15.4,
        "height_in": 11.0,
        "base_font_pt": 10.4,
        "dpi": 300,
    },
    "poster_widescreen_16_9": {
        "preset_id": "poster_widescreen_16_9",
        "label": "Slide / Poster Widescreen (16:9)",
        "width_in": 13.33,
        "height_in": 7.5,
        "base_font_pt": 11.2,
        "dpi": 300,
    },
}

BASE_PALETTES: Dict[str, Dict[str, Any]] = {
    "okabe_ito": {
        "palette_id": "okabe_ito",
        "label": "Okabe-Ito Universal (Color-Blind Safe)",
        "colors": [
            "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
            "#332288", "#882255", "#117733", "#44AA99", "#999933", "#AA4499",
        ],
    },
    "paul_tol_muted": {
        "palette_id": "paul_tol_muted",
        "label": "Paul Tol Muted Editorial",
        "colors": [
            "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
            "#CC6677", "#882255", "#AA4499", "#661100", "#6699CC", "#888888",
        ],
    },
    "monochrome_print": {
        "palette_id": "monochrome_print",
        "label": "High-Contrast Monochrome Print",
        "colors": [
            "#111827", "#4B5563", "#6B7280", "#9CA3AF", "#374151", "#1F2937",
            "#030712", "#52525B", "#71717A", "#27272A", "#3F3F46", "#A1A1AA",
        ],
    },
}


def resolve_taxon_palette(
    taxa: Sequence[str],
    *,
    palette_id: str = "okabe_ito",
    taxon_color_overrides: Optional[Mapping[str, str]] = None,
) -> Dict[str, str]:
    """Deterministically assign hex colors per taxon, applying validated user overrides."""
    base_spec = BASE_PALETTES.get(palette_id) or BASE_PALETTES["okabe_ito"]
    swatches: List[str] = list(base_spec["colors"])
    overrides = taxon_color_overrides or {}
    clean_taxa = sorted({str(t).strip() for t in taxa if str(t or "").strip()})
    out: Dict[str, str] = {}
    for idx, tx in enumerate(clean_taxa):
        ov = str(overrides.get(tx) or "").strip()
        if _HEX_COLOR_RE.match(ov):
            out[tx] = ov.upper()
        else:
            out[tx] = swatches[idx % len(swatches)]
    return out


def plan_adaptive_figure_slots(
    manifest: Mapping[str, Any],
    *,
    enabled_slots: Optional[Sequence[str]] = None,
    journal_preset: str = "monograph_full_page",
    palette_id: str = "okabe_ito",
    taxon_color_overrides: Optional[Mapping[str, str]] = None,
    taxa: Sequence[str] = (),
) -> Dict[str, Any]:
    """Select active adaptive figure panels with zero dead boxes and compute optimal grid layout."""
    morph_src = str(manifest.get("primary_morph_source") or "none")
    eco_src = str(manifest.get("primary_eco_source") or "none")
    geno_tier = str(manifest.get("molecular_tier") or "none")
    has_geo = bool(manifest.get("has_georeferenced_points", False))
    has_key_chars = bool(manifest.get("has_diagnostic_key_ranking", False))
    has_cyto = bool(manifest.get("has_cytology", False))
    has_pheno = bool(manifest.get("has_phenology", False))
    proj = manifest.get("map_projection") or {"crs_label": "Global LAEA"}
    scale_mm = bool(manifest.get("scale_calibrated_mm", True))

    morph_panel_map = {
        "supervised_cda": ("cda_biplot", "Supervised CDA Morphospace (Can1 vs Can2)"),
        "procrustes_gpa": ("procrustes_gpa_pca", "Procrustes GPA Tangent Space (PC1 vs PC2)"),
        "mixed_famd_gower": ("famd_gower_pcoa", "Mixed Continuous + Discrete FAMD / Gower Ordination"),
        "efa_harmonics": ("efa_morphospace", "Elliptical Fourier Outline Morphospace (PC1 vs PC2)"),
        "ect_topology": ("ect_morphospace", "Euler Characteristic Transform Topological Space"),
        "discrete_key_only": ("diagnostic_key_heatmap", "Diagnostic Discrete Character Separation Heatmap"),
    }
    eco_panel_map = {
        "spatial_rf_edaphic": ("global_map_and_niche", f"Global Equal-Area Map ({proj.get('crs_label')}) & Sister Ranges"),
        "iucn_eoo_aoo": ("iucn_range_map", f"IUCN EOO/AOO Range & Distribution ({proj.get('crs_label')})"),
        "custom_soil_permanova": ("custom_soil_nmds", "Custom Soil & Habitat NMDS / PERMANOVA Ordination"),
        "hypervolume_niche": ("hypervolume_overlap", "Multivariate Niche Hypervolume Overlap"),
    }
    geno_panel_map = {
        "multilocus_coalescent_gdi": ("coalescent_gdi_bars", "Phylogenomic Coalescent Divergence (gdi) & Admixture"),
        "popgen_fst_ssr_aflp": ("popgen_fst_heatmap", "Population Genetic Differentiation (Fst / Nei Distance)"),
        "single_locus_barcode_asap_ptp": ("barcode_gap_asap", "Single-Locus Barcode Gap & ASAP/PTP Delimitation"),
        "organellar_discordance": ("organellar_concordance", "Organellar vs. Nuclear Lineage Concordance"),
    }

    slots: List[Dict[str, Any]] = []

    # Slot A: Morphology / Phenotypic Space
    if morph_src in morph_panel_map:
        kind, title = morph_panel_map[morph_src]
        slots.append({
            "slot_id": "slot_morph",
            "panel_kind": kind,
            "title": title,
            "data_source": morph_src,
            "note": "Scale-free shape only (mm firewall active)" if not scale_mm else "Calibrated metric + shape space",
            "available": True,
        })

    # Slot B: Spatial Map / Ecological Niche / Phenology
    if has_geo and eco_src in eco_panel_map:
        kind, title = eco_panel_map[eco_src]
        slots.append({
            "slot_id": "slot_geo_eco",
            "panel_kind": kind,
            "title": title,
            "data_source": eco_src,
            "note": f"Auto-projected {proj.get('crs_label')}",
            "available": True,
        })
    elif has_geo:
        slots.append({
            "slot_id": "slot_geo_eco",
            "panel_kind": "global_map_points",
            "title": f"Specimen Distribution & Sister Ranges ({proj.get('crs_label')})",
            "data_source": "global_coordinates",
            "note": f"Auto-projected {proj.get('crs_label')}",
            "available": True,
        })
    elif eco_src in eco_panel_map:
        kind, title = eco_panel_map[eco_src]
        slots.append({
            "slot_id": "slot_geo_eco",
            "panel_kind": kind,
            "title": title,
            "data_source": eco_src,
            "note": "Non-georeferenced ecological trait ordination",
            "available": True,
        })
    elif has_pheno:
        slots.append({
            "slot_id": "slot_geo_eco",
            "panel_kind": "circular_phenology_rose",
            "title": "All-Biome Circular Phenology Contrast",
            "data_source": "circular_phenology",
            "note": "Northern / Austral / Tropical circular kernel",
            "available": True,
        })

    # Slot C: Dynamic-Denominator Evidence Consensus Grid (always present; columns shrink to active streams)
    active_streams = list(manifest.get("active_streams") or [])
    slots.append({
        "slot_id": "slot_consensus",
        "panel_kind": "dynamic_consensus_grid",
        "title": f"Dynamic {max(1, len(active_streams))}-Stream Evidence Consensus & Taxonomic Call",
        "data_source": "step07_consensus",
        "note": f"Active columns: {', '.join(active_streams) if active_streams else 'Morphology'}",
        "available": True,
    })

    # Slot D: Molecular Divergence -> Cytology -> Ranked Diagnostic Key Characters fallback (ZERO empty boxes!)
    if geno_tier in geno_panel_map:
        kind, title = geno_panel_map[geno_tier]
        slots.append({
            "slot_id": "slot_molecular_or_key",
            "panel_kind": kind,
            "title": title,
            "data_source": geno_tier,
            "note": "Single-locus nuclear corroboration cap active" if geno_tier == "single_locus_barcode_asap_ptp" else "Multi-locus molecular stream",
            "available": True,
        })
    elif has_cyto:
        slots.append({
            "slot_id": "slot_molecular_or_key",
            "panel_kind": "cytology_ploidy_contrast",
            "title": "Empirical Cytotype & Ploidy Barrier Contrast",
            "data_source": "cytology",
            "note": "Direct chromosome counts & flow cytometry",
            "available": True,
        })
    elif has_key_chars:
        slots.append({
            "slot_id": "slot_molecular_or_key",
            "panel_kind": "ranked_diagnostic_keys",
            "title": "Top Ranked Continuous & Discrete Diagnostic Key Characters",
            "data_source": "diagnostic_character_ranking",
            "note": "Auto-substituted for unsequenced cohort (zero dead boxes)",
            "available": True,
        })

    # Optional user slot filtering from GUI Plate Customizer
    if enabled_slots is not None:
        allow = set(enabled_slots)
        filtered = [s for s in slots if s["slot_id"] in allow]
        if filtered:
            slots = filtered

    n_slots = len(slots)
    if n_slots <= 1:
        grid_layout = {"rows": 1, "cols": 1, "code": "1x1"}
    elif n_slots == 2:
        grid_layout = {"rows": 1, "cols": 2, "code": "1x2"}
    elif n_slots <= 4:
        grid_layout = {"rows": 2, "cols": 2, "code": "2x2"}
    else:
        grid_layout = {"rows": 2, "cols": 3, "code": "2x3"}

    size_spec = JOURNAL_SIZE_PRESETS.get(journal_preset) or JOURNAL_SIZE_PRESETS["monograph_full_page"]
    taxon_palette = resolve_taxon_palette(taxa, palette_id=palette_id, taxon_color_overrides=taxon_color_overrides)

    return {
        "slots": slots,
        "n_panels": n_slots,
        "grid_layout": grid_layout,
        "zero_empty_panels": True,
        "journal_preset": size_spec,
        "palette_id": palette_id if palette_id in BASE_PALETTES else "okabe_ito",
        "taxon_palette": taxon_palette,
        "map_projection": proj,
        "active_streams": active_streams,
    }
