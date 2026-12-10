"""
Curated infraspecific variety field priors and botanical prose translators
for Stage 6A/6B diagnostic character columns in North American Packera.
"""

from __future__ import annotations

from typing import Any, Dict, Tuple

CURATED_VARIETY_FIELD_PRIORS: Dict[Tuple[str, str], Dict[str, Any]] = {
    ("Packera obovata", "obovata"): {
        "common_name": "Eastern Roundleaf Ragwort",
        "stolon_habit": "colonial perennial from slender creeping leafy stolons (5-25 cm long)",
        "stolon_group": "stoloniferous",
        "base_group": "obovate_decurrent",
        "base_phrase": "obovate to oblanceolate-spatulate, cuneate-tapering and decurrent along winged petioles, margins crenate-serrate",
        "habitat_phrase": "rich calcareous or mafic mesic forests, shaded limestone ledges, and circumneutral rocky slopes",
    },
    ("Packera obovata", "rotundata"): {
        "common_name": "Ozark Roundleaf Ragwort",
        "stolon_habit": "solitary or cespitose perennial from a short suberect caudex, lacking elongate creeping stolons",
        "stolon_group": "non_stoloniferous",
        "base_group": "rounded_subtruncate",
        "base_phrase": "suborbicular to broadly obovate, rounded to subtruncate at base and abruptly contracted into distinct unwinged petioles",
        "habitat_phrase": "dry to dry-mesic limestone and dolostone glades, cherty calcareous bluffs, and open rocky woodlands",
    },
    ("Packera obovata", "elliottii"): {
        "common_name": "Elliott's Ragwort",
        "stolon_habit": "cespitose perennial from an erect non-stoloniferous caudex",
        "stolon_group": "non_stoloniferous",
        "base_group": "rounded_subtruncate",
        "base_phrase": "thick, orbicular-ovate, rounded to abruptly cuneate on distinct petioles, early vernal flowering",
        "habitat_phrase": "mafic and calcareous Piedmont river bluffs, rocky hardwood slopes, and shell middens",
    },
    ("Packera paupercula", "paupercula"): {
        "common_name": "Typical Balsam Ragwort",
        "stolon_habit": "solitary or tufted perennial from a short erect to ascending caudex, lacking elongate creeping stolons",
        "stolon_group": "non_stoloniferous",
        "vestiture_group": "glabrate",
        "vestiture_phrase": "stems and basal leaf blades glabrous or glabrate at anthesis (occasionally light wool in axils)",
        "base_phrase": "narrowly oblanceolate to elliptic-spatulate, long-cuneate at base, margins crenate-serrate to subentire",
        "habitat_phrase": "calcareous river ledges, limestone and dolomite alvars, fens, and open rocky outcrops",
    },
    ("Packera paupercula", "balsamitae"): {
        "common_name": "Eastern Balsam Ragwort",
        "stolon_habit": "tufted perennial from an erect caudex",
        "stolon_group": "non_stoloniferous",
        "base_phrase": "narrowly oblanceolate, long-cuneate at base, crenate-serrate",
        "habitat_phrase": "serpentine barrens, limestone/dolomite river ledges, and calcareous fens",
    },
    ("Packera paupercula", "pseudotomentosa"): {
        "common_name": "Woolly Balsam Ragwort",
        "stolon_habit": "tufted perennial from a short caudex, lacking elongate stolons",
        "stolon_group": "non_stoloniferous",
        "vestiture_group": "persistent_tomentose",
        "vestiture_phrase": "lower stems, petioles, and abaxial basal blades persistently white-floccose tomentose through anthesis",
        "habitat_phrase": "calcareous prairies, dolomite glades, alvar ledges, and dry rocky or sandy-gravelly openings",
        "diagnostic_cue": "calcareous prairies, dolomite glades, and alvars",
    },
    ("Packera paupercula", "savannarum"): {
        "common_name": "Sand-savanna Ragwort",
        "stolon_habit": "colonial perennial producing slender elongate creeping stolons on sandy substrates",
        "stolon_group": "stoloniferous",
        "vestiture_group": "glabrate",
        "vestiture_phrase": "stems and basal blades glabrous or glabrate at anthesis",
        "habitat_phrase": "dry-mesic black-oak sand savannas, sandy river terraces, and prairies",
        "diagnostic_cue": "oak sand savannas and sandy river terraces",
    },
    ("Packera paupercula", "appalachiana"): {
        "common_name": "Appalachian Balsam Ragwort",
        "stolon_habit": "tufted perennial from an ascending caudex, lacking elongate stolons",
        "stolon_group": "non_stoloniferous",
        "vestiture_group": "glabrate",
        "vestiture_phrase": "stems and basal blades glabrous or glabrate at anthesis",
        "base_phrase": "elliptic to broadly oblanceolate, abruptly to gradually cuneate at base, margins crenate-serrate",
        "habitat_phrase": "Appalachian mafic amphibolite, diabase, and calcareous shale barrens and river ledges",
        "diagnostic_cue": "Appalachian mafic and shale barrens, PA south to VA, NC, and TN",
    },
    ("Packera pseudaurea", "semicordata"): {
        "common_name": "Heartleaf Golden Groundsel",
        "stolon_habit": "perennial from a short horizontal rhizome",
        "stolon_group": "stoloniferous",
        "base_group": "cordate",
        "base_phrase": "oblong-ovate, truncate to shallowly subcordate at base, crenate-serrate",
        "habitat_phrase": "calcareous prairie fens, wet tallgrass swales, and calcareous seeps",
    },
}

FIELD_READABLE_TRAIT_NAMES: Dict[str, str] = {
    "plant_height_cm": "flowering stem height (cm)",
    "blade_length_mm": "basal leaf blade length (mm)",
    "blade_width_mm": "basal leaf blade width (mm)",
    "aspect_ratio": "basal blade length-to-width ratio",
    "petiole_length_mm": "basal petiole length (mm)",
    "petiole_to_blade_ratio": "basal petiole-to-blade length ratio",
    "scape_to_basal_leaf_ratio": "stem-to-basal-leaf height ratio",
    "base_angle_deg": "basal blade base angle",
    "apex_angle_deg": "basal blade apex angle",
    "basal_cordate_index": "cordate basal sinus depth",
    "sinus_indentation_ratio": "basal blade lobing depth",
    "lateral_lobe_count": "basal lateral lobe count",
    "tooth_freq_per_cm": "marginal tooth density (teeth/cm)",
    "terminal_lobe_area_frac": "terminal lobe proportion of blade",
    "cauline_leaf_count": "cauline leaf count",
    "cauline_blade_length_mm": "mid-cauline leaf length (mm)",
    "basal_vs_cauline_length_ratio": "basal-to-cauline leaf length ratio",
    "capitula_count": "capitula per corymb",
    "corymb_span_mm": "corymb width (cm)",
    "corymb_peduncle_spacing_mm": "peduncle spacing (mm)",
    "involucre_height_mm": "involucre height (mm)",
    "involucre_width_mm": "involucre width (mm)",
    "stolon_bridge_score": "creeping stolon habit",
    "root_spread_ar": "caudex and rhizome spread",
    "heteroblasty_ect_distance": "abruptness of basal-to-cauline leaf dimorphism",
    "dissection_index": "leaf margin dissection",
    "margin_serration_index": "marginal tooth prominence",
    "phyllary_tip_melanism_l": "purple-black phyllary tip pigmentation",
    "vest_wool_whiteness_idx": "abaxial white-tomentose wool density",
    "vest_white_wool_frac": "abaxial white-tomentose blade coverage",
    "abaxial_cie_l_sheet_delta": "abaxial pale-woolly surface reflectance",
}

STAGE6_TRAIT_PROSE_CONTRASTS: Dict[str, Tuple[str, str]] = {
    "vest_wool_whiteness_idx": (
        "abaxial basal leaf blades and petioles densely and persistently white-lanate to floccose-tomentose through anthesis",
        "abaxial basal leaf blades and petioles sparsely cobwebby-floccose to tardily glabrescent by anthesis",
    ),
    "vest_white_wool_frac": (
        "abaxial basal leaf blades broadly covered with dense white-floccose tomentum",
        "abaxial basal leaf blades lightly cobwebby to largely green and glabrescent",
    ),
    "abaxial_cie_l_sheet_delta": (
        "abaxial basal leaf blades densely and persistently white-lanate to floccose-tomentose through anthesis",
        "abaxial basal leaf blades sparsely cobwebby-floccose to tardily glabrescent by anthesis",
    ),
    "basal_cordate_index": (
        "basal leaf blades truncate to shallowly subcordate at base",
        "basal leaf blades gradually cuneate-tapering at base",
    ),
    "base_angle_deg": (
        "basal leaf blades broadly cuneate to obtuse-rounded at base",
        "basal leaf blades narrowly cuneate-attenuate at base",
    ),
    "apex_angle_deg": (
        "basal leaf blades broadly rounded-obtuse at apex",
        "basal leaf blades narrower, obtuse to subacute at apex",
    ),
    "sinus_indentation_ratio": (
        "basal leaf blade margins more deeply incised-crenate to shallowly lobed",
        "basal leaf blade margins shallowly crenate-dentate to subentire",
    ),
    "stolon_bridge_score": (
        "plants colonial, commonly producing slender creeping stolons",
        "plants tufted from an erect caudex, lacking elongate creeping stolons",
    ),
    "phyllary_tip_melanism_l": (
        "phyllary tips mostly green or only faintly darkened",
        "phyllary tips conspicuously purple-black suffused",
    ),
}
