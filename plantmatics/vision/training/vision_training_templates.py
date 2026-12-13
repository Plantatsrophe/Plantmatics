"""Universal botanical vision training templates, editable Bauplan starter chips, and schema propagation."""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile


TASK_TEMPLATES: Tuple[Dict[str, Any], ...] = (
    {
        "template_id": "organ_detection_mask",
        "title": "Organ Detection & Polygon Masking",
        "short_label": "Detect & Mask Organs",
        "description": "Locate and trace custom plant organs (boxes or polygons) to extract calibrated counts, areas, and shape ratios.",
        "annotation_mode": "boxes",
        "min_recommended": 12,
        "ideal_recommended": 40,
        "phase_d_key_trait_type": "continuous",
        "example_trait_name": "Sorus Patch Density",
        "default_class_labels": ["target_organ"],
        "supports_hard_negatives": True,
        "requires_scale_calibration": False,
    },
    {
        "template_id": "discrete_classifier",
        "title": "Discrete Multi-Class Trait Classifier",
        "short_label": "Discrete States",
        "description": "Classify herbarium organ crops into user-defined categorical character states for MFA blocks and dichotomous keys.",
        "annotation_mode": "discrete",
        "min_recommended": 15,
        "ideal_recommended": 50,
        "phase_d_key_trait_type": "discrete",
        "example_trait_name": "Indusium Shape",
        "default_class_labels": ["state_a", "state_b", "state_c"],
        "supports_hard_negatives": True,
        "requires_scale_calibration": False,
    },
    {
        "template_id": "coral_ordinal",
        "title": "CORAL-Style Ordinal Scorer (0 -> K)",
        "short_label": "Ordinal Scale (0..K)",
        "description": "Score graded botanical traits on an ordered 0 to K scale with monotonic cumulative thresholds and plain-English anchors.",
        "annotation_mode": "ordinal",
        "min_recommended": 15,
        "ideal_recommended": 60,
        "phase_d_key_trait_type": "ordinal",
        "example_trait_name": "Abaxial Pubescence",
        "default_ordinal_anchors": [
            {"level": 0, "label": "Glabrous", "description": "No visible trichomes at calibrated resolution"},
            {"level": 1, "label": "Sparse", "description": "Scattered hairs along veins or margins"},
            {"level": 2, "label": "Moderate", "description": "Loose floccose or even pubescence across lamina"},
            {"level": 3, "label": "Dense Tomentose", "description": "Continuous matted wool obscuring epidermis"},
        ],
        "supports_hard_negatives": False,
        "requires_scale_calibration": False,
    },
    {
        "template_id": "continuous_regressor",
        "title": "Scale-Calibrated Continuous Regressor",
        "short_label": "Continuous Measurement",
        "description": "Predict physical organ measurements (mm, cm, count, or ratio) gated by verified px/mm ruler calibration.",
        "annotation_mode": "continuous",
        "min_recommended": 15,
        "ideal_recommended": 50,
        "phase_d_key_trait_type": "continuous",
        "example_trait_name": "Perigynium Beak Length",
        "default_unit": "mm",
        "allowed_units": ["mm", "cm", "um", "count", "ratio", "deg"],
        "supports_hard_negatives": False,
        "requires_scale_calibration": True,
    },
    {
        "template_id": "keypoint_landmarker",
        "title": "Anatomical 2D Keypoint Landmarker",
        "short_label": "2D Landmarks (LM1..LMk)",
        "description": "Predict ordered homologous anatomical landmarks on any organ for Procrustes GPA and geometric morphometrics.",
        "annotation_mode": "keypoints",
        "min_recommended": 12,
        "ideal_recommended": 45,
        "phase_d_key_trait_type": "landmarks",
        "example_trait_name": "Labellum Homologous Landmarks",
        "default_landmark_names": ["Apex", "Base Attachment", "Left Max Width", "Right Max Width"],
        "supports_hard_negatives": False,
        "requires_scale_calibration": False,
    },
)

_TEMPLATE_MAP: Dict[str, Dict[str, Any]] = {t["template_id"]: t for t in TASK_TEMPLATES}

# Editable starter chips by Bauplan (researchers can click to pre-fill and freely rename everything)
BAUPLAN_STARTER_PRESETS: Dict[str, List[Dict[str, Any]]] = {
    "herb_rosette_cauline": [
        {
            "preset_id": "herb_vestiture_coral",
            "chip_label": "Foliar Vestiture (CORAL 0-3)",
            "template_id": "coral_ordinal",
            "trait_name": "Abaxial Foliar Pubescence",
            "organ_target": "basal_leaf_lamina",
            "ordinal_anchors": [
                {"level": 0, "label": "Glabrous", "description": "Epidermis bare"},
                {"level": 1, "label": "Sparsely Floccose", "description": "Isolated tufts in axils"},
                {"level": 2, "label": "Arachnoid", "description": "Cobwebby layer over blade"},
                {"level": 3, "label": "Dense Tomentose", "description": "Opaque matted wool"},
            ],
        },
        {
            "preset_id": "herb_underground_habit",
            "chip_label": "Underground Habit (Discrete)",
            "template_id": "discrete_classifier",
            "trait_name": "Underground Perennation Habit",
            "organ_target": "root_crown",
            "class_labels": ["fibrous_caudex", "rhizomatous", "stoloniferous", "taproot", "bulb_tuber"],
        },
    ],
    "woody_simple_branch": [
        {
            "preset_id": "oak_cupule_trichomes",
            "chip_label": "Cupule Scale & Trichomes (CORAL 0-3)",
            "template_id": "coral_ordinal",
            "trait_name": "Abaxial Trichome Density",
            "organ_target": "cupule_and_sun_leaf",
            "ordinal_anchors": [
                {"level": 0, "label": "Glabrous", "description": "No stellate hairs"},
                {"level": 1, "label": "Axillary Tufts", "description": "Stellate hairs restricted to vein axils"},
                {"level": 2, "label": "Scattered Stellate", "description": "Sparse hairs across blade"},
                {"level": 3, "label": "Velutinous", "description": "Dense overlapping stellate mat"},
            ],
        },
        {
            "preset_id": "woody_acorn_cupule_detect",
            "chip_label": "Fruit / Cupule Detection",
            "template_id": "organ_detection_mask",
            "trait_name": "Acorn Cupule Morphology",
            "organ_target": "fruit_cupule",
            "class_labels": ["acorn_cupule", "nut", "bud_scale"],
        },
    ],
    "lycophyte_monilophyte_frond": [
        {
            "preset_id": "fern_indusium_shape",
            "chip_label": "Indusium Shape (Discrete)",
            "template_id": "discrete_classifier",
            "trait_name": "Indusium Shape",
            "organ_target": "sorus_indusium",
            "class_labels": ["reniform", "peltate", "linear", "absent_exindusiate"],
        },
        {
            "preset_id": "fern_sorus_detect",
            "chip_label": "Sorus Detection & Count",
            "template_id": "organ_detection_mask",
            "trait_name": "Sorus Arrangement",
            "organ_target": "fertile_pinna",
            "class_labels": ["sorus", "sterile_pinna"],
        },
    ],
    "graminoid_cyperoid_culm": [
        {
            "preset_id": "sedge_perigynium_beak",
            "chip_label": "Perigynium Beak Length (mm)",
            "template_id": "continuous_regressor",
            "trait_name": "Perigynium Beak Length",
            "organ_target": "perigynium",
            "unit": "mm",
        },
        {
            "preset_id": "grass_spikelet_landmarks",
            "chip_label": "Spikelet / Glume Landmarks",
            "template_id": "keypoint_landmarker",
            "trait_name": "Spikelet Homologous Landmarks",
            "organ_target": "spikelet",
            "landmark_names": ["Callus Base", "Lower Glume Tip", "Upper Glume Tip", "Lemma Apex", "Awn Bend"],
        },
    ],
    "petaloid_geophyte_monocot": [
        {
            "preset_id": "orchid_labellum_landmarks",
            "chip_label": "Labellum 2D Landmarks",
            "template_id": "keypoint_landmarker",
            "trait_name": "Labellum Shape Landmarks",
            "organ_target": "labellum_floral_spur",
            "landmark_names": ["Column Base", "Lateral Lobe Left", "Lateral Lobe Right", "Midlobe Apex", "Spur Tip"],
        },
    ],
}

VISION_TRAINING_TUTORIAL_STEPS: List[Dict[str, Any]] = [
    {
        "step_number": 1,
        "title": "Pick a Task Template & Name Your Custom Trait",
        "plain_english": "Choose what kind of trait you want Plantmatics to measure (organ boxes, discrete states, 0-to-K ordinal score, calibrated mm measurement, or 2D landmarks). Type any custom trait name and label schema for your plant group, or click an editable Bauplan chip.",
        "tip": "Your custom trait name automatically creates a safe database column and carries straight into Step 03-04 morphometrics, Step 07 synthesis, and Phase D dichotomous keys.",
        "target_wizard_step": 1,
    },
    {
        "step_number": 2,
        "title": "Label Real Herbarium Sheets with Active Learning",
        "plain_english": "Follow the 'Next Best Sheet' queue so you always label the most informative vouchers across rare taxa and different herbaria first. Use hotkeys 1-5 for fast scoring, and tag barcodes, stamps, or tape as Hard Negatives so the model never confuses archival labels for plant organs.",
        "tip": "Label at least 12 to 15 sheets spanning multiple herbaria before running your first training check.",
        "target_wizard_step": 2,
    },
    {
        "step_number": 3,
        "title": "Train with Anti-Leakage Herbarium Splits",
        "plain_english": "Click Train (Tier 1 Instant CPU) to fit a regularized botanical head directly on your laptop with zero terminal commands. Plantmatics automatically keeps duplicate exsiccatae sheets in the same fold and optionally runs Leave-One-Herbarium-Out testing.",
        "tip": "Need heavy YOLO26x or UNet++ fine-tuning on a GPU cluster? Use Tier 2 Export to download a ready-to-run YOLO/COCO dataset and SLURM script, then drop the resulting .onnx file back in.",
        "target_wizard_step": 3,
    },
    {
        "step_number": 4,
        "title": "Inspect Worst Errors & Pass the 4-Gate Firewall",
        "plain_english": "Review the Visual Error Inspector showing the hardest held-out vouchers side-by-side with predicted vs. curator labels, and fix any mislabeled sheet in one click. All four scientific validity gates (Repeatability ICC, Boundary/Class Fidelity, Held-Out Calibration, and DPI Invariance) must pass before export unlocks.",
        "tip": "If Gate 4 (DPI Invariance) flags drift, verify px/mm ruler calibration on your training vouchers.",
        "target_wizard_step": 4,
    },
    {
        "step_number": 5,
        "title": "Activate in Study & Export Signed .pmplugin",
        "plain_english": "Register your verified model into the active Study so Step 02 automatically scores every voucher, and export a signed .pmplugin package with an embedded Botanical Model Card (taxa, herbaria covered, grouped CV scores, and your ORCID) to share with collaborators.",
        "tip": "Collaborators can verify your SHA-256 scorecard and run your trait extractor on their own herbarium sheets in one click.",
        "target_wizard_step": 5,
    },
]


def sanitize_custom_trait_slug(raw_name: str) -> str:
    """Convert any researcher-typed trait name into a safe SQLite/R column slug."""
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", str(raw_name or "").strip()).strip("_").lower()
    if not cleaned:
        cleaned = "botanical_trait"
    if cleaned[0].isdigit():
        cleaned = f"t_{cleaned}"
    return cleaned if cleaned.startswith("custom_") else f"custom_{cleaned}"


def list_vision_training_templates(bauplan_id: Optional[str] = None) -> Dict[str, Any]:
    """Return all 5 universal task templates, editable Bauplan starter chips, and tutorial steps."""
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id) if bauplan_id else None
    bid = prof.bauplan_id if prof is not None else "herb_rosette_cauline"
    starters = list(BAUPLAN_STARTER_PRESETS.get(bid, []))
    if not starters:
        starters = [
            {
                "preset_id": f"{bid}_custom_organ",
                "chip_label": f"{prof.display_name if prof else 'Organ'} Detection",
                "template_id": "organ_detection_mask",
                "trait_name": f"{(prof.primary_organ if prof else 'Organ').replace('_', ' ').title()} Morphology",
                "organ_target": prof.primary_organ if prof else "blade",
                "class_labels": [prof.primary_organ if prof else "target_organ"],
            },
            {
                "preset_id": f"{bid}_custom_ordinal",
                "chip_label": "Surface Texture / Vestiture (CORAL 0-3)",
                "template_id": "coral_ordinal",
                "trait_name": "Surface Indumentum Score",
                "organ_target": prof.primary_organ if prof else "blade",
                "ordinal_anchors": list(_TEMPLATE_MAP["coral_ordinal"]["default_ordinal_anchors"]),
            },
        ]
    return {
        "bauplan_id": bid,
        "templates": [dict(t) for t in TASK_TEMPLATES],
        "bauplan_starter_presets": starters,
        "tutorial_steps": list(VISION_TRAINING_TUTORIAL_STEPS),
    }


def build_custom_trait_schema_spec(
    *,
    template_id: str,
    trait_name: str,
    organ_target: str,
    bauplan_id: str = "herb_rosette_cauline",
    class_labels: Optional[Sequence[str]] = None,
    ordinal_anchors: Optional[Sequence[Mapping[str, Any]]] = None,
    unit: Optional[str] = None,
    landmark_names: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Validate a custom user-defined trait schema and compute downstream pipeline column mappings."""
    tid = str(template_id or "").strip()
    if tid not in _TEMPLATE_MAP:
        raise ValueError(f"Unknown vision training template '{tid}'. Expected one of {sorted(_TEMPLATE_MAP)}.")
    tpl = _TEMPLATE_MAP[tid]
    t_name = str(trait_name or "").strip()
    if not t_name:
        raise ValueError("Custom trait_name is required.")
    organ_clean = str(organ_target or "").strip() or "target_organ"
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id)
    slug = sanitize_custom_trait_slug(t_name)

    labels_clean: List[str] = []
    anchors_clean: List[Dict[str, Any]] = []
    landmarks_clean: List[str] = []
    unit_clean = str(unit or tpl.get("default_unit") or "").strip()

    if tid in {"organ_detection_mask", "discrete_classifier"}:
        raw_cls = list(class_labels or tpl.get("default_class_labels") or [])
        labels_clean = [str(c).strip() for c in raw_cls if str(c).strip()]
        if tid == "discrete_classifier" and len(labels_clean) < 2:
            raise ValueError("Discrete Multi-Class Classifier requires at least 2 custom class labels.")
        if not labels_clean:
            labels_clean = [organ_clean]
    elif tid == "coral_ordinal":
        raw_anc = list(ordinal_anchors or tpl.get("default_ordinal_anchors") or [])
        if len(raw_anc) < 2:
            raise ValueError("CORAL Ordinal Scorer requires at least 2 ordered levels (0..K).")
        for idx, anc in enumerate(raw_anc):
            anchors_clean.append({
                "level": int(anc.get("level", idx)),
                "label": str(anc.get("label") or f"Level {idx}").strip(),
                "description": str(anc.get("description") or "").strip(),
            })
        labels_clean = [a["label"] for a in anchors_clean]
        unit_clean = f"ordinal_0_to_{len(anchors_clean) - 1}"
    elif tid == "continuous_regressor":
        unit_clean = unit_clean or "mm"
    elif tid == "keypoint_landmarker":
        raw_lm = list(landmark_names or tpl.get("default_landmark_names") or [])
        landmarks_clean = [str(nm).strip() for nm in raw_lm if str(nm).strip()]
        if len(landmarks_clean) < 2:
            raise ValueError("Anatomical 2D Keypoint Landmarker requires at least 2 named landmarks.")
        unit_clean = "mm_2d_landmarks"

    return {
        "template_id": tid,
        "template_title": tpl["title"],
        "annotation_mode": tpl["annotation_mode"],
        "trait_name": t_name,
        "publication_label": t_name,
        "column_slug": slug,
        "organ_target": organ_clean,
        "bauplan_id": prof.bauplan_id,
        "class_labels": labels_clean,
        "ordinal_anchors": anchors_clean,
        "unit": unit_clean or "state",
        "landmark_names": landmarks_clean,
        "min_recommended": int(tpl["min_recommended"]),
        "ideal_recommended": int(tpl["ideal_recommended"]),
        "requires_scale_calibration": bool(tpl["requires_scale_calibration"]),
        "downstream_propagation": {
            "step02_sqlite_table": "tabular_organ_measurements",
            "step02_trait_column": slug,
            "step03_04_mfa_block": f"Custom_Sidecar_{prof.bauplan_id}",
            "step07_evidence_field": slug,
            "phase_d_key_trait_type": tpl["phase_d_key_trait_type"],
            "phase_d_key_label": f"{t_name} ({unit_clean})" if unit_clean and tpl["phase_d_key_trait_type"] == "continuous" else t_name,
        },
    }


__all__ = [
    "BAUPLAN_STARTER_PRESETS",
    "TASK_TEMPLATES",
    "VISION_TRAINING_TUTORIAL_STEPS",
    "build_custom_trait_schema_spec",
    "list_vision_training_templates",
    "sanitize_custom_trait_slug",
]
