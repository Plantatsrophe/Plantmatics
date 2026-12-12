#!/usr/bin/env python3
"""
Uniform conservative quality floor (`step02_conservative_quality_gate.py`) for
Step 02 herbarium voucher optical acuity and LeafMachine3 leaf/organ segments.

Applies one identical, species-agnostic, dissection-aware and anthocyanin-safe
quality bar across all taxa:
  1. Sheet optical & provenance floor (exempting primary nomenclatural Types
     from resolution/sharpness/ruler drops only): calibrated ruler scale,
     >= 9.5 px/mm (~240 DPI, Quebec/QFA-safe), scale-normalized optical focus
     >= 90.0 at 10 px/mm, primary non-duplicate sheet, and zero exsiccatae
     taxonomic conflict.
  2. Leaf segmentation floor: plugs missing `bilateral_symmetry` silent passes,
     gates native LM3 `plant_detection.conf`, `leaf_segmentation.conf` (coupled
     to borderline outlines so museum-clean blades are never dropped),
     `kpt_conf_min`, `is_archetypal` / `archetype_score` (simple blades only),
     `green_index.used_frac`, `blade_cie_l_norm >= 0.28` (decayed/blackened
     blades only; never filters on ExG so healthy anthocyanin-purple and
     deep-green blades pass), and dissection-aware symmetry/curvature bounds.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, List, Mapping, Optional, Tuple

import cv2
import numpy as np

from plantmatics.core.runtime.io_utils import safe_finite_float as _finite_float

_PRIMARY_TYPE_TOKENS = ("HOLOTYPE", "ISOTYPE", "LECTOTYPE", "NEOTYPE", "SYNTYPE", "ISOLECTOTYPE", "ISONEOTYPE", "EPITYPE")


@dataclass(frozen=True)
class ConservativeQualityFloor:
    """Uniform Hard Floor thresholds for optical sharpness, resolution, and LM3 segment certainty."""

    require_calibrated_mm: bool = False
    min_pixels_per_mm: float = 9.5
    min_sharpness_10ppm: float = 90.0
    exclude_non_primary_duplicates: bool = True
    exclude_exsiccatae_conflicts: bool = True
    require_lm3_bsym: bool = True
    min_kpt_conf_min: float = 0.75
    min_area_px: float = 5000.0
    min_basal_blade_length_mm: float = 8.0
    min_cauline_blade_length_mm: float = 6.0
    min_blade_cie_l_norm: float = 0.28
    # Simple / sub-lyrate blades (solidity >= 0.72 or non-bilaterally-dissected)
    # Coupled YOLO confidence: clean floor (0.42/0.50) + strict guard (0.65/0.75)
    # when outline archetype/symmetry is borderline (<0.83/<0.88) so damaged leaves never slip through.
    simple_min_det_conf: float = 0.42
    simple_min_seg_conf: float = 0.50
    simple_borderline_det_conf: float = 0.65
    simple_borderline_seg_conf: float = 0.75
    simple_require_archetypal: bool = True
    simple_min_archetype_score: float = 0.76
    simple_min_bilateral_dice: float = 0.82
    simple_max_abs_si_a: float = 0.20
    simple_min_used_frac: float = 0.92
    simple_max_curvature: float = 35.0
    # Dissected / pinnatisect blades (solidity < 0.72 and bilateral_lobe_symmetry == True)
    dissected_min_det_conf: float = 0.38
    dissected_min_seg_conf: float = 0.45
    dissected_min_bilateral_dice: float = 0.60
    dissected_max_abs_si_a: float = 0.34
    dissected_min_used_frac: float = 0.72
    dissected_max_curvature: float = 24.0
    # Geodesic root anchor confidence floor
    min_root_det_conf: float = 0.55


DEFAULT_HARD_FLOOR = ConservativeQualityFloor()

CONSERVATIVE_GATE_FLAG_TOKENS: frozenset[str] = frozenset({
    "UNCALIBRATED_RULER", "LOW_RESOLUTION_PX_MM", "LOW_OPTICAL_SHARPNESS",
    "NON_PRIMARY_DUPLICATE", "EXSICCATAE_TAXONOMIC_CONFLICT", "MISSING_LM3_SYMMETRY",
    "LOW_LM3_DET_CONF", "LOW_LM3_SEG_CONF", "LOW_LM3_LANDMARK_CONF",
    "NON_ARCHETYPAL_BLADE", "CONSERVATIVE_SYMMETRY_FAIL", "DARK_OXIDIZED_BLADE",
    "MICRO_AREA_FRAGMENT", "DEGRADED_OR_TATTERED_BLADE", "LINEAR_STEM_OR_TAPE_SLIVER",
})


def is_primary_nomenclatural_type(type_status: Any) -> bool:
    """Return True when `type_status` indicates a nomenclatural Type voucher."""
    s = str(type_status or "").strip().upper()
    return bool(s and any(tok in s for tok in _PRIMARY_TYPE_TOKENS))


def compute_sheet_sharpness_10ppm(
    img_bgr: Optional[np.ndarray],
    pixels_per_mm: Optional[float] = None,
    target_ppm: float = 10.0,
) -> Tuple[float, float]:
    """
    Compute `(sharp_raw, sharp_10ppm)` tile-P90 Laplacian focus variance on the
    central 70% sheet ROI. `sharp_10ppm` normalizes scan resolution to `10 px/mm`
    (~254 DPI) so out-of-focus cameras are caught consistently across herbaria.
    """
    if img_bgr is None or not isinstance(img_bgr, np.ndarray) or img_bgr.size == 0:
        return float("nan"), float("nan")
    gray = cv2.cvtColor(img_bgr, cv2.COLOR_BGR2GRAY) if img_bgr.ndim == 3 else img_bgr
    ch, cw = gray.shape[:2]
    if ch < 64 or cw < 64:
        return float("nan"), float("nan")
    roi = gray[int(ch * 0.15) : max(int(ch * 0.85), 1), int(cw * 0.15) : max(int(cw * 0.85), 1)]
    if roi.shape[0] < 32 or roi.shape[1] < 32:
        roi = gray

    def _tile_p90_lap(arr_u8: np.ndarray) -> float:
        lap = cv2.Laplacian(arr_u8, cv2.CV_32F)
        gvar = float(lap.var(dtype=np.float64))
        rh, rw = lap.shape[:2]
        if rh < 16 or rw < 16:
            return gvar
        ys = np.linspace(0, rh, 9, dtype=int)
        xs = np.linspace(0, rw, 9, dtype=int)
        tv = [
            float(lap[ys[i] : ys[i + 1], xs[j] : xs[j + 1]].var(dtype=np.float64))
            for i in range(8) for j in range(8)
            if ys[i + 1] > ys[i] and xs[j + 1] > xs[j]
        ]
        return float(max(gvar, float(np.percentile(tv, 90.0)))) if tv else gvar

    sharp_raw = _tile_p90_lap(roi)
    ppm = _finite_float(pixels_per_mm)
    if ppm is None or ppm <= 0.0:
        # Estimate rough px/mm from standard 295 x 420 mm herbarium sheet when uncalibrated
        ppm = float(max(ch, cw)) / 420.0
    sc = float(target_ppm) / max(ppm, 1.0)
    if abs(sc - 1.0) > 0.05 and 0.25 <= sc <= 2.5:
        interp = cv2.INTER_AREA if sc < 1.0 else cv2.INTER_CUBIC
        roi_n = cv2.resize(roi, (max(32, int(round(roi.shape[1] * sc))), max(32, int(round(roi.shape[0] * sc)))), interpolation=interp)
        sharp_10 = _tile_p90_lap(roi_n)
    else:
        sharp_10 = sharp_raw
    return round(sharp_raw, 2), round(sharp_10, 2)


def attach_lm3_leaf_quality_attrs(
    inst_obj: Any,
    det_conf: Optional[float],
    seg_conf: Optional[float],
    b_row: Optional[Mapping[str, Any]],
    g_row: Optional[Mapping[str, Any]],
    ori_ok: bool,
) -> None:
    """Attach native LM3 confidence, symmetry, and green-index attributes without faking missing rows."""
    has_bsym = b_row is not None and _finite_float(b_row["dice"]) is not None and _finite_float(b_row["si_a"]) is not None
    gi_used = _finite_float(g_row["used_frac"]) if (g_row is not None and "used_frac" in g_row.keys()) else None
    bs_sin = _finite_float(b_row["sinuosity"]) if (b_row is not None and "sinuosity" in b_row.keys()) else None
    kpt_min = _finite_float(b_row["kpt_conf_min"]) if (b_row is not None and "kpt_conf_min" in b_row.keys()) else None
    kpt_mean = _finite_float(b_row["kpt_conf_mean"]) if (b_row is not None and "kpt_conf_mean" in b_row.keys()) else None
    is_arch = (bool(int(b_row["is_archetypal"])) if (b_row is not None and "is_archetypal" in b_row.keys() and b_row["is_archetypal"] is not None) else None)

    inst_obj.det_conf = float(det_conf) if _finite_float(det_conf) is not None else np.nan
    inst_obj.seg_conf = float(seg_conf) if _finite_float(seg_conf) is not None else np.nan
    inst_obj.has_lm3_bsym = bool(has_bsym)
    inst_obj.is_archetypal = is_arch
    inst_obj.kpt_conf_min = float(kpt_min) if kpt_min is not None else np.nan
    inst_obj.kpt_conf_mean = float(kpt_mean) if kpt_mean is not None else np.nan
    # Never fabricate perfect dice=1.0 / gates_pass=True when bilateral_symmetry is missing
    inst_obj.bilateral_dice = float(_finite_float(b_row["dice"])) if has_bsym else 0.0  # type: ignore[index]
    inst_obj.si_a = float(_finite_float(b_row["si_a"])) if has_bsym else 1.0  # type: ignore[index]
    inst_obj.lm3_gates_pass = bool(b_row["gates_pass"]) if (has_bsym and b_row["gates_pass"] is not None) else (False if b_row is None else bool(ori_ok))  # type: ignore[index]
    inst_obj.lm3_used_frac = float(gi_used) if gi_used is not None else np.nan
    inst_obj.lm3_sinuosity = float(bs_sin) if bs_sin is not None else np.nan


def evaluate_conservative_leaf_hard_floor(
    *,
    is_calibrated_mm: Optional[bool] = None,
    pixels_per_mm: Optional[float] = None,
    sharpness_10ppm: Optional[float] = None,
    is_primary_duplicate: Optional[bool] = None,
    exsiccatae_taxonomic_conflict: Optional[bool] = None,
    type_status: Any = None,
    has_lm3_bsym: Optional[bool] = None,
    lm3_gates_pass: Optional[bool] = None,
    det_conf: Optional[float] = None,
    seg_conf: Optional[float] = None,
    kpt_conf_min: Optional[float] = None,
    kpt_conf_mean: Optional[float] = None,
    is_archetypal: Optional[bool] = None,
    archetype_score: Optional[float] = None,
    bilateral_dice: Optional[float] = None,
    si_a: Optional[float] = None,
    gi_used_frac: Optional[float] = None,
    lamina_curvature: Optional[float] = None,
    blade_cie_l_norm: Optional[float] = None,
    area_px: Optional[float] = None,
    blade_length_mm: Optional[float] = None,
    leaf_zone: Optional[str] = None,
    solidity: Optional[float] = None,
    aspect_ratio: Optional[float] = None,
    lateral_lobe_count: Optional[int] = None,
    sinus_indentation_ratio: Optional[float] = None,
    enclosed_void_frac: Optional[float] = None,
    is_crop_clipped: Optional[bool] = None,
    bilateral_lobe_symmetry: bool = False,
    floor: ConservativeQualityFloor = DEFAULT_HARD_FLOOR,
) -> List[str]:
    """
    Evaluate the Uniform Hard Floor on one leaf + sheet context.
    Returns a deduplicated list of failure reason tokens (`[]` when passing).
    Optional fields supplied as `None` / NaN are skipped safely so minimal unit
    tests remain deterministic while full LM3 records enforce every gate.
    """
    reasons: List[str] = []
    is_type = is_primary_nomenclatural_type(type_status)

    # 1. Sheet provenance & optical floor (primary Types exempt from scale/focus only)
    if floor.exclude_non_primary_duplicates and is_primary_duplicate is False:
        reasons.append("NON_PRIMARY_DUPLICATE")
    if floor.exclude_exsiccatae_conflicts and exsiccatae_taxonomic_conflict is True:
        reasons.append("EXSICCATAE_TAXONOMIC_CONFLICT")
    if not is_type:
        if floor.require_calibrated_mm and is_calibrated_mm is False:
            reasons.append("UNCALIBRATED_RULER")
        ppm = _finite_float(pixels_per_mm)
        if ppm is not None and ppm < floor.min_pixels_per_mm:
            reasons.append("LOW_RESOLUTION_PX_MM")
        sh10 = _finite_float(sharpness_10ppm)
        if sh10 is not None and sh10 < floor.min_sharpness_10ppm:
            reasons.append("LOW_OPTICAL_SHARPNESS")

    # 2. LM3 symmetry & pose integrity floor
    bd, sia = _finite_float(bilateral_dice), _finite_float(si_a)
    if floor.require_lm3_bsym and has_lm3_bsym is False:
        reasons.append("MISSING_LM3_SYMMETRY")
    if lm3_gates_pass is False:
        reasons.append("MISSING_LM3_SYMMETRY")
    kmin, kmean = _finite_float(kpt_conf_min), _finite_float(kpt_conf_mean)
    eff_kpt_min = (
        min(floor.min_kpt_conf_min, 0.50)
        if (kmean is not None and kmean >= 0.72 and bd is not None and bd >= 0.72)
        else floor.min_kpt_conf_min
    )
    if kmin is not None and kmin < eff_kpt_min:
        reasons.append("LOW_LM3_LANDMARK_CONF")

    # 3. Minimum physical/pixel size & extreme blackened-tissue guard (ExG NOT used -> anthocyanin-purple safe!)
    apx = _finite_float(area_px)
    if apx is not None and apx < floor.min_area_px:
        reasons.append("MICRO_AREA_FRAGMENT")
    blmm = _finite_float(blade_length_mm)
    if is_calibrated_mm is True and blmm is not None and blmm > 0.0:
        lz = str(leaf_zone or "basal").strip().lower()
        min_l = floor.min_cauline_blade_length_mm if lz == "cauline" else floor.min_basal_blade_length_mm
        if blmm < min_l:
            reasons.append("MICRO_BRACT_OR_FRAGMENT")
        elif blmm > 260.0:
            reasons.append("DEGRADED_OR_TATTERED_BLADE")
    lnorm = _finite_float(blade_cie_l_norm)
    if lnorm is not None and lnorm < floor.min_blade_cie_l_norm:
        reasons.append("DARK_OXIDIZED_BLADE")

    # 4. Dissection-aware solidity, sliver, YOLO confidence, archetype, symmetry, tape bleed, & curvature gates
    sol_v, ar_v = _finite_float(solidity), _finite_float(aspect_ratio)
    sir_v, evf_v = _finite_float(sinus_indentation_ratio), _finite_float(enclosed_void_frac)
    llc_v = int(lateral_lobe_count) if (lateral_lobe_count is not None and _finite_float(lateral_lobe_count) is not None) else None
    is_linear_sliver = bool(ar_v is not None and (ar_v > 12.0 or (ar_v > 6.5 and (llc_v is None or llc_v < 2) and not bilateral_lobe_symmetry)))
    if is_linear_sliver:
        reasons.append("LINEAR_STEM_OR_TAPE_SLIVER")
    no_lobe_sinus = bool(llc_v is not None and llc_v < 2 and (sir_v is None or sir_v < 0.25) and (evf_v is None or evf_v <= 0.005))
    has_dis_evidence = bool(
        (bilateral_lobe_symmetry and not no_lobe_sinus)
        or (llc_v is not None and llc_v >= 4)
        or (sir_v is not None and sir_v >= 0.35 and (llc_v is None or llc_v >= 2))
        or (evf_v is not None and evf_v > 0.005)
    )
    sol_floor = 0.12 if (has_dis_evidence and not is_linear_sliver) else 0.38
    if sol_v is not None and sol_v < sol_floor:
        reasons.append("DEGRADED_OR_TATTERED_BLADE")
    is_dis = bool(sol_v is not None and 0.12 <= sol_v < 0.72 and has_dis_evidence and not is_linear_sliver)
    dc, sc = _finite_float(det_conf), _finite_float(seg_conf)
    uf, curv = _finite_float(gi_used_frac), _finite_float(lamina_curvature)
    arch = _finite_float(archetype_score)

    if is_dis:
        if dc is not None and dc < floor.dissected_min_det_conf:
            reasons.append("LOW_LM3_DET_CONF")
        if sc is not None and sc < floor.dissected_min_seg_conf:
            reasons.append("LOW_LM3_SEG_CONF")
        if (bd is not None and bd < floor.dissected_min_bilateral_dice) or (sia is not None and abs(sia) > floor.dissected_max_abs_si_a):
            reasons.append("CONSERVATIVE_SYMMETRY_FAIL")
        if uf is not None and uf < floor.dissected_min_used_frac:
            reasons.append("PAPER_OR_TAPE_MASK_BLEED")
        if curv is not None and curv > floor.dissected_max_curvature:
            reasons.append("FOLDED_MIDVEIN_TRACE")
    else:
        natural_intact = bool(sc is not None and sc >= 0.70 and bd is not None and bd >= 0.72 and not bool(is_crop_clipped))
        is_borderline_outline = bool((arch is not None and arch < 0.83) or (bd is not None and bd < 0.88))
        is_crystal_outline = bool(arch is not None and arch >= 0.88 and bd is not None and bd >= 0.90)
        req_det = (
            floor.simple_borderline_det_conf if is_borderline_outline
            else (0.35 if (is_crystal_outline and sc is not None and sc >= 0.88) else floor.simple_min_det_conf)
        )
        req_seg = (
            (0.70 if (natural_intact and dc is not None and dc >= 0.70) else floor.simple_borderline_seg_conf)
            if is_borderline_outline
            else (0.45 if (is_crystal_outline and dc is not None and dc >= 0.85) else floor.simple_min_seg_conf)
        )
        if dc is not None and dc < req_det:
            reasons.append("LOW_LM3_DET_CONF")
        if sc is not None and sc < req_seg:
            reasons.append("LOW_LM3_SEG_CONF")
        eff_req_arch = False if natural_intact else floor.simple_require_archetypal
        eff_min_arch = min(floor.simple_min_archetype_score, 0.55) if natural_intact else floor.simple_min_archetype_score
        if (eff_req_arch and is_archetypal is False) or (arch is not None and arch < eff_min_arch):
            reasons.append("NON_ARCHETYPAL_BLADE")
        eff_min_bd = min(floor.simple_min_bilateral_dice, 0.72) if (natural_intact and (sia is None or abs(sia) <= floor.simple_max_abs_si_a)) else floor.simple_min_bilateral_dice
        if (bd is not None and bd < eff_min_bd) or (sia is not None and abs(sia) > floor.simple_max_abs_si_a):
            reasons.append("CONSERVATIVE_SYMMETRY_FAIL")
        if uf is not None and uf < floor.simple_min_used_frac:
            reasons.append("PAPER_OR_TAPE_MASK_BLEED")
        if curv is not None and (curv > floor.simple_max_curvature or (curv > 25.0 and ((bd is not None and bd < 0.88) or (sia is not None and abs(sia) > 0.20)))):
            reasons.append("FOLDED_MIDVEIN_TRACE")

    return list(dict.fromkeys(reasons))


def evaluate_sheet_inst_hard_floor(
    inst: Any,
    qc_ev: Mapping[str, Any],
    *,
    is_calibrated_mm: bool,
    pixels_per_mm: Optional[float],
    sharpness_10ppm: float,
    area_px: float,
    blade_length_mm: float,
    used_frac: Optional[float] = None,
    floor: ConservativeQualityFloor = DEFAULT_HARD_FLOOR,
) -> List[str]:
    """Convenience wrapper extracting native LM3 attributes from a `DetectedInstance`."""
    return evaluate_conservative_leaf_hard_floor(
        is_calibrated_mm=bool(is_calibrated_mm),
        pixels_per_mm=pixels_per_mm,
        sharpness_10ppm=sharpness_10ppm,
        has_lm3_bsym=getattr(inst, "has_lm3_bsym", None),
        lm3_gates_pass=bool(getattr(inst, "lm3_gates_pass", True)),
        det_conf=getattr(inst, "det_conf", None),
        seg_conf=getattr(inst, "seg_conf", None),
        kpt_conf_min=getattr(inst, "kpt_conf_min", None),
        kpt_conf_mean=_finite_float(getattr(inst, "kpt_conf_mean", None)),
        is_archetypal=getattr(inst, "is_archetypal", None),
        archetype_score=_finite_float(getattr(inst, "archetype_score", None)),
        bilateral_dice=_finite_float(getattr(inst, "bilateral_dice", None)),
        si_a=_finite_float(getattr(inst, "si_a", None)),
        gi_used_frac=used_frac,
        lamina_curvature=_finite_float(getattr(inst, "lamina_curvature", None)),
        blade_cie_l_norm=_finite_float(getattr(inst, "blade_cie_l_norm", None)),
        area_px=area_px,
        blade_length_mm=blade_length_mm,
        solidity=_finite_float(getattr(inst, "solidity", None)),
        aspect_ratio=_finite_float(getattr(inst, "aspect_ratio", None)),
        lateral_lobe_count=getattr(inst, "lateral_lobe_count", None),
        sinus_indentation_ratio=_finite_float(getattr(inst, "sinus_indentation_ratio", None)),
        enclosed_void_frac=_finite_float(getattr(inst, "enclosed_void_frac", qc_ev.get("enclosed_void_frac", None))),
        is_crop_clipped=bool((getattr(inst, "trim_meta", None) or {}).get("is_crop_clipped", getattr(inst, "is_crop_clipped", False))),
        bilateral_lobe_symmetry=bool(qc_ev.get("bilateral_lobe_symmetry", False)),
        floor=floor,
    )


__all__ = (
    "ConservativeQualityFloor", "DEFAULT_HARD_FLOOR", "CONSERVATIVE_GATE_FLAG_TOKENS",
    "is_primary_nomenclatural_type", "compute_sheet_sharpness_10ppm", "attach_lm3_leaf_quality_attrs",
    "evaluate_conservative_leaf_hard_floor", "evaluate_sheet_inst_hard_floor",
)
