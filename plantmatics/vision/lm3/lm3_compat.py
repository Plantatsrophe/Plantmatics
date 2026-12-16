#!/usr/bin/env python3
"""
===============================================================================
Script: lm3_compat.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline

Description:
    Optional dependency compatibility layer providing pure NumPy / OpenCV
    fallbacks for `sklearn.cluster.DBSCAN`, `leafmachine3` geometric helpers,
    31-keypoint dictionary normalization, CUDA provider detection, and ECT
    loading when running outside the dedicated `.venv_LM3` environment.
    When `leafmachine3` IS installed in the active interpreter, all calls
    delegate 100% unchanged to the canonical `leafmachine3` implementation.
===============================================================================
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys
import types
from typing import Any, Dict, Optional, Tuple, Union

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
LM3_PACKAGE_ROOT = PROJECT_ROOT / "LeafMachine3"
if LM3_PACKAGE_ROOT.is_dir() and str(LM3_PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(LM3_PACKAGE_ROOT))
_VENV_LM3_LIB = PROJECT_ROOT / ".venv_LM3" / "lib"

from plantmatics.vision.lm3.step02_lm3_compat_ect_metrics import (
    _fb_compute_ect, _fb_compute_measurements, _fb_ect_product_for,
    _fb_measure_petiole, _fb_render_leaf_products, _fb_render_radial_ect_overlay,
    _fb_tip_up_directions, _fb_visual_log, measure_lm3_white_peak_and_roughness,
)
from plantmatics.vision.lm3.step02_lm3_compat_geometry import (
    _FbOrientedLeaf,
    _fb_apply_affine,
    _fb_components,
    _fb_compute_orientation,
    _fb_crop_to_box,
    _fb_extract_contour,
    _fb_largest_component,
    _fb_length_width_from_box,
    _fb_mask_bbox,
    _fb_measure_leaf,
    _fb_oriented_affine,
    _fb_outer_polygons,
    _fb_polygon_mask,
    _fb_polygon_morphology,
    _fb_prepare_mask,
    _fb_resample_closed,
    _fb_rotate_image,
    _fb_signed_area,
)

try:
    from sklearn.cluster import DBSCAN as _SklearnDBSCAN  # type: ignore[import-untyped]
except ImportError:
    _SklearnDBSCAN = None

LM3_KEYPOINT_NAMES_31: Tuple[str, ...] = (
    "lamina_tip", "apex_1", "apex_2", "apex_3",
    "midvein_1", "midvein_2", "midvein_3", "midvein_4", "midvein_5",
    "midvein_6", "midvein_7", "midvein_8", "midvein_9", "midvein_10",
    "midvein_11", "midvein_12", "midvein_13", "midvein_14", "midvein_15",
    "base_1", "base_2", "base_3", "lamina_base",
    "petiole_1", "petiole_2", "petiole_3", "petiole_4", "petiole_5", "petiole_6",
    "width_1", "width_2",
)

_LM3_CANONICAL_TO_NATIVE_KPT_MAP: Dict[str, str] = {
    "lamina_tip": "lamina_tip",
    "apex_1": "apex_left",
    "apex_2": "apex_center",
    "apex_3": "apex_right",
    **{f"midvein_{i}": f"midvein_{i - 1}" for i in range(1, 16)},
    "base_1": "base_left",
    "base_2": "base_center",
    "base_3": "base_right",
    "lamina_base": "lamina_base",
    **{f"petiole_{i}": f"petiole_{i - 1}" for i in range(1, 6)},
    "petiole_6": "petiole_tip",
    "width_1": "width_left",
    "width_2": "width_right",
}


class _NumpyDBSCAN:
    """Exact 2D/ND Euclidean DBSCAN fallback matching `sklearn.cluster.DBSCAN(eps, min_samples).fit(X)`."""

    def __init__(self, eps: float = 0.5, min_samples: int = 5, **_kwargs: Any) -> None:
        self.eps = float(eps)
        self.min_samples = int(min_samples)
        self.labels_: np.ndarray = np.empty(0, dtype=np.int64)

    def fit(self, X: Any) -> "_NumpyDBSCAN":
        arr = np.asarray(X, dtype=np.float64)
        if arr.ndim == 1:
            arr = arr.reshape(-1, 1)
        n = int(arr.shape[0])
        if n == 0:
            self.labels_ = np.empty(0, dtype=np.int64)
            return self
        diff = arr[:, None, :] - arr[None, :, :]
        dist_mat = np.sqrt(np.sum(diff * diff, axis=-1))
        neighbors = [np.where(dist_mat[i] <= self.eps)[0] for i in range(n)]
        is_core = np.array([len(nb) >= self.min_samples for nb in neighbors], dtype=bool)
        labels = np.full(n, -1, dtype=np.int64)
        visited = np.zeros(n, dtype=bool)
        cluster_id = 0
        for i in range(n):
            if visited[i]:
                continue
            visited[i] = True
            if not is_core[i]:
                continue
            labels[i] = cluster_id
            queue = list(int(x) for x in neighbors[i] if int(x) != i)
            queued_set = set(queue)
            idx = 0
            while idx < len(queue):
                q = queue[idx]
                idx += 1
                if not visited[q]:
                    visited[q] = True
                    if is_core[q]:
                        for nb_pt in neighbors[q]:
                            nb_int = int(nb_pt)
                            if nb_int not in queued_set and labels[nb_int] == -1:
                                queue.append(nb_int)
                                queued_set.add(nb_int)
                if labels[q] == -1:
                    labels[q] = cluster_id
            cluster_id += 1
        self.labels_ = labels
        return self


DBSCAN = _SklearnDBSCAN if _SklearnDBSCAN is not None else _NumpyDBSCAN


def _register_virtual_leafmachine3_modules() -> None:
    """Register fallback `leafmachine3.*` submodules in `sys.modules` ONLY when `leafmachine3` is absent."""
    try:
        if importlib.util.find_spec("leafmachine3") is not None:
            return
    except Exception:
        pass
    if "leafmachine3" in sys.modules:
        return

    def _mk_pkg(name: str) -> types.ModuleType:
        m = types.ModuleType(name)
        m.__path__ = []  # type: ignore[attr-defined]
        sys.modules[name] = m
        return m

    def _mk_mod(parent: types.ModuleType, attr: str, full_name: str, **attrs: Any) -> types.ModuleType:
        m = types.ModuleType(full_name)
        for k, v in attrs.items():
            setattr(m, k, v)
        sys.modules[full_name] = m
        setattr(parent, attr, m)
        return m

    root_pkg = _mk_pkg("leafmachine3")
    core_pkg = _mk_pkg("leafmachine3.core")
    inf_pkg = _mk_pkg("leafmachine3.inference")
    rep_pkg = _mk_pkg("leafmachine3.reporting")
    root_pkg.core, root_pkg.inference, root_pkg.reporting = core_pkg, inf_pkg, rep_pkg  # type: ignore[attr-defined]
    _mk_mod(core_pkg, "leaf_outline", "leafmachine3.core.leaf_outline", extract_contour=_fb_extract_contour)
    _mk_mod(core_pkg, "momocs_prep", "leafmachine3.core.momocs_prep", prepare_mask=_fb_prepare_mask, resample_closed=_fb_resample_closed, signed_area=_fb_signed_area)
    _mk_mod(core_pkg, "morphometrics", "leafmachine3.core.morphometrics", polygon_morphology=_fb_polygon_morphology)
    _mk_mod(core_pkg, "orientation", "leafmachine3.core.orientation", compute_orientation=_fb_compute_orientation, length_width_from_box=_fb_length_width_from_box)
    _mk_mod(core_pkg, "imaging", "leafmachine3.core.imaging", polygon_mask=_fb_polygon_mask, mask_bbox=_fb_mask_bbox, crop_to_box=_fb_crop_to_box, rotate_image=_fb_rotate_image)
    _mk_mod(core_pkg, "bilateral", "leafmachine3.core.bilateral", OrientedLeaf=_FbOrientedLeaf, oriented_affine=_fb_oriented_affine, apply_affine=_fb_apply_affine, measure_leaf=_fb_measure_leaf)
    _mk_mod(core_pkg, "ect_compute", "leafmachine3.core.ect_compute", ect_product_for=_fb_ect_product_for, compute_ect=_fb_compute_ect, tip_up_directions=_fb_tip_up_directions)
    _mk_mod(core_pkg, "petiole", "leafmachine3.core.petiole", measure_petiole=_fb_measure_petiole)
    _mk_mod(core_pkg, "landmark_metrics", "leafmachine3.core.landmark_metrics", compute_measurements=_fb_compute_measurements)
    _mk_mod(inf_pkg, "leaf_segmenter", "leafmachine3.inference.leaf_segmenter", _components=_fb_components, _largest_component=_fb_largest_component, _outer_polygons=_fb_outer_polygons)
    _mk_mod(rep_pkg, "leaf_products", "leafmachine3.reporting.leaf_products", render_leaf_products=_fb_render_leaf_products)
    _mk_mod(rep_pkg, "ect_viz", "leafmachine3.reporting.ect_viz", visual_log=_fb_visual_log, render_radial_ect_overlay=_fb_render_radial_ect_overlay)


_register_virtual_leafmachine3_modules()


def _ensure_ect_module_loaded() -> None:
    """Ensure `ect` is importable across `.venv` and `.venv_LM3` site-packages."""
    if "ect" in sys.modules:
        return
    try:
        import ect as _ect_probe  # noqa: F401
        return
    except ImportError:
        pass
    if not _VENV_LM3_LIB.is_dir():
        return
    for _ect_init in sorted(_VENV_LM3_LIB.glob("python*/site-packages/ect/__init__.py")):
        if _ect_init.is_file():
            try:
                import numba as _numba_probe  # noqa: F401
            except ImportError:
                _nm = types.ModuleType("numba")
                _nm.prange = range  # type: ignore[attr-defined]
                _nm.njit = lambda *a, **kw: (a[0] if (a and callable(a[0])) else (lambda f: f))  # type: ignore[attr-defined]
                _nt = types.ModuleType("numba.typed")
                _nt.List = list  # type: ignore[attr-defined]
                _nm.typed = _nt  # type: ignore[attr-defined]
                sys.modules["numba"], sys.modules["numba.typed"] = _nm, _nt
            _sp = importlib.util.spec_from_file_location("ect", str(_ect_init), submodule_search_locations=[str(_ect_init.parent)])
            if _sp is not None and _sp.loader is not None:
                _em = importlib.util.module_from_spec(_sp)
                sys.modules["ect"] = _em
                try:
                    _sp.loader.exec_module(_em)
                except Exception:
                    sys.modules.pop("ect", None)
            break


def torch_cuda_available() -> bool:
    """Detect whether CUDA acceleration is available via ONNX Runtime, PyTorch, or `/dev/nvidia0`."""
    try:
        import onnxruntime as ort  # type: ignore[import-untyped]
        if "CUDAExecutionProvider" in ort.get_available_providers():
            return True
    except Exception:
        pass
    try:
        import torch  # type: ignore[import-untyped]
        if bool(torch.cuda.is_available()):
            return True
    except Exception:
        pass
    return Path("/dev/nvidia0").exists()


def normalize_lm3_keypoints_dict(
    keypoints_31: Optional[Union[Dict[str, Tuple[float, float, float]], np.ndarray]],
    offset_xy: Tuple[float, float] = (0.0, 0.0),
) -> Dict[str, Tuple[float, float, float]]:
    """Normalize a 31-keypoint dict or `(31, 3)` array across 1-based and 0-based LM3 keypoint names."""
    ox, oy = float(offset_xy[0]), float(offset_xy[1])
    out: Dict[str, Tuple[float, float, float]] = {}
    if keypoints_31 is None:
        return out
    if isinstance(keypoints_31, dict):
        for k, val in keypoints_31.items():
            if not isinstance(val, (tuple, list, np.ndarray)) or len(val) < 2:
                continue
            out[str(k)] = (float(val[0]) - ox, float(val[1]) - oy, float(val[2]) if len(val) >= 3 else 1.0)
        src_kpts = dict(out)
        if "midvein_0" not in src_kpts and "midvein_1" in src_kpts:
            for i in range(1, 16):
                if f"midvein_{i}" in src_kpts:
                    out[f"midvein_{i - 1}"] = src_kpts[f"midvein_{i}"]
        elif "midvein_0" in src_kpts and "midvein_15" not in src_kpts:
            for i in range(1, 16):
                if f"midvein_{i - 1}" in src_kpts and f"midvein_{i}" not in src_kpts:
                    out[f"midvein_{i}"] = src_kpts[f"midvein_{i - 1}"]
        if "petiole_0" not in src_kpts and "petiole_1" in src_kpts:
            for i in range(1, 6):
                if f"petiole_{i}" in src_kpts:
                    out[f"petiole_{i - 1}"] = src_kpts[f"petiole_{i}"]
            if "petiole_6" in src_kpts:
                out["petiole_tip"] = src_kpts["petiole_6"]
            elif "petiole_5" in src_kpts and "petiole_tip" not in src_kpts:
                out["petiole_tip"] = src_kpts["petiole_5"]
        elif "petiole_0" in src_kpts and "petiole_6" not in src_kpts:
            for i in range(1, 6):
                if f"petiole_{i - 1}" in src_kpts and f"petiole_{i}" not in src_kpts:
                    out[f"petiole_{i}"] = src_kpts[f"petiole_{i - 1}"]
            if "petiole_tip" in src_kpts and "petiole_6" not in src_kpts:
                out["petiole_6"] = src_kpts["petiole_tip"]
        for ck, nk in (
            ("lamina_tip", "apex_center"), ("apex_2", "apex_center"), ("apex_1", "apex_left"), ("apex_3", "apex_right"),
            ("lamina_base", "base_center"), ("base_2", "base_center"), ("base_1", "base_left"), ("base_3", "base_right"),
            ("petiole_6", "petiole_tip"), ("width_1", "width_left"), ("width_2", "width_right"),
        ):
            if ck in src_kpts and nk not in out:
                out[nk] = src_kpts[ck]
            if nk in src_kpts and ck not in out:
                out[ck] = src_kpts[nk]
        if "lamina_tip" in out and "apex_2" not in out:
            out["apex_2"] = out["lamina_tip"]
        if "lamina_base" in out and "base_2" not in out:
            out["base_2"] = out["lamina_base"]
        return out

    arr = np.asarray(keypoints_31, dtype=np.float64)
    if arr.ndim == 2 and arr.shape[0] >= 2 and arr.shape[1] >= 2:
        c22 = float(arr[22, 2]) if (arr.shape[0] > 22 and arr.shape[1] >= 3) else 0.0
        c4 = float(arr[4, 2]) if (arr.shape[0] > 4 and arr.shape[1] >= 3) else 0.0
        if arr.shape[0] >= 23 and c22 > 0.0 and c4 > 0.0:
            for idx, canon_k in enumerate(LM3_KEYPOINT_NAMES_31):
                if idx >= arr.shape[0]:
                    break
                pt = (float(arr[idx, 0]) - ox, float(arr[idx, 1]) - oy, float(arr[idx, 2]) if arr.shape[1] >= 3 else 1.0)
                out[canon_k] = pt
                nk = _LM3_CANONICAL_TO_NATIVE_KPT_MAP.get(canon_k)
                if nk:
                    out[nk] = pt
        else:
            vx0, vy0 = float(arr[0, 0]) - ox, float(arr[0, 1]) - oy
            out["lamina_tip"] = (vx0, vy0, float(arr[0, 2]) if arr.shape[1] >= 3 else 1.0)
            out["lamina_base"] = (float(arr[1, 0]) - ox, float(arr[1, 1]) - oy, float(arr[1, 2]) if arr.shape[1] >= 3 else 1.0)
            for p_i in range(min(6, max(0, arr.shape[0] - 2))):
                r_i = 2 + p_i
                pt_p = (float(arr[r_i, 0]) - ox, float(arr[r_i, 1]) - oy, float(arr[r_i, 2]) if arr.shape[1] >= 3 else 1.0)
                out[f"petiole_{p_i + 1}"] = pt_p
                nk_p = _LM3_CANONICAL_TO_NATIVE_KPT_MAP.get(f"petiole_{p_i + 1}")
                if nk_p:
                    out[nk_p] = pt_p
            mv_rows = arr[8:] if arr.shape[0] > 8 else np.empty((0, arr.shape[1]))
            if len(mv_rows) > 0:
                idxs = np.linspace(0, len(mv_rows) - 1, min(15, len(mv_rows))).round().astype(int)
                for m_i, r_idx in enumerate(idxs):
                    out[f"midvein_{m_i}"] = (float(mv_rows[r_idx, 0]) - ox, float(mv_rows[r_idx, 1]) - oy, float(mv_rows[r_idx, 2]) if arr.shape[1] >= 3 else 1.0)
            if "midvein_0" in out and "midvein_14" in out:
                if math.hypot(out["midvein_0"][0] - vx0, out["midvein_0"][1] - vy0) > math.hypot(out["midvein_14"][0] - vx0, out["midvein_14"][1] - vy0):
                    rev_mv = [out[f"midvein_{i}"] for i in range(14, -1, -1) if f"midvein_{i}" in out]
                    for i, val in enumerate(rev_mv):
                        out[f"midvein_{i}"] = val
                out["midvein_15"] = out["midvein_14"]
    return out


def compute_leaf_ect_descriptor(
    mask: np.ndarray, num_dirs: Union[int, str, Path, None] = 360, num_thresh: int = 32,
    output_path: Optional[Union[str, Path]] = None, already_oriented: bool = True, **_kwargs: Any,
) -> Optional[np.ndarray]:
    """Compute tip-up rolled `num_thresh x num_dirs` ECT matrix via `leafmachine3.core.ect_compute`."""
    _ = already_oriented
    if mask is None or mask.size == 0 or int(np.count_nonzero(mask)) == 0:
        return None
    if isinstance(num_dirs, (str, Path)) or num_dirs is None:
        output_path = num_dirs if (output_path is None and isinstance(num_dirs, (str, Path))) else output_path
        eff_dirs = 360
    else:
        eff_dirs = int(num_dirs)
    eff_thresh = int(num_thresh)
    _ensure_ect_module_loaded()
    from leafmachine3.core import ect_compute

    u8 = ((mask > 0).astype(np.uint8)) * 255
    ext_cnts, _ = cv2.findContours(u8, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
    valid_islands = [c.reshape(-1, 2).astype(np.float64) for c in ext_cnts if len(c) >= 3 and cv2.contourArea(c) >= 8.0]
    res = None
    if len(valid_islands) > 1:
        try:
            from ect import ECT, EmbeddedGraph

            g = EmbeddedGraph()
            for cyc in valid_islands:
                g.add_cycle(cyc)
            g.center_coordinates(center_type="bounding_box")
            g.scale_coordinates(1.0)
            calc = ECT(num_dirs=eff_dirs, thresholds=np.linspace(-1.0, 1.0, eff_thresh), bound_radius=1.0).calculate(g)
            ect_raw = np.asarray(calc.T, dtype=np.float32)
            thetas = np.asarray(calc.directions.thetas, dtype=np.float32)
            ect_mat = np.asarray(ect_compute.tip_up_directions(ect_raw, thetas)[0], dtype=np.float32)
            if ect_mat.shape != (eff_thresh, eff_dirs):
                ect_mat = cv2.resize(ect_mat, (eff_dirs, eff_thresh), interpolation=cv2.INTER_LINEAR).astype(np.float32)
            if output_path is not None:
                Path(output_path).parent.mkdir(parents=True, exist_ok=True)
                np.save(str(output_path), ect_mat)
            return ect_mat
        except Exception:
            res = _fb_compute_ect(u8, num_dirs=eff_dirs, bound_radius=1.0, want_simple=False, num_thresh=eff_thresh)
    if res is None:
        try:
            res = ect_compute.compute_ect(u8, num_dirs=eff_dirs, bound_radius=1.0, want_simple=False)
        except Exception:
            res = _fb_compute_ect(u8, num_dirs=eff_dirs, bound_radius=1.0, want_simple=False, num_thresh=eff_thresh)
    if res is None or getattr(res, "ect_matrix", None) is None:
        return None
    ect_raw = np.asarray(res.ect_matrix, dtype=np.float32)
    thetas = getattr(res, "thetas", None)
    ect_mat = np.asarray(ect_compute.tip_up_directions(ect_raw, thetas)[0], dtype=np.float32) if (thetas is not None and len(thetas) == ect_raw.shape[1]) else ect_raw
    if ect_mat.shape != (eff_thresh, eff_dirs):
        ect_mat = cv2.resize(ect_mat, (eff_dirs, eff_thresh), interpolation=cv2.INTER_LINEAR).astype(np.float32)
    if output_path is not None:
        out_p = Path(output_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        np.save(str(out_p), ect_mat)
    return ect_mat


from leafmachine3.core.bilateral import OrientedLeaf, apply_affine, measure_leaf, oriented_affine  # noqa: E402
from leafmachine3.core.ect_compute import compute_ect, ect_product_for, tip_up_directions  # noqa: E402
from leafmachine3.core.imaging import crop_to_box, mask_bbox, polygon_mask, rotate_image  # noqa: E402
from leafmachine3.core.landmark_metrics import compute_measurements  # noqa: E402
from leafmachine3.core.leaf_outline import extract_contour  # noqa: E402
from leafmachine3.core.momocs_prep import resample_closed, signed_area as momocs_signed_area  # noqa: E402
from leafmachine3.core.morphometrics import polygon_morphology  # noqa: E402
from leafmachine3.core.orientation import compute_orientation, length_width_from_box  # noqa: E402
from leafmachine3.core.petiole import measure_petiole  # noqa: E402
from leafmachine3.inference.leaf_segmenter import _components, _largest_component, _outer_polygons  # noqa: E402
from leafmachine3.reporting.ect_viz import render_radial_ect_overlay, visual_log  # noqa: E402
from leafmachine3.reporting.leaf_products import render_leaf_products  # noqa: E402
