#!/usr/bin/env python3
"""
===============================================================================
Module: step02_lm3_native_runner.py
Project: Plantmatics: Integrative Taxonomic Delimitation Pipeline
Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)

Description:
    Phase 2A native LeafMachine3 execution runner. Stages active curated voucher
    images as symlinks (with hard-link fallback when distinct catalogNumbers
    reference the same file), synthesizes `LM3_settings.plantmatics.yaml` from
    `LeafMachine3/LM3_settings.yaml` with zero custom ML threshold gates, sets
    `LD_LIBRARY_PATH` and `LM3_MODELS_DIR` for `.venv_LM3` CUDA execution, and
    invokes `leafmachine3.machine3` directly.
===============================================================================
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import copy
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import yaml

from plantmatics.core.config.config import PROJECT_ROOT, resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.vision.lm3.configure_leafmachine3 import load_native_lm3_config
from plantmatics.vision.lm3.step02_multi_image_merge import stage_supplemental_voucher_images

logger = logging.getLogger("SegmentAndExtract")

SUPPORTED_LM3_IMAGE_EXTS: Tuple[str, ...] = (".webp", ".jpg", ".jpeg", ".png", ".tif", ".tiff", ".bmp")


def sanitize_voucher_stem(catalog_number: str, used_stems: Optional[Set[str]] = None) -> str:
    """Build a unique filesystem-safe stem for `catalog_number` free of `__` delimiters."""
    raw = str(catalog_number or "").strip()
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw)
    slug = re.sub(r"__+", "_", slug).strip("._") or "voucher"
    if used_stems is not None:
        if slug in used_stems:
            digest = hashlib.md5(raw.encode("utf-8")).hexdigest()[:6]
            slug = f"{slug}_{digest}"
        used_stems.add(slug)
    return slug


def resolve_voucher_image_path(
    raw_image_path: Any,
    catalog_number: str,
    project_root: Path = PROJECT_ROOT,
    output_dir: Optional[Path] = None,
) -> Optional[Path]:
    """Resolve a voucher image file across absolute, workspace-relative, and `raw_vouchers/` paths."""
    s = str(raw_image_path or "").strip()
    candidates: List[Path] = []
    if s and s.lower() not in {"nan", "none", "na"}:
        p = Path(s)
        candidates.append(p if p.is_absolute() else (project_root / p))
        if not p.is_absolute() and output_dir is not None:
            candidates.append(output_dir / p)
        for base_cand in list(candidates):
            if not base_cand.exists():
                for ext in SUPPORTED_LM3_IMAGE_EXTS:
                    candidates.append(base_cand.with_suffix(ext))
    cat = str(catalog_number or "").strip()
    if cat:
        roots = [project_root / "data" / "raw_vouchers"]
        if output_dir is not None:
            roots.insert(0, output_dir / "raw_vouchers")
        for r_dir in roots:
            for ext in SUPPORTED_LM3_IMAGE_EXTS:
                candidates.append(r_dir / f"{cat}{ext}")
    for cand in candidates:
        if cand.is_file():
            try:
                if cand.stat().st_size > 0:
                    return cand.resolve()
            except OSError:
                continue
    return None


def stage_voucher_inputs_for_lm3(
    voucher_rows: Sequence[Dict[str, Any]],
    lm3_work_root: Path,
    project_root: Path = PROJECT_ROOT,
    output_dir: Optional[Path] = None,
    prune_unlisted: bool = False,
) -> Tuple[Path, Dict[str, Dict[str, str]], List[Dict[str, Any]]]:
    """
    Stage input voucher images inside `<lm3_work_root>/input_vouchers/` and persist
    `stem_to_catalog.json`. Uses POSIX symlinks for unique target paths and zero-copy
    hard links when multiple `catalogNumber` rows share the same underlying image file
    (preventing `ImageIngestor._scan` `Path.resolve()` deduplication).
    """
    lm3_work_root.mkdir(parents=True, exist_ok=True)
    input_dir = lm3_work_root / "input_vouchers"
    input_dir.mkdir(parents=True, exist_ok=True)
    stem_map_path = lm3_work_root / "stem_to_catalog.json"

    prior_cat_to_stem: Dict[str, str] = {}
    full_stem_map: Dict[str, Dict[str, str]] = {}
    if not prune_unlisted and stem_map_path.is_file():
        try:
            loaded = json.loads(stem_map_path.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                for st_k, meta_v in loaded.items():
                    if isinstance(meta_v, dict) and meta_v.get("catalogNumber"):
                        c_k = str(meta_v["catalogNumber"]).strip()
                        prior_cat_to_stem[c_k] = str(st_k)
                        full_stem_map[str(st_k)] = {str(k): str(v) for k, v in meta_v.items()}
        except Exception:
            pass

    if prune_unlisted:
        for entry in list(input_dir.iterdir()):
            if entry.is_symlink() or entry.is_file():
                entry.unlink(missing_ok=True)

    used_stems: Set[str] = set(full_stem_map.keys())
    seen_real_targets: Set[str] = set()
    if not prune_unlisted:
        for existing in input_dir.iterdir():
            if existing.is_file():
                try:
                    seen_real_targets.add(str(existing.resolve()))
                except OSError:
                    pass

    active_stem_map: Dict[str, Dict[str, str]] = {}
    pre_failures: List[Dict[str, Any]] = []

    parsed_rows = [
        (
            str(row.get("catalogNumber", "")).strip(),
            row.get("image_path", ""),
            str(row.get("scientificName", row.get("species_standardized", row.get("species_raw", ""))) or "").strip(),
        )
        for row in voucher_rows
        if str(row.get("catalogNumber", "")).strip()
    ]
    n_lk_w = min(resolve_max_workers(cap=32), len(parsed_rows)) if len(parsed_rows) >= 8 else 1
    if n_lk_w > 1:
        with ThreadPoolExecutor(max_workers=n_lk_w) as pool:
            resolved_imgs = list(pool.map(
                lambda it: resolve_voucher_image_path(it[1], it[0], project_root=project_root, output_dir=output_dir),
                parsed_rows,
            ))
    else:
        resolved_imgs = [
            resolve_voucher_image_path(raw_img, cat, project_root=project_root, output_dir=output_dir)
            for cat, raw_img, _ in parsed_rows
        ]
    for (cat, raw_img, taxon), resolved_img in zip(parsed_rows, resolved_imgs):
        if resolved_img is None:
            pre_failures.append({
                "catalogNumber": cat,
                "image_path": str(raw_img or ""),
                "failure_reason": "IMAGE_NOT_FOUND",
                "details": f"Voucher image missing or empty on disk: {raw_img}",
            })
            continue

        stem = prior_cat_to_stem.get(cat) or sanitize_voucher_stem(cat, used_stems)
        ext = resolved_img.suffix.lower()
        if ext not in SUPPORTED_LM3_IMAGE_EXTS:
            ext = ".jpg"
        dst_link = input_dir / f"{stem}{ext}"
        target_key = str(resolved_img)

        need_create = True
        if dst_link.is_symlink() or dst_link.exists():
            try:
                if dst_link.exists() and dst_link.stat().st_ino == resolved_img.stat().st_ino:
                    need_create = False
                elif dst_link.is_symlink() and dst_link.resolve() == resolved_img and target_key not in seen_real_targets:
                    need_create = False
            except OSError:
                need_create = True
            if need_create:
                dst_link.unlink(missing_ok=True)

        if need_create:
            if target_key not in seen_real_targets:
                dst_link.symlink_to(resolved_img)
                seen_real_targets.add(target_key)
            else:
                try:
                    os.link(resolved_img, dst_link)
                except OSError:
                    shutil.copy2(resolved_img, dst_link)

        meta_entry = {
            "catalogNumber": cat,
            "image_path": str(resolved_img),
            "staged_path": str(dst_link),
            "taxon": taxon,
        }
        active_stem_map[stem] = meta_entry
        full_stem_map[stem] = meta_entry
        stage_supplemental_voucher_images(cat, stem, resolved_img, taxon, input_dir, seen_real_targets, active_stem_map, full_stem_map, used_stems, SUPPORTED_LM3_IMAGE_EXTS)

    atomic_write_text(stem_map_path, json.dumps(full_stem_map, indent=2, sort_keys=True))
    return input_dir, active_stem_map, pre_failures


def write_plantmatics_lm3_settings_yaml(
    lm3_work_root: Path,
    input_dir: Path,
    *,
    run_name: str = "plantmatics",
    device: str = "cuda",
    overwrite: bool = False,
    include_partial: bool = False,
    use_cf_predicted_by_mp: bool = False,
    ect_enabled: bool = True,
    ect_num_dirs: int = 360,
    threads: Optional[int] = None,
    vram_per_worker_mb: Optional[int] = None,
    mock_mode: bool = False,
    base_settings_path: Optional[Path] = None,
) -> Path:
    """
    Synthesize `<lm3_work_root>/LM3_settings.plantmatics.yaml` directly from
    `LeafMachine3/LM3_settings.yaml`. Preserves 100% of native LeafMachine3 ML
    and geometric stage parameters while disabling redundant bulk plot renders.
    """
    cfg = copy.deepcopy(load_native_lm3_config(base_settings_path))
    lm3_work_root.mkdir(parents=True, exist_ok=True)

    proj = cfg.setdefault("project", {})
    proj["run_name"] = str(run_name)
    proj["input"] = {
        "dirs": [str(input_dir.resolve())],
        "recursive": False,
        "image_extensions": list(SUPPORTED_LM3_IMAGE_EXTS),
    }
    proj["output"] = {"dir": str(lm3_work_root.resolve()), "tmp_dir": "auto"}
    proj["run_mode"] = {
        "overwrite": bool(overwrite),
        "restart": ["all"] if overwrite else [],
        "fail_fast": False,
    }

    comp = cfg.setdefault("compute", {})
    comp["devices"] = "cpu" if str(device).strip().lower() == "cpu" else "auto"
    comp["mock"] = bool(mock_mode)
    comp.setdefault("onnxruntime", {})["allow_cpu_fallback"] = True
    env_vram = os.environ.get("PLANTMATICS_LM3_VRAM_PER_WORKER_MB", "").strip() or os.environ.get("PLANTMATICS_LM3_VRAM_PER_WORKER_MB", "").strip()
    eff_vram = int(vram_per_worker_mb) if (vram_per_worker_mb is not None and int(vram_per_worker_mb) > 0) else (int(env_vram) if env_vram.isdigit() and int(env_vram) > 0 else None)
    if eff_vram is not None:
        comp.setdefault("vram", {})["per_worker_mb"] = eff_vram
    env_lm3_w = os.environ.get("PLANTMATICS_LM3_WORKERS", "").strip()
    lm3_cap = max(1, min(int(env_lm3_w), 32)) if env_lm3_w.isdigit() and int(env_lm3_w) > 0 else 32
    eff_t = max(1, min(int(threads), lm3_cap)) if (threads is not None and int(threads) > 0) else resolve_max_workers(cap=lm3_cap)
    comp.setdefault("workers", {})["default"] = eff_t

    mods = cfg.setdefault("modules", {})
    mods.setdefault("leaf_segmenter", {})["include_partial"] = bool(include_partial)
    lm_det = mods.setdefault("landmark_detector", {})
    lm_det["include_partial"] = bool(include_partial)
    lm_det["source_classes"] = ["Leaf_WHOLE", "Leaf_PARTIAL"] if include_partial else ["Leaf_WHOLE"]
    mods.setdefault("ruler_cf", {})["use_CF_predicted_by_MP"] = bool(use_cf_predicted_by_mp)
    mods.setdefault("bilateral_symmetry", {})["qc_images"] = "none"
    mods.setdefault("green_index", {}).update({
        "enabled": True,
        "white_peak_check": True,
        "write_overlay": False,
    })
    mods.setdefault("ect", {}).update({
        "enabled": bool(ect_enabled),
        "include_petiole": False,
        "include_holes": False,
        "num_dirs": max(8, int(ect_num_dirs)),
        "radial_viz": False,
        "cartesian_viz": False,
        "radial_overlay_viz": False,
    })
    mods.setdefault("momocs", {}).update({
        "enabled": True,
        "include_petiole": False,
        "oriented": True,
        "write_fac_csv": False,
        "write_momit_json": True,
    })

    rep = cfg.setdefault("report", {})
    for ov_k in (
        "overlay",
        "overlay_landmarks",
        "overlay_petiole",
        "overlay_specimen",
        "overlay_ruler_lattice",
        "overlay_fieldprism",
    ):
        rep.setdefault(ov_k, {})["enabled"] = False
    masks_rep = rep.setdefault("masks", {})
    for mk in (
        "Binary_Masks_Full_Image",
        "RGB_Masks_Full_Image",
        "Binary_Masks",
        "RGB_Masks",
        "Binary_Masks__Specimen",
        "RGB_Masks__Specimen",
        "Binary_Masks__Specimen_Inverse",
        "RGB_Masks__Specimen_Inverse",
        "Binary_Masks__Specimen_PaperCleaned",
        "RGB_Masks__Specimen_PaperCleaned",
        "Binary_Masks__Specimen_PaperCleaned_Inverse",
        "RGB_Masks__Specimen_PaperCleaned_Inverse",
    ):
        masks_rep[mk] = False
    rep.setdefault("crops", {})["enabled"] = False
    rep["leaf_products"] = {
        "enabled": True,
        "original": False,
        "oriented": True,
        "background": "black",
        "fit_pad": 0,
        "hole_rgb_color": [10, 10, 10],
        "products": {
            "bbox": False,
            "lamina_mask": True,
            "lamina_petiole_mask": False,
            "lamina_holes_mask": True,
            "lamina_petiole_holes_mask": False,
            "lamina_rgb": True,
            "lamina_petiole_rgb": False,
            "lamina_holes_rgb": False,
        },
    }
    rep.setdefault("data", {})["enabled"] = False

    out_yaml = lm3_work_root / "LM3_settings.plantmatics.yaml"
    atomic_write_text(out_yaml, yaml.safe_dump(cfg, sort_keys=False))
    return out_yaml


def resolve_lm3_python_executable(project_root: Path = PROJECT_ROOT) -> Path:
    """Resolve the dedicated `.venv_LM3` Python interpreter (falling back to `sys.executable`)."""
    for cand in (
        project_root / ".venv_LM3" / "bin" / "python",
        project_root / "LeafMachine3" / ".venv" / "bin" / "python",
    ):
        if cand.is_file() and os.access(cand, os.X_OK):
            return cand
    return Path(sys.executable)


def build_lm3_subprocess_env(project_root: Path = PROJECT_ROOT) -> Dict[str, str]:
    """Build subprocess environment with `LeafMachine3`, `LM3_MODELS_DIR`, and NVIDIA CUDA libs."""
    env = dict(os.environ)
    lm3_pkg_root = (project_root / "LeafMachine3").resolve()
    if lm3_pkg_root.is_dir():
        cur_pp = env.get("PYTHONPATH", "")
        pp_parts = [p for p in cur_pp.split(os.pathsep) if p]
        if str(lm3_pkg_root) not in pp_parts:
            env["PYTHONPATH"] = os.pathsep.join([str(lm3_pkg_root), *pp_parts])
        models_hub = lm3_pkg_root / "models"
        if models_hub.is_dir() and not env.get("LM3_MODELS_DIR"):
            env["LM3_MODELS_DIR"] = str(models_hub.resolve())

    nv_dirs: List[str] = []
    for venv_root in (project_root / ".venv_LM3", lm3_pkg_root / ".venv"):
        for lib_d in sorted((venv_root / "lib").glob("python*/site-packages/nvidia/*/lib")):
            if lib_d.is_dir():
                nv_dirs.append(str(lib_d.resolve()))
    if nv_dirs:
        cur_ld = [p for p in env.get("LD_LIBRARY_PATH", "").split(os.pathsep) if p]
        merged_ld = nv_dirs + [p for p in cur_ld if p not in nv_dirs]
        env["LD_LIBRARY_PATH"] = os.pathsep.join(merged_ld)
        env["LM3_CUDA_LIBPATH_SET"] = "1"
    env.setdefault("OMP_NUM_THREADS", "4")
    env.setdefault("MKL_NUM_THREADS", "4")
    return env


def execute_native_machine3(
    settings_yaml: Path,
    input_dir: Path,
    lm3_work_root: Path,
    *,
    run_name: str = "plantmatics",
    overwrite: bool = False,
    project_root: Path = PROJECT_ROOT,
) -> Tuple[Path, Path]:
    """Invoke `python -m leafmachine3.machine3` and return `(lm3_sqlite_path, reports_dir)`."""
    py_exe = resolve_lm3_python_executable(project_root=project_root)
    cmd: List[str] = [
        str(py_exe),
        "-m",
        "leafmachine3.machine3",
        "--config",
        str(settings_yaml.resolve()),
        "--input",
        str(input_dir.resolve()),
        "--output",
        str(lm3_work_root.resolve()),
        "--run-name",
        str(run_name),
    ]
    if overwrite:
        cmd.extend(["--restart", "all"])

    env = build_lm3_subprocess_env(project_root=project_root)
    logger.info("Invoking native LeafMachine3 pipeline: %s", " ".join(cmd))
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + "\n" + proc.stderr).strip().splitlines()[-35:])
        raise RuntimeError(f"LeafMachine3 machine3 exited with code {proc.returncode}:\n{tail}")

    run_root = lm3_work_root.resolve() / str(run_name)
    lm3_db_path = run_root / f"{run_name}.sqlite"
    if not lm3_db_path.is_file():
        raise FileNotFoundError(f"Expected LeafMachine3 database not found at {lm3_db_path}")
    return lm3_db_path, run_root / "reports"


__all__ = [
    "SUPPORTED_LM3_IMAGE_EXTS",
    "sanitize_voucher_stem",
    "resolve_voucher_image_path",
    "stage_voucher_inputs_for_lm3",
    "write_plantmatics_lm3_settings_yaml",
    "resolve_lm3_python_executable",
    "build_lm3_subprocess_env",
    "execute_native_machine3",
]
