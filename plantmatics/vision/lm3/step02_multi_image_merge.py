#!/usr/bin/env python3
"""Step 02 multi-image voucher discovery, supplemental LM3 staging, and finalize-bundle merging."""

from __future__ import annotations

import os
import re
import shutil
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np

from plantmatics.vision.sidecars.capitulum_phenology_classifier import classify_voucher_phenology
from plantmatics.vision.lm3.lm3_data_loader import _VoucherFinalizeBundle
from plantmatics.vision.lm3.step02_lm3_db_parceler import parcel_lm3_specimen_sheet
from plantmatics.vision.morphology.step02_rosette_organismal_readout import assemble_packera_voucher_readout

_SUPP_IMG_RE = re.compile(r"^(.+)__img([2-9]\d*)$", re.IGNORECASE)
_SUPPORTED_EXTS: Tuple[str, ...] = (".webp", ".jpg", ".jpeg", ".png", ".tif", ".tiff", ".bmp")


def discover_supplemental_voucher_images(
    primary_image_path: Path,
    catalog_number: str,
    max_supplemental: int = 3,
) -> List[Path]:
    """Return sorted supplemental scan paths (`{cat}__img2.*`, `__img3.*`) alongside `primary_image_path`."""
    prim = Path(primary_image_path)
    parent = prim.parent
    if not parent.is_dir() or max_supplemental <= 0:
        return []
    prim_res = prim.resolve() if prim.exists() else prim
    targets = {str(catalog_number or "").strip(), prim.stem}
    targets.discard("")
    found: Dict[int, Path] = {}
    try:
        for ent in sorted(parent.iterdir(), key=lambda p: p.name):
            if not ent.is_file() or ent.suffix.lower() not in _SUPPORTED_EXTS:
                continue
            m = _SUPP_IMG_RE.match(ent.stem)
            if not m or m.group(1) not in targets:
                continue
            idx = int(m.group(2))
            if idx in found:
                continue
            try:
                if ent.stat().st_size <= 0:
                    continue
                res_p = ent.resolve()
            except OSError:
                continue
            if res_p != prim_res:
                found[idx] = res_p
    except OSError:
        return []
    return [found[k] for k in sorted(found.keys())[:max_supplemental]]


def stage_supplemental_voucher_images(
    cat: str,
    base_stem: str,
    primary_img: Path,
    taxon: str,
    input_dir: Path,
    seen_real_targets: Set[str],
    active_stem_map: Dict[str, Dict[str, str]],
    full_stem_map: Dict[str, Dict[str, str]],
    used_stems: Set[str],
    supported_exts: Sequence[str] = _SUPPORTED_EXTS,
) -> None:
    """Stage supplemental `{cat}__img2..N.*` scans under `__`-free `{base_stem}_supp{k}` stems for LM3."""
    supp_imgs = discover_supplemental_voucher_images(primary_img, cat)
    if not supp_imgs:
        return
    for img_idx, supp_img in enumerate(supp_imgs, 2):
        s_stem = f"{base_stem}_supp{img_idx}"
        used_stems.add(s_stem)
        ext = supp_img.suffix.lower()
        if ext not in supported_exts:
            ext = ".jpg"
        dst_link = input_dir / f"{s_stem}{ext}"
        target_key = str(supp_img)
        need_create = True
        if dst_link.is_symlink() or dst_link.exists():
            try:
                if dst_link.exists() and dst_link.stat().st_ino == supp_img.stat().st_ino:
                    need_create = False
                elif dst_link.is_symlink() and dst_link.resolve() == supp_img and target_key not in seen_real_targets:
                    need_create = False
            except OSError:
                need_create = True
            if need_create:
                dst_link.unlink(missing_ok=True)
        if need_create:
            if target_key not in seen_real_targets:
                dst_link.symlink_to(supp_img)
                seen_real_targets.add(target_key)
            else:
                try:
                    os.link(supp_img, dst_link)
                except OSError:
                    shutil.copy2(supp_img, dst_link)
        meta_entry = {
            "catalogNumber": cat,
            "image_path": str(supp_img),
            "staged_path": str(dst_link),
            "taxon": taxon,
            "image_index": str(img_idx),
            "is_supplemental": "1",
        }
        active_stem_map[s_stem] = meta_entry
        full_stem_map[s_stem] = meta_entry


def group_staged_stems_by_catalog(
    active_map: Mapping[str, Mapping[str, str]],
) -> List[Tuple[str, List[Tuple[str, Dict[str, str]]]]]:
    """Group staged `(stem, meta)` entries by `catalogNumber` preserving canonical order and image_index."""
    grouped: Dict[str, List[Tuple[str, Dict[str, str]]]] = {}
    order: List[str] = []
    for stem, meta in active_map.items():
        cat = str(meta["catalogNumber"])
        if cat not in grouped:
            grouped[cat] = []
            order.append(cat)
        grouped[cat].append((stem, dict(meta)))
    out: List[Tuple[str, List[Tuple[str, Dict[str, str]]]]] = []
    for cat in order:
        entries = grouped[cat]
        if len(entries) > 1:
            entries.sort(key=lambda kv: (int(kv[1].get("image_index", "1") or 1), kv[0]))
        out.append((cat, entries))
    return out


def _bundle_capitula_count(bnd: _VoucherFinalizeBundle) -> int:
    rep = bnd.repro_record or {}
    try:
        return int(rep.get("capitula_count") or 0)
    except (TypeError, ValueError):
        return 0


def _has_finite_height(bnd: _VoucherFinalizeBundle) -> bool:
    rep = bnd.repro_record or {}
    try:
        val = float(rep.get("plant_height_cm"))
        return bool(np.isfinite(val) and val > 0.0)
    except (TypeError, ValueError):
        return False


def merge_voucher_finalize_bundles(
    catalog_number: str,
    bundles: Sequence[_VoucherFinalizeBundle],
) -> _VoucherFinalizeBundle:
    """Merge 1..N per-scan `_VoucherFinalizeBundle`s for one voucher without duplicate OTUs or leaf_id collisions."""
    if len(bundles) == 1:
        return bundles[0]
    passing = [b for b in bundles if b.failure_record is None and b.extracted_records]
    failing = [b for b in bundles if b not in passing]
    if not passing:
        def _fail_rank(b: _VoucherFinalizeBundle) -> Tuple[int, int, int, int]:
            rsn = str((b.failure_record or {}).get("failure_reason") or "")
            return (
                int(rsn == "no_leaves_detected"),
                _bundle_capitula_count(b),
                int(rsn != "CORRUPT_IMAGE"),
                int(rsn != "NON_HERBARIUM_FIELD_PHOTO"),
            )
        return max(failing, key=_fail_rank)

    if len(passing) == 1:
        best = passing[0]
        if _bundle_capitula_count(best) <= 0 and failing:
            cap_src = max(failing, key=_bundle_capitula_count)
            if _bundle_capitula_count(cap_src) > 0:
                best.repro_record = cap_src.repro_record
                best.pheno_record = cap_src.pheno_record
        return best

    anchor = passing[0]
    anchor_pids = sorted({int(r.get("plant_individual_id", 0)) for r in anchor.extracted_records}) or [0]
    target_pid = anchor_pids[0]

    merged_extracted: List[Dict[str, Any]] = [dict(r) for r in anchor.extracted_records]
    merged_contours: Dict[int, List[List[float]]] = dict(anchor.contour_coords_by_leaf or {})
    merged_partial_vest: List[Dict[str, Any]] = list(anchor.partial_vestiture_records or [])
    for supp_b in passing[1:]:
        for rec in supp_b.extracted_records:
            r_copy = dict(rec)
            r_copy["plant_individual_id"] = int(target_pid)
            merged_extracted.append(r_copy)
        if supp_b.contour_coords_by_leaf:
            merged_contours.update(supp_b.contour_coords_by_leaf)
        for pv in (supp_b.partial_vestiture_records or []):
            pv_c = dict(pv)
            pv_c["plant_individual_id"] = int(target_pid)
            merged_partial_vest.append(pv_c)

    best_cap_b = max(passing, key=_bundle_capitula_count)
    repro_rec = dict(best_cap_b.repro_record or anchor.repro_record or {})
    pheno_rec = dict(best_cap_b.pheno_record or anchor.pheno_record or classify_voucher_phenology(catalog_number, []))
    height_b = next((b for b in passing if _has_finite_height(b)), anchor)
    if height_b is not best_cap_b and height_b.repro_record:
        for hk in ("plant_height_cm", "scape_to_basal_leaf_ratio", "is_bent_stem"):
            if hk in height_b.repro_record:
                repro_rec[hk] = height_b.repro_record[hk]
    repro_by_pid = dict(anchor.repro_by_pid or {})
    pheno_by_pid = dict(anchor.pheno_by_pid or {})
    if best_cap_b is not anchor and target_pid in repro_by_pid:
        merged_r_pid = dict(repro_by_pid[target_pid])
        for ck in ("capitula_count", "log1p_capitulum_count", "involucre_height_px", "involucre_width_px", "involucre_height_mm", "involucre_width_mm", "AR_inv", "corymb_head_count_est", "radiate_head_fraction"):
            if ck in repro_rec:
                merged_r_pid[ck] = repro_rec[ck]
        repro_by_pid[target_pid] = merged_r_pid
        if best_cap_b.pheno_record:
            ph_t = dict(best_cap_b.pheno_record)
            ph_t["plant_individual_id"] = int(target_pid)
            pheno_by_pid[target_pid] = ph_t
    return _VoucherFinalizeBundle(
        catalog_number=catalog_number,
        image_path=anchor.image_path,
        extracted_records=merged_extracted,
        failure_record=None,
        repro_record=repro_rec or None,
        pheno_record=pheno_rec,
        repro_by_pid=repro_by_pid,
        pheno_by_pid=pheno_by_pid,
        crowns_by_pid=dict(height_b.crowns_by_pid or anchor.crowns_by_pid or {}),
        rosette_centroids_by_pid=dict(anchor.rosette_centroids_by_pid or {}),
        by_plant_petiole=dict(height_b.by_plant_petiole or anchor.by_plant_petiole or {}),
        contour_coords_by_leaf=merged_contours,
        partial_vestiture_records=merged_partial_vest,
    )


def parcel_and_readout_voucher_group(
    cat: str,
    entries: Sequence[Tuple[str, Mapping[str, str]]],
    *,
    conn: Any,
    spec_by_stem: Optional[Mapping[str, Any]],
    invalid_dir: Path,
    reports_dir: Path,
    output_dir: Path,
    ect_enabled: bool,
    ect_num_dirs: int,
    ect_num_thetas: int,
    ruler_cals: Any,
    r_sources: Mapping[str, Any],
    pipe_ctx: Any,
) -> Tuple[str, str, Optional[_VoucherFinalizeBundle], Optional[Dict[str, Any]]]:
    """Parcel 1..N staged scans of `cat` with unique sequential `leaf_id`s and merge into one bundle."""
    prim_img_s = str(entries[0][1]["image_path"])
    ov_px = ruler_cals.get(cat) if isinstance(ruler_cals, Mapping) else None
    ov_src = r_sources.get(cat) if isinstance(r_sources, Mapping) else None
    bundles: List[_VoucherFinalizeBundle] = []
    q_fails: List[Dict[str, Any]] = []
    next_leaf_offset = 0
    for stem, meta in entries:
        img_s = str(meta["image_path"])
        taxon = str(meta.get("taxon", ""))
        if spec_by_stem is not None:
            s_row = spec_by_stem.get(stem)
        else:
            r_pt = conn.execute("SELECT * FROM specimen WHERE image_stem = ? LIMIT 1", (stem,)).fetchone()
            s_row = dict(r_pt) if r_pt is not None else None
        if s_row is None:
            q_files = list(invalid_dir.glob(f"{stem}_*.txt")) if invalid_dir.is_dir() else []
            q_detail = q_files[0].read_text(encoding="utf-8").strip() if q_files else "Quarantined or skipped during LeafMachine3 ingest."
            qf = {"catalogNumber": cat, "image_path": img_s, "failure_reason": "CORRUPT_IMAGE", "details": q_detail}
            q_fails.append(qf)
            bundles.append(_VoucherFinalizeBundle(cat, img_s, [], qf, pheno_record=classify_voucher_phenology(cat, [])))
            continue
        try:
            parcel = parcel_lm3_specimen_sheet(
                conn, s_row, catalog_number=cat, image_path=Path(img_s), taxon=taxon,
                reports_dir=reports_dir, output_dir=output_dir,
                ect_enabled=ect_enabled, ect_num_dirs=ect_num_dirs, ect_num_thetas=ect_num_thetas,
                ruler_override_px_mm=ov_px, ruler_override_source=ov_src, leaf_id_offset=next_leaf_offset,
            )
            bnd = assemble_packera_voucher_readout(pipe_ctx, parcel)
            if bnd.extracted_records:
                next_leaf_offset = max(next_leaf_offset, max(int(r["leaf_id"]) for r in bnd.extracted_records))
            del parcel
            bundles.append(bnd)
        except Exception as exc:
            qf = {
                "catalogNumber": cat, "image_path": img_s, "failure_reason": "SEGMENTATION_RUNTIME_ERROR",
                "details": f"Runtime exception ({type(exc).__name__}) during voucher parceling: {exc}",
            }
            q_fails.append(qf)
            bundles.append(_VoucherFinalizeBundle(cat, img_s, [], qf, pheno_record=classify_voucher_phenology(cat, [])))

    if len(entries) == 1 and q_fails and not bundles[0].extracted_records:
        return cat, prim_img_s, None, q_fails[0]
    merged = merge_voucher_finalize_bundles(cat, bundles)
    return cat, merged.image_path, merged, None


def parcel_single_voucher_multi_image(
    pipe: Any,
    cat: str,
    eff_img: Path,
    lm3_db_p: Path,
    rep_dir: Path,
    entries: Sequence[Tuple[str, Mapping[str, str]]],
) -> _VoucherFinalizeBundle:
    """Open LM3 SQLite read-only and parcel+merge 2..N staged scans for a single voucher."""
    import sqlite3
    from plantmatics.core.runtime.io_utils import open_sqlite_readonly

    conn_ro = open_sqlite_readonly(lm3_db_p, row_factory=sqlite3.Row)
    try:
        s_by_st = {str(r["image_stem"]): r for r in conn_ro.execute("SELECT * FROM specimen").fetchall()}
        _, _, bundle, qf_m = parcel_and_readout_voucher_group(
            cat, entries, conn=conn_ro, spec_by_stem=s_by_st, invalid_dir=lm3_db_p.parent / "INVALID",
            reports_dir=rep_dir, output_dir=pipe.output_dir, ect_enabled=bool(pipe.ect_enabled),
            ect_num_dirs=int(pipe.ect_num_dirs), ect_num_thetas=int(pipe.ect_num_thetas),
            ruler_cals=pipe.ruler_calibrations, r_sources=getattr(pipe.ruler_calibrations, "sources", {}) or {}, pipe_ctx=pipe,
        )
    finally:
        conn_ro.close()
    if bundle is not None:
        return bundle
    f_rec = qf_m or {"catalogNumber": cat, "image_path": str(eff_img), "failure_reason": "CORRUPT_IMAGE", "details": "Missing specimen row in LeafMachine3 DB."}
    return _VoucherFinalizeBundle(cat, str(eff_img), [], f_rec, pheno_record=classify_voucher_phenology(cat, []))


__all__ = [
    "discover_supplemental_voucher_images",
    "stage_supplemental_voucher_images",
    "group_staged_stems_by_catalog",
    "merge_voucher_finalize_bundles",
    "parcel_and_readout_voucher_group",
    "parcel_single_voucher_multi_image",
]
