#!/usr/bin/env python3
"""
Fast GPU Native-LeafMachine3 SQLite Refresh (`refresh_step02_native_lm3_clean.py`).

Applies ungated LeafMachine3 `LM3SpecimenSegmenter` (`UNet++ v9` + `LLR_Hyst_KeepBlobs`
`run_paperclean`) and `LM3PlantDetector` (`Roots` verification) across `PASS` sheets in
`data/plantmatics.sqlite`:
  1. Evicts non-plant archival tags/labels (`UNet++` plant overlap `< 12%`) from `efa_qc_pass`.
  2. Recomputes all 7 leaf CIELAB photometry columns on `UNet++`-verified plant tissue
     (natively removing white/linen mounting straps without custom color heuristics) and
     updates rosette abaxial flags + `otu_morphometrics` discovery medians.
  3. Reclassifies tiny `< 6.0 mm` calibrated scale-bractlets from `basal` to `cauline` and
     masks `plant_height_cm` to `NULL` on unrooted cut-stem sheets lacking a `Roots` box.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import logging
import math
from pathlib import Path
import sqlite3
import sys
from typing import Any, Dict, List, Optional, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
for _p in (PROJECT_ROOT, PROJECT_ROOT / "LeafMachine3"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from scripts.core.config import resolve_cpu_threads, resolve_gpu_batch_size  # noqa: E402
from scripts.vision.lm3_compat import rotate_image  # noqa: E402
from scripts.vision.lm3_inference_engines import (  # noqa: E402
    LM3PlantDetector,
    LM3SpecimenSegmenter,
    _ONNX_GPU_LOCK,
    _prepare_working_image,
)
from scripts.vision.step02_leaf_traits_utils import evaluate_rosette_abaxial_leaf_flags  # noqa: E402
from scripts.vision.step02_photometry_corymb_utils import (  # noqa: E402
    compute_calibrated_blade_photometry,
    estimate_sheet_paper_cie_l_ref,
)
from scripts.vision.step02_rescore_workers import (  # noqa: E402
    _align_rotated_patch_to_mask,
    _resolve_mask_file,
    _resolve_voucher_image_file,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
logger = logging.getLogger("RefreshNativeLM3")


def _postprocess_sheet_worker(args: Tuple[Any, ...]) -> Tuple[str, bool, List[Tuple[Any, ...]], int, int]:
    (
        cat, img_bgr, work_img, raw_prob_sq, meta, dets, leaf_rows, data_dir,
    ) = args
    from leafmachine3.core.paper_removal import METHOD_LLR_HYST_KEEPBLOBS, run_paperclean
    from leafmachine3.inference.specimen_segmenter import post_letterbox_imagenet

    sh, sw = img_bgr.shape[:2]
    wh, ww = work_img.shape[:2]
    raw_mask = post_letterbox_imagenet(raw_prob_sq, meta, wh, ww, 0.50)
    cleaned_mask, _, _ = run_paperclean(work_img, raw_mask, METHOD_LLR_HYST_KEEPBLOBS)
    spec_u8 = (cleaned_mask > 0).astype(np.uint8) * 255
    if (wh, ww) != (sh, sw):
        spec_u8 = cv2.resize(spec_u8, (sw, sh), interpolation=cv2.INTER_NEAREST)
    sheet_has_fg = bool(np.any(spec_u8 > 0))
    has_root = any(int(cid) in (7, 9) for _, _, cid in dets)
    paper_ref = estimate_sheet_paper_cie_l_ref(img_bgr)

    abax_recs: List[Dict[str, Any]] = []
    leaf_meta: List[Tuple[int, int, str, int, str, Optional[float]]] = []
    n_tags_evicted = 0
    n_bracts_retyped = 0

    for (
        pid, lid, m_raw, px_mm, is_cal, is_up, bx1, by1, bx2, by2,
        mid_ang, l_zone, bl_mm, efa_pass, qc_reason,
    ) in leaf_rows:
        m_f = _resolve_mask_file(m_raw, data_dir)
        m_u8 = cv2.imread(str(m_f), cv2.IMREAD_GRAYSCALE) if m_f is not None else None
        cur_zone = str(l_zone or "basal").strip().lower()
        cur_pass = int(efa_pass or 0)
        cur_reason = str(qc_reason or "PASS")
        if is_cal and bl_mm is not None and math.isfinite(float(bl_mm)) and float(bl_mm) < 6.0 and cur_zone == "basal":
            cur_zone = "cauline"
            n_bracts_retyped += 1

        phot: Dict[str, float] = {}
        if m_u8 is not None and int(np.count_nonzero(m_u8)) > 0 and bx1 is not None and by1 is not None and bx2 is not None and by2 is not None:
            mh_mw = m_u8.shape[:2]
            x0, y0 = max(0, min(sw - 1, int(round(bx1)))), max(0, min(sh - 1, int(round(by1))))
            x1, y1 = max(x0 + 1, min(sw, int(round(bx2)))), max(y0 + 1, min(sh, int(round(by2))))
            crop_b = img_bgr[y0:y1, x0:x1]
            spec_3c = cv2.cvtColor(spec_u8[y0:y1, x0:x1], cv2.COLOR_GRAY2BGR)
            if is_up and mid_ang is not None and math.isfinite(float(mid_ang)):
                ang_cw = (-(float(mid_ang) + 90.0)) % 360.0
                if 0.25 < ang_cw < 359.75:
                    crop_b = rotate_image(crop_b, ang_cw, bg=255, nearest=False)
                    spec_3c = rotate_image(spec_3c, ang_cw, bg=0, nearest=True)
            aligned_bgr = _align_rotated_patch_to_mask(crop_b, mh_mw, pad_val=255)
            aligned_spec = _align_rotated_patch_to_mask(spec_3c, mh_mw, pad_val=0)[:, :, 0]
            fg_m = m_u8 > 0
            fg_cnt = int(np.count_nonzero(fg_m))
            if sheet_has_fg and fg_cnt >= 64:
                ov = float(np.count_nonzero(fg_m & (aligned_spec > 0))) / float(fg_cnt)
                if ov < 0.12:
                    if cur_pass == 1:
                        n_tags_evicted += 1
                    cur_pass = 0
                    toks = [t for t in cur_reason.split(";") if t and t != "PASS"]
                    if "NON_PLANT_ARCHIVAL_ARTIFACT" not in toks:
                        toks.append("NON_PLANT_ARCHIVAL_ARTIFACT")
                    cur_reason = ";".join(toks)
            if cur_pass == 1 or np.any(aligned_spec > 0):
                phot = compute_calibrated_blade_photometry(
                    aligned_bgr, m_u8, mask_origin=(0, 0), paper_l_ref=paper_ref,
                    pixels_per_mm=(float(px_mm) if (is_cal and px_mm) else None),
                    specimen_mask=(aligned_spec if sheet_has_fg else None),
                )

        rec_d: Dict[str, Any] = {
            "catalogNumber": cat, "plant_individual_id": int(pid or 0), "leaf_id": int(lid),
            "leaf_zone": cur_zone,
            "blade_cie_l_norm": phot.get("blade_cie_l_norm", np.nan),
            "blade_cie_l_sd": phot.get("blade_cie_l_sd", np.nan),
            "blade_cie_l_sheet_delta": phot.get("blade_cie_l_sheet_delta", np.nan),
            "blade_cie_l_q85_sheet_delta": phot.get("blade_cie_l_q85_sheet_delta", np.nan),
            "basal_zone_cie_l_delta": phot.get("basal_zone_cie_l_delta", np.nan),
            "blade_cie_a_delta": phot.get("blade_cie_a_delta", np.nan),
            "blade_cie_b_delta": phot.get("blade_cie_b_delta", np.nan),
            "is_abaxial_pressed_leaf": False,
            "abaxial_cie_l_sheet_delta": np.nan,
        }
        abax_recs.append(rec_d)
        leaf_meta.append((int(pid or 0), int(lid), cur_zone, cur_pass, cur_reason, bl_mm))

    if abax_recs:
        evaluate_rosette_abaxial_leaf_flags(abax_recs)

    def _opt_f(v: Any) -> Optional[float]:
        if v is None:
            return None
        fv = float(v)
        return round(fv, 4) if math.isfinite(fv) else None

    leaf_updates: List[Tuple[Any, ...]] = []
    for rec_d, (pid_i, lid_i, z_i, pass_i, rsn_i, _) in zip(abax_recs, leaf_meta):
        leaf_updates.append((
            z_i, pass_i, rsn_i,
            _opt_f(rec_d["blade_cie_l_norm"]), _opt_f(rec_d["blade_cie_l_sd"]),
            _opt_f(rec_d["blade_cie_l_sheet_delta"]), _opt_f(rec_d["blade_cie_l_q85_sheet_delta"]),
            _opt_f(rec_d["basal_zone_cie_l_delta"]), _opt_f(rec_d["blade_cie_a_delta"]),
            _opt_f(rec_d["blade_cie_b_delta"]), int(bool(rec_d["is_abaxial_pressed_leaf"])),
            _opt_f(rec_d["abaxial_cie_l_sheet_delta"]),
            cat, pid_i, lid_i,
        ))
    return cat, has_root, leaf_updates, n_tags_evicted, n_bracts_retyped


def run_native_lm3_refresh(db_path: Path, data_dir: Path, device: str = "cuda", threads: int = 32, wave_size: int = 96) -> None:
    from leafmachine3.inference.specimen_segmenter import _sigmoid, prep_letterbox_imagenet

    conn = sqlite3.connect(str(db_path), timeout=60.0)
    conn.execute("PRAGMA journal_mode=WAL;")
    v_rows = conn.execute("SELECT catalogNumber, image_path FROM vouchers WHERE qc_status = 'PASS' ORDER BY catalogNumber;").fetchall()
    el_by_cat: Dict[str, List[Tuple[Any, ...]]] = defaultdict(list)
    for r in conn.execute(
        """
        SELECT catalogNumber, plant_individual_id, leaf_id, mask_path, pixels_per_mm, is_calibrated_mm,
               mask_is_upright, bbox_x1, bbox_y1, bbox_x2, bbox_y2, midrib_angle_deg, leaf_zone,
               blade_length_mm, efa_qc_pass, qc_flag_reason
        FROM extracted_leaves ORDER BY catalogNumber, leaf_id;
        """
    ).fetchall():
        el_by_cat[str(r[0])].append(r[1:])

    detector = LM3PlantDetector(device=device, conf_thres=0.25, iou_thres=0.95)
    spec_seg = LM3SpecimenSegmenter(device=device)
    in_name = spec_seg.session.get_inputs()[0].name
    out_name = spec_seg.session.get_outputs()[0].name
    eff_threads, eff_bs = min(max(4, resolve_cpu_threads(threads)), 32), resolve_gpu_batch_size(16)
    logger.info("Running ungated LM3 UNet++ v9 + Roots refresh across %d PASS sheets (threads=%d)...", len(v_rows), eff_threads)

    def _prep_sheet(vr: Tuple[str, str]) -> Optional[Tuple[str, np.ndarray, np.ndarray, np.ndarray, Any, np.ndarray]]:
        c_i, ip_s = str(vr[0]), vr[1]
        img_f = _resolve_voucher_image_file(ip_s, c_i, data_dir)
        if img_f is None:
            return None
        bgr = cv2.imread(str(img_f))
        if bgr is None or bgr.size == 0:
            return None
        w_img, _ = _prepare_working_image(bgr, max_working_dim=3200)
        inp_t, meta = prep_letterbox_imagenet(w_img, 1024)
        det_lb = detector.prepare_letterbox(bgr)
        return (c_i, bgr, w_img, inp_t, meta, det_lb)

    upd_leaf_sql = """
        UPDATE extracted_leaves
        SET leaf_zone = ?, efa_qc_pass = ?, qc_flag_reason = ?,
            blade_cie_l_norm = ?, blade_cie_l_sd = ?, blade_cie_l_sheet_delta = ?,
            blade_cie_l_q85_sheet_delta = ?, basal_zone_cie_l_delta = ?,
            blade_cie_a_delta = ?, blade_cie_b_delta = ?,
            is_abaxial_pressed_leaf = ?, abaxial_cie_l_sheet_delta = ?
        WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?;
    """
    tot_tags, tot_bracts, tot_unrooted = 0, 0, 0
    with ThreadPoolExecutor(max_workers=eff_threads) as pool:
        for w0 in range(0, len(v_rows), wave_size):
            prepped = [p for p in pool.map(_prep_sheet, v_rows[w0 : w0 + wave_size]) if p is not None]
            if not prepped:
                continue
            det_batches = detector.predict_batch(
                [(bgr_i, c_i, dlb_i) for c_i, bgr_i, _, _, _, dlb_i in prepped],
                use_cache=False, max_batch_size=eff_bs, executor=pool,
            )
            prob_list: List[np.ndarray] = []
            with _ONNX_GPU_LOCK:
                for _, _, _, inp_t, _, _ in prepped:
                    raw_o = spec_seg.session.run([out_name], {in_name: inp_t})[0]
                    prob_list.append(_sigmoid(raw_o[0, 0]))

            post_in = [
                (c_i, bgr_i, w_i, pr_i, m_i, dt_i, el_by_cat.get(c_i, []), data_dir)
                for (c_i, bgr_i, w_i, _, m_i, _), pr_i, dt_i in zip(prepped, prob_list, det_batches)
            ]
            post_out = list(pool.map(_postprocess_sheet_worker, post_in))
            all_l_upds: List[Tuple[Any, ...]] = []
            unrooted_cats: List[Tuple[str]] = []
            for c_o, has_rt, l_upds, n_tg, n_br in post_out:
                all_l_upds.extend(l_upds)
                tot_tags += n_tg
                tot_bracts += n_br
                if not has_rt:
                    unrooted_cats.append((c_o,))
                    tot_unrooted += 1
            with conn:
                if all_l_upds:
                    conn.executemany(upd_leaf_sql, all_l_upds)
                if unrooted_cats:
                    conn.executemany("UPDATE plant_individuals SET plant_height_cm = NULL, plant_height_mm = NULL WHERE catalogNumber = ?;", unrooted_cats)
            logger.info("Processed %d / %d sheets (evicted_tags=%d, retyped_bractlets=%d, unrooted_masked=%d)...",
                        min(w0 + wave_size, len(v_rows)), len(v_rows), tot_tags, tot_bracts, tot_unrooted)

    # Sync discovery run otu_morphometrics photometry medians from freshly UNet++-cleaned extracted_leaves
    with conn:
        conn.execute(
            """
            UPDATE otu_morphometrics
            SET blade_cie_l_norm = (
                    SELECT AVG(el.blade_cie_l_norm) FROM extracted_leaves el
                    WHERE el.catalogNumber = otu_morphometrics.catalogNumber AND el.plant_individual_id = otu_morphometrics.plant_individual_id
                      AND el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND COALESCE(el.is_abaxial_pressed_leaf, 0) = 0
                ),
                blade_cie_l_sheet_delta = (
                    SELECT AVG(el.blade_cie_l_sheet_delta) FROM extracted_leaves el
                    WHERE el.catalogNumber = otu_morphometrics.catalogNumber AND el.plant_individual_id = otu_morphometrics.plant_individual_id
                      AND el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND COALESCE(el.is_abaxial_pressed_leaf, 0) = 0
                ),
                blade_cie_l_q85_sheet_delta = (
                    SELECT AVG(el.blade_cie_l_q85_sheet_delta) FROM extracted_leaves el
                    WHERE el.catalogNumber = otu_morphometrics.catalogNumber AND el.plant_individual_id = otu_morphometrics.plant_individual_id
                      AND el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND COALESCE(el.is_abaxial_pressed_leaf, 0) = 0
                ),
                basal_zone_cie_l_delta = (
                    SELECT AVG(el.basal_zone_cie_l_delta) FROM extracted_leaves el
                    WHERE el.catalogNumber = otu_morphometrics.catalogNumber AND el.plant_individual_id = otu_morphometrics.plant_individual_id
                      AND el.efa_qc_pass = 1 AND el.leaf_zone = 'basal' AND COALESCE(el.is_abaxial_pressed_leaf, 0) = 0
                )
            WHERE run_id = 'dubia_20261127_a47e16/01_eastern_discovery';
            """
        )
    conn.close()
    logger.info("Completed native LM3 refresh (tags_evicted=%d, bractlets_retyped=%d, unrooted_sheets=%d).", tot_tags, tot_bracts, tot_unrooted)


def main() -> None:
    ap = argparse.ArgumentParser(description="Refresh Step 02 SQLite with ungated native LM3 UNet++ v9 & Roots checks.")
    ap.add_argument("--db-path", type=Path, default=PROJECT_ROOT / "data" / "plantmatics.sqlite")
    ap.add_argument("--data-dir", type=Path, default=PROJECT_ROOT / "data")
    ap.add_argument("--device", type=str, default="cuda")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--wave-size", type=int, default=96)
    args = ap.parse_args()
    run_native_lm3_refresh(args.db_path, args.data_dir, device=args.device, threads=args.threads, wave_size=args.wave_size)


if __name__ == "__main__":
    main()
