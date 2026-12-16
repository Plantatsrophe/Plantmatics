#!/usr/bin/env python3
"""
Shared test fixture builder that seeds authentic LeafMachine3 `<run_name>.sqlite`
databases (directly from `LeafMachine3/leafmachine3/core/schema.sql` with
`PRAGMA foreign_keys = ON`), `Leaf_Oriented/Lamina_Mask` PNGs, `specimen_mask`
PNGs, and `.h5` ECT files.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Sequence, Tuple

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
LM3_SCHEMA_SQL = PROJECT_ROOT / "LeafMachine3" / "leafmachine3" / "core" / "schema.sql"
_FALLBACK_SCHEMA_SQL = Path(__file__).resolve().parent / "_lm3_fallback_schema.sql"


def _mask_to_poly_rings_json(mask_u8: np.ndarray, offset_xy: Tuple[float, float] = (0.0, 0.0), scale: float = 1.0) -> List[str]:
    """Convert a binary mask into working-frame JSON `[[x, y], ...]` outer polygon rings."""
    if mask_u8 is None or mask_u8.size == 0 or int(np.count_nonzero(mask_u8)) == 0:
        return []
    ox, oy = float(offset_xy[0]), float(offset_xy[1])
    cnts, _ = cv2.findContours(((mask_u8 > 0).astype(np.uint8) * 255), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    rings: List[str] = []
    for c in cnts:
        if len(c) >= 3:
            pts = (c.reshape(-1, 2).astype(np.float64) + np.array([ox, oy], dtype=np.float64)) * float(scale)
            rings.append(json.dumps(np.round(pts, 2).tolist()))
    return rings


def seed_lm3_sqlite_and_assets(
    lm3_work_root: Path,
    specimens: Sequence[Mapping[str, Any]],
    run_name: str = "plantmatics",
) -> Tuple[Path, Path]:
    """Create `<lm3_work_root>/<run_name>/<run_name>.sqlite` and report assets from `schema.sql`."""
    run_root = Path(lm3_work_root).resolve() / str(run_name)
    reports_dir = run_root / "reports"
    ori_mask_dir = reports_dir / "Leaf_Oriented" / "Lamina_Mask"
    sm_dir = reports_dir / "Masks" / "Specimen"
    ect_dir = reports_dir / "Leaf_Data" / "Coordinates"
    invalid_dir = run_root / "INVALID"
    for d in (ori_mask_dir, sm_dir, ect_dir):
        d.mkdir(parents=True, exist_ok=True)

    db_path = run_root / f"{run_name}.sqlite"
    db_path.unlink(missing_ok=True)
    conn = sqlite3.connect(str(db_path))
    try:
        schema_p = LM3_SCHEMA_SQL if LM3_SCHEMA_SQL.is_file() else _FALLBACK_SCHEMA_SQL
        conn.executescript(schema_p.read_text(encoding="utf-8"))
        conn.execute("PRAGMA foreign_keys = ON")
        det_id_seq, leaf_id_seq = 1, 1
        kpt_map: Dict[str, int] = {}

        for sid, sp in enumerate(specimens, start=1):
            stem = str(sp["image_stem"])
            if sp.get("quarantined"):
                invalid_dir.mkdir(parents=True, exist_ok=True)
                (invalid_dir / f"{stem}_corrupt.txt").write_text(str(sp.get("quarantine_reason", "Corrupt image")), encoding="utf-8")
                continue

            orig_h, orig_w = int(sp.get("orig_h", 1000)), int(sp.get("orig_w", 800))
            ws = float(sp.get("work_scale", 1.0))
            work_h, work_w = max(1, int(round(orig_h * ws))), max(1, int(round(orig_w * ws)))
            orig_p = str(sp.get("original_path") or (run_root / f"{stem}_{sid}.jpg"))
            conn.execute(
                "INSERT INTO specimen (specimen_id, image_name, image_stem, original_path, working_path, width, height, original_width, original_height, work_scale, cf_px_per_cm_predicted_by_mp, cf_px_per_cm, cf_source) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (sid, Path(orig_p).name, stem, orig_p, orig_p, work_w, work_h, orig_w, orig_h, ws, sp.get("cf_px_per_cm_predicted_by_mp"), sp.get("cf_px_per_cm"), sp.get("cf_source")),
            )

            sm_arr = sp.get("specimen_mask")
            if isinstance(sm_arr, np.ndarray) and sm_arr.size > 0:
                sm_p = sm_dir / f"{stem}_specimen.png"
                cv2.imwrite(str(sm_p), ((sm_arr > 0).astype(np.uint8) * 255))
                conn.execute("INSERT INTO specimen_mask (specimen_id, mask_path, frame_width, frame_height, area_frac) VALUES (?, ?, ?, ?, ?)", (sid, str(sm_p), work_w, work_h, float(np.mean(sm_arr > 0))))

            for abox, acls, aconf in sp.get("archival_detections", ()):
                ay1, ax1, ay2, ax2 = abox
                conn.execute("INSERT OR IGNORE INTO archival_detection (specimen_id, cls_id, cls_name, conf, x1, y1, x2, y2, suppressed) VALUES (?, 0, ?, ?, ?, ?, ?, ?, 0)", (sid, str(acls), float(aconf), float(ax1) * ws, float(ay1) * ws, float(ax2) * ws, float(ay2) * ws))

            for pbox, pconf, pcls_id, pcls_name in sp.get("plant_detections", ()):
                py1, px1, py2, px2 = pbox
                conn.execute("INSERT OR IGNORE INTO plant_detection (detection_id, specimen_id, cls_id, cls_name, conf, x1, y1, x2, y2, suppressed) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, 0)", (det_id_seq, sid, int(pcls_id), str(pcls_name), float(pconf), float(px1) * ws, float(py1) * ws, float(px2) * ws, float(py2) * ws))
                det_id_seq += 1

            for lf in sp.get("leaves", ()):
                did, lid = det_id_seq, leaf_id_seq
                det_id_seq += 1
                leaf_id_seq += 1
                cy1, cx1, cy2, cx2 = [float(v) for v in lf.get("crop_bbox_sheet", (0, 0, orig_h, orig_w))]
                wx1, wy1, wx2, wy2 = cx1 * ws, cy1 * ws, cx2 * ws, cy2 * ws
                cls_det = int(lf.get("detector_class_id", 0))
                conn.execute("INSERT INTO plant_detection (detection_id, specimen_id, cls_id, cls_name, conf, x1, y1, x2, y2, suppressed) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, 0)", (did, sid, cls_det, ("Leaf_PARTIAL" if cls_det == 1 else "Leaf_WHOLE"), float(lf.get("score", 0.95)), wx1, wy1, wx2, wy2))

                lam_m = np.asarray(lf["lamina_mask"], dtype=np.uint8)
                pet_m, hole_m = lf.get("petiole_mask"), lf.get("hole_mask")
                sil_m = ((lam_m > 0) | (hole_m > 0)).astype(np.uint8) * 255 if isinstance(hole_m, np.ndarray) else lam_m
                rings_leaf = _mask_to_poly_rings_json(sil_m, offset_xy=(cx1, cy1), scale=ws) or [json.dumps([[wx1, wy1], [wx2, wy1], [wx2, wy2], [wx1, wy2]])]
                num_parts = int(lf.get("num_parts", max(1, len(rings_leaf))))
                area_work = float(np.count_nonzero(lam_m)) * (ws * ws)

                inst_seq = 0
                for r_js in rings_leaf:
                    row_lid = lid if inst_seq == 0 else leaf_id_seq
                    if inst_seq > 0:
                        leaf_id_seq += 1
                    conn.execute(
                        "INSERT INTO leaf_segmentation (leaf_id, specimen_id, detection_id, instance_index, parent_instance_index, cls_id, cls_name, conf, mask_format, mask_data, frame_width, frame_height, bbox_x1, bbox_y1, bbox_x2, bbox_y2, num_parts, area_px) VALUES (?, ?, ?, ?, 0, 0, 'Leaf', ?, 'polygon_xy', ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                        (row_lid, sid, did, inst_seq, float(lf.get("score", 0.95)), r_js, work_w, work_h, wx1, wy1, wx2, wy2, num_parts, area_work),
                    )
                    inst_seq += 1
                for sub_cls_id, sub_cls_nm, sub_arr in ((1, "Petiole", pet_m), (2, "Hole", hole_m)):
                    if isinstance(sub_arr, np.ndarray):
                        for r_js in _mask_to_poly_rings_json(sub_arr, offset_xy=(cx1, cy1), scale=ws):
                            conn.execute(
                                "INSERT INTO leaf_segmentation (leaf_id, specimen_id, detection_id, instance_index, parent_instance_index, cls_id, cls_name, conf, mask_format, mask_data, frame_width, frame_height, area_px) VALUES (?, ?, ?, ?, 0, ?, ?, 0.9, 'polygon_xy', ?, ?, ?, ?)",
                                (leaf_id_seq, sid, did, inst_seq, sub_cls_id, sub_cls_nm, r_js, work_w, work_h, float(np.count_nonzero(sub_arr)) * (ws * ws)),
                            )
                            leaf_id_seq += 1
                            inst_seq += 1

                ori_m = lf.get("oriented_mask")
                ori_ok = 1 if isinstance(ori_m, np.ndarray) and ori_m.size > 0 else 0
                ori_work = None
                if ori_ok:
                    ori_work = cv2.resize(ori_m, (max(4, int(round(ori_m.shape[1] * ws))), max(4, int(round(ori_m.shape[0] * ws)))), interpolation=cv2.INTER_NEAREST) if ws != 1.0 else ori_m
                    bx1, by1, bx2, by2 = (int(round(v)) for v in (wx1, wy1, wx2, wy2))
                    cv2.imwrite(str(ori_mask_dir / f"{stem}__or-SEG-lamina__{bx1}_{by1}_{bx2}_{by2}.png"), ((ori_work > 0).astype(np.uint8) * 255))

                hole_work = float(np.count_nonzero(hole_m)) * (ws * ws) if isinstance(hole_m, np.ndarray) else 0.0
                conn.execute(
                    "INSERT INTO leaf_morphology (leaf_id, specimen_id, detection_id, instance_index, cls_name, lamina_area_incl_holes_px, lamina_area_excl_holes_px, lamina_hole_area_px, convexity, circularity, oriented_leaf_success, oriented_leaf_rotation_angle_degreesCW) VALUES (?, ?, ?, 0, 'Leaf', ?, ?, ?, ?, ?, ?, ?)",
                    (lid, sid, did, area_work + hole_work, area_work, hole_work, lf.get("solidity"), lf.get("circularity"), ori_ok, lf.get("angle_cw", 0.0)),
                )

                for k_nm, (kx, ky, kc) in (lf.get("keypoints_sheet") or {}).items():
                    k_str = str(k_nm)
                    if k_str not in kpt_map:
                        kpt_map[k_str] = len(kpt_map)
                        conn.execute("INSERT INTO landmark_schema (kpt_index, name, grp) VALUES (?, ?, 'lamina')", (kpt_map[k_str], k_str))
                    conn.execute("INSERT INTO leaf_landmark (specimen_id, detection_id, instance_index, kpt_index, kpt_name, x, y, conf) VALUES (?, ?, 0, ?, ?, ?, ?, ?)", (sid, did, kpt_map[k_str], k_str, float(kx) * ws, float(ky) * ws, float(kc)))

                if lf.get("landmark_meas"):
                    lm = lf["landmark_meas"]
                    conn.execute(
                        "INSERT INTO leaf_landmark_measurement (specimen_id, detection_id, instance_index, lamina_tip_base_length, leaf_width, petiole_trace_length, lamina_trace_length, base_angle, apex_angle, lamina_curvature) VALUES (?, ?, 0, ?, ?, ?, ?, ?, ?, ?)",
                        (sid, did, (float(lm["blade_length_px"]) * ws) if lm.get("blade_length_px") is not None else None, (float(lm["blade_width_px"]) * ws) if lm.get("blade_width_px") is not None else None, (float(lm["petiole_length_px"]) * ws) if lm.get("petiole_length_px") is not None else None, (float(lm["lamina_trace_length_px"]) * ws) if lm.get("lamina_trace_length_px") is not None else None, lm.get("base_angle_deg"), lm.get("apex_angle_deg"), lm.get("lamina_curvature")),
                    )

                if lf.get("petiole_length_px") is not None or lf.get("petiole_width_px") is not None:
                    conn.execute("INSERT INTO leaf_petiole (leaf_id, specimen_id, detection_id, instance_index, width_px, length_px) VALUES (?, ?, ?, 0, ?, ?)", (lid, sid, did, (float(lf["petiole_width_px"]) * ws) if lf.get("petiole_width_px") is not None else None, (float(lf["petiole_length_px"]) * ws) if lf.get("petiole_length_px") is not None else None))

                mw_b = ori_work.shape[1] if ori_work is not None else int(round(lam_m.shape[1] * ws))
                mh_b = ori_work.shape[0] if ori_work is not None else int(round(lam_m.shape[0] * ws))
                bx_o = (float(lf["ori_base_xy"][0]) * ws) if lf.get("ori_base_xy") else (0.5 * mw_b)
                by_o = (float(lf["ori_base_xy"][1]) * ws) if lf.get("ori_base_xy") else float(mh_b - 2)
                tx_o = (float(lf["ori_tip_xy"][0]) * ws) if lf.get("ori_tip_xy") else (0.5 * mw_b)
                ty_o = (float(lf["ori_tip_xy"][1]) * ws) if lf.get("ori_tip_xy") else 2.0
                conn.execute(
                    "INSERT INTO bilateral_symmetry (leaf_id, specimen_id, detection_id, instance_index, truncated, mask_w, mask_h, dice, si_a, solidity, archetype_score, gates_pass, base_x, base_y, tip_x, tip_y) VALUES (?, ?, ?, 0, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    (lid, sid, did, int(bool(lf.get("truncated", False))), mw_b, mh_b, float(lf.get("bilateral_dice", 0.94)), float(lf.get("si_a", 0.02)), lf.get("solidity"), float(lf.get("archetype_score", 0.92)), int(bool(lf.get("gates_pass", True))), bx_o, by_o, tx_o, ty_o),
                )

                if lf.get("write_h5_ect", False):
                    try:
                        import h5py
                        h5_p = ect_dir / f"{stem}_leaf{lid}.h5"
                        with h5py.File(str(h5_p), "w") as hf:
                            grp = hf.create_group("ect_data")
                            grp.create_dataset("matrix", data=np.asarray(lf.get("ect_matrix_360", np.ones((360, 360), dtype=np.float32)), dtype=np.float32))
                            grp.attrs["theta_up_index"] = int(lf.get("theta_up_index", 0))
                        conn.execute("INSERT INTO leaf_ect (leaf_id, specimen_id, detection_id, instance_index, h5_path, num_dirs) VALUES (?, ?, ?, 0, ?, 360)", (lid, sid, did, str(h5_p)))
                    except ImportError:
                        pass

        conn.commit()
    finally:
        conn.close()
    return db_path, reports_dir


def make_mock_machine3_executor(
    builder_fn: Callable[[Path, Dict[str, Dict[str, str]]], Sequence[Mapping[str, Any]]]
) -> Callable[..., Tuple[Path, Path]]:
    """Build a drop-in mock for `execute_native_machine3` using `stem_to_catalog.json`."""
    def _mock_exec(
        settings_yaml: Path, input_dir: Path, lm3_work_root: Path, *,
        run_name: str = "plantmatics", overwrite: bool = False, project_root: Path = PROJECT_ROOT,
    ) -> Tuple[Path, Path]:
        _ = (settings_yaml, overwrite, project_root)
        stem_map_file = Path(lm3_work_root) / "stem_to_catalog.json"
        stem_map = json.loads(stem_map_file.read_text(encoding="utf-8")) if stem_map_file.is_file() else {}
        return seed_lm3_sqlite_and_assets(Path(lm3_work_root), builder_fn(input_dir, stem_map), run_name=run_name)

    return _mock_exec
