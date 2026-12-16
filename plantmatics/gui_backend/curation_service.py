"""Strictly vouchered local scan/OCR intake and concurrent WAL-safe curatorial ledger service."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
import threading
import time
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from PIL import Image

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db import (
    append_curatorial_action,
    ensure_v2_curation_and_micro_schema,
    fetch_curatorial_actions,
    get_db_connection,
    upsert_tabular_organ_measurements,
    upsert_vouchers_records,
)
from plantmatics.vision.morphology.step02_bauplan_router import write_tps_landmarks_file
from plantmatics.vision.sidecars.step02_micro_organ_pipeline import (
    calibrate_pixels_per_mm_from_caliper,
    sanitize_trait_col_name,
)

Image.MAX_IMAGE_PIXELS = None

SUPPORTED_SCAN_EXTS = frozenset({".tif", ".tiff", ".jpg", ".jpeg", ".png", ".webp"})

_CITIZEN_SCIENCE_BLOCK_RE = re.compile(
    r"(?:\binaturalist\b|inaturalist\.org|inaturalist-open-data|human_?observation|citizen[_\s-]?science|obs\.inaturalist)",
    re.IGNORECASE,
)

_SQLITE_WRITE_LOCK = threading.RLock()


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def assert_physical_voucher_record(record: Mapping[str, Any]) -> None:
    """Reject unvouchered citizen-science observations (`iNaturalist` / `HumanObservation`)."""
    basis = str(record.get("basisOfRecord") or record.get("basis_of_record") or "PRESERVED_SPECIMEN").strip()
    if basis and basis.upper() in {"HUMAN_OBSERVATION", "HUMANOBSERVATION", "MACHINE_OBSERVATION", "MACHINEOBSERVATION", "OBSERVATION"}:
        raise ValueError(
            f"Rejected unvouchered citizen-science record ({basis}): Plantmatics restricts intake strictly to physical herbarium vouchers."
        )
    for key in ("institutionCode", "collectionCode", "datasetName", "data_source", "image_url", "image_path", "references", "source_url", "catalogNumber"):
        val = str(record.get(key) or "")
        if val and _CITIZEN_SCIENCE_BLOCK_RE.search(val):
            raise ValueError(
                f"Rejected unvouchered citizen-science source in '{key}' ({val}): iNaturalist observations are excluded from Plantmatics."
            )


def parse_ocr_label_draft(raw_text: str) -> Dict[str, Any]:
    """Parse raw OCR text from a herbarium sheet label into a structured Darwin Core draft."""
    txt = str(raw_text or "")
    out: Dict[str, Any] = {}
    if m_cat := re.search(r"\b([A-Z]{2,6}[-_\s]?0*\d{4,10})\b", txt):
        out["catalogNumber"] = re.sub(r"\s+", "", m_cat.group(1))
    if m_sp := re.search(r"\b([A-Z][a-z-]{2,}\s+(?:×\s*)?[a-z-]{3,}(?:\s+(?:var\.|subsp\.|ssp\.)\s+[a-z-]{3,})?)\b", txt):
        out["scientificName"] = re.sub(r"\s+", " ", m_sp.group(1)).strip()
    if m_col := re.search(r"(?:Coll\.?|Collector|Leg\.?)\s*[:.]?\s*([A-Z][A-Za-z.\s,'&-]{2,45}?)(?:\s+#?\s*(\d+[A-Za-z0-9-]*))?(?:\n|$|;)", txt, re.I):
        out["recordedBy"] = m_col.group(1).strip(" ,.;")
        if m_col.group(2):
            out["recordNumber"] = m_col.group(2).strip()
    if m_dt := re.search(r"\b(1[789]\d{2}|20\d{2})[-/](0?[1-9]|1[0-2])[-/](0?[1-9]|[12]\d|3[01])\b", txt):
        y, mo, da = int(m_dt.group(1)), int(m_dt.group(2)), int(m_dt.group(3))
        out["year"], out["month"], out["day"] = y, mo, da
        out["eventDate"] = f"{y:04d}-{mo:02d}-{da:02d}"
    if m_co := re.search(r"\b([A-Z][a-z]+(?:\s+[A-Z][a-z]+)?)\s+(?:Co\.|County|Parish)\b", txt):
        out["county"] = m_co.group(1).strip()
    if m_ll := re.search(r"(-?\d{1,2}\.\d{2,6})\s*[,\s;]+\s*(-?\d{1,3}\.\d{2,6})", txt):
        la, lo = float(m_ll.group(1)), float(m_ll.group(2))
        if -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0:
            out["decimalLatitude"], out["decimalLongitude"] = la, lo
    return out


def _inspect_single_scan(path: Path) -> Dict[str, Any]:
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    size_kb = round(path.stat().st_size / 1024.0, 2)
    with Image.open(path) as im:
        w, h = im.size
    mp = round((float(w) * float(h)) / 1_000_000.0, 3)
    return {"path": path, "sha256": sha, "width": int(w), "height": int(h), "megapixels": mp, "size_kb": size_kb}


def _load_metadata_map(metadata_csv: Optional[Union[str, Path]]) -> Dict[str, Dict[str, Any]]:
    if not metadata_csv:
        return {}
    p = Path(metadata_csv)
    if not p.is_file():
        raise FileNotFoundError(f"Metadata CSV not found: {p}")
    out: Dict[str, Dict[str, Any]] = {}
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            assert_physical_voucher_record(row)
            keys = [
                str(row.get("filename") or "").strip(),
                str(row.get("image_filename") or "").strip(),
                str(row.get("catalogNumber") or "").strip(),
            ]
            for k in keys:
                if k:
                    out[k] = dict(row)
                    out[Path(k).stem] = dict(row)
    return out


def import_local_herbarium_scans(
    scan_paths: Sequence[Union[str, Path]],
    *,
    db_path: Union[str, Path],
    metadata_csv: Optional[Union[str, Path]] = None,
    ocr_text_by_file: Optional[Mapping[str, str]] = None,
    institution_code: str = "LOCAL",
    curator_name: str = "Curator",
    curator_orcid: Optional[str] = None,
    copy_into_dir: Optional[Union[str, Path]] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Import local DSLR/flatbed herbarium scans + optional spreadsheet/OCR drafts into SQLite."""
    files: List[Path] = []
    for raw in scan_paths:
        p = Path(raw)
        if p.is_dir():
            files.extend(sorted(c for c in p.iterdir() if c.is_file() and c.suffix.lower() in SUPPORTED_SCAN_EXTS))
        elif p.is_file():
            if p.suffix.lower() not in SUPPORTED_SCAN_EXTS:
                raise ValueError(f"Unsupported local herbarium scan format '{p.suffix}' for {p.name}")
            files.append(p)
        else:
            raise FileNotFoundError(f"Local herbarium scan path not found: {p}")
    if not files:
        return {"n_imported": 0, "catalog_numbers": [], "records": []}

    meta_map = _load_metadata_map(metadata_csv)
    ocr_map = dict(ocr_text_by_file or {})
    base_cap = min(8, len(files))
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))
    if n_w <= 1 or len(files) < 2:
        inspected = [_inspect_single_scan(f) for f in files]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            inspected = list(pool.map(_inspect_single_scan, files))

    dest_root = Path(copy_into_dir) if copy_into_dir else None
    if dest_root is not None:
        dest_root.mkdir(parents=True, exist_ok=True)

    voucher_rows: List[Dict[str, Any]] = []
    for info in inspected:
        src: Path = info["path"]
        meta = dict(meta_map.get(src.name) or meta_map.get(src.stem) or {})
        ocr_raw = ocr_map.get(src.name) or ocr_map.get(src.stem) or ""
        if ocr_raw:
            parsed_ocr = parse_ocr_label_draft(ocr_raw)
            for k, v in parsed_ocr.items():
                meta.setdefault(k, v)
        cat = str(meta.get("catalogNumber") or src.stem).strip()
        meta["catalogNumber"] = cat
        meta.setdefault("institutionCode", institution_code)
        assert_physical_voucher_record(meta)

        eff_img_path = src.resolve()
        if dest_root is not None:
            target_p = dest_root / src.name
            if target_p.resolve() != src.resolve():
                tmp_p = dest_root / f"{src.name}.{os.getpid()}.tmp"
                shutil.copy2(src, tmp_p)
                os.replace(tmp_p, target_p)
            eff_img_path = target_p.resolve()

        sci = str(meta.get("scientificName") or meta.get("species_standardized") or "").strip()
        sp_std = str(meta.get("species_standardized") or sci).strip()
        row: Dict[str, Any] = {
            **meta,
            "catalogNumber": cat,
            "institutionCode": str(meta.get("institutionCode") or institution_code).strip().upper(),
            "scientificName": sci or sp_std or "Unassigned",
            "species_raw": str(meta.get("species_raw") or sci or sp_std or "Unassigned"),
            "species_standardized": sp_std or sci or "Unassigned",
            "determiner_tier": str(meta.get("determiner_tier") or "Tier_1b_Author_Hypothesis"),
            "image_path": str(eff_img_path),
            "image_sha256": info["sha256"],
            "megapixels": info["megapixels"],
            "file_size_kb": info["size_kb"],
            "is_primary_duplicate": 1,
            "duplicate_count": 1,
        }
        voucher_rows.append(row)

    with _SQLITE_WRITE_LOCK:
        conn = get_db_connection(db_path)
        try:
            upsert_vouchers_records(conn, voucher_rows)
            for vrow in voucher_rows:
                append_curatorial_action(
                    conn,
                    catalog_number=vrow["catalogNumber"],
                    action_type="IMPORT_LOCAL_VOUCHER",
                    curator_name=curator_name,
                    curator_orcid=curator_orcid,
                    new_value={"image_path": vrow["image_path"], "image_sha256": vrow["image_sha256"], "species_standardized": vrow["species_standardized"]},
                    rationale="Local vouchered herbarium scan intake",
                    client_mode="gui",
                )
        finally:
            conn.close()

    return {
        "n_imported": len(voucher_rows),
        "catalog_numbers": [r["catalogNumber"] for r in voucher_rows],
        "records": voucher_rows,
    }


def _retry_sqlite_write(fn: Any, *, retries: int = 8) -> Any:
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            with _SQLITE_WRITE_LOCK:
                return fn()
        except sqlite3.OperationalError as exc:
            last_exc = exc
            if "locked" not in str(exc).lower() and "busy" not in str(exc).lower():
                raise
            time.sleep(0.02 * (attempt + 1))
    raise RuntimeError(f"SQLite write failed after {retries} retries: {last_exc}")


def record_curatorial_action_safe(
    db_path: Union[str, Path],
    *,
    catalog_number: str,
    action_type: str,
    curator_name: str,
    plant_individual_id: int = 0,
    target_entity_id: Optional[str] = None,
    previous_value: Any = None,
    new_value: Any = None,
    curator_orcid: Optional[str] = None,
    rationale: Optional[str] = None,
    run_id: Optional[str] = None,
    client_mode: str = "gui",
    apply_db_mutation: bool = True,
) -> Dict[str, Any]:
    """Thread-safe, WAL-retryable curatorial ledger write with optional atomic DB state sync."""
    cat = str(catalog_number).strip()
    act = str(action_type).strip().upper()
    if not cat or not act or not str(curator_name or "").strip():
        raise ValueError("catalog_number, action_type, and curator_name are required")

    def _tx() -> Dict[str, Any]:
        conn = get_db_connection(db_path)
        try:
            ensure_v2_curation_and_micro_schema(conn)
            conn.execute("PRAGMA busy_timeout = 30000;")
            mutated_rows = 0
            if apply_db_mutation and new_value is not None:
                if act in {"DETERMINATION_APPROVE", "DETERMINATION_REASSIGN", "MARK_HYBRID"}:
                    if isinstance(new_value, Mapping):
                        new_sp = str(new_value.get("species_standardized") or new_value.get("scientificName") or "").strip()
                        new_tier = str(new_value.get("determiner_tier") or "").strip()
                    else:
                        new_sp = str(new_value).strip()
                        new_tier = ""
                    with conn:
                        if new_sp:
                            cur = conn.execute(
                                "UPDATE vouchers SET species_standardized = ?, identifiedBy = ?, determiner_tier = COALESCE(NULLIF(?, ''), determiner_tier) WHERE catalogNumber = ?;",
                                (new_sp, curator_name, new_tier, cat),
                            )
                            mutated_rows += int(cur.rowcount or 0)
                elif act in {"MASK_QC_EXCLUDE", "MASK_QC_INCLUDE"} and target_entity_id is not None:
                    pass_flag = 0 if act == "MASK_QC_EXCLUDE" else 1
                    reason_s = "GUI_CURATOR_EXCLUDED" if pass_flag == 0 else "PASS"
                    if str(target_entity_id).isdigit():
                        with conn:
                            cur = conn.execute(
                                "UPDATE extracted_leaves SET efa_qc_pass = ?, qc_flag_reason = ? WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?;",
                                (pass_flag, reason_s, cat, int(plant_individual_id), int(target_entity_id)),
                            )
                            mutated_rows += int(cur.rowcount or 0)
                elif act == "ORGAN_ZONE_OVERRIDE" and isinstance(new_value, Mapping):
                    zone_val = str(new_value.get("leaf_zone") or "").strip()
                    oid = target_entity_id or new_value.get("organ_id")
                    if zone_val and oid is not None and str(oid).isdigit():
                        with conn:
                            cur = conn.execute(
                                "UPDATE extracted_leaves SET leaf_zone = ? WHERE catalogNumber = ? AND leaf_id = ?;",
                                (zone_val, cat, int(oid)),
                            )
                            mutated_rows += int(cur.rowcount or 0)
                elif act in {"CALIBRATE_SCALE_2CLICK", "SCALE_RESCUE"} and isinstance(new_value, Mapping):
                    ppm = new_value.get("pixels_per_mm")
                    if ppm is None and all(k in new_value for k in ("p1", "p2", "known_mm")):
                        ppm = calibrate_pixels_per_mm_from_caliper(
                            tuple(new_value["p1"]), tuple(new_value["p2"]), float(new_value["known_mm"])
                        )
                    if ppm is not None and float(ppm) > 0.0:
                        with conn:
                            cur = conn.execute(
                                "UPDATE extracted_leaves SET pixels_per_mm = ?, is_calibrated_mm = 1, scale_source = 'gui_2click_caliper' WHERE catalogNumber = ?;",
                                (float(ppm), cat),
                            )
                            mutated_rows += int(cur.rowcount or 0)
                elif act == "SAVE_2D_LANDMARKS" and isinstance(new_value, Mapping):
                    lms = list(new_value.get("landmarks") or [])
                    ppm_lm = float(new_value.get("pixels_per_mm") or 0.0)
                    scale_mm = (1.0 / ppm_lm) if ppm_lm > 0.0 else 1.0
                    tab_rows = []
                    for idx_lm, lm in enumerate(lms, start=1):
                        if not isinstance(lm, Mapping):
                            continue
                        lx, ly = float(lm.get("x", 0.0)), float(lm.get("y", 0.0))
                        nm = sanitize_trait_col_name(str(lm.get("name") or f"lm{idx_lm:02d}"))
                        for axis, val in (("x", lx * scale_mm), ("y", ly * scale_mm)):
                            tab_rows.append({
                                "catalogNumber": cat, "plant_individual_id": int(plant_individual_id),
                                "trait_name": f"lm{idx_lm:02d}_{nm}_{axis}", "trait_value": round(val, 4),
                                "trait_unit": "mm" if ppm_lm > 0.0 else "px", "organ_class": "landmark_2d",
                                "measurement_method": "gui_lightbox_2d_clicker", "mfa_block_name": "Landmark_GPA",
                                "curator_orcid": curator_orcid, "qc_status": "PASS",
                            })
                    if tab_rows:
                        upsert_tabular_organ_measurements(conn, tab_rows)
                        mutated_rows += len(tab_rows)
                    tps_dir = Path(db_path).resolve().parent / "exports"
                    safe_cat = re.sub(r"[^A-Za-z0-9._-]+", "_", cat)
                    write_tps_landmarks_file(
                        [{"catalogNumber": cat, "landmarks": lms, "scale_mm_per_px": scale_mm}],
                        tps_dir / f"landmarks_{safe_cat}.tps",
                    )
                elif act == "SAVE_BENCH_TRAITS" and isinstance(new_value, Mapping):
                    entries = list(new_value.get("traits") or [])
                    tab_rows = []
                    for ent in entries:
                        if not isinstance(ent, Mapping):
                            continue
                        t_slug = sanitize_trait_col_name(str(ent.get("name") or ""))
                        if not t_slug or t_slug == "unnamed_trait":
                            continue
                        raw_val = ent.get("value")
                        unit_s = str(ent.get("unit") or "state").strip()
                        org_s = str(ent.get("organ") or "bench_organ").strip()
                        try:
                            num_val = float(raw_val)
                        except (TypeError, ValueError):
                            num_val = float(ent.get("state_index", 0.0))
                        tab_rows.append({
                            "catalogNumber": cat, "plant_individual_id": int(plant_individual_id),
                            "trait_name": f"bench_{t_slug}", "trait_value": num_val, "trait_unit": unit_s,
                            "organ_class": org_s, "measurement_method": "gui_bench_drawer",
                            "mfa_block_name": "Bench_Anatomy", "source_file": str(ent.get("state_label") or raw_val or ""),
                            "curator_orcid": curator_orcid, "qc_status": "PASS",
                        })
                    if tab_rows:
                        upsert_tabular_organ_measurements(conn, tab_rows)
                        mutated_rows += len(tab_rows)

            action_id = append_curatorial_action(
                conn,
                catalog_number=cat,
                action_type=act,
                curator_name=curator_name,
                plant_individual_id=int(plant_individual_id),
                target_entity_id=target_entity_id,
                previous_value=previous_value,
                new_value=new_value,
                curator_orcid=curator_orcid,
                rationale=rationale,
                run_id=run_id,
                client_mode=client_mode,
            )
            return {
                "action_id": action_id,
                "catalogNumber": cat,
                "action_type": act,
                "mutated_rows": mutated_rows,
                "recorded_at_utc": _utc_now_iso(),
            }
        finally:
            conn.close()

    return _retry_sqlite_write(_tx)


def get_curatorial_history(db_path: Union[str, Path], catalog_number: Optional[str] = None) -> List[Dict[str, Any]]:
    """Return ordered ORCID curatorial history rows from SQLite."""
    conn = get_db_connection(db_path)
    try:
        return fetch_curatorial_actions(conn, catalog_number=catalog_number)
    finally:
        conn.close()
