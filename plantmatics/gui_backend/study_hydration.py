"""Study-scoped SQLite voucher hydration, safe media containment, and harvester ingestion."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence
from urllib.parse import quote

from plantmatics.core.db.store.db import get_db_connection, upsert_vouchers_records
from plantmatics.core.db.store.db_type_designations import list_active_type_designations
from plantmatics.core.runtime.io_utils import safe_finite_float
from plantmatics.gui_backend.study_organ_hydration import (
    load_voucher_organ_regions,
    load_voucher_scale_calibrations,
)
from plantmatics.gui_backend.ui_contracts import build_voucher_evidence_pills

_STUDY_ID_RE = re.compile(r"^[a-zA-Z0-9_-]{1,64}$")
_ALLOWED_MEDIA_EXTS = frozenset({".jpg", ".jpeg", ".png", ".webp", ".tif", ".tiff", ".svg"})

_PILL_CUTOFFS: Dict[str, tuple[str, str, str]] = {
    "Morph": ("CDA / Morphospace", "chi2 p < 0.01", "fig04b_gmm_cda_morphometrics.png"),
    "Niche": ("Rhizosphere / SDM", "Nunes-Pearson p < 0.05", "fig05a_ecological_niche_and_rf_importance.png"),
    "Pheno": ("Circular Phenophase", "Hopkins alpha = 0.05", "fig05b_hopkins_circular_phenology.png"),
    "DNA": ("Phylogenomic / Ploidy", "gdi > 0.70 or phylo tier", "fig06a_genomic_pcoa_tree_concordance.png"),
    "Type": ("Type Control", "ICN basionym priority", "fig07a_integrative_taxonomic_synthesis.png"),
}


def resolve_study_dir(studies_root: Path, study_id: str) -> Path:
    """Validate `study_id` and return the resolved study directory containing `study.json`."""
    sid = str(study_id or "").strip()
    if not _STUDY_ID_RE.match(sid):
        raise ValueError(f"Invalid study_id '{study_id}'.")
    root_res = Path(studies_root).resolve()
    cand = (root_res / sid).resolve()
    if not cand.is_relative_to(root_res) or cand == root_res:
        raise ValueError(f"Study path escapes root for '{study_id}'.")
    if not (cand / "study.json").is_file():
        raise FileNotFoundError(f"Study '{sid}' does not exist.")
    return cand


def resolve_safe_study_media_path(study_dir: Path, rel_path: str) -> Path:
    """Resolve a media path strictly inside `study_dir`, blocking traversal and non-image files."""
    clean_rel = str(rel_path or "").strip().lstrip("/")
    if not clean_rel or ".." in Path(clean_rel).parts:
        raise PermissionError("Path traversal blocked for study media request.")
    root_res = Path(study_dir).resolve()
    cand = (root_res / clean_rel).resolve()
    if not cand.is_relative_to(root_res):
        raise PermissionError("Requested media file lies outside the active study directory.")
    if cand.suffix.lower() not in _ALLOWED_MEDIA_EXTS:
        raise PermissionError(f"Unsupported media file type '{cand.suffix}'.")
    if not cand.is_file():
        raise FileNotFoundError(f"Study media file not found: {clean_rel}")
    return cand


def _format_study_image_uri(raw_path: str, study_dir: Path, study_id: str) -> str:
    txt = str(raw_path or "").strip()
    if not txt:
        return ""
    if txt.startswith(("/tutorial_assets/", "/api/v2/projects/", "/api/v2/media/")):
        return txt
    if txt.startswith("https://"):
        return f"/api/v2/media/remote-proxy?url={quote(txt, safe='')}"
    if txt.startswith("http://127.0.0.1") or txt.startswith("http://localhost"):
        return txt
    p = Path(txt)
    if not p.is_absolute():
        p = (study_dir / p).resolve()
    else:
        p = p.resolve()
    root_res = study_dir.resolve()
    if p.is_file() and p.is_relative_to(root_res):
        rel = p.relative_to(root_res).as_posix()
        return f"/api/v2/projects/{quote(study_id, safe='')}/media/{quote(rel, safe='/')}"
    return ""


def _to_gui_evidence_pills(row: Mapping[str, Any]) -> List[Dict[str, Any]]:
    ev = build_voucher_evidence_pills(row)
    out: List[Dict[str, Any]] = []
    for pill in ev.get("pills") or ():
        st = str(pill.get("stream") or "Morph")
        lbl, cut, plate = _PILL_CUTOFFS.get(st, (st, "Study threshold", "fig07a_integrative_taxonomic_synthesis.png"))
        out.append({
            "stream": st,
            "status": str(pill.get("state") or "neutral"),
            "color": str(pill.get("color") or "#7F8C99"),
            "metric_label": lbl,
            "metric_value": str(pill.get("metric") or "Not scored"),
            "cutoff": cut,
            "explanation": str(pill.get("explanation") or ""),
            "target_plate": plate,
        })
    return out


def _read_latest_evidence_manifest(study_dir: Path) -> Optional[Dict[str, Any]]:
    candidates = [
        study_dir / "outputs" / "reports" / "step07_evidence_manifest.json",
        study_dir / "runs" / "latest" / "outputs" / "reports" / "step07_evidence_manifest.json",
    ]
    runs_dir = study_dir / "runs"
    if runs_dir.is_dir():
        for sub in sorted(runs_dir.iterdir(), reverse=True):
            p = sub / "outputs" / "reports" / "step07_evidence_manifest.json"
            if p.is_file():
                candidates.insert(0, p)
                break
    for cand in candidates:
        if cand.is_file():
            try:
                raw = json.loads(cand.read_text(encoding="utf-8"))
                if isinstance(raw, dict):
                    return raw
            except Exception:
                continue
    return None


def _format_study_thumb_uri(sheet_uri: str, width: int = 320) -> str:
    if not sheet_uri or not sheet_uri.startswith("/api/v2/projects/"):
        return sheet_uri
    sep = "&" if "?" in sheet_uri else "?"
    return f"{sheet_uri}{sep}w={int(width)}&fmt=webp"


def _resolve_latest_run_id(conn: sqlite3.Connection) -> Optional[str]:
    for sql in (
        "SELECT run_id FROM pipeline_runs ORDER BY COALESCE(end_timestamp, start_timestamp) DESC, run_id DESC LIMIT 1;",
        "SELECT MAX(run_id) FROM triage_queue;",
        "SELECT MAX(run_id) FROM otu_morphometrics;",
    ):
        try:
            row = conn.execute(sql).fetchone()
            if row and row[0]:
                return str(row[0]).strip()
        except sqlite3.OperationalError:
            continue
    return None


def _ensure_hydration_indexes(conn: sqlite3.Connection) -> None:
    for ddl in (
        "CREATE INDEX IF NOT EXISTS idx_triage_run_cat ON triage_queue(run_id, catalogNumber);",
        "CREATE INDEX IF NOT EXISTS idx_micro_cat ON micro_organ_images(catalogNumber);",
    ):
        try:
            conn.execute(ddl)
        except sqlite3.OperationalError:
            pass


def _load_table_lookup(conn: sqlite3.Connection, sql: str, params: Sequence[Any] = ()) -> Dict[str, Dict[str, Any]]:
    try:
        cur = conn.execute(sql, tuple(params))
        cols = [d[0] for d in cur.description]
        out: Dict[str, Dict[str, Any]] = {}
        for row in cur.fetchall():
            rec = dict(zip(cols, row))
            cat = str(rec.get("catalogNumber") or "").strip()
            if cat and cat not in out:
                out[cat] = rec
        return out
    except sqlite3.OperationalError:
        return {}


def load_study_vouchers(study_dir: Path, study_id: str, *, limit: int = 2000, mode: str = "full") -> Dict[str, Any]:
    """Hydrate run-scoped SQLite vouchers, triage metrics, and study-scoped media URIs."""
    meta_p = study_dir / "study.json"
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    db_path = Path(meta.get("db_path") or (study_dir / "plantmatics.sqlite"))
    conn = get_db_connection(db_path=db_path, init_schema=True)
    is_summary = str(mode or "full").strip().lower() == "summary"
    try:
        _ensure_hydration_indexes(conn)
        latest_run = _resolve_latest_run_id(conn)
        cur = conn.execute("SELECT * FROM vouchers ORDER BY catalogNumber ASC LIMIT ?;", (int(limit),))
        v_cols = [d[0] for d in cur.description]
        v_rows = [dict(zip(v_cols, r)) for r in cur.fetchall()]
        morph_cols = (
            "catalogNumber, PC1, PC2, mean_blade_length_cm AS blade_length_cm, mean_blade_width_cm AS blade_width_cm, "
            "mean_lobe_depth_ratio AS lobe_depth_ratio, mean_vest_density AS vest_density, capitula_count"
        )
        if latest_run:
            triage_by_cat = _load_table_lookup(conn, "SELECT * FROM triage_queue WHERE run_id = ? ORDER BY catalogNumber ASC;", (latest_run,))
            morph_by_cat = _load_table_lookup(conn, f"SELECT {morph_cols} FROM otu_morphometrics WHERE run_id = ?;", (latest_run,))
        else:
            triage_by_cat = _load_table_lookup(conn, "SELECT * FROM triage_queue ORDER BY run_id DESC, catalogNumber ASC;")
            morph_by_cat = _load_table_lookup(conn, f"SELECT {morph_cols} FROM otu_morphometrics ORDER BY run_id DESC;")
        micro_map: Dict[str, List[Dict[str, Any]]] = {}
        if not is_summary:
            try:
                m_cur = conn.execute(
                    "SELECT catalogNumber, organ_class, magnification_x, image_path FROM micro_organ_images ORDER BY micro_image_id;"
                )
                for cat, organ, mag, img_p in m_cur.fetchall():
                    uri = _format_study_image_uri(str(img_p or ""), study_dir, study_id)
                    if uri:
                        mag_lbl = f"{float(mag):.0f}x" if safe_finite_float(mag) else "detail"
                        micro_map.setdefault(str(cat), []).append({
                            "organ": str(organ or "Micro Organ"),
                            "magnification": mag_lbl,
                            "image_uri": uri,
                            "thumb_uri": _format_study_thumb_uri(uri, 240),
                        })
            except sqlite3.OperationalError:
                pass
        organ_regions_map = {} if is_summary else load_voucher_organ_regions(conn, study_dir=study_dir)
        scale_map = {} if is_summary else load_voucher_scale_calibrations(conn)
        desig_by_cat: Dict[str, Dict[str, Any]] = {}
        for td in list_active_type_designations(conn):
            cn_d = str(td.get("catalogNumber") or "").strip()
            if cn_d and (cn_d not in desig_by_cat or bool(td.get("is_primary_type"))):
                desig_by_cat[cn_d] = td
    finally:
        conn.close()

    hydrated: List[Dict[str, Any]] = []
    for row in v_rows:
        cat = str(row.get("catalogNumber") or "").strip()
        if not cat:
            continue
        merged: Dict[str, Any] = {**row, **morph_by_cat.get(cat, {}), **triage_by_cat.get(cat, {})}
        sp = str(merged.get("species_standardized") or merged.get("scientificName") or f"{meta.get('target_genus', 'Taxon')} sp.").strip()
        t_stat = str(merged.get("triage_status") or merged.get("status_call") or ("Pending_Review" if latest_run else "Pending_Run")).strip()
        rec_tx = str(merged.get("recommended_taxon") or sp).strip()
        type_raw = str(merged.get("type_status") or "").strip()
        is_type = bool(type_raw and type_raw.lower() not in {"none", "not a type", "false", "0"})
        td = desig_by_cat.get(cat)
        td_badge = str(td.get("type_status_badge") or "") if td else ""
        td_cid = str(td.get("concept_id") or "") if td else ""
        lat = safe_finite_float(merged.get("decimalLatitude"))
        lon = safe_finite_float(merged.get("decimalLongitude"))
        sheet_uri = _format_study_image_uri(
            str(merged.get("image_path") or merged.get("image_url") or ""), study_dir, study_id
        )
        thumb_uri = _format_study_thumb_uri(sheet_uri, 320)
        if is_summary:
            hydrated.append({
                "catalogNumber": cat,
                "plant_individual_id": int(merged.get("plant_individual_id") or 0),
                "institutionCode": str(merged.get("institutionCode") or "LOCAL"),
                "species_standardized": sp,
                "recommended_taxon": rec_tx,
                "triage_status": t_stat,
                "determiner_tier": str(merged.get("determiner_tier") or ("Tier_0_Type_Anchor" if is_type else "Tier_2_Standard")),
                "is_type_specimen": is_type or bool(td),
                "designated_type_status": td_badge,
                "designated_type_concept_id": td_cid,
                "county": str(merged.get("county") or ""),
                "stateProvince": str(merged.get("stateProvince") or ""),
                "decimalLatitude": float(lat) if lat is not None else 0.0,
                "decimalLongitude": float(lon) if lon is not None else 0.0,
                "PC1": float(safe_finite_float(merged.get("PC1")) or 0.0),
                "PC2": float(safe_finite_float(merged.get("PC2")) or 0.0),
                "sheet_image_uri": sheet_uri,
                "thumb_image_uri": thumb_uri,
                "summary_only": True,
            })
            continue
        ppm_val, is_cal_mm = scale_map.get(cat, (float(safe_finite_float(merged.get("pixels_per_mm")) or 0.0), False))
        pills = _to_gui_evidence_pills({**merged, "species_standardized": sp, "triage_status": t_stat, "recommended_taxon": rec_tx, "is_type_specimen": is_type}) if latest_run else []
        hydrated.append({
            "catalogNumber": cat,
            "plant_individual_id": int(merged.get("plant_individual_id") or 0),
            "institutionCode": str(merged.get("institutionCode") or "LOCAL"),
            "species_standardized": sp,
            "recommended_taxon": rec_tx,
            "triage_status": t_stat,
            "determiner_tier": str(merged.get("determiner_tier") or ("Tier_0_Type_Anchor" if is_type else "Tier_2_Standard")),
            "is_type_specimen": is_type or bool(td),
            "designated_type_status": td_badge,
            "designated_type_concept_id": td_cid,
            "recordedBy": str(merged.get("recordedBy") or "Herbarium Collector"),
            "recordNumber": str(merged.get("recordNumber") or "s.n."),
            "eventDate": str(merged.get("eventDate") or "s.d."),
            "countryCode": str(merged.get("countryCode") or ""),
            "stateProvince": str(merged.get("stateProvince") or ""),
            "county": str(merged.get("county") or ""),
            "locality": str(merged.get("locality") or ""),
            "decimalLatitude": float(lat) if lat is not None else 0.0,
            "decimalLongitude": float(lon) if lon is not None else 0.0,
            "datasetKey": str(merged.get("gbif_key") or merged.get("data_source") or ""),
            "PC1": float(safe_finite_float(merged.get("PC1")) or 0.0),
            "PC2": float(safe_finite_float(merged.get("PC2")) or 0.0),
            "blade_length_cm": float(safe_finite_float(merged.get("blade_length_cm")) or 0.0),
            "blade_width_cm": float(safe_finite_float(merged.get("blade_width_cm")) or 0.0),
            "lobe_depth_ratio": float(safe_finite_float(merged.get("lobe_depth_ratio")) or 0.0),
            "vest_density": float(safe_finite_float(merged.get("vest_density")) or 0.0),
            "capitula_count": float(safe_finite_float(merged.get("capitula_count")) or 0.0),
            "pixels_per_mm": ppm_val,
            "is_calibrated_mm": is_cal_mm,
            "sheet_image_uri": sheet_uri,
            "thumb_image_uri": thumb_uri,
            "micro_images": micro_map.get(cat, []),
            "organ_regions": organ_regions_map.get(cat, []),
            "pills": pills,
            "pill_states": {p["stream"]: p["status"] for p in pills},
        })

    if int(meta.get("voucher_count") or 0) != len(hydrated):
        meta["voucher_count"] = len(hydrated)
        meta["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        tmp = meta_p.parent / f"{meta_p.name}.{os.getpid()}.tmp"
        tmp.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
        os.replace(tmp, meta_p)

    meta["has_completed_run"] = bool(latest_run)
    return {
        "study": meta,
        "voucher_count": len(hydrated),
        "vouchers": hydrated,
        "has_completed_run": bool(latest_run),
        "latest_run_id": latest_run,
        "evidence_manifest": _read_latest_evidence_manifest(study_dir),
    }


def ingest_harvest_records_into_study_db(db_path: Path, records: Sequence[Mapping[str, Any]], *, target_genus: str = "") -> int:
    """Persist fused multi-portal voucher rows directly into a Study's SQLite `vouchers` table."""
    if not records:
        return 0
    prepared: List[Dict[str, Any]] = []
    for idx, rec in enumerate(records, start=1):
        cat = str(rec.get("catalogNumber") or rec.get("persistent_specimen_pid") or f"HARVEST_{idx:05d}").strip()
        sci = str(rec.get("scientificName") or rec.get("species_standardized") or target_genus or "Plantae sp.").strip()
        img_uri = str(rec.get("image_path") or rec.get("image_preview") or "").strip()
        if not img_uri and isinstance(rec.get("media"), list) and rec["media"]:
            first_m = rec["media"][0]
            if isinstance(first_m, Mapping):
                img_uri = str(first_m.get("identifier") or "").strip()
        prepared.append({
            "catalogNumber": cat,
            "institutionCode": str(rec.get("institutionCode") or "HERB"),
            "scientificName": sci,
            "species_raw": sci,
            "species_standardized": str(rec.get("species_standardized") or sci),
            "recordedBy": str(rec.get("recordedBy") or ""),
            "recordNumber": str(rec.get("recordNumber") or ""),
            "eventDate": str(rec.get("eventDate") or (str(rec["year"]) if rec.get("year") else "")),
            "year": rec.get("year"),
            "county": str(rec.get("county") or ""),
            "stateProvince": str(rec.get("stateProvince") or ""),
            "locality": str(rec.get("locality") or ""),
            "decimalLatitude": rec.get("decimalLatitude"),
            "decimalLongitude": rec.get("decimalLongitude"),
            "type_status": str(rec.get("typeStatus") or rec.get("type_status") or ""),
            "georef_qc_status": str(rec.get("georef_qc_status") or "valid"),
            "is_centroid_or_inst_coord": 1 if rec.get("is_centroid_or_inst_coord") else 0,
            "coord_quarantine_reason": str(rec.get("coord_quarantine_reason") or ""),
            "data_source": str(rec.get("data_source") or rec.get("_portal_label") or "MultiPortal"),
            "gbif_key": str(rec.get("gbif_download_doi") or rec.get("gbifID") or ""),
            "image_path": img_uri,
        })
    conn = get_db_connection(db_path=db_path, init_schema=True)
    try:
        return int(upsert_vouchers_records(conn, prepared))
    finally:
        conn.close()
