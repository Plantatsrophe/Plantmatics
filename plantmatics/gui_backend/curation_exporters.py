"""Herbarium write-back exporters (Symbiota, Specify 7, BRAHMS) and 300-DPI annotation slips."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from plantmatics.core.db.store.db import fetch_curatorial_actions, get_db_connection
from plantmatics.core.db.store.db_type_designations import list_active_type_designations
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows
from plantmatics.gui_backend.annotation_slip_renderer import render_archival_annotation_slips

SYMBIOTA_DWC_COLS: Tuple[str, ...] = (
    "catalogNumber", "institutionCode", "sciname", "identifiedBy", "identifiedByID",
    "dateIdentified", "identificationRemarks", "identificationVerificationStatus",
)
SPECIFY7_DWC_COLS: Tuple[str, ...] = (
    "CatalogNumber", "InstitutionCode", "TaxonFullName", "Determiner", "DeterminerORCID",
    "DeterminedDate", "IsCurrent", "Remarks", "TypeStatus",
)
BRAHMS_DWC_COLS: Tuple[str, ...] = (
    "BARCODE", "HERBARIUM", "GENUS", "SP1", "DETBY", "DETORCID", "DETDATE", "DETNOTES",
)

_PORTAL_COLUMNS: Dict[str, Tuple[str, ...]] = {
    "symbiota": SYMBIOTA_DWC_COLS,
    "specify7": SPECIFY7_DWC_COLS,
    "brahms": BRAHMS_DWC_COLS,
}


def _parse_json_safe(raw: Any) -> Dict[str, Any]:
    if isinstance(raw, Mapping):
        return dict(raw)
    if isinstance(raw, str) and raw.strip():
        try:
            obj = json.loads(raw)
            return obj if isinstance(obj, dict) else {}
        except json.JSONDecodeError:
            return {}
    return {}


def _split_genus_epithet(taxon: str) -> Tuple[str, str]:
    parts = str(taxon or "").strip().split()
    if len(parts) >= 2:
        return parts[0], " ".join(parts[1:])
    return (parts[0], "") if parts else ("", "")


def export_herbarium_dwc_writeback(
    db_path: Union[str, Path],
    out_csv_path: Union[str, Path],
    *,
    target_portal: str = "symbiota",
    catalog_numbers: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Export ORCID-stamped curatorial determinations for Symbiota, Specify 7, or BRAHMS."""
    portal = str(target_portal or "symbiota").strip().lower()
    if portal not in _PORTAL_COLUMNS:
        raise ValueError(f"Unsupported herbarium portal '{target_portal}'; valid: {sorted(_PORTAL_COLUMNS)}")

    conn = get_db_connection(db_path)
    try:
        actions = fetch_curatorial_actions(conn)
        v_rows = conn.execute(
            "SELECT catalogNumber, institutionCode, species_standardized, scientificName, type_status FROM vouchers;"
        ).fetchall()
        desig_rows = list_active_type_designations(conn)
    finally:
        conn.close()

    desig_by_cat: Dict[str, Dict[str, Any]] = {}
    for dr in desig_rows:
        cn = str(dr.get("catalogNumber") or "").strip()
        if cn and (cn not in desig_by_cat or bool(dr.get("is_primary_type"))):
            desig_by_cat[cn] = dr

    v_map = {
        str(r[0]): {
            "institutionCode": str(r[1] or "").strip(),
            "species_standardized": str(r[2] or r[3] or "").strip(),
            "type_status": str(r[4] or "").strip(),
        }
        for r in v_rows
    }
    filter_set = {str(c).strip() for c in (catalog_numbers or ()) if str(c).strip()}

    latest_det: Dict[str, Dict[str, Any]] = {}
    for act in actions:
        if str(act.get("action_type") or "").upper() not in {
            "DETERMINATION_APPROVE", "DETERMINATION_REASSIGN", "MARK_HYBRID",
            "IMPORT_LOCAL_VOUCHER", "DESIGNATE_TYPE_SPECIMEN",
        }:
            continue
        cat = str(act.get("catalogNumber") or "").strip()
        if not cat or (filter_set and cat not in filter_set):
            continue
        latest_det[cat] = act

    for cat, dr in desig_by_cat.items():
        if cat in latest_det or (filter_set and cat not in filter_set):
            continue
        latest_det[cat] = {
            "catalogNumber": cat, "action_type": "DESIGNATE_TYPE_SPECIMEN",
            "curator_name": dr.get("curator_name") or "", "curator_orcid": dr.get("curator_orcid") or "",
            "created_at_utc": dr.get("designated_at_utc") or "", "rationale": dr.get("rationale") or "",
            "new_value_json": "{}",
        }

    out_rows: List[Dict[str, Any]] = []
    for cat in sorted(latest_det):
        act = latest_det[cat]
        nv = _parse_json_safe(act.get("new_value_json"))
        vinfo = v_map.get(cat, {})
        dinfo = desig_by_cat.get(cat)
        taxon = str(
            (dinfo.get("display_taxon_label") if dinfo else "")
            or nv.get("species_standardized") or nv.get("scientificName") or vinfo.get("species_standardized") or ""
        ).strip()
        inst = str((dinfo.get("institutionCode") if dinfo else "") or vinfo.get("institutionCode") or "").strip()
        type_badge = str((dinfo.get("type_status_badge") if dinfo else "") or vinfo.get("type_status") or "").strip()
        det_by = str(act.get("curator_name") or "").strip()
        orcid = str(act.get("curator_orcid") or "").strip()
        date_iso = str(act.get("created_at_utc") or datetime.now(timezone.utc).strftime("%Y-%m-%d"))[:10]
        remarks = str(act.get("rationale") or f"Plantmatics {act.get('action_type')}").strip()
        if type_badge and type_badge not in remarks:
            remarks = f"{remarks} [TypeStatus: {type_badge}]".strip()
        if portal == "symbiota":
            out_rows.append({
                "catalogNumber": cat,
                "institutionCode": inst,
                "sciname": taxon,
                "identifiedBy": det_by,
                "identifiedByID": f"https://orcid.org/{orcid}" if (orcid and not orcid.startswith("http")) else orcid,
                "dateIdentified": date_iso,
                "identificationRemarks": remarks,
                "identificationVerificationStatus": "Verified (Plantmatics ORCID Ledger)",
            })
        elif portal == "specify7":
            out_rows.append({
                "CatalogNumber": cat,
                "InstitutionCode": inst,
                "TaxonFullName": taxon,
                "Determiner": det_by,
                "DeterminerORCID": orcid,
                "DeterminedDate": date_iso,
                "IsCurrent": "TRUE",
                "Remarks": remarks,
                "TypeStatus": type_badge,
            })
        else:
            gen, sp1 = _split_genus_epithet(taxon)
            out_rows.append({
                "BARCODE": cat,
                "HERBARIUM": inst,
                "GENUS": gen,
                "SP1": sp1,
                "DETBY": det_by,
                "DETORCID": orcid,
                "DETDATE": date_iso,
                "DETNOTES": remarks,
            })

    out_p = Path(out_csv_path)
    atomic_write_csv_rows(out_p, list(_PORTAL_COLUMNS[portal]), out_rows)
    return {"portal": portal, "n_exported": len(out_rows), "output_path": str(out_p)}


__all__ = [
    "SYMBIOTA_DWC_COLS",
    "SPECIFY7_DWC_COLS",
    "BRAHMS_DWC_COLS",
    "export_herbarium_dwc_writeback",
    "render_archival_annotation_slips",
]
