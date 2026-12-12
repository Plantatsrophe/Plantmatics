"""Herbarium write-back exporters (Symbiota, Specify 7, BRAHMS) and 300-DPI annotation slips."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from PIL import Image, ImageDraw, ImageFont

from plantmatics.core.db.store.db import fetch_curatorial_actions, get_db_connection
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows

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
    finally:
        conn.close()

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
            "DETERMINATION_APPROVE", "DETERMINATION_REASSIGN", "MARK_HYBRID", "IMPORT_LOCAL_VOUCHER",
        }:
            continue
        cat = str(act.get("catalogNumber") or "").strip()
        if not cat or (filter_set and cat not in filter_set):
            continue
        latest_det[cat] = act

    out_rows: List[Dict[str, Any]] = []
    for cat in sorted(latest_det):
        act = latest_det[cat]
        nv = _parse_json_safe(act.get("new_value_json"))
        vinfo = v_map.get(cat, {})
        taxon = str(nv.get("species_standardized") or nv.get("scientificName") or vinfo.get("species_standardized") or "").strip()
        inst = str(vinfo.get("institutionCode") or "").strip()
        det_by = str(act.get("curator_name") or "").strip()
        orcid = str(act.get("curator_orcid") or "").strip()
        date_iso = str(act.get("created_at_utc") or datetime.now(timezone.utc).strftime("%Y-%m-%d"))[:10]
        remarks = str(act.get("rationale") or f"Plantmatics {act.get('action_type')}").strip()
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
                "TypeStatus": vinfo.get("type_status", ""),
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


def _load_font(size: int, italic: bool = False, bold: bool = False) -> ImageFont.ImageFont:
    candidates: List[str] = []
    if italic:
        candidates.extend([
            "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf",
        ])
    elif bold:
        candidates.extend([
            "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf",
        ])
    else:
        candidates.extend([
            "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        ])
    for fp in candidates:
        if Path(fp).is_file():
            try:
                return ImageFont.truetype(fp, size=size)
            except OSError:
                continue
    return ImageFont.load_default()


def render_archival_annotation_slips(
    entries: Sequence[Mapping[str, Any]],
    *,
    out_png_path: Optional[Union[str, Path]] = None,
    out_pdf_path: Optional[Union[str, Path]] = None,
    herbarium_header: str = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP",
    dpi: int = 300,
) -> Dict[str, Any]:
    """Render printable 300-DPI archival herbarium annotation slips as PNG and/or multi-page PDF."""
    if not entries:
        return {"n_slips": 0, "n_pages": 0, "png_paths": [], "pdf_path": None}

    # Standard US Letter at 300 DPI: 2550 x 3300 px -> 2 cols x 5 rows = 10 archival slips per page
    page_w, page_h = int(8.5 * dpi), int(11.0 * dpi)
    margin_x, margin_y = int(0.45 * dpi), int(0.45 * dpi)
    gap_x, gap_y = int(0.20 * dpi), int(0.18 * dpi)
    cols, rows = 2, 5
    slip_w = (page_w - 2 * margin_x - (cols - 1) * gap_x) // cols
    slip_h = (page_h - 2 * margin_y - (rows - 1) * gap_y) // rows

    f_hdr = _load_font(int(0.095 * dpi), bold=True)
    f_tax = _load_font(int(0.155 * dpi), italic=True)
    f_body = _load_font(int(0.105 * dpi))
    f_small = _load_font(int(0.085 * dpi))

    pages: List[Image.Image] = []
    per_page = cols * rows
    for p_start in range(0, len(entries), per_page):
        chunk = entries[p_start : p_start + per_page]
        canvas = Image.new("RGB", (page_w, page_h), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        for idx, rec in enumerate(chunk):
            r_i, c_i = divmod(idx, cols)
            x0 = margin_x + c_i * (slip_w + gap_x)
            y0 = margin_y + r_i * (slip_h + gap_y)
            x1, y1 = x0 + slip_w, y0 + slip_h
            draw.rectangle([x0, y0, x1, y1], fill=(252, 250, 244), outline=(45, 52, 58), width=3)
            draw.line([x0 + 24, y0 + 78, x1 - 24, y0 + 78], fill=(140, 134, 122), width=2)
            draw.text((x0 + 28, y0 + 24), herbarium_header[:62], fill=(35, 42, 48), font=f_hdr)

            taxon = str(rec.get("species_standardized") or rec.get("scientificName") or "Unassigned").strip()
            cat = str(rec.get("catalogNumber") or "").strip()
            det_by = str(rec.get("curator_name") or rec.get("identifiedBy") or "").strip()
            orcid = str(rec.get("curator_orcid") or "").strip()
            dt = str(rec.get("dateIdentified") or rec.get("created_at_utc") or datetime.now(timezone.utc).strftime("%Y-%m-%d"))[:10]
            note = str(rec.get("rationale") or rec.get("identificationRemarks") or "Integrative verification").strip()

            draw.text((x0 + 28, y0 + 104), taxon[:46], fill=(18, 22, 26), font=f_tax)
            draw.text((x0 + 28, y0 + 188), f"Det.: {det_by}" + (f"  (ORCID: {orcid})" if orcid else ""), fill=(28, 34, 40), font=f_body)
            draw.text((x0 + 28, y0 + 236), f"Date: {dt}    Voucher: {cat}", fill=(28, 34, 40), font=f_body)
            draw.text((x0 + 28, y0 + 292), f"Note: {note[:66]}", fill=(72, 78, 84), font=f_small)
            draw.text((x0 + 28, y1 - 52), "Plantmatics 2.0 Archival Verification Ledger", fill=(110, 118, 124), font=f_small)
        pages.append(canvas)

    png_paths: List[str] = []
    if out_png_path is not None:
        base_p = Path(out_png_path)
        base_p.parent.mkdir(parents=True, exist_ok=True)
        for pi, im in enumerate(pages):
            target = base_p if len(pages) == 1 else base_p.with_name(f"{base_p.stem}_p{pi + 1}{base_p.suffix}")
            tmp_p = target.parent / f"{target.name}.{os.getpid()}.tmp.png"
            im.save(tmp_p, format="PNG", dpi=(dpi, dpi))
            os.replace(tmp_p, target)
            png_paths.append(str(target))

    pdf_out_str: Optional[str] = None
    if out_pdf_path is not None:
        pdf_p = Path(out_pdf_path)
        pdf_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_pdf = pdf_p.parent / f"{pdf_p.name}.{os.getpid()}.tmp.pdf"
        pages[0].save(
            tmp_pdf,
            format="PDF",
            resolution=float(dpi),
            save_all=True,
            append_images=pages[1:],
        )
        os.replace(tmp_pdf, pdf_p)
        pdf_out_str = str(pdf_p)

    return {"n_slips": len(entries), "n_pages": len(pages), "png_paths": png_paths, "pdf_path": pdf_out_str}
