"""Interactive BYO spreadsheet (.csv/.tsv/.xlsx) preview, column-mapping, and SQLite voucher importer."""

from __future__ import annotations

import base64
import csv
import io
import os
from pathlib import Path
import re
import shutil
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union
import xml.etree.ElementTree as ET
import zipfile

from plantmatics.core.db.store.db import (
    append_curatorial_action,
    get_db_connection,
    upsert_vouchers_records,
)
from plantmatics.gui_backend.curation_service import (
    SUPPORTED_SCAN_EXTS,
    _SQLITE_WRITE_LOCK,
    _inspect_single_scan,
    assert_physical_voucher_record,
)
from plantmatics.gui_backend.project_scope_utils import voucher_matches_study_scope

CANONICAL_VOUCHER_FIELDS: Tuple[str, ...] = (
    "catalogNumber",
    "taxon",
    "latitude",
    "longitude",
    "date",
    "herbarium",
    "image_filename",
)

_FIELD_ALIASES: Dict[str, Tuple[str, ...]] = {
    "catalogNumber": (
        "catalognumber", "catalog_number", "catalog_no", "catno", "barcode",
        "voucher_id", "voucher", "specimen_id", "accession", "accession_number", "id",
    ),
    "taxon": (
        "species_standardized", "scientificname", "scientific_name", "taxon", "taxon_name",
        "species", "binomial", "determination", "accepted_name", "name",
    ),
    "latitude": ("decimallatitude", "decimal_latitude", "latitude", "lat", "y_coord"),
    "longitude": ("decimallongitude", "decimal_longitude", "longitude", "lon", "lng", "long", "x_coord"),
    "date": ("eventdate", "event_date", "collection_date", "date", "verbatim_date", "collected_date", "year"),
    "herbarium": ("institutioncode", "institution_code", "herbarium", "herbarium_code", "collectioncode", "ih_code"),
    "image_filename": (
        "image_filename", "filename", "image_path", "image_file", "scan_file",
        "scan_filename", "image", "file", "media_file", "photo",
    ),
}

_XLSX_NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def _norm_header(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name or "").strip().lower()).strip("_")


def _col_letters_to_idx(ref: str) -> int:
    m = re.match(r"([A-Za-z]+)", str(ref or ""))
    if not m:
        return 0
    idx = 0
    for ch in m.group(1).upper():
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return max(0, idx - 1)


def _read_xlsx_stdlib(raw_bytes: bytes) -> Tuple[List[str], List[Dict[str, str]]]:
    """Read first worksheet of an .xlsx workbook using only stdlib zipfile + ElementTree."""
    with zipfile.ZipFile(io.BytesIO(raw_bytes), "r") as zf:
        shared: List[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root_ss = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root_ss.findall(".//s:si", _XLSX_NS):
                parts = [t.text or "" for t in si.findall(".//s:t", _XLSX_NS)]
                shared.append("".join(parts))

        sheet_names = sorted(
            n for n in zf.namelist()
            if n.startswith("xl/worksheets/sheet") and n.endswith(".xml")
        )
        if not sheet_names:
            raise ValueError("XLSX archive contains no readable worksheet XML.")
        root_sh = ET.fromstring(zf.read(sheet_names[0]))

        matrix: List[List[str]] = []
        for row_el in root_sh.findall(".//s:sheetData/s:row", _XLSX_NS):
            cells: Dict[int, str] = {}
            max_col = -1
            for c_el in row_el.findall("s:c", _XLSX_NS):
                ref = c_el.attrib.get("r", "")
                c_idx = _col_letters_to_idx(ref) if ref else (max_col + 1)
                c_type = c_el.attrib.get("t", "")
                val = ""
                if c_type == "s":
                    v_el = c_el.find("s:v", _XLSX_NS)
                    if v_el is not None and (v_el.text or "").isdigit():
                        s_i = int(v_el.text or "0")
                        val = shared[s_i] if 0 <= s_i < len(shared) else ""
                elif c_type == "inlineStr":
                    val = "".join(t.text or "" for t in c_el.findall(".//s:t", _XLSX_NS))
                else:
                    v_el = c_el.find("s:v", _XLSX_NS)
                    val = (v_el.text or "") if v_el is not None else ""
                cells[c_idx] = val.strip()
                max_col = max(max_col, c_idx)
            if max_col >= 0:
                row_vals = [cells.get(i, "") for i in range(max_col + 1)]
                if any(v != "" for v in row_vals):
                    matrix.append(row_vals)

    if not matrix:
        return [], []
    headers = [h.strip() or f"col_{i + 1}" for i, h in enumerate(matrix[0])]
    rows: List[Dict[str, str]] = []
    for raw_r in matrix[1:]:
        padded = raw_r + [""] * max(0, len(headers) - len(raw_r))
        rows.append({headers[i]: padded[i] for i in range(len(headers))})
    return headers, rows


def parse_spreadsheet_rows(
    *,
    filename: str = "vouchers.csv",
    content_text: Optional[str] = None,
    content_base64: Optional[str] = None,
    file_path: Optional[Union[str, Path]] = None,
) -> Tuple[str, List[str], List[Dict[str, str]]]:
    """Parse `.csv`, `.tsv`, or `.xlsx` voucher tables into `(fmt, headers, rows)`."""
    eff_name = Path(file_path).name if file_path else (filename or "vouchers.csv")
    ext = Path(eff_name).suffix.lower()

    if ext == ".xlsx":
        if file_path is not None:
            raw = Path(file_path).expanduser().read_bytes()
        elif content_base64:
            raw = base64.b64decode(content_base64)
        else:
            raise ValueError("XLSX upload requires `file_path` or `content_base64`.")
        headers, rows = _read_xlsx_stdlib(raw)
        return "xlsx", headers, rows

    if file_path is not None:
        text = Path(file_path).expanduser().read_text(encoding="utf-8-sig")
    elif content_text is not None:
        text = content_text.lstrip("\ufeff")
    elif content_base64:
        text = base64.b64decode(content_base64).decode("utf-8-sig", errors="replace")
    else:
        raise ValueError("Provide `content_text`, `content_base64`, or `file_path` for spreadsheet preview.")

    first_line = next((ln for ln in text.splitlines() if ln.strip()), "")
    delim = "\t" if (ext in {".tsv", ".tab"} or ("\t" in first_line and "," not in first_line)) else ","
    fmt = "tsv" if delim == "\t" else "csv"
    reader = csv.DictReader(io.StringIO(text), delimiter=delim)
    headers = [str(h).strip() for h in (reader.fieldnames or []) if h is not None and str(h).strip()]
    rows = []
    for raw_row in reader:
        cleaned = {h: str(raw_row.get(h) or "").strip() for h in headers}
        if any(cleaned.values()):
            rows.append(cleaned)
    return fmt, headers, rows


def auto_map_voucher_columns(headers: Sequence[str]) -> Dict[str, str]:
    """Infer best-match canonical voucher field mapping from arbitrary user column headers."""
    norm_to_orig: Dict[str, str] = {}
    for h in headers:
        nh = _norm_header(h)
        if nh and nh not in norm_to_orig:
            norm_to_orig[nh] = h

    mapping: Dict[str, str] = {}
    used: set[str] = set()
    for field in CANONICAL_VOUCHER_FIELDS:
        aliases = _FIELD_ALIASES[field]
        matched = ""
        for alias in aliases:
            if alias in norm_to_orig and norm_to_orig[alias] not in used:
                matched = norm_to_orig[alias]
                break
        if not matched:
            for nh, orig in norm_to_orig.items():
                if orig in used:
                    continue
                if any(alias in nh for alias in aliases if len(alias) >= 4):
                    matched = orig
                    break
        mapping[field] = matched
        if matched:
            used.add(matched)
    return mapping


def preview_voucher_spreadsheet(
    *,
    filename: str = "vouchers.csv",
    content_text: Optional[str] = None,
    content_base64: Optional[str] = None,
    file_path: Optional[Union[str, Path]] = None,
    sample_limit: int = 8,
) -> Dict[str, Any]:
    """Inspect a user spreadsheet and return detected columns, sample rows, and smart auto-mapping."""
    fmt, headers, rows = parse_spreadsheet_rows(
        filename=filename,
        content_text=content_text,
        content_base64=content_base64,
        file_path=file_path,
    )
    return {
        "filename": Path(file_path).name if file_path else filename,
        "format": fmt,
        "headers": headers,
        "n_rows": len(rows),
        "sample_rows": rows[: max(1, int(sample_limit))],
        "suggested_mapping": auto_map_voucher_columns(headers),
        "canonical_fields": list(CANONICAL_VOUCHER_FIELDS),
    }


def _parse_float(val: Any) -> Optional[float]:
    s = str(val or "").strip()
    if not s:
        return None
    try:
        v = float(s)
        return v if v == v else None
    except ValueError:
        return None


def _parse_date_fields(raw_date: str) -> Dict[str, Any]:
    txt = str(raw_date or "").strip()
    if not txt:
        return {}
    if m := re.match(r"^(\d{4})[-/](\d{1,2})[-/](\d{1,2})", txt):
        y, mo, da = int(m.group(1)), int(m.group(2)), int(m.group(3))
        return {"eventDate": f"{y:04d}-{mo:02d}-{da:02d}", "year": y, "month": mo, "day": da}
    if m_y := re.search(r"\b(1[789]\d{2}|20\d{2})\b", txt):
        return {"eventDate": txt, "year": int(m_y.group(1))}
    return {"eventDate": txt}


def _index_local_image_folder(image_folder: Optional[Union[str, Path]]) -> Dict[str, Path]:
    if not image_folder:
        return {}
    root = Path(image_folder).expanduser()
    if not root.is_dir():
        return {}
    lookup: Dict[str, Path] = {}
    for p in sorted(root.iterdir()):
        if p.is_file() and p.suffix.lower() in SUPPORTED_SCAN_EXTS:
            lookup[p.name] = p
            lookup[p.name.lower()] = p
            lookup[p.stem] = p
            lookup[p.stem.lower()] = p
    return lookup


def import_mapped_voucher_table(
    *,
    db_path: Union[str, Path],
    filename: str = "vouchers.csv",
    column_mapping: Optional[Mapping[str, str]] = None,
    target_genus: str = "",
    content_text: Optional[str] = None,
    content_base64: Optional[str] = None,
    file_path: Optional[Union[str, Path]] = None,
    image_folder: Optional[Union[str, Path]] = None,
    copy_into_dir: Optional[Union[str, Path]] = None,
    curator_name: str = "Curator",
    curator_orcid: Optional[str] = None,
    study_scope: Optional[Mapping[str, Any]] = None,
    filter_to_study_scope: bool = False,
) -> Dict[str, Any]:
    """Import a column-mapped CSV/TSV/XLSX voucher table into SQLite, optionally matching local images."""
    fmt, headers, rows = parse_spreadsheet_rows(
        filename=filename,
        content_text=content_text,
        content_base64=content_base64,
        file_path=file_path,
    )
    effective_map = auto_map_voucher_columns(headers)
    if column_mapping:
        for field in CANONICAL_VOUCHER_FIELDS:
            if field in column_mapping:
                effective_map[field] = str(column_mapping[field] or "").strip()

    img_lookup = _index_local_image_folder(image_folder)
    dest_dir = Path(copy_into_dir) if copy_into_dir else None
    if dest_dir is not None:
        dest_dir.mkdir(parents=True, exist_ok=True)

    voucher_rows: List[Dict[str, Any]] = []
    rejected_cs = 0
    matched_images = 0
    out_of_scope_flagged = 0
    filtered_out_of_scope = 0

    for idx, raw in enumerate(rows, start=1):
        get_val = lambda f: str(raw.get(effective_map.get(f, ""), "")).strip()
        cat = get_val("catalogNumber") or f"BYO-{idx:05d}"
        taxon = get_val("taxon") or (f"{target_genus.strip()} sp." if target_genus.strip() else "Unassigned")
        herb = (get_val("herbarium") or "LOCAL").upper()
        lat = _parse_float(get_val("latitude"))
        lon = _parse_float(get_val("longitude"))
        if lat is not None and not (-90.0 <= lat <= 90.0):
            lat = None
        if lon is not None and not (-180.0 <= lon <= 180.0):
            lon = None
        img_ref = get_val("image_filename")

        candidate: Dict[str, Any] = {
            "catalogNumber": cat,
            "institutionCode": herb,
            "scientificName": taxon,
            "species_raw": taxon,
            "species_standardized": taxon,
            "determiner_tier": "Tier_1b_Author_Hypothesis",
            "basisOfRecord": str(raw.get("basisOfRecord") or raw.get("basis_of_record") or "PRESERVED_SPECIMEN"),
            "is_primary_duplicate": 1,
            "duplicate_count": 1,
            **_parse_date_fields(get_val("date")),
        }
        if lat is not None and lon is not None:
            candidate["decimalLatitude"] = lat
            candidate["decimalLongitude"] = lon
        for raw_k, dst_k in (("countryCode", "countryCode"), ("country_code", "countryCode"), ("country", "country"), ("stateProvince", "stateProvince"), ("state_province", "stateProvince"), ("state", "stateProvince"), ("typeStatus", "type_status"), ("type_status", "type_status")):
            if dst_k not in candidate and str(raw.get(raw_k) or "").strip():
                candidate[dst_k] = str(raw.get(raw_k)).strip()
        if img_ref:
            candidate["image_path"] = img_ref

        try:
            assert_physical_voucher_record({**raw, **candidate})
        except ValueError:
            rejected_cs += 1
            continue

        if study_scope and not voucher_matches_study_scope({**raw, **candidate}, study_scope):
            if filter_to_study_scope:
                filtered_out_of_scope += 1
                continue
            out_of_scope_flagged += 1
            candidate["georef_qc_status"] = "outside_study_scope_flagged"

        matched_p: Optional[Path] = None
        for key in (img_ref, Path(img_ref).name if img_ref else "", Path(img_ref).stem if img_ref else "", cat, cat.lower()):
            if key and key in img_lookup:
                matched_p = img_lookup[key]
                break
        if matched_p is not None and matched_p.is_file():
            matched_images += 1
            info = _inspect_single_scan(matched_p)
            eff_path = matched_p.resolve()
            if dest_dir is not None:
                target_p = dest_dir / matched_p.name
                if target_p.resolve() != matched_p.resolve():
                    tmp_p = dest_dir / f"{matched_p.name}.{os.getpid()}.tmp"
                    shutil.copy2(matched_p, tmp_p)
                    os.replace(tmp_p, target_p)
                eff_path = target_p.resolve()
            candidate["image_path"] = str(eff_path)
            candidate["image_sha256"] = info["sha256"]
            candidate["megapixels"] = info["megapixels"]
            candidate["file_size_kb"] = info["size_kb"]

        voucher_rows.append(candidate)

    with _SQLITE_WRITE_LOCK:
        conn = get_db_connection(db_path, init_schema=True)
        try:
            if voucher_rows:
                upsert_vouchers_records(conn, voucher_rows)
                for vrow in voucher_rows:
                    append_curatorial_action(
                        conn,
                        catalog_number=vrow["catalogNumber"],
                        action_type="IMPORT_BYO_SPREADSHEET",
                        curator_name=curator_name,
                        curator_orcid=curator_orcid,
                        new_value={"species_standardized": vrow["species_standardized"], "source_file": filename},
                        rationale=f"Imported via BYO {fmt.upper()} column mapper",
                        client_mode="gui",
                    )
        finally:
            conn.close()

    return {
        "format": fmt,
        "filename": filename,
        "n_imported": len(voucher_rows),
        "n_matched_images": matched_images,
        "rejected_citizen_science": rejected_cs,
        "n_out_of_scope_flagged": out_of_scope_flagged,
        "n_filtered_out_of_scope": filtered_out_of_scope,
        "catalog_numbers": [r["catalogNumber"] for r in voucher_rows],
        "column_mapping": effective_map,
    }
