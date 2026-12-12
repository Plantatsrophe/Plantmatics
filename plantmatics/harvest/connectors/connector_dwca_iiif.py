"""Universal DwC-A (.zip/dir), IIIF Presentation v2/v3 Manifest, and compliant JSTOR Citation Bridge."""

from __future__ import annotations

import io
from pathlib import Path
import re
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple
import zipfile

import pandas as pd

from plantmatics.harvest.connectors.connector_base import (
    clean_str,
    connector_http_json,
    normalize_portal_record,
)

_JSTOR_SPECIMEN_RE = re.compile(
    r"(?:10\.5555/al\.ap\.specimen\.|plants\.jstor\.org/stable/(?:10\.5555/al\.ap\.specimen\.)?)"
    r"([a-z]{1,6})[-_]?([a-z0-9-]+)",
    re.IGNORECASE,
)


def _read_delimited_bytes(raw: bytes) -> pd.DataFrame:
    """Parse CSV or TSV DwC-A member bytes across UTF-8, Windows-1252, and Latin-1."""
    sample = raw[:4096].decode("latin1", errors="ignore")
    first_line = sample.splitlines()[0] if sample.splitlines() else ""
    sep = "\t" if first_line.count("\t") > first_line.count(",") else ","
    for enc in ("utf-8-sig", "cp1252", "latin1"):
        try:
            return pd.read_csv(io.BytesIO(raw), sep=sep, low_memory=False, encoding=enc)
        except UnicodeDecodeError:
            continue
    return pd.read_csv(io.BytesIO(raw), sep=sep, low_memory=False, encoding="latin1", encoding_errors="replace")


def _read_dwca_member(source: Path, candidates: Sequence[str]) -> pd.DataFrame:
    if source.is_dir():
        for name in candidates:
            fp = source / name
            if fp.is_file():
                return _read_delimited_bytes(fp.read_bytes())
        return pd.DataFrame()
    if source.is_file() and source.suffix.lower() == ".zip":
        with zipfile.ZipFile(source, "r") as zf:
            by_lower = {Path(n).name.lower(): n for n in zf.namelist()}
            for cand in candidates:
                hit = by_lower.get(cand.lower())
                if hit:
                    return _read_delimited_bytes(zf.read(hit))
    elif source.is_file() and source.suffix.lower() in {".csv", ".tsv", ".txt"}:
        return _read_delimited_bytes(source.read_bytes())
    return pd.DataFrame()


def load_universal_dwca_records(
    source_path: Path,
    *,
    allowed_genera: Optional[Set[str]] = None,
    require_image: bool = False,
    portal_label: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Ingest ANY global Darwin Core Archive (.zip, folder, or CSV/TSV) for any vascular taxon."""
    src = Path(source_path)
    if not src.exists():
        return []
    occ_df = _read_dwca_member(src, ("occurrence.txt", "occurrences.csv", "occurrence.csv", "occurrences.txt"))
    if occ_df.empty:
        return []
    mm_df = _read_dwca_member(src, ("multimedia.txt", "multimedia.csv", "images.csv", "media.txt", "media.csv"))
    ident_df = _read_dwca_member(src, ("identification.txt", "identifications.csv"))

    mm_map: Dict[str, List[str]] = {}
    if not mm_df.empty:
        kcol = "coreid" if "coreid" in mm_df.columns else ("id" if "id" in mm_df.columns else None)
        if kcol:
            for row in mm_df.to_dict("records"):
                cid = clean_str(row.get(kcol))
                if not cid:
                    continue
                for ucol in ("accessURI", "goodQualityAccessURI", "identifier", "originalUrl", "thumbnailAccessURI"):
                    u = clean_str(row.get(ucol))
                    if u.startswith(("http://", "https://")):
                        mm_map.setdefault(cid, []).append(u)
                        break

    hist_map: Dict[str, List[str]] = {}
    if not ident_df.empty:
        kcol = "coreid" if "coreid" in ident_df.columns else ("id" if "id" in ident_df.columns else None)
        if kcol:
            for row in ident_df.to_dict("records"):
                cid = clean_str(row.get(kcol))
                if not cid:
                    continue
                parts = [
                    p
                    for p in (
                        clean_str(row.get("scientificName")),
                        f"det. {clean_str(row.get('identifiedBy'))}" if clean_str(row.get("identifiedBy")) else "",
                        clean_str(row.get("dateIdentified")),
                    )
                    if p
                ]
                if parts:
                    hist_map.setdefault(cid, []).append(" | ".join(parts))

    allowed_low = {g.strip().lower() for g in (allowed_genera or set()) if g and g.strip()}
    eff_label = portal_label or f"DwCA:{src.name}"
    records: List[Dict[str, Any]] = []

    for row in occ_df.to_dict("records"):
        sci = clean_str(row.get("scientificName") or row.get("species"))
        genus = clean_str(row.get("genus")) or (sci.split()[0] if sci else "")
        if allowed_low and genus.lower() not in allowed_low and not any(sci.lower().startswith(g + " ") for g in allowed_low):
            continue
        cid = clean_str(row.get("id") or row.get("coreid") or row.get("gbifID"))
        imgs = list(mm_map.get(cid, ()))
        for inline_col in ("associatedMedia", "image_url", "imageUrl", "accessURI"):
            raw_u = clean_str(row.get(inline_col))
            if raw_u:
                for tok in re.split(r"[|,;\s]+", raw_u):
                    if tok.startswith(("http://", "https://")):
                        imgs.append(tok)
        if require_image and not imgs:
            continue
        loc_sec = clean_str(row.get("localitySecurity"))
        info_wh = clean_str(row.get("informationWithheld"))
        is_sens = bool((loc_sec.isdigit() and int(loc_sec) > 0) or info_wh)
        records.append(
            normalize_portal_record(
                portal_id="universal_dropin",
                portal_label=eff_label,
                record_key=cid or clean_str(row.get("catalogNumber")),
                scientific_name=sci,
                accepted_name=clean_str(row.get("acceptedNameUsage") or row.get("acceptedScientificName")),
                genus=genus,
                catalog_number=clean_str(row.get("catalogNumber")),
                institution_code=clean_str(row.get("institutionCode") or row.get("collectionCode") or "DWCA"),
                occurrence_id=clean_str(row.get("occurrenceID")),
                persistent_pid=clean_str(row.get("occurrenceID")),
                basis_of_record=clean_str(row.get("basisOfRecord") or "PRESERVED_SPECIMEN"),
                type_status=clean_str(row.get("typeStatus")),
                recorded_by=clean_str(row.get("recordedBy")),
                record_number=clean_str(row.get("recordNumber")),
                identified_by=clean_str(row.get("identifiedBy")),
                date_identified=clean_str(row.get("dateIdentified")),
                identification_history="; ".join(hist_map.get(cid, ())[:12]),
                country=clean_str(row.get("country")),
                country_code=clean_str(row.get("countryCode")),
                state_province=clean_str(row.get("stateProvince")),
                county=clean_str(row.get("county")),
                locality=clean_str(row.get("locality") or row.get("verbatimLocality")),
                habitat=clean_str(row.get("habitat")),
                lat=row.get("decimalLatitude"),
                lon=row.get("decimalLongitude"),
                uncertainty_m=row.get("coordinateUncertaintyInMeters"),
                event_date=clean_str(row.get("eventDate")),
                year=row.get("year"),
                month=row.get("month"),
                day=row.get("day"),
                media_urls=imgs,
                is_sensitive_locality=is_sens,
            )
        )
    return records


def _extract_iiif_label(obj: Any) -> str:
    if isinstance(obj, str):
        return clean_str(obj)
    if isinstance(obj, list) and obj:
        return _extract_iiif_label(obj[0])
    if isinstance(obj, Mapping):
        if "@value" in obj:
            return clean_str(obj["@value"])
        for lang_vals in obj.values():
            if isinstance(lang_vals, list) and lang_vals:
                return clean_str(lang_vals[0])
            if isinstance(lang_vals, str):
                return clean_str(lang_vals)
    return ""


def parse_iiif_manifest_to_records(manifest: Mapping[str, Any], *, manifest_url: str = "") -> List[Dict[str, Any]]:
    """Parse IIIF Presentation API v2 or v3 manifests into canonical voucher records with full-res image URLs."""
    meta_map: Dict[str, str] = {}
    for entry in manifest.get("metadata") or ():
        if isinstance(entry, Mapping):
            k = _extract_iiif_label(entry.get("label")).lower()
            v = _extract_iiif_label(entry.get("value"))
            if k and v:
                meta_map[k] = v

    title_lbl = _extract_iiif_label(manifest.get("label"))
    sci = (
        meta_map.get("scientific name") or meta_map.get("scientificname")
        or meta_map.get("taxon") or meta_map.get("species") or title_lbl or "Unknown"
    )
    cat = (
        meta_map.get("catalog number") or meta_map.get("catalognumber")
        or meta_map.get("barcode") or meta_map.get("identifier")
        or clean_str(manifest.get("id") or manifest.get("@id") or manifest_url).rsplit("/", 1)[-1]
    )
    inst = meta_map.get("institution") or meta_map.get("institutioncode") or meta_map.get("herbarium") or "IIIF"

    image_urls: List[str] = []
    # IIIF Presentation v2: sequences -> canvases -> images -> resource
    for seq in manifest.get("sequences") or ():
        if not isinstance(seq, Mapping):
            continue
        for canvas in seq.get("canvases") or ():
            if not isinstance(canvas, Mapping):
                continue
            for img in canvas.get("images") or ():
                res = img.get("resource") if isinstance(img, Mapping) else None
                if not isinstance(res, Mapping):
                    continue
                svc = res.get("service")
                svc_id = clean_str(svc.get("@id") or svc.get("id")) if isinstance(svc, Mapping) else ""
                if svc_id.startswith(("http://", "https://")):
                    image_urls.append(f"{svc_id.rstrip('/')}/full/full/0/default.jpg")
                res_id = clean_str(res.get("@id") or res.get("id"))
                if res_id.startswith(("http://", "https://")):
                    image_urls.append(res_id)

    # IIIF Presentation v3: items (canvases) -> items (annotation pages) -> items (annotations) -> body
    for canvas in manifest.get("items") or ():
        if not isinstance(canvas, Mapping):
            continue
        for ap in canvas.get("items") or ():
            if not isinstance(ap, Mapping):
                continue
            for ann in ap.get("items") or ():
                body = ann.get("body") if isinstance(ann, Mapping) else None
                bodies = body if isinstance(body, list) else ([body] if isinstance(body, Mapping) else [])
                for b in bodies:
                    if not isinstance(b, Mapping):
                        continue
                    svcs = b.get("service")
                    svc_list = svcs if isinstance(svcs, list) else ([svcs] if isinstance(svcs, Mapping) else [])
                    for sv in svc_list:
                        if isinstance(sv, Mapping):
                            sid = clean_str(sv.get("id") or sv.get("@id"))
                            if sid.startswith(("http://", "https://")):
                                image_urls.append(f"{sid.rstrip('/')}/full/max/0/default.jpg")
                    bid = clean_str(b.get("id") or b.get("@id"))
                    if bid.startswith(("http://", "https://")):
                        image_urls.append(bid)

    if not image_urls:
        return []
    return [
        normalize_portal_record(
            portal_id="universal_dropin",
            portal_label="IIIF Manifest",
            record_key=cat,
            scientific_name=sci,
            catalog_number=cat,
            institution_code=inst,
            occurrence_id=clean_str(manifest.get("id") or manifest.get("@id") or manifest_url),
            persistent_pid=clean_str(manifest.get("id") or manifest.get("@id") or manifest_url),
            type_status=meta_map.get("type status") or meta_map.get("typestatus") or "",
            recorded_by=meta_map.get("collector") or meta_map.get("recordedby") or "",
            country=meta_map.get("country") or "",
            locality=meta_map.get("locality") or "",
            media_urls=image_urls,
            iiif_manifest_url=manifest_url,
        )
    ]


def fetch_iiif_manifest_records(
    manifest_urls: Sequence[str],
    *,
    http_fn: Optional[Callable[..., Any]] = None,
) -> List[Dict[str, Any]]:
    """Fetch and parse one or more IIIF Presentation v2/v3 manifest URLs."""
    out: List[Dict[str, Any]] = []
    for u in manifest_urls:
        us = clean_str(u)
        if not us.startswith(("http://", "https://")):
            continue
        try:
            payload = connector_http_json(us, http_fn=http_fn)
            if isinstance(payload, Mapping):
                out.extend(parse_iiif_manifest_to_records(payload, manifest_url=us))
        except Exception:
            continue
    return out


def parse_jstor_specimen_identifier(raw_ref: str) -> Optional[Tuple[str, str]]:
    """Extract `(institutionCode, barcode)` from a JSTOR Global Plants DOI or URL without scraping."""
    m = _JSTOR_SPECIMEN_RE.search(clean_str(raw_ref))
    if not m:
        return None
    inst = m.group(1).upper()
    barcode = f"{inst}{m.group(2).upper()}"
    return inst, barcode


def resolve_jstor_citation_bridge(
    jstor_refs: Sequence[str],
    *,
    http_fn: Optional[Callable[..., Any]] = None,
) -> Dict[str, Any]:
    """Map JSTOR Global Plants citations to open-access partner sheets on GBIF without scraping JSTOR."""
    from urllib import parse as _uparse

    parsed_pairs: List[Tuple[str, str, str]] = []
    unresolved: List[str] = []
    resolved_records: List[Dict[str, Any]] = []
    for ref in jstor_refs:
        hit = parse_jstor_specimen_identifier(ref)
        if not hit:
            unresolved.append(clean_str(ref))
            continue
        parsed_pairs.append((clean_str(ref), hit[0], hit[1]))

    for orig_ref, inst, barcode in parsed_pairs:
        url = f"https://api.gbif.org/v1/occurrence/search?{_uparse.urlencode({'catalogNumber': barcode, 'mediaType': 'StillImage', 'limit': 5})}"
        try:
            payload = connector_http_json(url, http_fn=http_fn)
        except Exception:
            unresolved.append(orig_ref)
            continue
        results = payload.get("results") if isinstance(payload, Mapping) else []
        if not results:
            unresolved.append(orig_ref)
            continue
        item = results[0]
        imgs = [clean_str(m.get("identifier")) for m in (item.get("media") or []) if isinstance(m, Mapping) and clean_str(m.get("identifier"))]
        if not imgs:
            unresolved.append(orig_ref)
            continue
        resolved_records.append(
            normalize_portal_record(
                portal_id="universal_dropin",
                portal_label="JSTOR Open Partner Bridge",
                record_key=str(item.get("key") or barcode),
                scientific_name=clean_str(item.get("scientificName") or item.get("species")),
                catalog_number=clean_str(item.get("catalogNumber") or barcode),
                institution_code=clean_str(item.get("institutionCode") or inst),
                occurrence_id=clean_str(item.get("occurrenceID") or orig_ref),
                persistent_pid=orig_ref,
                type_status=clean_str(item.get("typeStatus")),
                recorded_by=clean_str(item.get("recordedBy")),
                country=clean_str(item.get("country")),
                country_code=clean_str(item.get("countryCode")),
                locality=clean_str(item.get("locality")),
                lat=item.get("decimalLatitude"),
                lon=item.get("decimalLongitude"),
                media_urls=imgs,
            )
        )
    return {
        "requested": len(jstor_refs),
        "resolved_open_sheets": len(resolved_records),
        "unresolved_refs": unresolved,
        "records": resolved_records,
    }
