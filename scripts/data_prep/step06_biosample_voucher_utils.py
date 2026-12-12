#!/usr/bin/env python3
"""NCBI BioSample voucher-attribute harvesting and public voucher verification for Step 06 SRA manifests."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import re
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import default_http_get, to_text

_UA = "Plantmatics/1.0 (https://github.com/plantmatics; mailto:plantmatics@users.noreply.github.com)"
_NOISE_VOUCHER_TOKENS = frozenset({
    "", "na", "n/a", "none", "null", "missing", "not applicable",
    "not collected", "not provided", "unknown", "unvouchered", "no voucher",
})
_VOUCHER_ATTR_KEYS = frozenset({
    "specimen_voucher", "specimen voucher", "voucher", "herbarium_voucher", "bio_material",
})
_COLLECTOR_ATTR_KEYS = frozenset({"collected_by", "collected by", "collector", "recorded_by"})
_DATE_ATTR_KEYS = frozenset({"collection_date", "collection date", "event_date"})
_GEO_ATTR_KEYS = frozenset({"geo_loc_name", "geographic location", "locality", "country"})
_LATLON_ATTR_KEYS = frozenset({"lat_lon", "latitude and longitude", "lat-lon"})

BIOSAMPLE_EXTRA_COLS: Tuple[str, ...] = (
    "biosample_collector",
    "biosample_collection_date",
    "biosample_geo_loc",
    "biosample_lat_lon",
)


def is_verified_public_voucher_token(token: str, collector: str = "") -> bool:
    """Return True iff `token` is a non-bare-integer herbarium voucher or collector+number string."""
    tok = str(token or "").strip()
    if not tok or tok.lower() in _NOISE_VOUCHER_TOKENS:
        return False
    if re.fullmatch(r"\d+", tok):
        col_clean = str(collector or "").strip()
        return bool(col_clean and col_clean.lower() not in _NOISE_VOUCHER_TOKENS and re.search(r"[A-Za-z]{2,}", col_clean))
    if re.search(r"[A-Za-z]{2,}", tok) and re.search(r"\d+", tok):
        return True
    return False


def parse_biosample_lat_lon(raw: str) -> Tuple[Optional[float], Optional[float]]:
    """Parse BioSample `lat_lon` values such as `35.60 N 81.90 W` or `35.60, -81.90`."""
    txt = str(raw or "").strip()
    if not txt or txt.lower() in _NOISE_VOUCHER_TOKENS:
        return None, None
    m_hem = re.search(r"([+-]?\d+(?:\.\d+)?)\s*([NSns])\s*[,;]?\s*([+-]?\d+(?:\.\d+)?)\s*([EWew])", txt)
    if m_hem:
        lat = float(m_hem.group(1)) * (-1.0 if m_hem.group(2).upper() == "S" else 1.0)
        lon = float(m_hem.group(3)) * (-1.0 if m_hem.group(4).upper() == "W" else 1.0)
        if -90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0:
            return round(lat, 6), round(lon, 6)
    m_dec = re.search(r"([+-]?\d+(?:\.\d+)?)\s*[,;\s]+\s*([+-]?\d+(?:\.\d+)?)", txt)
    if m_dec:
        lat, lon = float(m_dec.group(1)), float(m_dec.group(2))
        if -90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0:
            return round(lat, 6), round(lon, 6)
    return None, None


def parse_biosample_xml(xml_text: str) -> Dict[str, Dict[str, str]]:
    """Extract voucher, collector, date, and locality attributes per BioSample accession from NCBI XML."""
    out: Dict[str, Dict[str, str]] = {}
    cleaned = str(xml_text or "").strip()
    if not cleaned or "<BioSample" not in cleaned:
        return out
    try:
        root = ET.fromstring(cleaned)
    except ET.ParseError:
        return out
    for bs in root.findall(".//BioSample"):
        accs = set()
        if top_acc := str(bs.attrib.get("accession") or "").strip():
            accs.add(top_acc.upper())
        for id_el in bs.findall("./Ids/Id"):
            val = str(id_el.text or "").strip()
            if val and re.match(r"^(?:SAM[NED]|SRS|ERS|DRS)\d+$", val, re.I):
                accs.add(val.upper())
        if not accs:
            continue
        rec = {
            "specimen_voucher": "",
            "biosample_collector": "",
            "biosample_collection_date": "",
            "biosample_geo_loc": "",
            "biosample_lat_lon": "",
        }
        for attr in bs.findall("./Attributes/Attribute"):
            raw_val = str(attr.text or "").strip()
            if not raw_val or raw_val.lower() in _NOISE_VOUCHER_TOKENS:
                continue
            keys = {
                str(attr.attrib.get(k) or "").strip().lower()
                for k in ("attribute_name", "harmonized_name", "display_name")
                if attr.attrib.get(k)
            }
            if not rec["specimen_voucher"] and (keys & _VOUCHER_ATTR_KEYS):
                rec["specimen_voucher"] = raw_val
            elif not rec["biosample_collector"] and (keys & _COLLECTOR_ATTR_KEYS):
                rec["biosample_collector"] = raw_val
            elif not rec["biosample_collection_date"] and (keys & _DATE_ATTR_KEYS):
                rec["biosample_collection_date"] = raw_val
            elif not rec["biosample_geo_loc"] and (keys & _GEO_ATTR_KEYS):
                rec["biosample_geo_loc"] = raw_val
            elif not rec["biosample_lat_lon"] and (keys & _LATLON_ATTR_KEYS):
                rec["biosample_lat_lon"] = raw_val
        for acc in accs:
            out[acc] = dict(rec)
    return out


def _is_mock_callable(fn: Any) -> bool:
    if fn is None:
        return False
    return bool(hasattr(fn, "_mock_name") or hasattr(fn, "assert_called"))


def _fetch_biosample_batch(
    uids: Sequence[str],
    *,
    ncbi_get_fn: Optional[Callable[[str, Dict[str, Any]], Union[bytes, str]]] = None,
    http_get_fn: Optional[Callable[..., Union[bytes, str]]] = None,
) -> Dict[str, Dict[str, str]]:
    if not uids:
        return {}
    id_str = ",".join(uids)
    try:
        if ncbi_get_fn is not None:
            raw = to_text(ncbi_get_fn("efetch.fcgi", {"db": "biosample", "id": id_str, "retmode": "xml"}))
        else:
            getter = http_get_fn or (lambda u, timeout=30: default_http_get(u, timeout=float(timeout), user_agent=_UA))
            q = urllib.parse.urlencode({"db": "biosample", "id": id_str, "retmode": "xml"})
            raw = to_text(getter(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{q}", timeout=45))
        return parse_biosample_xml(raw)
    except Exception as exc:
        print(f"[INFO] NCBI BioSample batch fetch skipped ({exc}).", file=sys.stderr)
        return {}


def enrich_sra_rows_with_biosample_vouchers(
    rows: List[Dict[str, str]],
    *,
    ncbi_get_fn: Optional[Callable[[str, Dict[str, Any]], Union[bytes, str]]] = None,
    http_get_fn: Optional[Callable[..., Union[bytes, str]]] = None,
    max_workers: Optional[int] = None,
    batch_size: int = 100,
) -> List[Dict[str, str]]:
    """Enrich SRA manifest rows with NCBI BioSample voucher, collector, date, and coordinate metadata."""
    if not rows:
        return rows
    for r in rows:
        for col in BIOSAMPLE_EXTRA_COLS:
            r.setdefault(col, "")
    samn_uids: List[str] = []
    seen_uid: set[str] = set()
    for r in rows:
        sacc = str(r.get("sample_accession") or "").strip().upper()
        if m := re.fullmatch(r"SAMN0*(\d+)", sacc):
            uid = m.group(1)
            if uid not in seen_uid:
                seen_uid.add(uid)
                samn_uids.append(uid)
    if not samn_uids:
        return rows

    step = max(1, int(batch_size))
    batches = [samn_uids[i : i + step] for i in range(0, len(samn_uids), step)]
    cap_w = 6 if max_workers is None else min(6, max(1, int(max_workers)))
    mocked = _is_mock_callable(ncbi_get_fn) or _is_mock_callable(http_get_fn)
    n_w = min(resolve_max_workers(default=cap_w, cap=cap_w), len(batches)) if (len(batches) > 1 and not mocked) else 1

    def _run_batch(batch: List[str]) -> Dict[str, Dict[str, str]]:
        return _fetch_biosample_batch(batch, ncbi_get_fn=ncbi_get_fn, http_get_fn=http_get_fn)

    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            batch_maps = list(pool.map(_run_batch, batches))
    else:
        batch_maps = [_run_batch(b) for b in batches]

    meta_by_acc: Dict[str, Dict[str, str]] = {}
    for bm in batch_maps:
        meta_by_acc.update(bm)
    if not meta_by_acc:
        return rows

    for r in rows:
        sacc = str(r.get("sample_accession") or "").strip().upper()
        info = meta_by_acc.get(sacc)
        if not info:
            continue
        if not str(r.get("specimen_voucher") or "").strip() and info.get("specimen_voucher"):
            r["specimen_voucher"] = info["specimen_voucher"]
        for col in BIOSAMPLE_EXTRA_COLS:
            if not str(r.get(col) or "").strip() and info.get(col):
                r[col] = info[col]
    return rows
