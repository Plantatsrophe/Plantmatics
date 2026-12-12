"""
Catalog-number namespace canonicalization, scan SHA-256 hashing, duplicate winner
selection, and Symbiota `YYYY-00-00` batch-stamp reversion helpers for Step 01.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
import re
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.harvest.authority.step01_concept_authority_utils import _has_author_hypothesis_match
from plantmatics.harvest.authority.step01_determiner_surnames import (
    _INVALID_INSTITUTION_CODES,
    _fold_ascii,
    normalize_determiner_surnames,
)
from plantmatics.harvest.curation.step01_exsiccatae_fingerprint import normalize_collector


def _default_sanitize_filename(name: str) -> str:
    clean = re.sub(r'[\\/*?:"<>|\s]+', "_", str(name).strip()).strip("._")
    return clean if clean else "voucher_unknown"

SYMBIOTA_BATCH_ZERO_DATE_RE = re.compile(r"^\s*(1[89]\d{2}|20\d{2})-00-00\s*$")

_TIER_PRIORITY: Dict[str, int] = {
    "Tier_0_Type_Anchor": 5,
    "Tier_1_Gold": 4,
    "Tier_1b_Author_Hypothesis": 3,
    "Tier_2_Silver": 2,
    "Tier_3_Bronze": 1,
}


def is_symbiota_batch_zero_date(date_identified: Any) -> bool:
    """Return True when `dateIdentified` is a Symbiota `YYYY-00-00` folder-transfer stamp."""
    if date_identified is None:
        return False
    return bool(SYMBIOTA_BATCH_ZERO_DATE_RE.match(str(date_identified).strip()))


def collector_matches_determiner(recorded_by: Any, identified_by: Any) -> bool:
    """Return True when `recordedBy` shares a normalized surname with `identifiedBy`."""
    det_str = str(identified_by or "").strip()
    rec_str = str(recorded_by or "").strip()
    if not det_str or not rec_str:
        return False
    det_surnames = set(normalize_determiner_surnames(det_str))
    if not det_surnames:
        return False
    rec_surnames = set(normalize_determiner_surnames(rec_str))
    rec_primary = normalize_collector(rec_str)
    if rec_primary and rec_primary != "unknown":
        rec_surnames.add(rec_primary)
    if det_surnames & rec_surnames:
        return True
    rec_ascii = _fold_ascii(rec_str)
    return any(
        bool(re.search(rf"(?<![a-zA-ZÀ-ÿ]){re.escape(ds)}(?![a-zA-ZÀ-ÿ])", rec_ascii))
        for ds in det_surnames
    )


def resolve_symbiota_prior_physical_determination(
    identified_by: str,
    date_identified: str,
    recorded_by: str,
    scientific_name: str,
    ident_rows_for_coreid: Sequence[Mapping[str, Any]],
) -> Optional[Dict[str, str]]:
    """
    When a Symbiota occurrence carries an unverified `YYYY-00-00` study-author folder
    stamp (`Fuller, J. Brandon` with `recordedBy !~ Fuller`), inspect `identifications.csv`
    rows for that `coreid` and either:
      1. Revert to the latest prior physical determination slip (`scientificName`,
         `identifiedBy`, `dateIdentified`), or
      2. Strip the synthetic folder-move `identifiedBy` back to `""` when no prior
         annotation slip exists (preserving homotypic `scientificName`).
    Returns `None` when the row is not a synthetic `YYYY-00-00` non-collector stamp.
    """
    if not is_symbiota_batch_zero_date(date_identified):
        return None
    if not _has_author_hypothesis_match(identified_by):
        return None
    if collector_matches_determiner(recorded_by, identified_by):
        return None

    candidates: List[Tuple[int, int, Dict[str, str]]] = []
    for idx, entry in enumerate(ident_rows_for_coreid):
        e_det = str(entry.get("identifiedBy") or "").strip()
        e_dt = str(entry.get("dateIdentified") or "").strip()
        e_sci = str(entry.get("scientificName") or "").strip()
        if not e_sci:
            continue
        if is_symbiota_batch_zero_date(e_dt) and _has_author_hypothesis_match(e_det):
            continue
        if _has_author_hypothesis_match(e_det) and not e_dt:
            continue
        yr_m = re.search(r"\b(1[7-9]\d{2}|20\d{2})\b", f"{e_dt} {e_det}")
        yr_score = int(yr_m.group(1)) if yr_m else 0
        has_person = 1 if (e_det and e_det.lower() not in {"unknown", "not specified", "s.d.", "none"}) else 0
        candidates.append((has_person, yr_score * 100 + idx, {
            "scientificName": e_sci,
            "identifiedBy": "" if e_det.lower() in {"unknown", "not specified", "s.d.", "none"} else e_det,
            "dateIdentified": "" if e_dt.lower() in {"s.d.", "unknown", "none"} else e_dt,
            "audit_flag": "sernec_symbiota_batch_stamp_reverted",
        }))

    if candidates:
        candidates.sort(key=lambda item: (item[0], item[1]), reverse=True)
        return candidates[0][2]

    return {
        "scientificName": scientific_name,
        "identifiedBy": "",
        "dateIdentified": "",
        "audit_flag": "sernec_symbiota_folder_stamp_cleared",
    }


def canonicalize_voucher_catalog_number(
    raw_catalog: Any,
    institution_code: Any,
    gbif_key: Any = "",
    sanitize_fn: Callable[[str], str] = _default_sanitize_filename,
) -> str:
    """
    Canonicalize Darwin Core `catalogNumber` with institution namespace protection:
    bare numeric/non-alphabetic catalog numbers (e.g. `'267433'` at `'UF'`) always
    receive their `<INST>_` prefix (`'UF_267433'`).
    """
    inst_str = str(institution_code or "").strip() or "UNKNOWN_INST"
    inst_up = inst_str.upper()
    raw_str = str(raw_catalog or "").strip()
    if raw_str:
        clean_cat = sanitize_fn(raw_str)
        if not re.search(r"[A-Za-z]", raw_str) and inst_up not in _INVALID_INSTITUTION_CODES:
            return f"{sanitize_fn(inst_str)}_{clean_cat}"
        return clean_cat
    return f"{sanitize_fn(inst_str)}_{sanitize_fn(str(gbif_key or 'NO_KEY'))}"


def strip_inst_prefix_digits(catalog_number: str, institution_code: str = "") -> Optional[Tuple[str, str]]:
    """
    Extract `(INST_UPPER, digits_no_leading_zeros)` when `catalogNumber` is either a bare
    numeric string with a valid `institutionCode` or `<INST>[_-]?0*<digits>`.
    """
    cat = str(catalog_number or "").strip()
    inst = re.sub(r"[^A-Za-z0-9]", "", str(institution_code or "").strip().upper())
    if not cat:
        return None
    if re.fullmatch(r"\d+", cat) and inst and inst not in _INVALID_INSTITUTION_CODES:
        return (inst, cat.lstrip("0") or "0")
    m = re.fullmatch(r"([A-Za-z]{1,10})[_-]?(\d+)", cat)
    if m:
        p_inst = m.group(1).upper()
        if not inst or inst in _INVALID_INSTITUTION_CODES or p_inst == inst:
            return (p_inst, m.group(2).lstrip("0") or "0")
    return None


def normalize_huh_harvard_barcode(catalog_number: Any, institution_code: Any = "") -> Optional[str]:
    """Map HUH/Harvard `Harvard_00XXXXXX` and `barcode-00XXXXXX` aliases to one canonical key."""
    cat = str(catalog_number or "").strip()
    inst = str(institution_code or "").strip().upper()
    m = re.fullmatch(r"(?:harvard|barcode)[_-](0*\d{5,9})", cat, flags=re.IGNORECASE)
    if not m:
        return None
    if cat.lower().startswith("harvard") or inst in {"", "HARVARD", "GH", "NEBC", "A", "FH", "AMES", "HUH"}:
        return f"HUH_{(m.group(1).lstrip('0') or '0').zfill(8)}"
    return None


def compute_file_sha256(path: Path) -> Optional[str]:
    """Compute hex SHA-256 digest of an image file on disk, or None if missing."""
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def score_duplicate_voucher_row(
    row: Mapping[str, Any],
    leaf_counts: Optional[Mapping[str, int]] = None,
    has_webp_on_disk: Optional[Mapping[str, bool]] = None,
) -> Tuple[int, int, int, int, int, int, int, str]:
    """Rank physical-sheet duplicate rows so the richest prefixed canonical barcode wins."""
    cat = str(row.get("catalogNumber") or "").strip()
    has_alpha = 1 if bool(re.search(r"[A-Za-z]", cat)) else 0
    has_img = 1 if (has_webp_on_disk.get(cat, False) if has_webp_on_disk is not None else bool(row.get("image_path"))) else 0
    inst_up = str(row.get("institutionCode") or "").strip().upper()
    not_bc_prefix = 0 if (cat.lower().startswith("barcode-") and inst_up not in {"GH", "NEBC", "A", "FH", "AMES"}) else (0 if cat.lower().startswith("harvard_") else 1)
    n_leaves = int((leaf_counts or {}).get(cat, 0))
    qc_pass = 1 if str(row.get("qc_status") or "") == "PASS" else 0
    tier_rk = _TIER_PRIORITY.get(str(row.get("determiner_tier") or "").strip(), 0)
    has_good_coord = 1 if (
        row.get("decimalLatitude") is not None
        and row.get("decimalLongitude") is not None
        and not bool(row.get("is_centroid_or_inst_coord") in {1, True, "1", "True", "true"})
    ) else 0
    meta_len = len(str(row.get("locality") or "")) + len(str(row.get("identifiedBy") or ""))
    return (has_alpha, has_img, not_bc_prefix, n_leaves, qc_pass, tier_rk, has_good_coord * 1000 + meta_len, cat)


def select_canonical_duplicate_winner(
    rows: Sequence[Mapping[str, Any]],
    leaf_counts: Optional[Mapping[str, int]] = None,
    has_webp_on_disk: Optional[Mapping[str, bool]] = None,
) -> Tuple[Mapping[str, Any], List[Mapping[str, Any]]]:
    """Return `(winner_row, loser_rows)` among rows representing the same physical sheet."""
    ranked = sorted(
        rows,
        key=lambda r: score_duplicate_voucher_row(r, leaf_counts=leaf_counts, has_webp_on_disk=has_webp_on_disk),
        reverse=True,
    )
    return ranked[0], list(ranked[1:])


__all__ = (
    "SYMBIOTA_BATCH_ZERO_DATE_RE", "is_symbiota_batch_zero_date",
    "collector_matches_determiner", "resolve_symbiota_prior_physical_determination",
    "canonicalize_voucher_catalog_number", "strip_inst_prefix_digits", "normalize_huh_harvard_barcode",
    "compute_file_sha256", "score_duplicate_voucher_row", "select_canonical_duplicate_winner",
)
