"""Genus-agnostic sample-to-voucher linking and interactive role/outgroup mapping (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id

VALID_SAMPLE_ROLES = ("ingroup", "outgroup", "putative_novel", "putative_hybrid", "replicate", "exclude")
_ACC_PAT = re.compile(r"\b([SED]RR\d{5,}|[A-Z]{2}\d{5,}|[A-Z]{2,6}\d{4,})\b")
_SP_NOV_PAT = re.compile(r"(?:sp\.?\s*nov\.?|aff\.?|cf\.?|hybrid|x_|_x_|putative)", re.I)


@dataclass
class SampleLinkRecord:
    """Canonical sample linkage entry editable inside Plantmatics Studio."""

    genetic_sample_id: str
    species_standardized: str = ""
    catalogNumber: str = ""
    voucher_match_method: str = "unlinked"
    voucher_match_confidence: str = "none"
    role_in_run: str = "ingroup"
    ploidy_level: Optional[int] = None
    decimalLatitude: Optional[float] = None
    decimalLongitude: Optional[float] = None
    replicate_pair_id: str = ""
    compartments: str = "nuclear"
    is_putative_novel_or_hybrid_query: int = 0
    genbank_accession: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _infer_taxon_from_sample_id(sid: str, target_genus: str = "") -> Tuple[str, bool]:
    """Infer binomial taxon name from arbitrary vascular-plant sample IDs (e.g. `Quercus_alba_NCU01`)."""
    s = clean_sample_id(sid)
    is_nov = bool(_SP_NOV_PAT.search(s))
    parts = [p for p in re.split(r"[\s_|/-]+", s) if p]
    if len(parts) >= 2 and parts[0][0].isupper() and parts[0].isalpha() and parts[1].islower() and parts[1].isalpha() and len(parts[1]) >= 3:
        return f"{parts[0]} {parts[1]}", is_nov
    if target_genus and len(parts) >= 2:
        g_low = target_genus.strip().lower()
        if parts[0].lower() == g_low and parts[1].isalpha() and len(parts[1]) >= 3:
            return f"{target_genus.strip()} {parts[1].lower()}", is_nov
        if parts[0].lower() == g_low[:1] and parts[1].isalpha() and len(parts[1]) >= 3:
            return f"{target_genus.strip()} {parts[1].lower()}", is_nov
    return "", is_nov


def _load_metadata_sheet(paths: Sequence[Path]) -> Dict[str, Dict[str, Any]]:
    meta: Dict[str, Dict[str, Any]] = {}
    for p in paths:
        if not p.is_file():
            continue
        sep = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
        try:
            df = pd.read_csv(p, sep=sep, dtype=str, keep_default_na=False)
        except Exception:
            continue
        if df.empty:
            continue
        cmap = {str(c).strip().lower(): c for c in df.columns}
        def _col(*names: str) -> Optional[str]:
            return next((cmap[n] for n in names if n in cmap), None)

        c_sid = _col("genetic_sample_id", "sample_id", "sample", "id", "tip", "tip_label") or df.columns[0]
        c_tax = _col("species_standardized", "taxon", "species", "scientificname")
        c_cat = _col("catalognumber", "voucher", "barcode", "herbarium_id")
        c_role = _col("role_in_run", "role", "sample_role")
        c_out = _col("outgroup", "is_outgroup")
        c_pl = _col("ploidy_level", "ploidy", "cytotype")
        c_lat = _col("decimallatitude", "latitude", "lat")
        c_lon = _col("decimallongitude", "longitude", "lon", "lng")
        c_rep = _col("replicate_pair_id", "replicate_group", "replicate")
        c_acc = _col("genbank_accession", "ena_accession", "accession", "sra")

        for rec in df.to_dict("records"):
            sid = clean_sample_id(rec.get(c_sid, ""))
            if not sid:
                continue
            row = meta.setdefault(sid, {})
            if c_tax and rec.get(c_tax):
                row["species_standardized"] = str(rec[c_tax]).strip()
            if c_cat and rec.get(c_cat):
                row["catalogNumber"] = str(rec[c_cat]).strip()
            if c_role and rec.get(c_role):
                rv = str(rec[c_role]).strip().lower()
                if rv in VALID_SAMPLE_ROLES:
                    row["role_in_run"] = rv
            if c_out and str(rec.get(c_out, "")).strip().lower() in ("1", "true", "yes", "outgroup"):
                row["role_in_run"] = "outgroup"
            if c_pl and (pm := re.search(r"(\d+)", str(rec.get(c_pl, "")))):
                row["ploidy_level"] = int(pm.group(1))
            if c_lat and c_lon:
                try:
                    row["decimalLatitude"] = float(rec[c_lat])
                    row["decimalLongitude"] = float(rec[c_lon])
                except ValueError:
                    pass
            if c_rep and rec.get(c_rep):
                row["replicate_pair_id"] = str(rec[c_rep]).strip()
            if c_acc and rec.get(c_acc):
                row["genbank_accession"] = str(rec[c_acc]).strip()
    return meta


def _load_db_voucher_lookup(db_path: Optional[Path]) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]]]:
    if not db_path or not db_path.is_file():
        return {}, []
    by_cat: Dict[str, Dict[str, Any]] = {}
    rows: List[Dict[str, Any]] = []
    try:
        conn = get_db_connection(db_path)
        try:
            cur = conn.execute(
                "SELECT catalogNumber, species_standardized, scientificName, decimalLatitude, decimalLongitude, recordedBy, recordNumber "
                "FROM vouchers LIMIT 25000;"
            )
            cols = [d[0] for d in cur.description]
            for tup in cur.fetchall():
                d = dict(zip(cols, tup))
                cat = str(d.get("catalogNumber") or "").strip()
                if cat:
                    by_cat[cat.upper()] = d
                    rows.append(d)
        finally:
            conn.close()
    except Exception:
        return {}, []
    return by_cat, rows


def build_sample_linkage_table(
    sample_ids: Sequence[str],
    *,
    sample_compartments: Optional[Mapping[str, Sequence[str]]] = None,
    metadata_paths: Sequence[Path] = (),
    cytology_rows: Sequence[Mapping[str, Any]] = (),
    db_path: Optional[Path] = None,
    target_genus: str = "",
) -> List[SampleLinkRecord]:
    """Auto-link arbitrary genetic sample IDs to herbarium vouchers, taxa, ploidy, and roles."""
    meta_map = _load_metadata_sheet(metadata_paths)
    by_cat, db_rows = _load_db_voucher_lookup(db_path)
    cyto_by_sid = {clean_sample_id(r.get("genetic_sample_id", "")): r for r in cytology_rows if r.get("genetic_sample_id")}
    cyto_by_tax = {str(r.get("species_standardized", "")).strip().lower(): r for r in cytology_rows if r.get("species_standardized")}

    # Pre-index voucher barcodes for fast substring detection in sample IDs
    barcode_keys = [(k, v) for k, v in by_cat.items() if len(k) >= 6]
    records: List[SampleLinkRecord] = []

    for raw_sid in dict.fromkeys(clean_sample_id(s) for s in sample_ids if clean_sample_id(s)):
        u = meta_map.get(raw_sid, {})
        c_row = cyto_by_sid.get(raw_sid, {})
        tax_inferred, is_nov = _infer_taxon_from_sample_id(raw_sid, target_genus=target_genus)
        taxon = str(u.get("species_standardized") or c_row.get("species_standardized") or tax_inferred or "").strip()

        cat_num = str(u.get("catalogNumber") or "").strip()
        match_method, match_conf = "unlinked", "none"
        v_rec: Optional[Dict[str, Any]] = None

        if cat_num and cat_num.upper() in by_cat:
            v_rec = by_cat[cat_num.upper()]
            match_method, match_conf = "metadata_catalog_exact", "high"
        elif raw_sid.upper() in by_cat:
            v_rec = by_cat[raw_sid.upper()]
            cat_num = str(v_rec["catalogNumber"])
            match_method, match_conf = "sample_id_exact", "high"
        else:
            sid_up = raw_sid.upper()
            for bk, vr in barcode_keys:
                if bk in sid_up:
                    v_rec = vr
                    cat_num = str(vr["catalogNumber"])
                    match_method, match_conf = "barcode_substring", "medium"
                    break

        if v_rec is not None and not taxon:
            taxon = str(v_rec.get("species_standardized") or v_rec.get("scientificName") or "").strip()

        role = str(u.get("role_in_run") or "").strip().lower()
        if role not in VALID_SAMPLE_ROLES:
            if "outgroup" in raw_sid.lower() or "outgrp" in raw_sid.lower():
                role = "outgroup"
            elif target_genus and taxon and not taxon.lower().startswith(target_genus.strip().lower()):
                role = "outgroup"
            elif is_nov:
                role = "putative_novel"
            else:
                role = "ingroup"

        ploidy = u.get("ploidy_level") or c_row.get("ploidy_level")
        if ploidy is None and taxon and taxon.lower() in cyto_by_tax:
            ploidy = cyto_by_tax[taxon.lower()].get("ploidy_level")

        lat = u.get("decimalLatitude")
        lon = u.get("decimalLongitude")
        if (lat is None or lon is None) and v_rec is not None:
            try:
                if v_rec.get("decimalLatitude") is not None and v_rec.get("decimalLongitude") is not None:
                    lat, lon = float(v_rec["decimalLatitude"]), float(v_rec["decimalLongitude"])
            except (TypeError, ValueError):
                pass

        acc = str(u.get("genbank_accession") or "").strip()
        if not acc and (am := _ACC_PAT.search(raw_sid)):
            acc = am.group(1)

        comps = sorted(set(sample_compartments.get(raw_sid, ["nuclear"]))) if sample_compartments else ["nuclear"]
        records.append(SampleLinkRecord(
            genetic_sample_id=raw_sid,
            species_standardized=taxon,
            catalogNumber=cat_num,
            voucher_match_method=match_method,
            voucher_match_confidence=match_conf,
            role_in_run=role,
            ploidy_level=int(ploidy) if ploidy is not None else None,
            decimalLatitude=lat,
            decimalLongitude=lon,
            replicate_pair_id=str(u.get("replicate_pair_id") or ""),
            compartments=",".join(comps),
            is_putative_novel_or_hybrid_query=1 if role in ("putative_novel", "putative_hybrid") or is_nov else 0,
            genbank_accession=acc,
        ))
    _ = db_rows
    return records


def apply_sample_overrides(
    records: Sequence[SampleLinkRecord],
    overrides: Sequence[Mapping[str, Any]],
) -> List[SampleLinkRecord]:
    """Apply interactive Studio user edits (taxon, outgroup/role, voucher link, ploidy, coords)."""
    ov_map = {clean_sample_id(o.get("genetic_sample_id", "")): o for o in overrides if o.get("genetic_sample_id")}
    updated: List[SampleLinkRecord] = []
    for rec in records:
        ov = ov_map.get(rec.genetic_sample_id)
        if not ov:
            updated.append(rec)
            continue
        role = str(ov.get("role_in_run") or rec.role_in_run).strip().lower()
        if role not in VALID_SAMPLE_ROLES:
            role = rec.role_in_run
        pl_v = ov.get("ploidy_level", rec.ploidy_level)
        cat_v = str(ov.get("catalogNumber", rec.catalogNumber) or "").strip()
        method = "manual_override" if cat_v and cat_v != rec.catalogNumber else rec.voucher_match_method
        conf = "high" if method == "manual_override" else rec.voucher_match_confidence
        updated.append(SampleLinkRecord(
            genetic_sample_id=rec.genetic_sample_id,
            species_standardized=str(ov.get("species_standardized", rec.species_standardized) or "").strip(),
            catalogNumber=cat_v,
            voucher_match_method=method,
            voucher_match_confidence=conf,
            role_in_run=role,
            ploidy_level=int(pl_v) if pl_v not in (None, "") else None,
            decimalLatitude=float(ov["decimalLatitude"]) if ov.get("decimalLatitude") not in (None, "") else rec.decimalLatitude,
            decimalLongitude=float(ov["decimalLongitude"]) if ov.get("decimalLongitude") not in (None, "") else rec.decimalLongitude,
            replicate_pair_id=str(ov.get("replicate_pair_id", rec.replicate_pair_id) or "").strip(),
            compartments=str(ov.get("compartments", rec.compartments) or "nuclear").strip(),
            is_putative_novel_or_hybrid_query=1 if role in ("putative_novel", "putative_hybrid") else 0,
            genbank_accession=str(ov.get("genbank_accession", rec.genbank_accession) or "").strip(),
        ))
    return updated
