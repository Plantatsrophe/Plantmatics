"""
Flat taxonomy backbone, NatureServe subnational range, historical infraspecific
concept, and CCDB sporophytic 2n cytology registry loader for FSUS keys.
"""

from __future__ import annotations

from collections import Counter
import csv
import functools
from pathlib import Path
import re
import sqlite3
from typing import Any, Callable, Dict, List, Mapping, Set

PROJECT_ROOT = Path(__file__).resolve().parents[2]

TDWG_TO_POSTAL: Dict[str, str] = {
    "ALA": "AL", "ARK": "AR", "CNT": "CT", "DEL": "DE", "FLA": "FL", "GEO": "GA",
    "ILL": "IL", "INI": "IN", "IOW": "IA", "KAN": "KS", "KTY": "KY", "LAB": "NL",
    "LOU": "LA", "MAI": "ME", "MAN": "MB", "MAS": "MA", "MIC": "MI", "MIN": "MN",
    "MRY": "MD", "MSI": "MS", "MSO": "MO", "NBR": "NB", "NCA": "NC", "NDA": "ND",
    "NEB": "NE", "NFL": "NL", "NSC": "NS", "NUN": "NU", "NWH": "NH", "NWJ": "NJ",
    "NWT": "NT", "NWY": "NY", "OHI": "OH", "OKL": "OK", "ONT": "ON", "PEI": "PE",
    "PEN": "PA", "QUE": "QC", "RHO": "RI", "SAS": "SK", "SCA": "SC", "SDA": "SD",
    "TEN": "TN", "TEX": "TX", "VER": "VT", "VRG": "VA", "WDC": "DC", "WIS": "WI",
    "WVA": "WV", "ABT": "AB", "ASK": "AK", "BRC": "BC", "CAL": "CA", "COL": "CO",
    "IDA": "ID", "MNT": "MT", "NEV": "NV", "NWM": "NM", "ORE": "OR", "UTA": "UT",
    "WAS": "WA", "WYO": "WY", "YUK": "YT",
}


def load_cytology_2n_map(ws: Path) -> Dict[str, str]:
    """Load clean published sporophytic `2n` chromosome count strings from `data/cytology/`."""
    cyto_dir = ws / "data" / "cytology"
    rec_counts: Dict[str, Counter[int]] = {}
    rec_p = cyto_dir / "public_packera_cytology_records.csv"
    if rec_p.is_file():
        with rec_p.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                raw_2n = str(row.get("sporophytic_2n") or "").strip()
                if not sp or not raw_2n:
                    continue
                try:
                    val = int(round(float(raw_2n)))
                except ValueError:
                    continue
                if 40 <= val <= 220 and val % 2 == 0:
                    rec_counts.setdefault(sp, Counter())[val] += 1
    modal_2n: Dict[str, int] = {}
    sum_p = cyto_dir / "public_packera_taxon_cytology_summary.csv"
    if sum_p.is_file():
        with sum_p.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                raw_m = str(row.get("modal_sporophytic_2n") or "").strip()
                if sp and raw_m:
                    try:
                        val = int(round(float(raw_m)))
                        if 40 <= val <= 220 and val % 2 == 0:
                            modal_2n[sp] = val
                    except ValueError:
                        pass
    out: Dict[str, str] = {}
    for sp in sorted(set(rec_counts.keys()) | set(modal_2n.keys())):
        cnt = rec_counts.get(sp, Counter())
        mod = modal_2n.get(sp)
        total = sum(cnt.values())
        min_req = 1 if total <= 3 else 2
        keep = [v for v, c in cnt.items() if c >= min_req]
        if mod is not None and mod not in keep:
            keep.append(mod)
        if len(keep) > 5:
            euploid = [v for v in keep if (v % 22 == 0 or v % 23 == 0 or v == mod)]
            if euploid:
                keep = sorted(set(euploid), key=lambda x: (-cnt.get(x, 0), x))[:5]
            else:
                keep = [v for v, _ in cnt.most_common(4)]
                if mod is not None and mod not in keep:
                    keep.append(mod)
        if keep:
            out[sp] = ", ".join(str(v) for v in sorted(set(keep)))
    return out


def _read_taxonomy_registries(ws: Path, norm_state_fn: Callable[[Any], str]) -> Dict[str, Any]:
    tax_dir = ws / "data" / "taxonomy"
    backbone: Dict[str, Dict[str, Any]] = {}
    ns_ranges: Dict[str, Set[str]] = {}
    concepts_by_id: Dict[str, Dict[str, Any]] = {}
    concepts_by_parent: Dict[str, List[Dict[str, Any]]] = {}

    prof_p = tax_dir / "public_taxon_backbone_profiles.csv"
    if prof_p.is_file():
        with prof_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                if sp:
                    backbone[sp] = dict(row)
                    raw_tdwg = str(row.get("tdwg_native_codes_json") or "")
                    for m_id in re.finditer(r"'ID':\s*'([A-Z]{3})'", raw_tdwg):
                        if p_code := TDWG_TO_POSTAL.get(m_id.group(1), ""):
                            ns_ranges.setdefault(sp, set()).add(p_code)

    ns_p = tax_dir / "public_natureserve_subnational_ranges.csv"
    if ns_p.is_file():
        with ns_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                sp = str(row.get("species_standardized") or "").strip()
                sub = norm_state_fn(row.get("subnation_code"))
                is_nat = str(row.get("is_native") or "0").strip() in {"1", "True", "true"}
                if sp and sub and is_nat:
                    ns_ranges.setdefault(sp, set()).add(sub)

    hic_p = tax_dir / "historical_infraspecific_concepts.csv"
    if hic_p.is_file():
        with hic_p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                cid = str(row.get("concept_id") or "").strip()
                par = str(row.get("parent_species") or "").strip()
                if cid and par:
                    d = dict(row)
                    concepts_by_id[cid] = d
                    concepts_by_parent.setdefault(par, []).append(d)
    elif (db_p := ws / "data" / "plantmatics.sqlite").is_file():
        try:
            with sqlite3.connect(f"file:{db_p}?mode=ro", uri=True) as conn:
                conn.row_factory = sqlite3.Row
                tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
                if "historical_infraspecific_concepts" in tbls:
                    for r in conn.execute("SELECT * FROM historical_infraspecific_concepts").fetchall():
                        d = dict(r)
                        cid, par = str(d.get("concept_id") or ""), str(d.get("parent_species") or "")
                        if cid and par:
                            concepts_by_id[cid] = d
                            concepts_by_parent.setdefault(par, []).append(d)
        except sqlite3.Error:
            pass

    return {
        "backbone": backbone,
        "native_subnations": ns_ranges,
        "concepts_by_id": concepts_by_id,
        "concepts_by_parent": concepts_by_parent,
        "cytology_2n": load_cytology_2n_map(ws),
    }


@functools.lru_cache(maxsize=8)
def load_taxonomy_registries_cached(ws_str: str, norm_state_fn: Callable[[Any], str]) -> Dict[str, Any]:
    return _read_taxonomy_registries(Path(ws_str), norm_state_fn)
