"""Dynamic base chromosome number (x) inference, holocentric dysploid bypass, and BYO cytology CSV intake."""

from __future__ import annotations

from collections import Counter
import csv
import io
import math
from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

from plantmatics.harvest.intake.universal_taxon_standardizer import standardize_vascular_taxon

HOLOCENTRIC_FAMILIES = frozenset({"cyperaceae", "juncaceae", "droseraceae"})
HOLOCENTRIC_GENERA = frozenset({
    "carex", "cyperus", "scirpus", "eleocharis", "rhynchospora", "schoenoplectus",
    "fimbristylis", "scleria", "kobresia", "juncus", "luzula", "cuscuta", "drosera",
})
ASTERACEAE_FAMILIES = frozenset({"asteraceae", "compositae"})
PACKERA_GENERA = frozenset({"packera", "senecio", "cineraria"})

_PACKERA_X22: Dict[int, int] = {22 * k: k for k in range(2, 9)}
_PACKERA_X23: Dict[int, int] = {23 * k: k for k in range(2, 9)}


def is_holocentric_taxon(target_genus: str = "", target_family: str = "") -> bool:
    """Return True when the genus or family has holocentric chromosomes (agmatoploidy / dysploid series)."""
    g = re.sub(r"[^a-z]", "", str(target_genus or "").strip().split()[0].lower()) if str(target_genus or "").strip() else ""
    f = re.sub(r"[^a-z]", "", str(target_family or "").strip().lower())
    return (g in HOLOCENTRIC_GENERA) or (f in HOLOCENTRIC_FAMILIES)


def is_asteraceae_context(target_genus: str = "", target_family: str = "") -> bool:
    """Return True when the target genus/family belongs to Asteraceae (for ICNA archive gating)."""
    f = re.sub(r"[^a-z]", "", str(target_family or "").strip().lower())
    if f:
        return f in ASTERACEAE_FAMILIES
    g = re.sub(r"[^a-z]", "", str(target_genus or "").strip().split()[0].lower()) if str(target_genus or "").strip() else ""
    return g in PACKERA_GENERA


def infer_genus_base_x(
    counts_2n: Iterable[Any] = (),
    *,
    target_genus: str = "",
    target_family: str = "",
    explicit_base_x: Optional[int] = None,
    holocentric: Optional[bool] = None,
) -> Dict[str, Any]:
    """Infer modal haploid base chromosome number `x` or enable holocentric agmatoploid bypass."""
    clean_2n: List[int] = []
    for v in counts_2n:
        try:
            iv = int(round(float(v)))
            if 4 <= iv <= 1200:
                clean_2n.append(iv)
        except (TypeError, ValueError):
            continue

    eff_holo = bool(holocentric) if holocentric is not None else is_holocentric_taxon(target_genus, target_family)
    if eff_holo:
        return {
            "base_x": None,
            "holocentric": True,
            "source": "holocentric_agmatoploid_bypass",
            "candidate_bases": [],
            "n_counts_evaluated": len(clean_2n),
            "dysploid_series_detected": len(set(clean_2n)) >= 2,
        }

    if explicit_base_x is not None and int(explicit_base_x) >= 2:
        bx = int(explicit_base_x)
        return {
            "base_x": bx,
            "holocentric": False,
            "source": "explicit_override",
            "candidate_bases": [bx],
            "n_counts_evaluated": len(clean_2n),
            "dysploid_series_detected": False,
        }

    g_low = str(target_genus or "").strip().split()[0].lower() if str(target_genus or "").strip() else ""
    if g_low in PACKERA_GENERA and not clean_2n:
        return {
            "base_x": 23,
            "holocentric": False,
            "source": "packera_canonical_default",
            "candidate_bases": [23, 22],
            "n_counts_evaluated": 0,
            "dysploid_series_detected": False,
        }

    if not clean_2n:
        return {
            "base_x": 23 if g_low in PACKERA_GENERA else None,
            "holocentric": False,
            "source": "insufficient_counts",
            "candidate_bases": [],
            "n_counts_evaluated": 0,
            "dysploid_series_detected": False,
        }

    # Candidate haploid bases from observed even 2n values (x = 2n / 2 or 2n / 4)
    cand_set = set()
    for v in clean_2n:
        if v % 2 == 0 and 3 <= (v // 2) <= 120:
            cand_set.add(v // 2)
        if v % 4 == 0 and 3 <= (v // 4) <= 120:
            cand_set.add(v // 4)
    if not cand_set:
        cand_set.add(max(3, min(clean_2n) // 2))

    # Score each candidate x by explained polyploid multiples (2x..12x) + diploid anchor frequency
    freq = Counter(clean_2n)
    scored: List[Tuple[int, int, int, int]] = []
    for bx in sorted(cand_set):
        explained = 0
        diploid_hits = freq.get(2 * bx, 0)
        for v, cnt in freq.items():
            if v >= 2 * bx and v % bx == 0 and (v // bx) <= 16:
                explained += cnt
        # Maximize explained counts, then diploid anchor count, prefer smaller canonical x (e.g., 36 over 72 when 72 & 144 exist)
        scored.append((explained, diploid_hits, -bx, bx))
    scored.sort(reverse=True)
    best_x = scored[0][3]
    top_bases = [s[3] for s in scored[:3]]
    has_dys = any(v % best_x != 0 for v in clean_2n)
    return {
        "base_x": best_x,
        "holocentric": False,
        "source": "empirical_modal_inference",
        "candidate_bases": top_bases,
        "n_counts_evaluated": len(clean_2n),
        "dysploid_series_detected": has_dys,
    }


def classify_universal_cytotype(
    n_val: Optional[int],
    sp_2n: int,
    b_chr: int = 0,
    approx: int = 0,
    raw_str: str = "",
    *,
    force_odd: bool = False,
    base_x: Optional[int] = None,
    holocentric: bool = False,
    target_genus: str = "Packera",
) -> Dict[str, Any]:
    """Classify a chromosome count into ploidy level using explicit/inferred `base_x` or holocentric bypass."""
    if holocentric:
        n_eff = None if (force_odd or sp_2n % 2 == 1) else (n_val if n_val is not None else sp_2n // 2)
        return {
            "raw_count_str": raw_str,
            "gametophytic_n": n_eff,
            "sporophytic_2n": sp_2n,
            "base_x": None,
            "ploidy_level": None,
            "cytotype_label": f"2n={sp_2n} (holocentric)",
            "b_chromosomes": b_chr,
            "is_aneuploid_or_odd_ploid": 0,
            "is_approximate": approx,
        }

    g_low = str(target_genus or "Packera").strip().split()[0].lower()
    bx: Optional[int] = None
    pl: Optional[int] = None
    if base_x is not None and int(base_x) >= 2:
        eff_x = int(base_x)
        if sp_2n >= 2 * eff_x and sp_2n % eff_x == 0 and (sp_2n // eff_x) <= 16:
            bx = eff_x
            pl = sp_2n // eff_x
        else:
            for k in range(2, 13):
                tol = 2 if k >= 6 else 1
                if abs(sp_2n - eff_x * k) <= tol:
                    bx = eff_x
                    pl = k
                    break
    elif g_low in PACKERA_GENERA:
        bx, pl = (22, _PACKERA_X22[sp_2n]) if sp_2n in _PACKERA_X22 else ((23, _PACKERA_X23[sp_2n]) if sp_2n in _PACKERA_X23 else (None, None))
        if pl is None:
            for k in range(2, 9):
                if (22 * k - min(6, k)) <= sp_2n <= (23 * k + 2):
                    pl = k
                    break

    is_odd = int(force_odd or pl is None or pl in (3, 5, 7, 9) or sp_2n % 2 == 1)
    n_eff = None if (force_odd or sp_2n % 2 == 1) else (sp_2n // 2 if (pl is not None and n_val is None) else n_val)
    return {
        "raw_count_str": raw_str,
        "gametophytic_n": n_eff,
        "sporophytic_2n": sp_2n,
        "base_x": bx,
        "ploidy_level": pl,
        "cytotype_label": f"{pl}x" if pl is not None else "aneuploid",
        "b_chromosomes": b_chr,
        "is_aneuploid_or_odd_ploid": is_odd,
        "is_approximate": approx,
    }


def _opt_float(val: Any) -> Optional[float]:
    try:
        fv = float(str(val or "").strip())
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _opt_int(val: Any) -> Optional[int]:
    fv = _opt_float(val)
    return int(round(fv)) if fv is not None else None


def parse_byo_cytology_csv(
    csv_source: Union[str, Path],
    *,
    is_raw_text: bool = False,
    target_genus: str = "",
    target_family: str = "",
    explicit_base_x: Optional[int] = None,
    holocentric: Optional[bool] = None,
) -> Dict[str, Any]:
    """Parse a user-supplied BYO Cytology or Flow-Cytometry CSV with dynamic base-x / holocentric inference."""
    raw_txt = str(csv_source) if is_raw_text else Path(csv_source).read_text(encoding="utf-8-sig")
    delim = "\t" if ("\t" in raw_txt.splitlines()[0] if raw_txt.splitlines() else False) else ","
    reader = csv.DictReader(io.StringIO(raw_txt), delimiter=delim)
    raw_rows = [{str(k or "").strip().lower(): str(v or "").strip() for k, v in r.items()} for r in reader]

    pick = lambda row, *ks: next((row[k] for k in ks if row.get(k)), "")
    observed_2n: List[int] = []
    for row in raw_rows:
        v2n = _opt_int(pick(row, "2n", "sporophytic_2n", "chromosome_2n"))
        vn = _opt_int(pick(row, "n", "gametophytic_n"))
        if v2n is None and vn is not None:
            v2n = vn * 2
        if v2n is not None:
            observed_2n.append(v2n)

    inferred = infer_genus_base_x(
        observed_2n,
        target_genus=target_genus,
        target_family=target_family,
        explicit_base_x=explicit_base_x,
        holocentric=holocentric,
    )
    eff_x = inferred["base_x"]
    eff_holo = bool(inferred["holocentric"])

    records: List[Dict[str, Any]] = []
    for idx, row in enumerate(raw_rows, start=1):
        cat = pick(row, "catalognumber", "catalog_number", "genetic_sample_id", "sample_id")
        sp_raw = pick(row, "species_standardized", "species", "taxon", "scientificname", "scientific_name")
        sp_std = standardize_vascular_taxon(sp_raw, target_genus=target_genus or None, allow_any_genus=True) or sp_raw
        if not sp_std and not cat:
            continue
        vn = _opt_int(pick(row, "n", "gametophytic_n"))
        v2n = _opt_int(pick(row, "2n", "sporophytic_2n", "chromosome_2n"))
        if v2n is None and vn is not None:
            v2n = vn * 2
        c2_pg = _opt_float(pick(row, "2c_pg", "c_value_2c_pg", "2c", "genome_size_2c_pg"))
        c1_pg = _opt_float(pick(row, "1c_pg", "c_value_1c_pg", "1c")) or (round(c2_pg / 2.0, 4) if c2_pg else None)
        pl_raw = pick(row, "ploidy_level", "ploidy")
        pl_exp = _opt_int(re.sub(r"[^0-9]", "", pl_raw)) if pl_raw else None

        if v2n is not None:
            cls = classify_universal_cytotype(
                vn, v2n, 0, 0, f"2n={v2n}",
                base_x=eff_x, holocentric=eff_holo, target_genus=target_genus or (sp_std.split()[0] if sp_std else ""),
            )
            if pl_exp is not None and not eff_holo:
                cls["ploidy_level"] = pl_exp
                cls["cytotype_label"] = f"{pl_exp}x"
        else:
            cls = {
                "raw_count_str": f"2C={c2_pg} pg" if c2_pg is not None else (pl_raw or ""),
                "gametophytic_n": vn,
                "sporophytic_2n": None,
                "base_x": eff_x,
                "ploidy_level": pl_exp,
                "cytotype_label": f"{pl_exp}x" if pl_exp is not None else ("flow_cytometry" if c2_pg is not None else "unknown"),
                "b_chromosomes": 0,
                "is_aneuploid_or_odd_ploid": int(pl_exp in (3, 5, 7)) if pl_exp is not None else 0,
                "is_approximate": 0,
            }

        records.append({
            "cytology_id": f"BYO_{idx:05d}",
            "source_db": "BYO_Cytology_CSV",
            "source_record_id": cat or f"row_{idx}",
            "catalogNumber": cat or None,
            "species_standardized": sp_std or f"{target_genus or 'Taxon'} sp.",
            "original_taxon_name": sp_raw or sp_std,
            "c_value_1c_pg": c1_pg,
            "c_value_2c_pg": c2_pg,
            "cytology_linkage_tier": "C1_Direct_Cytovoucher" if cat else "C3_Taxon_Monomorphic",
            **cls,
        })

    return {
        "inference": inferred,
        "n_records": len(records),
        "n_taxa": len({r["species_standardized"] for r in records}),
        "records": records,
    }
