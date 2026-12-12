"""Unified parsers for continuous bench CSVs, discrete/meristic character tables, and NEXUS matrices."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

_META_COLS = {
    "catalognumber", "specimen_id", "id", "voucher_id", "plant_individual_id",
    "species_standardized", "scientificname", "taxon", "species",
    "institutioncode", "herbarium", "organ_zone", "leaf_zone",
    "type_status", "typestatus", "pixels_per_mm", "scale_mm", "is_calibrated_mm",
    "notes", "mfa_block_name", "source_file",
}
_METRIC_SUFFIXES = ("_mm", "_cm", "_um", "_mm2", "_cm2", "_m")


@dataclass
class ParsedTraitTable:
    """Partitioned continuous + discrete/meristic botanical trait records."""

    specimens: List[Dict[str, Any]] = field(default_factory=list)
    continuous_rows: List[Dict[str, Any]] = field(default_factory=list)
    discrete_rows: List[Dict[str, Any]] = field(default_factory=list)
    continuous_cols: List[str] = field(default_factory=list)
    discrete_cols: List[str] = field(default_factory=list)
    physical_metric_cols: List[str] = field(default_factory=list)
    source_file: str = ""


def _clean_col(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9]+", "_", str(name or "").strip()).strip("_").lower()
    if not s:
        return "trait"
    return f"t_{s}" if s[0].isdigit() else s


def parse_morph_trait_table(path: Path) -> ParsedTraitTable:
    """Parse any continuous, discrete, meristic, or mixed botanical CSV/TSV into typed blocks."""
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    if df.empty:
        return ParsedTraitTable(source_file=path.name)

    cols_low = {c.lower().strip(): c for c in df.columns}
    cat_c = next((cols_low[k] for k in ("catalognumber", "specimen_id", "id", "voucher_id") if k in cols_low), None)
    sp_c = next((cols_low[k] for k in ("species_standardized", "scientificname", "taxon", "species") if k in cols_low), None)
    inst_c = next((cols_low[k] for k in ("institutioncode", "herbarium") if k in cols_low), None)
    zn_c = next((cols_low[k] for k in ("organ_zone", "leaf_zone") if k in cols_low), None)
    tp_c = next((cols_low[k] for k in ("type_status", "typestatus") if k in cols_low), None)
    ppm_c = next((cols_low[k] for k in ("pixels_per_mm", "scale_mm") if k in cols_low), None)

    trait_cols = [c for c in df.columns if c.lower().strip() not in _META_COLS]
    cont_cols: List[str] = []
    disc_cols: List[str] = []
    metric_cols: List[str] = []
    col_map: Dict[str, str] = {}

    records = df.to_dict("records")
    for raw_c in trait_cols:
        vals = [str(r.get(raw_c) or "").strip() for r in records if str(r.get(raw_c) or "").strip() not in ("", "NA", "NaN", "null", "?")]
        if not vals:
            continue
        clean_c = _clean_col(raw_c)
        col_map[raw_c] = clean_c
        nums: List[float] = []
        has_str = False
        for v in vals:
            try:
                fv = float(v)
                if math.isfinite(fv):
                    nums.append(fv)
            except ValueError:
                has_str = True
        if has_str:
            disc_cols.append(clean_c)
        else:
            uniq = set(nums)
            all_int = all(float(x).is_integer() for x in nums)
            low_nm = clean_c.lower()
            if uniq <= {0.0, 1.0} or (all_int and len(uniq) <= 6 and any(t in low_nm for t in ("count", "n_", "state", "score", "present", "absent", "class"))):
                disc_cols.append(clean_c)
            else:
                cont_cols.append(clean_c)
                if low_nm.endswith(_METRIC_SUFFIXES) or low_nm in ("length_mm", "width_mm", "area_mm2", "diameter_mm", "height_cm"):
                    metric_cols.append(clean_c)

    specimens: List[Dict[str, Any]] = []
    cont_rows: List[Dict[str, Any]] = []
    disc_rows: List[Dict[str, Any]] = []

    for idx, r in enumerate(records, start=1):
        cat = str(r.get(cat_c) or f"{path.stem}_{idx:04d}").strip() if cat_c else f"{path.stem}_{idx:04d}"
        sp = str(r.get(sp_c) or "").strip() if sp_c else ""
        inst = str(r.get(inst_c) or "").strip() if inst_c else ""
        zn = str(r.get(zn_c) or "").strip() if zn_c else ""
        tp = str(r.get(tp_c) or "").strip() if tp_c else ""
        ppm_val: Optional[float] = None
        if ppm_c and str(r.get(ppm_c) or "").strip():
            try:
                pv = float(r[ppm_c])
                if math.isfinite(pv) and pv > 0.0:
                    ppm_val = pv
            except ValueError:
                pass

        c_row: Dict[str, Any] = {"catalogNumber": cat, "species_standardized": sp, "organ_zone": zn}
        d_row: Dict[str, Any] = {"catalogNumber": cat, "species_standardized": sp, "organ_zone": zn}
        has_metric_val = False

        for raw_c, clean_c in col_map.items():
            raw_v = str(r.get(raw_c) or "").strip()
            if raw_v in ("", "NA", "NaN", "null", "?"):
                continue
            if clean_c in cont_cols:
                try:
                    fv = float(raw_v)
                    if math.isfinite(fv):
                        c_row[clean_c] = fv
                        if clean_c in metric_cols:
                            has_metric_val = True
                except ValueError:
                    pass
            elif clean_c in disc_cols:
                d_row[clean_c] = raw_v

        is_cal = bool((ppm_val is not None and ppm_val > 0.0) or has_metric_val)
        specimens.append({
            "specimen_id": cat, "catalogNumber": cat, "species_standardized": sp,
            "institutionCode": inst, "organ_zone": zn, "type_status": tp,
            "pixels_per_mm": ppm_val, "is_calibrated_mm": is_cal,
            "scale_source": "metric_bench_mm" if has_metric_val else ("ppm_header" if ppm_val else "uncalibrated"),
        })
        if len(c_row) > 3:
            cont_rows.append(c_row)
        if len(d_row) > 3:
            disc_rows.append(d_row)

    return ParsedTraitTable(
        specimens=specimens, continuous_rows=cont_rows, discrete_rows=disc_rows,
        continuous_cols=sorted(set(cont_cols)), discrete_cols=sorted(set(disc_cols)),
        physical_metric_cols=sorted(set(metric_cols)), source_file=path.name,
    )


def parse_morph_nexus_matrix(path: Path) -> ParsedTraitTable:
    """Parse standard discrete or continuous morphological NEXUS (`BEGIN CHARACTERS; ... MATRIX ...;`)."""
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    m_mat = re.search(r"\bMATRIX\b(.*?);", text, re.I | re.S)
    if not m_mat:
        return ParsedTraitTable(source_file=path.name)

    is_cont = bool(re.search(r"DATATYPE\s*=\s*CONTINUOUS", text, re.I))
    # Extract optional CHARLABELS
    char_labels: List[str] = []
    m_cl = re.search(r"\bCHARLABELS\b(.*?);", text, re.I | re.S)
    if m_cl:
        char_labels = [_clean_col(tk.strip("'\"")) for tk in re.findall(r"'[^']+'|\"[^\"]+\"|\S+", m_cl.group(1))]

    mat_lines = [ln.strip() for ln in m_mat.group(1).splitlines() if ln.strip() and not ln.strip().startswith("[")]
    specimens: List[Dict[str, Any]] = []
    cont_rows: List[Dict[str, Any]] = []
    disc_rows: List[Dict[str, Any]] = []
    max_chars = 0

    parsed_rows: List[Tuple[str, List[str]]] = []
    for ln in mat_lines:
        ln_clean = re.sub(r"\[[^\]]*\]", "", ln).strip()
        if not ln_clean:
            continue
        m_row = re.match(r"^('[^']+'|\"[^\"]+\"|\S+)\s+(.+)$", ln_clean)
        if not m_row:
            continue
        tax = m_row.group(1).strip("'\"").replace("_", " ")
        rest = m_row.group(2).strip()
        if is_cont or (" " in rest and len(rest.split()) >= 2):
            states = rest.split()
        else:
            states = list(rest.replace(" ", ""))
        max_chars = max(max_chars, len(states))
        parsed_rows.append((tax, states))

    col_names = [char_labels[i] if i < len(char_labels) else f"char_{i + 1:02d}" for i in range(max_chars)]
    for idx, (tax, states) in enumerate(parsed_rows, start=1):
        cat = f"{path.stem}_{idx:03d}"
        specimens.append({
            "specimen_id": cat, "catalogNumber": cat, "species_standardized": tax,
            "institutionCode": "", "organ_zone": "", "type_status": "",
            "pixels_per_mm": None, "is_calibrated_mm": False, "scale_source": "nexus_matrix",
        })
        if is_cont:
            row_c: Dict[str, Any] = {"catalogNumber": cat, "species_standardized": tax, "organ_zone": ""}
            for cn, sv in zip(col_names, states):
                try:
                    fv = float(sv)
                    if math.isfinite(fv):
                        row_c[cn] = fv
                except ValueError:
                    pass
            cont_rows.append(row_c)
        else:
            row_d: Dict[str, Any] = {"catalogNumber": cat, "species_standardized": tax, "organ_zone": ""}
            for cn, sv in zip(col_names, states):
                if sv not in ("?", "-"):
                    row_d[cn] = sv
            disc_rows.append(row_d)

    return ParsedTraitTable(
        specimens=specimens,
        continuous_rows=cont_rows,
        discrete_rows=disc_rows,
        continuous_cols=col_names if is_cont else [],
        discrete_cols=[] if is_cont else col_names,
        physical_metric_cols=[],
        source_file=path.name,
    )
