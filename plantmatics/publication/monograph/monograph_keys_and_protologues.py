"""Multi-style vascular-plant dichotomous keys, DELTA/Lucid multi-access matrices, and ICN Specimens Examined."""

from __future__ import annotations

from collections import defaultdict
import json
import math
from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from plantmatics.core.runtime.io_utils import atomic_write_text

PLANT_ONTOLOGY_TRAIT_CATALOG: Dict[str, Dict[str, Any]] = {
    "blade_length_mm": {"po_id": "PO:0020039", "pato_id": "PATO:0000122", "label": "Leaf lamina length", "unit": "mm"},
    "blade_width_mm": {"po_id": "PO:0020039", "pato_id": "PATO:0000921", "label": "Leaf lamina width", "unit": "mm"},
    "petiole_length_mm": {"po_id": "PO:0020038", "pato_id": "PATO:0000122", "label": "Petiole length", "unit": "mm"},
    "petiole_to_blade_ratio": {"po_id": "PO:0020038", "pato_id": "PATO:0001470", "label": "Petiole-to-blade length ratio", "unit": "ratio"},
    "aspect_ratio": {"po_id": "PO:0020039", "pato_id": "PATO:0002267", "label": "Lamina length-to-width ratio", "unit": "ratio"},
    "solidity": {"po_id": "PO:0020039", "pato_id": "PATO:0000052", "label": "Lamina lobing solidity", "unit": "index"},
    "plant_height_cm": {"po_id": "PO:0009047", "pato_id": "PATO:0000119", "label": "Plant shoot height", "unit": "cm"},
    "involucre_height_mm": {"po_id": "PO:0009049", "pato_id": "PATO:0000119", "label": "Involucre or floral cup height", "unit": "mm"},
    "micro_perigynium_length_mm": {"po_id": "PO:0009001", "pato_id": "PATO:0000122", "label": "Perigynium body length", "unit": "mm"},
    "micro_spore_length_mm": {"po_id": "PO:0025017", "pato_id": "PATO:0000122", "label": "Spore equatorial length", "unit": "mm"},
}

SUPPORTED_KEY_STYLES: Tuple[str, ...] = ("fsus", "fna", "phytokeys", "systematic_botany")


def _quantile(sorted_vals: Sequence[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return float(sorted_vals[0])
    pos = max(0.0, min(float(n - 1), q * (n - 1)))
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return float(sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac)


def format_botanical_interval(vals: Sequence[float], unit: str = "") -> str:
    """Format empirical measurements in canonical `(min-)q10-q90(-max) unit` floristic notation."""
    clean = sorted(float(v) for v in vals if v is not None and math.isfinite(float(v)))
    if not clean:
        return ""
    u_sfx = f" {unit}" if unit and unit not in {"ratio", "index"} else ""
    if len(clean) == 1:
        return f"{clean[0]:.2f}{u_sfx}"
    v_min, v_q10, v_q90, v_max = clean[0], _quantile(clean, 0.10), _quantile(clean, 0.90), clean[-1]
    lo_pre = f"({v_min:.2f}-)" if (v_q10 - v_min) > max(0.05, 0.08 * max(abs(v_q90), 1.0)) else ""
    hi_suf = f"(-{v_max:.2f})" if (v_max - v_q90) > max(0.05, 0.08 * max(abs(v_q90), 1.0)) else ""
    return f"{lo_pre}{v_q10:.2f}-{v_q90:.2f}{hi_suf}{u_sfx}"


def build_empirical_po_character_matrix(
    records: Sequence[Mapping[str, Any]],
    *,
    taxon_col: str = "species_standardized",
    trait_cols: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Summarize specimen trait distributions per taxon mapped onto Plant Ontology (`PO`/`PATO`) metadata."""
    by_taxon: Dict[str, List[Mapping[str, Any]]] = defaultdict(list)
    for rec in records:
        tx = str(rec.get(taxon_col) or rec.get("scientificName") or "").strip()
        if tx:
            by_taxon[tx].append(rec)

    if trait_cols is None:
        cand: Set[str] = set()
        skip = {taxon_col, "scientificName", "catalogNumber", "plant_individual_id", "decimalLatitude", "decimalLongitude", "year", "month", "day"}
        for rec in records:
            for k, v in rec.items():
                if k in skip or v is None or isinstance(v, (bool, dict, list)):
                    continue
                try:
                    fv = float(v)
                except (TypeError, ValueError):
                    continue
                if math.isfinite(fv):
                    cand.add(k)
        use_traits = sorted(cand)
    else:
        use_traits = [str(c) for c in trait_cols]

    taxa = sorted(by_taxon)
    characters: List[Dict[str, Any]] = []
    matrix: Dict[str, Dict[str, Dict[str, Any]]] = {tx: {} for tx in taxa}

    for tr in use_traits:
        meta = PLANT_ONTOLOGY_TRAIT_CATALOG.get(tr) or {
            "po_id": "PO:0009011",
            "pato_id": "PATO:0000001",
            "label": tr.replace("_", " ").capitalize(),
            "unit": "mm" if tr.endswith("_mm") else ("cm" if tr.endswith("_cm") else ""),
        }
        any_valid = False
        for tx in taxa:
            vals: List[float] = []
            for rec in by_taxon[tx]:
                raw = rec.get(tr)
                if raw in (None, ""):
                    continue
                try:
                    fv = float(raw)
                except (TypeError, ValueError):
                    continue
                if math.isfinite(fv):
                    vals.append(fv)
            if vals:
                any_valid = True
                sv = sorted(vals)
                matrix[tx][tr] = {
                    "n": len(sv),
                    "min": round(sv[0], 4),
                    "q10": round(_quantile(sv, 0.10), 4),
                    "median": round(_quantile(sv, 0.50), 4),
                    "q90": round(_quantile(sv, 0.90), 4),
                    "max": round(sv[-1], 4),
                    "interval_text": format_botanical_interval(sv, unit=str(meta["unit"])),
                }
        if any_valid:
            characters.append({"trait_key": tr, **meta})

    return {"taxa": taxa, "characters": characters, "matrix": matrix}


def build_generic_dichotomous_leads(char_matrix: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Construct a binary dichotomous key graph directly from empirical Plant Ontology trait quantiles."""
    taxa = list(char_matrix.get("taxa") or [])
    chars = list(char_matrix.get("characters") or [])
    mat = char_matrix.get("matrix") or {}
    if len(taxa) < 2:
        return []

    leads: List[Dict[str, Any]] = []
    counter = [0]

    def _split(group: List[str], used: Set[str], depth: int, parent_cid: Optional[int]) -> Optional[int]:
        if len(group) <= 1:
            return None
        counter[0] += 1
        cid = counter[0]

        best_score = -1.0
        best_split: Optional[Tuple[Dict[str, Any], float, List[str], List[str]]] = None
        for ch in chars:
            tk = ch["trait_key"]
            meds = [(tx, float(mat[tx][tk]["median"])) for tx in group if tk in mat.get(tx, {})]
            if len(meds) < len(group):
                continue
            meds.sort(key=lambda x: x[1])
            for idx in range(len(meds) - 1):
                g_lo = [m[0] for m in meds[: idx + 1]]
                g_hi = [m[0] for m in meds[idx + 1 :]]
                hi_of_lo = max(float(mat[t][tk]["q90"]) for t in g_lo)
                lo_of_hi = min(float(mat[t][tk]["q10"]) for t in g_hi)
                gap = lo_of_hi - hi_of_lo
                bal = min(len(g_lo), len(g_hi)) / float(len(group))
                reuse_pen = 0.25 if tk in used else 0.0
                score = gap + 0.5 * bal - reuse_pen
                if score > best_score:
                    best_score = score
                    cut = 0.5 * (meds[idx][1] + meds[idx + 1][1])
                    best_split = (ch, cut, g_lo, g_hi)

        if best_split is None:
            mid = max(1, len(group) // 2)
            ch = {"trait_key": "morphology_complex", "label": "Diagnostic character complex", "unit": ""}
            cut = 0.0
            g_lo, g_hi = group[:mid], group[mid:]
        else:
            ch, cut, g_lo, g_hi = best_split

        lbl = str(ch.get("label") or ch["trait_key"])
        unit = f" {ch['unit']}" if ch.get("unit") and ch["unit"] not in {"ratio", "index"} else ""
        lo_txt = f"{lbl} <= {cut:.2f}{unit}" if best_split is not None else f"{lbl} matching first clade group"
        hi_txt = f"{lbl} > {cut:.2f}{unit}" if best_split is not None else f"{lbl} matching alternate clade group"
        next_used = set(used) | {str(ch["trait_key"])}

        for lead_num, (sub_g, txt) in enumerate(((g_lo, lo_txt), (g_hi, hi_txt)), start=1):
            entry_idx = len(leads)
            leads.append({
                "couplet_id": cid,
                "lead_num": lead_num,
                "parent_couplet_id": parent_cid,
                "indent_depth": depth,
                "lead_text": txt,
                "next_couplet_id": None,
                "target_taxon": sub_g[0] if len(sub_g) == 1 else "",
            })
            if len(sub_g) > 1:
                child_cid = _split(sub_g, next_used, depth + 1, cid)
                leads[entry_idx]["next_couplet_id"] = child_cid
        return cid

    _split(taxa, set(), 0, None)
    return leads


def render_multistyle_dichotomous_key(
    leads: Sequence[Mapping[str, Any]],
    *,
    style: str = "fsus",
    title: str = "Dichotomous Identification Key",
) -> str:
    """Render a couplet graph in `fsus`, `fna`, `phytokeys`, or `systematic_botany` publication style."""
    st = str(style or "fsus").strip().lower()
    if st not in SUPPORTED_KEY_STYLES:
        raise ValueError(f"Unsupported key style '{style}'; valid styles: {SUPPORTED_KEY_STYLES}")
    lines: List[str] = [f"## {title} ({st.upper()})", ""]
    if st == "phytokeys":
        lines.append("| Couplet | Diagnostic Character State | Destination |")
        lines.append("| :--- | :--- | :--- |")
        for ld in leads:
            cid = int(ld["couplet_id"])
            ltr = "a" if int(ld["lead_num"]) == 1 else "b"
            dest = f"*{ld['target_taxon']}*" if ld.get("target_taxon") else str(ld.get("next_couplet_id") or "")
            lines.append(f"| {cid}{ltr} | {ld['lead_text']} | {dest} |")
        return "\n".join(lines) + "\n"

    for ld in leads:
        cid = int(ld["couplet_id"])
        lnum = int(ld["lead_num"])
        depth = int(ld.get("indent_depth") or 0)
        txt = str(ld["lead_text"])
        tgt = str(ld.get("target_taxon") or "").strip()
        nxt = ld.get("next_couplet_id")
        if st == "fsus":
            ind = "&emsp;" * depth
            if tgt:
                lines.append(f"{ind}{cid}. {txt} ... *{tgt}*  ")
            else:
                lines.append(f"{ind}{cid}. {txt}.  ")
        elif st == "fna":
            ltr = "a" if lnum == 1 else "b"
            dest = f"*{tgt}*" if tgt else str(nxt or "")
            lines.append(f"{cid}{ltr}. {txt} ... {dest}")
        else:
            # systematic_botany: 1. / 1'. formal monographic couplets
            mark = f"{cid}." if lnum == 1 else f"{cid}'."
            ind = "  " * depth
            dest = f"*{tgt}*" if tgt else f"{nxt}"
            lines.append(f"{ind}{mark} {txt} ... {dest}")
    return "\n".join(lines) + "\n"


def export_delta_multiaccess_bundle(char_matrix: Mapping[str, Any], out_dir: Union[str, Path]) -> Dict[str, str]:
    """Export standard DELTA (`specs`, `chars`, `items`) multi-access identification matrix files."""
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    taxa = list(char_matrix.get("taxa") or [])
    chars = list(char_matrix.get("characters") or [])
    mat = char_matrix.get("matrix") or {}

    specs_lines = [
        "*SHOW Plantmatics 2.0 DELTA Specifications",
        f"*NUMBER OF CHARACTERS {len(chars)}",
        f"*MAXIMUM NUMBER OF STATES 4",
        f"*MAXIMUM NUMBER OF ITEMS {len(taxa)}",
        "*CHARACTER TYPES " + " ".join(f"{i},RN" for i in range(1, len(chars) + 1)),
    ]
    chars_lines = ["*SHOW Plantmatics 2.0 DELTA Character List", "*CHARACTER LIST"]
    for i, ch in enumerate(chars, start=1):
        unit = str(ch.get("unit") or "").strip()
        chars_lines.append(f"#{i}. {ch['label']} <{ch.get('po_id', '')}>/")
        if unit:
            chars_lines.append(f"       {unit}/")

    items_lines = ["*SHOW Plantmatics 2.0 DELTA Item Descriptions", "*ITEM DESCRIPTIONS"]
    for tx in taxa:
        items_lines.append(f"# {tx}/")
        entries: List[str] = []
        for i, ch in enumerate(chars, start=1):
            st = mat.get(tx, {}).get(ch["trait_key"])
            if st:
                entries.append(f"{i},{st['q10']:.2f}-{st['q90']:.2f}")
        items_lines.append(" ".join(entries))

    p_specs = dest / "specs"
    p_chars = dest / "chars"
    p_items = dest / "items"
    atomic_write_text(p_specs, "\n".join(specs_lines) + "\n")
    atomic_write_text(p_chars, "\n".join(chars_lines) + "\n")
    atomic_write_text(p_items, "\n".join(items_lines) + "\n")
    return {"specs": str(p_specs), "chars": str(p_chars), "items": str(p_items)}


def export_lucid_multiaccess_json(char_matrix: Mapping[str, Any], out_json_path: Union[str, Path]) -> str:
    """Export interactive Lucid-compatible multi-access JSON key with Plant Ontology URIs."""
    taxa = list(char_matrix.get("taxa") or [])
    chars = list(char_matrix.get("characters") or [])
    mat = char_matrix.get("matrix") or {}
    payload = {
        "schema": "plantmatics.lucid.multiaccess.v2",
        "entities": [{"id": f"E{i}", "name": tx} for i, tx in enumerate(taxa, start=1)],
        "features": [
            {
                "id": f"F{i}",
                "trait_key": ch["trait_key"],
                "label": ch["label"],
                "unit": ch.get("unit", ""),
                "po_uri": f"http://purl.obolibrary.org/obo/{str(ch.get('po_id', '')).replace(':', '_')}",
                "type": "numeric_interval",
            }
            for i, ch in enumerate(chars, start=1)
        ],
        "scores": {
            tx: {
                ch["trait_key"]: {
                    "min": mat[tx][ch["trait_key"]]["min"],
                    "q10": mat[tx][ch["trait_key"]]["q10"],
                    "median": mat[tx][ch["trait_key"]]["median"],
                    "q90": mat[tx][ch["trait_key"]]["q90"],
                    "max": mat[tx][ch["trait_key"]]["max"],
                }
                for ch in chars
                if ch["trait_key"] in mat.get(tx, {})
            }
            for tx in taxa
        },
    }
    out_p = Path(out_json_path)
    atomic_write_text(out_p, json.dumps(payload, indent=2, sort_keys=True))
    return str(out_p)


def format_icn_specimens_examined(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    verified_catalog_numbers: Iterable[str] = (),
    redact_locality_details: bool = False,
) -> str:
    """Format hierarchical ICN `Specimens Examined` prose marking GUI-verified sheets with `!`."""
    verified = {str(c).strip() for c in verified_catalog_numbers if str(c).strip()}
    tree: Dict[str, Dict[str, Dict[str, List[str]]]] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for v in vouchers:
        country = str(v.get("countryCode") or v.get("country") or "USA").strip().upper()
        state = str(v.get("stateProvince") or "Unknown State").strip()
        county = str(v.get("county") or "Unknown County").strip()
        coll = str(v.get("recordedBy") or "s.coll.").strip()
        num = str(v.get("recordNumber") or "s.n.").strip()
        date_s = str(v.get("eventDate") or v.get("year") or "s.d.").strip()
        herb = str(v.get("institutionCode") or "HERB").strip().upper()
        cat = str(v.get("catalogNumber") or "").strip()
        seen_mark = "!" if (cat in verified or bool(v.get("gui_verified"))) else ""
        if redact_locality_details:
            cite = f"{coll} {num}, {date_s} [exact locality redacted for conservation] ({herb}{seen_mark})"
        else:
            cite = f"{coll} {num}, {date_s} ({herb}{seen_mark})"
        tree[country][state][county].append(cite)

    blocks: List[str] = []
    for country in sorted(tree):
        st_parts: List[str] = []
        for state in sorted(tree[country]):
            co_parts: List[str] = []
            for county in sorted(tree[country][state]):
                cites = "; ".join(sorted(tree[country][state][county]))
                co_parts.append(f"*{county}*: {cites}")
            st_parts.append(f"**{state}:** " + "; ".join(co_parts))
        blocks.append(f"**{country}.** " + " ".join(st_parts))
    return "\n\n".join(blocks)
