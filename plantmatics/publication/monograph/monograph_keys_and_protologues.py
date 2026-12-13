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

SUPPORTED_KEY_STYLES: Tuple[str, ...] = (
    "fsus",
    "fna",
    "phytokeys",
    "systematic_botany",
    "phytotaxa",
    "flora_europaea",
    "flora_of_australia",
    "kew_bulletin",
)

_DISCRETE_META_SKIP = frozenset({
    "species_standardized", "scientificName", "catalogNumber", "plant_individual_id",
    "decimalLatitude", "decimalLongitude", "year", "month", "day", "institutionCode",
    "recordedBy", "recordNumber", "eventDate", "countryCode", "country", "stateProvince",
    "county", "locality", "determiner_tier", "type_status", "triage_status",
    "sheet_image_uri", "image_path", "image_url", "pixels_per_mm", "is_type_specimen",
    "gui_verified", "identifiedBy", "bauplan_id", "route_track", "qc_flag_reason",
})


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
        cand_num: Set[str] = set()
        cand_cat: Set[str] = set()
        skip = set(_DISCRETE_META_SKIP) | {taxon_col}
        for rec in records:
            for k, v in rec.items():
                if k in skip or v is None or isinstance(v, (dict, list)):
                    continue
                if isinstance(v, bool):
                    cand_cat.add(k)
                    continue
                try:
                    fv = float(v)
                    if math.isfinite(fv):
                        cand_num.add(k)
                        continue
                except (TypeError, ValueError):
                    pass
                sv_txt = str(v).strip()
                if sv_txt and len(sv_txt) <= 48:
                    cand_cat.add(k)
        use_traits = sorted(cand_num | cand_cat)
    else:
        use_traits = [str(c) for c in trait_cols]

    taxa = sorted(by_taxon)
    characters: List[Dict[str, Any]] = []
    matrix: Dict[str, Dict[str, Dict[str, Any]]] = {tx: {} for tx in taxa}

    for tr in use_traits:
        meta = PLANT_ONTOLOGY_TRAIT_CATALOG.get(tr) or {
            "po_id": "PO:0009011",
            "pato_id": "PATO:0000001",
            "label": tr.replace("custom_", "").replace("bench_", "").replace("_", " ").capitalize(),
            "unit": "mm" if tr.endswith("_mm") else ("cm" if tr.endswith("_cm") else ""),
        }
        num_by_tx: Dict[str, List[float]] = {}
        cat_by_tx: Dict[str, List[str]] = {}
        for tx in taxa:
            for rec in by_taxon[tx]:
                raw = rec.get(tr)
                if raw in (None, ""):
                    continue
                if isinstance(raw, bool):
                    cat_by_tx.setdefault(tx, []).append("present" if raw else "absent")
                    continue
                try:
                    fv = float(raw)
                    if math.isfinite(fv):
                        num_by_tx.setdefault(tx, []).append(fv)
                        continue
                except (TypeError, ValueError):
                    pass
                s_val = str(raw).strip()
                if s_val:
                    cat_by_tx.setdefault(tx, []).append(s_val)

        if num_by_tx and len(num_by_tx) >= len(cat_by_tx):
            for tx, vals in num_by_tx.items():
                sv = sorted(vals)
                matrix[tx][tr] = {
                    "trait_type": "continuous",
                    "n": len(sv),
                    "min": round(sv[0], 4),
                    "q10": round(_quantile(sv, 0.10), 4),
                    "median": round(_quantile(sv, 0.50), 4),
                    "q90": round(_quantile(sv, 0.90), 4),
                    "max": round(sv[-1], 4),
                    "interval_text": format_botanical_interval(sv, unit=str(meta["unit"])),
                }
            characters.append({"trait_key": tr, "trait_type": "continuous", **meta})
        elif cat_by_tx:
            all_states: Set[str] = set()
            for tx, s_list in cat_by_tx.items():
                counts: Dict[str, int] = defaultdict(int)
                for st_v in s_list:
                    counts[st_v] += 1
                    all_states.add(st_v)
                modal = max(sorted(counts), key=lambda k_s: counts[k_s])
                matrix[tx][tr] = {
                    "trait_type": "discrete",
                    "n": len(s_list),
                    "modal_state": modal,
                    "states": sorted(counts),
                    "state_counts": dict(counts),
                    "interval_text": " or ".join(sorted(counts)),
                }
            if len(all_states) >= 2:
                characters.append({"trait_key": tr, "trait_type": "discrete", "states": sorted(all_states), **{**meta, "unit": ""}})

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
        best_split: Optional[Tuple[Dict[str, Any], str, str, List[str], List[str]]] = None
        for ch in chars:
            tk = ch["trait_key"]
            lbl_c = str(ch.get("label") or tk)
            reuse_pen = 0.25 if tk in used else 0.0
            if ch.get("trait_type") == "discrete":
                tx_states = [(tx, str(mat[tx][tk]["modal_state"])) for tx in group if tk in mat.get(tx, {}) and "modal_state" in mat[tx][tk]]
                if len(tx_states) < len(group):
                    continue
                uniq_st = sorted({s for _, s in tx_states})
                if len(uniq_st) < 2:
                    continue
                for st_val in uniq_st:
                    g_pos = [tx for tx, s in tx_states if s == st_val]
                    g_neg = [tx for tx, s in tx_states if s != st_val]
                    if not g_pos or not g_neg:
                        continue
                    # Gini purity split score (pure partition -> gain = 1.0)
                    neg_states = sorted({s for _, s in tx_states if s != st_val})
                    overlap_n = sum(1 for tx in g_neg if st_val in (mat[tx][tk].get("states") or []))
                    purity = 1.0 - (overlap_n / float(len(group)))
                    bal = min(len(g_pos), len(g_neg)) / float(len(group))
                    score = 1.35 * purity + 0.5 * bal - reuse_pen
                    if score > best_score:
                        best_score = score
                        best_split = (ch, f"{lbl_c}: {st_val}", f"{lbl_c}: {' or '.join(neg_states)}", g_pos, g_neg)
            else:
                meds = [(tx, float(mat[tx][tk]["median"])) for tx in group if tk in mat.get(tx, {}) and "median" in mat[tx][tk]]
                if len(meds) < len(group):
                    continue
                meds.sort(key=lambda x: x[1])
                unit_c = f" {ch['unit']}" if ch.get("unit") and ch["unit"] not in {"ratio", "index"} else ""
                span = max(1e-6, float(meds[-1][1]) - float(meds[0][1]))
                for idx in range(len(meds) - 1):
                    g_lo = [m[0] for m in meds[: idx + 1]]
                    g_hi = [m[0] for m in meds[idx + 1 :]]
                    hi_of_lo = max(float(mat[t][tk]["q90"]) for t in g_lo)
                    lo_of_hi = min(float(mat[t][tk]["q10"]) for t in g_hi)
                    norm_gap = max(-1.0, min(1.0, (lo_of_hi - hi_of_lo) / span))
                    bal = min(len(g_lo), len(g_hi)) / float(len(group))
                    score = norm_gap + 0.5 * bal - reuse_pen
                    if score > best_score:
                        best_score = score
                        cut = 0.5 * (meds[idx][1] + meds[idx + 1][1])
                        best_split = (ch, f"{lbl_c} <= {cut:.2f}{unit_c}", f"{lbl_c} > {cut:.2f}{unit_c}", g_lo, g_hi)

        if best_split is None:
            mid = max(1, len(group) // 2)
            ch = {"trait_key": "morphology_complex", "label": "Diagnostic character complex", "unit": ""}
            lo_txt, hi_txt, g_lo, g_hi = "Diagnostic character complex matching first clade group", "Diagnostic character complex matching alternate clade group", group[:mid], group[mid:]
        else:
            ch, lo_txt, hi_txt, g_lo, g_hi = best_split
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
        elif st == "phytotaxa":
            prefix = f"{cid}." if lnum == 1 else "–"
            dest = f"**_{tgt}_**" if tgt else f"**{nxt}**"
            lines.append(f"{prefix} {txt} ...... {dest}")
        elif st == "flora_europaea":
            ind = "  " * depth
            dest = f"*{tgt}*" if tgt else str(nxt or "")
            lines.append(f"{ind}{cid}. {txt} ... {dest}")
        elif st == "flora_of_australia":
            prefix = f"{cid}" if lnum == 1 else f"{cid}:"
            dest = f"*{tgt}*" if tgt else str(nxt or "")
            lines.append(f"{prefix} {txt} ... {dest}")
        elif st == "kew_bulletin":
            ltr = "a" if lnum == 1 else "b"
            dest = f"*{tgt}*" if tgt else f"go to {nxt}"
            lines.append(f"{cid}{ltr}. {txt} — {dest}")
        else:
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
        "*CHARACTER TYPES " + " ".join(f"{i},{'UM' if ch.get('trait_type') == 'discrete' else 'RN'}" for i, ch in enumerate(chars, start=1)),
    ]
    chars_lines = ["*SHOW Plantmatics 2.0 DELTA Character List", "*CHARACTER LIST"]
    for i, ch in enumerate(chars, start=1):
        unit = str(ch.get("unit") or "").strip()
        chars_lines.append(f"#{i}. {ch['label']} <{ch.get('po_id', '')}>/")
        if ch.get("trait_type") == "discrete":
            for s_idx, st_nm in enumerate(ch.get("states") or [], start=1):
                chars_lines.append(f"       {s_idx}. {st_nm}/")
        elif unit:
            chars_lines.append(f"       {unit}/")

    items_lines = ["*SHOW Plantmatics 2.0 DELTA Item Descriptions", "*ITEM DESCRIPTIONS"]
    for tx in taxa:
        items_lines.append(f"# {tx}/")
        entries: List[str] = []
        for i, ch in enumerate(chars, start=1):
            st = mat.get(tx, {}).get(ch["trait_key"])
            if not st:
                continue
            if st.get("trait_type") == "discrete":
                all_s = list(ch.get("states") or [])
                idxs = [str(all_s.index(s) + 1) for s in (st.get("states") or []) if s in all_s]
                if idxs:
                    entries.append(f"{i},{'/'.join(idxs)}")
            else:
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
                "type": "discrete_states" if ch.get("trait_type") == "discrete" else "numeric_interval",
                **({"states": list(ch.get("states") or [])} if ch.get("trait_type") == "discrete" else {}),
            }
            for i, ch in enumerate(chars, start=1)
        ],
        "scores": {
            tx: {
                ch["trait_key"]: (
                    {"modal_state": mat[tx][ch["trait_key"]]["modal_state"], "states": mat[tx][ch["trait_key"]]["states"]}
                    if mat[tx][ch["trait_key"]].get("trait_type") == "discrete"
                    else {k: mat[tx][ch["trait_key"]][k] for k in ("min", "q10", "median", "q90", "max")}
                )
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
