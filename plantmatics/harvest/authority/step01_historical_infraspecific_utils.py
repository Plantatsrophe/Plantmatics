"""Historical infraspecific/heterotypic concept normalization, pre-lumping slip parser, and type-harvest helpers."""

from __future__ import annotations

import json
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from plantmatics.harvest.authority.step01_concept_authority_utils import (
    AUTHOR_HYPOTHESIS_REGEXES,
    CORE_PACKERA_GOLD_REGEXES,
    CORE_PACKERA_GOLD_SURNAMES,
    REGIONAL_AND_HISTORICAL_SILVER_REGEXES,
    REGIONAL_AND_HISTORICAL_SILVER_SURNAMES,
    _clean_str,
    _parse_year_token,
)
from plantmatics.harvest.authority.step01_historical_slip_parser import (
    extract_event_concept_matches,
    parse_verbatim_history_events,
    propagate_exsiccatae_historical_links,
)

# Orthographic masculine/feminine & spelling harmonization to canonical Packera varietal epithet.
EPITHET_CANONICAL_MAP: Dict[str, str] = {
    "semicordatus": "semicordata", "flavulus": "flavula", "praelongus": "praelonga",
    "neoscoticus": "neoscotica", "rotundus": "rotundata", "elongatus": "elongata",
    "divisifolius": "divisifolia", "intercursus": "intercursa", "aquilonius": "aquilonia",
    "fastigiatus": "fastigiata", "aurantiacus": "aurantiaca", "foliosus": "foliosa",
    "angustifolius": "angustifolia", "heterophyllus": "heterophylla", "lanceolatus": "lanceolata",
    "lobatus": "lobata", "lyratus": "lyrata", "mississipianus": "mississipiana",
    "carolinianus": "caroliniana", "discoideus": "discoidea", "croceus": "crocea",
    "atropurpureus": "atropurpurea", "pseudotomentosus": "pseudotomentosa",
    "gypsophilus": "gypsophila", "firmifolius": "firmifolia", "victorini": "victorinii",
    "subtomentosus": "subtomentosa", "griffithii": "griffithsii", "eradiatus": "eradiata",
    "alpinus": "alpina", "compactus": "compacta", "subnudus": "subnuda",
    "sparsilobatus": "sparsilobata", "contractus": "contracta", "acraeus": "acraea",
    "celsus": "celsa", "purshianus": "purshiana", "pygmaeus": "pygmaea",
    "lithophilus": "lithophila", "lanatus": "lanata", "molestus": "molesta",
    "intrepidus": "intrepida", "erosodentatus": "erosodentata", "balsamita": "balsamitae",
}

# Pure single-trait botanical formae audited separately from populations/varieties.
PURE_FORMA_EPITHETS: Set[str] = {
    "ecoronatus", "ecoronata", "tristis", "invenustus", "invenusta",
    "inornatus", "inornata", "inchoatus", "inchoata", "verecundus", "verecunda",
    "robustior", "ornatus", "ornata", "lingulatus", "lingulata",
}

# Synonyms that represent homotypic/replaced core concepts or misapplied parent binomials (not segregates).
EXCLUDED_CORE_SYNONYMS_BY_PARENT: Dict[str, Set[str]] = {
    "Packera dubia": {
        "senecio tomentosus", "packera tomentosa", "cineraria dubia",
        "senecio dubius", "cineraria integrifolia", "cineraria diversifolia",
        "cineraria heterophylla", "cineraria integrifolia var. heterophylla",
        "cineraria integrifolius var. heterophyllus", "senecio integrifolius var. heterophyllus",
        "cineraria integrifolia var. minor", "packera dubia var. heterophylla", "packera dubia var. minor",
    },
    "Packera aurea": {
        "senecio aureus", "cacalia aurea", "tephroseris aurea", "jacobaea aurea",
        "cineraria balsamita", "senecio aureus var. semicordatus",
        "senecio semicordatus", "packera aurea var. semicordata",
    },
    "Packera paupercula": {"senecio pauperculus", "senecio balsamitae var. pauperculus"},
    "Packera obovata": {"senecio obovatus", "senecio aureus var. obovatus"},
    "Packera anonyma": {"senecio anonymus"},
    "Packera crawfordii": {
        "senecio crawfordii", "senecio balsamitae var. crawfordii",
        "senecio pauperculus subsp. crawfordii", "senecio pauperculus var. crawfordii",
        "senecio aureus var. pauperculus",
    },
    "Packera schweinitziana": {"senecio schweinitzianus"},
    "Packera glabella": {"senecio glabellus"},
    "Packera pseudaurea": {"senecio pseudaureus"},
    "Packera indecora": {"senecio indecorus"},
    "Packera pauciflora": {"senecio pauciflorus", "senecio aureus var. pauciflorus"},
    "Packera plattensis": {"senecio plattensis"},
    "Packera millefolium": {"senecio millefolium"},
    "Packera antennariifolia": {"senecio antennariifolius"},
}

AUTONYM_FILLER_EPITHETS: Set[str] = {"typicus", "typica", "genuinus", "genuina", "orig"}
_INFRA_RE = re.compile(
    r"\b([A-Z][a-z-]+)\s+([a-z][a-z-]+)\s+(subsp|ssp|var|f|forma)\.?\s+([a-z][a-z-]+)\b",
    re.IGNORECASE,
)
_BINOM_RE = re.compile(r"\b(Packera|Senecio|Cineraria|Tephroseris|Cacalia|Jacobaea)\s+([a-z][a-z-]+)\b", re.IGNORECASE)
_TYPE_STATUS_RE = re.compile(
    r"\b(holo|iso|lecto|neo|epi|syn|isolecto|isoneo|isosyn|para|isopara|co)?type\b",
    re.IGNORECASE,
)


def parent_epithet_stem(epithet: str) -> str:
    ep = re.sub(r"[^a-z-]", "", epithet.lower().strip())
    return re.sub(r"(?:us|a|um|is|e|ii|i)$", "", ep)


def normalize_concept_epithet(epithet: str) -> str:
    ep = re.sub(r"[^a-z-]", "", epithet.lower().strip())
    return EPITHET_CANONICAL_MAP.get(ep, ep)


def is_autonym_for_parent(parent_species: str, epithet: str) -> bool:
    ep = epithet.lower().strip()
    if ep in AUTONYM_FILLER_EPITHETS:
        return True
    p_parts = parent_species.lower().strip().split()
    p_ep = p_parts[1] if len(p_parts) >= 2 else ""
    if not p_ep:
        return False
    if ep == p_ep or normalize_concept_epithet(ep) == normalize_concept_epithet(p_ep):
        return True
    st_a, st_b = parent_epithet_stem(ep), parent_epithet_stem(p_ep)
    return bool(len(st_a) >= 4 and st_a == st_b)


def make_concept_id(parent_species: str, epithet_key: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "_", parent_species.lower().strip()).strip("_")
    ek = re.sub(r"[^a-z0-9]+", "_", epithet_key.lower().strip()).strip("_")
    return f"{slug}__{ek}"


def build_posix_ere_for_synonyms(
    epithet_variants: Iterable[str],
    basionym_binomials: Iterable[str],
) -> str:
    """Construct a pure POSIX ERE (zero Perl escapes) matching varietal/subspecific/basionym strings."""
    clauses: List[str] = []
    eps = sorted({re.sub(r"[^a-z-]", "", e.lower()) for e in epithet_variants if e and len(e.strip()) >= 3})
    if eps:
        ep_alt = "|".join(eps)
        clauses.append(f"(subsp|ssp|var|f|forma)[.]?[[:space:]]+({ep_alt})($|[^[:alpha:]-])")
    bins: List[str] = []
    for b in sorted({str(x).strip() for x in basionym_binomials if str(x).strip()}):
        parts = b.split()
        if len(parts) == 2:
            g = re.sub(r"[^A-Za-z-]", "", parts[0])
            sp = re.sub(r"[^a-z-]", "", parts[1].lower())
            if g and sp:
                g_init = g[0].upper()
                bins.append(f"({g}|{g_init}[.])[[:space:]]+{sp}($|[^[:alpha:]-])")
    clauses.extend(bins)
    if not clauses:
        return "^$"
    return "(^|[^[:alpha:]])(" + "|".join(clauses) + ")"


def score_determiner_snippet_tier(det_text: str, fallback_tier: str = "") -> Tuple[str, float]:
    """Classify an annotation determiner string into `(authority_tier, authority_weight)`."""
    s = _clean_str(det_text)
    if s:
        tokens = {t.lower().strip(".,;()[]") for t in re.split(r"[\s,;|/]+", s) if len(t) >= 3}
        if (tokens & CORE_PACKERA_GOLD_SURNAMES) or any(rx.search(s) for rx in CORE_PACKERA_GOLD_REGEXES):
            return "Tier_1_Gold", 0.85
        if any(rx.search(s) for rx in AUTHOR_HYPOTHESIS_REGEXES):
            return "Tier_1b_Author_Hypothesis", 0.85
        if (tokens & REGIONAL_AND_HISTORICAL_SILVER_SURNAMES) or any(rx.search(s) for rx in REGIONAL_AND_HISTORICAL_SILVER_REGEXES):
            return "Tier_2_Silver", 0.85
    fb = _clean_str(fallback_tier)
    if fb in {"Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"} and not s:
        return fb, 0.85
    return (fb or "Tier_3_Bronze"), 0.45


def _compile_concept_matchers(
    concepts_for_species: Sequence[Mapping[str, Any]],
) -> List[Tuple[Mapping[str, Any], Set[str], Set[Tuple[str, str]], str]]:
    """Pre-extract rank-disambiguated epithet variants and `(genus_lower, sp_lower)` basionym pairs per concept."""
    infra_norm_eps: Set[str] = set()
    for row in concepts_for_species:
        orig_rk = _clean_str(row.get("original_rank")).lower() or "var."
        ek = _clean_str(row.get("epithet_key")).lower()
        if ek and orig_rk in {"var.", "subsp."}:
            infra_norm_eps.add(normalize_concept_epithet(ek))

    compiled: List[Tuple[Mapping[str, Any], Set[str], Set[Tuple[str, str]], str]] = []
    for row in concepts_for_species:
        orig_rk = _clean_str(row.get("original_rank")).lower() or "var."
        ek = _clean_str(row.get("epithet_key")).lower()
        ek_base = ek.split("_")[0] if "_" in ek else ek
        ek_norm = normalize_concept_epithet(ek_base)
        allow_infra_ek = (orig_rk != "species_basionym") or (ek_norm not in infra_norm_eps)
        ep_set: Set[str] = set()
        if ek and allow_infra_ek:
            ep_set.add(ek)
            for k_raw, k_norm in EPITHET_CANONICAL_MAP.items():
                if k_norm == ek:
                    ep_set.add(k_raw)
        bas_set: Set[Tuple[str, str]] = set()
        syns_raw = _clean_str(row.get("synonyms_json"))
        syn_list: List[str] = []
        if syns_raw:
            try:
                syn_list = [str(x) for x in json.loads(syns_raw)]
            except Exception:
                syn_list = []
        bas_nm = _clean_str(row.get("basionym_name"))
        if bas_nm:
            syn_list.append(bas_nm)
        for syn in syn_list:
            m_inf = _INFRA_RE.search(syn)
            if m_inf:
                ep_set.add(m_inf.group(4).lower())
                continue
            m_bin = _BINOM_RE.search(syn)
            if m_bin:
                bas_set.add((m_bin.group(1).lower(), m_bin.group(2).lower()))
        compiled.append((row, ep_set, bas_set, orig_rk))
    return compiled


def _match_text_to_concept_or_autonym(
    raw_text: str,
    parent_species: str,
    compiled_concepts: Sequence[Tuple[Mapping[str, Any], Set[str], Set[Tuple[str, str]], str]],
) -> Optional[Tuple[str, str, str]]:
    """Return `(concept_id, canonical_concept, role)` if `raw_text` names a registered concept or explicit autonym."""
    txt = _clean_str(raw_text)
    if not txt:
        return None
    excl = EXCLUDED_CORE_SYNONYMS_BY_PARENT.get(parent_species, set())
    for m_inf in _INFRA_RE.finditer(txt):
        rk_tok = m_inf.group(3).lower().rstrip(".")
        iep = m_inf.group(4).lower().strip("-")
        full_prefix = f"{m_inf.group(1).lower()} {m_inf.group(2).lower()} {rk_tok}. {iep}"
        if full_prefix in excl:
            return None
        if is_autonym_for_parent(parent_species, iep) and rk_tok in {"var", "subsp", "ssp"}:
            p_ep = parent_species.split()[1] if len(parent_species.split()) >= 2 else "autonym"
            return (
                make_concept_id(parent_species, f"autonym_{p_ep}"),
                f"{parent_species} var. {p_ep}",
                "Autonym_Control",
            )
        iep_norm = normalize_concept_epithet(iep)
        # Prefer explicit infraspecific rank concepts over species basionyms when homonymous epithets exist
        ordered = sorted(compiled_concepts, key=lambda x: 0 if x[3] in {"var.", "subsp.", "f."} else 1)
        for c_row, ep_set, _, _ in ordered:
            if iep in ep_set or iep_norm in ep_set:
                return (
                    str(c_row["concept_id"]),
                    str(c_row["canonical_concept"]),
                    "Forma_Polymorphism"
                    if str(c_row.get("concept_eval_tier")) == "Sporadic_Forma_Polymorphism"
                    else "Candidate_Concept",
                )
        if rk_tok in {"f", "forma"} or iep in PURE_FORMA_EPITHETS:
            return None
    for m_bin in _BINOM_RE.finditer(txt):
        g_low, sp_low = m_bin.group(1).lower(), m_bin.group(2).lower()
        pair_str = f"{g_low} {sp_low}"
        if pair_str in excl or pair_str == parent_species.lower():
            continue
        for c_row, _, bas_set, _ in compiled_concepts:
            if (g_low, sp_low) in bas_set or any(sp_low == b_sp for _, b_sp in bas_set):
                return (
                    str(c_row["concept_id"]),
                    str(c_row["canonical_concept"]),
                    "Forma_Polymorphism"
                    if str(c_row.get("concept_eval_tier")) == "Sporadic_Forma_Polymorphism"
                    else "Candidate_Concept",
                )
    return None


def extract_voucher_historical_concept_links(
    vouchers_rows: Sequence[Mapping[str, Any]],
    concepts_by_species: Mapping[str, Sequence[Mapping[str, Any]]],
    sernec_history_by_cat: Optional[Mapping[str, Sequence[Mapping[str, str]]]] = None,
) -> Tuple[List[Dict[str, Any]], Dict[str, List[str]]]:
    """
    Parse pre-lumping varietal/heterotypic determinations and verified type links across `vouchers`.

    Returns `(voucher_concept_rows, type_catalogs_by_concept_id)`.
    """
    compiled_map = {
        sp: _compile_concept_matchers(c_list) for sp, c_list in concepts_by_species.items()
    }
    out_rows: List[Dict[str, Any]] = []
    type_cats_by_cid: Dict[str, List[str]] = {}

    for v in vouchers_rows:
        cat = _clean_str(v.get("catalogNumber"))
        parent = _clean_str(v.get("species_standardized"))
        if not (cat and parent) or int(v.get("is_open_or_hybrid_concept") or 0) == 1:
            continue
        compiled = compiled_map.get(parent, [])
        t_stat = _clean_str(v.get("type_status"))
        is_type = bool(t_stat and _TYPE_STATUS_RE.search(t_stat))
        v_tier = _clean_str(v.get("determiner_tier")) or "Tier_3_Bronze"
        v_det = _clean_str(v.get("identifiedBy"))
        v_yr = _parse_year_token(v.get("identification_year") or v.get("date_identified_raw"))

        events: List[Tuple[int, str, str, float, str, str, str, str]] = []
        # 1. Structured history entries from SERNEC or full-pipe semicolon-delimited verbatim_identification_history
        hist_struct = list((sernec_history_by_cat or {}).get(cat) or [])
        if not hist_struct and _clean_str(v.get("verbatim_identification_history")):
            hist_struct = parse_verbatim_history_events(_clean_str(v.get("verbatim_identification_history")))

        events.extend(
            extract_event_concept_matches(
                hist_struct,
                parent,
                compiled,
                _match_text_to_concept_or_autonym,
                score_determiner_snippet_tier,
            )
        )

        # 2. Primary voucher fields (`typified_basionym`, `verbatim_taxon_concept`, `species_raw`, `infraspecific_taxon`)
        primary_probes: List[Tuple[str, str]] = []
        for fld, src_lbl in (
            ("typified_basionym", "Nomenclatural_Type" if is_type else "Basionym_Field"),
            ("verbatim_taxon_concept", "Verbatim_Taxon_Concept"),
            ("species_raw", "Primary_Voucher_Label"),
            ("scientificName", "Primary_Voucher_Label"),
        ):
            val_f = _clean_str(v.get(fld))
            if val_f:
                primary_probes.append((val_f, src_lbl))
        inf_f = _clean_str(v.get("infraspecific_taxon"))
        if inf_f:
            primary_probes.append((f"{parent} {inf_f}", "Infraspecific_Column"))

        max_hist_yr = max((e[0] for e in events), default=1989)
        for raw_p, src_lbl in primary_probes:
            hit = _match_text_to_concept_or_autonym(raw_p, parent, compiled)
            if hit is not None:
                cid, canon, role = hit
                tier_p, wt_p = score_determiner_snippet_tier(v_det, fallback_tier=v_tier)
                yr_eff = v_yr or (max_hist_yr + 1)
                events.append((yr_eff, cid, canon, wt_p, tier_p, raw_p, src_lbl, role))

        if not events:
            # Check if this is an authentic homotypic parent type (no heterotypic/forma slip matched)
            if is_type:
                p_ep = parent.split()[1] if len(parent.split()) >= 2 else "autonym"
                coll_yr = _parse_year_token(v.get("year") or v.get("eventDate"))
                # Guard against 20th-century heterotypic types modernized to Linnaean/Michaux binomials
                early_parent = parent in {"Packera aurea", "Packera obovata", "Packera paupercula", "Packera glabella", "Packera dubia"}
                if not (early_parent and coll_yr is not None and coll_yr >= 1860):
                    out_rows.append({
                        "catalogNumber": cat,
                        "concept_id": make_concept_id(parent, f"autonym_{p_ep}"),
                        "parent_species": parent,
                        "canonical_concept": f"{parent} var. {p_ep}",
                        "assignment_role": "Homotypic_Parent_Type",
                        "assignment_source": "Nomenclatural_Type",
                        "authority_tier": "Tier_0_Type",
                        "authority_weight": 1.0,
                        "matched_raw_text": _clean_str(v.get("typified_basionym") or v.get("species_raw") or parent),
                        "annotation_year": coll_yr,
                        "is_nomenclatural_type": 1,
                        "is_superseded_by_specialist": 0,
                        "superseded_to_concept": None,
                    })
            continue

        # Collapse duplicate concept hits per voucher, keeping highest weight and latest year
        by_cid: Dict[str, Dict[str, Any]] = {}
        type_src_by_cid: Dict[str, Set[str]] = {}
        for yr_e, cid, canon, wt_e, tier_e, raw_e, src_e, role_e in events:
            type_src_by_cid.setdefault(cid, set()).add(src_e)
            eff_wt = 1.0 if is_type else (0.90 if role_e == "Autonym_Control" and wt_e >= 0.80 else wt_e)
            eff_src = "Nomenclatural_Type" if is_type else src_e
            eff_tier = "Tier_0_Type" if is_type else tier_e
            cur = by_cid.get(cid)
            if cur is None or (eff_wt, yr_e) > (float(cur["authority_weight"]), int(cur["annotation_year"] or 0)):
                by_cid[cid] = {
                    "catalogNumber": cat,
                    "concept_id": cid,
                    "parent_species": parent,
                    "canonical_concept": canon,
                    "assignment_role": role_e,
                    "assignment_source": eff_src,
                    "authority_tier": eff_tier,
                    "authority_weight": eff_wt,
                    "matched_raw_text": raw_e[:240],
                    "annotation_year": yr_e if yr_e >= 1753 else None,
                    "is_nomenclatural_type": 1 if is_type else 0,
                    "is_superseded_by_specialist": 0,
                    "superseded_to_concept": None,
                }

        # On nomenclatural types: drop modern autonym echoes, keep forma types isolated from parent
        # varieties, and prevent secondary annotation slips from overriding direct type-label concepts.
        if is_type and any(r["assignment_role"] in {"Candidate_Concept", "Forma_Polymorphism"} for r in by_cid.values()):
            by_cid = {k: r for k, r in by_cid.items() if r["assignment_role"] != "Autonym_Control"}
            primary_srcs = {"Nomenclatural_Type", "Primary_Voucher_Label", "Verbatim_Taxon_Concept"}
            forma_cids = {k for k, r in by_cid.items() if r["assignment_role"] == "Forma_Polymorphism" and (type_src_by_cid.get(k, set()) & primary_srcs)}
            if forma_cids:
                by_cid = {k: r for k, r in by_cid.items() if k in forma_cids}
            else:
                direct_cids = {k for k in by_cid if type_src_by_cid.get(k, set()) & primary_srcs}
                if direct_cids:
                    by_cid = {k: r for k, r in by_cid.items() if k in direct_cids}

        # Apply specialist superseding rule ONLY when >= 2 rival explicit concepts/autonyms exist
        if len(by_cid) >= 2 and not is_type:
            spec_hits = [
                r for r in by_cid.values()
                if r["authority_tier"] in {"Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"}
            ]
            if spec_hits:
                winner = max(spec_hits, key=lambda r: (int(r["annotation_year"] or 0), float(r["authority_weight"])))
                win_yr = int(winner["annotation_year"] or 0)
                for cid_k, rec_k in by_cid.items():
                    if cid_k != winner["concept_id"] and int(rec_k["annotation_year"] or 0) <= win_yr:
                        rec_k["is_superseded_by_specialist"] = 1
                        rec_k["superseded_to_concept"] = winner["canonical_concept"]

        for cid_k, rec_k in by_cid.items():
            out_rows.append(rec_k)
            if rec_k["is_nomenclatural_type"] == 1 and rec_k["assignment_role"] != "Autonym_Control":
                type_cats_by_cid.setdefault(cid_k, []).append(cat)

    return propagate_exsiccatae_historical_links(vouchers_rows, out_rows, type_cats_by_cid)


__all__ = (
    "EPITHET_CANONICAL_MAP",
    "PURE_FORMA_EPITHETS",
    "EXCLUDED_CORE_SYNONYMS_BY_PARENT",
    "normalize_concept_epithet",
    "is_autonym_for_parent",
    "make_concept_id",
    "build_posix_ere_for_synonyms",
    "score_determiner_snippet_tier",
    "extract_voucher_historical_concept_links",
)
