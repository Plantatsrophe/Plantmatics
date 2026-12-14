#!/usr/bin/env python3
"""Build flat genus-wide `data/taxonomy/historical_infraspecific_concepts.csv` and sync Tier-A SQLite tables."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import sqlite3
import statistics
import sys
from typing import Any, Dict, List, Optional, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.db.store.db import (
    HISTORICAL_CONCEPTS_COLUMNS,
    ensure_historical_concept_tables,
    get_db_connection,
    replace_voucher_historical_concepts,
    resolve_db_path,
    upsert_historical_infraspecific_concepts,
)
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows
from plantmatics.harvest.authority.step01_historical_infraspecific_utils import (
    EXCLUDED_CORE_SYNONYMS_BY_PARENT,
    PURE_FORMA_EPITHETS,
    build_posix_ere_for_synonyms,
    extract_voucher_historical_concept_links,
    is_autonym_for_parent,
    make_concept_id,
    normalize_concept_epithet,
)
from plantmatics.harvest.authority.step01_historical_protologue_specs import (
    CURATED_HISTORICAL_CONCEPT_SPECS,
    CURRENTLY_RECOGNIZED_INFRASPECIFIC_STATUS,
)
from plantmatics.harvest.intake.step01_sernec_dwca_intake import (
    _build_identification_history_maps,
    _read_dwca_member,
    discover_sernec_dwca_bundles,
)

HISTORICAL_CONCEPTS_CSV_NAME = "historical_infraspecific_concepts.csv"
_INFRA_SYN_RE = re.compile(
    r"^([A-Za-z-]+)\s+([a-z][a-z-]+)\s+(subsp|ssp|var|f|forma)\.?\s+([a-z][a-z-]+)\b(.*)$",
    re.IGNORECASE,
)
_BINOM_SYN_RE = re.compile(
    r"^([A-Za-z-]+)\s+([a-z][a-z-]+)\b(.*)$",
    re.IGNORECASE,
)
_PACKERA_COMB_RE = re.compile(r"^Packera\s+[a-z-]+\s+var\.\s+[a-z-]+\b", re.IGNORECASE)
_YEAR_RE = re.compile(r"\b(1[789]\d{2}|20\d{2})\b")


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _validate_flat_taxonomy_dir(tax_dir: Path) -> None:
    if tax_dir.exists() and not tax_dir.is_dir():
        raise ValueError(f"Taxonomy path is not a directory: {tax_dir}")
    subdirs = [p.name for p in tax_dir.iterdir() if p.is_dir()] if tax_dir.exists() else []
    if subdirs:
        raise ValueError(f"Flat staging invariant violated under {tax_dir}; found subdirs: {subdirs}")
    tax_dir.mkdir(parents=True, exist_ok=True)


def _rank_priority(rk: str) -> int:
    return {"var.": 3, "subsp.": 2, "species_basionym": 1, "f.": 0}.get(rk, 0)


def _build_species_homonym_bucket_map() -> Dict[Tuple[str, str], str]:
    """Map `(parent_species, normalized_epithet)` -> curated species-basionym key when homonymous with a `var.` spec."""
    out: Dict[Tuple[str, str], str] = {}
    for (par, ek), spec in CURATED_HISTORICAL_CONCEPT_SPECS.items():
        if str(spec.get("original_rank") or "") != "species_basionym":
            continue
        m_b = _BINOM_SYN_RE.match(str(spec.get("basionym_name") or "").strip())
        if not m_b:
            continue
        base_ep = normalize_concept_epithet(m_b.group(2).lower())
        if ek != base_ep and (par, base_ep) in CURATED_HISTORICAL_CONCEPT_SPECS and str(CURATED_HISTORICAL_CONCEPT_SPECS[(par, base_ep)].get("original_rank") or "") in {"var.", "subsp."}:
            out[(par, base_ep)] = ek
    return out


_SPECIES_HOMONYM_BUCKET_MAP: Dict[Tuple[str, str], str] = _build_species_homonym_bucket_map()


def _parse_synonym_into_bucket(
    raw_syn: str,
    parent_species: str,
    buckets: Dict[Tuple[str, str], Dict[str, Any]],
    *,
    explicit_key: Optional[Tuple[str, str]] = None,
) -> None:
    txt = re.sub(r"\s+", " ", str(raw_syn or "").strip())
    if not txt:
        return
    excl = EXCLUDED_CORE_SYNONYMS_BY_PARENT.get(parent_species, set())
    m_inf = _INFRA_SYN_RE.match(txt)
    if m_inf:
        g, sp_ep, rk_raw, inf_ep, rest = (
            m_inf.group(1).capitalize(),
            m_inf.group(2).lower(),
            m_inf.group(3).lower().rstrip("."),
            m_inf.group(4).lower(),
            m_inf.group(5).strip(),
        )
        full_prefix = f"{g.lower()} {sp_ep} {rk_raw}. {inf_ep}"
        ep_key = normalize_concept_epithet(inf_ep)
        if full_prefix in excl or is_autonym_for_parent(parent_species, inf_ep) or (parent_species == "Packera aurea" and ep_key == "semicordata"):
            return
        rk_norm = "subsp." if rk_raw in {"subsp", "ssp"} else ("f." if rk_raw in {"f", "forma"} else "var.")
        target_key = explicit_key if explicit_key is not None else (parent_species, ep_key)
        b = buckets.setdefault(
            target_key,
            {"synonyms": set(), "epithet_variants": set(), "basionym_binomials": set(), "ranks": set(), "years": set(), "packera_var_comb": None},
        )
        disp = f"{g} {sp_ep} {rk_norm} {inf_ep}" + (f" {rest}" if rest else "")
        b["synonyms"].add(disp)
        b["epithet_variants"].update({inf_ep, ep_key})
        b["ranks"].add(rk_norm)
        for ym in _YEAR_RE.findall(txt):
            b["years"].add(int(ym))
        if _PACKERA_COMB_RE.match(disp):
            b["packera_var_comb"] = disp
        return

    m_bin = _BINOM_SYN_RE.match(txt)
    if m_bin:
        g, sp_ep, rest = m_bin.group(1).capitalize(), m_bin.group(2).lower(), m_bin.group(3).strip()
        if g not in {"Packera", "Senecio", "Cineraria", "Tephroseris", "Cacalia", "Jacobaea"}:
            return
        pair_low = f"{g.lower()} {sp_ep}"
        if pair_low in excl or pair_low == parent_species.lower() or is_autonym_for_parent(parent_species, sp_ep):
            return
        ep_key = normalize_concept_epithet(sp_ep)
        routed_ek = _SPECIES_HOMONYM_BUCKET_MAP.get((parent_species, ep_key), ep_key)
        target_key = explicit_key if explicit_key is not None else (parent_species, routed_ek)
        is_isolated_homonym = target_key[1] != ep_key
        b = buckets.setdefault(
            target_key,
            {"synonyms": set(), "epithet_variants": set(), "basionym_binomials": set(), "ranks": set(), "years": set(), "packera_var_comb": None},
        )
        disp = f"{g} {sp_ep}" + (f" {rest}" if rest else "")
        b["synonyms"].add(disp)
        if not is_isolated_homonym:
            b["epithet_variants"].update({sp_ep, ep_key})
        b["basionym_binomials"].add(f"{g} {sp_ep}")
        b["ranks"].add("species_basionym")
        for ym in _YEAR_RE.findall(txt):
            b["years"].add(int(ym))


def _load_sernec_structured_histories(
    conn: sqlite3.Connection,
    workspace_root: Path,
) -> Dict[str, List[Dict[str, str]]]:
    """Map canonical `vouchers.catalogNumber` -> structured Symbiota `identifications.csv` rows when available."""
    bundles = discover_sernec_dwca_bundles(workspace_root)
    if not bundles:
        return {}
    valid_cats = {str(r[0]) for r in conn.execute("SELECT catalogNumber FROM vouchers;").fetchall()}

    def _read_bundle(b_path: Path) -> List[Tuple[str, List[Dict[str, str]]]]:
        occ_df = _read_dwca_member(
            b_path, ("occurrences.csv", "occurrence.txt"), usecols=("id", "institutionCode", "catalogNumber")
        )
        ident_df = _read_dwca_member(
            b_path,
            ("identifications.csv", "identification.txt"),
            usecols=("coreid", "id", "identifiedBy", "scientificName", "dateIdentified", "identificationRemarks"),
        )
        if occ_df.empty or ident_df.empty:
            return []
        _, struct_by_cid = _build_identification_history_maps(ident_df)
        pairs: List[Tuple[str, List[Dict[str, str]]]] = []
        for _, r in occ_df.iterrows():
            cid = str(r.get("id") or "").strip()
            raw_cat = str(r.get("catalogNumber") or "").strip()
            inst = str(r.get("institutionCode") or "").strip()
            if not (cid and raw_cat) or cid not in struct_by_cid:
                continue
            for cand_cat in (raw_cat, f"{inst}_{raw_cat}" if inst else ""):
                if cand_cat and cand_cat in valid_cats:
                    pairs.append((cand_cat, struct_by_cid[cid]))
        return pairs

    n_w = min(resolve_max_workers(cap=8), len(bundles)) if len(bundles) > 1 else 1
    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            chunks = list(pool.map(_read_bundle, bundles))
    else:
        chunks = [_read_bundle(bp) for bp in bundles]
    out: Dict[str, List[Dict[str, str]]] = {}
    for ch in chunks:
        for cand_cat, hist_rows in ch:
            out[cand_cat] = hist_rows
    return out


def _haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = math.pi / 180.0
    a = math.sin((lat1 - lat2) * r / 2.0) ** 2 + math.cos(lat1 * r) * math.cos(lat2 * r) * math.sin((lon1 - lon2) * r / 2.0) ** 2
    return 6371.0 * 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))


def _reconcile_locus_classicus_from_types(
    concepts: List[Dict[str, Any]], v_rows: List[Dict[str, Any]], type_cats_by_cid: Dict[str, List[str]],
) -> None:
    """Hydrate missing or stale `locus_classicus` coords and counties from verified physical type vouchers."""
    v_by_cat = {str(r.get("catalogNumber") or "").strip(): r for r in v_rows if r.get("catalogNumber")}
    pri_re = re.compile(r"\b(holo|iso|lecto|isolecto|neo|isoneo)type\b", re.IGNORECASE)
    for c_row in concepts:
        t_v = [v_by_cat[k] for k in type_cats_by_cid.get(c_row["concept_id"], []) if k in v_by_cat]
        if not t_v:
            continue
        pri_v = [r for r in t_v if pri_re.search(str(r.get("type_status") or ""))] or t_v
        geo_pts: List[Tuple[float, float, Dict[str, Any]]] = []
        for r in pri_v:
            if int(r.get("is_centroid_or_inst_coord") or 0) == 1:
                continue
            try:
                la, lo = float(r.get("decimalLatitude")), float(r.get("decimalLongitude"))
                if math.isfinite(la) and math.isfinite(lo) and (-90.0 <= la <= 90.0) and (-180.0 <= lo <= 180.0):
                    geo_pts.append((la, lo, r))
            except (TypeError, ValueError):
                continue
        if len(geo_pts) >= 2 and max(_haversine_km(a[0], a[1], b[0], b[1]) for i, a in enumerate(geo_pts) for b in geo_pts[i + 1 :]) > 50.0:
            geo_pts = [g for g in geo_pts if re.search(r"\b(holo|lecto)type\b", str(g[2].get("type_status") or ""), re.I)][:1]
        if geo_pts:
            med_lat, med_lon = round(statistics.median(g[0] for g in geo_pts), 4), round(statistics.median(g[1] for g in geo_pts), 4)
            cur_lat, cur_lon = c_row.get("locus_classicus_lat"), c_row.get("locus_classicus_lon")
            stale = (cur_lat is None or cur_lon is None) or _haversine_km(float(cur_lat), float(cur_lon), med_lat, med_lon) > 25.0
            if stale:
                c_row["locus_classicus_lat"], c_row["locus_classicus_lon"] = med_lat, med_lon
                t_states = [str(r.get("stateProvince") or "").strip() for r in pri_v if str(r.get("stateProvince") or "").strip()]
                if t_states and not c_row.get("locus_classicus_state"):
                    c_row["locus_classicus_state"] = t_states[0]
        t_ctys = [re.sub(r"\s+(county|parish|co\.?|municipio)$", "", re.sub(r"\s*\([^)]*\)\s*$", "", str(r.get("county") or "").strip()), flags=re.I).strip() for r in pri_v]
        ex_ctys = [x.strip() for x in str(c_row.get("locus_classicus_counties") or "").split(";") if x.strip()]
        ex_low = {x.lower() for x in ex_ctys}
        for ct in (c for c in t_ctys if c and c.lower() not in ex_low):
            ex_ctys.append(ct); ex_low.add(ct.lower())
        if ex_ctys:
            c_row["locus_classicus_counties"] = ";".join(ex_ctys)


def build_genus_historical_registry_from_db(
    conn: sqlite3.Connection,
    *,
    workspace_root: Path = PROJECT_ROOT,
    target_genus: Optional[str] = None,
    backbone_csv: Optional[Path] = None,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Assemble genus-wide `historical_infraspecific_concepts` and `voucher_historical_concepts` rows."""
    ensure_historical_concept_tables(conn)
    buckets: Dict[Tuple[str, str], Dict[str, Any]] = {}
    eff_genus = str(target_genus or "").strip()
    is_packera = (not eff_genus) or eff_genus.lower() == "packera"

    # 1. Seed from `taxon_backbone_profiles` SQLite table AND/OR CoL/WCVP/POWO backbone CSV
    if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='taxon_backbone_profiles';").fetchone():
        for parent, het_json in conn.execute(
            "SELECT species_standardized, heterotypic_synonyms_json FROM taxon_backbone_profiles;"
        ).fetchall():
            if not parent or not het_json:
                continue
            p_str = str(parent).strip()
            if eff_genus and not p_str.lower().startswith(eff_genus.lower() + " "):
                continue
            try:
                syns = json.loads(het_json)
            except Exception:
                syns = []
            for s in syns:
                _parse_synonym_into_bucket(str(s), p_str, buckets)

    if backbone_csv is not None and Path(backbone_csv).is_file():
        with Path(backbone_csv).open("r", encoding="utf-8-sig", newline="") as fh:
            for brow in csv.DictReader(fh):
                p_str = str(brow.get("species_standardized") or brow.get("accepted_name") or "").strip()
                if not p_str or (eff_genus and not p_str.lower().startswith(eff_genus.lower() + " ")):
                    continue
                raw_syns = brow.get("heterotypic_synonyms_json") or brow.get("synonyms_json") or brow.get("synonyms") or ""
                syns_l: List[str] = []
                if raw_syns.strip().startswith("["):
                    try:
                        syns_l = [str(x) for x in json.loads(raw_syns)]
                    except Exception:
                        syns_l = []
                elif raw_syns.strip():
                    syns_l = [x.strip() for x in re.split(r"[;|]", raw_syns) if x.strip()]
                for s in syns_l:
                    _parse_synonym_into_bucket(s, p_str, buckets)

    # 2. Seed from `taxon_synonyms` infraspecific entries
    if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='taxon_synonyms';").fetchone():
        for raw_low, parent in conn.execute(
            "SELECT raw_name_lower, canonical_packera FROM taxon_synonyms;"
        ).fetchall():
            if not (raw_low and parent):
                continue
            p_str = str(parent).strip()
            if eff_genus and not p_str.lower().startswith(eff_genus.lower() + " "):
                continue
            s_low = str(raw_low).strip()
            if any(tok in s_low for tok in (" var. ", " subsp. ", " ssp. ", " f. ", " forma ")):
                _parse_synonym_into_bucket(s_low, p_str, buckets)

    # 3. Merge curated Packera North American specs ONLY when running Packera
    if is_packera:
        iso_hom_vals = set(_SPECIES_HOMONYM_BUCKET_MAP.values())
        for key_pair, spec in CURATED_HISTORICAL_CONCEPT_SPECS.items():
            is_iso_hom = key_pair[1] in iso_hom_vals
            b = buckets.setdefault(
                key_pair,
                {
                    "synonyms": set(), "epithet_variants": set() if is_iso_hom else {key_pair[1]}, "basionym_binomials": set(),
                    "ranks": {str(spec.get("original_rank") or "var.")}, "years": set(), "packera_var_comb": None,
                },
            )
            if spec.get("basionym_name"):
                _parse_synonym_into_bucket(str(spec["basionym_name"]), key_pair[0], buckets, explicit_key=key_pair)
            if spec.get("recommended_packera_var_name") and spec.get("nomenclatural_action_needed") == "Existing_Packera_Comb_Available":
                b["packera_var_comb"] = str(spec["recommended_packera_var_name"])
                b["synonyms"].add(str(spec["recommended_packera_var_name"]))

    # 4. Construct preliminary concept rows
    ts = _now_iso()
    concepts: List[Dict[str, Any]] = []
    concepts_by_sp: Dict[str, List[Dict[str, Any]]] = {}
    for (parent, ep_key), b in sorted(buckets.items()):
        spec = CURATED_HISTORICAL_CONCEPT_SPECS.get((parent, ep_key), {})
        ranks = set(b["ranks"])
        best_rank = str(spec.get("original_rank") or max(ranks, key=_rank_priority, default="var."))
        has_non_forma_rank = any(r in {"var.", "subsp.", "species_basionym"} for r in ranks) or best_rank != "f."
        is_pure_forma = (not has_non_forma_rank) or (ep_key in PURE_FORMA_EPITHETS and best_rank == "f.")
        eval_tier = "Sporadic_Forma_Polymorphism" if is_pure_forma else "Full_Resurrection_Test"

        canon_label = str(
            spec.get("canonical_concept")
            or (f"{parent} f. {ep_key}" if is_pure_forma else f"{parent} var. {ep_key}")
        )
        existing_pk_comb = b.get("packera_var_comb")
        rec_name = str(
            spec.get("recommended_packera_var_name")
            or existing_pk_comb
            or canon_label
        )
        g_tok = eff_genus.capitalize() if eff_genus else "Packera"
        if is_pure_forma:
            nom_action = "Sporadic_Forma_No_Varietal_Transfer"
        elif spec.get("nomenclatural_action_needed"):
            nom_action = str(spec["nomenclatural_action_needed"])
        elif existing_pk_comb:
            nom_action = f"Existing_{g_tok}_Comb_Available"
        elif best_rank == "species_basionym" and "var." not in ranks and "subsp." not in ranks:
            nom_action = f"Requires_{g_tok}_Comb_et_Stat_Nov"
        else:
            nom_action = f"Requires_{g_tok}_Comb_Nov"

        pub_yr = spec.get("publication_year") or (min(b["years"]) if b["years"] else None)
        syn_list = sorted(b["synonyms"])
        bas_nm = str(spec.get("basionym_name") or (syn_list[0] if syn_list else canon_label))
        ere = build_posix_ere_for_synonyms(b["epithet_variants"], b["basionym_binomials"])

        cur_status = str(
            spec.get("current_taxonomic_status")
            or CURRENTLY_RECOGNIZED_INFRASPECIFIC_STATUS.get((parent, ep_key), "Historical_Synonym")
        )
        row = {
            "concept_id": make_concept_id(parent, ep_key),
            "parent_species": parent,
            "canonical_concept": canon_label,
            "epithet_key": ep_key,
            "original_rank": best_rank,
            "concept_eval_tier": eval_tier,
            "current_taxonomic_status": cur_status,
            "basionym_name": bas_nm,
            "publication_year": pub_yr,
            "recommended_packera_var_name": rec_name,
            "nomenclatural_action_needed": nom_action,
            "synonyms_json": json.dumps(syn_list),
            "synonym_regex_posix": ere,
            "type_catalog_numbers": str(spec.get("type_catalog_numbers") or ""),
            "locus_classicus_state": spec.get("locus_classicus_state"),
            "locus_classicus_counties": spec.get("locus_classicus_counties"),
            "locus_classicus_lat": spec.get("locus_classicus_lat"),
            "locus_classicus_lon": spec.get("locus_classicus_lon"),
            "locus_classicus_radius_km": spec.get("locus_classicus_radius_km") or 35.0,
            "protologue_ecoregions": spec.get("protologue_ecoregions"),
            "protologue_substrate": spec.get("protologue_substrate"),
            "diagnostic_organs_note": spec.get("diagnostic_organs_note"),
            "updated_at": ts,
        }
        concepts.append(row)
        concepts_by_sp.setdefault(parent, []).append(row)

    # 5. Extract voucher-level historical determinations & populate verified type catalog numbers
    cur = conn.cursor()
    avail_vcols = {str(r[1]) for r in cur.execute("PRAGMA table_info(vouchers);").fetchall()}
    sel_cols = [c for c in (
        "catalogNumber", "species_standardized", "species_raw", "scientificName",
        "infraspecific_taxon", "type_status", "typified_basionym", "verbatim_taxon_concept",
        "verbatim_identification_history", "identifiedBy", "determiner_tier",
        "identification_year", "date_identified_raw", "year", "eventDate", "is_open_or_hybrid_concept",
        "stateProvince", "county", "decimalLatitude", "decimalLongitude", "is_centroid_or_inst_coord",
        "exsiccatae_key", "is_primary_duplicate", "exsiccatae_taxonomic_conflict",
    ) if c in avail_vcols]
    cur.execute(f"SELECT {', '.join(sel_cols)} FROM vouchers;")
    v_cols = [d[0] for d in cur.description or ()]
    v_rows = [dict(zip(v_cols, r)) for r in cur.fetchall()]
    sernec_hist = _load_sernec_structured_histories(conn, workspace_root)
    vhc_rows, type_cats_by_cid = extract_voucher_historical_concept_links(
        v_rows, concepts_by_sp, sernec_history_by_cat=sernec_hist
    )
    for c_row in concepts:
        t_cats = type_cats_by_cid.get(c_row["concept_id"], [])
        if t_cats:
            c_row["type_catalog_numbers"] = ";".join(t_cats)
    _reconcile_locus_classicus_from_types(concepts, v_rows, type_cats_by_cid)

    return concepts, vhc_rows


def sync_historical_registry_and_csv(
    *,
    db_path: Optional[Path] = None,
    taxonomy_dir: Optional[Path] = None,
    sync_db: bool = True,
    target_genus: Optional[str] = None,
    backbone_csv: Optional[Path] = None,
) -> Dict[str, int]:
    """Build historical concept registry, write flat CSV in `data/taxonomy/`, and sync SQLite."""
    eff_db = resolve_db_path(db_path)
    eff_tax_dir = Path(taxonomy_dir or (PROJECT_ROOT / "data" / "taxonomy"))
    _validate_flat_taxonomy_dir(eff_tax_dir)
    eff_bb = backbone_csv if backbone_csv is not None else (eff_tax_dir / "public_taxon_backbone_profiles.csv")
    conn = get_db_connection(eff_db, init_schema=True)
    try:
        concepts, vhc_rows = build_genus_historical_registry_from_db(
            conn, workspace_root=PROJECT_ROOT, target_genus=target_genus, backbone_csv=eff_bb if eff_bb.is_file() else None
        )
        csv_path = eff_tax_dir / HISTORICAL_CONCEPTS_CSV_NAME
        atomic_write_csv_rows(csv_path, HISTORICAL_CONCEPTS_COLUMNS, concepts)
        n_c, n_v = len(concepts), len(vhc_rows)
        if sync_db:
            n_c = upsert_historical_infraspecific_concepts(conn, concepts)
            n_v = replace_voucher_historical_concepts(conn, vhc_rows)
        return {"n_concepts": n_c, "n_voucher_links": n_v}
    finally:
        conn.close()


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build genus-wide historical infraspecific concept registry.")
    parser.add_argument("--db", type=Path, default=None, help="Optional SQLite database path override.")
    parser.add_argument("--taxonomy-dir", type=Path, default=None, help="Flat taxonomy directory (default: data/taxonomy).")
    parser.add_argument("--target-genus", type=str, default=None, help="Optional vascular genus filter (builds dynamically from CoL/WCVP backbone for non-Packera genera).")
    parser.add_argument("--backbone-csv", type=Path, default=None, help="Optional CoL/WCVP/POWO backbone CSV path.")
    parser.add_argument("--sync-db", action=argparse.BooleanOptionalAction, default=True, help="Persist registry and voucher links into SQLite Tier A.")
    args = parser.parse_args(argv)
    stats = sync_historical_registry_and_csv(
        db_path=args.db, taxonomy_dir=args.taxonomy_dir, sync_db=bool(args.sync_db),
        target_genus=args.target_genus, backbone_csv=args.backbone_csv,
    )
    print(f"[OK] Built {stats['n_concepts']} historical concepts and {stats['n_voucher_links']} voucher concept links.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
