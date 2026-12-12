"""Additive Tier-A SQLite tables and stdlib CRUD helpers for historical infraspecific concepts."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import sqlite3
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

HISTORICAL_CONCEPTS_COLUMNS: Tuple[str, ...] = (
    "concept_id",
    "parent_species",
    "canonical_concept",
    "epithet_key",
    "original_rank",
    "concept_eval_tier",
    "current_taxonomic_status",
    "basionym_name",
    "publication_year",
    "recommended_packera_var_name",
    "nomenclatural_action_needed",
    "synonyms_json",
    "synonym_regex_posix",
    "type_catalog_numbers",
    "locus_classicus_state",
    "locus_classicus_counties",
    "locus_classicus_lat",
    "locus_classicus_lon",
    "locus_classicus_radius_km",
    "protologue_ecoregions",
    "protologue_substrate",
    "diagnostic_organs_note",
    "updated_at",
)

VOUCHER_HISTORICAL_CONCEPTS_COLUMNS: Tuple[str, ...] = (
    "catalogNumber",
    "concept_id",
    "parent_species",
    "canonical_concept",
    "assignment_role",
    "assignment_source",
    "authority_tier",
    "authority_weight",
    "matched_raw_text",
    "annotation_year",
    "is_nomenclatural_type",
    "is_superseded_by_specialist",
    "superseded_to_concept",
    "updated_at",
)

HISTORICAL_CONCEPTS_DDL: str = """
    -- 11. Historical Infraspecific & Heterotypic Concept Registry (Genus-Wide)
    CREATE TABLE IF NOT EXISTS historical_infraspecific_concepts (
        concept_id TEXT PRIMARY KEY,
        parent_species TEXT NOT NULL,
        canonical_concept TEXT NOT NULL,
        epithet_key TEXT NOT NULL,
        original_rank TEXT NOT NULL,
        concept_eval_tier TEXT NOT NULL DEFAULT 'Full_Resurrection_Test',
        current_taxonomic_status TEXT NOT NULL DEFAULT 'Historical_Synonym',
        basionym_name TEXT,
        publication_year INTEGER,
        recommended_packera_var_name TEXT,
        nomenclatural_action_needed TEXT,
        synonyms_json TEXT,
        synonym_regex_posix TEXT,
        type_catalog_numbers TEXT,
        locus_classicus_state TEXT,
        locus_classicus_counties TEXT,
        locus_classicus_lat REAL,
        locus_classicus_lon REAL,
        locus_classicus_radius_km REAL DEFAULT 35.0,
        protologue_ecoregions TEXT,
        protologue_substrate TEXT,
        diagnostic_organs_note TEXT,
        updated_at TEXT
    );
    CREATE INDEX IF NOT EXISTS idx_hic_parent_species
        ON historical_infraspecific_concepts(parent_species);
    CREATE INDEX IF NOT EXISTS idx_hic_eval_tier
        ON historical_infraspecific_concepts(concept_eval_tier);

    -- 12. Voucher-to-Historical-Concept Provenance & Authority Links
    CREATE TABLE IF NOT EXISTS voucher_historical_concepts (
        catalogNumber TEXT NOT NULL,
        concept_id TEXT NOT NULL,
        parent_species TEXT NOT NULL,
        canonical_concept TEXT NOT NULL,
        assignment_role TEXT NOT NULL,
        assignment_source TEXT NOT NULL,
        authority_tier TEXT,
        authority_weight REAL,
        matched_raw_text TEXT,
        annotation_year INTEGER,
        is_nomenclatural_type INTEGER DEFAULT 0,
        is_superseded_by_specialist INTEGER DEFAULT 0,
        superseded_to_concept TEXT,
        updated_at TEXT,
        PRIMARY KEY (catalogNumber, concept_id),
        FOREIGN KEY (catalogNumber) REFERENCES vouchers(catalogNumber) ON DELETE CASCADE
    );
    CREATE INDEX IF NOT EXISTS idx_vhc_parent_species
        ON voucher_historical_concepts(parent_species);
    CREATE INDEX IF NOT EXISTS idx_vhc_catalog
        ON voucher_historical_concepts(catalogNumber);
    CREATE INDEX IF NOT EXISTS idx_vhc_concept_role
        ON voucher_historical_concepts(concept_id, assignment_role);
"""


def _now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _clean_opt_str(val: Any) -> Optional[str]:
    if val is None:
        return None
    s = str(val).strip()
    return None if (not s or s.lower() in {"none", "null", "nan", "na"}) else s


def _clean_opt_int(val: Any) -> Optional[int]:
    s = _clean_opt_str(val)
    if s is None:
        return None
    try:
        return int(round(float(s)))
    except (TypeError, ValueError):
        return None


def _clean_opt_float(val: Any) -> Optional[float]:
    s = _clean_opt_str(val)
    if s is None:
        return None
    try:
        fv = float(s)
        return fv if fv == fv else None
    except (TypeError, ValueError):
        return None


def ensure_historical_concept_tables(conn: sqlite3.Connection) -> None:
    """Idempotently ensure Tier-A historical concept tables, columns, and indexes exist."""
    conn.executescript(HISTORICAL_CONCEPTS_DDL)
    hic_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(historical_infraspecific_concepts);").fetchall()}
    if hic_cols and "current_taxonomic_status" not in hic_cols:
        conn.execute(
            "ALTER TABLE historical_infraspecific_concepts "
            "ADD COLUMN current_taxonomic_status TEXT NOT NULL DEFAULT 'Historical_Synonym';"
        )


def upsert_historical_infraspecific_concepts(
    conn: sqlite3.Connection,
    rows: Iterable[Mapping[str, Any]],
) -> int:
    """Insert or update genus-wide historical infraspecific/heterotypic concept rows."""
    ensure_historical_concept_tables(conn)
    ts = _now_iso()
    payload: List[Tuple[Any, ...]] = []
    for r in rows:
        cid = _clean_opt_str(r.get("concept_id"))
        parent = _clean_opt_str(r.get("parent_species"))
        canon = _clean_opt_str(r.get("canonical_concept"))
        ep_key = _clean_opt_str(r.get("epithet_key"))
        if not (cid and parent and canon and ep_key):
            continue
        syns_raw = r.get("synonyms_json")
        if isinstance(syns_raw, (list, tuple, set)):
            syns_str = json.dumps(sorted({str(x).strip() for x in syns_raw if str(x).strip()}))
        else:
            syns_str = _clean_opt_str(syns_raw) or "[]"
        payload.append(
            (
                cid,
                parent,
                canon,
                ep_key,
                _clean_opt_str(r.get("original_rank")) or "var.",
                _clean_opt_str(r.get("concept_eval_tier")) or "Full_Resurrection_Test",
                _clean_opt_str(r.get("current_taxonomic_status")) or "Historical_Synonym",
                _clean_opt_str(r.get("basionym_name")),
                _clean_opt_int(r.get("publication_year")),
                _clean_opt_str(r.get("recommended_packera_var_name")),
                _clean_opt_str(r.get("nomenclatural_action_needed")),
                syns_str,
                _clean_opt_str(r.get("synonym_regex_posix")),
                _clean_opt_str(r.get("type_catalog_numbers")),
                _clean_opt_str(r.get("locus_classicus_state")),
                _clean_opt_str(r.get("locus_classicus_counties")),
                _clean_opt_float(r.get("locus_classicus_lat")),
                _clean_opt_float(r.get("locus_classicus_lon")),
                _clean_opt_float(r.get("locus_classicus_radius_km")) or 35.0,
                _clean_opt_str(r.get("protologue_ecoregions")),
                _clean_opt_str(r.get("protologue_substrate")),
                _clean_opt_str(r.get("diagnostic_organs_note")),
                _clean_opt_str(r.get("updated_at")) or ts,
            )
        )
    if not payload:
        return 0
    cols_sql = ", ".join(HISTORICAL_CONCEPTS_COLUMNS)
    placeholders = ", ".join(["?"] * len(HISTORICAL_CONCEPTS_COLUMNS))
    updates_sql = ", ".join(
        f"{c} = excluded.{c}" for c in HISTORICAL_CONCEPTS_COLUMNS if c != "concept_id"
    )
    sql = (
        f"INSERT INTO historical_infraspecific_concepts ({cols_sql}) "
        f"VALUES ({placeholders}) "
        f"ON CONFLICT(concept_id) DO UPDATE SET {updates_sql};"
    )
    with conn:
        conn.executemany(sql, payload)
    return len(payload)


def replace_voucher_historical_concepts(
    conn: sqlite3.Connection,
    rows: Iterable[Mapping[str, Any]],
    *,
    parent_species_filter: Optional[Sequence[str]] = None,
) -> int:
    """Atomically refresh `voucher_historical_concepts` (globally or scoped to `parent_species_filter`)."""
    ensure_historical_concept_tables(conn)
    ts = _now_iso()
    valid_cats = {
        str(r[0]) for r in conn.execute("SELECT catalogNumber FROM vouchers;").fetchall()
    }
    payload: List[Tuple[Any, ...]] = []
    for r in rows:
        cat = _clean_opt_str(r.get("catalogNumber"))
        cid = _clean_opt_str(r.get("concept_id"))
        parent = _clean_opt_str(r.get("parent_species"))
        canon = _clean_opt_str(r.get("canonical_concept"))
        if not (cat and cid and parent and canon) or cat not in valid_cats:
            continue
        payload.append(
            (
                cat,
                cid,
                parent,
                canon,
                _clean_opt_str(r.get("assignment_role")) or "Candidate_Concept",
                _clean_opt_str(r.get("assignment_source")) or "Historical_Annotation_Slip",
                _clean_opt_str(r.get("authority_tier")),
                _clean_opt_float(r.get("authority_weight")) or 0.45,
                _clean_opt_str(r.get("matched_raw_text")),
                _clean_opt_int(r.get("annotation_year")),
                1 if bool(r.get("is_nomenclatural_type")) else 0,
                1 if bool(r.get("is_superseded_by_specialist")) else 0,
                _clean_opt_str(r.get("superseded_to_concept")),
                _clean_opt_str(r.get("updated_at")) or ts,
            )
        )
    cols_sql = ", ".join(VOUCHER_HISTORICAL_CONCEPTS_COLUMNS)
    placeholders = ", ".join(["?"] * len(VOUCHER_HISTORICAL_CONCEPTS_COLUMNS))
    updates_sql = ", ".join(
        f"{c} = excluded.{c}"
        for c in VOUCHER_HISTORICAL_CONCEPTS_COLUMNS
        if c not in {"catalogNumber", "concept_id"}
    )
    sql = (
        f"INSERT INTO voucher_historical_concepts ({cols_sql}) "
        f"VALUES ({placeholders}) "
        f"ON CONFLICT(catalogNumber, concept_id) DO UPDATE SET {updates_sql};"
    )
    with conn:
        if parent_species_filter:
            sp_list = [str(s).strip() for s in parent_species_filter if str(s).strip()]
            if sp_list:
                q_marks = ", ".join(["?"] * len(sp_list))
                conn.execute(
                    f"DELETE FROM voucher_historical_concepts WHERE parent_species IN ({q_marks});",
                    sp_list,
                )
        else:
            conn.execute("DELETE FROM voucher_historical_concepts;")
        if payload:
            conn.executemany(sql, payload)
    return len(payload)


def load_historical_concepts_for_species(
    conn: sqlite3.Connection,
    parent_species: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Return historical concept registry rows (optionally filtered to `parent_species`)."""
    ensure_historical_concept_tables(conn)
    cur = conn.cursor()
    if parent_species:
        cur.execute(
            "SELECT * FROM historical_infraspecific_concepts WHERE parent_species = ? ORDER BY publication_year ASC, concept_id ASC;",
            (str(parent_species).strip(),),
        )
    else:
        cur.execute(
            "SELECT * FROM historical_infraspecific_concepts ORDER BY parent_species ASC, publication_year ASC, concept_id ASC;"
        )
    col_names = [d[0] for d in cur.description or ()]
    return [dict(zip(col_names, row)) for row in cur.fetchall()]


__all__ = (
    "HISTORICAL_CONCEPTS_COLUMNS",
    "VOUCHER_HISTORICAL_CONCEPTS_COLUMNS",
    "HISTORICAL_CONCEPTS_DDL",
    "ensure_historical_concept_tables",
    "upsert_historical_infraspecific_concepts",
    "replace_voucher_historical_concepts",
    "load_historical_concepts_for_species",
)
