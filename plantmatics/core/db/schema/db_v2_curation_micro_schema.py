"""Plantmatics Phase 1 Tier A SQLite schema extensions (`Schema 20270101`).

Defines clade-agnostic `canonical_taxon` columns and compatibility views (`v_taxon_synonyms`
and `v_subnational_taxon_ranges`), linked dissecting-scope `micro_organ_images`, and the
append-only ORCID-stamped `curatorial_actions_ledger` table alongside transactional CRUD helpers.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

MICRO_ORGAN_IMAGES_COLUMNS: Tuple[str, ...] = (
    "catalogNumber",
    "plant_individual_id",
    "micro_image_id",
    "organ_class",
    "bauplan_id",
    "image_path",
    "image_sha256",
    "magnification_x",
    "pixels_per_mm",
    "is_calibrated_mm",
    "scale_source",
    "sidecar_model_id",
    "qc_status",
    "extracted_traits_json",
    "notes",
    "created_at_utc",
)

CURATORIAL_ACTIONS_LEDGER_COLUMNS: Tuple[str, ...] = (
    "action_id",
    "catalogNumber",
    "plant_individual_id",
    "action_type",
    "target_entity_id",
    "previous_value_json",
    "new_value_json",
    "curator_name",
    "curator_orcid",
    "rationale",
    "run_id",
    "client_mode",
    "created_at_utc",
)

V2_CURATION_AND_MICRO_DDL: str = """
    CREATE TABLE IF NOT EXISTS micro_organ_images (
        catalogNumber TEXT NOT NULL,
        plant_individual_id INTEGER NOT NULL DEFAULT 0,
        micro_image_id TEXT NOT NULL,
        organ_class TEXT NOT NULL,
        bauplan_id TEXT,
        image_path TEXT NOT NULL,
        image_sha256 TEXT,
        magnification_x REAL,
        pixels_per_mm REAL,
        is_calibrated_mm INTEGER DEFAULT 0,
        scale_source TEXT,
        sidecar_model_id TEXT,
        qc_status TEXT DEFAULT 'PENDING' CHECK(qc_status IN ('PASS', 'FAILED_QC', 'PENDING')),
        extracted_traits_json TEXT,
        notes TEXT,
        created_at_utc TEXT,
        PRIMARY KEY (catalogNumber, plant_individual_id, micro_image_id),
        CHECK(is_calibrated_mm IS NULL OR is_calibrated_mm = 0 OR pixels_per_mm > 0.0)
    );

    CREATE INDEX IF NOT EXISTS idx_micro_organ_images_cat
        ON micro_organ_images(catalogNumber, plant_individual_id);
    CREATE INDEX IF NOT EXISTS idx_micro_organ_images_organ
        ON micro_organ_images(organ_class);

    CREATE TABLE IF NOT EXISTS curatorial_actions_ledger (
        action_id INTEGER PRIMARY KEY AUTOINCREMENT,
        catalogNumber TEXT NOT NULL,
        plant_individual_id INTEGER NOT NULL DEFAULT 0,
        action_type TEXT NOT NULL,
        target_entity_id TEXT,
        previous_value_json TEXT,
        new_value_json TEXT,
        curator_name TEXT NOT NULL,
        curator_orcid TEXT,
        rationale TEXT,
        run_id TEXT,
        client_mode TEXT DEFAULT 'cli',
        created_at_utc TEXT NOT NULL
    );

    CREATE INDEX IF NOT EXISTS idx_curatorial_ledger_cat
        ON curatorial_actions_ledger(catalogNumber, plant_individual_id);
    CREATE INDEX IF NOT EXISTS idx_curatorial_ledger_orcid
        ON curatorial_actions_ledger(curator_orcid);
"""

_CANONICAL_TAXON_SYNC_VIEWS_DDL: str = """
    CREATE TRIGGER IF NOT EXISTS trg_taxon_synonyms_sync_ins
    AFTER INSERT ON taxon_synonyms
    WHEN NEW.canonical_taxon IS NULL OR TRIM(NEW.canonical_taxon) = ''
    BEGIN
        UPDATE taxon_synonyms
        SET canonical_taxon = NEW.canonical_packera
        WHERE raw_name_lower = NEW.raw_name_lower;
    END;

    CREATE TRIGGER IF NOT EXISTS trg_taxon_synonyms_sync_upd
    AFTER UPDATE OF canonical_packera ON taxon_synonyms
    WHEN NEW.canonical_taxon IS NULL OR TRIM(NEW.canonical_taxon) = '' OR NEW.canonical_taxon = OLD.canonical_packera
    BEGIN
        UPDATE taxon_synonyms
        SET canonical_taxon = NEW.canonical_packera
        WHERE raw_name_lower = NEW.raw_name_lower;
    END;

    CREATE TRIGGER IF NOT EXISTS trg_usda_ranges_sync_ins
    AFTER INSERT ON usda_county_ranges
    WHEN NEW.canonical_taxon IS NULL OR TRIM(NEW.canonical_taxon) = ''
    BEGIN
        UPDATE usda_county_ranges
        SET canonical_taxon = NEW.canonical_packera
        WHERE canonical_packera = NEW.canonical_packera
          AND state_norm = NEW.state_norm
          AND county_norm = NEW.county_norm;
    END;

    CREATE VIEW IF NOT EXISTS v_taxon_synonyms AS
    SELECT
        raw_name_lower,
        COALESCE(NULLIF(TRIM(canonical_taxon), ''), canonical_packera) AS canonical_taxon,
        canonical_packera,
        protologue_authors_json,
        updated_at
    FROM taxon_synonyms;

    CREATE VIEW IF NOT EXISTS v_subnational_taxon_ranges AS
    SELECT
        COALESCE(NULLIF(TRIM(canonical_taxon), ''), canonical_packera) AS canonical_taxon,
        canonical_packera,
        usda_symbol,
        state_norm,
        county_norm,
        fips_code,
        native_status,
        is_state_only,
        updated_at
    FROM usda_county_ranges;
"""


def ensure_v2_curation_and_micro_schema(conn: sqlite3.Connection) -> None:
    """Idempotently provision Schema `20270101` Tier A tables, `canonical_taxon` columns, triggers, and views."""
    conn.executescript(V2_CURATION_AND_MICRO_DDL)
    tables = {
        str(r[0])
        for r in conn.execute("SELECT name FROM sqlite_master WHERE type = 'table';").fetchall()
    }
    if "taxon_synonyms" in tables:
        ts_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(taxon_synonyms);").fetchall()}
        if "canonical_taxon" not in ts_cols:
            conn.execute("ALTER TABLE taxon_synonyms ADD COLUMN canonical_taxon TEXT;")
        conn.execute(
            "UPDATE taxon_synonyms SET canonical_taxon = canonical_packera "
            "WHERE canonical_taxon IS NULL OR TRIM(canonical_taxon) = '';"
        )
        conn.execute("CREATE INDEX IF NOT EXISTS idx_taxon_synonyms_canon_taxon ON taxon_synonyms(canonical_taxon);")
    if "usda_county_ranges" in tables:
        uc_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(usda_county_ranges);").fetchall()}
        if "canonical_taxon" not in uc_cols:
            conn.execute("ALTER TABLE usda_county_ranges ADD COLUMN canonical_taxon TEXT;")
        conn.execute(
            "UPDATE usda_county_ranges SET canonical_taxon = canonical_packera "
            "WHERE canonical_taxon IS NULL OR TRIM(canonical_taxon) = '';"
        )
        conn.execute("CREATE INDEX IF NOT EXISTS idx_usda_ranges_canon_taxon ON usda_county_ranges(canonical_taxon);")
    if "taxon_synonyms" in tables and "usda_county_ranges" in tables:
        conn.executescript(_CANONICAL_TAXON_SYNC_VIEWS_DDL)
    from plantmatics.core.db.schema.db_v2_bauplan_bench_schema import ensure_v2_bauplan_and_bench_schema
    ensure_v2_bauplan_and_bench_schema(conn)
    from plantmatics.core.db.store.db_type_designations import ensure_taxon_type_designations_schema
    ensure_taxon_type_designations_schema(conn)


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _encode_json_or_none(val: Any) -> Optional[str]:
    if val is None:
        return None
    if isinstance(val, str):
        return val
    return json.dumps(val, sort_keys=True)


def upsert_micro_organ_images(
    conn: sqlite3.Connection,
    records: Sequence[Mapping[str, Any]],
) -> int:
    """Transactionally upsert linked dissecting-scope or macro-lens `micro_organ_images` rows."""
    if not records:
        return 0
    ensure_v2_curation_and_micro_schema(conn)
    now_iso = _utc_now_iso()
    rows: List[Tuple[Any, ...]] = []
    for rec in records:
        cat = str(rec.get("catalogNumber") or "").strip()
        mid = str(rec.get("micro_image_id") or "").strip()
        org = str(rec.get("organ_class") or "").strip()
        ipath = str(rec.get("image_path") or "").strip()
        if not (cat and mid and org and ipath):
            continue
        ppm_raw = rec.get("pixels_per_mm")
        ppm = float(ppm_raw) if ppm_raw not in (None, "") else None
        is_cal = int(bool(rec.get("is_calibrated_mm", ppm is not None and ppm > 0.0)))
        rows.append((
            cat,
            int(rec.get("plant_individual_id") or 0),
            mid,
            org,
            rec.get("bauplan_id"),
            ipath,
            rec.get("image_sha256"),
            float(rec["magnification_x"]) if rec.get("magnification_x") not in (None, "") else None,
            ppm,
            is_cal,
            rec.get("scale_source"),
            rec.get("sidecar_model_id"),
            str(rec.get("qc_status") or "PENDING").strip().upper(),
            _encode_json_or_none(rec.get("extracted_traits_json")),
            rec.get("notes"),
            str(rec.get("created_at_utc") or now_iso),
        ))
    if not rows:
        return 0
    cols_csv = ", ".join(MICRO_ORGAN_IMAGES_COLUMNS)
    placeholders = ", ".join("?" for _ in MICRO_ORGAN_IMAGES_COLUMNS)
    upd_csv = ", ".join(
        f"{c} = excluded.{c}"
        for c in MICRO_ORGAN_IMAGES_COLUMNS
        if c not in ("catalogNumber", "plant_individual_id", "micro_image_id")
    )
    with conn:
        conn.executemany(
            f"INSERT INTO micro_organ_images ({cols_csv}) VALUES ({placeholders}) "
            f"ON CONFLICT(catalogNumber, plant_individual_id, micro_image_id) DO UPDATE SET {upd_csv};",
            rows,
        )
    return len(rows)


def append_curatorial_action(
    conn: sqlite3.Connection,
    *,
    catalog_number: str,
    action_type: str,
    curator_name: str,
    plant_individual_id: int = 0,
    target_entity_id: Optional[str] = None,
    previous_value: Any = None,
    new_value: Any = None,
    curator_orcid: Optional[str] = None,
    rationale: Optional[str] = None,
    run_id: Optional[str] = None,
    client_mode: str = "cli",
) -> int:
    """Append one immutable human-in-the-loop curation record to `curatorial_actions_ledger` and return `action_id`."""
    ensure_v2_curation_and_micro_schema(conn)
    now_iso = _utc_now_iso()
    with conn:
        cur = conn.execute(
            """
            INSERT INTO curatorial_actions_ledger (
                catalogNumber, plant_individual_id, action_type, target_entity_id,
                previous_value_json, new_value_json, curator_name, curator_orcid,
                rationale, run_id, client_mode, created_at_utc
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
            """,
            (
                str(catalog_number).strip(),
                int(plant_individual_id),
                str(action_type).strip().upper(),
                target_entity_id,
                _encode_json_or_none(previous_value),
                _encode_json_or_none(new_value),
                str(curator_name).strip(),
                str(curator_orcid).strip() if curator_orcid else None,
                rationale,
                run_id,
                str(client_mode or "cli").strip(),
                now_iso,
            ),
        )
        return int(cur.lastrowid or 0)


def fetch_curatorial_actions(
    conn: sqlite3.Connection,
    catalog_number: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Return ordered curatorial audit records (filtered optionally by `catalog_number`)."""
    ensure_v2_curation_and_micro_schema(conn)
    cols_csv = ", ".join(CURATORIAL_ACTIONS_LEDGER_COLUMNS)
    if catalog_number:
        rows = conn.execute(
            f"SELECT {cols_csv} FROM curatorial_actions_ledger WHERE catalogNumber = ? ORDER BY action_id ASC;",
            (str(catalog_number).strip(),),
        ).fetchall()
    else:
        rows = conn.execute(
            f"SELECT {cols_csv} FROM curatorial_actions_ledger ORDER BY action_id ASC;"
        ).fetchall()
    return [dict(zip(CURATORIAL_ACTIONS_LEDGER_COLUMNS, r)) for r in rows]
