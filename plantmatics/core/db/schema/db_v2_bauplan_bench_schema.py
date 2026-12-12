"""Tier A SQLite extensions for BauplanProfiles, bench measurements, and custom organ models."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

BAUPLAN_PROFILES_COLUMNS: Tuple[str, ...] = (
    "bauplan_id",
    "display_name",
    "major_clade",
    "repro_phenophase_modality",
    "rhizosphere_regime",
    "depth_max_cm",
    "allow_cut_branch_sheets",
    "require_basal_rosette",
    "treat_leaflet_as_leaf_whole",
    "default_evolutionary_mode",
    "profile_json",
    "updated_at_utc",
)

TABULAR_ORGAN_MEASUREMENTS_COLUMNS: Tuple[str, ...] = (
    "catalogNumber",
    "plant_individual_id",
    "trait_name",
    "trait_value",
    "trait_unit",
    "organ_class",
    "measurement_method",
    "mfa_block_name",
    "source_file",
    "curator_orcid",
    "qc_status",
    "notes",
    "created_at_utc",
)

CUSTOM_ORGAN_MODELS_COLUMNS: Tuple[str, ...] = (
    "model_id",
    "bauplan_id",
    "organ_class",
    "onnx_path",
    "onnx_sha256",
    "n_training_annotations",
    "gate1_icc_pass",
    "gate2_batch_eta2_pass",
    "gate3_perturb_ccc_pass",
    "gate4_gold_control_pass",
    "audit_verdict",
    "audit_scorecard_json",
    "author_orcid",
    "created_at_utc",
)

V2_BAUPLAN_AND_BENCH_DDL: str = """
    CREATE TABLE IF NOT EXISTS bauplan_profiles (
        bauplan_id TEXT PRIMARY KEY,
        display_name TEXT NOT NULL,
        major_clade TEXT NOT NULL,
        repro_phenophase_modality TEXT NOT NULL,
        rhizosphere_regime TEXT NOT NULL,
        depth_max_cm INTEGER NOT NULL DEFAULT 15,
        allow_cut_branch_sheets INTEGER NOT NULL DEFAULT 0,
        require_basal_rosette INTEGER NOT NULL DEFAULT 0,
        treat_leaflet_as_leaf_whole INTEGER NOT NULL DEFAULT 0,
        default_evolutionary_mode TEXT NOT NULL DEFAULT 'bifurcating_sexual_msc',
        profile_json TEXT NOT NULL,
        updated_at_utc TEXT NOT NULL
    );

    CREATE TABLE IF NOT EXISTS tabular_organ_measurements (
        catalogNumber TEXT NOT NULL,
        plant_individual_id INTEGER NOT NULL DEFAULT 0,
        trait_name TEXT NOT NULL,
        trait_value REAL,
        trait_unit TEXT,
        organ_class TEXT,
        measurement_method TEXT DEFAULT 'bench_csv',
        mfa_block_name TEXT NOT NULL DEFAULT 'Bench_Anatomy',
        source_file TEXT,
        curator_orcid TEXT,
        qc_status TEXT DEFAULT 'PASS' CHECK(qc_status IN ('PASS', 'FAILED_QC', 'PENDING')),
        notes TEXT,
        created_at_utc TEXT NOT NULL,
        PRIMARY KEY (catalogNumber, plant_individual_id, trait_name)
    );

    CREATE INDEX IF NOT EXISTS idx_tabular_organ_cat
        ON tabular_organ_measurements(catalogNumber, plant_individual_id);
    CREATE INDEX IF NOT EXISTS idx_tabular_organ_block
        ON tabular_organ_measurements(mfa_block_name, trait_name);

    CREATE TABLE IF NOT EXISTS custom_organ_models (
        model_id TEXT PRIMARY KEY,
        bauplan_id TEXT NOT NULL,
        organ_class TEXT NOT NULL,
        onnx_path TEXT NOT NULL,
        onnx_sha256 TEXT,
        n_training_annotations INTEGER NOT NULL DEFAULT 0,
        gate1_icc_pass INTEGER DEFAULT 0,
        gate2_batch_eta2_pass INTEGER DEFAULT 0,
        gate3_perturb_ccc_pass INTEGER DEFAULT 0,
        gate4_gold_control_pass INTEGER DEFAULT 0,
        audit_verdict TEXT NOT NULL DEFAULT 'PENDING' CHECK(audit_verdict IN ('PASS', 'QUARANTINED', 'PENDING')),
        audit_scorecard_json TEXT,
        author_orcid TEXT,
        created_at_utc TEXT NOT NULL
    );

    CREATE INDEX IF NOT EXISTS idx_custom_organ_models_bauplan
        ON custom_organ_models(bauplan_id, organ_class);
"""


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sync_bauplan_profiles_to_sqlite(conn: sqlite3.Connection, bauplans_dir: Optional[str] = None) -> int:
    """Seed or update all declarative `config/bauplans/*.yaml` profiles inside SQLite."""
    conn.executescript(V2_BAUPLAN_AND_BENCH_DDL)
    try:
        from plantmatics.core.config.bauplan_registry import list_bauplan_profiles
        profiles = list_bauplan_profiles(bauplans_dir)
    except Exception:
        return 0
    now_iso = _utc_now()
    rows: List[Tuple[Any, ...]] = []
    for p in profiles:
        rows.append((
            p.bauplan_id,
            p.display_name,
            p.major_clade,
            p.repro_phenophase_modality,
            p.rhizosphere_depth_profile.regime,
            int(p.rhizosphere_depth_profile.depth_max_cm),
            int(p.vision_routing.allow_cut_branch_sheets),
            int(p.vision_routing.require_basal_rosette),
            int(p.vision_routing.treat_leaflet_as_leaf_whole),
            p.default_evolutionary_mode,
            json.dumps(p.to_dict(), sort_keys=True),
            now_iso,
        ))
    cols_csv = ", ".join(BAUPLAN_PROFILES_COLUMNS)
    placeholders = ", ".join("?" for _ in BAUPLAN_PROFILES_COLUMNS)
    upd_csv = ", ".join(f"{c} = excluded.{c}" for c in BAUPLAN_PROFILES_COLUMNS if c != "bauplan_id")
    with conn:
        conn.executemany(
            f"INSERT INTO bauplan_profiles ({cols_csv}) VALUES ({placeholders}) "
            f"ON CONFLICT(bauplan_id) DO UPDATE SET {upd_csv};",
            rows,
        )
    return len(rows)


def ensure_v2_bauplan_and_bench_schema(conn: sqlite3.Connection) -> None:
    """Idempotently provision Tier A `bauplan_profiles`, `tabular_organ_measurements`, and `custom_organ_models`."""
    conn.executescript(V2_BAUPLAN_AND_BENCH_DDL)
    existing_cnt = int(conn.execute("SELECT COUNT(*) FROM bauplan_profiles;").fetchone()[0])
    if existing_cnt < 8:
        sync_bauplan_profiles_to_sqlite(conn)


def upsert_tabular_organ_measurements(
    conn: sqlite3.Connection,
    records: Sequence[Mapping[str, Any]],
) -> int:
    """Transactionally upsert Layer C bench-measurement traits into `tabular_organ_measurements`."""
    if not records:
        return 0
    ensure_v2_bauplan_and_bench_schema(conn)
    now_iso = _utc_now()
    rows: List[Tuple[Any, ...]] = []
    for rec in records:
        cat = str(rec.get("catalogNumber") or "").strip()
        trait = str(rec.get("trait_name") or "").strip()
        if not (cat and trait):
            continue
        raw_v = rec.get("trait_value")
        val_f: Optional[float]
        if raw_v in (None, ""):
            val_f = None
        else:
            try:
                f_tmp = float(raw_v)
                val_f = f_tmp if f_tmp == f_tmp else None
            except (TypeError, ValueError):
                val_f = None
        rows.append((
            cat,
            int(rec.get("plant_individual_id") or 0),
            trait,
            val_f,
            str(rec.get("trait_unit") or "").strip() or None,
            str(rec.get("organ_class") or "").strip() or None,
            str(rec.get("measurement_method") or "bench_csv").strip(),
            str(rec.get("mfa_block_name") or "Bench_Anatomy").strip(),
            str(rec.get("source_file") or "").strip() or None,
            str(rec.get("curator_orcid") or "").strip() or None,
            str(rec.get("qc_status") or "PASS").strip().upper(),
            str(rec.get("notes") or "").strip() or None,
            str(rec.get("created_at_utc") or now_iso),
        ))
    if not rows:
        return 0
    cols_csv = ", ".join(TABULAR_ORGAN_MEASUREMENTS_COLUMNS)
    placeholders = ", ".join("?" for _ in TABULAR_ORGAN_MEASUREMENTS_COLUMNS)
    upd_csv = ", ".join(
        f"{c} = excluded.{c}"
        for c in TABULAR_ORGAN_MEASUREMENTS_COLUMNS
        if c not in ("catalogNumber", "plant_individual_id", "trait_name")
    )
    with conn:
        conn.executemany(
            f"INSERT INTO tabular_organ_measurements ({cols_csv}) VALUES ({placeholders}) "
            f"ON CONFLICT(catalogNumber, plant_individual_id, trait_name) DO UPDATE SET {upd_csv};",
            rows,
        )
    return len(rows)


def fetch_tabular_organ_measurements(
    conn: sqlite3.Connection,
    mfa_block_name: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Fetch PASS-QC bench-measurement rows ordered deterministically by specimen and trait."""
    ensure_v2_bauplan_and_bench_schema(conn)
    cols_csv = ", ".join(TABULAR_ORGAN_MEASUREMENTS_COLUMNS)
    if mfa_block_name:
        rows = conn.execute(
            f"SELECT {cols_csv} FROM tabular_organ_measurements "
            f"WHERE qc_status = 'PASS' AND mfa_block_name = ? "
            f"ORDER BY catalogNumber ASC, plant_individual_id ASC, trait_name ASC;",
            (str(mfa_block_name).strip(),),
        ).fetchall()
    else:
        rows = conn.execute(
            f"SELECT {cols_csv} FROM tabular_organ_measurements "
            f"WHERE qc_status = 'PASS' "
            f"ORDER BY catalogNumber ASC, plant_individual_id ASC, trait_name ASC;"
        ).fetchall()
    return [dict(zip(TABULAR_ORGAN_MEASUREMENTS_COLUMNS, r)) for r in rows]


def upsert_custom_organ_model(conn: sqlite3.Connection, record: Mapping[str, Any]) -> str:
    """Register or update a Few-Shot Organ Sidecar model with its 4-Gate audit status."""
    ensure_v2_bauplan_and_bench_schema(conn)
    mid = str(record.get("model_id") or "").strip()
    if not mid:
        raise ValueError("model_id is required for custom_organ_models")
    g1 = int(bool(record.get("gate1_icc_pass", False)))
    g2 = int(bool(record.get("gate2_batch_eta2_pass", False)))
    g3 = int(bool(record.get("gate3_perturb_ccc_pass", False)))
    g4 = int(bool(record.get("gate4_gold_control_pass", False)))
    verdict = str(record.get("audit_verdict") or ("PASS" if (g1 and g2 and g3 and g4) else "QUARANTINED")).strip().upper()
    sc = record.get("audit_scorecard_json")
    sc_str = sc if isinstance(sc, str) else (json.dumps(sc, sort_keys=True) if sc is not None else None)
    row = (
        mid,
        str(record.get("bauplan_id") or "herb_rosette_cauline").strip(),
        str(record.get("organ_class") or "custom_organ").strip(),
        str(record.get("onnx_path") or "").strip(),
        str(record.get("onnx_sha256") or "").strip() or None,
        int(record.get("n_training_annotations") or 0),
        g1, g2, g3, g4,
        verdict,
        sc_str,
        str(record.get("author_orcid") or "").strip() or None,
        str(record.get("created_at_utc") or _utc_now()),
    )
    cols_csv = ", ".join(CUSTOM_ORGAN_MODELS_COLUMNS)
    placeholders = ", ".join("?" for _ in CUSTOM_ORGAN_MODELS_COLUMNS)
    upd_csv = ", ".join(f"{c} = excluded.{c}" for c in CUSTOM_ORGAN_MODELS_COLUMNS if c != "model_id")
    with conn:
        conn.execute(
            f"INSERT INTO custom_organ_models ({cols_csv}) VALUES ({placeholders}) "
            f"ON CONFLICT(model_id) DO UPDATE SET {upd_csv};",
            row,
        )
    return mid
