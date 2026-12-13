"""ICN-compliant SQLite store for novel, untypified, and historical type specimen designations."""

from __future__ import annotations

from datetime import datetime, timezone
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.errors import PlantmaticsError

UNPUBLISHED_TYPE_STATUSES: Tuple[str, ...] = ("Holotype", "Isotype", "Paratype")
PUBLISHED_TYPE_STATUSES: Tuple[str, ...] = (
    "Holotype", "Isotype", "Syntype", "Lectotype", "Isolectotype", "Neotype", "Epitype",
)
PRIMARY_TYPE_STATUSES: frozenset[str] = frozenset({"Holotype", "Lectotype", "Neotype"})

TYPE_DESIGNATIONS_COLUMNS: Tuple[str, ...] = (
    "designation_id", "concept_id", "target_taxon_label", "working_taxon_name",
    "proposed_authorship", "source_stage", "parent_species", "is_published_name",
    "effectively_published", "type_status", "is_primary_type", "catalogNumber",
    "plant_individual_id", "institutionCode", "interprets_type_catalog",
    "curator_name", "curator_orcid", "rationale", "active", "designated_at_utc",
)

TYPE_DESIGNATIONS_DDL: str = """
    CREATE TABLE IF NOT EXISTS taxon_type_designations (
        designation_id INTEGER PRIMARY KEY AUTOINCREMENT,
        concept_id TEXT NOT NULL,
        target_taxon_label TEXT NOT NULL,
        working_taxon_name TEXT,
        proposed_authorship TEXT,
        source_stage TEXT NOT NULL DEFAULT 'Phase_C2_Novel',
        parent_species TEXT,
        is_published_name INTEGER NOT NULL DEFAULT 0,
        effectively_published INTEGER NOT NULL DEFAULT 0,
        type_status TEXT NOT NULL,
        is_primary_type INTEGER NOT NULL DEFAULT 0,
        catalogNumber TEXT NOT NULL,
        plant_individual_id INTEGER NOT NULL DEFAULT 0,
        institutionCode TEXT NOT NULL,
        interprets_type_catalog TEXT,
        curator_name TEXT NOT NULL,
        curator_orcid TEXT,
        rationale TEXT,
        active INTEGER NOT NULL DEFAULT 1,
        designated_at_utc TEXT NOT NULL
    );

    CREATE INDEX IF NOT EXISTS idx_type_desig_concept
        ON taxon_type_designations(concept_id, active);
    CREATE INDEX IF NOT EXISTS idx_type_desig_cat
        ON taxon_type_designations(catalogNumber, active);
    CREATE UNIQUE INDEX IF NOT EXISTS idx_type_desig_one_primary
        ON taxon_type_designations(concept_id)
        WHERE active = 1 AND is_primary_type = 1;
"""


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def ensure_taxon_type_designations_schema(conn: sqlite3.Connection) -> None:
    """Idempotently provision `taxon_type_designations` and its single-primary-type unique index."""
    conn.executescript(TYPE_DESIGNATIONS_DDL)


def format_type_designation_taxon_label(row: Mapping[str, Any]) -> str:
    """Build the ICN display label for a concept using working epithet + authorship and `[ined.]` rules."""
    working = _nz(row.get("working_taxon_name"))
    auth = _nz(row.get("proposed_authorship"))
    fallback = _nz(row.get("formal_or_provisional_name") or row.get("target_taxon_label") or row.get("concept_id"))
    is_pub = bool(row.get("is_published_name"))
    eff_pub = bool(row.get("effectively_published"))
    if not working:
        return fallback
    full = f"{working} {auth}".strip() if (auth and auth.lower() not in working.lower()) else working
    if is_pub or eff_pub:
        return full.replace("[ined.]", "").replace("ined.", "").strip()
    return full if "ined." in full.lower() else f"{full} [ined.]"


def format_type_status_badge(
    type_status: str,
    *,
    is_published_name: bool,
    effectively_published: bool = False,
) -> str:
    """Format an ICN-safe type badge, stamping `[ined.]` on unpublished manuscript designations."""
    st = _nz(type_status) or "Holotype"
    if is_published_name or effectively_published:
        return st
    return st if "ined." in st.lower() else f"{st} [ined.]"


def validate_icn_type_designation(
    *,
    type_status: str,
    is_published_name: bool,
    institution_code: str,
    interprets_type_catalog: str = "",
) -> str:
    """Enforce ICN Art. 9 and Art. 40 rules with deterministic `PM-PUB-010..012` error codes."""
    st_clean = _nz(type_status).title()
    allowed = PUBLISHED_TYPE_STATUSES if is_published_name else UNPUBLISHED_TYPE_STATUSES
    if st_clean not in allowed:
        mode = "published historical/accepted taxon" if is_published_name else "unpublished novel or untypified taxon"
        raise PlantmaticsError(
            "PM-PUB-012",
            f"Type category '{type_status}' is not valid for a {mode}. Allowed: {', '.join(allowed)}.",
        )
    if not _nz(institution_code):
        raise PlantmaticsError(
            "PM-PUB-010",
            "A valid herbarium institution code (e.g., NCU, GH, US) is required by ICN Art. 40.7 to designate a type specimen.",
        )
    if st_clean == "Epitype" and not _nz(interprets_type_catalog):
        raise PlantmaticsError(
            "PM-PUB-012",
            "ICN Art. 9.9 requires citing the ambiguous holotype, lectotype, or neotype that an Epitype interprets.",
        )
    return st_clean


def list_active_type_designations(
    conn: sqlite3.Connection,
    *,
    concept_id: Optional[str] = None,
    catalog_number: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Return active `taxon_type_designations` rows ordered with primary types first."""
    ensure_taxon_type_designations_schema(conn)
    cols_csv = ", ".join(TYPE_DESIGNATIONS_COLUMNS)
    clauses = ["active = 1"]
    params: List[Any] = []
    if concept_id:
        clauses.append("concept_id = ?")
        params.append(_nz(concept_id))
    if catalog_number:
        clauses.append("catalogNumber = ?")
        params.append(_nz(catalog_number))
    sql = (
        f"SELECT {cols_csv} FROM taxon_type_designations "
        f"WHERE {' AND '.join(clauses)} "
        f"ORDER BY concept_id ASC, is_primary_type DESC, designation_id ASC;"
    )
    rows = conn.execute(sql, tuple(params)).fetchall()
    out: List[Dict[str, Any]] = []
    for r in rows:
        rec = dict(zip(TYPE_DESIGNATIONS_COLUMNS, r))
        rec["is_published_name"] = bool(rec["is_published_name"])
        rec["effectively_published"] = bool(rec["effectively_published"])
        rec["is_primary_type"] = bool(rec["is_primary_type"])
        rec["active"] = bool(rec["active"])
        rec["display_taxon_label"] = format_type_designation_taxon_label(rec)
        rec["type_status_badge"] = format_type_status_badge(
            rec["type_status"],
            is_published_name=rec["is_published_name"],
            effectively_published=rec["effectively_published"],
        )
        out.append(rec)
    return out


def _sync_published_historical_type_to_vhc(
    conn: sqlite3.Connection,
    *,
    concept_id: str,
    parent_species: str,
    target_taxon_label: str,
    catalog_number: str,
    type_status: str,
    is_primary: bool,
) -> None:
    """Sync published Stage 6B type designations into `vouchers` and `voucher_historical_concepts`."""
    tbls = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
    if "vouchers" in tbls:
        conn.execute(
            "UPDATE vouchers SET type_status = ?, determiner_tier = 'Tier_0_Type' WHERE catalogNumber = ?;",
            (type_status, catalog_number),
        )
    if "voucher_historical_concepts" in tbls and parent_species:
        vhc_cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(voucher_historical_concepts);").fetchall()}
        typ_col = "is_nomenclatural_type" if "is_nomenclatural_type" in vhc_cols else None
        cur = conn.execute(
            "SELECT 1 FROM voucher_historical_concepts WHERE catalogNumber = ? AND concept_id = ? LIMIT 1;",
            (catalog_number, concept_id),
        ).fetchone()
        if cur is not None and typ_col:
            conn.execute(
                f"UPDATE voucher_historical_concepts SET {typ_col} = 1, authority_tier = 'Tier_0_Type', "
                "is_superseded_by_specialist = 0 WHERE catalogNumber = ? AND concept_id = ?;",
                (catalog_number, concept_id),
            )
        elif cur is None and {"catalogNumber", "concept_id", "parent_species", "canonical_concept", "assignment_role", "assignment_source", "authority_tier"}.issubset(vhc_cols):
            extra_c = f", {typ_col}" if typ_col else ""
            extra_v = ", 1" if typ_col else ""
            conn.execute(
                f"INSERT INTO voucher_historical_concepts (catalogNumber, concept_id, parent_species, canonical_concept, "
                f"assignment_role, assignment_source, authority_tier{extra_c}) VALUES (?, ?, ?, ?, 'Candidate_Concept', 'gui_type_designation', 'Tier_0_Type'{extra_v});",
                (catalog_number, concept_id, parent_species, target_taxon_label),
            )
    _ = is_primary


def save_type_designation_bundle(
    conn: sqlite3.Connection,
    *,
    concept_id: str,
    target_taxon_label: str,
    source_stage: str,
    parent_species: str,
    is_published_name: bool,
    effectively_published: bool,
    working_taxon_name: str,
    proposed_authorship: str,
    primary_type_status: str,
    primary_catalog_number: str,
    primary_plant_individual_id: int,
    primary_institution_code: str,
    interprets_type_catalog: str,
    isotype_vouchers: Sequence[Mapping[str, Any]],
    paratype_vouchers: Sequence[Mapping[str, Any]],
    curator_name: str,
    curator_orcid: Optional[str],
    rationale: str,
    demote_previous_primary_to_paratype: bool = True,
) -> Dict[str, Any]:
    """Atomically save a primary type plus optional Isotypes and Paratypes with ORCID audit logging."""
    from plantmatics.core.db.schema.db_v2_curation_micro_schema import append_curatorial_action

    ensure_taxon_type_designations_schema(conn)
    cid = _nz(concept_id)
    cat = _nz(primary_catalog_number)
    inst = _nz(primary_institution_code).upper()
    cur_nm = _nz(curator_name)
    if not cid or not cat or not cur_nm:
        raise PlantmaticsError("PM-PUB-001", "concept_id, catalogNumber, and curator_name are required.")
    st_clean = validate_icn_type_designation(
        type_status=primary_type_status,
        is_published_name=is_published_name,
        institution_code=inst,
        interprets_type_catalog=interprets_type_catalog,
    )
    is_primary = st_clean in PRIMARY_TYPE_STATUSES
    now_iso = _utc_now_iso()
    iso_role = "Isolectotype" if st_clean == "Lectotype" else "Isotype"

    inserted_ids: List[int] = []
    previous_primary: Optional[Dict[str, Any]] = None

    with conn:
        if is_primary:
            prev_row = conn.execute(
                "SELECT designation_id, catalogNumber, plant_individual_id, institutionCode, type_status "
                "FROM taxon_type_designations WHERE concept_id = ? AND active = 1 AND is_primary_type = 1;",
                (cid,),
            ).fetchone()
            if prev_row is not None:
                previous_primary = {
                    "designation_id": int(prev_row[0]), "catalogNumber": str(prev_row[1]),
                    "plant_individual_id": int(prev_row[2]), "institutionCode": str(prev_row[3]),
                    "type_status": str(prev_row[4]),
                }
                conn.execute("UPDATE taxon_type_designations SET active = 0 WHERE designation_id = ?;", (int(prev_row[0]),))
                if demote_previous_primary_to_paratype and not is_published_name and str(prev_row[1]) != cat:
                    conn.execute(
                        "INSERT INTO taxon_type_designations (concept_id, target_taxon_label, working_taxon_name, "
                        "proposed_authorship, source_stage, parent_species, is_published_name, effectively_published, "
                        "type_status, is_primary_type, catalogNumber, plant_individual_id, institutionCode, "
                        "interprets_type_catalog, curator_name, curator_orcid, rationale, active, designated_at_utc) "
                        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, 'Paratype', 0, ?, ?, ?, NULL, ?, ?, ?, 1, ?);",
                        (
                            cid, _nz(target_taxon_label) or cid, _nz(working_taxon_name) or None,
                            _nz(proposed_authorship) or None, _nz(source_stage) or "Phase_C2_Novel",
                            _nz(parent_species) or None, int(is_published_name), int(effectively_published),
                            str(prev_row[1]), int(prev_row[2]), str(prev_row[3]), cur_nm,
                            _nz(curator_orcid) or None, f"Demoted from {prev_row[4]} on new primary type selection", now_iso,
                        ),
                    )

        # Deactivate any prior active row for the exact same (concept_id, catalogNumber, plant_individual_id)
        conn.execute(
            "UPDATE taxon_type_designations SET active = 0 WHERE concept_id = ? AND catalogNumber = ? AND plant_individual_id = ? AND active = 1;",
            (cid, cat, int(primary_plant_individual_id)),
        )
        cur_ins = conn.execute(
            "INSERT INTO taxon_type_designations (concept_id, target_taxon_label, working_taxon_name, "
            "proposed_authorship, source_stage, parent_species, is_published_name, effectively_published, "
            "type_status, is_primary_type, catalogNumber, plant_individual_id, institutionCode, "
            "interprets_type_catalog, curator_name, curator_orcid, rationale, active, designated_at_utc) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 1, ?);",
            (
                cid, _nz(target_taxon_label) or cid, _nz(working_taxon_name) or None,
                _nz(proposed_authorship) or None, _nz(source_stage) or "Phase_C2_Novel",
                _nz(parent_species) or None, int(is_published_name), int(effectively_published),
                st_clean, int(is_primary), cat, int(primary_plant_individual_id), inst,
                _nz(interprets_type_catalog) or None, cur_nm, _nz(curator_orcid) or None,
                _nz(rationale) or f"Designated {st_clean} via Plantmatics GUI", now_iso,
            ),
        )
        inserted_ids.append(int(cur_ins.lastrowid or 0))
        if is_published_name:
            _sync_published_historical_type_to_vhc(
                conn, concept_id=cid, parent_species=_nz(parent_species), target_taxon_label=_nz(target_taxon_label) or cid,
                catalog_number=cat, type_status=st_clean, is_primary=is_primary,
            )

        seen_pairs = {(cat, int(primary_plant_individual_id))}
        for sec_role, sec_list in ((iso_role, isotype_vouchers), ("Paratype", paratype_vouchers)):
            if sec_role == "Paratype" and is_published_name:
                continue
            for sv in sec_list:
                s_cat = _nz(sv.get("catalogNumber"))
                s_pid = int(sv.get("plant_individual_id") or 0)
                s_inst = _nz(sv.get("institutionCode")).upper() or "UNSPECIFIED"
                if not s_cat or (s_cat, s_pid) in seen_pairs:
                    continue
                seen_pairs.add((s_cat, s_pid))
                conn.execute(
                    "UPDATE taxon_type_designations SET active = 0 WHERE concept_id = ? AND catalogNumber = ? AND plant_individual_id = ? AND active = 1;",
                    (cid, s_cat, s_pid),
                )
                c_sec = conn.execute(
                    "INSERT INTO taxon_type_designations (concept_id, target_taxon_label, working_taxon_name, "
                    "proposed_authorship, source_stage, parent_species, is_published_name, effectively_published, "
                    "type_status, is_primary_type, catalogNumber, plant_individual_id, institutionCode, "
                    "interprets_type_catalog, curator_name, curator_orcid, rationale, active, designated_at_utc) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, 0, ?, ?, ?, NULL, ?, ?, ?, 1, ?);",
                    (
                        cid, _nz(target_taxon_label) or cid, _nz(working_taxon_name) or None,
                        _nz(proposed_authorship) or None, _nz(source_stage) or "Phase_C2_Novel",
                        _nz(parent_species) or None, int(is_published_name), int(effectively_published),
                        sec_role, s_cat, s_pid, s_inst, cur_nm, _nz(curator_orcid) or None,
                        _nz(rationale) or f"Designated {sec_role} alongside {st_clean} {cat}", now_iso,
                    ),
                )
                inserted_ids.append(int(c_sec.lastrowid or 0))
                if is_published_name and sec_role in {"Isotype", "Isolectotype"}:
                    _sync_published_historical_type_to_vhc(
                        conn, concept_id=cid, parent_species=_nz(parent_species), target_taxon_label=_nz(target_taxon_label) or cid,
                        catalog_number=s_cat, type_status=sec_role, is_primary=False,
                    )

    action_id = append_curatorial_action(
        conn,
        catalog_number=cat,
        action_type="DESIGNATE_TYPE_SPECIMEN",
        curator_name=cur_nm,
        plant_individual_id=int(primary_plant_individual_id),
        target_entity_id=cid,
        previous_value=previous_primary,
        new_value={
            "concept_id": cid, "type_status": st_clean, "institutionCode": inst,
            "working_taxon_name": _nz(working_taxon_name), "proposed_authorship": _nz(proposed_authorship),
            "is_published_name": bool(is_published_name), "effectively_published": bool(effectively_published),
            "n_isotypes": len(isotype_vouchers), "n_paratypes": len(paratype_vouchers),
        },
        curator_orcid=_nz(curator_orcid) or None,
        rationale=_nz(rationale) or f"Designated {st_clean} for {cid}",
        client_mode="gui",
    )
    active_rows = list_active_type_designations(conn, concept_id=cid)
    return {
        "action_id": action_id,
        "designation_ids": inserted_ids,
        "concept_id": cid,
        "previous_primary": previous_primary,
        "designations": active_rows,
        "recorded_at_utc": now_iso,
    }


def revoke_type_designation(
    conn: sqlite3.Connection,
    designation_id: int,
    *,
    curator_name: str,
    curator_orcid: Optional[str] = None,
    rationale: str = "",
) -> Dict[str, Any]:
    """Deactivate one type designation and record an immutable `REVOKE_TYPE_SPECIMEN` ledger entry."""
    from plantmatics.core.db.schema.db_v2_curation_micro_schema import append_curatorial_action

    ensure_taxon_type_designations_schema(conn)
    cols_csv = ", ".join(TYPE_DESIGNATIONS_COLUMNS)
    row = conn.execute(
        f"SELECT {cols_csv} FROM taxon_type_designations WHERE designation_id = ? AND active = 1;",
        (int(designation_id),),
    ).fetchone()
    if row is None:
        raise PlantmaticsError("PM-PUB-404", f"Active type designation {designation_id} was not found.")
    rec = dict(zip(TYPE_DESIGNATIONS_COLUMNS, row))
    with conn:
        conn.execute("UPDATE taxon_type_designations SET active = 0 WHERE designation_id = ?;", (int(designation_id),))
    action_id = append_curatorial_action(
        conn,
        catalog_number=str(rec["catalogNumber"]),
        action_type="REVOKE_TYPE_SPECIMEN",
        curator_name=_nz(curator_name) or "Curator",
        plant_individual_id=int(rec["plant_individual_id"] or 0),
        target_entity_id=str(rec["concept_id"]),
        previous_value={"designation_id": int(designation_id), "type_status": rec["type_status"], "concept_id": rec["concept_id"]},
        new_value={"active": False},
        curator_orcid=_nz(curator_orcid) or None,
        rationale=_nz(rationale) or f"Revoked {rec['type_status']} designation for {rec['concept_id']}",
        client_mode="gui",
    )
    return {"revoked_designation_id": int(designation_id), "action_id": action_id, "concept_id": str(rec["concept_id"])}


def enrich_stage9_slips_and_dwc(
    dwc_rows: List[Dict[str, Any]],
    slip_entries: List[Dict[str, Any]],
    seen_slip_cats: set[str],
    master_by_cat: Mapping[str, Mapping[str, Any]],
    type_designations: Optional[Sequence[Mapping[str, Any]]],
    *,
    eff_det: str,
    eff_orcid: str,
    eff_orcid_uri: str,
) -> None:
    """Stamp active ICN type badges onto Stage 9 annotation slips and DwC write-back rows."""
    for row in dwc_rows:
        row.setdefault("typeStatus", "")
    if not type_designations:
        return
    desig_by_cat: Dict[str, Mapping[str, Any]] = {}
    for d in type_designations:
        cn = _nz(d.get("catalogNumber"))
        if cn and (cn not in desig_by_cat or bool(d.get("is_primary_type"))):
            desig_by_cat[cn] = d
    for row in dwc_rows:
        d = desig_by_cat.get(_nz(row.get("catalogNumber")))
        if d is not None:
            badge = _nz(d.get("type_status_badge")) or format_type_status_badge(str(d.get("type_status") or "Holotype"), is_published_name=bool(d.get("is_published_name")), effectively_published=bool(d.get("effectively_published")))
            row["typeStatus"] = badge
            if _nz(d.get("display_taxon_label")):
                row["sciname"] = _nz(d.get("display_taxon_label"))
            if badge not in _nz(row.get("identificationRemarks")):
                row["identificationRemarks"] = f"{_nz(row.get('identificationRemarks'))} [TypeStatus: {badge}]".strip()
    for sl in slip_entries:
        d = desig_by_cat.get(_nz(sl.get("catalogNumber")))
        if d is not None:
            badge = _nz(d.get("type_status_badge")) or format_type_status_badge(str(d.get("type_status") or "Holotype"), is_published_name=bool(d.get("is_published_name")), effectively_published=bool(d.get("effectively_published")))
            sl["type_status_badge"] = badge
            if _nz(d.get("display_taxon_label")):
                sl["species_standardized"] = _nz(d.get("display_taxon_label"))
    for cn, d in sorted(desig_by_cat.items()):
        if cn in seen_slip_cats:
            continue
        seen_slip_cats.add(cn)
        badge = _nz(d.get("type_status_badge")) or format_type_status_badge(str(d.get("type_status") or "Holotype"), is_published_name=bool(d.get("is_published_name")), effectively_published=bool(d.get("effectively_published")))
        lbl = _nz(d.get("display_taxon_label")) or format_type_designation_taxon_label(d)
        mr = master_by_cat.get(cn, {})
        inst = _nz(d.get("institutionCode") or mr.get("institutionCode"))
        rem = f"Designated {badge} ({_nz(d.get('rationale')) or 'Plantmatics Type Designation'})"
        dwc_rows.append({
            "catalogNumber": cn, "institutionCode": inst, "sciname": lbl,
            "identifiedBy": _nz(d.get("curator_name")) or eff_det,
            "identifiedByID": eff_orcid_uri, "dateIdentified": _nz(d.get("designated_at_utc"))[:10],
            "identificationRemarks": rem, "identificationVerificationStatus": "Designated_Type_Specimen", "typeStatus": badge,
        })
        slip_entries.append({
            "catalogNumber": cn, "institutionCode": inst, "species_standardized": lbl, "type_status_badge": badge,
            "original_taxon": _nz(mr.get("species_standardized") or d.get("parent_species")),
            "identifiedBy": _nz(d.get("curator_name")) or eff_det, "curator_orcid": _nz(d.get("curator_orcid")) or eff_orcid, "rationale": rem,
        })
