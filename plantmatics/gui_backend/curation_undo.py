"""Atomic multi-action server-side undo for the Plantmatics ORCID curatorial ledger."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Union

from plantmatics.core.db.store.db import (
    append_curatorial_action,
    ensure_v2_curation_and_micro_schema,
    get_db_connection,
)
from plantmatics.gui_backend.curation_service import _retry_sqlite_write, _utc_now_iso


def _loads_maybe(raw: Any) -> Any:
    if isinstance(raw, str) and raw.strip():
        try:
            return json.loads(raw)
        except ValueError:
            return raw
    return raw


def undo_curatorial_action_safe(
    db_path: Union[str, Path],
    action_id: int,
    *,
    curator_name: str = "Curator",
    curator_orcid: Optional[str] = None,
) -> Dict[str, Any]:
    """Revert a recorded curatorial action atomically and append a linked `UNDO_ACTION` ledger row."""

    def _tx() -> Dict[str, Any]:
        conn = get_db_connection(db_path)
        try:
            ensure_v2_curation_and_micro_schema(conn)
            conn.execute("PRAGMA busy_timeout = 30000;")
            if int(action_id) > 0:
                row = conn.execute(
                    "SELECT action_id, catalogNumber, plant_individual_id, action_type, target_entity_id, previous_value_json, new_value_json, curator_name, curator_orcid "
                    "FROM curatorial_actions_ledger WHERE action_id = ?;",
                    (int(action_id),),
                ).fetchone()
            else:
                row = conn.execute(
                    "SELECT action_id, catalogNumber, plant_individual_id, action_type, target_entity_id, previous_value_json, new_value_json, curator_name, curator_orcid "
                    "FROM curatorial_actions_ledger WHERE action_type != 'UNDO_ACTION' ORDER BY action_id DESC LIMIT 1;",
                ).fetchone()
            if row is None:
                raise FileNotFoundError(f"Curatorial action {action_id} not found.")
            aid, cat, pid, act, ent_id, prev_raw, new_raw, orig_cur, orig_orcid = row
            act_u = str(act or "").strip().upper()
            prev_val = _loads_maybe(prev_raw)
            new_val = _loads_maybe(new_raw)
            eff_curator = str(curator_name or orig_cur or "Curator").strip() or "Curator"
            eff_orcid = curator_orcid or orig_orcid
            mutated_rows = 0

            with conn:
                if act_u in {"DETERMINATION_APPROVE", "DETERMINATION_REASSIGN", "MARK_HYBRID"}:
                    prev_sp = ""
                    prev_tier = ""
                    if isinstance(prev_val, Mapping):
                        prev_sp = str(prev_val.get("species_standardized") or prev_val.get("scientificName") or "").strip()
                        prev_tier = str(prev_val.get("determiner_tier") or "").strip()
                    elif isinstance(prev_val, str):
                        prev_sp = prev_val.strip()
                    if prev_sp:
                        cur = conn.execute(
                            "UPDATE vouchers SET species_standardized = ?, determiner_tier = COALESCE(NULLIF(?, ''), determiner_tier) WHERE catalogNumber = ?;",
                            (prev_sp, prev_tier, str(cat)),
                        )
                        mutated_rows += int(cur.rowcount or 0)
                elif act_u in {"CALIBRATE_SCALE_2CLICK", "SCALE_RESCUE"}:
                    prev_ppm = prev_val.get("pixels_per_mm") if isinstance(prev_val, Mapping) else prev_val
                    if prev_ppm is not None and float(prev_ppm) > 0:
                        cur = conn.execute(
                            "UPDATE extracted_leaves SET pixels_per_mm = ? WHERE catalogNumber = ?;",
                            (float(prev_ppm), str(cat)),
                        )
                        mutated_rows += int(cur.rowcount or 0)
                elif act_u in {"MASK_QC_EXCLUDE", "MASK_QC_INCLUDE"}:
                    restore_pass = 1 if act_u == "MASK_QC_EXCLUDE" else 0
                    if isinstance(prev_val, Mapping) and "efa_qc_pass" in prev_val:
                        restore_pass = int(prev_val["efa_qc_pass"])
                    if ent_id is not None and str(ent_id).isdigit():
                        cur = conn.execute(
                            "UPDATE extracted_leaves SET efa_qc_pass = ?, qc_flag_reason = ? WHERE catalogNumber = ? AND plant_individual_id = ? AND leaf_id = ?;",
                            (restore_pass, "PASS" if restore_pass == 1 else "GUI_CURATOR_EXCLUDED", str(cat), int(pid or 0), int(ent_id)),
                        )
                        mutated_rows += int(cur.rowcount or 0)
                elif act_u == "ORGAN_ZONE_OVERRIDE" and isinstance(prev_val, Mapping):
                    prev_zone = str(prev_val.get("leaf_zone") or "").strip()
                    target_lid = ent_id or prev_val.get("organ_id")
                    if prev_zone and target_lid is not None and str(target_lid).isdigit():
                        cur = conn.execute(
                            "UPDATE extracted_leaves SET leaf_zone = ? WHERE catalogNumber = ? AND leaf_id = ?;",
                            (prev_zone, str(cat), int(target_lid)),
                        )
                        mutated_rows += int(cur.rowcount or 0)
                elif act_u == "SAVE_2D_LANDMARKS":
                    cur = conn.execute(
                        "UPDATE tabular_organ_measurements SET qc_status = 'UNDONE' WHERE catalogNumber = ? AND measurement_method = 'gui_lightbox_2d_clicker';",
                        (str(cat),),
                    )
                    mutated_rows += int(cur.rowcount or 0)
                elif act_u == "SAVE_BENCH_TRAITS":
                    cur = conn.execute(
                        "UPDATE tabular_organ_measurements SET qc_status = 'UNDONE' WHERE catalogNumber = ? AND measurement_method = 'gui_bench_drawer';",
                        (str(cat),),
                    )
                    mutated_rows += int(cur.rowcount or 0)

            undo_id = append_curatorial_action(
                conn,
                catalog_number=str(cat),
                action_type="UNDO_ACTION",
                curator_name=eff_curator,
                plant_individual_id=int(pid or 0),
                target_entity_id=str(ent_id) if ent_id is not None else None,
                previous_value=new_val,
                new_value={"reverted_action_id": int(aid), "reverted_action_type": act_u, "restored_value": prev_val},
                curator_orcid=eff_orcid,
                rationale=f"Atomic undo of action #{aid} ({act_u})",
                client_mode="gui",
            )
            return {
                "undone": True,
                "undo_action_id": undo_id,
                "reverted_action_id": int(aid),
                "reverted_action_type": act_u,
                "catalogNumber": str(cat),
                "mutated_rows": mutated_rows,
                "restored_value": prev_val,
                "recorded_at_utc": _utc_now_iso(),
            }
        finally:
            conn.close()

    return _retry_sqlite_write(_tx)
