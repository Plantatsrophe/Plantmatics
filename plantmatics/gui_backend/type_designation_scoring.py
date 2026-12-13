"""Candidate suitability scoring, gathering duplicate detection, and concept listing for GUI type designation."""

from __future__ import annotations

import csv
import math
from pathlib import Path
import re
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Set

from plantmatics.core.db.store.db import get_db_connection
from plantmatics.core.db.store.db_type_designations import (
    PUBLISHED_TYPE_STATUSES,
    UNPUBLISHED_TYPE_STATUSES,
    format_type_designation_taxon_label,
    list_active_type_designations,
)
from plantmatics.gui_backend.curation_service import assert_physical_voucher_record
from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import format_icn_slip_determination_label


def _nz(val: Any) -> str:
    s = str(val if val is not None else "").strip()
    return "" if s.upper() in {"NA", "NAN", "NONE", "NULL"} else s


def _to_float_opt(val: Any) -> Optional[float]:
    try:
        fv = float(val)
        return fv if math.isfinite(fv) else None
    except (TypeError, ValueError):
        return None


def _is_truthy(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)):
        return math.isfinite(float(val)) and float(val) != 0.0
    return _nz(val).lower() in {"1", "true", "t", "yes", "y"}


def _parse_set(val: Any) -> List[str]:
    s = _nz(val)
    if not s:
        return []
    return list(dict.fromkeys(tok.strip() for tok in re.split(r"[;|,]+", s) if tok.strip()))


def read_csv_rows(path: Path) -> List[Dict[str, Any]]:
    if not path.is_file() or path.stat().st_size <= 4:
        return []
    with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def _norm_gathering_key(rec: Mapping[str, Any]) -> str:
    cat = _nz(rec.get("catalogNumber")).lower()
    exs = _nz(rec.get("exsiccatae_key")).lower()
    if exs and exs != cat:
        return f"exs:{exs}"
    rb = re.sub(r"[^a-z]+", "", _nz(rec.get("recordedBy")).lower())
    rn = re.sub(r"[^a-z0-9]+", "", _nz(rec.get("recordNumber")).lower())
    if rb in {"", "scoll", "unknown", "anonymous", "na"} or rn in {"", "sn", "none", "unknown", "na"}:
        return ""
    return f"cr:{rb}:{rn}"


def resolve_latest_followup_dir(
    workspace_root: Path,
    followup_dir: Optional[str] = None,
    study_dir: Optional[Path] = None,
) -> Optional[Path]:
    """Locate an explicit or latest Stage 9 followup directory inside the study or workspace."""
    if followup_dir:
        cand = Path(followup_dir).resolve()
        return cand if cand.is_dir() else None
    roots: List[Path] = []
    if study_dir is not None and Path(study_dir).is_dir():
        roots.append(Path(study_dir) / "runs")
        roots.append(Path(study_dir))
    roots.append(Path(workspace_root).resolve() / "runs")
    for r in roots:
        if not r.is_dir():
            continue
        cands = sorted(r.rglob("followup_recruitment_manifest.json"), key=lambda p: p.stat().st_mtime, reverse=True)
        if cands:
            return cands[0].parent
    return None


def load_study_voucher_rows(db_path: Path) -> List[Dict[str, Any]]:
    """Load study SQLite vouchers joined with lightweight morphometric calibration columns."""
    if not db_path.is_file():
        return []
    conn = get_db_connection(db_path, init_schema=True)
    try:
        tbls = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table';").fetchall()}
        if "vouchers" not in tbls:
            return []
        cur = conn.execute("SELECT * FROM vouchers ORDER BY catalogNumber ASC;")
        cols = [d[0] for d in cur.description]
        rows = [dict(zip(cols, r)) for r in cur.fetchall()]
        morph_by_cat: Dict[str, Dict[str, Any]] = {}
        if "otu_morphometrics" in tbls:
            try:
                mc = conn.execute("SELECT catalogNumber, plant_individual_id, PC1, capitula_count, pixels_per_mm FROM otu_morphometrics;")
                mcols = [d[0] for d in mc.description]
                for mr in mc.fetchall():
                    md = dict(zip(mcols, mr))
                    c_k = _nz(md.get("catalogNumber"))
                    if c_k and c_k not in morph_by_cat:
                        morph_by_cat[c_k] = md
            except sqlite3.OperationalError:
                pass
        for row in rows:
            c_k = _nz(row.get("catalogNumber"))
            if c_k in morph_by_cat:
                for k, v in morph_by_cat[c_k].items():
                    if k not in row or row[k] in (None, ""):
                        row[k] = v
        return rows
    finally:
        conn.close()


def list_typification_concepts(
    *,
    db_path: Path,
    workspace_root: Path,
    followup_dir: Optional[str] = None,
    study_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """List all novel, untypified promoted, and untypified accepted taxa merged with active type designations."""
    fup_d = resolve_latest_followup_dir(workspace_root, followup_dir=followup_dir, study_dir=study_dir)
    conn = get_db_connection(db_path, init_schema=True)
    try:
        active_desigs = list_active_type_designations(conn)
    finally:
        conn.close()

    by_cid: Dict[str, List[Dict[str, Any]]] = {}
    for d in active_desigs:
        by_cid.setdefault(str(d["concept_id"]), []).append(d)

    concepts: Dict[str, Dict[str, Any]] = {}
    iucn_by_cid: Dict[str, Dict[str, Any]] = {}
    if fup_d is not None:
        for ir in read_csv_rows(fup_d / "Delimited_Taxa_Range_and_IUCN_Summary.csv"):
            cid = _nz(ir.get("concept_id"))
            if cid:
                iucn_by_cid[cid] = ir
        for cr in read_csv_rows(fup_d / "_inputs" / "delimited_concepts_registry.csv"):
            cid = _nz(cr.get("concept_id"))
            if not cid:
                continue
            is_pub = _is_truthy(cr.get("is_published_name"))
            irow = iucn_by_cid.get(cid, {})
            concepts[cid] = {
                "concept_id": cid,
                "source_stage": _nz(cr.get("source_stage")) or "Phase_C2_Novel",
                "target_taxon_label": _nz(cr.get("target_taxon_label")) or cid,
                "formal_or_provisional_name": _nz(cr.get("formal_or_provisional_name")) or format_icn_slip_determination_label(cr),
                "parent_species": _nz(cr.get("parent_species")),
                "taxonomic_verdict": _nz(cr.get("taxonomic_verdict")),
                "is_published_name": is_pub,
                "anchor_catalog_numbers": _parse_set(cr.get("anchor_catalog_numbers")),
                "existing_type_catalog_numbers": _parse_set(cr.get("type_catalog_numbers")),
                "iucn_preliminary_category": _nz(irow.get("iucn_preliminary_category")) or "DD",
                "natureserve_g_rank_est": _nz(irow.get("natureserve_g_rank_est")) or "GU",
                "requires_locality_redaction": _is_truthy(irow.get("requires_locality_redaction")),
            }

    v_rows = load_study_voucher_rows(db_path)
    sp_groups: Dict[str, List[Dict[str, Any]]] = {}
    for vr in v_rows:
        sp = _nz(vr.get("species_standardized") or vr.get("scientificName"))
        if not sp or sp.lower() in {"packera sp. nov.", "unassigned", "unknown"}:
            continue
        sp_groups.setdefault(sp, []).append(vr)
    for sp, grp in sorted(sp_groups.items()):
        has_existing_t = any(
            _nz(r.get("type_status")).lower() not in {"", "none", "not a type", "false", "0"}
            or _nz(r.get("determiner_tier")) == "Tier_0_Type"
            for r in grp
        )
        cid_sp = f"accepted__{re.sub(r'[^a-z0-9]+', '_', sp.lower()).strip('_')}"
        if not has_existing_t or cid_sp in by_cid:
            concepts.setdefault(cid_sp, {
                "concept_id": cid_sp,
                "source_stage": "Accepted_Species_Untypified",
                "target_taxon_label": sp,
                "formal_or_provisional_name": sp,
                "parent_species": sp,
                "taxonomic_verdict": "Accepted_Taxon_Needs_Type_Link",
                "is_published_name": True,
                "anchor_catalog_numbers": [_nz(r.get("catalogNumber")) for r in grp if _nz(r.get("catalogNumber"))],
                "existing_type_catalog_numbers": [],
                "iucn_preliminary_category": "DD",
                "natureserve_g_rank_est": "GU",
                "requires_locality_redaction": False,
            })

    for cid, dlist in by_cid.items():
        if cid not in concepts and dlist:
            d0 = dlist[0]
            concepts[cid] = {
                "concept_id": cid,
                "source_stage": str(d0["source_stage"]),
                "target_taxon_label": str(d0["target_taxon_label"]),
                "formal_or_provisional_name": str(d0["display_taxon_label"]),
                "parent_species": _nz(d0.get("parent_species")),
                "taxonomic_verdict": "User_Designated_Type",
                "is_published_name": bool(d0["is_published_name"]),
                "anchor_catalog_numbers": [str(x["catalogNumber"]) for x in dlist],
                "existing_type_catalog_numbers": [],
                "iucn_preliminary_category": "DD",
                "natureserve_g_rank_est": "GU",
                "requires_locality_redaction": False,
            }

    out_concepts: List[Dict[str, Any]] = []
    for cid in sorted(concepts):
        c = dict(concepts[cid])
        dlist = by_cid.get(cid, [])
        prim = next((d for d in dlist if d["is_primary_type"]), None)
        eff_pub = bool(prim["effectively_published"]) if prim else False
        working = _nz(prim.get("working_taxon_name")) if prim else ""
        auth = _nz(prim.get("proposed_authorship")) if prim else ""
        disp_lbl = format_type_designation_taxon_label({
            "working_taxon_name": working,
            "proposed_authorship": auth,
            "formal_or_provisional_name": c["formal_or_provisional_name"],
            "target_taxon_label": c["target_taxon_label"],
            "is_published_name": c["is_published_name"],
            "effectively_published": eff_pub,
        })
        has_type = bool(prim is not None or c["existing_type_catalog_numbers"])
        c.update({
            "display_taxon_label": disp_lbl,
            "working_taxon_name": working,
            "proposed_authorship": auth,
            "effectively_published": eff_pub,
            "needs_type": not has_type,
            "primary_designation": prim,
            "designations": dlist,
            "allowed_type_statuses": list(PUBLISHED_TYPE_STATUSES if c["is_published_name"] else UNPUBLISHED_TYPE_STATUSES),
        })
        out_concepts.append(c)

    out_concepts.sort(key=lambda x: (not x["needs_type"], x["is_published_name"], x["display_taxon_label"].lower()))
    return {
        "followup_dir": str(fup_d) if fup_d else None,
        "n_concepts": len(out_concepts),
        "n_untypified": sum(1 for x in out_concepts if x["needs_type"]),
        "concepts": out_concepts,
        "active_designations": active_desigs,
    }


def score_type_candidates(
    *,
    db_path: Path,
    workspace_root: Path,
    concept_id: str,
    followup_dir: Optional[str] = None,
    study_dir: Optional[Path] = None,
    include_all_study_vouchers: bool = False,
    search_query: str = "",
    exact_catalog_number: Optional[str] = None,
    max_results: Optional[int] = 250,
) -> Dict[str, Any]:
    """Rank eligible physical vouchers (0-100 suitability) and detect duplicate Isotype gatherings."""
    listing = list_typification_concepts(db_path=db_path, workspace_root=workspace_root, followup_dir=followup_dir, study_dir=study_dir)
    concept = next((c for c in listing["concepts"] if c["concept_id"] == concept_id), None)
    fup_d = Path(listing["followup_dir"]) if listing["followup_dir"] else None

    pool_by_cat: Dict[str, Dict[str, Any]] = {}
    ramets_by_cat: Dict[str, Set[int]] = {}
    mixed_cats: Set[str] = set()
    concept_cats: Set[str] = set(concept["anchor_catalog_numbers"]) if concept else set()

    if fup_d is not None:
        for qr in read_csv_rows(fup_d / "Delimited_Taxa_Annotation_Queue.csv"):
            if _nz(qr.get("concept_id")) == concept_id and _nz(qr.get("annotation_tier")) == "High_Confidence_Annotation_Reassign":
                c_num = _nz(qr.get("catalogNumber"))
                if c_num:
                    concept_cats.add(c_num)
                    if _nz(qr.get("multiramet_sheet_status")) == "Mixed_Mount_Partial_Annotation":
                        mixed_cats.add(c_num)
        for mr in read_csv_rows(fup_d / "_inputs" / "master_for_recruitment.csv"):
            c_num = _nz(mr.get("catalogNumber"))
            if not c_num:
                continue
            ramets_by_cat.setdefault(c_num, set()).add(int(_to_float_opt(mr.get("plant_individual_id")) or 0))
            if c_num not in pool_by_cat:
                pool_by_cat[c_num] = dict(mr)

    for vr in load_study_voucher_rows(db_path):
        c_num = _nz(vr.get("catalogNumber"))
        if not c_num:
            continue
        ramets_by_cat.setdefault(c_num, set()).add(int(_to_float_opt(vr.get("plant_individual_id")) or 0))
        if c_num not in pool_by_cat:
            pool_by_cat[c_num] = dict(vr)
        else:
            for k, v in vr.items():
                if not _nz(pool_by_cat[c_num].get(k)) and _nz(v):
                    pool_by_cat[c_num][k] = v

    by_gathering: Dict[str, List[Dict[str, Any]]] = {}
    for rec in pool_by_cat.values():
        gk = _norm_gathering_key(rec)
        if gk:
            by_gathering.setdefault(gk, []).append(rec)

    exact_c = _nz(exact_catalog_number)
    if exact_c:
        use_cats = [exact_c] if exact_c in pool_by_cat else []
    elif include_all_study_vouchers or not concept_cats:
        use_cats = sorted(pool_by_cat)
    else:
        use_cats = sorted(c for c in concept_cats if c in pool_by_cat)

    q_low = _nz(search_query).lower()
    scored: List[Dict[str, Any]] = []
    for c_num in use_cats:
        rec = pool_by_cat[c_num]
        try:
            assert_physical_voucher_record(rec)
        except ValueError:
            continue
        if q_low and not exact_c:
            hay = f"{c_num} {_nz(rec.get('institutionCode'))} {_nz(rec.get('species_standardized'))} {_nz(rec.get('recordedBy'))} {_nz(rec.get('county'))} {_nz(rec.get('stateProvince'))}".lower()
            if q_low not in hay:
                continue

        badges: List[str] = []
        warnings: List[str] = []
        score = 0
        is_fertile = _is_truthy(rec.get("is_verified_anthesis")) or (_to_float_opt(rec.get("capitula_count")) or 0.0) > 0.0 or (_to_float_opt(rec.get("n_anthesis")) or 0.0) > 0.0
        if is_fertile:
            score += 30
            badges.append("Fertile / Anthesis")
        else:
            warnings.append("Sterile or anthesis unverified")
        has_cal = _is_truthy(rec.get("is_calibrated_mm")) or (_to_float_opt(rec.get("pixels_per_mm")) or 0.0) > 0.0
        has_morph = _to_float_opt(rec.get("PC1")) is not None or _to_float_opt(rec.get("blade_length_mm")) is not None
        if has_cal and has_morph:
            score += 25
            badges.append("mm-Calibrated + Organ Traits")
        elif has_morph:
            score += 12
            badges.append("Organ Traits")
        if _nz(rec.get("geno_linkage_tier")) == "G1_Direct_Voucher" or (_to_float_opt(rec.get("n_genomic_samples_linked")) or 0.0) > 0.0:
            score += 20
            badges.append("G1 Sequenced")
        la, lo = _to_float_opt(rec.get("decimalLatitude")), _to_float_opt(rec.get("decimalLongitude"))
        if la is not None and lo is not None and not _is_truthy(rec.get("is_centroid_or_inst_coord")) and not (abs(la) < 1e-4 and abs(lo) < 1e-4):
            score += 15
            badges.append("Precise GPS")
        raw_pids = ramets_by_cat.get(c_num, {0})
        pos_pids = sorted(p for p in raw_pids if p > 0)
        ramet_ids = pos_pids if pos_pids else [0]
        is_multi = len(pos_pids) > 1 or c_num in mixed_cats
        if is_multi:
            score = max(0, score - 25)
            warnings.append("Multi-ramet or mixed mount (select explicit plant ID per ICN Art. 8.2)")
        else:
            score += 10
            badges.append("Single Mount")

        gk = _norm_gathering_key(rec)
        dups = [
            {
                "catalogNumber": _nz(d.get("catalogNumber")),
                "institutionCode": _nz(d.get("institutionCode")).upper() or "UNSPECIFIED",
                "plant_individual_id": int(_to_float_opt(d.get("plant_individual_id")) or 0),
                "recordedBy": _nz(d.get("recordedBy")),
                "recordNumber": _nz(d.get("recordNumber")),
                "eventDate": _nz(d.get("eventDate") or d.get("year")),
            }
            for d in by_gathering.get(gk, [])
            if _nz(d.get("catalogNumber")) and _nz(d.get("catalogNumber")) != c_num
        ]
        inst = _nz(rec.get("institutionCode")).upper()
        if not inst:
            warnings.append("Missing institutionCode (required by ICN Art. 40.7)")

        scored.append({
            "catalogNumber": c_num,
            "institutionCode": inst,
            "species_standardized": _nz(rec.get("species_standardized") or rec.get("scientificName")),
            "recordedBy": _nz(rec.get("recordedBy")),
            "recordNumber": _nz(rec.get("recordNumber")),
            "eventDate": _nz(rec.get("eventDate") or rec.get("year")),
            "stateProvince": _nz(rec.get("stateProvince")),
            "county": _nz(rec.get("county")),
            "locality": _nz(rec.get("locality")),
            "decimalLatitude": la,
            "decimalLongitude": lo,
            "is_concept_voucher": c_num in concept_cats,
            "suitability_score": int(min(100, max(0, score))),
            "suitability_badges": badges,
            "warnings": warnings,
            "is_multi_ramet": is_multi,
            "ramet_ids": ramet_ids,
            "duplicate_isotypes": dups,
        })

    scored.sort(key=lambda x: (-int(x["is_concept_voucher"]), -x["suitability_score"], x["catalogNumber"]))
    out_cands = scored[:max_results] if max_results is not None else scored
    return {"concept": concept, "n_candidates": len(scored), "candidates": out_cands}
