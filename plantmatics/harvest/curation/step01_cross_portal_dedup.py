"""4-layer cross-portal deduplication, metadata fusion, and exsiccatae mirror rescue engine."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.harvest.connectors.connector_base import clean_str
from plantmatics.harvest.intake.step01_global_media_resolver import build_candidate_image_urls, optimize_global_herbarium_image_url

_NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")


def _norm_token(val: Any) -> str:
    return _NON_ALNUM_RE.sub("", clean_str(val).lower())


def _collector_surname(recorded_by: Any) -> str:
    s = clean_str(recorded_by)
    if not s:
        return ""
    first_agent = re.split(r"[;|&]", s, maxsplit=1)[0].strip()
    if "," in first_agent:
        return _norm_token(first_agent.split(",", 1)[0])
    toks = [t for t in re.findall(r"[A-Za-zÀ-ÿ-]+", first_agent) if len(t) > 1]
    return _norm_token(toks[-1]) if toks else ""


def _media_quality_score(url: str) -> float:
    low = clean_str(url).lower()
    if not low.startswith(("http://", "https://")):
        return -1000.0
    score = 0.0
    if "/full/max/" in low or "/full/full/" in low:
        score += 120.0
    if any(k in low for k in ("/orig/", "_lg", "large", "fullsize", "original", "master", "hires")):
        score += 90.0
    if any(k in low for k in ("iiif", "mediaphoto.mnhn", "medialib.naturalis", "images.ala.org.au")):
        score += 40.0
    if any(k in low for k in ("thumb", "_tn", "_sm", "preview", "icon")):
        score -= 150.0
    return score


def _extract_urls(rec: Mapping[str, Any]) -> List[str]:
    urls: List[str] = []
    for m in rec.get("media") or ():
        if isinstance(m, Mapping):
            u = clean_str(m.get("identifier") or m.get("url"))
            if u.startswith(("http://", "https://")):
                urls.append(u)
        elif isinstance(m, str) and m.startswith(("http://", "https://")):
            urls.append(m)
    single = clean_str(rec.get("_image_url"))
    if single.startswith(("http://", "https://")):
        urls.append(single)
    return build_candidate_image_urls(urls)


def _merge_two_records(base: Dict[str, Any], incoming: Mapping[str, Any]) -> Dict[str, Any]:
    """Fuse richest metadata and ordered backup image URLs across overlapping portal hits."""
    sources: List[str] = list(base.get("_harvest_sources") or [])
    for src in (incoming.get("data_source"), incoming.get("_portal_label"), incoming.get("_portal_id")):
        cs = clean_str(src)
        if cs and cs not in sources:
            sources.append(cs)
            break
    base["_harvest_sources"] = sources

    # Prefer unredacted GPS coordinates when base lacks coordinates
    if (base.get("decimalLatitude") is None or base.get("decimalLongitude") is None) and (
        incoming.get("decimalLatitude") is not None and incoming.get("decimalLongitude") is not None
    ):
        base["decimalLatitude"] = incoming["decimalLatitude"]
        base["decimalLongitude"] = incoming["decimalLongitude"]
        if incoming.get("coordinateUncertaintyInMeters") is not None:
            base["coordinateUncertaintyInMeters"] = incoming["coordinateUncertaintyInMeters"]

    # Fill missing rich curation fields from secondary portal copy
    for fld in (
        "persistent_specimen_pid", "occurrenceID", "typeStatus", "recordedBy", "recordNumber",
        "identifiedBy", "dateIdentified", "verbatimIdentificationHistory", "country",
        "countryCode", "stateProvince", "county", "locality", "habitat", "eventDate",
        "year", "month", "day", "iiif_manifest_url", "acceptedScientificName",
    ):
        cur_v = base.get(fld)
        inc_v = incoming.get(fld)
        if (cur_v is None or cur_v == "") and inc_v not in (None, ""):
            base[fld] = inc_v
        elif fld in {"locality", "verbatimIdentificationHistory"} and isinstance(inc_v, str) and isinstance(cur_v, str) and len(inc_v) > len(cur_v):
            base[fld] = inc_v

    if int(incoming.get("is_sensitive_locality") or 0) > 0:
        base["is_sensitive_locality"] = 1

    # Merge media URLs and rank best resolution first, keeping mirrors as fallback rescue chain
    combined_urls = build_candidate_image_urls(_extract_urls(base) + _extract_urls(incoming))
    combined_urls.sort(key=_media_quality_score, reverse=True)
    base["media"] = [{"type": "StillImage", "identifier": u} for u in combined_urls]
    base["_fallback_media_urls"] = combined_urls[1:]
    base["_image_url"] = combined_urls[0] if combined_urls else ""
    return base


def fuse_cross_portal_records(records: Sequence[Mapping[str, Any]]) -> Tuple[List[Dict[str, Any]], Dict[str, int]]:
    """Run deterministic 3-layer pre-download deduplication (PID -> Inst+Catalog -> Exsiccatae)."""
    fused_by_id: List[Dict[str, Any]] = []
    pid_index: Dict[str, int] = {}
    inst_cat_index: Dict[Tuple[str, str], int] = {}
    stats = {"input_records": len(records), "merged_by_pid": 0, "merged_by_catalog": 0, "exsiccatae_groups": 0}

    for raw in records:
        rec = dict(raw)
        init_src = clean_str(rec.get("data_source") or rec.get("_portal_label") or rec.get("_portal_id") or "Unknown")
        rec["_harvest_sources"] = [init_src] if init_src else []
        urls = build_candidate_image_urls(_extract_urls(rec))
        urls.sort(key=_media_quality_score, reverse=True)
        rec["media"] = [{"type": "StillImage", "identifier": u} for u in urls]
        rec["_image_url"] = urls[0] if urls else ""
        rec["_fallback_media_urls"] = urls[1:]

        pid_key = clean_str(rec.get("persistent_specimen_pid") or rec.get("occurrenceID")).lower()
        inst_tok = _norm_token(rec.get("institutionCode"))
        cat_tok = _norm_token(rec.get("catalogNumber"))
        ic_key = (inst_tok, cat_tok) if (inst_tok and cat_tok) else None

        hit_idx: Optional[int] = None
        if pid_key and pid_key in pid_index:
            hit_idx = pid_index[pid_key]
            stats["merged_by_pid"] += 1
        elif ic_key and ic_key in inst_cat_index:
            hit_idx = inst_cat_index[ic_key]
            stats["merged_by_catalog"] += 1

        if hit_idx is not None:
            _merge_two_records(fused_by_id[hit_idx], rec)
            if pid_key:
                pid_index[pid_key] = hit_idx
            if ic_key:
                inst_cat_index[ic_key] = hit_idx
        else:
            new_idx = len(fused_by_id)
            fused_by_id.append(rec)
            if pid_key:
                pid_index[pid_key] = new_idx
            if ic_key:
                inst_cat_index[ic_key] = new_idx

    # Layer 3: Exsiccatae duplicate grouping across distinct herbaria
    exs_groups: Dict[str, List[int]] = {}
    for idx, rec in enumerate(fused_by_id):
        surv = _collector_surname(rec.get("recordedBy"))
        rnum = _norm_token(rec.get("recordNumber"))
        yr = clean_str(rec.get("year"))
        if surv and rnum and rnum not in {"sn", "unnumbered"}:
            ekey = f"{surv}|{rnum}|{yr}" if yr else f"{surv}|{rnum}"
            rec["exsiccatae_key"] = ekey
            exs_groups.setdefault(ekey, []).append(idx)
        else:
            rec["exsiccatae_key"] = ""
        rec["is_primary_duplicate"] = True
        rec["duplicate_count"] = 1
        rec["harvest_sources_json"] = json.dumps(sorted(set(rec.get("_harvest_sources") or ())))

    for ekey, idxs in exs_groups.items():
        if len(idxs) <= 1:
            continue
        stats["exsiccatae_groups"] += 1
        # Rank highest-resolution image + type status as primary duplicate
        ranked = sorted(
            idxs,
            key=lambda i: (
                1 if clean_str(fused_by_id[i].get("typeStatus")) else 0,
                _media_quality_score(fused_by_id[i].get("_image_url", "")),
                1 if fused_by_id[i].get("decimalLatitude") is not None else 0,
                -i,
            ),
            reverse=True,
        )
        primary_i = ranked[0]
        backup_urls: List[str] = list(fused_by_id[primary_i].get("_fallback_media_urls") or [])
        for rank_pos, i in enumerate(ranked):
            fused_by_id[i]["duplicate_count"] = len(idxs)
            fused_by_id[i]["is_primary_duplicate"] = rank_pos == 0
            if rank_pos > 0 and fused_by_id[i].get("_image_url"):
                backup_urls.append(optimize_global_herbarium_image_url(fused_by_id[i]["_image_url"]))
        fused_by_id[primary_i]["_fallback_media_urls"] = build_candidate_image_urls(backup_urls)

    stats["unique_vouchers"] = len(fused_by_id)
    return fused_by_id, stats


def dedup_by_image_sha256(records: Sequence[Mapping[str, Any]], image_paths: Mapping[str, Path]) -> Tuple[List[Dict[str, Any]], int]:
    """Layer 4: post-download exact-byte SHA-256 deduplication across identical digital sheets."""
    kept: List[Dict[str, Any]] = []
    seen_hashes: Dict[str, int] = {}
    dropped = 0
    for rec in records:
        row = dict(rec)
        cat = clean_str(row.get("catalogNumber"))
        img_p = image_paths.get(cat)
        if img_p is not None and img_p.is_file():
            h = hashlib.sha256(img_p.read_bytes()).hexdigest()
            row["image_sha256"] = h
            if h in seen_hashes:
                _merge_two_records(kept[seen_hashes[h]], row)
                kept[seen_hashes[h]]["harvest_sources_json"] = json.dumps(
                    sorted(set(kept[seen_hashes[h]].get("_harvest_sources") or ()))
                )
                dropped += 1
                continue
            seen_hashes[h] = len(kept)
        kept.append(row)
    return kept, dropped
