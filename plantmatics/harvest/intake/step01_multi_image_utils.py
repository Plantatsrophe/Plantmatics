"""Multi-image herbarium URL ranking, same-voucher alternate rescue, and supplemental scan caching."""

from __future__ import annotations

import asyncio
import hashlib
import re
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple
from urllib.parse import unquote, urlsplit

from plantmatics.harvest.intake.step01_herbarium_sheet_gate import score_media_item_herbarium_priority
from plantmatics.harvest.intake.step01_media_qc_cache import audit_voucher_images_parallel

_MAX_SUPPLEMENTAL_SCANS = 3
_RESCAN_SUFFIX_RE = re.compile(r"(?:^|[_-])0*[1-9]\d{0,2}[_-]\d+$")
_PART_INDEX_RE = re.compile(r"[_-](0*[1-9]\d{0,2})(?:[_-]\d{8,11})?(?:_lg)?$", re.IGNORECASE)
_PACKET_HINT_RE = re.compile(r"(?:packet|opened|sheet[_-]?[2-9]|part[_-]?[2-9]|verso|back)", re.IGNORECASE)


def extract_ranked_image_urls(
    media_list: Optional[List[Dict[str, Any]]],
    catalog_number: str = "",
    optimize_fn: Optional[Callable[[str], str]] = None,
) -> List[str]:
    """Score and rank all unique `StillImage` URLs on a Darwin Core record (herbarium scans first)."""
    if not media_list or not isinstance(media_list, list):
        return []
    scored: List[Tuple[float, int, str]] = []
    for idx, item in enumerate(media_list):
        if not isinstance(item, dict):
            continue
        m_type = str(item.get("type", ""))
        m_format = str(item.get("format", "")).lower()
        identifier = str(item.get("identifier", "")).strip()
        if not identifier or not identifier.startswith(("http://", "https://")):
            continue
        score = 0.0
        if m_type == "StillImage" or "image" in m_format:
            score += 50.0
        ident_lower = identifier.lower()
        if ident_lower.endswith((".jpg", ".jpeg", ".png", ".tif", ".tiff")):
            score += 20.0
        if any(h in ident_lower for h in ("_lg", "_large", "original", "/orig/", "/master/", "/highres/", "/full/", "hires", "high_res")):
            score += 100.0
        if "max" in ident_lower:
            score += 30.0
        if any(t in ident_lower for t in ("_tn", "_thumb", "thumbnail", "_sm", "_small", "preview", "icon", "mini")):
            score -= 150.0
        if "detailimages" in ident_lower:
            score -= 25.0
        if re.search(r"[?&]h=(?:[1-9]\d{0,2}|1\d{3}|2000)\b", ident_lower):
            score -= 10.0
        score += score_media_item_herbarium_priority(item, catalog_number=catalog_number)
        opt_u = optimize_fn(identifier) if optimize_fn is not None else identifier
        scored.append((score, -idx, opt_u))
    if not scored:
        return []
    scored.sort(key=lambda x: (x[0], x[1]), reverse=True)
    ranked: List[str] = []
    seen: Set[str] = set()
    for _, _, u in scored:
        if u and u not in seen:
            seen.add(u)
            ranked.append(u)
    return ranked


def _extract_scan_part_index(url: str, catalog_number: str = "") -> Optional[int]:
    """Return sequential scan part index (1, 2, 3...) when URL carries an explicit barcode part suffix."""
    fname = unquote(urlsplit(str(url or "")).path.rsplit("/", 1)[-1])
    stem = fname.rsplit(".", 1)[0] if "." in fname else fname
    if not stem:
        return None
    cat_alnum = re.sub(r"[^A-Za-z0-9]+", "", str(catalog_number or "")).upper()
    stem_alnum = re.sub(r"[^A-Za-z0-9]+", "", stem).upper()
    if len(cat_alnum) >= 5 and not stem_alnum.startswith(cat_alnum):
        return None
    # Strip trailing _lg and 8-11 digit Symbiota upload timestamps before inspecting suffix
    core = re.sub(r"(?:_lg|_large)$", "", stem, flags=re.IGNORECASE)
    core = re.sub(r"[_-]\d{8,11}$", "", core)
    # Reject re-scans of an already-numbered sheet (e.g. NCU00443457_01_2 -> suffix "_01_2")
    if cat_alnum:
        tail = re.sub(r"^[^A-Za-z0-9]*", "", core)
        # Find where catalogNumber ends in core
        m_cat = re.match(r"^" + r"[^A-Za-z0-9]*".join(re.escape(ch) for ch in cat_alnum) + r"(.*)$", tail, flags=re.IGNORECASE)
        if m_cat:
            rem = m_cat.group(1)
            if not rem:
                return None
            if _RESCAN_SUFFIX_RE.search(rem):
                return None
            m_part = re.fullmatch(r"[_-](0*[1-9]\d{0,2})", rem)
            if m_part:
                return int(m_part.group(1))
            return None
    m_gen = _PART_INDEX_RE.search(core)
    return int(m_gen.group(1)) if m_gen else None


def select_supplemental_multipart_urls(
    primary_url: str,
    candidate_urls: Sequence[str],
    catalog_number: str = "",
    max_supplemental: int = _MAX_SUPPLEMENTAL_SCANS,
) -> List[str]:
    """Select distinct multi-part herbarium scans (e.g. opened packets `_0002`, `_0003`) while ignoring mirrors/re-scans."""
    if not candidate_urls or len(candidate_urls) <= 1 or max_supplemental <= 0:
        return []
    prim_part = _extract_scan_part_index(primary_url, catalog_number=catalog_number)
    seen_parts: Set[int] = {prim_part} if prim_part is not None else set()
    selected: List[str] = []
    for u in candidate_urls:
        us = str(u or "").strip()
        if not us or us == primary_url:
            continue
        if score_media_item_herbarium_priority({"identifier": us}, catalog_number=catalog_number) < 0.0:
            continue
        part_i = _extract_scan_part_index(us, catalog_number=catalog_number)
        if part_i is not None and prim_part is not None and part_i not in seen_parts:
            seen_parts.add(part_i)
            selected.append(us)
        elif _PACKET_HINT_RE.search(us):
            selected.append(us)
        if len(selected) >= max_supplemental:
            break
    return selected


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def rescue_failed_primary_via_alternate_urls(
    harvester_self: Any,
    failed_items: List[Tuple[Any, Path]],
    valid_rows: List[Any],
    mp_values: List[float],
    stats: Dict[str, Any],
    qc_cache_path: Optional[Path] = None,
) -> Tuple[List[Tuple[Any, Path]], int]:
    """Try remaining `_candidate_image_urls[1:]` on failed primary vouchers before exsiccatae fallback."""
    import plantmatics.harvest.intake.harvester as _harv

    if not failed_items:
        return [], 0
    queues: List[Tuple[Any, Path, List[str]]] = []
    still_failed: List[Tuple[Any, Path]] = []
    for row, img_dest in failed_items:
        cands = row.get("_candidate_image_urls")
        cur_u = str(row.get("_image_url") or "").strip()
        alts = [str(u).strip() for u in (cands if isinstance(cands, (list, tuple)) else []) if str(u).strip() and str(u).strip() != cur_u]
        if alts:
            queues.append((row, img_dest, alts))
        else:
            still_failed.append((row, img_dest))
    if not queues:
        return still_failed, 0

    rescued_n = 0
    wave_idx = 0
    while queues:
        wave_idx += 1
        wave: List[Tuple[Any, Path, str, List[str]]] = []
        for row, dest, alts in queues:
            wave.append((row, dest, alts[0], alts[1:]))
        queues = []
        w_stats = asyncio.run(
            _harv.download_all_voucher_images(
                records_to_download=[(u, d) for _, d, u, _ in wave],
                concurrency_limit=max(1, int(harvester_self.concurrency or 1)),
                force=True,
                webp_quality=harvester_self.webp_quality,
                logger=harvester_self.logger,
            )
        )
        w_qc = audit_voucher_images_parallel(
            image_paths=[d for _, d, _, _ in wave],
            min_megapixels=harvester_self.min_megapixels,
            min_file_size_kb=harvester_self.min_file_size_kb,
            check_sharpness=harvester_self.check_sharpness,
            min_sharpness=harvester_self.min_sharpness,
            cache_path=qc_cache_path,
            logger=harvester_self.logger,
        )
        w_ok = 0
        for (row, dest, url_tried, rem_alts), (is_ok, qm) in zip(wave, w_qc):
            if is_ok:
                upd_row = row.copy()
                upd_row["_image_url"] = url_tried
                valid_rows.append(upd_row)
                if "megapixels" in qm:
                    mp_values.append(qm["megapixels"])
                rescued_n += 1
                w_ok += 1
            else:
                for cand_u in (dest, _harv.resolve_voucher_image_path(dest)):
                    if cand_u and cand_u.is_file():
                        try:
                            cand_u.unlink()
                        except Exception:
                            pass
                if rem_alts:
                    queues.append((row, dest, rem_alts))
                else:
                    still_failed.append((row, dest))
        if w_ok > 0:
            stats["success"] = int(stats.get("success", 0)) + min(w_ok, int(w_stats.get("success", 0)))
    if rescued_n > 0 and getattr(harvester_self, "logger", None):
        harvester_self.logger.info(
            f"Multi-Image Fallback Rescue: Recovered {rescued_n} voucher(s) via alternate specimen scan URLs across {wave_idx} wave(s)."
        )
    return still_failed, rescued_n


def download_supplemental_multipart_scans(
    harvester_self: Any,
    valid_rows: Sequence[Any],
    qc_cache_path: Optional[Path] = None,
) -> int:
    """Concurrently download & QC-validate supplemental multi-part scans (`{cat}__img2.webp`, `__img3.webp`)."""
    import plantmatics.harvest.intake.harvester as _harv

    tasks: List[Tuple[str, Path, Path]] = []
    for row in valid_rows:
        cands = row.get("_candidate_image_urls")
        if not isinstance(cands, (list, tuple)) or len(cands) <= 1:
            continue
        cat = str(row.get("catalogNumber") or "").strip()
        prim_u = str(row.get("_image_url") or "").strip()
        prim_p = harvester_self.workspace_dir / str(row.get("image_path") or "")
        supp_urls = select_supplemental_multipart_urls(prim_u, cands, catalog_number=cat)
        for idx, su in enumerate(supp_urls, 2):
            supp_dest = prim_p.with_name(f"{prim_p.stem}__img{idx}{prim_p.suffix or '.webp'}")
            tasks.append((su, supp_dest, prim_p))
    if not tasks:
        return 0
    asyncio.run(
        _harv.download_all_voucher_images(
            records_to_download=[(u, d) for u, d, _ in tasks],
            concurrency_limit=max(1, int(harvester_self.concurrency or 1)),
            force=harvester_self.force,
            webp_quality=harvester_self.webp_quality,
            logger=harvester_self.logger,
        )
    )
    qc_res = audit_voucher_images_parallel(
        image_paths=[d for _, d, _ in tasks],
        min_megapixels=harvester_self.min_megapixels,
        min_file_size_kb=harvester_self.min_file_size_kb,
        check_sharpness=harvester_self.check_sharpness,
        min_sharpness=harvester_self.min_sharpness,
        cache_path=qc_cache_path,
        logger=harvester_self.logger,
    )
    prim_hashes: Dict[Path, str] = {}
    kept = 0
    for (_su, supp_p, prim_p), (is_ok, _qm) in zip(tasks, qc_res):
        if not is_ok:
            if supp_p.is_file():
                try:
                    supp_p.unlink()
                except Exception:
                    pass
            continue
        if prim_p.is_file() and supp_p.is_file():
            try:
                ph = prim_hashes.setdefault(prim_p, _file_sha256(prim_p))
                if _file_sha256(supp_p) == ph:
                    supp_p.unlink()
                    continue
            except OSError:
                pass
        kept += 1
    if kept > 0 and getattr(harvester_self, "logger", None):
        harvester_self.logger.info(f"Supplemental Multi-Part Scans: Retained {kept} validated supplemental packet/sheet scan(s).")
    return kept


__all__ = [
    "extract_ranked_image_urls",
    "select_supplemental_multipart_urls",
    "rescue_failed_primary_via_alternate_urls",
    "download_supplemental_multipart_scans",
]
