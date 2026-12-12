#!/usr/bin/env python3
"""Distribution-calibrated complex neighbor selection for Stage 2 `[Auto-Neighbors]`.

Calibrates cross-taxon affinity thresholds dynamically above the genus-wide
phylogenetic background floor (`max(0.35, row_median + 1.5 * row_mad)`),
excludes open-query `Packera sp. nov.` placeholder rows from bridging unrelated
complexes, and caps outgroup anchors to `max_auto_neighbors` (default 5) with a
`min_singleton_sisters` (default 2) fallback for singleton complexes.
"""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import statistics
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Set

import pandas as pd

from plantmatics.harvest.intake.harvester import standardize_packera_taxon
from plantmatics.harvest.curation.step01_novel_query_utils import NOVEL_SPECIES_LABEL


def _is_valid_congener(taxon: object, focal_taxon: str, exclude_set: Set[str]) -> bool:
    if not isinstance(taxon, str):
        return False
    t = taxon.strip()
    return (
        bool(t)
        and t.startswith("Packera ")
        and t != focal_taxon
        and t != NOVEL_SPECIES_LABEL
        and t not in exclude_set
    )


def _extract_confusion_partners(
    focal_std: str,
    excl: Set[str],
    *,
    reassignment_ledger: Optional[Path] = None,
    triage_files: Sequence[Path] = (),
    min_reassignments: int = 2,
    standardize_fn: Callable[[str], Optional[str]] = standardize_packera_taxon,
) -> Dict[str, int]:
    """Count bidirectional Phase A misidentification pairs exchanging >= min_reassignments with focal_std."""
    pair_counts: Dict[str, int] = {}
    seen_cats: Set[str] = set()
    if reassignment_ledger is not None and reassignment_ledger.is_file() and reassignment_ledger.stat().st_size > 0:
        try:
            with open(reassignment_ledger, "r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    st = str(row.get("ledger_status") or "").strip()
                    if st in {"Rejected_Cycle_or_OSR", "Rejected_Low_BF_or_Morph_Confirm"}:
                        continue
                    cat_u = str(row.get("catalogNumber") or "").strip().upper()
                    orig = standardize_fn(str(row.get("original_portal_taxon") or row.get("source_taxon") or "").strip()) or ""
                    rec = standardize_fn(str(row.get("recommended_determination") or row.get("target_taxon") or "").strip()) or ""
                    if not orig or not rec or orig == rec:
                        continue
                    other = rec if orig == focal_std else (orig if rec == focal_std else "")
                    if other and _is_valid_congener(other, focal_std, excl):
                        if cat_u:
                            if cat_u in seen_cats:
                                continue
                            seen_cats.add(cat_u)
                        pair_counts[other] = pair_counts.get(other, 0) + 1
        except Exception:
            pass
    for tf in triage_files:
        if tf is None or not tf.is_file() or tf.stat().st_size == 0:
            continue
        try:
            with open(tf, "r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    if str(row.get("taxonomic_treatment_subtype") or "").strip() != "Misidentification_Reassign":
                        continue
                    cat_u = str(row.get("catalogNumber") or "").strip().upper()
                    orig = standardize_fn(str(row.get("original_portal_taxon") or row.get("species_standardized") or "").strip()) or ""
                    rec = standardize_fn(str(row.get("recommended_determination") or "").strip()) or ""
                    if not orig or not rec or orig == rec:
                        continue
                    other = rec if orig == focal_std else (orig if rec == focal_std else "")
                    if other and _is_valid_congener(other, focal_std, excl):
                        if cat_u and cat_u in seen_cats:
                            continue
                        if cat_u:
                            seen_cats.add(cat_u)
                        pair_counts[other] = pair_counts.get(other, 0) + 1
        except Exception:
            pass
    thr = max(1, int(min_reassignments))
    return {tx: cnt for tx, cnt in pair_counts.items() if cnt >= thr}


def select_calibrated_complex_neighbors(
    focal_taxon: str,
    *,
    aff_file: Optional[Path] = None,
    comp_file: Optional[Path] = None,
    neigh_file: Optional[Path] = None,
    reassignment_ledger: Optional[Path] = None,
    triage_files: Sequence[Path] = (),
    min_confusion_reassignments: int = 2,
    min_affinity_val: float = 0.03,
    exclude_taxa: Iterable[str] = (),
    max_auto_neighbors: int = 6,
    min_singleton_sisters: int = 2,
    standardize_fn: Callable[[str], Optional[str]] = standardize_packera_taxon,
) -> List[str]:
    """Return bounded, distribution-calibrated sister/complex neighbors for `focal_taxon`."""
    focal_std = standardize_fn(focal_taxon) or focal_taxon.strip()
    excl: Set[str] = {standardize_fn(x) or str(x).strip() for x in exclude_taxa if str(x).strip()}
    cap = max(1, int(max_auto_neighbors))
    min_sis = max(1, min(cap, int(min_singleton_sisters)))

    pure_morph_mode = os.environ.get("PLANTMATICS_STAGE2_PURE_MORPH_NEIGHBORS", "1").strip().lower() not in {"0", "false", "no"}
    eff_aff_file = aff_file
    use_morph_sibling = False
    if pure_morph_mode and aff_file is not None:
        morph_sibling = aff_file.with_name("pairwise_morphometric_affinity_matrix.csv")
        if morph_sibling.is_file() and morph_sibling.stat().st_size > 0:
            eff_aff_file = morph_sibling
            use_morph_sibling = True

    aff_scores: Dict[str, float] = {}
    if eff_aff_file is not None and eff_aff_file.is_file() and eff_aff_file.stat().st_size > 0:
        try:
            adf = pd.read_csv(eff_aff_file, low_memory=False)
            sp_col = "species_standardized" if "species_standardized" in adf.columns else ("taxon" if "taxon" in adf.columns else None)
            if sp_col is not None:
                adf["taxon_std"] = adf[sp_col].apply(lambda v: standardize_fn(str(v)) if pd.notna(v) else None)
                frow = adf[adf["taxon_std"] == focal_std]
                if not frow.empty:
                    for col in adf.columns:
                        if col in ("species_standardized", "taxon", "taxon_std"):
                            continue
                        col_std = standardize_fn(str(col))
                        if not _is_valid_congener(col_std, focal_std, excl):
                            continue
                        try:
                            val = float(frow[col].iloc[0])
                        except (TypeError, ValueError):
                            continue
                        if math.isfinite(val):
                            aff_scores[str(col_std)] = max(aff_scores.get(str(col_std), -1.0), val)
        except Exception:
            aff_scores = {}

    row_med = statistics.median(aff_scores.values()) if aff_scores else 0.0
    row_mad = statistics.median(abs(v - row_med) for v in aff_scores.values()) if len(aff_scores) >= 2 else 0.0
    dyn_thresh = max(0.35, float(min_affinity_val), row_med + 1.5 * row_mad)
    peer_floor = max(0.15 if use_morph_sibling else 0.25, float(min_affinity_val), row_med)

    confusion_partners = _extract_confusion_partners(
        focal_std,
        excl,
        reassignment_ledger=reassignment_ledger,
        triage_files=triage_files,
        min_reassignments=min_confusion_reassignments,
        standardize_fn=standardize_fn,
    )

    complex_peers: List[str] = []
    if comp_file is not None and comp_file.is_file() and comp_file.stat().st_size > 0:
        try:
            cdf = pd.read_csv(comp_file, low_memory=False)
            sp_col = "species_standardized" if "species_standardized" in cdf.columns else ("taxon" if "taxon" in cdf.columns else None)
            cid_col = "consensus_complex_id" if "consensus_complex_id" in cdf.columns else ("leiden_complex_id" if "leiden_complex_id" in cdf.columns else None)
            has_sil = "silhouette_width" in cdf.columns
            if sp_col is not None and cid_col is not None:
                cdf["taxon_std"] = cdf[sp_col].apply(lambda v: standardize_fn(str(v)) if pd.notna(v) else None)
                cdf = cdf[cdf["taxon_std"] != NOVEL_SPECIES_LABEL]
                frows = cdf[cdf["taxon_std"] == focal_std]
                f_sil_ok = True
                if has_sil and not frows.empty and pd.notna(frows["silhouette_width"].iloc[0]):
                    try:
                        f_sil_ok = float(frows["silhouette_width"].iloc[0]) >= 0.0
                    except (TypeError, ValueError):
                        f_sil_ok = True
                if f_sil_ok and not frows.empty and pd.notna(frows[cid_col].iloc[0]):
                    fcid = frows[cid_col].iloc[0]
                    peer_df = cdf[(cdf[cid_col] == fcid) & (cdf["taxon_std"] != focal_std)]
                    if has_sil:
                        sil_num = pd.to_numeric(peer_df["silhouette_width"], errors="coerce")
                        peer_df = peer_df[sil_num.isna() | (sil_num >= 0.0)]
                    for p_tx in peer_df["taxon_std"].tolist():
                        if _is_valid_congener(p_tx, focal_std, excl):
                            if (not aff_scores) or (aff_scores.get(str(p_tx), 0.0) >= peer_floor):
                                complex_peers.append(str(p_tx))
        except Exception:
            complex_peers = []

    strong_aff = [tx for tx, sc in aff_scores.items() if sc >= dyn_thresh]
    merged_set = set(confusion_partners.keys()) | set(complex_peers) | set(strong_aff)

    if merged_set:
        ranked = sorted(
            merged_set,
            key=lambda tx: (
                0 if tx in confusion_partners else (1 if tx in complex_peers else 2),
                -confusion_partners.get(tx, 0),
                -aff_scores.get(tx, 0.0),
                tx,
            ),
        )
        chosen = ranked[:cap]
    else:
        chosen = []

    if len(chosen) < min_sis and aff_scores:
        fallback_floor = max(0.15, float(min_affinity_val))
        extras = [
            tx for tx, sc in sorted(aff_scores.items(), key=lambda kv: (-kv[1], kv[0]))
            if tx not in chosen and sc >= fallback_floor
        ]
        chosen.extend(extras[: max(0, min_sis - len(chosen))])

    if not chosen and neigh_file is not None and neigh_file.is_file() and neigh_file.stat().st_size > 0:
        for line in neigh_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            tx = standardize_fn(line.strip()) if line.strip() else None
            if _is_valid_congener(tx, focal_std, excl) and str(tx) not in chosen:
                chosen.append(str(tx))
                if len(chosen) >= cap:
                    break

    return chosen[:cap]


__all__ = ("select_calibrated_complex_neighbors",)
