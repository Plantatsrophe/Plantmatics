#!/usr/bin/env python3
"""Monograph-wide Phase C genomic sampling gap roadmap compilation across all Eastern NA Packera species."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

ROADMAP_COLS: Tuple[str, ...] = (
    "species_standardized", "candidate_lineage", "lineage_recommended_rank", "catalogNumber",
    "determiner_tier", "year", "institutionCode", "stateProvince", "ecoregion_l3",
    "decimalLatitude", "decimalLongitude", "blade_cie_a_delta", "existing_nextrad_n",
    "priority_score", "sampling_rationale", "source_stage",
)


def _read_csv_safe(path: Path) -> List[Dict[str, str]]:
    if not path.is_file() or path.stat().st_size <= 2:
        return []
    try:
        with path.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
            return list(csv.DictReader(fh))
    except OSError:
        return []


def _to_float(val: Any, default: float = -1e9) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def compile_monograph_sampling_gap_roadmap(
    *,
    parent_dir: Path,
    species_slugs: Sequence[Tuple[str, str]],
    g2_dir: Path | None = None,
    max_per_species: int = 8,
) -> Tuple[List[Dict[str, Any]], str]:
    """Aggregate Stage 6 and Step 06 genomic sampling gap tables into `Eastern_NA_Genomic_Sampling_Roadmap.csv`."""
    best_by_key: Dict[Tuple[str, str], Tuple[int, float, Dict[str, Any]]] = {}

    def _ingest(csv_path: Path, stage_lbl: str, stage_prio: int) -> None:
        for row in _read_csv_safe(csv_path):
            cat = str(row.get("catalogNumber") or "").strip()
            sp = str(row.get("species_standardized") or "").strip()
            if not cat or not sp:
                continue
            sc = _to_float(row.get("priority_score"), 0.0)
            key = (sp.lower(), cat.upper())
            rec = {c: str(row.get(c, "")).strip() for c in ROADMAP_COLS if c != "source_stage"}
            if rec.get("ecoregion_l3") == "Quebec" and _to_float(rec.get("decimalLatitude"), 0.0) >= 55.0:
                rec["ecoregion_l3"] = "Subarctic_Ungava_Tundra (Quebec)"
            rec["source_stage"] = stage_lbl
            if not rec["candidate_lineage"]:
                rec["candidate_lineage"] = sp
            prev = best_by_key.get(key)
            if prev is None or (stage_prio, sc) > (prev[0], prev[1]):
                best_by_key[key] = (stage_prio, sc, rec)

    for _, slug in species_slugs:
        sp_dir = parent_dir / slug
        _ingest(sp_dir / "06_lineage_diagnosability" / "outputs" / "reports" / "stage06_genomic_sampling_gap_recommendations.csv", "Stage6_Diagnosability", 3)
        _ingest(sp_dir / "06_lineage_diagnosability" / "outputs" / "reports" / "cytogeography_gigas_priority_targets.csv", "Stage6_Cytogeography_Gigas", 2)
        _ingest(sp_dir / "03_intraspecific_clean" / "outputs" / "genomics" / "genomic_sampling_gap_recommendations.csv", "Stage3_Intraspecific", 2)
        _ingest(sp_dir / "02_complex_triage" / "outputs" / "genomics" / "genomic_sampling_gap_recommendations.csv", "Stage2_Complex", 1)
    if g2_dir is not None:
        _ingest(g2_dir / "outputs" / "genomics" / "genomic_sampling_gap_recommendations.csv", "PhaseA_Genus_Baseline", 0)

    if not best_by_key:
        return [], ""

    by_sp: Dict[str, List[Tuple[float, Dict[str, Any]]]] = {}
    for _, sc, rec in best_by_key.values():
        by_sp.setdefault(rec["species_standardized"], []).append((sc, rec))

    final_rows: List[Dict[str, Any]] = []
    for sp in sorted(by_sp.keys()):
        ranked = sorted(by_sp[sp], key=lambda item: (-item[0], item[1]["catalogNumber"]))
        final_rows.extend(r for _, r in ranked[: max(1, int(max_per_species))])

    out_csv = parent_dir / "Eastern_NA_Genomic_Sampling_Roadmap.csv"
    tmp_csv = out_csv.with_suffix(".csv.tmp")
    with tmp_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ROADMAP_COLS), extrasaction="ignore")
        w.writeheader()
        for r in final_rows:
            w.writerow({k: r.get(k, "") for k in ROADMAP_COLS})
    tmp_csv.replace(out_csv)

    n_sp = len(by_sp)
    n_s6 = sum(1 for r in final_rows if r["source_stage"] == "Stage6_Diagnosability")
    n_ncu = sum(1 for r in final_rows if r.get("institutionCode", "").upper() == "NCU")
    md: List[str] = [
        "",
        "## 6. Monograph-Wide Genomic Sampling Gap Roadmap",
        "",
        f"I compiled {len(final_rows)} prioritized herbarium voucher recommendations across {n_sp} Eastern North American species "
        f"that lack population-level nextRAD replication (target n >= 3 per lineage), and I excluded sheets already represented by "
        f"empirical libraries or verified NCBI BioSample records ({n_s6} Stage 6 lineage-stratified targets; {n_ncu} local NCU sheets). "
        f"Full plate-ready coordinates and greenness scores live in `Eastern_NA_Genomic_Sampling_Roadmap.csv`.",
        "",
        "| Species | Candidate Lineage | Top Voucher | Herbarium | Year | Ecoregion | Score | Rationale |",
        "| :--- | :--- | :--- | :--- | ---: | :--- | ---: | :--- |",
    ]
    for sp in sorted(by_sp.keys()):
        top = sorted(by_sp[sp], key=lambda item: (-item[0], item[1]["catalogNumber"]))[0][1]
        md.append(
            f"| *{sp}* | `{top['candidate_lineage']}` | `{top['catalogNumber']}` | `{top['institutionCode'] or 'N/A'}` | "
            f"{top['year'] or 'NA'} | `{top['ecoregion_l3'] or 'NA'}` | {top['priority_score'] or 'NA'} | `{top['sampling_rationale']}` |"
        )
    return final_rows, "\n".join(md) + "\n"
