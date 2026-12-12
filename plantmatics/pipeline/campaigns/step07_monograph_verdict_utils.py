"""Phase C Eastern NA monograph verdict reconciliation joining Stage 6A and Stage 6B audits."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Mapping

from plantmatics.pipeline.campaigns.step07_focal_cohort_utils import _read_csv_rows
from plantmatics.pipeline.campaigns.step07_infraspecific_monograph_utils import (
    _PENDING_RETAIN_VERDICTS,
    _SPECIES_VERDICTS,
    _VARIETY_VERDICTS,
    _audit_sort_key,
    _nz_im,
    _resolve_status_and_verdict,
)


def summarize_species_stage6b_varieties(stage6_dir: Path) -> Dict[str, Any]:
    """Read a species Stage 6B audit CSV and summarize confirmed, pending, and elevated taxa."""
    out: Dict[str, Any] = {
        "n_stage6b_species_elevations": 0,
        "stage6b_species_elevations": "",
        "n_stage6b_confirmed_varieties": 0,
        "stage6b_confirmed_taxa": "",
        "n_stage6b_pending_varieties": 0,
        "stage6b_pending_taxa": "",
    }
    audit_csv = stage6_dir / "outputs" / "reports" / "historical_infraspecific_audit.csv"
    if not audit_csv.is_file():
        return out
    rows = _read_csv_rows(audit_csv)
    if not rows:
        return out
    elev: List[str] = []
    conf: List[str] = []
    pend: List[str] = []
    for row in sorted(rows, key=_audit_sort_key):
        _, verdict, _ = _resolve_status_and_verdict(row)
        nm = _nz_im(row.get("recommended_packera_var_name")) or _nz_im(row.get("canonical_concept"))
        if not nm:
            continue
        if verdict in _SPECIES_VERDICTS:
            elev.append(nm)
        elif verdict in _VARIETY_VERDICTS:
            conf.append(nm)
        elif verdict in _PENDING_RETAIN_VERDICTS:
            pend.append(nm)
    out["n_stage6b_species_elevations"] = len(elev)
    out["stage6b_species_elevations"] = "; ".join(elev)
    out["n_stage6b_confirmed_varieties"] = len(conf)
    out["stage6b_confirmed_taxa"] = "; ".join(conf)
    out["n_stage6b_pending_varieties"] = len(pend)
    out["stage6b_pending_taxa"] = "; ".join(pend)
    return out


def reconcile_monograph_species_verdict(
    *,
    sweep_ran: bool,
    s3: Mapping[str, Any],
    s6: Mapping[str, Any],
    s6b: Mapping[str, Any],
    n_clean: int,
    n_eco_s3: int,
) -> str:
    """Reconcile Stage 6A exploratory lineages and Stage 6B named varieties into one primary verdict."""
    if not sweep_ran:
        return "Genus baseline only (intraspecific sweep skipped)"
    s6_ranks = str(s6.get("lineage_rank_calls") or "")
    s6_has_sub = any(tok in s6_ranks for tok in ("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety"))
    s6_allop = (
        "Allopatric_Disjunct_Lineage" in s6_ranks
        or bool(s6.get("has_verified_biological_allopatry"))
        or ("Disjunct:" in s6_ranks)
    )
    s6_pend_eco = "Ecotype_Pending_Genomics" in s6_ranks
    s6_gate = str(s6.get("ecotype_biological_gate_status") or "").strip()
    n_elev = int(s6b.get("n_stage6b_species_elevations") or 0)
    n_conf = int(s6b.get("n_stage6b_confirmed_varieties") or 0)
    n_pend = int(s6b.get("n_stage6b_pending_varieties") or 0)

    if n_elev > 0:
        return "Candidate species elevation/resurrection (Stage 6B)"
    if int(s3.get("n_cohesive_cryptic_otus") or 0) > 0:
        return "Candidate cryptic lineage detected"
    if n_conf > 0:
        return (
            "Confirmed infraspecific varieties + allopatric disjunction"
            if s6_allop
            else "Confirmed infraspecific varieties (Stage 6B)"
        )
    if s6_has_sub or (not s6_ranks and n_eco_s3 >= max(5, int(0.05 * max(1, n_clean)))):
        return (
            "Intraspecific ecotypic substructure + allopatric disjunction"
            if s6_allop
            else "Intraspecific ecotypic substructure detected"
        )
    if s6_allop and s6_pend_eco:
        return "Edaphic ecotypic substructure + allopatric disjunction (pending genomic test)"
    if s6_allop:
        return "Allopatric disjunction (morphologically undifferentiated)"
    if s6_pend_eco:
        return "Edaphic variation detected (pending genomic test)"
    if n_pend > 0:
        return "Recognized varieties retained (pending additional evidence)"
    if "Clinal_or_Sampling_Density_Artifact" in s6_ranks:
        return "Clinal or sampling-density variation (Stage 4 collapsed)"
    if s6_gate == "Facultative_Edaphic_Breadth_or_Plasticity":
        return "Facultative edaphic breadth (organismally cohesive, K = 1)"
    return "Single cohesive evolutionary lineage"
