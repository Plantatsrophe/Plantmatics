"""Step 01 & preflight helpers for Putative Novel Queries (Packera sp. nov.), curated overrides, and G1 genomic re-routing."""

from __future__ import annotations

import csv
import math
import re
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from scripts.core.io_utils import open_sqlite_readonly

try:
    import pandas as pd
except ImportError:
    pd = None  # type: ignore[assignment]

NOVEL_SPECIES_LABEL = "Packera sp. nov."
NOVEL_CONCEPT_STATUS = "Putative_Novel_Query"

_NOVEL_SCAN_FIELDS: Tuple[str, ...] = (
    "scientificName",
    "verbatimScientificName",
    "verbatimIdentification",
    "identificationQualifier",
    "identificationRemarks",
    "taxonRemarks",
    "occurrenceRemarks",
    "fieldNotes",
)
_NOVEL_MARKER_RE = re.compile(
    r"(?<![A-Za-z])(?:sp\.?\s*nov\.?|nov\.?\s*sp\.?|spec\.?\s*nov\.?|sp\.?\s*nova|"
    r"sp\.?\s*ined\.?|new\s+species|undescribed\s+species)(?![A-Za-z])",
    re.IGNORECASE,
)
_DEFAULT_ALLOWED_GENERA: Set[str] = {"Packera", "Senecio", "Cineraria"}
_GENUS_WORD_RE = re.compile(r"\b(Packera|Senecio|Cineraria)\b", re.IGNORECASE)
_NAMED_BINOMIAL_RE = re.compile(r"^(Packera|Senecio|Cineraria)\s+(?:[x×]\s*)?([a-z][a-z-]{2,})\b")
_NON_SPECIES_EPITHETS: Set[str] = {
    "sp", "spp", "nov", "spec", "cf", "aff", "indet", "hybrid", "unknown", "ined",
}


def _clean_txt(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, float) and math.isnan(val):
        return ""
    s = re.sub(r"\s+", " ", str(val).strip())
    return "" if s.lower() in {"nan", "none", "null", "na", "n/a"} else s


def _norm_cat(val: Any) -> str:
    return _clean_txt(val).upper()


def parse_putative_novel_qualifier(
    rec: Mapping[str, Any],
    allowed_genera: Optional[Set[str]] = None,
) -> Tuple[bool, str, str]:
    """
    Detect explicit putative novelty markers (Sigovini et al. 2016) across Symbiota/Darwin Core fields.

    Returns `(is_novel_query, qualifier_token, matched_field)`. Bare `Packera sp.` records
    lacking any explicit novelty marker across all scanned fields return `(False, "", "")`.
    """
    if not isinstance(rec, Mapping):
        return False, "", ""
    genera = {g.capitalize() for g in (allowed_genera or _DEFAULT_ALLOWED_GENERA)}
    genus_val = _clean_txt(rec.get("genus")).capitalize()
    sci_val = _clean_txt(rec.get("scientificName"))
    verb_val = _clean_txt(rec.get("verbatimScientificName"))

    in_genus = genus_val in genera
    if not in_genus:
        for txt_c in (sci_val, verb_val, _clean_txt(rec.get("taxonRemarks")), _clean_txt(rec.get("identificationRemarks"))):
            m_g = _GENUS_WORD_RE.search(txt_c)
            if m_g and m_g.group(1).capitalize() in genera:
                in_genus = True
                break
    if not in_genus:
        return False, "", ""

    # Guard against already-named species whose remarks mention a type comparison or historical note
    m_named = _NAMED_BINOMIAL_RE.match(sci_val)
    has_named_species = bool(m_named and m_named.group(2).lower() not in _NON_SPECIES_EPITHETS)

    for fld in _NOVEL_SCAN_FIELDS:
        txt = _clean_txt(rec.get(fld))
        if not txt:
            continue
        m_nov = _NOVEL_MARKER_RE.search(txt)
        if not m_nov:
            continue
        # If scientificName already carries an accepted species epithet, only accept explicit taxonRemarks/scientificName novelty
        if has_named_species and fld not in ("scientificName", "taxonRemarks", "identificationQualifier"):
            continue
        return True, m_nov.group(0).strip(), fld
    return False, "", ""


def load_curated_voucher_overrides(workspace_root: Path) -> Dict[str, Dict[str, str]]:
    """Load auditable determination overrides from `data/taxonomy/curated_voucher_overrides.csv`."""
    csv_path = Path(workspace_root) / "data" / "taxonomy" / "curated_voucher_overrides.csv"
    if not csv_path.is_file():
        return {}
    out: Dict[str, Dict[str, str]] = {}
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            cat_k = _norm_cat(row.get("catalogNumber"))
            sp_new = _clean_txt(row.get("curated_species_standardized"))
            if not cat_k or not sp_new:
                continue
            out[cat_k] = {
                "catalogNumber": _clean_txt(row.get("catalogNumber")),
                "verbatim_portal_taxon": _clean_txt(row.get("verbatim_portal_taxon")),
                "curated_species_standardized": sp_new,
                "override_reason": _clean_txt(row.get("override_reason")),
                "evidence_source": _clean_txt(row.get("evidence_source")),
            }
    return out


def load_user_query_vouchers(workspace_root: Path) -> Dict[str, Dict[str, str]]:
    """Load putative novel query vouchers from `data/taxonomy/user_query_vouchers.csv` and `user_genetic_metadata.csv`."""
    ws = Path(workspace_root)
    out: Dict[str, Dict[str, str]] = {}
    uq_csv = ws / "data" / "taxonomy" / "user_query_vouchers.csv"
    if uq_csv.is_file():
        with open(uq_csv, "r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                cat_k = _norm_cat(row.get("catalogNumber"))
                if not cat_k:
                    continue
                out[cat_k] = {
                    "catalogNumber": _clean_txt(row.get("catalogNumber")),
                    "query_label": _clean_txt(row.get("query_label")) or NOVEL_SPECIES_LABEL,
                    "nearest_reference_taxon_hint": _clean_txt(row.get("nearest_reference_taxon_hint")),
                    "population_id": _clean_txt(row.get("population_id")),
                    "notes": _clean_txt(row.get("notes")),
                }
    geno_dir = ws / "data" / "genomics"
    if geno_dir.is_dir():
        for meta_csv in sorted(geno_dir.rglob("user_genetic_metadata.csv")):
            try:
                with open(meta_csv, "r", encoding="utf-8", newline="") as fh:
                    for row in csv.DictReader(fh):
                        cat_k = _norm_cat(row.get("catalogNumber"))
                        if not cat_k:
                            continue
                        sp_s = _clean_txt(row.get("species_standardized"))
                        q_flag = _clean_txt(row.get("is_putative_novel_or_hybrid_query")).lower()
                        is_nov = (
                            q_flag in {"1", "true", "t", "yes"}
                            or sp_s.lower() == NOVEL_SPECIES_LABEL.lower()
                            or bool(_NOVEL_MARKER_RE.search(sp_s))
                        )
                        if not is_nov:
                            continue
                        existing = out.get(cat_k, {})
                        out[cat_k] = {
                            "catalogNumber": existing.get("catalogNumber") or _clean_txt(row.get("catalogNumber")),
                            "query_label": existing.get("query_label") or NOVEL_SPECIES_LABEL,
                            "nearest_reference_taxon_hint": existing.get("nearest_reference_taxon_hint") or _clean_txt(row.get("nearest_reference_taxon_hint")),
                            "population_id": existing.get("population_id") or _clean_txt(row.get("population_id")),
                            "notes": existing.get("notes") or "Linked via user_genetic_metadata.csv",
                        }
            except OSError:
                continue
    return out


def collect_priority_harvest_catalog_numbers(workspace_root: Path) -> List[str]:
    """Return deduplicated catalog numbers from `user_query_vouchers.csv`, `curated_voucher_overrides.csv`, and `user_genetic_metadata.csv`."""
    ws = Path(workspace_root)
    cats: List[str] = []
    seen: Set[str] = set()

    def _add(raw_c: Any) -> None:
        c = _clean_txt(raw_c)
        cu = c.upper()
        if c and cu not in seen:
            seen.add(cu)
            cats.append(c)

    for info in load_user_query_vouchers(ws).values():
        _add(info.get("catalogNumber"))
    for info in load_curated_voucher_overrides(ws).values():
        _add(info.get("catalogNumber"))
    geno_dir = ws / "data" / "genomics"
    if geno_dir.is_dir():
        for meta_csv in sorted(geno_dir.rglob("user_genetic_metadata.csv")):
            try:
                with open(meta_csv, "r", encoding="utf-8", newline="") as fh:
                    for row in csv.DictReader(fh):
                        _add(row.get("catalogNumber"))
            except OSError:
                continue
    return cats


def apply_curated_overrides_and_g1_rerouting(
    df: Any,
    workspace_root: Path,
    db_path: Optional[Path] = None,
    focal_taxon: str = "",
    triage_run_ids: Optional[Sequence[str]] = None,
    min_geno_posterior: float = 0.95,
    min_geno_margin: float = 0.80,
) -> Tuple[Any, Dict[str, int]]:
    """
    Apply auditable determination overrides and re-route DNA-verified `G1_Direct_Voucher`
    sheets flagged `Misidentification_Reassign` into their verified focal taxon.
    """
    stats = {"curated_overrides": 0, "g1_rerouted": 0}
    if pd is None or df is None or df.empty or "catalogNumber" not in df.columns:
        return df, stats

    out = df.copy()
    if "species_standardized" not in out.columns:
        out["species_standardized"] = out.get("scientificName", "")
    if "portal_metadata_lag_flag" not in out.columns:
        out["portal_metadata_lag_flag"] = False

    cat_norm = out["catalogNumber"].astype(str).str.strip().str.upper()

    # 1. Explicit curated determination overrides (e.g. printed herbarium label typos)
    overrides = load_curated_voucher_overrides(workspace_root)
    if overrides:
        for idx in out.index:
            ck = str(cat_norm.at[idx])
            if ck in overrides:
                new_sp = overrides[ck]["curated_species_standardized"]
                if str(out.at[idx, "species_standardized"]).strip() != new_sp:
                    out.at[idx, "species_standardized"] = new_sp
                    if "scientificName" in out.columns:
                        out.at[idx, "scientificName"] = new_sp
                    out.at[idx, "portal_metadata_lag_flag"] = True
                    stats["curated_overrides"] += 1

    # 2. Automatic G1_Direct_Voucher genomic re-routing from SQLite curation_triage + genetic_lineage_assignments
    if db_path is not None and Path(db_path).is_file():
        g1_targets: Dict[str, str] = {}
        try:
            conn = open_sqlite_readonly(db_path)
            try:
                tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
                if {"genetic_lineage_assignments", "genomic_samples"}.issubset(tbls):
                    g_cols = {r[1] for r in conn.execute("PRAGMA table_info(genetic_lineage_assignments)").fetchall()}
                    gs_cols = {r[1] for r in conn.execute("PRAGMA table_info(genomic_samples)").fetchall()}
                    if {"catalogNumber", "geno_predicted_taxon", "geno_posterior_prob"}.issubset(g_cols) and "linkage_tier" in gs_cols:
                        m_expr = "COALESCE(a.geno_margin, 2.0 * a.geno_posterior_prob - 1.0)" if "geno_margin" in g_cols else "(2.0 * a.geno_posterior_prob - 1.0)"
                        adm_expr = "COALESCE(a.is_geno_admixed, 0)" if "is_geno_admixed" in g_cols else "0"
                        q_expr = "COALESCE(s.is_putative_novel_or_hybrid_query, 0)" if "is_putative_novel_or_hybrid_query" in gs_cols else "0"
                        sql = (
                            f"SELECT UPPER(TRIM(a.catalogNumber)), TRIM(a.geno_predicted_taxon), "
                            f"MAX(a.geno_posterior_prob), MAX({m_expr}) "
                            f"FROM genetic_lineage_assignments a "
                            f"JOIN genomic_samples s ON a.genetic_sample_id = s.genetic_sample_id "
                            f"WHERE s.linkage_tier IN ('G1_Direct_Voucher', 'G1_Exsiccatae_Isoduplicate') "
                            f"AND COALESCE(s.geno_quality_pass, 0) = 1 AND {adm_expr} = 0 AND {q_expr} = 0 "
                            f"AND TRIM(COALESCE(a.catalogNumber, '')) != '' "
                            f"AND TRIM(COALESCE(a.geno_predicted_taxon, '')) != '' "
                            f"GROUP BY UPPER(TRIM(a.catalogNumber)), TRIM(a.geno_predicted_taxon)"
                        )
                        by_cat_preds: Dict[str, List[Tuple[str, float, float]]] = {}
                        for c_up, pred_tx, prob_v, marg_v in conn.execute(sql).fetchall():
                            if prob_v is not None and marg_v is not None and float(prob_v) >= min_geno_posterior and float(marg_v) >= min_geno_margin:
                                by_cat_preds.setdefault(str(c_up), []).append((str(pred_tx), float(prob_v), float(marg_v)))
                        # Only re-route when all qualifying G1 assignments unanimously agree on a single species
                        for c_up, preds in by_cat_preds.items():
                            uniq_sp = {p[0] for p in preds if p[0].startswith("Packera ") and p[0] != NOVEL_SPECIES_LABEL}
                            if len(uniq_sp) == 1:
                                g1_targets[c_up] = next(iter(uniq_sp))
                if triage_run_ids and "curation_triage" in tbls and g1_targets:
                    t_cols = {r[1] for r in conn.execute("PRAGMA table_info(curation_triage)").fetchall()}
                    if {"run_id", "catalogNumber", "taxonomic_treatment_subtype", "recommended_determination"}.issubset(t_cols):
                        ph = ",".join("?" for _ in triage_run_ids)
                        tri_reass: Dict[str, Set[str]] = {}
                        for c_r, rec_r in conn.execute(
                            f"SELECT UPPER(TRIM(catalogNumber)), TRIM(recommended_determination) "
                            f"FROM curation_triage WHERE run_id IN ({ph}) "
                            f"AND taxonomic_treatment_subtype = 'Misidentification_Reassign'",
                            tuple(triage_run_ids),
                        ).fetchall():
                            if c_r and rec_r:
                                tri_reass.setdefault(str(c_r), set()).add(str(rec_r))
                        g1_targets = {
                            c_up: tx for c_up, tx in g1_targets.items()
                            if (c_up not in tri_reass) or (tx in tri_reass[c_up])
                        }
            finally:
                conn.close()
        except sqlite3.Error:
            g1_targets = {}

        focal_norm = _clean_txt(focal_taxon).lower()
        for idx in out.index:
            ck = str(cat_norm.at[idx])
            if ck not in g1_targets:
                continue
            target_tx = g1_targets[ck]
            if focal_norm and target_tx.lower() != focal_norm:
                continue
            cur_tx = _clean_txt(out.at[idx, "species_standardized"])
            if cur_tx.lower() == NOVEL_SPECIES_LABEL.lower():
                continue
            if cur_tx != target_tx:
                out.at[idx, "species_standardized"] = target_tx
                if "scientificName" in out.columns:
                    out.at[idx, "scientificName"] = target_tx
                out.at[idx, "portal_metadata_lag_flag"] = True
                stats["g1_rerouted"] += 1

    return out, stats


def route_novel_queries_to_focal_cohort(
    df_all: Any,
    focal_taxon: str,
    workspace_root: Path,
    db_path: Optional[Path] = None,
    phase_a_reports_dir: Optional[Path] = None,
    source_run_id: Optional[str] = None,
) -> Any:
    """
    Select `Packera sp. nov.` / `Putative_Novel_Query` vouchers whose DNA, Phase A OSR/triage
    match, or explicit `user_query_vouchers.csv` hint routes them to `focal_taxon`.
    """
    if pd is None or df_all is None or df_all.empty or "catalogNumber" not in df_all.columns or not focal_taxon:
        return df_all.iloc[0:0].copy() if (pd is not None and df_all is not None) else df_all

    focal_low = _clean_txt(focal_taxon).lower()
    user_q = load_user_query_vouchers(workspace_root)
    cat_up = df_all["catalogNumber"].astype(str).str.strip().str.upper()
    sp_col = df_all["species_standardized"].fillna("").astype(str).str.strip() if "species_standardized" in df_all.columns else pd.Series("", index=df_all.index)
    cs_col = df_all["concept_synonymy_status"].fillna("").astype(str).str.strip() if "concept_synonymy_status" in df_all.columns else pd.Series("", index=df_all.index)

    is_novel_mask = (
        (sp_col.str.lower() == NOVEL_SPECIES_LABEL.lower())
        | (cs_col == NOVEL_CONCEPT_STATUS)
        | cat_up.isin(set(user_q.keys()))
    )
    cand_df = df_all.loc[is_novel_mask].copy()
    if cand_df.empty:
        return cand_df

    matched_cats: Set[str] = set()
    # Criterion 3: explicit nearest_reference_taxon_hint in user_query_vouchers.csv
    for ck, info in user_q.items():
        if _clean_txt(info.get("nearest_reference_taxon_hint")).lower() == focal_low:
            matched_cats.add(ck)

    cand_cats = set(cand_df["catalogNumber"].astype(str).str.strip().str.upper())
    # Criterion 1: Linked Step 06 DNA in SQLite strictly scoped to an explicit run_id (never scanning all historical runs)
    eff_run_id = _clean_txt(source_run_id)
    if not eff_run_id and phase_a_reports_dir is not None:
        base_r = Path(phase_a_reports_dir).parent.parent if Path(phase_a_reports_dir).name == "reports" else Path(phase_a_reports_dir)
        runs_anchor = Path(workspace_root) / "runs"
        try:
            eff_run_id = base_r.resolve().relative_to(runs_anchor.resolve()).as_posix()
        except ValueError:
            eff_run_id = base_r.name
    if db_path is not None and Path(db_path).is_file() and cand_cats and eff_run_id:
        try:
            conn = open_sqlite_readonly(db_path)
            try:
                tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
                if "genetic_lineage_assignments" in tbls:
                    g_cols = {r[1] for r in conn.execute("PRAGMA table_info(genetic_lineage_assignments)").fetchall()}
                    sel_t = [c for c in ("geno_predicted_taxon", "nearest_tree_sister_taxon", "geno_parent_1") if c in g_cols]
                    if {"catalogNumber", "run_id"}.issubset(g_cols) and sel_t:
                        ph = ",".join("?" for _ in cand_cats)
                        for row in conn.execute(
                            f"SELECT UPPER(TRIM(catalogNumber)), {', '.join(sel_t)} "
                            f"FROM genetic_lineage_assignments WHERE run_id = ? AND UPPER(TRIM(catalogNumber)) IN ({ph})",
                            (eff_run_id, *sorted(cand_cats)),
                        ).fetchall():
                            if any(_clean_txt(v).lower() == focal_low for v in row[1:]):
                                matched_cats.add(str(row[0]))
            finally:
                conn.close()
        except sqlite3.Error:
            pass

    # Criterion 2: Phase A Step 04 OSR or Step 07 triage points to focal_taxon
    if phase_a_reports_dir is not None:
        base_run = Path(phase_a_reports_dir).parent.parent if Path(phase_a_reports_dir).name == "reports" else Path(phase_a_reports_dir)
        for csv_cand in (base_run / "data" / "tables" / "morphometric_flags.csv", base_run / "data" / "tables" / "triage_queue.csv"):
            if not csv_cand.is_file():
                continue
            try:
                tdf = pd.read_csv(csv_cand, low_memory=False)
                if "catalogNumber" not in tdf.columns:
                    continue
                tdf["_ck"] = tdf["catalogNumber"].astype(str).str.strip().str.upper()
                sub = tdf[tdf["_ck"].isin(cand_cats)]
                for col_m in ("min_congener_taxon", "cda_predicted_taxon", "recommended_determination"):
                    if col_m in sub.columns:
                        hits = sub[sub[col_m].fillna("").astype(str).str.strip().str.lower() == focal_low]["_ck"]
                        matched_cats.update(hits.tolist())
            except Exception:
                continue

    routed = cand_df[cand_df["catalogNumber"].astype(str).str.strip().str.upper().isin(matched_cats)].copy()
    if not routed.empty:
        routed["species_standardized"] = NOVEL_SPECIES_LABEL
        routed["is_open_or_hybrid_concept"] = 1
        routed["concept_synonymy_status"] = NOVEL_CONCEPT_STATUS
    return routed


def attach_routed_novel_queries(
    subset_df: Any,
    df_all: Any,
    focal_taxon: str,
    workspace_root: Path,
    db_path: Optional[Path] = None,
    phase_a_reports_dir: Optional[Path] = None,
    source_run_id: Optional[str] = None,
) -> Tuple[Any, int]:
    """Attach empirically routed `Packera sp. nov.` query vouchers to `subset_df` without duplication."""
    if pd is None or subset_df is None or df_all is None or df_all.empty or not focal_taxon:
        return subset_df, 0
    routed = route_novel_queries_to_focal_cohort(
        df_all=df_all,
        focal_taxon=focal_taxon,
        workspace_root=workspace_root,
        db_path=db_path,
        phase_a_reports_dir=phase_a_reports_dir,
        source_run_id=source_run_id,
    )
    if routed is None or routed.empty or "catalogNumber" not in routed.columns:
        return subset_df, 0
    existing_up = (
        set(subset_df["catalogNumber"].astype(str).str.strip().str.upper())
        if (not subset_df.empty and "catalogNumber" in subset_df.columns)
        else set()
    )
    new_rows = routed[~routed["catalogNumber"].astype(str).str.strip().str.upper().isin(existing_up)].copy()
    if new_rows.empty:
        return subset_df, 0
    merged = pd.concat([subset_df, new_rows], ignore_index=True)
    return merged, int(len(new_rows))

