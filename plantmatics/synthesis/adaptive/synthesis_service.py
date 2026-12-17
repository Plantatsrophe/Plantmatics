"""Empirical Step 07 adaptive synthesis evaluation, ANOVA character ranking, and R plate discovery."""

from __future__ import annotations

from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import shutil
import sqlite3
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from plantmatics.synthesis.adaptive.synthesis_registry import BAUPLAN_COLLECTION_CHECKLISTS

_TRAIT_LABELS: Dict[str, str] = {
    "lamina_length_mm": "Leaf lamina length (mm)",
    "lamina_width_mm": "Leaf lamina width (mm)",
    "blade_length_mm": "Blade length (mm)",
    "blade_width_mm": "Blade width (mm)",
    "petiole_length_mm": "Petiole length (mm)",
    "area_mm2": "Lamina surface area (mm^2)",
    "aspect_ratio": "Lamina aspect ratio (scale-free)",
    "solidity": "Lamina lobing solidity",
    "circularity": "Lamina circularity",
    "centroid_size": "Procrustes centroid size",
    "efa_pc1": "Elliptic Fourier PC1",
    "efa_pc2": "Elliptic Fourier PC2",
}


def find_rscript_executable(workspace_root: Optional[Path] = None) -> Optional[str]:
    """Locate the Rscript binary across pixi/conda/system environments."""
    cands: List[Path] = []
    if workspace_root is not None:
        cands.extend([
            workspace_root / ".pixi" / "envs" / "default" / "bin" / "Rscript",
            workspace_root / ".venv" / "bin" / "Rscript",
        ])
    for cand in cands:
        if cand.is_file():
            return str(cand)
    return shutil.which("Rscript")


def load_study_synthesis_artifacts(study_dir: Optional[Path]) -> Dict[str, Any]:
    """Discover genuine Step 07 synthesis manifests, lineage CSVs, and 300-DPI R plates on disk."""
    out: Dict[str, Any] = {
        "has_step07_outputs": False,
        "manifest_on_disk": None,
        "complexes_rows": [],
        "plate_files": [],
    }
    if not study_dir or not study_dir.is_dir():
        return out

    runs_latest = study_dir / "runs" / "latest"
    search_roots = [runs_latest, study_dir / "exports"]

    for root in search_roots:
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("step07_evidence_manifest.json")):
            try:
                out["manifest_on_disk"] = json.loads(p.read_text(encoding="utf-8"))
                out["has_step07_outputs"] = True
                break
            except Exception:
                continue
        for csv_name in ("step07_putative_novel_candidates.csv", "empirical_taxon_complexes.csv"):
            for cp in sorted(root.rglob(csv_name)):
                try:
                    with cp.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                        rows = list(csv.DictReader(fh))
                    if rows:
                        out["complexes_rows"].extend(rows)
                        out["has_step07_outputs"] = True
                except Exception:
                    continue

    seen: set[str] = set()
    plates: List[Dict[str, Any]] = []
    for root in search_roots:
        if not root.is_dir():
            continue
        for p in sorted(root.rglob("*")):
            if not p.is_file() or p.suffix.lower() not in {".png", ".svg", ".tif", ".tiff"}:
                continue
            low = p.name.lower()
            if not (low.startswith(("fig", "figure_")) or any(k in low for k in ("plate", "morphospace", "niche", "synthesis", "tree"))):
                continue
            rp = str(p.resolve())
            if rp in seen:
                continue
            seen.add(rp)
            try:
                rel = p.relative_to(study_dir).as_posix()
            except ValueError:
                rel = p.name
            plates.append({"filename": p.name, "rel_path": rel, "abs_path": rp, "format": p.suffix.lower().lstrip("."), "size_kb": round(p.stat().st_size / 1024.0, 1), "url": f"/api/v2/figures/study-plate-file/{rel}"})
    out["plate_files"] = plates
    if plates:
        out["has_step07_outputs"] = True
    return out


def _load_db_leaf_measurements(db_path: Optional[Path]) -> List[Dict[str, Any]]:
    if not db_path or not db_path.is_file():
        return []
    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True, timeout=5.0)
    conn.row_factory = sqlite3.Row
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
        if "extracted_leaves" not in tables or "vouchers" not in tables:
            return []
        cols = {r[1] for r in conn.execute("PRAGMA table_info(extracted_leaves)").fetchall()}
        wanted = [c for c in _TRAIT_LABELS if c in cols]
        if not wanted:
            return []
        sel = ", ".join(f"l.{c}" for c in wanted)
        rows = conn.execute(
            f"SELECT v.species_standardized, {sel} FROM extracted_leaves l "
            "JOIN vouchers v ON v.catalogNumber = l.catalogNumber "
            "WHERE v.species_standardized IS NOT NULL AND TRIM(v.species_standardized) != ''"
        ).fetchall()
        return [dict(r) for r in rows]
    finally:
        conn.close()


def compute_empirical_diagnostic_characters(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    db_path: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Rank measured traits empirically by one-way ANOVA eta-squared across taxa (zero defaults)."""
    rows: List[Mapping[str, Any]] = list(_load_db_leaf_measurements(db_path))
    if not rows:
        rows = list(vouchers)
    if len(rows) < 3:
        return []

    ranked: List[Dict[str, Any]] = []
    for col, label in _TRAIT_LABELS.items():
        by_taxon: Dict[str, List[float]] = defaultdict(list)
        for r in rows:
            tx = str(r.get("species_standardized") or r.get("species") or "").strip()
            val = r.get(col)
            if not tx or val is None:
                continue
            try:
                fv = float(val)
            except (TypeError, ValueError):
                continue
            if math.isfinite(fv):
                by_taxon[tx].append(fv)
        groups = [np.asarray(vals, dtype=float) for vals in by_taxon.values() if len(vals) >= 1]
        all_vals = np.concatenate(groups) if groups else np.array([], dtype=float)
        if len(groups) < 2 or all_vals.size < 3:
            continue
        grand_mean = float(np.mean(all_vals))
        ss_tot = float(np.sum((all_vals - grand_mean) ** 2))
        if ss_tot <= 1e-12:
            continue
        ss_between = float(sum(len(g) * ((float(np.mean(g)) - grand_mean) ** 2) for g in groups))
        ss_within = max(1e-12, ss_tot - ss_between)
        eta2 = float(np.clip(ss_between / ss_tot, 0.0, 1.0))
        df_b = max(1, len(groups) - 1)
        df_w = max(1, int(all_vals.size) - len(groups))
        f_stat = (ss_between / df_b) / (ss_within / df_w)
        ranked.append({
            "character": label,
            "column": col,
            "importance": round(eta2, 3),
            "f_stat": round(float(f_stat), 2),
            "n_measured": int(all_vals.size),
            "n_taxa": len(groups),
            "type": "continuous",
        })
    ranked.sort(key=lambda item: (-float(item["importance"]), -float(item["f_stat"]), item["character"]))
    return ranked[:10]


def _build_checklist(manifest: Mapping[str, Any], streams: Mapping[str, str]) -> List[str]:
    bp_id = str(manifest.get("bauplan_id") or "herb_rosette_cauline")
    bp_chk = manifest.get("bauplan_checklist") or BAUPLAN_COLLECTION_CHECKLISTS.get(bp_id) or BAUPLAN_COLLECTION_CHECKLISTS["herb_rosette_cauline"]
    checklist: List[str] = []
    if not bool(manifest.get("scale_calibrated_mm", False)):
        checklist.append("Calibrate herbarium sheet mm scale bars in Specimen Bench before absolute size comparisons")
    if streams["Morphology"] == "MISSING":
        checklist.append(bp_chk["morph_todo"])
    if streams["Phenology"] == "MISSING":
        checklist.append(bp_chk["pheno_todo"])
    if streams["Genomics"] == "MISSING":
        checklist.append("Sequence multi-locus nuclear markers (HybSeq / RADseq) across >= 2 biological individuals")
    elif bool(manifest.get("single_locus_cap_active", False)):
        checklist.append("Add nuclear multi-locus markers to corroborate single-locus barcode divergence")
    if not bool(manifest.get("has_cytology", False)):
        checklist.append("Confirm cytotype (2x/3x/4x) via flow cytometry or chromosome squash")
    return checklist


def evaluate_entities_from_manifest(
    manifest: Dict[str, Any],
    vouchers: List[Dict[str, Any]],
    *,
    study_dir: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Return strictly empirical candidate lineages/hybrids/misIDs from pipeline outputs (zero fabrication)."""
    tg = str(manifest.get("target_genus") or "").strip() or "Study"
    evo = str(manifest.get("evolutionary_mode") or "bifurcating_sexual_msc")
    scale_ok = bool(manifest.get("scale_calibrated_mm", False))
    sl_cap = bool(manifest.get("single_locus_cap_active", False))
    mol_tier = str(manifest.get("molecular_tier") or "none")
    morph_src = str(manifest.get("primary_morph_source") or "none")
    eco_src = str(manifest.get("primary_eco_source") or "none")
    has_cyto = bool(manifest.get("has_cytology", False))
    has_pheno = bool(manifest.get("has_phenology", False))

    s_morph = "DIVERGENT" if morph_src != "none" else "MISSING"
    s_eco = "DIVERGENT" if eco_src in {"spatial_rf_edaphic", "custom_soil_permanova", "hypervolume_niche"} else ("PARTIAL" if eco_src == "iucn_eoo_aoo" else "MISSING")
    s_pheno = "PARTIAL" if has_pheno else "MISSING"
    s_geno = "DIVERGENT" if mol_tier in {"multilocus_coalescent_gdi", "popgen_fst_ssr_aflp", "single_locus_barcode_asap_ptp"} else ("PARTIAL" if mol_tier == "organellar_discordance" else "MISSING")
    s_cyto = "DIVERGENT" if has_cyto else "MISSING"
    streams = {"Morphology": s_morph, "Ecology": s_eco, "Phenology": s_pheno, "Genomics": s_geno, "Cytology": s_cyto}
    n_eval = sum(1 for v in streams.values() if v != "MISSING")
    n_div = sum(1 for v in streams.values() if v == "DIVERGENT")
    checklist = _build_checklist(manifest, streams)

    artifacts = load_study_synthesis_artifacts(study_dir)
    entities: List[Dict[str, Any]] = []

    # 1. Genuine Step 07 synthesis CSV entities on disk
    for idx, row in enumerate(artifacts["complexes_rows"], start=1):
        eid = str(row.get("novel_entity_id") or row.get("complex_id") or f"{tg.upper()}_EMP_{idx:02d}").strip()
        sister = str(row.get("target_parent_or_sister") or row.get("sister_taxon") or row.get("focal_taxon") or tg).strip()
        rec_rank = str(row.get("recommended_rank") or row.get("verdict") or "Empirical_Taxon_Complex").strip()
        rec_lbl = str(row.get("recommended_label") or f"{eid} (nearest: {sister})").strip()
        entities.append({
            "novel_entity_id": eid,
            "target_genus": tg,
            "target_parent_or_sister": sister,
            "n_vouchers": int(float(row.get("n_vouchers") or 0)),
            "decimalLatitude": float(row["decimalLatitude"]) if row.get("decimalLatitude") else None,
            "decimalLongitude": float(row["decimalLongitude"]) if row.get("decimalLongitude") else None,
            "stream_morphology": str(row.get("stream_morphology") or s_morph),
            "stream_ecology": str(row.get("stream_ecology") or s_eco),
            "stream_phenology": str(row.get("stream_phenology") or s_pheno),
            "stream_phylogenomics": str(row.get("stream_phylogenomics") or s_geno),
            "stream_cytology": str(row.get("stream_cytology") or s_cyto),
            "n_divergent_streams": n_div,
            "n_evaluable_streams": n_eval,
            "consensus_fraction": f"{n_div}/{max(1, n_eval)}",
            "recommended_rank": rec_rank,
            "recommended_label": rec_lbl,
            "evolutionary_mode": evo,
            "scale_calibrated_mm": scale_ok,
            "single_locus_capped": sl_cap,
            "source": "step07_csv",
            "follow_up_checklist": checklist,
        })

    if entities:
        return entities

    # 2. Genuine pipeline-flagged empirical vouchers (outliers, hybrids, or discordant determinations)
    flagged_groups: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for v in vouchers:
        ts = str(v.get("triage_status") or "").strip()
        if ts in {"Putative_Novel_Species", "Putative_Hybrid", "Suspected_Misidentification"}:
            sp = str(v.get("species_standardized") or tg).strip() or tg
            flagged_groups[(ts, sp)].append(v)

    for idx, ((t_status, sp), grp) in enumerate(sorted(flagged_groups.items()), start=1):
        lats = [float(v["decimalLatitude"]) for v in grp if v.get("decimalLatitude") is not None]
        lons = [float(v["decimalLongitude"]) for v in grp if v.get("decimalLongitude") is not None]
        cats = [str(v.get("catalogNumber") or "") for v in grp if v.get("catalogNumber")]
        rank_map = {
            "Putative_Novel_Species": "Empirical_Candidate_Lineage",
            "Putative_Hybrid": "Empirical_Putative_Hybrid",
            "Suspected_Misidentification": "Empirical_Discordant_Determination",
        }
        entities.append({
            "novel_entity_id": f"{tg.upper()}_{t_status[:3].upper()}_{idx:02d}",
            "target_genus": tg,
            "target_parent_or_sister": sp,
            "n_vouchers": len(grp),
            "catalog_numbers": cats[:10],
            "decimalLatitude": round(float(np.mean(lats)), 4) if lats else None,
            "decimalLongitude": round(float(np.mean(lons)), 4) if lons else None,
            "stream_morphology": s_morph,
            "stream_ecology": s_eco,
            "stream_phenology": s_pheno,
            "stream_phylogenomics": s_geno,
            "stream_cytology": s_cyto,
            "n_divergent_streams": n_div,
            "n_evaluable_streams": n_eval,
            "consensus_fraction": f"{n_div}/{max(1, n_eval)}",
            "recommended_rank": rank_map.get(t_status, t_status),
            "recommended_label": f"{t_status.replace('_', ' ')}: {sp} ({', '.join(cats[:3])})",
            "evolutionary_mode": evo,
            "scale_calibrated_mm": scale_ok,
            "single_locus_capped": sl_cap,
            "source": "empirical_triage",
            "follow_up_checklist": checklist,
        })

    return entities
