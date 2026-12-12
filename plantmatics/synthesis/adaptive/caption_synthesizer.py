"""Publication-ready adaptive figure caption/methods synthesizer and tidy CSV+JSON plot-data exporter."""

from __future__ import annotations

import csv
import io
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence
import zipfile


def synthesize_adaptive_figure_caption_and_methods(
    manifest: Mapping[str, Any],
    figure_plan: Mapping[str, Any],
    *,
    entity_summary: Optional[Sequence[Mapping[str, Any]]] = None,
    figure_number: int = 1,
    n_vouchers: int = 0,
    n_taxa: int = 0,
) -> Dict[str, Any]:
    """Synthesize synchronized figure caption and methods paragraph matching exact active panels."""
    genus = str(manifest.get("target_genus") or "Vascular Plant").strip()
    bauplan = str(manifest.get("bauplan_display_name") or manifest.get("bauplan_id") or "vascular plant")
    evo = manifest.get("evolutionary_mode_spec") or {}
    evo_lbl = str(evo.get("label") or manifest.get("evolutionary_mode") or "Bifurcating Sexual MSC")
    proj = manifest.get("map_projection") or {}
    crs_lbl = str(proj.get("crs_label") or "Equal-Area LAEA")
    slots = list(figure_plan.get("slots") or ())
    active_streams = list(manifest.get("active_streams") or ())
    scale_mm = bool(manifest.get("scale_calibrated_mm", True))
    single_cap = bool(manifest.get("single_locus_cap_active", False))
    gbif_doi = str(manifest.get("gbif_download_doi") or "")
    n_ent = len(entity_summary or ())

    letters = "ABCDEF"
    panel_clauses: List[str] = []
    for idx, sl in enumerate(slots[: len(letters)]):
        ltr = letters[idx]
        title = str(sl.get("title") or sl.get("panel_kind") or "Panel")
        note = str(sl.get("note") or "").strip()
        panel_clauses.append(f"({ltr}) {title}" + (f" [{note}]" if note else ""))

    header = (
        f"Figure {int(figure_number)}. Integrative taxonomic synthesis and candidate novel-lineage evaluation in *{genus}* "
        f"({bauplan}; {n_vouchers} vouchers across {max(1, n_taxa)} taxa"
        + (f", {n_ent} putative novel entities" if n_ent > 0 else "")
        + "). "
    )
    caption_text = header + " ".join(panel_clauses) + "."
    if not scale_mm:
        caption_text += " Physical size metrics were locked by the Scale Calibration Firewall; shape-only descriptors were analyzed."
    if single_cap:
        caption_text += " Single-locus barcode splits without nuclear data are capped at candidate status pending nuclear corroboration."

    methods_parts: List[str] = [
        f"Integrative delimitation for *{genus}* ({bauplan}) was conducted in Plantmatics 2.0 under the {evo_lbl} framework across {len(active_streams)} active evidence stream(s) ({', '.join(active_streams) if active_streams else 'Morphology'})."
    ]
    m_src = str(manifest.get("primary_morph_source") or "none")
    if m_src != "none":
        methods_parts.append(
            f"Phenotypic variation was summarized via {m_src.replace('_', ' ')} "
            + ("with verified millimeter scale calibration." if scale_mm else "under scale-free shape constraints (uncalibrated cohort).")
        )
    if manifest.get("has_georeferenced_points"):
        methods_parts.append(f"Spatial occurrences were projected in {crs_lbl} with global Index Herbariorum rooftop coordinate quarantine.")
    mol_t = str(manifest.get("molecular_tier") or "none")
    if mol_t != "none":
        methods_parts.append(f"Molecular lineage divergence was evaluated at tier `{mol_t}`.")
    if gbif_doi:
        methods_parts.append(f"Occurrence records are archived under GBIF DOI {gbif_doi}.")

    size_spec = figure_plan.get("journal_preset") or {}
    methods_parts.append(
        f"Publication plates were rendered at 300 DPI ({size_spec.get('label', 'Full Monograph')}, palette `{figure_plan.get('palette_id', 'okabe_ito')}`) using adaptive slot routing with zero empty placeholder panels."
    )

    if single_cap:
        methods_parts.append("Single-locus barcode splits without nuclear data are capped pending multi-locus nuclear corroboration.")

    return {
        "caption_markdown": caption_text,
        "figure_caption": caption_text,
        "methods_paragraph": " ".join(methods_parts),
        "methods_snippet": " ".join(methods_parts),
        "panel_labels": [f"{letters[i]}: {s.get('title')}" for i, s in enumerate(slots[: len(letters)])],
        "panel_letters": [letters[i] for i in range(min(len(slots), len(letters)))],
        "crs_label": crs_lbl,
        "evolutionary_mode": evo_lbl,
    }


def _rows_to_csv_bytes(rows: Sequence[Mapping[str, Any]], fallback_headers: Sequence[str]) -> bytes:
    buf = io.StringIO()
    if rows:
        cols: List[str] = []
        seen: set[str] = set()
        for r in rows:
            for k in r.keys():
                if k not in seen and not str(k).startswith("_"):
                    seen.add(k)
                    cols.append(str(k))
    else:
        cols = list(fallback_headers)
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for r in rows:
        writer.writerow({c: r.get(c, "") for c in cols})
    return buf.getvalue().encode("utf-8")


def export_tidy_plot_data_bundle(
    output_zip_path: Path,
    *,
    manifest: Optional[Mapping[str, Any]] = None,
    figure_plan: Optional[Mapping[str, Any]] = None,
    vouchers: Sequence[Mapping[str, Any]] = (),
    entity_summary: Sequence[Mapping[str, Any]] = (),
    entities: Optional[Sequence[Mapping[str, Any]]] = None,
    key_characters: Sequence[Mapping[str, Any]] = (),
    diagnostic_characters: Optional[Sequence[Mapping[str, Any]]] = None,
    caption_payload: Optional[Mapping[str, Any]] = None,
    caption_bundle: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Export clean, tidy CSV tables + palette/caption JSON inside a `.zip` for external plotting tools."""
    manifest = manifest or {}
    figure_plan = figure_plan or {}
    entity_summary = entities if entities is not None else entity_summary
    key_characters = diagnostic_characters if diagnostic_characters is not None else key_characters
    caption_payload = caption_bundle if caption_bundle is not None else caption_payload
    dst = Path(output_zip_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.parent / f"{dst.name}.{os.getpid()}.tmp"

    morph_rows: List[Dict[str, Any]] = []
    spatial_rows: List[Dict[str, Any]] = []
    for v in vouchers:
        cat = v.get("catalogNumber", "")
        sp = v.get("species_standardized") or v.get("scientificName") or ""
        morph_rows.append({
            "catalogNumber": cat,
            "species_standardized": sp,
            "recommended_taxon": v.get("recommended_taxon", sp),
            "triage_status": v.get("triage_status", ""),
            "axis1_x": v.get("can1", v.get("GPA_PC1", v.get("FAMD_Dim1", v.get("PC1", "")))),
            "axis2_y": v.get("can2", v.get("GPA_PC2", v.get("FAMD_Dim2", v.get("PC2", "")))),
            "axis_source": manifest.get("primary_morph_source", "PC1_PC2"),
            "is_type_specimen": int(bool(v.get("is_type_specimen"))),
        })
        if v.get("decimalLatitude") is not None and v.get("decimalLongitude") is not None:
            spatial_rows.append({
                "catalogNumber": cat,
                "species_standardized": sp,
                "institutionCode": v.get("institutionCode", ""),
                "countryCode": v.get("countryCode", ""),
                "decimalLatitude": v.get("decimalLatitude"),
                "decimalLongitude": v.get("decimalLongitude"),
                "triage_status": v.get("triage_status", ""),
                "tdwg_range_status": v.get("tdwg_range_status", ""),
                "is_type_specimen": int(bool(v.get("is_type_specimen"))),
            })

    readme_txt = (
        "Plantmatics 2.0 Tidy Plot-Data Export Bundle\n"
        "============================================\n"
        "Files included for recreating or customizing figures in R (ggplot2), Python, Illustrator, or Prism:\n"
        "  1. morphospace_coords.csv        - Per-voucher ordination axes matching active Step 04 analysis\n"
        "  2. spatial_distribution.csv      - Georeferenced occurrence coordinates and curation calls\n"
        "  3. novel_taxa_consensus.csv      - Entity-level multi-stream verdicts, molecular metrics, and checklists\n"
        "  4. diagnostic_key_characters.csv - Ranked continuous and discrete diagnostic characters\n"
        "  5. palette_and_caption.json      - Exact hex colors per taxon, CRS projection, and manuscript caption\n"
    )

    meta_json = {
        "target_genus": manifest.get("target_genus"),
        "evolutionary_mode": manifest.get("evolutionary_mode"),
        "map_projection": manifest.get("map_projection"),
        "journal_preset": figure_plan.get("journal_preset"),
        "palette_id": figure_plan.get("palette_id"),
        "taxon_palette": figure_plan.get("taxon_palette"),
        "active_slots": figure_plan.get("slots"),
        "caption_and_methods": caption_payload or {},
    }

    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("morphospace_coords.csv", _rows_to_csv_bytes(morph_rows, ("catalogNumber", "species_standardized", "axis1_x", "axis2_y")))
        zf.writestr("spatial_distribution.csv", _rows_to_csv_bytes(spatial_rows, ("catalogNumber", "species_standardized", "decimalLatitude", "decimalLongitude")))
        zf.writestr("novel_taxa_consensus.csv", _rows_to_csv_bytes(entity_summary, ("novel_entity_id", "recommended_rank", "target_parent_or_sister", "consensus_fraction")))
        zf.writestr("diagnostic_key_characters.csv", _rows_to_csv_bytes(key_characters, ("trait", "trait_type", "effect_size", "p_value")))
        zf.writestr("palette_and_caption.json", json.dumps(meta_json, indent=2, sort_keys=True) + "\n")
        zf.writestr("README_plot_data.txt", readme_txt)

    os.replace(tmp, dst)
    files_list = [
        "morphospace_coords.csv",
        "spatial_distribution.csv",
        "novel_taxa_consensus.csv",
        "diagnostic_key_characters.csv",
        "palette_and_caption.json",
        "README_plot_data.txt",
    ]
    return {
        "zip_path": str(dst),
        "bundle_path": str(dst),
        "size_bytes": dst.stat().st_size,
        "files": files_list,
        "n_files": len(files_list),
        "n_morph_rows": len(morph_rows),
        "n_spatial_rows": len(spatial_rows),
        "n_novel_entities": len(entity_summary),
    }
