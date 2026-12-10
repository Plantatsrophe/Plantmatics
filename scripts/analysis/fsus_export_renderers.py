"""
Synchronized multi-format Weakley FSUS key and species-account renderers:
non-collapsing hanging-indent Markdown (`.md`), tab-indented Word plain text (`.txt`),
and relational FloraManager couplet tables (`.tsv`).
"""

from __future__ import annotations

import csv
import os
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from scripts.analysis.fsus_botanical_priors import (
    format_icn_italic_binomial_or_trinomial,
)
from scripts.analysis.fsus_dichotomous_key_engine import (
    CoupletLead,
    build_fsus_key_graph,
)
from scripts.analysis.fsus_taxon_profiler import (
    TaxonFieldProfile,
    format_fsus_account_distribution,
)

FLORAMANAGER_TSV_COLS: Tuple[str, ...] = (
    "key_scope",
    "parent_species",
    "couplet_id",
    "lead_num",
    "parent_couplet_id",
    "indent_depth",
    "lead_text",
    "bracket_cue",
    "next_couplet_id",
    "target_taxon",
    "in_part_note",
)


def atomic_write_text(path: Path, text: str) -> None:
    """Write text atomically via PID-suffixed temp file to prevent concurrent collisions."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.parent / f"{target.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, target)


def strip_markdown_italics(text: str) -> str:
    """Strip Markdown bold/italic asterisks and HTML em-space entities for plain-text FSUS drafts."""
    s = str(text or "").replace("&emsp;", "\t")
    s = re.sub(r"\*{1,3}([^*]+)\*{1,3}", r"\1", s)
    return s


def render_key_graph_markdown(leads: Sequence[CoupletLead]) -> List[str]:
    """Render non-collapsing `&emsp;` hanging-indent Markdown lines with `1.` periods and leader dots."""
    lines: List[str] = []
    for ld in leads:
        ind = "&emsp;" * ld.indent_depth
        cue = f" [{ld.bracket_cue}]" if ld.bracket_cue else ""
        if ld.target_taxon:
            lines.append(f"{ind}{ld.couplet_id}. {ld.lead_text}{cue} ... {ld.target_taxon}  ")
        else:
            lines.append(f"{ind}{ld.couplet_id}. {ld.lead_text}{cue}.  ")
    return lines


def render_key_graph_plaintext(leads: Sequence[CoupletLead]) -> List[str]:
    """Render clean tab-indented plain-text FSUS key lines ready for Word / FloraManager drafts."""
    lines: List[str] = []
    for ld in leads:
        ind = "\t" * ld.indent_depth
        txt = strip_markdown_italics(ld.lead_text)
        cue = f" [{strip_markdown_italics(ld.bracket_cue)}]" if ld.bracket_cue else ""
        if ld.target_taxon_plain:
            lines.append(f"{ind}{ld.couplet_id}. {txt}{cue} ... {ld.target_taxon_plain}")
        else:
            lines.append(f"{ind}{ld.couplet_id}. {txt}{cue}.")
    return lines


def build_floramanager_tsv_rows(
    leads: Sequence[CoupletLead],
    *,
    key_scope: str,
    parent_species: str = "",
) -> List[Dict[str, Any]]:
    """Serialize a `CoupletLead` graph into relational FloraManager TSV rows."""
    rows: List[Dict[str, Any]] = []
    for ld in leads:
        rows.append({
            "key_scope": key_scope,
            "parent_species": parent_species,
            "couplet_id": ld.couplet_id,
            "lead_num": ld.lead_num,
            "parent_couplet_id": "" if ld.parent_couplet_id is None else ld.parent_couplet_id,
            "indent_depth": ld.indent_depth,
            "lead_text": strip_markdown_italics(ld.lead_text),
            "bracket_cue": strip_markdown_italics(ld.bracket_cue),
            "next_couplet_id": "" if ld.next_couplet_id is None else ld.next_couplet_id,
            "target_taxon": ld.target_taxon_plain,
            "in_part_note": ld.in_part_note,
        })
    return rows


def write_floramanager_couplets_tsv(rows: Sequence[Mapping[str, Any]], out_tsv: Path) -> None:
    """Write normalized FloraManager couplet rows atomically as UTF-8 TSV."""
    target = Path(out_tsv)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.parent / f"{target.name}.{os.getpid()}.tmp"
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(FLORAMANAGER_TSV_COLS), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FLORAMANAGER_TSV_COLS})
    os.replace(tmp, target)


def render_fsus_account_paragraph(
    prof: TaxonFieldProfile,
    *,
    fsus_only: bool = False,
    include_morph: bool = True,
    plain_text: bool = False,
) -> str:
    """Render one standalone non-bulleted Weakley FSUS species or varietal treatment paragraph."""
    cname = f", {prof.common_name}" if prof.common_name else ""
    header = f"{prof.terminal_citation}{cname}."
    dist = format_fsus_account_distribution(prof, fsus_only=fsus_only)
    hab = prof.habitat_phrase or "habitat details pending curatorial label review"
    keep_cap = bool(re.match(r"^(?:[A-Z][a-z]+\s+[A-Z]|Appalachian|Coastal|Blue|Devonian|Piedmont|Ozark|Great|Lake|Atlantic|West)", hab))
    hab_low = (hab[0].lower() + hab[1:]) if (hab and not keep_cap) else hab
    if prof.soil_ph_range and "pH" not in hab_low:
        hab_low = f"{hab_low} ({prof.soil_ph_range})"
    eco_sent = f"{dist}: {hab_low}." if dist else f"{hab_low}."
    fl_sent = f" {prof.flowering_months}." if prof.flowering_months else ""
    morph_sent = f" {prof.morph_summary}" if (include_morph and prof.morph_summary) else ""
    cyto_sent = f" 2n = {prof.cytotypes}." if prof.cytotypes else ""
    pending_note = (
        " Retained at varietal rank pending targeted genomic and ecological verification."
        if prof.taxonomic_verdict == "Retain_Recognized_Variety_Pending_Evidence"
        else ""
    )

    syn_items: List[str] = []
    if prof.synonymy_bracket:
        inner = prof.synonymy_bracket.strip("[]").strip()
        if inner:
            syn_items.append(inner)
    for lsyn in prof.lumped_synonyms[:6]:
        if lsyn and lsyn not in syn_items:
            syn_items.append(f"> {lsyn}")
    syn_tail = f" [{'; '.join(syn_items)}]" if syn_items else ""

    para = f"{header} {eco_sent}{fl_sent}{morph_sent}{cyto_sent}{pending_note}{syn_tail}"
    para = re.sub(r"\.\.", ".", para)
    return strip_markdown_italics(para) if plain_text else para


def render_fsus_taxon_accounts_lines(
    profiles: Sequence[TaxonFieldProfile],
    heading: str = "### FSUS Taxon Accounts and Synonymy",
    *,
    fsus_only: bool = False,
    include_morph: bool = True,
) -> List[str]:
    """Render standalone non-bulleted Weakley FSUS taxon accounts sorted by taxon key."""
    if not profiles:
        return []
    lines: List[str] = [heading, ""] if heading else []
    for prof in sorted(profiles, key=lambda p: p.taxon_key):
        lines.append(render_fsus_account_paragraph(prof, fsus_only=fsus_only, include_morph=include_morph))
        lines.append("")
    return lines


def render_two_tier_fsus_bundle(
    *,
    genus_header: str,
    key_heading_md: str,
    key_heading_txt: str,
    intro_md: str,
    species_profiles: Sequence[TaxonFieldProfile],
    varieties_by_species: Mapping[str, Sequence[TaxonFieldProfile]],
    stage6_key_tables: Optional[Mapping[str, Sequence[Mapping[str, Any]]]] = None,
    fsus_only: bool = False,
    allow_multi_entry: bool = True,
    allow_small_n: bool = False,
) -> Tuple[str, str, List[Dict[str, Any]]]:
    """Build synchronized two-tier `(md_text, txt_text, tsv_rows)` FSUS key and species/varietal accounts."""
    sp_sorted = sorted(species_profiles, key=lambda p: p.taxon_key)
    main_leads = build_fsus_key_graph(
        sp_sorted, allow_multi_entry=allow_multi_entry, allow_small_n=allow_small_n
    )
    if not main_leads:
        return "", "", []

    md_lines: List[str] = [key_heading_md, ""]
    if intro_md:
        md_lines.extend([intro_md, ""])
    g_parts = genus_header.split(" ", 1)
    g_md = f"***{g_parts[0]}*** **{g_parts[1]}**" if (len(g_parts) == 2 and not genus_header.startswith("*")) else genus_header
    md_lines.extend([
        g_md,
        "",
        "**Key to *Packera***",
        "",
        *render_key_graph_markdown(main_leads),
        "",
        "### Taxonomic Accounts",
        "",
    ])

    txt_lines: List[str] = [
        strip_markdown_italics(genus_header),
        "",
        key_heading_txt,
        "",
        *render_key_graph_plaintext(main_leads),
        "",
        "Taxonomic Accounts",
        "",
    ]

    tsv_rows: List[Dict[str, Any]] = build_floramanager_tsv_rows(
        main_leads, key_scope="genus", parent_species="Packera"
    )

    s6_map = stage6_key_tables or {}
    for sp_prof in sp_sorted:
        md_lines.append(render_fsus_account_paragraph(sp_prof, fsus_only=fsus_only, include_morph=True, plain_text=False))
        md_lines.append("")
        txt_lines.append(render_fsus_account_paragraph(sp_prof, fsus_only=fsus_only, include_morph=True, plain_text=True))
        txt_lines.append("")

        child_vars = list(varieties_by_species.get(sp_prof.parent_species) or [])
        if len(child_vars) >= 2:
            var_leads = build_fsus_key_graph(
                child_vars,
                allow_multi_entry=False,
                stage6_key_rows=s6_map.get(sp_prof.parent_species),
                allow_small_n=allow_small_n,
            )
            if var_leads:
                sp_it = format_icn_italic_binomial_or_trinomial(sp_prof.parent_species)
                md_lines.extend([
                    f"**Key to the varieties of {sp_it}**",
                    "",
                    *render_key_graph_markdown(var_leads),
                    "",
                ])
                txt_lines.extend([
                    f"Key to the varieties of {sp_prof.parent_species}",
                    "",
                    *render_key_graph_plaintext(var_leads),
                    "",
                ])
                tsv_rows.extend(
                    build_floramanager_tsv_rows(
                        var_leads, key_scope="variety", parent_species=sp_prof.parent_species
                    )
                )
                for vp in sorted(child_vars, key=lambda p: p.taxon_key):
                    md_lines.append(render_fsus_account_paragraph(vp, fsus_only=fsus_only, include_morph=True, plain_text=False))
                    md_lines.append("")
                    txt_lines.append(render_fsus_account_paragraph(vp, fsus_only=fsus_only, include_morph=True, plain_text=True))
                    txt_lines.append("")

    md_text = "\n".join(md_lines).strip() + "\n"
    txt_text = "\n".join(txt_lines).strip() + "\n"
    return md_text, txt_text, tsv_rows


def write_fsus_bundle_files(
    stem_path: Path,
    md_text: str,
    txt_text: str,
    tsv_rows: Sequence[Mapping[str, Any]],
) -> Tuple[Path, Path, Path]:
    """Write synchronized `.md`, `.txt`, and `.tsv` files atomically from a base path stem."""
    base = Path(stem_path)
    md_p = base.with_suffix(".md")
    txt_p = base.with_suffix(".txt")
    tsv_p = base.with_suffix(".tsv")
    atomic_write_text(md_p, md_text)
    atomic_write_text(txt_p, txt_text)
    write_floramanager_couplets_tsv(tsv_rows, tsv_p)
    return md_p, txt_p, tsv_p
