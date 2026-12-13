"""TaxPub JATS XML, LaTeX, and pure-OOXML Word (.docx) botanical protologue exporters."""

from __future__ import annotations

import os
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Sequence, Tuple, Union
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape as xml_escape
import zipfile

from plantmatics.core.runtime.io_utils import atomic_write_text

TAXPUB_NS = "http://www.plazi.org/taxpub"
XLINK_NS = "http://www.w3.org/1999/xlink"


def build_comparative_diagnosis_table(
    focal_taxon: str,
    sister_taxa: Sequence[str],
    char_matrix: Mapping[str, Any],
) -> List[Dict[str, Any]]:
    """Build a side-by-side comparative diagnosis matrix across focal and sister taxa."""
    chars = list(char_matrix.get("characters") or [])
    mat = char_matrix.get("matrix") or {}
    cols = [focal_taxon] + [t for t in sister_taxa if t != focal_taxon]
    rows: List[Dict[str, Any]] = []
    for ch in chars:
        tk = ch["trait_key"]
        row: Dict[str, Any] = {
            "character": str(ch.get("label") or tk),
            "po_id": str(ch.get("po_id") or ""),
            "values": {},
        }
        for tx in cols:
            st = mat.get(tx, {}).get(tk)
            row["values"][tx] = st["interval_text"] if st else "NA"
        rows.append(row)
    return rows


def _split_taxon_parts(taxon: str) -> Tuple[str, str]:
    parts = str(taxon or "").strip().split()
    if len(parts) >= 2:
        return parts[0], " ".join(parts[1:])
    return (parts[0], "") if parts else ("Unknown", "sp.")


def export_taxpub_jats_xml(
    treatment: Mapping[str, Any],
    out_xml_path: Union[str, Path],
) -> str:
    """Export a schema-well-formed Pensoft/Plazi `TaxPub` JATS XML taxonomic treatment."""
    ET.register_namespace("tp", TAXPUB_NS)
    ET.register_namespace("xlink", XLINK_NS)

    taxon = str(treatment.get("taxon_name") or "Genus sp. nov.").strip()
    authorship = str(treatment.get("authorship") or "").strip()
    status_lbl = str(treatment.get("taxon_status") or "sp. nov.").strip()
    genus, epithet = _split_taxon_parts(taxon)

    article = ET.Element("article", {"article-type": "research-article"})
    body = ET.SubElement(article, "body")
    treat = ET.SubElement(body, f"{{{TAXPUB_NS}}}taxon-treatment")

    nom = ET.SubElement(treat, f"{{{TAXPUB_NS}}}nomenclature")
    tn = ET.SubElement(nom, f"{{{TAXPUB_NS}}}taxon-name")
    g_el = ET.SubElement(tn, f"{{{TAXPUB_NS}}}taxon-name-part", {"taxon-name-part-type": "genus"})
    g_el.text = genus
    s_el = ET.SubElement(tn, f"{{{TAXPUB_NS}}}taxon-name-part", {"taxon-name-part-type": "species"})
    s_el.text = epithet
    if authorship:
        au_el = ET.SubElement(nom, f"{{{TAXPUB_NS}}}taxon-authority")
        au_el.text = authorship
    if status_lbl:
        st_el = ET.SubElement(nom, f"{{{TAXPUB_NS}}}taxon-status")
        st_el.text = status_lbl

    for sec_type, field_key, heading in (
        ("type-material", "type_citation", "Type"),
        ("diagnosis", "diagnosis", "Diagnosis"),
        ("description", "description", "Description"),
        ("distribution", "distribution", "Distribution and Habitat"),
        ("material", "specimens_examined", "Specimens Examined"),
        ("etymology", "etymology", "Etymology"),
        ("conservation", "conservation_assessment", "Conservation Assessment"),
    ):
        txt = str(treatment.get(field_key) or "").strip()
        if not txt:
            continue
        sec = ET.SubElement(treat, f"{{{TAXPUB_NS}}}treatment-sec", {"sec-type": sec_type})
        t_el = ET.SubElement(sec, "title")
        t_el.text = heading
        p_el = ET.SubElement(sec, "p")
        p_el.text = txt

    diag_rows = list(treatment.get("comparative_table") or [])
    if diag_rows:
        sec_tbl = ET.SubElement(treat, f"{{{TAXPUB_NS}}}treatment-sec", {"sec-type": "comparative-table"})
        t_el = ET.SubElement(sec_tbl, "title")
        t_el.text = "Comparative Sister-Taxon Diagnosis"
        tw = ET.SubElement(sec_tbl, "table-wrap")
        tbl = ET.SubElement(tw, "table")
        taxa_cols = list((diag_rows[0].get("values") or {}).keys())
        thead = ET.SubElement(tbl, "thead")
        tr_h = ET.SubElement(thead, "tr")
        for h_txt in ["Character"] + taxa_cols:
            th = ET.SubElement(tr_h, "th")
            th.text = h_txt
        tbody = ET.SubElement(tbl, "tbody")
        for dr in diag_rows:
            tr = ET.SubElement(tbody, "tr")
            td0 = ET.SubElement(tr, "td")
            td0.text = str(dr.get("character") or "")
            for tx in taxa_cols:
                td = ET.SubElement(tr, "td")
                td.text = str((dr.get("values") or {}).get(tx, "NA"))

    ET.indent(article, space="  ")
    xml_str = '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(article, encoding="unicode") + "\n"
    # Verify XML round-trip parse before writing
    ET.fromstring(xml_str.encode("utf-8"))
    out_p = Path(out_xml_path)
    atomic_write_text(out_p, xml_str)
    return str(out_p)


def _tex_escape(txt: str) -> str:
    rep = (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("$", r"\$"), ("#", r"\#"), ("_", r"\_"), ("{", r"\{"), ("}", r"\}"))
    s = str(txt or "")
    for a, b in rep:
        s = s.replace(a, b)
    return s


def export_protologue_latex(treatment: Mapping[str, Any], out_tex_path: Union[str, Path]) -> str:
    """Export a clean LaTeX monograph protologue and comparative diagnosis table."""
    taxon = str(treatment.get("taxon_name") or "Genus sp. nov.").strip()
    authorship = str(treatment.get("authorship") or "").strip()
    status_lbl = str(treatment.get("taxon_status") or "sp. nov.").strip()
    lines: List[str] = [
        r"\documentclass[11pt]{article}",
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage{booktabs}",
        r"\begin{document}",
        rf"\section*{{\textit{{{_tex_escape(taxon)}}} {_tex_escape(authorship)}, \textbf{{{_tex_escape(status_lbl)}}}}}",
        "",
    ]
    for title, key in (
        ("Type", "type_citation"),
        ("Diagnosis", "diagnosis"),
        ("Description", "description"),
        ("Distribution and Habitat", "distribution"),
        ("Conservation Assessment", "conservation_assessment"),
        ("Specimens Examined", "specimens_examined"),
    ):
        body = str(treatment.get(key) or "").strip()
        if body:
            lines.append(rf"\subsection*{{{title}}}")
            lines.append(_tex_escape(body))
            lines.append("")

    diag_rows = list(treatment.get("comparative_table") or [])
    if diag_rows:
        taxa_cols = list((diag_rows[0].get("values") or {}).keys())
        col_spec = "l" + ("l" * len(taxa_cols))
        lines.append(r"\subsection*{Comparative Diagnosis}")
        lines.append(rf"\begin{{tabular}}{{{col_spec}}}")
        lines.append(r"\toprule")
        hdr = " & ".join([r"\textbf{Character}"] + [rf"\textit{{{_tex_escape(tx)}}}" for tx in taxa_cols]) + r" \\"
        lines.append(hdr)
        lines.append(r"\midrule")
        for dr in diag_rows:
            vals = [str((dr.get("values") or {}).get(tx, "NA")) for tx in taxa_cols]
            lines.append(" & ".join([_tex_escape(str(dr.get("character") or ""))] + [_tex_escape(v) for v in vals]) + r" \\")
        lines.append(r"\bottomrule")
        lines.append(r"\end{tabular}")
        lines.append("")

    lines.append(r"\end{document}")
    out_p = Path(out_tex_path)
    atomic_write_text(out_p, "\n".join(lines) + "\n")
    return str(out_p)


def _docx_paragraph_xml(text: str, *, bold: bool = False, italic: bool = False, size_half_pt: int = 22) -> str:
    rpr = f"<w:rPr>{'<w:b/>' if bold else ''}{'<w:i/>' if italic else ''}<w:sz w:val=\"{int(size_half_pt)}\"/></w:rPr>"
    # Support simple markdown *italic* spans inside body paragraphs
    parts = re.split(r"(\*[^*]+\*)", str(text or ""))
    runs: List[str] = []
    for part in parts:
        if not part:
            continue
        if part.startswith("*") and part.endswith("*") and len(part) >= 3:
            inner = xml_escape(part[1:-1])
            runs.append(f"<w:r><w:rPr><w:i/><w:sz w:val=\"{int(size_half_pt)}\"/></w:rPr><w:t xml:space=\"preserve\">{inner}</w:t></w:r>")
        else:
            runs.append(f"<w:r>{rpr}<w:t xml:space=\"preserve\">{xml_escape(part)}</w:t></w:r>")
    return f"<w:p>{''.join(runs)}</w:p>"


def export_protologue_docx(treatment: Mapping[str, Any], out_docx_path: Union[str, Path]) -> str:
    """Export a standards-compliant OOXML Word (`.docx`) protologue archive using Python stdlib only."""
    taxon = str(treatment.get("taxon_name") or "Genus sp. nov.").strip()
    authorship = str(treatment.get("authorship") or "").strip()
    status_lbl = str(treatment.get("taxon_status") or "sp. nov.").strip()

    body_parts: List[str] = [
        _docx_paragraph_xml(f"*{taxon}* {authorship} {status_lbl}".strip(), bold=True, size_half_pt=28)
    ]
    for heading, key in (
        ("Type", "type_citation"),
        ("Diagnosis", "diagnosis"),
        ("Description", "description"),
        ("Distribution and Habitat", "distribution"),
        ("Conservation Assessment", "conservation_assessment"),
        ("Dichotomous Key", "key_markdown"),
        ("Specimens Examined", "specimens_examined"),
    ):
        txt = str(treatment.get(key) or "").strip()
        if not txt:
            continue
        body_parts.append(_docx_paragraph_xml(heading, bold=True, size_half_pt=24))
        for para in txt.splitlines():
            if para.strip():
                body_parts.append(_docx_paragraph_xml(para.strip(), size_half_pt=22))

    diag_rows = list(treatment.get("comparative_table") or [])
    if diag_rows:
        taxa_cols = list((diag_rows[0].get("values") or {}).keys())
        body_parts.append(_docx_paragraph_xml("Comparative Sister-Taxon Diagnosis", bold=True, size_half_pt=24))
        t_rows: List[str] = []
        hdr_cells = "".join(
            f"<w:tc>{_docx_paragraph_xml(h, bold=True, italic=(idx > 0), size_half_pt=20)}</w:tc>"
            for idx, h in enumerate(["Character"] + taxa_cols)
        )
        t_rows.append(f"<w:tr>{hdr_cells}</w:tr>")
        for dr in diag_rows:
            cells = [f"<w:tc>{_docx_paragraph_xml(str(dr.get('character') or ''), size_half_pt=20)}</w:tc>"]
            for tx in taxa_cols:
                cells.append(f"<w:tc>{_docx_paragraph_xml(str((dr.get('values') or {}).get(tx, 'NA')), size_half_pt=20)}</w:tc>")
            t_rows.append(f"<w:tr>{''.join(cells)}</w:tr>")
        body_parts.append(f"<w:tbl>{''.join(t_rows)}</w:tbl>")

    doc_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
        f"<w:body>{''.join(body_parts)}<w:sectPr/></w:body></w:document>"
    )
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
        "</Types>"
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
        "</Relationships>"
    )

    out_p = Path(out_docx_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = out_p.parent / f"{out_p.name}.{os.getpid()}.tmp.docx"
    with zipfile.ZipFile(tmp_p, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", rels_xml)
        zf.writestr("word/document.xml", doc_xml)
    os.replace(tmp_p, out_p)
    return str(out_p)
