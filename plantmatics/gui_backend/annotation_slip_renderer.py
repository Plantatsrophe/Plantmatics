#!/usr/bin/env python3
"""Pixel-wrapped 300-DPI 10-up US Letter archival herbarium annotation slip renderer."""

from __future__ import annotations

from datetime import datetime, timezone
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from PIL import Image, ImageDraw, ImageFont

DEFAULT_HERBARIUM_HEADER = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"


def _load_font(size: int, italic: bool = False, bold: bool = False) -> ImageFont.ImageFont:
    cands = (
        ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf", "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"]
        if italic else (
            ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf", "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf"]
            if bold else [
                "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
                "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
            ]
        )
    )
    for fp in cands:
        if Path(fp).is_file():
            try:
                return ImageFont.truetype(fp, size=size)
            except OSError:
                continue
    return ImageFont.load_default()


def _text_px_w(draw: ImageDraw.ImageDraw, text: str, font: ImageFont.ImageFont) -> float:
    return float(draw.textlength(text, font=font))


def _fit_single_line_font(
    draw: ImageDraw.ImageDraw, text: str, max_w: float, start_px: int, min_px: int, *, bold: bool = False,
) -> ImageFont.ImageFont:
    for sz in range(start_px, min_px - 1, -2):
        fnt = _load_font(sz, bold=bold)
        if _text_px_w(draw, text, fnt) <= max_w:
            return fnt
    return _load_font(min_px, bold=bold)


def _wrap_text_px(
    draw: ImageDraw.ImageDraw, text: str, font: ImageFont.ImageFont, max_w: float, max_lines: int = 3,
) -> List[str]:
    """Wrap text strictly inside `max_w` pixels via Pillow glyph measurement."""
    clean = " ".join(str(text or "").split())
    if not clean:
        return []
    words = clean.split(" ")
    lines: List[str] = []
    cur = ""
    for w in words:
        cand = f"{cur} {w}".strip() if cur else w
        if _text_px_w(draw, cand, font) <= max_w:
            cur = cand
            continue
        if cur:
            lines.append(cur)
            cur = ""
        if _text_px_w(draw, w, font) <= max_w:
            cur = w
        else:
            buf = ""
            for ch in w:
                if _text_px_w(draw, buf + ch, font) <= max_w:
                    buf += ch
                else:
                    if buf:
                        lines.append(buf)
                    buf = ch
            cur = buf
    if cur:
        lines.append(cur)
    if len(lines) <= max_lines:
        return lines
    kept = lines[:max_lines]
    last = kept[-1]
    while last and _text_px_w(draw, f"{last}...", font) > max_w:
        last = last[:-1].rstrip(" ,;:-")
    kept[-1] = f"{last}..." if last else "..."
    return kept


def _classify_icn_tokens(taxon: str) -> List[Tuple[str, bool]]:
    """Mark Latin binomial/epithet tokens italic and rank/authorship/bracket tokens upright."""
    toks = " ".join(str(taxon or "").split()).split(" ")
    out: List[Tuple[str, bool]] = []
    in_bracket = False
    after_rank = False
    seen_epithet = False
    for idx, tok in enumerate(toks):
        low = tok.lower().rstrip(",.;:")
        if tok.startswith("[") or tok.startswith("("):
            in_bracket = True
        if in_bracket:
            out.append((tok, False))
            if tok.endswith("]") or tok.endswith(")"):
                in_bracket = False
            continue
        if low in {"var.", "subsp.", "ssp.", "f.", "sp.", "nov.", "comb.", "ined.", "sensu", "stricto", "cf.", "aff.", "x", "×"}:
            out.append((tok, False))
            after_rank = low in {"var.", "subsp.", "ssp.", "f."}
            continue
        if idx == 0 or (idx == 1 and tok[0].islower()) or (after_rank and tok[0].islower()):
            out.append((tok, True))
            if idx == 1:
                seen_epithet = True
            after_rank = False
            continue
        out.append((tok, False if (seen_epithet or tok[0].isupper()) else True))
    return out


def _wrap_icn_taxon_lines(
    draw: ImageDraw.ImageDraw, taxon: str, f_it: ImageFont.ImageFont, f_up: ImageFont.ImageFont, max_w: float, max_lines: int = 3,
) -> List[List[Tuple[str, bool]]]:
    tokens = _classify_icn_tokens(taxon)
    sp_w = _text_px_w(draw, " ", f_up)
    lines: List[List[Tuple[str, bool]]] = []
    cur: List[Tuple[str, bool]] = []
    cur_w = 0.0
    for tok, is_it in tokens:
        fnt = f_it if is_it else f_up
        tw = _text_px_w(draw, tok, fnt)
        add_w = (sp_w if cur else 0.0) + tw
        if cur and (cur_w + add_w) > max_w:
            lines.append(cur)
            cur = []
            cur_w = 0.0
        if tw <= max_w:
            cur.append((tok, is_it))
            cur_w += (sp_w if len(cur) > 1 else 0.0) + tw
        else:
            buf = ""
            for ch in tok:
                if _text_px_w(draw, buf + ch, fnt) <= max_w:
                    buf += ch
                else:
                    if buf:
                        lines.append([(buf, is_it)])
                    buf = ch
            if buf:
                cur = [(buf, is_it)]
                cur_w = _text_px_w(draw, buf, fnt)
    if cur:
        lines.append(cur)
    return lines[:max_lines]


def render_archival_annotation_slips(
    entries: Sequence[Mapping[str, Any]],
    *,
    out_png_path: Optional[Union[str, Path]] = None,
    out_pdf_path: Optional[Union[str, Path]] = None,
    herbarium_header: str = DEFAULT_HERBARIUM_HEADER,
    dpi: int = 300,
) -> Dict[str, Any]:
    """Render pixel-wrapped 300-DPI archival herbarium annotation slips (10 per US Letter page)."""
    if not entries:
        return {"n_slips": 0, "n_pages": 0, "png_paths": [], "pdf_path": None}

    page_w, page_h = int(8.5 * dpi), int(11.0 * dpi)
    margin_x, margin_y = int(0.45 * dpi), int(0.45 * dpi)
    gap_x, gap_y = int(0.20 * dpi), int(0.18 * dpi)
    cols, rows = 2, 5
    slip_w = (page_w - 2 * margin_x - (cols - 1) * gap_x) // cols
    slip_h = (page_h - 2 * margin_y - (rows - 1) * gap_y) // rows
    pad_x = int(0.11 * dpi)
    inner_w = float(slip_w - 2 * pad_x - 6)
    f_body = _load_font(int(0.092 * dpi))
    f_small = _load_font(int(0.076 * dpi))
    f_foot = _load_font(int(0.070 * dpi))
    hdr_txt = " ".join(str(herbarium_header or DEFAULT_HERBARIUM_HEADER).split())

    pages: List[Image.Image] = []
    per_page = cols * rows
    for p_start in range(0, len(entries), per_page):
        chunk = entries[p_start : p_start + per_page]
        canvas = Image.new("RGB", (page_w, page_h), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        f_hdr = _fit_single_line_font(draw, hdr_txt, inner_w, int(0.088 * dpi), int(0.062 * dpi), bold=True)
        for idx, rec in enumerate(chunk):
            r_i, c_i = divmod(idx, cols)
            x0, y0 = margin_x + c_i * (slip_w + gap_x), margin_y + r_i * (slip_h + gap_y)
            x1, y1 = x0 + slip_w, y0 + slip_h
            draw.rectangle([x0, y0, x1, y1], fill=(252, 250, 244), outline=(45, 52, 58), width=3)
            hdr_lines = _wrap_text_px(draw, hdr_txt, f_hdr, inner_w, max_lines=2)
            cur_y = y0 + 20
            for hl in hdr_lines:
                draw.text((x0 + pad_x, cur_y), hl, fill=(35, 42, 48), font=f_hdr)
                cur_y += int(0.105 * dpi)
            rule_y = cur_y + 4
            draw.line([x0 + pad_x, rule_y, x1 - pad_x, rule_y], fill=(140, 134, 122), width=2)
            cur_y = rule_y + 12

            t_badge = str(rec.get("type_status_badge") or rec.get("type_status") or "").strip()
            if t_badge and t_badge.lower() not in {"none", "not a type", "false", "0"}:
                b_txt = f"TYPE DESIGNATION: {t_badge.upper()}"
                f_badge = _fit_single_line_font(draw, b_txt, inner_w - 16, int(0.080 * dpi), int(0.056 * dpi), bold=True)
                b_h = int(0.112 * dpi)
                draw.rectangle([x0 + pad_x, cur_y, x1 - pad_x, cur_y + b_h], fill=(254, 243, 199), outline=(180, 83, 9), width=2)
                draw.text((x0 + pad_x + 8, cur_y + int(0.015 * dpi)), b_txt, fill=(120, 53, 15), font=f_badge)
                cur_y += b_h + 8

            taxon = str(rec.get("species_standardized") or rec.get("scientificName") or "Unassigned").strip()
            cat = str(rec.get("catalogNumber") or "").strip()
            inst = str(rec.get("institutionCode") or "").strip()
            orig_tx = str(rec.get("original_taxon") or "").strip()
            det_by = str(rec.get("curator_name") or rec.get("identifiedBy") or rec.get("determiner") or "Pending Curator Approval").strip()
            orcid = str(rec.get("curator_orcid") or rec.get("orcid") or rec.get("identifiedByID") or "").strip()
            orcid_clean = orcid.replace("https://orcid.org/", "").replace("http://orcid.org/", "").strip()
            if orcid_clean and orcid_clean not in det_by:
                det_by = f"{det_by} (ORCID: {orcid_clean})"
            dt = str(rec.get("dateIdentified") or rec.get("created_at_utc") or datetime.now(timezone.utc).strftime("%Y-%m-%d"))[:10]
            note = str(rec.get("rationale") or rec.get("identificationRemarks") or "Integrative verification").strip()

            tx_px = int(0.132 * dpi)
            f_it, f_up = _load_font(tx_px, italic=True), _load_font(tx_px, italic=False)
            tx_lines = _wrap_icn_taxon_lines(draw, taxon, f_it, f_up, inner_w, max_lines=3)
            if len(tx_lines) > 2:
                tx_px = int(0.112 * dpi)
                f_it, f_up = _load_font(tx_px, italic=True), _load_font(tx_px, italic=False)
                tx_lines = _wrap_icn_taxon_lines(draw, taxon, f_it, f_up, inner_w, max_lines=3)
            sp_w = _text_px_w(draw, " ", f_up)
            for tl in tx_lines:
                cx = float(x0 + pad_x)
                for ti, (tok, is_it) in enumerate(tl):
                    fnt = f_it if is_it else f_up
                    if ti > 0:
                        cx += sp_w
                    draw.text((cx, cur_y), tok, fill=(18, 22, 26), font=fnt)
                    cx += _text_px_w(draw, tok, fnt)
                cur_y += int(tx_px * 1.18)

            cur_y += 8
            v_lbl = f"{inst} {cat}".strip() if inst and not cat.upper().startswith(inst.upper()) else cat
            orig_part = f" (Orig.: {orig_tx})" if orig_tx else ""
            meta_1 = f"Det.: {det_by}    Date: {dt}"
            meta_2 = f"Voucher: {v_lbl}{orig_part}"
            for ml in _wrap_text_px(draw, meta_1, f_body, inner_w, max_lines=2):
                draw.text((x0 + pad_x, cur_y), ml, fill=(28, 34, 40), font=f_body)
                cur_y += int(0.115 * dpi)
            for ml in _wrap_text_px(draw, meta_2, f_body, inner_w, max_lines=2):
                draw.text((x0 + pad_x, cur_y), ml, fill=(28, 34, 40), font=f_body)
                cur_y += int(0.115 * dpi)

            foot_y = y1 - int(0.135 * dpi)
            avail_note_h = max(0, foot_y - cur_y - 10)
            note_step = int(0.095 * dpi)
            max_n_lines = max(1, min(3, avail_note_h // max(1, note_step)))
            cur_y += 4
            for nl in _wrap_text_px(draw, f"Note: {note}", f_small, inner_w, max_lines=max_n_lines):
                if cur_y + note_step <= foot_y - 4:
                    draw.text((x0 + pad_x, cur_y), nl, fill=(72, 78, 84), font=f_small)
                    cur_y += note_step
            draw.text((x0 + pad_x, foot_y), "Plantmatics Archival Verification Ledger", fill=(110, 118, 124), font=f_foot)
        pages.append(canvas)

    png_paths: List[str] = []
    if out_png_path is not None:
        base_p = Path(out_png_path)
        base_p.parent.mkdir(parents=True, exist_ok=True)
        for pi, im in enumerate(pages):
            target = base_p if len(pages) == 1 else base_p.with_name(f"{base_p.stem}_p{pi + 1}{base_p.suffix}")
            tmp_p = target.parent / f"{target.name}.{os.getpid()}.tmp.png"
            im.save(tmp_p, format="PNG", dpi=(dpi, dpi))
            os.replace(tmp_p, target)
            png_paths.append(str(target))

    pdf_out_str: Optional[str] = None
    if out_pdf_path is not None:
        pdf_p = Path(out_pdf_path)
        pdf_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_pdf = pdf_p.parent / f"{pdf_p.name}.{os.getpid()}.tmp.pdf"
        pages[0].save(tmp_pdf, format="PDF", resolution=float(dpi), save_all=True, append_images=pages[1:])
        os.replace(tmp_pdf, pdf_p)
        pdf_out_str = str(pdf_p)

    return {"n_slips": len(entries), "n_pages": len(pages), "png_paths": png_paths, "pdf_path": pdf_out_str}
