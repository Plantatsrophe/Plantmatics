"""Self-contained IUCN Criterion B metrics, dichotomous key, ICN specimens, and 300-DPI PNG slips for pre-GUI Phase C3."""

from __future__ import annotations

from collections import defaultdict
from datetime import datetime, timezone
import math
import os
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from PIL import Image, ImageDraw, ImageFont
from shapely.geometry import MultiPoint

EARTH_RADIUS_KM = 6371.0088

_TRAIT_META: Dict[str, Dict[str, str]] = {
    "blade_length_mm": {"label": "Leaf lamina length", "unit": "mm"},
    "blade_width_mm": {"label": "Leaf lamina width", "unit": "mm"},
    "petiole_length_mm": {"label": "Petiole length", "unit": "mm"},
    "petiole_to_blade_ratio": {"label": "Petiole-to-blade length ratio", "unit": "ratio"},
    "aspect_ratio": {"label": "Lamina length-to-width ratio", "unit": "ratio"},
    "solidity": {"label": "Lamina lobing solidity", "unit": "index"},
    "plant_height_cm": {"label": "Plant shoot height", "unit": "cm"},
    "involucre_height_mm": {"label": "Involucre height", "unit": "mm"},
}

_DISCRETE_META_SKIP = frozenset({
    "species_standardized", "scientificName", "catalogNumber", "plant_individual_id",
    "decimalLatitude", "decimalLongitude", "year", "month", "day", "institutionCode",
    "recordedBy", "recordNumber", "eventDate", "countryCode", "country", "stateProvince",
    "county", "locality", "determiner_tier", "type_status", "triage_status",
    "image_path", "pixels_per_mm", "is_type_specimen", "identifiedBy", "qc_flag_reason",
    "exsiccatae_key", "concept_synonymy_status", "taxonomic_treatment_subtype",
    "is_centroid_or_inst_coord", "is_sensitive_locality", "is_calibrated_mm",
})


def _project_laea_km(coords_lat_lon: Sequence[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Project (lat, lon) points into cohort-centered spherical Lambert Azimuthal Equal-Area (km)."""
    if not coords_lat_lon:
        return []
    lats = [p[0] for p in coords_lat_lon]
    lons = [p[1] for p in coords_lat_lon]
    lat0 = math.radians(sorted(lats)[len(lats) // 2])
    lon0 = math.radians(sorted(lons)[len(lons) // 2])
    sin_p0, cos_p0 = math.sin(lat0), math.cos(lat0)
    out: List[Tuple[float, float]] = []
    for la_deg, lo_deg in coords_lat_lon:
        p, l_rad = math.radians(la_deg), math.radians(lo_deg)
        dl = l_rad - lon0
        sin_p, cos_p = math.sin(p), math.cos(p)
        denom = 1.0 + sin_p0 * sin_p + cos_p0 * cos_p * math.cos(dl)
        k_p = math.sqrt(2.0 / max(denom, 1e-12))
        x = EARTH_RADIUS_KM * k_p * cos_p * math.sin(dl)
        y = EARTH_RADIUS_KM * k_p * (cos_p0 * sin_p - sin_p0 * cos_p * math.cos(dl))
        out.append((x, y))
    return out


def _compute_min_covering_aoo_km2(xy_km: Sequence[Tuple[float, float]], cell_km: float = 2.0) -> Tuple[float, int]:
    """Compute IUCN v16 minimum-covering 2x2 km AOO across a 4x4 origin shift grid."""
    if not xy_km:
        return 0.0, 0
    best_cells = len(xy_km) + 1
    shifts = (0.0, 0.25 * cell_km, 0.50 * cell_km, 0.75 * cell_km)
    for dx in shifts:
        for dy in shifts:
            cells = {(int(math.floor((x + dx) / cell_km)), int(math.floor((y + dy) / cell_km))) for x, y in xy_km}
            if len(cells) < best_cells:
                best_cells = len(cells)
    return round(float(best_cells) * (cell_km * cell_km), 2), int(best_cells)


def _classify_iucn_b_and_natureserve(eoo_km2: float, aoo_km2: float, n_points: int) -> Tuple[str, str]:
    if n_points == 0:
        return "DD", "GU"
    ranks_order = {"CR": 0, "EN": 1, "VU": 2, "NT": 3, "LC": 4}
    b1 = "LC"
    if n_points >= 3:
        if eoo_km2 < 100.0:
            b1 = "CR"
        elif eoo_km2 < 5000.0:
            b1 = "EN"
        elif eoo_km2 < 20000.0:
            b1 = "VU"
        elif eoo_km2 < 30000.0:
            b1 = "NT"
    b2 = "CR" if aoo_km2 < 10.0 else ("EN" if aoo_km2 < 500.0 else ("VU" if aoo_km2 < 2000.0 else ("NT" if aoo_km2 < 3000.0 else "LC")))
    cat = b1 if ranks_order[b1] <= ranks_order[b2] else b2
    if cat == "CR" or aoo_km2 <= 20.0:
        g_rank = "G1"
    elif cat == "EN" or aoo_km2 <= 100.0:
        g_rank = "G2"
    elif cat == "VU" or aoo_km2 <= 500.0:
        g_rank = "G3"
    elif cat == "NT" or aoo_km2 <= 2000.0:
        g_rank = "G4"
    else:
        g_rank = "G5"
    return cat, g_rank


def compute_iucn_criterion_b_metrics(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    taxon_col: str = "species_standardized",
    cell_km: float = 2.0,
) -> Dict[str, Dict[str, Any]]:
    """Compute post-purification IUCN Criterion B (EOO, AOO) and NatureServe G-ranks per taxon."""
    pts_by_tx: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    sens_by_tx: Dict[str, bool] = defaultdict(bool)
    for v in vouchers:
        tx = str(v.get(taxon_col) or v.get("scientificName") or "").strip()
        if not tx:
            continue
        if bool(v.get("is_sensitive_locality")):
            sens_by_tx[tx] = True
        if bool(v.get("is_centroid_or_inst_coord")):
            continue
        try:
            la = float(v.get("decimalLatitude"))  # type: ignore[arg-type]
            lo = float(v.get("decimalLongitude"))  # type: ignore[arg-type]
        except (TypeError, ValueError):
            continue
        if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0:
            if not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                pts_by_tx[tx].append((la, lo))

    results: Dict[str, Dict[str, Any]] = {}
    for tx in sorted(set(pts_by_tx) | set(sens_by_tx)):
        uniq_pts = sorted({(round(la, 5), round(lo, 5)) for la, lo in pts_by_tx.get(tx, [])})
        xy = _project_laea_km(uniq_pts)
        eoo_km2 = round(float(MultiPoint(xy).convex_hull.area), 2) if len(xy) >= 3 else 0.0
        aoo_km2, n_cells = _compute_min_covering_aoo_km2(xy, cell_km=cell_km)
        cat, g_rank = _classify_iucn_b_and_natureserve(eoo_km2, aoo_km2, len(uniq_pts))
        req_redact = bool(sens_by_tx.get(tx, False) or cat in {"CR", "EN"} or g_rank in {"G1", "G2"})
        results[tx] = {
            "taxon": tx,
            "n_unique_localities": len(uniq_pts),
            "eoo_km2": eoo_km2,
            "aoo_km2": aoo_km2,
            "aoo_grid_cells": n_cells,
            "iucn_preliminary_category": cat,
            "natureserve_g_rank_est": g_rank,
            "requires_locality_redaction": req_redact,
        }
    return results


def _quantile(sorted_vals: Sequence[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return float("nan")
    if n == 1:
        return float(sorted_vals[0])
    pos = max(0.0, min(float(n - 1), q * (n - 1)))
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return float(sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac)


def build_empirical_po_character_matrix(
    records: Sequence[Mapping[str, Any]],
    *,
    taxon_col: str = "species_standardized",
) -> Dict[str, Any]:
    """Summarize specimen numeric trait distributions per taxon for post-recruitment dichotomous keys."""
    by_taxon: Dict[str, List[Mapping[str, Any]]] = defaultdict(list)
    cand_num: Set[str] = set()
    skip = set(_DISCRETE_META_SKIP) | {taxon_col}
    for rec in records:
        tx = str(rec.get(taxon_col) or rec.get("scientificName") or "").strip()
        if not tx:
            continue
        by_taxon[tx].append(rec)
        for k, v in rec.items():
            if k in skip or v is None or isinstance(v, (bool, dict, list)):
                continue
            try:
                fv = float(v)
                if math.isfinite(fv):
                    cand_num.add(k)
            except (TypeError, ValueError):
                pass

    taxa = sorted(by_taxon)
    characters: List[Dict[str, Any]] = []
    matrix: Dict[str, Dict[str, Dict[str, Any]]] = {tx: {} for tx in taxa}
    for tr in sorted(cand_num):
        meta = _TRAIT_META.get(tr) or {
            "label": tr.replace("_", " ").capitalize(),
            "unit": "mm" if tr.endswith("_mm") else ("cm" if tr.endswith("_cm") else ""),
        }
        num_by_tx: Dict[str, List[float]] = {}
        for tx in taxa:
            vals: List[float] = []
            for rec in by_taxon[tx]:
                raw = rec.get(tr)
                if raw in (None, "") or isinstance(raw, bool):
                    continue
                try:
                    fv = float(raw)
                    if math.isfinite(fv):
                        vals.append(fv)
                except (TypeError, ValueError):
                    pass
            if vals:
                num_by_tx[tx] = sorted(vals)
        if len(num_by_tx) >= 2:
            for tx, sv in num_by_tx.items():
                matrix[tx][tr] = {
                    "n": len(sv), "min": round(sv[0], 4), "q10": round(_quantile(sv, 0.10), 4),
                    "median": round(_quantile(sv, 0.50), 4), "q90": round(_quantile(sv, 0.90), 4), "max": round(sv[-1], 4),
                }
            characters.append({"trait_key": tr, **meta})
    return {"taxa": taxa, "characters": characters, "matrix": matrix}


def build_generic_dichotomous_leads(char_matrix: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Construct a binary dichotomous key graph from empirical taxon trait quantiles."""
    taxa = list(char_matrix.get("taxa") or [])
    chars = list(char_matrix.get("characters") or [])
    mat = char_matrix.get("matrix") or {}
    if len(taxa) < 2:
        return []
    leads: List[Dict[str, Any]] = []
    counter = [0]

    def _split(group: List[str], used: Set[str], depth: int, parent_cid: Optional[int]) -> Optional[int]:
        if len(group) <= 1:
            return None
        counter[0] += 1
        cid = counter[0]
        best_score = -1.0
        best_split: Optional[Tuple[Dict[str, Any], str, str, List[str], List[str]]] = None
        for ch in chars:
            tk = ch["trait_key"]
            meds = [(tx, float(mat[tx][tk]["median"])) for tx in group if tk in mat.get(tx, {})]
            if len(meds) < len(group):
                continue
            meds.sort(key=lambda x: x[1])
            unit_c = f" {ch['unit']}" if ch.get("unit") and ch["unit"] not in {"ratio", "index"} else ""
            span = max(1e-6, float(meds[-1][1]) - float(meds[0][1]))
            reuse_pen = 0.25 if tk in used else 0.0
            for idx in range(len(meds) - 1):
                g_lo = [m[0] for m in meds[: idx + 1]]
                g_hi = [m[0] for m in meds[idx + 1 :]]
                hi_lo = max(float(mat[t][tk]["q90"]) for t in g_lo)
                lo_hi = min(float(mat[t][tk]["q10"]) for t in g_hi)
                score = max(-1.0, min(1.0, (lo_hi - hi_lo) / span)) + 0.5 * (min(len(g_lo), len(g_hi)) / float(len(group))) - reuse_pen
                if score > best_score:
                    best_score = score
                    cut = 0.5 * (meds[idx][1] + meds[idx + 1][1])
                    lbl = str(ch.get("label") or tk)
                    best_split = (ch, f"{lbl} <= {cut:.2f}{unit_c}", f"{lbl} > {cut:.2f}{unit_c}", g_lo, g_hi)

        if best_split is None:
            mid = max(1, len(group) // 2)
            ch = {"trait_key": "morphology_complex"}
            lo_txt, hi_txt, g_lo, g_hi = "Diagnostic character complex matching first group", "Diagnostic character complex matching alternate group", group[:mid], group[mid:]
        else:
            ch, lo_txt, hi_txt, g_lo, g_hi = best_split
        next_used = set(used) | {str(ch["trait_key"])}
        for lead_num, (sub_g, txt) in enumerate(((g_lo, lo_txt), (g_hi, hi_txt)), start=1):
            entry_idx = len(leads)
            leads.append({
                "couplet_id": cid, "lead_num": lead_num, "parent_couplet_id": parent_cid,
                "indent_depth": depth, "lead_text": txt, "next_couplet_id": None,
                "target_taxon": sub_g[0] if len(sub_g) == 1 else "",
            })
            if len(sub_g) > 1:
                leads[entry_idx]["next_couplet_id"] = _split(sub_g, next_used, depth + 1, cid)
        return cid

    _split(taxa, set(), 0, None)
    return leads


def render_fsus_dichotomous_key(leads: Sequence[Mapping[str, Any]], *, title: str = "Post-Recruitment Dichotomous Key to Delimited Taxa") -> str:
    """Render an indented FSUS-style dichotomous key in Markdown."""
    lines: List[str] = [f"## {title} (FSUS)", ""]
    for ld in leads:
        cid = int(ld["couplet_id"])
        depth = int(ld.get("indent_depth") or 0)
        txt = str(ld["lead_text"])
        tgt = str(ld.get("target_taxon") or "").strip()
        ind = "&emsp;" * depth
        lines.append(f"{ind}{cid}. {txt} ... *{tgt}*  " if tgt else f"{ind}{cid}. {txt}.  ")
    return "\n".join(lines) + "\n"


def format_icn_specimens_examined(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    verified_catalog_numbers: Iterable[str] = (),
    redact_locality_details: bool = False,
) -> str:
    """Format hierarchical ICN Specimens Examined prose marking recruited sheets with `!`."""
    verified = {str(c).strip() for c in verified_catalog_numbers if str(c).strip()}
    tree: Dict[str, Dict[str, Dict[str, List[str]]]] = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for v in vouchers:
        country = str(v.get("countryCode") or v.get("country") or "USA").strip().upper()
        state = str(v.get("stateProvince") or "Unknown State").strip()
        county = str(v.get("county") or "Unknown County").strip()
        coll = str(v.get("recordedBy") or "s.coll.").strip()
        num = str(v.get("recordNumber") or "s.n.").strip()
        date_s = str(v.get("eventDate") or v.get("year") or "s.d.").strip()
        herb = str(v.get("institutionCode") or "HERB").strip().upper()
        cat = str(v.get("catalogNumber") or "").strip()
        mark = "!" if cat in verified else ""
        if redact_locality_details:
            cite = f"{coll} {num}, {date_s} [exact locality redacted for conservation] ({herb}{mark})"
        else:
            cite = f"{coll} {num}, {date_s} ({herb}{mark})"
        tree[country][state][county].append(cite)

    blocks: List[str] = []
    for country in sorted(tree):
        st_parts: List[str] = []
        for state in sorted(tree[country]):
            co_parts = [f"*{county}*: {'; '.join(sorted(tree[country][state][county]))}" for county in sorted(tree[country][state])]
            st_parts.append(f"**{state}:** " + "; ".join(co_parts))
        blocks.append(f"**{country}.** " + " ".join(st_parts))
    return "\n\n".join(blocks)


def _load_font(size: int, italic: bool = False, bold: bool = False) -> ImageFont.ImageFont:
    cands = (
        ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf", "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"]
        if italic else (
            ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf", "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf"]
            if bold else ["/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"]
        )
    )
    for fp in cands:
        if Path(fp).is_file():
            try:
                return ImageFont.truetype(fp, size=size)
            except OSError:
                continue
    return ImageFont.load_default()


def render_archival_annotation_slips_png(
    entries: Sequence[Mapping[str, Any]],
    *,
    out_png_path: Union[str, Path],
    herbarium_header: str = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP",
    dpi: int = 300,
) -> Dict[str, Any]:
    """Render printable 300-DPI PNG-only archival herbarium annotation slips (10 slips per US Letter sheet)."""
    if not entries:
        return {"n_slips": 0, "n_pages": 0, "png_paths": []}
    page_w, page_h = int(8.5 * dpi), int(11.0 * dpi)
    margin_x, margin_y = int(0.45 * dpi), int(0.45 * dpi)
    gap_x, gap_y = int(0.20 * dpi), int(0.18 * dpi)
    cols, rows = 2, 5
    slip_w = (page_w - 2 * margin_x - (cols - 1) * gap_x) // cols
    slip_h = (page_h - 2 * margin_y - (rows - 1) * gap_y) // rows
    f_hdr, f_tax = _load_font(int(0.095 * dpi), bold=True), _load_font(int(0.155 * dpi), italic=True)
    f_body, f_small = _load_font(int(0.105 * dpi)), _load_font(int(0.085 * dpi))

    base_p = Path(out_png_path)
    base_p.parent.mkdir(parents=True, exist_ok=True)
    png_paths: List[str] = []
    per_page = cols * rows
    chunks = [entries[i : i + per_page] for i in range(0, len(entries), per_page)]
    for pi, chunk in enumerate(chunks):
        canvas = Image.new("RGB", (page_w, page_h), (255, 255, 255))
        draw = ImageDraw.Draw(canvas)
        for idx, rec in enumerate(chunk):
            r_i, c_i = divmod(idx, cols)
            x0, y0 = margin_x + c_i * (slip_w + gap_x), margin_y + r_i * (slip_h + gap_y)
            x1, y1 = x0 + slip_w, y0 + slip_h
            draw.rectangle([x0, y0, x1, y1], fill=(252, 250, 244), outline=(45, 52, 58), width=3)
            draw.line([x0 + 24, y0 + 78, x1 - 24, y0 + 78], fill=(140, 134, 122), width=2)
            draw.text((x0 + 28, y0 + 24), herbarium_header[:62], fill=(35, 42, 48), font=f_hdr)
            taxon = str(rec.get("species_standardized") or "Unassigned").strip()
            cat = str(rec.get("catalogNumber") or "").strip()
            det_by = str(rec.get("identifiedBy") or "Pending Curator Approval").strip()
            dt = str(rec.get("dateIdentified") or datetime.now(timezone.utc).strftime("%Y-%m-%d"))[:10]
            note = str(rec.get("rationale") or "Integrative verification").strip()
            draw.text((x0 + 28, y0 + 104), taxon[:46], fill=(18, 22, 26), font=f_tax)
            draw.text((x0 + 28, y0 + 188), f"Det.: {det_by}", fill=(28, 34, 40), font=f_body)
            draw.text((x0 + 28, y0 + 236), f"Date: {dt}    Voucher: {cat}", fill=(28, 34, 40), font=f_body)
            draw.text((x0 + 28, y0 + 292), f"Note: {note[:66]}", fill=(72, 78, 84), font=f_small)
            draw.text((x0 + 28, y1 - 52), "Plantmatics Pre-GUI Archival Verification Ledger", fill=(110, 118, 124), font=f_small)
        target = base_p if len(chunks) == 1 else base_p.with_name(f"{base_p.stem}_p{pi + 1}{base_p.suffix}")
        tmp_p = target.parent / f"{target.name}.{os.getpid()}.tmp.png"
        canvas.save(tmp_p, format="PNG", dpi=(dpi, dpi))
        os.replace(tmp_p, target)
        png_paths.append(str(target))
    return {"n_slips": len(entries), "n_pages": len(chunks), "png_paths": png_paths}
