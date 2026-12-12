#!/usr/bin/env python3
"""
Deterministic, multithreaded README showcase asset builder for Plantmatics.

Composes the dark botanical header banner, the 4-panel voucher-to-revision hero
strip, web-optimized accepted-species PNG plates, side-by-side LeafMachine3 sheet
comparisons, and an optional headless-Chrome screenshot of Triage_Dashboard_Interactive.html
into `docs/readme_assets/` from a completed monograph run directory.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
from PIL import Image, ImageDraw, ImageFont, ImageOps

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers

NAVY_BG = (15, 29, 44)
NAVY_BORDER = (34, 59, 86)
CAROLINA_BLUE = (75, 156, 211)
TEAL_ACCENT = (0, 158, 115)
GOLD_ACCENT = (230, 159, 0)
CREAM_TEXT = (242, 246, 250)
MUTED_TEXT = (176, 198, 219)
CARD_BG = (255, 255, 255)
CARD_BORDER = (212, 222, 232)

# Strictly accepted-species plates (zero unpublished sp. nov. or ined. localities)
STANDARD_PLATE_MAP: Tuple[Tuple[str, str, int], ...] = (
    ("step01_biogeography_authority.png", "00_genus_wide/02_purified_genus/outputs/figures/fig01_cohort_biogeography_and_authority.png", 1400),
    ("step02_multiorgan_anatomy.png", "00_genus_wide/02_purified_genus/outputs/figures/fig02c_multiorgan_diagnostic_anatomy.png", 1400),
    ("step03_efa_morphospace.png", "00_genus_wide/02_purified_genus/outputs/figures/fig03a_efa_morphospace_and_harmonics.png", 1400),
    ("step03_ect_and_medoids.png", "00_genus_wide/02_purified_genus/outputs/figures/fig03b_topological_ect_and_heteroblasty.png", 1400),
    ("step04_dual_stream_gmm_cda.png", "Packera_dubia/02_complex_triage/outputs/figures/fig04b_gmm_cda_morphometrics.png", 1400),
    ("step04_mfa_confusion_and_blocks.png", "00_genus_wide/02_purified_genus/outputs/figures/fig04d_sibling_complex_confusion_and_organ_blocks.png", 1400),
    ("step05_sdm_and_boyce.png", "Packera_dubia/02_complex_triage/outputs/figures/fig05c_sdm_suitability_and_distribution_map.png", 1400),
    ("step05_substrate_and_geochem.png", "00_genus_wide/02_purified_genus/outputs/figures/fig05d_geochemistry_lithology_and_substrate_niche.png", 1400),
    ("step05_hopkins_phenology.png", "00_genus_wide/02_purified_genus/outputs/figures/fig05b_hopkins_circular_phenology.png", 1400),
    ("step06_hybseq_pcoa_and_trees.png", "Packera_aurea/02_complex_triage/outputs/figures/fig06a_genomic_pcoa_tree_concordance.png", 1400),
    ("step06_cophylogeny_and_cytology.png", "Packera_aurea/02_complex_triage/outputs/figures/fig06c_cytonuclear_paralog_cytotype_audit.png", 1400),
    ("step07_integrative_synthesis.png", "Packera_dubia/02_complex_triage/outputs/figures/fig07a_integrative_taxonomic_synthesis.png", 1400),
    ("campaign_monograph_synthesis.png", "Figure_Monograph_Eastern_NA_Synthesis.png", 1500),
    ("campaign_complex_network.png", "00_genus_wide/02_purified_genus/outputs/figures/fig07b_taxon_complex_delimitation_network.png", 1400),
)


def _load_font(size: int, *, bold: bool = False, italic: bool = False) -> ImageFont.FreeTypeFont:
    ttf_dir = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    if bold and italic:
        fname = "DejaVuSans-BoldOblique.ttf"
    elif bold:
        fname = "DejaVuSans-Bold.ttf"
    elif italic:
        fname = "DejaVuSans-Oblique.ttf"
    else:
        fname = "DejaVuSans.ttf"
    return ImageFont.truetype(str(ttf_dir / fname), size=size)


def _save_png_atomic(img: Image.Image, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest.parent / f".{dest.stem}.{os.getpid()}.tmp.png"
    img.convert("RGB").save(tmp_path, format="PNG", optimize=True, compress_level=9)
    os.replace(tmp_path, dest)
    return dest


def _resize_plate(src: Path, dest: Path, max_width: int) -> Path:
    with Image.open(src) as raw:
        im = raw.convert("RGB")
        if im.width > max_width:
            scale = max_width / float(im.width)
            im = im.resize((max_width, max(1, int(round(im.height * scale)))), Image.Resampling.LANCZOS)
        return _save_png_atomic(im, dest)


def _fit_contain(img: Image.Image, box_w: int, box_h: int, bg: Tuple[int, int, int] = CARD_BG) -> Image.Image:
    im = ImageOps.contain(img.convert("RGB"), (box_w, box_h), method=Image.Resampling.LANCZOS)
    canvas = Image.new("RGB", (box_w, box_h), bg)
    canvas.paste(im, ((box_w - im.width) // 2, (box_h - im.height) // 2))
    return canvas


def _build_banner(run_dir: Path, dest: Path) -> Path:
    w, h = 1600, 340
    canvas = Image.new("RGB", (w, h), NAVY_BG)
    draw = ImageDraw.Draw(canvas)
    for gx in range(0, w, 40):
        draw.line([(gx, 0), (gx, h)], fill=(20, 37, 56), width=1)
    for gy in range(0, h, 40):
        draw.line([(0, gy), (w, gy)], fill=(20, 37, 56), width=1)
    cx, cy = 1405, h // 2
    for idx, radius in enumerate((195, 155, 115, 78)):
        col = CAROLINA_BLUE if idx % 2 == 0 else (38, 72, 104)
        draw.ellipse((cx - radius, cy - radius, cx + radius, cy + radius), outline=col, width=2 if idx == 1 else 1)
    for deg in range(0, 360, 15):
        rad = math.radians(deg)
        draw.line([(cx + int(78 * math.cos(rad)), cy + int(78 * math.sin(rad))), (cx + int(195 * math.cos(rad)), cy + int(195 * math.sin(rad)))], fill=(28, 52, 76), width=1)

    medallions = [
        (run_dir / "Packera_dubia/03_intraspecific_clean/outputs/figures/ect_overlays/basal_packera_dubia.png", (1230, 170), 78, GOLD_ACCENT),
        (run_dir / "Packera_millefolium/03_intraspecific_clean/outputs/figures/ect_overlays/basal_packera_millefolium.png", (1425, 170), 92, TEAL_ACCENT),
    ]
    for m_path, (mx, my), rad, ring_col in medallions:
        if m_path.is_file():
            with Image.open(m_path) as raw_m:
                sq = ImageOps.fit(raw_m.convert("RGB"), (rad * 2, rad * 2), method=Image.Resampling.LANCZOS)
            mask = Image.new("L", (rad * 2, rad * 2), 0)
            ImageDraw.Draw(mask).ellipse((0, 0, rad * 2 - 1, rad * 2 - 1), fill=255)
            canvas.paste(sq, (mx - rad, my - rad), mask)
            draw.ellipse((mx - rad - 3, my - rad - 3, mx + rad + 3, my + rad + 3), outline=ring_col, width=3)

    draw.rectangle((0, 0, 12, h), fill=CAROLINA_BLUE)
    draw.rectangle((12, 0, 18, h), fill=GOLD_ACCENT)
    draw.text((58, 56), "PLANTMATICS", fill=CREAM_TEXT, font=_load_font(68, bold=True))
    draw.text((62, 142), "Automated Herbarium Phenotyping & Integrative Species Delimitation", fill=CAROLINA_BLUE, font=_load_font(24, bold=True))
    draw.text((62, 186), "Seven-Stage Python + R + LeafMachine3 ONNX Platform  |  Flagship Monograph: North American Packera", fill=MUTED_TEXT, font=_load_font(19))

    pills = [("UNC Herbarium (NCU)", CAROLINA_BLUE), ("Dual-Stream Inference", TEAL_ACCENT), ("SQLite WAL 20261127", GOLD_ACCENT), ("300-DPI PNG Suite", CAROLINA_BLUE)]
    px = 62
    pill_font = _load_font(15, bold=True)
    for label, accent in pills:
        tw = int(draw.textlength(label, font=pill_font))
        pw = tw + 28
        draw.rounded_rectangle((px, 244, px + pw, 280), radius=10, fill=(24, 44, 66), outline=accent, width=2)
        draw.text((px + 14, 253), label, fill=CREAM_TEXT, font=pill_font)
        px += pw + 14

    draw.rectangle((0, 0, w - 1, h - 1), outline=NAVY_BORDER, width=3)
    return _save_png_atomic(canvas, dest)


def _build_sheet_pair(run_dir: Path, dest: Path) -> Path:
    left_src = run_dir / "Packera_dubia/03_intraspecific_clean/outputs/figures/lm3_sheet_overlays/NCU00470078_lm3_sheet_overlay.png"
    right_src = run_dir / "Packera_millefolium/03_intraspecific_clean/outputs/figures/lm3_sheet_overlays/NCU00448160_lm3_sheet_overlay.png"
    pw, ph, pad, hdr = 660, 940, 24, 56
    canvas = Image.new("RGB", (pw * 2 + pad * 3, ph + hdr + pad * 2), (247, 250, 252))
    draw = ImageDraw.Draw(canvas)
    title_f, sub_f = _load_font(18, bold=True), _load_font(14)
    specs = [
        (left_src, "A. Entire/Crenate Rosette + Multi-Ramet Sheet (Packera dubia)", "NCU00470078 (NCU)  |  2 DBSCAN ramets, 11 leaves, 11.83 px/mm ruler", pad),
        (right_src, "B. Bipinnatisect Dissected-Leaf Rescue (Packera millefolium)", "NCU00448160 (NCU, 1899)  |  Dissected basal/cauline zonation, 11.80 px/mm", pad * 2 + pw),
    ]
    for src, title, sub, ox in specs:
        draw.rounded_rectangle((ox, pad, ox + pw, pad + hdr + ph), radius=10, fill=CARD_BG, outline=CARD_BORDER, width=2)
        draw.rectangle((ox + 1, pad + 1, ox + pw - 1, pad + hdr), fill=NAVY_BG)
        draw.text((ox + 14, pad + 8), title, fill=CREAM_TEXT, font=title_f)
        draw.text((ox + 14, pad + 32), sub, fill=MUTED_TEXT, font=sub_f)
        if src.is_file():
            with Image.open(src) as raw:
                fitted = _fit_contain(raw, pw - 12, ph - 12)
            canvas.paste(fitted, (ox + 6, pad + hdr + 6))
    return _save_png_atomic(canvas, dest)


def _build_hero_strip(run_dir: Path, dest: Path) -> Path:
    pw, ph, gap, pad, hdr = 415, 420, 22, 22, 54
    w, h = pw * 4 + gap * 3 + pad * 2, ph + hdr + pad * 2
    canvas = Image.new("RGB", (w, h), (246, 249, 252))
    draw = ImageDraw.Draw(canvas)
    hdr_f, sub_f = _load_font(16, bold=True), _load_font(13)

    # Panel 2 composite: 2x2 cutouts + radial ECT
    p2_img = Image.new("RGB", (pw - 12, ph - 12), CARD_BG)
    cw, ch = (pw - 24) // 2, (ph - 24) // 2
    tile_paths = [
        run_dir / "Packera_dubia/03_intraspecific_clean/outputs/figures/lm3_assets/basal_packera_dubia_cutout.png",
        run_dir / "Packera_dubia/03_intraspecific_clean/outputs/figures/ect_overlays/basal_packera_dubia.png",
        run_dir / "Packera_millefolium/03_intraspecific_clean/outputs/figures/lm3_assets/basal_packera_millefolium_cutout.png",
        run_dir / "Packera_millefolium/03_intraspecific_clean/outputs/figures/ect_overlays/basal_packera_millefolium.png",
    ]
    for idx, tp in enumerate(tile_paths):
        if tp.is_file():
            with Image.open(tp) as raw_t:
                p2_img.paste(_fit_contain(raw_t, cw, ch), (4 + (idx % 2) * (cw + 4), 4 + (idx // 2) * (ch + 4)))

    # Panel 3 crop: Packera dubia EPSG:5070 SDM + Boyce curve
    p3_src = run_dir / "Packera_dubia/02_complex_triage/outputs/figures/fig05c_sdm_suitability_and_distribution_map.png"
    p3_img = Image.new("RGB", (pw - 12, ph - 12), CARD_BG)
    if p3_src.is_file():
        with Image.open(p3_src) as raw3:
            rw, rh = raw3.size
            top_map = raw3.crop((int(rw * 0.51), int(rh * 0.025), int(rw * 0.96), int(rh * 0.33)))
            bot_roc = raw3.crop((int(rw * 0.62), int(rh * 0.378), int(rw * 0.95), int(rh * 0.67)))
            p3_img.paste(_fit_contain(top_map, pw - 16, (ph - 24) // 2), (2, 4))
            p3_img.paste(_fit_contain(bot_roc, pw - 16, (ph - 24) // 2), (2, (ph - 16) // 2 + 4))

    # Panel 4 crop: Eastern NA Richness Hex Map
    p4_src = run_dir / "Figure_Monograph_Eastern_NA_Synthesis.png"
    p4_img = Image.new("RGB", (pw - 12, ph - 12), CARD_BG)
    if p4_src.is_file():
        with Image.open(p4_src) as raw4:
            rw, rh = raw4.size
            p4_img = _fit_contain(raw4.crop((int(rw * 0.01), int(rh * 0.08), int(rw * 0.411), int(rh * 0.49))), pw - 12, ph - 12)

    p1_src = run_dir / "Packera_dubia/03_intraspecific_clean/outputs/figures/lm3_sheet_overlays/NCU00470078_lm3_sheet_overlay.png"
    p1_img = Image.new("RGB", (pw - 12, ph - 12), CARD_BG)
    if p1_src.is_file():
        with Image.open(p1_src) as raw1:
            p1_img = _fit_contain(raw1, pw - 12, ph - 12)

    panels = [
        ("1. Herbarium Vision (Step 01 to 02)", "LM3 boxes, DBSCAN ramets & ruler scale", p1_img, CAROLINA_BLUE),
        ("2. Homology & Polar ECT (Step 02 to 03)", "Tip-up cutouts & 32x360 radial ECT", p2_img, TEAL_ACCENT),
        ("3. Rhizosphere SDM & Boyce (Step 05)", "EPSG:5070 ensemble & CBI calibration", p3_img, GOLD_ACCENT),
        ("4. Integrative Monograph (Step 07)", "15-species Eastern NA richness & triage", p4_img, CAROLINA_BLUE),
    ]
    for i, (title, sub, pimg, accent) in enumerate(panels):
        ox = pad + i * (pw + gap)
        draw.rounded_rectangle((ox, pad, ox + pw, pad + hdr + ph), radius=10, fill=CARD_BG, outline=CARD_BORDER, width=2)
        draw.rectangle((ox + 1, pad + 1, ox + pw - 1, pad + hdr), fill=NAVY_BG)
        draw.rectangle((ox + 1, pad + hdr - 3, ox + pw - 1, pad + hdr), fill=accent)
        draw.text((ox + 12, pad + 8), title, fill=CREAM_TEXT, font=hdr_f)
        draw.text((ox + 12, pad + 30), sub, fill=MUTED_TEXT, font=sub_f)
        canvas.paste(pimg, (ox + 6, pad + hdr + 6))
        if i < 3:
            ax = ox + pw + gap // 2
            ay = pad + hdr + ph // 2
            draw.polygon([(ax - 6, ay - 9), (ax + 7, ay), (ax - 6, ay + 9)], fill=CAROLINA_BLUE)
    return _save_png_atomic(canvas, dest)


def _render_dashboard_screenshot(html_path: Path, dest: Path) -> Optional[Path]:
    chrome = shutil.which("google-chrome") or shutil.which("chromium") or shutil.which("chromium-browser")
    if not chrome or not html_path.is_file():
        return None
    raw_tmp = dest.parent / f".{dest.stem}.{os.getpid()}.chrome.png"
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        chrome, "--headless=new", "--disable-gpu", "--no-sandbox", "--hide-scrollbars",
        "--window-size=1500,980", f"--screenshot={raw_tmp}", html_path.resolve().as_uri(),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=45, check=False)
    if proc.returncode != 0 or not raw_tmp.is_file():
        raw_tmp.unlink(missing_ok=True)
        return None
    try:
        return _resize_plate(raw_tmp, dest, 1400)
    finally:
        raw_tmp.unlink(missing_ok=True)


def build_readme_assets(
    run_dir: Path,
    out_dir: Path,
    *,
    threads: Optional[int] = None,
    render_dashboard: bool = True,
) -> Dict[str, Path]:
    """Generate all deterministic README PNG showcase assets across a bounded worker pool."""
    run_root = Path(run_dir).resolve()
    dest_root = Path(out_dir).resolve()
    dest_root.mkdir(parents=True, exist_ok=True)
    workers = resolve_max_workers(threads) if threads is None else max(1, int(threads))

    tasks: List[Tuple[str, str, Path, int]] = []
    for out_name, rel_src, max_w in STANDARD_PLATE_MAP:
        src_p = run_root / rel_src
        if src_p.is_file():
            tasks.append(("resize", out_name, src_p, max_w))
    tasks.extend([
        ("banner", "plantmatics_banner.png", run_root, 1600),
        ("hero", "hero_voucher_to_revision.png", run_root, 1800),
        ("sheets", "step02_sheet_entire_vs_dissected.png", run_root, 1400),
    ])

    def _run_task(spec: Tuple[str, str, Path, int]) -> Tuple[str, Path]:
        kind, out_name, src_p, max_w = spec
        target = dest_root / out_name
        if kind == "resize":
            return out_name, _resize_plate(src_p, target, max_w)
        if kind == "banner":
            return out_name, _build_banner(src_p, target)
        if kind == "hero":
            return out_name, _build_hero_strip(src_p, target)
        return out_name, _build_sheet_pair(src_p, target)

    if workers == 1 or len(tasks) <= 1:
        ordered = [_run_task(t) for t in tasks]
    else:
        with ThreadPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
            ordered = list(pool.map(_run_task, tasks))

    outputs: Dict[str, Path] = {name: path for name, path in ordered}
    if render_dashboard:
        dash_html = run_root / "Packera_dubia/02_complex_triage/outputs/reports/Triage_Dashboard_Interactive.html"
        rendered = _render_dashboard_screenshot(dash_html, dest_root / "step07_triage_dashboard.png")
        if rendered is not None:
            outputs["step07_triage_dashboard.png"] = rendered
    return outputs


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build web-optimized README PNG showcase assets from a completed monograph run.")
    parser.add_argument("--run-dir", type=Path, required=True, help="Completed monograph parent run directory under runs/.")
    parser.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "docs" / "readme_assets", help="Target directory for README PNGs.")
    parser.add_argument("-j", "--threads", type=int, default=None, help="Bounded worker threads for parallel asset generation.")
    parser.add_argument("--skip-dashboard", action="store_true", help="Skip headless Chrome capture of Triage_Dashboard_Interactive.html.")
    args = parser.parse_args(argv)
    written = build_readme_assets(args.run_dir, args.out_dir, threads=args.threads, render_dashboard=not args.skip_dashboard)
    total_kb = sum(p.stat().st_size for p in written.values()) / 1024.0
    print(f"Built {len(written)} README PNG assets in {args.out_dir} ({total_kb / 1024.0:.2f} MB total).")
    for name, path in written.items():
        print(f"  {name}: {path.stat().st_size / 1024.0:.1f} KB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
