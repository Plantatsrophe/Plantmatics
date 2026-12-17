"""Helper utilities for empirical Step 07 synthesis routes and real R 300-DPI plate rendering."""

from __future__ import annotations

import json
from pathlib import Path
import sqlite3
import subprocess
import tempfile
from typing import Any, Dict, List, Optional, Tuple

from fastapi import HTTPException, Request

from plantmatics.core.config.config import PROJECT_ROOT
from plantmatics.synthesis.adaptive.caption_synthesizer import synthesize_adaptive_figure_caption_and_methods
from plantmatics.synthesis.adaptive.evidence_manifest import write_evidence_manifest_atomic
from plantmatics.synthesis.adaptive.synthesis_registry import JOURNAL_SIZE_PRESETS
from plantmatics.synthesis.adaptive.synthesis_service import find_rscript_executable


def active_study_paths(request: Request) -> Tuple[Optional[Path], Optional[Path], Dict[str, Any]]:
    act = getattr(request.app.state, "active_study", None)
    st_dict = act if isinstance(act, dict) else {}
    st_dir = Path(str(st_dict["study_dir"])) if st_dict.get("study_dir") else None
    db_raw = getattr(request.app.state, "db_path", None) or st_dict.get("db_path")
    db_p = Path(str(db_raw)) if db_raw else None
    return st_dir, db_p, st_dict


def session_summary(app_state: Any, attr: str) -> Dict[str, Any]:
    raw = getattr(app_state, attr, None)
    if not isinstance(raw, dict):
        return {}
    plan = raw.get("plan") if isinstance(raw.get("plan"), dict) else {}
    out = dict(plan)
    if "selected_analyses" in plan:
        out["executed_analyses"] = list(plan["selected_analyses"])
    if isinstance(raw.get("profile"), dict):
        prof = raw["profile"]
        for k in ("scale_calibrated_mm", "n_calibrated_mm", "has_cytology"):
            if k in prof:
                out[k] = prof[k]
    return out


def coords_from_vouchers_or_db(
    vouchers: List[Dict[str, Any]],
    db_path: Optional[Path],
) -> Tuple[List[float], List[float], bool]:
    lons = [float(v["decimalLongitude"]) for v in vouchers if v.get("decimalLongitude") is not None]
    lats = [float(v["decimalLatitude"]) for v in vouchers if v.get("decimalLatitude") is not None]
    cal_flags = [bool(v.get("is_calibrated_mm")) for v in vouchers if v.get("is_calibrated_mm") is not None]
    if not lons and db_path and db_path.is_file():
        conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True, timeout=5.0)
        try:
            tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
            if "vouchers" in tables:
                for lo, la in conn.execute(
                    "SELECT decimalLongitude, decimalLatitude FROM vouchers "
                    "WHERE decimalLongitude IS NOT NULL AND decimalLatitude IS NOT NULL"
                ).fetchall():
                    lons.append(float(lo))
                    lats.append(float(la))
            if "extracted_leaves" in tables and not cal_flags:
                cols = {r[1] for r in conn.execute("PRAGMA table_info(extracted_leaves)").fetchall()}
                if "is_calibrated_mm" in cols:
                    cal_flags = [bool(r[0]) for r in conn.execute("SELECT is_calibrated_mm FROM extracted_leaves").fetchall()]
        finally:
            conn.close()
    return lons, lats, (any(cal_flags) if cal_flags else False)


def render_r_adaptive_plate(
    *,
    ws: Path,
    study_dir: Optional[Path],
    manifest: Dict[str, Any],
    figure_plan: Dict[str, Any],
    fmt: str,
    output_dir: str,
    filename_stem: str,
    vouchers: List[Dict[str, Any]],
    entities: List[Dict[str, Any]],
    diagnostic_characters: List[Dict[str, Any]],
    figure_number: int,
) -> Dict[str, Any]:
    """Execute real ggplot2/patchwork Rscript 300-DPI plate renderer (zero placeholder fallback, zero PDF)."""
    default_out = (study_dir / "exports" / "adaptive_plates") if study_dir else (ws / "data" / ".gui_exports" / "adaptive_plates")
    out_dir = Path(output_dir).expanduser() if output_dir.strip() else default_out
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = "".join(ch if (ch.isalnum() or ch in {"_", "-"}) else "_" for ch in (filename_stem or "Figure_Adaptive_Synthesis")).strip("_") or "Figure_Adaptive_Synthesis"
    out_file = out_dir / f"{stem}.{fmt}"
    write_evidence_manifest_atomic(manifest, out_dir / "step07_evidence_manifest.json")

    r_router = ws / "plantmatics" / "figures" / "synth_plates" / "step07_adaptive_plate_router.R"
    r_cwd = ws
    if not r_router.is_file():
        r_router = PROJECT_ROOT / "plantmatics" / "figures" / "synth_plates" / "step07_adaptive_plate_router.R"
        r_cwd = PROJECT_ROOT
    rscript = find_rscript_executable(ws) or find_rscript_executable(PROJECT_ROOT)
    if not r_router.is_file() or not rscript:
        raise HTTPException(
            status_code=422,
            detail="Real R ggplot2/patchwork plate renderer (Rscript + step07_adaptive_plate_router.R) is unavailable; placeholder fallback rendering is disabled.",
        )

    spec_payload = {
        "ref_rows": vouchers,
        "entity_rows": entities,
        "key_chars_rows": diagnostic_characters,
        "manifest": manifest,
        "figure_plan": figure_plan,
        "format": fmt,
        "out_path": str(out_file),
    }
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        json.dump(spec_payload, tf)
        spec_p = Path(tf.name)
    try:
        proc = subprocess.run(
            [rscript, str(r_router), "--spec-json", str(spec_p)],
            cwd=str(r_cwd),
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
    finally:
        spec_p.unlink(missing_ok=True)

    if proc.returncode != 0 or not (out_file.is_file() and out_file.stat().st_size > 100):
        err_msg = (proc.stderr or proc.stdout or "R plate renderer produced no output").strip()[-400:]
        raise HTTPException(status_code=422, detail=f"Real R 300-DPI plate render failed (placeholder fallback disabled): {err_msg}")

    cap = synthesize_adaptive_figure_caption_and_methods(manifest, figure_plan, figure_number=figure_number, n_vouchers=len(vouchers))
    jp = figure_plan.get("journal_preset") or JOURNAL_SIZE_PRESETS["monograph_full_page"]
    return {
        "format": fmt,
        "dpi": int(jp.get("dpi", 300)),
        "width_in": float(jp.get("width_in", 12.0)),
        "height_in": float(jp.get("height_in", 8.5)),
        "output_path": str(out_file.resolve()),
        "size_bytes": int(out_file.stat().st_size),
        "rendered_via": "r_ggplot2_patchwork_300dpi",
        "zero_pdf_enforced": True,
        "caption_bundle": cap,
    }
