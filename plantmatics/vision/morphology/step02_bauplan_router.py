"""Bauplan-dispatched Step 02 vision routing, TPS 2D landmark I/O, and BYO/micro-organ execution."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd

from plantmatics.core.config.bauplan_registry import BauplanProfile, resolve_bauplan_profile
from plantmatics.core.db.store.db import (
    get_db_connection,
    upsert_tabular_organ_measurements,
)
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows
from plantmatics.genomics.ingest.universal_cytology_engine import is_asteraceae_context
from plantmatics.vision.sidecars.step02_micro_organ_pipeline import (
    ingest_tabular_bench_measurements_csv,
    process_micro_organ_batch,
    sanitize_trait_col_name,
)

# Bauplan track classification across all 12 canonical vascular plant growth-habit profiles
_ROSETTE_FULL_BAUPLANS = frozenset({"herb_rosette_cauline"})
_FOLIAR_NON_ROSETTE_BAUPLANS = frozenset({
    "herb_cauline_only",
    "woody_simple_branch",
    "compound_leaf_eudicot",
    "vine_liana_twiner",
    "aquatic_macrophyte",
})
_MICRO_AND_SIDECAR_BAUPLANS = frozenset({
    "lycophyte_monilophyte_frond",
    "graminoid_cyperoid_culm",
    "gymnosperm_shoot_cone",
    "petaloid_geophyte_monocot",
    "succulent_stem_cladode",
    "epiphyte_parasite_reduced",
})

_DEFAULT_ZONE_BY_BAUPLAN: Dict[str, str] = {
    "herb_rosette_cauline": "basal",
    "herb_cauline_only": "cauline",
    "woody_simple_branch": "sun_leaf",
    "compound_leaf_eudicot": "terminal_leaflet",
    "graminoid_cyperoid_culm": "culm",
    "petaloid_geophyte_monocot": "strap_leaf",
    "lycophyte_monilophyte_frond": "fertile_frond",
    "gymnosperm_shoot_cone": "needle_fascicle",
    "succulent_stem_cladode": "cladode_stem",
    "vine_liana_twiner": "blade",
    "aquatic_macrophyte": "floating_leaf",
    "epiphyte_parasite_reduced": "pseudobulb_scale",
}


def resolve_step02_bauplan_execution_plan(
    *,
    bauplan_id: Optional[str] = None,
    target_genus: Optional[str] = None,
    target_family: Optional[str] = None,
    active_plugins: Sequence[str] = (),
    byo_traits_csv: Optional[Union[str, Path]] = None,
    byo_landmarks_tps: Optional[Union[str, Path]] = None,
    force_lm3: bool = False,
) -> Dict[str, Any]:
    """Resolve the Step 02 extraction track and anatomical guards for any vascular Bauplan."""
    prof: BauplanProfile = resolve_bauplan_profile(
        bauplan_id=bauplan_id,
        target_genus=target_genus,
        target_family=target_family,
    )
    bid = prof.bauplan_id
    is_aster = is_asteraceae_context(target_genus=target_genus, target_family=target_family)
    has_byo = bool(byo_traits_csv or byo_landmarks_tps)
    plugins_clean = [str(p).strip() for p in active_plugins if str(p).strip()]

    if has_byo and not force_lm3:
        track = "byo_passthrough"
        run_lm3 = False
    elif bid in _ROSETTE_FULL_BAUPLANS:
        track = "rosette_cauline_full"
        run_lm3 = True
    elif bid in _FOLIAR_NON_ROSETTE_BAUPLANS:
        track = "foliar_non_rosette"
        run_lm3 = True
    else:
        track = "micro_organ_and_sidecar"
        run_lm3 = bool(force_lm3)

    run_aster_capitula = bool(
        is_aster
        and bid in _ROSETTE_FULL_BAUPLANS
        and getattr(prof.vision_routing, "enable_capitulum_sidecar", True)
    )
    run_rosette_crown = bool(bid in _ROSETTE_FULL_BAUPLANS)
    run_stem_field = bool(
        run_rosette_crown
        and prof.vision_routing.enable_stem_field_sidecar
        and not prof.vision_routing.allow_cut_branch_sheets
    )
    run_root_stolon = bool(prof.vision_routing.enable_root_stolon_sidecar)

    return {
        "bauplan_id": bid,
        "display_name": prof.display_name,
        "route_track": track,
        "run_lm3": run_lm3,
        "run_micro_organ_pipeline": bool(track == "micro_organ_and_sidecar" or not run_lm3),
        "run_asteraceae_capitula": run_aster_capitula,
        "run_rosette_crown": run_rosette_crown,
        "run_stem_field": run_stem_field,
        "run_root_stolon": run_root_stolon,
        "allow_cut_branch_sheets": bool(prof.vision_routing.allow_cut_branch_sheets),
        "is_asteraceae": bool(is_aster),
        "default_leaf_zone": _DEFAULT_ZONE_BY_BAUPLAN.get(bid, "blade"),
        "active_plugins": plugins_clean,
        "byo_traits_csv": str(byo_traits_csv) if byo_traits_csv else None,
        "byo_landmarks_tps": str(byo_landmarks_tps) if byo_landmarks_tps else None,
    }


def parse_tps_landmarks_file(tps_path: Union[str, Path]) -> List[Dict[str, Any]]:
    """Parse a standard 2D TPS geometric-morphometrics landmark file into specimen records."""
    src = Path(tps_path)
    if not src.is_file():
        raise FileNotFoundError(f"TPS landmark file not found: {src}")
    lines = [ln.strip() for ln in src.read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
    records: List[Dict[str, Any]] = []
    idx = 0
    while idx < len(lines):
        head = lines[idx]
        if not head.upper().startswith("LM="):
            idx += 1
            continue
        k = int(head.split("=", 1)[1].strip())
        idx += 1
        pts: List[Tuple[float, float]] = []
        while idx < len(lines) and len(pts) < k:
            parts = lines[idx].split()
            if len(parts) >= 2:
                pts.append((float(parts[0]), float(parts[1])))
            idx += 1
        spec_id = f"SPEC_{len(records) + 1:04d}"
        scale = 1.0
        image_ref = ""
        while idx < len(lines) and not lines[idx].upper().startswith("LM="):
            up = lines[idx].upper()
            if up.startswith("ID="):
                spec_id = lines[idx].split("=", 1)[1].strip() or spec_id
            elif up.startswith("SCALE="):
                try:
                    scale = float(lines[idx].split("=", 1)[1].strip())
                except ValueError:
                    scale = 1.0
            elif up.startswith("IMAGE="):
                image_ref = lines[idx].split("=", 1)[1].strip()
            idx += 1
        records.append({
            "catalogNumber": spec_id,
            "n_landmarks": len(pts),
            "landmarks": [[round(x, 4), round(y, 4)] for x, y in pts],
            "scale_mm_per_px": scale,
            "image": image_ref,
        })
    return records


def write_tps_landmarks_file(
    records: Sequence[Mapping[str, Any]],
    out_path: Union[str, Path],
) -> Path:
    """Write 2D homologous landmarks to a canonical `.tps` file atomically."""
    dst = Path(out_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    chunks: List[str] = []
    for rec in records:
        pts = list(rec.get("landmarks") or [])
        if not pts:
            continue
        chunks.append(f"LM={len(pts)}")
        for pt in pts:
            if isinstance(pt, Mapping):
                x, y = float(pt["x"]), float(pt["y"])
            else:
                x, y = float(pt[0]), float(pt[1])
            chunks.append(f"{x:.4f} {y:.4f}")
        if rec.get("image"):
            chunks.append(f"IMAGE={rec['image']}")
        chunks.append(f"ID={rec.get('catalogNumber') or 'UNKNOWN'}")
        sc = rec.get("scale_mm_per_px")
        if sc is not None and math.isfinite(float(sc)) and float(sc) > 0.0:
            chunks.append(f"SCALE={float(sc):.6f}")
    tmp = dst.with_name(f"{dst.name}.{Path(dst).stem}.tmp")
    tmp.write_text("\n".join(chunks) + ("\n" if chunks else ""), encoding="utf-8")
    tmp.replace(dst)
    return dst


def _tps_records_to_tabular_rows(
    tps_records: Sequence[Mapping[str, Any]],
    *,
    source_name: str,
) -> List[Dict[str, Any]]:
    """Convert TPS 2D landmarks into Procrustes-ready centroid size and coordinate rows."""
    out: List[Dict[str, Any]] = []
    for rec in tps_records:
        cat = str(rec.get("catalogNumber") or "").strip()
        pts = list(rec.get("landmarks") or [])
        if not cat or len(pts) < 2:
            continue
        xs = [float(p[0]) for p in pts]
        ys = [float(p[1]) for p in pts]
        cx = sum(xs) / len(xs)
        cy = sum(ys) / len(ys)
        scale = float(rec.get("scale_mm_per_px") or 1.0)
        cs = math.sqrt(sum((x - cx) ** 2 + (y - cy) ** 2 for x, y in zip(xs, ys))) * scale
        out.append({
            "catalogNumber": cat,
            "plant_individual_id": 0,
            "trait_name": "gpa_centroid_size_mm",
            "trait_value": round(cs, 5),
            "trait_unit": "mm",
            "organ_class": "landmark_configuration",
            "measurement_method": "tps_2d_landmarks",
            "mfa_block_name": "Landmark_GPA",
            "source_file": source_name,
            "qc_status": "PASS",
        })
        for idx, (x, y) in enumerate(zip(xs, ys), start=1):
            for axis, val in (("x", (x - cx) * scale), ("y", (y - cy) * scale)):
                out.append({
                    "catalogNumber": cat,
                    "plant_individual_id": 0,
                    "trait_name": f"lm{idx:02d}_{axis}_centered",
                    "trait_value": round(val, 5),
                    "trait_unit": "mm",
                    "organ_class": "landmark_configuration",
                    "measurement_method": "tps_2d_landmarks",
                    "mfa_block_name": "Landmark_GPA",
                    "source_file": source_name,
                    "qc_status": "PASS",
                })
    return out


def execute_byo_or_micro_step02(
    *,
    vouchers_csv: Union[str, Path],
    output_dir: Union[str, Path],
    bauplan_plan: Mapping[str, Any],
    db_path: Optional[Union[str, Path]] = None,
    micro_items: Sequence[Mapping[str, Any]] = (),
    byo_traits_csv: Optional[Union[str, Path]] = None,
    byo_landmarks_tps: Optional[Union[str, Path]] = None,
    active_plugins: Sequence[str] = (),
) -> Dict[str, Any]:
    """Execute non-LM3 Step 02 (BYO pass-through or micro-organ/sidecar) with zero Asteraceae leakage."""
    out_root = Path(output_dir)
    tables_dir = out_root / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    v_path = Path(vouchers_csv)
    v_df = pd.read_csv(v_path) if v_path.is_file() else pd.DataFrame(columns=["catalogNumber"])
    cats = [str(c).strip() for c in v_df.get("catalogNumber", []) if str(c).strip()]

    n_bench_records = 0
    bench_traits: List[str] = []
    if byo_traits_csv and Path(byo_traits_csv).is_file():
        res_b = ingest_tabular_bench_measurements_csv(
            byo_traits_csv,
            db_path=db_path,
            mfa_block_name="BYO_Bench_Traits",
            output_wide_csv=tables_dir / "byo_bench_traits_wide.csv",
        )
        n_bench_records = int(res_b["n_records"])
        bench_traits = list(res_b["trait_names"])

    n_tps_records = 0
    if byo_landmarks_tps and Path(byo_landmarks_tps).is_file():
        tps_recs = parse_tps_landmarks_file(byo_landmarks_tps)
        tab_tps = _tps_records_to_tabular_rows(tps_recs, source_name=Path(byo_landmarks_tps).name)
        n_tps_records = len(tps_recs)
        if db_path is not None and tab_tps:
            conn = get_db_connection(db_path)
            try:
                upsert_tabular_organ_measurements(conn, tab_tps)
            finally:
                conn.close()
        (tables_dir / "byo_landmarks_summary.json").write_text(
            json.dumps({"n_specimens": n_tps_records, "records": tps_recs}, indent=2),
            encoding="utf-8",
        )

    micro_results: List[Dict[str, Any]] = []
    if micro_items:
        micro_results = process_micro_organ_batch(micro_items, db_path=db_path)

    # Emit clean Bauplan-routed manifest table (zero Asteraceae capitulum/involucre fields populated)
    manifest_rows: List[Dict[str, Any]] = []
    zone_default = str(bauplan_plan.get("default_leaf_zone") or "blade")
    bid = str(bauplan_plan.get("bauplan_id") or "woody_simple_branch")
    seen_cats = cats or sorted({str(r["catalogNumber"]) for r in micro_results})
    for idx, cat in enumerate(seen_cats, start=1):
        manifest_rows.append({
            "catalogNumber": cat,
            "plant_individual_id": 0,
            "leaf_id": idx,
            "bauplan_id": bid,
            "route_track": str(bauplan_plan.get("route_track") or "byo_passthrough"),
            "leaf_zone": zone_default,
            "efa_qc_pass": True,
            "qc_flag_reason": "PASS",
            "capitula_count": "",
            "involucre_height_mm": "",
            "AR_inv": "",
            "active_plugins": ";".join(str(p) for p in active_plugins),
        })

    manifest_cols = [
        "catalogNumber", "plant_individual_id", "leaf_id", "bauplan_id", "route_track",
        "leaf_zone", "efa_qc_pass", "qc_flag_reason", "capitula_count",
        "involucre_height_mm", "AR_inv", "active_plugins",
    ]
    manifest_path = tables_dir / "extracted_leaf_manifest.csv"
    atomic_write_csv_rows(manifest_path, manifest_cols, manifest_rows)
    failed_path = tables_dir / "failed_qc_vouchers.csv"
    atomic_write_csv_rows(failed_path, ["catalogNumber", "image_path", "failure_reason", "details"], [])

    routing_summary = {
        "bauplan_id": bid,
        "route_track": str(bauplan_plan.get("route_track")),
        "lm3_executed": False,
        "asteraceae_capitula_executed": False,
        "n_vouchers": len(manifest_rows),
        "n_bench_trait_records": n_bench_records,
        "bench_trait_names": bench_traits,
        "n_tps_landmark_specimens": n_tps_records,
        "n_micro_organ_records": len(micro_results),
        "active_plugins": [str(p) for p in active_plugins],
        "manifest_path": str(manifest_path),
    }
    (tables_dir / "step02_bauplan_routing_summary.json").write_text(
        json.dumps(routing_summary, indent=2),
        encoding="utf-8",
    )
    return routing_summary


def empty_non_asteraceae_repro_ctx(catalog_number: str) -> Dict[str, Any]:
    """Return neutral empty reproductive context so non-Asteraceae taxa skip capitulum inference cleanly."""
    nan = float("nan")
    return {
        "capitula_count": 0,
        "raw_cap_items": [],
        "pheno_params": {"min_anth_heads": 1},
        "repro_summary": {
            "catalogNumber": str(catalog_number),
            "plant_individual_id": 0,
            "capitula_count": 0,
            "log1p_capitulum_count": nan,
            "involucre_height_px": nan,
            "involucre_width_px": nan,
            "involucre_height_mm": nan,
            "involucre_width_mm": nan,
            "AR_inv": nan,
            "radiate_head_fraction": nan,
            "plant_height_cm": nan,
            "scape_to_basal_leaf_ratio": nan,
            "is_bent_stem": False,
        },
        "pheno_rec": {
            "catalogNumber": str(catalog_number),
            "plant_individual_id": 0,
            "phenology_stage": "not_applicable_non_asteraceae",
            "total_capitula": 0,
            "corymb_head_count_est": 0,
            "radiate_head_fraction": nan,
        },
    }


__all__ = [
    "empty_non_asteraceae_repro_ctx",
    "execute_byo_or_micro_step02",
    "parse_tps_landmarks_file",
    "resolve_step02_bauplan_execution_plan",
    "sanitize_trait_col_name",
    "write_tps_landmarks_file",
]
