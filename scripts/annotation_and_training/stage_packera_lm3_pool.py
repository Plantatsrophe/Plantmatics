#!/usr/bin/env python3
"""
Select a voucher-disjoint stratified pool of Eastern North American Packera herbarium
sheets (read-only from plantmatics.sqlite) and run a single native LeafMachine3 CUDA
pass inside the isolated fine-tuning staging directory.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path
from typing import Dict, List, Set

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.vision.step02_lm3_native_runner import (
    execute_native_machine3,
    stage_voucher_inputs_for_lm3,
    write_plantmatics_lm3_settings_yaml,
)

SPECIES_QUOTAS: Dict[str, int] = {
    "Packera glabella": 16,
    "Packera plattensis": 16,
    "Packera paupercula": 16,
    "Packera anonyma": 16,
    "Packera millefolia": 12,
    "Packera dubia": 16,
    "Packera serpenticola": 6,
    "Packera aurea": 10,
    "Packera obovata": 10,
    "Packera schweinitziana": 8,
}


def load_existing_catalogs(existing_maps: List[Path], exclude_manifests: List[Path] = ()) -> Set[str]:
    """Load catalogNumbers already processed in prior native LM3 shards or QA manifests."""
    seen: Set[str] = set()
    for p in existing_maps:
        if p.is_file():
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
                for meta in data.values():
                    if isinstance(meta, dict) and meta.get("catalogNumber"):
                        seen.add(str(meta["catalogNumber"]).strip())
            except Exception:
                pass
    for mp in exclude_manifests:
        if mp.is_file():
            try:
                data = json.loads(mp.read_text(encoding="utf-8"))
                for rec in data.get("samples", []):
                    if isinstance(rec, dict) and rec.get("catalogNumber"):
                        seen.add(str(rec["catalogNumber"]).strip())
            except Exception:
                pass
    return seen


def select_stratified_vouchers(
    db_path: Path,
    raw_vouchers_dir: Path,
    exclude_catalogs: Set[str],
    quotas: Dict[str, int],
) -> List[Dict[str, str]]:
    """Query plantmatics.sqlite strictly read-only for a species-stratified voucher pool."""
    conn = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    selected: List[Dict[str, str]] = []
    used_cats: Set[str] = set(exclude_catalogs)
    try:
        sql = """
            SELECT
                v.catalogNumber,
                v.species_standardized,
                v.determiner_tier,
                v.image_path,
                SUM(CASE WHEN el.leaf_zone = 'basal' AND el.efa_qc_pass = 1 THEN 1 ELSE 0 END) AS n_bas_qc,
                SUM(CASE WHEN el.leaf_zone = 'cauline' THEN 1 ELSE 0 END) AS n_caul,
                SUM(CASE WHEN el.leaf_zone = 'basal' AND el.petiole_length_px > 20 THEN 1 ELSE 0 END) AS n_pet,
                AVG(CASE WHEN el.leaf_zone = 'basal' AND el.efa_qc_pass = 1 THEN el.solidity END) AS avg_sol,
                MAX(COALESCE(el.is_calibrated_mm, 0)) AS has_cal
            FROM vouchers v
            JOIN extracted_leaves el ON el.catalogNumber = v.catalogNumber
            WHERE v.species_standardized = ?
              AND COALESCE(v.is_primary_duplicate, 1) = 1
            GROUP BY v.catalogNumber
            HAVING n_bas_qc >= 2
            ORDER BY
                has_cal DESC,
                CASE WHEN v.determiner_tier = 'Tier_1_Gold' THEN 0 WHEN v.determiner_tier = 'Tier_2_Silver' THEN 1 ELSE 2 END ASC,
                CASE WHEN n_pet >= 1 AND n_caul >= 1 THEN 0 WHEN n_pet >= 1 THEN 1 ELSE 2 END ASC,
                ABS(COALESCE(avg_sol, 0.80) - 0.72) ASC,
                v.catalogNumber ASC;
        """
        for sp, quota in quotas.items():
            picked = 0
            for row in conn.execute(sql, (sp,)).fetchall():
                if picked >= quota:
                    break
                cat = str(row["catalogNumber"]).strip()
                if not cat or cat in used_cats:
                    continue
                img_cand = None
                raw_p = str(row["image_path"] or "").strip()
                if raw_p:
                    p_obj = Path(raw_p)
                    for c in (p_obj, raw_vouchers_dir / p_obj.name):
                        if c.is_file() and c.stat().st_size > 10_000:
                            img_cand = c.resolve()
                            break
                if img_cand is None:
                    for ext in (".webp", ".jpg", ".jpeg", ".png"):
                        c = raw_vouchers_dir / f"{cat}{ext}"
                        if c.is_file() and c.stat().st_size > 10_000:
                            img_cand = c.resolve()
                            break
                if img_cand is None:
                    continue
                selected.append({
                    "catalogNumber": cat,
                    "scientificName": sp,
                    "species_standardized": sp,
                    "determiner_tier": str(row["determiner_tier"] or ""),
                    "image_path": str(img_cand),
                })
                used_cats.add(cat)
                picked += 1
            print(f"[Pool] {sp:24s}: selected {picked:2d} / {quota:2d}")
    finally:
        conn.close()
    return selected


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage and run native LeafMachine3 on stratified Packera pool.")
    parser.add_argument("--db-path", type=Path, required=True, help="Read-only path to main plantmatics.sqlite")
    parser.add_argument("--raw-vouchers-dir", type=Path, required=True, help="Read-only path to raw_vouchers directory")
    parser.add_argument("--out-root", type=Path, required=True, help="Isolated output root for native LM3 staging")
    parser.add_argument("--exclude-stem-map", type=Path, action="append", default=[], help="Existing stem_to_catalog.json files to exclude")
    parser.add_argument("--exclude-manifest", type=Path, action="append", default=[], help="Existing qa_manifest.json files whose vouchers to exclude")
    parser.add_argument("--quotas-json", type=str, default="", help="Optional JSON mapping species_standardized -> quota count")
    parser.add_argument("--run-name", type=str, default="packera_pool_cuda", help="LM3 run_name")
    parser.add_argument("--device", type=str, default="cuda", help="cuda or cpu")
    parser.add_argument("--threads", type=int, default=8, help="Worker thread cap")
    args = parser.parse_args()

    quotas = json.loads(args.quotas_json) if args.quotas_json.strip() else SPECIES_QUOTAS
    exclude = load_existing_catalogs(args.exclude_stem_map, args.exclude_manifest)
    print(f"[Pool] Excluding {len(exclude)} already-processed vouchers.")
    rows = select_stratified_vouchers(args.db_path, args.raw_vouchers_dir, exclude, quotas)
    print(f"[Pool] Total new vouchers selected: {len(rows)}")
    if not rows:
        raise SystemExit("No new vouchers selected.")

    input_dir, active_map, pre_fail = stage_voucher_inputs_for_lm3(
        rows,
        args.out_root,
        project_root=PROJECT_ROOT,
        prune_unlisted=True,
    )
    print(f"[Pool] Staged {len(active_map)} images into {input_dir} (pre_failures={len(pre_fail)}).")

    settings_yaml = write_plantmatics_lm3_settings_yaml(
        args.out_root,
        input_dir,
        run_name=args.run_name,
        device=args.device,
        overwrite=False,
        include_partial=False,
        use_cf_predicted_by_mp=False,
        ect_enabled=False,
        threads=args.threads,
    )
    db_out, rep_dir = execute_native_machine3(
        settings_yaml,
        input_dir,
        args.out_root,
        run_name=args.run_name,
        overwrite=False,
        project_root=PROJECT_ROOT,
    )
    print(f"[Pool] Completed native LM3 batch: db={db_out}, reports={rep_dir}")


if __name__ == "__main__":
    main()
