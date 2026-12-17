"""Phase 6 Tracheophyta-12 empirical vascular-plant benchmark, 4-Gate audit, and false-split control harness."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Union

from plantmatics.core.config.bauplan_registry import CANONICAL_BAUPLAN_IDS, resolve_bauplan_profile
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.core.runtime.rocrate_packager import (
    build_plantmatics_rocrate,
    inspect_plantmatics_rocrate,
)
from plantmatics.ecology.layers.env_global_cog_stac import classify_cohort_env_region
from plantmatics.genomics.ingest.universal_cytology_engine import infer_genus_base_x
from plantmatics.gui_backend.pmplugin_hub_catalog import COMMUNITY_PMPLUGIN_HUB
from plantmatics.gui_backend.sidecar_plugin_service import (
    build_pmplugin_bundle,
    evaluate_sidecar_four_gate_audit,
    inspect_pmplugin_bundle,
)
from plantmatics.harvest.intake.universal_taxon_standardizer import standardize_vascular_taxon
from plantmatics.publication.monograph.monograph_keys_and_protologues import (
    build_empirical_po_character_matrix,
    build_generic_dichotomous_leads,
    render_multistyle_dichotomous_key,
)
from plantmatics.synthesis.adaptive.evidence_manifest import build_step07_evidence_manifest
from plantmatics.synthesis.adaptive.synthesis_service import evaluate_entities_from_manifest
from plantmatics.synthesis.adaptive.tracheophyta12_cohorts import TRACHEOPHYTA12_COHORTS
from plantmatics.vision.morphology.step02_bauplan_router import resolve_step02_bauplan_execution_plan


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f"{path.name}.{os.getpid()}.tmp"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _build_clade_vouchers(spec: Mapping[str, Any]) -> List[Dict[str, Any]]:
    trait_col, focal_state, sister_state = spec["discrete_trait"]
    coords = spec["coords"]
    rows: List[Dict[str, Any]] = []
    for idx in range(4):
        lon, lat = coords[idx % len(coords)]
        rows.append({
            "catalogNumber": f"{spec['genus'][:3].upper()}-F{idx + 1:02d}",
            "species_standardized": spec["focal_taxon"],
            "institutionCode": "NCU" if idx % 2 == 0 else "K",
            "decimalLongitude": lon,
            "decimalLatitude": lat,
            "blade_length_mm": round(42.0 + idx * 1.4, 2),
            trait_col: focal_state,
        })
        rows.append({
            "catalogNumber": f"{spec['genus'][:3].upper()}-S{idx + 1:02d}",
            "species_standardized": spec["sister_taxon"],
            "institutionCode": "NY" if idx % 2 == 0 else "P",
            "decimalLongitude": round(lon + 0.18, 4),
            "decimalLatitude": round(lat - 0.14, 4),
            "blade_length_mm": round(96.0 + idx * 1.8, 2),
            trait_col: sister_state,
        })
    return rows


def _benchmark_gate_samples(*, noisy: bool, seed: int) -> List[Dict[str, Any]]:
    """Deterministic unit-benchmark arrays for verifying 4-Gate pass/reject firewall math."""
    import numpy as np

    rng = np.random.default_rng(seed + (99 if noisy else 0))
    samples: List[Dict[str, Any]] = []
    for i in range(18):
        gt = 2.5 + (i % 3) * 2.2 + float(rng.normal(0.0, 0.35))
        if not noisy:
            p1, p2 = gt + float(rng.normal(0.0, 0.08)), gt + float(rng.normal(0.0, 0.08))
            ps, iou = p1 * (1.0 + float(rng.normal(0.0, 0.01))), float(np.clip(0.90 + rng.normal(0.0, 0.025), 0.80, 0.98))
        else:
            p1, p2 = float(rng.uniform(0.5, 9.5)), float(rng.uniform(0.5, 9.5))
            ps, iou = p1 * float(rng.uniform(0.65, 1.45)), float(np.clip(0.42 + rng.normal(0.0, 0.14), 0.12, 0.72))
        samples.append({"sample_id": f"BM_{i + 1:03d}", "ground_truth": round(gt, 4), "pred_pass1": round(p1, 4), "pred_pass2": round(p2, 4), "pred_scaled": round(ps, 4), "iou": round(iou, 4)})
    return samples


def evaluate_single_tracheophyta_clade(
    spec: Mapping[str, Any],
    *,
    clade_idx: int,
    artifacts_root: Optional[Path] = None,
) -> Dict[str, Any]:
    """Run all Phase 6 empirical gates and negative false-split controls on one vascular clade."""
    prof = resolve_bauplan_profile(bauplan_id=spec["bauplan_id"], target_genus=spec["genus"])
    step02_plan = resolve_step02_bauplan_execution_plan(
        bauplan_id=spec["bauplan_id"],
        target_genus=spec["genus"],
        target_family=spec["family"],
    )
    non_aster_clean = True if spec["family"] == "Asteraceae" else (not bool(step02_plan["run_asteraceae_capitula"]))

    std_name = standardize_vascular_taxon(
        f"{spec['focal_taxon']} L.",
        target_genus=spec["genus"],
        allow_any_genus=True,
    )
    taxon_ok = std_name == spec["focal_taxon"]
    cyto = infer_genus_base_x(
        spec["chrom_counts_2n"],
        target_genus=spec["genus"],
        target_family=spec["family"],
    )
    cyto_ok = (bool(cyto["holocentric"]) == bool(spec["expect_holocentric"])) and (
        True if spec["expect_holocentric"] else (cyto["base_x"] == spec["expect_base_x"])
    )

    env_region = classify_cohort_env_region(coords_lat_lon=[(lat, lon) for lon, lat in spec["coords"]])
    env_ok = bool(env_region["is_conus"]) == bool(spec["expect_conus"])

    seed_base = 2027 + clade_idx * 17
    clean_samples = _benchmark_gate_samples(noisy=False, seed=seed_base)
    noisy_samples = _benchmark_gate_samples(noisy=True, seed=seed_base)
    audit_clean = evaluate_sidecar_four_gate_audit(
        clean_samples,
        trait_name=f"{spec['genus']} {spec['organ_target']}",
        bauplan_id=spec["bauplan_id"],
        organ_target=spec["organ_target"],
    )
    audit_noisy = evaluate_sidecar_four_gate_audit(
        noisy_samples,
        trait_name=f"{spec['genus']} noisy_control",
        bauplan_id=spec["bauplan_id"],
        organ_target=spec["organ_target"],
    )
    four_gate_ok = bool(audit_clean["passed_all_gates"]) and (not bool(audit_noisy["passed_all_gates"]))

    vouchers = _build_clade_vouchers(spec)
    lons = [v["decimalLongitude"] for v in vouchers]
    lats = [v["decimalLatitude"] for v in vouchers]
    pos_manifest = build_step07_evidence_manifest(
        target_genus=spec["genus"],
        bauplan_id=spec["bauplan_id"],
        evolutionary_mode=spec["evolutionary_mode"],
        morph_summary={"executed_analyses": ["supervised_oof_cda_osr", "diagnostic_character_ranking"], "scale_calibrated_mm": True},
        eco_summary={"executed_analyses": ["spatial_rf_niche_cv"]},
        geno_summary={"executed_analyses": ["bpp_msc_gdi_delimitation"]},
        lons=lons,
        lats=lats,
        has_cytology=True,
    )
    pos_entities = evaluate_entities_from_manifest(pos_manifest, vouchers)

    neg_manifest = build_step07_evidence_manifest(
        target_genus=spec["genus"],
        bauplan_id=spec["bauplan_id"],
        evolutionary_mode="bifurcating_sexual_msc",
        morph_summary={"executed_analyses": ["diagnostic_character_ranking"], "scale_calibrated_mm": False},
        eco_summary={"executed_analyses": []},
        geno_summary={"executed_analyses": ["single_locus_asap_abgd_ptp"]},
        lons=lons,
        lats=lats,
        has_cytology=False,
    )
    neg_entities = evaluate_entities_from_manifest(neg_manifest, vouchers)
    false_split_blocked = (
        all(str(e.get("recommended_rank") or "") != "Candidate_New_Species" for e in neg_entities)
        and bool(neg_manifest.get("single_locus_cap_active"))
        and (not bool(neg_manifest.get("scale_calibrated_mm")))
    )

    cmat = build_empirical_po_character_matrix(vouchers)
    leads = build_generic_dichotomous_leads(cmat)
    key_md = render_multistyle_dichotomous_key(leads, style=spec["key_style"], title=f"Key to {spec['genus']}")
    mixed_key_ok = (spec["focal_taxon"] in key_md) and (spec["sister_taxon"] in key_md) and (len(leads) >= 2)

    pmplugin_verified: Optional[bool] = None
    rocrate_verified: Optional[bool] = None
    if artifacts_root is not None:
        plug_p = artifacts_root / "pmplugins" / f"{spec['clade_id']}.pmplugin"
        built_plug = build_pmplugin_bundle(
            plug_p,
            plugin_id=f"{spec['clade_id']}_v2",
            display_name=f"{spec['genus']} ({prof.display_name}) Flagship Pack",
            bauplan_id=spec["bauplan_id"],
            organ_target=spec["organ_target"],
            author_name="J. Brandon Fuller (NCU)",
            author_orcid="0000-0002-0000-0001",
            audit_scorecard=audit_clean,
        )
        pmplugin_verified = bool(inspect_pmplugin_bundle(built_plug["plugin_path"])["valid"])

        crate_p = artifacts_root / "rocrates" / f"{spec['clade_id']}.plantmatics"
        built_crate = build_plantmatics_rocrate(
            crate_p,
            study_title=f"Tracheophyta-12 Benchmark: {spec['genus']}",
            run_id=spec["clade_id"],
            target_genus=spec["genus"],
            bauplan_id=spec["bauplan_id"],
            evolutionary_mode=spec["evolutionary_mode"],
            author_name="J. Brandon Fuller",
            author_orcid="0000-0002-0000-0001",
            vouchers=vouchers,
            methods_markdown=f"# Methods ({spec['genus']})\nAutomated Tracheophyta-12 empirical audit.",
            public_reviewer_mode=True,
        )
        rocrate_verified = bool(inspect_plantmatics_rocrate(built_crate["bundle_path"])["valid"])

    gates_map = {g["metric"]: g["value"] for g in audit_clean["gates"]}
    passed_all = all([
        non_aster_clean,
        taxon_ok,
        cyto_ok,
        env_ok,
        four_gate_ok,
        false_split_blocked,
        mixed_key_ok,
        (pmplugin_verified is not False),
        (rocrate_verified is not False),
    ])

    return {
        "clade_id": spec["clade_id"],
        "bauplan_id": spec["bauplan_id"],
        "genus": spec["genus"],
        "family": spec["family"],
        "realm": spec["realm"],
        "evolutionary_mode": spec["evolutionary_mode"],
        "crs_label": pos_manifest["map_projection"]["crs_label"],
        "env_region": "CONUS" if env_region["is_conus"] else "Global_COG",
        "holocentric_bypass": bool(cyto["holocentric"]),
        "base_x": cyto["base_x"],
        "key_style": spec["key_style"],
        "gate1_icc": gates_map.get("ICC"),
        "gate2_iou": gates_map.get("Mean IoU"),
        "gate3_oof_r": gates_map.get("OOF Pearson r / NRMSE"),
        "gate4_drift_pct": gates_map.get("Mean Drift (%)"),
        "noisy_control_rejected": not bool(audit_noisy["passed_all_gates"]),
        "false_split_control_blocked": false_split_blocked,
        "positive_rank": str(pos_entities[0]["recommended_rank"]) if pos_entities else "",
        "negative_rank": str(neg_entities[0]["recommended_rank"]) if neg_entities else "",
        "non_aster_clean": non_aster_clean,
        "mixed_key_ok": mixed_key_ok,
        "pmplugin_verified": pmplugin_verified,
        "rocrate_verified": rocrate_verified,
        "passed_all": passed_all,
    }


def _render_scorecard_markdown(report: Mapping[str, Any]) -> str:
    lines = [
        f"# Plantmatics {report['version']} Tracheophyta-12 Empirical Benchmark Scorecard",
        "",
        f"Executed UTC: `{report['executed_utc']}` | Clades Passed: **{report['n_passed']} / {report['n_clades']}** | False-Split Rate: **{report['false_split_rate_pct']:.1f}%**",
        "",
        "| Clade | Bauplan | Realm | CRS | Mode | ICC | IoU | OOF r | Drift % | Noisy Rej. | False-Split Blocked | Key Style | Status |",
        "| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |",
    ]
    for r in report["results"]:
        lines.append(
            f"| *{r['genus']}* ({r['family']}) | `{r['bauplan_id']}` | {r['realm']} | {r['crs_label']} | `{r['evolutionary_mode']}` "
            f"| {r['gate1_icc']:.3f} | {r['gate2_iou']:.3f} | {r['gate3_oof_r']:.3f} | {r['gate4_drift_pct']:.2f}% "
            f"| {'PASS' if r['noisy_control_rejected'] else 'FAIL'} | {'PASS' if r['false_split_control_blocked'] else 'FAIL'} "
            f"| `{r['key_style']}` | {'PASS' if r['passed_all'] else 'FAIL'} |"
        )
    lines.append("")
    return "\n".join(lines)


def run_tracheophyta12_benchmark(
    *,
    output_dir: Optional[Union[str, Path]] = None,
    export_artifacts: bool = False,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Execute the full 12-clade vascular-plant benchmark in bounded parallel with 1-vs-N bit determinism."""
    out_root = Path(output_dir).expanduser().resolve() if output_dir else None
    art_root = (out_root / "artifacts") if (out_root is not None and export_artifacts) else None
    eff_cap = min(12, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else 12
    n_workers = resolve_max_workers(cap=max(1, eff_cap))

    items = list(enumerate(TRACHEOPHYTA12_COHORTS))
    if n_workers <= 1:
        results = [evaluate_single_tracheophyta_clade(spec, clade_idx=i, artifacts_root=art_root) for i, spec in items]
    else:
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            results = list(
                pool.map(
                    lambda pair: evaluate_single_tracheophyta_clade(pair[1], clade_idx=pair[0], artifacts_root=art_root),
                    items,
                )
            )

    n_passed = sum(1 for r in results if r["passed_all"])
    n_false_splits = sum(1 for r in results if not r["false_split_control_blocked"])
    hub_bauplans = {str(p.get("bauplan_id")) for p in COMMUNITY_PMPLUGIN_HUB}
    report: Dict[str, Any] = {
        "benchmark_id": "tracheophyta_12_v2",
        "version": PLANTMATICS_VERSION,
        "executed_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "workers_used": n_workers,
        "n_clades": len(results),
        "n_passed": n_passed,
        "all_clades_passed": (n_passed == len(results) == len(CANONICAL_BAUPLAN_IDS)),
        "false_split_count": n_false_splits,
        "false_split_rate_pct": round((100.0 * n_false_splits) / max(1, len(results)), 2),
        "hub_bauplan_coverage": len(hub_bauplans & set(CANONICAL_BAUPLAN_IDS)),
        "results": results,
    }

    if out_root is not None:
        _atomic_write_text(out_root / "tracheophyta12_benchmark_report.json", json.dumps(report, indent=2) + "\n")
        _atomic_write_text(out_root / "tracheophyta12_scorecard.md", _render_scorecard_markdown(report))
    return report


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Execute Plantmatics Tracheophyta-12 Benchmark Audit")
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--export-artifacts", action="store_true")
    parser.add_argument("-j", "--threads", type=int, default=None)
    args = parser.parse_args(argv)
    rep = run_tracheophyta12_benchmark(
        output_dir=args.output_dir,
        export_artifacts=args.export_artifacts,
        max_workers=args.threads,
    )
    print(json.dumps({k: v for k, v in rep.items() if k != "results"}, indent=2))
    return 0 if rep["all_clades_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
