"""Stage workspace seeding, preflight orchestration, and Steps 01 to 07 CLI dispatchers for `engine_dag.py`."""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import time
from typing import Any, Dict, List, Mapping

from plantmatics.core.config.config import resolve_target_genus
from plantmatics.pipeline.dag.engine_dag_plan import link_or_copy_path_safe
from plantmatics.pipeline.dag.stage_memoization import (
    compute_cohort_fingerprint,
    compute_stage_fingerprint,
    record_stage_fingerprint,
    run_concurrent_preflight_enrichment,
    try_reuse_stage_outputs,
)
from plantmatics.pipeline.dag.step01_07_adaptive_bridge import (
    emit_step07_manifest_and_adaptive_plate,
    resolve_auto_geographic_scope,
    run_global_step01_bridge,
    should_use_global_multi_portal_step01,
)


def dir_has_files(path: Path) -> bool:
    """Return True when `path` exists and contains at least one regular file up to depth 2."""
    if not path.is_dir():
        return False
    for root, _dirs, files in os.walk(path):
        if files:
            return True
        rel_parts = Path(root).relative_to(path).parts
        if len(rel_parts) >= 2:
            continue
    return False


def prepare_run_workspace_and_preflight(engine: Any, env: Mapping[str, str]) -> None:
    """Create run directories, link or copy reusable Tier A assets, and run Step 01 + preflight filters."""
    for sub in ("data/tables", "outputs/figures", "outputs/reports", "logs"):
        (engine.run_dir / sub).mkdir(parents=True, exist_ok=True)
    study_root = getattr(engine, "study_dir", engine.workspace_root)
    if os.environ.get("PLANTMATICS_NO_LATEST_SYMLINK") != "1":
        latest_p = study_root / "runs" / "latest"
        try:
            if latest_p.is_symlink() or latest_p.is_file():
                latest_p.unlink(missing_ok=True)
            os.symlink(engine.run_id, str(latest_p))
        except OSError:
            (study_root / "runs" / "latest.txt").write_text(engine.run_id + "\n", encoding="utf-8")

    root_data = getattr(engine, "data_root", study_root / "data")
    if engine.reuse_canonical:
        seed_tables = (
            "curated_vouchers.csv",
            "extracted_leaf_manifest.csv",
            "failed_qc_vouchers.csv",
            "voucher_reproductive_metrics.csv",
            "voucher_phenological_states.csv",
        )
        lazy_csv = str(env.get("PLANTMATICS_LAZY_CSV_EXPORTS", "0")).strip() == "1"
        for tbl in seed_tables:
            src_t = root_data / "tables" / tbl
            dst_t = engine.run_dir / "data" / "tables" / tbl
            if src_t.is_file() and not dst_t.is_file():
                if lazy_csv or (engine.start_step >= 3 and tbl == "extracted_leaf_manifest.csv"):
                    link_or_copy_path_safe(src_t, dst_t)
                else:
                    shutil.copy2(str(src_t), str(dst_t))
        for asset in ("masks", "contours"):
            src_a = root_data / asset
            dst_a = engine.run_dir / "data" / asset
            if dir_has_files(src_a) and not dir_has_files(dst_a):
                link_or_copy_path_safe(src_a, dst_a)
    else:
        for sub_a in ("data/masks", "data/contours", "data/cropped_patches/capitula"):
            (engine.run_dir / sub_a).mkdir(parents=True, exist_ok=True)

    eff_scope = resolve_auto_geographic_scope(engine)
    if 1 in engine.plan.active_steps:
        if should_use_global_multi_portal_step01(engine):
            run_global_step01_bridge(engine, env)
        else:
            h_args: List[str] = [
                "--out-dir", "data/raw_vouchers",
                "--output-csv", str(engine.run_dir / "data/tables/curated_vouchers.csv"),
                "--output-plot", str(engine.run_dir / "outputs/figures/fig01_cohort_biogeography_and_authority.png"),
                "--download-images", "--expand-synonyms",
                "--concurrency", str(min(32, engine.eff_threads)),
            ]
            if engine.taxa:
                h_args.extend(["--taxon", *engine.taxa])
            elif engine.focal_taxon and engine.intraspecific_mode:
                h_args.extend(["--taxon", engine.focal_taxon])
            if eff_scope:
                h_args.extend(["--geographic-scope", eff_scope])
            if engine.include_western:
                h_args.append("--include-western")
            if engine.countries:
                h_args.extend(["--countries", *engine.countries])
            if engine.force or engine.resegment:
                h_args.append("--force")
            engine.run_py("plantmatics/harvest/intake/01_voucher_harvester.py", h_args, env)

    run_v_csv = engine.run_dir / "data/tables/curated_vouchers.csv"
    if not run_v_csv.is_file() and engine.reuse_canonical and (root_data / "tables/curated_vouchers.csv").is_file():
        shutil.copy2(str(root_data / "tables/curated_vouchers.csv"), str(run_v_csv))

    pf_args = [
        str(engine.run_dir), str(root_data), engine.focal_taxon, ",".join(engine.exclude_taxa),
        "true" if engine.intraspecific_mode else "false", str(engine.gold_anchors), engine.determiner_tier,
        "true" if engine.exclude_misidentified else "false", engine.triage_source,
        "true" if engine.discover_complexes else "false",
        "0.03", str(engine.spatial_thin_km), "", "", "false",
        "true" if engine.reuse_canonical else "false", ",".join(engine.taxa), str(root_data),
        str(engine.start_step), "", "50.0", "true", str(study_root),
        eff_scope, "true" if engine.include_western else "false", engine.reassigned_from,
    ]
    engine.run_py("plantmatics/pipeline/cli/preflight_cohort.py", pf_args, env)

    if not engine.demo:
        per_w = str(max(1, min(8, engine.eff_threads // 2)))
        pf_tasks: List[Any] = []
        if not engine.skip_env_download and 5 in engine.plan.active_steps:
            from plantmatics.ecology.layers.download_environmental_layers import classify_cohort_env_region

            env_reg = classify_cohort_env_region(vouchers_csv=run_v_csv, db_path=engine.db_path)
            env_args = ["--env-dir", str(root_data / "environmental"), "--vouchers", str(run_v_csv), "--workers", per_w]
            pf_tasks.append(("env_layers", lambda a=env_args: engine.run_py("plantmatics/ecology/layers/download_environmental_layers.py", a, env, allow_fail=True)))
            if env_reg.get("is_conus", True):
                gc_args = [*env_args, *(["--skip-nwi-network"] if engine.skip_nwi_network else [])]
                pf_tasks.append(("geochem_wetland", lambda a=gc_args: engine.run_py("plantmatics/ecology/layers/download_geochem_wetland_layers.py", a, env, allow_fail=True)))
        if not engine.skip_cytology_download and (6 in engine.plan.active_steps or 7 in engine.plan.active_steps):
            cyto_args = ["--cytology-dir", str(root_data / "cytology"), "--sync-db-only", "--workers", per_w]
            pf_tasks.append(("cytology_sync", lambda a=cyto_args: engine.run_py("plantmatics/genomics/download/download_public_cytology.py", a, env, allow_fail=True)))
        if not engine.skip_backbone_download:
            pf_tasks.append(("backbone_sync", lambda: engine.run_py("plantmatics/harvest/authority/download_taxonomic_backbone.py", ["--sync-db-only", "--workers", per_w], env, allow_fail=True)))
        run_concurrent_preflight_enrichment(engine, env, run_v_csv=run_v_csv, root_data=root_data, tasks_override=pf_tasks)


def execute_dag_step(
    engine: Any,
    step_num: int,
    env: Mapping[str, str],
    warm_r_sock: str,
    timings: Dict[str, float],
) -> None:
    """Dispatch one active pipeline stage (`2..7`) with content-addressed memoization."""
    t0 = time.monotonic()
    rdir = engine.run_dir
    memo_fp = ""
    if step_num >= 3 and not engine.demo and not engine.force and not engine.resegment:
        cohort_h = getattr(engine, "_cohort_fingerprint", "")
        if not cohort_h:
            cohort_h = compute_cohort_fingerprint(rdir / "data/tables/curated_vouchers.csv", engine.db_path)
            engine._cohort_fingerprint = cohort_h
        fp_map = getattr(engine, "_stage_fingerprints", {})
        up_steps = {3: (), 4: (3,), 5: (), 6: (), 7: (3, 4, 5, 6)}.get(step_num, ())
        up_fps = {u: fp_map[u] for u in up_steps if u in fp_map}
        stage_params = {
            "focal": engine.focal_taxon, "intra": engine.intraspecific_mode,
            "bauplan": engine.bauplan_id, "evo": engine.evolutionary_mode,
            "stat_mode": env.get("PLANTMATICS_STAT_MODE", "publication_exact"),
            "morph_plan": env.get("PLANTMATICS_MORPH_PLAN", ""), "eco_plan": env.get("PLANTMATICS_ECOLOGY_PLAN", ""),
            "geno_plan": env.get("PLANTMATICS_GENOMICS_PLAN", ""), "defer_figs": engine.defer_figures,
        }
        memo_fp = compute_stage_fingerprint(step_num, cohort_hash=cohort_h, upstream_fps=up_fps, params=stage_params)
        fp_map[step_num] = memo_fp
        engine._stage_fingerprints = fp_map
        reused = try_reuse_stage_outputs(engine.db_path, stage_num=step_num, fingerprint=memo_fp, target_run_dir=rdir)
        if reused is not None:
            timings[f"step0{step_num}_sec"] = round(time.monotonic() - t0, 3)
            timings[f"step0{step_num}_saved_sec"] = float(reused.get("saved_sec", 0.0))
            return

    common_flags: List[str] = []
    if engine.focal_taxon:
        common_flags.extend(["--focal-taxon", engine.focal_taxon])
    if engine.intraspecific_mode:
        common_flags.append("--intraspecific-mode")
    if engine.demo:
        common_flags.append("--demo")
    if step_num == 2:
        s2_args = [
            "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
            "--output-dir", str(rdir / "data"),
            "--threads", str(env["PLANTMATICS_MAX_WORKERS"]),
        ]
        if engine.force or engine.resegment:
            s2_args.append("--force")
        if engine.limit is not None:
            s2_args.extend(["--limit", str(int(engine.limit))])
        if engine.gpu_batch_size is not None:
            s2_args.extend(["--gpu-batch-size", str(int(engine.gpu_batch_size))])
        engine.run_py("plantmatics/pipeline/cli/02_segment_and_extract.py", s2_args, env, use_lm3=True)
        timings["step02_sec"] = round(time.monotonic() - t0, 3)
    elif step_num == 3:
        engine.run_r("plantmatics/morphometrics/efa_ect/03_fourier_extractor.R", [
            "--input", str(rdir / "data/contours"), "--contours-dir", str(rdir / "data/contours"),
            "--manifest", str(rdir / "data/tables/extracted_leaf_manifest.csv"),
            "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
            "--output", str(rdir / "data/tables/leaf_efa_harmonics.csv"),
            "--output-individual", str(rdir / "data/tables/leaf_efa_harmonics_individual.csv"),
            "--figures-dir", str(rdir / "outputs/figures"),
        ], env, warm_r_sock)
        timings["step03_sec"] = round(time.monotonic() - t0, 3)
        if memo_fp:
            record_stage_fingerprint(engine.db_path, stage_num=3, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step03_sec"])
    elif step_num == 4:
        morph_plan = str(env.get("PLANTMATICS_MORPH_PLAN") or "").strip()
        morph_in = str(env.get("PLANTMATICS_MORPH_INPUTS") or "").strip()
        morph_stage = rdir / "outputs/morph_staged"
        if morph_in:
            from plantmatics.morphometrics.intake.canonical_morph_bundle import build_morphometric_bundle
            build_morphometric_bundle(json.loads(morph_in), target_genus=engine.focal_taxon or resolve_target_genus(), bauplan_id=engine.bauplan_id, stage_dir=morph_stage)
        s4_flags = [f for f in common_flags if f != "--demo"]
        s4_args = [
            "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
            "--harmonics", str(rdir / "data/tables/leaf_efa_harmonics.csv"),
            "--reproductive", str(rdir / "data/tables/voucher_reproductive_metrics.csv"),
            "--allometry-report", str(rdir / "outputs/reports/allometry_significance_audit.csv"),
            "--allometry-pairwise", str(rdir / "outputs/reports/allometry_pairwise_trajectories.csv"),
            "--allometry-plot", str(rdir / "outputs/figures/fig04a_foliar_allometry_audit.png"),
            "--output-batch-audit", str(rdir / "outputs/reports/institutional_batch_effect_audit.csv"),
            "--output-flags", str(rdir / "data/tables/morphometric_flags.csv"),
            "--output-plot", str(rdir / "outputs/figures/fig04b_gmm_cda_morphometrics.png"),
            "--ecoregion-plot", str(rdir / "outputs/figures/fig04c_ecoregion_and_batch_audit.png"),
            "--output-report", str(rdir / "outputs/reports/gmm_bayes_factors_summary.csv"), *s4_flags,
        ]
        if morph_plan:
            s4_args.extend(["--morph-plan", morph_plan, "--morph-stage-dir", str(morph_stage)])
        engine.run_r("plantmatics/morphometrics/gmm_cda/04_gmm_morphotools.R", s4_args, env, warm_r_sock)
        timings["step04_sec"] = round(time.monotonic() - t0, 3)
        if memo_fp:
            record_stage_fingerprint(engine.db_path, stage_num=4, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step04_sec"])
    elif step_num == 5:
        eco_plan = str(env.get("PLANTMATICS_ECOLOGY_PLAN") or "").strip()
        eco_inputs_env = str(env.get("PLANTMATICS_ECOLOGY_INPUTS") or "").strip()
        eco_stage_dir = rdir / "outputs/ecology_staged"
        if eco_inputs_env:
            from plantmatics.ecology.intake.canonical_eco_bundle import build_ecological_bundle
            build_ecological_bundle(
                json.loads(eco_inputs_env), target_genus=engine.focal_taxon or resolve_target_genus(),
                bauplan_id=engine.bauplan_id, db_path=engine.db_path, stage_dir=eco_stage_dir,
            )
        root_data = getattr(engine, "data_root", engine.workspace_root / "data")
        s5_args = [
            "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
            "--pheno-states", str(rdir / "data/tables/voucher_phenological_states.csv"),
            "--env-dir", str(root_data / "environmental"),
            "--ssurgo-table", str(rdir / "data/tables/ssurgo_edaphic_validation.csv"),
            "--contingency-table", str(rdir / "outputs/reports/micro_edaphic_outcrop_contingency.csv"),
            "--pheno-anomalies", str(rdir / "data/tables/phenological_anomalies.csv"),
            "--pheno-summary", str(rdir / "outputs/reports/phenological_anomaly_summary.csv"),
            "--pheno-plot", str(rdir / "outputs/figures/fig05b_hopkins_circular_phenology.png"),
            "--output-flags", str(rdir / "data/tables/multimodal_conflict_flags.csv"),
            "--output-summary", str(rdir / "outputs/reports/multimodal_spatial_rf_summary.csv"),
            "--output-plot", str(rdir / "outputs/figures/fig05a_ecological_niche_and_rf_importance.png"),
            "--sdm-plot", str(rdir / "outputs/figures/fig05c_sdm_suitability_and_distribution_map.png"),
            *common_flags,
        ]
        if eco_plan:
            s5_args.extend(["--ecology-plan", eco_plan, "--ecology-stage-dir", str(eco_stage_dir)])
        engine.run_r("plantmatics/ecology/niche_and_sdm/05_multimodal_spatial_rf.R", s5_args, env, warm_r_sock)
        timings["step05_sec"] = round(time.monotonic() - t0, 3)
        if memo_fp:
            record_stage_fingerprint(engine.db_path, stage_num=5, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step05_sec"])
    elif step_num == 6:
        root_data = getattr(engine, "data_root", engine.workspace_root / "data")
        geno_dir = Path(env.get("PLANTMATICS_GENOMICS_DIR") or (root_data / "genomics"))
        plan_json = str(env.get("PLANTMATICS_GENOMICS_PLAN") or "").strip()
        raw_inputs_env = str(env.get("PLANTMATICS_GENOMICS_INPUTS") or "").strip()
        parsed_out = rdir / "outputs/reports"
        has_geno = False
        if raw_inputs_env:
            from plantmatics.genomics.intake.canonical_bundle import build_molecular_bundle
            input_paths = json.loads(raw_inputs_env)
            bundle = build_molecular_bundle(
                input_paths, target_genus=engine.focal_taxon or resolve_target_genus(),
                db_path=engine.db_path, auto_align=True, stage_dir=parsed_out,
            )
            has_geno = bundle.profile.n_samples > 0
        else:
            st_json = parsed_out / ".step06_ingest_status.json"
            engine.run_py("plantmatics/genomics/ingest/06_ingest_genetic_data.py", [
                "--genomics-dir", str(geno_dir), "--out-dir", str(parsed_out),
                "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
                "--genomic-tier", "auto", "--auto-skip-if-empty", "--emit-status-json", str(st_json),
                "--db-path", str(engine.db_path), *common_flags,
            ], env)
            has_geno = bool(st_json.is_file() and json.loads(st_json.read_text(encoding="utf-8")).get("has_geno"))
            st_json.unlink(missing_ok=True)
        if has_geno:
            s6_args = [
                "--genomics-dir", str(geno_dir), "--parsed-dir", str(parsed_out),
                "--out-dir", str(rdir / "outputs/genomics"), "--tables-dir", str(rdir / "data/tables"),
                "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"), "--genomic-tier", "auto",
                "--figure-a", str(rdir / "outputs/figures/fig06a_genomic_pcoa_tree_concordance.png"),
                "--figure-b", str(rdir / "outputs/figures/fig06b_reticulation_gdi_landscape.png"),
                "--figure-c", str(rdir / "outputs/figures/fig06c_cytonuclear_paralog_cytotype_audit.png"),
                "--run-id", engine.run_id, "--db", str(engine.db_path), *common_flags,
            ]
            if plan_json:
                s6_args.extend(["--genomics-plan", plan_json])
            engine.run_r("plantmatics/genomics/phylo/06_genomic_phylogenomics.R", s6_args, env, warm_r_sock)
        timings["step06_sec"] = round(time.monotonic() - t0, 3)
        if memo_fp:
            record_stage_fingerprint(engine.db_path, stage_num=6, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step06_sec"])
    elif step_num == 7:
        if engine.lineage_diagnosability_source:
            src_dir = engine.workspace_root / "runs" / engine.lineage_diagnosability_source
            diag_args = [
                "--source-run-dir", str(src_dir),
                "--out-dir", str(rdir),
                "--focal-taxon", engine.focal_taxon or resolve_target_genus(),
                "--db", str(engine.db_path),
            ]
            engine.run_r("plantmatics/synthesis/discovery/step07_lineage_diagnosability.R", diag_args, env, warm_r_sock)
            timings["step07_sec"] = round(time.monotonic() - t0, 3)
            if memo_fp:
                record_stage_fingerprint(engine.db_path, stage_num=7, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step07_sec"])
            return
        genus_slug = re.sub(r"[^A-Za-z0-9]+", "_", engine.focal_taxon or resolve_target_genus()).strip("_") or "Taxon"
        rep_md = rdir / "outputs/reports" / f"{genus_slug}_Taxonomic_Revision_Summary.md"
        s7_args = [
            "--vouchers", str(rdir / "data/tables/curated_vouchers.csv"),
            "--harmonics", str(rdir / "data/tables/leaf_efa_harmonics.csv"),
            "--morphometrics", str(rdir / "data/tables/morphometric_flags.csv"),
            "--multimodal-flags", str(rdir / "data/tables/multimodal_conflict_flags.csv"),
            "--gmm-summary", str(rdir / "outputs/reports/gmm_bayes_factors_summary.csv"),
            "--niche-summary", str(rdir / "outputs/reports/multimodal_spatial_rf_summary.csv"),
            "--output-queue", str(rdir / "data/tables/triage_queue.csv"),
            "--output-plot", str(rdir / "outputs/figures/fig07a_integrative_taxonomic_synthesis.png"),
            "--output-report", str(rep_md),
            "--output-html", str(rdir / "outputs/reports/Triage_Dashboard_Interactive.html"),
            "--output-complexes", str(rdir / "outputs/reports/empirical_taxon_complexes.csv"),
            "--output-affinity", str(rdir / "outputs/reports/pairwise_taxon_affinity_matrix.csv"),
            "--output-neighbors", str(rdir / "outputs/reports/focal_auto_neighbors.txt"),
            "--output-complex-plot", str(rdir / "outputs/figures/fig07b_taxon_complex_delimitation_network.png"),
            *common_flags,
        ]
        if (rdir / "outputs/genomics/genomic_assignments.csv").is_file():
            s7_args.extend(["--genomic-dir", str(rdir / "outputs/genomics")])
        engine.run_r("plantmatics/synthesis/triage/07_triage_dashboard_synthesis.R", s7_args, env, warm_r_sock)
        emit_step07_manifest_and_adaptive_plate(engine, env, warm_r_sock)
        timings["step07_sec"] = round(time.monotonic() - t0, 3)
        if memo_fp:
            record_stage_fingerprint(engine.db_path, stage_num=7, fingerprint=memo_fp, run_id=engine.run_id, run_dir=rdir, elapsed_sec=timings["step07_sec"])
