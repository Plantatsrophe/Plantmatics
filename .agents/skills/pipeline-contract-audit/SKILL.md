---
name: pipeline-contract-audit
description: Enforces LeafMachine3 computer vision and morphometric guardrails, audits cross-stage Python and R SQLite/CSV schema contracts, and runs the test suite.
---

# Pipeline Contract Audit and CV Guardrails (`UNC-BOT-SOP-2026-04-REV5`)

Use this skill before committing code changes, after modifying pipeline stages (`01` through `07`), or when diagnosing missing-column, coordinate unscaling, or join-key discrepancies across Python and R scripts.



## Part 1: Computer Vision and Morphometric Guardrails (LeafMachine3)

Every CV plus extraction and morphometrics module in `scripts/vision/`, `scripts/pipeline/`, and `scripts/morphometrics/` must enforce these invariants:

### 1. Working-Frame Coordinate Unscaling (`work_scale`)
* When LeafMachine3 processes downscaled or letterboxed representations (`work_scale`), all bounding boxes, polygon vertices, landmark coordinates, and binary masks saved to database tables or exported manifests must be divided by `work_scale` to return to native full-sheet coordinates:
  $$\text{coord}_{\text{native}} = \frac{\text{coord}_{\text{work}}}{\text{work\_scale}}$$
* Columns with suffix `_px` (e.g., `petiole_length_px`, `plant_height_px`, contour vertices) must strictly represent coordinates on the original unscaled image.

### 2. Read-Only 3-Class LeafMachine3 Organ Masks Paired With Ungated `UNet++ v9` Filtering and Multi-Island Topology
* Module 8 instance segmentation (`lm3_leaf_segmenter__yolo26x_seg_1024`) outputs 3 semantic classes: `Leaf` (lamina, class 0), `Petiole` (class 1), and `Hole` (sinuses or perforations, class 2).
* `write_plantmatics_lm3_settings_yaml()` (`step02_lm3_native_runner.py`) runs `leafmachine3.machine3` directly with `leaf_segmenter.include_partial: false`, `landmark_detector.include_partial: false`, `modules.ruler_cf.use_CF_predicted_by_MP: false`, `green_index` `white_peak_check: true`, and `UNet++ v9` (`paperclean` and `LLR_Hyst_KeepBlobs` inherited untouched from `LeafMachine3/LM3_settings.yaml`) across all herbarium scans. Optional *Packera*-adapted drop-in ONNX checkpoints train externally via `scripts/annotation_and_training/` without modifying `LeafMachine3/` source code or database schemas, while three Step 02 ONNX sidecars (`step02_stem_field_sidecar.py` + `step02_stem_field_decoder.py`, `step02_vestiture_sidecar.py`, and `step02_roots_habit_sidecar.py`) handle primary stem-height and cut-stem detection, Model D foliar/axil/partial-leaf vestiture, and Model C underground habit.
* `parcel_lm3_specimen_sheet()` (`step02_lm3_db_parceler.py`) and `assemble_packera_voucher_readout()` (`step02_packera_organismal_readout.py`) consume `<run_name>.sqlite`, `Leaf_Oriented` masks, and `.h5` ECT matrices read-only; they skip zero-length `leaf_petiole` rows (`<= 0`) in favor of the unscaled 7-point `keypoints_31` petiole polyline while recording `has_native_petiole_mask`, evict non-plant archival tags and labels with `< 12%` `UNet++` plant overlap (`efa_qc_pass = 0`, `NON_PLANT_ARCHIVAL_ARTIFACT`), flag white-peak bleed (`PAPER_OR_TAPE_MASK_BLEED`) and degraded blades (`DEGRADED_OR_TATTERED_BLADE`) via `measure_lm3_white_peak_and_roughness()`, and wire `compute_calibrated_blade_photometry(..., specimen_mask=...)` directly to the ungated `UNet++` foreground mask on real scans to isolate plant lamina tissue without custom color-strap heuristics.
* `step02_rosette_crown_pose.py` guards sheet-space `keypoints_31` against crop-origin double-offsetting and keeps `petiole_width_px = None` when native petiole masks are absent. `approximate_petiole_and_scape_metrics()` masks upward stem-bleed petioles (`petiole_to_blade_ratio > 2.5` oriented toward the inflorescence) and honors native `LeafMachine3`'s missing-petiole contract: when both `keypoints_31` and segmented petiole skeletons are absent on a basal leaf, `petiole_length_px`, `petiole_length_mm`, and `petiole_to_blade_ratio` remain `NaN`/`NULL`, and occluded basal petioles mask `scape_to_basal_leaf_ratio` to `NaN`/`NULL`. Calibrated `< 6.0 mm` scale-bractlets reclassify from `basal` to `cauline`, and cut stems (`is_cut_stem` via `BaseCls` at `cut_thresh = 0.45` or unrooted sheets lacking verified `Roots`) mask `plant_height_cm`, `plant_height_mm`, and `scape_to_basal_leaf_ratio` to `NaN`/`NULL`.
* All `Leaf`/`Petiole`/`Hole` masks emitted by Module 8 remain strictly read-only and uncut with zero post-hoc mask mutation; `Hole` subtraction occurs solely inside LeafMachine3's native segmentation output.
* Deeply dissected or pinnatifid rosettes that yield multi-island or enclosed-void masks (`non_jordan_mask` in Step 03) bypass EFA harmonic fitting and retain their geometry via 1-OTU = 1-vote `ECT_PC1..8` topology without synthetic mask bridging.
* Step 02 (`classify_leaf_zone_anatomical` paired with `rescue_sibling_occluded_rosette_petioles()`) computes a shape-free Two-Expert continuous shoot coordinate $s_{\text{dev}} = 1 - p_{\text{basal}} \in [0.02, 0.98]$ stored losslessly via `(leaf_zone, leaf_zone_confidence)`. Step 03 (`fit_apply_step03_ontogenetic_reaction_norms` in `dissect_ontogeny_reaction_norm.R`) fits a taxon-blind global quadratic population curve `B_global` paired with closed-form $3 \times 3$ Empirical Bayes MoM/REML `BLUP` slopes (`n >= 3` leaves and `s_span >= 0.30`): pure basal rosettes (`s_min <= 0.35`) retain exact unweighted medians, transitional shoots (`0.35 < s_min <= 0.50`) replace harmonics at `s = 0` with `efourier_i` scalar reconstruction, and apical-only clippings (`s_min > 0.65`) route passively to `Cauline_Only_Fallback` with basal columns masked `NA`.

### 3. Homologous `k = 1` Contour Geometry (`lamina_base -> lamina_tip`)
* Step 02 exports 120-vertex tip-up contours in `extracted_leaves.contour_xy_json` oriented along `lamina_base -> lamina_tip` in an upright frame with vertex 1 anchored at the anatomical lamina-petiole junction (`lamina_base`).
* Step 03 maps upright contours onto the horizontal axis via `align_contour_horizontal_xax()`, enforces vertex-1-preserving clockwise (CW) contour ordering via `ensure_clockwise_keep_start_r()`, applies centroid centering and isotropic scaling (`coo_center() %>% coo_scale()`), and executes `Momocs::efourier` with `norm = FALSE` and `start = FALSE`:
  ```r
  Momocs::efourier(out_obj, nb.h = H_opt, norm = FALSE, start = FALSE)
  ```
  This protocol preserves `k = 1` homologous orientation alongside rotation and starting-point homology without first-harmonic ellipse rotation.

### 4. Gold-Priority Multi-Modal Active vs. Passive Determiner Authority Split
* **Authority Weights and Pool Caps:** Base precision weights assign `Tier_0_Type_Anchor` (`3.0` primary, `2.5` syntype, `2.15` paratype), `Tier_1_Gold` (`2.0` post-1960 specialist monographers), `Tier_1b_Author_Hypothesis` (`0.75` discovery weight for J. Brandon Fuller so working concepts remain independently falsifiable; `Tier_0_Type_Anchor` on verified types), `Tier_2_Silver` (`0.75`), `Promoted_Bronze` (`0.50`), and `Tier_3_Bronze` (`0.0`). Whenever a taxon holds $N_{\text{type+gold}} \ge 5$ (`min_type_gold_for_cap = 5`), `.apply_stratified_silver_pool_cap()` caps combined `Tier_2_Silver` plus `Tier_1b_Author_Hypothesis` weight at `<= 40%` (`silver_max_pool_share = 0.40`).
* **Pure-Gold Regional Filtering (`min_gold_pure = 15`) and Passive Projection:** Whenever clean Gold anchors reach $N_{\text{gold}} \ge 15$, geographically covered `Tier_2_Silver` and `Tier_1b_Author_Hypothesis` vouchers project passively out-of-sample, whereas `.compute_regional_gold_uncovered_mask(..., cell_km = 50.0)` retains spatially non-redundant regional Silver and Author-Hypothesis anchors (`> 50 km` from nearest Gold or in Gold-uncovered states) alongside multi-modal (`G = 1..3`) within-taxon sub-anchors. Unpromoted `Tier_3_Bronze`, `Reassigned_Passive`, `Passive_Heterotypic_Type_Audit`, and `Passive_Open_or_Hybrid_Concept` vouchers receive weight $0.0$ during training and project into fitted spaces without altering reference geometry.

### 5. Direct Native `LeafMachine3` Execution and SQLite Parceling (`step02_lm3_native_runner.py`, `step02_lm3_db_parceler.py`)
* Step 02 stages `.webp`, `.jpg`, `.jpeg`, and `.png` voucher symlinks (with POSIX hard-link fallback when distinct `catalogNumber` rows share an image file) and invokes `leafmachine3.machine3` directly inside `.venv_LM3` with zero modifications inside `LeafMachine3/`.
* `parcel_lm3_specimen_sheet()` unscales all working-frame bounding boxes, polygons, landmarks, areas, and `cf_px_per_cm` values by `work_scale` (`pixels_per_mm = (cf_px_per_cm / 10.0) / work_scale`), preserves cordate full-span `blade_length_px` alongside reniform `aspect_ratio < 1.0`, and rolls `.h5` `ect_data/matrix` by `-theta_up_index` into `32 x 360` `float32` `.npy` arrays.
* Dual-layer incremental resumption skips completed vouchers in `data/plantmatics.sqlite` when `--force` is omitted while preserving `input_vouchers/` links (`prune_unlisted=False`, `overwrite=False`) so `LeafMachine3` resumes its SQLite project ledger on newly appended vouchers alone.
* Species-agnostic quality floors in `ConservativeQualityFloor` (`step02_conservative_quality_gate.py`) enforce `min_area_px = 5000.0`, `min_basal_blade_length_mm = 8.0`, `min_cauline_blade_length_mm = 6.0`, `>= 9.5 px/mm`, and `>= 90.0` focus at `10 px/mm` for calibrated physical traits while decoupling scale-free `efa_qc_pass` and `ect_qc_pass` from ruler calibration and retaining all passing leaves without a sheet-wide leaf cap.



## Part 2: Automated Cross-Stage SQLite/CSV Contract and Hygiene Audit

### 1. Zero `_archive` Coupling and Obsolete Token Scan
Active files must never reference `_archive` paths and must contain zero obsolete framework remnants:

```bash
python3 - <<'EOF'
import sys
from pathlib import Path

root = Path(".").resolve()
active_files = [
    p for p in list(root.rglob("*.py")) + list(root.rglob("*.R"))
    if "_archive" not in p.parts and ".venv" not in p.parts
    and ".venv_LM3" not in p.parts and "LeafMachine3" not in p.parts
]

violations = []
for f in sorted(active_files):
    rel = f.relative_to(root)
    if rel.parts[:2] == ("scripts", "tests"):
        continue
    for lineno, line in enumerate(f.read_text(encoding="utf-8", errors="ignore").splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("#"):
            continue
        if "_archive" in line:
            violations.append(f"{rel}:{lineno}: {stripped}")

if violations:
    print("[FAIL] Forbidden _archive references found:")
    for v in violations:
        print("  -", v)
    sys.exit(1)
print(f"[PASS] Scanned {len(active_files)} active files: 0 _archive leaks.")
EOF
```

### 2. Cross-Stage Handshake Contract Verification Script
Verifies column agreements, composite keys `(catalogNumber, plant_individual_id)`, and handshakes across stages:

```bash
python3 - <<'EOF'
import sys
from pathlib import Path

scripts = [
    "scripts/core/db.py", "scripts/core/db_utils.R", "scripts/core/harvester.py",
    "scripts/pipeline/02_segment_and_extract.py", "scripts/morphometrics/03_fourier_extractor.R",
    "scripts/morphometrics/04_gmm_morphotools.R", "scripts/morphometrics/authority_weighting_utils.R",
    "scripts/analysis/05_multimodal_spatial_rf.R", "scripts/analysis/06_genomic_phylogenomics.R",
    "scripts/analysis/07_triage_dashboard_synthesis.R", "scripts/analysis/taxon_complex_discovery_utils.R",
    "scripts/pipeline/preflight_cohort.py", "scripts/pipeline/preflight_cohort_helpers.py", "install_r_packages.R",
]

missing = [s for s in scripts if not Path(s).exists()]
if missing:
    print(f"[FAIL] Missing pipeline scripts: {missing}")
    sys.exit(1)

def read_globs(*patterns):
    seen, chunks = set(), []
    for pat in patterns:
        for p in sorted(Path(".").glob(pat)):
            if p.is_file() and p.suffix in {".py", ".R"} and p not in seen:
                seen.add(p)
                chunks.append(p.read_text(encoding="utf-8", errors="ignore"))
    return "\n".join(chunks)

s_db = read_globs("scripts/core/db*.py")
s_db_r = read_globs("scripts/core/db*.R")
s_harv = read_globs("scripts/core/harvester.py", "scripts/core/taxonomy_authority.py", "scripts/core/step01_*.py", "scripts/data_prep/build_historical_infraspecific_registry.py")
s02 = read_globs("scripts/pipeline/02_segment_and_extract.py", "scripts/vision/*.py")
s03 = read_globs(
    "scripts/morphometrics/03_fourier_extractor.R", "scripts/morphometrics/step03_*.R",
    "scripts/morphometrics/dissected_leaf_utils.R", "scripts/morphometrics/dissect_*.R",
    "scripts/morphometrics/fourier_parallel_utils.R",
    "scripts/morphometrics/authority_weighting_utils.R", "scripts/morphometrics/auth_*.R",
)
s04 = read_globs(
    "scripts/morphometrics/04_gmm_morphotools.R", "scripts/morphometrics/step04_*.R",
    "scripts/morphometrics/step04_*.py",
    "scripts/morphometrics/gmm_icl_bootstrap_utils.R", "scripts/morphometrics/plasticity_mitigation_utils.R",
    "scripts/morphometrics/pub_*.R", "scripts/morphometrics/ecoregion_*.R",
)
s_auth = read_globs("scripts/morphometrics/authority_weighting_utils.R", "scripts/morphometrics/auth_*.R")
s05 = read_globs("scripts/analysis/*05*.R", "scripts/analysis/edaphic_*.R", "scripts/data_prep/env_north_america_substrate.py", "scripts/data_prep/enrich_na_substrate_cache.py")
s06 = read_globs("scripts/analysis/*06*", "scripts/data_prep/*06*")
s07 = read_globs("scripts/analysis/*07*.R", "scripts/analysis/genomic_triage_utils.R", "scripts/analysis/fsus_*.py", "scripts/pipeline/step07_*.py")
s_comp = read_globs("scripts/analysis/taxon_complex_discovery_utils.R", "scripts/analysis/step07_complex_affinity_utils.R")

checks = [
    ("db.py defines schema, WAL mode, tables, master view & Python CTE pushdown", "v_integrative_triage_master" in s_db and "PRAGMA journal_mode = WAL" in s_db and "build_run_scoped_master_view_sql_py" in s_db),
    ("db_schema_step02_rebuild enforces canonical 26/83/27 Tier-A rebuild", "_rebuild_tier_a_step02_tables_if_needed" in s_db),
    ("db_schema_master_view_a projects direct om.* petiole columns", "om.petiole_length_mm" in s_db and "om.petiole_to_blade_ratio" in s_db),
    ("db_utils.R exposes R connection, dynamic genus & master view helpers", "v_integrative_triage_master" in s_db_r and "RSQLite::SQLite()" in s_db_r and "resolve_target_genus_r" in s_db_r),
    ("db_utils.R provides type edaphic z-score handling", "type_edaphic_z_score" in s_db_r),
    ("01 parses determiner tier with collector isolation & duplicate guard", "_should_fallback_to_collector" in s_harv and "exsiccatae_taxonomic_conflict" in s_harv),
    ("01 defines nomenclatural type hierarchy, subranks & cascading priority", "PRIMARY_TYPE_STATUSES" in s_harv and "classify_nomenclatural_type_rank" in s_harv and "_type_rank" in s_harv),
    ("01 historical types exempt from uncertainty filters and retained in thinning", "is_rec_type" in s_harv and "spatially_balance_and_thin_vouchers" in s_harv),
    ("01 patch-aware cKDTree thinning, Western s.s. anchor retention, confusion-partner neighbors & physical-type reconciliation", "azonal_thin_km" in s_harv and "max_ungeoref_per_county" in s_harv and "western_ss_anchor_cap" in s_harv and "_extract_confusion_partners" in s_harv and "_reconcile_locus_classicus_from_types" in s_harv),
    ("02 exports pixels_per_mm, scale_source & DBSCAN plant individuals", "scale_source" in s02 and "pixels_per_mm" in s02 and "plant_individual_id" in s02),
    ("02 runs ungated UNet++ v9 masking, ONNX sidecars & 4-gate trait audit", "NON_PLANT_ARCHIVAL_ARTIFACT" in s02 and "resolve_sheet_stem_heights_and_zones" in s02 and "score_partial_leaves_for_sheet" in s02 and "run_gate4_fna_positive_controls" in s02),
    ("02 enforces petiole fallback, white-peak bleed QC & canonical cauline pool", "has_native_petiole_mask" in s02 and "PAPER_OR_TAPE_MASK_BLEED" in s02 and "filter_canonical_cauline_exemplar_pool" in s02),
    ("02 supports Class 0/1 candidates & anatomical leaf_zone routing", "leaf_zone" in s02 and "pixels_per_mm" in s02),
    ("03 groups by (catalogNumber, plant_individual_id), pools all-leaf vestiture, standardizes peak-anthesis vestiture & exports morph_tier_source", "plant_individual_id" in s03 and "catalogNumber" in s03 and "cov.wt" in s03 and "enrich_step03_vestiture_from_all_leaves_r" in s03 and "standardize_vestiture_to_peak_anthesis_r" in s03),
    ("03 evaluates LM3 EFA QC & homologized efourier(norm=FALSE, start=FALSE)", "evaluate_step03_lm3_efa_qc" in s03 and "norm = FALSE" in s03),
    ("03 exports harmonic_roughness, is_contour_outlier & leaf_quality_weight", "harmonic_roughness" in s03 and "is_contour_outlier" in s03),
    ("03 enforces nomenclatural type MCD outlier immunity & precision weighting", "prune_within_taxon_mahalanobis" in s03 and "is_type_specimen" in s03 and "compute_authority_precision_weights" in s03),
    ("04 enforces 2-step Dawid-Skene / EB authority update & full-rank can3", "compute_empirical_bayes_authority_weights" in s_auth and "can3" in s04),
    ("04 supports Dual-Stream morph, 8-block MFA, 4-block OSR, prior-free BF, Student-t ECM & HGB/FriedmanRDA", "run_student_t_ecm_file" in s04 and "FriedmanRDA" in s04 and "min_gold_pure" in s_auth and "compute_block_balanced_osr_metrics_r" in s04 and "build_prior_free_ensemble" in s04 and "run_step04_stream_a_confirmatory_cda_r" in s04),
    ("04 exports morphometric flags, loocv_accuracy & cda_posterior_margin", "morphometric_outlier_flag" in s04 and "loocv_accuracy" in s04 and "cda_posterior_margin" in s04),
    ("04 equalizes class weights & exports sympatric Gold Bayes factors", ".balance_cda_class_weights" in s_auth and "cda_sympatric_bf_vs_given" in s04),
    ("04 enforces type-medoid shrinkage & type morphological control", "compute_type_specimen_morph_control" in s04 and ".identify_type_specimen_vec" in s_auth),
    ("05 uses 0 to 15 cm depth weighting, VIF pruning, SDM skip flag & spatial_block_cv_acc", "auto_vif" in s05 and "spatial_block_cv_acc" in s05 and "PLANTMATICS_SKIP_SDM_PROJECTION" in s05),
    ("05 supports Dual-Stream Potts-MRF ecology, cross-boundary damping, Biological Allopatry, FNN kd-tree null, 5D hypervolumes, habitat-text audit & azonal exemption", "run_step05_dual_stream_analysis" in s05 and "discover_spatial_edaphic_mixture" in s05 and ".sm_compute_cross_boundary_kappa" in s05 and "run_nunes_pearson_biogeographic_null" in s05 and "FNN::get.knnx" in s05 and "evaluate_biological_allopatry_barrier_r" in s05 and "run_nd_hypervolume_niche_tests" in s05 and "parse_herbarium_habitat_text" in s05 and "AZONAL_POINT_MASS_EXEMPT_COLS" in s05),
    ("05 pools Spatial Block-CV RF posteriors and computes edaphic_z_score", "spatial_block_cv_acc" in s05 and "edaphic_z_score" in s05),
    ("05 derives locus classicus reference set & type_edaphic_z_score", "compute_type_locality_ecological_control" in s05 and "type_edaphic_z_score" in s05),
    ("05 enforces authority weight resolution & passive Bronze projection", "Passive_Projection_Bronze" in s05 and "authority_weight" in s05),
    ("06 executes shrinkage DAPC, sNMF cross-entropy, Dual-Stream IBD/contig-split gdi, Beta-Binomial cytotypes & public firewall", ".fit_shrinkage_dapc" in s06 and "select_admixture_k_cross_entropy" in s06 and "gate_admixture_k_against_spatial_ibd_r" in s06 and "compute_contig_split_oof_gdi" in s06 and "_fit_betabinom_ploidy_models" in s06 and "G3_Public_HybSeq_NonMutating" in s06 and "geno_open_set_rejected" in s06),
    ("07 validates contracts & coalesces non-georeferenced vouchers", "validate_upstream_contracts" in s07 and "taxonomic_treatment_broad" in s07 and "is_completed_voucher" in s07),
    ("07 enforces cross-modal precision weighting, prior-free misID adjudication, post-join Stream A & spatial outlier quarantine", "Confirmed_Type_Control" in s07 and "vec_prec" in s07 and "eval_step07_misid_adjudication_row" in s07 and "reconcile_post_join_stream_a_r" in s07 and "detect_species_adaptive_spatial_outliers" in s07),
    ("07 enforces type control Rules A through C", "Confirmed_Type_Control" in s07 and "Type_Synonymy_Candidate" in s07 and "is_sensu_stricto_locked_i" in s07),
    ("07 Stage 06A/6B enforces Symmetric 3-Modality Gate, disjunct ungeoreferenced guard, Stage 4 persistence, cytogeography Gigas screen, label-substrate topotypes & Phase C reconciliation", "apply_stage06_dual_stream_lineage_gate_r" in s07 and "has_any_disj" in s07 and "apply_stage4_persistence_and_stage5_badge_r" in s07 and "run_stage06_cytogeography_gigas_screen_r" in s07 and "idx_label_topo" in s07 and "center_phot_fold" in s07 and "conformal_singleton_sep_rate_a20" in s07 and "run_stage06b_historical_resurrection" in s07 and "reconcile_monograph_species_verdict" in s07 and "build_dichotomous_key_table" in s07),
    ("07 Phase C1/C2 enforces orphan-swarm discovery, secondary-organ novel fallback & two-tier Stage 6B variety matching", "discover_orphan_and_swarm_demes_r" in s07 and "eval_secondary_organ_novel_morph_r" in s07 and "eval_two_tier_stage6b_variety_match_r" in s07 and "execute_phase_c_discovery_and_novel" in s07),
    ("07 complex discovery enforces type-anchored complex delimitation", "select_taxon_anchors" in s_comp and "is_type_spec" in s_comp and "gamma_k" in s_comp),
]

failed = False
for label, ok in checks:
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] {label}")
    if not ok:
        failed = True
if failed:
    sys.exit(1)
EOF
```

### 3. Punctuation, Tone, and Test Suite Gate
Always execute the verification gate to confirm zero regressions:

```bash
# Verify zero em/en dashes across repository documentation and workspace rules
grep -rnP "[\x{2013}\x{2014}]" README.md AGENTS.md CHANGELOG.md CITATION.cff .agents/rules/*.md .agents/skills/pipeline-contract-audit/SKILL.md && exit 1 || echo "PASS: Zero em/en dashes found"

# Verify positive present-state documentation across repository documentation
python3 -c '
import re, sys
from pathlib import Path
banned = [
    "clean" + "lab", "dino" + "v2", "vision_" + "xai", "05_clean" + "lab", "06_multimodal_" + "spatial",
    "08_dis" + "cover", "fig" + "08",
    "hard" + "coded", "operational" + "iz", "lever" + "ag", "util" + "iz", "holis" + "tic",
    "multi" + "faceted", "para" + "digm",
]
pat = re.compile("|".join(banned), re.IGNORECASE)
violations = []
for p in [Path("README.md"), Path("AGENTS.md"), Path("CHANGELOG.md"), Path("CITATION.cff"), Path(".agents/skills/pipeline-contract-audit/SKILL.md")] + sorted(Path(".agents/rules").glob("*.md")):
    for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
        if pat.search(line):
            violations.append(f"{p}:{i}: {line.strip()}")
if violations:
    print("[FAIL] Banned tokens found:\n" + "\n".join(violations))
    sys.exit(1)
print("PASS: Docs clean and renumbered to Steps 01 to 07")
'

.venv/bin/python scripts/tests/run_audit.py
.venv/bin/python scripts/tests/run_audit.py --skip-figures
.venv/bin/python scripts/tests/run_audit.py --fast
```

## Part 3: Stage Performance and SQLite Query-Plan Audit

Every modification to stage scripts or multi-stage orchestrators must also verify the runtime performance contracts codified in `.agents/rules/pipeline-performance.md`:

1. **SQLite `EXPLAIN QUERY PLAN` Verification:** Confirm `scripts/tests/test_code_hygiene.py` and `scripts/tests/test_sql_consolidation_and_migration.py` pass live `EXPLAIN QUERY PLAN` checks verifying `idx_otu_morphometrics_run_species` on `otu_morphometrics` lookups and `idx_gla_run_cat` inside both R `build_run_scoped_master_view_sql()` and Python `build_run_scoped_master_view_sql_py()`, alongside `synchronous = NULL` on every active `RSQLite::SQLite()` connection.
2. **Per-Step Telemetry Inspection:** After any full or monograph run, inspect `step_timings` in `run_metadata.json` and `stage_timing_summary` in `monograph_run_manifest.json` to flag any stage duration regression before merging.
3. **Warm-R Process and Cache Hygiene:** Confirm zero orphaned `r_stage_worker.R` processes remain after run termination (`pgrep -af r_stage_worker.R`) and verify derived speed caches stay isolated under gitignored `data/.pipeline_cache/` with two-tier purge coupling (`--purge-runs-only` versus `--purge-segments` or `--purge-caches`).
