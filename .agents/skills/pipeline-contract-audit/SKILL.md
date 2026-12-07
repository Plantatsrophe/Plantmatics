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
* `write_plantmatics_lm3_settings_yaml()` (`step02_lm3_native_runner.py`) runs `leafmachine3.machine3` directly with `leaf_segmenter.include_partial: false`, `landmark_detector.include_partial: false`, `ruler_calibration.use_CF_predicted_by_MP: false`, `green_index` `white_peak_check: true`, and ungated `specimen_segmenter` (`UNet++ v9` with `paperclean: true` and `LLR_Hyst_KeepBlobs: true`) across all herbarium scans. Optional *Packera*-adapted drop-in ONNX checkpoints train externally via `scripts/annotation_and_training/` without modifying `LeafMachine3/` source code or database schemas.
* `parcel_lm3_specimen_sheet()` (`step02_lm3_db_parceler.py`) and `assemble_packera_voucher_readout()` (`step02_packera_organismal_readout.py`) consume `<run_name>.sqlite`, `Leaf_Oriented` masks, and `.h5` ECT matrices read-only; they skip zero-length `leaf_petiole` rows (`<= 0`) in favor of the unscaled 7-point `keypoints_31` petiole polyline while recording `has_native_petiole_mask`, evict non-plant archival tags and labels with `< 12%` `UNet++` plant overlap (`efa_qc_pass = 0`, `NON_PLANT_ARCHIVAL_ARTIFACT`), flag white-peak bleed (`PAPER_OR_TAPE_MASK_BLEED`) and degraded blades (`DEGRADED_OR_TATTERED_BLADE`) via `measure_lm3_white_peak_and_roughness()`, and wire `compute_calibrated_blade_photometry(..., specimen_mask=...)` directly to the ungated `UNet++` foreground mask on real scans to isolate plant lamina tissue without custom color-strap heuristics.
* `step02_rosette_crown_pose.py` guards sheet-space `keypoints_31` against crop-origin double-offsetting and keeps `petiole_width_px = None` when native petiole masks are absent. `approximate_petiole_and_scape_metrics()` masks upward stem-bleed petioles (`petiole_to_blade_ratio > 2.5` oriented toward the inflorescence) and honors native `LeafMachine3`'s missing-petiole contract: when both `keypoints_31` and segmented petiole skeletons are absent on a basal leaf, `petiole_length_px`, `petiole_length_mm`, and `petiole_to_blade_ratio` remain `NaN`/`NULL`, and occluded basal petioles mask `scape_to_basal_leaf_ratio` to `NaN`/`NULL`. Calibrated `< 6.0 mm` scale-bractlets reclassify from `basal` to `cauline`, and unrooted cut-stem sheets lacking a verified `Roots` detection mask `plant_height_cm`, `plant_height_mm`, and `scape_to_basal_leaf_ratio` to `NaN`/`NULL`.
* All `Leaf`/`Petiole`/`Hole` masks emitted by Module 8 remain strictly read-only and uncut with zero post-hoc mask mutation; `Hole` subtraction occurs solely inside LeafMachine3's native segmentation output.
* Deeply dissected or pinnatifid rosettes that yield multi-island or enclosed-void masks (`non_jordan_mask` in Step 03) bypass EFA harmonic fitting and retain their geometry via 1-OTU = 1-vote `ECT_PC1..3` topology without synthetic mask bridging.
* Step 02 (`classify_leaf_zone_anatomical` paired with `rescue_sibling_occluded_rosette_petioles()`) computes a shape-free Two-Expert continuous shoot coordinate $s_{\text{dev}} = 1 - p_{\text{basal}} \in [0.02, 0.98]$ stored losslessly via `(leaf_zone, leaf_zone_confidence)`, and Step 03 (`fit_apply_step03_ontogenetic_reaction_norms` in `dissect_ontogeny_reaction_norm.R`) enforces `efa_qc_pass` while retaining `100%` of QC-passing leaves through closed-form $3 \times 3$ Empirical Bayes `BLUP` reaction norms (`s_min <= 0.65` active `Basal_Rosette` with exact `1-OTU = 1-vote` invariance on `s_min <= 0.35`, and `s_min > 0.65` routed to `Cauline_Only_Fallback`).

### 3. Homologous `k = 1` Contour Geometry (`lamina_base -> lamina_tip`)
* Step 02 exports 120-vertex tip-up contours in `extracted_leaves.contour_xy_json` oriented along `lamina_base -> lamina_tip` in an upright frame with vertex 1 anchored at the anatomical lamina-petiole junction (`lamina_base`).
* Step 03 maps upright contours onto the horizontal axis via `align_contour_horizontal_xax()`, enforces vertex-1-preserving clockwise (CW) contour ordering via `ensure_clockwise_keep_start_r()`, applies centroid centering and isotropic scaling (`coo_center() %>% coo_scale()`), and executes `Momocs::efourier` with `norm = FALSE` and `start = FALSE`:
  ```r
  Momocs::efourier(out_obj, nb.h = H_opt, norm = FALSE, start = FALSE)
  ```
  This protocol preserves `k = 1` homologous orientation alongside rotation and starting-point homology without first-harmonic ellipse rotation.

### 4. Pure Gold-Priority Active vs. Passive Determiner Authority Split
* **Pure Gold-Priority Active Reference Anchors (`min_gold_pure = 15`):** Whenever a taxon holds at least `15` clean homotypic `Tier_0_Type` (`3.0`) plus `Tier_1_Gold` (`2.0`, which includes qualified determinations by J. Brandon Fuller) anchors (`N_type+gold >= 15`), active model training, Mahalanobis scatter estimation, equalized-weight CDA discriminant axes, and Spatial RF training across Steps 03 through 07 lock strictly to those Gold and Type anchors while projecting `Tier_2_Silver` and `Tier_3_Bronze` passively out-of-sample.
* **Gold-Poor Fallback Anchors (`N_type+gold < 15`, fallback cap `5`) and Passively Projected Vouchers:** `Tier_2_Silver` (`0.75`) and `Promoted_Bronze` (`0.50`) activate strictly as fallback anchors for rare Gold-poor taxa up to the Silver pool cap (`min_type_gold_for_cap = 5`), whereas `Tier_4_Unverified`, unpromoted `Tier_3_Bronze`, `Passive_Heterotypic_Type_Audit`, and `Passive_Open_or_Hybrid_Concept` vouchers receive weight $0.0$ during training and project into fitted spaces without altering reference geometry.

### 5. Direct Native `LeafMachine3` Execution and SQLite Parceling (`step02_lm3_native_runner.py`, `step02_lm3_db_parceler.py`)
* Step 02 stages `.webp`, `.jpg`, `.jpeg`, and `.png` voucher symlinks (with POSIX hard-link fallback when distinct `catalogNumber` rows share an image file) and invokes `leafmachine3.machine3` directly inside `.venv_LM3` with zero modifications inside `LeafMachine3/`.
* `parcel_lm3_specimen_sheet()` unscales all working-frame bounding boxes, polygons, landmarks, areas, and `cf_px_per_cm` values by `work_scale` (`pixels_per_mm = (cf_px_per_cm / 10.0) / work_scale`), preserves cordate full-span `blade_length_px` alongside reniform `aspect_ratio < 1.0`, and rolls `.h5` `ect_data/matrix` by `-theta_up_index` into `32 x 360` `float32` `.npy` arrays.
* Dual-layer incremental resumption skips completed vouchers in `data/plantmatics.sqlite` when `--force` is omitted while preserving `input_vouchers/` links (`prune_unlisted=False`, `overwrite=False`) so `LeafMachine3` resumes its SQLite project ledger on newly appended vouchers alone.
* Adaptive physical blade-area flooring ($\min(0.75, \max(0.15, 0.25 \times \text{median\_area}))\text{ cm}^2$) and relative area filtering ($0.15 \times \max\text{area}$) are computed per plant individual (`plant_individual_id`, `effective_min_area_by_pid`) and retain all passing leaves without a sheet-wide 6-leaf cap.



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
s_harv = read_globs("scripts/core/harvester.py", "scripts/core/taxonomy_authority.py", "scripts/core/step01_*.py")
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
s05 = read_globs("scripts/analysis/*05*.R", "scripts/analysis/edaphic_*.R")
s06 = read_globs("scripts/analysis/*06*", "scripts/data_prep/*06*")
s07 = read_globs("scripts/analysis/*07*.R", "scripts/analysis/genomic_triage_utils.R")
s_comp = read_globs("scripts/analysis/taxon_complex_discovery_utils.R", "scripts/analysis/step07_complex_affinity_utils.R")

checks = [
    ("db.py defines schema, WAL mode, tables, and master view", "v_integrative_triage_master" in s_db and "PRAGMA journal_mode = WAL" in s_db),
    ("db_schema_step02_rebuild enforces canonical 20/67/19 Tier-A rebuild extended to 26/83/27 live cols", "_rebuild_tier_a_step02_tables_if_needed" in s_db),
    ("db_schema_master_view_a projects direct om.* petiole columns", "om.petiole_length_mm" in s_db and "om.petiole_to_blade_ratio" in s_db),
    ("db_utils.R exposes R connection and master view helpers", "v_integrative_triage_master" in s_db_r and "RSQLite::SQLite()" in s_db_r),
    ("db_utils.R provides type edaphic z-score handling", "type_edaphic_z_score" in s_db_r),
    ("01 parses determiner tier with collector isolation & duplicate guard", "_should_fallback_to_collector" in s_harv and "exsiccatae_taxonomic_conflict" in s_harv),
    ("01 defines nomenclatural type hierarchy, subranks & cascading priority", "PRIMARY_TYPE_STATUSES" in s_harv and "classify_nomenclatural_type_rank" in s_harv and "_type_rank" in s_harv),
    ("01 historical types exempt from uncertainty filters and retained in thinning", "is_rec_type" in s_harv and "spatially_balance_and_thin_vouchers" in s_harv),
    ("02 exports pixels_per_mm, scale_source & DBSCAN plant individuals", "scale_source" in s02 and "pixels_per_mm" in s02 and "plant_individual_id" in s02),
    ("02 runs ungated UNet++ v9 masking & 4-gate trait audit", "NON_PLANT_ARCHIVAL_ARTIFACT" in s02 and "run_gate4_fna_positive_controls" in s02),
    ("02 enforces petiole fallback, white-peak bleed QC & canonical cauline pool", "has_native_petiole_mask" in s02 and "PAPER_OR_TAPE_MASK_BLEED" in s02 and "filter_canonical_cauline_exemplar_pool" in s02),
    ("02 supports Class 0/1 candidates & anatomical leaf_zone routing", "leaf_zone" in s02 and "pixels_per_mm" in s02),
    ("03 groups by (catalogNumber, plant_individual_id), uses cov.wt & exports morph_tier_source", "plant_individual_id" in s03 and "catalogNumber" in s03 and "cov.wt" in s03),
    ("03 evaluates LM3 EFA QC & homologized efourier(norm=FALSE, start=FALSE)", "evaluate_step03_lm3_efa_qc" in s03 and "norm = FALSE" in s03),
    ("03 exports harmonic_roughness, is_contour_outlier & leaf_quality_weight", "harmonic_roughness" in s03 and "is_contour_outlier" in s03),
    ("03 enforces nomenclatural type MCD outlier immunity & precision weighting", "prune_within_taxon_mahalanobis" in s03 and "is_type_specimen" in s03 and "compute_authority_precision_weights" in s03),
    ("04 enforces 2-step Dawid-Skene / EB authority update & full-rank can3", "compute_empirical_bayes_authority_weights" in s_auth and "can3" in s04),
    ("04 supports Student-t ECM consensus, HGB/FriedmanRDA & min_gold_pure=15", "run_student_t_ecm_file" in s04 and "FriedmanRDA" in s04 and "min_gold_pure" in s_auth),
    ("04 exports morphometric flags, loocv_accuracy & cda_posterior_margin", "morphometric_outlier_flag" in s04 and "loocv_accuracy" in s04 and "cda_posterior_margin" in s04),
    ("04 equalizes class weights & exports sympatric Gold Bayes factors", ".balance_cda_class_weights" in s_auth and "cda_sympatric_bf_vs_given" in s04),
    ("04 enforces type-medoid shrinkage & type morphological control", "compute_type_specimen_morph_control" in s04 and ".identify_type_specimen_vec" in s_auth),
    ("05 uses 0 to 15 cm depth weighting, VIF pruning & spatial_block_cv_acc", "auto_vif" in s05 and "spatial_block_cv_acc" in s05),
    ("05 supports FAMD ecotypes, 5D hypervolumes, habitat-text audit & azonal point-mass exemption", "discover_famd_gmm_ecotypes" in s05 and "run_nd_hypervolume_niche_tests" in s05 and "parse_herbarium_habitat_text" in s05 and "AZONAL_POINT_MASS_EXEMPT_COLS" in s05),
    ("05 pools Spatial Block-CV RF posteriors and computes edaphic_z_score", "spatial_block_cv_acc" in s05 and "edaphic_z_score" in s05),
    ("05 derives locus classicus reference set & type_edaphic_z_score", "compute_type_locality_ecological_control" in s05 and "type_edaphic_z_score" in s05),
    ("05 enforces authority weight resolution & passive Bronze projection", "Passive_Projection_Bronze" in s05 and "authority_weight" in s05),
    ("06 executes shrinkage DAPC/admixture, public backbone, open-set rejection & coalescent delimitation", ".fit_shrinkage_dapc" in s06 and ".solve_admixture_simplex" in s06 and "public_backbone_clade" in s06 and "geno_open_set_rejected" in s06 and "gdi" in s06.lower()),
    ("07 validates contracts & coalesces non-georeferenced vouchers", "validate_upstream_contracts" in s07 and "taxonomic_treatment_broad" in s07 and "is_completed_voucher" in s07),
    ("07 enforces cross-modal precision weighting & spatial outlier quarantine", "Confirmed_Type_Control" in s07 and ("prec_morph" in s07 or "lookup_prec" in s07) and "detect_species_adaptive_spatial_outliers" in s07),
    ("07 enforces type control Rules A through C", "Confirmed_Type_Control" in s07 and "Type_Synonymy_Candidate" in s07 and "is_sensu_stricto_locked_i" in s07),
    ("07 Stage 06 lineage diagnosability centers photometry, runs conformal & non-clinal step tests & tags Ecotype_Pending_Genomics", "center_stage06_photometry_by_institution" in s07 and "build_dichotomous_key_table" in s07 and "Ecotype_Pending_Genomics" in s07),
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
grep -rnP "[\x{2013}\x{2014}]" README.md AGENTS.md CONTRIBUTING.md CHANGELOG.md CITATION.cff .agents/rules/*.md .agents/skills/pipeline-contract-audit/SKILL.md docs/*.md && exit 1 || echo "PASS: Zero em/en dashes found"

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
for p in [Path("README.md"), Path("AGENTS.md"), Path("CONTRIBUTING.md"), Path("CHANGELOG.md"), Path("CITATION.cff"), Path(".agents/skills/pipeline-contract-audit/SKILL.md")] + sorted(Path(".agents/rules").glob("*.md")) + sorted(Path("docs").glob("*.md")):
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

1. **SQLite `EXPLAIN QUERY PLAN` Verification:** Confirm `scripts/tests/test_code_hygiene.py` passes live `EXPLAIN QUERY PLAN` checks verifying `idx_otu_morphometrics_run_species` on `otu_morphometrics` lookups and `idx_gla_run_cat` inside `build_run_scoped_master_view_sql()`, alongside `synchronous = NULL` on every active `RSQLite::SQLite()` connection.
2. **Per-Step Telemetry Inspection:** After any full or monograph run, inspect `step_timings` in `run_metadata.json` and `stage_timing_summary` in `monograph_run_manifest.json` to flag any stage duration regression before merging.
3. **Warm-R Process and Cache Hygiene:** Confirm zero orphaned `r_stage_worker.R` processes remain after run termination (`pgrep -af r_stage_worker.R`) and verify derived speed caches stay isolated under gitignored `data/.pipeline_cache/` with two-tier purge coupling (`--purge-runs-only` versus `--purge-segments` or `--purge-caches`).
