---
trigger: always_on
---

# Pipeline Performance and Caching Standard (`Plantmatics`)

I enforce strict performance and caching invariants across every Python (`.py`) and R (`.R`) stage alongside every Bash (`.sh`) orchestrator in this repository. These rules codify the architectural gains achieved during the 2026 pipeline optimization so future modules preserve fast end-to-end monograph execution without breaking numerical determinism.

## 1. Run-Scoped Warm-R Execution and Process Hygiene

* **Warm-R Socket Dispatch:** Multi-stage orchestrators (`resolve_eastern_na_packera.py` and `resolve_focal_species_complex.py`) alongside `run_pipeline.sh` must dispatch repeated R stages through the run-scoped Unix-socket Warm-R worker pool (`scripts/core/r_stage_daemon.py` paired with `scripts/core/r_stage_worker.R`) whenever `PLANTMATICS_WARM_R_SOCK` is active. Each stage script stays callable standalone via `Rscript` when the socket is unset.
* **Bounded Worker Lifecycle:** Warm-R workers preload stage namespaces once and clear per-run user bindings before each job while preserving read-only reference caches (`preserved_cache_envs`). Workers must recycle automatically once RSS exceeds `4.5 GB` or after `15` jobs, and every orchestrator must tear down 100% of workers on normal exit alongside `SIGINT` or `SIGTERM` and parent-PID death unless `--keep-warm-r` is explicitly passed.

## 2. SQLite WAL Query-Plan and Write Discipline

* **Zero Synchronous-Toggle Lock Storms:** Every `RSQLite::SQLite()` connection across active `.R` files must pass `synchronous = NULL` (`DBI::dbConnect(RSQLite::SQLite(), db_path, synchronous = NULL)`) so concurrent read-only workers never issue `PRAGMA synchronous = FULL` write locks against the WAL file.
* **Run-Scoped View Pushdown and Indexed Lookups:** Step 06 and Step 07 SQLite readers must use `build_run_scoped_master_view_sql()` in `scripts/core/db_r_step06_07_master.R` so `WHERE gla.run_id = $1` executes inside the `geno_ranked` CTE against `idx_gla_run_cat` (or `idx_gla_run_pop`). Queries filtering `otu_morphometrics` by `(run_id, species_standardized)` must hit `idx_otu_morphometrics_run_species`. `scripts/tests/test_code_hygiene.py` enforces both query plans via live SQLite `EXPLAIN QUERY PLAN`.
* **Diff-Before-Write Ingestion:** Preflight SQLite sync steps and environmental cache extractors must skip redundant writes when canonical rows already match or hold populated coordinates (`sg_already_pop` and `buf_already_pop`).

## 3. Consolidated Derived Cache (`data/.pipeline_cache/`) and Atomic Writes

* **Single Gitignored Cache Root:** Derived speed caches (`leaf_efa_ect/` binary float32 ECT cache `ect_32x360_v1.f32`, `env_bg_quadrature/`, `sdm_region_stacks/`, `step06_phylo/` SHA-256 phylogenomic bundles, and `genomics_supermatrix/`) must resolve under `data/.pipeline_cache/` via `resolve_pipeline_cache_root()` in `scripts/core/db_purge_maintenance.py`. Never scatter unmanaged `.rds` or `.npy` caches inside `data/genomics/` or `runs/`.
* **Two-Tier Purge Coupling:** `--purge-runs-only` clears run-derived caches (`step06_phylo/` and `sdm_region_stacks/`) while retaining Tier-A geometric and environmental quadrature caches (`leaf_efa_ect/` and `env_bg_quadrature/`). `--purge-segments` and `--purge-caches` wipe 100% of `data/.pipeline_cache/`.
* **PID-Suffixed Atomic Temporary Files:** Every cache write or raster staging export must write to a PID-suffixed temporary file (`sprintf("%s.%d.tmp", path, Sys.getpid())` in R or `f"{path}.{os.getpid()}.tmp"` in Python) before atomic rename so concurrent stage workers never collide.

## 4. Primary-Decision Deferred Figure Policy and LPT Concurrency

* **Deferred Batch PNG Rendering:** Multi-stage orchestrators compute with `PLANTMATICS_DEFER_FIGURES=1` and batch-render 300-DPI `.png` plates strictly for the four primary monograph stages (`PRIMARY_MONOGRAPH_STAGE_NAMES`: `02_purified_genus`, `02_complex_triage`, `03_intraspecific_clean`, and `06_lineage_diagnosability`) alongside the dedicated `01_novel_taxa_evaluation` bucket in `regenerate_run_figures.py` and Phase C `Figure_Monograph_Eastern_NA_Synthesis.png` unless `--all-stage-figures` is supplied. Standalone `run_pipeline.sh` renders all canonical plates by default.
* **Adaptive Two-Level Concurrency and LPT Scheduling:** `run_pipeline.sh` launches the 3-way intra-stage modality DAG (`Morph(03->04)` parallel with `Eco(05)` and `Geno(06)` before `Step 07`) when `PLANTMATICS_OUTER_STAGE_JOBS <= 2`, whereas higher outer job counts (`>= 3`) run modalities sequentially on one worker slot to avoid oversubscription. Multi-species orchestrators schedule heavy taxa Longest-Processing-Time-first (`sort_species_lpt()`) through a global work-stealing pool.

## 5. Numerical Complexity and Memory Hygiene

* **Algorithmic Fast Paths With Mathematical Parity:** Dense full SVDs on wide `ECT` matrices must route through rank-truncated SVD (`.fast_truncated_right_svd_r()`), whereas permutation null loops must call closed-form analytical distances (`.compute_analytical_bc_nd()`). Bootstrap LRTs must use seeded Besag-Clifford wave curtains, Step 05 niche tests must share one accessible-`M` background quadrature draw, and Step 04 shrinkage CDA must use hybrid deme-blocked cross-validation (`<= 30` exact LODO; `> 30` deterministic `K = 20` stratified `10-km` deme folds).
* **Zero Row-Wise Python Iteration and Clean Fork Boundaries:** Never use `DataFrame.iterrows()` inside preflight or harvester ingestion loops alongside Step 06 genomics ingestors; use vectorized column operations or `to_dict("records")` and reuse HTTP connections through `io_utils.http_request_bytes`. Call `gc(FALSE)` immediately before `packera_mclapply()` in memory-heavy R stages and pin inner native libraries (`OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` alongside single-thread `ranger` inside forks) to `1` thread.
* **Mandatory Per-Step Telemetry:** `run_pipeline.sh` must persist per-step elapsed durations (`step_timings`) inside `run_metadata.json`, and `resolve_eastern_na_packera.py` must aggregate per-phase and per-stage wall-clock telemetry (`stage_timing_summary`) inside `monograph_run_manifest.json`.
