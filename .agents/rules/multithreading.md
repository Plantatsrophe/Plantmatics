---
trigger: always_on
---

# Mandatory Multithreading Standard for New Scripts (`Plantmatics`)

I require every new Python (`.py`) or R (`.R`) script alongside every Bash (`.sh`) orchestrator in this repository to run parallelizable work across multiple worker threads or processes by default. Serial execution applies only when an operation is strictly sequential or single-writer, or when the loop is too small to offset worker dispatch overhead.

## 1. Parallelism Standards for New Code

* **Default Parallel Dispatch:** Whenever a new script iterates over independent specimen vouchers or taxa, pairs of lineages or genomic loci, gene trees or raster tiles, cross-validation folds or permutation draws, publication figure plates, or remote HTTP endpoints, I must dispatch that work across a bounded worker pool rather than writing a serial loop.
* **Canonical Worker Resolvers:** Python modules must resolve concurrency through `resolve_max_workers()` in `scripts/core/config.py`, whereas R modules must pair `resolve_packera_workers()` with `packera_mclapply()` in `scripts/core/db_r_env_parallel.R`. Shell scripts must honor `PLANTMATICS_MAX_WORKERS` (with `PACKERA_MAX_WORKERS` compatibility) and forward `-j` or `--threads` to every child stage. Never write fixed worker counts or bare `os.cpu_count()` calls that bypass `PLANTMATICS_IN_FORK_WORKER`.
* **Oversubscription and Lifecycle Guards:** Every worker pool must pin native threading variables (`OMP_NUM_THREADS=1` / `OPENBLAS_NUM_THREADS=1` / `MKL_NUM_THREADS=1` / `VECLIB_MAXIMUM_THREADS=1` / `RCPP_PARALLEL_NUM_THREADS=1`) plus `cv2.setNumThreads(1)` around OpenCV pools so native thread pools never multiply across workers. When an orchestrator launches concurrent subprocesses (such as `--species-jobs` or parallel stage waves), I must divide `PLANTMATICS_MAX_WORKERS` evenly across active child jobs (`floor(total_workers / n_jobs)`). Wrap every Python `ThreadPoolExecutor` or `ProcessPoolExecutor` in a `with` context manager.
* **Bit-Exact 1-vs-N Determinism:** Parallel execution must produce identical outputs across `1` and `N` workers. Collect results in canonical input order through `pool.map` or pre-indexed output slots rather than mutating shared containers inside `as_completed`, and either pre-draw permutation or bootstrap schedules on the main thread before forking or assign explicit per-item seeds (`seed + idx`) while restoring `.Random.seed`.
* **CLI Parity and Test Coverage:** Every new standalone CLI entrypoint must accept `-j` / `--threads` (or `--workers`) and stay strictly under `500` lines (with its ceiling registered in `scripts/tests/_hygiene_specs.py` and pure POSIX ERE in `.R` files). I must also add a `1`-vs-`N` worker parity test in `scripts/tests/test_parallel_thread_scaling.py` or a companion parallel test module.

## 2. Explicit Serial Boundaries

I keep operations strictly serial in the four cases below and document the reason directly in the module header or function docstring:
* **SQLite Write Transactions:** Keep all database mutations (`INSERT` / `UPDATE` / `DELETE` alongside `ALTER` and `VACUUM`) inside one single-writer coordinator transaction. Open read-only SQLite handles per worker process or via `threading.local()`, and close open `DBI` connections before calling `packera_mclapply()`.
* **Non-Fork-Safe Spatial Pointers and Graphics State:** Never pass live `terra` raster or vector pointers alongside `sf` external pointers across R `fork()` boundaries; pass file paths plus plain numeric coordinates and build spatial objects inside each worker. Never mutate a shared Matplotlib `Figure` from worker threads; pre-decode or composite RGB arrays in workers and draw axes serially, or isolate independent plates in `spawn` subprocesses.
* **Inner Worker Bodies and Tiny Helpers:** Never add nested pools inside per-voucher or per-leaf helpers that already run inside an outer parallel pool, as `PLANTMATICS_IN_FORK_WORKER=1` enforces single-level concurrency. Keep pure-memory loops that finish in under `50 ms` serial so IPC overhead never slows execution down.
* **Polite Remote API Caps and Mocked Tests:** Bound HTTP worker pools to polite per-host caps (`<= 8` to `12` threads) with locked rate limiters on portals such as NCBI or GBIF, and fall back cleanly to serial execution when unit tests inject mock HTTP or subprocess callables.
