---
trigger: always_on
---

# Unit Test Lifecycle and Automatic One-Off Cleanup (`Plantmatics`)

I treat `scripts/tests/` as a permanent, stage-aligned verification suite rather than an archive of past refactor waves. Whenever I create a one-off or temporary unit test to diagnose a bug or verify a one-time migration, I must delete that temporary test file automatically as soon as the task finishes.

## 1. Automatic Deletion of One-Off Unit Tests

* **Immediate Post-Use Removal:** Once a one-off diagnostic test or wave-verification file finishes its job, I delete the file before finishing the task and before reporting completion. Leaving disposable test files inside `scripts/tests/` inflates warm-R boot overhead and blurs module ownership, so cleanup is mandatory.
* **Promote-Then-Delete Discipline:** If a one-off check uncovers a lasting scientific invariant or schema contract worth keeping permanently, I fold that assertion into the owning stage-aligned suite (`test_step01_*.py` to `test_step07_*.py` alongside SQLite or CLI and figure suites) in the same edit and delete the one-off file immediately afterward.
* **Banned Wave and Scratch Filenames:** Active test modules must reflect the pipeline domain they verify. `scripts/tests/test_code_hygiene.py` rejects filenames matching `*_overhaul.py` or `*_audit_hygiene.py` alongside `*_vision_hygiene.py`, `*_rereview*.py`, `*_oneoff*.py`, and `*_tmp*.py`.

## 2. Permanent Test Suite Standards

Every retained module under `scripts/tests/` must obey five engineering contracts enforced by `scripts/tests/test_code_hygiene.py` and `scripts/tests/run_audit.py`:

* **Warm-R Session Routing and `--fast` Guards:** Never spawn bare cold `Rscript` subprocesses from a test module. I route all R execution through `get_warm_r_session()` or `run_warm_r_cmd()` in `scripts/tests/_r_session.py`, bind each test module to a single primary `stage_key`, and guard cross-stage `source()` calls with `if (!exists(...))` while skipping R tests cleanly via `rscript_available()` whenever `--fast` (`PLANTMATICS_FAST_AUDIT=1`) is active.
* **Template SQLite Cloning and Hermetic Defaults:** I initialize synthetic test databases through `open_cloned_test_db()` in `scripts/tests/_sqlite_test_fixtures.py` so every test clones a memoized Schema `20261127` template in milliseconds. I gate any check that reads canonical `data/plantmatics.sqlite` or `data/tables/curated_vouchers.csv` behind `live_data_enabled()` (`--live-data`), whereas I gate full `B = 199` calibration loops and external bioinformatics binaries (`iqtree2` / `bpp` / `Dsuite` / `astral-pro3`) behind `deep_statistical_enabled()` (`--deep-statistical`).
* **Single Canonical 300-DPI Plate Renders:** I render each canonical 300-DPI PNG plate once across the default suite and gate PNG writes behind `figures_enabled()` so `--skip-figures` skips raster output cleanly. Pure statistical tests keep `skip_figures=True`.
* **Centralized Static Hygiene:** I place all AST and regex scans alongside retired-token and line-ceiling checks inside `scripts/tests/test_code_hygiene.py` backed by `scripts/tests/_hygiene_specs.py`. Functional test modules must avoid scattered `read_text()` source greps.
* **Strict `< 500`-Line Ceilings:** I keep every test module strictly under `500` lines and register its tighter budget inside `RAW_STRICT_LINE_CEILINGS` in `scripts/tests/_hygiene_specs.py`.
