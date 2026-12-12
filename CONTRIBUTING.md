# Contributing to Plantmatics

I welcome contributions from botanists and herbarium curators alongside evolutionary biologists, computer-vision researchers, and software engineers. Plantmatics pairs rigorous integrative systematics with a native desktop studio, so every pull request must preserve our scientific guardrails and cross-platform determinism.

---

## 1. Ways to Contribute

* **New Vascular-Plant Bauplan Profiles and Organ Sidecars:** Add or refine YAML bauplan definitions under [`config/bauplans/`](config/bauplans/) or submit 4-Gate validated `.pmplugin` sidecar packs for specialized plant organs (for example *Carex* perigynia, *Quercus* cupules, or *Asplenium* sori).
* **Regional Geospatial and Herbarium Adapters:** Contribute global Cloud-Optimized GeoTIFF connectors, floristic key templates, or regional herbarium Darwin Core export adapters (`Symbiota`, `Specify 7`, `BRAHMS`, `JACQ`).
* **Statistical Methods and Visualization:** Improve morphometric, niche, phylogenomic, or synthesis algorithms while upholding our strict stream-independence and zero-leakage out-of-fold contracts.
* **Plantmatics Studio Desktop UI/UX:** Enhance accessibility, keyboard workflows, translations (`en`, `es`, `pt`, `fr`), and visual clarity inside [`gui/`](gui/).
* **Bug Reports and Empirical Edge Cases:** Report taxonomy edge cases, segmentation failures on unusual pressed specimens, or installer issues using our GitHub issue templates.

---

## 2. Local Development Setup

```bash
# 1. Fork and clone the repository
git clone https://github.com/Plantatsrophe/Plantmatics.git
cd Plantmatics

# 2. Install Python orchestration dependencies and editable package
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
pip install -e . --no-deps

# 3. Install R statistical and spatial packages (R 4.3+)
Rscript tools/install_r_packages.R

# 4. Provision isolated LeafMachine3 ONNX vision environment (optional for Step 02)
bash tools/setup_leafmachine3.sh

# 5. Verify local environment readiness
plantmatics doctor
```

For Plantmatics Studio GUI development (Node.js `22+` and Rust `rustup` required):

```bash
cd gui
npm ci
npm run typecheck
npm run build
```

---

## 3. Non-Negotiable Code and Scientific Standards

Every active source file is verified automatically by [`tests/core/test_code_hygiene.py`](tests/core/test_code_hygiene.py) and [`tests/run_audit.py`](tests/run_audit.py):

1. **Nested Modular Architecture (`< 500` Lines per File):** Keep every `.py`, `.R`, `.ts`, `.tsx`, `.css`, `.rs`, and `.sh` file strictly under `500` lines, and keep every leaf folder under `plantmatics/` at `20` files or fewer. Register tighter line budgets in [`tests/_fixtures/_hygiene_specs.py`](tests/_fixtures/_hygiene_specs.py) when adding new modules.
2. **Pure POSIX Extended Regular Expressions in R:** All `.R` source files must use pure POSIX ERE syntax (`[[:space:]]`, `[0-9]`, `[A-Za-z0-9_]`) with zero Perl escapes (`\s`, `\d`, `\w`, `\b`, `(?:`).
3. **Cross-Platform Determinism and Bounded Concurrency:** Resolve worker counts through `resolve_max_workers()` in Python or `resolve_plantmatics_workers()` + `plantmatics_par_lapply()` in R, pin BLAS/OpenMP threads to `1` inside worker pools, write files atomically via PID-suffixed temporary files, and verify `1`-vs-`N` bit-exact output parity.
4. **SQLite WAL Safety:** Every `RSQLite::SQLite()` connection must pass `synchronous = NULL`, and master-view queries must route through indexed `run_id` pushdown helpers.
5. **Strict Modality Independence and Zero Silent Synthetic Data:** Steps 04, 05, and 06 must stay strictly independent of one another before Step 07 synthesis. Never generate synthetic measurements or raster values outside explicit `--demo` mode (`PLANTMATICS_DEMO_MODE=1`).
6. **Untouched `LeafMachine3/`:** Never commit modifications inside an external `LeafMachine3/` checkout.
7. **300-DPI PNG-Only Publication Figures:** All publication plates export strictly as 300-DPI `.png` rasters (`0` `.pdf` outputs) using colorblind-safe Okabe-Ito and Paul Tol scales.

---

## 4. Running the Verification Suite Before Opening a PR

```bash
# Fast Python-only unit and static hygiene preflight
.venv/bin/python tests/run_audit.py --fast

# Full Python, SQLite WAL, and Warm-R statistical audit
.venv/bin/python tests/run_audit.py --skip-figures

# Full suite including canonical 300-DPI PNG figure generation
.venv/bin/python tests/run_audit.py

# Git-diff scoped verification for quick local iteration
.venv/bin/python tests/run_audit.py --changed
```

When modifying [`gui/`](gui/) or [`plantmatics/gui_backend/`](plantmatics/gui_backend/), also run TypeScript checks, production bundling, and Playwright E2E tests:

```bash
cd gui && npm run build && npx playwright test
```

---

## 5. Pull Request Checklist

* Target the active development branch (`v2-dev` for `2.0` work) with focused, atomic commits.
* Add or extend unit tests inside the matching stage folder under [`tests/`](tests/) (`core/`, `step01/` to `step07/`, or `integration/`). Delete any one-off scratch scripts before committing.
* Never commit sensitive locality coordinates for endangered taxa, private API keys, raw herbarium images, or local `.sqlite` databases.
* Update [`README.md`](README.md) or [`docs/`](docs/) when changing public CLI flags, schemas, or GUI workflows.
