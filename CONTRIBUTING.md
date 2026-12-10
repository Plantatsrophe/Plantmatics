# Contributing and Developer Guide (`Plantmatics`)

**Standard Operating Procedure:** [`docs/TAXONOMIC_SOP.md`](docs/TAXONOMIC_SOP.md) (`UNC-BOT-SOP-2026-04-REV5`)
**Architectural Contract:** [`AGENTS.md`](AGENTS.md) | **Schema Reference:** [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md)

I welcome bug fixes, botanical authority-table additions, regional environmental adapters, and statistical improvements that preserve the mathematical and curatorial rigor of Plantmatics. Because Python harvesting and ONNX computer vision stages hand off directly to R morphometric and spatial niche models through a shared SQLite Write-Ahead Logging (`WAL`) store (`data/plantmatics.sqlite`), every pull request must satisfy the architectural boundaries and automated audit checks below before merge.

## 1. Dual Virtual Environment and `LeafMachine3` Submodule Boundary

To keep compiled geospatial C++ libraries (`GDAL`, `GEOS`, `PROJ`) from conflicting with pinned ONNX Runtime and `CUDA` wheels, the repository maintains two strictly separated Python environments:

* **`.venv` (Primary Orchestration & Geospatial Python):** Created from `requirements.txt`. Runs `main.py`, `run_pipeline.sh` preflight helpers, Step 01 GBIF/iDigBio harvesting, EPA ecoregion and USDA county range lookups, `download_environmental_layers.py`, SQLite/DuckDB migrations, and the Python test runner.
* **`LeafMachine3/.venv` (`.venv_LM3` Vision Isolation):** Provisioned automatically via `uv` by `bash setup_leafmachine3.sh`. Executes Step 02 (`02_segment_and_extract.py`) ONNX inference, native `LeafMachine3` visual rendering, and $32 \times 360$ ECT calculation and writes to SQLite strictly through Python's standard-library `sqlite3` module.

Never modify, patch, or commit source-code changes inside `LeafMachine3/`. All `Packera`-specific computer vision adaptations live in the read-only adapter layer under `scripts/vision/` and `scripts/pipeline/02_segment_and_extract.py`, whereas optional *Packera*-adapted drop-in ONNX fine-tuning utilities stay local and gitignored outside GitHub (`scripts/annotation_and_training/` and `data/annotations/packera_*/`), so `LeafMachine3/` architecture and schemas remain untouched while vanilla ONNX weights stay archived externally before swapping. All working-frame coordinates (`coord_work`) must divide by `work_scale` before entering SQLite or CSV outputs.

## 2. Module Ownership and Universal `< 500`-Line POSIX Hygiene

Keep functions cohesive within their designated directories (`scripts/core/` and `scripts/data_prep/` alongside `scripts/vision/`, `scripts/pipeline/`, `scripts/morphometrics/`, `scripts/figures/`, and `scripts/analysis/`), and never import or `source()` anything from `_archive` folders.

Every active Python and R module alongside every shell script obeys a universal `< 500`-line ceiling enforced automatically by `scripts/tests/test_code_hygiene.py`, paired with tighter per-module budgets in `scripts/tests/_hygiene_specs.py` and a repository-wide pure POSIX Extended Regular Expression gate across 100% of active `.R` files (zero Perl escapes such as `\s`, `\d`, `\w`, `\b`, or `(?:`):

| Entrypoint / Facade | Facade Ceiling | Modular Companion Files (All `< 500` Lines) |
| :--- | :---: | :--- |
| `main.py` | `< 360` lines | `scripts/pipeline/cli_*.py` (`cli_run_context.py`, `cli_env_doctor.py`, `cli_stage_*.py`, `cli_parser_subcommands_*.py`) |
| `run_pipeline.sh` | `< 460` lines | `scripts/pipeline/sh/pipe_*.sh` (`pipe_cli_args.sh`, `pipe_env_purge.sh`, `pipe_preflight_cohort_*.sh`, `pipe_steps_01_04.sh`) |
| `scripts/core/config.py` | `< 240` lines | `config_run_context.py`, `config_dataclasses.py`, `config_pipeline_cls.py`, `config_resolvers.py` |
| `scripts/core/db_schema.py` & `db.py` | `< 240` / `< 250` lines | Eight `db_schema_*.py` DDL/migration modules paired with thirteen `db_*.py` persistence/purge modules |
| `scripts/core/db_utils.R` | `< 150` lines | Fourteen auto-sourced `db_r_*.R` SQLite/DuckDB and stage-persistence modules (including `db_r_common_utils.R`) |
| `scripts/morphometrics/03_fourier_extractor.R` | `< 500` lines | `step03_config_scale_utils.R`, `step03_phase_and_ect_utils.R` (`< 360`), `step03_ect_traits_utils.R`, `step03_multiorgan_export_utils.R`, `dissected_leaf_utils.R` (`dissect_*.R` including `dissect_ontogeny_reaction_norm.R` `< 360`), `fourier_parallel_utils.R`, `scripts/figures/step03_figures.R`, `step03c_ontogeny_figures.R` |
| `scripts/morphometrics/04_gmm_morphotools.R` | `< 500` lines | `step04_dual_stream_utils.R` (`< 410`), `step04_allometry_merger_utils.R`, `step04_trait_projection_utils.R`, `step04_batch_quarantine_utils.R`, `step04_conformal_osr_utils.R` (`< 240`), `step04_student_t_weights_utils.R` (`< 180`), `step04_hgb_student_t_bridge.py` (`< 460`), `step04_student_t_gmm.py`, `gmm_icl_bootstrap_utils.R`, `authority_weighting_utils.R` (`auth_*.R`), `plasticity_mitigation_utils.R`, `pub_ecoregion_manova_utils.R` (`ecoregion_*.R`), `pub_figures_utils.R` (`pub_taxon_label_utils.R`), `scripts/figures/step04_figures.R`, `step04d_diagnostic_figures.R` |
| `scripts/figures/theme_packera_pub.R` | `< 400` lines | `scripts/figures/icn_palette_utils.R` (`< 230`), `scripts/figures/basemap_exemplar_utils.R` (`< 240`), `basemap_canonical_na.R` (`< 260`), `pub_label_math_utils.R` (`< 240`), `pub_basemap_py.py` (`< 280`), `pub_high_n_plot_utils.R` (`< 485`), `scripts/figures/step03_figures.R` to `step07c_curation_figures.R`, `monograph_eastern_na_synthesis_fig.py` (`< 330`), `regenerate_stage_r_figures.R` (`< 380`), `regenerate_run_figures.py` (`< 300`) |
| `scripts/analysis/05_multimodal_spatial_rf.R` | `< 500` lines | `step05_dual_stream_orchestrator.R` (`< 260`), `step05_nunes_pearson_null.R` (`< 380`), `step05_potts_mrf_em_utils.R` (`< 290`), `step05_spatial_edaphic_mixture.R` (`< 290`), `step05_allopatry_barrier_test.R` (`< 385`), `step05_mst_disjunction_utils.R` (`< 260`), `step05_*_utils.R`, `edaphic_uncertainty_disk_utils.R` (`< 440`), `edaphic_*_utils.R`, `step05_sdm_maxent.R`, `scripts/data_prep/env_north_america_substrate.py` (`< 470`), `enrich_na_substrate_cache.py` (`< 250`), `env_climate_soil_utils.py`, `repair_environmental_cache.py`, `scripts/figures/step05*_figures.R` |
| `scripts/analysis/06_genomic_phylogenomics.R` | `< 500` lines | `step06_dual_stream_utils.R` (`< 330`), `step06_contig_split_gdi.py` (`< 420`), `step06_*.R` (including `step06_quartet_backbone_utils.R` `< 300`, `step06_ld_and_triangulaR_utils.R` `< 340`, `step06_rogue_sequence_qc.R`), `step06_coalescent_*.py`, `scripts/data_prep/remap_nextrad_and_organellar.py` (`< 440`), `scripts/data_prep/06_ingest_genetic_data.py`, `scripts/data_prep/step06_*.py`, `scripts/figures/step06*_figures.R` |
| `scripts/pipeline/02_segment_and_extract.py` | `< 340` lines | `step02_lm3_native_runner.py` (`< 440`), `step02_lm3_asset_utils.py` (`< 180`), `step02_lm3_db_parceler.py` (`< 420`), `step02_lm3_parallel_parceler.py` (`< 220`), `step02_botanical_extractors.py` (`< 460`), `step02_conservative_quality_gate.py`, `step02_vestiture_resolution_gate.py`, `step02_geodesic_plant_height.py`, `step02_lm3_petiole_reconcile.py`, `step02_packera_organismal_readout.py` (`< 410`), `step02_nested_sublobe_guard.py` (`< 200`), `step02_pipe_*.py` (`< 400`), `step02_fig_parallel_utils.py` (`< 240`), `step02_fig_plate02c.py`, `rescore_step02_qc_and_zones.py` (`< 200`) |
| `scripts/vision/audit_morphological_traits.py` | `< 300` lines | `trait_audit_gates_stats.py` (`< 380`), `trait_audit_gate3_gpu.py` (`< 300`), `trait_audit_visual_plates.py` (`< 380`) |
| `scripts/analysis/07_triage_dashboard_synthesis.R` | `< 500` lines | `step07_dual_stream_gate_utils.R` (`< 365`), `step07_*_utils.R` (including `step07_spatial_outlier_utils.R`, `step07_morph_diagnosability_utils.R`, `step07_novel_query_utils.R`), `step07_cytology_integration.R`, `step07_genomic_propagation.R`, `step07_lineage_diagnosability.R` (`< 360`), `step07_diagnosability_key_utils.R` (`< 470`), `genomic_triage_utils.R`, `taxon_complex_discovery_utils.R`, `scripts/figures/step07*_figures.R` |
| `scripts/pipeline/resolve_focal_species_complex.py` | `< 340` lines | `step07_focal_cohort_utils.py` (`< 450`), `step07_focal_stage_runners.py` (`< 450`), `step07_focal_parent_run.py` (`< 260`), `step07_focal_report_writer.py` (`< 340`), `resolve_eastern_na_packera.py` (`< 500`) |

When adding new morphometric diagnostics or plots, place shared plotting logic in `scripts/figures/theme_packera_pub.R` paired with `scripts/figures/icn_palette_utils.R` and `scripts/figures/basemap_exemplar_utils.R` or inside `scripts/figures/step0X_figures.R` so core entrypoints stay under their line budgets.

## 3. SQLite Schema (`20261127`), Composite Keys, and Demo Isolation

1. **Synchronized DDL Across Python and R:** Whenever you add or rename a table column or modify `v_integrative_triage_master`, update `scripts/core/db_schema_*.py` (re-exported by `db_schema.py`) alongside `scripts/core/db_*.py` (re-exported by `db.py`) plus `scripts/core/db_r_*.R` (auto-sourced by `db_utils.R`) and [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md) in the same commit, and increment `PLANTMATICS_SCHEMA_USER_VERSION` (preserving `PACKERA_SCHEMA_USER_VERSION` alias compatibility) if breaking migrations are required.
2. **Composite Individual Keys:** Group and join all specimen-level data on `(catalogNumber, plant_individual_id)` (plus `run_id` in Tier B tables). Never deduplicate by `catalogNumber` alone in Steps 02 through 07, as multi-plant herbarium sheets carry distinct DBSCAN individuals (`plant_individual_id = 1, 2, ...`).
3. **Atomic Writes and Honest Missingness:** Write CSV, HTML, Markdown, and GeoTIFF deliverables to process-unique `.tmp` or `.part` files first and `rename()` atomically upon completion. Outside explicit `--demo` runs (`PLANTMATICS_DEMO_MODE=1`, with `PACKERA_DEMO_MODE=1` compatibility, which isolates writes inside `demo_ephemeral.sqlite`), never synthesize mock coordinates, random embeddings, or fabricated raster values when external layers are absent; return `NA` / `NULL` cleanly.
4. **RNG State Hygiene in R:** Any stochastic call inside helper routines (`igraph::cluster_leiden`, `kmeans`, bootstrap/permutation loops) must preserve and restore the caller's `.Random.seed` via `on.exit` (see `.with_preserved_rng_seed()` in `taxon_complex_discovery_utils.R`).

## 4. 300-DPI PNG-Only Figure Protocol

All pipeline visualizations export strictly as **300-DPI PNG** files (`0` `.pdf` outputs) through `save_packera_png()` in `scripts/figures/theme_packera_pub.R` (or Matplotlib `dpi=300` in `scripts/vision/step02_figures.py`):

* **Dynamic Taxon and Variable Scaling:** Figures must handle $N = 1$ intraspecific runs (falling back to unsupervised GMM morphotype clusters), $G = 2$ pairwise comparisons (1D `Can1` density paired with hollow rainclouds so degenerate 2D axes never appear), and $60+$ species or infraspecific ranks (`subsp.`, `var.`, `f.`) using `build_packera_taxon_aesthetic_map()` (24 colorblind-safe Okabe-Ito and Paul Tol hues $\times$ 5 unfilled hollow shapes for `120` combinations) and dynamic legend canvas heights.
* **Botanical & Cartographic Standards:** Format all taxon labels through `format_packera_taxon_markdown()` / ICN expression labellers so genus and species/infraspecific epithets appear in italics while rank markers (`subsp.`, `var.`, `f.`, `s.s.`, `s.l.`, `sp. nov.`) remain Roman. Project all geographic maps to equal-area `EPSG:5070` (`NAD83 / Conus Albers`).

## 5. Documentation and Prose Style (`Writing DNA v5.2`)

All Markdown documentation (`README.md`, `AGENTS.md`, `CONTRIBUTING.md`, `CHANGELOG.md`, and `docs/*.md`) follows the prose rules in [`.agents/skills/write-in-my-voice/SKILL.md`](.agents/skills/write-in-my-voice/SKILL.md):

* Write in clear, active first-person or direct imperative sentences with varied paragraph lengths and explicit causal or contrastive connectors (`, as ...`, `, whereas ...`, `, so ...`).
* Enforce **zero em dashes**, **zero en dashes**, and **zero prose double-hyphens** (write numerical ranges as `"0 to 15 cm"` or `"Steps 01 to 07"`). CLI flags inside code spans (`--focal-taxon`) are fine.
* Cite academic literature using clean `doi: 10.xxxx/...` identifiers alongside bibliographic details, and describe active pipeline architecture in positive present-state terms.

## 6. Running the Pre-Commit Verification Suite

Before opening a pull request or generating a patch, follow the test lifecycle standards in [`.agents/rules/unit-test-hygiene.md`](.agents/rules/unit-test-hygiene.md) so lasting contracts fold into stage-aligned suites while one-off tests are deleted after use, and run the verification gate from the repository root:

```bash
# 1a. Run the full parallel hermetic Python, SQLite, warm-R, figure, and hygiene suite
.venv/bin/python scripts/tests/run_audit.py

# 1b. Run all statistical and SQLite checks without 300-DPI PNG rendering
.venv/bin/python scripts/tests/run_audit.py --skip-figures

# 1c. Optional rapid Python-only preflight during active iteration
.venv/bin/python scripts/tests/run_audit.py --fast

# 1d. Run git-diff-scoped stage checks, or opt into live DB and deep calibration audits
.venv/bin/python scripts/tests/run_audit.py --changed
.venv/bin/python scripts/tests/run_audit.py --live-data --deep-statistical

# 2. Verify shell syntax across all orchestrator and setup scripts
bash -n run_pipeline.sh scripts/pipeline/sh/*.sh setup_leafmachine3.sh resolve_packera_dubia_complex.sh resolve_eastern_na_packera.sh

# 3. Verify zero em/en dashes across all Markdown files alongside workspace rules plus skill and citation files
grep -rnP "[\x{2013}\x{2014}]" README.md AGENTS.md CONTRIBUTING.md CHANGELOG.md CITATION.cff .agents/rules/*.md .agents/skills/pipeline-contract-audit/SKILL.md docs/*.md && exit 1 || echo "PASS: Zero em/en dashes"

# 4. Verify universal <500-line ceiling and pure POSIX R hygiene explicitly
.venv/bin/python -m unittest scripts/tests/test_code_hygiene.py -v

# 5. Verify git whitespace cleanliness
git diff --check

# 6. Run the 4-Gate Morphological Trait Validity Audit (optional GPU Gate 3 or fast --skip-gate3)
.venv_LM3/bin/python scripts/vision/audit_morphological_traits.py --skip-gate3
```
