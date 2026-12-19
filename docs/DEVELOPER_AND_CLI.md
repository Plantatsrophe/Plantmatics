# Plantmatics Developer, Headless CLI, and HPC Guide

I wrote this technical guide to cover source-code installation and headless `plantmatics` CLI workflows alongside `SLURM`/PBS HPC execution, the nested package layout, and the automated QA verification suite. For desktop installation without touching a terminal, use [`INSTALLATION.md`](INSTALLATION.md).

---

## Table of Contents

- [1. Source Environment Setup](#1-source-environment-setup)
- [2. Headless CLI and Batch Workflows](#2-headless-cli-and-batch-workflows)
- [3. Complete CLI Subcommand Reference](#3-complete-cli-subcommand-reference)
- [4. Run Output Directory Layout](#4-run-output-directory-layout)
- [5. Cohort-Adaptive Configuration](#5-cohort-adaptive-configuration)
- [6. Nested Sub-500-Line Package Architecture](#6-nested-sub-500-line-package-architecture)
- [7. Community Governance and Automated QA Suite](#7-community-governance-and-automated-qa-suite)

---

## 1. Source Environment Setup

### System Libraries and Primary Python Environment (`.venv`)

Alternatively, [`pixi.toml`](../pixi.toml) provisions Python `3.12` + R `4.5` + `GDAL` in one declarative step (`pixi install`).

```bash
# Ubuntu / Debian system libraries for OpenCV, GDAL/PROJ/GEOS (sf & terra), and R compilation
sudo apt-get update && sudo apt-get install -y \
  build-essential git curl wget libgl1 libglib2.0-0 python3-venv python3-dev \
  libgdal-dev gdal-bin libgeos-dev libproj-dev libudunits2-dev libsqlite3-dev \
  libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
  r-base r-base-dev

# Clone repository, create .venv, and install the editable `plantmatics` CLI package
git clone https://github.com/Plantatsrophe/Plantmatics.git
cd Plantmatics
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
pip install -e . --no-deps
```

### LeafMachine3 ONNX Environment and Checkpoints (`.venv_LM3`)

Run [`tools/setup_leafmachine3.sh`](../tools/setup_leafmachine3.sh) to install `uv`, clone [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) untouched into `LeafMachine3/`, sync the hardware-matched `uv.lock` extra (`gpu`, `macos`, or `cpu`), fetch SHA-256 verified ONNX checkpoints (`~1.7 GB`) from [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun), link `models/lm3/`, and run `lm3 doctor`:

```bash
bash tools/setup_leafmachine3.sh
```

### R Statistical and Visualization Packages (`R 4.3+`)

Run [`tools/install_r_packages.R`](../tools/install_r_packages.R) (validated on `R 4.5.2`) to install and verify all `45` CRAN and GitHub packages (`MomX/Momocs` and `omys-omics/triangulaR`, synced against [`cli_env_doctor.py`](../plantmatics/pipeline/cli/cli_env_doctor.py)):

```bash
Rscript tools/install_r_packages.R
Rscript tools/install_r_packages.R --check-only
```

### Optional Local Phylogenomic Binaries (`~/.local/share/plantmatics_bio/bin/`)

Step 06 runs cleanly with built-in Python and R fallbacks when external bioinformatics binaries are absent. Installing optional binaries onto `PATH` or inside `~/.local/share/plantmatics_bio/bin/` (auto-discovered by [`resolve_bio_binary()`](../plantmatics/core/runtime/io_utils.py) in Python and [`resolve_bio_binary_r()`](../plantmatics/core/r_bridge/db_r_common_utils.R) in R) unlocks hardware-accelerated remapping alongside coalescent validation:

| Binary | Unlocked Step 06 Capability | Native Fallback When Absent |
| :--- | :--- | :--- |
| `minimap2`, `samtools`, `bcftools` | Outgroup-remapped nextRAD VCF recovery ([`remap_nextrad_and_organellar.py`](../plantmatics/genomics/download/remap_nextrad_and_organellar.py)) and parallel RAD homology mapping ([`step06_rad_paraloss_homology.py`](../plantmatics/genomics/ingest/step06_rad_paraloss_homology.py)) | Deterministic 15-mer contig homology matcher and original staged VCFs |
| `mafft` | Star-MSA alignment of long (`> 2500 bp`) organellar and public multi-locus FASTAs ([`step06_star_msa_parallel_utils.py`](../plantmatics/genomics/ingest/step06_star_msa_parallel_utils.py)) | Banded Needleman-Wunsch pairwise star alignment and 11-mer containment scoring |
| `iqtree2` (`iqtree3`) | External ML substitution model selection and ultrafast bootstrap trees | Native `phangorn` ML/ME substitution selection and 200-replicate bootstraps |
| `astral-pro3` (`wastral`) | Tier 2 Hyb-Seq gene-tree species-tree summarization ([`step06_quartet_backbone_utils.R`](../plantmatics/genomics/coalescent/step06_quartet_backbone_utils.R)) | Empirical quartet concordance factors (`qCF1`) and Dryad ASTRAL backbones |
| `Dsuite` | External `Dsuite Dtrios + Fbranch` introgression matrices ([`step06_ld_and_triangulaR_utils.R`](../plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R)) | Tree-guided block-jackknife signed $f_{dM}$ fallback |
| `bpp` (+ `hhsd` in `.venv`) | Stepping-stone `BPP A00`/MSC-M coalescent $\widehat{gdi}$ and introgression Bayes factors ([`step06_coalescent_delimitation.py`](../plantmatics/genomics/coalescent/step06_coalescent_delimitation.py)) | Bottleneck-safe reciprocal locus-bootstrapped `bic_coalescent_mixture` |

### Environment Verification and Troubleshooting

```bash
plantmatics doctor
plantmatics doctor --strict-db
```

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| Only `CPUExecutionProvider` appears on an NVIDIA GPU machine | CUDA wheel mismatch inside `LeafMachine3/.venv` or outdated NVIDIA driver | Verify `nvidia-smi` succeeds and re-run `bash tools/setup_leafmachine3.sh` |
| R package compilation fails on `sf`, `terra`, or `ragg` | Missing native C++ GDAL, PROJ, GEOS, or HarfBuzz headers | Install `libgdal-dev libgeos-dev libproj-dev libudunits2-dev libharfbuzz-dev libfribidi-dev` via `apt-get` (or use `pixi install`) |
| `Momocs` fails to install from CRAN | `Momocs` is archived on CRAN | Run `Rscript tools/install_r_packages.R` |
| `database is locked` warnings during concurrent R stages | External R script opened `RSQLite::SQLite()` without `synchronous = NULL` | Pass `synchronous = NULL` on every `RSQLite::SQLite()` connection |
| Need to re-run Steps 03 to 07 after curation edits without repeating GPU vision | Tier B run tables hold stale downstream cohorts | Run `plantmatics purge --runs-only` followed by `plantmatics run-dag --skip-harvest --start-step 3` |

For desktop packaging, signing, and `SLURM` Apptainer/Docker containers, see [`PACKAGING_AND_RELEASE.md`](PACKAGING_AND_RELEASE.md) and [`INSTALLATION.md`](INSTALLATION.md).

---

## 2. Headless CLI and Batch Workflows

Every CLI subcommand works identically via `plantmatics <command>` (after `pip install -e .`) or `.venv/bin/python main.py <command>` across Windows, macOS, and Linux.

```bash
# Start the local FastAPI + WebSocket backend for Plantmatics Studio
plantmatics serve-gui --host 127.0.0.1 --port 8765

# Isolated hermetic demo test (writes strictly to demo_ephemeral.sqlite; canonical data/ stays untouched)
plantmatics run-dag --demo

# Full genus-wide run (Steps 01 to 07), or resume at Step 03 with selective modalities
plantmatics run-dag
plantmatics run-dag --run-id revision_v1 --start-step 3 --threads 16 --modalities morphometrics ecology

# Targeted focal complex and single-species intraspecific evaluation
plantmatics run-dag --focal-taxon "Packera dubia" --gold-anchors 30 --discover-complexes --auto-neighbors
plantmatics run-dag --focal-taxon "Packera dubia" --intraspecific-mode

# Six-stage focal complex, 3-phase genus monograph, and zero-drop putative novel taxa campaigns
plantmatics complex --focal-taxon "Packera dubia" --skip-harvest --threads 32
plantmatics monograph --skip-harvest --threads 32 --species-jobs 4
plantmatics novel --source-run runs/latest_monograph/00_genus_wide/02_purified_genus --threads 16

# Public taxonomy, genomics, cytology provisioning, CPU rescoring, and non-destructive purges
plantmatics download-taxonomic-backbone
plantmatics download-public-genomics --genomics-dir data/genomics
plantmatics download-public-cytology --cytology-dir data/cytology
plantmatics skim-organellar --genomics-dir data/genomics --fastq-source raw_reads.zip --threads 16
.venv/bin/python plantmatics/vision/rescore_and_audit/rescore_step02_qc_and_zones.py --db data/plantmatics.sqlite --data-dir data --recompute-photometry
.venv_LM3/bin/python plantmatics/vision/rescore_and_audit/audit_morphological_traits.py --db-path data/plantmatics.sqlite --output-dir outputs/trait_validity_audit
# Execute the Phase 6 Tracheophyta-12 empirical vascular-plant benchmark (with optional signed .pmplugin & RO-Crate exports)
.venv/bin/python -m plantmatics.synthesis.adaptive.tracheophyta12_benchmark --output-dir outputs/tracheophyta12 --export-artifacts

# Non-destructive Tier B run purge or Step 02-07 segment purge
plantmatics purge --runs-only
plantmatics purge --segments
```

---

## 3. Complete CLI Subcommand Reference

| Subcommand | Target Module(s) | Purpose |
| :--- | :--- | :--- |
| `serve-gui` | [`plantmatics/gui_backend/app.py`](../plantmatics/gui_backend/app.py) | Launches the local or SSH-tunneled FastAPI + WebSocket server backing **Plantmatics Studio** (`--host`, `--port`, `--db`, `--api-token`). |
| `run-dag` | [`plantmatics/pipeline/dag/engine_dag.py`](../plantmatics/pipeline/dag/engine_dag.py) | Pure-Python cross-OS dynamic DAG engine executing selectable modalities (`morphometrics`, `ecology`, `genomics`, `synthesis`) with Warm-R worker pools, `--demo`, `--focal-taxon`, `--intraspecific-mode`, and full curation flag parity. |
| `monograph` | [`plantmatics/pipeline/campaigns/resolve_genus_monograph.py`](../plantmatics/pipeline/campaigns/resolve_genus_monograph.py) | Hierarchical 3-phase genus-wide and per-species monograph campaign orchestrator (`--threads`, `--species-jobs`, `--resume`, `--dry-run`, `--summarize-only`). |
| `complex` | [`plantmatics/pipeline/campaigns/resolve_focal_species_complex.py`](../plantmatics/pipeline/campaigns/resolve_focal_species_complex.py) | Six-stage focal species-complex campaign orchestrator (`01_eastern_discovery` through `06_lineage_diagnosability`). |
| `novel` | [`plantmatics/pipeline/campaigns/evaluate_novel_taxa.py`](../plantmatics/pipeline/campaigns/evaluate_novel_taxa.py) | Independent zero-drop 5-stream dynamic-denominator evaluation for putative novel taxa and Phase C1 orphan demes. |
| `check-env` (`doctor`) | [`plantmatics/pipeline/cli/cli_env_doctor.py`](../plantmatics/pipeline/cli/cli_env_doctor.py) | Verifies Python, ONNX/CUDA, R packages, directories, LM3 weights, local bio binaries, and optional `--strict-db` audit. |
| `download-weights` | [`plantmatics/core/runtime/artifact_manager.py`](../plantmatics/core/runtime/artifact_manager.py) | Verifies SHA-256 checksums and stages pinned ONNX checkpoints under `models/lm3/`. |
| `download-env` | [`plantmatics/ecology/layers/download_environmental_layers.py`](../plantmatics/ecology/layers/download_environmental_layers.py) | Provisions SOLUS100 (`20` COGs), USGS SGMC, 3DEP DEM, `DS-801`, NWI/NWPL, and global STAC/COG caches. |
| `download-public-genomics` | [`plantmatics/genomics/download/download_public_sequences.py`](../plantmatics/genomics/download/download_public_sequences.py) | Stages Dryad trees/alignments/plastomes, NCBI plastid/nrITS/`waxy`, ENA BioSamples, target-capture loci, and BOLD barcodes. |
| `download-public-cytology` | [`plantmatics/genomics/download/download_public_cytology.py`](../plantmatics/genomics/download/download_public_cytology.py) | Stages CCDB and NBDC ICNA chromosome counts into flat `data/cytology/` CSVs and Tier A SQLite tables. |
| `download-taxonomic-backbone` | [`plantmatics/harvest/authority/download_taxonomic_backbone.py`](../plantmatics/harvest/authority/download_taxonomic_backbone.py) | Stages WCVP `2232`, IPNI, WFO, World Ferns, Tropicos, BHL API v3 protologues, and NatureServe ranges into `data/taxonomy/` and SQLite. |
| `purge` (`purge-runs-only`, `purge-segments`) | [`plantmatics/core/db/store/db_purge_maintenance.py`](../plantmatics/core/db/store/db_purge_maintenance.py) | Non-destructively resets Tier B runs (`--runs-only`) or Step 02 to 07 masks/contours/ECT (`--segments`) while preserving Step 01 data. |
| `harvest` | [`plantmatics/harvest/intake/01_voucher_harvester.py`](../plantmatics/harvest/intake/01_voucher_harvester.py) | Runs Step 01 GBIF/iDigBio/SERNEC intake, authority stratification, coordinate quarantine, optional `--harvest-topotypes` / `--harvest-infraspecific-types`, and `fig01`. |
| `segment` | [`plantmatics/pipeline/cli/02_segment_and_extract.py`](../plantmatics/pipeline/cli/02_segment_and_extract.py) | Runs untouched Step 02 `LeafMachine3` ONNX inference, streaming parallel parceling, botanical sidecars, and `fig02a` to `fig02c`. |
| `morphometrics` | [`03_fourier_extractor.R`](../plantmatics/morphometrics/efa_ect/03_fourier_extractor.R) + [`04_gmm_morphotools.R`](../plantmatics/morphometrics/gmm_cda/04_gmm_morphotools.R) | Runs Step 03 EFA/ECT/ontogeny (`fig03a` to `fig03c`) followed by Step 04 Dual-Stream morphometrics (`fig04a` to `fig04d`). |
| `genomics` | [`06_ingest_genetic_data.py`](../plantmatics/genomics/ingest/06_ingest_genetic_data.py) + [`06_genomic_phylogenomics.R`](../plantmatics/genomics/phylo/06_genomic_phylogenomics.R) | Runs independent dynamic 4-tier Step 06 phylogenomics, 4 evolutionary modes, contig-split `gdi`, and `fig06a` to `fig06c`. |
| `skim-organellar` | [`plantmatics/genomics/download/skim_offtarget_organellar.py`](../plantmatics/genomics/download/skim_offtarget_organellar.py) | Offline 17-mer cpDNA, nrITS, and nuclear `waxy` consensus skimming from raw paired-end/ZIP FASTQ reads. |
| `synthesis` (`analyze`) / `run-all` | Steps 05 + 06 + 07 / Steps 01 to 07 | Runs independent Step 05 niche/phenology, standalone Step 06 when staged, and Step 07 synthesis + Stage 06 diagnosability. |

---

## 4. Run Output Directory Layout

Headless runs write self-contained tables, reports, GeoTIFF surfaces, and **300-DPI PNG-only** figures (`0` `.pdf` files) inside `runs/<RUN_ID>/` (linked via `runs/latest`):

```text
runs/
├── latest -> <RUN_ID>
└── <PARENT_RUN_ID>/                                    # Hierarchical monograph parent (<prefix>_YYYYMMDD_HHMMSS)
    ├── monograph_run_manifest.json                     # Checkpoint ledger, discovered taxa, and stage_timing_summary
    ├── <Genus>_Master_Synthesis.csv                    # 35-base (37 cytology-enriched) cross-species summary
    ├── <Genus>_Monograph_Report.md                     # Genus-wide and per-species Markdown revision report
    ├── <Genus>_FSUS_Key.{md,txt,tsv}                   # Automated dichotomous key bundle (FSUS/FNA/Flora styles)
    ├── <Genus>_Historical_Infraspecific_Audit.csv      # Stage 6B historical variety/synonym resurrection scorecard (47 cols)
    ├── <Genus>_Infraspecific_Annotation_Ledger.csv     # Curatorial high-confidence Stage 6B PU annotation ledger
    ├── <Genus>_Genomic_Sampling_Roadmap.csv            # Ranked sequencing gap targets across ecoregions
    ├── Figure_Monograph_Eastern_NA_Synthesis.png       # Phase C 300-DPI genus monograph synthesis plate
    ├── 00_genus_wide/
    │   ├── monograph_reassignment_ledger.csv           # Two-wave misidentification reassignment ledger
    │   ├── 01_raw_discovery/                           # Initial genus-wide dynamic discovery run
    │   ├── 02_purified_genus/                          # Genus-wide run excluding evicted misidentifications & quarantines
    │   │   ├── data/tables/                            # curated_vouchers.csv, leaf_efa_harmonics.csv, morphometric_flags.csv, triage_queue.csv
    │   │   └── outputs/
    │   │       ├── figures/                            # fig01 through fig07c + lm3_assets/ + ect_overlays/ + lm3_sheet_overlays/
    │   │       ├── genomics/                           # genomic_tier_manifest.json, coalescent_gdi_*.csv, public_backbone_*.csv
    │   │       └── reports/
    │   │           ├── Triage_Dashboard_Interactive.html
    │   │           └── <Taxon>_Taxonomic_Revision_Summary.md
    │   └── 03_gold_thin_audit/                         # 0 km Gold + Type + G1 DNA authority audit
    ├── 07_orphan_and_swarm_discovery/                  # Phase C1 orphaned-anomaly & hybrid-swarm demes + 300-DPI PNG
    ├── 08_novel_taxa_evaluation/                       # Phase C2 zero-drop 5-stream Putative_Novel_Query & orphan-deme consensus
    └── <Species_Slug>/                                 # Per-taxon sweep (02_complex_triage .. 06_lineage_diagnosability, or Low-N dossier)
```

---

## 5. Cohort-Adaptive Configuration

Central defaults live in [`config/config.yaml`](../config/config.yaml) alongside the `12` declarative bauplan profiles under [`config/bauplans/`](../config/bauplans/) and load through the typed `PipelineConfig` facade in [`plantmatics/core/config/config.py`](../plantmatics/core/config/config.py). Taxonomic scope resolves dynamically via `taxa.target_genus` alongside `taxa.target_family`, `taxa.bauplan_profile`, `taxa.synonym_genera`, and `taxa.target_species`. When `cohort_adaptive_mode: true` is active (default), scalar bounds act as safety floors on tiny anchor pools ($N_{\text{anchor}} < 5$), whereas larger cohorts calibrate harmonic order ($H_{\text{opt}} \in [6, 24]$) and retained PCA subspace dimensionality ($k_{95} \in [5, 15]$) alongside non-collinear covariates and circular phenology dispersion thresholds empirically from active reference anchors.

---

## 6. Nested Sub-500-Line Package Architecture

Every active Python, R, TypeScript, CSS, Rust, and shell source file stays strictly below `500` lines (`tests/core/test_code_hygiene.py`), and domain subpackages inside the installable `plantmatics/` package organize code across clean nested folders:

| Package / Directory | Nested Subpackages / Scope | Responsibility Scope |
| :--- | :--- | :--- |
| **[`plantmatics/core/`](../plantmatics/core/)** | `config/`, `db/schema/`, `db/store/`, `errors/`, `r_bridge/`, `runtime/`, `security/` | Typed config (`PLANTMATICS_VERSION`, `MIN_SHELL_VERSION`) and 12-bauplan registry, SQLite Schema `20261127` WAL facades, `48`-code `PM-*` error catalog and redacted bug-report bundler, Warm-R app pool (`pm_source.R`), GPU runtime & hardware profiler, SLURM/PBS HPC script exporter, `scrypt` offline researcher profiles, AES-256-GCM API Key Vault, `.pmproj` project image packager, and `.plantmatics` RO-Crate `1.1` packager. |
| **[`plantmatics/harvest/`](../plantmatics/harvest/)** | `intake/`, `authority/`, `spatial/`, `curation/`, `connectors/` | Step 01 global multi-portal harvester (`9` keyless networks + optional keyed portals), universal taxon standardizer, dynamic Stage 6B CoL/WCVP registry, coordinate quarantine, patch-aware `cKDTree` thinning, and SQLite hardening. |
| **[`plantmatics/vision/`](../plantmatics/vision/)** | `lm3/`, `sidecars/`, `morphology/`, `training/`, `rescore_and_audit/` | Untouched `LeafMachine3` runner and parallel parceler, 12-Bauplan Step 02 router with `.tps` landmark I/O, dynamic Step 02 micro-organ detail crops, guided 5-step Two-Tier Vision Model Training Studio, ONNX sidecars, CPU rescoring, and 4-Gate Trait Validity Audit. |
| **[`plantmatics/morphometrics/`](../plantmatics/morphometrics/)** | `efa_ect/`, `gmm_cda/`, `authority/`, `dissected_and_eco/`, `intake/`, `analysis/` | Universal morphometric format sniffer and 22-analysis picker, Step 03 upright EFA/ECT and ontogeny, Step 04 Procrustes GPA, mixed FAMD/Gower, Dual-Stream MFA, OOF HGB + shrinkage CDA, and conformal OSR. |
| **[`plantmatics/ecology/`](../plantmatics/ecology/)** | `layers/`, `edaphic/`, `niche_and_sdm/`, `intake/`, `analysis/` | Coordinate-gated CONUS vs. global `0 to 200 cm` COG STAC auto-routing, universal ecological intake and 20-analysis picker, Potts-MRF ecotypes, Biological Allopatry, all-biome phenology, and ensemble SDMs. |
| **[`plantmatics/genomics/`](../plantmatics/genomics/)** | `download/`, `ingest/`, `coalescent/`, `phylo/`, `intake/`, `analysis/` | Universal genetic format sniffer and 21-analysis picker, dynamic CCDB cytology + holocentric dysploid bypass, universal bait kits (`Angiosperms353` / `GoFlag 451`), HDplot + `polyRAD`, contig-split OOF `gdi`, and 4 evolutionary modes. |
| **[`plantmatics/synthesis/`](../plantmatics/synthesis/)** | `triage/`, `genomic_cyto/`, `discovery/`, `adaptive/` | Step 07 5-stage synthesis, prior-free MisID adjudication, 4-tier genomic propagation, Stage 6A/6B resurrection, Phase C1/C2/C3 novel discovery and recruitment, adaptive Step 07 manifest service, and the `Tracheophyta-12` benchmark harness. |
| **[`plantmatics/publication/`](../plantmatics/publication/)** | `keys/`, `monograph/` | Mixed discrete/continuous dichotomous keys across `8` global journal styles, `DELTA`/`Lucid` exports, editable TaxPub XML / Word `.docx` / LaTeX protologues, GBIF Derived-DOI methods, and IUCN encrypted locality vaults. |
| **[`plantmatics/figures/`](../plantmatics/figures/)** | `shared/`, `vision_plates/`, `morph_plates/`, `eco_geno_plates/`, `synth_plates/` | Universal 300-DPI PNG theme, Okabe-Ito/Tol palette, global adaptive Equal-Area cartography, all `fig01` to `fig07c` + campaign plates, and adaptive plate router. |
| **[`plantmatics/pipeline/`](../plantmatics/pipeline/)** | `cli/`, `dag/`, `campaigns/` | Modular CLI subparsers and environment doctor, pure-Python `CrossPlatformDAGEngine`, Step 01/07 adaptive bridge, and focal complex / universal genus monograph / Phase C orchestrators. |
| **[`plantmatics/gui_backend/`](../plantmatics/gui_backend/)** | *(53 modular files)* | FastAPI + WebSocket server, offline researcher auth & per-user workspace isolation, ready-to-run `project_state.json` & `.pmproj` endpoints, MapLibre GL + GeoTIFF/GPKG/GeoJSON/KML routes, pure-ONNX single-sheet vision preview, ICN type designation scoring, zero-spoof sandbox launcher + 11-chapter tutorial curriculum, real-pixel 4-Gate sidecar evaluator, BYO table mapper, curation undo & ORCID ledger, redacted bug-report API, and smart `min_shell_version` updater. |
| **[`plantmatics/packaging_tools/`](../plantmatics/packaging_tools/)** | *(4 modules)* | Dual-flavor (`core` + `offline`) installer bundler, resumable SHA-256 asset downloader, cross-manifest release publisher (`--bump-shell` + split `latest.json` / `tauri-latest.json` feeds), and scrubbed-environment cold-boot smoke harness. |
| **[`gui/`](../gui/)** | `src/`, `src-tauri/`, `public/tutorial_assets/`, `e2e/` | Native Tauri v2 + React + TypeScript **Plantmatics Studio** (`10` workspaces, `5`-language i18n, MapLibre GL interactive maps, offline Researcher Auth Gate, pure-CSS spotlight 11-chapter tutorial + on-demand **Tour Screen**, `StudioErrorBoundary`), `53` real herbarium tutorial sheets, and `24`-test live Chrome Playwright E2E suite across `12` spec files. |
| **[`tests/`](../tests/)** | `_fixtures/`, `core/`, `step01/` to `step07/`, `integration/` | Parallel hermetic QA audit suite (`tests/run_audit.py`, `443` tests across `103` modules) with memoized Schema `20261127` SQLite cloning, Warm-R workers, `ERROR_CODES.md` sync checks, and static AST/POSIX/query-plan hygiene enforcement. |
| **[`tools/`](../tools/)** | *(4 utilities)* | [`setup_leafmachine3.sh`](../tools/setup_leafmachine3.sh), [`install_r_packages.R`](../tools/install_r_packages.R), [`build_readme_assets.py`](../tools/build_readme_assets.py), and [`capture_gui_screenshots.mjs`](../tools/capture_gui_screenshots.mjs). |
| **[`packaging/`](../packaging/)** | `manifests/`, `containers/`, `rattler/`, `homebrew/`, `winget/`, `linux/`, `macos/`, `licenses/` | Canonical SHA-256 asset manifest, Docker and Apptainer HPC images, `rattler-build` recipe, Homebrew Cask, `winget`, Flatpak, macOS Hardened Runtime entitlements, and Meta DINOv3 license notices. |

Every FastAPI route and Studio modal check alongside every DAG job emits deterministic `PM-<DOMAIN>-<NNN>` error codes documented automatically in [`docs/ERROR_CODES.md`](ERROR_CODES.md) (`48` codes across `12` subsystems).

---

## 7. Community Governance and Automated QA Suite

I welcome pull requests, bauplan profiles, regional geospatial adapters, and bug reports under [`CONTRIBUTING.md`](../CONTRIBUTING.md), [`CODE_OF_CONDUCT.md`](../CODE_OF_CONDUCT.md), and [`SECURITY.md`](../SECURITY.md). Every contribution is verified against automated architectural and scientific contracts inside [`tests/core/test_code_hygiene.py`](../tests/core/test_code_hygiene.py):

1. **Universal `< 500`-Line Ceilings and Pure POSIX ERE:** Every active `.py`, `.R`, `.ts`, `.tsx`, `.css`, `.rs`, and `.sh` file stays strictly below `500` lines (registered budgets in [`tests/_fixtures/_hygiene_specs.py`](../tests/_fixtures/_hygiene_specs.py)), and `100%` of active `.R` files use pure POSIX Extended Regular Expressions.
2. **Bounded Multithreading and Bit-Exact `1`-vs-`N` Determinism:** Parallel code resolves concurrency via `resolve_max_workers()` (Python) or `resolve_plantmatics_workers()` + `plantmatics_par_lapply()` (R), pins BLAS/OpenMP threads to `1` inside worker pools, writes atomically via PID-suffixed temp files, and verifies bit-exact `1`-vs-`N` parity in [`tests/core/test_parallel_thread_scaling.py`](../tests/core/test_parallel_thread_scaling.py).
3. **SQLite WAL and Warm-R Performance Discipline:** Every `RSQLite::SQLite()` connection passes `synchronous = NULL`, master-view reads use indexed `run_id` CTE pushdown (`EXPLAIN QUERY PLAN` verified), hot loops avoid `DataFrame.iterrows()`, and `LeafMachine3/` stays completely untouched.
4. **Conservation Privacy:** Sensitive conservation localities for rare or endangered species never enter public commits or unredacted exports (see [`SECURITY.md`](../SECURITY.md)).

### Running the Verification Suite

```bash
# 1. Full parallel hermetic Python, SQLite, Warm-R, hygiene, and canonical 300-DPI PNG audit
.venv/bin/python tests/run_audit.py

# 2. All Python, SQLite, and Warm-R statistical checks while skipping 300-DPI PNG rendering (443 tests across 103 modules)
.venv/bin/python tests/run_audit.py --skip-figures

# 3. Rapid Python-only hygiene and unit-contract preflight (skips Rscript workers cleanly)
.venv/bin/python tests/run_audit.py --fast

# 4. Git-diff scoped stage audit, or opt-in live SQLite and deep B = 199 calibration checks
.venv/bin/python tests/run_audit.py --changed
.venv/bin/python tests/run_audit.py --live-data --deep-statistical

# 5. Native Plantmatics Studio frontend build and live Chrome Playwright E2E checks (24/24 across 12 specs)
cd gui && npm run build && npx playwright test --workers=1
```
