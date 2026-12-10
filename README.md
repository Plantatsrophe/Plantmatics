[![Plantmatics: Automated Herbarium Phenotyping and Integrative Species Delimitation](docs/readme_assets/plantmatics_banner.png "Plantmatics")](https://github.com/Plantatsrophe/Plantmatics)

**Automated herbarium phenotyping and integrative species delimitation.** I built **Plantmatics** at the University of North Carolina at Chapel Hill Herbarium (`NCU`) as a generalizable seven-stage Python and R systematics platform that turns digitized herbarium sheets, fine-grain `0 to 15 cm` rhizosphere layers, chromosome counts, and molecular sequences into reproducible species boundaries under the Unified Species Concept ([de Queiroz 2007](https://doi.org/10.1080/10635150701701083)) and Integration by Congruence ([Padial et al. 2010](https://doi.org/10.1186/1742-9994-7-16)). Every genus-level target configures cleanly in [`config/config.yaml`](config/config.yaml), whereas North American ***Packera*** Á. Löve & D. Löve (Asteraceae: Senecioneae) and the ***Packera dubia* (Spreng.) Trock & Mabb. complex** anchor the flagship monograph system. Each run transacts through a central two-tier SQLite WAL store (`data/plantmatics.sqlite`, Schema `20261127`) and exports calibrated trait tables, automated Weakley FSUS-style dichotomous keys, `25+` 300-DPI PNG plates, and an offline `Triage_Dashboard_Interactive.html` bench viewer.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Protocol: UNC-BOT-SOP-2026-04-REV5](https://img.shields.io/badge/Protocol-UNC--BOT--SOP--2026--04--REV5-1F4E79.svg)](#overview-and-system-architecture)
[![SQLite WAL: Schema 20261127](https://img.shields.io/badge/SQLite_WAL-Schema_20261127-003B57.svg)](#relational-sqlite-wal-schema-20261127)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](requirements.txt)
[![R 4.3+](https://img.shields.io/badge/R-4.3%2B-276DC3.svg)](#3-r-statistical-and-visualization-packages-r-43)
[![Vision: LeafMachine3 ONNX](https://img.shields.io/badge/Vision-LeafMachine3_ONNX-2E7D32.svg)](https://leafmachine.org)
[![QA Suite: Automated Audit](https://img.shields.io/badge/QA_Audit-run__audit.py-009E73.svg)](scripts/tests/run_audit.py)

<p align="center">
  <a href="#overview-and-system-architecture">Architecture</a> ·
  <a href="#installation-and-dual-environment-setup">Install</a> ·
  <a href="#quick-start-workflows">Quick Start</a> ·
  <a href="#in-depth-the-seven-pipeline-stages">Steps 01 to 07</a> ·
  <a href="#multi-stage-campaigns-fsus-keys-and-cross-genus-adaptation">Monograph &amp; FSUS Keys</a> ·
  <a href="#external-biodiversity-pedological-and-cytotaxonomic-data-sources">Geospatial Layers</a> ·
  <a href="#relational-sqlite-wal-schema-20261127">SQLite Schema</a> ·
  <a href="#canonical-300-dpi-png-figure-suite">Figure Gallery</a> ·
  <a href="#configuration-cli-reference-and-module-architecture">CLI &amp; Modules</a> ·
  <a href="#license-and-citation">Citation</a>
</p>

**Principal Investigator:** J. Brandon Fuller (Department of Biology, University of North Carolina at Chapel Hill) · **Faculty Advisor:** Dr. Alan S. Weakley (Director, UNC Herbarium [`NCU`]) · **Version History:** [`CHANGELOG.md`](CHANGELOG.md) · **Citation Metadata:** [`CITATION.cff`](CITATION.cff)

![From pressed herbarium voucher to integrative taxonomic revision across four pipeline stages](docs/readme_assets/hero_voucher_to_revision.png)

*End-to-end visual progression across real Eastern North American Packera runs: (1) Step 01 to 02 whole-sheet LeafMachine3 detections paired with DBSCAN ramet partitioning and ruler scale calibration on Packera dubia voucher NCU00470078 (NCU; J. Brandon Fuller); (2) oriented basal leaf cutouts paired with 32 x 360 polar Euler Characteristic Transform (ECT) signatures comparing crenate-ovate Packera dubia against bipinnatisect Packera millefolium; (3) Step 05 terrestrial-masked EPSG:5070 ensemble species distribution model and Continuous Boyce calibration (CBI = +0.984); and (4) Step 07 Phase C monograph richness surface across 15 accepted Eastern North American species (n = 5,727 mapped sheets; all sensitive conservation localities redacted).*

---

## Table of Contents

- [Overview and System Architecture](#overview-and-system-architecture)
  - [Scientific Motivation](#scientific-motivation)
  - [Three Architectural Pillars](#three-architectural-pillars)
  - [End-to-End Pipeline Topology](#end-to-end-pipeline-topology)
  - [Seven-Stage Pipeline Summary Matrix](#seven-stage-pipeline-summary-matrix)
- [Installation and Dual-Environment Setup](#installation-and-dual-environment-setup)
  - [Hardware and System Requirements](#hardware-and-system-requirements)
  - [1. System Libraries and Primary Python Environment (`.venv`)](#1-system-libraries-and-primary-python-environment-venv)
  - [2. LeafMachine3 ONNX Environment and Checkpoints (`.venv_LM3`)](#2-leafmachine3-onnx-environment-and-checkpoints-venv_lm3)
  - [3. R Statistical and Visualization Packages (R 4.3+)](#3-r-statistical-and-visualization-packages-r-43)
  - [4. Optional Local Phylogenomic Binaries (`~/.local/share/plantmatics_bio/bin/`)](#4-optional-local-phylogenomic-binaries-localshareplantmatics_biobin)
  - [5. Environment Verification and Strict SQLite Audit](#5-environment-verification-and-strict-sqlite-audit)
  - [Troubleshooting](#troubleshooting)
- [Quick-Start Workflows](#quick-start-workflows)
  - [1. First Run and Hermetic Demo Smoke Test](#1-first-run-and-hermetic-demo-smoke-test)
  - [2. Six-Stage Focal Species-Complex Resolution](#2-six-stage-focal-species-complex-resolution)
  - [3. Hierarchical Eastern North American Monograph Campaign](#3-hierarchical-eastern-north-american-monograph-campaign)
  - [4. Putative Novel Taxa (`Packera sp. nov.`) Evaluation](#4-putative-novel-taxa-packera-sp-nov-evaluation)
  - [5. Public Genomics/Cytology Provisioning, CPU Rescoring, and Purges](#5-public-genomicscytology-provisioning-cpu-rescoring-and-purges)
  - [Where Results Land](#where-results-land)
- [In-Depth: The Seven Pipeline Stages](#in-depth-the-seven-pipeline-stages)
  1. [Step 01: Specimen Harvesting, Coordinate Quarantine, and Authority Stratification](#1-step-01-specimen-harvesting-coordinate-quarantine-and-authority-stratification)
  2. [Step 02: Native LeafMachine3 ONNX Execution, Botanical Extractors, and 4-Gate Audit](#2-step-02-native-leafmachine3-onnx-execution-botanical-extractors-and-4-gate-audit)
  3. [Step 03: Upright-Locked EFA, Smooth Unified ECT, and Ontogenetic Reaction Norms](#3-step-03-upright-locked-efa-smooth-unified-ect-and-ontogenetic-reaction-norms)
  4. [Step 04: Dual-Stream Morphometrics, 7-Block MFA, OOF Ensembles, and Conformal OSR](#4-step-04-dual-stream-morphometrics-7-block-mfa-oof-ensembles-and-conformal-osr)
  5. [Step 05: Continental Rhizosphere Niche, Potts-MRF Ecotypes, Biological Allopatry, and Hopkins Phenology](#5-step-05-continental-rhizosphere-niche-potts-mrf-ecotypes-biological-allopatry-and-hopkins-phenology)
  6. [Step 06: Dynamic 4-Tier Phylogenomics, Polyploid Dosages, and Contig-Split Coalescent Delimitation](#6-step-06-dynamic-4-tier-phylogenomics-polyploid-dosages-and-contig-split-coalescent-delimitation)
  7. [Step 07: 5-Stage Integrative Synthesis, Symmetric 3-Modality Gate, Genomic Propagation, and Triage Dashboard](#7-step-07-5-stage-integrative-synthesis-symmetric-3-modality-gate-genomic-propagation-and-triage-dashboard)
- [Multi-Stage Campaigns, FSUS Keys, and Cross-Genus Adaptation](#multi-stage-campaigns-fsus-keys-and-cross-genus-adaptation)
  - [Monograph and Focal Species-Complex Campaigns](#monograph-and-focal-species-complex-campaigns)
  - [Putative Novel Taxa Consensus and Stage 6B Historical Resurrection](#putative-novel-taxa-consensus-and-stage-6b-historical-resurrection)
  - [Automated Weakley FSUS Dichotomous Keys](#automated-weakley-fsus-dichotomous-keys)
  - [Adapting Plantmatics to Another Plant Genus](#adapting-plantmatics-to-another-plant-genus)
- [External Biodiversity, Pedological, and Cytotaxonomic Data Sources](#external-biodiversity-pedological-and-cytotaxonomic-data-sources)
  - [Coordinate-Uncertainty Gates and Rhizosphere Formulas](#coordinate-uncertainty-gates-and-rhizosphere-formulas)
  - [Eleven-Domain Geospatial and Biological Cache Matrix](#eleven-domain-geospatial-and-biological-cache-matrix)
  - [SOLUS100 Divisors, SGMC Lithology Taxonomy, and Cache Repair](#solus100-divisors-sgmc-lithology-taxonomy-and-cache-repair)
- [Relational SQLite WAL Schema (`20261127`)](#relational-sqlite-wal-schema-20261127)
  - [Cross-Language Keys, Working-Frame Unscaling, and Demo Isolation](#cross-language-keys-working-frame-unscaling-and-demo-isolation)
  - [Tier A, Tier B, and Master View Schema Dictionaries](#tier-a-tier-b-and-master-view-schema-dictionaries)
- [Canonical 300-DPI PNG Figure Suite](#canonical-300-dpi-png-figure-suite)
- [Configuration, CLI Reference, and Module Architecture](#configuration-cli-reference-and-module-architecture)
  - [Cohort-Adaptive Configuration (`config/config.yaml`)](#cohort-adaptive-configuration-configconfigyaml)
  - [Complete CLI Flag and Subcommand Reference](#complete-cli-flag-and-subcommand-reference)
  - [Modular Sub-500-Line Directory Ownership](#modular-sub-500-line-directory-ownership)
- [Developer Governance and Automated QA Suite](#developer-governance-and-automated-qa-suite)
- [Acknowledgments, License, and Citation](#acknowledgments-license-and-citation)

---

## Overview and System Architecture

### Scientific Motivation

Species boundaries in North American *Packera* Á. Löve & D. Löve (Asteraceae: Senecioneae) are notoriously difficult to resolve from herbarium folder labels alone. Across the ***Packera dubia* (Spreng.) Trock & Mabb. complex** and its eastern and continental congeners, individual plants undergo strong acropetal heteroblasty from petiolate basal rosette leaves to sessile cauline stem leaves, whereas recurrent polyploidy ($2n = 44, 46, 88$; Kowal 1975) and interspecific hybridization blur vegetative limits in contact zones. Many taxa also specialize on narrow edaphic islands such as Piedmont granitic flatrocks and diabase glades, whereas closely related lineages inhabit ultramafic serpentine barrens or deep coastal plain sands. Because digitized aggregators mix monographer revisions with unverified student annotations and split duplicate gatherings (exsiccatae) under conflicting names, naive pooling across raw specimen labels obscures real evolutionary lineages.

At first glance, computer vision segmentation on pressed sheets alongside fine-grain rhizosphere niche modeling and polyploid nextRAD variant calling look like separate research problems. That separation breaks down in practice because every analytical workflow isolates homologous biological signal from archival noise before testing lineage divergence independently. I built Plantmatics (`UNC-BOT-SOP-2026-04-REV5`) to keep those modalities strictly independent until Step 07 synthesis. I stratify determiners by taxonomic authority and anchor homotypic nomenclatural types as morphological and *locus classicus* ecological baselines, whereas I route my own working determinations (`J. Brandon Fuller`) to `Tier_1b_Author_Hypothesis` (`0.75` discovery weight) alongside multi-modal (`G = 1..3`) within-taxon sub-anchors and spatially non-redundant regional `Tier_2_Silver` herbaria so specialist concepts stay genuinely falsifiable rather than circularly locked.

### Three Architectural Pillars

| Pillar | Concrete Implementation | Operational Payoff |
| :--- | :--- | :--- |
| **1. Symmetric Three-Modality Dual-Stream Inference** | Separates **Confirmatory Stream A** (evaluating pre-registered cross-modal biological hypotheses) from **Exploratory Stream B** (tandem-free `clustvarsel` + spatial null gates) across [Step 04 Morphology](#4-step-04-dual-stream-morphometrics-7-block-mfa-oof-ensembles-and-conformal-osr), [Step 05 Ecology](#5-step-05-continental-rhizosphere-niche-potts-mrf-ecotypes-biological-allopatry-and-hopkins-phenology), and [Step 06 Genomics](#6-step-06-dynamic-4-tier-phylogenomics-polyploid-dosages-and-contig-split-coalescent-delimitation), governed by the Stage 06 Unified Symmetric 3-Modality Gate and scale-free Biological Allopatry. | Eliminates circular post-selection inference, collapses smooth IBD/morphological clines cleanly to $K = 1$, and requires cross-modal or verified allopatric corroboration for every taxonomic split. |
| **2. Two-Tier Transactional SQLite WAL (`20261127`)** | Separates immutable **Tier A** canonical specimen records, `LeafMachine3` masks, `120`-vertex contours, `32 x 360` ECT arrays, `129`-column `environmental_cache` + R-Tree, cytology, and genomic metadata in `data/plantmatics.sqlite` from **Tier B** run-scoped cohorts and statistical tables inside `runs/<RUN_ID>/` (`576`-column `v_integrative_triage_master`). | Lets you purge and re-test Steps 03 to 07 (`--purge-runs-only`) or compare alternative taxonomic scopes in minutes without repeating image downloads or GPU segmentation. |
| **3. Warm-R Pool, Derived Caches, and LPT Concurrency** | Multi-stage runs dispatch R scripts over a run-scoped Unix-socket Warm-R daemon ([`r_stage_daemon.py`](scripts/core/r_stage_daemon.py) + [`r_stage_worker.R`](scripts/core/r_stage_worker.R)), reuse SHA-256 derived speed caches under `data/.pipeline_cache/`, pass `synchronous = NULL` on every RSQLite handle, and schedule species Longest-Processing-Time-first ([`step07_monograph_wave_scheduler.py`](scripts/pipeline/step07_monograph_wave_scheduler.py)). | Removes repeated R package startup overhead across multi-species campaigns while maintaining bit-exact `1`-vs-`N` worker determinism up to `64` CPU threads (`PLANTMATICS_MAX_WORKERS`). |

### End-to-End Pipeline Topology

```mermaid
flowchart TD
    subgraph TierA["Tier A Shared Canonical Store (data/plantmatics.sqlite, Schema 20261127)"]
        V[("vouchers (54 cols) · taxon_synonyms\ntaxon_backbone_profiles · natureserve_subnational_ranges")]
        M[("plant_individuals (26) · extracted_leaves (83)\nvoucher_reproductive_phenology (27) · 120-pt Contours · 32x360 ECT")]
        E[("environmental_cache (129 cols) + environmental_rtree\nCHELSA v2.1 · SoilGrids 2.0 · SOLUS100 · SSURGO · SGMC · 3DEP · DS-801 · NWI")]
        GC[("genomic_samples (40 cols)\ncytological_records · taxon_cytology_summary")]
    end

    S1["Step 01: Specimen Harvesting & Authority Stratification\nGBIF · iDigBio · SERNEC DwC-A · WCVP 2232 · Rooftop/Centroid Quarantine"] --> V
    V --> S2["Step 02: Untouched LeafMachine3 ONNX & Botanical Readout\nQuality Floor · 31-pt Pose · Vestiture · Geodesic Height · 4-Gate Audit"]
    S2 --> M

    M --> S3["Step 03: Upright-Locked EFA & Smooth Unified ECT\nH_opt (>=99% Power) · ECT_PC1..8 SVD · s_dev BLUP Reaction Norms"]
    S3 -->|"leaf_efa_harmonics (211)"| S4["Step 04: Dual-Stream Morphometrics\n7-Block MFA · OOF HGB + Shrinkage CDA · Student-t ECM · Conformal OSR"]

    V --> S5["Step 05: Morph-Independent Rhizosphere Niche & Phenology\nStream A Nunes-Pearson · Stream B Potts-MRF · Biological Allopatry · Hopkins M0..M4"]
    E --> S5

    V --> S6["Step 06: Independent 4-Tier Phylogenomics\nNextRAD / Hyb-Seq / MultiLocus / Cytology · Contig-Split OOF gdi · MLPE/MSR"]
    GC --> S6

    S4 -->|"otu_morphometrics (254)"| S7["Step 07: 5-Stage Integrative Synthesis & Stage 06 Gate\nOOF Kappa Simplex · 4-Tier DNA Propagation · Symmetric 3-Modality Gate"]
    S5 -->|"spatial_rf_predictions (74)"| S7
    S6 -->|"genetic_lineage_assignments (35)"| S7
    S7 --> Out["curation_triage (53) · taxon_complexes (24) · Monograph & FSUS Keys\n25+ 300-DPI PNG Plates · Triage_Dashboard_Interactive.html"]
```

### Seven-Stage Pipeline Summary Matrix

Click any stage title to jump straight to its full mathematical and visual specification below, or click any script path or SQLite table to inspect its source code and schema dictionary.

| Stage | Primary Entrypoints | SQLite Tier and Tables | Canonical 300-DPI Plates |
| :---: | :--- | :--- | :--- |
| **01**<br>[Harvest & Authority](#1-step-01-specimen-harvesting-coordinate-quarantine-and-authority-stratification) | [`01_voucher_harvester.py`](scripts/data_prep/01_voucher_harvester.py)<br>[`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) | Tier A: [`vouchers`](#tier-a-shared-canonical-tables) (`54`), `taxon_synonyms`, `taxon_backbone_profiles`, `natureserve_subnational_ranges` | [`fig01`](#canonical-300-dpi-png-figure-suite) via [`step01_figures.py`](scripts/vision/step01_figures.py) |
| **02**<br>[LeafMachine3 Vision](#2-step-02-native-leafmachine3-onnx-execution-botanical-extractors-and-4-gate-audit) | [`02_segment_and_extract.py`](scripts/pipeline/02_segment_and_extract.py)<br>[`rescore_step02_qc_and_zones.py`](scripts/vision/rescore_step02_qc_and_zones.py)<br>[`audit_morphological_traits.py`](scripts/vision/audit_morphological_traits.py) | Tier A: [`plant_individuals`](#tier-a-shared-canonical-tables) (`26`), [`extracted_leaves`](#tier-a-shared-canonical-tables) (`83`), [`voucher_reproductive_phenology`](#tier-a-shared-canonical-tables) (`27`) | [`fig02a` to `fig02c`](#canonical-300-dpi-png-figure-suite), `lm3_assets/`, `ect_overlays/`, `lm3_sheet_overlays/`, `fig_audit_01` to `04` |
| **03**<br>[EFA, ECT & Ontogeny](#3-step-03-upright-locked-efa-smooth-unified-ect-and-ontogenetic-reaction-norms) | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) | Tier B: [`leaf_efa_harmonics`](#tier-b-run-scoped-tables) (`211`), initial [`otu_morphometrics`](#tier-b-run-scoped-tables) | [`fig03a` to `fig03c`](#canonical-300-dpi-png-figure-suite) via [`step03_figures.R`](scripts/figures/step03_figures.R) |
| **04**<br>[Dual-Stream Morph](#4-step-04-dual-stream-morphometrics-7-block-mfa-oof-ensembles-and-conformal-osr) | [`04_gmm_morphotools.R`](scripts/morphometrics/04_gmm_morphotools.R)<br>[`step04_hgb_student_t_bridge.py`](scripts/morphometrics/step04_hgb_student_t_bridge.py) | Tier B: [`otu_morphometrics`](#tier-b-run-scoped-tables) (`254`), `morph_stream_a_hypotheses.csv`, `morph_cv_loio_benchmark.csv` | [`fig04a` to `fig04d`](#canonical-300-dpi-png-figure-suite) via [`step04_figures.R`](scripts/figures/step04_figures.R) |
| **05**<br>[Rhizosphere & Pheno](#5-step-05-continental-rhizosphere-niche-potts-mrf-ecotypes-biological-allopatry-and-hopkins-phenology) | [`05_multimodal_spatial_rf.R`](scripts/analysis/05_multimodal_spatial_rf.R)<br>[`download_environmental_layers.py`](scripts/data_prep/download_environmental_layers.py) | Tier A: [`environmental_cache`](#tier-a-shared-canonical-tables) (`129`) + R-Tree<br>Tier B: [`spatial_rf_predictions`](#tier-b-run-scoped-tables) (`74`) | [`fig05a` to `fig05d`](#canonical-300-dpi-png-figure-suite), `sdm_*.tif` via [`step05_figures.R`](scripts/figures/step05_figures.R) |
| **06**<br>[4-Tier Phylogenomics](#6-step-06-dynamic-4-tier-phylogenomics-polyploid-dosages-and-contig-split-coalescent-delimitation) | [`06_ingest_genetic_data.py`](scripts/data_prep/06_ingest_genetic_data.py)<br>[`06_genomic_phylogenomics.R`](scripts/analysis/06_genomic_phylogenomics.R)<br>[`download_public_packera_sequences.py`](scripts/data_prep/download_public_packera_sequences.py) | Tier A: [`genomic_samples`](#tier-a-shared-canonical-tables) (`40`)<br>Tier B: [`genetic_lineage_assignments`](#tier-b-run-scoped-tables) (`35`) | [`fig06a` to `fig06c`](#canonical-300-dpi-png-figure-suite) via [`step06_figures.R`](scripts/figures/step06_figures.R) and [`step06_tier_figures.R`](scripts/figures/step06_tier_figures.R) |
| **07**<br>[Integrative Synthesis](#7-step-07-5-stage-integrative-synthesis-symmetric-3-modality-gate-genomic-propagation-and-triage-dashboard) | [`07_triage_dashboard_synthesis.R`](scripts/analysis/07_triage_dashboard_synthesis.R)<br>[`step07_lineage_diagnosability.R`](scripts/analysis/step07_lineage_diagnosability.R)<br>[`download_public_cytology.py`](scripts/data_prep/download_public_cytology.py) | Tier A: [`cytological_records`](#tier-a-shared-canonical-tables), `taxon_cytology_summary`<br>Tier B: [`curation_triage`](#tier-b-run-scoped-tables) (`53`), [`taxon_complexes`](#tier-b-run-scoped-tables) (`24`), [`v_integrative_triage_master`](#master-view-and-curatorial-exports) (`576`) | [`fig07a` to `fig07c`](#canonical-300-dpi-png-figure-suite), `Figure_Lineage_Diagnosability_*.png`, `Figure_Monograph_Eastern_NA_Synthesis.png`, `Triage_Dashboard_Interactive.html` |

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Installation and Dual-Environment Setup

I isolate Python dependencies into two strict virtual environments so compiled geospatial C++ libraries (`GDAL`, `GEOS`, `PROJ`) never collide with pinned `onnxruntime` and CUDA wheels:

* **`.venv` (Primary Orchestration and Geospatial Python):** Built from [`requirements.txt`](requirements.txt). Executes [`main.py`](main.py), [`run_pipeline.sh`](run_pipeline.sh) preflight helpers, Step 01 harvesting, environmental raster provisioning, SQLite/DuckDB migrations, FSUS dichotomous keys, and [`scripts/tests/run_audit.py`](scripts/tests/run_audit.py).
* **`.venv_LM3` (`LeafMachine3/.venv` Vision Isolation):** Provisioned automatically via `uv` by [`setup_leafmachine3.sh`](setup_leafmachine3.sh). Executes Step 02 (`leafmachine3.machine3` ONNX Runtime inference for YOLO26x detection/segmentation/pose, `UNet++ v9` specimen cleanup, ruler tick-lattice calibration, and radial ECT rendering) and writes to SQLite strictly through Python's standard-library `sqlite3` module without modifying source code inside `LeafMachine3/`.

### Hardware and System Requirements

Plantmatics is compute- and I/O-intensive at monograph scale. Step 02 executes six `fp16` ONNX vision networks (`YOLO26x` detectors and 31-keypoint pose estimators paired with `UNet++ EffB7 + DINOv3` specimen cleanup) across `3200 px` whole-sheet scans, whereas Steps 03 to 07 fork parallel R and Python worker pools across tens of thousands of `32 x 360` ECT tensors alongside `100 m` continental GeoTIFF rasters and a multi-gigabyte SQLite WAL database. The three tiers below derive from empirical NVML and `/proc/meminfo` measurements alongside disk telemetry across real Eastern North American *Packera* campaigns:

| Component | Minimum (Demo or Focal Taxon, `<= 1,000` Sheets) | Recommended (Species Complex, `1,000 to 5,000` Sheets) | Optimum (Genus Monograph, `10,000 to 20,000+` Sheets) |
| :--- | :--- | :--- | :--- |
| **Target Workload** | `./run_pipeline.sh --demo` or targeted `--taxon` run (`-j 4` to `8`) | `resolve_packera_dubia_complex.sh` 6-stage focal campaign (`-j 16` to `24`) | `resolve_eastern_na_packera.sh` 3-phase monograph (`-j 32` to `64`, `--species-jobs 4` to `8`) |
| **Operating System** | Ubuntu `22.04+` LTS, macOS `14+` (Apple Silicon), or Windows 10/11 WSL 2 (`ext4`) | Ubuntu `22.04`/`24.04` LTS or macOS `14+` (`M2`/`M3`/`M4` Pro or Max) | Native Linux Ubuntu `22.04`/`24.04` LTS (`x86_64`) on `ext4` or `xfs` |
| **CPU** | `4` physical cores / `8` threads (`x86_64` AVX2 or Apple `M1`+) | `8` to `12` cores / `16` to `24` threads (Ryzen 9, Core i7/i9, or Apple `M3`/`M4` Pro) | `24` to `32+` cores / `48` to `64` threads (Threadripper `3970X`/`7970X`, Ryzen `9950X`, or EPYC) |
| **System RAM** | `16 GB` (`+ 16 GB` swap; set `PLANTMATICS_MIN_FREE_RAM_GIB=4` and `-j 4` to `6`) | `32` to `64 GB` (clears the `16 GiB` Step 02 parceler floor + `3` to `4` Warm-R workers at `4.5 GB` RSS) | `128` to `256 GB` DDR4/DDR5 (eliminates `64`-worker backpressure; caches SQLite + `19 GB` rasters in RAM) |
| **GPU / Accelerator** | Optional: CPU ONNX / Apple Core ML `float32`, or NVIDIA `>= 8 GB` VRAM (`batch=1`, driver `>= 525.60`) | NVIDIA GPU with `12` to `16 GB` VRAM (`RTX 4070 Ti SUPER` / `RTX 4080 SUPER`; `UNet++` `batch=8` uses `~13.2 GB`) | NVIDIA GPU with `16` to `48 GB` VRAM (`RTX 4080 SUPER` `16 GB`, `RTX 4090` `24 GB`, or `RTX 6000 Ada` `48 GB`) |
| **NVMe SSD Storage** | `60 GB` free SSD (`15 GB` suffices strictly for `--demo` without CONUS rasters) | `150 GB` free NVMe SSD | `300` to `500+ GB` PCIe Gen4 NVMe SSD (`>= 3,000 MB/s`; `~220 GB` measured across `~20,000` sheets) |
| **Network (Initial Sync)** | `25+ Mbps` (`0 Mbps` offline once Tier A is cached) | `100+ Mbps` (`~19 GB` one-time raster + `1.7 GB` ONNX fetch) | `500 Mbps` to `1 Gbps` (`~30 GB` WebP harvest across `20,000` sheets) |
| **Reference Runtime** | `~2 min` (`--demo`); `~30 to 60 min` (`500` sheets on `8`-thread CPU / `8 GB` GPU) | `~12 to 25 min` per `1,000`-sheet complex pass (Steps 03 to 07 after Step 02) | `~36 to 40 min` per `13,000`-sheet / `59,338`-leaf genus pass (Steps 03 to 07 on `32C/64T` + `RTX 4080 SUPER`) |

**Measured Disk and Memory Component Breakdown:**

| Workspace Component | Measured Footprint | Scaling Rule and Hardware Notes |
| :--- | :--- | :--- |
| **Environments & ONNX Weights** | **`~13.5 to 14.5 GB`** fixed | `.venv` (`6.2 GB`), `LeafMachine3/.venv` CUDA wheels (`3.5 GB`), R library (`~2.0 GB`), and pinned Hugging Face ONNX models (`1.7 to 2.3 GB`; `3.0 GB` on macOS Core ML). |
| **Continental Geospatial Cache** | **`~19 GB`** one-time | `data/environmental/`: `SOLUS100` `19` COGs (`13.0 GB`), `3DEP` `30 m` cohort DEM tiles (`1.0 to 3.0 GB`), `USGS SGMC` (`1.1 GB`), `CHELSA v2.1` (`1.3 GB`), and `SoilGrids`/`EPA`/`DS-425` (`~1.0 GB`). |
| **Scans & `LeafMachine3` Assets** | **`~8.5 to 11 GB` / `1,000` sheets** | Quality-92 `raw_vouchers/*.webp` (`~1.56 MB`/sheet; `30 GB` at `19,907` sheets), `data/lm3_project/` cutouts/masks/HDF5 (`~6 to 8.5 MB`/sheet; `116 GB` at `~20k` sheets), and `data/ect/` (`45 KB`/leaf; `4.4 GB` at `94k` leaves). |
| **SQLite WAL & Derived Cache** | **`~2 to 22 GB`** | `data/plantmatics.sqlite` reaches `~10 GB` at `20,000` sheets (`+ 10 GB` free scratch required during `VACUUM` purges), plus `1.7 GB` in `data/.pipeline_cache/`. |
| **Genomics & Tier B `runs/`** | **`~1 to 15+ GB`** | `data/genomics/` (`5.7 GB` with raw nextRAD FASTQs and Dryad Hyb-Seq archives) plus `0.5 to 1.5 GB` per single run or `5.3+ GB` per full multi-species monograph directory. |

> [!TIP]
> **NVMe Filesystems Alongside GPU Fallback and Low-RAM Tuning:** Step 02 and Step 03 transact across `300,000+` small mask and contour files paired with `.npy` ECT tensors and concurrent SQLite WAL readers, so always place the workspace on a native Linux `ext4`/`xfs` or macOS `APFS` NVMe SSD rather than a spinning HDD or Windows `/mnt/c/` mount (`~/Plantmatics` inside WSL 2 `ext4` runs `10x` to `30x` faster). Machines without an NVIDIA GPU run every stage unchanged via CPU ONNX Runtime or Apple Silicon Core ML (`bash setup_leafmachine3.sh` selects the matching wheel automatically). On `16 GB` laptops, cap concurrency with `--threads 4` (or `6`), `--species-jobs 1`, and `PLANTMATICS_MIN_FREE_RAM_GIB=4` so forked R workers and the Step 02 parceler stay comfortably within physical RAM.

### 1. System Libraries and Primary Python Environment (`.venv`)

```bash
# Ubuntu / Debian / WSL 2 system libraries for OpenCV, GDAL/PROJ/GEOS (sf & terra), and R compilation
sudo apt-get update && sudo apt-get install -y \
  build-essential git curl wget libgl1 libglib2.0-0 python3-venv python3-dev \
  libgdal-dev gdal-bin libgeos-dev libproj-dev libudunits2-dev libsqlite3-dev \
  libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
  r-base r-base-dev

# Clone repository and populate the primary orchestration environment (.venv)
git clone https://github.com/Plantatsrophe/Plantmatics.git
cd Plantmatics
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

### 2. LeafMachine3 ONNX Environment and Checkpoints (`.venv_LM3`)

Run [`setup_leafmachine3.sh`](setup_leafmachine3.sh) to install `uv`, clone [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) untouched into `LeafMachine3/`, sync the hardware-matched `uv.lock` extra (`gpu`, `macos`, or `cpu`), fetch the SHA-256 verified ONNX checkpoints (`~1.7 GB`) from [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun), link `models/lm3/`, and run `lm3 doctor`:

```bash
bash setup_leafmachine3.sh
```

### 3. R Statistical and Visualization Packages (R 4.3+)

```bash
Rscript -e 'install.packages(c("remotes", "tidyverse", "optparse", "mclust", "clustvarsel", "FactoMineR", "RRPP", "vegan", "MASS", "cluster", "glmnet", "terra", "sf", "maps", "geodata", "soilDB", "spatialRF", "ranger", "maxnet", "adespatial", "blockCV", "ape", "phangorn", "DBI", "RSQLite", "data.table", "matrixStats", "yaml", "jsonlite", "igraph", "patchwork", "ggrepel", "png", "ragg", "viridis", "updog", "polyRAD", "vcfR", "triangulaR"), repos="https://cloud.r-project.org"); if (!requireNamespace("Momocs", quietly=TRUE)) remotes::install_github("MomX/Momocs")'
```

### 4. Optional Local Phylogenomic Binaries (`~/.local/share/plantmatics_bio/bin/`)

Step 06 runs cleanly with built-in Python and R fallbacks when external bioinformatics tools are absent. Installing optional binaries onto `PATH` or inside `~/.local/share/plantmatics_bio/bin/` (auto-discovered by [`resolve_bio_binary()`](scripts/core/io_utils.py) in Python and [`resolve_bio_binary_r()`](scripts/core/db_r_common_utils.R) in R) unlocks hardware-accelerated read remapping alongside multispecies coalescent validation and quartet species-tree inference:

| Binary | Unlocked Step 06 Capability | Native Fallback When Absent |
| :--- | :--- | :--- |
| `minimap2`, `samtools`, `bcftools` | Outgroup-remapped nextRAD VCF recovery ([`remap_nextrad_and_organellar.py`](scripts/data_prep/remap_nextrad_and_organellar.py)) and parallel RAD-to-`ParaLoss-1272` homology mapping ([`step06_rad_paraloss_homology.py`](scripts/data_prep/step06_rad_paraloss_homology.py)) | Deterministic 15-mer contig homology matcher and original staged VCFs |
| `mafft` | Multi-sequence alignment of skimmed plastid and nrITS FASTAs | Pairwise 11-mer containment and homologous window identity scoring |
| `iqtree2` (`iqtree3`) | External ML substitution model selection and ultrafast bootstrap trees | Native `phangorn` ML/ME substitution selection and 200-replicate bootstraps |
| `astral-pro3` (`wastral`) | Tier 2 Hyb-Seq gene-tree species-tree summarization ([`step06_quartet_backbone_utils.R`](scripts/analysis/step06_quartet_backbone_utils.R)) | Empirical quartet concordance factors (`qCF1`) and Dryad ASTRAL backbones |
| `Dsuite` | External `Dsuite Dtrios + Fbranch` introgression matrices ([`step06_ld_and_triangulaR_utils.R`](scripts/analysis/step06_ld_and_triangulaR_utils.R)) | Tree-guided block-jackknife signed $f_{dM}$ fallback |
| `bpp` (+ `hhsd` in `.venv`) | Stepping-stone `BPP A00`/MSC-M coalescent $\widehat{gdi}$ and introgression Bayes factors ([`step06_coalescent_delimitation.py`](scripts/analysis/step06_coalescent_delimitation.py)) | Bottleneck-safe reciprocal locus-bootstrapped `bic_coalescent_mixture` |

### 5. Environment Verification and Strict SQLite Audit

```bash
# Standard readiness check across Python, CUDA/ONNX, R packages, directories, weights, and bio binaries
.venv/bin/python main.py check-env

# Strict check including full SQLite schema and curation integrity verification
.venv/bin/python main.py check-env --strict-db
```

### Troubleshooting

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| Only `CPUExecutionProvider` appears on an NVIDIA GPU machine | CUDA wheel mismatch inside `LeafMachine3/.venv` or outdated NVIDIA driver | Verify `nvidia-smi` succeeds, check `LeafMachine3/.venv/bin/python -c "import onnxruntime as ort; print(ort.get_available_providers())"`, and re-run `bash setup_leafmachine3.sh` |
| R package compilation fails on `sf`, `terra`, or `ragg` | Missing native C++ GDAL, PROJ, GEOS, or HarfBuzz headers | Install `libgdal-dev libgeos-dev libproj-dev libudunits2-dev libharfbuzz-dev libfribidi-dev` via `apt-get` (or `brew install pkg-config gdal geos proj udunits` on macOS) |
| `Momocs` fails to install from CRAN | `Momocs` is archived on CRAN | Install from GitHub: `Rscript -e 'remotes::install_github("MomX/Momocs")'` |
| `database is locked` warnings during concurrent R stages | External R script opened `RSQLite::SQLite()` without `synchronous = NULL` or repo lives on `/mnt/c/` | Store workspace on native `ext4` SSD and ensure custom R readers use `DBI::dbConnect(RSQLite::SQLite(), db_path, synchronous = NULL)` |
| Need to re-run Steps 03 to 07 after curation edits without repeating GPU vision | Tier B run tables hold stale downstream cohorts | Run `./run_pipeline.sh --purge-runs-only` followed by `./run_pipeline.sh --skip-harvest --start-step 3` |
| Need to refresh shoot zones, QC flags, or photometry on already segmented sheets | CPU rescorer updates Tier A leaf metrics from existing masks and WebP scans | Run `.venv/bin/python scripts/vision/rescore_step02_qc_and_zones.py --db data/plantmatics.sqlite --data-dir data --recompute-photometry` before purging Tier B runs |

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Quick-Start Workflows

### 1. First Run and Hermetic Demo Smoke Test

```bash
# Isolated hermetic demo test (writes strictly to demo_ephemeral.sqlite; canonical data/ stays untouched)
./run_pipeline.sh --demo

# Default Eastern North American genus-wide run (Steps 01 to 07; skips Step 06 cleanly if data/genomics/ is empty)
./run_pipeline.sh

# Run Steps 02 to 07 from existing harvested vouchers in SQLite / curated_vouchers.csv
./run_pipeline.sh --skip-harvest

# Resume an existing run ID at Step 03 with explicit CPU threads and ONNX batch size
./run_pipeline.sh --run-id packera_rev1 --start-step 3 --threads 16 --gpu-batch-size 16
```

### 2. Six-Stage Focal Species-Complex Resolution

```bash
# Targeted single-run focal complex with automatic high-affinity neighbor discovery
./run_pipeline.sh --focal-taxon "Packera dubia" --gold-anchors 30 --discover-complexes --auto-neighbors

# Single-species intraspecific morphotype and ecotype evaluation (0 outgroup anchors)
./run_pipeline.sh --focal-taxon "Packera dubia" --intraspecific-mode

# Full automated 6-stage focal complex campaign (01_eastern_discovery through 06_lineage_diagnosability)
bash resolve_packera_dubia_complex.sh --skip-harvest --threads 32
```

### 3. Hierarchical Eastern North American Monograph Campaign

```bash
# Dry-run preview of nested genus-wide (Phase A) and per-species (Phase B) commands without executing
./resolve_eastern_na_packera.sh --dry-run --skip-harvest --threads 32

# Launch a timestamped monograph run (creates runs/<prefix>_YYYYMMDD_HHMMSS/ and updates runs/latest_eastern_na)
./resolve_eastern_na_packera.sh --skip-harvest --threads 32 --species-jobs 4

# Resume the active monograph campaign from saved monograph_run_manifest.json checkpoints
./resolve_eastern_na_packera.sh --resume --threads 32

# Re-compile the 35-column master synthesis CSV, FSUS dichotomous key, and Phase C plate only
./resolve_eastern_na_packera.sh --parent-run-id <PARENT_RUN_ID> --summarize-only
```

### 4. Putative Novel Taxa (`Packera sp. nov.`) Evaluation

```bash
# Independent zero-drop 5-stream dynamic-denominator evaluation against the purified genus reference run
bash evaluate_packera_sp_nov.sh --source-run runs/latest_eastern_na/00_genus_wide/02_purified_genus --threads 16
```

### 5. Public Genomics/Cytology Provisioning, CPU Rescoring, and Purges

```bash
# Stage public Packera phylogenomic trees, plastomes, nrITS/waxy, ENA BioSamples, and ParaLoss-1272 weights
.venv/bin/python main.py download-public-genomics --genomics-dir data/genomics

# Stage CCDB and NBDC ICNA chromosome counts into data/cytology/ and sync SQLite cytology priors
.venv/bin/python main.py download-public-cytology --cytology-dir data/cytology

# Optional offline cpDNA, nrITS, and nuclear waxy skimming from paired-end or zipped FASTQ reads
.venv/bin/python main.py skim-organellar --genomics-dir data/genomics --fastq-source raw_reads.zip --threads 16

# CPU QC/zone/photometry rescorer paired with the 4-gate Morphological Trait Validity Audit
.venv/bin/python scripts/vision/rescore_step02_qc_and_zones.py --db data/plantmatics.sqlite --data-dir data --recompute-photometry
.venv_LM3/bin/python scripts/vision/audit_morphological_traits.py --db data/plantmatics.sqlite --output-dir outputs/trait_validity_audit

# Non-destructive Tier B reset (preserves Step 01 scans/vouchers, Tier A genomic_samples, and Step 02 masks/contours/ECT)
./run_pipeline.sh --purge-runs-only

# Full Step 02 to 07 segment and run reset (preserves Step 01 scans, vouchers, environmental_cache, and data/genomics/)
./run_pipeline.sh --purge-segments
```

### Where Results Land

Every standalone run writes self-contained tables, reports, GeoTIFF surfaces, and **300-DPI PNG-only** figures (`0` `.pdf` files) inside `runs/<RUN_ID>/` (linked via `runs/latest`). Start curatorial review with the four files marked `(start here)`:

```text
runs/
├── latest -> <RUN_ID>
├── latest_eastern_na -> <PARENT_RUN_ID>
└── <PARENT_RUN_ID>/                                    # Hierarchical monograph parent (<prefix>_YYYYMMDD_HHMMSS)
    ├── monograph_run_manifest.json                     # Checkpoint ledger, discovered taxa, and stage_timing_summary
    ├── Eastern_NA_Packera_Master_Synthesis.csv         # 32-column cross-species & cross-stage summary (start here)
    ├── Eastern_NA_Packera_Monograph_Report.md          # Genus-wide and per-species Markdown revision report
    ├── Eastern_NA_Packera_FSUS_Key.md                  # Automated Weakley FSUS-style dichotomous key & taxon accounts
    ├── Eastern_NA_Historical_Infraspecific_Audit.csv   # Stage 6B historical variety/synonym resurrection scorecard
    ├── Eastern_NA_Genomic_Sampling_Roadmap.csv         # Ranked sequencing gap targets across EPA Level III ecoregions
    ├── Figure_Monograph_Eastern_NA_Synthesis.png       # Phase C 300-DPI Eastern NA monograph synthesis plate (start here)
    ├── 00_genus_wide/
    │   ├── 01_raw_discovery/                           # Initial genus-wide dynamic discovery run
    │   ├── 02_purified_genus/                          # Genus-wide run excluding Misidentification_Reassign sheets
    │   │   ├── data/tables/                            # curated_vouchers.csv, leaf_efa_harmonics.csv, morphometric_flags.csv, triage_queue.csv
    │   │   └── outputs/
    │   │       ├── figures/                            # fig01 through fig07c + lm3_assets/ + ect_overlays/ + lm3_sheet_overlays/
    │   │       ├── genomics/                           # genomic_tier_manifest.json, coalescent_gdi_*.csv, public_backbone_*.csv
    │   │       └── reports/
    │   │           ├── Triage_Dashboard_Interactive.html  # Offline interactive curatorial bench viewer (start here)
    │   │           └── Packera_Taxonomic_Revision_Summary.md # Per-run narrative synthesis & propagation audit (start here)
    │   └── 03_gold_thin_audit/                         # 15 km spatially thinned Gold anchor stability audit
    ├── 01_novel_taxa_evaluation/                       # Independent 5-stream Putative_Novel_Query consensus & plate
    └── <Species_Slug>/                                 # Per-taxon sweep (02_complex_triage .. 06_lineage_diagnosability)
```

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## In-Depth: The Seven Pipeline Stages

Each block below documents the mathematical protocol, biological guardrails, source modules, and visual products for one pipeline stage in runtime order (`UNC-BOT-SOP-2026-04-REV5`). Steps 03 to 04 (Morphology), Step 05 (Rhizosphere Niche and Phenology), and Step 06 (Phylogenomics) execute as strictly independent analytical streams before Step 07 combines their evidence.

---

### 1. Step 01: Specimen Harvesting, Coordinate Quarantine, and Authority Stratification

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoints & Facades** | [`01_voucher_harvester.py`](scripts/data_prep/01_voucher_harvester.py) · [`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) · [`harvester.py`](scripts/core/harvester.py) · [`taxonomy_authority.py`](scripts/core/taxonomy_authority.py) |
| **Core Helpers** | [`coord_hygiene_utils.py`](scripts/core/coord_hygiene_utils.py) · [`step01_biogeography_utils.py`](scripts/core/step01_biogeography_utils.py) · [`step01_concept_authority_utils.py`](scripts/core/step01_concept_authority_utils.py) · [`step01_herbarium_sheet_gate.py`](scripts/core/step01_herbarium_sheet_gate.py) · [`step01_sernec_dwca_intake.py`](scripts/core/step01_sernec_dwca_intake.py) · [`epa_ecoregions.py`](scripts/core/epa_ecoregions.py) · [`usda_plants_ranges.py`](scripts/core/usda_plants_ranges.py) |
| **External Portals & Layers** | GBIF `StillImage` · iDigBio · SERNEC DwC-A · CoL WCVP `2232` · BHL API v3 · NatureServe Explorer · [EPA Level III Ecoregions and USDA PLANTS Ranges](#external-biodiversity-pedological-and-cytotaxonomic-data-sources) |
| **SQLite & Visual Outputs** | Tier A [`vouchers`](#tier-a-shared-canonical-tables) (`54` cols), `taxon_synonyms`, `taxon_backbone_profiles`, `natureserve_subnational_ranges` · [`curated_vouchers.csv`](#master-view-and-curatorial-exports) · [`fig01`](#canonical-300-dpi-png-figure-suite) via [`step01_figures.py`](scripts/vision/step01_figures.py) |

I designed Step 01 to solve the foundational noise problem of digitized natural history collections: public specimen portals contain outdated *Senecio* and *Cineraria* synonyms alongside collector duplicate conflicts and political-centroid coordinates that distort downstream morphometric and soil models when ingested uncritically. When `--taxon` flags are omitted, `discover_genus_packera_species_gbif()` queries every species in the active `taxa.target_genus` configured in [`config/config.yaml`](config/config.yaml) via two-pass `StillImage` country quota pagination (Pass 1 allocates `ceil(max_records_per_taxon / len(countries))` per country so US collections never starve Canadian sheets, whereas Pass 2 rolls unused quota across remaining offsets). An unconditional `typeStatus="*"` rescue loop across every target country plus an unfiltered global pass guarantees that historical European and domestic type specimens enter Tier A even after per-taxon caps fill. Under `include_ungeoreferenced_state_vouchers: true`, a `hasCoordinate=False` cis-Mississippi pass also rescues historical sheets that lack GPS coordinates so they remain eligible for county-containment ecoregion lookup.

To keep non-voucher photographs and low-resolution scans out of geometric morphometrics, [`step01_herbarium_sheet_gate.py`](scripts/core/step01_herbarium_sheet_gate.py) enforces a dual-layer mounting-paper screen (`is_non_voucher_occurrence_record()` paired with Lab paper-background metrics in `evaluate_herbarium_sheet_gate()`) alongside optical intake floors (`min_megapixels = 12.0`, `min_file_size_kb = 500.0`, `min_sharpness_laplacian = 90.0`). When `check_sharpness: true` is active, `validate_image_quality()` evaluates `sharpness_score = max(global_lap_var, tile_p90_lap_var)` across an `8 x 8` grid so sharply focused labels or leaf margins on densely woolly sheets pass while blurred or upscaled scans reject cleanly. All full-sheet imagery caches into `data/raw_vouchers/` as quality-92 `.webp` files (`70%` to `80%` smaller than JPEG or PNG with zero edge loss) paired with SHA-256 hashes (`image_sha256`), whereas conservation-sensitive SERNEC Darwin Core Archives pass through [`step01_sernec_dwca_intake.py`](scripts/core/step01_sernec_dwca_intake.py) with `is_sensitive_locality = 1` locality redactions preserved end to end.

* **Backbone Standardization and Biogeographic Scope:** [`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) fetches Catalogue of Life WCVP dataset `2232` accepted binomials alongside homotypic versus heterotypic synonym arrays, Biodiversity Heritage Library (BHL) API v3 protologue links, and NatureServe Explorer subnational `S`-ranks into flat `data/taxonomy/` CSVs and SQLite. Under `geographic_scope = "eastern_na"`, [`step01_biogeography_utils.py`](scripts/core/step01_biogeography_utils.py) filters longitudes west of $-100.0^\circ\text{W}$ and screens transcontinental boreal residents (`Packera paupercula`, `Packera indecora`, `Packera pauciflora`) via `evaluate_transcontinental_ecoregion_gate()` over EPA and CEC Level III ecoregions so boreal extensions stay while Cordilleran populations drop. Every georeferenced record maps to an official US EPA Level III Ecoregion ([Omernik and Griffith 2014](https://doi.org/10.1007/s00267-014-0364-1)), whereas un-georeferenced historical vouchers inherit an ecoregion strictly when a single ecoregion covers at least `95%` of their Census county polygon $\mathcal{C}_i$:

$$\text{regional\_group}_i = \begin{cases} \text{Ecoregion}_k & \text{if } (x_i, y_i) \in \mathcal{P}_k \text{ or } \dfrac{\text{Area}(\mathcal{C}_i \cap \mathcal{P}_k)}{\text{Area}(\mathcal{C}_i)} \ge 0.95 \\ \text{NA} & \text{otherwise} \end{cases}$$

* **Rooftop and County-Centroid Coordinate Quarantine:** Inside [`coord_hygiene_utils.py`](scripts/core/coord_hygiene_utils.py), I quarantine suspect coordinates into `is_centroid_or_inst_coord` and `coord_quarantine_reason` while keeping those sheets active for morphology. Coordinates within `2 km` of known herbarium roofs tag as `herbarium_institution_rooftop`, whereas US county or state centroids tag as `county_centroid_suspect` across both regular sheets and historical types (`Passive_Type_Uncertain_Coord` protects `30 to 100 m` soil layers without discarding type rows). All raw coordinates persist verbatim in SQLite while downstream spatial balance weights and maps mask quarantined pins.
* **Two-Layer Dynamic Authority Stratification and Concept Clarity:** I isolate `identifiedBy` from `recordedBy` unless the label text explicitly states `det. by collector` or `same as collector`, and I assign fine-grained ICN type subranks via `classify_nomenclatural_type_subrank()` (`2.2` holotype/lectotype/neotype/epitype, `2.0` isotype, `1.5` syntype, `1.0` paratype; [Turland et al. 2018](https://doi.org/10.12705/Code.2018)). Non-type `Tier_1_Gold` status stays restricted to published post-1960 *Packera* monographers and segregate authors (`CORE_PACKERA_GOLD_SURNAMES` in [`step01_determiner_surnames.py`](scripts/core/step01_determiner_surnames.py)), whereas my own determinations (`J. Brandon Fuller`) route to `Tier_1b_Author_Hypothesis` (`0.75` discovery weight) so working hypotheses stay falsifiable ([Goodwin et al. 2015](https://doi.org/10.1016/j.cub.2015.10.002); [Maldonado et al. 2015](https://doi.org/10.1111/geb.12326)). Inside [`step01_concept_authority_utils.py`](scripts/core/step01_concept_authority_utils.py), non-type open-nomenclature sheets (`cf.`, `aff.`, `?`, `s.l.`) and two-epithet hybrid formulas quarantine to `Tier_3_Bronze` (`is_open_or_hybrid_concept = 1`; named nothospecies such as *Packera ×memmingeri* remain unflagged), whereas pre-segregate determinations predating a sympatric post-1980 basionym year inside its `50 km` buffer (`Packera serpenticola` `2014` in Clay County, NC; `Packera insulae-regalis` `2011` in Keweenaw County, MI) cap at `Tier_2_Silver`. Duplicate gatherings deduplicate via `exsiccatae_key` (`recordedBy` + `recordNumber` + `eventDate`) ranked by type status ahead of `determiner_tier` while flagging cross-herbarium conflicts (`exsiccatae_taxonomic_conflict`).

![Step 01 curated Eastern North American Packera biogeography, authority stratification, EPA Level III ecoregions, and historical collection timeline](docs/readme_assets/step01_biogeography_authority.png)

*Step 01 audit plate (`fig01_cohort_biogeography_and_authority.png`) across 10,152 curated Eastern North American Packera vouchers spanning 17 accepted taxa: EPSG:5070 Albers density hexagons with quarantined centroids excluded (Panel A), taxon-stratified 5-tier authority bars (Panel B), top 12 US EPA Level III Ecoregions (Panel C), and the 1806 to 2025 collection timeline highlighting DNA-viable post-1995 material (Panel D).*

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 2. Step 02: Native LeafMachine3 ONNX Execution, Botanical Extractors, and 4-Gate Audit

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoints & Facades** | [`02_segment_and_extract.py`](scripts/pipeline/02_segment_and_extract.py) · [`rescore_step02_qc_and_zones.py`](scripts/vision/rescore_step02_qc_and_zones.py) · [`audit_morphological_traits.py`](scripts/vision/audit_morphological_traits.py) |
| **Adapter & Extractors** | [`step02_lm3_native_runner.py`](scripts/vision/step02_lm3_native_runner.py) · [`step02_lm3_db_parceler.py`](scripts/vision/step02_lm3_db_parceler.py) · [`step02_lm3_parallel_parceler.py`](scripts/vision/step02_lm3_parallel_parceler.py) · [`step02_packera_organismal_readout.py`](scripts/vision/step02_packera_organismal_readout.py) · [`step02_botanical_extractors.py`](scripts/vision/step02_botanical_extractors.py) · [`step02_conservative_quality_gate.py`](scripts/vision/step02_conservative_quality_gate.py) · [`step02_dissected_leaf_rescue.py`](scripts/vision/step02_dissected_leaf_rescue.py) · [`step02_geodesic_plant_height.py`](scripts/vision/step02_geodesic_plant_height.py) · [`step02_nested_sublobe_guard.py`](scripts/vision/step02_nested_sublobe_guard.py) · [`capitulum_phenology_classifier.py`](scripts/vision/capitulum_phenology_classifier.py) |
| **Upstream ONNX Models** | Untouched [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) checkpoints on Hugging Face: [`archival_detector`](https://huggingface.co/phyloforfun/lm3_archival_detector__yolo26x_det_1280) · [`plant_detector`](https://huggingface.co/phyloforfun/lm3_plant_detector__yolo26x_det_1280) · [`specimen_segmenter` (UNet++ v9)](https://huggingface.co/phyloforfun/lm3_specimen_segmenter__unetpp_effb7_1024_dinov3_vith16plus_2048_selftrain) · [`ruler_classifier`](https://huggingface.co/phyloforfun/lm3_ruler_classifier__dinov3_vits16_tile_four_896_mlp) · [`leaf_segmenter`](https://huggingface.co/phyloforfun/lm3_leaf_segmenter__yolo26x_seg_1024) · [`landmark_detector`](https://huggingface.co/phyloforfun/lm3_landmark_detector__yolo26x_pose_640_canonical) |
| **SQLite & Visual Outputs** | Tier A [`plant_individuals`](#tier-a-shared-canonical-tables) (`26`), [`extracted_leaves`](#tier-a-shared-canonical-tables) (`83`), [`voucher_reproductive_phenology`](#tier-a-shared-canonical-tables) (`27`), `data/masks/`, `data/contours/`, `data/ect/` · [`fig02a` to `fig02c`](#canonical-300-dpi-png-figure-suite), `lm3_sheet_overlays/`, `outputs/trait_validity_audit/` |

Pressed herbarium sheets combine plant organs with white linen tape, fragment packets, aged paper, and multiple mounted ramets. Rather than building custom vision networks from scratch, I execute **LeafMachine3** ([Weaver 2026](https://github.com/Gene-Weaver/LeafMachine3)) strictly untouched inside `.venv_LM3` via [`step02_lm3_native_runner.py`](scripts/vision/step02_lm3_native_runner.py) (`leaf_segmenter.include_partial: false`, `ruler_calibration.use_CF_predicted_by_MP: false`, `green_index.white_peak_check: true`, and `UNet++ v9` with `LLR_Hyst_KeepBlobs: true`). A bounded streaming parceler ([`step02_lm3_db_parceler.py`](scripts/vision/step02_lm3_db_parceler.py) paired with [`step02_lm3_parallel_parceler.py`](scripts/vision/step02_lm3_parallel_parceler.py)) reads `<run_name>.sqlite` and unscales every working-frame box alongside landmark coordinates and conversion factors back to native full-sheet pixels via `work_scale` ($\text{px/mm} = (\text{cf\_px\_per\_cm} / 10) / \text{work\_scale}$). The parceler enforces `16 GiB` `/proc/meminfo` `MemAvailable` backpressure (`PLANTMATICS_MIN_FREE_RAM_GIB`) across up to `64` workers and commits per-voucher transactions serially on the main process.

* **Multi-Plant Ramets, Geodesic Stem Height, and Shape-Free Shoot Coordinates ($s_{\text{dev}}$):** Because herbarium sheets frequently carry multiple plants under one barcode, `cluster_plant_individuals()` ([`organ_crown_metrics.py`](scripts/vision/organ_crown_metrics.py)) inspects `Roots` boxes before whole-sheet mask unioning and splits ramets separated by $> \max(45\text{ mm}, 0.16 \cdot \max(H, W))$ into distinct `plant_individual_id` entities. On verified rooted individuals (`len(root_boxes) > 0`), [`step02_geodesic_plant_height.py`](scripts/vision/step02_geodesic_plant_height.py) traces Dijkstra shortest-path stem height across `UNet++` masks (bridging mounting tape up to `25 mm` and capturing folded `V`/`Z` stems via $H_{\text{plant}} = \|p_{\text{bend}} - p_{\text{crown}}\|_2 + \|p_{\text{corymb}} - p_{\text{bend}}\|_2$), whereas cut-stem sheets mask height to `NULL`. Inside [`step02_leaf_zone_classifier.py`](scripts/vision/step02_leaf_zone_classifier.py), `classify_leaf_zone_anatomical()` assigns each leaf a shape-free continuous shoot coordinate $s_{\text{dev}} = 1 - p_{\text{basal}} \in [0.02, 0.98]$ strictly from vascular topology and crown proximity without reading outline shape, so cuneate basal rosettes (*Packera obovata*, *Packera paupercula*) never misclassify as cauline leaves.
* **Read-Only QC, Dissected-Leaf Rescue, Nested-Lobe Guard, and Petiole Reconciliation:** [`step02_conservative_quality_gate.py`](scripts/vision/step02_conservative_quality_gate.py) enforces a uniform species-agnostic floor (`>= 9.5 px/mm` and `>= 90.0` optical acuity at `10 px/mm` for physical traits, while keeping scale-free `efa_qc_pass` and `ect_qc_pass` decoupled from ruler calibration and exempting primary types from focus drops). Inside [`step02_leaf_traits_utils.py`](scripts/vision/step02_leaf_traits_utils.py), read-only screening flags border-clipped blades (`CROP_BORDER_CLIPPED`), insect holes (`hole_area_frac > 0.035`), `< 6.0 mm` bractlets (`MICRO_BRACT_OR_FRAGMENT`), white-peak tape bleed (`used_frac < 0.82` or oriented box-fill `>= 0.92`), midvein folds (`lamina_curvature > 45.0` or `sinuosity > 1.22`), and enclosed inter-lobe voids (`enclosed_void_frac > 0.020`, which withholds single-loop EFA while keeping $32 \times 360$ polar ECT active). [`step02_nested_sublobe_guard.py`](scripts/vision/step02_nested_sublobe_guard.py) suppresses nested terminal-lobe duplicates (`NESTED_SUBLOBE_DUPLICATE`), [`step02_dissected_leaf_rescue.py`](scripts/vision/step02_dissected_leaf_rescue.py) recovers read-only `32 x 360` ECT bipinnatisect leaves on zero-`Leaf_WHOLE` sheets, and [`step02_lm3_petiole_reconcile.py`](scripts/vision/step02_lm3_petiole_reconcile.py) plus [`step02_petiole_scape_metrics.py`](scripts/vision/step02_petiole_scape_metrics.py) reconcile swallowed petioles while masking upward stem-bleed outliers (`petiole_to_blade_ratio > 2.5` oriented toward the inflorescence).
* **Multi-Organ Botanical Extractors, Wool-Safe Photometry, and 4-Gate Validity Audit:** [`step02_botanical_extractors.py`](scripts/vision/step02_botanical_extractors.py) paired with [`step02_vestiture_resolution_gate.py`](scripts/vision/step02_vestiture_resolution_gate.py) extracts `10` resolution-gated interior lamina vestiture descriptors (`vest_*`), margin sinus and tooth geometry (`sinus_indentation_ratio`, `lateral_lobe_count`, `tooth_freq_per_cm`), belowground clonality (`root_spread_ar`, `stolon_bridge_score`, `root_crown_width_mm`, `root_branching_density`), caudex axil wool (`axil_wool_*`), corymb architecture (`corymb_span_mm`, `corymb_flatness_ratio`, `corymb_peduncle_spacing_mm`), and phyllary tip melanism (`phyllary_tip_melanism_l`, `phyllary_tip_melanism_a`, `phyllary_glcm_contrast`) after retiring pressed ray-petal sizing and `has_ray` discoid inference. [`step02_photometry_corymb_utils.py`](scripts/vision/step02_photometry_corymb_utils.py) separates upturned white-abaxial rosette leaves (`+15.0 L*` above siblings at chroma `<= 18.0`) into `abaxial_cie_l_sheet_delta`, whereas [`capitulum_phenology_classifier.py`](scripts/vision/capitulum_phenology_classifier.py) stages individual flowering heads into optical anthesis, bud, fruiting, or senescent states. Finally, [`audit_morphological_traits.py`](scripts/vision/audit_morphological_traits.py) runs a 4-gate audit across isoduplicate `ICC(1,1)` repeatability (Gate 1), Type-II nuisance partial $\eta^2$ (Gate 2), live `machine3` GPU perturbation Lin's `CCC` (Gate 3), and *Flora of North America* ([Trock 2006](https://floranorthamerica.org/Packera)) rank-biserial positive controls (Gate 4).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step02_sheet_entire_vs_dissected.png" width="430" alt="Side-by-side LeafMachine3 whole-sheet overlays comparing entire Packera dubia and bipinnatisect Packera millefolium"><br><sub><b>Whole-sheet LeafMachine3 readout &amp; dissected rescue.</b> Left: multi-ramet <i>Packera dubia</i> sheet <code>NCU00470078</code> (NCU; 2 DBSCAN ramets, 11 leaves, 11.83 px/mm ruler). Right: historical 1899 bipinnatisect <i>Packera millefolium</i> sheet <code>NCU00448160</code> (NCU; 11.80 px/mm).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step02_multiorgan_anatomy.png" width="430" alt="Multi-organ botanical anatomy plate fig02c across 17 Eastern North American Packera taxa"><br><sub><b>Multi-organ botanical anatomy (<code>fig02c</code>).</b> Lateral involucre dimensions with calibrated 2 mm exemplar crops (A), underground stolon clonality (B), geodesic plant height and petiole length (C), and basal leaf sinus dissection across 59,338 blades (D).</sub></td>
  </tr>
</table>

<details>
<summary><b>Optional Packera LeafMachine3 Drop-In ONNX Fine-Tuning Benchmarks (Rounds 1 to 4b <code>r4b_soup50</code>)</b></summary>

Generic `LeafMachine3` ONNX checkpoints perform reliably on entire-leaved angiosperms, whereas lyrate-pinnatifid *Packera* basal leaves frequently drop lower lateral pinnae and slender petioles while whole-sheet detectors route intact dissected blades into `Leaf_PARTIAL` or miss tangled fibrous roots. To fix those genus-specific failure modes without modifying source code or schemas inside `LeafMachine3/`, I maintain a local gitignored training workspace (`scripts/annotation_and_training/`) that fine-tunes from SHA-256 verified pinned Hugging Face (`phyloforfun`) `best.pt` weights and exports `opset=17` dynamic `model.onnx` drop-in checkpoints while vanilla checkpoints stay archived externally.

* **Crop Segmentation (`leaf_segmenter`, `1024 px`) and Landmarks (`landmark_detector`, `640 px`):** Across Rounds 1 and 2 (`297` voucher-disjoint QA-approved crops recovered via CIELAB lower-lobe foreground growth), `AdamW` fine-tuning (`freeze=10`) restored lower pinnae and petiole traces cleanly. A `16`-leaf dissected audit spanning *Packera millefolia* alongside *Packera glabella* and *Packera tampicana* verified `16 / 16` (`100%`) coherent `L = 1` masks with `23` to `31` full-rachis keypoints on intact boxes, so both crop models stay locked at Round 2.
* **Whole-Sheet Detection (`plant_detector`, `1280 px`, Rounds 2 to 4b):** Round 2 (`4x` TTA + segmentation consensus on `170` edits across `199` sheets, FrozenBN, `freeze=23`) lifted missed-root recovery from `0%` to `81.8%` (`Roots` F1 `0.862` to `0.902`; Recall `80.6%` to `96.8%`). Moving from sparse single-box edits (which diluted supervision ~`30` to `1` in Rounds 3 and 3.5) to two-batch contradiction-free whole-sheet active learning in Round 4 (`92` verified whole sheets paired strictly with `120` non-dissected entire-leaved replay sheets at `conf=0.32` and `cls=0.5`, souped `50/50` across `freeze=16` and `freeze=10` as `r4b_soup50`) produced strong gains while retaining `0.864` entire-leaved replay F1 (`0.969` IoU):

| Benchmark Metric (`conf=0.30`) | Round 2 | Round 4a (`r4a_soup50`) | Round 4b (`r4b_soup50`, Installed) | Verified Shift (`R2` to `R4b`) |
| :--- | :---: | :---: | :---: | :--- |
| Held-out human val `Leaf_WHOLE` F1 (`13` sheets) | `0.520` (`105` FP) | `0.590` (`61` FP) | `0.617` (`59` FP) | `+0.097` F1 and `44%` fewer false positives |
| Held-out human val `Leaf_PARTIAL` F1 (`13` sheets) | `0.218` (`200` FP) | `0.386` (`65` FP) | `0.360` (`51` FP) | `+0.142` F1 and `75%` less fragment clutter |
| Held-out human val focal *Packera dubia* `LW` F1 | `0.591` (`6` nested) | `0.632` (`1` nested) | `0.650` (`1` nested) | `+0.059` F1 (`81.3%` recall) and `83%` fewer nested boxes |
| Held-out human val *Packera millefolia* `LW` F1 | `0.462` (`42.9%` rec) | `0.643` (`64.3%` rec) | `0.643` (`64.3%` rec) | `+0.181` F1 and `+21.4` percentage points recall |
| Held-out human val *Packera tampicana* `LW` F1 | `0.308` (`54` FP) | `0.462` (`28` FP) | `0.511` (`23` FP) | `+0.203` F1 (`100%` recall) and `57%` fewer false positives |
| Frozen unseen reserve nested sub-lobes (`70` sheets) | `63` | `24` | `28` | `56%` reduction (`84%` in *P. glabella*: `19` to `3`) |
| Frozen unseen *Packera millefolium* whole leaves (`10` sheets) | `16` LW / `208` LP | `21` LW / `54` LP | `22` LW / `40` LP | `+38%` whole-leaf detections and `81%` less partial clutter |

</details>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 3. Step 03: Upright-Locked EFA, Smooth Unified ECT, and Ontogenetic Reaction Norms

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoint & Helpers** | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) · [`step03_config_scale_utils.R`](scripts/morphometrics/step03_config_scale_utils.R) · [`step03_phase_and_ect_utils.R`](scripts/morphometrics/step03_phase_and_ect_utils.R) · [`step03_ect_traits_utils.R`](scripts/morphometrics/step03_ect_traits_utils.R) · [`step03_multiorgan_export_utils.R`](scripts/morphometrics/step03_multiorgan_export_utils.R) · [`dissected_leaf_utils.R`](scripts/morphometrics/dissected_leaf_utils.R) · [`dissect_ontogeny_reaction_norm.R`](scripts/morphometrics/dissect_ontogeny_reaction_norm.R) · [`fourier_parallel_utils.R`](scripts/morphometrics/fourier_parallel_utils.R) |
| **Inputs & Speed Cache** | Tier A `extracted_leaves.contour_xy_json` and `data/ect/*_ect.npy`, plus SHA-256 derived cache [`step03_leaf_cache_utils.R`](scripts/morphometrics/step03_leaf_cache_utils.R) (`data/.pipeline_cache/leaf_efa_ect/`) |
| **SQLite & Visual Outputs** | Tier B [`leaf_efa_harmonics`](#tier-b-run-scoped-tables) (`211` cols), initial [`otu_morphometrics`](#tier-b-run-scoped-tables), `leaf_efa_harmonics.csv`, `leaf_efa_harmonics_individual.csv` · [`fig03a` to `fig03c`](#canonical-300-dpi-png-figure-suite) via [`step03_figures.R`](scripts/figures/step03_figures.R) and [`step03c_ontogeny_figures.R`](scripts/figures/step03c_ontogeny_figures.R) |

In Step 03, I transform discrete leaf outlines and masks into homologous continuous Fourier and topological coordinates across up to `64` CPU workers (`packera_mclapply()` with single-threaded BLAS/OpenMP inside forks). At first glance, Elliptic Fourier Analysis (EFA) and the Euler Characteristic Transform (ECT) look like competing mathematical schools, yet they complement one another directly: EFA captures smooth closed-outline variance across entire and crenate blades, whereas the polar ECT handles deep pinnatisect sinuses and multi-island compound blades without losing homology.

* **Upright-Locked EFA Phase Unwinding and Direct Harmonic Calibration:** Every intact closed contour passing `evaluate_step03_lm3_efa_qc()` and `efa_qc_pass == 1` retains vertex 1 at homologous `lamina_base` via `ensure_clockwise_keep_start_r()` and aligns horizontally (`Point 1 -> -X`, `Point 61 -> +X`) so reniform and cordate blades preserve true aspect ratios below `1.0`. Inside [`step03_phase_and_ect_utils.R`](scripts/morphometrics/step03_phase_and_ect_utils.R), `optimize_upright_efa_phase_r()` minimizes antisymmetric power $\sum_n (B_n^2 + C_n^2)$ over starting-point phase shifts strictly at fixed upright axis ($\psi = 0$, `A1 < 0`). That phase lock eliminates basal-landmark jitter without introducing `norm = TRUE` ellipse flips. `calibrate_harmonic_power_direct_r()` determines $H_{\text{opt}} \in [6, 24]$ directly across all harmonics, while individual rows keep raw antisymmetric coefficients (`B_n, C_n`) and OTU summaries retain strictly symmetric `A_n, D_n` harmonics ([Claude 2008](https://doi.org/10.1007/978-0-387-77789-4)):

$$\text{Power}_n = \frac{A_n^2 + B_n^2 + C_n^2 + D_n^2}{2}, \qquad \frac{\sum_{n=1}^{H_{\text{opt}}} \text{Power}_n}{\sum_{n=1}^{24} \text{Power}_n} \ge 0.99, \qquad \text{pct\_asymmetry} = \frac{\sum_{n=1}^{H_{\text{opt}}} (B_n^2 + C_n^2)}{\sum_{n=1}^{H_{\text{opt}}} (A_n^2 + B_n^2 + C_n^2 + D_n^2)}$$

* **Smooth Unified $32 \times 360$ Topological ECT and Rank-Truncated SVD:** [`step03_ect_traits_utils.R`](scripts/morphometrics/step03_ect_traits_utils.R) loads native `data/ect/*_ect.npy` tensors or evaluates `compute_smooth_unified_ect_r()` on a unified $[-1, 1]$ filtration grid with smooth sigmoid sublevel transitions ([Ayub et al. 2026](https://doi.org/10.64898/2026.04.13.718293)). After anchoring column 1 to the upright apex and reflecting columns to build the bilateral half-matrix $\mathbf{E}_{\text{sym}} = \frac{1}{2}(\mathbf{E} + \mathbf{E}_{\text{refl}})$ under signed log-modulus scaling $\operatorname{sign}(\mathbf{E}_{\text{sym}})\log(1 + |\mathbf{E}_{\text{sym}}|)$, `fit_and_project_otu_ect_pca()` aggregates one median vector per `(catalogNumber, plant_individual_id)` OTU, fits authority-weighted rank-truncated SVD (`ECT_PC1..ECT_PC8`; multi-island `non_jordan_mask` basal anchors stay admitted), and sign-locks `ECT_PC1` consistently to `-solidity` via `resolve_ect_pc1_sign_target_r()`.
* **Zone-Stratified MCD, `100%`-Retention Ontogenetic Reaction Norms, and Scale Gating:** Before OTU aggregation, `consolidate_fragmented_sheet_individuals()` merges isolated single-leaf fragments within `<= 35.0 mm` of a primary rosette. Inside [`dissect_ontogeny_reaction_norm.R`](scripts/morphometrics/dissect_ontogeny_reaction_norm.R), I invert `(leaf_zone, leaf_zone_confidence)` back into $s_{\text{dev}}$ and fit taxon-stratified quadratic trajectories $\bar{\mathbf{y}}(s) = \bar{\boldsymbol{\alpha}}_0 + \bar{\boldsymbol{\beta}}_0 s + \bar{\boldsymbol{\gamma}}_0 \cdot 4s(1 - s)$ followed by Empirical Bayes MoM/REML `BLUP` slopes gated strictly on multi-leaf shoots (`n >= 3` leaves and `ontogeny_s_span >= 0.30`). Pure basal rosettes (`s_min <= 0.35`) retain exact unweighted medians; basal-plus-transitional shoots homologize transitional leaves back to `s_ref = median(s_basal)`; and apical-only clippings (`s_min > 0.65`) route passively as `Cauline_Only_Fallback` (`authority_weight = 0.0`) while orthogonal `Cauline_PC1..3` and `Cauline_ECT_PC1..2` tracks quantify heteroblasty. Zone-stratified FastMCD screens leaf outliers separately in `Basal_` and `Cauline_` zones (`>= 25` leaves per zone, types immune), and uncalibrated sheets (`mp_estimated` / `tick_lattice_unboxed` / `uncalibrated`) mask every `*_mm` alongside `area_mm2` and `centroid_size` cleanly to `NA` while keeping dimensionless shape coordinates intact.

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step03_efa_morphospace.png" width="430" alt="Step 03 Elliptic Fourier morphospace with empirical quantile leaf silhouettes and harmonic power decay"><br><sub><b>Upright EFA morphospace &amp; harmonic calibration (<code>fig03a</code>).</b> 10,547 OTUs with empirical PC1 and PC2 leaf silhouettes, 50% core contours, double-ringed Type Controls, and H_opt = 15 power cutoff.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step03_ect_and_medoids.png" width="430" alt="Step 03 Topological ECT morphospace and native LeafMachine3 radial ECT medoids across 15 species"><br><sub><b>Topological ECT &amp; radial medoids (<code>fig03b</code>).</b> 10,604 OTUs ordered along basal ECT PC1 paired with native LeafMachine3 radial ECT medoid disks across all 15 Eastern NA species.</sub></td>
  </tr>
</table>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 4. Step 04: Dual-Stream Morphometrics, 7-Block MFA, OOF Ensembles, and Conformal OSR

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoints & Dual-Stream** | [`04_gmm_morphotools.R`](scripts/morphometrics/04_gmm_morphotools.R) · [`step04_dual_stream_utils.R`](scripts/morphometrics/step04_dual_stream_utils.R) · [`gmm_icl_bootstrap_utils.R`](scripts/morphometrics/gmm_icl_bootstrap_utils.R) |
| **Statistical Modules** | [`authority_weighting_utils.R`](scripts/morphometrics/authority_weighting_utils.R) (`auth_*.R`) · [`step04_batch_quarantine_utils.R`](scripts/morphometrics/step04_batch_quarantine_utils.R) · [`step04_hgb_student_t_bridge.py`](scripts/morphometrics/step04_hgb_student_t_bridge.py) · [`step04_student_t_gmm.py`](scripts/morphometrics/step04_student_t_gmm.py) · [`step04_student_t_weights_utils.R`](scripts/morphometrics/step04_student_t_weights_utils.R) · [`step04_conformal_osr_utils.R`](scripts/morphometrics/step04_conformal_osr_utils.R) · [`plasticity_mitigation_utils.R`](scripts/morphometrics/plasticity_mitigation_utils.R) · [`pub_ecoregion_manova_utils.R`](scripts/morphometrics/pub_ecoregion_manova_utils.R) |
| **SQLite & Visual Outputs** | Tier B [`otu_morphometrics`](#tier-b-run-scoped-tables) (`254` cols), `morphometric_flags.csv`, `morph_stream_a_hypotheses.csv`, `morph_cv_loio_benchmark.csv`, `allometry_pairwise_trajectories.csv`, `gmm_bayes_factors_summary.csv` · [`fig04a` to `fig04d`](#canonical-300-dpi-png-figure-suite) via [`step04_figures.R`](scripts/figures/step04_figures.R) |

Step 04 evaluates vegetative and multi-organ morphological boundaries without falling prey to institutional batch drift, allometric size confounding, in-sample classification leakage, or spatial clines masquerading as discrete mixture modes.

* **Pure Gold-Priority Baselines, Soft Student-$t$ Weights, and Homotypic Type Shrinkage:** Whenever a taxon holds at least `5` clean homotypic Type plus `Tier_1_Gold` vouchers (`min_type_gold_for_cap = 5`, with pure-Gold floor `min_gold_pure = 15`), active training baselines lock to homotypic Types and Gold anchors while projecting `Tier_2_Silver` and `Tier_3_Bronze` passively out-of-sample (rare Gold-poor taxa activate Silver and promoted Bronze fallbacks). Inside [`step04_student_t_weights_utils.R`](scripts/morphometrics/step04_student_t_weights_utils.R), I replace hard Gold anchor truncation with `uniroot`-calibrated Fisher-consistent Multivariate Student-$t$ scatter ($\nu = 5$) and continuous soft weights $w_i = \min(1, (\nu + p)/(\nu + d_i^2))$ while keeping homotypic types immune and quarantining extreme heterotypic types exceeding $\chi^2_{0.995, p}$ into `Passive_Heterotypic_Type_Audit`. Empirical Bayes determiner weights ([Dawid and Skene 1979](https://doi.org/10.2307/2346806); [Raykar et al. 2010](https://jmlr.org/papers/v11/raykar10a.html)) update multiplicatively from leave-one-out concordance, whereas taxon reference centers shrink toward homotypic type medoids and evaluate two-sample prediction-variance-corrected type distances:

$$\boldsymbol{\mu}_{\text{ref}, k} \leftarrow (1 - \gamma_k)\boldsymbol{\mu}_{\text{ref}, k} + \gamma_k \boldsymbol{\mu}_{\text{type}, k}, \quad \gamma_k = \min\!\left(0.35,\, \frac{2.5\,n_{\text{eff, type}, k}}{N_{\text{gs}, k} + 2.5\,n_{\text{eff, type}, k}}\right), \qquad D^2_{\text{type}, i} = \left(1 + \frac{1}{n_{\text{eff, type}, k}}\right)^{-1}(\mathbf{x}_i - \boldsymbol{\mu}_{\text{type}, k})^\top \mathbf{S}_{\text{reg}}^{-1}(\mathbf{x}_i - \boldsymbol{\mu}_{\text{type}, k})$$

* **Marginal `RRPP` Allometry, Institution Batch Quarantine, and 7-Block MFA:** Across ruler-calibrated anchors (`scale_tier == "verified_ruler"`), [`step04_trait_projection_utils.R`](scripts/morphometrics/step04_trait_projection_utils.R) fits marginal within-taxon [Klingenberg (2016)](https://doi.org/10.1007/s00427-016-0539-2) allometry (`RRPP::lm.rrpp`; [Collyer and Adams 2018](https://doi.org/10.1111/2041-210X.13029)) and native `RRPP::pairwise(..., test.type = "var")` morphological disparity. Common-slope residualization triggers strictly when within-taxon $R^2_{\text{within}} \ge r^2_{\text{thresh}}$, $p_{\text{within}} < 0.05$, and slopes stay homogeneous ($p_{\text{int}} > 0.05$). [`step04_batch_quarantine_utils.R`](scripts/morphometrics/step04_batch_quarantine_utils.R) quarantines retired or institutionally confounded traits (`phys_max_eta2 = 0.05`, `vis_post_eb_max_eta2 = 0.03`), imputes incomplete organ blocks via regularized iterative PCA ([Josse and Husson 2012](https://doi.org/10.1016/j.csda.2011.11.012)), and constructs an Escofier-Pagès 7-block Multiple Factor Analysis (MFA) morphospace paired with exact ECM Multivariate Student-$t$ mixtures ([Peel and McLachlan 2000](https://doi.org/10.1023/A:1008981510081); [`step04_student_t_gmm.py`](scripts/morphometrics/step04_student_t_gmm.py)).
* **Zero-Leakage OOF HGB + Shrinkage CDA Ensemble and Mondrian Conformal OSR:** [`step04_hgb_student_t_bridge.py`](scripts/morphometrics/step04_hgb_student_t_bridge.py) pairs native-`NaN` `HistGradientBoostingClassifier` models (trained with fold-internal Empirical Bayes visual centering and decoupled 5-fold spatial-block CV granting narrow endemics within-block splits) with deme-blocked Ledoit-Wolf shrinkage CDA (`0.65 * P_hgb + 0.35 * P_lda` after leave-one-fold-out temperature calibration), Leave-One-Institution-Group-Out (`LOIO`) benchmarking, and an OAS-regularized `FriedmanRDA` ([Friedman 1989](https://doi.org/10.1080/01621459.1989.10478752)) rare-taxon alert calibrated empirically to OOF $\text{FPR} \le 0.05$. Concurrently, [`step04_conformal_osr_utils.R`](scripts/morphometrics/step04_conformal_osr_utils.R) evaluates finite-sample Mondrian conformal open-set p-values (`open_set_novelty_p`; [Vovk et al. 2005](https://doi.org/10.1007/b106715)) strictly over non-SVD coordinate-invariant morphometric columns (`STEP04_OSR_NON_SVD_COLS`) paired with [Northcutt et al. (2021)](https://doi.org/10.1613/jair.1.12125) Confident Learning label-noise flags.
* **Dual-Stream Intraspecific Morphometrics (`Stream A` vs. `Stream B` + Spatial MSR Null):** Tandem PCA before clustering frequently discards low-variance traits that separate cryptic lineages ([Chang 1983](https://doi.org/10.2307/2347949)), whereas standard `i.i.d.` parametric bootstraps over-split smooth geographic clines. Inside [`step04_dual_stream_utils.R`](scripts/morphometrics/step04_dual_stream_utils.R), **Stream B** bypasses 6-PC MFA during `--intraspecific-mode`, pre-screens candidate organ traits by 1D Gaussian mixture bimodality ($\Delta\text{BIC}_{G=2\text{ vs }1}$) with five-block organ coverage before running bounded `clustvarsel` variable selection ([Scrucca and Raftery 2018](https://doi.org/10.18637/jss.v084.i01); `morph_stream_b_selected_vars`), and gates nested-covariance $\max(\Delta\text{ICL}_{K \ge 2})$ solutions with a `15 km` Gaussian Moran Spectral Field bootstrap LRT (`B = 199` seeded Besag-Clifford wave curtains matching empirical Moran power spectrum $\alpha_k$ and $\mathbf{\Sigma}_0$; [Wagner and Dray 2015](https://doi.org/10.1111/2041-210X.12407); `morph_stream_b_msr_boot_p`) plus regularized pairwise Fisher discriminant Hennig ridgeline merging. Independently, **Stream A** evaluates non-morphometric biological hypotheses (`biological_allopatry`, `cytotype_c1_c2`, `heterotypic_basionym`, `recognized_infraspecific` at `n >= 10`) via spatially blocked shrinkage CDA and `15 km` deme permutations (`morph_stream_a_hypotheses.csv`).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step04_dual_stream_gmm_cda.png" width="430" alt="Step 04 GMM 2DeltaBIC consensus, canonical discriminant morphospace, and OSR tail audit for the Packera dubia complex"><br><sub><b>GMM consensus, shrinkage CDA &amp; OSR audit (<code>fig04b</code>, <i>Packera dubia</i> complex).</b> Stepwise 2ΔBIC + Student-<i>t</i> consensus (A), deme-blocked CDA at 88.6% and HGB+RDA at 89.6% with double-ringed Type Controls (B), and Self-Mahalanobis <i>D</i><sup>2</sup> OSR tails (C and D).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step04_mfa_confusion_and_blocks.png" width="430" alt="Step 04 sibling-complex ordered OOF confusion matrix and 7-block multi-organ anatomical signal"><br><sub><b>Multi-organ OOF confusion &amp; block signal (<code>fig04d</code>, Eastern NA genus).</b> Spatial-block OOF HGB confusion across 4,320 individuals (A), Kruskal-Wallis η<sup>2</sup> across 8 anatomical blocks led by ECT Topology and EFA Outline (B), and Spatial-Block vs. LOIO recall with Rare-Taxon LR rescue (C).</sub></td>
  </tr>
</table>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 5. Step 05: Continental Rhizosphere Niche, Potts-MRF Ecotypes, Biological Allopatry, and Hopkins Phenology

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoint & Orchestrators** | [`05_multimodal_spatial_rf.R`](scripts/analysis/05_multimodal_spatial_rf.R) · [`step05_dual_stream_orchestrator.R`](scripts/analysis/step05_dual_stream_orchestrator.R) · [`step05_allopatry_barrier_test.R`](scripts/analysis/step05_allopatry_barrier_test.R) · [`step05_sdm_maxent.R`](scripts/analysis/step05_sdm_maxent.R) |
| **Niche & Edaphic Helpers** | [`step05_nunes_pearson_null.R`](scripts/analysis/step05_nunes_pearson_null.R) · [`step05_potts_mrf_em_utils.R`](scripts/analysis/step05_potts_mrf_em_utils.R) · [`step05_spatial_edaphic_mixture.R`](scripts/analysis/step05_spatial_edaphic_mixture.R) · [`step05_hypervolume_niche_utils.R`](scripts/analysis/step05_hypervolume_niche_utils.R) · [`step05_circular_hopkins_models.R`](scripts/analysis/step05_circular_hopkins_models.R) · [`step05_allochronic_pheno_utils.R`](scripts/analysis/step05_allochronic_pheno_utils.R) · [`step05_type_niche_utils.R`](scripts/analysis/step05_type_niche_utils.R) · [`step05_habitat_text_utils.R`](scripts/analysis/step05_habitat_text_utils.R) · [`edaphic_fine_grain_utils.R`](scripts/analysis/edaphic_fine_grain_utils.R) |
| **Independence Contract** | **100% independent of Step 04 morphometrics and Step 06 genomics** during niche modeling, `ecotype_regime` discovery, and SDM training (`Foliar_Morphology_IBE` reads Step 04 PCs strictly post-hoc) |
| **SQLite & Visual Outputs** | Tier A [`environmental_cache`](#tier-a-shared-canonical-tables) (`129`) + R-Tree; Tier B [`spatial_rf_predictions`](#tier-b-run-scoped-tables) (`74`), `sdm_*.tif` · [`fig05a` to `fig05d`](#canonical-300-dpi-png-figure-suite) via [`step05_figures.R`](scripts/figures/step05_figures.R), [`step05_sdm_figures.R`](scripts/figures/step05_sdm_figures.R), and [`step05d_substrate_figures.R`](scripts/figures/step05d_substrate_figures.R) |

Ecological divergence in *Packera* frequently operates across meters rather than kilometers, as shallow fibrous roots colonize Piedmont granitic flatrocks alongside diabase glades or ultramafic serpentine outcrops surrounded by deep mesic Ultisol forests. Step 05 fuses a wall-to-wall continental North American substrate stack (`CHELSA v2.1` climate, `0 to 15 cm` `SSURGO` + `SOLUS100` + `SoilGrids 2.0`, `250 m` global depth-to-bedrock, USGS `DS-425` surficial materials, `Macrostrat` lithology, `30 m` 3DEP topography, `10 km` `outcrop_ler_10km`, USGS `DS-801` geochemistry, and USFWS NWI wetlands; detailed in [External Data Sources](#external-biodiversity-pedological-and-cytotaxonomic-data-sources)) under strict [Marcer et al. (2022)](https://doi.org/10.1111/ecog.06025) coordinate-uncertainty gates.

* **Dual-Stream Ecological Inference (`Stream A` Nunes-Pearson vs. `Stream B` Potts-MRF):** Inside [`step05_dual_stream_orchestrator.R`](scripts/analysis/step05_dual_stream_orchestrator.R), **Stream A** tests non-ecological biological lineages (`Step06_Genomic_Clade`, `Biological_Allopatry_Barrier`, `Step04_Blind_Morphology`, and `Recognized_Infraspecific_Taxon` at `n >= 10`) via spatially autocorrelated background-null niche equivalence ([Nunes and Pearson 2017](https://doi.org/10.1111/jbi.12910); [`step05_nunes_pearson_null.R`](scripts/analysis/step05_nunes_pearson_null.R)) over real continental quadrature points (`na_bg_quadrature_v3.rds`). **Stream B** requires `>= 85%` finite coverage on uncertainty-disk training anchors and drops geographically censored partial-coverage rasters (`>= 5%` missing with Wilcoxon coordinate bias `p < 0.01`, keeping US-only `SOLUS100` on CONUS endemics while restricting transboundary US and Canada cohorts to pan-continental substrates), then pairs `clustvarsel` continuous substrate selection with a spatial Potts Markov Random Field Gaussian mixture ([Besag 1974](https://doi.org/10.1111/j.2517-6161.1974.tb00999.x); [`step05_potts_mrf_em_utils.R`](scripts/analysis/step05_potts_mrf_em_utils.R), [`step05_spatial_edaphic_mixture.R`](scripts/analysis/step05_spatial_edaphic_mixture.R)) gated against Nunes-Pearson nulls and Hubert-Arabie `stream_ab_ari`. Categorical polygons (`sgmc_lithology_class`) and zero-leakage Darwin Core `habitat_text_class` ([`step05_habitat_text_utils.R`](scripts/analysis/step05_habitat_text_utils.R)) never enter spatial predictors and remain strictly blind post-hoc corroborators.
* **Scale-Free Biological Allopatry Engine:** Inside [`step05_allopatry_barrier_test.R`](scripts/analysis/step05_allopatry_barrier_test.R), I replaced fixed kilometer gap cutoffs with three scale-free biological criteria on centroid-quarantined coordinates: (1) [Zahn (1971)](https://doi.org/10.1109/T-C.1971.223083) depth-2 local Minimum Spanning Tree inconsistency (`gap >= 15 km`, `zahn_ratio >= 2.5`), (2) [Phillips et al. (2009)](https://doi.org/10.1890/07-2153.1) congeneric *Packera* target-group absence on `10 km` SQLite demes ($p_{\text{TG}} < 0.05$, which separates true biological absence from botanical collecting holes), and (3) [Anderson, Gómez-Laverde, and Peterson (2002)](https://doi.org/10.1046/j.1466-822X.2002.00275.x) environmental suitability troughs across corridor quadrature cells (`is_verified_biological_allopatry`).
* **5D/6D Hypervolumes, Barve `M` Real-Raster Backgrounds, and `~3 km` Ensemble SDMs:** [`step05_hypervolume_niche_utils.R`](scripts/analysis/step05_hypervolume_niche_utils.R) evaluates native R 5D/6D kernel hypervolume overlap (`BC_5D`, `Sorensen_HV`, `p_equiv_5D`) paired with [Mammola and Cardoso (2020)](https://doi.org/10.1111/2041-210X.13424) niche replacement versus richness beta decomposition, whereas `sample_barve_accessible_background_m()` draws terrestrial background points directly from real cached GeoTIFFs across occupied EPA Level III ecoregions plus a `150 km` buffer ([Barve et al. 2011](https://doi.org/10.1016/j.ecolmodel.2011.02.011)). Spatial Block-CV Random Forests decouple `MEM1..MEM5` eigenfunctions from environmental importance, assign narrow endemics adaptive within-range sub-blocks, and pair with `ENMeval`-tuned inhomogeneous Poisson point-process (`IPP`) `maxnet` models ([`step05_sdm_maxent.R`](scripts/analysis/step05_sdm_maxent.R)) to build terrestrial-masked `~3 km` species and per-ecotype ensemble suitability surfaces ([Smith et al. 2019](https://doi.org/10.1016/j.tree.2018.10.012); [Chardon et al. 2020](https://doi.org/10.1111/ecog.04630)).
* **Anthesis-Weighted Circular Hopkins `M0..M4` Phenology:** [`step05_circular_hopkins_models.R`](scripts/analysis/step05_circular_hopkins_models.R) and [`step05_allochronic_pheno_utils.R`](scripts/analysis/step05_allochronic_pheno_utils.R) exclude predominantly fruiting sheets (`anthesis_dominance_weight < 0.20`), map flowering day-of-year onto the circle ($\theta_i = 2\pi \cdot \text{DOY}_i / 365.25$), screen uniform-phase nullity via Rayleigh tests, select among five von Mises models (`M0_Constant_Phase` through `M4_Vernal_Photoperiod_Thermal`) by `AICc`, wrap residuals strictly to $[-182.625, +182.625]$ days, and test sympatric allochronic bimodality via 1- vs. 2-component circular von Mises mixtures gated by a ridgeline saddle check (`tau_saddle < 0.80`, `boot_lrt_p < 0.05`, `allochronic_bimodality_delta_bic > 2.0`).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step05_sdm_and_boyce.png" width="430" alt="Step 05 terrestrial-masked EPSG:5070 MaxEnt and Spatial RF ensemble SDM with Boyce curve for Packera dubia"><br><sub><b>Ensemble SDMs &amp; Continuous Boyce calibration (<code>fig05c</code>, <i>Packera dubia</i>).</b> Terrestrial-masked EPSG:5070 MaxEnt and RF ensemble surfaces (A and B), marginal ecological response curves (C), Spatial-Block ROC and Boyce P/E (CBI = +0.984, D), and multi-taxon surfaces (E).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step05_substrate_and_geochem.png" width="430" alt="Step 05 geochemistry, SGMC bedrock fidelity, 0 to 15 cm soil texture ternary, and outcrop vs wetland niche"><br><sub><b>Geochemistry, bedrock &amp; hydro-edaphic niche (<code>fig05d</code>, Eastern NA genus).</b> USGS DS-801 Ca:Mg vs. Ni/Cr (A), SGMC bedrock fidelity matrix highlighting 91% serpentine fidelity in <i>P. serpenticola</i> (B), USDA 0 to 15 cm soil texture ternary (C), and outcrop vs. seepage specialization (D).</sub></td>
  </tr>
</table>

![Step 05 circular Hopkins flowering phenology across 3,625 verified anthesis vouchers](docs/readme_assets/step05_hopkins_phenology.png)

*Step 05 circular Hopkins flowering phenology (`fig05b_hopkins_circular_phenology.png`, N = 3,625 verified anthesis vouchers): empirical TopoClimate-Year baseline (+4.78 days per degree N, Panel A), Hopkins-adjusted circular rose clock (Panel B), and taxon-stratified flowering isolation residuals (ΔDOY, Panel C).*

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 6. Step 06: Dynamic 4-Tier Phylogenomics, Polyploid Dosages, and Contig-Split Coalescent Delimitation

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoints & Provisioning** | [`06_ingest_genetic_data.py`](scripts/data_prep/06_ingest_genetic_data.py) · [`06_genomic_phylogenomics.R`](scripts/analysis/06_genomic_phylogenomics.R) · [`download_public_packera_sequences.py`](scripts/data_prep/download_public_packera_sequences.py) · [`remap_nextrad_and_organellar.py`](scripts/data_prep/remap_nextrad_and_organellar.py) · [`skim_offtarget_organellar.py`](scripts/data_prep/skim_offtarget_organellar.py) |
| **Dual-Stream & Coalescent** | [`step06_public_cohort_ingestor.py`](scripts/data_prep/step06_public_cohort_ingestor.py) · [`step06_ploidy_hdplot_utils.py`](scripts/data_prep/step06_ploidy_hdplot_utils.py) · [`step06_rad_paraloss_homology.py`](scripts/data_prep/step06_rad_paraloss_homology.py) · [`step06_dual_stream_utils.R`](scripts/analysis/step06_dual_stream_utils.R) · [`step06_contig_split_gdi.py`](scripts/analysis/step06_contig_split_gdi.py) · [`step06_coalescent_delimitation.py`](scripts/analysis/step06_coalescent_delimitation.py) · [`step06_bidirectional_gdi_utils.py`](scripts/analysis/step06_bidirectional_gdi_utils.py) · [`step06_quartet_backbone_utils.R`](scripts/analysis/step06_quartet_backbone_utils.R) · [`step06_ld_and_triangulaR_utils.R`](scripts/analysis/step06_ld_and_triangulaR_utils.R) · [`step06_msr_mlpe_utils.R`](scripts/analysis/step06_msr_mlpe_utils.R) |
| **Independence Contract** | **100% independent of Step 04 morphometrics and Step 05 ecological niche modeling** prior to post-hoc spatial `MLPE`/`MSR` and partial RDA |
| **SQLite & Visual Outputs** | Tier A [`genomic_samples`](#tier-a-shared-canonical-tables) (`40`); Tier B [`genetic_lineage_assignments`](#tier-b-run-scoped-tables) (`35`), `genomic_tier_manifest.json`, `coalescent_gdi_stream_a.csv`, `coalescent_gdi_stream_b_oof.csv` · [`fig06a` to `fig06c`](#canonical-300-dpi-png-figure-suite) via [`step06_figures.R`](scripts/figures/step06_figures.R), [`step06_tier_figures.R`](scripts/figures/step06_tier_figures.R), and [`step06c_figures.R`](scripts/figures/step06c_figures.R) |

Step 06 resolves paleopolyploid paralogy ($x = 22, 23$ with $2x$ to $8x$ cytotypes) alongside reticulate hybridization and sparse taxon sampling without ever leaking herbarium labels or morphological priors into genotype dosages. Under `--genomic-tier auto`, [`step06_public_cohort_ingestor.py`](scripts/data_prep/step06_public_cohort_ingestor.py) automatically routes each cohort to the highest-resolution supported tier across `Tier_1_NextRAD_PopGen` ($\ge 3$ focal QC-passing nextRAD libraries), `Tier_2_Public_HybSeq` (genuine Dryad Hyb-Seq nuclear alignments paired with gene-tree `qCF` and `ASTRAL-Pro3` / `wASTRAL` backbones; [Moore-Pollard, Ellestad, and Mandel 2026](https://doi.org/10.1093/sysbio/syag041); [Zhang and Mirarab 2022](https://doi.org/10.1093/bioinformatics/btac620)), `Tier_3_Public_MultiLocus` (GenBank/BOLD plastid alongside nrITS and nuclear `waxy`), and `Tier_4_Cytology_Gap` (ranked ecoregion-stratified sequencing gap roadmap via [`step06_sampling_gap_utils.R`](scripts/analysis/step06_sampling_gap_utils.R)). A strict **Non-Mutating Public Tier Firewall** guarantees that public Tier 2 and Tier 3 rows record `G3_Public_HybSeq_NonMutating` or `G3_Public_Sanger_NonMutating` with `geno_predicted_taxon = NA` and never enter SQLite `genetic_lineage_assignments` as voucher-level DNA votes.

* **Outgroup Remapping, HDplot-Before-Ploidy, Beta-Binomial Cytotypes, and Unsupervised `polyRAD` Dosages:** [`remap_nextrad_and_organellar.py`](scripts/data_prep/remap_nextrad_and_organellar.py) remaps raw nextRAD FASTQ reads against `vcfref_packera.fasta` via `minimap2 -x sr` and `bcftools` into `packera_outgroup_remapped.vcf.gz` to recover genuine *Erechtites hieraciifolius* outgroup genotypes while keeping commercial vendor VCFs untouched. Inside [`step06_ploidy_hdplot_utils.py`](scripts/data_prep/step06_ploidy_hdplot_utils.py), McKinney `HDplot` paralog filtering runs strictly **before** ploidy inference (`nc_t >= 10` at $H \le 0.60$, `4 <= nc_t < 10` at $H < 0.80$, $|D| \le 4.0$) while rescuing `Compositae-ParaLoss-1272` single-copy orthologs up to $H \le 0.65$ via [`step06_rad_paraloss_homology.py`](scripts/data_prep/step06_rad_paraloss_homology.py) ([Moore-Pollard, Jones, and Mandel 2024](https://doi.org/10.1002/aps3.11568)). Replicate-pooled Beta-Binomial read-bias ($h$) and overdispersion ($\tau$) mixtures ([Gerard et al. 2018](https://doi.org/10.1534/genetics.118.301468)) infer `2x/3x/4x/6x` cytotypes under a stringent diploid baseline guard ($\Delta\text{BIC} \ge 25.0$), followed by strictly unsupervised `IteratePopStruct` SVD `polyRAD` posterior dosages ([Clark, Lipka, and Sacks 2019](https://doi.org/10.1534/g3.118.200913)).
* **LD Thinning, Thia `K - 1` Gower LORO DAPC, 6-Class Bayesian `triangulaR`, and `Dsuite`:** [`step06_ld_and_triangulaR_utils.R`](scripts/analysis/step06_ld_and_triangulaR_utils.R) enforces 1-SNP-per-RAD-contig LD thinning and collapses `M`/`P` technical replicates to biological individuals. Leave-One-Replicate-Out DAPC caps PCoA axes at $K - 1$ ([Thia 2023](https://doi.org/10.1111/1755-0998.13706)), projects held-out replicates strictly out-of-sample via Gower projection, applies `fineRADstructure` coancestry exclusivity for open-set novelty rejection (`Open_Set_Novel_Lineage`), selects ancestry-informative SNPs via `triangulaR`-style $\Delta p$ step-downs ([Wiens and Colella 2025](https://doi.org/10.1111/1755-0998.14039); [Wiens, DeCicco, and Colella 2025](https://doi.org/10.1038/s41437-025-00760-2)) to score 6 hybrid classes by Bayesian `AICc` posterior weight (`>= 0.90`, `delta_aicc_vs_pure >= 4.0`), and runs `Dsuite Dtrios + Fbranch` ([Malinsky, Matschiner, and Svardal 2021](https://doi.org/10.1111/1755-0998.13265)) alongside 16-quartet continuous-dosage `SNPs2CF` level-1 $\gamma$.
* **Bottleneck-Safe Reciprocal `gdi` and Dual-Stream Contig-Split Cross-Fitting:** On concatenated `PHYLIP`/`NEXUS` alignments retaining invariant sites and 4-state IUPAC heterozygotes ([`step06_coalescent_models.py`](scripts/analysis/step06_coalescent_models.py)), [`step06_bidirectional_gdi_utils.py`](scripts/analysis/step06_bidirectional_gdi_utils.py) bounds ancestral diversity by $\hat{\theta}_{\text{anc}} = \max(\frac{1}{2}(\hat{\theta}_A + \hat{\theta}_B), \max(\hat{\theta}_A, \hat{\theta}_B))$ (or converged `BPP A00` posteriors; [Flouri et al. 2018](https://doi.org/10.1093/molbev/msy147); [Kornai et al. 2024](https://doi.org/10.1093/sysbio/syae050)) and computes reciprocal locus-bootstrapped genealogical divergence indices ([Jackson et al. 2017](https://doi.org/10.1093/sysbio/syw117)):

$$\hat{\tau}_{\text{net}} = \max\!\left(0,\, \frac{d_{XY} - \hat{\theta}_{\text{anc}}}{2}\right), \qquad \widehat{gdi}_A = 1 - \exp\!\left(-\frac{2\,\hat{\tau}_{\text{net}}}{\max(10^{-4},\,\hat{\theta}_A)}\right), \qquad \widehat{gdi}_{\min} = \min(\widehat{gdi}_A,\, \widehat{gdi}_B)$$

  To eliminate double-dipping and IBD false splits inside [`step06_dual_stream_utils.R`](scripts/analysis/step06_dual_stream_utils.R) and [`step06_contig_split_gdi.py`](scripts/analysis/step06_contig_split_gdi.py), **Stream A** evaluates full-locus reciprocal $\widehat{gdi}$ strictly on non-genomic biological hypotheses (`coalescent_gdi_stream_a.csv`), whereas **Stream B** first gates any intraspecific `K >= 2` partition against continuous isolation-by-distance via [Clarke, Rothery, and Raybould (2002)](https://doi.org/10.1198/108571102320) `MLPE` $\Delta\text{AIC}_c \ge 2.0$ plus $B = 199$ Moran Spectral Randomization draws (`geno_stream_b_ibd_p < 0.05`, which collapses pure IBD clines to $K = 1$). Qualifying splits then partition contigs into odd versus even halves and require cross-half Hubert-Arabie `ARI >= 0.60` ([Hubert and Arabie 1985](https://doi.org/10.1007/BF01908075)) before evaluating out-of-fold $\widehat{gdi}$ strictly on the held-out contig half (`coalescent_gdi_stream_b_oof.csv`). Post-hoc spatial genomics pairs species-conditioned `MLPE` + `MSR` with `vegan::rda()` + `pcnm()` partial RDA ([Forester et al. 2018](https://doi.org/10.1111/mec.14584)) and length-stratified organellar/`ITS`/`waxy` 11-mer containment (`>= 0.80` / `>= 80` 11-mers; [`step06_organellar_homology_utils.R`](scripts/analysis/step06_organellar_homology_utils.R)).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step06_hybseq_pcoa_and_trees.png" width="430" alt="Step 06 Tier 2 Public Hyb-Seq PCoA, pruned ASTRAL nuclear backbone, mirrored plastome topology, and sister concordance"><br><sub><b>Dynamic Tier 2 Hyb-Seq phylogenomics (<code>fig06a</code>, <i>Packera aurea</i> complex).</b> Supermatrix PCoA (A), pruned ASTRAL nuclear backbone with LPP support (B), mirrored 111-taxon plastome topology (C), and multi-tree sister concordance (D).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step06_cophylogeny_and_cytology.png" width="430" alt="Step 06 Hyb-Seq locus recovery, cophylogeny coverage, multi-ASTRAL Jaccard stability, and CCDB/ICNA cytotype audit"><br><sub><b>Cophylogeny &amp; cytotaxonomic audit (<code>fig06c</code>, <i>Packera aurea</i> complex).</b> Site completeness vs. informative density (A), nuclear/plastome representation (B), multi-ASTRAL neighbor stability (C), and CCDB/ICNA sporophytic 2<i>n</i> ploidy series across 2x, 3x, 4x, and 6x cytotypes (D).</sub></td>
  </tr>
</table>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

### 7. Step 07: 5-Stage Integrative Synthesis, Symmetric 3-Modality Gate, Genomic Propagation, and Triage Dashboard

| Spec | Details and Links |
| :--- | :--- |
| **Entrypoints & Gate** | [`07_triage_dashboard_synthesis.R`](scripts/analysis/07_triage_dashboard_synthesis.R) · [`step07_lineage_diagnosability.R`](scripts/analysis/step07_lineage_diagnosability.R) · [`step07_dual_stream_gate_utils.R`](scripts/analysis/step07_dual_stream_gate_utils.R) · [`taxon_complex_discovery_utils.R`](scripts/analysis/taxon_complex_discovery_utils.R) |
| **Synthesis Modules** | [`step07_consensus_weights_utils.R`](scripts/analysis/step07_consensus_weights_utils.R) · [`step07_decision_stages_utils.R`](scripts/analysis/step07_decision_stages_utils.R) · [`step07_biogeo_hybrid_utils.R`](scripts/analysis/step07_biogeo_hybrid_utils.R) · [`step07_cluster_cohesion_utils.R`](scripts/analysis/step07_cluster_cohesion_utils.R) · [`step07_conformal_cline_utils.R`](scripts/analysis/step07_conformal_cline_utils.R) · [`step07_genomic_propagation.R`](scripts/analysis/step07_genomic_propagation.R) · [`step07_cytology_integration.R`](scripts/analysis/step07_cytology_integration.R) · [`step07_spatial_outlier_utils.R`](scripts/analysis/step07_spatial_outlier_utils.R) · [`step07_reports_html_utils.R`](scripts/analysis/step07_reports_html_utils.R) |
| **SQLite & Visual Outputs** | Tier B [`curation_triage`](#tier-b-run-scoped-tables) (`53`), [`taxon_complexes`](#tier-b-run-scoped-tables) (`24`), [`v_integrative_triage_master`](#master-view-and-curatorial-exports) (`576`), `triage_queue.csv`, `Triage_Dashboard_Interactive.html` · [`fig07a` to `fig07c`](#canonical-300-dpi-png-figure-suite), `Figure_Lineage_Diagnosability_*.png` |

Step 07 synthesizes every independent evidence stream through the `576`-column relational view `v_integrative_triage_master` (fetched via indexed `run_id` pushdown in [`db_r_step06_07_master.R`](scripts/core/db_r_step06_07_master.R)) so no single noisy modality carries unchecked veto power. Each active stream receives an out-of-fold Cohen's $\kappa_m$ reliability weight modulated by class-conditional precision ([`step07_consensus_weights_utils.R`](scripts/analysis/step07_consensus_weights_utils.R)):

$$w_{i,m} = w_m \cdot \bigl(0.5 + 0.5 \cdot \text{Precision}_m(\hat{y}_{i,m})\bigr)$$

Whenever genomic payloads are absent, `w_geno_simplex = 0` holds exact invariance across weights and calls. [`step07_spatial_outlier_utils.R`](scripts/analysis/step07_spatial_outlier_utils.R) applies species-adaptive `5xIQR`/`5xMAD` and Reverse Jackknife spatial outlier screening ([Zizka et al. 2019](https://doi.org/10.1111/2041-210X.13152)) with zero `Tier_1_Gold` exemption (verified types only remain exempt), whereas [`step07_cytology_integration.R`](scripts/analysis/step07_cytology_integration.R) restricts `voucher_ploidy_level` and `voucher_sporophytic_2n` strictly to empirical `C1_Direct_Cytovoucher` and `C2_Exsiccatae_Cytoduplicate` counts without promoting DNA-inferred cytotypes into chromosome tables.

* **Five-Stage Hierarchical Decision Matrix:** Before scoring, leafless sibling ramets inherit foliar measurements from conspecific ramets on the same `catalogNumber` sheet. **Rule A** locks homotypic types as immutable `Confirmed_Type_Control` anchors and routes cross-modally divergent heterotypic types to `Type_Synonymy_Candidate` (`CRITICAL`, with `resurrection_basionym` populated). **Stage 1 (`Misidentification_Reassign`)** enforces sympatric 95% Gold ellipsoid containment paired with Bayes-factor thresholds (`BF >= 15` Bronze / `>= 25` Silver standalone, or `>= 7.5` / `>= 12` corroborated) while protecting `Tier_1_Gold` annotations unless contradicted independently. **Stage 2 (`Hybrid_Introgressant`, disabled in `--intraspecific-mode`)** requires five joint contact-zone gates: `<= 15 km` clean non-centroid two-parent syntopy, overlapping Hopkins flowering (`<= 21 d`), Mahalanobis chord intermediacy ($t_{AB} \in [0.22, 0.78]$, bounded $d^2_{\perp}$), multi-organ corroboration, and contact-zone replication (`>= 2` admixed vouchers). **Stage 3 (`Putative_Cryptic_Species` / `Taxonomic_Resurrection_Candidate`)** requires `>= 5` exsiccatae-deduplicated gatherings across `>= 3` `10 km` demes and `>= 2` herbaria, exact `open_set_df` congener rejection, multimodal barrier congruence, regime-aware non-clinal step-shift confirmation ([`step07_conformal_cline_utils.R`](scripts/analysis/step07_conformal_cline_utils.R); [Chambers and Hillis 2020](https://doi.org/10.1093/sysbio/syz042); [Cadena and Zapata 2021](https://doi.org/10.1093/sysbio/syaa045)), and clearance of the coalescent oversplit block ($\widehat{gdi} \ge 0.20$), while [`edaphic_geochem_wetland_utils.R`](scripts/analysis/edaphic_geochem_wetland_utils.R) verifies `resurrection_basionym` against `taxon_backbone_profiles` so homotypic combinations clear cleanly. **Stage 4** partitions remaining structure into `Subspecies_Ecotype` versus `Ecophenotypic_Plasticity`.

| Taxonomic Status Call | Vegetative Morphometrics | Anthesis & Habit | Empirical Cytology ($2n$) | Step 06 Phylogenomics | Rhizosphere & Niche | Curatorial Action |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`Confirmed_Type_Control`** | Type centroid ($\boldsymbol{\mu}_{\text{type}}$); `is_typical_morphotype` | Concordant with type window | Reference cytotype | Type/paratype genomic profile | High *locus classicus* fidelity | Immutable nomenclatural anchor (`RESOLVED`) |
| **`Type_Synonymy_Candidate`** | Projects into congener ellipsoid ($P \ge 0.80$) | Overlaps congener window | Shared cytotype | Clusters with congener lineage | Overlaps congener niche | Evaluate formal taxonomic synonymy (`CRITICAL`) |
| **`Putative_Cryptic_Species`** | Discrete non-clinal cluster (`open_set_novelty_p < 0.05`) | Allochronic or habit shift | Disjoint `C1`/`C2` barrier | Monophyletic ($\widehat{gdi}_{\min} \ge 0.50$, $Q_{12} < 0.15$) | Edaphic or allopatric barrier | Evaluate species recognition or resurrection (`CRITICAL`) |
| **`Misidentification_Reassign`** | Inside sympatric congener 95% Gold ellipsoid + BF gate | Matches target congener | Matches target cytotype | Clusters with target congener | Matches target niche | Annotate and re-folder specimen (`HIGH`) |
| **`Hybrid_Introgressant`** | Chord intermediate ($t_{AB} \in [0.22, 0.78]$) + multi-organ | Co-flowering (`<= 21 d`) | Odd-ploid or intermediate | `triangulaR` F1/F2/BC1 ($Q_{12} \ge 0.45$) + $f_b$ | Sympatric contact zone (`<= 15 km`) | Annotate hybrid swarm / nothospecies (`HIGH`) |
| **`Subspecies_Ecotype`** | Partial shift or overlapping heteroploid cytotype series | Conserved or unimodal offset | Shared or overlapping ploidy | Shallow regional divergence | Specialized substrate (`D_edaph < D_clim`) | Evaluate infraspecific or ecotypic rank (`MEDIUM`) |
| **`Ecophenotypic_Plasticity`** | Unimodal ($K = 1$) or parallel slope | Concordant with given taxon | Identical cytotype | Panmictic or $\widehat{gdi} < 0.20$ oversplit block | Overlapping niche envelopes | Retain under polymorphic species (`LOW` / `RESOLVED`) |

* **Stage 06 Unified Symmetric Three-Modality Gate & Rank-Stratified Diagnosability Criteria:** Inside [`step07_dual_stream_gate_utils.R`](scripts/analysis/step07_dual_stream_gate_utils.R) and [`step07_lineage_diagnosability.R`](scripts/analysis/step07_lineage_diagnosability.R), every exploratory Stream B partition (`Ecotype_*`, `Morphotype_K*`, or `Geno_Cluster_*`) requires independent corroboration from a second modality (`>= 12.0` days for standalone active-anthesis phenology) or `Verified_Biological_Allopatry`; uncorroborated single-modality partitions stay $G = 1$ with explicit biological diagnoses (`Facultative_Edaphic_Breadth_or_Plasticity`, `Polymorphic_or_Plastic_Morphotype`, or `Neutral_Population_Structure_Pending_Phenotype`; [Sukumaran and Knowles 2017](https://doi.org/10.1073/pnas.1607921114)). Qualifying cross-modal lineages trigger confirmatory Stream A `gdi` and enter spatially blocked OOF shrinkage CDA under rank-stratified Mondrian Conformal ([Vovk et al. 2005](https://doi.org/10.1007/b106715); [Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)) and [Zapata and Jiménez (2012)](https://doi.org/10.1093/sysbio/sys048) tolerance gates: formal varietal rank requires Mondrian singleton separation `>= 0.60` at $\alpha = 0.20$ (`80%` class coverage) OR disjoint $(\beta = 0.50, \gamma = 0.95)$ tolerance cores (`>= 0.50` singleton floor at $\alpha = 0.20$) alongside `morph_deme_perm_p < 0.05` and regime-aware non-clinal step clearance (capping Regime A ANCOVA to linear covariates when minority groups have `< 40` sheets or `< 15` demes), whereas species rank strictly requires `>= 0.85` singleton separation at $\alpha = 0.10$ (`90%` class coverage) OR disjoint $(\beta = 0.75, \gamma = 0.95)$ tolerance ellipsoids (`>= 0.70` floor at $\alpha = 0.10$) plus reproductive isolation.
* **Four-Tier Unsequenced Genomic Propagation and Leiden/Ward.D2 Complex Discovery:** Whenever empirical `G1`/`G2` sequences exist, [`step07_genomic_propagation.R`](scripts/analysis/step07_genomic_propagation.R) and [`step07_deme_propagation_utils.R`](scripts/analysis/step07_deme_propagation_utils.R) bridge genomic certainty strictly through four gated tiers without blind label copying: (1) `G1_Exsiccatae_Isoduplicate` (`0.95` scale, where types and mixed gatherings exceeding $D^2 > \chi^2_{0.99, p}$ are vetoed), (2) `G2_Conditional_Deme_Hull` (`<= 2.0 km` under matched `is_azonal_lithology`, 95% Mahalanobis hull, Hopkins window, and micro-sympatry guard $D^2_{\text{alt}} - D^2_{\text{deme}} \ge 4.0$, excluded from active Stage 1 genomic votes), (3) `Tier_0` (`weight = 4.0`) anchor calibration evicting DNA-contradicted determinations (`>= 0.85`) and invoking `Sensu_Lato_DNA_Required` abstention (`tier0_abstention_flag = 1`) whenever `LOPO-CV` classes overlap, and (4) `cluster_propagated_gdi` governance restricted to empirical NextRAD clusters within `<= 75 km` and matching ecoregion with concordant ploidy. Simultaneously, [`taxon_complex_discovery_utils.R`](scripts/analysis/taxon_complex_discovery_utils.R) combines morphological, smooth-edaphic, active-anthesis phenological, and optional 4th-stream phylogenetic affinities into Leiden modularity and Ward.D2 species complexes (`fig07b_taxon_complex_delimitation_network.png`).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step07_integrative_synthesis.png" width="430" alt="Step 07 integrative species delimitation synthesis plate fig07a for Packera dubia focus"><br><sub><b>Five-stage integrative synthesis (<code>fig07a</code>, <i>Packera dubia</i> focus).</b> Per-species morphospace with double-ringed types (A), EPSG:5070 distribution and DNA anchor halos (B), hierarchical 5-stage outcomes (C), and OOF κ-weighted Wettstein concordance grid (D).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step07_triage_dashboard.png" width="430" alt="Offline HTML curatorial triage dashboard Triage_Dashboard_Interactive.html"><br><sub><b>Offline curatorial bench viewer (<code>Triage_Dashboard_Interactive.html</code>).</b> Real-time KPI priority cards, inline 300-DPI plate modal previews, instant search/filtering across 866 <i>Packera dubia</i> vouchers, and one-click filtered CSV export.</sub></td>
  </tr>
</table>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Multi-Stage Campaigns, FSUS Keys, and Cross-Genus Adaptation

### Monograph and Focal Species-Complex Campaigns

Single-run triage resolves immediate misidentifications, whereas a complete revisionary monograph requires isolating interspecific cleanup from intraspecific delimitation and spatially thinned sensitivity audits. I built two hierarchical campaign orchestrators that share immutable Tier A caches inside `data/plantmatics.sqlite` while persisting checkpointed manifests and Warm-R socket pools across every nested run:

* **Six-Stage Focal Species-Complex Orchestrator ([`resolve_packera_dubia_complex.sh`](resolve_packera_dubia_complex.sh) -> [`resolve_focal_species_complex.py`](scripts/pipeline/resolve_focal_species_complex.py)):** Executes six ordered stages inside `runs/<prefix>_YYYYMMDD_HHMMSS/` (tracked by `runs/latest_<epithet>` and `focal_complex_run_manifest.json`): `01_eastern_discovery` (genus-wide baseline), `02_complex_triage` (focal taxon plus high-affinity Leiden neighbors), `03_intraspecific_clean` (purified intraspecific morphotype and ecotype discovery), `04_spatial_thin_field_audit` (`15 km` habitat-stratified Gold plus Silver thinning), `05_monographer_gold_audit` (`15 km` strict `Tier_1_Gold`, Types, and `G1` DNA anchors), and `06_lineage_diagnosability` (Unified Symmetric 3-Modality Gate, OOF shrinkage CDA, and `Figure_Lineage_Diagnosability_<Focal_Taxon>.png`).
* **Hierarchical Eastern North American Monograph Orchestrator ([`resolve_eastern_na_packera.sh`](resolve_eastern_na_packera.sh) -> [`resolve_eastern_na_packera.py`](scripts/pipeline/resolve_eastern_na_packera.py)):** Runs Phase A (`00_genus_wide/{01_raw_discovery,02_purified_genus,03_gold_thin_audit}`), Phase B (two-wave misidentification-reassignment ledger via [`step07_monograph_reassignment_utils.py`](scripts/pipeline/step07_monograph_reassignment_utils.py) and LPT-scheduled concurrent `--species-jobs` sweeps across every dynamically discovered accepted binomial), and Phase C compilation joining Stage 6A and Stage 6B varietal verdicts via [`step07_monograph_verdict_utils.py`](scripts/pipeline/step07_monograph_verdict_utils.py) to export the `35`-column `Eastern_NA_Packera_Master_Synthesis.csv`, `Eastern_NA_Packera_Monograph_Report.md`, `Eastern_NA_Packera_FSUS_Key.md`, `Eastern_NA_Historical_Infraspecific_Audit.csv`, `Eastern_NA_Genomic_Sampling_Roadmap.csv` ([`step07_monograph_gap_roadmap.py`](scripts/pipeline/step07_monograph_gap_roadmap.py)), and 300-DPI `Figure_Monograph_Eastern_NA_Synthesis.png` ([`monograph_eastern_na_synthesis_fig.py`](scripts/figures/monograph_eastern_na_synthesis_fig.py)).

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/campaign_monograph_synthesis.png" width="430" alt="Phase C Eastern North American Packera Monograph Master Synthesis Plate across 15 accepted species"><br><sub><b>Phase C Monograph Master Plate (<code>Figure_Monograph_Eastern_NA_Synthesis.png</code>).</b> EPSG:5070 species richness hex map (n = 5,727 mapped sheets, A), 15-species delimitation scorecard (B), and 14-trait standardized multi-organ diagnostic matrix (C; 5 SERNEC sensitive localities redacted).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/campaign_complex_network.png" width="430" alt="Step 07 unsupervised Leiden and Ward.D2 taxon-complex delimitation network across Eastern North American Packera"><br><sub><b>Multimodal taxon-complex network (<code>fig07b</code>, Eastern NA genus).</b> Ward.D2 clustered multimodal affinity heatmap <i>W<sub>ij</sub></i> delimiting 9 species complexes (A) paired with the Leiden modularity MDS topology (B).</sub></td>
  </tr>
</table>

### Putative Novel Taxa Consensus and Stage 6B Historical Resurrection

* **Zero-Drop Putative Novel Taxa Consensus ([`evaluate_packera_sp_nov.sh`](evaluate_packera_sp_nov.sh) -> [`evaluate_novel_taxa.py`](scripts/pipeline/evaluate_novel_taxa.py)):** Evaluates staged `Packera sp. nov.` / `Putative_Novel_Query` sheets against a purified genus reference run (`00_genus_wide/02_purified_genus`) with zero voucher drops across leafless, unsequenced, sterile, or un-georeferenced accessions. Explicit opt-in `novel_entity_id` groups ([`step01_novel_entity_utils.py`](scripts/core/step01_novel_entity_utils.py)) enter per-entity Step 06 coalescent divergence diagnostics and 5-stream dynamic-denominator Integration-by-Congruence adjudication ([`step07_novel_entity_consensus.R`](scripts/analysis/step07_novel_entity_consensus.R), [`step07_novel_entity_niche_utils.R`](scripts/analysis/step07_novel_entity_niche_utils.R), [`step07_novel_morph_size_utils.R`](scripts/analysis/step07_novel_morph_size_utils.R)). Outputs write to `Novel_Taxa_Consensus_Summary.csv` paired with `Novel_Taxa_Evaluation_Report.md` plus local 300-DPI `Figure_Novel_Taxa_Consensus_Evaluation.png` (kept local under `runs/` ahead of peer-reviewed publication so provisional localities stay protected).
* **Stage 6B Historical Infraspecific and Heterotypic Resurrection ([`step07_historical_infraspecific_audit.R`](scripts/analysis/step07_historical_infraspecific_audit.R)):** Evaluates currently recognized varieties alongside subspecies and lumped heterotypic basionyms ([`build_historical_infraspecific_registry.py`](scripts/data_prep/build_historical_infraspecific_registry.py), [`harvest_historical_infraspecific_types.py`](scripts/data_prep/harvest_historical_infraspecific_types.py)) via quota-balanced 5-organ-block feature selection, equal-prior Platt-calibrated OOF shrinkage CDA, rank-stratified Mondrian conformal singleton separation ($\alpha = 0.20$ varieties vs. $\alpha = 0.10$ species), Zapata-Jiménez $(\beta = 0.50 / 0.75, \gamma = 0.95)$ tolerance regions, `<= 2.5 km` uncertainty-disk edaphic screening, `>= 7.0` day corroborative active-anthesis flowering offsets (`pheno_deme_perm_q < 0.05`), and symmetric rank-promotion versus rank-demotion evidentiary burdens (`Retain_Recognized_Variety`, `Elevate_to_Distinct_Species`, `Resurrect_as_Valid_Variety`, `Resurrect_as_Distinct_Species`, `Reduce_to_Synonymy`, `Retain_in_Synonymy`, `Retain_Recognized_Variety_Pending_Evidence`, or `Data_Deficient_*`), and renders `Figure_Infraspecific_Resurrection_<Focal_Taxon>.png`.

### Automated Weakley FSUS Dichotomous Keys

During Phase C monograph synthesis, [`fsus_dichotomous_key_engine.py`](scripts/analysis/fsus_dichotomous_key_engine.py) paired with [`fsus_taxon_profiler.py`](scripts/analysis/fsus_taxon_profiler.py), [`fsus_botanical_priors.py`](scripts/analysis/fsus_botanical_priors.py), [`fsus_nomenclature_geo.py`](scripts/analysis/fsus_nomenclature_geo.py), and [`fsus_key_formatter.py`](scripts/analysis/fsus_key_formatter.py) generates indented field-usable dichotomous keys and ICN taxon accounts styled after Weakley's *Flora of the Southeastern United States* (FSUS; Weakley 2026). Every quantitative trait reports calibrated `(10th-)25th to 75th(-90th)` percentiles measured strictly from authoritative Gold, Silver, and Type vouchers alongside `0 to 15 cm` rhizosphere pH, physiographic provinces, states, and flowering months (`Eastern_NA_Packera_FSUS_Key.md`). Below is an excerpt of the opening accepted-species couplets (`1` to `5`) produced automatically from the Eastern North American monograph run:

```text
1  Winter annual (rarely biennial) from shallow fibrous roots, lacking a perennial caudex, rhizomes, or stolons;
   basal and mid-cauline leaf blades deeply lyrate-pinnatifid nearly to the midrib; basal blades (18-)31-64(-82) mm
   long, (10-)15-29(-36) mm wide, (1.4-)1.9-2.8(-3.1)x as long as wide; basal lateral lobes (0-)1-5(-7)
   [alluvial floodplain forests, cypress-tupelo swamps, and wet bottomlands (soil pH 5.2-6.0); (Mar-)Apr-May]
   ... Packera glabella (Poir.) C. Jeffrey

1  Plants perennial from an erect or ascending caudex, rhizome, or creeping stolons; stems firm, solid or narrowly
   pithy; basal leaf blades unlobed to 2-3-pinnatisect, cauline leaves progressively to strongly reduced upward.
  2  Basal and lower cauline leaf blades 2-3-pinnatisect into crowded linear to filiform segments 0.5-2.0 mm wide;
     basal blades (16-)19-30(-79) mm long, (9-)12-22(-47) mm wide; mid-cauline blades 68-164 mm long
     [high-elevation granitic domes and gneissic flatrocks of the southern Blue Ridge Escarpment (soil pH 5.2-5.4);
     Pd, Mt: VA, NC, SC, GA; May-Jun] ... Packera millefolium (Torr. & A. Gray) W.A. Weber & Á. Löve
  2  Basal leaf blades unlobed (entire, crenate, or serrate) or 1-2-pinnatifid into broader segments >= 2.5 mm wide.
    3  Basal leaf blades deeply 1-2-pinnatisect into oblong-lanceolate toothed segments 2-6 mm wide; corymbs 4.2 cm
       across; heads 32 per corymb [stabilized hybrid derivative of P. anonyma x P. millefolium; NC, SC; May]
       ... Packera ×memmingeri (Britton ex Small) Weakley
    3  Basal leaf blades unlobed or bearing only 1-3 pairs of shallow basal lateral lobes ... [couplets 4 to 22]
```

### Adapting Plantmatics to Another Plant Genus

Although North American *Packera* forms our flagship monograph validation system, Plantmatics resolves its taxonomic scope dynamically across Python paired with R and SQLite. To apply the full seven-stage workflow to another vascular plant genus:

1. **Configure Taxonomic Scope (`config/config.yaml`):** Update `taxa.target_genus`, `taxa.target_family`, `taxa.synonym_genera`, `taxa.eastern_resident_whitelist` (or switch `--geographic-scope north_america` / `global`), and `taxa.focal_species`. Dynamic helpers [`resolve_target_genus()`](scripts/core/config_resolvers.py) and `resolve_target_family()` propagate the active taxon across GBIF/iDigBio pagination, CoL WCVP `2232` synonymy, USDA PLANTS ranges, ENA `tax_tree()` genomic queries, and `CCDB` chromosome lookups.
2. **Update Monographer Authority Lists:** Register post-1960 specialist determiners for your target family inside [`scripts/core/step01_determiner_surnames.py`](scripts/core/step01_determiner_surnames.py) and regional flora workers for `Tier_2_Silver` stratification so active anchor baselines isolate authoritative sheets cleanly.
3. **Check Organ and Climate Priors:** Review default Step 02 leaf-zone heuristics (`classify_leaf_zone_anatomical()` is tuned for herbaceous rosette-to-cauline shoots; woody trees without basal rosettes can run with leaf-level EFA/ECT and physical traits directly) and verify regional substrate layers (outside CONUS, `CHELSA v2.1`, `SoilGrids 2.0`, `250 m` global depth-to-bedrock, and `Macrostrat` provide seamless continental coverage).
4. **Keep Vanilla `LeafMachine3` Weights First:** Start Step 02 with William N. Weaver's untouched Hugging Face `LeafMachine3` checkpoints, then run [`audit_morphological_traits.py`](scripts/vision/audit_morphological_traits.py) to evaluate Gate 1 to Gate 4 trait repeatability before deciding whether genus-specific drop-in ONNX fine-tuning is needed.

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## External Biodiversity, Pedological, and Cytotaxonomic Data Sources

### Coordinate-Uncertainty Gates and Rhizosphere Formulas

To prevent coarse historical town or county-centroid localities from contaminating `10 to 100 m` soil and outcrop models ([Marcer et al. 2022](https://doi.org/10.1111/ecog.06025)), Step 01 and Step 05 enforce tiered horizontal uncertainty gates before any raster value enters `environmental_cache` or `spatial_rf_predictions`:

* **Micro-Scale Tier (`<= 1000 m`):** Gates `30 m` 3DEP microtopography (`topo_tpi_30m`, McCune-Keon `topo_hli_30m`, Beven-Kirkby D8 `topo_twi_30m`) and smooth `90 m` decay `wetland_seepage_index` (`NA_real_` above `1000 m` or when uncertainty is missing), whereas `elevation_m`, `topo_slope_deg`, `topo_tri_500m`, and `topo_elev_range_500m` remain active across valid georeferenced records.
* **Point Rhizosphere Tier (`<= 2000 m`):** Gates direct point extractions from `10 to 30 m` SSURGO (`30 to 50 m` focal tolerance), `100 m` SOLUS100, `250 m` SoilGrids `2.0`, and USGS SGMC bedrock polygons (`is_edaphic_eligible_coord = 1`), with continuous down-weighting toward `2000 m`.
* **Buffered Outcrop Extremes (`<= 5000 m`):** Computes sub-grid extreme quantiles (`ph_q10_buffer`, `ph_q90_buffer`, `max_cfvo_buffer_pct`) over `[100, 1000] m` radii while capping `min_bedrock_depth_buffer_cm` strictly at `[100, 300] m` from SOLUS100 `anylithicdpt_cm_p.tif`.
* **Macro-Climate and Type Controls (`<= 10000 m` / `<= 50000 m`):** General macro-climatic rasters (`CHELSA v2.1` primary, `WorldClim v2.1` fallback) and `is_fine_edaphic_type_or_anchor_eligible()` cap at `<= 10000 m` with `!is_centroid_or_inst_coord` across both types and non-types (`Passive_Type_Uncertain_Coord` protects fine edaphic training), whereas non-rooftop historical types remain macro-climatically eligible up to `<= 50000 m` paired with a `150 km` / same-ecoregion Gold neighbor fallback for *locus classicus* controls.

Because fibrous *Packera* rhizomes root strictly within the upper `15 cm` of mineral soil without deep taproots, every multi-depth soil layer integrates via trapezoidal horizon weights alongside closed-simplex Isometric Log-Ratio (`ILR`) texture coordinates ([Egozcue et al. 2003](https://doi.org/10.1023/A:1023818214614)) and smooth continuous habitat indices identical across point observations and regional SDM raster stacks:

$$X_{0\text{ to }15\text{ cm}} = \frac{5 \cdot X_{0\text{ to }5\text{ cm}} + 10 \cdot X_{5\text{ to }15\text{ cm}}}{15}, \qquad \text{ilr\_texture\_1} = \sqrt{\frac{2}{3}}\ln\!\left(\frac{\text{sand}}{\sqrt{\text{silt}\cdot\text{clay}}}\right), \qquad \text{ilr\_texture\_2} = \sqrt{\frac{1}{2}}\ln\!\left(\frac{\text{silt}}{\text{clay}}\right)$$

$$\text{lithic\_outcrop\_index} = 0.80 \cdot \operatorname{clamp}_{[0,1]}\!\left(1 - \frac{\ln(1 + \max(\text{bd\_cm}, 0))}{\ln(201)}\right) + 0.20 \cdot \frac{\ln(1 + \max(\text{cfvo\_pct}, 0))}{\ln(101)}$$

$$\text{wetland\_seepage\_index} = 0.70 \cdot c_{\text{sys}}\exp\!\left(-\frac{d_{\text{NWI}}}{90}\right) + 0.30 \cdot \text{twi\_norm}, \qquad c_{\text{sys}} = \begin{cases} 1.00 & \text{if } \text{NWI} \in \{\text{PEM}, \text{PFO}, \text{PSS}\} \\ 0.45 & \text{otherwise} \end{cases}$$

### Eleven-Domain Geospatial and Biological Cache Matrix

| Domain | Source / Layer | Native Resolution | Uncertainty Gate | Local Cache Path |
| :--- | :--- | :--- | :--- | :--- |
| **Occurrences & Scans** | GBIF `StillImage`, iDigBio & SERNEC DwC-A | Point + uncertainty (`m`) | Retained (`is_sensitive_locality` + centroid quarantine) | `data/raw_vouchers/*.webp` |
| **Taxonomy & Ranges** | CoL WCVP `2232`, BHL API v3, NatureServe & USDA PLANTS | Taxon / US County / State-Prov | Audit tag (`50 km` buffer + NatureServe `S`-rank fallback) | `data/taxonomy/` & SQLite |
| **Ecoregions** | US EPA Level III & Level IV Ecoregions ([Omernik and Griffith 2014](https://doi.org/10.1007/s00267-014-0364-1)) | Vector polygons | Point-in-polygon ($\ge 95\%$ county fallback) | `data/environmental/epa_ecoregions_l3/` |
| **Pedology (Map Units)** | USDA-NRCS SSURGO via REST SDA (`CC0 1.0`) | `10 to 30 m` (`30 to 50 m` focal) | `<= 2000 m` point (`<= 10000 m` anchor cap) | `data/environmental/ssurgo_cache/` |
| **Soil & Lithic Grids** | USDA-NRCS SOLUS100 (`19` COGs; [Nauman et al. 2024](https://doi.org/10.15482/USDA.ADC/25033856)) + SoilGrids `2.0` ([Poggio et al. 2021](https://doi.org/10.5194/soil-7-217-2021)) + Global `250 m` DTB ([Shangguan et al. 2017](https://doi.org/10.1002/2016MS000686)) | `100 m` / `250 m` | `<= 2000 m` point (`<= 5000 m` buffered) | `data/environmental/solus_100m/` & `soil_world/` |
| **Surficial & Lithology** | USGS SGMC ([Horton et al. 2017](https://doi.org/10.5066/F7WH2N65)), USGS `DS-425` ([Soller et al. 2009](https://doi.org/10.3133/ds425)) & Macrostrat ([Peters et al. 2018](https://doi.org/10.1029/2018GC007467)) | Vector `.gpkg` & continental polygons | `<= 2000 m` point (`<= 5000 m` buffered) | `data/environmental/sgmc/` |
| **Soil Geochemistry** | USGS Data Series `DS-801` ([Smith et al. 2013](https://doi.org/10.3133/ds801); Ca:Mg, Ni/Cr, Carbonate C) | A-horizon 3D-chord IDW (`10 km` cap) | Audit-only (`<= 2000 m` point; excluded from `X_env`) | `data/environmental/usgs_ds801_soils.csv` |
| **Wetlands & Moisture** | USFWS National Wetlands Inventory (`NWI`) & USACE `NWPL` (Lichvar et al. 2016) | Vector polygons & regional list | `<= 1000 m` `wetland_seepage_index` / Taxon fidelity | `data/environmental/nwi_point_cache.jsonl` |
| **Micro-Topography** | USGS 3DEP / AWS Skadi DEM (Slope, TPI `30/100/1000 m`, HLI, D8 TWI, `500 m` TRI & relief) | `~30 m` ($1^\circ \times 1^\circ$ cohort tiles) | `<= 1000 m` (TPI/HLI/TWI); valid coord (elev/slope/TRI) | `data/environmental/dem_3dep_30m/` |
| **Macro-Climate** | `CHELSA v2.1` primary ([Karger et al. 2021](https://doi.org/10.16904/envidat.228)) & `WorldClim v2.1` fallback ([Fick and Hijmans 2017](https://doi.org/10.1002/joc.5086)) | `30 arcsec` (`~1 km`, `[-168, -50, 14, 72]`) | `<= 10000 m` (`<= 50000 m` non-rooftop types) | `data/environmental/climate_chelsa_1km/` |
| **Cytotaxonomy** | Chromosome Counts Database (`CCDB`), NBDC `ICNA` & FNA Vol. 20 | Voucher & literature count | Empirical `C1`/`C2` voucher vs. `C3`/`C4` taxon prior | `data/cytology/` |

### SOLUS100 Divisors, SGMC Lithology Taxonomy, and Cache Repair

Before Step 05 begins, [`download_environmental_layers.py`](scripts/data_prep/download_environmental_layers.py) and [`download_geochem_wetland_layers.py`](scripts/data_prep/download_geochem_wetland_layers.py) automatically verify and stream missing rasters atomically (unless `--skip-env-download` or `--demo` is set), whereas [`repair_environmental_cache.py`](scripts/data_prep/repair_environmental_cache.py) reconciles SQLite `environmental_cache` offline. Partial `30 m` `POLARIS` overrides remain retired (`polaris_*_30m` set to `NULL` so `fine_bedrock_depth_cm` coalesces cleanly along `SSURGO -> SOLUS100 anylithicdpt_cm_p.tif -> NULL`).

| SOLUS100 Property Group | Cached Cloud-Optimized GeoTIFFs (`19` Total) | Raw Divisor | Units | Harmonized Column |
| :--- | :--- | :---: | :---: | :--- |
| **Lithic Contact Depth** | `anylithicdpt_cm_p.tif` | `1` | `cm` | `solus_resdept_cm`, `fine_bedrock_depth_cm` |
| **Coarse Rock Fragments** | `fragvol_0_cm_p.tif`, `fragvol_5_cm_p.tif`, `fragvol_15_cm_p.tif` | `1` | `% vol` | `solus_fragvol_pct`, `fine_cfvo_pct` |
| **Soil Reaction ($\text{pH}$)** | `ph1to1h2o_0_cm_p.tif`, `ph1to1h2o_5_cm_p.tif`, `ph1to1h2o_15_cm_p.tif` | `100` | `1:1 H2O pH` | `fine_soil_ph` |
| **Sand / Clay / Silt** | `{sandtotal,claytotal,silttotal}_{0,5,15}_cm_p.tif` | `1` | `% wt` | `fine_soil_sand`, `fine_soil_clay`, `soil_silt_pct` |
| **Cation Exchange Capacity** | `cec7_0_cm_p.tif`, `cec7_5_cm_p.tif`, `cec7_15_cm_p.tif` | `10` | `cmol+/kg` | `solus_cec`, `fine_soil_cec` |

USGS SGMC bedrock polygons map into six harmonized classes (`sgmc_lithology_class`): three azonal substrates (`is_azonal_lithology = 1`: `Ultramafic_Serpentine`, `Mafic_Igneous_Metamorphic`, and `Carbonate_Calcareous`) alongside three zonal substrates (`is_azonal_lithology = 0`: `Felsic_Granitic_Gneiss`, `Siliciclastic_Consolidated`, and `Unconsolidated_Sedimentary`). Before collinearity pruning (`max(|r_Pearson|, |r_Spearman|) <= 0.70`, `VIF <= 5.0`), `screen_edaphic_point_mass_columns()` drops generic censored columns above `25%` ties while exempting the `10` key azonal substrates inside `AZONAL_POINT_MASS_EXEMPT_COLS` whenever `sd_v > 1e-8` and `tie_f <= 0.96`.

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Relational SQLite WAL Schema (`20261127`)

### Cross-Language Keys, Working-Frame Unscaling, and Demo Isolation

All Python ([`scripts/core/db_schema.py`](scripts/core/db_schema.py), [`scripts/core/db.py`](scripts/core/db.py)) and R ([`scripts/core/db_utils.R`](scripts/core/db_utils.R)) stages transact against a central SQLite Write-Ahead Logging store (`data/plantmatics.sqlite`, `PLANTMATICS_SCHEMA_USER_VERSION = 20261127`, aliased as `PACKERA_SCHEMA_USER_VERSION`) with automatic zero-loss atomic rename migration from legacy `data/packera_pipeline.sqlite` and environment overrides (`PLANTMATICS_DB_PATH`, `PLANTMATICS_RUN_DIR`, `PLANTMATICS_GENOMICS_DIR`, `PLANTMATICS_CYTOLOGY_DIR`, `PLANTMATICS_TAXONOMY_DIR`). Every stage enforces three invariants:

1. **Composite Individual Key `(run_id, catalogNumber, plant_individual_id)`:** A single herbarium sheet frequently holds multiple DBSCAN individuals (`plant_individual_id = 1, 2, ...`, or `0` fallback). Every join across Steps 02 to 07 keys on `(catalogNumber, plant_individual_id)` (plus `run_id` in Tier B), whereas `v_integrative_triage_master` deduplicates multi-replicate sequencing libraries on `(run_id, catalogNumber)` via `ROW_NUMBER()`.
2. **Native Pixels vs. Calibrated Millimeters:** Every `_px` column stores unscaled full-sheet coordinates (`coord_work / work_scale`). Columns ending in `_mm` / `_cm` / `_mm2` hold physical numbers strictly when `is_calibrated_mm = 1` (`ruler_calibrated` or `fieldprism_calibrated`), whereas uncalibrated sheets keep dimensionless ratios and EFA/ECT descriptors intact while leaving physical columns `NULL` (`NA`).
3. **Honest Missingness and Ephemeral `--demo` Isolation:** Outside `--demo` (`PLANTMATICS_DEMO_MODE=1`), missing rasters paired with high-uncertainty coordinates or absent capitula record `NULL`/`NA` cleanly without synthetic values. Passing `--demo` isolates every database write inside `demo_ephemeral.sqlite` so canonical Tier A stores remain untouched.

### Tier A, Tier B, and Master View Schema Dictionaries

Expand any drawer below to inspect the exact SQLite Schema `20261127` tables, primary keys, column groups, units, and companion CSV contracts.

#### Tier A Shared Canonical Tables

<details>
<summary><b>Tier A Tables (`data/plantmatics.sqlite`): 12 Immutable Specimen, Vision, Environmental, Genomics &amp; Cytology Tables</b></summary>

| Table | Primary Key | Cols | Populated By | Core Column Groups &amp; Contracts |
| :--- | :--- | :---: | :--- | :--- |
| **`taxon_synonyms`** | `raw_name_lower` | `4` | [`harvester.py`](scripts/core/harvester.py) | `raw_name_lower`, `canonical_packera`, `protologue_authors_json`, `updated_at` (dynamic *Senecio*/*Cineraria* to *Packera* mapping). |
| **`usda_county_ranges`** | `(canonical_packera, state_norm, county_norm)` | `8` | [`usda_plants_ranges.py`](scripts/core/usda_plants_ranges.py) | `canonical_packera`, `usda_symbol`, `state_norm`, `county_norm`, `fips_code`, `native_status`, `is_state_only`, `updated_at`. |
| **`taxon_backbone_profiles`** | `species_standardized` | `22` | [`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) | `target_genus`, `accepted_scientific_name`, `accepted_authorship`, `basionym_name`, `basionym_authorship`, `homotypic_synonyms_json`, `heterotypic_synonyms_json`, `is_hybrid_taxon`, `hybrid_formula`, `publication_citation`, `publication_year`, `protologue_url`, `locus_classicus_text`, `tdwg_native_codes_json`, `tdwg_introduced_codes_json`, `natureserve_element_id`, `natureserve_global_rank`, `nwpl_indicator_code`, `nwpl_wetland_score`, `backbone_source`, `updated_at`. |
| **`natureserve_subnational_ranges`** | `(species_standardized, country_code, subnation_code)` | `7` | [`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) | `species_standardized`, `country_code`, `subnation_code`, `s_rank`, `is_native`, `is_exotic`, `is_historical_or_extirpated`. |
| **`vouchers`** | `catalogNumber` | `54` | [`01_voucher_harvester.py`](scripts/data_prep/01_voucher_harvester.py) | Identifiers &amp; authority (`institutionCode`, `scientificName`, `species_raw`, `species_standardized`, `infraspecific_taxon`, `recordedBy`, `recordNumber`, `identifiedBy`, `determiner_tier`, `type_status`, `verbatim_identified_by`, `date_identified_raw`, `verbatim_identification_history`, `data_source`, `gbif_key`); geography &amp; dates (`county`, `stateProvince`, `locality`, `decimalLatitude`, `decimalLongitude`, `coordinateUncertainty`, `georef_qc_status`, `is_centroid_or_inst_coord`, `coord_quarantine_reason`, `regional_group`, `spatial_balance_weight`, `year`, `month`, `day`, `eventDate`, `doy`, `usda_symbol`, `usda_county_status`); deduplication &amp; concepts (`image_path`, `image_sha256`, `exsiccatae_key`, `is_primary_duplicate`, `duplicate_count`, `exsiccatae_taxonomic_conflict`, `exsiccatae_gold_taxon`, `typified_basionym`, `verbatim_taxon_concept`, `concept_synonymy_status`, `identification_year`, `is_open_or_hybrid_concept`, `is_sensitive_locality`, `novel_entity_id`, `curation_audit_flags`); Step 02 calibration (`pixels_per_mm`, `is_calibrated_mm`, `qc_status` [sole `CHECK` constraint: `'PASS'`, `'FAILED_QC'`, `'PENDING'`], `failure_reason`, `failure_details`). |
| **`plant_individuals`** | `(catalogNumber, plant_individual_id)` | `26` | [`organ_crown_metrics.py`](scripts/vision/organ_crown_metrics.py) &amp; [`step02_botanical_extractors.py`](scripts/vision/step02_botanical_extractors.py) | `rosette_centroid_x/y`, `crown_x/y`, `plant_height_px/mm/cm`, `is_bent_stem`, `petiole_length_px/mm`, `petiole_width_px/mm`, `blade_length_px/mm`, `petiole_to_blade_ratio`, `scape_to_basal_leaf_ratio`, `rosette_patch_path`, `rosette_mask_path`, plus 6 Tier-2 habit/wool cols (`root_spread_ar`, `stolon_bridge_score`, `root_crown_width_mm`, `root_branching_density`, `axil_wool_gabor_aniso`, `axil_wool_glcm_contrast`). |
| **`extracted_leaves`** | `(catalogNumber, plant_individual_id, leaf_id)` | `83` | [`02_segment_and_extract.py`](scripts/pipeline/02_segment_and_extract.py) | `shape_id`, outline ratios (`solidity`, `circularity`, `extent`, `aspect_ratio`, `area_px/mm2`, `midrib_angle_deg`), petioles/blades (`petiole_length_px/mm`, `petiole_width_px/mm`, `blade_length_px/mm`, `blade_width_px/mm`, `petiole_to_blade_ratio`), sheet boxes &amp; landmarks (`bbox_x1..y2`, `base_angle_deg`, `apex_angle_deg`, `lamina_curvature`, `lamina_trace_length_px`, `basal_cordate_index`, `margin_serration_index`, `margin_tooth_acuteness`, `terminal_lobe_area_frac`, `auriculate_clasping_score`, `sinus_indentation_ratio`, `lateral_lobe_count`, `tooth_freq_per_cm`), scale &amp; paths (`pixels_per_mm`, `is_calibrated_mm`, `scale_source`, `work_scale`, `mask_path`, `crop_path`, `mask_is_upright`, `contour_path`, `ect_path`, `contour_n_pts`, `contour_xy_json`), zonation &amp; QC (`leaf_zone`, `leaf_zone_confidence`, `dist_from_crown_norm`, `cy_rel_plant_bbox`, `archetype_score`, `bilateral_dice`, `si_a`, `lm3_gates_pass`, `n_lamina_components`, `detector_class_id`, `is_crop_clipped`, `hole_area_frac`, `enclosed_void_frac`, `bilateral_lobe_symmetry`, `efa_qc_pass`, `ect_qc_pass`, `qc_flag_reason`), photometry (`blade_cie_l_norm`, `blade_cie_l_sd`, `blade_cie_l_sheet_delta`, `blade_cie_l_q85_sheet_delta`, `basal_zone_cie_l_delta`, `is_abaxial_pressed_leaf`, `abaxial_cie_l_sheet_delta`, `blade_cie_a_delta`, `blade_cie_b_delta`), and 10 `vest_*` surface texture cols (`vest_gabor_aniso` through `vest_wool_whiteness_idx`). |
| **`voucher_reproductive_phenology`** | `(catalogNumber, plant_individual_id)` | `27` | [`capitulum_phenology_classifier.py`](scripts/vision/capitulum_phenology_classifier.py) | `capitula_count`, `total_capitula`, `corymb_head_count_est`, `involucre_height_px/mm`, `involucre_width_px/mm`, `AR_inv`, `n_anthesis`, `n_bud`, `n_fruiting`, `n_senescent`, `voucher_phenological_state`, `is_verified_anthesis`, `reproductive_stage_confidence`, `dominant_pappus_ratio`, legacy `NULL` cols (`radiate_head_fraction`, `ray_corona_protrusion`, `ray_fourier_power`), plus 6 Tier-2 phyllary/corymb cols (`phyllary_tip_melanism_l/a`, `phyllary_glcm_contrast`, `corymb_span_mm`, `corymb_flatness_ratio`, `corymb_peduncle_spacing_mm`). |
| **`environmental_cache`** (+ `environmental_rtree`) | `lat_lon_key` (`%.5f_%.5f`) | `129` | [`edaphic_fine_grain_utils.R`](scripts/analysis/edaphic_fine_grain_utils.R) &amp; [`env_north_america_substrate.py`](scripts/data_prep/env_north_america_substrate.py) | Coordinates &amp; uncertainty gates (`buffer_radius_m`, `high_coord_uncertainty_flag`, `is_training/clim/edaphic_eligible_coord`, `edaphic_coord_weight`), SSURGO map units (`15` cols), retired `NULL` `polaris_*_30m` (`6` cols), SOLUS100 (`6` cols), harmonized `0 to 15 cm` rhizosphere &amp; `ILR` (`9` cols), buffered extremes (`5` cols), 3DEP `30 to 1000 m` topography (`11` cols), SGMC (`2` cols), `climate_source` + `bio1..bio19` (`20` cols), USGS `DS-801` (`3` cols), USFWS NWI (`3` cols), SoilGrids `2.0` (`14` cols), and continental substrate + uncertainty-disk cols (`fine_rock_outcrop_prob`, `ssurgo_disk_*`, `outcrop_ler_10km`, `solus_lithicdpt_q05_cm`, `dtb_abs_cm_250m`, `r_horizon_prob_250m`, `sedimentary_thickness_m`, `surficial_material_class`, `macrostrat_lith_class`, `epa_l4_code`). |
| **`genomic_samples`** | `genetic_sample_id` | `40` | [`06_ingest_genetic_data.py`](scripts/data_prep/06_ingest_genetic_data.py) | Sample/voucher links (`catalogNumber`, `exsiccatae_key`, `genbank_accession`, `project_id`, `population_id`, `replicate_pair_id`, `linkage_tier`), taxonomy &amp; coords (`taxon_raw`, `species_standardized`, concept &amp; quarantine fields, `ploidy_level`, `marker_platform`), read/paralog QC (`hq_reads`, `mapped_reads`, `pct_repetitive`, `n_called_loci`, `missing_genotype_rate`, `observed_het`, `geno_quality_pass`, `hdplot_retained_loci`), cytotypes (`inferred_cytotype`, `nquire_delta_logl`), and organellar matches (`plastid_clade`, `its_ribotype`, `cytonuclear_discordant`, `public_plastome_match`, `public_its_match`, `waxy_lineage_match`). |
| **`cytological_records`** | `cytology_id` | `25` | [`download_public_cytology.py`](scripts/data_prep/download_public_cytology.py) | `source_db`, `source_record_id`, `original_taxon_name`, `basionym_name`, `species_standardized`, `catalogNumber`, `exsiccatae_key`, `cytology_linkage_tier`, `raw_count_str`, `gametophytic_n`, `sporophytic_2n`, `base_x`, `ploidy_level`, `cytotype_label`, `b_chromosomes`, `is_aneuploid_or_odd_ploid`, `is_approximate`, `c_value_1c_pg`, `c_value_2c_pg`, `breeding_system`, voucher/collector provenance. |
| **`taxon_cytology_summary`** | `species_standardized` | `11` | [`download_public_cytology.py`](scripts/data_prep/download_public_cytology.py) | `n_cytology_records`, `n_direct_cytovouchers`, `modal_sporophytic_2n`, `modal_base_x`, `modal_ploidy_level`, `reported_cytotypes`, `is_multi_cytotype_taxon`, `has_dysploid_series`, `has_odd_polyploid_or_apomixis`, `mean_2c_pg`, `breeding_system_summary`. |

</details>

#### Tier B Run-Scoped Tables

<details>
<summary><b>Tier B Tables (`runs/&lt;RUN_ID&gt;/`): 8 Run-Isolated Statistical, Niche, Genomic &amp; Triage Tables</b></summary>

| Table | Primary Key | Cols | Populated By | Core Column Groups &amp; Companion CSVs |
| :--- | :--- | :---: | :--- | :--- |
| **`pipeline_runs`** | `run_id` | `8` | [`db_run_tables_ingest.py`](scripts/core/db_run_tables_ingest.py) | `run_id`, `run_dir`, `start_timestamp`, `end_timestamp`, `git_commit_sha`, `cli_arguments_json`, `focal_taxon`, `intraspecific_mode`. |
| **`run_active_cohort`** | `(run_id, catalogNumber, plant_individual_id)` | `10` | Preflight + Step 04 | Snapshots active cohort `species_standardized`, `determiner_tier`, `type_status`, `is_type_specimen`, `is_promoted_bronze`, `authority_weight`, `spatial_balance_weight`. |
| **`leaf_efa_harmonics`** | `(run_id, catalogNumber, plant_individual_id, leaf_id)` | `211` | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) | Zone &amp; authority flags, Step 02 morphometrics &amp; 10 `vest_*` cols, 96 upright phase-unwound EFA harmonics (`A1..A24`, `B1..B24`, `C1..C24`, `D1..D24`), `PC1..PC15`, `ECT_PC1..ECT_PC8`, `sym_var`, `asym_var`, `pct_asymmetry`, `harmonic_roughness`, `is_contour_outlier`, `ect_qc_pass`, `leaf_quality_weight`, `centroid_size`, `log_centsize`, `log_centsize_mm`, `efd_harmonic_opt`, `efd_k95_pcs`, `ect_lobe_complexity`, `ect_bilateral_asym`, plus 12 additive `TIER2_SHEET_ORGAN_COLS`. Companion: `leaf_efa_harmonics_individual.csv`. |
| **`otu_morphometrics`** | `(run_id, catalogNumber, plant_individual_id)` | `254` | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) &amp; [`04_gmm_morphotools.R`](scripts/morphometrics/04_gmm_morphotools.R) | Pure basal symmetric `A1..A24`, `D1..D24`, `PC1..PC15`, `ECT_PC1..ECT_PC8`, architecture/size/photometry/vestiture medians, 8 ontogenetic reaction-norm cols (`ontogeny_s_min`..`ontogeny_mid_curvature`), cauline heteroblasty track (`Cauline_PC1..3`, `Cauline_ECT_PC1..2`), Dual-Stream Step 04 cols (`morph_stream_b_selected_vars`, `morph_stream_b_msr_boot_p`), GMM &amp; Student-$t$ ECM (`gmm_cluster`, `student_t_gmm_k`, `student_t_2dbic`), unified HGB + shrinkage CDA (`hgb_predicted_taxon`, `cda_predicted_taxon`, `cda_oof_posterior_prob`, `bf_prior_free_vs_given`, `conformal_prediction_set`, `rare_taxon_lr_alert`, `morph_loio_cv_acc`, `morph_spatial_cv_acc`), EPA Ecoregion CDA (`ecoregion_can1..2`), type control (`type_morph_mahal_d2`, `nearest_type_basionym`), and Mondrian conformal OSR (`min_congener_mahal_d2`, `open_set_novelty_p`, `is_confident_label_noise`). Companions: `leaf_efa_harmonics.csv`, `morphometric_flags.csv`, `morph_stream_a_hypotheses.csv`, `morph_cv_loio_benchmark.csv`, `allometry_pairwise_trajectories.csv`, `gmm_bayes_factors_summary.csv`. |
| **`spatial_rf_predictions`** | `(run_id, catalogNumber, plant_individual_id)` | `74` | [`05_multimodal_spatial_rf.R`](scripts/analysis/05_multimodal_spatial_rf.R) | `lat_lon_key`, Dual-Stream ecological cols (`ecotype_regime`, `stream_a_bio_lineage`, `stream_a_nunes_p`, `stream_b_ecotype_regime`, `stream_b_selected_vars`, `stream_b_potts_beta`, `stream_b_nunes_p`, `stream_ab_ari`, `ecotype_biological_gate_status`), `habitat_text_class`, 5D/6D hypervolumes (`niche_bc_5d`, `niche_sorensen_hv`), `env_mahal_d2`, smooth habitat indices (`lithic_outcrop_index`, `summer_moisture_deficit_idx`, `maritime_continentality_idx`), Spatial Block-CV RF (`rf_predicted_taxon`, `spatial_block_cv_acc`), `bio1..bio19`, circular Hopkins (`hopkins_adjusted_doy`, `hopkins_adjusted_doy_resid`, `anthesis_dominance_weight`, `allochronic_bimodality_delta_bic`), and *locus classicus* (`type_edaphic_z_score`, `nearest_type_niche_basionym`). Companions: `multimodal_conflict_flags.csv`, `hopkins_circular_model_selection.csv`, `multimodal_spatial_rf_summary.csv`, `micro_edaphic_outcrop_contingency.csv`, `habitat_text_corroboration_summary.csv`, `geographic_disjunction_summary.csv`, `sdm_model_performance.csv`. |
| **`genetic_lineage_assignments`** | `(run_id, genetic_sample_id)` | `35` | [`06_genomic_phylogenomics.R`](scripts/analysis/06_genomic_phylogenomics.R) | `catalogNumber`, `population_id`, LORO DAPC (`geno_predicted_taxon`, `geno_posterior_prob`, `geno_margin`, `genetic_cluster`), `sNMF` (`q_max`, `q_admixture_json`, `is_geno_admixed`), `triangulaR` (`hybrid_index_h`, `interspecific_ancestry_q12`, `hybrid_generation_class`, `coancestry_cluster`), `Dsuite`/`SNPs2CF` (`f_branch_max`, `snaq_gamma_minor`), Dual-Stream &amp; coalescent `gdi` (`coalescent_gdi`, `bpp_introgression_bf`, `geno_stream_a_gdi`, `geno_stream_b_contig_oof_gdi`, `geno_stream_b_ibd_p`, `geno_contig_split_ari`), public backbone (`public_backbone_clade`, `public_phytop_ils_index`, `public_phytop_ih_index`), and post-hoc `MLPE`/`MSR` (`mmrr_beta_ibd`, `mmrr_beta_ibe`, `mmrr_p_ibe`). Companions: `genomic_tier_manifest.json`, `coalescent_gdi_stream_a.csv`, `coalescent_gdi_stream_b_oof.csv`, `locus_weights.tsv`, `public_backbone_concordance.csv`, `public_organellar_placement.csv`. |
| **`curation_triage`** | `(run_id, catalogNumber, plant_individual_id)` | `53` | [`07_triage_dashboard_synthesis.R`](scripts/analysis/07_triage_dashboard_synthesis.R) | Reliability &amp; simplex weights (`w_morph/edaphic/pheno/geno_kappa`, `w_*_simplex`, `n_available_modalities`), `probabilistic_consensus_score`, `hopkins_adjusted_doy`, `delta_doy_resid`, 5-stage calls (`taxonomic_status_call`, `recommended_determination`, `taxonomic_treatment_broad`, `taxonomic_treatment_subtype`, `synthesis_triage_priority`, `synthesis_triage_action`, `synthesis_rationale`), cohesion &amp; hybrid cols (`cryptic_cluster_cohesion_pass`, `cryptic_non_clinal_pass`, `resurrection_basionym`, `hybrid_zone_cohesion_pass`, `hybrid_parent_1/2`), 4-tier genomic propagation (`genomic_propagation_tier`, `tier0_calibrated_taxon/prob`, `tier0_abstention_flag`, `deme_mahal_d2`, `geno_deme_weight_scale`, `cluster_propagated_gdi`), empirical cytology (`cytology_linkage_tier`, `voucher_sporophytic_2n`, `voucher_ploidy_level`, `taxon_reported_cytotypes`, `is_multi_cytotype_taxon`, `cytotype_reproductive_barrier_pass`), hydro-edaphic &amp; audit flags (`hydro_edaphic_niche_regime`, `wetland_fidelity_concordance`, `basionym_synonymy_type`, `portal_metadata_lag_flag`, `is_marginal_range_extension`, `novel_entity_id`, `bf_prior_free_vs_given`). |
| **`taxon_complexes`** | `(run_id, species_standardized)` | `24` | [`taxon_complex_discovery_utils.R`](scripts/analysis/taxon_complex_discovery_utils.R) | `n_vouchers`, `n_gold_silver_anchors`, `n_type_specimens`, `consensus_complex_id`, `complex_label`, `leiden_complex_id`, `ward_complex_id`, `silhouette_width`, `within_complex_mean_affinity`, `nearest_neighbor_taxon/affinity`, `second_neighbor_taxon/affinity`, `hopkins_pheno_overlap`, `eco_schoener_overlap`, `integrative_congruence`, `w_*_kappa`, anomaly tallies (`empirical_taxon_complexes.csv`). |

</details>

#### Master View and Curatorial Exports

<details>
<summary><b><code>v_integrative_triage_master</code> (`576` Columns), Precedence Rules &amp; Relational Staging Layout</b></summary>

Defined identically in [`db_schema_master_view_a.py`](scripts/core/db_schema_master_view_a.py) / [`db_schema_master_view_b.py`](scripts/core/db_schema_master_view_b.py) and [`db_r_step06_07_master.R`](scripts/core/db_r_step06_07_master.R), `v_integrative_triage_master` joins `run_active_cohort` across `vouchers`, `plant_individuals`, `voucher_reproductive_phenology`, `otu_morphometrics`, `spatial_rf_predictions`, `environmental_cache`, `taxon_backbone_profiles`, `ROW_NUMBER()`-deduplicated `genetic_lineage_assignments` + `genomic_samples`, and `curation_triage` (`576` total columns). R readers route through `build_run_scoped_master_view_sql()` so `WHERE gla.run_id = $1` hits `idx_gla_run_cat` without full-table scans. Four precedence rules protect partial re-runs (`--start-step 3` or `5`):

1. `run_active_cohort` overrides raw `vouchers` for `species_standardized`, `determiner_tier`, `type_status`, `is_promoted_bronze`, and `spatial_balance_weight`.
2. Step 05 `spatial_rf_predictions` `bio1..bio19` take precedence over `environmental_cache`, whereas `environmental_cache` supplies fine-grain soil, 3DEP, and SGMC columns.
3. Step 05 `hopkins_adjusted_doy` overrides stale `curation_triage` values while `COALESCE(ct.delta_doy_resid, srf.hopkins_adjusted_doy_resid)` keeps active-anthesis residuals synchronized.
4. `otu_morphometrics` exposes `petiole_length_mm`, `petiole_width_mm`, and `petiole_to_blade_ratio` directly without coalescing stale `plant_individuals` values over `NULL`.

**Relational Staging Directories (`data/`):**
* `data/genomics/` organizes empirical and public molecular archives across `7` subdirectories: `snpsaurus_nextrad/` (VCFs, PHYLIP, RAxML trees, keys), `nextrad_raw_reads/` (`.fq.gz`), `public_nuclear_backbone/` (Dryad ASTRAL trees &amp; `public_packera_hybseq_loci.tar.gz`), `public_phytop_conflict/` (`PhyTop` trees/TSVs), `public_reltime_trees/`, `public_organellar_and_loci/` (plastomes, nrITS/ETS, nuclear `waxy`, BOLD barcodes, skimmed FASTAs), and `public_catalogs/` (`public_packera_sra_runs.csv`, `public_packera_paraloss1272_loci.csv`, `public_packera_rad_paraloss_map.tsv`).
* `data/taxonomy/` (flat, `0` subdirs) stages CoL WCVP `2232`, BHL API v3, and NatureServe Explorer CSVs alongside tracked overrides (`curated_voucher_overrides.csv`, `curated_locus_classicus.csv`).
* `data/cytology/` (flat, `0` subdirs) stages `CCDB` and `NBDC ICNA` chromosome tables before syncing into Tier A SQLite.

</details>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Canonical 300-DPI PNG Figure Suite

Every publication plate exports strictly as a **300-DPI `.png` raster** (`0` `.pdf` outputs) via [`theme_packera_pub.R`](scripts/figures/theme_packera_pub.R) and [`pub_basemap_py.py`](scripts/figures/pub_basemap_py.py). All `21` canonical run-scoped plates (`fig01` through `fig07c`) plus the Stage 06 diagnosability, Stage 6B historical resurrection, Putative Novel Taxa, Trait Validity Audit, and Phase C monograph plates share one unified visual contract: a colorblind-safe 24-hue Okabe-Ito and Paul Tol palette paired with 5 unfilled hollow markers (`24 x 5 = 120` combinations), high-N (`N > 400`) density backdrops with `50%` core contours ([`pub_high_n_plot_utils.R`](scripts/figures/pub_high_n_plot_utils.R)), flush nothospecies ICN typography (*Packera ×memmingeri*), double-ringed homotypic indigo diamond (`Confirmed_Type_Control`) versus heterotypic wine-magenta triangle (`Type_Synonymy_Candidate`) type symbols, and terrestrial-masked US plus Canada `EPSG:5070` (`NAD83 / Conus Albers`) maps with `#EEF4F8` water contrast and locator insets. Multi-stage runs compute with `PLANTMATICS_DEFER_FIGURES=1` and batch-render primary plates in parallel via [`regenerate_run_figures.py`](scripts/figures/regenerate_run_figures.py); README showcase graphics regenerate via [`build_readme_assets.py`](scripts/figures/build_readme_assets.py).

| Canonical PNG Filename | Stage | Scientific Contents and Visual Protocol |
| :--- | :---: | :--- |
| `fig01_cohort_biogeography_and_authority.png` | **01** | Centroid-quarantined `EPSG:5070` occurrence hex map with locator inset, 5-tier determiner authority bars, top 12 EPA Level III ecoregions, and historical collection timeline (`DNA era >= 1995`) |
| `fig02a_lm3_organ_and_ect_exemplars.png` | **02** | Taxon-indexed montage of QC-verified `LeafMachine3` basal and cauline cutouts (`20th`, `50th`, `80th` dissection quantiles, `[TYPE]` badges, scale bars) paired with polar radial ECT overlays |
| `fig02b_segmentation_qc_and_phenophase.png` | **02** | Ruler vs. `tick_lattice_unboxed` calibration audit, basal vs. cauline solidity and aspect ratio distributions, optical capitulum anthesis staging, and adaxial/abaxial CIE `L*` sheet deltas |
| `fig02c_multiorgan_diagnostic_anatomy.png` | **02** | Lateral involucre dimensions with `2 mm` exemplar crops, underground stolon/root clonality, geodesic plant height and petiole length, and basal margin sinus dissection (`n = 59,338+` leaves) |
| `fig03a_efa_morphospace_and_harmonics.png` | **03** | Symmetric upright EFA morphospace (`PC1` vs. `PC2`) framed by empirical `P05` to `P95` quantile leaf silhouettes, direct `k = 1..H_opt` log-scale harmonic power decay, and variance scree |
| `fig03b_topological_ect_and_heteroblasty.png` | **03** | OTU-anchored basal `32 x 360` ECT ordination (`ECT_PC1` vs. `ECT_PC2`), native `LeafMachine3` radial ECT medoid gallery ordered along `ECT_PC1`, lobe complexity, and within-rosette dispersion |
| `fig03c_ontogenetic_heteroblasty_norms.png` | **03** | Continuous acropetal shoot trajectories over $s_{\text{dev}}$, Empirical Bayes MoM/REML `BLUP` slope intervals, and cauline-versus-basal divergence across taxa or ecotypes |
| `fig04a_foliar_allometry_audit.png` | **04** | Ruler-calibrated multivariate foliar allometry ($\log_{10}\text{CS}$ vs. shape with marginal `R^2_within` / `p_within`, `scale_tier`, and raw vs. residualized status) alongside size distributions |
| `fig04b_gmm_cda_morphometrics.png` | **04** | Unsupervised GMM $2\Delta\text{BIC}$ + Student-$t$ consensus (`optimal_K_raw -> optimal_K_merged`), deme-blocked shrinkage CDA (or 1D `Can1` raincloud when $G = 2$), and Self-Mahalanobis $D^2$ OSR tails |
| `fig04c_ecoregion_and_batch_audit.png` | **04** | Supervised US EPA Level III Ecoregion CDA ordination (Pillai's Trace MANOVA, `ecoregion_loocv_accuracy`) paired with pre-quarantine institutional herbarium ANCOVA partial $R^2$ audit |
| `fig04d_sibling_complex_confusion_and_organ_blocks.png` | **04** | Sibling-complex ordered spatial-block OOF HGB confusion matrix, Kruskal-Wallis $\eta^2$ across multi-organ anatomical blocks, and Spatial-Block vs. LOIO recall with Rare-Taxon LR rescue |
| `fig05a_ecological_niche_and_rf_importance.png` | **05** | Spatial Block-CV RF non-MEM variable importance across Climatic, Topographic, and Hydro-Edaphic streams, realized niche space with type overlays, and `PCA-env` Schoener's $D$ matrix |
| `fig05b_hopkins_circular_phenology.png` | **05** | Active-anthesis DOY vs. latitude with circular Hopkins curve, polar rose clock with von Mises fit (`Delta_BIC`, `Ashman_D`), and taxon-stratified $\Delta\text{DOY}$ isolation residuals |
| `fig05c_sdm_suitability_and_distribution_map.png` | **05** | Terrestrial-masked `EPSG:5070` MaxEnt and Spatial RF ensemble SDMs, marginal response curves, spatial-block ROC + Continuous Boyce `P/E` curve, and per-ecotype `~3 km` SDM surfaces |
| `fig05d_geochemistry_lithology_and_substrate_niche.png` | **05** | USGS `DS-801` Ca:Mg vs. Ni/Cr geochemistry, SGMC bedrock fidelity heatmap, `0 to 15 cm` USDA sand-silt-clay ternary, and xeric rock-outcrop vs. wetland seepage niche space |
| `fig06a_genomic_pcoa_tree_concordance.png` | **06** | Adaptive 4-tier Step 06 ordination and phylogeny (Tier 1 NextRAD `ParaLoss-1272` PCoA, ML tree, `sNMF`; Tier 2 Hyb-Seq supermatrix PCoA, pruned ASTRAL nuclear &amp; 111-taxon plastome trees; Tiers 3 to 4) |
| `fig06b_reticulation_gdi_landscape.png` | **06** | Coalescent delimitation and reticulation (Tier 1 `triangulaR` $(h, Q_{12})$, `Dsuite` $f_b$, reciprocal $\widehat{gdi}$ intervals, `MLPE`/`MSR` migration; Tier 2 `PhyTop` conflict, `qCF1`, RelTime chronogram) |
| `fig06c_cytonuclear_paralog_cytotype_audit.png` | **06** | Quality and barrier audit (Tier 1 `HDplot` paralogs, bipartite cpDNA tanglegram, `PhyTop`, `nQuire` cytotypes; Tier 2 site completeness, cophylogeny coverage, multi-ASTRAL Jaccard, `CCDB`/`ICNA` $2n$) |
| `fig07a_integrative_taxonomic_synthesis.png` | **07** | Per-species 5-stage decision morphospace with double-ringed types, `EPSG:5070` contact map with DNA and cytovoucher halos, treatment proportions, and OOF $\kappa$-weighted Wettstein concordance grid |
| `fig07b_taxon_complex_delimitation_network.png` | **07** | Ward.D2 clustered multimodal pairwise affinity heatmap ($W_{ij}$ integrating 3 or 4 streams) paired with Leiden community MDS network encoding intra- vs. inter-complex topology |
| `fig07c_herbarium_curation_and_type_concordance.png` | **07** | Institutional herbarium curation error breakdown, portal metadata lag triggers, determiner-tier re-annotation loads, and deduplicated homotypic vs. heterotypic type concordance |
| `Figure_Lineage_Diagnosability_<Taxon>.png` | **Stage 6A** | Cross-modal candidate lineage OOF CDA diagnosability, Mondrian conformal separation, non-clinal step-shift tests, and dichotomous field-key character boxplots |
| `Figure_Infraspecific_Resurrection_<Taxon>.png` | **Stage 6B** | Five-organ-block historical variety and heterotypic basionym resurrection scorecard, Platt-calibrated OOF posteriors, and symmetric promotion/demotion verdicts |
| `Figure_Novel_Taxa_Consensus_Evaluation.png` | **Novel** | Zero-drop 5-stream dynamic-denominator Integration-by-Congruence consensus evaluation for putative `Packera sp. nov.` entities (local `runs/` deliverable) |
| `Figure_Monograph_Eastern_NA_Synthesis.png` | **Phase C** | Genus-wide `EPSG:5070` hexagonal species richness map, multi-species delimitation scorecard (`K*`, `gdi`, `2n`), and 14-trait standardized multi-organ diagnostic character matrix |
| `fig_audit_01` to `fig_audit_04.png` | **Audit** | Four-gate Morphological Trait Validity Audit plates (`outputs/trait_validity_audit/`): isoduplicate `ICC(1,1)`, nuisance partial $\eta^2$, GPU perturbation Lin's `CCC`, and FNA positive controls |

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Configuration, CLI Reference, and Module Architecture

### Cohort-Adaptive Configuration (`config/config.yaml`)

Central defaults live in [`config/config.yaml`](config/config.yaml) and load through the typed `PipelineConfig` facade in [`scripts/core/config.py`](scripts/core/config.py). Taxonomic scope resolves dynamically via `taxa.target_genus` (`"Packera"`), `taxa.target_family` (`"Asteraceae"`), `taxa.synonym_genera`, and `taxa.focal_species`. When `cohort_adaptive_mode: true` is active (default), scalar bounds act as safety floors on tiny anchor pools ($N_{\text{anchor}} < 5$), whereas larger cohorts calibrate harmonic order ($H_{\text{opt}} \in [6, 24]$), retained PCA subspace dimensionality ($k_{95} \in [5, 15]$), non-collinear bioclimatic/edaphic covariates, and circular phenology dispersion thresholds empirically from active reference anchors.

### Complete CLI Flag and Subcommand Reference

<details>
<summary><b>Master Shell Orchestrator Flags (<code>./run_pipeline.sh</code>: 32 Flags)</b></summary>

| Flag | Arguments | Default | Description |
| :--- | :--- | :--- | :--- |
| `--run-id` | `<ID>` | `run_<YYYYMMDD_HHMMSS>` | Assigns run directory `runs/<ID>/` and updates symlink `runs/latest`. |
| `--db` | `<PATH>` | `data/plantmatics.sqlite` | Overrides central SQLite WAL path (`PLANTMATICS_DB_PATH` with `PACKERA_DB_PATH` fallback). |
| `--start-step` | `<1..7>` | `1` | Starts or resumes execution at Step `1` through `7` (steps $\ge 2$ imply `--skip-harvest`). |
| `--skip-harvest` | *(flag)* | `false` | Skips Step 01 network queries and seeds the cohort from SQLite `vouchers` and `curated_vouchers.csv`. |
| `--skip-env-download` | *(flag)* | `false` | Skips automated pre-Step-05 downloads of missing SOLUS100, USGS SGMC, and cohort 3DEP DEM tiles. |
| `--skip-nwi-network` | *(flag)* | `false` | Skips live USFWS NWI FeatureServer lookups during environmental provisioning. |
| `--download-public-genomics` | *(flag)* | `false` | Stages Dryad trees/plastomes, NCBI nrITS/`waxy`, ENA BioSamples, and BOLD barcodes into `data/genomics/`. |
| `--download-public-cytology` | *(flag)* | `false` | Runs standalone Step 00c CCDB/ICNA cytology harvest and SQLite sync (`--force-cytology-download` / `--skip-cytology-download` also supported). |
| `--force`, `--overwrite` | *(flag)* | `false` | Forces re-execution and overwrites cached Step 01 and Step 02 outputs. |
| `--resegment`, `--force-segment` | *(flag)* | `false` | Clears cached segmentation artifacts for the active cohort and re-runs Step 02 ONNX inference. |
| `--purge-runs-only` | *(flag)* | `false` | Non-destructively wipes `runs/`, `outputs/`, Tier B SQLite tables, and run-derived caches while preserving Tier A vouchers, `genomic_samples`, masks, contours, and ECT arrays. |
| `--purge-segments` | *(flag)* | `false` | Wipes Step 02 to 07 masks, contours, ECT files, `runs/`, `data/.pipeline_cache/`, and Step 02 to 07 SQLite rows (`VACUUM`) while preserving Step 01 scans, `vouchers`, `data/genomics/`, and `environmental_cache`. |
| `-j`, `--threads`, `--workers` | `<INT>` | Auto | Sets bounded CPU worker count across Python and R (`PLANTMATICS_MAX_WORKERS`). |
| `--gpu-batch-size`, `--batch-size` | `<N>` | Auto | Sets Step 02 `LeafMachine3` ONNX batch size (`PLANTMATICS_GPU_BATCH_SIZE`). |
| `--prefetch-workers` / `--prep-workers` / `--post-workers` | `<N>` | Auto | Overrides CPU worker pools mapped to native `LeafMachine3` and streaming parceling threads. |
| `--limit` | `<N>` | None | Caps vouchers segmented in Step 02 for rapid smoke testing. |
| `--demo` | *(flag)* | `false` | Enables isolated demo mode (`demo_ephemeral.sqlite`) without modifying canonical `data/` stores. |
| `--taxon`, `--taxa` | `"<Sp1>" ...` | Genus-wide | Restricts harvesting and downstream analysis strictly to the named binomials. |
| `--focal-taxon` | `"<Binomial>"` | None | Sets focal taxon for cascading outgroup anchor selection, complex neighbor discovery, and report naming. |
| `--exclude-taxon` | `"<Binomial>" ...` | None | Excludes specified taxa from the active run cohort during preflight. |
| `--intraspecific-mode` | *(flag)* | `false` | Evaluates Dual-Stream intraspecific morphotypes and ecotypes within one focal taxon (`0` outgroup anchors). |
| `--expand-synonyms` / `--no-expand-synonyms` | *(flag)* | `--expand-synonyms` | Toggles dynamic GBIF Backbone basionym synonym expansion in Step 01. |
| `--discover-complexes` / `--auto-neighbors` | *(flag)* | `false` | Runs Step 07 Leiden/Ward.D2 complex discovery and appends high-affinity neighbors ($\ge$ `--min-affinity`, default `0.03`). |
| `--gold-only` / `--determiner-tier` | `<TIER>` | All tiers | Restricts active cohort to `Tier_1_Gold` (plus types) or a named determiner tier. |
| `--gold-anchors` | `<N>` | `30` | Target cascading reference anchors (`Type -> Gold -> Silver -> Bronze`) per outgroup taxon. |
| `--exclude-misidentified` / `--triage-source` | `<RUN_ID\|ALL>` | `false` | Excludes vouchers previously called `Misidentification_Reassign` in the specified prior run(s). |
| `--geographic-scope` | `{eastern_na,north_america,global}` | `eastern_na` | Sets Step 01 geographic filter (`eastern_na` retains records east of $-100.0^\circ\text{W}$ and rescues types). |
| `--countries` | `<ISO2> ...` | `US CA` | Sets ISO-2 country filter for GBIF occurrence queries (`US`, `CA`, `MX`). |
| `--harvest-full-continental-range` / `--no-...` | *(flag)* | Config | Forces or disables continent-wide harvesting of transcontinental eastern residents. |
| `--spatial-thin-km` / `--max-per-state` / `--max-per-region` | `<NUM>` | `0` / None | Applies per-taxon geodesic thinning or regional caps while exempting Types and Gold anchors. |

</details>

<details>
<summary><b>Python CLI Subcommands (<code>.venv/bin/python main.py &lt;subcommand&gt;</code>: 15 Subcommands)</b></summary>

| Subcommand | Target Module(s) | Purpose |
| :--- | :--- | :--- |
| `check-env` | [`cli_env_doctor.py`](scripts/pipeline/cli_env_doctor.py) | Verifies Python, ONNX/CUDA, R packages, directories, LM3 weights, local bio binaries, and optional `--strict-db` audit. |
| `download-weights` | [`artifact_manager.py`](scripts/core/artifact_manager.py) | Verifies SHA-256 checksums and stages pinned ONNX checkpoints under `models/lm3/`. |
| `download-env` | [`download_environmental_layers.py`](scripts/data_prep/download_environmental_layers.py) | Provisions CHELSA v2.1, SoilGrids `2.0`, SOLUS100, USGS SGMC, 3DEP DEM, `DS-801`, and NWI/NWPL caches. |
| `download-public-genomics` | [`download_public_packera_sequences.py`](scripts/data_prep/download_public_packera_sequences.py) | Stages Dryad trees/alignments/plastomes, NCBI plastid/nrITS/`waxy`, ENA BioSamples, `ParaLoss-1272`, and BOLD barcodes. |
| `download-public-cytology` | [`download_public_cytology.py`](scripts/data_prep/download_public_cytology.py) | Stages CCDB and NBDC ICNA chromosome counts into flat `data/cytology/` CSVs and Tier A SQLite tables. |
| `download-taxonomic-backbone` | [`download_taxonomic_backbone.py`](scripts/data_prep/download_taxonomic_backbone.py) | Stages CoL WCVP `2232`, BHL API v3 protologues, and NatureServe Explorer ranges into `data/taxonomy/` and SQLite. |
| `purge-runs-only` | [`db_purge_maintenance.py`](scripts/core/db_purge_maintenance.py) | Non-destructively clears Tier B runs and run-derived caches while preserving Tier A scans, vouchers, and Step 02 masks/ECT. |
| `purge-segments` | [`db_purge_maintenance.py`](scripts/core/db_purge_maintenance.py) | Resets Step 02 to 07 masks, contours, ECT files, `runs/`, and `data/.pipeline_cache/` while keeping Step 01 data. |
| `harvest` | [`01_voucher_harvester.py`](scripts/data_prep/01_voucher_harvester.py) | Runs Step 01 GBIF/iDigBio/SERNEC intake, authority stratification, coordinate quarantine, and `fig01`. |
| `segment` | [`02_segment_and_extract.py`](scripts/pipeline/02_segment_and_extract.py) | Runs untouched Step 02 `LeafMachine3` ONNX inference, streaming parallel parceling, botanical extractors, and `fig02a` to `fig02c`. |
| `morphometrics` | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) + [`04_gmm_morphotools.R`](scripts/morphometrics/04_gmm_morphotools.R) | Runs Step 03 EFA/ECT/ontogeny (`fig03a` to `fig03c`) followed by Step 04 Dual-Stream morphometrics (`fig04a` to `fig04d`). |
| `genomics` | [`06_ingest_genetic_data.py`](scripts/data_prep/06_ingest_genetic_data.py) + [`06_genomic_phylogenomics.R`](scripts/analysis/06_genomic_phylogenomics.R) | Runs independent dynamic 4-tier Step 06 phylogenomics, Dual-Stream contig-split `gdi`, and `fig06a` to `fig06c`. |
| `skim-organellar` | [`skim_offtarget_organellar.py`](scripts/data_prep/skim_offtarget_organellar.py) | Offline 17-mer cpDNA, nrITS, and nuclear `waxy` consensus skimming from raw paired-end/ZIP FASTQ reads. |
| `synthesis` (`analyze`) | Steps 05 + 06 + 07 | Runs independent Step 05 niche/phenology, standalone Step 06 when staged, and Step 07 synthesis + Stage 06 diagnosability. |
| `run-all` | [`main.py`](main.py) | Executes Steps 01 to 07 end to end inside a run-scoped directory with full flag and environment parity. |

</details>

<details>
<summary><b>Monograph, Focal Complex &amp; Putative Novel Taxa Orchestrator Flags</b></summary>

| Flag | Applicable Wrapper(s) | Description |
| :--- | :--- | :--- |
| `--prefix <STR>` / `--parent-run-id <ID>` | Monograph &amp; Focal Complex | Configures or explicitly targets `runs/<prefix>_YYYYMMDD_HHMMSS/` without creating a fresh timestamp. |
| `--resume` / `--force` | Monograph &amp; Focal Complex | Resumes from saved `monograph_run_manifest.json` / `focal_complex_run_manifest.json` checkpoints or forces stage re-execution. |
| `--discovery-run-id <RUN_ID>` / `--skip-discovery` | Monograph &amp; Focal Complex | Reuses an existing Stage 1 `01_raw_discovery` baseline so initial genus-wide discovery is skipped. |
| `--min-vouchers <INT>` / `--only-taxa "<Sp>"` / `--exclude-taxon "<Sp>"` | Monograph | Sets per-species voucher floor or restricts/excludes named binomials across Phase B sweeps. |
| `--species-jobs <INT>` / `--all-stage-figures` | Monograph | Runs concurrent LPT-scheduled per-species sweeps (subdividing `--threads` cleanly) and optionally renders non-primary stage PNGs. |
| `--skip-intraspecific-sweep` / `--summarize-only` / `--dry-run` | Monograph &amp; Focal Complex | Runs Phase A only, recompiles master CSV/FSUS/report deliverables without rerunning stages, or previews commands. |
| `--source-run <DIR>` / `--out-dir <DIR>` / `--threads <INT>` | [`evaluate_packera_sp_nov.sh`](evaluate_packera_sp_nov.sh) | Targets the purified genus reference run (`00_genus_wide/02_purified_genus`) for zero-drop 5-stream `Packera sp. nov.` evaluation. |

</details>

### Modular Sub-500-Line Directory Ownership

Every active Python or R source file alongside every Bash script stays strictly below `500` lines (`RAW_STRICT_LINE_CEILINGS` in [`_hygiene_specs.py`](scripts/tests/_hygiene_specs.py)) and maps to one clear domain boundary:

| Directory | Key Facades &amp; Entrypoints | Responsibility Scope |
| :--- | :--- | :--- |
| **[`config/`](config/)** | [`config.yaml`](config/config.yaml) | Central cohort-adaptive thresholds, taxonomic scope (`taxa.target_genus`), and `LeafMachine3` parameters. |
| **[`scripts/core/`](scripts/core/)** | [`config.py`](scripts/core/config.py) · [`db.py`](scripts/core/db.py) · [`db_schema.py`](scripts/core/db_schema.py) · [`db_utils.R`](scripts/core/db_utils.R) · [`harvester.py`](scripts/core/harvester.py) · [`r_stage_daemon.py`](scripts/core/r_stage_daemon.py) | Typed config, SQLite Schema `20261127` WAL facades &amp; R auto-sourcing bridge, Warm-R Unix-socket pool, Step 01 harvesting, coordinate quarantine, authority tiers, EPA ecoregions, and USDA/NatureServe ranges. |
| **[`scripts/data_prep/`](scripts/data_prep/)** | [`01_voucher_harvester.py`](scripts/data_prep/01_voucher_harvester.py) · [`download_environmental_layers.py`](scripts/data_prep/download_environmental_layers.py) · [`06_ingest_genetic_data.py`](scripts/data_prep/06_ingest_genetic_data.py) · [`download_public_packera_sequences.py`](scripts/data_prep/download_public_packera_sequences.py) · [`download_public_cytology.py`](scripts/data_prep/download_public_cytology.py) | Step 01 CLI harvester, CoL/BHL/NatureServe backbone fetcher, CHELSA/SoilGrids/SOLUS100/SGMC/3DEP/DS-801/NWI provisioning &amp; repair, nextRAD outgroup remapping, HDplot/Beta-Binomial/polyRAD ingestion, public genomics &amp; cytology harvesters. |
| **[`scripts/vision/`](scripts/vision/)** | [`step02_lm3_native_runner.py`](scripts/vision/step02_lm3_native_runner.py) · [`step02_lm3_db_parceler.py`](scripts/vision/step02_lm3_db_parceler.py) · [`step02_botanical_extractors.py`](scripts/vision/step02_botanical_extractors.py) · [`rescore_step02_qc_and_zones.py`](scripts/vision/rescore_step02_qc_and_zones.py) · [`audit_morphological_traits.py`](scripts/vision/audit_morphological_traits.py) | Read-only `LeafMachine3` runner &amp; parallel parceler, quality floor, dissected-leaf rescue, nested-lobe guard, geodesic stem height, vestiture/root/corymb/phyllary extractors, capitulum phenology, CPU rescoring, 4-gate audit, and `fig01`/`fig02a` to `fig02c`. |
| **[`scripts/pipeline/`](scripts/pipeline/)** | [`main.py`](main.py) · [`run_pipeline.sh`](run_pipeline.sh) · [`02_segment_and_extract.py`](scripts/pipeline/02_segment_and_extract.py) · [`resolve_eastern_na_packera.py`](scripts/pipeline/resolve_eastern_na_packera.py) · [`resolve_focal_species_complex.py`](scripts/pipeline/resolve_focal_species_complex.py) · [`evaluate_novel_taxa.py`](scripts/pipeline/evaluate_novel_taxa.py) | Unified Python &amp; Bash CLI orchestration, Step 02 streaming adapter, LPT monograph wave scheduler, two-wave misidentification ledger, focal complex orchestrator, and putative novel taxa evaluator. |
| **[`scripts/morphometrics/`](scripts/morphometrics/)** | [`03_fourier_extractor.R`](scripts/morphometrics/03_fourier_extractor.R) · [`04_gmm_morphotools.R`](scripts/morphometrics/04_gmm_morphotools.R) · [`step04_dual_stream_utils.R`](scripts/morphometrics/step04_dual_stream_utils.R) · [`step04_hgb_student_t_bridge.py`](scripts/morphometrics/step04_hgb_student_t_bridge.py) · [`authority_weighting_utils.R`](scripts/morphometrics/authority_weighting_utils.R) | Pure POSIX Step 03 upright EFA, smooth ECT SVD, and ontogenetic reaction norms; Step 04 Dual-Stream `clustvarsel` + MSR null, 7-block MFA, OOF HGB + shrinkage CDA, Student-$t$ ECM, conformal OSR, and EPA Ecoregion MANOVA. |
| **[`scripts/analysis/`](scripts/analysis/)** | [`05_multimodal_spatial_rf.R`](scripts/analysis/05_multimodal_spatial_rf.R) · [`06_genomic_phylogenomics.R`](scripts/analysis/06_genomic_phylogenomics.R) · [`07_triage_dashboard_synthesis.R`](scripts/analysis/07_triage_dashboard_synthesis.R) · [`step07_lineage_diagnosability.R`](scripts/analysis/step07_lineage_diagnosability.R) · [`fsus_dichotomous_key_engine.py`](scripts/analysis/fsus_dichotomous_key_engine.py) | Independent Step 05 Dual-Stream Potts-MRF niche, Biological Allopatry, hypervolumes, Hopkins phenology &amp; SDMs; Step 06 4-tier phylogenomics &amp; contig-split `gdi`; Step 07 synthesis, Stage 6A/6B diagnosability &amp; resurrection, and Weakley FSUS keys. |
| **[`scripts/figures/`](scripts/figures/)** | [`theme_packera_pub.R`](scripts/figures/theme_packera_pub.R) · [`monograph_eastern_na_synthesis_fig.py`](scripts/figures/monograph_eastern_na_synthesis_fig.py) · [`regenerate_run_figures.py`](scripts/figures/regenerate_run_figures.py) · [`build_readme_assets.py`](scripts/figures/build_readme_assets.py) | Shared 300-DPI PNG Okabe-Ito/Tol hollow palette, `EPSG:5070` US+Canada cartography, high-N contour renderer, all `fig03a` to `fig07c` and campaign plates, batch figure regenerator, and README asset builder. |
| **[`scripts/tests/`](scripts/tests/)** | [`run_audit.py`](scripts/tests/run_audit.py) · [`test_code_hygiene.py`](scripts/tests/test_code_hygiene.py) · [`_hygiene_specs.py`](scripts/tests/_hygiene_specs.py) · [`test_parallel_thread_scaling.py`](scripts/tests/test_parallel_thread_scaling.py) | Stage-aligned parallel hermetic QA suite with memoized Schema `20261127` template cloning, Warm-R test sessions, AST/POSIX/query-plan hygiene enforcement, and `1`-vs-`N` multithreading parity tests. |

<details>
<summary><b>Full Annotated Repository Directory Tree (All Facades &amp; Key Submodules)</b></summary>

```text
Plantmatics/
├── config/
│   └── config.yaml                                  # Central paths, taxonomic scope, LM3 settings, and adaptive bounds
├── docs/
│   └── readme_assets/                               # Tracked web-optimized PNG showcase plates, banner, hero & dashboard preview
├── data/
│   ├── cytology/                                    # Flat CCDB/ICNA cytotaxonomy staging (.gitkeep tracked)
│   ├── genomics/                                    # 7 relational molecular subdirs (snpsaurus_nextrad, public_*; .gitkeep tracked)
│   ├── taxonomy/                                    # Flat CoL WCVP 2232, BHL v3, NatureServe & tracked curation overrides
│   └── .pipeline_cache/                             # Consolidated two-tier derived speed caches (SHA-256 keyed; gitignored)
├── .agents/
│   ├── rules/                                       # multithreading.md, pipeline-performance.md, unit-test-hygiene.md
│   └── skills/                                      # pipeline-contract-audit/SKILL.md, write-in-my-voice/SKILL.md
├── AGENTS.md                                        # Workspace architectural invariants and module ownership contract
├── CHANGELOG.md                                     # Keep-a-Changelog methodological, figure, and schema history
├── CITATION.cff                                     # CFF 1.2.0 software and bibliographic metadata
├── LICENSE                                          # MIT License + external LeafMachine3 AGPL-3.0 and federal data notice
├── README.md                                        # Unified visual operational manual, SOP, schema dictionary & CLI reference
├── requirements.txt                                 # Primary Python (.venv) orchestration dependencies
├── setup_leafmachine3.sh                            # Automated uv + LeafMachine3 ONNX installer and doctor check
├── run_pipeline.sh                                  # Master run-scoped shell orchestrator (<460 lines; sources scripts/pipeline/sh/)
├── resolve_eastern_na_packera.sh                    # Hierarchical Eastern NA genus-wide & per-species monograph wrapper
├── resolve_packera_dubia_complex.sh                 # 6-stage Packera dubia focal species-complex resolution wrapper
├── evaluate_packera_sp_nov.sh                       # Independent zero-drop 5-stream putative novel taxa consensus wrapper
├── main.py                                          # Unified Python CLI facade (<360 lines; backed by scripts/pipeline/cli_*.py)
└── scripts/
    ├── core/                                        # config_*.py, db_schema_*.py, db_*.py, db_r_*.R, r_stage_daemon.py, r_stage_worker.R, harvester.py, taxonomy_authority.py, coord_hygiene_utils.py, epa_ecoregions.py, usda_plants_ranges.py, step01_*.py
    ├── data_prep/                                   # 01_voucher_harvester.py, download_taxonomic_backbone.py, download_environmental_layers.py, env_*.py, repair_environmental_cache.py, download_geochem_wetland_layers.py, download_public_packera_sequences.py, download_public_cytology.py, 06_ingest_genetic_data.py, remap_nextrad_and_organellar.py, skim_offtarget_organellar.py, step06_*.py
    ├── vision/                                      # step01_figures.py, step02_lm3_*.py, step02_botanical_extractors.py, step02_conservative_quality_gate.py, step02_dissected_leaf_rescue.py, step02_geodesic_plant_height.py, step02_nested_sublobe_guard.py, organ_crown_metrics.py, capitulum_phenology_classifier.py, rescore_step02_qc_and_zones.py, audit_morphological_traits.py, step02_figures.py
    ├── pipeline/                                    # 02_segment_and_extract.py, cli_*.py, sh/pipe_*.sh, resolve_eastern_na_packera.py, resolve_focal_species_complex.py, evaluate_novel_taxa.py, step07_monograph_*.py, step07_focal_*.py
    ├── morphometrics/                               # 03_fourier_extractor.R, step03_*.R, 04_gmm_morphotools.R, step04_*.R, step04_hgb_student_t_bridge.py, step04_student_t_gmm.py, gmm_icl_bootstrap_utils.R, authority_weighting_utils.R (auth_*.R), dissected_leaf_utils.R (dissect_*.R), plasticity_mitigation_utils.R, pub_ecoregion_manova_utils.R
    ├── analysis/                                    # 05_multimodal_spatial_rf.R, step05_*.R, edaphic_*.R, 06_genomic_phylogenomics.R, step06_*.R, step06_coalescent_*.py, step06_contig_split_gdi.py, 07_triage_dashboard_synthesis.R, step07_*.R, taxon_complex_discovery_utils.R, fsus_*.py
    ├── figures/                                     # theme_packera_pub.R, icn_palette_utils.R, basemap_*.R, pub_*.R/py, step03..07*_figures.R, monograph_eastern_na_synthesis_fig.py, regenerate_run_figures.py, build_readme_assets.py
    └── tests/                                       # run_audit.py, test_code_hygiene.py, _hygiene_specs.py, _r_session.py, _sqlite_test_fixtures.py, test_step01..07_*.py, test_sql_*.py, test_cli_*.py, test_fsus_dichotomous_keys.py, test_parallel_thread_scaling.py
```

</details>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Developer Governance and Automated QA Suite

I welcome bug fixes, botanical authority additions, regional geospatial adapters, and statistical improvements that uphold the architectural and scientific contracts enforced in [`AGENTS.md`](AGENTS.md) and [`scripts/tests/test_code_hygiene.py`](scripts/tests/test_code_hygiene.py):

1. **Zero `_archive` Coupling and Untouched `LeafMachine3/`:** Never import or source from `_archive` directories, and never commit modifications inside `LeafMachine3/`. Optional genus-specific ONNX training utilities stay gitignored under `scripts/annotation_and_training/`.
2. **Universal `< 500`-Line Ceilings and Pure POSIX ERE:** Every active `.py` or `.R` module alongside every `.sh` wrapper stays strictly below `500` lines (with tighter registered budgets in [`_hygiene_specs.py`](scripts/tests/_hygiene_specs.py)), and 100% of active `.R` files use pure POSIX Extended Regular Expressions (zero Perl escapes such as `\s`, `\d`, `\w`, `\b`, or `(?:`).
3. **Bounded Multithreading and Bit-Exact `1`-vs-`N` Determinism:** New parallel scripts resolve concurrency through `resolve_max_workers()` (Python) or `resolve_packera_workers()` + `packera_mclapply()` (R), pin `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` inside worker pools, wrap executors in `with` managers, restore `.Random.seed` via `on.exit`, and verify bit-exact `1`-vs-`N` parity in [`test_parallel_thread_scaling.py`](scripts/tests/test_parallel_thread_scaling.py).
4. **SQLite WAL and Warm-R Performance Discipline:** Every `RSQLite::SQLite()` connection passes `synchronous = NULL`, master-view reads route through `build_run_scoped_master_view_sql()`, hot Python loops avoid `DataFrame.iterrows()`, and atomic file writes stage to PID-suffixed `.tmp` files before rename.
5. **Authentic Prose Standard (`Writing DNA v5.2`):** All repository documentation follows [`.agents/skills/write-in-my-voice/SKILL.md`](.agents/skills/write-in-my-voice/SKILL.md) with active first-person empirical prose, zero em dashes, zero en dashes, zero prose double-hyphens, and clean DOI citations.

### Running the Pre-Commit Verification Suite

```bash
# 1. Full parallel hermetic Python, SQLite, warm-R, hygiene, and canonical 300-DPI PNG audit
.venv/bin/python scripts/tests/run_audit.py

# 2. All Python, SQLite, and warm-R statistical checks while skipping 300-DPI PNG rendering
.venv/bin/python scripts/tests/run_audit.py --skip-figures

# 3. Rapid Python-only hygiene and unit-contract preflight (skips Rscript workers cleanly)
.venv/bin/python scripts/tests/run_audit.py --fast

# 4. Git-diff-scoped stage audit, or opt-in live SQLite and deep B = 199 calibration checks
.venv/bin/python scripts/tests/run_audit.py --changed
.venv/bin/python scripts/tests/run_audit.py --live-data --deep-statistical

# 5. Direct static AST, POSIX ERE, line-ceiling, and EXPLAIN QUERY PLAN check
.venv/bin/python -m unittest scripts/tests/test_code_hygiene.py
```

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>

---

## Acknowledgments, License, and Citation

### Upstream Attribution

Plantmatics builds directly on the open-source herbarium computer vision ecosystem created by **William N. Weaver** (University of Michigan) and **Stephen A. Smith**. Step 02 executes **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** ([leafmachine.org](https://leafmachine.org)) strictly untouched as its vision engine for organ detection, instance leaf segmentation, 31-keypoint pose skeletons, ruler tick-lattice calibration, `UNet++ v9` paper cleanup, and Euler Characteristic Transform extraction. Optional local *Packera*-adapted ONNX checkpoints derive via transfer learning from William N. Weaver's pinned open-weight models published on [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun). I am grateful to William N. Weaver for making LeafMachine3 and its pretrained checkpoints openly available to the herbarium systematics community.

I also acknowledge **Dr. Alan S. Weakley** and the **University of North Carolina at Chapel Hill Herbarium (`NCU`)** for taxonomic guidance and collection access, alongside the open biodiversity and phylogenomic communities behind GBIF, iDigBio, SERNEC, Catalogue of Life WCVP, BHL, NatureServe, USDA-NRCS SSURGO and SOLUS100, CHELSA, SoilGrids, USGS SGMC/3DEP/`DS-801`/`DS-425`, Macrostrat, USFWS NWI, CCDB, and the [Moore-Pollard, Ellestad, and Mandel (2026)](https://doi.org/10.1093/sysbio/syag041) *Packera* phylogenomic backbone.

### License and Citation

Pipeline orchestration, morphometric modeling, spatial niche analysis, phylogenomic workflows, and taxonomic synthesis code in **Plantmatics** (`https://github.com/Plantatsrophe/Plantmatics`) are released under the [MIT License](LICENSE). **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** (William N. Weaver, `https://leafmachine.org`) is distributed separately under the GNU Affero General Public License v3.0 (`AGPL-3.0-only`) and is installed externally via [`setup_leafmachine3.sh`](setup_leafmachine3.sh) without modifying upstream source code. Federal geospatial datasets (SSURGO, SOLUS100, SGMC, 3DEP, `DS-801`, `DS-425`, NWI, EPA Ecoregions, USDA PLANTS) reside in U.S. public domain (`CC0 1.0`), whereas herbarium specimen images retain the Creative Commons license assigned by each contributing institution.

Machine-readable citation metadata live in [`CITATION.cff`](CITATION.cff). When citing Plantmatics or its Step 02 computer vision outputs, cite this repository (`UNC-BOT-SOP-2026-04-REV5`) alongside both LeafMachine references requested by William N. Weaver and the core methodological works below:

* **Plantmatics:** Fuller, J. B. (2026). *Plantmatics: Automated Herbarium Phenotyping and Integrative Species Delimitation Platform (`UNC-BOT-SOP-2026-04-REV5`)*. University of North Carolina at Chapel Hill Herbarium (NCU). <https://github.com/Plantatsrophe/Plantmatics>
* **LeafMachine Vision Engine:** Weaver, W. N., & Smith, S. A. (2023). From leaves to labels: Building modular machine learning networks for rapid herbarium specimen analysis with LeafMachine2. *Applications in Plant Sciences*, 11(5), e11548. <https://doi.org/10.1002/aps3.11548> · Weaver, W. N. (2026). *LeafMachine3*. <https://github.com/Gene-Weaver/LeafMachine3> (<https://leafmachine.org>)
* **Euler Characteristic Transform:** Ayub, Y., McGuire-Scullen, S., Percival, S., Weaver, W. N., et al. (2026). The Euler Characteristic Transform enables classification of complex plant shapes and prediction of leaf venation from blade geometry. *bioRxiv*. <https://doi.org/10.64898/2026.04.13.718293>
* **Integrative Taxonomy & Species Concepts:** de Queiroz, K. (2007). Species concepts and species delimitation. *Systematic Biology*, 56(6), 879 to 886. <https://doi.org/10.1080/10635150701701083> · Padial, J. M., Miralles, A., De la Riva, I., & Vences, M. (2010). The integrative future of taxonomy. *Frontiers in Zoology*, 7, 16. <https://doi.org/10.1186/1742-9994-7-16> · Zapata, F., & Jiménez, I. (2012). Species delimitation: Inferring gaps in morphology across geography. *Systematic Biology*, 61(2), 179 to 194. <https://doi.org/10.1093/sysbio/sys048> · Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic Learning in a Random World*. Springer. <https://doi.org/10.1007/b106715> · Angelopoulos, A. N., & Bates, S. (2023). Conformal prediction: A gentle introduction. *Foundations and Trends in Machine Learning*, 16(4), 494 to 591. <https://doi.org/10.1561/2200000101>
* ***Packera* Phylogenomics, Polyploidy & Coalescent Delimitation:** Moore-Pollard, E. R., Ellestad, P. A., & Mandel, J. R. (2026). Phylogenomic challenges in polyploid-rich lineages: Insights from paralog processing and reticulation methods using the complex genus *Packera* (Asteraceae: Senecioneae). *Systematic Biology*. <https://doi.org/10.1093/sysbio/syag041> (Dryad: <https://doi.org/10.5061/dryad.bg79cnppn>) · Moore-Pollard, E. R., Jones, D. S., & Mandel, J. R. (2024). Compositae-ParaLoss-1272. *Applications in Plant Sciences*, 12(1), e11568. <https://doi.org/10.1002/aps3.11568> · Jackson, N. D., Carstens, B. C., Morales, A. E., & O'Meara, B. C. (2017). Species delimitation with gene flow. *Systematic Biology*, 66(5), 799 to 812. <https://doi.org/10.1093/sysbio/syw117> · Gerard, D., et al. (2018). Genotyping polyploids from messy sequencing data. *Genetics*, 210(3), 789 to 807. <https://doi.org/10.1534/genetics.118.301468> · Clark, L. V., Lipka, A. E., & Sacks, E. J. (2019). `polyRAD`. *G3*, 9(3), 663 to 673. <https://doi.org/10.1534/g3.118.200913> · Wiens, B. J., & Colella, J. P. (2025). That's Not a Hybrid. *Molecular Ecology Resources*, 25(3), e14039. <https://doi.org/10.1111/1755-0998.14039> · Flouri, T., et al. (2018). Species tree inference with `BPP`. *Molecular Biology and Evolution*, 35(10), 2585 to 2593. <https://doi.org/10.1093/molbev/msy147> · Kornai, D., et al. (2024). Hierarchical heuristic species delimitation under MSC-M (`hhsd`). *Systematic Biology*, 73(6), 1015 to 1037. <https://doi.org/10.1093/sysbio/syae050>
* **Dual-Stream Spatial Nulls, Climate & Rhizosphere Layers:** Nunes, L. A., & Pearson, R. G. (2017). A null biogeographical test for assessing ecological niche evolution. *Journal of Biogeography*, 44(6), 1331 to 1343. <https://doi.org/10.1111/jbi.12910> · Wagner, H. H., & Dray, S. (2015). Moran spectral randomization. *Methods in Ecology and Evolution*, 6(10), 1169 to 1178. <https://doi.org/10.1111/2041-210X.12407> · Clarke, R. T., Rothery, P., & Raybould, A. F. (2002). MLPE distance regression. *JABES*, 7(3), 361 to 372. <https://doi.org/10.1198/108571102320> · Mammola, S., & Cardoso, P. (2020). Kernel density n-dimensional hypervolumes. *Methods in Ecology and Evolution*, 11(8), 986 to 995. <https://doi.org/10.1111/2041-210X.13424> · Karger, D. N., et al. (2021). `CHELSA v2.1`. EnviDat. <https://doi.org/10.16904/envidat.228> · Nauman, T. W., et al. (2024). `SOLUS100`. USDA-NRCS. <https://doi.org/10.15482/USDA.ADC/25033856> · Poggio, L., et al. (2021). `SoilGrids 2.0`. *SOIL*, 7(1), 217 to 240. <https://doi.org/10.5194/soil-7-217-2021> · Shangguan, W., et al. (2017). Global depth to bedrock. *JAMES*, 9(1), 65 to 88. <https://doi.org/10.1002/2016MS000686> · Peters, S. E., et al. (2018). `Macrostrat`. *Geochemistry, Geophysics, Geosystems*, 19(4), 1393 to 1409. <https://doi.org/10.1029/2018GC007467>
* **Botanical Flora & Nomenclature:** Weakley, A. S. (2026). *Flora of the Southeastern United States*. University of North Carolina Herbarium (NCU), Chapel Hill. · Trock, D. K. (2006). *Packera*. In *Flora of North America*, Vol. 20, pp. 570 to 602. Oxford University Press. · Turland, N. J., et al. (2018). *International Code of Nomenclature for algae, fungi, and plants (Shenzhen Code)*. <https://doi.org/10.12705/Code.2018>

<p align="right"><sub><a href="#table-of-contents">↑ Back to Table of Contents</a></sub></p>
