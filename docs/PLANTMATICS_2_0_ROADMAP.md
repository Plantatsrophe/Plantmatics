# Plantmatics 2.0: Universal Vascular-Plant Systematics Platform Roadmap

**Baseline Tag:** `v1.0-packera-monograph` (`UNC-BOT-SOP-2026-04-REV5`, `Schema 20261127`) | **Development Branch:** `v2-dev` (`MIT` License)

I built the first generation of Plantmatics to prove that digitized herbarium sheets and fine-grain rhizosphere layers could resolve notoriously difficult species complexes in North American *Packera* without circular label bias. With the *Packera* monograph baseline frozen under `v1.0-packera-monograph`, all platform development proceeds on `v2-dev` while keeping *Packera* as our permanent regression anchor. At first glance, a temperate herbaceous composite like *Packera dubia* and an allopolyploid fern or micro-organ sedge appear to demand completely different software stacks, yet that difference is superficial because every integrative revision solves the exact same structural problem. Each researcher must isolate homologous organ geometry from archival mounting noise and test ecological or phenological divergence against spatial null models. That evidence then pairs with paralog-screened coalescent or reticulate lineage tests so taxonomic rank clears a symmetric cross-modal gate.

Scaling a Linux research codebase into a community-wide platform across all vascular plants (`Tracheophyta`) requires separating universal evolutionary math from clade-specific and operating-system-specific assumptions. I generalize the vision and biogeography engines alongside the genomics and key-generation layers while preserving our `< 500`-line modular file ceiling and two-tier transactional SQLite WAL architecture. At the same time, I eliminate POSIX-only shell and process-fork bottlenecks so signed installers run at full parallel speed on Windows and macOS alongside Linux behind a **Tauri v2 + React + FastAPI** interface featuring a **Modular Analysis Composer** and offline interactive tutorials.

---

## 1. Locked Architectural Decision Ledger

Every downstream engineering phase follows twelve locked design decisions established during the `Plantmatics 2.0` design review:

| Decision Area | Locked `Plantmatics 2.0` Specification |
| :--- | :--- |
| **1. Repo & `v1.0` Isolation** | Tag `v1.0-packera-monograph` to protect active *Packera* manuscript runs; build `Plantmatics 2.0` on `v2-dev` in this repository with *Packera* retained as a permanent regression testbed. |
| **2. GUI & Compute Stack** | **Tauri v2** native desktop shell (`React` + `TypeScript` + `WebGL`, `< 15 MB` overhead) talking over REST and WebSockets to a local **Python FastAPI** server so one codebase powers both standalone desktop use and remote browser attachment over SSH to lab or `SLURM` HPC GPU servers. |
| **3. Multi-Scale Morphology** | Three-layer hybrid morphology engine combining whole-sheet `LeafMachine3` + `8 BauplanProfiles` with **linked dissecting-scope micro-image slots per voucher** (for perigynia and spikelets alongside spores and mericarps) plus **tabular bench-measurement CSV fusion** into Step 04 Escofier-Pagès MFA. |
| **4. Custom Organ Vision** | Ship an in-GUI **Few-Shot Organ Sidecar Studio** (`50 to 150` boxes or masks on whole sheets or micro-images to train local ONNX extractors) paired with **2-click GUI digital calipers** under our **4-Gate Morphological Trait Validity Audit**. |
| **5. Priority Validation Clades** | Pair *Packera* with five contrasting Phase 2 validation clades: woody branches (*Quercus*) and polyploid ferns (*Asplenium* / *Dryopteris*) alongside micro-organ graminoids (*Carex* / *Dichanthelium*), paired with Southern Hemisphere or tropical lineages (*Eucalyptus* / *Protea* / Andean *Solanum*) and compound-leaved or apomictic eudicots (*Astragalus* / *Fraxinus* / *Rubus* / *Crataegus*) on our path to `12` clades (`Tracheophyta-12` including gymnosperms) by release. |
| **6. Geospatial Provisioning** | Default to windowed **Cloud-Optimized GeoTIFF (`/vsicurl/` STAC)** bounding-box streaming anywhere on Earth while the Asset Manager offers 1-click full offline **Regional Data Packs** (such as `CONUS-Pack`) and drag-and-drop custom local GeoTIFFs or shapefiles. |
| **7. Taxonomic & Authority Engine** | Synthesize **WCVP (POWO)** and **World Ferns** alongside **Tropicos** for synonymy and native TDWG ranges; auto-mine `IPNI` taxon authors and `Bionomia ORCID` type-determiner graphs into an editable GUI Gold/Silver table while isolating the active user's determinations as `Tier_1b_Author_Hypothesis` (`0.75` weight). |
| **8. Genomics & Evolutionary Modes** | Support 4-tier molecular intake (`Angiosperms353` via Kew API and `GoFlag 451` alongside custom Hyb-Seq or RADseq VCFs plus Sanger FASTAs and zero-DNA fallback) across four explicit evolutionary engines: **Bifurcating Sexual MSC** and **Allopolyploid Subgenome Reticulation** alongside **Apomictic Clonal Microspecies** and **Homoploid Syngameons**. |
| **9. Modular Analysis Composer** | Center customization on **which stages and statistical tests to run** alongside **which models and taxa or custom data layers to include** under a dynamic-denominator gate: partial-modality runs unlock full MisID triage and niche maps or keys, whereas formal species-rank splits require at least two corroborating streams or verified allopatry while non-standard expert cutoffs stamp an `Exploratory Custom-Threshold` badge onto outputs. |
| **10. Strictly Vouchered Curation** | Include local DSLR/flatbed scan + spreadsheet/OCR ingestion alongside 2-click scale rescue and mask editing; persist edits in an ORCID-stamped SQLite `curatorial_actions_ledger` with Symbiota and Specify 7 alongside BRAHMS DwC export plus printable annotation slips; exclude unvouchered citizen-science field photos (`iNaturalist`) so `100%` of records stay tied to physical vouchers. |
| **11. Monograph, IUCN & Peer Review** | Ship multi-style dichotomous (`FSUS` and `FNA` alongside `PhytoKeys` and `Systematic Botany`) + `DELTA`/`Lucid` multi-access keys alongside ICN *"Specimens Examined"* and `TaxPub`/Word/LaTeX protologue drafts; pair dynamic Methods + **GBIF Derived Dataset DOIs** with automated **IUCN Criterion B (`EOO`/`AOO`)** and cryptographic locality redaction plus `.plantmatics` `RO-Crate` bundles with zero-compute **Reviewer Reader Mode**. |
| **12. Packaging, Tutorials & Plugins** | Keep `100%` **MIT** licensing; publish **dual-flavor signed installers** per OS (`~450 MB` Fast Core Installer + `~2.5 GB` Complete Air-Gapped Offline Bundle) plus Apptainer/Docker HPC images; ship offline `3`-minute sandbox tutorials and goal-driven recipes alongside *"Why This Verdict?"* drawers with `i18n` (`EN`/`ES`/`PT`/`FR`) and a **`.pmplugin` Community Bauplan & Sidecar Hub**. |

---

## 2. Target Four-Layer System Topology

```mermaid
flowchart TD
    subgraph UI["Layer 1: Cross-Platform GUI and Curatorial Bench (Tauri v2 + React + WebGL)"]
        W1["Project Wizard and Goal Recipes with Multilingual Offline Tutorials"]
        W2["Modular Analysis Composer (Select Stages and Models Alongside Taxa and Layers)"]
        W3["Deep-Zoom Sheet and Dissecting-Scope Micro-Image Bench + Digital Calipers"]
        W4["Few-Shot Organ Sidecar Studio (Gated by 4-Gate Trait Validity Audit)"]
        W5["Integrative Triage Bench Alongside Publication Studio and Reader Mode"]
    end

    subgraph Engine["Layer 2: OS-Agnostic Execution Core (Localhost FastAPI + Pure-Python DAG)"]
        API["FastAPI + WebSocket Job Server (Desktop Local or Remote SSH HPC Attach)"]
        DAG["Pure-Python LPT Dynamic-Denominator DAG Engine (Replaces Bash)"]
        WR["Cross-OS Warm-R Pool (AF_UNIX on POSIX / Loopback TCP + PSOCK on Windows)"]
        ONNX["Hardware-Matched ONNX Runtime (CUDA / Apple Core ML / Windows DirectML / CPU)"]
    end

    subgraph Plugins["Layer 3: Pluggable Vascular-Plant Domain Registries (.pmplugin Hub)"]
        BP["8 BauplanProfiles + Micro-Organ Sidecars + Bench CSV MFA Fusion"]
        ENV["Global /vsicurl/ STAC COG Streaming + Offline Regional Packs + User GeoTIFFs"]
        GEN["Universal Bait-Kit Registry + 4 Evolutionary Modes (MSC / Allopolyploid / Apomict / Syngameon)"]
        OUT["Ontology Keys (FSUS / FNA / Lucid) + Protologue Scaffolder + IUCN EOO/AOO Redaction"]
    end

    subgraph Store["Layer 4: Relational Storage and Reproducible Archives"]
        DB[("Two-Tier SQLite WAL (Schema 20270101)\ncanonical_taxon + micro_organ_images + curatorial_actions_ledger")]
        ROC["Portable .plantmatics RO-Crate Study Bundles + Minted GBIF Derived DOIs"]
    end

    UI <-->|"REST + Live WebSocket Telemetry"| API
    API --> DAG
    DAG --> WR
    DAG --> ONNX
    WR --> Plugins
    ONNX --> Plugins
    Plugins <--> DB
    DB --> ROC
```

---

## 3. Audit of Couplings and Refactoring Targets

Before modifying engine code, I mapped every place where `REV5` modules assume *Packera* morphology or CONUS geospatial layers alongside POSIX operating-system primitives so each seam upgrades cleanly under our `64+` stage-aligned verification suites in [`run_audit.py`](../tests/run_audit.py).

| Architectural Domain | Active Coupled Modules | Baseline Assumption (`REV5`) | Generalized `Plantmatics 2.0` Abstraction |
| :--- | :--- | :--- | :--- |
| **SQLite Identifiers & Themes** | [`db_schema.py`](../plantmatics/core/db/schema/db_schema.py) · [`db_r_env_parallel.R`](../plantmatics/core/r_bridge/db_r_env_parallel.R) · [`theme_plantmatics_pub.R`](../plantmatics/figures/shared/theme_plantmatics_pub.R) | Column names like `canonical_packera` and helpers like `plantmatics_par_lapply()` carry genus-specific tokens. | Migrate Schema `20270101` to `canonical_taxon` and `plantmatics_par_lapply()` with compatibility views plus new `micro_organ_images` and `curatorial_actions_ledger` Tier A tables. |
| **Organismal Vision & Micro-Morphology** | [`step02_rosette_organismal_readout.py`](../plantmatics/vision/morphology/step02_rosette_organismal_readout.py) · [`step02_leaf_zone_classifier.py`](../plantmatics/vision/morphology/step02_leaf_zone_classifier.py) · [`step02_botanical_extractors.py`](../plantmatics/vision/morphology/step02_botanical_extractors.py) | Assumes whole-sheet herbaceous basal-rosette to cauline shoots with simple or pinnatisect blades. | Dispatch `BauplanProfile` plugins across `8` vascular growth forms paired with per-voucher dissecting-scope micro-image slots and tabular bench-trait MFA blocks. |
| **Reproductive Phenophase Vision** | [`capitulum_phenology_classifier.py`](../plantmatics/vision/sidecars/capitulum_phenology_classifier.py) | Scores yellow floret saturation and white pappus bristle luminance on Asteraceae capitula. | Generalize into a multi-clade `ReproductivePhenophaseSidecar` scoring buds and open flowers alongside cones or spikelets as well as fertile sori and fruits. |
| **Taxonomic Authority & Synonymy** | [`config_resolvers.py`](../plantmatics/core/config/config_resolvers.py) · [`step01_determiner_surnames.py`](../plantmatics/harvest/authority/step01_determiner_surnames.py) · [`harvester.py`](../plantmatics/harvest/intake/harvester.py) | Embeds static Senecioneae specialist regexes and *Senecio* or *Cineraria* basionym rules. | Synthesize WCVP and World Ferns alongside Tropicos while auto-mining IPNI authors and Bionomia ORCID graphs into an editable GUI Authority Manager. |
| **Biogeography, Soil Depth & Cartography** | [`download_environmental_layers.py`](../plantmatics/ecology/layers/download_environmental_layers.py) · [`edaphic_fine_grain_utils.R`](../plantmatics/ecology/edaphic/edaphic_fine_grain_utils.R) · [`basemap_canonical_na.R`](../plantmatics/figures/shared/basemap_canonical_na.R) | Defaults to CONUS `SSURGO` and `SOLUS100` (`0 to 15 cm` shallow roots) paired with US EPA ecoregions and `EPSG:5070` maps. | Default to `/vsicurl/` STAC global COG windows (`CHELSA` and `SoilGrids 0 to 200 cm` plus `FABDEM` and `TDWG`) paired with growth-form soil depth curves and offline Regional Packs alongside user GeoTIFFs and Equal-Area auto-CRS. |
| **Circular Phenology Models** | [`step05_circular_hopkins_models.R`](../plantmatics/ecology/niche_and_sdm/step05_circular_hopkins_models.R) | Models temperate Northern Hemisphere spring thermal progression (`DOY 30 to 220`). | Add hemisphere-unwrapped solar declination and moisture-pulse covariates for Southern Hemisphere and Mediterranean floras alongside monsoonal and tropical bimodal taxa. |
| **Genomic Bait Kits & Evolutionary Modes** | [`ena_paraloss_discovery.py`](../plantmatics/genomics/download/ena_paraloss_discovery.py) · [`step06_rad_paraloss_homology.py`](../plantmatics/genomics/ingest/step06_rad_paraloss_homology.py) · [`06_genomic_phylogenomics.R`](../plantmatics/genomics/phylo/06_genomic_phylogenomics.R) | Targets `Compositae-ParaLoss-1272` nuclear exons under sexual bifurcating MSC and polyploid dosages. | Support `Angiosperms353` and `GoFlag 451` alongside custom Hyb-Seq or RADseq VCFs and Sanger alignments across Sexual MSC and Allopolyploid Reticulation alongside Apomictic Clonal and Homoploid Syngameon engines. |
| **Dichotomous Key & Monograph Priors** | [`fsus_botanical_priors.py`](../plantmatics/publication/keys/fsus_botanical_priors.py) · [`fsus_nomenclature_geo.py`](../plantmatics/publication/keys/fsus_nomenclature_geo.py) | Couples prose translation to curated *Packera* trait dictionaries and Southeastern US province codes. | Drive multi-style dichotomous and `DELTA`/`Lucid` multi-access keys plus ICN *"Specimens Examined"* and `TaxPub` protologues from empirical SQLite quantiles mapped onto Plant Ontology (`PO`/`PATO`) templates. |
| **Orchestration & Windows Parallelism** | `plantmatics run-dag` · [`r_stage_daemon.py`](../plantmatics/core/runtime/r_stage_daemon.py) · [`db_r_env_parallel.R`](../plantmatics/core/r_bridge/db_r_env_parallel.R) | Uses Bash scripts and Unix domain sockets paired with `/proc` RSS reads and `parallel::mclapply()` (`1` core fallback on Windows). | Add pure-Python `engine_dag.py` alongside localhost TCP Warm-R transport with cross-OS RSS caps and persistent PSOCK R worker pools on Windows. |

---

## 4. Pillar 1: Generalizing Across All Vascular Plants (`Tracheophyta`)

### 4.1 Multi-Scale Morphology: Eight Bauplans, Micro-Images, and Bench Trait Fusion
A universal vascular-plant platform fails if it forces every specimen through a `3200 px` herbaceous rosette-to-cauline template. Mounted *Quercus* canopy branches lack basal root crowns, whereas species boundaries in *Carex* (`2,000+` species) or *Asplenium* hinge on `2 mm` perigynium beaks and achene ribs alongside indusia or spore surfaces that whole-sheet scans cannot resolve optically.

Step 02 through Step 04 expand into a **Three-Layer Multi-Scale Morphology Engine**:

1. **Layer A: Whole-Sheet `LeafMachine3` + Eight Declarative `BauplanProfiles` (`config/bauplans/*.yaml`):**
   * *Herbaceous Rosette-to-Cauline Eudicot* (*Packera* and *Boechera* alongside *Viola* and *Plantago*): Full crown detection and basal versus cauline `s_dev` ontogenetic reaction norms alongside root or stolon habit scoring.
   * *Herbaceous Cauline-Only Shoot* (*Solidago* and *Asclepias* alongside *Mentha* and *Gentiana*): Nodal phyllotaxy series (`lower` and `mid` to `upper` cauline zones) without requiring a basal rosette baseline.
   * *Woody Simple-Leaved Branch* (*Quercus* and *Salix* alongside *Vaccinium* and *Eucalyptus*): Disables cut-stem stature quarantine and treats mounted twigs as mature canopy cohorts while emphasizing blade venation and `ECT` lobing alongside petiole geometry and twig or bud vestiture.
   * *Compound-Leaved Eudicot & Liana* (*Astragalus* and *Fraxinus* alongside *Rubus* and *Juglans*): Hierarchical compound-organ graphs that separate whole-leaf outlines from terminal-leaflet and lateral-leaflet `EFA`/`ECT` homology alongside rachis internode proportions.
   * *Graminoid & Cyperoid Culm* (*Carex* and *Dichanthelium* alongside *Poa* and *Juncus*): Prioritizes inflorescence branching and culm-to-sheath or ligule geometry while routing spikelet and perigynium diagnostics to Layer B micro-images.
   * *Petaloid & Geophytic Monocot* (*Trillium* and *Allium* alongside *Sisyrinchium* and *Platanthera*): Extracts bulb or corm tunic architecture alongside tepal geometry and bract-to-scape proportions.
   * *Lycophyte & Monilophyte Frond* (*Asplenium* and *Dryopteris* alongside *Isoetes* and *Lycopodium*): Separates sterile trophophylls from dimorphic fertile sporophylls while extracting stipe-to-rachis ratios and pinna dissection order (`1`-pinnate to `4`-pinnatisect) alongside sorus geometry and rhizome palea texture.
   * *Gymnosperm Shoot & Cone* (*Pinus* and *Abies* alongside *Juniperus* and *Ephedra*): Replaces closed-contour EFA dominance on high-aspect needles with needle dimension and fascicle-count extractors alongside imbricate scale-leaf texture and ovulate cone or seed-wing morphometrics.
2. **Layer B: Linked Dissecting-Scope Micro-Image Slots & Few-Shot Organ Sidecar Studio:** Tier A SQLite table `micro_organ_images` (keyed on `(catalogNumber, plant_individual_id, micro_image_id)`) links dissecting-scope or macro-lens micrographs (calibrated via embedded micron/millimeter scale bars or 2-click digital calipers) directly to their parent herbarium sheet. Inside the GUI **Few-Shot Organ Sidecar Studio**, researchers annotate `50 to 150` boxes or polygon masks on whole sheets or micro-images to train a local ONNX sidecar and test it immediately against our **4-Gate Morphological Trait Validity Audit** ([`audit_morphological_traits.py`](../plantmatics/vision/rescore_and_audit/audit_morphological_traits.py)). Our gatekeeper automatically quarantines any custom trait that fails exsiccatae duplicate repeatability (`ICC(1,1)`) or herbarium nuisance $\eta^2$ alongside perturbation `CCC` or type/Gold positive controls before Step 04 begins.
3. **Layer C: Tabular Bench-Measurement Matrix Fusion:** Researchers import curated CSV spreadsheets of microscopic or anatomical bench measurements (such as stomatal guard-cell length and spore diameter alongside mericarp oil-tube counts and trichome branching) that join automated vision descriptors as an orthogonal `Bench_Anatomy_Block` inside Step 04 Escofier-Pagès Multiple Factor Analysis (`MFA`) so singular-value block scaling prevents one high-column table from overpowering outline or topological blocks.

### 4.2 Hybrid Global Geospatial Streaming, Soil Depth Curves, and All-Biome Phenology
Step 05 combines zero-setup global accessibility with maximum regional edaphic precision:

* **Default `/vsicurl/` STAC Windowed Streaming + Offline Regional Packs:** By default, Step 05 streams and caches strictly the buffered accessible-`M` bounding box (`20 to 100 MB`) over HTTP range requests from global Cloud-Optimized GeoTIFF catalogs (`CHELSA v2.1` `1 km` climate and `SoilGrids 2.0` `250 m` soil horizons from `0 to 200 cm` alongside `FABDEM` `30 m` bare-earth terrain). Those physical grids pair with `GLiM` and `Macrostrat` lithology alongside `WWF / RESOLVE` global ecoregions and `TDWG WGSRPD` native polygons. For intensive continental monographs, the Asset Manager provides 1-click full offline downloads of Regional Data Packs (including our `19 GB` `CONUS-Pack` with `SSURGO` and `SOLUS100` alongside `USGS SGMC` and `NWI`), whereas the Custom Layer Importer ingests user GeoTIFFs and shapefiles with automatic CRS reprojection and collinearity (`|r| <= 0.70`, `VIF <= 5.0`) screening.
* **Bauplan-Driven Rhizosphere Depth Integration:** Shallow fibrous herbs integrate `0 to 15 cm` soil horizons, whereas taprooted perennials and subshrubs integrate `0 to 60 cm` horizons and deep-rooted woody trees (*Quercus* or *Eucalyptus*) integrate `0 to 200 cm` horizons automatically.
* **Global Equal-Area Cartography and All-Biome Circular Phenology:** Map plates auto-project onto cohort-centered Lambert Azimuthal Equal-Area (`LAEA`) or Equal Earth coordinates outside North America. A clade-agnostic `ReproductivePhenophaseSidecar` stages active anthesis or sporulation across flowers and spikelets alongside cones and sori while Step 05 circular Hopkins models unwrap day-of-year against hemisphere solar declination and moisture-pulse covariates so austral summers (`December to February`) and tropical bimodal wet seasons fit cleanly.

### 4.3 Universal Taxonomic Backbones, Genomics Kits, and Four Plant Evolutionary Modes
* **Multi-Backbone Taxonomic & Specialist Bootstrap:** Step 01 synthesizes **WCVP (POWO)** and **World Ferns** alongside **Tropicos** to resolve homotypic and heterotypic synonymy plus native TDWG distributions for every vascular lineage. During project setup, the wizard queries `IPNI` protologue authors and `Bionomia ORCID` specimen-determination graphs to pre-populate candidate `Tier_1_Gold` and `Tier_2_Silver` specialists for user confirmation while automatically routing the active investigator's own determinations into `Tier_1b_Author_Hypothesis` (`0.75` falsifiable discovery weight).
* **Universal Molecular Intake and Four Evolutionary Delimitation Engines:** Step 06 natively harvests and aligns **`Angiosperms353`** (via the Kew Tree of Life API) and **`GoFlag 451`** (ferns and lycophytes alongside gymnosperms) paired with custom family Hyb-Seq alignments and unreferenced RADseq VCFs alongside plastomes and Sanger FASTAs while the pipeline degrades cleanly when no molecular data exist. Researchers select (or let ploidy and heterozygosity diagnostics recommend) among four evolutionary engines:
  1. *Bifurcating Sexual MSC Mode:* Contig-split OOF $\widehat{gdi}$ and `BPP`/`hhsd` with Clarke MLPE/MSR spatial IBD null gates.
  2. *Allopolyploid Subgenome Reticulation Mode* (*Asplenium* and *Dryopteris*): Homeolog paralog phasing paired with network quartet concordance and diploid progenitor-to-allopolyploid derivative triage (`2n` / `CCDB` cytotype barrier integration).
  3. *Apomictic & Agamospermous Complex Mode* (*Rubus* and *Crataegus* alongside *Taraxacum* and *Boechera*): Detects fixed-heterozygosity clonal lineages and odd-ploid cytotypes alongside facultative sexual core ancestors to delimit stabilized agamospermous microspecies versus local single-clone sports without forcing panmictic Hardy-Weinberg assumptions.
  4. *Homoploid Syngameon Mode* (*Quercus* and *Salix*): Accounts for localized neutral introgression ($f_b > 0$) across porous contact zones while testing whether adaptive morphological and rhizosphere boundaries remain cohesive outside narrow `<= 25 km` hybrid swarms.

---

## 5. Pillar 2: Cross-Platform Engine and Dual-Flavor Installers (Windows and macOS alongside Linux)

### 5.1 Eliminating POSIX Lock-In and Single-Core Windows Fallbacks
1. **Pure-Python Dynamic DAG Orchestrator (`plantmatics/pipeline/dag/engine_dag.py`):** Implements run-scoped dynamic-denominator stage orchestration in pure cross-platform Python (`< 400` lines) using content-addressed cache paths and NTFS-safe hardlinks or atomic file copies replacing legacy POSIX Bash runners completely.
2. **Cross-OS Warm-R Daemon and Native Windows Parallel R Pools:** Upgrades [`r_stage_daemon.py`](../plantmatics/core/runtime/r_stage_daemon.py) to pair POSIX `AF_UNIX` sockets with authenticated localhost TCP (`127.0.0.1`) on Windows and cross-OS RSS memory recycling. Upgrades [`db_r_env_parallel.R`](../plantmatics/core/r_bridge/db_r_env_parallel.R) (`plantmatics_par_lapply()`) so Windows workstations dispatch across persistent PSOCK R worker clusters with `L'Ecuyer-CMRG` per-item seeding rather than dropping to `1` thread.
3. **Universal Hardware GPU Dispatch:** Auto-selects `CUDAExecutionProvider` (Linux and Windows NVIDIA) or `DmlExecutionProvider` (Windows DirectML across AMD Radeon and Intel Arc alongside NVIDIA GPUs) alongside `CoreMLExecutionProvider` (macOS Apple Silicon `M1` to `M4`) with `CPUExecutionProvider` fallback.

### 5.2 Dual-Flavor Hermetic Installers and Code Signing
Pre-compiled binary environments built with **`rattler-build` / `pixi-pack` (`conda-forge` + `bioconda`)** and `uv` isolate Python `3.12` and R `4.5` (with `sf` and `terra` alongside `Momocs` and `mclust` plus `ragg` across all `45` validated packages) paired with `GDAL`/`PROJ`/`GEOS` and phylogenomic binaries (`minimap2` and `iqtree2` alongside `astral-pro3` and `Dsuite` plus `mafft`) from any system installation. Every GitHub Actions release publishes **two installer flavors per operating system** alongside HPC containers:

| Target Platform | Flavor A: Fast Core Installer (`~450 MB`) | Flavor B: Complete Air-Gapped Bundle (`~2.5 GB`) | Code Signing & HPC Containers |
| :--- | :--- | :--- | :--- |
| **Windows 10 / 11 (`x86_64`)** | Signed `.msi` / `.exe` (`winget` ready) + resumable first-launch ONNX manager | Full offline `.exe` / `.zip` pre-packing all SHA-256 verified ONNX weights for museum or field laptops | SignPath OSS or UNC Authenticode signing + Tauri delta updater |
| **macOS `14+` (`arm64` & `x86_64`)** | Notarized `.dmg` (`Plantmatics.app`) + Homebrew Cask + resumable ONNX manager | Full offline notarized `.dmg` pre-packing Core ML / ONNX model checkpoints | Apple Developer ID signature + Hardened Runtime notarization |
| **Linux (`x86_64` & `aarch64`)** | `.AppImage` + `.deb` / `.rpm` + Flatpak + resumable ONNX manager | Full offline `.AppImage` / `.tar.zst` bundle with embedded ONNX models | GPG-signed repos + **Apptainer / Singularity & Docker** images for `SLURM` clusters |

---

## 6. Pillar 3: GUI Workspaces, Modular Analysis Composer, Curation, and Tutorials

### 6.1 Modular Analysis Composer and Scientific Rigor Guardrails
Researchers come to Plantmatics with diverse goals: one curator wants rapid herbarium MisID cleanup and a dichotomous key from existing scans without ecology or DNA, whereas another wants a 5-stream genus monograph with custom drone soil rasters and `Angiosperms353` trees. The GUI centers on a **Modular Analysis Composer** paired with three-tier progressive model controls:

* **Select What to Run, Which Taxa to Scope, and Which Layers to Import:** Visual toggle cards let users enable or skip any pipeline modality (`Harvest` and `Whole-Sheet & Micro Vision` alongside `Morphometrics` and `Rhizosphere Niche & SDM`, paired with `Circular Phenology` and `Phylogenomics & Cytology` plus `Variety Resurrection` and `Orphan or Novel Discovery` alongside `Keys & Monograph Scaffolder`). Users likewise pick specific algorithms (such as `Spatial RF` + `MaxEnt` versus fast point-niche `Nunes-Pearson` without continuous raster projection, or `ASTRAL-Pro3` + `Allopolyploid` mode) and subset focal taxa interactively while importing custom local scans alongside bench CSVs or user GeoTIFFs.
* **Dynamic-Denominator Scientific Guardrails:** Single-modality or two-modality runs execute cleanly and unlock full exploratory clustering and herbarium MisID triage alongside niche surfaces and identification keys. Formal species-rank splitting and resurrection calls remain governed by our symmetric multi-modality gate (requiring at least two independent corroborating streams or verified biological allopatry). Inside the 3-tier settings drawer (`Preset` and `Guided` up to `Expert`), data-leakage bugs (such as disabling out-of-fold cross-validation or spatial IBD nulls) stay hard-blocked, whereas custom expert cutoffs automatically stamp a transparent `Exploratory Custom-Threshold` badge onto exported reports and generated methods prose.

### 6.2 Strictly Vouchered Herbarium Bench Curation
To maintain museum-grade physical reproducibility, Plantmatics 2.0 restricts intake strictly to physical herbarium vouchers and verified field collections (excluding unvouchered citizen-science `iNaturalist` photos) and equips curators with four interactive bench tools:
1. **Local Unpublished Specimen Importer:** Drag-and-drop intake for local `TIFF` or `JPEG` alongside `PNG` or `WebP` scans paired with field spreadsheets or local OCR label-draft parsing.
2. **Deep-Zoom Sheet Canvas, 2-Click Scale Rescue & Mask QC (`OpenSeadragon`):** Click two points on a scale bar or stamp when automated ruler calibration fails and measure organs with 2-click digital calipers while trimming or excluding damaged leaf or micro-organ masks directly on screen.
3. **Append-Only ORCID Curatorial Ledger & Herbarium Write-Back:** Every human determination approval or override alongside every mask edit records to Tier A `curatorial_actions_ledger` (with curator ORCID and timestamp plus rationale) and exports **Symbiota and Specify 7 alongside BRAHMS Darwin Core determination CSVs** paired with formatted archival **herbarium annotation slips** (`PDF` and `300-DPI PNG`).
4. **Community `.pmplugin` Bauplan & Sidecar Hub:** 1-click browser and importer inside the GUI for sharing and installing community-trained `.pmplugin` bundles (hosted on Zenodo or Hugging Face) that package a `BauplanProfile` and ONNX weights alongside an embedded cryptographically signed 4-Gate Trait Validity Audit scorecard.

### 6.3 Publication, Conservation, and Peer-Review Studio
* **Multi-Style Keys & Monograph Scaffolder:** Exports dichotomous keys in `FSUS` and `Flora of North America` alongside `PhytoKeys` and `Systematic Botany` styles paired with interactive `DELTA` / `Lucid` multi-access web keys. The studio also formats hierarchical ICN *"Specimens Examined"* paragraphs (marking GUI-verified sheets with `!`) and comparative sister-taxon diagnosis tables alongside `TaxPub` XML and Word (`.docx`) or LaTeX protologue drafts.
* **Dynamic Methods Generator & GBIF Derived Dataset DOIs:** Automatically writes a complete *"Materials and Methods"* narrative and `.bib` file matching the exact active modules from the Analysis Composer while minting a **GBIF Derived Dataset DOI** so every contributing herbarium receives formal citation credit.
* **Automated IUCN Red List (`EOO`/`AOO`) & Cryptographic Locality Protection:** Computes post-purification **IUCN Criterion B** `Extent of Occurrence (EOO)` and `2 x 2 km` `Area of Occupancy (AOO)` metrics alongside NatureServe `G1` to `G5` rank estimates while the exporter encrypts raw coordinates and applies `0.1 deg` grid fuzzing across public exports for poaching-sensitive taxa.
* **Portable `.plantmatics` RO-Crate Bundles & Zero-Compute Reviewer Reader Mode:** Packages any study into a single Zenodo/Dryad-ready `.plantmatics` archive that journal reviewers and collaborators can open in **Reader Mode** on any laptop to inspect every voucher mask and type comparison alongside niche null curves and delimitation gates without re-running compute.

### 6.4 Intuitive Multilingual Tutorials and Onboarding
* **Offline `3`-Minute Sandbox Walkthroughs:** Bundles lightweight `15 to 20`-voucher micro-cohorts across contrasting bauplans (*Packera* and *Quercus* alongside *Asplenium*) with interactive spotlight coach marks that run completely offline right after installation.
* **Goal-Driven Workflow Recipes:** Interactive cards (*"Clean herbarium misidentifications"* and *"Test a putative new species"* alongside *"Evaluate historical varieties"* and *"Build a floristic key"*) pre-configure the Modular Analysis Composer and walk researchers step by step on their own genus.
* **"Why This Verdict?" Drawers & Multilingual (`i18n`) UI:** Plainspoken evidentiary drawers and illustrated botanical glossary cards explain every statistical metric in field-botany terms across externalized `i18n` locales (`English` and `Spanish` alongside `Portuguese` and `French`).

---

## 7. Six-Phase Execution Roadmap (`v2-dev`)

Every phase below ships self-contained, testable increments while keeping `.venv/bin/python tests/run_audit.py` green and enforcing `< 500`-line modular file ceilings across Python and R alongside TypeScript.

| Phase | Core Engineering Deliverables | Exit Criteria & Verification Gate |
| :--- | :--- | :--- |
| **Phase 1: Tag `v1.0`, OS Decoupling & Schema `2027` Core** | Tag `v1.0-packera-monograph` and branch `v2-dev`; implement pure-Python dynamic-denominator `engine_dag.py`; add localhost TCP + cross-OS RSS probes to `r_stage_daemon.py` and Windows PSOCK pools to `db_r_env_parallel.R`; migrate SQLite to Schema `20270101` (`canonical_taxon` compatibility columns/views + `micro_organ_images` + `curatorial_actions_ledger`); enable CUDA / DirectML / Core ML auto-dispatch. | Full `run_audit.py` suite passes natively on Linux and macOS (`arm64`) alongside native Windows (`NTFS`, zero WSL) with bit-exact `1`-vs-`N` R and Python worker parity and zero *Packera* regression drift. |
| **Phase 2: Multi-Scale Bauplans, Global COGs & 4 Evolutionary Modes** | Ship `8` `BauplanProfile` plugins and multi-clade `ReproductivePhenophaseSidecar` paired with dissecting-scope micro-image slots and bench-CSV MFA fusion; add `/vsicurl/` STAC global COG streaming (`CHELSA` and `SoilGrids 0 to 200 cm` plus `FABDEM` and `TDWG`) alongside user GeoTIFF ingestion with Equal-Area auto-CRS and austral/tropical circular phenology; add WCVP + World Ferns + Tropicos + IPNI/Bionomia authority engine; add `Angiosperms353` / `GoFlag 451` intake with Allopolyploid and Apomictic alongside Syngameon modes. | Automated cross-clade integration tests pass across *Packera* plus all `5` priority validation groups (*Quercus* and *Asplenium* alongside *Carex*, paired with *Eucalyptus* or Andean *Solanum* and *Astragalus* or *Rubus*). |
| **Phase 3: FastAPI Backend, Vouchered Curation & Monograph Engine** | Build `plantmatics/gui_backend/` (FastAPI + WebSockets with Modular Analysis Composer planner and remote SSH HPC attach); build local scan + spreadsheet/OCR importer alongside scale-rescue persistence and ORCID `curatorial_actions_ledger` with Symbiota/Specify 7/BRAHMS DwC export plus printable annotation slips; build multi-style + `DELTA`/`Lucid` keys alongside ICN *"Specimens Examined"* and `TaxPub`/Word/LaTeX scaffolder; add GBIF Derived-DOI Methods builder paired with IUCN `EOO`/`AOO` locality encryption and `.plantmatics` `RO-Crate` packager. | Headless API and CLI verification suites confirm partial-modality Composer guardrails and lossless concurrent SQLite curation writes alongside cryptographic locality redaction and valid `TaxPub` / `RO-Crate` exports. |
| **Phase 4: Tauri v2 GUI, Sidecar Studio & Multilingual Tutorials** | Build Tauri v2 + React/TypeScript frontend across all workspaces: Project & Authority Wizard and Goal-Driven Recipes alongside Modular Analysis Composer and `OpenSeadragon` Deep-Zoom Sheet & Micro-Image Bench (with 2-click scale rescue and digital calipers plus mask editor); ship **Few-Shot Organ Sidecar Studio** (under 4-Gate Trait Validity Audit gating) and `.pmplugin` Community Hub alongside Integrative Triage & Publication Studio; ship zero-compute Reviewer Reader Mode paired with *"Why This Verdict?"* drawers and `i18n` (`EN`/`ES`/`PT`/`FR`) alongside `3` offline tutorial micro-cohorts. | End-to-end Playwright GUI tests complete all `3` offline sandbox tutorials in `< 3` minutes on `16 GB` RAM machines while verifying 4-Gate rejection of noisy synthetic sidecars and passing WCAG accessibility checks. |
| **Phase 5: Dual-Flavor Cross-OS Installers & Automated Code Signing** | Assemble relocatable `rattler-build` / `pixi-pack` Python `3.12` + R `4.5` (`45` pkgs) + `GDAL` + bio-binary bundles; build Resumable Asset & Regional Data-Pack Manager; configure GitHub Actions release matrix producing **Fast Core (`~450 MB`)** and **Complete Air-Gapped Offline (`~2.5 GB`)** installers for Windows (`.msi`/`.exe` Authenticode signed) and macOS (notarized `.dmg` + Homebrew Cask) alongside Linux (`.AppImage`/`.deb` + Flatpak) and Apptainer or Docker HPC images. | Automated cold-boot clean-VM smoke tests on fresh Windows 11 (including complete air-gapped offline mode) and macOS alongside Ubuntu LTS install cleanly without security warnings or pre-installed Python/R toolchains. |
| **Phase 6: "Tracheophyta-12" Empirical Benchmark & `2.0.0` Launch** | Execute and audit the full **12-Clade Vascular Plant Benchmark ("Tracheophyta-12")** spanning lycophytes and ferns alongside conifers and graminoids, paired with petaloid monocots and compound-leaved or apomictic lineages plus woody syngameons and Southern Hemisphere clades alongside *Packera*; publish flagship `.pmplugin` packs to the Community Hub and release `Plantmatics 2.0.0` alongside the software manuscript. | All `12` vascular plant benchmark cohorts pass Gate 1 to Gate 4 repeatability and Dual-Stream false-split controls; signed `2.0.0` packages and `.plantmatics` reader archives go live. |
