[![Plantmatics: Universal Vascular-Plant Systematics Platform](docs/readme_assets/plantmatics_banner.png "Plantmatics")](https://github.com/Plantatsrophe/Plantmatics)

**Automated herbarium phenotyping and integrative species delimitation across all vascular plants.** I built **Plantmatics** at the UNC-Chapel Hill Herbarium (`NCU`) as a cross-platform desktop studio paired with a seven-stage analytical engine. It unites herbarium computer vision and multi-scale morphometrics alongside global rhizosphere soils and all-biome phenology plus cytology and phylogenomics into reproducible taxonomic revisions and editable dichotomous keys.

[![License: AGPL-3.0](https://img.shields.io/badge/License-AGPL_v3.0-blue.svg)](LICENSE)
[![Version: 1.4.2](https://img.shields.io/badge/Plantmatics-1.4.2-10B981.svg)](CHANGELOG.md)
[![Desktop: Windows · macOS · Linux](https://img.shields.io/badge/Desktop-Windows%20%C2%B7%20macOS%20%C2%B7%20Linux-1F4E79.svg)](docs/INSTALLATION.md)
[![Vision: LeafMachine3 ONNX](https://img.shields.io/badge/Vision-LeafMachine3_ONNX-2E7D32.svg)](https://leafmachine.org)

<p align="center">
  <a href="#plantmatics-studio-desktop-app">Desktop Studio</a> ·
  <a href="#installation">Install</a> ·
  <a href="#quick-start">Quick Start</a> ·
  <a href="#universal-vascular-plant-architecture-12-bauplans">12 Bauplans</a> ·
  <a href="#tracheophyta-12-empirical-benchmark">Tracheophyta-12</a> ·
  <a href="#how-the-scientific-engine-works">Scientific Engine</a> ·
  <a href="#empirical-figure-gallery">Figure Gallery</a> ·
  <a href="#documentation-and-developer-resources">Docs</a> ·
  <a href="#acknowledgments-and-citation">Citation</a>
</p>

**Principal Investigator:** J. Brandon Fuller (Department of Biology, University of North Carolina at Chapel Hill) · **Faculty Advisor:** Dr. Alan S. Weakley (Director, UNC Herbarium [`NCU`]) · **Install Guide:** [`docs/INSTALLATION.md`](docs/INSTALLATION.md) · **Changelog:** [`CHANGELOG.md`](CHANGELOG.md) · **Citation:** [`CITATION.cff`](CITATION.cff)

---

## Plantmatics Studio Desktop App

I built **Plantmatics Studio** so herbarium curators and systematists can run the complete seven-stage integrative workflow inside one native desktop app on Windows and macOS alongside Linux. Every background process stays out of sight while visual progress bars track downloads and analytical runs. On first launch, a **Setup & Model Installer** defaults to **Full Complete Install** for all `8` verified vision models and global reference packs, whereas a single Gear (`⚙`) **Settings** dialog holds appearance themes and `5` interface languages (`English` and `Español` alongside `Português`, `Français`, and `中文`) paired with compute tuning and smart **Updates**.

At first glance, a temperate rosette composite like *Packera* and an allopolyploid fern like *Asplenium* or a sedge like *Carex* appear to require completely separate software tools. That difference is superficial because every revision solves the same empirical problem. Each researcher isolates homologous organ variation from archival mounting noise and tests ecological divergence against spatial null models, then integrates paralog-screened molecular or cytological evidence under symmetric cross-modal gates. Three real-data offline **Tutorial** cohorts built from `53` museum herbarium sheets (*Packera* and *Quercus* alongside *Asplenium*) stage authentic scans and clipped GeoTIFF rasters alongside public GenBank alignments and CCDB chromosome counts, so an **11-chapter, 54-component interactive spotlight walkthrough** guides users through every control before running live Steps 02 to 07 analyses. During any live study, the top-bar **Tour Screen** button (or `Ctrl+K`) opens an on-demand component tour for the active workspace without disturbing your study data.

For shared museum and university workstations, **Plantmatics Studio** includes **100% offline password-protected researcher profiles** hashed locally with `scrypt`. Each researcher signs into an isolated study workspace and private API key vault while heavy ONNX models and environmental data packs stay shared read-only across the machine, and one-click **Lock / Switch Researcher** lets lab members hand off a workstation safely. Every study auto-saves its full workspace state (`project_state.json`, plus explicit `Ctrl+S`), and researchers can bundle or reopen any study as a portable, SHA-256 verified **`.pmproj` project image** that restores every stage toggle and lab configuration on another computer without copying private keys or passwords.

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_welcome_hub.png" width="460" alt="Plantmatics Studio Home workspace showing Recent Studies, Open Project .pmproj, Researcher Profile badge, Tour Screen, and 3 real herbarium Tutorial cohorts"><br><sub><b>Home, Portable <code>.pmproj</code> Projects &amp; Real-Voucher Tutorials.</b> Resume isolated researcher studies, open portable <code>.pmproj</code> project images, launch the 3-step New Study intake wizard, or start an 11-chapter live Tutorial across 3 authentic museum cohorts.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_interactive_tutorial.png" width="460" alt="Plantmatics Studio 11-chapter interactive spotlight tutorial on Specimen Bench with numbered clickable pins and floating explanation card"><br><sub><b>11-Chapter Interactive Spotlight Tutorial &amp; On-Demand Screen Tours.</b> Pure-CSS spotlight cutouts and clickable numbered callout pins guide you through every control with structured 4-part scientific explanations and hands-on checkpoints, plus a top-bar <b>Tour Screen</b> button for any live study.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_analysis_composer.png" width="460" alt="Plantmatics Studio Pipeline workspace with parallel evidence streams, GPU acceleration pill, and open Ecology Stage Settings popover"><br><sub><b>Pipeline &amp; Dynamic-Denominator Execution.</b> Toggle Morphology alongside Ecology and Genomics independently under live Dynamic-Denominator guardrails, switch between Run Full Analysis and Dry Run, inspect GPU compute profiles, and open stage settings popovers inline.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_specimen_bench_split.png" width="460" alt="Plantmatics Studio Specimen Bench showing live LeafMachine3 ONNX YOLO26-seg leaf polygons, 41 canonical landmarks, and ICN Type Designation controls"><br><sub><b>12-Bauplan Specimen Bench, Live ONNX Preview &amp; ICN Type Designation.</b> Run live single-sheet LeafMachine3 ONNX segmentation (<code>YOLO26-seg</code> polygons plus canonical leaf landmarks) on museum scans, compare sheets side by side against Holotypes, designate ICN types, and log ORCID-signed curation with Undo.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_triage_vector_map.png" width="460" alt="Plantmatics Studio Triage and Maps workspace with interactive MapLibre GL Satellite world map, EOO and 2 km AOO layer toggles, and GIS export controls"><br><sub><b>Triage &amp; Maps (MapLibre GL) &amp; GIS Exports.</b> Explore specimen localities on interactive MapLibre GL basemaps (<code>Dark</code>, <code>Light</code>, <code>Satellite</code>, <code>Topo</code>, and <code>Offline</code>) with EOO hulls and <code>2 km</code> AOO grids, brush morphospace bidirectionally, and export GeoPackage (<code>.gpkg</code>) alongside GeoJSON, KML, and DwC CSV.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_publication_studio.png" width="460" alt="Plantmatics Studio Publication workspace on warm archival paper showing FSUS dichotomous key, ICN Type Readiness bar, and verified RO-Crate 1.1"><br><sub><b>Publication, ICN Type Readiness &amp; Editable Multi-Style Keys.</b> Generate mixed discrete and continuous dichotomous keys across 8 global journal styles on warm archival paper, track ICN typification readiness, redact IUCN localities, and verify <code>.plantmatics</code> RO-Crate 1.1 peer-review archives.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_sidecar_studio.png" width="460" alt="Plantmatics Studio Custom Models workspace with real herbarium organ box annotator, 4-Gate Validity Firewall, and Model Hub"><br><sub><b>Custom Models (5-Step Vision Trainer) &amp; 4-Gate Model Hub.</b> Draw custom organ regions directly on real herbarium scans, validate extractors on empirical crops under the 4-Gate Validity Firewall, and activate 4-Gate verified <code>.pmplugin</code> packs from the Model Hub.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_researcher_profiles.png" width="460" alt="Plantmatics Studio offline scrypt Researcher Sign In gate for shared herbarium workstations"><br><sub><b>Offline Researcher Profiles &amp; Shared-Workstation Isolation.</b> Protect local lab accounts offline with <code>scrypt</code> hashing so each researcher keeps isolated studies and API key vaults while sharing read-only vision models and environmental data packs across the workstation.</sub></td>
  </tr>
</table>

---

## Installation

**No coding or terminal setup required, as Python and R ship inside the app.** You install **Plantmatics Studio** like any standard desktop application, so every runtime dependency stays isolated from your system (for offline museum workstations and FAQs, see [`docs/INSTALLATION.md`](docs/INSTALLATION.md)).

> [!TIP]
> **Which download should I pick?** On the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**, choose the **Standard Installer (`~450 MB`)** when your computer has internet access, or choose the **Offline Complete Installer (`~2.5 GB`, filename contains `offline`)** for an air-gapped herbarium workstation or field laptop.

### Windows (`Windows 10` and `11`)

1. Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click **`Plantmatics.Studio_1.4.2_x64_en-US.msi`** (or the `.exe` installer).
2. Open your **Downloads** folder and double-click the installer file.
3. Click **Next** and accept the license, then click **Install** (click **Yes** if Windows asks permission).
4. Click **Finish**, then open the Windows **Start Menu** and launch **Plantmatics Studio**.

### Mac (`macOS 14+`)

1. Click the **Apple logo (``)** in the top-left corner and choose **About This Mac**. Pick **`aarch64.dmg`** for **Apple M1 to M4** silicon, or pick **`x86_64.dmg`** for **Intel**.
2. Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click your matching **`.dmg`** file.
3. Open your **Downloads** folder and double-click the `.dmg` file.
4. Drag the **Plantmatics Studio** icon onto the **Applications** folder icon, then open **Applications** and double-click **Plantmatics Studio**.

### Linux (`Ubuntu`, `Linux Mint`, `Pop!_OS`, `Fedora`)

* **Ubuntu and Linux Mint alongside Pop!_OS (`.deb`):** Download the **`.deb`** file from the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**, open **Downloads**, and double-click it to click **Install**.
* **Portable Linux App (`.AppImage`):** Download the **`.AppImage`** file and right-click it in **Downloads** to open **Properties** and **Permissions**. Check **Allow executing file as program**, then double-click the file to launch.
* **Fedora (`.rpm`):** Download the **`.rpm`** file and double-click it in **Downloads** so you can click **Install** inside Software.

### First-Time Setup Inside the App

When you open **Plantmatics Studio** for the first time, the **Setup & Model Installer** opens automatically with **Full Complete Install** pre-selected:

![Plantmatics Setup and Model Installer showing Full Complete Install pre-selected](docs/readme_assets/gui_install_wizard.png)

1. Click **Install Everything** and wait while the progress bars download and checksum-verify all `8` plant-vision models and global reference packs (`~683 MB`).
2. If your internet disconnects partway through, click **Install Everything** again so it resumes right where it stopped.
3. Click **Enter Plantmatics Studio** once installation finishes. *(Offline Complete installers skip this screen automatically with zero internet access required.)*

### Keeping Plantmatics Up to Date

Open **Plantmatics Studio** and click the **Gear icon (`⚙`)** to open **Updates**. Choose either the **Stable** channel or the **Beta (Pre-release)** channel, then click **Check for Updates**. App-only updates install in one passwordless step inside the app and restart automatically. Whenever a release upgrades the native desktop shell or embedded runtime (`min_shell_version`), the primary update button switches directly to the single SHA-256 verified native installer (`.deb` or `.rpm` on Linux alongside `.msi` on Windows and `.dmg` on macOS) so you never have to update twice.

### Hardware Requirements

Plantmatics autodetects your CPU cores and available RAM alongside graphics acceleration on launch while defaulting to a **Balanced** profile. Inside **Settings -> Compute**, you can pick **Eco** or **Balanced** alongside **Max Speed** or **Custom** presets, and you can toggle GPU vs. CPU vision execution or move cache storage onto an external drive. You can also export ready-to-submit **SLURM** and **PBS/Torque** batch scripts for university HPC clusters. Internet access is optional after installation, and the Offline Complete Installer needs zero internet access at any point.

| Component | Minimum Requirements | Recommended Requirements | Optimum Requirements |
| :--- | :--- | :--- | :--- |
| **Operating System** | Windows `10/11`, macOS `14+`, or Linux (`64-bit`) | Windows `10/11`, macOS `14+`, or Linux (`64-bit`) | Windows `10/11`, macOS `14+`, or Linux (`64-bit`) |
| **Processor (CPU)** | `4-core` `64-bit` CPU | `8` to `16-core` `64-bit` CPU | `32+ core` `64-bit` CPU |
| **Memory (RAM)** | `8 GB` | `32` to `64 GB` | `128` to `256 GB` |
| **Free Storage** | `20 GB` | `150 GB` | `500+ GB` |
| **Graphics Card** | Optional (CPU-only supported) | `8` to `16 GB` VRAM (dedicated or unified GPU) | `24+ GB` VRAM (dedicated or unified GPU) |
| **Typical Study Scale** | Tutorials and focal studies (up to `~500` sheets) | Species complexes and revisions (`1,000` to `5,000` sheets) | Genus-wide monographs (`10,000+` sheets) |

---

## Quick Start

1. **Take an 11-Chapter Interactive Tutorial:** On **Home**, open **Tutorial** and click **Start Tutorial** on *Packera* or *Quercus* or *Asplenium*. The tutorial stages real museum herbarium scans and clipped GeoTIFF rasters with zero pre-baked outputs. Clickable numbered pins and floating explanation cards guide you through every control before running live Steps 02 to 07 analyses. During any live study, click **Tour Screen** in the top bar (or press `Ctrl+K`) to inspect the active workspace on demand.
2. **Sign In, Create a Live Study, or Open a `.pmproj` Project Image:** On shared workstations, create or select your local researcher profile so your studies and API vaults stay isolated from other lab members. Click **New Study** to enter any vascular plant genus paired with a bauplan (or **Auto-detect**), harvest across `9` keyless global herbarium networks (`GBIF` and `iDigBio` alongside `AVH/ALA`, `Symbiota`, `Naturalis`, `DiSSCo`, `JACQ`, `REFLORA`, and `JSTOR`/IIIF), drop your own `.csv`/`.tsv`/`.xlsx` voucher table plus local scans, or click **Open Project (.pmproj)** in the study switcher to load a ready-to-run project image immediately.
3. **Configure Specialized Evidence Labs:** Open **Morphometrics** or **Ecology** alongside **Genomics** to stage `.tps`/`.nts` landmarks and mixed trait tables or study GeoTIFF rasters and genetic files (VCFs, FASTAs, trees, and BYO cytology CSVs), then toggle the exact analyses you want to run. Every lab session and stage configuration auto-saves to `project_state.json` (or save anytime with `Ctrl+S`).
4. **Curate Specimens, Designate ICN Types & Train Custom Models:** Open **Specimen Bench** to run live single-sheet ONNX vision previews (`YOLO26-seg` polygons plus 31-keypoint pose skeletons) and inspect flagged vouchers side by side against homotypic types. You can designate ICN-compliant nomenclatural types (`Holotype` and `Lectotype` alongside `Neotype` and `Epitype`), and you can place homologous 2D landmarks under ORCID-signed Undo curation. When your clade requires a specialized organ score (such as indusium ciliation or perigynium beak length), open **Custom Models** and run the guided 5-step vision trainer under the real-pixel 4-Gate Validity Firewall.
5. **Map, Export Keys & Package Portable Archives:** Open **Triage & Maps** to brush morphospace against interactive **MapLibre GL** maps (`5` basemaps and EOO hulls alongside `2 km` AOO grids and study GeoTIFF overlays). You can export `.gpkg`/`.geojson`/`.kml` GIS layers and render journal-width 300-DPI plates. Open **Publication** to edit mixed discrete/continuous dichotomous keys across `8` global journal styles (`FSUS` and `FNA` alongside `PhytoKeys`, `Systematic Botany`, `Phytotaxa`, `Flora Europaea`, `Flora of Australia`, and `Kew Bulletin`) while redacting IUCN localities and writing back to Symbiota or Specify 7 or BRAHMS. You can verify `.plantmatics` RO-Crate `1.1` peer-review bundles inside **Publication**, or save a `.pmproj` project image via the header switcher to resume seamlessly on another workstation. If anything ever fails, open **Help** to inspect the exact `PM-*` error code and generate a one-click PII-redacted diagnostic `.zip` bug report.

---

## Universal Vascular-Plant Architecture (`12` Bauplans)

I built **Plantmatics** to cover all major tracheophyte growth habits through `12` declarative bauplan profiles under [`config/bauplans/`](config/bauplans/). Each profile adapts whole-sheet vision routing and symmetry preservation alongside dissecting-scope micro-organ slots while setting rhizosphere soil depth integration and evolutionary delimitation defaults automatically:

| Vascular Bauplan | Exemplar Genera | Vision & Micro-Organ Routing | Rhizosphere Depth & Mode Default |
| :--- | :--- | :--- | :--- |
| **Herbaceous Rosette + Cauline** | *Packera*, *Boechera*, *Viola*, *Plantago* | Basal vs. cauline developmental shoot zoning, petiole geometry, floral staging | `0 to 15 cm` shallow fibrous; `bifurcating_sexual_msc` |
| **Herbaceous Cauline-Only** | *Solidago*, *Asclepias*, *Mentha*, *Gentiana* | Mid-stem nodal blade EFA/ECT without basal rosette requirement | `0 to 60 cm` perennial root; `bifurcating_sexual_msc` |
| **Woody Simple Branch** | *Quercus*, *Eucalyptus*, *Salix*, *Protea* | Cut-branch tolerant leaf EFA/ECT plus cupule, operculum, and trichome slots | `0 to 200 cm` deep woody; `homoploid_syngameon` |
| **Compound-Leaf Eudicot** | *Rubus*, *Astragalus*, *Fraxinus*, *Crataegus* | Multi-island `32 x 360` ECT plus terminal/lateral leaflet and stipule traits | `0 to 60 cm` taproot/subshrub; `apomictic_clonal_microspecies` |
| **Graminoid / Cyperoid Culm** | *Carex*, *Dichanthelium*, *Poa*, *Juncus* | Culm/sheath geometry, dissecting-scope perigynia/spikelets, holocentric cytology bypass | `0 to 30 cm` graminoid; `bifurcating_sexual_msc` |
| **Petaloid / Geophyte Monocot** | *Trillium*, *Allium*, *Sisyrinchium*, *Platanthera* | Parallel-vein blade/bract EFA/ECT alongside tepal and bulb tunic micro-traits | `0 to 30 cm` geophyte; `bifurcating_sexual_msc` |
| **Lycophyte / Monilophyte Frond** | *Asplenium*, *Dryopteris*, *Isoetes*, *Lycopodium* | Dimorphic sterile/fertile frond `32 x 360` ECT plus sori, indusia, and spores | `0 to 15 cm` shallow rhizome; `allopolyploid_subgenome_reticulation` |
| **Gymnosperm Shoot + Cone** | *Pinus*, *Abies*, *Juniperus*, *Ephedra* | Non-EFA needle fascicle proportions alongside ovulate cone scale and seed wings | `0 to 200 cm` deep woody; `bifurcating_sexual_msc` |
| **Succulent Stem / Cladode** | *Opuntia*, *Mammillaria*, *Sedum*, *Dudleya* | Stem cladode outlines paired with areole spacing, spines, and glochids | `0 to 30 cm` shallow xeric; `bifurcating_sexual_msc` |
| **Climbing Vine / Liana Twiner** | *Passiflora*, *Vitis*, *Smilax*, *Clematis* | Preserved natural blade asymmetry paired with tendrils and extrafloral nectaries | `0 to 100 cm` deep woody; `bifurcating_sexual_msc` |
| **Aquatic Macrophyte** | *Potamogeton*, *Nymphaea*, *Myriophyllum*, *Utricularia* | Floating versus submersed heterophylly plus drupelet and stipular sheath slots | `0 to 15 cm` aquatic sediment; `homoploid_syngameon` |
| **Epiphyte / Parasite Reduced** | *Tillandsia*, *Monotropa*, *Orobanche*, *Cuscuta* | Epiphytic canopy and reduced-leaf routing with floral bracts and peltate trichomes | `0 to 15 cm` canopy; `bifurcating_sexual_msc` |

Across all `12` bauplans, **Plantmatics** integrates six cross-clade research engines:

* **Guided 5-Step Vision Model Training Studio:** Users define custom trait names and schemas across `5` botanical task templates (ordinal severity and discrete categories alongside continuous metric length, 2D landmarks, and organ detection). Anti-leakage voucher and herbarium CV splits feed directly into the 4-Gate Firewall before exporting signed `.pmplugin` bundles or Tier 2 GPU YOLO/COCO + SLURM jobs.
* **Global `0 to 200 cm` COG Auto-Routing & All-Biome Phenology:** Coordinates inside CONUS provision high-resolution US soil and lithology grids (`SOLUS100` and `SSURGO` alongside `SGMC`, `3DEP`, `DS-801`, and `NWI`). Cohorts outside North America skip US downloaders automatically and stream global `CHELSA v2.1` and `SoilGrids 2.0` paired with `FABDEM`, `GLiM`, and Resolve ecoregions under adaptive Equal-Area projections (`EPSG:5070`, `EPSG:3577`, `EPSG:3035`, or cohort-centered `LAEA`).
* **Universal Taxonomic Backbones & Dynamic Stage 6B Registry:** Nomenclature standardizes across WCVP and IPNI alongside World Flora Online (`WFO`), World Ferns, and Tropicos. Specialist authority rosters seed from the active study's own determiner corpus plus IPNI authors, whereas Stage 6B historical infraspecific registries build dynamically from CoL/WCVP backbones for any genus.
* **Dynamic Cytology & Four Evolutionary Modes:** The cytology engine queries `CCDB` dynamically for any genus while gating Asteraceae-only `ICNA`, infers haploid base `x` from empirical counts or BYO cytology CSVs, and enables holocentric dysploid bypass automatically on Cyperaceae and Juncaceae. Molecular evidence routes across `bifurcating_sexual_msc` and `allopolyploid_subgenome_reticulation` alongside `apomictic_clonal_microspecies` and `homoploid_syngameon` modes.
* **Mixed Discrete + Continuous Editable Keys & IUCN Vaults:** The key engine ranks discrete categorical states (Gini purity) alongside unit-normalized continuous quantile gaps across `8` global flora styles. Users can edit diagnoses and couplets live before Word `.docx` or TaxPub XML or LaTeX export, whereas imperiled localities encrypt under AES-256-GCM inside `.plantmatics` RO-Crate `1.1` archives.
* **One-Click HPC Cluster Batch Export & 5-Language UI:** **Settings -> Compute** exports ready-to-submit SLURM (`.sbatch`) and PBS/Torque (`.pbs`) batch scripts with BLAS/OpenMP thread pinning, whereas the studio interface translates across `English` and `Español` alongside `Português`, `Français`, and `中文`.

---

## Tracheophyta-12 Empirical Benchmark

To validate **Plantmatics** across vascular plant diversity before launch, I built and executed the **Tracheophyta-12 Empirical Benchmark** ([`tracheophyta12_benchmark.py`](plantmatics/synthesis/adaptive/tracheophyta12_benchmark.py)). Every clade runs through Bauplan routing and universal taxonomy alongside dynamic cytology and coordinate-gated environmental routing. Each cohort also executes positive and noisy 4-Gate trait validity audits paired with Dual-Stream false-split controls, mixed-trait key rendering, signed `.pmplugin` packaging, and `.plantmatics` RO-Crate `1.1` verification.

| Clade | Bauplan | Realm | Auto CRS | Mode | Gate 1 to 4 (`ICC` / `IoU` / `r` / Drift) | False-Split Control | Key Style | Result |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :--- | :---: |
| *Packera* (Asteraceae) | `herb_rosette_cauline` | Eastern NA | `EPSG:5070` | Sexual MSC | `0.999` / `0.909` / `0.999` / `1.35%` | Blocked (`0%`) | `fsus` | **PASS** |
| *Solidago* (Asteraceae) | `herb_cauline_only` | Appalachian NA | `EPSG:5070` | Sexual MSC | `0.998` / `0.895` / `0.999` / `0.90%` | Blocked (`0%`) | `fna` | **PASS** |
| *Eucalyptus* (Myrtaceae) | `woody_simple_branch` | SE Australia | `EPSG:3577` | Syngameon | `0.997` / `0.901` / `0.999` / `0.86%` | Blocked (`0%`) | `flora_of_australia` | **PASS** |
| *Rubus* (Rosaceae) | `compound_leaf_eudicot` | Western Europe | `EPSG:3035` | Apomictic | `0.999` / `0.905` / `0.999` / `0.95%` | Blocked (`0%`) | `flora_europaea` | **PASS** |
| *Carex* (Cyperaceae) | `graminoid_cyperoid_culm` | Borneo | Local `LAEA` | Sexual MSC + Holocentric | `0.998` / `0.905` / `0.999` / `0.88%` | Blocked (`0%`) | `phytotaxa` | **PASS** |
| *Trillium* (Melanthiaceae) | `petaloid_geophyte_monocot` | Appalachian NA | `EPSG:5070` | Sexual MSC | `0.998` / `0.901` / `0.999` / `0.82%` | Blocked (`0%`) | `systematic_botany` | **PASS** |
| *Asplenium* (Aspleniaceae) | `lycophyte_monilophyte_frond` | Andean Neotropics | Local `LAEA` | Allopolyploid | `0.997` / `0.900` / `0.998` / `0.93%` | Blocked (`0%`) | `phytokeys` | **PASS** |
| *Pinus* (Pinaceae) | `gymnosperm_shoot_cone` | Mediterranean Europe | `EPSG:3035` | Sexual MSC | `0.998` / `0.893` / `0.999` / `1.18%` | Blocked (`0%`) | `flora_europaea` | **PASS** |
| *Opuntia* (Cactaceae) | `succulent_stem_cladode` | Oaxaca Arid Mexico | `EPSG:5070` | Sexual MSC | `0.997` / `0.887` / `0.998` / `0.88%` | Blocked (`0%`) | `fna` | **PASS** |
| *Passiflora* (Passifloraceae) | `vine_liana_twiner` | Atlantic Forest | Local `LAEA` | Sexual MSC | `0.998` / `0.904` / `0.999` / `1.01%` | Blocked (`0%`) | `phytotaxa` | **PASS** |
| *Potamogeton* (Potamogetonaceae) | `aquatic_macrophyte` | Boreal Palearctic | `EPSG:3035` | Syngameon | `0.998` / `0.901` / `0.999` / `0.92%` | Blocked (`0%`) | `kew_bulletin` | **PASS** |
| *Tillandsia* (Bromeliaceae) | `epiphyte_parasite_reduced` | Neotropical Canopy | Local `LAEA` | Sexual MSC | `0.998` / `0.890` / `0.999` / `1.09%` | Blocked (`0%`) | `kew_bulletin` | **PASS** |

All `12` clades pass Gate 1 to Gate 4 repeatability and noisy-sidecar rejection with `0.0%` false species splits plus bit-exact `1`-vs-`N` parallel determinism. All `12` flagship `.pmplugin` packs are registered in the Community Hub ([`pmplugin_hub_catalog.py`](plantmatics/gui_backend/pmplugin_hub_catalog.py)).

---

## How the Scientific Engine Works

![From pressed herbarium voucher to integrative taxonomic revision across four pipeline stages](docs/readme_assets/hero_voucher_to_revision.png)

*End-to-end empirical progression from North American Packera validation runs: (1) Step 01 to 02 whole-sheet LeafMachine3 detections paired with multi-ramet partitioning and ruler calibration on NCU00470078 (NCU; J. Brandon Fuller); (2) oriented basal leaves paired with 32 x 360 Euler Characteristic Transform (ECT) signatures; (3) Step 05 terrestrial-masked ensemble species distribution model and Continuous Boyce calibration (CBI = +0.984); and (4) Step 07 Phase C genus monograph richness surface across 15 accepted species (n = 5,727 mapped sheets; sensitive localities redacted).*

Every analytical stream runs independently before Step 07 combines evidence under out-of-fold reliability weighting and symmetric cross-modal gates:

| Stage | Scientific Role |
| :---: | :--- |
| **Step 01** | **Specimen Intake, Coordinate Quarantine & Authority Stratification:** Harvests `9` keyless global herbarium networks plus optional keyed portals or BYO spreadsheets, filters non-voucher field photos, quarantines political centroids and rooftop pins, deduplicates exsiccatae, and stratifies nomenclatural types alongside specialist determiners. |
| **Step 02** | **Untouched LeafMachine3 Vision, 12-Bauplan Routing & 4-Gate Audit:** Runs [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) ONNX segmentation and ruler calibration alongside bauplan-routed organ sidecars, dissecting-scope micro-organs, 2D landmarks, BYO trait passthrough, and the 4-Gate Trait Validity Audit. |
| **Step 03** | **Upright-Locked EFA, Topological ECT & Ontogeny:** Extracts upright phase-unwound Elliptic Fourier harmonics for simple blades, `32 x 360` polar Euler Characteristic Transforms for deeply dissected leaves or fronds, and taxon-blind developmental reaction norms. |
| **Step 04** | **Dual-Stream Morphometrics & Conformal Open-Set Recognition:** Combines multi-block Multiple Factor Analysis, Procrustes GPA landmarks, mixed FAMD/Gower traits, non-destructive `RRPP` allometry, spatially blocked OOF ensembles, prior-free Bayes factors, and Moran Spectral Field nulls so smooth geographic clines collapse cleanly to $K = 1$. |
| **Step 05** | **Global Rhizosphere Niche, Potts-MRF Ecotypes & All-Biome Phenology:** Models uncertainty-gated global COG or high-resolution CONUS soils alongside topography and macro-climate via Nunes-Pearson nulls, Precision-Weighted Student-$t$ Potts-MRF ecotypes, scale-free biological allopatry tests, ensemble SDMs, and circular flowering phenology. |
| **Step 06** | **Universal Genomics Intake, Dynamic Cytology & Coalescent Delimitation:** Ingests VCF/BCF, PLINK, Hyb-Seq, Sanger FASTAs, trees, and BYO cytology with HDplot paralog screening, Beta-Binomial ploidy inference, holocentric dysploid bypass, hybrid admixture (`triangulaR` / `Dsuite`), and contig-split out-of-fold genealogical divergence ($\widehat{gdi}$). |
| **Step 07** | **Integrative Synthesis, Triage & Publication Export:** Unites active streams under Dynamic-Denominator reliability weights, prior-free misidentification adjudication, 4-tier genomic propagation, historical infraspecific resurrection, novel-entity consensus, and editable mixed-trait dichotomous keys. |

For every equation and statistical threshold alongside coordinate-uncertainty gates and SQLite Schema `20261127` table definitions, see [`docs/METHODS_AND_ARCHITECTURE.md`](docs/METHODS_AND_ARCHITECTURE.md).

---

## Empirical Figure Gallery

Plantmatics exports every publication plate strictly as a **300-DPI `.png` raster** under a unified colorblind-safe Okabe-Ito and Paul Tol palette with ICN rank-aware italicization and double-ringed nomenclatural type symbols. Representative validation plates from Eastern North American *Packera*:

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step02_sheet_entire_vs_dissected.png" width="440" alt="Whole-sheet LeafMachine3 overlays comparing entire Packera dubia and bipinnatisect Packera millefolium"><br><sub><b>Whole-sheet LeafMachine3 vision (Step 02).</b> Multi-ramet <i>Packera dubia</i> sheet <code>NCU00470078</code> (left) paired with historical 1899 bipinnatisect <i>Packera millefolium</i> sheet <code>NCU00448160</code> (right).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/step03_efa_morphospace.png" width="440" alt="Step 03 Elliptic Fourier morphospace with empirical quantile leaf silhouettes"><br><sub><b>Upright EFA morphospace (Step 03).</b> 10,547 OTUs with empirical quantile silhouettes, 50% core contours, double-ringed Type Controls, and harmonic power cutoff.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/step05_sdm_and_boyce.png" width="440" alt="Step 05 terrestrial-masked ensemble SDM and Continuous Boyce curve"><br><sub><b>Ensemble SDMs &amp; Boyce calibration (Step 05).</b> Terrestrial-masked MaxEnt and Spatial RF ensemble surfaces, response curves, and Continuous Boyce calibration (CBI = +0.984).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/campaign_monograph_synthesis.png" width="440" alt="Phase C Eastern North American Packera Monograph Master Synthesis Plate"><br><sub><b>Monograph Master Synthesis (Step 07 Phase C).</b> Equal-Area species richness hex map (n = 5,727 mapped sheets), multi-species delimitation scorecard, and 14-trait diagnostic matrix.</sub></td>
  </tr>
</table>

---

## Documentation and Developer Resources

| Guide | Audience | What It Covers |
| :--- | :--- | :--- |
| **[`docs/INSTALLATION.md`](docs/INSTALLATION.md)** | All Researchers | Step-by-step Windows, Mac, Linux, and offline USB museum installation alongside shared-workstation profiles, `.pmproj` project images, smart updates, FAQs, and HPC cluster connection. |
| **[`docs/METHODS_AND_ARCHITECTURE.md`](docs/METHODS_AND_ARCHITECTURE.md)** | Reviewers & Methodologists | Full 7-stage statistical protocol, Tracheophyta-12 benchmark audit, uncertainty gates, 11-domain geospatial cache matrix, SQLite Schema `20261127`, and 300-DPI figure catalog. |
| **[`docs/ERROR_CODES.md`](docs/ERROR_CODES.md)** | All Users & Developers | Complete catalog of `48` deterministic `PM-*` error codes across `12` subsystems with HTTP mappings and plain-English remediation steps. |
| **[`docs/DEVELOPER_AND_CLI.md`](docs/DEVELOPER_AND_CLI.md)** | Developers & HPC Users | Source environment setup, `plantmatics` headless CLI subcommands, `runs/` layout, nested sub-500-line package map, and the automated QA verification suite (`tests/run_audit.py`). |
| **[`docs/PACKAGING_AND_RELEASE.md`](docs/PACKAGING_AND_RELEASE.md)** | Maintainers | Dual-flavor (`core` + `offline`) installer builds, `MIN_SHELL_VERSION` smart updates, `updater-feeds` branch feeds, `pixi` and `rattler-build`, code signing, Apptainer/Docker containers, and GitHub Releases publishing. |

I welcome new bauplan profiles and regional geospatial adapters alongside bug reports under [`CONTRIBUTING.md`](CONTRIBUTING.md), [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md), and [`SECURITY.md`](SECURITY.md).

---

## Acknowledgments and Citation

### Upstream Attribution

Plantmatics builds directly on the open-source herbarium computer vision ecosystem created by **William N. Weaver** (University of Michigan) and **Stephen A. Smith**. Step 02 executes **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** ([leafmachine.org](https://leafmachine.org)) strictly untouched as its vision engine for organ detection and instance leaf segmentation alongside 31-keypoint pose skeletons, ruler tick-lattice calibration, `UNet++ v9` paper cleanup, and Euler Characteristic Transform extraction. Pretrained checkpoints derive from William N. Weaver's pinned open-weight models published on [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun), which build on **Ultralytics YOLO26** (`AGPL-3.0-only`) alongside **Meta DINOv3** representations (`DINOv3 License`; [`packaging/licenses/LICENSE_DINOV3.md`](packaging/licenses/LICENSE_DINOV3.md)).

I also acknowledge **Dr. Alan S. Weakley** and the **University of North Carolina at Chapel Hill Herbarium (`NCU`)** for taxonomic guidance and collection access, alongside the open biodiversity, soil, and phylogenomic communities behind GBIF, iDigBio, SERNEC, AVH/ALA, Naturalis, DiSSCo, JACQ, REFLORA, WCVP, IPNI, WFO, World Ferns, BHL, NatureServe, USDA-NRCS SSURGO/SOLUS100, CHELSA, SoilGrids, USGS SGMC/3DEP/`DS-801`/`DS-425`, Macrostrat, USFWS NWI, CCDB, and the [Moore-Pollard, Ellestad, and Mandel (2026)](https://doi.org/10.1093/sysbio/syag041) *Packera* phylogenomic backbone.

### License and Citation

**Plantmatics** (`https://github.com/Plantatsrophe/Plantmatics`) is free software released under the [GNU Affero General Public License v3.0 (`AGPL-3.0-only`)](LICENSE) alongside [`NOTICE`](NOTICE), which preserves upstream attribution for **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** (William N. Weaver, University of Michigan; [leafmachine.org](https://leafmachine.org)) under Section 7(b) of `AGPL-3.0`. The ruler classifier checkpoint incorporates **Meta DINOv3** Materials governed by [`packaging/licenses/LICENSE_DINOV3.md`](packaging/licenses/LICENSE_DINOV3.md). Federal U.S. geospatial datasets reside in the public domain (`CC0 1.0`), whereas herbarium specimen imagery retains the Creative Commons license assigned by each contributing institution.

Machine-readable citation metadata live in [`CITATION.cff`](CITATION.cff). When citing Plantmatics or its Step 02 computer vision outputs, please cite this repository alongside the LeafMachine references requested by William N. Weaver:

* **Plantmatics:** Fuller, J. B. (2026). *Plantmatics: Universal Vascular-Plant Phenotyping and Integrative Systematics Platform (`UNC-BOT-SOP-2026-04-REV5`)*. University of North Carolina at Chapel Hill Herbarium (NCU). <https://github.com/Plantatsrophe/Plantmatics>
* **LeafMachine Vision Engine:** Weaver, W. N., & Smith, S. A. (2023). From leaves to labels: Building modular machine learning networks for rapid herbarium specimen analysis with LeafMachine2. *Applications in Plant Sciences*, 11(5), e11548. <https://doi.org/10.1002/aps3.11548> · Weaver, W. N. (2026). *LeafMachine3*. <https://github.com/Gene-Weaver/LeafMachine3> (<https://leafmachine.org>)
* **Euler Characteristic Transform:** Ayub, Y., McGuire-Scullen, S., Percival, S., Weaver, W. N., et al. (2026). The Euler Characteristic Transform enables classification of complex plant shapes and prediction of leaf venation from blade geometry. *bioRxiv*. <https://doi.org/10.64898/2026.04.13.718293>
* **Core Integrative Taxonomy & Coalescent Methods:** de Queiroz, K. (2007). *Systematic Biology*, 56(6), 879 to 886 · Padial, J. M., et al. (2010). *Frontiers in Zoology*, 7, 16 · Zapata, F., & Jiménez, I. (2012). *Systematic Biology*, 61(2), 179 to 194 · Jackson, N. D., et al. (2017). *Systematic Biology*, 66(5), 799 to 812 · Angelopoulos, A. N., & Bates, S. (2023). *Foundations and Trends in Machine Learning*, 16(4), 494 to 591 · Moore-Pollard, E. R., Ellestad, P. A., & Mandel, J. R. (2026). *Systematic Biology*, <https://doi.org/10.1093/sysbio/syag041>.
