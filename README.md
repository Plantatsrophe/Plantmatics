[![Plantmatics: Universal Vascular-Plant Systematics Platform](docs/readme_assets/plantmatics_banner.png "Plantmatics 2.0")](https://github.com/Plantatsrophe/Plantmatics)

**Automated herbarium phenotyping and integrative species delimitation across all vascular plants.** I built **Plantmatics 2.0** at the UNC-Chapel Hill Herbarium (`NCU`) as a desktop systematics studio paired with a seven-stage analytical engine. It unites herbarium computer vision and morphometrics alongside global soils, phenology, cytology, and phylogenomics into reproducible taxonomic revisions and dichotomous keys.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Version: 2.0.0-alpha.5](https://img.shields.io/badge/Plantmatics-2.0.0--alpha.5-10B981.svg)](CHANGELOG.md)
[![Desktop: Windows · macOS · Linux](https://img.shields.io/badge/Desktop-Windows%20%C2%B7%20macOS%20%C2%B7%20Linux-1F4E79.svg)](docs/INSTALLATION.md)
[![Vision: LeafMachine3 ONNX](https://img.shields.io/badge/Vision-LeafMachine3_ONNX-2E7D32.svg)](https://leafmachine.org)

<p align="center">
  <a href="#plantmatics-studio-desktop-app">Desktop Studio</a> ·
  <a href="#installation">Install</a> ·
  <a href="#quick-start">Quick Start</a> ·
  <a href="#universal-vascular-plant-architecture-8-bauplans">8 Bauplans</a> ·
  <a href="#how-the-scientific-engine-works">Scientific Engine</a> ·
  <a href="#empirical-figure-gallery">Figure Gallery</a> ·
  <a href="#documentation-and-developer-resources">Docs &amp; CLI</a> ·
  <a href="#acknowledgments-license-and-citation">Citation</a>
</p>

**Principal Investigator:** J. Brandon Fuller (Department of Biology, University of North Carolina at Chapel Hill) · **Faculty Advisor:** Dr. Alan S. Weakley (Director, UNC Herbarium [`NCU`]) · **Install Guide:** [`docs/INSTALLATION.md`](docs/INSTALLATION.md) · **Changelog:** [`CHANGELOG.md`](CHANGELOG.md) · **Citation:** [`CITATION.cff`](CITATION.cff)

---

## Plantmatics Studio Desktop App

**Plantmatics Studio** brings the complete seven-stage systematics workflow into a native desktop app for Windows, macOS, and Linux. Terminal activity stays hidden in the background while visual progress bars, a first-launch **Setup & Model Installer** (defaulting to **Full Complete Install** of all `8` verified vision models and global reference packs), and a Gear (`⚙`) Settings sheet with built-in **Updates** keep daily curation straightforward. Three offline guided tours built on real museum herbarium photography (*Packera*, *Quercus*, and *Asplenium*) let researchers explore every workspace in minutes.

<table>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_welcome_hub.png" width="460" alt="Plantmatics Studio Welcome Hub with Recent Studies and 3 real herbarium voucher tutorials"><br><sub><b>Welcome Hub &amp; Real-Voucher Tutorials.</b> Resume Recent Studies, start the 3-step New Study intake wizard, run the Setup &amp; Model Installer, or take 3 offline tours on real NCU and museum herbarium sheets (<i>Packera</i>, <i>Quercus</i>, <i>Asplenium</i>).</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_analysis_composer.png" width="460" alt="Plantmatics Studio Modular Analysis Composer with parallel evidence streams and Stage Gear popover"><br><sub><b>Modular Analysis Composer.</b> Toggle Morphology, Ecology &amp; Soils, and Phylogenomics independently under live Dynamic-Denominator guardrails, tune per-stage models or attach local GeoTIFFs via Stage Gear popovers, and track progress visually to 100%.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_specimen_bench_split.png" width="460" alt="Plantmatics Studio Darkroom Specimen Bench with 50/50 Holotype Split Comparison and 5-Stream Inspector"><br><sub><b>Darkroom Specimen Bench &amp; 50/50 Holotype Split.</b> Compare flagged misidentifications side-by-side against homotypic Type Anchors with synced zoom, clickable Organ Mask QC boxes, a 2-click digital caliper, 5-stream evidence drill-downs, and ORCID-signed Undo curation.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_triage_vector_map.png" width="460" alt="Plantmatics Studio Triage and Offline Equal-Area Vector Map with EPA Ecoregions and linked morphospace brushing"><br><sub><b>Linked Morphospace Brushing &amp; Offline Vector Maps.</b> Drag a selection box across morphospace to filter the offline Equal-Area vector range map (with EPA Ecoregions overlay), live specimen thumbnail, and searchable Triage Queue simultaneously.</sub></td>
  </tr>
  <tr>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_publication_studio.png" width="460" alt="Plantmatics Studio Publication Studio in Hybrid Archival Lightbox showing FSUS dichotomous key and RO-Crate verification"><br><sub><b>Publication Studio &amp; Monograph Export.</b> Generate multi-style dichotomous keys (FSUS, FNA, Flora of China, TaxPub XML, Word <code>.docx</code>, LaTeX, DELTA/Lucid), Symbiota/Specify 7/BRAHMS write-backs, printable annotation slips, IUCN locality redactions, and signed <code>.plantmatics</code> RO-Crate 1.1 peer-review bundles.</sub></td>
    <td align="center" width="50%"><img src="docs/readme_assets/gui_sidecar_studio.png" width="460" alt="Plantmatics Studio Few-Shot Organ Sidecar Studio with 4-Gate Adversarial Trait Validity Firewall and Community Plugin Hub"><br><sub><b>Few-Shot Organ Sidecar Studio &amp; 4-Gate Firewall.</b> Annotate specialized organs on whole sheets or dissecting-scope micrographs, audit custom ONNX sidecars across all 4 Trait Validity Gates, and install or share verified <code>.pmplugin</code> packs.</sub></td>
  </tr>
</table>

---

## Installation

**No coding, no terminal, and no Python or R setup required.** You install **Plantmatics Studio** like any standard desktop app, with everything needed to run analyses bundled inside the installer (for offline museum workstations and FAQs, see [`docs/INSTALLATION.md`](docs/INSTALLATION.md)).

> [!TIP]
> **Which download should I pick?** On the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**, choose the **Standard Installer (`~450 MB`)** if your computer has internet access, or choose the **Offline Complete Installer (`~2.5 GB`, filename contains `offline`)** for an offline museum computer or field laptop.

### Windows (`Windows 10` and `11`)

1. Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click **`Plantmatics.Studio_..._x64_en-US.msi`** (or the `.exe` installer).
2. Open your **Downloads** folder and **double-click** the file you just downloaded.
3. Click **Next**, accept the license, and click **Install** (click **Yes** if Windows asks permission).
4. Click **Finish**, then open the Windows **Start Menu** and click **Plantmatics Studio**.

### Mac (`macOS 14+`)

1. Click the **Apple logo (``)** at the top-left of your screen and click **About This Mac**. Pick **`aarch64.dmg`** for **Apple M1/M2/M3/M4**, or **`x86_64.dmg`** for **Intel**.
2. Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click your matching **`.dmg`** file.
3. Open your **Downloads** folder and **double-click** the `.dmg` file.
4. **Drag** the **Plantmatics Studio** icon onto the **Applications** folder icon, then open **Applications** and **double-click** **Plantmatics Studio**.

### Linux (`Ubuntu`, `Linux Mint`, `Pop!_OS`, `Fedora`)

* **Ubuntu / Linux Mint / Pop!_OS (`.deb`):** Download the **`.deb`** file from the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**, open **Downloads**, **double-click** it, and click **Install**.
* **Portable Linux App (`.AppImage`):** Download the **`.AppImage`** file, **right-click** it in **Downloads** -> **Properties** -> **Permissions** -> check **Allow executing file as program**, then **double-click** to launch.
* **Fedora (`.rpm`):** Download the **`.rpm`** file, **double-click** it in **Downloads**, and click **Install** in Software.

### First-Time Setup Inside the App

When you open **Plantmatics Studio** for the first time, the **Setup & Model Installer** opens automatically with **Full Complete Install** already selected:

![Plantmatics 2.0 Setup and Model Installer showing Full Complete Install pre-selected](docs/readme_assets/gui_install_wizard.png)

1. Click **Install Everything** and wait while the progress bars download and verify all `8` plant-vision models and global map/soil packs (`~683 MB`).
2. If your internet disconnects partway through, click **Install Everything** again and it resumes cleanly where it stopped.
3. Click **Enter Plantmatics Studio** when finished. *(Offline Complete installs skip this screen automatically with zero internet access needed.)*

### Keeping Plantmatics Up to Date

Open **Plantmatics Studio**, click the **Gear icon (`⚙`)**, choose **Updates**, and click **Check for Updates** -> **Download Update** -> **Apply & Restart**.

### Hardware Requirements

Plantmatics detects your local hardware automatically and defaults to a **Balanced** profile. Inside **Settings -> Compute & Performance**, you can switch presets (**Eco**, **Balanced**, **Max Speed**, or **Custom**) to adjust thread and memory ceilings or point cache storage to an external drive. Internet access is optional after installation (none required for the Offline Complete Installer).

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

1. **Take a 3-Minute Offline Tour:** On the **Welcome Hub**, click **Launch 3-Min Tour** on *Packera*, *Quercus*, or *Asplenium* to walk through real museum herbarium sheets with zero setup.
2. **Create a Study:** Click **+ New Study**, enter your genus name (for example `Quercus`, `Carex`, or `Asplenium`), pick your vascular-plant bauplan, and choose online portal intake (GBIF/iDigBio/SERNEC), local herbarium scans, or a hybrid mix.
3. **Run Your Analysis in the Composer:** Toggle which evidence streams to include (Morphology, Ecology & Soils, Phylogenomics), optionally click any stage's **Gear icon** to customize settings or attach a local GeoTIFF, and click **Launch Pipeline Job**.
4. **Curate Flagged Specimens on the Specimen Bench:** Filter to flagged misidentifications, click **Compare Type (`T`)** to inspect a sheet side-by-side against its holotype, click any evidence pill (**Morph**, **Niche**, **Pheno**, **DNA**, **Type**) to inspect why it was flagged, and click **Approve** or **Reassign** with instant Undo and ORCID logging.
5. **Export Keys, Labels, and Peer-Review Bundles:** Open **Publication & Reader**, choose your key format (`FSUS`, `FNA`, `Flora of China`, `TaxPub` XML, Word `.docx`, `LaTeX`, `DELTA`/`Lucid`), export with automatic IUCN coordinate redaction for imperiled taxa, and generate Symbiota/Specify 7/BRAHMS write-backs, printable annotation slips, or a signed `.plantmatics` RO-Crate `1.1` archive.

---

## Universal Vascular-Plant Architecture (`8` Bauplans)

Plantmatics `2.0` adapts organ vision, morphometrics, rhizosphere rooting depth, hemisphere phenology, taxonomic backbones, and evolutionary delimitation dynamically across all tracheophytes through eight built-in bauplan profiles:

| Vascular Bauplan | Major Clades & Exemplar Genera | Vision & Micro-Organ Routing | Rhizosphere Depth & Phenology Prior |
| :--- | :--- | :--- | :--- |
| **Herbaceous Rosette + Cauline** | Rosette-to-cauline eudicots (*Packera*, *Boechera*, *Viola*, *Plantago*, *Senecio*) | Basal vs. cauline developmental shoot zoning, petiole/crown geometry, floral staging | Shallow `0 to 15 cm` fibrous root profile; temperate circular phenology |
| **Herbaceous Cauline-Only** | Cauline-only herbs (*Solidago*, *Asclepias*, *Mentha*, *Gentiana*, *Symphyotrichum*) | Mid-stem blade EFA/ECT without rosette requirement; vestiture and inflorescence architecture | Shallow-to-mid `0 to 30 cm` herbaceous profile; multi-season anthesis |
| **Woody Simple Branch** | Simple-leaved trees & shrubs (*Quercus*, *Salix*, *Vaccinium*, *Eucalyptus*, *Protea*, *Acer*) | Cut-branch tolerant leaf EFA/ECT (zero root/stature penalty) + dissecting-scope trichome/cupule slots | Deep `0 to 200 cm` woody rhizosphere weighting; homoploid syngameon ready |
| **Compound-Leaf Eudicot** | Compound-leaved trees, shrubs & herbs (*Astragalus*, *Fraxinus*, *Rubus*, *Crataegus*, *Juglans*) | Multi-island `32 x 360` ECT + leaflet ratios and rachis/stipule bench traits | `0 to 100 cm` or `0 to 200 cm` profile by growth habit |
| **Graminoid / Cyperoid Culm** | Grasses, sedges & rushes (*Carex*, *Dichanthelium*, *Poa*, *Juncus*, *Cyperus*, *Rhynchospora*) | Culm/sheath geometry + dissecting-scope micro-organs (perigynia, spikelets, achenes) | `0 to 30 cm` soil + hydro-edaphic wetland fidelity |
| **Petaloid / Geophyte Monocot** | Petaloid & bulbous monocots (*Trillium*, *Allium*, *Sisyrinchium*, *Platanthera*, *Iris*) | Parallel-vein blade/bract EFA/ECT + bulb/rhizome habit and perianth micro-traits | `0 to 30 cm` geophyte horizon; vernal or austral photoperiod phenology |
| **Lycophyte / Monilophyte Frond** | Ferns & lycophytes (*Asplenium*, *Dryopteris*, *Isoetes*, *Polystichum*, *Polypodium*) | Multi-island pinnate/bipinnate frond `32 x 360` ECT + sori/indusia/spore micro-organs | `0 to 15 cm` lithic/epiphytic/mesic substrate; polyploid/reticulate fern mode |
| **Gymnosperm Shoot + Cone** | Conifers & gnetophytes (*Pinus*, *Abies*, *Juniperus*, *Ephedra*, *Picea*, *Tsuga*) | Needle/fascicle geometry + seed-cone/scale micro-organ MFA block | Deep `0 to 200 cm` woody root horizon + global climate envelope |

Across all `8` bauplans, Plantmatics `2.0` adds five universal research engines:

* **Linked Dissecting-Scope Micro-Organs & Bench Traits:** Attach calibrated macro/microscope photographs (perigynia, sori, cupules, trichomes, achenes) and tabular bench measurements directly to parent herbarium vouchers inside multi-block morphometrics.
* **Global `0 to 200 cm` Soils & All-Biome Phenology:** Stream global climate, soil, and topography layers worldwide with growth-form root-depth weighting, automatic regional Equal-Area projections, Southern Hemisphere solstice unwrapping, and tropical bimodal rainfall phenology.
* **Universal Taxonomic Backbones & Automated Authority Bootstrap:** Standardize nomenclature across WCVP, IPNI, World Flora Online (`WFO`), World Ferns, and Tropicos, and bootstrap family-level specialist monographers via IPNI and Bionomia ORCID automatically inside Settings.
* **Four Evolutionary Delimitation Modes & Universal Bait Kits:** Score molecular evidence across `Angiosperms353`, `GoFlag 451`, `Compositae-ParaLoss-1272`, RADseq, and custom FASTA/VCF datasets under `diploid_sexual`, `polyploid_apomictic`, `homoploid_syngameon`, or `clonal_fern` regimes.
* **Publication Keys, IUCN Coordinate Protection, & `.plantmatics` RO-Crate `1.1`:** Export formatted dichotomous keys, ICN *"Specimens Examined"* lists, AES-256-GCM encrypted locality vaults for endangered taxa, and SHA-256 verified peer-review bundles.

---

## How the Scientific Engine Works

![From pressed herbarium voucher to integrative taxonomic revision across four pipeline stages](docs/readme_assets/hero_voucher_to_revision.png)

*End-to-end empirical progression from North American Packera validation runs: (1) Step 01 to 02 whole-sheet LeafMachine3 detections paired with multi-ramet partitioning and ruler calibration on NCU00470078 (NCU; J. Brandon Fuller); (2) oriented basal leaves paired with 32 x 360 Euler Characteristic Transform (ECT) signatures; (3) Step 05 terrestrial-masked ensemble species distribution model and Continuous Boyce calibration (CBI = +0.984); and (4) Step 07 Phase C genus monograph richness surface across 15 accepted species (n = 5,727 mapped sheets; sensitive localities redacted).*

Every modality executes independently before Step 07 combines evidence under out-of-fold reliability weighting and symmetric cross-modal gates:

| Stage | Scientific Role |
| :---: | :--- |
| **Step 01** | **Specimen Intake, Coordinate Quarantine & Authority Stratification:** Harvests GBIF, iDigBio, SERNEC, or local scans; filters non-voucher field photos; quarantines political centroids and rooftop pins; deduplicates exsiccatae; and stratifies nomenclatural types and specialist determiners. |
| **Step 02** | **Untouched LeafMachine3 Vision, Micro-Organs & 4-Gate Audit:** Runs [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) ONNX segmentation, ruler calibration, and pose landmarks alongside bauplan-routed organ sidecars, dissecting-scope micro-organs, and a 4-Gate Trait Validity Audit. |
| **Step 03** | **Upright-Locked EFA, Topological ECT & Ontogeny:** Extracts upright phase-unwound Elliptic Fourier harmonics for simple blades, `32 x 360` polar Euler Characteristic Transforms for deeply dissected or compound leaves/fronds, and taxon-blind developmental reaction norms. |
| **Step 04** | **Dual-Stream Morphometrics & Conformal Open-Set Recognition:** Combines multi-block Multiple Factor Analysis, non-destructive `RRPP` allometry, spatially blocked OOF ensembles, prior-free Bayes factors, and Moran Spectral Field nulls so smooth geographic clines collapse cleanly to $K = 1$. |
| **Step 05** | **Global Rhizosphere Niche, Potts-MRF Ecotypes & All-Biome Phenology:** Models uncertainty-gated soils, topography, bedrock, and macro-climate via Nunes-Pearson nulls, Precision-Weighted Student-$t$ Potts-MRF ecotypes, scale-free biological allopatry tests, ensemble SDMs, and circular flowering phenology. |
| **Step 06** | **Dynamic 4-Tier Phylogenomics & Coalescent Delimitation:** Ingests nextRAD, target-capture Hyb-Seq, or multi-locus alignments with HDplot paralog screening, Beta-Binomial ploidy inference, polyploid dosages, hybrid admixture (`triangulaR` / `Dsuite`), and contig-split out-of-fold genealogical divergence ($\widehat{gdi}$). |
| **Step 07** | **Integrative Synthesis, Triage & Monograph Export:** Unites active streams under Dynamic-Denominator reliability weights, prior-free misidentification adjudication, 4-tier genomic propagation, historical infraspecific resurrection, novel-entity consensus, and automated dichotomous key generation. |

For every equation, statistical threshold, coordinate-uncertainty gate, external data layer, and SQLite Schema `20261127` table definition, see [`docs/METHODS_AND_ARCHITECTURE.md`](docs/METHODS_AND_ARCHITECTURE.md).

---

## Empirical Figure Gallery

Plantmatics exports all publication figures strictly as **300-DPI `.png` rasters** under a unified colorblind-safe Okabe-Ito and Paul Tol palette with ICN rank-aware italicization and double-ringed nomenclatural type symbols. Representative validation plates from Eastern North American *Packera*:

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
| **[`docs/INSTALLATION.md`](docs/INSTALLATION.md)** | All Researchers | Step-by-step Windows, Mac, Linux, and offline USB museum installation plus FAQs and SSH-tunneled HPC connection. |
| **[`docs/METHODS_AND_ARCHITECTURE.md`](docs/METHODS_AND_ARCHITECTURE.md)** | Reviewers & Methodologists | Full 7-stage statistical protocol, equations, uncertainty gates, 11-domain geospatial cache matrix, SQLite Schema `20261127`, and full 300-DPI figure catalog. |
| **[`docs/DEVELOPER_AND_CLI.md`](docs/DEVELOPER_AND_CLI.md)** | Developers & HPC Users | Source environment setup, `plantmatics` headless CLI subcommand reference, `runs/` layout, nested sub-500-line package map, and QA verification suite (`tests/run_audit.py`). |
| **[`docs/PACKAGING_AND_RELEASE.md`](docs/PACKAGING_AND_RELEASE.md)** | Maintainers | Dual-flavor (`core` + `offline`) installer builds, `pixi` / `rattler-build`, code signing, Apptainer/Docker HPC containers, and GitHub Releases publishing. |

Contributions, new bauplan profiles, regional geospatial adapters, and bug reports are welcome under [`CONTRIBUTING.md`](CONTRIBUTING.md), [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md), and [`SECURITY.md`](SECURITY.md).

---

## Acknowledgments, License, and Citation

### Upstream Attribution

Plantmatics builds directly on the open-source herbarium computer vision ecosystem created by **William N. Weaver** (University of Michigan) and **Stephen A. Smith**. Step 02 executes **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** ([leafmachine.org](https://leafmachine.org)) strictly untouched as its vision engine for organ detection, instance leaf segmentation, 31-keypoint pose skeletons, ruler tick-lattice calibration, `UNet++ v9` paper cleanup, and Euler Characteristic Transform extraction. Pretrained checkpoints derive from William N. Weaver's pinned open-weight models published on [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun).

I also acknowledge **Dr. Alan S. Weakley** and the **University of North Carolina at Chapel Hill Herbarium (`NCU`)** for taxonomic guidance and collection access, alongside the open biodiversity, soil, and phylogenomic communities behind GBIF, iDigBio, SERNEC, WCVP, IPNI, WFO, World Ferns, BHL, NatureServe, USDA-NRCS SSURGO/SOLUS100, CHELSA, SoilGrids, USGS SGMC/3DEP/`DS-801`/`DS-425`, Macrostrat, USFWS NWI, CCDB, and the [Moore-Pollard, Ellestad, and Mandel (2026)](https://doi.org/10.1093/sysbio/syag041) *Packera* phylogenomic backbone.

### License and Citation

**Plantmatics** (`https://github.com/Plantatsrophe/Plantmatics`) is released under the [MIT License](LICENSE). **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** (William N. Weaver) is distributed separately under `AGPL-3.0-only` without modifying upstream source code. Federal U.S. geospatial datasets reside in public domain (`CC0 1.0`), whereas herbarium specimen imagery retains the Creative Commons license assigned by each contributing institution.

Machine-readable citation metadata live in [`CITATION.cff`](CITATION.cff). When citing Plantmatics or its Step 02 computer vision outputs, please cite this repository alongside the LeafMachine references requested by William N. Weaver:

* **Plantmatics:** Fuller, J. B. (2026). *Plantmatics: Universal Vascular-Plant Phenotyping and Integrative Systematics Platform (`UNC-BOT-SOP-2026-04-REV5`)*. University of North Carolina at Chapel Hill Herbarium (NCU). <https://github.com/Plantatsrophe/Plantmatics>
* **LeafMachine Vision Engine:** Weaver, W. N., & Smith, S. A. (2023). From leaves to labels: Building modular machine learning networks for rapid herbarium specimen analysis with LeafMachine2. *Applications in Plant Sciences*, 11(5), e11548. <https://doi.org/10.1002/aps3.11548> · Weaver, W. N. (2026). *LeafMachine3*. <https://github.com/Gene-Weaver/LeafMachine3> (<https://leafmachine.org>)
* **Euler Characteristic Transform:** Ayub, Y., McGuire-Scullen, S., Percival, S., Weaver, W. N., et al. (2026). The Euler Characteristic Transform enables classification of complex plant shapes and prediction of leaf venation from blade geometry. *bioRxiv*. <https://doi.org/10.64898/2026.04.13.718293>
* **Core Integrative Taxonomy & Coalescent Methods:** de Queiroz, K. (2007). *Systematic Biology*, 56(6), 879 to 886 · Padial, J. M., et al. (2010). *Frontiers in Zoology*, 7, 16 · Zapata, F., & Jiménez, I. (2012). *Systematic Biology*, 61(2), 179 to 194 · Jackson, N. D., et al. (2017). *Systematic Biology*, 66(5), 799 to 812 · Angelopoulos, A. N., & Bates, S. (2023). *Foundations and Trends in Machine Learning*, 16(4), 494 to 591 · Moore-Pollard, E. R., Ellestad, P. A., & Mandel, J. R. (2026). *Systematic Biology*, <https://doi.org/10.1093/sysbio/syag041>.
