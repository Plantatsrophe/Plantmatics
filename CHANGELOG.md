# Changelog

All notable changes to **Plantmatics** follow [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning. For the complete `1.0` archival monograph development log (`UNC-BOT-SOP-2026-04-REV5`, tagged at `v1.0-packera-monograph`), see [`docs/CHANGELOG_V1_ARCHIVE.md`](docs/CHANGELOG_V1_ARCHIVE.md).

---

## [2.0.0-alpha.5] (2026-12-12)

### Added

* **Installable `plantmatics` Package and Clean Public Layout:** Promoted the entire Python and R codebase into an installable `plantmatics/` package backed by [`pyproject.toml`](pyproject.toml) (`pip install -e .` and `plantmatics` console entrypoint), organized across `39` nested domain directories with strictly `<= 20` files per folder alongside top-level `tests/` (`9` stage folders) and `tools/`.
* **Universal Vascular-Plant Generalization (`8` Bauplans):** Added eight configurable vascular-plant bauplan profiles under [`config/bauplans/`](config/bauplans/) covering rosette-to-cauline herbs, cauline-only herbs, woody simple branches, compound-leaved eudicots, graminoid/cyperoid culms, petaloid/geophytic monocots, lycophyte/monilophyte fronds, and gymnosperm shoots and cones, paired with dissecting-scope micro-organ vision (`step02_micro_organ_pipeline.py`), `0 to 200 cm` global soil COGs (`env_global_cog_stac.py`), all-biome austral and tropical phenology (`step05_all_biome_phenology_utils.R`), universal taxonomic backbones (WCVP, IPNI, WFO, World Ferns, Tropicos), universal target-capture bait kits (`Angiosperms353`, `GoFlag 451`, `Compositae-ParaLoss-1272`), and four evolutionary delimitation engines (diploid sexual, polyploid/apomictic, homoploid syngameon, and clonal/fern).
* **Cross-Platform Pure-Python DAG Engine (`plantmatics run-dag`):** Replaced legacy POSIX Bash runners with [`CrossPlatformDAGEngine`](plantmatics/pipeline/dag/engine_dag.py) and cross-OS Warm-R TCP/Unix-socket dispatch (`r_stage_os_transport.py`) alongside `monograph`, `complex`, and `novel` subcommands on [`main.py`](main.py) so every stage runs identically across Windows, macOS, and Linux.
* **Plantmatics Studio Native Desktop App (`gui/`):** Built a cross-platform Tauri v2 + React + TypeScript desktop studio backed by FastAPI and WebSockets (`plantmatics/gui_backend/`) featuring a Welcome Hub with `3` real-voucher offline herbarium tutorials (*Packera*, *Quercus*, *Asplenium*), a 3-step New Study wizard, a Modular Analysis Composer with dynamic-denominator guardrails and stage gear popovers, a Darkroom Specimen Bench with 50/50 Holotype Split Comparison, clickable Organ Mask QC, floating micro-loupe, 2-click caliper, and ORCID-signed curatorial undo/write-back, an offline equal-area vector map with EPA ecoregions and linked morphospace brushing, a Hybrid Lightbox Publication Studio (FSUS, Flora of North America, Flora of China, European Flora, TaxPub JATS XML, Word `.docx`, LaTeX, DELTA/Lucid, IUCN sensitive-locality redaction, and `.plantmatics` RO-Crate 1.1 verification), and a Few-Shot Organ Sidecar Studio with the 4-Gate Adversarial Trait Validity Firewall and `.pmplugin` hub.
* **Dual-Flavor Cross-OS Installers and In-App Auto-Updater:** Added Flavor A (Fast Core) and Flavor B (Complete Air-Gapped Offline) packaging under [`plantmatics/packaging_tools/`](plantmatics/packaging_tools/) alongside [`pixi.toml`](pixi.toml), `rattler-build`, Docker, Apptainer/Singularity, Homebrew Cask, `winget`, Flatpak, a first-launch Install Wizard defaulting to Full Complete Install, and SHA-256 verified delta auto-updates inside **Settings -> Updates**.
* **Open-Source Community Standards:** Added [`CONTRIBUTING.md`](CONTRIBUTING.md), [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md), [`SECURITY.md`](SECURITY.md), GitHub issue and pull request templates, and automated Playwright GUI screenshot capture in [`tools/capture_gui_screenshots.mjs`](tools/capture_gui_screenshots.mjs).

### Changed

* **Clean `2.0` Public Naming Break:** Generalized legacy *Packera*-named runtime helpers and modules to universal Plantmatics equivalents (`plantmatics_par_lapply()`, `plantmatics_source_once()`, `resolve_plantmatics_workers()`, `PLANTMATICS_*` environment variables, `theme_plantmatics_pub.R`, `step02_rosette_organismal_readout.py`, `resolve_genus_monograph.py`, `download_public_sequences.py`, `monograph_synthesis_fig.py`) and introduced centralized CWD-safe R module loading through [`pm_source.R`](plantmatics/core/r_bridge/pm_source.R).

### Removed

* **Retired Legacy Bash Wrappers and Personal Monograph Overrides:** Removed `run_pipeline.sh`, `scripts/pipeline/sh/*.sh`, root `*_packera*.sh` wrappers, `prune_eastern_cohort.py`, the legacy flat `scripts/` tree, and personal *Packera* CSV overrides (replaced with empty generic `.example.csv` schema templates under [`data/taxonomy/`](data/taxonomy/)).

---

## [1.0.0] (2026-12-09)

* Frozen reference tag **`v1.0-packera-monograph`** preserving the complete Eastern North American *Packera* doctoral monograph pipeline (`UNC-BOT-SOP-2026-04-REV5`). Full historical release notes are archived in [`docs/CHANGELOG_V1_ARCHIVE.md`](docs/CHANGELOG_V1_ARCHIVE.md).
