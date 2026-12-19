# Changelog

All notable changes to **Plantmatics** follow [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and Semantic Versioning. For the earlier Eastern North American *Packera* monograph prototype development log (`UNC-BOT-SOP-2026-04-REV5`, archived at `v1.0-packera-monograph`), see [`docs/CHANGELOG_V1_ARCHIVE.md`](docs/CHANGELOG_V1_ARCHIVE.md).

---

## [1.4.3] (2026-12-19)

**Plantmatics 1.4.3 (Pre-release)** fixes the remaining blank screen when starting tutorials after an in-app desktop update, eliminates stale `WebKitCache` chunk-hash mismatches across app and shell upgrades, hardens the tutorial spotlight against WebKitGTK GPU texture limits, and fixes a Specimen Bench live ONNX preview request mismatch in Chapter 3 of the tutorial.

### Fixed

* **Stale Desktop WebView Cache After In-App Updates (`plantmatics/gui_backend/routes_registry.py`, `gui/src-tauri/src/embedded_runtime.rs`, `gui/src-tauri/src/lib.rs`):** Replaced plain `StaticFiles` SPA serving with `NoCacheSpaStaticFiles`, forcing `Cache-Control: no-store, no-cache, must-revalidate, max-age=0`, stripping `ETag` and `Last-Modified` on HTML responses, and ignoring conditional `If-None-Match` / `If-Modified-Since` headers while keeping immutable caching on hashed `/assets/*` bundles. Updated the Tauri desktop shell to prune stale `WebKitCache` / `EBWebView` HTTP cache directories whenever an app override or bundled runtime updates (preserving `localstorage`, studies, models, users, and encrypted vaults) and to navigate override sessions to a version-qualified URL (`http://127.0.0.1:{port}/?app_v={version}`). Bumped `MIN_SHELL_VERSION` to `1.4.3` so existing installations receive the shell fix in a single update step.
* **Automatic Lazy-Chunk Recovery & Workspace Error Isolation (`gui/src/utils/lazyChunk.ts`, `gui/src/main.tsx`, `gui/src/components/StudioWorkspaceView.tsx`, `gui/src/components/StudioErrorBoundary.tsx`):** Added `vite:preloadError` recovery and `lazyWithChunkRetry()` around all lazy workspace imports to trigger a single session-guarded cache-busting reload (`?r=<timestamp>`) if a stale chunk ever returns 404, added a workspace-scoped Error Boundary so the sidebar and top bar stay responsive on workspace failures, and switched Error Boundary reload to cache-busting navigation.
* **WebKitGTK-Safe 4-Strip Tutorial Spotlight (`gui/src/components/TutorialSpotlightSvg.tsx`, `gui/src/styles/tutorial.css`):** Replaced the `box-shadow: 0 0 0 9999px` dimmer spread (which creates ~20,200 px compositor textures that exceed `GL_MAX_TEXTURE_SIZE` on Linux WebKitGTK GPUs) with four viewport-bounded `position: fixed` dimmer strips surrounding the highlighted target.
* **Specimen Bench Live ONNX Preview Field Mismatch (`gui/src/api/visionPreviewApi.ts`, `plantmatics/gui_backend/routes_vision_preview.py`):** Aligned `previewStudyVoucherVision` to send `catalogNumber` (matching `StudyVoucherVisionRequest`) and added a Pydantic alias accepting both `catalogNumber` and `catalog_number` so Chapter 3 single-sheet live ONNX checks never fail with HTTP 422.

---

## [1.4.2] (2026-12-18)

**Plantmatics 1.4.2 (Pre-release)** fixes a desktop WebKitGTK freeze and blank screen when starting the *Packera* (or any other) interactive tutorial.

### Fixed

* **Tutorial Launch Freeze & Blank Screen (`gui/src/App.tsx`, `gui/src/hooks/useTutorialUiOrchestrator.ts`, `gui/src/components/CoachMarkOverlay.tsx`, `gui/src/components/TutorialSpotlightSvg.tsx`, `gui/src/components/TutorialPopoverCard.tsx`, `gui/src/styles/tutorial.css`):** Eliminated an infinite React `useEffect` render loop on Step 1.1 (`close_modals` firing an unstable `onCloseModals` callback that allocated a new `modals` object on every render, causing 1,662 DOM mutations/second and freezing WebKitGTK into a blank screen), filtered and debounced `CoachMarkOverlay`'s `MutationObserver` to ignore tutorial overlay nodes, replaced the heavy full-viewport SVG `<mask>` with a lightweight pure-CSS GPU-composited spotlight cutout (`box-shadow`), kept pop-up cards below the top bar with clickable callout pins layered above, and added a Playwright regression test asserting `< 25` idle mutations on launch.
* **UI Error Recovery Guard (`gui/src/components/StudioErrorBoundary.tsx`, `gui/src/main.tsx`):** Wrapped the Studio root in a React Error Boundary so unexpected render errors show a diagnostic recovery screen with one-click reload instead of a blank viewport.

---

## [1.4.1] (2026-12-18)

**Plantmatics 1.4.1 (Pre-release)** replaces the compact 7-step top-banner tutorial with a thorough, hands-on **11-Chapter, 54-Component Interactive Tutorial & On-Demand Screen Tour Engine** featuring dimmed SVG spotlight cutouts, clickable `1..N` anatomy callout pins, collision-aware floating pop-up boxes with directional carets, automatic sub-tab/popover/Settings modal orchestration, live hands-on checkpoints, and on-demand **Tour Screen** guides inside any Live Study.

### Added

* **11-Chapter / 54-Component Interactive Tutorial Curriculum (`plantmatics/gui_backend/tutorial_curriculum_early.py`, `plantmatics/gui_backend/tutorial_curriculum_late.py`, `plantmatics/gui_backend/tutorial_curriculum_cohorts.py`, `plantmatics/gui_backend/sandbox_tutorials.py`, `GET /api/v2/tutorials/screen-tours`):** Documented every workspace, sub-tab, toolbar control, popover, and scientific guardrail across all three real-data Sandbox cohorts (*Packera* granite flatrock, *Quercus* woody syngameon, *Asplenium* allopolyploid fern complex) with structured 4-part cards (`What This Component Is`, `Every Control Explained`, `Why It Matters Scientifically`, `In This Cohort`) plus standalone per-workspace screen tours covering all 10 workspaces.
* **Option A+B Spotlight Cutout, Multi-Pin Anatomy Callouts, Floating Pop-Up Box & Hands-On Checkpoints (`gui/src/components/TutorialSpotlightSvg.tsx`, `gui/src/components/TutorialPopoverCard.tsx`, `gui/src/components/TutorialSyllabusPopover.tsx`, `gui/src/hooks/useTutorialUiOrchestrator.ts`, `gui/src/components/CoachMarkOverlay.tsx`, `gui/src/styles/tutorial.css`):** Replaced the flat top banner with an interactive SVG spotlight cutout (`pointer-events: none` inside the hole), clickable numbered `1..N` component pins across each screen group, a collision-aware floating pop-up box with directional arrow, minimize/expand pill, expandable 11-chapter progress syllabus, automatic hidden sub-tab/Stage Gear popover/Settings dialog switching, live hands-on target/state completion detection (with 1-click skip on non-pipeline steps and strict Live Mini-Run gating on Chapter 7), and an on-demand **Tour Screen** button in the Top Bar and `Ctrl+K` Command Palette that works inside any Live Study without resetting or leaving the active study.

---

## [1.4.0] (2026-12-18)

**Plantmatics 1.4.0 (Pre-release)** adds 100% offline password-protected researcher profiles with strict per-user workspace isolation for shared workstations, plus ready-to-run full project state saving (`project_state.json`) and portable, SHA-256 verified `.pmproj` project image files so researchers can switch between projects or move studies across machines with zero manual reconfiguration.

### Added

* **Offline Password-Protected Researcher Profiles & Shared-Workstation Isolation (`plantmatics/core/security/user_profiles.py`, `plantmatics/gui_backend/user_workspace_context.py`, `plantmatics/gui_backend/routes_auth.py`, `gui/src/components/ResearcherAuthGate.tsx`, `gui/src/components/UserProfileMenuPopover.tsx`, `gui/src/hooks/useUserAuth.ts`):** Added local peer-equal researcher accounts hashed offline with `scrypt` (no external auth server and no admin role), fail-closed `401 PM-AUTH-402` API and WebSocket session enforcement once profiles exist, per-user isolated `users/<user_id>/{studies,vault,inbox,profile.json}` workspaces and job lists while keeping heavy ONNX models and environmental data packs shared read-only across the workstation, first-user legacy `studies/` auto-migration, an opt-in "Stay signed in" toggle for personal laptops, 1-click **Lock / Switch Researcher** in the top bar, and self-service password change and local profile deletion in Settings -> Curator.
* **Ready-to-Run Project State (`project_state.json`) & Portable `.pmproj` Project Images (`plantmatics/gui_backend/project_state_service.py`, `plantmatics/core/runtime/pmproj_packager.py`, `plantmatics/gui_backend/routes_pmproj.py`, `gui/src/hooks/useProjectImageState.ts`):** Added debounced auto-save plus explicit `Ctrl+S` / Save button persistence of every project's Pipeline stage toggles, custom alpha/overrides, bench traits CSV, compiled Harvester/Morphometrics/Ecology/Genomics Lab sessions (`plans/*_plan.json`), study-staged `inputs/<modality>/` files, taxon color overrides, synced figure captions, and active workspace so reopening any study is immediately ready to run. Added **Save Project File (.pmproj)** and **Open Project File (.pmproj)** bundling transactionally consistent `sqlite3.Connection.backup()` database snapshots, study-relative paths, and SHA-256 verified manifests (strictly excluding private API key vaults, passwords, and caches) alongside separate IUCN-redacted `.plantmatics` RO-Crate archives.

---

## [1.3.1] (2026-12-17)

**Plantmatics 1.3.1 (Pre-release)** fixes cold-boot Tutorial and Workflows hydration on desktop launch, restores Settings category names in compact and collapsed-sidebar layouts, simplifies UI feature naming across workspaces and modals, and introduces smart shell-version update checks (`min_shell_version`) so app-only updates stay fast and single-step.

### Fixed

* **Cold-Boot Tutorial & Workflows Hydration (`gui/src/App.tsx`, `gui/src/workspaces/WelcomeHub.tsx`, `plantmatics/gui_backend/sandbox_tutorials.py`):** Fixed a startup race where flipping `backendHealthy` to `true` canceled the retry effect before `listTutorials()` and `listRecipes()` resolved, leaving the Tutorial and Workflows cards empty after cold desktop launches. Hydration now tracks component mount cleanly via `mountedRef`, loads lists with `Promise.allSettled` before marking the backend ready, and adds bundled manifest fallbacks.
* **Settings Category Labels in Compact / Collapsed Sidebar Mode (`gui/src/styles/responsive.css`, `gui/src/styles/overlays.css`):** Scoped compact-viewport and collapsed-sidebar `.sidebar-item` rules strictly to `.app-sidebar` so Settings modal category labels always remain visible alongside their icons.

### Changed

* **Smart Shell-Version Update Flow (`plantmatics/core/config/version.py`, `plantmatics/gui_backend/native_shell_updater.py`, `plantmatics/gui_backend/update_manager.py`, `plantmatics/packaging_tools/release_publisher.py`, `gui/src/components/SettingsUpdatesTab.tsx`, `gui/src/components/NativeShellUpdateCard.tsx`):** Added `MIN_SHELL_VERSION` and `min_shell_version` feed metadata so app-only releases use the fast passwordless app update without triggering a separate Desktop Shell update prompt, while releases that bump `min_shell_version` route the single primary update button directly to the one-click `.deb`/`.rpm` shell+app installer.
* **Simplified UI Feature Naming (`gui/src/i18n/`, `gui/src/utils/commands.ts`, workspaces & modals):** Simplified verbose headings and navigation labels across the app (including **Tutorial**, **Workflows**, **Home**, **Harvester**, **Pipeline**, **Morphometrics**, **Ecology**, **Genomics**, **Publication**, **Custom Models**, **Models**, **Downloads**, **Help**, and concise Settings tabs).

---

## [1.3.0] (2026-12-17)

**Plantmatics 1.3.0 (Pre-release)** replaces every spoofed polygon, synthetic demo generator, classical Otsu fallback, Gaussian SDM blob, and placeholder plate across all Sandbox Tutorial Mode steps and connected workspaces with authentic, zero-prebaked live mini-runs over real museum herbarium scans, real environmental GeoTIFF rasters, and real public molecular and cytology datasets.

### Added

* **Authentic Zero-Prebaked Sandbox Mini-Runs (`sandbox_study_launcher.py`, `useSandboxTutorial.ts`, `stage_tutorial_raw_assets.py`):** Launching any of the three Sandbox tutorials (*Packera* granite flatrock, *Quercus* woody syngameon, or *Asplenium* allopolyploid fern complex) now materializes a fresh, isolated study under `studies/_sandbox_<id>/` seeded strictly with raw museum scans (`53` high-resolution WebPs including real Holotype, Isotype, and Lectotype sheets), `11` clipped WorldClim v2.1 and SOLUS 100m GeoTIFF rasters, real NCBI GenBank FASTA alignments, empirical polymorphic VCFs, CCDB chromosome count CSVs, and raw multi-portal Darwin Core JSON feeds (`data/tutorial_raw_inputs/`). Zero pre-baked Step 02 through Step 07 outputs, pills, or polygons exist until the user runs live ONNX vision and the real DAG pipeline, with an explicit Reset & Wipe Run control in the header study switcher and an ONNX readiness gate (`HTTP 428 PM-VISION-MODELS-REQUIRED`) when core models are missing.
* **Real LeafMachine3 ONNX Polygons, Dynamic Micro-Organ Crops & Empirical Study Rasters (`single_sheet_onnx_seg.py`, `step02_micro_organ_crops.py`, `LightboxOrganMasksSvg.tsx`, `morphospaceEllipses.ts`):** Added pure-`onnxruntime` YOLO26-seg 3-class polygon extraction (`Leaf - Hole`) and 31-keypoint canonical pose overlays, dynamic Step 02 organ detail crop generation (`micro_organ_images`), study-scoped GeoTIFF raster discovery (`GET /api/v2/maps/study-rasters`) with real Pillow TIFF georeferencing bounds, empirical bivariate covariance ellipses in Triage & Maps, empirical one-way ANOVA eta-squared diagnostic character ranking, real-pixel `cv2.imread` 4-Gate Sidecar auditing (`sidecar_empirical_eval.py`), and active-study sync endpoints (`/sync-active-study`) across Harvester, Morphometrics, Ecology, and Genomics studios.
* **AGPL-3.0-only Licensing, `NOTICE`, and Help Legal Tab (`LICENSE`, `NOTICE`, `packaging/licenses/LICENSE_DINOV3.md`, `HelpLegalNoticesTab.tsx`):** Aligned repository, desktop installer, container, and RO-Crate metadata to `AGPL-3.0-only` alongside upstream attribution notices for LeafMachine3 and Meta DINOv3.

### Removed

* **Eliminated All Spoofed Sandbox Data and Fallbacks:** Removed `DEFAULT_ORGAN_REGIONS`, all `45` blind `*_detail.webp` crops, `_classical_sheet_fallback_detections`, `_synthesize_sdm_preview_grid()`, `_build_demo_*` and `/demo-load` studio endpoints, `generate_sidecar_benchmark_samples`, SHA-256 hash-RNG vision feature vectors, `Taxon alpha/beta/gamma` starter seeders, synthetic Step 07 scenario presets, unconditional `<GENUS>_NOV_01` synthesis fabrication, and decorative fallback SVG/PNG plate rendering.

---

## [1.2.3] (2026-12-17)

### Added

* **One-Click SHA-256 Verified Linux Shell Updater (`plantmatics/gui_backend/native_shell_updater.py`, `gui/src/components/NativeShellUpdateCard.tsx`):** Added one-click `.deb` and `.rpm` native desktop shell downloads with SHA-256 digest verification and guided privilege escalation on Linux desktops.

### Changed

* **Cleaner Top Bar:** Removed the redundant top-bar fullscreen toggle button to keep header navigation focused.

---

## [1.2.2] (2026-12-16)

### Fixed

* **Automatic Post-Update Restart & Portrait Fullscreen (`gui/src-tauri/`):** Permitted loopback override ACLs in the Tauri desktop shell so staged updates restart cleanly without manual relaunch, and hardened portrait-mode fullscreen viewport sizing.

### Added

* **Packera Sidecars & Publication Export Fixtures:** Added custom organ sidecar assets and plugin bundles alongside publication export datasets for the *Packera* cohort.

---

## [1.2.1] (2026-12-16)

### Fixed

* **Bundled Media Loading & Linux Native Updater Progress:** Resolved tutorial and specimen sheet image URI loading in packaged desktop builds while fixing portrait fullscreen scaling. Added live native update download progress and skipped non-installable `.AppImage` downloads on Linux `.deb`/`.rpm` installations.

---

## [1.2.0] (2026-12-16)

### Added

* **Responsive Layout Guard, Study CRUD & Curation Undo (`gui/e2e/layout_no_overlap.spec.ts`, `plantmatics/gui_backend/routes_projects_crud.py`, `plantmatics/gui_backend/curation_undo.py`):** Added automated Playwright overlap and responsive layout regression checks alongside full study create/rename/delete workflows and transactional Undo support for curatorial ledger actions.

### Changed

* **Stdlib `unittest` Migration & `pixi.lock` Sync:** Converted Phase 3 and Phase 5 alongside Phase 6 integration tests to Python stdlib `unittest` for deterministic `pixi` CI execution and refreshed `pixi.lock`.

---

## [1.1.1] (2026-12-15)

### Added

* **Rolling Beta Updater Feeds (`updater-feeds` Branch):** Split tarball `latest.json` / `latest-beta.json` (SHA-256) from Ed25519-signed `tauri-latest.json` / `tauri-latest-beta.json` manifests to eliminate signature collisions. Marked tagged builds as pre-releases by default, added GitHub Releases API pre-release fallback in `update_manager.py`, and softened the ecoregion map overlay opacity.

---

## [1.1.0] (2026-12-15)

### Added

* **MapLibre GL Interactive World Maps & GIS Exports (`plantmatics/gui_backend/routes_maps.py`, `plantmatics/gui_backend/gis_exporters.py`):** Added interactive **MapLibre GL** mapping inside **Triage & Maps** with `5` basemaps and EOO convex hulls alongside `2 km` AOO grids, GPS uncertainty disks, bidirectional morphospace brushing, and `.gpkg`/`.geojson`/`.kml` GIS exports.
* **Single-Sheet Drop & Run ONNX Vision Preview & GPU Toggle (`plantmatics/gui_backend/routes_vision_preview.py`, `plantmatics/gui_backend/single_sheet_vision.py`, `plantmatics/core/runtime/gpu_runtime_manager.py`):** Added instant single-sheet ONNX vision previews inside **Specimen Bench** paired with a live GPU/CPU compute accelerator toggle and a Tier 2 vision dataset for custom indusium margin ciliation.
* **Clean-Checkout CI Parity:** Hardened clean-checkout LeafMachine3 fallbacks so fast-audit tests pass `100%` without local GPU model downloads.

---

## [1.0.2] (2026-12-15)

### Added

* **Auto-Download Models, Per-Model Toggles & Update Banner:** Added automatic model provisioning and per-model toggles in the setup flow alongside an in-app update banner with self-apply restart. Added Linux AppStream desktop metadata and `macos-15-intel` clean-VM smoke testing.

---

## [1.0.1] (2026-12-15)

### Fixed

* **Bundled TLS CA Certificates & Download Recovery (`plantmatics/core/runtime/tls_utils.py`):** Bundled verified TLS CA certificates inside packaged desktop runtimes while improving asset download error recovery messages and grouping GitHub release notes cleanly.

---

## [1.0.0] (2026-12-15)

**Plantmatics 1.0.0** is the first public release of the cross-platform desktop studio and seven-stage systematics platform for all vascular plants (`Tracheophyta`). It generalizes the original Eastern North American *Packera* monograph prototype while passing the `Tracheophyta-12` benchmark alongside automated Python and SQLite WAL checks plus Warm-R and Playwright E2E suites.

### Added

* **Centralized `PM-*` Error Catalog, Redacted Bug Reporter, Project Scope & ICN Type Designation:** Added [`error_catalog.py`](plantmatics/core/errors/error_catalog.py) and [`docs/ERROR_CODES.md`](docs/ERROR_CODES.md) with PII-redacted diagnostic `.zip` bug reporting. Also added geographic and species scope filtering across workspaces alongside ICN Art. 8/9/40 nomenclatural type designation scoring and verification ([`type_designation_scoring.py`](plantmatics/gui_backend/type_designation_scoring.py)).
* **Scientific Delimitation & Step 05/07 Hardening:** Added habitat archetype clustering for fragmented outcrop and riparian taxa alongside 5-pillar historical curation with the Gabriel co-deme bridge. Added Gold EB prior calibration with two-band `BF >= 100` reassignment and mixed-mount split guards, plus Stage 9 scalar CDA and canonical `is_nomenclatural_type` VHC lookups. Also hardened cross-workspace `PLANTMATICS_WORKSPACE_ROOT` purge safety and GDAL single-threaded warp deadlock protection in Step 05 SDM projection alongside Step 05 sector-stratified Stream B over-splitting caps (`max_k = 2` and `min_tr_sec = 60` with post-CV collapse synchronization across `05_multimodal_spatial_rf.R` and `step05d_substrate_figures.R`).

* **Tracheophyta-12 Empirical Benchmark & 12 Flagship `.pmplugin` Packs (Phase 6):** I built [`tracheophyta12_benchmark.py`](plantmatics/synthesis/adaptive/tracheophyta12_benchmark.py) and [`tracheophyta12_cohorts.py`](plantmatics/synthesis/adaptive/tracheophyta12_cohorts.py) to audit all `12` vascular-plant bauplans across six biogeographic realms. All `12` clades pass Gate 1 to Gate 4 repeatability and noisy-sidecar rejection with `0.0%` false species splits plus bit-exact `1`-vs-`N` determinism, and they verify signed `.pmplugin` bundles alongside `.plantmatics` RO-Crate `1.1` archives. I also expanded the Community Hub ([`pmplugin_hub_catalog.py`](plantmatics/gui_backend/pmplugin_hub_catalog.py)) to ship verified packs for every canonical bauplan.
* **Twelve Vascular-Plant Bauplans & Guided Vision Model Training Studio (Phases 2 & C):** I expanded declarative bauplan profiles under [`config/bauplans/`](config/bauplans/) from `8` to `12` growth habits (adding succulents and climbing vines alongside aquatic macrophytes and epiphytes). I added [`step02_bauplan_router.py`](plantmatics/vision/morphology/step02_bauplan_router.py) with `.tps` landmark I/O and BYO tabular passthrough so Asteraceae-only capitulum sidecars stay disabled on non-Asteraceae clades. **Specimen Bench** now swaps organ QC tags dynamically across all `12` bauplans and adds a 2D homologous landmark clicker plus manual bench-trait form (`LandmarkBenchDrawer.tsx`), whereas **Sidecar Studio** ships the guided 5-step Two-Tier **Vision Model Training Studio** (`vision_training_engine.py`, `VisionTrainingWizard.tsx`) with custom user-named trait schemas and anti-leakage voucher or herbarium CV splits alongside active learning, hard-negative tagging, 4-Gate auditing, Tier 2 GPU export, `.onnx` drop-in import, and a built-in interactive tutorial.
* **Global Digital Herbarium Harvester, Adaptive Evidence Studios & Live Study Loop (Phases A & B):** I built dedicated studios for **Voucher Harvester** (`9` keyless global networks plus an encrypted API Key Vault) and **Morphometrics Studio** (`22` selectable analyses) alongside **Ecology Studio** (`20` selectable analyses) and **Genomics Studio** (`21` selectable analyses). New studies hydrate directly from their own SQLite databases with guided empty-study prompts and a Live Run versus Dry Run toggle inside **Analysis Composer**.
* **Universal Taxon Standardizer & Dynamic Cytology Engine (Phase B):** I added [`universal_taxon_standardizer.py`](plantmatics/harvest/intake/universal_taxon_standardizer.py) and [`universal_cytology_engine.py`](plantmatics/genomics/ingest/universal_cytology_engine.py) to standardize arbitrary vascular binomials and nothospecies. The cytology engine queries `CCDB` dynamically per genus while gating Asteraceae-only `ICNA`, infers haploid base `x` from empirical counts or BYO CSVs, and enables holocentric dysploid bypass automatically on Cyperaceae and Juncaceae.
* **Global COG Auto-Routing, Dynamic Stage 6B & Editable 8-Style Mixed Keys (Phase D):** I added coordinate-gated CONUS versus global COG environmental routing in [`env_global_cog_stac.py`](plantmatics/ecology/layers/env_global_cog_stac.py) and [`download_environmental_layers.py`](plantmatics/ecology/layers/download_environmental_layers.py) paired with global Resolve ecoregion fallback and adaptive Equal-Area projections. I generalized [`build_historical_infraspecific_registry.py`](plantmatics/harvest/authority/build_historical_infraspecific_registry.py) for dynamic CoL/WCVP Stage 6B registries, seeded Settings authority rosters from active study determiners, and upgraded [`monograph_keys_and_protologues.py`](plantmatics/publication/monograph/monograph_keys_and_protologues.py) plus **Publication Studio** with mixed discrete/continuous dichotomous keys across `8` global journal styles (`FSUS` and `FNA` alongside `PhytoKeys`, `Systematic Botany`, `Phytotaxa`, `Flora Europaea`, `Flora of Australia`, and `Kew Bulletin`) with live inline editing before Word `.docx` or TaxPub XML or LaTeX export.
* **BYO Spreadsheet Column-Mapper, 5-Language i18n & One-Click HPC Exporter (Phase E):** I added [`byo_table_importer.py`](plantmatics/gui_backend/byo_table_importer.py) and `ByoTableMapperPanel.tsx` in **New Study** so researchers can drop `.csv`/`.tsv`/`.xlsx` voucher tables and map columns interactively alongside local scan folders while blocking citizen-science records. I expanded i18n coverage across `5` languages (`EN` and `ES` alongside `PT`, `FR`, and `ZH`) with `100%` key parity across core chrome and every studio workspace, and I added [`hpc_script_exporter.py`](plantmatics/core/runtime/hpc_script_exporter.py) plus `SettingsHpcExportCard.tsx` to export SLURM (`.sbatch`) and PBS/Torque (`.pbs`) batch scripts with BLAS/OpenMP thread pinning.
* **Installable Package, Pure-Python Cross-OS DAG & Dual-Flavor Desktop Installers (Phases 1 to 5):** I promoted the codebase into an installable `plantmatics/` package backed by [`pyproject.toml`](pyproject.toml) across nested `< 500`-line domain folders, replaced POSIX Bash runners with [`CrossPlatformDAGEngine`](plantmatics/pipeline/dag/engine_dag.py) and cross-OS Warm-R transport, built the native Tauri v2 + React + FastAPI desktop studio (`gui/`), added adaptive hardware autodetection and parallelization presets, and shipped dual-flavor (`core` and `offline`) cross-OS installers with SHA-256 verified delta auto-updates.

### Changed

* **Universal Public Naming:** I generalized legacy *Packera*-named runtime helpers and modules to universal Plantmatics equivalents (`plantmatics_par_lapply()` and `resolve_plantmatics_workers()` alongside `PLANTMATICS_*` environment variables, `theme_plantmatics_pub.R`, `step02_rosette_organismal_readout.py`, and `resolve_genus_monograph.py`) backed by CWD-safe R loading in [`pm_source.R`](plantmatics/core/r_bridge/pm_source.R).
* **Synchronized `1.0.0` Release Manifests & End-to-End Performance Optimization:** I synchronized all `10` package and installer manifests (`version.py` and `pyproject.toml` alongside `gui/package.json`, Tauri v2, `pixi`, `rattler-build`, Homebrew, `winget`, Apptainer, and `CITATION.cff`) to `1.0.0`, added app-scoped pipe-framed Warm-R pooling and SHA-256 stage memoization alongside micro-batched Step 02 GPU/CPU pipelining, float32 `.npz` genomic caching, RAM-adaptive SQLite pragmas with optional DuckDB pushdown, async Tauri window boot, WebP thumbnail pyramids, and lazy-split GUI bundles.

### Removed

* **Retired Legacy Bash Wrappers and Personal Monograph Overrides:** I removed `run_pipeline.sh` and legacy `*_packera*.sh` wrappers alongside `prune_eastern_cohort.py` and the flat `scripts/` tree, and I replaced personal *Packera* CSV overrides with generic `.example.csv` templates under [`data/taxonomy/`](data/taxonomy/).

---

## [0.9.0-packera-monograph] (2026-12-09)

* Frozen prototype snapshot (`v1.0-packera-monograph`) preserving the original Eastern North American *Packera* doctoral monograph pipeline (`UNC-BOT-SOP-2026-04-REV5`). Full historical prototype notes live in [`docs/CHANGELOG_V1_ARCHIVE.md`](docs/CHANGELOG_V1_ARCHIVE.md).
