"""Master interactive tutorial anatomy specifications for Chapters 1-5 (24 component steps).

Each step defines Option A spotlight targets, Option B screen-group pin numbering, automatic
UI sub-tab/modal orchestration, structured controls explanations, and live hands-on checkpoints.
"""

from __future__ import annotations

from typing import Any, Dict, List


def _step(
    step_id: str,
    chapter_id: str,
    chapter_num: int,
    chapter_title: str,
    pin_num: int,
    screen_group: str,
    workspace: str,
    target: str,
    fallback_targets: List[str],
    title: str,
    what_it_is: str,
    controls_explained: List[Dict[str, str]],
    why_it_matters: str,
    *,
    ui_action: Dict[str, Any] | None = None,
    hands_on: Dict[str, Any] | None = None,
    requires_run_complete: bool = False,
) -> Dict[str, Any]:
    return {
        "step_id": step_id,
        "chapter_id": chapter_id,
        "chapter_num": chapter_num,
        "chapter_title": chapter_title,
        "pin_num": pin_num,
        "screen_group": screen_group,
        "workspace": workspace,
        "target": target,
        "fallback_targets": fallback_targets,
        "title": title,
        "body": what_it_is,
        "what_it_is": what_it_is,
        "controls_explained": controls_explained,
        "why_it_matters": why_it_matters,
        "ui_action": ui_action or {},
        "hands_on": hands_on,
        "requires_run_complete": requires_run_complete,
    }


def build_early_curriculum_steps() -> List[Dict[str, Any]]:
    """Return Chapters 1-5 (Chrome/Settings, Harvester, Pre-Run Bench, Morphometrics, Ecology)."""
    ch1 = "Workspace Chrome, Profile & Project Saving"
    ch2 = "Harvester: Global Portals, Scope & Deduplication"
    ch3 = "Pre-Run Specimen Bench: Raw Archival Inspection"
    ch4 = "Morphometrics Lab: 12-Bauplan Homology & 22 Analyses"
    ch5 = "Ecology Lab: GeoTIFF Rasters, Hygiene & 20 Analyses"
    return [
        # ---- CHAPTER 1: CHROME, PROFILE & SETTINGS (5 steps) ----
        _step(
            "chrome_sidebar", "chrome", 1, ch1, 1, "chrome_bar", "voucher_harvester",
            "nav-voucher_harvester", ["sidebar-collapse-btn", "nav-composer"],
            "4-Phase Workflow Sidebar & Readiness Indicators",
            "The left rail organizes every systematics workflow chronologically: Overview (Home), Intake & Inspection (Harvester, Specimen Bench), Data Labs (Morphometrics, Ecology, Genomics), Run & Delimit (Pipeline, Triage & Maps), and Publish & Extend (Publication, Custom Models).",
            [
                {"label": "Green Readiness Dots", "detail": "Appear next to Harvester, Morphometrics, Ecology, and Genomics once active study files are bound to that lab."},
                {"label": "MisID Attention Badge", "detail": "Shows how many vouchers are currently flagged as Likely Misidentification on the Specimen Bench."},
                {"label": "Collapse Toggle (Ctrl+B)", "detail": "Shrinks the rail to compact icons for maximum herbarium lightbox and map width."},
                {"label": "Footer Controls", "detail": "Direct access to Downloads & Model Manager, Help & Bug Reporter (?), and Studio Settings."},
            ],
            "Keeping data ingestion, modality-specific QC, DAG execution, and publication distinct prevents raw files from leaking directly into taxonomic claims before validation.",
            ui_action={"close_modals": True},
        ),
        _step(
            "chrome_status_gpu", "chrome", 1, ch1, 2, "chrome_bar", "voucher_harvester",
            "backend-status-pill", ["topbar-accelerator-pill"],
            "Engine Health Pill & GPU/CPU Vision Accelerator",
            "Displays live connectivity to the local FastAPI/R/ONNX backend plus the active LeafMachine3 computer-vision hardware accelerator (CUDA, CoreML, DirectML, ROCm, or CPU).",
            [
                {"label": "Ready / Offline Pill", "detail": "Verifies the local Python, SQLite WAL, and Warm-R engines are alive without requiring cloud servers."},
                {"label": "Accelerator Pill", "detail": "Clicking jumps directly to Compute Settings so you can inspect GPU VRAM, batch size, or toggle Eco Mode."},
            ],
            "All specimen segmentation, morphometrics, and phylogenetic calculations execute locally on your workstation so unpublished museum loans stay private.",
        ),
        _step(
            "chrome_study_save", "chrome", 1, ch1, 3, "chrome_bar", "voucher_harvester",
            "study-mode-pill", ["topbar-save-project-btn"],
            "Study Switcher, Sandbox Controls & Portable .pmproj Saving",
            "Shows whether you are inside an isolated Sandbox Mini-Run or a persistent Live Study, and opens one-click project switching, saving, and archival exchange.",
            [
                {"label": "Sandbox Isolation Controls", "detail": "Reset & Wipe Sandbox restores raw empirical inputs; Exit Sandbox returns cleanly to Home or your previous Live Study."},
                {"label": "Save Project (Ctrl+S)", "detail": "Writes an atomic snapshot of all lab configs, selected analyses, taxon colors, captions, and active workspace to disk."},
                {"label": "Save / Open .pmproj Image", "detail": "Exports a self-contained portable project image (.pmproj) containing the SQLite database, configs, and inputs so you can resume on any workstation with zero re-setup."},
            ],
            "Strict study isolation guarantees that experimental sandbox runs never overwrite or contaminate real monograph databases.",
        ),
        _step(
            "chrome_palette_profile", "chrome", 1, ch1, 4, "chrome_bar", "voucher_harvester",
            "open-command-palette-btn", ["open-downloads-btn", "topbar-user-menu-btn", "topbar-signin-btn"],
            "Command Palette, Activity Center, Screen Tour & Profiles",
            "The right top-bar cluster provides instant keyboard navigation, background download/pipeline telemetry, on-demand screen tours, and multi-researcher workstation isolation.",
            [
                {"label": "Command Palette (Ctrl+K)", "detail": "Fuzzy-search every workspace, modal, tutorial, and save/export command from the keyboard."},
                {"label": "Tour Screen Button", "detail": "Launches this multi-pin pop-up walkthrough for whichever screen you are on inside any Live Study, without resetting your data."},
                {"label": "Activity / Downloads", "detail": "Tracks model downloads, SHA-256 verification, and live RAM/CPU telemetry during heavy pipeline runs."},
                {"label": "Researcher Profile Menu", "detail": "Locks the workstation or switches between password-protected researcher accounts with separate study folders and encrypted vaults."},
            ],
            "Shared herbarium and lab workstations require per-researcher profile isolation so each investigator's ORCID slips, API keys, and studies stay separated.",
        ),
        _step(
            "chrome_settings_modal", "chrome", 1, ch1, 5, "settings_dialog", "voucher_harvester",
            "settings-modal", ["open-settings-btn"],
            "Settings Dialog: All 7 Studio Categories Explained",
            "Plantmatics automatically opened Settings so you can inspect all 7 configuration panels before starting data acquisition.",
            [
                {"label": "Appearance", "detail": "Switch between Dark + Paper Hybrid (matte dark lightbox + #F7F4EE archival reading sheet), Full Dark, or Light Archival, plus 5 interface languages."},
                {"label": "Study Scope & Authorities", "detail": "Edit genus/family/species scope, 12-bauplan profile, evolutionary mode, and bootstrap Gold/Silver determiner rosters via IPNI + Bionomia."},
                {"label": "Connections & API Vault", "detail": "Store optional GBIF, JSTOR, TROPICOS, or Pteridoportal credentials in the per-user AES-256-GCM vault."},
                {"label": "Analysis Guardrails", "detail": "Switch Preset / Guided / Expert tiers and test the non-bypassable Out-of-Fold Anti-Leakage Lock."},
                {"label": "Curator, Compute & Updates", "detail": "Set ORCID attribution & IUCN vault passphrase, tune CPU/GPU/Warm-R budgets, and install verified single-step updates."},
            ],
            "Centralizing nomenclatural authority tiers, statistical guardrails, and hardware budgets ensures every downstream script reads one audited configuration.",
            ui_action={"open_settings_tab": "appearance"},
        ),
        # ---- CHAPTER 2: HARVESTER (6 steps) ----
        _step(
            "harvest_router_bar", "harvester", 2, ch2, 1, "harvester_portals", "voucher_harvester",
            "harvester-taxon-input", ["harvester-region-select", "harvester-smart-route-btn"],
            "Taxon & Geographic Smart-Router Bar",
            "Controls which taxa and regions the multi-portal harvester queries, and automatically activates the highest-coverage regional herbarium networks.",
            [
                {"label": "Target Taxa Input", "detail": "Accepts a single genus, comma-separated genera, family, or focal species list."},
                {"label": "Geographic Scope Dropdown", "detail": "Targets Global, North America, Europe, Australia/NZ, Neotropics, Asia, or Africa."},
                {"label": "Smart Auto-Route", "detail": "Automatically toggles the optimal keyless portals and Symbiota sub-portals (e.g., SERNEC for SE North America, AVH for Australasia)."},
                {"label": "Sync Scope to Study", "detail": "Appears whenever you edit scope here so one click updates your study's global config."},
            ],
            "Regional herbarium portals frequently hold digitized loans and high-res sheets years before they propagate to global aggregators.",
            ui_action={"close_modals": True, "tab": "portals"},
        ),
        _step(
            "harvest_portal_matrix", "harvester", 2, ch2, 2, "harvester_portals", "voucher_harvester",
            "portal-toggle-gbif", ["harvester-open-vault-btn", "harvester-dropin-btn"],
            "9 Keyless Herbarium Networks, Optional Keys & IIIF/JSTOR Drop-In",
            "Toggle global and regional herbarium portals, inspect API credential status, or drop in custom IIIF manifests and JSTOR Global Plants Type links.",
            [
                {"label": "Keyless Networks", "detail": "GBIF, iDigBio, AVH/ALA, Symbiota (SERNEC, SEINet, Neotrop), Naturalis, DiSSCo, and JACQ work immediately with zero login."},
                {"label": "Optional Keyed Portals & Vault", "detail": "Protected portals prompt safely for encrypted vault keys or can be skipped cleanly."},
                {"label": "IIIF & JSTOR Drop-In", "detail": "Ingests high-resolution museum IIIF image manifests and JSTOR Global Plants type links directly into the study."},
            ],
            "Combining global aggregators with IIIF type portals ensures digitized Holotypes and Isotypes anchor the morphological ordination.",
            ui_action={"tab": "portals"},
        ),
        _step(
            "harvest_scope_quality", "harvester", 2, ch2, 3, "harvester_scope", "voucher_harvester",
            "harvester-bbox-map-card", ["harvester-countries-input", "harvester-gbif-doi-toggle"],
            "Scope & Quality Tab: BBox Map, GPS Precision & Synonym Expansion",
            "Automatically switched to the Scope & Quality tab where spatial filters, image quality thresholds, and nomenclatural synonym expansion live.",
            [
                {"label": "MapLibre BBox Drawer & Presets", "detail": "Draw a custom bounding box or click a regional preset to restrict geographic intake."},
                {"label": "Countries / States / TDWG", "detail": "Combine ISO country codes, state/province names, and TDWG botanical regions."},
                {"label": "Quality & Precision Sliders", "detail": "Set Max Records per taxon, Max GPS Uncertainty (m), and Min Megapixels so blurry thumbnails never enter Step 02 Vision."},
                {"label": "Synonyms, Ungeoref & GBIF DOI", "detail": "Expand historical synonyms via POWO/WFO, retain historic ungeoreferenced Types for morphometrics, and optionally request a citable GBIF Download DOI."},
            ],
            "Retaining historic ungeoreferenced Types for morphology while enforcing GPS uncertainty thresholds for ecology prevents both nomenclatural blindness and spatial noise.",
            ui_action={"tab": "scope"},
        ),
        _step(
            "harvest_sync_action", "harvester", 2, ch2, 4, "harvester_actions", "voucher_harvester",
            "harvester-sync-study-btn", ["harvester-estimate-btn", "harvester-run-live-btn"],
            "Hands-On: Sync Real Multi-Portal Study Feed",
            "Use the top-right Harvester action bar to dry-estimate record counts, sync an existing study's Darwin Core feed, or run a live online harvest.",
            [
                {"label": "API Keys Button", "detail": "Opens the encrypted Portal Connections vault."},
                {"label": "Dry-Run Estimate", "detail": "Queries record totals across selected portals before downloading any images."},
                {"label": "Sync Active Study Feed", "detail": "Ingests and deduplicates this study's real multi-portal Darwin Core archive right now (100% offline-safe)."},
                {"label": "Run Live Online Harvest", "detail": "Queries live remote APIs in real time for custom studies."},
            ],
            "Deduplicating multi-portal feeds before segmentation prevents identical duplicate herbarium sheets from inflating statistical sample size (pseudoreplication).",
            ui_action={"tab": "portals"},
            hands_on={
                "kind": "click_or_state",
                "target_testid": "harvester-sync-study-btn",
                "state_key": "harvesterSession",
                "prompt": "Click 'Sync Active Study Feed' inside the spotlight to fuse cross-portal Darwin Core duplicates live.",
            },
        ),
        _step(
            "harvest_dedup_queue", "harvester", 2, ch2, 5, "harvester_queue", "voucher_harvester",
            "harvester-dedup-summary", ["harvester-tab-queue", "harvester-send-composer-btn"],
            "4-Layer Cross-Portal Deduplication & Exsiccatae Fusion",
            "Displays the fused voucher queue after reconciling persistent IDs (occurrenceID/GBIF ID), catalog numbers, and collector + collection-number exsiccatae duplicates.",
            [
                {"label": "Unique Vouchers Pill", "detail": "Exact count of biologically distinct herbarium records entering the database."},
                {"label": "Merged Cross-Portal Duplicates", "detail": "Shows how many redundant GBIF/SERNEC/iDigBio copies of the exact same physical sheet were merged without losing metadata."},
                {"label": "Exsiccatae Groups", "detail": "Links duplicate sheets collected from the same plant gathering across different herbaria (e.g., Holotype + Isotype) so cross-validation never leaks clones across train/test splits."},
                {"label": "Real Voucher Cards", "detail": "Preview real museum thumbnails, institution codes, type badges, and source portals."},
            ],
            "Grouping duplicate exsiccatae sheets into one biological individual prevents inflated accuracy in out-of-fold CDA and Random Forest models.",
            ui_action={"tab": "queue", "ensure_sync": True},
        ),
        _step(
            "harvest_send_composer", "harvester", 2, ch2, 6, "harvester_queue", "voucher_harvester",
            "harvester-send-composer-btn", ["harvester-tab-queue"],
            "Hand Off Deduplicated Cohort to Pipeline",
            "Once your harvested or synced voucher queue passes inspection, this button passes the study summary badge directly to the Analysis Pipeline.",
            [
                {"label": "Send to Analysis Composer", "detail": "Navigates to Pipeline with Harvester's unique voucher count and DOI summary bound to Stage 01."},
            ],
            "Next we inspect the raw unsegmented museum sheets on the Specimen Bench so you can verify Plantmatics never fabricates masks or metrics before a real run.",
            ui_action={"tab": "queue"},
        ),
        # ---- CHAPTER 3: PRE-RUN SPECIMEN BENCH (4 steps) ----
        _step(
            "bench_prerun_honest", "bench_prerun", 3, ch3, 1, "bench_prerun", "specimen_bench_3col",
            "unsegmented-voucher-banner", ["active-sheet-viewport", "bench-empty-study-state"],
            "Honest Zero-Spoof Pre-Run Lightbox",
            "Before Step 02 LeafMachine3 ONNX Vision runs, the Specimen Bench displays the untouched high-resolution museum photograph with ZERO fabricated polygons, fake ruler calibrations, or dummy triage pills.",
            [
                {"label": "Unsegmented Banner", "detail": "Explicitly confirms that no computer-vision masks exist yet in the SQLite database for this sheet."},
                {"label": "Run Live ONNX Button", "detail": "Runs real LeafMachine3 ONNX inference on this single sheet right now if you want to spot-check segmentation before a full cohort run."},
            ],
            "Visual honesty lets you verify whether the ONNX models actually detect leaves, reproductive organs, and rulers on your real scans rather than masking errors with mock overlays.",
            ui_action={"close_modals": True},
        ),
        _step(
            "bench_drop_preview", "bench_prerun", 3, ch3, 2, "bench_prerun", "specimen_bench_3col",
            "drop-vision-preview-zone", ["voucher-filmstrip"],
            "Drop & Run Single-Sheet Live ONNX Preview",
            "Lets you drag-and-drop any local herbarium photo (.jpg, .png, .webp) onto the bench for immediate real-time LeafMachine3 organ detection and automatic ruler calibration without altering your study database.",
            [
                {"label": "Drop Zone / Pick Image", "detail": "Runs real local ONNX segmentation + ruler tick detection and overlays the resulting contours in seconds."},
                {"label": "Ruler Badge & Clear", "detail": "Shows detected pixels/mm and lets you dismiss the temporary preview back to your active study vouchers."},
            ],
            "Fast single-sheet prototyping helps verify image resolution, lighting, and bauplan compatibility before processing thousands of museum scans.",
        ),
        _step(
            "bench_compare_type", "bench_prerun", 3, ch3, 3, "bench_prerun", "specimen_bench_3col",
            "compare-type-btn", ["holotype-split-pane", "active-sheet-viewport"],
            "Hands-On: 50/50 Holotype Split-Compare Lightbox",
            "Splits the dark-room stage 50/50 so you can visually compare the active voucher side-by-side against the digitized Holotype or Type Anchor of its taxon.",
            [
                {"label": "Compare Type (T)", "detail": "Toggles the synchronized dual-sheet lightbox view."},
                {"label": "Sync Zoom Button", "detail": "Locks pan and zoom magnification across both sheets so leaf bases, pubescence, and venation compare at equal scale."},
            ],
            "Under the International Code of Nomenclature (ICN), species names are anchored exclusively to physical Type specimens—side-by-side inspection catches misapplied names immediately.",
            hands_on={
                "kind": "click_target",
                "target_testid": "compare-type-btn",
                "prompt": "Click 'Compare Type' inside the spotlight to open the 50/50 Holotype Split-Compare Lightbox.",
            },
        ),
        _step(
            "bench_caliper_tool", "bench_prerun", 3, ch3, 4, "bench_prerun", "specimen_bench_3col",
            "caliper-tool-btn", ["caliper-hud", "active-sheet-viewport"],
            "Hands-On: 2-Click Vernier Caliper Scale Calibration",
            "Calibrates exact pixels-per-millimeter (px/mm) directly from a physical herbarium scale bar or metric ruler mounted on the sheet.",
            [
                {"label": "Caliper Tool (C)", "detail": "Activates 2-click ruler calibration; enter the known span (default 10 mm) in the HUD, then click two ruler ticks on the image."},
                {"label": "Scale Firewall Readout", "detail": "Saves the exact px/mm into SQLite and stamps an ORCID curatorial audit entry so absolute blade lengths (cm) unlock safely."},
            ],
            "Without verified px/mm calibration, the Strict Scale Firewall blocks absolute size metrics from entering morphospace so camera zoom differences never masquerade as new species.",
            hands_on={
                "kind": "click_or_state",
                "target_testid": "caliper-tool-btn",
                "state_key": "hasCalibratedVoucher",
                "prompt": "Click 'Caliper' inside the spotlight (and optionally click two ticks on the mounted ruler) to calibrate px/mm.",
            },
        ),
        # ---- CHAPTER 4: MORPHOMETRICS LAB (4 steps) ----
        _step(
            "morph_intake_sync", "morphometrics", 4, ch4, 1, "morph_intake", "morphometrics_studio",
            "morph-sync-study-btn", ["morph-intake-pane", "morph-capability-pills"],
            "Hands-On: Morphometrics Intake, Zero-Vision & 7 MFA Trait Blocks",
            "Ingests outlines, masks, .tps/.nts landmarks, caliper CSVs, or NEXUS character matrices—and syncs directly with your active study's herbarium vouchers.",
            [
                {"label": "Sync from Active Study", "detail": "Inspects your study's vouchers, outlines, landmarks, and bench measurements to populate capability pills."},
                {"label": "Dropzone & Local Folder Scanner", "detail": "Supports Zero-Vision workflows (manual calipers, tpsDig2, ImageJ, flora keys) with zero GPU requirement."},
                {"label": "MFA Block Selector", "detail": "Routes each file into one of 7 Multiple Factor Analysis blocks (Outline, ECT, Landmarks, Micro_Organ, Bench_Anatomy, Discrete_Traits, Vision_Sheet) so high-dimensional outlines never drown out diagnostic micro-traits."},
            ],
            "Block-balanced Multiple Factor Analysis (MFA) equalizes variance across trait suites so 40 Fourier harmonics do not overwhelm 3 diagnostic reproductive characters.",
            ui_action={"tab": "intake"},
            hands_on={
                "kind": "click_or_state",
                "target_testid": "morph-sync-study-btn",
                "state_key": "morphSession",
                "prompt": "Click 'Sync from Active Study' inside the spotlight to profile your study's morphometric capabilities.",
            },
        ),
        _step(
            "morph_bauplan_panel", "morphometrics", 4, ch4, 2, "morph_bauplan", "morphometrics_studio",
            "morph-bauplan-panel", ["morph-tab-bauplan", "morph-bauplan-grid"],
            "12-Bauplan Homology Router, Organ Zonation & Scale Firewall",
            "Automatically opened the Bauplan & Homology tab, which tailors computer vision, symmetry, and organ homology across all vascular plant architectures.",
            [
                {"label": "12 Vascular Bauplan Grid", "detail": "Choose Rosette+Cauline Herb, Woody Cut-Branch, Compound Leaflet, Fern Frond, Graminoid, Conifer, Succulent, Aquatic, and more."},
                {"label": "Symmetry & Primary Organ Zone", "detail": "Configures bilateral/radial symmetry and isolates homologous zones (e.g., basal rosette vs. cauline stem leaves) to prevent heteroblastic mixing."},
                {"label": "Closed EFA & Strict Scale Firewall", "detail": "Toggles closed Elliptic Fourier Analysis and ensures uncalibrated scans use scale-free shape descriptors only."},
                {"label": "Apply Configuration", "detail": "Persists the bauplan homology rules and recalculates which of the 22 downstream analyses are applicable."},
            ],
            "Comparing a basal rosette leaf against an upper cauline stem leaf creates false species clusters; bauplan-aware organ zonation enforces true botanical homology.",
            ui_action={"tab": "bauplan", "ensure_sync": True},
        ),
        _step(
            "morph_analyses_picker", "morphometrics", 4, ch4, 3, "morph_analyses", "morphometrics_studio",
            "morph-analysis-picker", ["morph-tab-analyses", "morph-run-composer-btn"],
            "22 Modular Morphometric Analyses & Diagnostic Key Preview",
            "Automatically opened the 22 Analyses picker where every applicable statistical method is unlocked dynamically based on your study's actual detected data.",
            [
                {"label": "Preset Profiles", "detail": "One-click bundles for Full Integrative Monograph, Shape-Only Outline+ECT, Landmark GPA, or Traditional Caliper Matrix."},
                {"label": "Method Toggle Cards & Gears", "detail": "Enable/disable EFA harmonics, 32x360 Euler Characteristic Transform (ECT), Procrustes GPA, Gower/FAMD, Student-t GMM, and Out-of-Fold Shrinkage CDA, or click a gear to tune parameters."},
                {"label": "Applicability Lock Badges", "detail": "Methods whose input prerequisites are absent (e.g., 3D landmarks) stay cleanly locked with a plain-English reason."},
            ],
            "Automated prerequisite checking prevents invalid statistical runs (such as running landmark GPA on un-landmarked outlines) while keeping full analytical transparency.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
        _step(
            "morph_bind_composer", "morphometrics", 4, ch4, 4, "morph_analyses", "morphometrics_studio",
            "morph-run-composer-btn", ["morph-step07-preview", "morph-tab-analyses"],
            "Step 07 Integration Preview & Bind Morphometrics Plan",
            "Summarizes exactly how your selected morphometric outputs will feed into Step 07 Integrative Triage and Dichotomous Key synthesis.",
            [
                {"label": "Step 07 Stream Preview", "detail": "Confirms whether absolute size, shape ordination, and discrete bench traits contribute to the final multi-stream verdict."},
                {"label": "Send Plan to Pipeline", "detail": "Locks your chosen morphometrics plan into the active study for Stage 03-04 execution."},
            ],
            "Next we verify the Ecology Lab's real clipped GeoTIFF climate and soil layers.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
        # ---- CHAPTER 5: ECOLOGY LAB (5 steps) ----
        _step(
            "eco_layers_sync", "ecology", 5, ch5, 1, "eco_layers", "ecology_studio",
            "ecology-sync-study-btn", ["ecology-layers-pane", "ecology-detected-files"],
            "Hands-On: Ecological GeoTIFF Sync, Global COGs & CMIP6 Scenarios",
            "Inspects real clipped WorldClim climate rasters, SOLUS/SoilGrids edaphic GeoTIFFs, custom GIS shapefiles, and field soil/phenology tables.",
            [
                {"label": "Sync from Active Study", "detail": "Loads the study's real clipped GeoTIFFs and georeferenced voucher localities and reports exact spatial overlap percentage."},
                {"label": "Global Built-In COG Domains", "detail": "Toggle Climate (WorldClim/CHELSA), Soils (SOLUS/SoilGrids), Topography, Lithology, and Hydrology Cloud-Optimized GeoTIFF streams."},
                {"label": "CMIP6 Future & LGM Paleo", "detail": "Optionally project ecological niches to SSP2-4.5/SSP5-8.5 future climates or Last Glacial Maximum refugia."},
                {"label": "Continuous vs. Categorical Override", "detail": "Set each raster's variable type (e.g., continuous pH vs. categorical bedrock geology) before modeling."},
            ],
            "Explicit spatial overlap diagnostics catch projection mismatches or empty rasters before Step 05 Spatial Random Forest spends compute.",
            ui_action={"tab": "layers"},
            hands_on={
                "kind": "click_or_state",
                "target_testid": "ecology-sync-study-btn",
                "state_key": "ecologySession",
                "prompt": "Click 'Sync from Active Study' inside the spotlight to inspect the study's clipped WorldClim and SOLUS GeoTIFFs.",
            },
        ),
        _step(
            "eco_raster_map", "ecology", 5, ch5, 2, "eco_layers", "ecology_studio",
            "ecology-raster-map-panel", ["ecology-render-raster-btn", "ecology-layers-pane"],
            "Hands-On: Live MapLibre GeoTIFF Raster Overlay & Legend",
            "Renders any real clipped GeoTIFF raster directly onto the interactive MapLibre map beneath your voucher occurrence points.",
            [
                {"label": "Raster Layer Selector", "detail": "Switch between bioclimatic layers (e.g., BIO1 Mean Temp, BIO12 Precip) and soil/edaphic horizons."},
                {"label": "Color Ramp Picker", "detail": "Choose colorblind-safe Viridis, Magma, Cividis, or Terrain palettes."},
                {"label": "Render Layer on Map", "detail": "Projects the real GeoTIFF pixel array with min/max units in the legend strip below."},
            ],
            "Visually inspecting rasters against voucher points reveals microhabitat edaphic islands (such as granite flatrocks or calcareous cliffs) immediately.",
            ui_action={"tab": "layers", "ensure_sync": True},
            hands_on={
                "kind": "click_target",
                "target_testid": "ecology-render-raster-btn",
                "prompt": "Click 'Render Layer on Map' inside the spotlight to project a real clipped GeoTIFF raster onto the map.",
            },
        ),
        _step(
            "eco_hygiene_panel", "ecology", 5, ch5, 3, "eco_hygiene", "ecology_studio",
            "ecology-hygiene-panel", ["ecology-tab-hygiene", "eco-root-depth-select"],
            "Coordinate Hygiene, Soil Root-Zone Depth & Spatial Thinning",
            "Automatically opened the Coordinate Hygiene tab, which filters spatial bias, coordinate errors, and mismatched soil horizons before niche modeling.",
            [
                {"label": "Auto-Quarantine & Overrides", "detail": "Flags ocean drops, country centroids, botanical gardens, and swapped lat/lon; individual records can be manually rescued or quarantined below."},
                {"label": "GPS Uncertainty & Thinning Sliders", "detail": "Exclude coarse coordinates above your meter cutoff and thin dense roadside sampling clusters (km) to reduce spatial autocorrelation."},
                {"label": "Accessible Area (M) & Soil Root-Zone Depth", "detail": "Defines the BAM background dispersal polygon and matches SOLUS/SoilGrids sampling depth to plant rooting habit (0-30 cm herbs vs. 0-200 cm woody trees)."},
            ],
            "Matching soil sampling depth to bauplan root architecture and applying spatial block cross-validation eliminates inflated niche divergence scores.",
            ui_action={"tab": "hygiene", "ensure_sync": True},
        ),
        _step(
            "eco_analyses_picker", "ecology", 5, ch5, 4, "eco_analyses", "ecology_studio",
            "ecology-analysis-picker", ["ecology-iucn-preview-bar", "ecology-tab-analyses"],
            "IUCN Criterion B Preview & 20 Ecological / SDM Analyses",
            "Automatically opened the 20 Analyses tab displaying live IUCN Extent of Occurrence (EOO) / Area of Occupancy (AOO) metrics and selectable niche tests.",
            [
                {"label": "IUCN EOO / AOO Preview Bar", "detail": "Computes live convex-hull EOO (km²) and 2x2 km grid AOO per taxon directly from cleaned occurrence coordinates."},
                {"label": "Preset Profiles & Method Cards", "detail": "Toggle Spatial Block-CV Random Forest, MaxEnt SDM, Broennimann PCA-env niche equivalency, Nunes-Pearson nulls, VIF collinearity pruning, and circular phenology."},
            ],
            "Null-model niche tests (Nunes-Pearson / Schoener's D) prove whether two lineages occupy genuinely distinct microhabitats or merely experience different background climates in allopatry.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
        _step(
            "eco_bind_composer", "ecology", 5, ch5, 5, "eco_analyses", "ecology_studio",
            "ecology-run-composer-btn", ["ecology-step07-preview", "ecology-tab-analyses"],
            "Bind Ecology & Phenology Plan to Pipeline",
            "Locks your selected GeoTIFF layers, coordinate hygiene rules, and niche analyses into Stage 05 of the Analysis Pipeline.",
            [
                {"label": "Send Ecology Plan to Pipeline", "detail": "Updates Stage 05 summary metrics and guarantees Step 05 R scripts honor your exact root-depth and thinning settings."},
            ],
            "Next we inspect the Genomics & Cytology Lab's real NCBI sequences, VCF SNPs, and CCDB chromosome records.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
    ]
