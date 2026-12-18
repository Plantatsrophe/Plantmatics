"""Master interactive tutorial anatomy specifications for Chapters 6-11 (30 component steps).

Covers Genomics & Cytology, Pipeline Execution (with strict Live Mini-Run gate),
Post-Run Specimen Bench, Triage & Maps, Custom Models 4-Gate Studio, and Publication Studio.
"""

from __future__ import annotations

from typing import Any, Dict, List

from plantmatics.gui_backend.tutorial_curriculum_early import _step


def build_late_curriculum_steps() -> List[Dict[str, Any]]:
    """Return Chapters 6-11 (Genomics, Pipeline, Post-Run Bench, Triage & Maps, Sidecar, Publication)."""
    ch6 = "Genomics & Cytology Lab: Sequences, Vouchers & 21 Analyses"
    ch7 = "Pipeline: Guardrails, Stage Popovers & Live Execution"
    ch8 = "Post-Run Specimen Bench: Real ONNX Masks & Curation"
    ch9 = "Triage & Maps: Linked Brushing, Synthesis & 300-DPI Plates"
    ch10 = "Custom Models: 4-Gate Firewall, Hub & Training Wizard"
    ch11 = "Publication: 8-Style Keys, IUCN Vault & RO-Crate"
    return [
        # ---- CHAPTER 6: GENOMICS & CYTOLOGY LAB (5 steps) ----
        _step(
            "geno_intake_sync", "genomics", 6, ch6, 1, "geno_intake", "genomics_studio",
            "genomics-sync-study-btn", ["genomics-intake-pane", "genomics-cytology-card"],
            "Hands-On: Genomics Intake, Dynamic Cytology & Native Toolchain",
            "Ingests any molecular data format (VCF, PLINK, FASTA, PHYLIP, NEXUS, Newick, SSR, AFLP, .Q, Cytology CSV) alongside real NCBI GenBank alignments and CCDB chromosome counts.",
            [
                {"label": "Sync from Active Study", "detail": "Loads this study's real NCBI alignments, empirical SNP VCFs, and chromosome-count tables into the session."},
                {"label": "Dynamic Cytology Card", "detail": "Configure genus base chromosome number (base x), import custom flow-cytometry/CCDB CSVs, or enable Holocentric Dysploid Bypass (for Cyperaceae/Juncaceae)."},
                {"label": "Bundled Native Toolchain", "detail": "Shows which local phylogenetic & sequence tools are ready offline (zero cloud upload required)."},
            ],
            "Explicitly separating polyploid cytotypes from homoploid lineages prevents whole-genome duplication from distorting SNP allele-frequency tests.",
            ui_action={"tab": "intake"},
            hands_on={
                "kind": "click_or_state",
                "target_testid": "genomics-sync-study-btn",
                "state_key": "genomicsSession",
                "prompt": "Click 'Sync from Active Study' inside the spotlight to load real NCBI alignments, VCFs, and CCDB cytology.",
            },
        ),
        _step(
            "geno_compartments", "genomics", 6, ch6, 2, "geno_intake", "genomics_studio",
            "genomics-detected-files", ["genomics-capability-pills", "genomics-intake-pane"],
            "Genomic Compartment Routing (Nuclear vs. Plastid vs. nrDNA)",
            "Displays every detected sequence/SNP file and its assigned genomic compartment so biparental nuclear loci stay cleanly separated from uniparental plastid/mitochondrial captures.",
            [
                {"label": "Capability Pills", "detail": "Summarizes sample counts, loci, allele read depths (AD), invariant sites, detected polyploids, and outgroups."},
                {"label": "Compartment Dropdown", "detail": "Assign each file to nuclear, plastid, mitochondrial, nrDNA_ITS, or cytology to unlock cytonuclear discordance tanglegrams."},
            ],
            "Chloroplast capture is pervasive in vascular plants; routing plastid and nuclear alignments separately reveals introgression and allopolyploid maternal parents.",
            ui_action={"tab": "intake", "ensure_sync": True},
        ),
        _step(
            "geno_sample_map", "genomics", 6, ch6, 3, "geno_samples", "genomics_studio",
            "genomics-sample-map", ["genomics-tab-samples", "genomics-save-sample-map-btn"],
            "Sample-to-Voucher Linker & G1-G4 Evidentiary Firewall",
            "Automatically opened the Sample Map tab where molecular accessions link to physical herbarium vouchers, ploidy metadata, and ingroup/outgroup roles.",
            [
                {"label": "Bulk Outgroup Selector", "detail": "Assigns phylogenetic rooting taxa across matching sample rows in one click."},
                {"label": "Sample Role & Voucher Link", "detail": "Links GenBank/SRA/VCF sample IDs to exact catalog numbers while enforcing the G1-G4 Evidentiary Firewall so unvouchered public accessions never corrupt morphological training pools."},
                {"label": "Save Sample Map", "detail": "Persists sample roles and updates applicable Step 06 analyses."},
            ],
            "Linking molecular tips to vouchered museum sheets ensures any taxonomic revision remains permanently verifiable by future botanists.",
            ui_action={"tab": "samples", "ensure_sync": True},
        ),
        _step(
            "geno_analyses_picker", "genomics", 6, ch6, 4, "geno_analyses", "genomics_studio",
            "genomics-analysis-picker", ["genomics-tab-analyses", "genomics-run-composer-btn"],
            "21 Modular Phylogenomic, PopGen & Polyploid Analyses",
            "Automatically opened the 21 Analyses picker covering coalescent delimitation, hybrid zones, paralog screening, and population genomics.",
            [
                {"label": "Preset Profiles", "detail": "Quick-select Phylogenomics, SNP PopGen & Hybrids, Polyploid Reticulation, or Single-Locus Barcode QC."},
                {"label": "Method Cards & Guardrails", "detail": "Includes IQ-TREE/ASTRAL, HDplot paralog & ploidy diagnostics, triangulaR hybrid index, cytonuclear tanglegrams, and coalescent gdi—with automatic single-locus species-split capping when only 1 locus is present."},
            ],
            "Single-locus barcoding alone cannot justify formal species splits under integrative taxonomy; Plantmatics automatically caps single-locus evidence and documents the gap.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
        _step(
            "geno_bind_composer", "genomics", 6, ch6, 5, "geno_analyses", "genomics_studio",
            "genomics-run-composer-btn", ["genomics-tab-analyses"],
            "Bind Genomics & Cytology Plan to Pipeline",
            "Binds your selected molecular compartments, sample map, and analyses into Stage 06 of the Pipeline DAG.",
            [
                {"label": "Send Genomics Plan to Pipeline", "detail": "Returns to Pipeline with your verified file count and selected analysis plan ready to execute."},
            ],
            "Now all three data labs are verified—next we inspect Pipeline guardrails and execute the live mini-run.",
            ui_action={"tab": "analyses", "ensure_sync": True},
        ),
        # ---- CHAPTER 7: PIPELINE & LIVE EXECUTION (6 steps) ----
        _step(
            "pipe_scope_mode", "pipeline", 7, ch7, 1, "composer_top", "composer",
            "execution-mode-toggle", ["composer-taxon-scope-kpi", "composer-settings-btn"],
            "Study Scope KPIs, Run vs. Dry-Run Toggle & Guardrails Shortcut",
            "The Pipeline header confirms your active Taxonomic Scope, Geographic Scope, Bauplan Architecture, and Cohort Status alongside execution controls.",
            [
                {"label": "Run Full Analysis vs. Validate Plan (Dry Run)", "detail": "Live mode executes real Python/ONNX/R stages; Dry Run verifies DAG dependencies and parameters in seconds without writing results."},
                {"label": "Guardrails Button", "detail": "Opens Settings -> Analysis Guardrails to inspect statistical cutoffs or audit the Anti-Leakage Lock."},
            ],
            "Confirming scope KPIs right above the Run button prevents launching multi-hour analyses against the wrong genus or bauplan.",
            ui_action={"open_stage_gear": ""},
        ),
        _step(
            "pipe_recipes", "pipeline", 7, ch7, 2, "composer_top", "composer",
            "composer-recipe-full_monograph", ["composer-guardrail-banner", "composer-flow"],
            "Goal-Driven Workflow Presets",
            "One-click workflow chips reconfigure which pipeline stages run together based on your research objective.",
            [
                {"label": "Preset Chips", "detail": "Switch rapidly between Full Integrative Monograph, Rapid MisID Triage, Morpho-Ecological Delimitation, or Molecular Phylogenomics without manually toggling each stage switch."},
            ],
            "Goal-driven presets prevent researchers from accidentally omitting a prerequisite stage (such as Vision before Morphometrics) while supporting partial-data studies.",
            ui_action={"open_stage_gear": ""},
        ),
        _step(
            "pipe_guardrail_banner", "pipeline", 7, ch7, 3, "composer_top", "composer",
            "composer-guardrail-banner", ["composer-flow"],
            "Multi-Stream Corroboration Guardrail Banner",
            "Real-time scientific policy banner checking whether your active pipeline stages satisfy the >= 2 independent evidence stream requirement for formal species splits.",
            [
                {"label": "Formal Species-Split Eligible (Green)", "detail": "Active when at least two independent evidence streams (e.g., Morphology + Ecology or Genomics) are enabled."},
                {"label": "Partial-Modality Scope (Amber)", "detail": "Automatically blocks formal species splits when fewer than 2 streams are active, while keeping MisID Triage & Keys enabled."},
                {"label": "OOF CDA Glossary (?) & Custom Badge", "detail": "Hover/click ? for statistical definitions; any custom alpha threshold stamps an immutable Exploratory Custom-Threshold badge."},
            ],
            "Enforcing multi-stream corroboration upfront guards against taxonomic inflation caused by phenotypic plasticity in a single trait.",
            ui_action={"open_stage_gear": ""},
        ),
        _step(
            "pipe_compute_strip", "pipeline", 7, ch7, 4, "composer_top", "composer",
            "composer-compute-estimate", ["pipeline-progress-card", "composer-flow"],
            "Hardware Profile, Runtime Estimate & Calibrated ETA Bar",
            "Estimates wall-clock duration, CPU threads, RAM footprint, and active ONNX accelerator before execution—then displays live EWMA-calibrated per-stage progress during the run.",
            [
                {"label": "Accelerator & Thread Summary", "detail": "Reflects your auto-detected hardware tier (Eco, Balanced, Max Performance) and GPU/CPU backend."},
                {"label": "Switch to Eco / Hardware", "detail": "One-click RAM throttling for laptops or direct jump to Compute Settings."},
                {"label": "Stage Breakdown Progress Card", "detail": "Tracks exact items completed and cached vs. live stages once execution begins."},
            ],
            "Hardware-aware thread and RAM budgeting avoids out-of-memory crashes on laptops while saturating multi-core workstations.",
            ui_action={"open_stage_gear": ""},
        ),
        _step(
            "pipe_stage_popovers", "pipeline", 7, ch7, 5, "composer_stages", "composer",
            "stage-popover-ecology", ["stage-gear-ecology", "composer-parallel-lane"],
            "DAG Stage Switches & Contextual Stage Gear Popovers",
            "Plantmatics opened the Ecology Stage Gear popover so you can see how every stage card exposes inline model engines, custom files, and lab deep-links.",
            [
                {"label": "Parallel Independent Evidence Lane", "detail": "Steps 03-04 Morphometrics, Step 05 Ecology, and Step 06 Genomics execute concurrently via the LPT DAG scheduler with Warm-R workers."},
                {"label": "Stage Toggle Switches", "detail": "Enable or disable individual modalities cleanly (at least one stage stays enabled)."},
                {"label": "Stage Gear Popovers", "detail": "Configure ecology engine, genomic bait kit, bench CSV, or jump straight into that modality's dedicated lab."},
            ],
            "Parallel execution across independent evidence streams cuts total monograph runtime while keeping each stream statistically isolated until Step 07 synthesis.",
            ui_action={"open_stage_gear": "ecology"},
        ),
        _step(
            "pipe_execute_minirun", "pipeline", 7, ch7, 6, "composer_run", "composer",
            "launch-dag-job-btn", ["composer-flow"],
            "Mandatory Hands-On: Execute Real Live Mini-Run (Steps 02 to 07)",
            "Click Run Live Mini-Run now to execute real LeafMachine3 ONNX segmentation, ruler calibration, dynamic organ cropping, Warm-R EFA/CDA, Spatial RF SDM, genomics, and 300-DPI synthesis live on your machine.",
            [
                {"label": "Run Live Mini-Run Button", "detail": "Launches the real isolated Sandbox pipeline; Steps 08-11 unlock automatically as soon as real empirical results finish writing to SQLite."},
                {"label": "Cancel Run Button", "detail": "Appears while running if you ever need to safely abort a long job."},
            ],
            "Running the actual end-to-end pipeline proves every ONNX model, R package, and database contract works cleanly on your hardware with zero spoofed outputs.",
            ui_action={"open_stage_gear": "", "execution_mode": "live"},
            requires_run_complete=True,
            hands_on={
                "kind": "pipeline_run",
                "target_testid": "launch-dag-job-btn",
                "state_key": "hasCompletedRun",
                "prompt": "Click 'Run Live Mini-Run' inside the spotlight and wait for Steps 02-07 to complete live (auto-advances when finished).",
            },
        ),
        # ---- CHAPTER 8: POST-RUN SPECIMEN BENCH (7 steps) ----
        _step(
            "bench_filmstrip_triage", "bench_postrun", 8, ch8, 1, "bench_postrun", "specimen_bench_3col",
            "voucher-filmstrip", ["filmstrip-search-input", "filmstrip-filter-misid"],
            "Virtualized Specimen Filmstrip, Triage Filters & Keyboard Flip",
            "Your live mini-run populated empirical triage statuses across every voucher. Use the left filmstrip to isolate flagged MisIDs, Type anchors, or sheets with micro-organ detail crops.",
            [
                {"label": "Sort & Instant Search", "detail": "Sort MisID First, Taxon A-Z, or Herbarium; filter live by catalog number, taxon, collector, or county."},
                {"label": "Filter Chips (All / MisID / Types / Detail)", "detail": "One-click triage queues—clicking MisID focuses immediately on specimens discordant with their museum label."},
                {"label": "Keyboard Flip (J / K / Arrows)", "detail": "Step rapidly across thousands of sheets with predictive 3-neighbor image prefetching."},
            ],
            "Triaging discordant sheets first focuses curator time on the small fraction of misidentified or cryptic vouchers that alter species boundaries.",
        ),
        _step(
            "bench_real_masks", "bench_postrun", 8, ch8, 2, "bench_postrun", "specimen_bench_3col",
            "mask-toggle-btn", ["active-sheet-viewport", "mask-qc-exclude-btn"],
            "Real LeafMachine3 ONNX Polygons, Organ Zones & QC Exclusion",
            "Every green/gold contour overlaid on the herbarium sheet is a genuine LeafMachine3 ONNX polygon computed moments ago during Step 02 (subtracting insect holes cleanly).",
            [
                {"label": "Mask Toggle (M)", "detail": "Show or hide real ONNX organ polygons and pose keypoints over the scan."},
                {"label": "Click Any Organ Polygon", "detail": "Opens the inline Organ QC popover to reclassify a leaf's homology zone (Basal vs. Cauline) or exclude a folded/damaged leaf from EFA."},
                {"label": "Exclude Mask QC Button", "detail": "Flags obscured or torn structures in SQLite with full ORCID undo support."},
            ],
            "Curator-in-the-loop polygon QC lets botanists veto damaged leaves without manually tracing outlines from scratch.",
        ),
        _step(
            "bench_landmarks_traits", "bench_postrun", 8, ch8, 3, "bench_postrun", "specimen_bench_3col",
            "landmark-tool-btn", ["bench-traits-drawer-btn", "active-sheet-viewport"],
            "2D Homologous Landmark Clicker & Bench Micrometer Drawer",
            "Record geometric morphometric landmarks directly on the sheet or enter dissecting-scope micrometer traits (trichome density, bract lengths, discrete states).",
            [
                {"label": "Landmark Tool", "detail": "Places numbered homologous 2D landmarks saved simultaneously to Study DB and standard .tps format."},
                {"label": "Bench Traits Drawer", "detail": "Captures continuous micrometer measurements and discrete character states routed into the Bench_Anatomy MFA block."},
            ],
            "Unifying automated whole-leaf vision with precision dissecting-scope traits resolves cryptic complexes whose key differences live on flowers, bracts, or indumentum.",
        ),
        _step(
            "bench_micro_crops", "bench_postrun", 8, ch8, 4, "bench_postrun", "specimen_bench_3col",
            "micro-strip-btn", ["micro-loupe-card", "active-sheet-viewport"],
            "Dynamic Step 02 Micro-Organ Detail Crops & Loupe Swap",
            "Step 02 automatically crops detected reproductive and diagnostic organs (capitula, involucre bracts, cupules, sori, fruits) into a high-magnification strip.",
            [
                {"label": "Detail Strip Toggle", "detail": "Opens the bottom strip of real cropped reproductive/micro organs extracted from this voucher."},
                {"label": "Floating Micro-Loupe Swap", "detail": "Click any crop to inspect it in the floating loupe or swap it onto the main deep-zoom canvas."},
            ],
            "Direct access to cropped reproductive structures eliminates repetitive zooming and panning across 50-megapixel sheets during rapid monograph verification.",
        ),
        _step(
            "bench_evidence_pills", "bench_postrun", 8, ch8, 5, "bench_postrun", "specimen_bench_3col",
            "evidence-pills", ["why-verdict-drawer", "inspector-taxon-name"],
            "5-Stream Concordance Evidence Pills & 'Why Verdict?' Drawer",
            "Synthesizes every quantitative stream for the selected voucher into 5 colorblind-safe pills: Morph, Niche, Pheno, DNA, and Type.",
            [
                {"label": "Click Any Stream Pill", "detail": "Expands the exact empirical statistic (e.g., OOF CDA posterior, niche Mahalanobis distance, cytotype/DNA clade), threshold cutoff, and plain-English explanation."},
                {"label": "Jump to Morphospace", "detail": "Highlights this exact specimen inside Triage & Maps so you can see where it falls relative to taxon covariance ellipses."},
            ],
            "Replacing opaque 'AI confidence scores' with decomposed per-stream evidence pills lets taxonomists audit whether a conflict reflects true misidentification, hybridization, or incomplete data.",
        ),
        _step(
            "bench_curation_slip", "bench_postrun", 8, ch8, 6, "bench_postrun", "specimen_bench_3col",
            "curation-approve-btn", ["curation-reassign-btn", "archival-annotation-slip", "open-curation-history-btn"],
            "Hands-On: Determination Approve/Reassign, ORCID Slip & Undo Ledger",
            "Commit verifiable curatorial determinations directly into the append-only ORCID audit ledger and generate museum-ready archival annotation slips.",
            [
                {"label": "Approve vs. Reassign Taxon", "detail": "Confirm the label or reassign to a standardized taxon; Auto-Advance optionally jumps straight to the next flagged MisID."},
                {"label": "Archival Annotation Slip Preview", "detail": "Updates live with curator name, ORCID iD, date, and voucher citation—ready to export at 300 DPI."},
                {"label": "Atomic Undo (Ctrl+Z) & Ledger History", "detail": "Every edit can be undone instantly from the toast or audited chronologically in the History drawer."},
            ],
            "Append-only ORCID attribution makes digital taxonomic revisions just as permanent, transparent, and citable as physical ink annotation slips glued to museum sheets.",
            hands_on={
                "kind": "click_or_state",
                "target_testid": "curation-approve-btn",
                "state_key": "hasVerifiedVoucher",
                "prompt": "Click 'Approve' (or enter a taxon & click 'Reassign') inside the spotlight to stamp an ORCID determination & live slip.",
            },
        ),
        _step(
            "bench_type_designation", "bench_postrun", 8, ch8, 7, "bench_postrun", "specimen_bench_3col",
            "bench-designate-type-btn", ["archival-annotation-slip", "evidence-pills"],
            "Formal ICN Type Specimen Designation Modal",
            "Opens the ICN Typification wizard to designate a Holotype, Lectotype, Neotype, or Epitype with quantitative candidate scoring (sheet completeness, reproductive organs, locality precision).",
            [
                {"label": "Designate Type Button", "detail": "Scores vouchers for a novel or revalidated concept and wires the formal type citation directly into Publication Studio protologues and annotation slips."},
            ],
            "Automated ICN Article 9/40 checks prevent publishing a new species without a clearly designated, complete, and properly cited physical Type specimen.",
        ),
        # ---- CHAPTER 9: TRIAGE & MAPS (6 steps) ----
        _step(
            "triage_morphospace", "triage_maps", 9, ch9, 1, "triage_interactive", "triage_maps",
            "brushing-plot", ["tab-interactive-brushing"],
            "Hands-On: Empirical MFA Morphospace & Bidirectional Brushing",
            "Plots empirical Step 04 MFA PC1 vs. PC2 coordinates with 85% taxon covariance ellipses, gold-ringed Type specimens, and orange-filled MisID flags.",
            [
                {"label": "Click or Drag Brush Box", "detail": "Drag a rectangle across any cluster of points to cross-filter the world map, GIS exports, and triage table simultaneously."},
                {"label": "Clear Brush Button", "detail": "Appears in the top header whenever a morphospace or geographic filter is active."},
                {"label": "High-N Canvas Acceleration", "detail": "Automatically engages GPU-friendly Canvas rendering when cohorts exceed 400 specimens."},
            ],
            "Bidirectional brushing connects abstract ordination clusters immediately to physical geography and real herbarium photographs.",
            ui_action={"tab": "interactive"},
            hands_on={
                "kind": "click_target",
                "target_testid": "brushing-plot",
                "prompt": "Click a specimen point or drag a brush box inside the Morphospace plot to cross-filter the map and table.",
            },
        ),
        _step(
            "triage_world_map", "triage_maps", 9, ch9, 2, "triage_interactive", "triage_maps",
            "brushing-map", ["offline-vector-basemap", "map-gis-export-toolbar"],
            "MapLibre GL World Map, Range Layers & GIS Export Toolbar",
            "Interactive vector/satellite range map synchronized with Morphospace—supporting IUCN range polygons, ecoregions, and native GIS exports.",
            [
                {"label": "Map Layers & Basemaps", "detail": "Toggle 5 basemaps, EOO Convex Hulls, 2 km IUCN AOO grids, GPS Uncertainty Disks, EPA/WWF Ecoregions, and geographic BBox brushing."},
                {"label": "GIS Export Toolbar", "detail": "Export the active or brushed subset directly to GeoPackage (.gpkg), GeoJSON, Google Earth (.kml), or Darwin Core CSV."},
            ],
            "Geographic brushing lets botanists isolate a single disjunct outcrop or mountain range and immediately test whether its plants occupy a distinct corner of morphospace.",
            ui_action={"tab": "interactive"},
        ),
        _step(
            "triage_queue_preview", "triage_maps", 9, ch9, 3, "triage_interactive", "triage_maps",
            "triage-queue-table", ["triage-specimen-preview", "triage-search-input"],
            "Prioritized Triage Queue & Live Specimen Mini-Inspector",
            "Lists every voucher matching your active brush and search query, paired with a right-hand visual hover preview card.",
            [
                {"label": "Search & Status Sort", "detail": "Prioritize MisIDs first or filter by county, herbarium, or recommended taxon."},
                {"label": "Live Specimen Preview & Bench Jump", "detail": "Hover any plot point, map pin, or table row to preview the sheet, then click 'Open on Specimen Bench' to curate it directly."},
            ],
            "Seamless round-tripping between ordination, range map, and raw photograph keeps every statistical call grounded in physical specimen evidence.",
            ui_action={"tab": "interactive"},
        ),
        _step(
            "triage_novel_synthesis", "triage_maps", 9, ch9, 4, "triage_synthesis", "triage_maps",
            "novel-synthesis-tab", ["tab-novel-synthesis", "evidence-manifest-card"],
            "Novel Taxa & Synthesis: 4 Evolutionary Modes & ANOVA Diagnostics",
            "Automatically switched to the Novel Taxa & Synthesis tab, which evaluates candidate undescribed or resurrected lineages under your chosen evolutionary model.",
            [
                {"label": "4 Evolutionary Modes Selector", "detail": "Switch between Bifurcating Sexual MSC, Allopolyploid Reticulation, Apomictic Microspecies, and Homoploid Syngameon, then click Re-Evaluate."},
                {"label": "Evidence Manifest & Guardrail Badges", "detail": "Audits Coordinate Reference System, active streams, Scale Firewall status, and single-locus caps."},
                {"label": "Candidate Cards & Follow-Up Checklist", "detail": "Displays recommended taxonomic rank, diagnostic ANOVA eta-squared characters, one-click Type Assignment, and targeted sampling gaps."},
            ],
            "Different plant evolutionary systems require distinct delimitation criteria—treating an allopolyploid fern complex with a strictly bifurcating tree model produces false splits.",
            ui_action={"tab": "novel_synthesis"},
        ),
        _step(
            "triage_plate_customizer", "triage_maps", 9, ch9, 5, "triage_plate", "triage_maps",
            "adaptive-plate-customizer-tab", ["publication-plate-300dpi", "tab-300dpi-plate"],
            "300-DPI Adaptive Plate Customizer & R-Rendered Study Plates",
            "Automatically switched to the 300-DPI Plate tab where real R-rendered synthesis figures are customized to exact botanical journal specifications.",
            [
                {"label": "Journal Presets & Palettes", "detail": "Choose Systematic Botany, Taxon, PhytoKeys, or AJB layouts paired with colorblind-safe Okabe-Ito palettes."},
                {"label": "Per-Taxon Hex Color Editor & Slot Toggles", "detail": "Customize individual taxon colors globally across plots/maps and choose which panel slots (Morphospace, SDM, Phylogeny, Diagnostics) appear."},
                {"label": "Real R Plates Gallery & Synced Caption", "detail": "Inspect genuine 300-DPI PNG plates generated by R and copy/sync publication-ready captions directly into Publication Studio."},
            ],
            "Synchronizing taxon hex colors and figure captions across every panel guarantees visual consistency from exploration to final peer-reviewed plates.",
            ui_action={"tab": "plate300"},
        ),
        _step(
            "triage_plot_data_export", "triage_maps", 9, ch9, 6, "triage_plate", "triage_maps",
            "export-plot-data-btn", ["export-plate-png-btn", "synchronized-caption-panel"],
            "300-DPI PNG/SVG/TIFF & Tidy Plot-Data R Reproducibility Bundle",
            "Export publication graphics in journal-safe raster/vector formats alongside the exact tidy CSV datasets and standalone R ggplot2 script that reproduce every pixel.",
            [
                {"label": "PNG / SVG / TIFF Exporters", "detail": "Outputs crisp 300-DPI publication figures while enforcing the non-PDF graphics policy."},
                {"label": "Export Plot Data + R Script", "detail": "Packages the tidy CSV tables and runnable R plotting script so reviewers or co-authors can restyle any figure independently."},
            ],
            "Shipping tidy plot data and standalone R code alongside finished figures fulfills modern FAIR data and journal reproducibility mandates.",
            ui_action={"tab": "plate300"},
        ),
        # ---- CHAPTER 10: CUSTOM MODELS & 4-GATE STUDIO (3 steps) ----
        _step(
            "sidecar_4gate_auditor", "sidecar", 10, ch10, 1, "sidecar_auditor", "sidecar_studio",
            "sidecar-audit-clean-btn", ["sidecar-annotator-canvas", "sidecar-audit-noisy-btn"],
            "Hands-On: Organ Annotator & 4-Gate Trait Validity Firewall",
            "Build and mathematically audit custom organ/micro-trait sidecar models on real Step 02 image crops before allowing them into monograph analyses.",
            [
                {"label": "Organ Annotator Canvas", "detail": "Drag bounding boxes over specialized clade structures (e.g., involucre phyllaries, acorn cupules, fern sori) and click any box to edit or delete."},
                {"label": "Audit Active Study Organ Crops", "detail": "Runs real pixel-feature cross-validation across your Step 02 detections against all 4 gates: Repeatability (ICC >= 0.85), Scale Stability (<= 5% drift), Spatial IoU (>= 0.75), and Null Rejection."},
                {"label": "Test Firewall (Permuted Null Control)", "detail": "Shuffles real trait labels to verify the 4-Gate Firewall automatically rejects non-biological noise."},
            ],
            "Without a mathematical 4-Gate Firewall, an overfitted custom neural network can hallucinate illusory trait differences between herbaria or camera lighting conditions.",
            ui_action={"tab": "auditor_hub"},
            hands_on={
                "kind": "click_target",
                "target_testid": "sidecar-audit-clean-btn",
                "prompt": "Click 'Audit Active Study Organ Crops' inside the spotlight to run real pixel cross-validation against the 4-Gate Firewall.",
            },
        ),
        _step(
            "sidecar_hub_packager", "sidecar", 10, ch10, 2, "sidecar_auditor", "sidecar_studio",
            "hub-search-input", ["package-pmplugin-btn", "pmplugin-lock-note"],
            "Signed .pmplugin Packager & 4-Gate Community Plugin Hub",
            "Packages passing models into SHA-256 tamper-evident .pmplugin bundles and lets you search and activate peer-audited community packs across 12 vascular bauplans.",
            [
                {"label": "Package .pmplugin (Lock-Gated)", "detail": "Remains strictly locked until all 4 Trait Validity Gates pass, then signs the scorecard, bauplan profile, and ONNX weights."},
                {"label": "Community Plugin Hub", "detail": "Search verified clade packs by family, organ target, or author, inspect exact ICC/IoU/OOF r scores, and install with one click."},
            ],
            "Cryptographically signing the 4-Gate audit scorecard inside every .pmplugin file prevents tampered or unvalidated models from entering reproducible monographs.",
            ui_action={"tab": "auditor_hub"},
        ),
        _step(
            "sidecar_training_wizard", "sidecar", 10, ch10, 3, "sidecar_wizard", "sidecar_studio",
            "vision-training-wizard", ["open-training-wizard-tab-btn", "start-training-tutorial-btn"],
            "Guided 5-Step Custom Vision Model Training Studio",
            "Automatically switched to the 5-Step Vision Model Training Studio for training new ONNX organ detectors and trait classifiers from your own herbarium specimens.",
            [
                {"label": "Step 1-2: Schema & Active Learning", "detail": "Define custom trait targets, label real specimens, and log archival hard negatives (rulers, stamps, tape, envelopes)."},
                {"label": "Step 3-4: Anti-Leakage Herbarium Splits & Tier-2 GPU Export", "detail": "Automatically stratifies train/val/test by herbarium & collector to block scanner leakage, then trains locally or exports a turnkey Colab/HPC bundle."},
                {"label": "Step 5: .onnx Drop-In & Built-In Training Guide", "detail": "Validates trained ONNX weights against the 4-Gate Firewall; click 'Train Your First Model Tutorial' anytime for the deep model-training guide."},
            ],
            "Herbarium-stratified CV splits prevent a custom vision model from cheating by memorizing institution paper color or barcode layouts instead of real botanical anatomy.",
            ui_action={"tab": "training_wizard"},
        ),
        # ---- CHAPTER 11: PUBLICATION STUDIO (3 steps) ----
        _step(
            "pub_keys_compile", "publication", 11, ch11, 1, "pub_key", "publication_studio",
            "export-monograph-btn", ["key-style-select", "hybrid-reading-sheet"],
            "Hands-On: 8 Global Flora Key Styles, Compile Monograph & Inline Editor",
            "Synthesizes quantitative dichotomous keys, Plant Ontology diagnoses, TaxPub JATS XML, Word .docx monographs, LaTeX protologues, and DELTA/Lucid matrices on a warm #F7F4EE archival reading sheet.",
            [
                {"label": "8 Flora Key Styles", "detail": "Format keys directly for FSUS, Flora of North America, PhytoKeys, Phytotaxa, Taxon, Flora of China, Flora of Australia, or Flora do Brasil."},
                {"label": "Generate Monograph & IUCN", "detail": "Compiles empirical keys from measured traits, ICN Specimens Examined, dynamic Methods, and IUCN Criterion B assessments in one click."},
                {"label": "Edit Key & Protologue Inline", "detail": "Appears after compiling so you can polish botanical phrasing and re-export simultaneously to .docx, TaxPub XML, and LaTeX."},
            ],
            "Generating multi-format manuscripts directly from the audited SQLite measurements eliminates transcription errors between statistical tables and published keys.",
            ui_action={"tab": "key"},
            hands_on={
                "kind": "click_target",
                "target_testid": "export-monograph-btn",
                "prompt": "Click 'Generate Monograph & IUCN' inside the spotlight to compile an empirical dichotomous key, Word .docx, TaxPub XML, and IUCN report.",
            },
        ),
        _step(
            "pub_specimens_methods_iucn", "publication", 11, ch11, 2, "pub_tabs", "publication_studio",
            "pub-tab-iucn", ["pub-tab-specimens", "pub-tab-methods", "hybrid-reading-sheet"],
            "ICN Specimens Examined (!), Auto-Methods/BibTeX & IUCN AES-256 Vault",
            "Automatically switched to the IUCN & Vault reading tab—right next to Specimens Examined (!) and Methods & BibTeX.",
            [
                {"label": "Specimens Examined (!)", "detail": "Formats hierarchical Country -> State -> County museum citations and automatically stamps an ICN exclamation mark (!) beside every sheet you verified on the Specimen Bench."},
                {"label": "Methods & BibTeX", "detail": "Auto-generates stage-accurate Materials & Methods prose, synced 300-DPI plate captions, and citable GBIF/software BibTeX."},
                {"label": "IUCN & AES-256-GCM Vault", "detail": "Calculates Criterion B EOO/AOO categories (CR/EN/VU/LC), fuzzes sensitive rare-plant localities to 0.1° for public manuscripts, and encrypts exact coordinates inside your passphrase-protected vault."},
            ],
            "Automatic locality redaction protects imperiled endemics from poaching while preserving exact AES-256-encrypted coordinates for conservation agencies.",
            ui_action={"tab": "iucn"},
        ),
        _step(
            "pub_exports_rocrate", "publication", 11, ch11, 3, "pub_reader", "publication_studio",
            "reader-inspect-btn", ["export-dwc-btn", "export-slips-btn", "rocrate-reader-pane"],
            "Darwin Core Write-Back, 300-DPI Slips, RO-Crate 1.1 vs. .pmproj",
            "Automatically switched to the Zero-Compute Reviewer Reader tab to verify archival packaging alongside museum write-back exporters.",
            [
                {"label": "Darwin Core CSV & 300-DPI Annotation Slips", "detail": "Push updated determinations back to Symbiota/Specify7/BRAHMS and render print-ready archival herbarium slips (PNG & PDF)."},
                {"label": "Verify RO-Crate (.plantmatics)", "detail": "Builds and SHA-256 verifies a public peer-review RO-Crate 1.1 archive (redacted for sensitive taxa) that journal reviewers can open with zero compute."},
                {"label": ".plantmatics vs. .pmproj", "detail": "Use .plantmatics RO-Crate for immutable published peer review; use .pmproj (in the top Study Switcher) for saving and reopening editable working projects across sessions."},
            ],
            "Closing the loop from museum digitization back to Darwin Core write-back and SHA-256 verified peer-review bundles makes every revision permanent and reproducible.",
            ui_action={"tab": "reader"},
        ),
    ]
