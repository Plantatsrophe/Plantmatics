# Plantmatics 2.0: Visual Design System and UX Architecture Specification

**Branch:** `v2-dev` | **Target Shell:** `Tauri v2` (`React` + `TypeScript` + `WebGL`) + Local/Remote `FastAPI` Backend (`plantmatics/gui_backend/`)

I drafted this visual and ergonomic specification before writing Phase 3 API contracts so every REST endpoint and WebSocket telemetry stream mirrors the exact workbench layout. A digital herbarium interface solves two opposite optical tasks at the same time. Curators need glare-free dark-room contrast to inspect pale mounting paper alongside faint tomentum and polygon mask boundaries on `3200 px` voucher scans, yet they also need calm paper-like typography when reading multi-page dichotomous keys alongside specimen tables and ICN protologue drafts.

---

## 1. Locked Visual and UX Design Decisions

| Design Axis | Locked `Plantmatics 2.0` Specification |
| :--- | :--- |
| **1. Visual Personality** | **Dark-Room Microscopy Studio:** deep matte charcoal workbench shell (`#14171A` canvas) so pressed herbarium sheets, segmentation masks, and 300-DPI colorblind-safe plots glow cleanly without ambient screen glare. |
| **2. Light vs. Dark Ergonomics** | **Hybrid Lightbox Mode:** dark matte viewing canvas behind herbarium sheets, dissecting-scope micrographs, and image overlays paired with high-legibility light parchment reading surfaces (`#F7F4EE`) for long dichotomous keys, protologue drafts, and review tables, plus a 1-click full Dark or Light global switch. |
| **3. Navigation & Workspace Architecture** | **Dockable Multi-Pane IDE:** resizable, tearable split panes (`Dockview` / `FlexLayout` style) where deep-zoom sheets, interactive maps, 300-DPI publication plates, SQLite triage tables, and live streaming logs stay open simultaneously, organized behind one-click named workspace presets (`Welcome Hub`, `Composer`, `Specimen Bench`, `Triage & Maps`, `Publication Studio`, `Sidecar Studio`). |
| **4. Specimen Bench Layout** | **3-Column Lightbox Studio:** left filterable voucher filmstrip (`Needs Review`, `Types`, `MisIDs`, `Micro-Images`), central deep-zoom `OpenSeadragon` canvas with a floating 2-click caliper and mask-editing toolbar, and a collapsible right inspector drawer housing metadata, linked micrographs, and *"Why This Verdict?"* cards. |
| **5. Modular Analysis Composer UX** | **Interactive Visual Pipeline Flow + Goal Recipe Cards:** top-row Goal Recipe cards (*"Clean Herbarium MisIDs"*, *"Test Putative sp. nov."*, *"Evaluate Historical Varieties"*, *"Build Floristic Key"*, *"Full Genus Monograph"*) pre-wire a clean visual flow of toggleable stage cards; clicking any stage opens a side drawer with `Preset`, `Guided`, and `Expert` controls plus live guardrail badges. |
| **6. Interactive Charts & Maps** | **Linked Brushing + 300-DPI Plate Toggle:** WebGL/SVG ordinations and maps synchronize hover and lasso selections directly with the voucher filmstrip and triage table, paired with a 1-click **`300-DPI Publication Plate`** tab displaying the exact manuscript-ready PNG raster. |
| **7. "Why This Verdict?" Transparency** | **5-Stream Evidence Pill Strip + Plain-English Drawer:** every voucher displays a colorblind-safe 5-pill bar (`Morph`, `Niche`, `Pheno`, `DNA`, `Type`) indicating concordance, conflict, or missing stream; clicking any pill expands a plainspoken field-botany rationale with exact statistics, null cutoffs, and a jump-to-plot highlight link. |
| **8. Onboarding & Power-User Flow** | **Pre-Wired Presets + 3-Min Coach-Mark Tour + Command Palette (`Ctrl/Cmd+K`):** launch into a clean Welcome Hub offering 1-click offline Sandbox Tutorials (*Packera*, *Quercus*, *Asplenium*) and pre-arranged dock layouts so newcomers never face a blank IDE, while experienced curators get drag-and-drop docking, keyboard review hotkeys (`A` Approve, `R` Reassign, `C` Caliper, `M` Mask), and a live log drawer. |

---

## 2. Design Tokens: Palette, Surfaces, and Typography

All semantic colors obey WCAG 2.1 AA contrast (`>= 4.5:1` for body text, `>= 3:1` for UI graphics) and preserve Okabe-Ito colorblind-safe separation across all five evidentiary streams.

### 2.1 Studio Chrome and Reading Surfaces

| Token Name | Dark-Room Studio Default | Light Reading / Full Light | Role |
| :--- | :--- | :--- | :--- |
| `--bg-canvas` | `#14171A` | `#F4F1EA` | Root workbench background and pane gutters |
| `--bg-lightbox` | `#0E1114` | `#14171A` | Matte dark canvas locked behind herbarium sheets and micrographs |
| `--bg-panel` | `#1C2127` | `#FAF8F4` | Dockable panel bodies, filmstrip, and inspector drawers |
| `--bg-elevated` | `#252C34` | `#FFFFFF` | Cards, recipe buttons, floating caliper HUD, and command palette |
| `--bg-reading-sheet` | `#F7F4EE` | `#FFFFFF` | Hybrid Lightbox warm archival surface for keys and protologue drafts |
| `--border-subtle` | `#2D3640` | `#DDD6C9` | Hairline `1 px` pane dividers and table gridlines |
| `--text-primary` | `#EDF1F5` | `#1B2025` | Primary UI labels, numbers, and control text |
| `--text-muted` | `#96A3B0` | `#5B6570` | Secondary metadata, coordinates, and herbarium codes |
| `--accent-botanical` | `#3FA37A` | `#247353` | Primary action buttons, active stage indicators, and confirmed passes |
| `--accent-type-gold` | `#D4A359` | `#9A6B1E` | Nomenclatural Type anchors (`Tier_0_Type_Anchor`) and Gold specialists |

### 2.2 Colorblind-Safe Semantic Stream and Verdict Tokens (Okabe-Ito Aligned)

| Token Name | Hex | Shape / Icon Pairing | Meaning |
| :--- | :--- | :--- | :--- |
| `--stream-pass` | `#009E73` | Solid checkmark pill | Modality agrees with current taxonomic placement |
| `--stream-conflict` | `#D55E00` | Alert triangle pill | Strong cross-modal discordance or MisID signal |
| `--stream-caution` | `#E69F00` | Diamond warning pill | Exploratory custom threshold, putative hybrid, or partial-modality ceiling |
| `--stream-info` | `#56B4E9` | Circle info pill | Author hypothesis (`Tier_1b`) or novel candidate deme |
| `--stream-neutral` | `#7F8C99` | Hollow outline pill | Modality skipped in Composer or specimen lacks coordinates/DNA |

### 2.3 Typography Hierarchy

* **UI Sans (`Inter` / system sans fallback):** `13 px` default workbench density (`12 px` tabular numbers with `font-variant-numeric: tabular-nums` so Mahalanobis $D^2$, Schoener $D$, and coordinates align cleanly down columns).
* **Taxonomic Display Serif (`Newsreader` / `Source Serif 4`):** Used for italicized Latin binomials, ICN trinomials, flush nothospecies signs (`×`), dichotomous key leads, and protologue headings inside Hybrid Lightbox reading sheets.
* **Diagnostic Monospace (`JetBrains Mono` / `Cascadia Mono`):** Used for catalog numbers (`NCU0012345`), ORCID identifiers, SQLite queries, live WebSocket stage logs, and SHA-256 archive hashes.

---

## 3. Core Workspace Layout Presets

```mermaid
flowchart LR
    HUB["Welcome Hub\n3-Min Offline Tutorials + Goal Recipes"] --> COMP["Composer Workspace\nVisual Stage Flow + Guardrail Drawer"]
    COMP --> BENCH["Specimen Bench (3-Column Lightbox)\nFilmstrip | Deep-Zoom Canvas | Evidence Inspector"]
    BENCH --> TRIAGE["Triage & Maps Workspace\nLinked Brushing Plots | Equal-Area Map | Queue Table"]
    TRIAGE --> PUB["Publication Studio\nHybrid Paper Reader: Keys + Protologue + IUCN + RO-Crate"]
    BENCH -.->|"Optional Sidecar Training"| STUDIO["Few-Shot Organ Sidecar Studio\nBox/Mask Annotator + 4-Gate Validity Scorecard"]
```

1. **Welcome Hub & Command Palette (`Ctrl/Cmd+K`):** Displays recent projects, 1-click offline Sandbox Tutorials (*Packera*, *Quercus*, *Asplenium*), and Goal Recipe cards so researchers never land on an empty IDE.
2. **Modular Analysis Composer:** Top ribbon of Goal Recipes pre-selects stages in a clean horizontal pipeline flow (`Harvest -> Vision -> Morphometrics || Ecology || Genomics -> Synthesis -> Publish`). Clicking any stage opens the `Preset / Guided / Expert` side drawer while a live banner enforces our dynamic-denominator rules (blocking circular leakage overrides and displaying the `Exploratory Custom-Threshold` badge when expert cutoffs change).
3. **3-Column Lightbox Specimen Bench:**
   * **Left (`240 px` collapsible):** Virtualized voucher thumbnail filmstrip with instant filter chips (`All`, `Types`, `Needs Review`, `MisID`, `Has Micro-Images`).
   * **Center (`flex 1`, `#0E1114` matte canvas):** `OpenSeadragon` deep-zoom herbarium sheet with toggleable segmentation mask overlays, floating top-center tool pill (`Pan`, `2-Click Caliper`, `Mask Exclude/Trim`, `Micro-Images Strip`), and bottom zoom/scale bar HUD.
   * **Right (`360 px` collapsible):** Voucher header (serif italicized taxon + authority badge), **5-Stream Evidence Pill Strip**, expandable plain-English *"Why This Verdict?"* drawer, ORCID curation approval controls (`Approve`, `Reassign`, `Mark Hybrid`, `Add Note`), and linked dissecting-scope micrographs.
4. **Triage & Maps Workspace:** Dockable 2x2 split uniting the interactive linked-brushing ordination plot, Equal-Area geographic map, sortable triage queue table, and 1-click **`300-DPI Publication Plate`** tab.
5. **Publication & Conservation Studio:** Renders dichotomous keys (`FSUS`, `FNA`, `PhytoKeys`, `Systematic Botany`), interactive `DELTA`/`Lucid` previews, ICN *"Specimens Examined"* paragraphs, `TaxPub`/Word/LaTeX protologues, dynamic Methods + GBIF Derived DOI drafts, IUCN `EOO`/`AOO` redaction status, and 1-click `.plantmatics` `RO-Crate` export inside a Hybrid Lightbox warm-paper reading pane.

---

## 4. Backend API Contract Alignment (Phase 3 -> Phase 4 Handshake)

Every Phase 3 endpoint inside `plantmatics/gui_backend/` emits JSON shaped directly for these UI primitives:
* `GET /api/v2/ui/design-tokens` and `GET /api/v2/ui/workspace-presets`: Canonical theme tokens, colorblind-safe Okabe-Ito palette map, and default dock layout trees.
* `GET /api/v2/ui/recipes`: Pre-wired Goal Recipe templates mapping botanical goals directly into `build_dynamic_dag_plan()` payloads.
* `POST /api/v2/composer/plan`: Evaluates active modalities, Bauplan profile, evolutionary mode, custom overrides, formal species-split eligibility, and `Exploratory Custom-Threshold` flags.
* `GET /api/v2/runs/{run_id}/brushing-matrix`: Compact columnar JSON linking `(catalogNumber, plant_individual_id)` to morphospace coordinates, coordinates, taxon, triage status, and 5-stream pill states for instantaneous WebGL/SVG brushing.
* `GET /api/v2/runs/{run_id}/vouchers/{catalogNumber}/evidence`: Full **5-Stream Evidence Pill Strip** (`Morph`, `Niche`, `Pheno`, `DNA`, `Type`) with plain-English botanical explanations, exact metrics, null thresholds, and target figure links.
* `POST /api/v2/curation/action` and `POST /api/v2/curation/import-local`: Concurrent WAL-safe SQLite mutations (including `CALIBRATE_SCALE_2CLICK`, determination updates, mask QC toggles, and vouchered local DSLR/OCR intake) stamped into `curatorial_actions_ledger` with curator ORCID.
* `WS /ws/v2/jobs/{job_id}`: Real-time line-by-line stage progress, step timings, and completion events for both local desktop runs and remote SSH HPC attachment.
