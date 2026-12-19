# Plantmatics Scientific Methods, Data Architecture, and SQLite Schema

**Standard Operating Procedure:** `UNC-BOT-SOP-2026-04-REV5` (`1.4.2` across `12` vascular-plant bauplans) | **Affiliation:** UNC-Chapel Hill Herbarium (`NCU`)

I wrote this technical specification to record the complete mathematical protocols and statistical guardrails alongside environmental uncertainty gates, SQLite WAL Schema `20261127`, the `Tracheophyta-12` benchmark audit, and the empirical validation figures powering **Plantmatics**. For desktop installation and daily studio use, see [`README.md`](../README.md) and [`INSTALLATION.md`](INSTALLATION.md). For headless CLI subcommands and package architecture, see [`DEVELOPER_AND_CLI.md`](DEVELOPER_AND_CLI.md).

---

## Table of Contents

- [Scientific Motivation and Three Architectural Pillars](#scientific-motivation-and-three-architectural-pillars)
- [End-to-End Pipeline Topology](#end-to-end-pipeline-topology)
- [The Seven Analytical Stages](#the-seven-analytical-stages)
  1. [Step 01: Specimen Harvesting, Coordinate Quarantine, and Authority Stratification](#1-step-01-specimen-harvesting-coordinate-quarantine-and-authority-stratification)
  2. [Step 02: Untouched LeafMachine3 ONNX Execution, Micro-Organs, and 4-Gate Audit](#2-step-02-untouched-leafmachine3-onnx-execution-micro-organs-and-4-gate-audit)
  3. [Step 03: Upright-Locked EFA, Smooth Unified ECT, and Ontogenetic Reaction Norms](#3-step-03-upright-locked-efa-smooth-unified-ect-and-ontogenetic-reaction-norms)
  4. [Step 04: Dual-Stream Morphometrics, Multi-Block MFA, OOF Ensembles, and Conformal OSR](#4-step-04-dual-stream-morphometrics-multi-block-mfa-oof-ensembles-and-conformal-osr)
  5. [Step 05: Rhizosphere Niche, Potts-MRF Ecotypes, Biological Allopatry, and All-Biome Phenology](#5-step-05-rhizosphere-niche-potts-mrf-ecotypes-biological-allopatry-and-all-biome-phenology)
  6. [Step 06: Dynamic 4-Tier Phylogenomics, Polyploid Dosages, and Coalescent Delimitation](#6-step-06-dynamic-4-tier-phylogenomics-polyploid-dosages-and-coalescent-delimitation)
  7. [Step 07: 5-Stage Integrative Synthesis, Symmetric 3-Modality Gate, and Genomic Propagation](#7-step-07-5-stage-integrative-synthesis-symmetric-3-modality-gate-and-genomic-propagation)
- [Multi-Stage Campaigns, Historical Resurrection, and Dichotomous Keys](#multi-stage-campaigns-historical-resurrection-and-dichotomous-keys)
- [Tracheophyta-12 Empirical Benchmark Audit](#tracheophyta-12-empirical-benchmark-audit)
- [Desktop Studio Architecture: Zero-Spoof Sandbox, Researcher Isolation, and `.pmproj` Images](#desktop-studio-architecture-zero-spoof-sandbox-researcher-isolation-and-pmproj-images)
- [External Biodiversity, Pedological, and Cytotaxonomic Data Sources](#external-biodiversity-pedological-and-cytotaxonomic-data-sources)
- [Relational SQLite WAL Schema (`20261127`)](#relational-sqlite-wal-schema-20261127)
- [Canonical 300-DPI PNG Figure Suite](#canonical-300-dpi-png-figure-suite)

---

## Scientific Motivation and Three Architectural Pillars

Species boundaries across vascular plants (from North American *Packera* rosettes to *Quercus* syngameons and allopolyploid *Asplenium* ferns) are notoriously difficult to resolve from herbarium folder labels alone. Individual plants undergo strong heteroblasty across developmental zones, whereas recurrent polyploidy and interspecific hybridization blur morphological limits in contact zones. Many narrow endemics specialize on discrete edaphic islands such as granitic flatrocks and diabase glades alongside ultramafic serpentine outcrops surrounded by deep zonal soils. Because digitized aggregators mix specialist revisions with unverified annotations and split duplicate gatherings (exsiccatae) under conflicting names, naive pooling across raw specimen labels obscures real evolutionary lineages.

I designed Plantmatics to keep morphology, ecology, phenology, and phylogenomics strictly independent until Step 07 synthesis. Determiners stratify by taxonomic authority, homotypic nomenclatural types anchor morphological and *locus classicus* ecological baselines, and working author hypotheses stay down-weighted (`Tier_1b_Author_Hypothesis`) alongside spatially non-redundant regional herbaria so specialist concepts remain genuinely falsifiable.

| Pillar | Concrete Implementation | Operational Payoff |
| :--- | :--- | :--- |
| **1. Symmetric Three-Modality Dual-Stream Inference** | Separates **Confirmatory Stream A** (evaluating pre-registered cross-modal biological hypotheses) from **Exploratory Stream B** (tandem-free `clustvarsel` + spatial null gates) across Steps 04, 05, and 06, governed by the Unified Symmetric 3-Modality Gate and Dynamic-Denominator Composer rules. | Eliminates circular post-selection inference, collapses smooth IBD/morphological clines cleanly to $K = 1$, and requires cross-modal or verified allopatric corroboration for every taxonomic split. |
| **2. Two-Tier Transactional SQLite WAL (`20261127`)** | Separates immutable **Tier A** canonical tables (`vouchers`, `LeafMachine3` masks, contours, `32 x 360` ECT arrays, `micro_organ_images`, `bench_measurements`, `curatorial_actions_ledger`, `environmental_cache` + R-Tree, cytology, historical concepts, and genomic metadata) in `data/plantmatics.sqlite` from **Tier B** run-scoped statistical tables inside `runs/<RUN_ID>/` (`576`-column `v_integrative_triage_master`). | Lets researchers purge and re-test Steps 03 to 07 or compare alternative taxonomic scopes in minutes without repeating image downloads or GPU vision inference. |
| **3. Cross-OS Pure-Python DAG, Warm-R Pool, & LPT Concurrency** | Pure-Python [`CrossPlatformDAGEngine`](../plantmatics/pipeline/dag/engine_dag.py) dispatches R stages across Unix-socket (Linux/macOS) or authenticated localhost TCP (Windows) Warm-R workers ([`r_stage_daemon.py`](../plantmatics/core/runtime/r_stage_daemon.py) + [`r_stage_worker.R`](../plantmatics/core/runtime/r_stage_worker.R)), reuses speed caches under `data/.pipeline_cache/`, passes `synchronous = NULL` on every `RSQLite` handle, and schedules heavy taxa Longest-Processing-Time-first. | Runs identically on Windows, macOS, and Linux with zero Bash dependencies while enforcing bit-exact `1`-vs-`N` worker determinism up to `64` CPU threads. |

---

## End-to-End Pipeline Topology

```mermaid
flowchart TD
    subgraph TierA["Tier A Shared Canonical Store (data/plantmatics.sqlite, Schema 20261127)"]
        V[("vouchers (54) · taxon_synonyms · usda_county_ranges
taxon_backbone_profiles · natureserve · historical_infraspecific_concepts (23+14)")]
        M[("plant_individuals (26) · extracted_leaves (83) · leaf_partial_vestiture (13)
voucher_reproductive_phenology (27) · micro_organ_images · bench_measurements · 32x360 ECT")]
        E[("environmental_cache (114 canonical cols) + environmental_rtree
Global STAC/COGs (0 to 200 cm) · CHELSA · SoilGrids · SOLUS100 · SSURGO · SGMC · 3DEP · DS-801 · NWI")]
        GC[("genomic_samples (40 cols)
cytological_records (28) · taxon_cytology_summary (12)")]
    end

    S1["Step 01: Specimen Harvesting & Authority Stratification
GBIF · iDigBio · 9 Keyless Global Portals · BYO CSV/TSV/XLSX · Centroid Quarantine"] --> V
    V --> S2["Step 02: Untouched LeafMachine3 ONNX, 12 Bauplans & Vision Training Studio
Quality Floor · Stem/Vestiture/Root/Custom Sidecars · 2D Landmarks · 4-Gate Audit"]
    S2 --> M

    M --> S3["Step 03: Upright-Locked EFA & Contour-First ECT
Detail H_opt (n=2..24 >=99%) · ECT_PC1..8 SVD · Taxon-Blind BLUP Ontogeny"]
    S3 -->|"leaf_efa_harmonics (211)"| S4["Step 04: Dual-Stream Morphometrics
8-Block + Bench/Micro/GPA/FAMD MFA · OOF HGB + Shrinkage CDA · Prior-Free BF · Conformal OSR"]

    V --> S5["Step 05: Dual-Stream Rhizosphere Niche & All-Biome Phenology
CONUS vs Global COG Auto-Routing · Potts-MRF · Biological Allopatry · Austral/Tropical Pheno"]
    E --> S5

    V --> S6["Step 06: Universal Genomics Intake, Dynamic Cytology & 4 Modes
Angiosperms353 / GoFlag 451 / VCF / FASTA / Holocentric Bypass · Contig-Split OOF gdi"]
    GC --> S6

    S4 -->|"otu_morphometrics (254)"| S7["Step 07: 5-Stage Integrative Synthesis & Dynamic-Denominator Gate
Prior-Free MisID · 4-Tier DNA Propagation · 8-Style Editable Keys · IUCN Vault · RO-Crate 1.1"]
    S5 -->|"spatial_rf_predictions (74)"| S7
    S6 -->|"genetic_lineage_assignments (35)"| S7
    S7 --> Out["Plantmatics Studio GUI · curation_triage (53) · taxon_complexes (24)
26+ 300-DPI PNG Plates · Symbiota/Specify/BRAHMS Export · .plantmatics RO-Crate"]
```

---

## The Seven Analytical Stages

Steps 03 to 04 (Morphology), Step 05 (Rhizosphere Niche and Phenology), and Step 06 (Phylogenomics) execute as strictly independent analytical streams before Step 07 combines their evidence.

### 1. Step 01: Specimen Harvesting, Coordinate Quarantine, and Authority Stratification

* **Modules:** [`01_voucher_harvester.py`](../plantmatics/harvest/intake/01_voucher_harvester.py), [`taxonomic_backbone_universal.py`](../plantmatics/harvest/authority/taxonomic_backbone_universal.py), [`step01_authority_bootstrap.py`](../plantmatics/harvest/authority/step01_authority_bootstrap.py), [`coord_hygiene_utils.py`](../plantmatics/harvest/spatial/coord_hygiene_utils.py), [`step01_spatial_thinning.py`](../plantmatics/harvest/spatial/step01_spatial_thinning.py), [`step01_herbarium_sheet_gate.py`](../plantmatics/harvest/intake/step01_herbarium_sheet_gate.py), [`curate_and_harden_sqlite_db.py`](../plantmatics/harvest/curation/curate_and_harden_sqlite_db.py).
* **Universal Backbone and Authority Bootstrap:** Resolves accepted names and homotypic versus heterotypic synonyms dynamically across WCVP (`CoL 2232`), IPNI, World Flora Online (`WFO`), World Ferns, and Tropicos, paired with BHL API v3 protologues and NatureServe subnational `S`-ranks. An automated IPNI and Bionomia ORCID bootstrap populates family-level specialist monographers (`Tier_1_Gold`) for any vascular-plant clade without hand-editing code tables, while isolating `identifiedBy` from `recordedBy` and assigning fine-grained ICN type subranks (`2.2` holotype/lectotype/neotype/epitype, `2.0` isotype, `1.5` syntype, `1.0` paratype; [Turland et al. 2018](https://doi.org/10.12705/Code.2018)). Open-nomenclature determinations (`cf.`, `aff.`, `?`, `s.l.`) and hybrid formulas route cleanly to `Tier_3_Bronze`.
* **Optical Sheet Gating and Media Caching:** A two-layer mounting-paper screen rejects field photographs lacking flat mounting paper and enforces optical intake floors (`12.0 MP`, `500 KB`, and `8 x 8` tile-P90 Laplacian sharpness `>= 90.0`; digitized nomenclatural types use a dedicated `2.5 MP` / `150 KB` floor). Full-sheet scans cache locally as quality-92 `.webp` with SHA-256 deduplication (`image_sha256`), whereas conservation-sensitive SERNEC DwC-A records preserve `is_sensitive_locality = 1` redactions end to end.
* **Coordinate Quarantine, Ecoregions, and Patch-Aware Thinning:** Quarantines herbarium rooftops (`<= 2 km`), county and state centroids, rounded grid points, DMS-as-decimal errors, empirical multi-collector centroids, and state/county polygon mismatches into `is_centroid_or_inst_coord` while keeping morphology active. Un-georeferenced historical sheets inherit an ecoregion strictly when a single ecoregion covers at least `95%` of their Census county polygon $\mathcal{C}_i$:

$$\text{regional\_group}_i = \begin{cases} \text{Ecoregion}_k & \text{if } (x_i, y_i) \in \mathcal{P}_k \text{ or } \dfrac{\text{Area}(\mathcal{C}_i \cap \mathcal{P}_k)}{\text{Area}(\mathcal{C}_i)} \ge 0.95 \\ \text{NA} & \text{otherwise} \end{cases}$$

  Spatial thinning executes via parallel 3D unit-chord `scipy.spatial.cKDTree` queries (`5.0 km` on azonal outcrops/fens versus `15.0 km` on continuous matrix, plus `max_ungeoref_per_county = 2`), preserving curated *locus classicus* topotypes where digitized primary type scans are absent.

![Step 01 curated Eastern North American Packera biogeography, authority stratification, EPA Level III ecoregions, and collection timeline](../docs/readme_assets/step01_biogeography_authority.png)

---

### 2. Step 02: Untouched LeafMachine3 ONNX Execution, Micro-Organs, and 4-Gate Audit

* **Modules:** [`02_segment_and_extract.py`](../plantmatics/pipeline/cli/02_segment_and_extract.py), [`step02_lm3_native_runner.py`](../plantmatics/vision/lm3/step02_lm3_native_runner.py), [`step02_lm3_parallel_parceler.py`](../plantmatics/vision/lm3/step02_lm3_parallel_parceler.py), [`step02_micro_organ_pipeline.py`](../plantmatics/vision/sidecars/step02_micro_organ_pipeline.py), [`step02_stem_field_sidecar.py`](../plantmatics/vision/sidecars/step02_stem_field_sidecar.py), [`step02_vestiture_sidecar.py`](../plantmatics/vision/sidecars/step02_vestiture_sidecar.py), [`step02_roots_habit_sidecar.py`](../plantmatics/vision/sidecars/step02_roots_habit_sidecar.py), [`audit_morphological_traits.py`](../plantmatics/vision/rescore_and_audit/audit_morphological_traits.py).
* **Untouched Upstream Vision Engine:** Executes **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** ([Weaver 2026](https://github.com/Gene-Weaver/LeafMachine3)) strictly untouched inside `.venv_LM3` using SHA-256 verified Hugging Face (`phyloforfun`) ONNX checkpoints (`archival_detector`, `plant_detector`, `specimen_segmenter` `UNet++ v9`, `ruler_classifier`, `leaf_segmenter`, `landmark_detector`). The streaming parceler unscales every working-frame coordinate and ruler conversion factor back to native sheet pixels ($\text{px/mm} = (\text{cf\_px\_per\_cm} / 10) / \text{work\_scale}$), splits multi-ramet sheets by `Roots` spacing, and commits serialized `500`-voucher SQLite transactions under `MemAvailable` backpressure.
* **Bauplan-Aware Sidecars, Live Single-Sheet ONNX Preview, and Guided Vision Training Studio:** Twelve declarative bauplan profiles under [`config/bauplans/`](../config/bauplans/) route whole-sheet organs through [`step02_bauplan_router.py`](../plantmatics/vision/morphology/step02_bauplan_router.py) while keeping Asteraceae capitulum extractors disabled on non-Asteraceae taxa. The stage also supports BYO `.tps` landmarks and tabular passthrough without GPU overhead, and it extracts dynamic Step 02 micro-organ detail crops ([`step02_micro_organ_crops.py`](../plantmatics/vision/lm3/step02_micro_organ_crops.py)) linked to `micro_organ_images` and `bench_measurements`. Inside **Specimen Bench**, pure-`onnxruntime` single-sheet inference ([`single_sheet_onnx_seg.py`](../plantmatics/gui_backend/single_sheet_onnx_seg.py) and [`single_sheet_vision.py`](../plantmatics/gui_backend/single_sheet_vision.py)) renders live 3-class `YOLO26-seg` polygons (`Leaf - Hole`) alongside 31-keypoint canonical pose skeletons and ruler calibration on GPU or CPU. Inside **Custom Models**, researchers train clade-specific extractors through [`vision_training_engine.py`](../plantmatics/vision/training/vision_training_engine.py) across `5` user-named trait templates using anti-leakage voucher or herbarium CV splits, then validate them on real herbarium pixels via [`sidecar_empirical_eval.py`](../plantmatics/gui_backend/sidecar_empirical_eval.py) before exporting signed `.pmplugin` packs or Tier 2 YOLO/COCO + SLURM training bundles.
* **4-Gate Adversarial Trait Validity Audit:** Every newly trained sidecar or morphological metric must pass four gates before entering production MFA: (1) test-retest or isoduplicate repeatability (`ICC >= 0.85`), (2) curator mask fidelity (`Mean IoU >= 0.80`) alongside Type-II nuisance partial $\eta^2$, (3) held-out biological calibration (`OOF r >= 0.80` and `NRMSE <= 0.65`) paired with perturbation `CCC`, and (4) DPI scale invariance (`<= 5.0%` drift) alongside positive-control separation.

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step02_sheet_entire_vs_dissected.png" width="430" alt="LeafMachine3 whole-sheet overlays comparing entire and bipinnatisect leaves"><br><sub><b>Whole-sheet LeafMachine3 readout &amp; dissected rescue.</b> Multi-ramet <i>Packera dubia</i> sheet <code>NCU00470078</code> (left) paired with historical 1899 bipinnatisect <i>P. millefolium</i> sheet <code>NCU00448160</code> (right).</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/step02_multiorgan_anatomy.png" width="430" alt="Multi-organ botanical anatomy plate fig02c"><br><sub><b>Multi-organ diagnostic anatomy (<code>fig02c</code>).</b> Calibrated involucre dimensions (A), underground clonality (B), geodesic stature and petioles (C), and basal sinus dissection across 59,338 blades (D).</sub></td>
  </tr>
</table>

<details>
<summary><b>Empirical Validation Appendix: Optional <i>Packera</i> Drop-In ONNX Fine-Tuning Benchmarks (Rounds 1 to 4b)</b></summary>

Generic `LeafMachine3` ONNX checkpoints perform reliably on entire-leaved angiosperms, whereas deeply lyrate-pinnatifid *Packera* basal leaves can drop lower lateral pinnae or split into partial fragments. Local transfer-learning fine-tuning from pinned Hugging Face (`phyloforfun`) checkpoints (`r4b_soup50`, exported as `opset=17` drop-in ONNX without modifying `LeafMachine3/` source) produced strong gains on held-out sheets while preserving `0.864` entire-leaved replay F1 (`0.969` IoU):

| Benchmark Metric (`conf=0.30`) | Round 2 | Round 4a (`r4a_soup50`) | Round 4b (`r4b_soup50`) | Verified Shift (`R2` to `R4b`) |
| :--- | :---: | :---: | :---: | :--- |
| Held-out human val `Leaf_WHOLE` F1 (`13` sheets) | `0.520` (`105` FP) | `0.590` (`61` FP) | `0.617` (`59` FP) | `+0.097` F1 and `44%` fewer false positives |
| Held-out human val `Leaf_PARTIAL` F1 (`13` sheets) | `0.218` (`200` FP) | `0.386` (`65` FP) | `0.360` (`51` FP) | `+0.142` F1 and `75%` less fragment clutter |
| Held-out focal *Packera dubia* `LW` F1 | `0.591` (`6` nested) | `0.632` (`1` nested) | `0.650` (`1` nested) | `+0.059` F1 (`81.3%` recall) and `83%` fewer nested boxes |
| Held-out *Packera millefolia* `LW` F1 | `0.462` (`42.9%` rec) | `0.643` (`64.3%` rec) | `0.643` (`64.3%` rec) | `+0.181` F1 and `+21.4` percentage points recall |
| Held-out *Packera tampicana* `LW` F1 | `0.308` (`54` FP) | `0.462` (`28` FP) | `0.511` (`23` FP) | `+0.203` F1 (`100%` recall) and `57%` fewer false positives |
| Frozen unseen reserve nested sub-lobes (`70` sheets) | `63` | `24` | `28` | `56%` reduction (`84%` in *P. glabella*: `19` to `3`) |
| Frozen unseen *Packera millefolium* whole leaves (`10` sheets) | `16` LW / `208` LP | `21` LW / `54` LP | `22` LW / `40` LP | `+38%` whole-leaf detections and `81%` less partial clutter |

</details>

---

### 3. Step 03: Upright-Locked EFA, Smooth Unified ECT, and Ontogenetic Reaction Norms

* **Modules:** [`03_fourier_extractor.R`](../plantmatics/morphometrics/efa_ect/03_fourier_extractor.R), [`step03_phase_and_ect_utils.R`](../plantmatics/morphometrics/efa_ect/step03_phase_and_ect_utils.R), [`step03_ect_traits_utils.R`](../plantmatics/morphometrics/efa_ect/step03_ect_traits_utils.R), [`dissect_ontogeny_reaction_norm.R`](../plantmatics/morphometrics/dissected_and_eco/dissect_ontogeny_reaction_norm.R), [`step03_vestiture_phenophase_utils.R`](../plantmatics/morphometrics/efa_ect/step03_vestiture_phenophase_utils.R).
* **Upright-Locked EFA and Detail-Harmonic Power:** Retains vertex `1` at homologous `lamina_base`, maps outlines onto a rigid orthogonal chart (`X = -dy + cx, Y = -dx + cy`) so reniform and cordate blades preserve true aspect ratios `< 1.0`, unwinds $\pi$ inversions strictly at fixed upright axis ($\psi = 0$), and calibrates $H_{\text{opt}} \in [6, 24]$ directly from cumulative detail-harmonic power ($n = 2..24$; [Claude 2008](https://doi.org/10.1007/978-0-387-77789-4)):

$$\text{Power}_n = \frac{A_n^2 + B_n^2 + C_n^2 + D_n^2}{2}, \qquad \frac{\sum_{n=2}^{H_{\text{opt}}} \text{Power}_n}{\sum_{n=2}^{24} \text{Power}_n} \ge 0.99, \qquad \text{pct\_asymmetry} = \frac{\sum_{n=1}^{H_{\text{opt}}} (B_n^2 + C_n^2)}{\sum_{n=1}^{H_{\text{opt}}} (A_n^2 + B_n^2 + C_n^2 + D_n^2)}$$

* **Contour-First Unified $32 \times 360$ Topological ECT:** Evaluates discrete integer Euler sublevel sweeps across `32` thresholds on $[-1, 1]$ ([Ayub et al. 2026](https://doi.org/10.64898/2026.04.13.718293)) directly from smoothed contours for Jordan blades and reads native `.npy` ECT tensors for multi-island compound leaves and pinnate fronds. Bilateral reflection ($\mathbf{E}_{\text{sym}} = \frac{1}{2}(\mathbf{E} + \mathbf{E}_{\text{refl}})$) under signed log-modulus scaling feeds authority-weighted rank-truncated SVD (`ECT_PC1..8`, sign-locked to `-solidity`).
* **Taxon-Blind Ontogeny, Regime-Stratified FastMCD, and Peak-Anthesis Vestiture:** Fits a strictly taxon-blind quadratic ontogenetic reaction norm with Empirical Bayes `BLUP` slopes (`n >= 3` leaves, `ontogeny_s_span >= 0.30`), screens outliers separately across developmental zones and solidity regimes (`MASS::cov.mcd`, types immune), and applies closed-form BLAS peak-anthesis vestiture standardization without overwriting raw traits. Uncalibrated sheets mask every physical `*_mm` column cleanly to `NA` while keeping dimensionless shape coordinates intact.

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step03_efa_morphospace.png" width="430" alt="Step 03 Elliptic Fourier morphospace"><br><sub><b>Upright EFA morphospace &amp; harmonic calibration (<code>fig03a</code>).</b> 10,547 OTUs with empirical quantile silhouettes, 50% core contours, double-ringed Type Controls, and <i>H</i><sub>opt</sub> = 15 cutoff.</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/step03_ect_and_medoids.png" width="430" alt="Step 03 Topological ECT morphospace and radial medoids"><br><sub><b>Topological ECT &amp; radial medoids (<code>fig03b</code>).</b> 10,604 OTUs ordered along basal ECT PC1 paired with native LeafMachine3 radial ECT medoid disks.</sub></td>
  </tr>
</table>

---

### 4. Step 04: Dual-Stream Morphometrics, Multi-Block MFA, OOF Ensembles, and Conformal OSR

* **Modules:** [`04_gmm_morphotools.R`](../plantmatics/morphometrics/gmm_cda/04_gmm_morphotools.R), [`step04_dual_stream_utils.R`](../plantmatics/morphometrics/gmm_cda/step04_dual_stream_utils.R), [`step04_bench_micro_mfa_utils.R`](../plantmatics/morphometrics/gmm_cda/step04_bench_micro_mfa_utils.R), [`step04_hgb_student_t_bridge.py`](../plantmatics/morphometrics/gmm_cda/step04_hgb_student_t_bridge.py), [`step04_student_t_gmm.py`](../plantmatics/morphometrics/gmm_cda/step04_student_t_gmm.py), [`step04_conformal_osr_utils.R`](../plantmatics/morphometrics/gmm_cda/step04_conformal_osr_utils.R).
* **Authority Weighting, Soft Student-$t$ Scatter, and Homotypic Type Shrinkage:** Precision weights stratify `Tier_0_Type_Anchor` (`3.0` primary), `Tier_1_Gold` (`2.0`), `Tier_1b_Author_Hypothesis` (`0.75`), `Tier_2_Silver` (`0.75`), `Promoted_Bronze` (`0.50`), and `Tier_3_Bronze` (`0.0`). Fisher-consistent Multivariate Student-$t$ scatter ($\nu = 5$) supplies continuous soft weights $w_i = \min(1, (\nu + p)/(\nu + d_i^2))$, whereas taxon reference centers shrink toward homotypic type medoids under two-sample prediction-variance-corrected Mahalanobis distances:

$$\boldsymbol{\mu}_{\text{ref}, k} \leftarrow (1 - \gamma_k)\boldsymbol{\mu}_{\text{ref}, k} + \gamma_k \boldsymbol{\mu}_{\text{type}, k}, \quad \gamma_k = \min\!\left(0.35,\, \frac{2.5\,n_{\text{eff, type}, k}}{N_{\text{gs}, k} + 2.5\,n_{\text{eff, type}, k}}\right), \qquad D^2_{\text{type}, i} = \left(1 + \frac{1}{n_{\text{eff, type}, k}}\right)^{-1}(\mathbf{x}_i - \boldsymbol{\mu}_{\text{type}, k})^\top \mathbf{S}_{\text{reg}}^{-1}(\mathbf{x}_i - \boldsymbol{\mu}_{\text{type}, k})$$

* **Non-Destructive `RRPP` Allometry, Multi-Block MFA, and Zero Size Fabrication:** Fits 10-km deme-blocked [Klingenberg (2016)](https://doi.org/10.1007/s00427-016-0539-2) allometry (`RRPP::lm.rrpp`; [Collyer and Adams 2018](https://doi.org/10.1111/2041-210X.13029)) without distorting raw shape coordinates, quarantines institutionally confounded traits (`phys_max_eta2 = 0.05`, `vis_post_eb_max_eta2 = 0.03`), and integrates an Escofier-Pagès **8-block** whole-sheet MFA (`Outline`, `ECT`, `Size`, `MarginBase`, `Ontogeny`, `Reproductive`, `RootHabit`, `Vestiture`) plus optional linked dissecting-scope micro-organ and tabular bench-trait blocks (`step04_bench_micro_mfa_utils.R`). Physical size never imputes from shape-only coordinates; uncalibrated sheets score strictly on their observed non-size subspace.
* **Prior-Free OOF Ensembles and Conformal OSR:** Combines `HistGradientBoostingClassifier` (`0.65`) and regularized shrinkage CDA (`0.35`) locked to 5-fold `10 km` gathering-deme splits, strips training priors before temperature calibration, computes prior-free Bayes factors (`bf_prior_free_vs_given`) plus finite-sample Chew-Hotelling envelopes, and evaluates Mondrian conformal open-set novelty p-values ([Vovk et al. 2005](https://doi.org/10.1007/b106715); [Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)).
* **Dual-Stream Intraspecific Morphometrics:** **Stream B** bypasses tandem PCA during intraspecific runs, runs bounded `clustvarsel` ([Scrucca and Raftery 2018](https://doi.org/10.18637/jss.v084.i01)), and gates mixture splits with a heavy-tailed unimodal Student-$t$ veto, a `15 km` Gaussian Moran Spectral Field bootstrap LRT (`B = 199` [Besag and Clifford 1991](https://doi.org/10.1093/biomet/78.2.301) wave curtains; [Wagner and Dray 2015](https://doi.org/10.1111/2041-210X.12407)), and [Hennig (2010)](https://doi.org/10.1007/s11634-010-0058-3) ridgeline merging (`ridge_intraspecific_max = 0.75`). **Stream A** tests pre-registered non-morphometric biological hypotheses via 5-fold `15 km` deme-blocked shrinkage LDA and Pillai permutations (`oof >= 0.70`, `bal >= 0.65`, `p < 0.05`).

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step04_dual_stream_gmm_cda.png" width="430" alt="Step 04 GMM consensus, shrinkage CDA, and OSR audit"><br><sub><b>GMM consensus, shrinkage CDA &amp; OSR audit (<code>fig04b</code>).</b> Stepwise 2ΔBIC + Student-<i>t</i> consensus (A), deme-blocked CDA at 88.6% and HGB+RDA at 89.6% (B), and Self-Mahalanobis <i>D</i><sup>2</sup> OSR tails (C and D).</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/step04_mfa_confusion_and_blocks.png" width="430" alt="Step 04 OOF confusion matrix and 8-block anatomical signal"><br><sub><b>Multi-organ OOF confusion &amp; block signal (<code>fig04d</code>).</b> Spatial-block OOF HGB confusion across 4,320 individuals (A), Kruskal-Wallis η<sup>2</sup> across 8 anatomical blocks (B), and Spatial-Block vs. LOIO recall (C).</sub></td>
  </tr>
</table>

---

### 5. Step 05: Rhizosphere Niche, Potts-MRF Ecotypes, Biological Allopatry, and All-Biome Phenology

* **Modules:** [`05_multimodal_spatial_rf.R`](../plantmatics/ecology/niche_and_sdm/05_multimodal_spatial_rf.R), [`step05_dual_stream_orchestrator.R`](../plantmatics/ecology/niche_and_sdm/step05_dual_stream_orchestrator.R), [`step05_global_soil_depth_and_crs_utils.R`](../plantmatics/ecology/edaphic/step05_global_soil_depth_and_crs_utils.R), [`step05_all_biome_phenology_utils.R`](../plantmatics/ecology/niche_and_sdm/step05_all_biome_phenology_utils.R), [`step05_potts_mrf_em_utils.R`](../plantmatics/ecology/edaphic/step05_potts_mrf_em_utils.R), [`step05_allopatry_barrier_test.R`](../plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R), [`step05_sdm_maxent.R`](../plantmatics/ecology/niche_and_sdm/step05_sdm_maxent.R).
* **Global `0 to 200 cm` Rhizosphere & Automatic Equal-Area CRS:** Scales soil-horizon integration dynamically by growth form (`0 to 15 cm` for shallow fibrous herbs/ferns, `0 to 30 cm` for cauline herbs/graminoids/geophytes, and `0 to 200 cm` for woody trees/shrubs/conifers) via `/vsicurl/` Cloud-Optimized GeoTIFFs (`CHELSA v2.1`, `SoilGrids 2.0`, `FABDEM`) plus regional high-resolution packs (`SSURGO`, `SOLUS100`, `USGS SGMC`, `3DEP`, `DS-801`, `NWI`) and automatic regional Equal-Area projections.
* **Dual-Stream Niche Discovery:** **Stream A** evaluates pre-registered biological lineages via spatially autocorrelated [Nunes and Pearson (2017)](https://doi.org/10.1111/jbi.12910) background nulls (`FNN::get.knnx()` over real raster quadrature points). **Stream B** executes strictly independent of Steps 04 and 06 on uncertainty-disk `Fine_GPS_Core` anchors (`0 < unc <= 2500 m`, inverse-variance precision weights `w_prec in [0.15, 1.0]`) using sector-stratified `clustvarsel` (`max_k = 2` per verified allopatric sector, and it requires `>= 60` uncertainty-disk anchors before splitting a disjunct sector) paired with parallel **Precision-Weighted Multivariate Student-$t$ ($\nu = 8$) Potts Markov Random Field** EM fits ([Besag 1974](https://doi.org/10.1111/j.2517-6161.1974.tb00999.x)) with symmetric cross-boundary damping (`cross_kappa = 0.15`) across ecoregion and lithology contacts. Whenever 5-fold Spatial Block-CV collapses an intraspecific partition back to a unimodal regime, `05_multimodal_spatial_rf.R` synchronizes `stream_b_ecotype_regime` to `analysis_group` with `stream_ab_ari = NA_real_` so CV-rejected labels never leak into tables or substrate plates. Darwin Core `habitat_text_class` remains strictly blind post-hoc, whereas **Triage & Maps** and **Ecology** stream study-scoped GeoTIFF rasters directly onto interactive **MapLibre GL** basemaps with `.gpkg` and `.geojson` alongside `.kml` exports.
* **Scale-Free Biological Allopatry, 5D/6D Hypervolumes, and Ensemble SDMs:** Replaces fixed kilometer gaps with three biological tests: (1) [Zahn (1971)](https://doi.org/10.1109/T-C.1971.223083) depth-2 local MST inconsistency (`gap >= 15 km`, `zahn_ratio >= 2.5`), (2) [Phillips et al. (2009)](https://doi.org/10.1890/07-2153.1) congeneric target-group absence on `10 km` demes, and (3) [Anderson, Gómez-Laverde, and Peterson (2002)](https://doi.org/10.1046/j.1466-822X.2002.00275.x) environmental suitability troughs across corridor cells. Niche overlap pairs vectorized 5D/6D KDE hypervolumes ([Mammola and Cardoso 2020](https://doi.org/10.1111/2041-210X.13424)) with `PCA-env` Schoener's $D$ ([Broennimann et al. 2012](https://doi.org/10.1111/j.1466-8238.2011.00698.x)), whereas terrestrial-masked ensemble SDMs combine Spatial Block-CV Random Forests (decoupled from `MEM1..5`) with `ENMeval`-tuned `IPP` MaxEnt over real-raster [Barve et al. (2011)](https://doi.org/10.1016/j.ecolmodel.2011.02.011) `M` backgrounds.
* **All-Biome Circular Phenology:** Screens verified active-anthesis vouchers (`anthesis_dominance_weight >= 0.20`), unwraps Southern Hemisphere winter solstices automatically, supports tropical bimodal rainfall harmonics alongside temperate circular Hopkins `M0..M4` von Mises `AICc` selection, and gates sympatric allochronic bimodality via a 1- vs. 2-component circular von Mises ridgeline saddle test (`tau_saddle < 0.80`, `boot_lrt_p < 0.05`).

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step05_sdm_and_boyce.png" width="430" alt="Step 05 Ensemble SDM and Boyce curve"><br><sub><b>Ensemble SDMs &amp; Boyce calibration (<code>fig05c</code>).</b> Terrestrial-masked EPSG:5070 MaxEnt and RF ensemble surfaces (A and B), response curves (C), Spatial-Block ROC and Boyce P/E (CBI = +0.984, D), and multi-taxon surfaces (E).</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/step05_substrate_and_geochem.png" width="430" alt="Step 05 geochemistry, bedrock fidelity, soil texture, and hydro-edaphic niche"><br><sub><b>Geochemistry, bedrock &amp; hydro-edaphic niche (<code>fig05d</code>).</b> USGS DS-801 Ca:Mg vs. Ni/Cr (A), SGMC bedrock fidelity (B), USDA 0 to 15 cm soil texture ternary (C), and outcrop vs. seepage specialization (D).</sub></td>
  </tr>
</table>

![Step 05 circular Hopkins flowering phenology across 3,625 verified anthesis vouchers](../docs/readme_assets/step05_hopkins_phenology.png)

---

### 6. Step 06: Dynamic 4-Tier Phylogenomics, Polyploid Dosages, and Coalescent Delimitation

* **Modules:** [`06_ingest_genetic_data.py`](../plantmatics/genomics/ingest/06_ingest_genetic_data.py), [`06_genomic_phylogenomics.R`](../plantmatics/genomics/phylo/06_genomic_phylogenomics.R), [`step06_universal_bait_kits.py`](../plantmatics/genomics/download/step06_universal_bait_kits.py), [`step06_evolutionary_modes.R`](../plantmatics/genomics/coalescent/step06_evolutionary_modes.R), [`step06_ploidy_hdplot_utils.py`](../plantmatics/genomics/ingest/step06_ploidy_hdplot_utils.py), [`step06_bidirectional_gdi_utils.py`](../plantmatics/genomics/coalescent/step06_bidirectional_gdi_utils.py), [`step06_contig_split_gdi.py`](../plantmatics/genomics/coalescent/step06_contig_split_gdi.py).
* **Universal Bait Kits, Dynamic Cytology, and Dynamic 4-Tier Routing:** Supports `Angiosperms353`, `GoFlag 451`, `Compositae-ParaLoss-1272`, RADseq/nextRAD, PLINK, STRUCTURE, GenePop, Sanger `.ab1`, trees, and custom FASTA/VCF inputs via [`plantmatics/genomics/intake/`](../plantmatics/genomics/intake/), routing cohorts dynamically across `Tier_1_NextRAD_PopGen`, `Tier_2_Public_HybSeq` (nuclear gene-tree `qCF` + `ASTRAL-Pro3` / `wASTRAL`; [Zhang and Mirarab 2022](https://doi.org/10.1093/bioinformatics/btac620)), `Tier_3_Public_MultiLocus`, and `Tier_4_Cytology_Gap`. Dynamic cytology ([`universal_cytology_engine.py`](../plantmatics/genomics/ingest/universal_cytology_engine.py)) queries `CCDB` for any target genus while gating Asteraceae-only `ICNA`, infers modal haploid base `x` from empirical counts or BYO cytology CSVs, and enables holocentric dysploid bypass automatically for Cyperaceae and Juncaceae. A non-mutating firewall keeps unvouchered public sequences isolated from Tier B specimen calls, whereas content-addressed SHA-256 caching under `data/.pipeline_cache/step06_phylo/` invalidates automatically whenever scripts or inputs change.
* **HDplot-Before-Ploidy, Polyploid Dosages, and Reticulation:** Runs [McKinney et al. (2017)](https://doi.org/10.1111/1755-0998.12613) `HDplot` paralog filtering strictly prior to replicate-pooled updog-style Beta-Binomial cytotype inference ([Gerard et al. 2018](https://doi.org/10.1534/genetics.118.301468)) and strictly unsupervised `IteratePopStruct` `polyRAD` posterior dosages ([Clark, Lipka, and Sacks 2019](https://doi.org/10.1534/g3.118.200913)). After 1-SNP-per-contig LD thinning, Step 06 runs [Thia (2023)](https://doi.org/10.1111/1755-0998.13706) `K - 1` Gower LORO DAPC, 6-class `triangulaR` hybrid classification ([Wiens and Colella 2025](https://doi.org/10.1111/1755-0998.14039)), `Dsuite Dtrios + Fbranch` ([Malinsky, Matschiner, and Svardal 2021](https://doi.org/10.1111/1755-0998.13265)), and continuous-dosage `SNPs2CF` level-1 $\gamma$.
* **Four Evolutionary Modes and Budding-Aware Contig-Split `gdi`:** Routes delimitation scoring across `diploid_sexual`, `polyploid_apomictic`, `homoploid_syngameon` (permitting semi-permeable introgression under ecological/morphological cohesion), and `clonal_fern`. Reciprocal locus-bootstrapped genealogical divergence ([Jackson et al. 2017](https://doi.org/10.1093/sysbio/syw117); `BPP A00` / `hhsd` when available, else bottleneck-safe coalescent mixture) bounds ancestral diversity by $\hat{\theta}_{\text{anc}} = \max(\frac{1}{2}(\hat{\theta}_A + \hat{\theta}_B), \max(\hat{\theta}_A, \hat{\theta}_B))$:

$$\hat{\tau}_{\text{net}} = \max\!\left(0,\, \frac{d_{XY} - \hat{\theta}_{\text{anc}}}{2}\right), \qquad \widehat{gdi}_A = 1 - \exp\!\left(-\frac{2\,\hat{\tau}_{\text{net}}}{\max(10^{-4},\,\hat{\theta}_A)}\right), \qquad \widehat{gdi}_{\min} = \min(\widehat{gdi}_A,\, \widehat{gdi}_B)$$

  To block double-dipping and IBD oversplitting, **Stream B** requires `MLPE` $\Delta\text{AIC}_c \ge 2.0$ plus `B = 199` Moran Spectral Randomization clearance (`geno_stream_b_ibd_p < 0.05`) followed by odd/even contig-split cross-fitting (`ARI >= 0.60`; out-of-fold $\widehat{gdi}$ evaluated strictly on held-out contigs).

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step06_hybseq_pcoa_and_trees.png" width="430" alt="Step 06 Tier 2 Hyb-Seq PCoA, ASTRAL nuclear tree, and plastome topology"><br><sub><b>Dynamic Tier 2 Hyb-Seq phylogenomics (<code>fig06a</code>).</b> Supermatrix PCoA (A), pruned ASTRAL nuclear backbone with LPP support (B), mirrored plastome topology (C), and multi-tree concordance (D).</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/step06_cophylogeny_and_cytology.png" width="430" alt="Step 06 cophylogeny coverage, multi-ASTRAL stability, and cytology audit"><br><sub><b>Cophylogeny &amp; cytotaxonomic audit (<code>fig06c</code>).</b> Site completeness vs. informative density (A), nuclear/plastome coverage (B), multi-ASTRAL stability (C), and CCDB/ICNA sporophytic 2<i>n</i> ploidy series (D).</sub></td>
  </tr>
</table>

---

### 7. Step 07: 5-Stage Integrative Synthesis, Symmetric 3-Modality Gate, and Genomic Propagation

* **Modules:** [`07_triage_dashboard_synthesis.R`](../plantmatics/synthesis/triage/07_triage_dashboard_synthesis.R), [`step07_lineage_diagnosability.R`](../plantmatics/synthesis/discovery/step07_lineage_diagnosability.R), [`step07_dual_stream_gate_utils.R`](../plantmatics/synthesis/discovery/step07_dual_stream_gate_utils.R), [`step07_misid_adjudication_utils.R`](../plantmatics/synthesis/triage/step07_misid_adjudication_utils.R), [`step07_genomic_propagation.R`](../plantmatics/synthesis/genomic_cyto/step07_genomic_propagation.R), [`taxon_complex_discovery_utils.R`](../plantmatics/synthesis/triage/taxon_complex_discovery_utils.R).
* **Reliability-Weighted Consensus:** Every active modality receives an out-of-fold Cohen's $\kappa_m$ weight modulated by class-conditional precision, renormalizing dynamically whenever optional streams are omitted:

$$w_{i,m} = w_m \cdot \bigl(0.5 + 0.5 \cdot \text{Precision}_m(\hat{y}_{i,m})\bigr)$$

* **Five-Stage Hierarchical Triage Matrix:**

| Taxonomic Status Call | Vegetative Morphometrics | Anthesis & Habit | Empirical Cytology ($2n$) | Step 06 Phylogenomics | Rhizosphere & Niche | Curatorial Action |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`Confirmed_Type_Control`** | Type centroid ($\boldsymbol{\mu}_{\text{type}}$) | Concordant window | Reference cytotype | Type/paratype profile | High *locus classicus* fidelity | Immutable nomenclatural anchor (`RESOLVED`) |
| **`Type_Synonymy_Candidate`** | Projects into congener ellipsoid ($P \ge 0.80$) | Overlaps congener | Shared cytotype | Clusters with congener | Overlaps congener niche | Evaluate formal taxonomic synonymy (`CRITICAL`) |
| **`Putative_Cryptic_Species`** | Discrete non-clinal cluster (`open_set_novelty_p < 0.05`) | Allochronic or habit shift | Disjoint `C1`/`C2` barrier | Monophyletic ($\widehat{gdi}_{\min} \ge 0.50$, $Q_{12} < 0.15$) | Edaphic or allopatric barrier | Evaluate species recognition or resurrection (`CRITICAL`) |
| **`Misidentification_Reassign`** | Prior-free BF (`>= 10` Bronze / `>= 15` Silver) + `80%` Chew-Hotelling (`>= 2` blocks) | Matches target | Matches target | Clusters with target (`G1 >= 0.90` required for Gold) | No ecological veto (`LR_eco > 0.25`) | Annotate and re-folder specimen (`HIGH`) |
| **`Hybrid_Introgressant`** | Chord intermediate ($t_{AB} \in [0.18, 0.82]$) | Co-flowering (`ovl >= 0.10`) | Odd-ploid / intermediate | Direct `G1`/`G2` `triangulaR` admixture ($Q_{12} \ge 0.35$) + $f_b$ | Sympatric contact (`<= 25 km`) | Annotate hybrid swarm / nothospecies (`HIGH`) |
| **`Subspecies_Ecotype`** | Partial shift or overlapping series | Conserved or unimodal | Shared or overlapping | Shallow regional divergence | Specialized substrate (`D_edaph < D_clim`) | Evaluate infraspecific or ecotypic rank (`MEDIUM`) |
| **`Ecophenotypic_Plasticity`** | Unimodal ($K = 1$) or parallel slope | Concordant with given taxon | Identical cytotype | Panmictic or $\widehat{gdi} < 0.20$ oversplit block | Overlapping niche envelopes | Retain under polymorphic species (`LOW` / `RESOLVED`) |

* **Unified Symmetric 3-Modality Gate and Rank-Stratified Diagnosability:** Every exploratory Stream B partition requires corroboration from an independent modality or `Verified_Biological_Allopatry`, plus spatial-thin persistence across Stage 4 (`N_stage4 >= 30`), before entering rank-stratified Mondrian conformal ([Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101)) and [Zapata and Jiménez (2012)](https://doi.org/10.1093/sysbio/syr084) tolerance gates (`>= 0.60` singleton separation at $\alpha = 0.20$ or disjoint $\beta = 0.50, \gamma = 0.95$ cores for varieties; `>= 0.85` at $\alpha = 0.10$ or disjoint $\beta = 0.75, \gamma = 0.95$ ellipsoids plus reproductive isolation for species).
* **Four-Tier Genomic Propagation and Complex Discovery:** Propagates `G1`/`G2` genomic certainty through gated isoduplicates, conditional `<= 2 km` deme hulls, `Tier_0` DNA-calibrated anchors (with `Sensu_Lato_DNA_Required` abstention on overlap), and cluster-propagated `gdi`, alongside Leiden modularity and Ward.D2 taxon-complex discovery.

<table>
  <tr>
    <td align="center" width="50%"><img src="../docs/readme_assets/step07_integrative_synthesis.png" width="430" alt="Step 07 integrative species delimitation synthesis"><br><sub><b>Five-stage integrative synthesis (<code>fig07a</code>).</b> Per-species morphospace with double-ringed types (A), contact distribution with DNA anchor halos (B), 5-stage triage calls (C), and κ-weighted concordance grid (D).</sub></td>
    <td align="center" width="50%"><img src="../docs/readme_assets/campaign_complex_network.png" width="430" alt="Step 07 Leiden and Ward.D2 taxon-complex network"><br><sub><b>Multimodal taxon-complex network (<code>fig07b</code>).</b> Ward.D2 clustered multimodal affinity heatmap <i>W<sub>ij</sub></i> (A) paired with Leiden modularity MDS community topology (B).</sub></td>
  </tr>
</table>

---

## Multi-Stage Campaigns, Historical Resurrection, and Dichotomous Keys

* **Six-Stage Focal Species-Complex Campaign ([`resolve_focal_species_complex.py`](../plantmatics/pipeline/campaigns/resolve_focal_species_complex.py)):** Chains genus-wide discovery (`01`), pure-morphology neighbor complex triage (`02`), concurrent intraspecific clean (`03`), patch-aware spatial-thin audit (`04`), and `0 km` Gold/Type/DNA authority audit (`05`), culminating in Stage 6A diagnosability (`06`).
* **Three-Phase Genus Monograph Campaign ([`resolve_genus_monograph.py`](../plantmatics/pipeline/campaigns/resolve_genus_monograph.py)):** Executes Phase A (`01_raw_discovery`, `02_purified_genus`, plus async background `03_gold_thin_audit`), Phase B two-wave LPT work-stealing across every qualifying species (`n >= 15`) plus parallel Low-N endemic and nothotaxon dossiers (`1 <= n < 15`), and Phase C reconciliation (**Phase C1** orphaned-anomaly and contact-zone hybrid swarm discovery via `FNN::get.knnx()` `25 km` union-find components, **Phase C2** zero-drop 5-stream putative novel taxa consensus, **Stage 6B** historical infraspecific and heterotypic basionym resurrection, and **Phase C3** post-delimitation voucher recruitment and range mapping).
* **Phase C3 Follow-Up Voucher Recruitment and 300-DPI Range Mapping ([`recruit_and_map_delimited_taxa.py`](../plantmatics/pipeline/campaigns/recruit_and_map_delimited_taxa.py), [`step07_followup_voucher_recruitment.R`](../plantmatics/synthesis/discovery/step07_followup_voucher_recruitment.R), [`step07_scale_free_spatial_gate.R`](../plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R), and [`step07_delimited_range_maps.R`](../plantmatics/figures/synth_plates/step07_delimited_range_maps.R)):** Once any Phase C2 novel taxon (confirmed or pending-DNA), resurrected Stage 6B historical concept, or untypified Stage 6A segregate clears delimitation, I promote that taxon into a supervised reference class alongside its PU-purified parent *sensu stricto* and screen `100%` of parent sheets (georeferenced and county-only ungeoreferenced alike) plus Leiden complex peers and non-taphonomic Phase A/B1 quarantines. Spatial disjunctions evaluate objectively via Zahn (1971) local depth-2 Prim MST edges paired with Chapman (2005) Reverse-Jackknife and Zizka et al. (2019) `5 * IQR`/`5 * MAD` gathering spacing ($N_{\text{gatherings}} \ge 5$) or shared EPA Level IV ecoregion and rhizosphere envelopes ($N_{\text{gatherings}} < 5$), promoting disjunct hits to verified `EOO` strictly when corroborated by `>= 3` local gatherings or matching niche plus direct `G1` DNA. High-confidence recruits re-purify parent versus segregate trait intervals in dichotomous keys, stamp Tier B `curation_triage` while leaving Tier A `vouchers` immutable, export ICN-compliant provisional `"ined."` annotation slips (`300-DPI` `.png`) alongside `RFC 7946` GeoJSON and pre/post IUCN `EOO`/`AOO` tables (`0.1 deg` generalized when `CR`/`EN` or sensitive), and render equal-area `300-DPI` `.png` range maps (`Figure_Range_Map_<Slug>.png` and `Figure_Delimited_Taxa_Range_Atlas.png`) surfaced inside Plantmatics Studio via `/api/v2/curation/followup-annotations`.
* **Multi-Style Mixed-Trait Editable Keys, Protologues, ICN Type Designation, and Archives:** [`monograph_keys_and_protologues.py`](../plantmatics/publication/monograph/monograph_keys_and_protologues.py) ranks discrete categorical states (Gini purity) alongside unit-normalized continuous quantile gaps across `8` global journal styles (`FSUS` and `FNA` alongside `PhytoKeys`, `Systematic Botany`, `Phytotaxa`, `Flora Europaea`, `Flora of Australia`, and `Kew Bulletin`) plus `DELTA` (`UM` + `RN`) and `Lucid` JSON exports. For formal typification, [`type_designation_scoring.py`](../plantmatics/gui_backend/type_designation_scoring.py) and [`type_designation_service.py`](../plantmatics/gui_backend/type_designation_service.py) rank physical vouchers for `Holotype` and `Lectotype` alongside `Neotype` and `Epitype` designation. The checker enforces ICN Art. 8.2 (single-ramet disambiguation on multi-plant mounts, `PM-PUB-011`) and Art. 9.9 (cited primary type for epitypes, `PM-PUB-012`) alongside Art. 40.7 (conserving herbarium institution code, `PM-PUB-010`) before wiring citations into protologues. Researchers can edit generated diagnoses and couplets live inside **Publication** before [`monograph_docx_and_taxpub.py`](../plantmatics/publication/monograph/monograph_docx_and_taxpub.py) and [`iucn_redlist_redaction.py`](../plantmatics/publication/monograph/iucn_redlist_redaction.py) alongside [`rocrate_packager.py`](../plantmatics/core/runtime/rocrate_packager.py) compile Word `.docx` and TaxPub JATS XML plus LaTeX, AES-256-GCM encrypted locality vaults for `CR`/`EN` taxa, and SHA-256 verified `.plantmatics` RO-Crate `1.1` peer-review bundles.

![Phase C Eastern North American Packera Monograph Master Synthesis Plate](../docs/readme_assets/campaign_monograph_synthesis.png)

---

## Tracheophyta-12 Empirical Benchmark Audit

Before tagging `Plantmatics 1.0.0`, I validated the generalized engine on `12` contrasting vascular plant clades spanning every canonical bauplan in [`config/bauplans/`](../config/bauplans/) via [`tracheophyta12_benchmark.py`](../plantmatics/synthesis/adaptive/tracheophyta12_benchmark.py) and [`test_tracheophyta12_benchmark.py`](../tests/step07/test_tracheophyta12_benchmark.py). Each clade tests Bauplan Step 02 routing (verifying zero Asteraceae capitulum leakage on non-Asteraceae families), universal taxonomy and dynamic cytology (`x` inference alongside *Carex* holocentric dysploid bypass), coordinate-gated CONUS versus global COG environmental routing, positive and noisy 4-Gate trait validity audits, Dual-Stream positive divergence versus single-locus/uncalibrated false-split controls, mixed discrete and continuous dichotomous keys across all `8` global journal styles, signed `.pmplugin` archives, and SHA-256 verified `.plantmatics` RO-Crate `1.1` bundles.

All `12` clades (*Packera*, *Solidago*, *Eucalyptus*, *Rubus*, *Carex*, *Trillium*, *Asplenium*, *Pinus*, *Opuntia*, *Passiflora*, *Potamogeton*, and *Tillandsia*) passed `100%` of Gate 1 to Gate 4 repeatability checks (`ICC` `0.997 to 0.999`, `Mean IoU` `0.887 to 0.909`, `OOF r` `0.998 to 0.999`, scale drift `0.82% to 1.35%`) and `100%` of noisy-sidecar rejections while blocking `100%` of single-locus/uncalibrated false species splits (`0.0%` false-split rate) with bit-exact `1`-vs-`N` parallel determinism. All `12` flagship `.pmplugin` packs live in [`pmplugin_hub_catalog.py`](../plantmatics/gui_backend/pmplugin_hub_catalog.py).

---

## Desktop Studio Architecture: Zero-Spoof Sandbox, Researcher Isolation, and `.pmproj` Images

Between `v1.1.0` and `v1.4.2`, I hardened the **Plantmatics Studio** layer so the interactive desktop experience upholds the same empirical discipline and workstation privacy as the core R and Python pipeline:

* **Zero-Prebaked Authentic Sandbox Mini-Runs (`v1.3.0`):** Starting any of the three built-in tutorials (*Packera* granite flatrock or *Quercus* woody syngameon alongside *Asplenium* allopolyploid ferns) via [`sandbox_study_launcher.py`](../plantmatics/gui_backend/sandbox_study_launcher.py) stages an isolated study under `studies/_sandbox_<id>/` seeded strictly with raw inputs (`53` high-resolution museum herbarium WebPs including authentic Holotypes/Isotypes/Lectotypes plus `11` clipped WorldClim v2.1 and SOLUS 100 m GeoTIFFs alongside public NCBI GenBank FASTA alignments, empirical polymorphic VCFs, and CCDB cytology tables). No synthetic masks or pre-baked Step 02 to 07 triage calls exist before execution; the user runs live ONNX vision and real Steps 02 to 07 stages and can wipe the sandbox clean anytime with **Reset & Wipe Run**.
* **11-Chapter / 54-Component Interactive Tutorial & On-Demand Screen Tours (`v1.4.1` to `v1.4.2`):** [`tutorial_curriculum_early.py`](../plantmatics/gui_backend/tutorial_curriculum_early.py) and [`tutorial_curriculum_late.py`](../plantmatics/gui_backend/tutorial_curriculum_late.py) alongside [`tutorial_curriculum_cohorts.py`](../plantmatics/gui_backend/tutorial_curriculum_cohorts.py) pair every workspace and modal with structured 4-part scientific explanations (`What This Component Is` and `Every Control Explained` alongside `Why It Matters Scientifically` and `In This Cohort`). A GPU-composited pure-CSS spotlight cutout (`TutorialSpotlightSvg.tsx`) and clickable `1..N` anatomy pins (`CoachMarkOverlay.tsx`) drive hands-on completion checks alongside an on-demand **Tour Screen** mode for any live study, guarded by a root React Error Boundary (`StudioErrorBoundary.tsx`).
* **Offline Researcher Profiles & Shared-Workstation Isolation (`v1.4.0`):** [`user_profiles.py`](../plantmatics/core/security/user_profiles.py) and [`user_workspace_context.py`](../plantmatics/gui_backend/user_workspace_context.py) enforce local peer-equal researcher accounts hashed offline with `scrypt` and fail-closed `401 PM-AUTH-402` API and WebSocket guards. Each researcher receives private `users/<user_id>/{studies,vault,inbox,profile.json}` directories and isolated job history while sharing heavy ONNX checkpoints and environmental data packs read-only across the workstation.
* **Ready-to-Run `.pmproj` Project Images vs. `.plantmatics` RO-Crate `1.1` (`v1.4.0`):** [`project_state_service.py`](../plantmatics/gui_backend/project_state_service.py) auto-saves every study's active pipeline toggles and compiled lab session plans (`plans/*_plan.json`) alongside taxon colors and synced figure captions into `project_state.json`. [`pmproj_packager.py`](../plantmatics/core/runtime/pmproj_packager.py) bundles a consistent `sqlite3.Connection.backup()` database snapshot and study-relative inputs with a SHA-256 manifest into a portable `.pmproj` project image while strictly excluding private API vaults and researcher passwords so working project portability stays separate from IUCN-redacted `.plantmatics` RO-Crate `1.1` publication archives.
* **Centralized `PM-*` Error Catalog & Redacted Bug Reporter (`v1.1.x` to `v1.4.0`):** [`error_catalog.py`](../plantmatics/core/errors/error_catalog.py) defines `48` deterministic `PM-<DOMAIN>-<NNN>` codes across `12` subsystems (documented automatically in [`ERROR_CODES.md`](ERROR_CODES.md)), whereas [`bug_report_bundle.py`](../plantmatics/core/errors/bug_report_bundle.py) compiles redacted diagnostic `.zip` bundles stripped of PII and API secrets alongside sensitive coordinates inside **Help**.

---

## External Biodiversity, Pedological, and Cytotaxonomic Data Sources

### Coordinate-Uncertainty Gates and Rhizosphere Formulas

To prevent coarse historical localities from contaminating `10 to 100 m` soil and outcrop models ([Marcer et al. 2022](https://doi.org/10.1111/ecog.06025)), Step 01 and Step 05 enforce tiered horizontal uncertainty gates:

* **Fine Point Edaphic Tier (`0 < unc <= 1000 m`):** Two-step weight (`1.0` at `<= 500 m`, `0.70` across `(500, 1000] m`, masked `NULL` above `1000 m` for `SSURGO`, `SOLUS100`, `30 m` 3DEP microtopography, and `90 m` wetland seepage decay).
* **SoilGrids Fallback and Type Cap (`<= 2000 m`):** Degrades fine soil textures to `250 m` `SoilGrids 2.0` across `(1000, 2000] m` and caps fine edaphic type/anchor fitting at `<= 2000 m`.
* **Stream B Uncertainty Disks (`<= 2500 m` / `<= 5000 m`):** `Fine_GPS_Core` trains across `0 < unc <= 2500 m` ($w_{\text{prec}} \in [0.15, 1.0]$); `Coarse_Env_Projected` projects passively across `(2500, 5000] m`.
* **Macro-Climate and Historical Types (`<= 10000 m` / `<= 50000 m`):** Macro-climate caps at `<= 10000 m` for non-types and `<= 50000 m` for non-rooftop historical type controls.

Multi-depth soil layers integrate across growth-form root horizons via trapezoidal weights alongside closed-simplex Isometric Log-Ratio (`ILR`) texture coordinates ([Egozcue et al. 2003](https://doi.org/10.1023/A:1023818214614)) and continuous lithic/seepage indices (shown below for the shallow `0 to 15 cm` herbaceous root profile; deeper `0 to 30 cm` and `0 to 200 cm` bauplans apply matching trapezoidal depth weights across deeper `SoilGrids`/`SOLUS100` horizons):

$$X_{0\text{ to }15\text{ cm}} = \frac{5 \cdot X_{0\text{ to }5\text{ cm}} + 10 \cdot X_{5\text{ to }15\text{ cm}}}{15}, \qquad \text{ilr\_texture\_1} = \sqrt{\frac{2}{3}}\ln\!\left(\frac{\text{sand}}{\sqrt{\text{silt}\cdot\text{clay}}}\right), \qquad \text{ilr\_texture\_2} = \sqrt{\frac{1}{2}}\ln\!\left(\frac{\text{silt}}{\text{clay}}\right)$$

$$\text{core\_lith} = \max\!\left(\operatorname{clamp}_{[0,1]}\!\left(1 - \frac{\ln(1 + \max(\text{bd\_eff}, 0))}{\ln(201)}\right),\;\operatorname{clamp}_{[0,1]}\!\left(\frac{\text{ssurgo\_rock\_outcrop\_pct}}{50}\right)\right)$$

$$\text{wetland\_seepage\_index} = 0.70 \cdot c_{\text{sys}}\exp\!\left(-\frac{d_{\text{NWI}}}{90}\right) + 0.30 \cdot \text{twi\_norm}, \qquad c_{\text{sys}} = \begin{cases} 1.00 & \text{if } \text{NWI} \in \{\text{PEM}, \text{PFO}, \text{PSS}\} \\ 0.45 & \text{otherwise} \end{cases}$$

### Eleven-Domain Geospatial and Biological Cache Matrix

| Domain | Source / Layer | Native Resolution | Uncertainty Gate | Local Cache Path |
| :--- | :--- | :--- | :--- | :--- |
| **Occurrences & Scans** | GBIF `StillImage`, iDigBio, SERNEC DwC-A & Local Scans | Point + uncertainty (`m`) | Retained (`is_sensitive_locality` + centroid quarantine) | `data/raw_vouchers/*.webp` |
| **Taxonomy & Ranges** | WCVP `2232`, IPNI, WFO, World Ferns, Tropicos, BHL, NatureServe, USDA PLANTS | Taxon / County / Subnation | Audit tag (`50 km` buffer + NatureServe `S`-rank fallback) | `data/taxonomy/` & SQLite |
| **Ecoregions** | US EPA Level III & IV ([Omernik and Griffith 2014](https://doi.org/10.1007/s00267-014-0364-1)) & TDWG Global Biomes | Vector polygons | Point-in-polygon ($\ge 95\%$ county fallback) | `data/environmental/epa_ecoregions_l3/` & `epa_ecoregions_l4/` |
| **Pedology (Map Units)** | USDA-NRCS SSURGO via REST SDA (`CC0 1.0`) | `10 to 30 m` | `<= 1000 m` point (`<= 2000 m` anchor; `<= 2500 m` disk) | `data/environmental/ssurgo_cache/` |
| **Soil & Lithic Grids** | Global SoilGrids `2.0` (`0 to 200 cm`; [Poggio et al. 2021](https://doi.org/10.5194/soil-7-217-2021)), USDA SOLUS100 (`20` COGs), Global DTB (`1 km`) | `100 m` / `250 m` / `1 km` | `<= 1000 m` SOLUS; `<= 2000 m` SoilGrids (`<= 5000 m` buf.) | `data/environmental/solus_100m/`, `soil_world/`, `regolith_na/` |
| **Surficial & Lithology** | USGS SGMC, USGS `DS-425`, Macrostrat | Vector `.gpkg` & continental polygons | `<= 1000 m` point (`<= 2500 m` disk) | `data/environmental/sgmc/` & `surficial_ds425/` |
| **Soil Geochemistry** | USGS `DS-801` (Ca:Mg, Ni/Cr, Carbonate C) | A-horizon 3D-chord IDW (`10 km` cap) | `<= 1000 m` point (Stream B substrate whitelist) | `data/environmental/usgs_ds801_soils.csv` |
| **Wetlands & Moisture** | USFWS `NWI` & USACE `NWPL` | Vector polygons & regional list | `<= 1000 m` `wetland_seepage_index` / Taxon fidelity | `data/environmental/nwi_point_cache.jsonl` |
| **Micro-Topography** | Global `FABDEM` / USGS 3DEP (`30 m` Slope, TPI, HLI, D8 TWI, TRI) | `~30 m` tiles | `<= 1000 m` (TPI/HLI/TWI); valid coord (elev/slope/TRI) | `data/environmental/dem_3dep_30m/` |
| **Macro-Climate** | `CHELSA v2.1` primary ([Karger et al. 2021](https://doi.org/10.16904/envidat.228)) & `WorldClim v2.1` fallback | `30 arcsec` (`~1 km`) | `<= 10000 m` (`<= 50000 m` non-rooftop types) | `data/environmental/climate_chelsa_1km/` |
| **Cytotaxonomy** | Chromosome Counts Database (`CCDB`), NBDC `ICNA` & Flora accounts | Voucher & literature count | Empirical `C1`/`C2` voucher vs. `C3`/`C4` taxon prior | `data/cytology/` |

---

## Relational SQLite WAL Schema (`20261127`)

All Python ([`db_schema.py`](../plantmatics/core/db/schema/db_schema.py), [`db.py`](../plantmatics/core/db/store/db.py)) and R ([`db_utils.R`](../plantmatics/core/r_bridge/db_utils.R)) stages transact against `data/plantmatics.sqlite` (`PLANTMATICS_SCHEMA_USER_VERSION = 20261127`) under three core invariants:

1. **Composite Individual Key `(run_id, catalogNumber, plant_individual_id)`:** Multi-ramet sheets split cleanly across `plant_individual_id = 1, 2, ...`, whereas `v_integrative_triage_master` deduplicates multi-replicate sequencing libraries on `(run_id, catalogNumber)` via indexed `ROW_NUMBER()` CTE pushdown (`idx_gla_run_cat`).
2. **Native Pixels vs. Calibrated Millimeters:** `_px` columns store unscaled full-sheet coordinates; `_mm` / `_cm` / `_mm2` columns populate strictly when `is_calibrated_mm = 1`, else remain `NULL` (`NA`).
3. **Honest Missingness and Ephemeral `--demo` Isolation:** Missing rasters or uncalibrated sheets record `NULL`/`NA` cleanly without synthetic substitution, and `--demo` isolates writes into `demo_ephemeral.sqlite`.

<details>
<summary><b>Tier A Canonical Tables (`data/plantmatics.sqlite`): 17 Specimen, Vision, Micro-Organ, Environmental, Genomic, Cytology &amp; Curatorial Tables</b></summary>

| Table | Primary Key | Cols | Core Contents |
| :--- | :--- | :---: | :--- |
| **`vouchers`** | `catalogNumber` | `54` | Taxonomy, authority tier, ICN type status, coordinates, quarantine flags, EPA ecoregion, exsiccatae dedup, calibration, and Step 02 QC. |
| **`taxon_synonyms`** | `raw_name_lower` | `4` | Dynamic genus/basionym synonym lookup table. |
| **`taxon_backbone_profiles`** | `species_standardized` | `22` | Accepted authorship, basionyms, homotypic/heterotypic synonym JSONs, BHL protologue URLs, TDWG ranges, NatureServe ranks, and NWPL scores. |
| **`natureserve_subnational_ranges`** | `(species_standardized, country_code, subnation_code)` | `7` | Subnational `S`-ranks and native/exotic flags. |
| **`usda_county_ranges`** | `(canonical_packera, state_norm, county_norm)` | `8` | County-level reference ranges and FIPS codes. |
| **`plant_individuals`** | `(catalogNumber, plant_individual_id)` | `26` | Ramet centroids, stem height (`px/mm/cm`), bend flag, petioles, root habit metrics, and axil wool descriptors. |
| **`extracted_leaves`** | `(catalogNumber, plant_individual_id, leaf_id)` | `83` | Outline geometry, calibrated dimensions, `s_dev` developmental zone, quality flags, 120-vertex contours, vestiture, and photometry. |
| **`leaf_partial_vestiture`** | `(catalogNumber, plant_individual_id, partial_id)` | `13` | Read-only partial-leaf vestiture metrics pooled in Step 03. |
| **`voucher_reproductive_phenology`** | `(catalogNumber, plant_individual_id)` | `27` | Capitulum/floral counts, calibrated involucre dimensions, anthesis staging, phyllary melanism, and inflorescence geometry. |
| **`micro_organ_images`** | `micro_image_id` | `v2` | Linked calibrated dissecting-scope micrographs (`perigynium`, `sorus`, `cupule`, `trichome`, `cone`, `achene`) bound to parent `catalogNumber`. |
| **`bench_measurements`** | `(catalogNumber, trait_name)` | `v2` | Calibrated tabular bench traits imported into Step 04 multi-block MFA. |
| **`curatorial_actions_ledger`** | `action_id` | `v2` | ORCID-signed curatorial approvals, reassignments, and instant Undo history written by Plantmatics Studio. |
| **`environmental_cache`** (+ `environmental_rtree`) | `lat_lon_key` | `114` | Uncertainty gates, `SSURGO`, `SOLUS100`, `SoilGrids 2.0`, `3DEP`/`FABDEM`, `SGMC`/`DS-425`/`Macrostrat`, `CHELSA`, `DS-801`, `NWI`, and EPA L4. |
| **`genomic_samples`** | `genetic_sample_id` | `40` | Voucher linkage tiers, platform metadata, read/HDplot QC, inferred cytotypes, and organellar matches. |
| **`cytological_records`** | `cytology_id` | `28` | Direct cytovoucher (`C1`/`C2`) and literature (`C3`/`C4`) chromosome counts, base `x`, C-values, and breeding systems. |
| **`taxon_cytology_summary`** | `species_standardized` | `12` | Modal `2n`, reported cytotypes, dysploidy, and odd-ploidy/apomixis indicators. |
| **`historical_infraspecific_concepts`** + **`voucher_historical_concepts`** | `concept_id` / `(catalogNumber, concept_id)` | `23` / `14` | Stage 6B infraspecific variety, subspecies, and heterotypic basionym registry and per-voucher links. |

</details>

<details>
<summary><b>Tier B Run-Scoped Tables (`runs/&lt;RUN_ID&gt;/`): 8 Run-Isolated Statistical &amp; Synthesis Tables + <code>v_integrative_triage_master</code> (`576` Cols)</b></summary>

| Table | Primary Key | Cols | Populated By |
| :--- | :--- | :---: | :--- |
| **`pipeline_runs`** | `run_id` | `8` | Run metadata, timestamps, git SHA, focal taxon, and mode flags. |
| **`run_active_cohort`** | `(run_id, catalogNumber, plant_individual_id)` | `14` | Active authority weights, spatial weights, and inbound reassignment links. |
| **`leaf_efa_harmonics`** | `(run_id, catalogNumber, plant_individual_id, leaf_id)` | `211` | Upright phase-unwound `A1..24`/`B1..24`/`C1..24`/`D1..24`, `PC1..15`, `ECT_PC1..8`, asymmetry, and sheet organ metrics. |
| **`otu_morphometrics`** | `(run_id, catalogNumber, plant_individual_id)` | `254` | OTU medians, ontogeny reaction norms, Stream A/B morphometrics, GMM/Student-$t$, OOF HGB + CDA posteriors, prior-free BFs, and conformal OSR. |
| **`spatial_rf_predictions`** | `(run_id, catalogNumber, plant_individual_id)` | `74` | Dual-Stream ecotypes, Potts-MRF states, 5D/6D hypervolumes, Spatial Block-CV RF, `bio1..19`, circular Hopkins residuals, and type niche Z-scores. |
| **`genetic_lineage_assignments`** | `(run_id, genetic_sample_id)` | `35` | LORO DAPC, `sNMF`, `triangulaR`, `Dsuite`/`SNPs2CF`, Stream A/B contig-split `gdi`, public backbone concordance, and `MLPE`/`MSR`. |
| **`curation_triage`** | `(run_id, catalogNumber, plant_individual_id)` | `53` | Reliability simplex weights, 5-stage taxonomic status calls, hybrid/cryptic cohesion flags, 4-tier DNA propagation, and empirical cytology calls. |
| **`taxon_complexes`** | `(run_id, species_standardized)` | `24` | Leiden and Ward.D2 taxon-complex assignments, silhouette widths, and pairwise multimodal affinities. |
| **`v_integrative_triage_master`** | SQL View (`576` cols) | `576` | Unified view queried via indexed `run_id` CTE pushdown (`build_run_scoped_master_view_sql()` / `fetch_run_scoped_master_view_rows()`). |

</details>

---

## Canonical 300-DPI PNG Figure Suite

Every publication plate exports strictly as a **300-DPI `.png` raster** (`0` `.pdf` outputs) using a colorblind-safe 24-hue Okabe-Ito and Paul Tol palette (`24 x 5 = 120` marker combinations), high-N density backdrops with `50%` core contours, ICN rank-aware italicization with flush nothospecies signs, double-ringed homotypic versus heterotypic type symbols, and terrestrial-masked Equal-Area cartography:

| Canonical PNG Filename | Stage | Contents |
| :--- | :---: | :--- |
| `fig01_cohort_biogeography_and_authority.png` | **01** | Centroid-quarantined occurrence hex map, 7-tier authority bars, top EPA/biome regions, and collection timeline |
| `fig02a` / `fig02b` / `fig02c` | **02** | Leaf/ECT exemplar montage (`20th/50th/80th` quantiles), calibration & phenophase QC, and multi-organ anatomy |
| `fig03a` / `fig03b` / `fig03c` | **03** | Upright EFA morphospace with empirical silhouettes, radial ECT medoids, and acropetal ontogeny norms |
| `fig04a` / `fig04b` / `fig04c` / `fig04d` | **04** | Multivariate allometry audit, GMM + CDA + OSR tails, batch/ecoregion audit, and OOF confusion + block signal |
| `fig05a` / `fig05b` / `fig05c` / `fig05d` | **05** | Spatial RF importance & 5D niche overlap, circular Hopkins phenology, ensemble SDMs + Boyce, and geochemistry/substrate |
| `fig06a` / `fig06b` / `fig06c` | **06** | Adaptive 4-tier PCoA & trees, reticulation/`triangulaR`/`gdi` landscape, and paralog/cophylogeny/cytology audit |
| `fig07a` / `fig07b` / `fig07c` | **07** | 5-stage synthesis morphospace & contact map, Leiden/Ward taxon-complex network, and herbarium curation flows |
| `Figure_Lineage_Diagnosability_*.png` + `Figure_Infraspecific_Resurrection_*.png` | **Stage 6A/6B** | Rank-stratified conformal diagnosability, pure-morphology key traits, and historical infraspecific resurrection |
| `Figure_Orphan_and_Swarm_Discovery.png` + `Figure_Novel_Taxa_Consensus_Evaluation.png` + `Figure_Monograph_Eastern_NA_Synthesis.png` | **Phase C** | Orphaned endemic & hybrid-swarm demes, zero-drop 5-stream novel taxa consensus, and genus monograph richness synthesis |
| `fig_audit_01` to `fig_audit_04.png` | **Audit** | 4-Gate Morphological Trait Validity Audit (`ICC`, nuisance $\eta^2$, GPU perturbation `CCC`, positive controls) |
