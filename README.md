# Plantmatics: Automated Vegetative Phenotyping and Integrative Species Delimitation Pipeline for North American *Packera*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![R 4.3+](https://img.shields.io/badge/R-4.3%2B-276DC3.svg)](https://www.r-project.org/)
[![Vision: LeafMachine3 ONNX](https://img.shields.io/badge/Vision-LeafMachine3_ONNX-2E7D32.svg)](https://github.com/Gene-Weaver/LeafMachine3)
[![SQLite Schema: 20261127](https://img.shields.io/badge/SQLite_WAL-20261127-003B57.svg)](docs/DATA_DICTIONARY.md)

**Principal Investigator:** J. Brandon Fuller (Department of Biology, University of North Carolina at Chapel Hill)
**Faculty Advisor:** Dr. Alan S. Weakley (Director, University of North Carolina Herbarium [NCU])
**Repository:** https://github.com/Plantatsrophe/Plantmatics
**Documentation Suite:** [`docs/TAXONOMIC_SOP.md`](docs/TAXONOMIC_SOP.md) (`UNC-BOT-SOP-2026-04-REV5`) · [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md) · [`docs/ENVIRONMENTAL_DATA_SOURCES.md`](docs/ENVIRONMENTAL_DATA_SOURCES.md) · [`CONTRIBUTING.md`](CONTRIBUTING.md) · [`CHANGELOG.md`](CHANGELOG.md)

## Overview and Scientific Motivation

Species boundaries in North American *Packera* Á. Löve & D. Löve (Asteraceae: Senecioneae) are notoriously difficult to resolve from herbarium labels alone. Across the ***Packera dubia* (Spreng.) Trock & Mabb. complex** and its eastern and continental congeners, individual plants undergo strong developmental heteroblasty from petiolate basal rosette leaves to sessile cauline stem leaves, whereas frequent polyploidy ($2n = 44, 46, 88$; Kowal 1975) and interspecific hybridization blur vegetative boundaries in contact zones. Many taxa also specialize on narrow edaphic islands such as granitic flatrocks and diabase glades, whereas closely related lineages inhabit serpentine barrens or deep coastal plain sands. Because public herbarium aggregators mix specialist determinations with unverified folder labels and split duplicate gatherings (exsiccatae) under conflicting names, naive statistical pooling across raw specimen labels obscures real evolutionary lineages.

I built this seven-stage Python and R pipeline at the University of North Carolina Herbarium (NCU) to test species boundaries across North American *Packera* under the Unified Species Concept (de Queiroz 2007) through Integration by Congruence (Padial et al. 2010). I stratify determiners by taxonomic authority and pin verified nomenclatural type specimens as morphological and *locus classicus* ecological baselines, whereas I route my own working determinations (`J. Brandon Fuller`) to `Tier_1b_Author_Hypothesis` (`0.75` discovery weight) alongside multi-modal (`G = 1..3`) within-taxon sub-anchors and spatially non-redundant regional `Tier_2_Silver` herbaria so specialist concepts remain genuinely falsifiable rather than circularly locked.

At first glance, computer vision segmentation on pressed sheets, fine-grain rhizosphere niche modeling, and nextRAD variant calling look like separate research problems. That separation breaks down in practice because each analytical workflow isolates homologous biological signal from archival noise before testing lineage divergence independently. Step 02 extracts calibrated leaf masks with 31-keypoint anatomical pose skeletons alongside $32 \times 360$ polar Euler Characteristic Transform (ECT) descriptors and optical capitulum phenophases through a read-only [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3) ONNX adapter. Steps 03 to 07 then evaluate independent morphometric geometry alongside $0\text{ to }15\text{ cm}$ rhizosphere niche and Hopkins flowering models plus standalone phylogenomic dosage and coalescent delimitation before Step 07 combines those streams into reproducible taxonomic revision reports with 300-DPI PNG plates and an offline curatorial triage dashboard.

## Seven-Stage Pipeline Architecture

### Two-Tier Transactional Storage (`data/plantmatics.sqlite`)

All Python and R stages transact against a central SQLite Write-Ahead Logging (WAL) database (`PLANTMATICS_SCHEMA_USER_VERSION = 20261127`, aliased as `PACKERA_SCHEMA_USER_VERSION`; full column-level contracts appear in [`docs/DATA_DICTIONARY.md`](docs/DATA_DICTIONARY.md)) paired with atomic CSV snapshots. Both Python (`scripts/core/db.py`) and R (`scripts/core/db_utils.R`) perform automatic zero-loss atomic rename migration from legacy `data/packera_pipeline.sqlite` (including `-wal` and `-shm` sidecars) on first access, and accept `PLANTMATICS_DB_PATH`, `PLANTMATICS_RUN_DIR`, `PLANTMATICS_GENOMICS_DIR`, `PLANTMATICS_CYTOLOGY_DIR`, plus `PLANTMATICS_TAXONOMY_DIR` overrides alongside `PACKERA_*` fallbacks:

1. **Tier A Shared Canonical Store (`data/`):** Stores invariant Step 01 and Step 02 specimen records (`46`-column `vouchers` carrying `is_sensitive_locality` paired with five taxonomic concept clarity fields `typified_basionym`, `verbatim_taxon_concept`, `concept_synonymy_status`, `identification_year`, and `is_open_or_hybrid_concept`, alongside `taxon_synonyms`) alongside flat `data/taxonomy/` Catalogue of Life WCVP `2232` plus BHL API v3 and NatureServe Explorer backbones (`taxon_backbone_profiles` paired with `natureserve_subnational_ranges`), `db_schema_step02_rebuild.py` `20/67/19` canonical Step 02 cores extended to `26`-column `plant_individuals`, `83`-column `extracted_leaves`, and `27`-column `voucher_reproductive_phenology` (while stripping obsolete `CHECK` constraints cleanly and keeping `vouchers.qc_status` as the sole `CHECK`), full-sheet WebP scans (`data/raw_vouchers/`), binary masks (`data/masks/`), 120-vertex tip-up contours (`data/contours/`), $32 \times 360$ ECT arrays (`data/ect/`), `100`-column spatially indexed environmental plus CHELSA v2.1 primary and SoilGrids `2.0` `0 to 15 cm` plus USGS `DS-801` geochemical and USFWS NWI wetland extractions (`environmental_cache` and `environmental_rtree`), flat `data/cytology/` chromosome count and C-value registries (`cytological_records` paired with `taxon_cytology_summary`), plus voucher-linked genetic sample metadata and QC (`genomic_samples`, which stores `public_plastome_match` paired with `public_its_match` and `waxy_lineage_match`).
2. **Tier B Run-Scoped Analysis Store (`runs/<RUN_ID>/` and `runs/latest`):** Registers every run in `pipeline_runs`, snapshots the active specimen cohort in `run_active_cohort`, links shared Tier A imagery without duplicating gigabytes on disk, and isolates all Step 03 to 07 statistical tables (`211`-column `leaf_efa_harmonics`, `240`-column `otu_morphometrics`, `66`-column `spatial_rf_predictions`, `31`-column `genetic_lineage_assignments`, `49`-column `curation_triage`, and `24`-column `taxon_complexes`) paired with raster suitability surfaces alongside revision reports and 300-DPI PNG figures inside `runs/<RUN_ID>/`. The relational view `v_integrative_triage_master` exposes all `533` integrative columns keyed on `(run_id, catalogNumber, plant_individual_id)` across all seven stages while projecting `COALESCE(ct.delta_doy_resid, srf.hopkins_adjusted_doy_resid) AS delta_doy_resid` alongside `geno_*` sample aliases and `taxon_backbone_profiles` fields.

```mermaid
flowchart TD
    DB[("Central SQLite WAL Store (data/plantmatics.sqlite)\nTier A: vouchers · taxon_backbone_profiles · natureserve_subnational_ranges · plant_individuals · extracted_leaves · environmental_cache · genomic_samples · cytological_records · taxon_cytology_summary\nTier B: pipeline_runs · run_active_cohort · leaf_efa_harmonics · otu_morphometrics · spatial_rf_predictions · genetic_lineage_assignments · curation_triage · taxon_complexes\nMaster View: v_integrative_triage_master (Schema 20261127, 533 cols)")]

    S1["Step 01: Specimen Harvesting, SERNEC/Symbiota Intake & Authority Stratification\n(01_voucher_harvester.py · download_taxonomic_backbone.py · harvester.py · taxonomy_authority.py · step01_herbarium_sheet_gate.py · step01_sernec_dwca_intake.py · step01_concept_authority_utils.py · step01_biogeography_utils.py)"] -->|"Atomic UPSERT + WebP Scans"| DB
    S1 --> S2["Step 02: Native LeafMachine3 Execution, Quality Floor, Botanical Extractors & Audit\n(02_segment_and_extract.py · step02_lm3_native_runner.py · step02_lm3_db_parceler.py · step02_botanical_extractors.py · step02_conservative_quality_gate.py · step02_vestiture_resolution_gate.py · step02_geodesic_plant_height.py · audit_morphological_traits.py)"]
    S2 -->|"Per-Voucher Transaction + 120-pt Contours + 32x360 ECT"| DB
    S2 --> E0["Environmental, Topoclimatic, Geochemical & Wetland Cache\n(download_environmental_layers.py · env_climate_soil_utils.py · env_sgmc_3dep_utils.py · repair_environmental_cache.py · download_geochem_wetland_layers.py: CHELSA v2.1 · SoilGrids · SOLUS100 · SGMC · 3DEP · DS-801 · NWI)"]
    S2 --> S3["Step 03: Homologized EFA (>=99% Power), ECT_PC1..8 SVD & Multi-Organ Aggregation\n(03_fourier_extractor.R · step03_config_scale_utils.R · step03_ect_traits_utils.R · step03_multiorgan_export_utils.R · dissected_leaf_utils.R · step03_figures.R · step03c_ontogeny_figures.R)"]
    S3 -->|"leaf_efa_harmonics"| DB
    S3 --> S4["Step 04: RRPP Allometry, 7-Block MFA, HGB+FriedmanRDA, Student-t ECM, Deme CDA & OSR\n(04_gmm_morphotools.R · step04_batch_quarantine_utils.R · step04_hgb_student_t_bridge.py · step04_student_t_gmm.py · authority_weighting_utils.R · plasticity_mitigation_utils.R · step04_figures.R · step04d_diagnostic_figures.R)"]
    S4 -->|"otu_morphometrics"| S7
    S2 --> S5["Step 05: Independent FAMD+mclust Ecotypes, 5D Hypervolumes, Basionym Controls, Hopkins M0..M4 & Per-Ecotype SDMs\n(05_multimodal_spatial_rf.R · step05_famd_ecotype_utils.R · step05_hypervolume_niche_utils.R · step05_habitat_text_utils.R · step05_mst_disjunction_utils.R · step05_ecotype_sdm_utils.R · step05_sdm_maxent.R · step05d_substrate_figures.R)"]
    E0 --> S5
    S5 -->|"spatial_rf_predictions"| S7
    G0["Relational Genomics Dir (data/genomics/, 7 Subdirs)\n(snpsaurus_nextrad VCF/RAxML/PHYLIP · nextrad_raw_reads · public_packera_* Dryad/NCBI/ENA tax_tree/ParaLoss-1272/BOLD Refs)"] --> S6["Step 06: Dynamic 4-Tier Phylogenomics, Rogue-Sequence QC, Open-Set Rejection & Coalescent Delimitation\n(download_public_packera_sequences.py · step06_public_cohort_ingestor.py · 06_ingest_genetic_data.py · 06_genomic_phylogenomics.R · step06_rogue_sequence_qc.R · step06_dynamic_tier_engine.R)"]
    S1 -->|"vouchers (Tier A linkage only)"| S6
    S6 -->|"genomic_samples · genetic_lineage_assignments"| S7
    C0["Flat Cytology Dir (data/cytology/)\n(download_public_cytology.py: CCDB · ICNA · FNA Vol. 20 · Herbarium Labels)"] -->|"cytological_records · taxon_cytology_summary"| DB
    DB -->|"taxon_cytology_summary (EB ploidy priors)"| S6
    DB -->|"v_integrative_triage_master"| S7["Step 07: 5-Stage Integrative Synthesis, Spatial Outlier Quarantine, Genomic Propagation & Stage 06 Diagnosability\n(07_triage_dashboard_synthesis.R · step07_spatial_outlier_utils.R · step07_morph_diagnosability_utils.R · step07_lineage_diagnosability.R · taxon_complex_discovery_utils.R · step07_figures.R · step07c_curation_figures.R)"]
    S7 -->|"curation_triage · taxon_complexes · Reports · HTML Dashboard"| DB
```

### Stage-by-Stage Summary

| Step | Primary Entrypoints | Core Inputs | Primary Outputs | Scientific Function |
| :---: | :--- | :--- | :--- | :--- |
| **01** | `scripts/data_prep/01_voucher_harvester.py`<br>`scripts/data_prep/download_taxonomic_backbone.py`<br>`scripts/vision/step01_figures.py`<br>`scripts/core/harvester.py`<br>`scripts/core/taxonomy_authority.py`<br>`scripts/core/epa_ecoregions.py`<br>`scripts/core/usda_plants_ranges.py`<br>`scripts/core/coord_hygiene_utils.py`<br>`scripts/core/step01_*.py` | GBIF `StillImage` & iDigBio & SERNEC DwC-A APIs, CoL WCVP `2232`, BHL API v3, NatureServe Explorer, EPA/CEC Level III Ecoregions, USDA PLANTS county ranges | `vouchers` (`46` columns with `is_sensitive_locality` plus 5 concept/basionym fields), `taxon_synonyms`, `taxon_backbone_profiles`, `natureserve_subnational_ranges`, `curated_vouchers.csv`, `data/raw_vouchers/*.webp`, `data/taxonomy/*.csv`, `fig01` | Dynamic genus-wide (`TaxaConfig.target_genus` / `TaxaConfig.target_family`) or targeted *Packera* harvesting with two-pass country quota pagination, `step01_sernec_dwca_intake.py` `is_sensitive_locality` conservation redaction checks, `step01_herbarium_sheet_gate.py` sheet-versus-field screening, `step01_novel_query_utils.py` candidate matching, `hasCoordinate=False` cis-Mississippi rescue, unconditional type rescue, indumentum-safe `8 x 8` tile-p90 Laplacian sharpness screening (`check_sharpness: true`), CoL/BHL/NatureServe nomenclature, pre-lumping concept tracking, core `Tier_1_Gold` vs. Silver stratification paired with segregate recency caps, ecoregion-bounded transcontinental filtering, herbarium-rooftop plus county-centroid coordinate quarantine, and 300-DPI `fig01` (`--output-plot`) |
| **02** | `scripts/pipeline/02_segment_and_extract.py`<br>`scripts/vision/step02_lm3_native_runner.py`<br>`scripts/vision/step02_lm3_asset_utils.py`<br>`scripts/vision/step02_lm3_db_parceler.py`<br>`scripts/vision/step02_packera_organismal_readout.py`<br>`scripts/vision/step02_botanical_extractors.py`<br>`scripts/vision/step02_conservative_quality_gate.py`<br>`scripts/vision/step02_vestiture_resolution_gate.py`<br>`scripts/vision/step02_geodesic_plant_height.py`<br>`scripts/vision/step02_lm3_petiole_reconcile.py`<br>`scripts/vision/step02_nested_sublobe_guard.py`<br>`scripts/vision/organ_crown_metrics.py`<br>`scripts/vision/capitulum_phenology_classifier.py`<br>`scripts/vision/rescore_step02_qc_and_zones.py`<br>`scripts/vision/audit_morphological_traits.py`<br>`scripts/vision/step02_figures.py` + `step02_fig_plate02c.py` | `curated_vouchers.csv`, `raw_vouchers/*.webp`, LeafMachine3 ONNX models (vanilla or *Packera*-adapted drop-in checkpoints) | `plant_individuals` (`26` cols), `extracted_leaves` (`83` cols), `voucher_reproductive_phenology` (`27` cols), `extracted_leaf_manifest.csv`, `fig02a`, `fig02b`, `fig02c`, `outputs/trait_validity_audit/` (`fig_audit_01` to `fig_audit_04`), `lm3_assets/`, `ect_overlays/`, `lm3_sheet_overlays/` | Direct untouched `leafmachine3.machine3` execution paired with read-only SQLite/mask/`.h5` ECT parceling (`step02_lm3_db_parceler.py`, `step02_lm3_petiole_reconcile.py`), `< 12%` archival artifact eviction, uniform `ConservativeQualityFloor` and `step02_vestiture_resolution_gate.py` resolution screening (`10` `vest_*` surface vestiture indices), Tier-2 sinus/lobe geometry, root-crown and corymb architecture alongside phyllary melanism (`phyllary_tip_melanism_l`, `phyllary_tip_melanism_a`, `phyllary_glcm_contrast`) after retiring pressed-petal sizing and `has_ray` discoid inference, geodesic plant height tracing (`step02_geodesic_plant_height.py`), deterministic nested sub-lobe duplicate suppression (`step02_nested_sublobe_guard.py`), `specimen_mask`-isolated 7-key CIELAB photometry plus abaxial quarantine, sibling-occluded rosette petiole rescue, shape-free Two-Expert shoot coordinate `s_dev`, upward stem-bleed and `< 6.0 mm` bractlet guards, CPU rescoring (`rescore_step02_qc_and_zones.py`), 4-gate Morphological Trait Validity Audit, and `fig02a` through `fig02c` |
| **03** | `scripts/morphometrics/03_fourier_extractor.R`<br>`scripts/morphometrics/step03_config_scale_utils.R`<br>`scripts/morphometrics/step03_phase_and_ect_utils.R`<br>`scripts/morphometrics/step03_ect_traits_utils.R`<br>`scripts/morphometrics/step03_multiorgan_export_utils.R`<br>`scripts/morphometrics/dissected_leaf_utils.R`<br>`scripts/morphometrics/dissect_ontogeny_reaction_norm.R`<br>`scripts/morphometrics/fourier_parallel_utils.R`<br>`scripts/figures/step03_figures.R`<br>`scripts/figures/step03c_ontogeny_figures.R` | SQLite `contour_xy_json`, `data/ect/*_ect.npy`, `extracted_leaf_manifest.csv`, `plant_individuals`, `voucher_reproductive_phenology` | `leaf_efa_harmonics` (`211` cols), `leaf_efa_harmonics.csv`, `leaf_efa_harmonics_individual.csv`, `fig03a`, `fig03b`, `fig03c` | R-side LM3 clump and boundary QC (`evaluate_step03_lm3_efa_qc`), `tick_lattice_unboxed` and `is_calibrated_mm` physical-unit gating, vertex-1-preserving CW contour ordering paired with upright-locked phase-unwound `Momocs::efourier` (`step03_phase_and_ect_utils.R`, direct $H_{\text{opt}} \in [6, 24]$ calibration at $\ge 99\%$ power), raw leaf-level `B_n, C_n` vs. symmetric `A_n, D_n` OTU harmonics, zone-stratified `Basal_` vs. `Cauline_` MCD outlier screening (`>= 25` leaves per zone), `efa_qc_pass`-gated cauline track summaries, smooth unified $[-1, 1]$ $32 \times 360$ ECT SVD (`ECT_PC1..8` sign-locked to `-solidity`, admitting multi-island `non_jordan_mask` basal anchors with pure Gold-priority `min_gold_pure = 15` / fallback cap `5` baselines), DPI-free `log_centsize_mm` alongside `step03_multiorgan_export_utils.R` calibrated Tier-2 sheet-organ and vestiture medians, empirical-variance MoM/REML span-gated (`n >= 3, span >= 0.30`) `BLUP` ontogenetic reaction norms, zero-basal `Cauline_Only_Fallback` passive routing, `bbox`-backed `<= 35 mm` sheet consolidation, and `fig03a` through `fig03c` |
| **04** | `scripts/morphometrics/04_gmm_morphotools.R`<br>`scripts/morphometrics/step04_allometry_merger_utils.R`<br>`scripts/morphometrics/step04_trait_projection_utils.R`<br>`scripts/morphometrics/step04_batch_quarantine_utils.R`<br>`scripts/morphometrics/step04_conformal_osr_utils.R`<br>`scripts/morphometrics/step04_student_t_weights_utils.R`<br>`scripts/morphometrics/step04_hgb_student_t_bridge.py`<br>`scripts/morphometrics/step04_student_t_gmm.py`<br>`scripts/morphometrics/gmm_icl_bootstrap_utils.R`<br>`scripts/morphometrics/authority_weighting_utils.R`<br>`scripts/morphometrics/plasticity_mitigation_utils.R`<br>`scripts/figures/step04_figures.R`<br>`scripts/figures/step04d_diagnostic_figures.R` | `leaf_efa_harmonics`, `curated_vouchers.csv`, `voucher_reproductive_metrics.csv` | `otu_morphometrics` (`240` cols), `morphometric_flags.csv`, `morph_cv_loio_benchmark.csv`, `allometry_pairwise_trajectories.csv`, `gmm_bayes_factors_summary.csv`, `fig04a`, `fig04b`, `fig04c`, `fig04d` | Pure Gold-priority active baselines (`min_gold_pure = 15`; Silver/Promoted Bronze cap `5` fallback strictly when `N_type+gold < 15`), Fisher-consistent soft Student-$t$ anchor weights (`step04_student_t_weights_utils.R`), `institutionCode` batch quarantine (`step04_batch_quarantine_utils.R`, reporting pre-quarantine traits on `fig04c`), regularized iterative PCA imputation paired with Escofier-Pagès-scaled 7-block Multiple Factor Analysis (`MFA`), strictly OOF `HistGradientBoostingClassifier` + shrinkage CDA unified ensemble with decoupled 5-fold narrow-endemic CV plus fold-internal EB visual centering and empirical FPR `<= 0.05` OAS `FriedmanRDA` alerts (`step04_hgb_student_t_bridge.py`, `morph_cv_loio_benchmark.csv`), exact ECM Multivariate Student-$t$ consensus (`step04_student_t_gmm.py`), homogeneous-slope anthesis-referenced phenophase adjustment, marginal within-taxon `RRPP` allometry + `RRPP::pairwise(..., test.type = "var")` disparity, uncalibrated `*_mm` masking, separated `gmm_cols` vs. `cda_cols` (`AR_inv`, `involucre_width_mm`, and `radiate_head_fraction` excluded), shared-subspace projection, Mondrian conformal non-SVD OSR (`step04_conformal_osr_utils.R`), Kish-$N_{\text{eff}}$ Bayes factors, nested-covariance `max(Delta_ICL[K >= 2])` + Hennig ridgeline merging, equalized deme CDA with sympatric Gold Bayes factors, centroid-quarantined EPA MANOVA, and `fig04a` through `fig04d` |
| **05** | `scripts/data_prep/download_environmental_layers.py`<br>`scripts/data_prep/env_climate_soil_utils.py`<br>`scripts/data_prep/env_sgmc_3dep_utils.py`<br>`scripts/data_prep/repair_environmental_cache.py`<br>`scripts/data_prep/download_geochem_wetland_layers.py`<br>`scripts/analysis/05_multimodal_spatial_rf.R`<br>`scripts/analysis/step05_*.R`<br>`scripts/analysis/edaphic_*.R`<br>`scripts/figures/step05_figures.R`<br>`scripts/figures/step05_sdm_figures.R`<br>`scripts/figures/step05d_substrate_figures.R` | `curated_vouchers.csv`, `voucher_phenological_states.csv` (or SQLite `voucher_reproductive_phenology`), CHELSA v2.1 (`1 km` primary), WorldClim v2.1, SoilGrids `2.0` (`0 to 15 cm`), SOLUS100 (`19` COGs), SSURGO, 3DEP (`30 m` + `500 m`), SGMC, USGS `DS-801`, NWI, NWPL *(100% morphometric- and genomic-independent)* | `spatial_rf_predictions` (`66` cols), `multimodal_conflict_flags.csv`, `ssurgo_edaphic_validation.csv`, `hopkins_circular_model_selection.csv`, `environmental_outlier_quarantine_audit.csv`, `habitat_text_corroboration_summary.csv`, `isolation_by_environment_summary.csv`, `geographic_disjunction_summary.csv`, `variance_partitioning_summary.csv`, `sdm_*.tif`, `fig05a`, `fig05b`, `fig05c`, `fig05d` | CHELSA v2.1 primary topoclimate (`climate_source`) with WorldClim fallback, SoilGrids `2.0` `0 to 15 cm`, SSURGO-primary bedrock coalescence, `<= 1000 m` micro-topography and `wetland_seepage_index` gate paired with `topo_tri_500m` and `topo_elev_range_500m`, 10-column `AZONAL_POINT_MASS_EXEMPT_COLS` point-mass exemption, mixed-data `FAMD + mclust` ecotype discovery (`n >= 8` rare azonal floor in `step05_famd_ecotype_utils.R`), Barve `M` real-raster background sampling, native R 5D/6D hypervolumes + Mammola & Cardoso beta decomposition (`step05_hypervolume_niche_utils.R`), zero-leakage Darwin Core `habitat_text_class` corroboration (`step05_habitat_text_utils.R`), narrow-endemic within-range spatial CV alongside Foliar IBE in `K >= 2` cohorts, Zahn-MST disjunction auditing (`step05_mst_disjunction_utils.R`), basionym-anchored homotypic *locus classicus* controls, anthesis-dominance weighted (`anthesis_dominance_weight`) circular von Mises Hopkins `M0..M4`, `~3 km` per-ecotype SDMs (`step05_ecotype_sdm_utils.R`), and `fig05a` through `fig05d` |
| **06** | `scripts/data_prep/remap_nextrad_and_organellar.py`<br>`scripts/data_prep/download_public_packera_sequences.py`<br>`scripts/data_prep/06_ingest_genetic_data.py`<br>`scripts/data_prep/step06_*.py`<br>`scripts/data_prep/organellar_cytonuclear_utils.py`<br>`scripts/data_prep/skim_offtarget_organellar.py`<br>`scripts/analysis/06_genomic_phylogenomics.R`<br>`scripts/analysis/step06_quartet_backbone_utils.R`<br>`scripts/analysis/step06_ld_and_triangulaR_utils.R`<br>`scripts/analysis/step06_*.R`<br>`scripts/analysis/step06_coalescent_*.py`<br>`scripts/figures/step06_figures.R`<br>`scripts/figures/step06_tier_figures.R`<br>`scripts/figures/step06c_figures.R` | Relational `data/genomics/` VCF (incl. `packera_outgroup_remapped.vcf.gz`), RAxML tree, PHYLIP/NEXUS invariant alignments, `polyRAD` dosages, staged `public_packera_*` references, `vouchers`, optional Tier A `taxon_cytology_summary` priors *(100% morphometric- and SDM-independent; auto-steps down when `--genomic-tier auto` runs)* | `genomic_samples` (`40` cols), `genetic_lineage_assignments` (`31` cols), `genomic_tier_manifest.json`, `outputs/genomics/*.csv`, `locus_weights.tsv`, `admixture_k_model_selection.csv`, `substitution_model_selection.csv`, `mmrr_model_selection.csv`, `public_backbone_concordance.csv`, `public_organellar_placement.csv`, `public_genbank_rogue_audit.csv`, `fig06a`, `fig06b`, `fig06c` | Dynamic 4-tier Step 06 engine (`Tier_1_NextRAD_PopGen` through `Tier_4_Cytology_Gap`), outgroup-remapped `minimap2`/`bcftools` VCF recovery (`EREHIENCS1M/P`) and `MAFFT` organellar MSAs, Tier-2 multi-gene-tree `qCF` + `ASTRAL-Pro3` (`step06_quartet_backbone_utils.R`), public tree MAD rogue-tip and 11-mer GenBank FASTA quarantine (`step06_rogue_sequence_qc.R`), HDplot-before-ploidy screening with small-n per-species paralog guard plus `0.65` `ParaLoss-1272` polyploid rescue, read-bias/overdispersion Beta-Binomial cytotypes paired with strictly unsupervised `IteratePopStruct` SVD `polyRAD` dosages, 1-SNP/contig LD thinning + biological replicate collapsing + honest LORO-CV class audit (`step06_ld_and_triangulaR_utils.R`), leak-free Gower LORO-CV `DAPC` with open-set novelty rejection (`Open_Set_Novel_Lineage`), `triangulaR`-thresholded 7-model `AICc` + BH-LRT $(h, Q_{12})$ hybrid classes, external `Dsuite Dtrios + Fbranch` alongside signed $f_{dM}$ and continuous-dosage 16-quartet `SNPs2CF`, 4-state IUPAC `+G4`/`+ASC` coalescent models with `bpp` MSCi guide trees + `hhsd` and single-individual/polyploid `gdi` guards, `vegan::rda()` + dbMEM partial RDA alongside honest `MMRR`/`FEEMS`, and `fig06a` through `fig06c` |
| **07** | `scripts/data_prep/download_public_cytology.py`<br>`scripts/analysis/07_triage_dashboard_synthesis.R`<br>`scripts/analysis/step07_*.R`<br>`scripts/analysis/edaphic_geochem_wetland_utils.R`<br>`scripts/analysis/genomic_triage_utils.R`<br>`scripts/analysis/taxon_complex_discovery_utils.R`<br>`scripts/figures/step07_figures.R`<br>`scripts/figures/step07a_montage_utils.R`<br>`scripts/figures/step07b_network_figures.R`<br>`scripts/figures/step07c_curation_figures.R`<br>`scripts/figures/step07_diagnosability_figures.R` | `v_integrative_triage_master` (`533` cols joining Steps 01 to 06, `taxon_backbone_profiles`, `cytological_records`, `taxon_cytology_summary`) | `curation_triage` (`49` cols), `taxon_complexes` (`24` cols), `triage_queue.csv`, `genomic_field_triage.csv`, `cytotype_concordance_summary.csv`, `empirical_taxon_complexes.csv`, `candidate_lineage_diagnosability.csv`, `dichotomous_key_character_table.csv`, `Figure_Lineage_Diagnosability_<Focal_Taxon>.png`, `Triage_Dashboard_Interactive.html`, `fig07a`, `fig07b`, `fig07c` | Active-anthesis (`>= 0.20`) LOO circular phenology paired with OOF $\kappa$ and 4-stream simplex weights, species-adaptive `5xIQR` / `5xMAD` + Reverse Jackknife spatial outlier quarantine (`step07_spatial_outlier_utils.R`), heteroscedastic Friedman shrinkage and multi-organ spatial-block CV diagnosability (`step07_morph_diagnosability_utils.R`), interactive novel query routing (`step07_novel_query_utils.R`), 5-stage decision matrix with Rule A homotypic/heterotypic guards paired with Rule B sympatric Gold Bayes factors and continuous vestiture evidence, Stage 3 `allochronic_bimodality_delta_bic > 2.0`, dual basionym and open/hybrid guards, hydro-edaphic concordance + `C1..C4` cytotypes, 4-tier genomic propagation, 3- or 4-stream Leiden/Ward.D2 delimitation, Stage 06 Joint Sector x Ecotype `>= 85%` overlap deduplication and `Ecotype_Pending_Genomics` classification (`step07_lineage_diagnosability.R`), HTML dashboard, and `fig07a` through `fig07c` |

### Optional *Packera* `LeafMachine3` Drop-In Fine-Tuning and Dissected-Leaf Hardening

Generic `LeafMachine3` ONNX models perform reliably across broad entire-leaved herbaria, whereas lyrate-pinnatifid *Packera* basal leaves frequently drop lower lateral pinnae and slender petioles while whole-sheet detectors miss fibrous roots or route intact dissected leaves into `Leaf_PARTIAL`. To fix those genus-specific failure modes without modifying source code or database schemas inside `LeafMachine3/`, I maintain an external gitignored local training and annotation workspace (`scripts/annotation_and_training/` and `data/annotations/packera_*/`) that fine-tunes from SHA256-verified pinned Hugging Face `best.pt` weights and exports `opset=17` dynamic `model.onnx` drop-in checkpoints (vanilla checkpoints stay archived externally before swapping). Full training protocols and benchmark tables live in [`docs/TAXONOMIC_SOP.md`](docs/TAXONOMIC_SOP.md) Section 3.3.

* **Crop Segmentation (`leaf_segmenter`, `1024 px`) and Landmarks (`landmark_detector`, `640 px`):** Across Rounds 1 and 2 (`297` voucher-disjoint QA-approved crops recovered via CIELAB lower-lobe foreground growth), `AdamW` fine-tuning (`freeze=10`) restored dissected lower pinnae and petiole traces cleanly. A `16`-leaf dissected audit across *Packera millefolia* and *Packera glabella* alongside *Packera tampicana* verified `16 / 16` (`100%`) coherent `L = 1` whole-leaf masks with `23` to `31` full-rachis keypoints once intact boxes are supplied, so both crop models stay locked at Round 2.
* **Whole-Sheet Detection (`plant_detector`, `1280 px`) and Active-Learning Rounds 2 to 4b:** Round 2 (`4x` TTA plus segmentation consensus across `170` approved edits on `199` sheets with FrozenBN and `freeze=23`) lifted missed-root recovery (`root_add`) from `0%` to `81.8%` (`Roots` F1 `0.862` to `0.902`; Recall `80.6%` to `96.8%`) and `cap_add` from `31.8%` to `54.6%`. Because sparse single-box edits in Rounds 3 and 3.5 suffered from roughly `30` to `1` on-sheet label contradiction and confidence-logit drift on unseen sheets, I moved to contradiction-free whole-sheet active learning in Round 4 using a local click-annotator across two batches (`92` verified whole sheets spanning six dissected and focal taxa including *Packera dubia* and *Packera millefolia*, paired strictly with `120` non-dissected entire-leaved replay sheets at `conf=0.32` and standard `cls=0.5` loss). Installing the Round 4b `50/50` weight soup (`r4b_soup50` from `freeze=16` and `freeze=10`) raised held-out `13`-sheet human `Leaf_WHOLE` F1 from `0.520` to `0.617` (`44%` fewer false positives) while lifting focal *Packera dubia* F1 from `0.591` to `0.650` alongside *Packera millefolia* (`0.462` to `0.643`) and *Packera tampicana* (`0.308` to `0.511`). On those same held-out and `70` frozen unseen sheets, `r4b_soup50` cut `Leaf_PARTIAL` clutter `75%` and slashed unseen nested sub-lobes `56%` (`63` to `28`, with an `84%` drop in *Packera glabella*), whereas unseen *Packera millefolium* whole-leaf detections rose `38%` (`16` to `22`) with `81%` less partial clutter (`208` to `40`) and `0.864` entire-leaved replay F1 (`0.969` IoU).
* **Downstream Step 02 Dissected-Leaf QC and Nested-Lobe Guard:** Inside the tracked pipeline, I fixed the broken `lamina_curvature` degree-versus-sinuosity check and calibrated dissected-leaf symmetry gates plus oriented box-fill rejection in `scripts/vision/step02_leaf_traits_utils.py` (rescuing `3,611` deeply dissected `solidity < 0.72` leaves across seven dissected species), and I wired a deterministic geometric plus sheet-mask nested-lobe guard (`scripts/vision/step02_nested_sublobe_guard.py`, `307` nested duplicates caught corpus-wide) into both live readout and offline CPU rescoring.

### Four-Tier Step 07 Genomic Propagation Workflow

When `data/genomics/` holds no sequenced accessions, Step 07 preserves exact `w_geno = 0` invariance across consensus weights and treatments (`genomic_propagation_tier = NA`). Whenever sequenced `G1` or `G2` vouchers are staged, `scripts/analysis/step07_genomic_propagation.R` (`< 400` lines) paired with `scripts/analysis/step07_deme_propagation_utils.R` (`< 260` lines) bridges verified genomic certainty onto unsequenced sheets strictly through four gated tiers while ranking multi-replicate `G1_Direct_Voucher` > `G1_Exsiccatae_Isoduplicate` > `G2_Population_Voucher_Proxy` rows cleanly and reporting cohort tallies inside `Packera_Taxonomic_Revision_Summary.md` via `step07_genomic_report_utils.R`: (1) `G1_Exsiccatae_Isoduplicate` (`0.95` scale) propagates primary-anchored `exsiccatae_key` duplicates (including sequenced `G1_Exsiccatae_Isoduplicate` donors) while vetoing types alongside multi-plant morphometric outliers and mixed gatherings (`d2 > qchisq(0.99, p)` evaluated over shared finite `PC1..6` or multi-island `ECT_PC1..3` subspaces), (2) `G2_Conditional_Deme_Hull` (`0.75` baseline scaled across `[0.45, 0.75]` via persisted `geno_deme_weight_scale` without unilateral Stage 1 override) requires `<= 2.0 km` proximity paired with `<= 2000 m` uncertainty (or `<= 1.0 km` unattenuated when missing) and matching `is_azonal_lithology`, containment inside the 95% shared-subspace `Basal_Rosette` Mahalanobis hull (including dissected `ECT_PC1..3`-only rosettes) and Hopkins flowering window, plus an absence of nearby multi-congener sympatry overlap ($D^2_{\text{alt}} - D^2_{\text{deme}} < 4.0$), (3) `Tier_0` (`weight = 4.0`) anchor calibration quarantines passive heterotypic or uncertain-coordinate types alongside open/hybrid concepts while evicting DNA-contradicted labels (`evict_from_given_anchor = TRUE`) before running `LOPO-CV` temperature-scaled Ledoit-Wolf shrinkage discriminant projection (`>= 3` finite morphometric axes or complete `ECT_PC` tracks) with `Sensu_Lato_DNA_Required` abstention (`tier0_abstention_flag = 1`), and (4) cluster-wide `cluster_propagated_gdi` governance applies across non-abstained cluster members so `gdi < 0.20` blocks Stage 3 cryptic oversplits whereas `gdi > 0.70` corroborates cohesive novel lineages.

## Hardware and System Requirements

| Resource | Minimum (Targeted Taxon Cohort) | Recommended (Genus-Wide or Continental Run) |
| :--- | :--- | :--- |
| **Operating System** | Ubuntu 22.04+ LTS, macOS 14+ (Apple Silicon), or Windows 10/11 via WSL 2 (`ext4`) | Ubuntu 22.04/24.04 LTS or WSL 2 on native Linux `ext4` SSD |
| **CPU & Memory** | 8 threads, 16 GB RAM | 16 to 64 threads (`PLANTMATICS_MAX_WORKERS=58` supported), 32 to 250 GB RAM (streaming Step 02 parceler enforces `14 GiB` `MemAvailable` backpressure) |
| **GPU Acceleration** | Optional (falls back cleanly to CPU ONNX Runtime) | NVIDIA GPU with $\ge 8\text{ GB}$ VRAM (`PLANTMATICS_LM3_VRAM_PER_WORKER_MB=2500` scales multi-worker `LeafMachine3` ONNX concurrency on 16+ GB cards) |
| **Disk Footprint** | ~6 GB (`1.7 GB` LeafMachine3 ONNX models + cohort scans and rasters) | 25 to 60 GB (genus-wide WebP vouchers + continental SOLUS100, SGMC, 3DEP, and WorldClim caches) |

On Windows 10 or Windows 11, store the repository inside the native WSL 2 `ext4` filesystem (`~/Plantmatics`) and avoid `/mnt/c/`, as SQLite WAL locking and raster tile reads run substantially faster on native Linux storage.

## Installation and Environment Setup

The repository separates Python environments into two clean boundaries so compiled geospatial and database packages never collide with pinned computer vision runtimes:
* **`.venv` (Primary Orchestration Environment):** Runs `main.py`, `run_pipeline.sh` preflight helpers, Step 01 harvesting, environmental layer downloads, and SQLite/DuckDB schema migrations.
* **`.venv_LM3` (`LeafMachine3/.venv`):** Isolated `uv`-locked environment managed by `setup_leafmachine3.sh` for Step 02 ONNX Runtime inference (`yolo26x` detection/segmentation/pose, `UNet++ v9` specimen cleanup, ruler calibration, and native `LeafMachine3` visual product rendering), communicating with SQLite purely via Python's built-in `sqlite3` module.

### 1. System Libraries and Primary Python Environment (`.venv`)

```bash
# Ubuntu / Debian / WSL 2 system dependencies for OpenCV, GDAL/PROJ/GEOS (sf & terra), and R packages
sudo apt-get update && sudo apt-get install -y \
  build-essential git curl wget libgl1 libglib2.0-0 python3-venv python3-dev \
  libgdal-dev gdal-bin libgeos-dev libproj-dev libudunits2-dev libsqlite3-dev \
  libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
  r-base r-base-dev

# Create and populate the primary orchestration environment (.venv)
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

### 2. LeafMachine3 ONNX Environment and Checkpoints (`setup_leafmachine3.sh`)

Run the automated installer to set up `uv`, clone [LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3), sync the hardware-matched `uv.lock` environment (`gpu`, `macos`, or `cpu`), download the locked Hugging Face ONNX checkpoints (~1.7 GB), link `models/lm3/`, and verify `lm3 doctor`:

```bash
bash setup_leafmachine3.sh
```

### 3. R Statistical and Visualization Packages (`R >= 4.3`)

```bash
Rscript -e 'install.packages(c("remotes", "tidyverse", "optparse", "mclust", "clustvarsel", "FactoMineR", "RRPP", "vegan", "MASS", "cluster", "glmnet", "terra", "sf", "maps", "geodata", "soilDB", "spatialRF", "ranger", "maxnet", "adespatial", "blockCV", "ape", "phangorn", "DBI", "RSQLite", "data.table", "matrixStats", "yaml", "jsonlite", "igraph", "patchwork", "ggrepel", "png", "ragg", "viridis", "updog", "polyRAD", "vcfR", "triangulaR"), repos="https://cloud.r-project.org"); if (!requireNamespace("Momocs", quietly=TRUE)) remotes::install_github("MomX/Momocs")'
```

### 4. Preflight Environment Diagnostic

```bash
.venv/bin/python main.py check-env
```

## Quick-Start Workflows

```bash
# 1. Default Eastern North American genus-wide run (Steps 01 to 07; skips Step 06 automatically if data/genomics/ is empty)
./run_pipeline.sh

# 2. Run Steps 02 to 07 from existing harvested vouchers in SQLite / curated_vouchers.csv
./run_pipeline.sh --skip-harvest

# 3. Targeted focal-taxon cohort (omit --taxon for dynamic genus-wide discovery via taxa: [])
./run_pipeline.sh --taxon "Packera dubia"

# 4. Focal taxon + cascading outgroup reference anchors (default: 30 anchors per outgroup)
./run_pipeline.sh --focal-taxon "Packera dubia" --gold-anchors 30

# 5. Focal taxon + unsupervised Step 07 complex discovery and automatic neighbor selection
./run_pipeline.sh --focal-taxon "Packera dubia" --discover-complexes --auto-neighbors

# 6. Single-species intraspecific morphotype and ecotype evaluation mode
./run_pipeline.sh --focal-taxon "Packera dubia" --intraspecific-mode

# 7. Continent-wide North American scope across the United States, Canada, and Mexico
./run_pipeline.sh --geographic-scope north_america --countries US CA MX

# 8. Custom run ID with explicit CPU worker threads, ONNX GPU batch size, and wave size
./run_pipeline.sh --run-id packera_rev1 --threads 12 --gpu-batch-size 16 --wave-size 16

# 9. Resume an existing run at Step 03 without repeating network harvest or LM3 segmentation
./run_pipeline.sh --run-id packera_rev1 --start-step 3

# 10. Iterative curation pass excluding previously flagged Misidentification_Reassign sheets
./run_pipeline.sh --skip-harvest --start-step 3 --exclude-misidentified --triage-source ALL

# 11. Non-destructive Tier B run-output purge (wipes runs/, outputs/, Step 03 to 07 CSVs, and Tier B SQLite tables including genetic_lineage_assignments while preserving Step 01 vouchers, Tier A genomic_samples, and Step 02 masks, contours, and ECT arrays)
./run_pipeline.sh --purge-runs-only
# Python CLI equivalent (also supports --purge-runs-only as a top-level flag):
.venv/bin/python main.py purge-runs-only

# 12. Full segment and run reset (wipes Step 02 to 07 masks, contours, ECT arrays, and runs/; preserves Step 01 scans, genomic_samples, data/genomics/, and SQLite vouchers)
./run_pipeline.sh --purge-segments
# Python CLI equivalent:
.venv/bin/python main.py purge-segments

# 13. Read-only CPU QC/zone rescorer paired with 4-gate Morphological Trait Validity Audit
.venv/bin/python scripts/vision/rescore_step02_qc_and_zones.py --db data/plantmatics.sqlite --data-dir data --recompute-photometry
.venv_LM3/bin/python scripts/vision/audit_morphological_traits.py --db data/plantmatics.sqlite --output-dir outputs/trait_validity_audit

# 14. Automated 6-stage focal species-complex resolution workflow (01_eastern_discovery through 06_lineage_diagnosability)
bash resolve_packera_dubia_complex.sh --skip-harvest --threads 32

# 15. Automated Eastern North American genus-wide and per-species monograph workflow (runs/<PARENT_RUN_ID>/)
# Preview nested run_id paths and stage commands without executing
./resolve_eastern_na_packera.sh --dry-run --skip-harvest --threads 32
# Launch a new dated and unique parent run (creates runs/<prefix>_YYYYMMDD_HHMMSS/ and updates runs/latest_eastern_na)
./resolve_eastern_na_packera.sh --skip-harvest --threads 32
# Resume the active parent monograph run from saved manifest checkpoints
./resolve_eastern_na_packera.sh --resume --threads 32
# Resume or target a specific parent monograph run ID explicitly
./resolve_eastern_na_packera.sh --parent-run-id <PARENT_RUN_ID> --resume --threads 32
# Re-compile the 25-column master synthesis CSV and monograph report without running pipeline stages
./resolve_eastern_na_packera.sh --parent-run-id <PARENT_RUN_ID> --summarize-only

# 16. Standalone morphometric-independent Step 05 ENM, ecotype_regime discovery, and Hopkins phenology (invoked without --morphometrics)
Rscript scripts/analysis/05_multimodal_spatial_rf.R \
  --vouchers runs/latest/data/tables/curated_vouchers.csv \
  --pheno-states runs/latest/data/tables/voucher_phenological_states.csv \
  --env-dir data/environmental \
  --ssurgo-table runs/latest/data/tables/ssurgo_edaphic_validation.csv \
  --contingency-table runs/latest/outputs/reports/micro_edaphic_outcrop_contingency.csv \
  --pheno-anomalies runs/latest/data/tables/phenological_anomalies.csv \
  --pheno-summary runs/latest/outputs/reports/phenological_anomaly_summary.csv \
  --pheno-plot runs/latest/outputs/figures/fig05b_hopkins_circular_phenology.png \
  --sdm-plot runs/latest/outputs/figures/fig05c_sdm_suitability_and_distribution_map.png \
  --output-flags runs/latest/data/tables/multimodal_conflict_flags.csv \
  --output-summary runs/latest/outputs/reports/multimodal_spatial_rf_summary.csv \
  --output-plot runs/latest/outputs/figures/fig05a_ecological_niche_and_rf_importance.png

# 17. Harvest public Packera trees, plastomes, nrITS/ETS, nuclear waxy, SRA runs, and BOLD barcodes into data/genomics/ subdirectories
.venv/bin/python main.py download-public-genomics --genomics-dir data/genomics
./run_pipeline.sh --download-public-genomics

# 17b. Harvest flat public Packera cytotaxonomic records (CCDB and NBDC ICNA) and populate SQLite cytology priors
.venv/bin/python main.py download-public-cytology --cytology-dir data/cytology
.venv/bin/python main.py download-public-cytology --cytology-dir data/cytology --sync-db-only
./run_pipeline.sh --download-public-cytology

# 18. Standalone Step 06 phylogenomic stream (automatic no-op when unvouchered legacy call lacks data/genomics/ payload)
.venv/bin/python main.py genomics \
  --genomics-dir data/genomics \
  --vouchers runs/latest/data/tables/curated_vouchers.csv \
  --parsed-dir runs/latest/outputs/genomics_parsed \
  --out-dir runs/latest/outputs/genomics \
  --genomic-tier auto

# 19. Offline organellar, nrITS, and nuclear waxy skimming from raw paired-end/ZIP FASTQ reads into data/genomics/public_organellar_and_loci/
.venv/bin/python main.py skim-organellar \
  --genomics-dir data/genomics \
  --fastq-source raw_reads.zip \
  --threads 16

# 20. Standalone Step 07 taxonomic synthesis, HTML dashboard, and 300-DPI complex network plate
Rscript scripts/analysis/07_triage_dashboard_synthesis.R \
  --vouchers runs/latest/data/tables/curated_vouchers.csv \
  --harmonics runs/latest/data/tables/leaf_efa_harmonics.csv \
  --morphometrics runs/latest/data/tables/morphometric_flags.csv \
  --multimodal-flags runs/latest/data/tables/multimodal_conflict_flags.csv \
  --genomic-dir runs/latest/outputs/genomics \
  --min-affinity 0.03 \
  --output-queue runs/latest/data/tables/triage_queue.csv \
  --output-plot runs/latest/outputs/figures/fig07a_integrative_taxonomic_synthesis.png \
  --output-html runs/latest/outputs/reports/Triage_Dashboard_Interactive.html \
  --output-complexes runs/latest/outputs/reports/empirical_taxon_complexes.csv \
  --output-affinity runs/latest/outputs/reports/pairwise_taxon_affinity_matrix.csv \
  --output-neighbors runs/latest/outputs/reports/focal_auto_neighbors.txt \
  --output-complex-plot runs/latest/outputs/figures/fig07b_taxon_complex_delimitation_network.png \
  --focal-taxon "Packera dubia"
```

## Configuration and CLI Reference

Central defaults live in [`config/config.yaml`](config/config.yaml) and load through the typed `PipelineConfig` dataclass in `scripts/core/config.py`. Taxonomic scope configures via `taxa.target_genus` (`"Packera"` default) alongside `taxa.target_family` (`"Asteraceae"` default) plus the YAML focal species list, resolved dynamically everywhere via `resolve_target_genus()` and `resolve_target_family()`. When `cohort_adaptive_mode: true` is active (default), scalar thresholds in `config/config.yaml` act as physical safety floors when anchor sample sizes are small ($N_{\text{anchor}} < 5$), whereas larger cohorts calibrate harmonic order ($H_{\text{opt}} \in [6, 24]$), retained PCA subspace dimensionality ($k_{95} \in [5, 15]$), non-collinear bioclimatic/edaphic predictors, and circular phenology dispersion thresholds empirically from active reference anchors.

### Master Shell Orchestrator Flags (`./run_pipeline.sh`)

| Flag | Arguments | Default | Description |
| :--- | :--- | :--- | :--- |
| `--run-id` | `<ID>` | `run_<YYYYMMDD_HHMMSS>` | Assigns run directory `runs/<ID>/` and updates symlink `runs/latest`. |
| `--db` | `<PATH>` | `data/plantmatics.sqlite` | Overrides path to the central SQLite WAL database (`PLANTMATICS_DB_PATH` with `PACKERA_DB_PATH` fallback). |
| `--download-public-genomics` | *(flag)* | `false` | Downloads public *Packera* Dryad trees and plastomes alongside NCBI nrITS/nuclear `waxy`, SRA runs, and BOLD barcodes into study-grouped `data/genomics/` subdirectories before Step 06. |
| `--start-step` | `<1..7>` | `1` | Starts or resumes execution at Step `1` through `7` (steps $\ge 2$ imply `--skip-harvest`). |
| `--skip-harvest` | *(flag)* | `false` | Skips Step 01 network queries and seeds the cohort from SQLite `vouchers` and `curated_vouchers.csv`. |
| `--skip-env-download` | *(flag)* | `false` | Skips automated pre-Step-05 downloads of missing SOLUS100, USGS SGMC, and cohort 3DEP 30 m DEM tiles. |
| `--force`, `--overwrite` | *(flag)* | `false` | Forces re-execution and overwrites cached Step 01 and Step 02 outputs. |
| `--resegment`, `--force-segment` | *(flag)* | `false` | Clears cached segmentation artifacts for the active cohort and re-runs Step 02 ONNX inference. |
| `--purge-runs-only`, `--purge-run-outputs` | *(flag)* | `false` | Wipes `runs/`, `outputs/`, non-Step-01/02 CSVs, and Tier B SQLite tables (including `genetic_lineage_assignments`) while preserving Step 01 `vouchers`, Tier A `genomic_samples`, `data/genomics/`, and Step 02 masks, contours, and ECT arrays (resets `min_bedrock_depth_buffer_cm` for clean buffered re-extraction). |
| `--purge-segments`, `--purge-old-data` | *(flag)* | `false` | Wipes Step 02 to 07 masks, contours, ECT files, organ crops, `runs/`, and SQLite Step 02 to 07 rows (`VACUUM`) while preserving Step 01 `vouchers`, `raw_vouchers/`, `genomic_samples`, `data/genomics/`, and `environmental_cache`. |
| `-j`, `--threads`, `--workers` | `<INT>` | Auto-detected | Sets CPU worker thread count across Python and R stages (`PLANTMATICS_MAX_WORKERS` with `PACKERA_MAX_WORKERS` fallback). |
| `--gpu-batch-size`, `--batch-size` | `<N>` | Auto-detected | Sets Step 02 LeafMachine3 ONNX inference batch size (`PLANTMATICS_GPU_BATCH_SIZE` with `PACKERA_GPU_BATCH_SIZE` fallback). |
| `--wave-size` | `<N>` | `16` | Retained for CLI backward compatibility; native `leafmachine3.machine3` governs stage batching directly. |
| `--prefetch-workers` / `--prep-workers` / `--post-workers` | `<N>` | Auto-detected | Overrides CPU worker pools mapped to native `LeafMachine3` `compute.workers` and parceling threads. |
| `--limit` | `<N>` | None | Caps the number of vouchers segmented in Step 02 for smoke testing. |
| `--demo` | *(flag)* | `false` | Enables isolated demo mode (`PLANTMATICS_DEMO_MODE=1` with `PACKERA_DEMO_MODE=1` fallback) inside `demo_ephemeral.sqlite` without modifying canonical `data/` stores. |
| `--skip-nwi-network` | *(flag)* | `false` | Skips live USFWS NWI FeatureServer lookups during environmental provisioning (`PLANTMATICS_SKIP_NWI_NETWORK=1`). |
| `--harvest-full-continental-range` / `--no-harvest-full-continental-range` | *(flag)* | Config default | Forces or disables continent-wide harvesting of transcontinental eastern residents during Step 01. |
| `--taxon`, `--taxa` | `"<Sp1>" ...` | Genus-wide | Restricts harvesting and downstream analysis strictly to the named *Packera* taxa. |
| `--focal-taxon` | `"<Binomial>"` | None | Sets focal taxon for cascading outgroup anchor selection, complex neighbor discovery, and report naming. |
| `--exclude-taxon` | `"<Binomial>" ...` | None | Excludes specified taxa from the active run cohort during preflight. |
| `--intraspecific-mode` | *(flag)* | `false` | Evaluates unsupervised morphotypes and ecotypes within a single focal taxon (`0` outgroup anchors). |
| `--expand-synonyms` / `--no-expand-synonyms` | *(flag)* | `--expand-synonyms` | Controls dynamic GBIF Backbone *Senecio* and *Cineraria* basionym expansion in Step 01. |
| `--discover-complexes` | *(flag)* | `false` | Runs Step 07 Leiden/Ward.D2 complex discovery (auto-enables `--auto-neighbors` when `--focal-taxon` is set). |
| `--auto-neighbors` | *(flag)* | `false` | Appends high-affinity congeneric neighbors ($\ge$ `--min-affinity`) from Step 07 complex discovery. |
| `--min-affinity` | `<FLOAT>` | `0.03` | Sets minimum multimodal affinity weight $W_{ij}$ for Step 07 complex network edges and neighbor selection. |
| `--gold-only` / `--determiner-tier` | `<TIER>` | All tiers | Restricts active cohort to `Tier_1_Gold` (plus types) or a named determiner tier. |
| `--gold-anchors` | `<N>` | `30` | Target cascading reference anchors (`Type -> Gold -> Silver -> Bronze`) per outgroup taxon. |
| `--exclude-misidentified` | *(flag)* | `false` | Excludes vouchers previously called as `Misidentification_Reassign` in `--triage-source` (`ALL` or run ID). |
| `--geographic-scope` | `{eastern_na,north_america,global}` | `eastern_na` | Sets Step 01 geographic filter (`eastern_na` retains records east of $-100.0^\circ\text{W}$ with $\ge 3$ eastern occurrences and rescues un-georeferenced types). |
| `--countries` | `<ISO2> ...` | `US CA` | Sets ISO-2 country filter for GBIF occurrence queries (`US`, `CA`, `MX`). |
| `--spatial-thin-km` / `--max-per-state` / `--max-per-region` | `<NUM>` | `0` / None / None | Applies per-taxon geodesic thinning or regional/state caps while exempting Nomenclatural Types and Gold anchors. |

Public cytology preflight toggles for `./run_pipeline.sh` auto-stage `data/cytology/` during non-demo runs whenever `data/cytology/public_packera_cytology_records.csv` is absent:

```bash
./run_pipeline.sh --download-public-cytology    # Run standalone Step 00c cytology harvest and SQLite sync
./run_pipeline.sh --force-cytology-download     # Bypass cached CSVs and re-download CCDB and NBDC ICNA sources
./run_pipeline.sh --skip-cytology-download      # Skip preflight public cytology checks during full pipeline runs
```

### Python CLI Subcommands (`python main.py <subcommand>`)

| Subcommand | Target Stage / Module | Purpose |
| :--- | :--- | :--- |
| `check-env` | `main.py` | Verifies Python ($\ge 3.10$), ONNX Runtime / CUDA, R ($\ge 4.3$) packages, writable directories, and LeafMachine3 checkpoints. |
| `download-weights` | `scripts/core/artifact_manager.py` | Verifies SHA-256 checksums and stages pinned model weights under `models/lm3/`. |
| `download-env` | `scripts/data_prep/download_environmental_layers.py` + `env_climate_soil_utils.py` + `download_geochem_wetland_layers.py` | Verifies and downloads cached CHELSA v2.1 (`1 km`), SoilGrids `2.0` (`0 to 15 cm`), SOLUS100 (`100 m`), USGS SGMC, cohort 3DEP `30 m` DEM, USGS `DS-801` soil geochemistry, and USFWS NWI / USACE NWPL wetland layers into `data/environmental/` (paired with offline `repair_environmental_cache.py`). |
| `download-public-genomics` | `scripts/data_prep/download_public_packera_sequences.py` + `scripts/data_prep/ena_paraloss_discovery.py` | Harvests Dryad phylogenomic trees and `PhyTop` conflict tables alongside complete plastomes (Moore-Pollard et al. 2026), NCBI plastid/nrITS/nuclear `waxy` sequences, dynamic ENA `tax_tree` SRA runs (including `PRJNA1046046`), `Compositae-ParaLoss-1272` locus weights (`public_catalogs/public_packera_paraloss1272_loci.csv`), and BOLD barcodes into 5 relational public subdirectories inside `data/genomics/` (`public_nuclear_backbone/` paired with `public_phytop_conflict/` alongside `public_reltime_trees/`, plus `public_organellar_and_loci/` paired with `public_catalogs/`). |
| `download-public-cytology` | `scripts/data_prep/download_public_cytology.py` | Harvests CCDB and NBDC ICNA chromosome counts into flat `data/cytology/` CSVs (`public_packera_cytology_records.csv`, `public_packera_taxon_cytology_summary.csv`, `public_packera_cytology_manifest.json`). Links curated vouchers and taxon ploidy priors into SQLite `cytological_records` and `taxon_cytology_summary`. |
| `download-taxonomic-backbone` | `scripts/data_prep/download_taxonomic_backbone.py` | Harvests Catalogue of Life WCVP `2232` synonymy alongside BHL API v3 protologue links and NatureServe Explorer global/subnational range records into flat `data/taxonomy/` files and SQLite `taxon_backbone_profiles` plus `natureserve_subnational_ranges`. |
| `purge-runs-only` (`purge-run-outputs`) | `scripts/core/db.py` | Non-destructively wipes `runs/`, `outputs/`, non-Step-01/02 CSVs, and Tier B SQLite tables (including `genetic_lineage_assignments`) while preserving Step 01 vouchers, Tier A `genomic_samples`, `data/genomics/`, and Step 02 masks, contours, and ECT arrays (also available via `--purge-runs-only`). |
| `purge-segments` (`purge-old-data`) | `scripts/core/db.py` | Resets Step 02 to 07 masks, contours, ECT matrices, `runs/`, and Tier B / Step 02 SQLite tables while preserving Step 01 scans, `vouchers`, and `genomic_samples`. |
| `harvest` | `scripts/data_prep/01_voucher_harvester.py` | Runs Step 01 GBIF/iDigBio/SERNEC harvesting and synonym resolution alongside authority stratification plus USDA county range tagging and WebP downloads (accepts `--output-plot` for `fig01` plus `--gold-only` and `--determiner-tier` alongside `--exclude-misidentified` plus `--triage-source` and `--auto-neighbors` parity flags). |
| `segment` | `scripts/pipeline/02_segment_and_extract.py` | Runs Step 02 read-only LeafMachine3 ONNX segmentation, `ConservativeQualityFloor`, Tier-2 botanical extractors (`vest_*`, root/corymb/phyllary traits), geodesic plant height, DBSCAN plant clustering, shape-free `s_dev` leaf-zone scoring, $32 \times 360$ ECT export, and `fig02a` through `fig02c` generation. |
| `morphometrics` | `03_fourier_extractor.R` + `04_gmm_morphotools.R` | Runs Step 03 EFA + `ECT_PC1..8` SVD (`fig03a` to `fig03c`) followed by Step 04 allometry, 7-block MFA, HGB + `FriedmanRDA` + Student-$t$ ECM (`morph_cv_loio_benchmark.csv`), GMM, shrinkage CDA, OSR, and batch/ecoregion audits (`fig04a` through `fig04d`, `--ecoregion-plot`). |
| `genomics` | `06_ingest_genetic_data.py` + `step06_public_cohort_ingestor.py` + `step06_public_tree_qc_utils.py` + `06_genomic_phylogenomics.R` + `step06_organellar_containment.R` + `step06_dynamic_tier_engine.R` + `step06_tier_figures.R` | Executes dynamic 4-tier Step 06 routing (`Tier_1_NextRAD_PopGen` -> `Tier_2_Public_HybSeq` -> `Tier_3_Public_MultiLocus` -> `Tier_4_Cytology_Gap` via `--genomic-tier auto` paired with `--vouchers`, `--focal-taxon`, `--intraspecific-mode`, and `genomic_tier_manifest.json`), outgroup-exempt unique-tip Newick MAD screening paired with GenBank FASTA quarantine, stabilized nothospecies resolution alongside open/hybrid and heterotypic-type holdout, polyploid `FORMAT/DS` dosage scaling, diploid-anchored `HDplot` with `0.65` `Compositae-ParaLoss-1272` rescue and 1:1 `locus_weights.tsv`, signed `nQuire` EM/BIC cytotypes paired with EB `polyRAD` dosages, `>= 0.80` / `>= 80` 11-mer organellar containment persisted via `persist_step06_to_sqlite()`, `ParaLoss-1272`-weighted distance and `sNMF`, leak-free Gower LORO-CV `DAPC` with open-set novelty rejection (`Open_Set_Novel_Lineage`), 7-model `AICc` + BH-LRT $(h, Q_{12})$ hybrid classes, continuous-dosage `SNPs2CF`, 4-state IUPAC heterozygote `+G4`/`+ASC` coalescent models with single-individual and polyploid `gdi` guards, honest `MMRR` + `FEEMS` CV, and `fig06a` through `fig06c`. |
| `skim-organellar` | `scripts/data_prep/skim_offtarget_organellar.py` | Optional offline companion tool that harvests paired-end or zipped FASTQ reads, runs pure-Python 17-mer cpDNA, nrITS, and nuclear `waxy` consensus skimming on `public_packera_*` references alongside empirical-nuclear discordance calling, and writes `skimmed_waxy_consensus.fasta` plus organelle/ITS files into `data/genomics/public_organellar_and_loci/`. |
| `synthesis` (`analyze`) | `05_multimodal_spatial_rf.R` + `06_genomic_phylogenomics.R` + `07_triage_dashboard_synthesis.R` + `step07_lineage_diagnosability.R` | Ensures cached CHELSA/SoilGrids/SOLUS100/SGMC/3DEP layers (unless `--skip-env-download`), runs morphometric- and genomic-independent Step 05 Spatial RF paired with `FAMD + mclust` `ecotype_regime` discovery (`n >= 8`), 5D hypervolumes, Barve `M` background, `~3 km` per-ecotype SDMs, and Hopkins phenology (`fig05a` through `fig05d`), runs standalone Step 06 when staged, and executes Step 07 consensus triage plus Stage 06 diagnosability (`fig07a` through `fig07c`) with full curation parity flags. |
| `run-all` | `main.py` (`scripts/pipeline/cli_*.py`) | Executes `harvest` $\to$ `segment` $\to$ `morphometrics` $\to$ `genomics` (when staged) $\to$ `synthesis` end to end inside a run-scoped directory with full flag and `PLANTMATICS_*`/`PACKERA_*` env parity. |

### Eastern North American Monograph and Complex Orchestrators (`./resolve_eastern_na_packera.sh` & `./resolve_packera_dubia_complex.sh`)

For multi-stage curation campaigns backed by shared Tier A caches in `data/plantmatics.sqlite`, `./resolve_packera_dubia_complex.sh` invokes the five-module focal orchestrator (`scripts/pipeline/resolve_focal_species_complex.py` backed by `step07_focal_cohort_utils.py`, `step07_focal_stage_runners.py`, `step07_focal_parent_run.py`, and `step07_focal_report_writer.py`) to execute six sequential stages (`01_eastern_discovery`, `02_complex_triage`, `03_intraspecific_clean`, `04_spatial_thin_field_audit` using `15 km` Gold plus Silver habitat-stratified thinning, `05_monographer_gold_audit` using strict `15 km` `Tier_1_Gold` plus Types and `G1` sequenced baselines, and `06_lineage_diagnosability` running `step07_lineage_diagnosability.R`) inside `runs/<prefix>_YYYYMMDD_HHMMSS/` while updating `runs/latest_<epithet>` and `focal_complex_run_manifest.json`. By contrast, `./resolve_eastern_na_packera.sh` invokes `scripts/pipeline/resolve_eastern_na_packera.py` to execute the three-stage genus-wide baseline (`00_genus_wide/`) paired with five-stage per-species resolution sweeps (`02_complex_triage` through `06_lineage_diagnosability`) across dynamically discovered *Packera* binomials under `runs/<PARENT_RUN_ID>/` while propagating `--geographic-scope` across all stages and `--gold-only` into Stage 5 Gold audits (`Eastern_NA_Packera_Genus_Three_Stage_Comparison.csv` plus `Figure_Monograph_Eastern_NA_Synthesis.png`). Compute flags such as `--threads` and `--gpu-batch-size` alongside cohort overrides including `--skip-harvest` and `--db` forward directly to `./run_pipeline.sh`.

| Flag | Arguments | Description |
| :--- | :--- | :--- |
| `--prefix` | `<STR>` | Sets the run prefix used to construct `runs/<prefix>_YYYYMMDD_HHMMSS/` and nested stage identifiers. |
| `--parent-run-id` | `<PARENT_RUN_ID>` | Targets an explicit parent monograph folder under `runs/<PARENT_RUN_ID>/` directly without generating a fresh timestamped ID. |
| `--resume` | *(flag)* | Resumes an existing monograph run from `monograph_run_manifest.json` checkpoints and skips completed stages. |
| `--discovery-run-id` | `<RUN_ID>` | Reuses an existing Stage 1 `01_raw_discovery` run identifier as the shared baseline so initial discovery is skipped. |
| `--geographic-scope` | `{eastern_na,north_america,global}` | Sets the Step 01 geographic filter applied during baseline discovery (`eastern_na` by default). |
| `--min-vouchers` | `<INT>` | Sets the minimum voucher threshold required for an accepted binomial to enter the per-species sweep. |
| `--only-taxa` | `"<Sp1>" ...` | Restricts the per-species sweep exclusively to the named accepted *Packera* binomials. |
| `--species-jobs` | `<INT>` | Runs independent per-species monograph sweeps concurrently across worker subprocesses while subdividing `--threads` cleanly across active species jobs. |
| `--exclude-taxon` | `"<Binomial>" ...` | Excludes one or more specified taxa from genus-wide discovery cohorts and per-species sweeps. |
| `--skip-discovery` | *(flag)* | Skips the `00_genus_wide` discovery stages when genus-wide baseline runs already exist. |
| `--skip-intraspecific-sweep` | *(flag)* | Executes only the `00_genus_wide` stages plus summary compilation without launching per-species sweeps. |
| `--force` | *(flag)* | Forces re-execution of stages inside the parent monograph run even when checkpoint markers record completion. |
| `--summarize-only` | *(flag)* | Skips stage execution and compiles `Eastern_NA_Packera_Master_Synthesis.csv` alongside `Eastern_NA_Packera_Monograph_Report.md` from existing stage outputs. |
| `--dry-run` | *(flag)* | Prints the resolved nested stage `run_id` paths and `./run_pipeline.sh` commands without executing them. |

## External Data Sources and Geospatial Layers

To prevent coarse historical locality centroids from contaminating fine-scale soil models, Step 05 enforces explicit coordinate-uncertainty gates before raster extraction. Micro-scale $30\text{ m}$ 3DEP indices (`topo_tpi_30m` paired with `topo_hli_30m` alongside `topo_twi_30m`) plus smooth `90 m` decay `wetland_seepage_index` gate strictly at `coordinateUncertaintyInMeters <= 1000` m (`is_micro_scale_coord_eligible()`, while `topo_tri_500m` and `topo_elev_range_500m` extract `500 m` neighborhood terrain ruggedness and relief across valid coords), whereas direct point extractions for $0\text{ to }15\text{ cm}$ rhizosphere chemistry require `<= 2000` m and buffered outcrop extremes extend up to `<= 5000` m (`[100, 1000]` m general radius; `[100, 300]` m cap on `min_bedrock_depth_buffer_cm` from SOLUS100 `anylithicdpt_cm_p.tif`, with `fine_bedrock_depth_cm` coalescing SSURGO field bedrock depth ahead of SOLUS100). Both types and non-types pass `is_fine_edaphic_type_or_anchor_eligible()` (`<= 10000` m and `!is_centroid_or_inst_coord` for fine-grain training and type centroids; non-rooftop types `<= 50000` m remain macro-climatically eligible), whereas general macro-climatic rasters permit `<= 10000` m paired with a $150\text{ km}$ / shared-ecoregion Gold neighbor fallback for historical *locus classicus* type sheets. Full raster filenames, integer scalar divisors, smooth habitat index equations, and citations appear in [`docs/ENVIRONMENTAL_DATA_SOURCES.md`](docs/ENVIRONMENTAL_DATA_SOURCES.md).

| Domain | Source / Layer | Native Resolution | Uncertainty Gate | Local Cache Path |
| :--- | :--- | :--- | :--- | :--- |
| **Occurrences & Images** | GBIF, iDigBio & SERNEC DwC-A Specimens | Point + uncertainty (m) | Retained (`is_sensitive_locality` + `> 5000 m` flag) | `data/raw_vouchers/*.webp` |
| **Taxonomy, Protologues & Ranges** | GBIF Backbone + CoL WCVP `2232` + BHL API v3 + NatureServe Explorer + USDA PLANTS | Taxon / US County / State-Prov | Audit tag by default (`50 km` buffer + NatureServe `S`-rank fallback) | `data/taxonomy/` & SQLite `taxon_backbone_profiles` |
| **Biogeographic Regions** | US EPA Level III Ecoregions | Vector polygons | Point-in-polygon ($\ge 95\%$ county fallback) | `data/environmental/epa_ecoregions_l3/` |
| **Pedology (Map Units)** | USDA-NRCS SSURGO (SDA, primary bedrock) | $10\text{ to }30\text{ m}$ (`30 to 50 m` focal tolerance) | $\le 2000\text{ m}$ point ($\le 10000\text{ m}$ anchor cap) | `data/environmental/ssurgo_cache/` |
| **Soil & Lithic Contact Grids** | USDA-NRCS SOLUS100 (`19` COGs, `0 to 15 cm` + `anylithicdpt`) + SoilGrids `2.0` (`0 to 15 cm`) | $100\text{ m}$ / $250\text{ m}$ | $\le 2000\text{ m}$ point ($\le 5000\text{ m}$ buffered) | `data/environmental/solus_100m/` & `soil_world/` |
| **Soil Geochemistry** | USGS Data Series `DS-801` (Ca:Mg, Ni/Cr, Carbonate C) | Point A-horizon IDW (`10 km` cap) | Audit-only (`<= 2000 m` point) | `data/environmental/usgs_ds801_soils.csv` |
| **Wetlands & Moisture Fidelity** | USFWS National Wetlands Inventory (`NWI`) & USACE `NWPL` | Vector polygons & regional indicator list | $\le 1000\text{ m}$ `wetland_seepage_index` / Taxon fidelity | `data/environmental/nwi_point_cache.jsonl` & `usace_nwpl_ratings.csv` |
| **Bedrock Lithology** | USGS State Geologic Map Compilation (SGMC) | Vector `.gpkg` (6 lithic classes) | $\le 2000\text{ m}$ point ($\le 5000\text{ m}$ buffered) | `data/environmental/sgmc/` |
| **Micro-Topography** | USGS 3DEP Elevation (Slope, TPI, HLI, D8 TWI, `500 m` TRI & relief) | $\sim 30\text{ m}$ ($1^\circ \times 1^\circ$ cohort tiles) | $\le 1000\text{ m}$ (TPI/HLI/TWI); valid coord (elev/slope/TRI) | `data/environmental/dem_3dep_30m/` |
| **Macro-Climate** | `CHELSA v2.1` (`1 km` primary) & `WorldClim v2.1` (fallback, NA-cropped) | $30\text{ arcsec}$ ($\sim 1\text{ km}$) | $\le 10000\text{ m}$ (`<= 50000 m` non-rooftop types) | `data/environmental/climate_chelsa_1km/` & `data/environmental/` |
| **Cytotaxonomy** | Chromosome Counts Database (CCDB) & NBDC Index to Chromosome Numbers in Asteraceae (ICNA) | Voucher & literature count | `n`/`2n` meiotic or mitotic | `data/cytology/` |

## Output Layout and 300-DPI PNG Figure Suite

Every run writes self-contained tables, reports, rasters, and **300-DPI PNG-only** figures (`0` PDF outputs) under `runs/<RUN_ID>/` (`runs/latest/`):

* **Relational Genomic Staging (`data/genomics/`):** Sequence inputs organize by biological and study association across `7` subdirectories inside `data/genomics/` (gitignored except `.gitkeep`). Empirical sample data pairs `snpsaurus_nextrad/` (nextRAD VCF/PHYLIP/RAxML outputs alongside `*_key.txt`/`*_stats.txt` and specimen CSVs) with `nextrad_raw_reads/` (raw `.fq.gz` and `.fq.g` FASTQ archives). Public downloads from `download-public-genomics` group nuclear phylogenies inside `public_nuclear_backbone/` (Dryad ASTRAL trees alongside concatenated FASTAs) paired with `public_phytop_conflict/` (`PhyTop` trees alongside TSV tables) and `public_reltime_trees/` (RelTime NEXUS trees). Organellar sequences and single-copy loci reside in `public_organellar_and_loci/` (complete plastomes alongside nrITS/ETS plus nuclear `waxy` and BOLD barcodes, paired with `skim-organellar` consensus FASTAs and `cytonuclear_discordance.csv`), whereas run inventories live in `public_catalogs/` (`public_packera_sra_runs.csv` paired with `public_packera_paraloss1272_loci.csv` plus Dryad and source JSON manifests). When nextRAD payloads are absent during focal or vouchered `--genomic-tier auto` runs, `resolve_and_stage_dynamic_genomic_cohort()` steps cleanly across Dryad Hyb-Seq (`Tier_2_Public_HybSeq`), GenBank/BOLD multi-locus (`Tier_3_Public_MultiLocus`), or SQLite Cytology Gap (`Tier_4_Cytology_Gap`), whereas legacy calls lacking voucher or focal scoping keep `has_genetic_payload = False` so Step 06 exits as `skipped_empty`.
* **Flat Taxonomic Backbone Staging (`data/taxonomy/`):** Downloaded CoL WCVP `2232` synonymy alongside BHL API v3 protologues and NatureServe Explorer range tables (`public_taxon_backbone_profiles.csv`, `public_natureserve_subnational_ranges.csv`, `public_taxonomic_backbone_manifest.json`) stage directly inside the flat directory `data/taxonomy/` (`0` subdirectories; gitignored except `.gitkeep`) before syncing into SQLite `taxon_backbone_profiles` and `natureserve_subnational_ranges`.
* **Flat Cytology Staging (`data/cytology/`):** Downloaded CCDB and NBDC ICNA chromosome tables alongside normalized taxon summaries (`public_packera_cytology_records.csv`, `public_packera_taxon_cytology_summary.csv`, `public_packera_cytology_manifest.json`) stage directly inside the flat directory `data/cytology/` (`0` subdirectories; gitignored except `.gitkeep`). SQLite persists curated counts in Tier A tables `cytological_records` and `taxon_cytology_summary`, and `step07_cytology_integration.R` skips smoothly when neither database records nor cached CSVs exist.
* **Tables (`runs/<RUN_ID>/data/tables/`):** `curated_vouchers.csv`, `extracted_leaf_manifest.csv`, `voucher_reproductive_metrics.csv`, `voucher_phenological_states.csv`, `leaf_efa_harmonics_individual.csv`, `leaf_efa_harmonics.csv`, `allometry_permanova_summary.csv`, `allometry_pairwise_slopes.csv`, `batch_variance_audit.csv`, `morphometric_flags.csv`, `ssurgo_edaphic_validation.csv`, `phenological_anomalies.csv`, `multimodal_conflict_flags.csv`, `genomic_field_triage.csv` *(when Step 06 genomic anchors run)*, and `triage_queue.csv`.
* **Genomic Outputs (`runs/<RUN_ID>/outputs/genomics/` & `genomics_parsed/`):** `genomic_tier_manifest.json`, `parsed_genomic_samples.csv`; `allele_dosage_matrix.tsv`; `hdplot_locus_diagnostics.tsv`; `locus_weights.tsv` *(aligned 1:1 with `retained_loci` across every non-empty ingestion pass)*; `genomic_assignments.csv`; `admixture_k_model_selection.csv`; `genomic_model_metrics.csv` (`active_genomic_tier`, `focal_taxon_scoped`, `n_focal_samples`, `barcode_gap_ratio`, `focal_monophyly_status`, `sampling_gap_flag`); `genomic_clade_cohesion_summary.csv`; `coancestry_matrix_finerad.csv`; `hybrid_index_q12_triangle.csv`; `introgressive_fbranch_summary.csv` (`polarization_source`); `quartet_concordance_factors_snps2cf.csv`; `svdquartets_support.csv`; `substitution_model_selection.csv`; `coalescent_model_adequacy.csv`; `coalescent_gdi_delimitation.csv` (`gdi_source`); `mmrr_model_selection.csv`; `landscape_mmrr_feems_summary.csv`; `public_backbone_concordance.csv`; `public_organellar_placement.csv` (`containment_gate_pass`); and `public_genbank_rogue_audit.csv`.
* **Reports & Dashboard (`runs/<RUN_ID>/outputs/reports/`):** `gmm_bayes_factors_summary.csv`, `morph_cv_loio_benchmark.csv`, `manova_group_significance.csv`, `manova_pairwise_posthoc.csv`, `ecoregion_supervised_cda_summary.csv`, `micro_edaphic_outcrop_contingency.csv`, `phenological_anomaly_summary.csv`, `hopkins_circular_model_selection.csv`, `multimodal_spatial_rf_summary.csv`, `environmental_outlier_quarantine_audit.csv`, `habitat_text_corroboration_summary.csv`, `isolation_by_environment_summary.csv`, `geographic_disjunction_summary.csv`, `variance_partitioning_summary.csv`, `sdm_model_performance.csv`, `empirical_taxon_complexes.csv`, `cytotype_concordance_summary.csv`, `pairwise_taxon_affinity_matrix.csv`, `focal_auto_neighbors.txt`, `candidate_lineage_diagnosability.csv`, `candidate_lineage_pairwise_tests.csv`, `dichotomous_key_character_table.csv`, `candidate_lineage_basionym_audit.csv`, `Packera_Taxonomic_Revision_Summary.md`, and the self-contained offline curatorial viewer `Triage_Dashboard_Interactive.html`.
* **Native LeafMachine3 Visual Caches (`runs/<RUN_ID>/outputs/figures/`):**
  * `lm3_assets/` and `ect_overlays/`: Unlimited taxon-indexed native `LeafMachine3` leaf cutouts (`render_leaf_products`) and polar radial ECT badges (`render_radial_ect_overlay`) across basal and cauline tracks, reused inline across Step 03, Step 07, and `Triage_Dashboard_Interactive.html`.
  * `lm3_sheet_overlays/`: Capped (`max_sheets = 24`) 300-DPI whole-sheet diagnostic overlays highlighting Nomenclatural Types, multi-plant DBSCAN ramet sheets, heteroblastic basal-plus-cauline sheets, and ruler-calibrated exemplars.
* **Trait Validity Audit Suite (`outputs/trait_validity_audit/`):** `audit_morphological_traits.py` (`trait_audit_gates_stats.py`, `trait_audit_gate3_gpu.py`, `trait_audit_visual_plates.py`) exports Gate 1 through Gate 4 evaluation summaries paired with four 300-DPI PNG plates (`fig_audit_01` through `fig_audit_04`).

### 6-Stage Focal Complex & Hierarchical Monograph Output Layouts (`runs/<PARENT_RUN_ID>/`)

Running `./resolve_packera_dubia_complex.sh` executes six nested stage runs (`01_eastern_discovery` through `06_lineage_diagnosability`) inside `runs/<prefix>_YYYYMMDD_HHMMSS/` while updating `runs/latest_<epithet>` and persisting `focal_complex_run_manifest.json` alongside Stage 06 diagnosability CSVs and `Figure_Lineage_Diagnosability_<Focal_Taxon>.png`.

When running `./resolve_eastern_na_packera.sh`, each campaign creates a chronological timestamped parent run directory (`runs/<PARENT_RUN_ID>/`, formatted as `<prefix>_YYYYMMDD_HHMMSS`) and updates the convenience symlink `runs/latest_eastern_na -> <PARENT_RUN_ID>`. Nested `run_id` keys (`<PARENT_RUN_ID>/00_genus_wide/<Stage>` and `<PARENT_RUN_ID>/<Species_Slug>/<Stage>`) map losslessly across Python and R alongside Bash into three genus-wide stages (`00_genus_wide/{01_raw_discovery,02_purified_genus,03_gold_thin_audit}` that export `Eastern_NA_Packera_Genus_Three_Stage_Comparison.csv` alongside `Eastern_NA_Packera_Genus_Summary.md`) plus five per-species resolution stages (`<Species_Slug>/{02_complex_triage,03_intraspecific_clean,04_spatial_thin_field_audit,05_monographer_gold_audit,06_lineage_diagnosability}`) while storing `monograph_run_manifest.json` alongside `Eastern_NA_Packera_Master_Synthesis.csv` paired with `Eastern_NA_Packera_Monograph_Report.md` and 300-DPI `Figure_Monograph_Eastern_NA_Synthesis.png` at the parent root:

```text
runs/
├── latest -> <RUN_ID>
├── latest_eastern_na -> <PARENT_RUN_ID>
└── <PARENT_RUN_ID>/                                 # Timestamped directory (<prefix>_YYYYMMDD_HHMMSS)
    ├── monograph_run_manifest.json                    # Checkpoint state alongside discovered taxa and parameters
    ├── Eastern_NA_Packera_Master_Synthesis.csv        # 25-column cross-species and cross-stage synthesis table
    ├── Eastern_NA_Packera_Monograph_Report.md         # Genus-wide and per-species Markdown revision monograph
    ├── Figure_Monograph_Eastern_NA_Synthesis.png      # Phase C 300-DPI Eastern NA monograph master synthesis plate
    ├── 00_genus_wide/
    │   ├── Eastern_NA_Packera_Genus_Three_Stage_Comparison.csv
    │   ├── Eastern_NA_Packera_Genus_Summary.md
    │   ├── 01_raw_discovery/                          # Initial genus-wide dynamic binomial discovery run
    │   ├── 02_purified_genus/                         # Genus-wide run excluding Misidentification_Reassign sheets
    │   └── 03_gold_thin_audit/                        # Spatially thinned Gold anchor stability audit across genus
    └── <Species_Slug>/                                # Per-taxon sweep for each binomial meeting the voucher floor
        ├── 02_complex_triage/                         # Focal taxon plus high-affinity neighbor triage stage
        ├── 03_intraspecific_clean/                    # Purified intraspecific morphotype and ecotype stage
        ├── 04_spatial_thin_field_audit/               # 15 km habitat-stratified Gold plus Silver spatial audit
        ├── 05_monographer_gold_audit/                 # Strict 15 km Gold, Type, and G1 DNA anchor sensitivity stage
        └── 06_lineage_diagnosability/                 # Spatially blocked OOF CDA, dichotomous key & Figure_Lineage_Diagnosability
```

### Canonical 21-Plate 300-DPI PNG Figure Inventory

All 21 canonical run-scoped publication plates (`fig01` through `fig07c`) plus the Stage 06 diagnosability and historical infraspecific resurrection plates (`Figure_Lineage_Diagnosability_<Focal_Taxon>.png` and `Figure_Infraspecific_Resurrection_<Focal_Taxon>.png`), the putative novel taxa plate (`Figure_Novel_Taxa_Consensus_Evaluation.png`), and the Phase C monograph master plate (`Figure_Monograph_Eastern_NA_Synthesis.png`) scale dynamically from $N = 1$ intraspecific cohorts to $100+$ taxa and infraspecific ranks (`subsp.` and `var.` alongside `f.`). Every plate draws from a unified 24-hue Okabe-Ito and Paul Tol colorblind-safe palette (`PACKERA_TOL_OKABE_24` matched 1:1 with Python `TOL_OKABE_24`) paired with 5 **unfilled hollow scatterplot markers** ($24 \times 5 = 120$ unique open symbol geometries enforced across every 2D ordination and spatial map), whereas large cohorts (`N > 400`) render density contours alongside medians and IQR intervals via `pub_high_n_plot_utils.R`. I pair that palette with flush nothospecies ICN typography (*Packera ×memmingeri* with Roman ranks and authorities), double-ringed homotypic indigo diamond (`Confirmed_Type_Control`) versus heterotypic wine-magenta triangle (`Type_Synonymy_Candidate`) and muted slate uncertain-coordinate (`Passive_Type_Uncertain_Coord`) type overlays, dynamic canvas height ($0.28\text{ in}$ per taxon row), high-richness legend switching alongside repelled centroid labels, automatic 1D `Can1` density-plus-raincloud switching when $G = 2$, and terrestrial-masked US plus Canada plus Great Lakes `EPSG:5070` (`NAD83 / Conus Albers`) maps with `#EEF4F8` water contrast alongside locator insets plus metric scale bars and north arrows:

| Canonical PNG Filename | Step | Scientific Contents and Visual Protocol |
| :--- | :---: | :--- |
| `fig01_cohort_biogeography_and_authority.png` | **01** | Cohort-level `EPSG:5070` North American occurrence map (`--output-plot`; non-type centroid/rooftop pins quarantined in subtitle alongside homotypic vs. heterotypic and uncertain-coordinate type overlays), taxon-stratified 5-tier authority and concept stacked bars with ICN labels, top 12 US EPA Level III Ecoregion voucher counts, and collection-year or P90 Laplacian sharpness QC distributions |
| `fig02a_lm3_organ_and_ect_exemplars.png` | **02** | Dynamic all-taxa montage of downstream-QC-verified `LeafMachine3` leaf cutouts (`20th`, `50th`, `80th` dissection quantiles, wrapped trinomial y-labels, hollow `p_base` rings, `[TYPE]` badges, legible ruler scale bars, and basal/cauline tracks) paired with polar radial ECT badges |
| `fig02b_segmentation_qc_and_phenophase.png` | **02** | Horizontal multi-panel QC plate covering ruler vs. `Unboxed Tick-Lattice (mm masked)` calibration auditing (unfilled hollow scatter), lamina solidity and aspect-ratio distributions across basal and cauline zones (with Panel A2 repelled cauline medoid labels), optical capitulum anthesis staging, and adaxial vs. abaxial CIE `L*` sheet delta annotation alongside `(n=...)` y-tick counts |
| `fig02c_multiorgan_diagnostic_anatomy.png` | **02** | Multi-organ botanical anatomy plate (`step02_fig_plate02c.py`) summarizing macroscopic Tier-2 non-outline vestiture, sinus/tooth serration, root/stolon habit, corymb architecture, and phyllary melanism across taxa or intraspecific regions |
| `fig03a_efa_morphospace_and_harmonics.png` | **03** | Symmetric EFA morphospace (`PC1` vs. `PC2` with unfilled hollow taxon markers, double-ringed type tiers, and multi-island dissected OTU routing subtitle count) over a $5 \times 3$ `Momocs` inverse-Fourier deformation grid oriented homologously from `t = 0`, paired with exact `k = 1..H_opt` cumulative harmonic power ($\ge 99\%$) and dynamic `PC1..PC{k_95}` variance scree |
| `fig03b_topological_ect_and_heteroblasty.png` | **03** | OTU-anchored basal $32 \times 360$ topological ECT ordination (`ECT_PC1` vs. `ECT_PC2` with `ect_basal_var_exp` variance `%` axes, 95% confidence ellipses, unfilled hollow markers, and double-ringed type tiers), uncapped responsive native `LeafMachine3` radial ECT medoid gallery across all active taxa, taxon-ordered lobe complexity boxplots, and basal-to-cauline heteroblastic divergence |
| `fig03c_ontogenetic_heteroblasty_norms.png` | **03** | Ontogenetic heteroblasty reaction-norm curves (`step03c_ontogeny_figures.R`) plotting continuous shoot trajectories over $s_{\text{dev}}$, Empirical Bayes `BLUP` slope intervals, and cauline-versus-basal divergence across taxa or ecotypes |
| `fig04a_foliar_allometry_audit.png` | **04** | Ruler-calibrated multivariate foliar allometry regression ($\log_{10}\text{CS}$ vs. shape with marginal within-taxon `R^2_within` / `p_within`, `scale_tier`, raw vs. residualized status, uncalibrated axis labeling when `scale_tier != "verified_ruler"`, and unfilled hollow symbols plus type overlays) alongside size-free residualized morphospace or calibrated size distributions |
| `fig04b_gmm_cda_morphometrics.png` | **04** | Unsupervised GMM $2\Delta\text{BIC}$ curve with `optimal_K_raw -> optimal_K_merged` and sequential `Boot_LRT_P_prev` step-down callouts, Ledoit-Wolf shrinkage CDA ordination with `ECT_PC1`/`ECT_PC2` multi-island fallback and double-ringed type tiers (or 1D OSR $\chi^2$ tail audit when $K^* = 1$; 1D `Can1` density + hollow raincloud when $G = 2$), dynamic ANOVA-F trait boxplots (including adaxial/abaxial CIE `L*` deltas and `log1p_capitulum_count`), and Taxon $\times$ GMM concordance matrix |
| `fig04c_ecoregion_and_batch_audit.png` | **04** | Supervised US EPA Level III Ecoregion CDA ordination (`--ecoregion-plot`; unfilled hollow markers, Pillai's Trace MANOVA subtitle, `ecoregion_loocv_accuracy`, high-richness legend switching, and dynamic canvas height) paired with taxon-controlled ANCOVA partial $R^2$ institutional herbarium batch-effect audit |
| `fig04d_sibling_complex_confusion_and_organ_blocks.png` | **04** | Sibling-complex hybrid classification diagnostics (`step04d_diagnostic_figures.R`) comparing 7-block MFA contributions, HGB vs. `FriedmanRDA` confusion matrices, LOIO vs. spatial-block CV (`morph_cv_loio_benchmark.csv`), and rare-taxon alert scores |
| `fig05a_ecological_niche_and_rf_importance.png` | **05** | Spatial Block-CV Random Forest non-MEM variable importance across Climatic, Topographic, and Hydro-Edaphic streams (`lithic_outcrop_index` and `wetland_seepage_index` prioritized without `ssurgo_*` fallbacks), top-2 centroid-filtered realized niche space with type overlays, environmental boxplots suppressing Kruskal-Wallis `p`-values (`NA`) on post-selection `Ecotype_*` / `Morphotype_*` facets, and full $N \times N$ `PCA-env` Schoener's $D$ matrix (or IBE distance-decay in $K = 1$ mode) |
| `fig05b_hopkins_circular_phenology.png` | **05** | Active-anthesis (`anthesis_dominance_weight >= 0.20`) DOY vs. latitude regression with periodic weighted Hopkins fitted curve and type overlays, circular polar rose histogram with 1- or 2-component von Mises density curve plus `Delta_BIC` and `Ashman_D`, and taxon-stratified `hopkins_adjusted_doy_resid` (`Delta DOY`) isolation residuals |
| `fig05c_sdm_suitability_and_distribution_map.png` | **05** | Centroid-quarantined US + Canada `EPSG:5070` MaxEnt (`cloglog`) and Spatial RF ensemble suitability maps (`--sdm-plot`, `#EEF4F8` water backdrop, scale bar, north arrow, italicized *Packera* titles, clean + uncertain-coordinate type overlays, plus `~3 km` per-ecotype SDM grids), marginal response curves, spatial-block ROC + Continuous Boyce Index (`r`, AUC, CBI), and multi-taxon ensemble grid |
| `fig05d_geochemistry_lithology_and_substrate_niche.png` | **05** | Substrate, lithology, and hydro-edaphic specialization diagnostics (`step05d_substrate_figures.R`) graphing USGS `DS-801` Ca:Mg/Ni-Cr chemistry, SGMC bedrock contingency residuals, NWI/NWPL wetness fidelity, zero-leakage Darwin Core `habitat_text_class` corroboration, and 5D/6D hypervolume beta decomposition |
| `fig06a_genomic_pcoa_tree_concordance.png` | **06** | Independent Step 06 ordination and tree concordance (Tier 1 NextRAD `ParaLoss-1272`-weighted allele-sharing PCoA with hollow markers, double-ringed type tiers, high-richness legend switching, filtered `>= 50` BS / `>= 0.70` LPP internal node support on `RAxML` trees, `sNMF` bars with hidden dense sample floods above `40`, and italicized focal titles; plus adaptive Tier 2 Hyb-Seq, Tier 3 Sanger/BOLD with `>= 80` 11-mer and `0.80`/`0.85` containment gate lines, and Tier 4 Cytology Gap plates) |
| `fig06b_reticulation_gdi_landscape.png` | **06** | Coalescent delimitation and landscape/reticulation suite (Tier 1 `fineRADstructure` co-ancestry heatmap paired with Tol-Okabe-colored $(h, Q_{12})$ triangle, or intraspecific deme co-ancestry heatmap under `--intraspecific-mode`, alongside $\widehat{gdi}$ intervals with `bf_method` subtitle and ICN axis formatting plus centroid-filtered `FEEMS` / honest `MMRR` variance partition; plus adaptive Tier 2 to 4 layouts) |
| `fig06c_cytonuclear_paralog_cytotype_audit.png` | **06** | Quality and barrier audit plate (Tier 1 diploid-anchored `HDplot` paralog screen with `H_obs = 0.60` and dotted `0.65` `ParaLoss-1272` polyploid threshold, quality-gated `>= 0.80` cpDNA / `>= 0.85` `ITS+waxy` (`>= 80` 11-mers) cytonuclear concordance matrix, `PhyTop` conflict scatter, and `nQuire` cytotype BIC with persistent `[-4, +4]` shaded ambiguous band plus `2x`/`3x+` barrier labels; plus adaptive Tier 2 to 4 layouts) |
| `fig07a_integrative_taxonomic_synthesis.png` | **07** | 5-stage decision-call morphospace (strictly hollow symbols with double-ringed homotypic vs. heterotypic type overlays and automatic `ECT_PC1` vs. `ECT_PC2` Panel A fallback), centroid-quarantined US + Canada `EPSG:5070` Albers contact-zone map with side-by-side split panels for $G = 2$ morphotypes and unfilled outer anchor halos (`O = G1/G2 DNA`, `<> = C1/C2 2n`), 5-stage taxonomic treatment proportions per taxon, and dynamic OOF $\kappa$-weighted Wettstein concordance grid (with italicized focal titles when `--focal-taxon` is set) |
| `fig07b_taxon_complex_delimitation_network.png` | **07** | Ward.D2 clustered multimodal pairwise affinity heatmap ($W_{ij}$ with clean ICN italicized taxon labels and dynamic width scaling above 15 taxa, integrating optional 4th genomic stream `w_geno`) paired with Leiden/consensus community network (or deme IBE network in $K = 1$ mode) encoding intra-complex vs. inter-complex topology and $\log_{10}(N)$ node sizes |
| `fig07c_herbarium_curation_and_type_concordance.png` | **07** | Institutional herbarium curation error breakdown (`step07c_curation_figures.R`), portal metadata lag audit, `Tier_0`/`Tier_1` determiner-tier re-annotation loads, and homotypic versus heterotypic type concordance summaries |

## Repository Structure

```text
Plantmatics/
├── config/
│   ├── __init__.py                                  # Typed configuration package marker
│   └── config.yaml                                  # Central paths, LeafMachine3 settings, and cohort-adaptive bounds
├── docs/
│   ├── TAXONOMIC_SOP.md                             # Complete mathematical, statistical, and botanical SOP (REV5)
│   ├── DATA_DICTIONARY.md                           # SQLite Schema 20261127 table, column, unit, and CSV specifications
│   └── ENVIRONMENTAL_DATA_SOURCES.md                # Pedological, lithological, topographic, and BioClim layer specs
├── data/
│   ├── cytology/                                    # Flat CCDB/ICNA cytotaxonomy staging (.gitkeep tracked; cached CSVs gitignored)
│   ├── genomics/                                    # Relational genomic, public backbone, and skimmed organellar staging (.gitkeep tracked)
│   │   ├── snpsaurus_nextrad/                       # nextRAD VCF, PHYLIP, RAxML tree, barcode keys, stats, and specimen CSV
│   │   ├── nextrad_raw_reads/                       # Per-sample demultiplexed FASTQ archives (*.F.fq.gz, *.F.fq.g)
│   │   ├── public_nuclear_backbone/                 # Dryad ASTRAL-III / ASTRAL-Pro / wASTRAL trees and concatenated alignments
│   │   ├── public_phytop_conflict/                  # Paired PhyTop conflict trees (.tre) and concordance tables (.tsv)
│   │   ├── public_reltime_trees/                    # RelTime divergence-time NEXUS phylogenies
│   │   ├── public_organellar_and_loci/              # Plastomes, nrITS/ETS, nuclear waxy, BOLD barcodes, and skimmed consensus FASTAs
│   │   └── public_catalogs/                         # ENA/SRA run CSV, ParaLoss-1272 locus catalog, Dryad and source JSON manifests
│   └── taxonomy/                                    # Flat CoL WCVP 2232, BHL v3, and NatureServe backbone CSVs (.gitkeep tracked)
├── .agents/
│   └── skills/
│       ├── pipeline-contract-audit/SKILL.md         # Cross-stage SQLite/CSV contract and hygiene audit checks
│       └── write-in-my-voice/SKILL.md               # Writing DNA v5.2 prose and punctuation standard
├── AGENTS.md                                        # Workspace rules, relational schema contracts, and module map
├── CHANGELOG.md                                     # Versioned methodological, figure, and SQLite schema history
├── CITATION.cff                                     # CFF 1.2.0 software and SOP citation metadata
├── CONTRIBUTING.md                                  # Developer environment boundaries, line budgets, and QA gates
├── LICENSE                                          # MIT License + LeafMachine3 AGPL-3.0 and federal data boundary notice
├── README.md                                        # Operational architecture, installation, CLI, and output reference
├── requirements.txt                                 # Primary Python (.venv) orchestration dependencies
├── setup_leafmachine3.sh                            # Automated uv + LeafMachine3 ONNX installer and doctor check
├── run_pipeline.sh                                  # Master run-scoped shell orchestrator (<460 lines; sources scripts/pipeline/sh/pipe_*.sh)
├── resolve_eastern_na_packera.sh                    # Automated Eastern NA genus-wide and per-species monograph wrapper
├── resolve_packera_dubia_complex.sh                 # Automated 6-stage Packera dubia complex-resolution wrapper
├── main.py                                          # Unified Python CLI facade (<360 lines; backed by scripts/pipeline/cli_*.py)
└── scripts/
    ├── core/
    │   ├── config.py                                # Typed PipelineConfig facade (<240 lines) backed by four <440-line config_*.py context, dataclass, and resolver modules
    │   ├── db.py                                    # Transactional SQLite WAL facade (<250 lines) backed by thirteen <450-line db_*.py persistence and purge modules
    │   ├── db_schema.py                             # Schema 20261127 facade (<240 lines) backed by eight <440-line db_schema_*.py DDL and migration modules
    │   ├── db_utils.R                               # R SQLite/DuckDB auto-sourcing facade (<150 lines) backed by fourteen <450-line db_r_*.R bridge modules (incl. db_r_common_utils.R)
    │   ├── harvester.py                             # Step 01 public harvester facade (<450 lines) delegating across nine step01_harvester_*.py submodules
    │   ├── step01_harvester_*.py                    # Nine <450-line Step 01 harvester helpers paired with step01_herbarium_sheet_gate.py, step01_media_qc_cache.py, step01_sernec_dwca_intake.py, and step01_novel_query_utils.py
    │   ├── coord_hygiene_utils.py                   # Herbarium rooftop & county-centroid coordinate quarantine classifier (<260 lines)
    │   ├── step01_biogeography_utils.py             # Config-driven Eastern NA whitelist, orthographic canonicalization, and ecoregion transcontinental gate (<300 lines)
    │   ├── step01_concept_authority_utils.py        # Pre-lumping concept tracking, hybrid-formula gating, and segregate recency caps (<380 lines)
    │   ├── taxonomy_authority.py                    # Step 01 authority facade (<260 lines) backed by modular exsiccatae, thinning, surname, tier, scope, and anchor helpers
    │   ├── epa_ecoregions.py                        # US EPA Level III Ecoregion facade (<390 lines) paired with step01_cec_ecoregion_utils.py (<280 lines)
    │   ├── usda_plants_ranges.py                    # USDA PLANTS and NatureServe facade (<360 lines) backed by six <440-line symbol, parser, cache, spatial-graph, and filter helpers
    │   ├── artifact_manager.py                      # SHA-256 model checkpoint verifier and downloader
    │   ├── io_utils.py                              # Stdlib atomic file writers, flat-path guards, and HTTP helpers
    │   └── logger.py                                # Standardized console and file logger
    ├── data_prep/
    │   ├── 01_voucher_harvester.py                  # Step 01 CLI parser and occurrence harvester entrypoint
    │   ├── download_taxonomic_backbone.py           # Flat CoL WCVP 2232, BHL API v3, and NatureServe Explorer taxonomic backbone fetcher
    │   ├── download_environmental_layers.py         # Automated 19-COG SOLUS100 (anylithicdpt) orchestrator delegating CHELSA/SoilGrids, SGMC, and 3DEP downloads (<480 lines)
    │   ├── env_climate_soil_utils.py                # Automated CHELSA v2.1 (1 km) and SoilGrids 2.0 (0 to 15 cm) raster downloader (<450 lines)
    │   ├── env_sgmc_3dep_utils.py                   # USGS SGMC (.gpkg) builder and cohort-targeted 3DEP 30 m DEM downloader (<480 lines)
    │   ├── repair_environmental_cache.py            # Offline atomic environmental_cache and CSV reconciler/backfiller (<450 lines)
    │   ├── download_geochem_wetland_layers.py       # USGS DS-801 IDW soil geochemistry paired with parallel USFWS NWI and USACE NWPL wetland downloader (<450 lines)
    │   ├── geochem_ds801_utils.py                   # 3D unit-chord scipy cKDTree exact 10 km Haversine IDW soil geochemistry helper (<200 lines)
    │   ├── download_public_packera_sequences.py     # Relational Dryad, NCBI nuccore (plastid/ITS/waxy), ENA/SRA, and BOLD public Packera harvester (<350 lines)
    │   ├── step06_dryad_backbone_utils.py           # Dryad OAuth2 dotenv auth, SHA-256 verification, and relational file routing (<240 lines)
    │   ├── ena_paraloss_discovery.py                # Dynamic ENA tax_tree SRA discovery and Compositae-ParaLoss-1272 locus catalog fetcher (<340 lines)
    │   ├── download_public_cytology.py              # Flat CCDB and NBDC ICNA chromosome harvester, taxon summary builder, and SQLite linker (<420 lines)
    │   ├── step06_cytology_parse_utils.py           # Cytology count parser, label mention extractor, and canonical Senecio-to-Packera resolver (<220 lines)
    │   ├── prune_eastern_cohort.py                  # Non-Eastern NA cohort pruning and orphan voucher cleanup utility
    │   ├── remap_nextrad_and_organellar.py          # Standalone minimap2/bcftools nextRAD outgroup remapper (packera_outgroup_remapped.vcf.gz) and MAFFT organellar MSA builder (<440 lines)
    │   ├── step06_synonym_utils.py                  # Shared Senecio-to-Packera synonymy, stabilized nothospecies (*Packera ×memmingeri*), and open-concept flags (<200 lines)
    │   ├── 06_ingest_genetic_data.py                # Step 06 recursive nextRAD/VCF orchestrator (<500 lines), concept/quarantine propagation, HDplot-before-ploidy + aligned locus_weights.tsv, and G1..G4 linker
    │   ├── step06_sample_metadata_utils.py          # Step 06 sample-ID parsing, asset discovery, stats/key readers, and universal vouchered/unvouchered coordinate quarantine (<460 lines)
    │   ├── step06_public_cohort_ingestor.py         # Step 06 dynamic 4-tier resolver (<450 lines), stage-aware scoping, voucher-routed passive query retention, and genomic_tier_manifest.json writer
    │   ├── step06_public_tree_qc_utils.py           # Unique-tip Newick distance parser and outgroup-exempt >3*MAD rogue-tip screener (<200 lines)
    │   ├── step06_voucher_linker_utils.py           # Step 06 SQLite voucher/concept/cytology prior loaders, exsiccatae indexers, and G1..G4 linker (<460 lines)
    │   ├── step06_vcf_dosage_utils.py               # Step 06 polyploid VCF FORMAT/DS and row-wise mixed-ploidy dosage scaling, companion depth alignment, and organellar loaders (<460 lines)
    │   ├── step06_ploidy_hdplot_utils.py            # Step 06 Beta-Binomial read-bias/overdispersion cytotypes, small-n per-species HDplot with 0.65 ParaLoss-1272 rescue, and unsupervised IteratePopStruct polyRAD dosage (<460 lines)
    │   ├── organellar_cytonuclear_utils.py          # Strict >=0.80 / >=80 11-mer organellar/ITS/waxy containment matcher, ETS filter, and stride-1 plastome index (<300 lines)
    │   └── skim_offtarget_organellar.py             # Optional offline cpDNA/nrITS/waxy FASTQ skimmer (<460 lines) into public_organellar_and_loci/
    ├── vision/
    │   ├── configure_leafmachine3.py                # Generates LM3_settings.local.yaml and resolves ONNX modelhub paths
    │   ├── lm3_compat.py                            # LeafMachine3 compatibility facade (<410 lines) backed by two <400-line step02_lm3_compat_*.py fallback and white-peak/roughness submodules
    │   ├── lm3_data_loader.py                       # Working-frame scale facade (<350 lines) paired with step02_ruler_calibration_io.py (<400 lines)
    │   ├── step02_lm3_native_runner.py              # Stages .webp/.jpg voucher links, emits untouched LM3 settings YAML (green_index white_peak_check), and invokes leafmachine3.machine3 (<440 lines)
    │   ├── step02_lm3_asset_utils.py                # Unscales working-frame polygons, resolves Leaf_Oriented masks, and rolls .h5 ECT matrices to 32x360 .npy (<180 lines)
    │   ├── step02_lm3_db_parceler.py                # Streaming read-only <run_name>.sqlite parceler unscaling boxes, landmarks, 7-pt petiole polyline fallback (has_native_petiole_mask), cordate lengths, and 120-pt k = 1 contours (<420 lines)
    │   ├── step02_lm3_parallel_parceler.py          # Multi-worker fork parceler with /proc/meminfo MemAvailable backpressure and serialized main-process SQLite WAL commits (<220 lines)
    │   ├── step02_botanical_extractors.py           # Interpretable Tier-2 sinus/lobe geometry, vestiture GLCM/LBP/Gabor, root habit, corymb spacing, and phyllary melanism extractors (<460 lines)
    │   ├── step02_conservative_quality_gate.py      # Uniform ConservativeQualityFloor resolution, 10 px/mm focus acuity, and type-exempt screening
    │   ├── step02_vestiture_resolution_gate.py      # Physical-scale interior lamina erosion and acuity gating ahead of surface vestiture extraction
    │   ├── step02_geodesic_plant_height.py          # Dijkstra shortest-path geodesic stem height across UNet++ masks with tape-gap bridging
    │   ├── step02_lm3_petiole_reconcile.py          # Swallowed-petiole and slipped-landmark reconciliation directly from native Petiole masks
    │   ├── step02_packera_organismal_readout.py     # <12% archival tag eviction, DBSCAN ramets, upward stem-bleed/occluded scape guards, <6.0 mm bractlets, photometry & capitula (<410 lines)
    │   ├── leaf_geometry_utils.py                   # Native LM3 geometry delegation (<480 lines), read-only 120-pt tip-up contour export, and 32x360 ECT
    │   ├── organ_crown_metrics.py                   # Ramet clustering and zone facade (<180 lines) backed by seven <470-line clustering and crown-zone submodules
    │   ├── step02_plant_cluster_*.py                # Two <320-line 2D root-anchored DBSCAN attachment and silhouette/bolting-scape merge helpers
    │   ├── step02_rosette_crown_*.py                # Two <410-line sheet-space-guarded 31-keypoint basal pose, native-only petiole width, caudex crown, and occluded-rosette rescue solvers
    │   ├── step02_petiole_scape_metrics.py          # Direct petiole length (with upward stem-bleed guard) and straight/bent scape height estimator (<390 lines)
    │   ├── step02_leaf_zone_*.py                    # Two <470-line vascular-topology organ scoping and shape-free Two-Expert shoot coordinate (s_dev) zone classifiers
    │   ├── capitulum_phenology_classifier.py        # Optical head-staging facade (<360 lines) backed by two <410-line early and late biomarker submodules
    │   ├── step02_capitulum_biomarkers_*.py         # Two <410-line early and late optical biomarker submodules covering pappus plumes alongside corolla and ligule traits
    │   ├── step02_leaf_traits_utils.py              # Read-only enclosed-void and dissected-calibrated white-peak/box-fill QC (<470 lines), Packera base/margin/terminal-lobe traits, and abaxial rosette flagging
    │   ├── step02_nested_sublobe_guard.py           # Deterministic geometric and sheet-mask nested terminal-lobe duplicate guard (<200 lines) wired into live readout and CPU rescoring
    │   ├── step02_photometry_corymb_utils.py        # Wool-preserving 7-key millimeter-calibrated CIELAB photometry (<360 lines) paired with corymb head counting
    │   ├── step02_pipe_*.py                         # Four <400-line Step 02 pipeline helpers covering checkpoint state, reproductive clustering, manifest flush, and CLI args
    │   ├── rescore_step02_qc_and_zones.py           # Read-only CPU rescorer facade (<200 lines) backed by three <430-line step02_rescore_*.py submodules
    │   ├── step02_rescore_*.py                      # Three <430-line CPU rescorer modules for sheet-grouped QC/ruler workers, photometry recomputation, and zone-flip/uncalibrated SQLite sync
    │   ├── audit_morphological_traits.py            # 4-gate Morphological Trait Validity Audit CLI (<300 lines) emitting outputs/trait_validity_audit/ plates and tables
    │   ├── trait_audit_*.py                         # Three <380-line trait validity audit workers (Gate 1/2/4 stats, Gate 3 native machine3 GPU perturbations, 300-DPI PNG plates)
    │   ├── step01_figures.py                        # Step 01 300-DPI PNG cohort biogeography and authority plate (fig01, <320 lines)
    │   ├── step02_figures.py                        # Step 02 300-DPI PNG figure facade (<270 lines) backed by seven <460-line step02_fig_*.py submodules
    │   └── step02_fig_*.py                          # Seven <460-line 300-DPI PNG modules (incl. step02_fig_plate02c.py and step02_fig_parallel_utils.py <240 lines) rendering fig02a to fig02c, ECT exemplars, and sheet overlays
    ├── pipeline/
    │   ├── 01_voucher_harvester.py                  # Step 01 pipeline module alias
    │   ├── 02_segment_and_extract.py                # Step 02 native LM3 execution and SQLite parceling adapter (<340 lines) backed by four step02_pipe_*.py helpers
    │   ├── cli_*.py                                 # Eight <440-line main.py CLI helpers covering run context, env doctor, stage dispatchers, and subcommand parsers
    │   ├── sh/pipe_*.sh                             # Five <440-line run_pipeline.sh shell helpers covering CLI args, purge/env setup, preflight cohorts, and Steps 01 to 04
    │   ├── resolve_eastern_na_packera.py            # Hierarchical Eastern NA monograph runner (<500 lines) propagating --geographic-scope and --gold-only plus 25-column synthesis compiler
    │   ├── resolve_focal_species_complex.py         # 6-stage focal species-complex CLI facade (<340 lines) backed by four <450-line helper modules
    │   ├── step07_focal_cohort_utils.py             # Focal complex taxon slugs, run-ID builders, SQLite triage/complex fetchers, and stage-scoped metric extractors (<450 lines)
    │   ├── step07_focal_stage_runners.py            # 6-stage command builder (--geographic-scope / --gold-only aware) executing 01_eastern_discovery through 06_lineage_diagnosability (<450 lines)
    │   ├── step07_focal_parent_run.py               # Parent directory scaffolding paired with runs/latest_<epithet> updates and focal_complex_run_manifest.json (<260 lines)
    │   └── step07_focal_report_writer.py            # Cross-stage Markdown comparison compiler (stage-scoped species tables) and Stage 06 diagnosability integration summary (<340 lines)
    ├── morphometrics/
    │   ├── 03_fourier_extractor.R                   # Step 03 LM3 EFA QC (<500 lines), upright phase unwinding, zone-stratified MCD, post-MCD OTU-anchored Momocs EFA, smooth unified ECT SVD, and raw B/C vs symmetric A/D export
    │   ├── step03_config_scale_utils.R            # Step 03 YAML/CLI loader (<240 lines), scale provenance gating, trait column constants, and photometry discovery
    │   ├── step03_phase_and_ect_utils.R             # Upright-locked EFA phase unwinding, direct H=1..24 harmonic power calibration, smooth unified [-1, 1] ECT, and -solidity ECT_PC1 sign lock (<360 lines)
    │   ├── step03_ect_traits_utils.R              # Vertex-1 CW ordering (<360 lines), leaf ECT vector extraction, OTU-anchored ECT_PC1..8 SVD, and adaxial/abaxial trait aggregation
    │   ├── step03_multiorgan_export_utils.R         # Step 03 calibrated Tier-2 sheet-organ aggregation, log_centsize_mm, and SQLite/manifest export helpers (<200 lines)
    │   ├── 04_gmm_morphotools.R                     # Step 04 pipeline (<500 lines): min_gold_pure = 15 baselines, soft Student-t weights, marginal RRPP allometry + disparity, nested-covariance ICL-ridgeline GMM, strictly OOF HGB+CDA, conformal OSR, and batch audit
    │   ├── step04_allometry_merger_utils.R          # Step 04 YAML loader (<380 lines), scale gating, efa_qc_pass == 1 manifest merges, Kish-N_eff BIC, and pre-quarantine ANCOVA
    │   ├── step04_trait_projection_utils.R          # Step 04 uncalibrated mm masking (<360 lines), RRPP pairwise disparity & GLS pinning, orthogonal gmm_cols vs expanded cda_cols, shared-subspace projection, and open/hybrid overrides
    │   ├── step04_batch_quarantine_utils.R          # Automated institution batch quarantine (incl. involucre_width_mm), regularized iterative PCA imputation, Escofier-Pagès 7-block MFA, and HGB/Student-t dispatch (<410 lines)
    │   ├── step04_conformal_osr_utils.R             # Mondrian conformal open-set p-values and run-scoped reference resolution over strictly non-SVD morphometric columns (<240 lines)
    │   ├── step04_student_t_weights_utils.R         # Uniroot Fisher-consistent Student-t scatter and continuous soft anchor weights replacing hard MCD truncation (<180 lines)
    │   ├── step04_hgb_student_t_bridge.py           # Native-NaN HistGradientBoostingClassifier with decoupled 5-fold narrow-endemic CV, LOFO temperature calibration, fold-internal EB centering, and FPR<=0.05 OAS FriedmanRDA (<460 lines)
    │   ├── step04_student_t_gmm.py                  # Exact ECM Multivariate Student-t mixture consensus fit in multi-block MFA morphospace
    │   ├── gmm_icl_bootstrap_utils.R                # Step 04 max(Delta_ICL[K>=2]) profiling (<280 lines) and strictly nested-covariance sequential B = 199 bootstrap LRT returning stepped z_eval_mat
    │   ├── authority_weighting_utils.R              # Auto-sourcing authority facade (<140 lines) backed by fifteen <440-line pure-POSIX auth_*.R anchor, EB, sympatric BF CDA, GMM, type-control, and OSR modules
    │   ├── dissected_leaf_utils.R                   # Auto-sourcing dissection facade (<100 lines) backed by five <440-line dissect_*.R harmonic, zone-stratified MCD/ECT, cauline QC, ontogeny BLUP, and PERMANOVA modules
    │   ├── fourier_parallel_utils.R                 # Parallel contour alignment, Step 02 trait delegation, calibrated OTU medians (<500 lines), and harmonic workers
    │   ├── plasticity_mitigation_utils.R            # 10 km spatial demes, homogeneous anthesis-referenced phenophase adjustment, centroid-quarantined centering (<470 lines), and ridgeline merging
    │   ├── pub_figures_utils.R                      # Core figure dispatcher (<420 lines) auto-sourcing pure-POSIX pub_taxon_label_utils.R (<420 lines; (0-1) lithic_outcrop_index label)
    │   ├── pub_ecoregion_manova_utils.R             # Auto-sourcing ecoregion facade (<100 lines) backed by four <420-line pure-POSIX ecoregion_*.R spatial, CDA, MANOVA, and plot modules
    │   └── pub_synthesis_plates.R                   # Step 07 figure dispatch wrappers (<120 lines) sourcing Step 04 EM and trait-merger helpers
    ├── figures/
    │   ├── theme_packera_pub.R                      # Shared 300-DPI PNG theme facade (<400 lines) auto-sourcing icn_palette_utils.R, basemap_exemplar_utils.R, basemap_canonical_na.R, and pub_label_math_utils.R
    │   ├── icn_palette_utils.R                      # Unified 24-hue Tol/Okabe palette, flush nothospecies ICN plotmath, double-ringed type tiers, and legend helpers (<230 lines)
    │   ├── basemap_exemplar_utils.R                 # US + Canada EPSG:5070 basemaps (#EEF4F8 water), scale bar/north arrow, centroid quarantine, and LM3 exemplar loaders (<240 lines)
    │   ├── basemap_canonical_na.R                   # Offline US + Canada admin-1 + Great Lakes EPSG:5070 vector cache, terrestrial SDM masker, and North America locator inset (<260 lines)
    │   ├── pub_label_math_utils.R                   # Non-orphan unit line wrapper, journal p-value formatter, ordination symbol key bar, and plotmath axis formatters (<240 lines)
    │   ├── pub_basemap_py.py                        # Shared Python EPSG:5070 Albers US + Canada + Great Lakes cartography, locator inset, and scale-bar helper (<280 lines)
    │   ├── pub_high_n_plot_utils.R                  # Large-N (N > 400) density contours, centroids, and quantile-interval panel renderer (<485 lines)
    │   ├── step03_figures.R                         # Renders fig03a (with empirical PC1/PC2 leaf strips) and fig03b_topological_ect_and_heteroblasty.png (<385 lines)
    │   ├── step03c_ontogeny_figures.R               # Renders fig03c_ontogenetic_heteroblasty_norms.png across continuous s_dev trajectories (<220 lines)
    │   ├── step04_figures.R                         # Renders fig04a and fig04c (<500 lines) and delegates fig04b to step04b_gmm_cda_panels.R (<260 lines)
    │   ├── step04b_gmm_cda_panels.R                 # Renders fig04b_gmm_cda_morphometrics.png (<260 lines) with 2DeltaBIC, Deme-CDA, and OSR chi-square tail audit
    │   ├── step04d_diagnostic_figures.R             # Renders fig04d_sibling_complex_confusion_and_organ_blocks.png (7-block MFA, HGB/FriedmanRDA & LOIO CV, <280 lines)
    │   ├── step05_figures.R                         # Renders fig05a and fig05b (<500 lines) paired with step05a_overlap_polar_utils.R (<210 lines)
    │   ├── step05_sdm_figures.R                     # Renders terrestrial-masked fig05c_sdm_suitability_and_distribution_map.png (<320 lines) paired with step05c_boyce_inset_utils.R (<180 lines) and step05_ecotype_sdm_fig_utils.R
    │   ├── step05d_substrate_figures.R              # Renders fig05d_geochemistry_lithology_and_substrate_niche.png (DS-801, SGMC, NWI/NWPL, habitat text & 5D hypervolumes, <280 lines)
    │   ├── step06_figures.R                         # Renders Tier 1 fig06a and fig06b (<480 lines) paired with step06_tree_tanglegram_utils.R (<260 lines)
    │   ├── step06_tier_figures.R                    # Renders adaptive Tier 2, Tier 3, and Tier 4 300-DPI PNG plates (fig06a to fig06c, <480 lines)
    │   ├── step06c_figures.R                        # Renders Tier 1 fig06c_cytonuclear_paralog_cytotype_audit.png (<350 lines; HDplot, bipartite cpDNA tanglegram, PhyTop & nQuire)
    │   ├── step07_figures.R                         # Renders fig07a_integrative_taxonomic_synthesis.png (with step07a_montage_utils.R) and delegates fig07b (<420 lines)
    │   ├── step07b_network_figures.R                # Renders fig07b_taxon_complex_delimitation_network.png with ICN axis italics and dynamic width scaling (<320 lines)
    │   ├── step07c_curation_figures.R               # Renders fig07c_herbarium_curation_and_type_concordance.png institutional triage & deduplicated type concordance (<190 lines)
    │   ├── step07_diagnosability_figures.R          # Renders Stage 06 Figure_Lineage_Diagnosability_<Focal_Taxon>.png paired with step07_diagnosability_single_fig.R
    │   ├── step07_infraspecific_figures.R           # Renders Stage 6B Figure_Infraspecific_Resurrection_<Focal_Taxon>.png (<380 lines)
    │   ├── step07_novel_taxa_figures.R              # Renders putative novel taxa Figure_Novel_Taxa_Consensus_Evaluation.png (<320 lines)
    │   ├── monograph_eastern_na_synthesis_fig.py    # Renders Phase C 300-DPI Figure_Monograph_Eastern_NA_Synthesis.png master plate (<330 lines)
    │   ├── regenerate_stage_r_figures.R             # Read-only parallel R stage figure and HTML dashboard regenerator (<380 lines)
    │   └── regenerate_run_figures.py                # Bounded multi-worker in-place figure and HTML regenerator across monograph and focal runs (<300 lines)
    ├── analysis/
    │   ├── 05_multimodal_spatial_rf.R               # Independent Step 05 orchestrator (<500 lines) auto-sourcing modular RF, consensus, pedology, phenology, and SDM helpers
    │   ├── step05_env_raster_extract_utils.R        # Step 05 CHELSA v2.1 / WorldClim / SoilGrids 0 to 15 cm extraction and environmental cache harmonization (<420 lines)
    │   ├── step05_spatial_rf_cv_utils.R             # Step 05 Spatial Block-CV RF, narrow-endemic within-range sub-blocks, MEM decoupling, and standardized passive provenance tags (<500 lines)
    │   ├── step05_consensus_niche_utils.R           # Step 05 Warren PCA-env niche overlap, post-selection Ecotype_* guards, and multimodal conflict synthesis (<500 lines)
    │   ├── step05_config_geo_utils.R                # Step 05 YAML loader (<320 lines), Haversine km matrix, SQLite phenology hydrator, fold-reclustered ecotype ref, and weighted circular tests
    │   ├── step05_layer_hygiene_utils.R             # Step 05 <= 1000 m micro-scale masking, is_fine_edaphic_type_or_anchor_eligible(), and audit-only column registries (<280 lines)
    │   ├── step05_env_outlier_utils.R               # Azonal-aware environmental MCD outlier quarantine, rooftop detection, and 10-column audit CSV exporter (<280 lines)
    │   ├── step05_famd_ecotype_utils.R              # Mixed-data FactoMineR::FAMD (SVD fallback) + ellipsoidal mclust ecotype discovery with n >= 8 rare azonal floor
    │   ├── step05_hypervolume_niche_utils.R         # Native R 5D/6D kernel hypervolumes, Mammola & Cardoso beta decomposition, and Barve M real-raster background sampling
    │   ├── step05_habitat_text_utils.R              # Zero-leakage Darwin Core habitat-text substrate classifier and corroboration reporter
    │   ├── step05_mst_disjunction_utils.R           # Zahn (1971) depth-2 local MST biogeographic sector disjunction audit
    │   ├── step05_ecotype_sdm_utils.R               # Below-species ~3 km per-ecotype SDM surface and marginal response-curve builder
    │   ├── step05_circular_hopkins_models.R         # Circular von Mises Hopkins AICc model selection (M0..M4 incl. M4_Vernal_Photoperiod_Thermal) paired with Rayleigh and Watson-Williams tests (<340 lines)
    │   ├── step05_phenology_ecotypes.R              # Morphometric-independent ecotype_regime discovery (<500 lines), Foliar IBE, and concept quarantine filters
    │   ├── step05_allochronic_pheno_utils.R         # Anthesis-dominance weighted Hopkins phenology (<480 lines) and von Mises bimodality test (test_allochronic_bimodality_von_mises)
    │   ├── step05_type_niche_utils.R                # Basionym-anchored homotypic locus classicus controls (<480 lines) and Passive_Heterotypic_Type_Audit divergence checks
    │   ├── step05_sdm_maxent.R                      # Fold-safe Spatial Block-CV MaxEnt + Spatial RF SDM orchestrator (<500 lines) with held-out-only AUC/CBI evaluation
    │   ├── step05_sdm_engine_utils.R                # ENMeval-style IPP MaxEnt AICc tuner, smooth lithic_outcrop_index raster builder, and terrestrial Haversine accessible background (<500 lines)
    │   ├── edaphic_fine_grain_utils.R               # 0 to 15 cm rhizosphere harmonization, smooth habitat indices, and uncertainty-buffered outcrop extractor (<500 lines)
    │   ├── edaphic_ssurgo_sda_utils.R               # 30 to 50 m focal SSURGO SDA queries (<480 lines), separated outcrop vs. lithic series %, and Blue Ridge/shale-barren rules
    │   ├── edaphic_solus_3dep_utils.R               # SSURGO-primary / SOLUS100 anylithicdpt bedrock extractor, 3DEP microtopography, 500 m TRI/relief, SGMC join, and coastal/Canadian NA cache idempotency (<480 lines)
    │   ├── edaphic_collinearity_contingency_utils.R # AZONAL_POINT_MASS_EXEMPT_COLS screening, Pearson/Spearman collinearity/VIF, and 4-table substrate contingency (<480 lines)
    │   ├── edaphic_geochem_wetland_utils.R          # Step 05/07 USGS DS-801 + NWI/NWPL enrichment, smooth 90 m wetland_seepage_index, and homotypic/heterotypic basionym guard (<340 lines)
    │   ├── 06_genomic_phylogenomics.R               # Independent Step 06 orchestrator (<500 lines), 1-SNP/contig LD thinning, replicate collapsing, ParaLoss-1272 weights, open-set DAPC rejection, 1-SE sNMF, and persist_step06_to_sqlite()
    │   ├── step06_quartet_backbone_utils.R          # Step 06 Tier-2 real gene-tree quartet concordance (qCF), ASTRAL-Pro3/wASTRAL summarization, and genuine DNA FASTA guard (<300 lines)
    │   ├── step06_ld_and_triangulaR_utils.R         # Step 06 1-SNP/contig LD thinning, replicate collapsing, LORO-CV class audit, triangulaR thresholds, Dsuite Dtrios/Fbranch, and vegan partial RDA + dbMEM (<340 lines)
    │   ├── step06_dynamic_tier_engine.R             # Step 06 public Hyb-Seq (Tier 2), Sanger/BOLD MultiLocus (Tier 3), G1_Exsiccatae_Isoduplicate retention, and Cytology Gap (Tier 4) engine (<470 lines)
    │   ├── step06_phylogenomics_utils.R             # Step 06 weighted distance, Gower OOS PCoA projection, simplex admixture, DAPC, and quality-gated cytonuclear reconciliation (<480 lines)
    │   ├── step06_model_selection.R                 # Step 06 weighted 5-fold masked cross-entropy sNMF K CV, Ledoit-Wolf shrinkage, and ML/ME tree adequacy checks (<380 lines)
    │   ├── step06_public_backbone.R                 # Public ASTRAL/plastome backbone concordance, PhyTop conflict metrics, and organellar placement coordinator (<360 lines)
    │   ├── step06_organellar_containment.R          # Skimmed FASTA >=0.80 / >=80 11-mer containment matcher (.match_skimmed_organellar_11mers, <200 lines)
    │   ├── step06_rogue_sequence_qc.R               # Public Newick rogue-tip pruning & 11-mer GenBank FASTA contaminant quarantine (<320 lines)
    │   ├── step06_reticulation_coancestry.R         # Step 06 fineRADstructure coancestry and weighted 7-model AICc + BH-LRT (h, Q12) hybrid classes (<500 lines)
    │   ├── step06_fbranch_quartets.R                # Step 06 tree-guided f_b jackknife and continuous-dosage 16-quartet G-test gated SNPs2CF/SNaQ helpers (<380 lines)
    │   ├── step06_coalescent_models.py              # Step 06 4-state IUPAC heterozygote BIC/+G4/+ASC substitution model selection and coalescent introgression Bayes factors (<420 lines)
    │   ├── step06_coalescent_alignment_utils.py     # Step 06 alignment parsing, replicate collapsing, dual-allele multi-sample SVDquartets bootstrap, and BPP export (<480 lines)
    │   ├── step06_coalescent_delimitation.py        # Step 06 invariant-site coalescent delimitation orchestrator paired with single-individual and polyploid gdi guards (<500 lines)
    │   ├── step06_spatial_landscape_genomics.R      # Step 06 small-n guardrail, centroid/uncertainty-quarantined %.5f_%.5f smooth-index nested MMRR (honest IBD_only), and FEEMS CV (<380 lines)
    │   ├── 07_triage_dashboard_synthesis.R          # Step 07 consensus orchestrator (<500 lines) alongside 5-stage matrix and HTML dashboard
    │   ├── step07_ancova_merge_utils.R              # Step 07 modality merger (<490 lines), optimal_K_merged/Boot_LRT anti-inflation, and marginal drop1() institutionCode ANCOVA
    │   ├── step07_hopkins_consensus_utils.R         # Step 07 anthesis-weighted centroid-quarantined Hopkins regression, passive concept anchor filtering, and smooth edaphic z-scores (<320 lines)
    │   ├── step07_consensus_weights_utils.R         # Step 07 OOF Cohen's kappa reliability weights, class-conditional precision maps, and 4-stream simplex scoring (<300 lines)
    │   ├── step07_biogeo_hybrid_utils.R             # Step 07 biogeography priors, Step 01/05 column coalescing, centroid-masked syntopy, and 5-gate hybrid evaluator (<490 lines)
    │   ├── step07_cluster_cohesion_utils.R          # Step 07 Stage 3 spatial-cline screening (centroid-quarantined) and exsiccatae cohesion (<460 lines)
    │   ├── step07_decision_stages_utils.R           # Step 07 Stages 1 to 5 matrix (<490 lines), Rule A heterotypic Type_Synonymy_Candidate routing, and allochronic bimodality gate
    │   ├── step07_postprocess_guards_utils.R        # Step 07 Pass 2 cohort guards (<460 lines), portal lag / range extension flags, hydro-edaphic concordance, and OOP notes
    │   ├── step07_reports_html_utils.R              # Step 07 deterministic PNG figure dispatch (<490 lines) paired with Markdown report and Type_Synonymy_Candidate-enabled HTML writer
    │   ├── step07_spatial_outlier_utils.R           # Species-adaptive 5xIQR/5xMAD + Reverse Jackknife spatial outlier quarantine across Step 07 cohorts
    │   ├── step07_morph_diagnosability_utils.R      # Heteroscedastic Friedman (1989) shrinkage precision paired with multi-organ spatial-block CV diagnosability
    │   ├── step07_novel_query_utils.R               # Interactive open-set Packera sp. nov. query routing and specimen comparison helpers
    │   ├── step07_complex_affinity_utils.R          # Step 07 morphological, smooth-edaphic, active-anthesis phenological, and optional 4th-stream genomic affinity matrices (<450 lines)
    │   ├── step07_deme_propagation_utils.R          # Step 07 centroid-quarantined G1/G2 deme donor index, multi-island ECT_PC1..3 Mahalanobis pools, and sympatry helpers (<260 lines)
    │   ├── step07_organellar_triage_utils.R         # Step 07 quality-gated cpDNA/ITS/waxy polarity and out-of-panel triage signals (<300 lines)
    │   ├── step07_cytology_integration.R            # Step 07 non-circular cytotype linking (<380 lines) alongside .is_step07_calibrated_mm() Gigas audit
    │   ├── step07_genomic_propagation.R             # Step 07 4-tier centroid-quarantined genomic propagation (<400 lines) paired with passive-quarantined Tier_0 calibration
    │   ├── step07_genomic_report_utils.R            # Step 07 Stage 0 genomic_field_triage.csv exporter, cytology summary builder, and Markdown synthesis generator (<320 lines)
    │   ├── genomic_triage_utils.R                   # Step 07 genomic joiner (<320 lines) with G1_Exsiccatae_Isoduplicate replicate ranking, F1 hybrid/gdi helpers, and report auto-sourcing
    │   ├── taxon_complex_discovery_utils.R          # Step 07 POSIX-clean LOO phenology kappa and 3- or 4-stream Leiden/Ward.D2 species-complex delimitation (<480 lines)
    │   ├── step07_lineage_diagnosability.R          # Stage 06 focal lineage diagnosability orchestrator (<300 lines) with >= 85% Sector x Ecotype dedup & Ecotype_Pending_Genomics
    │   └── step07_diagnosability_key_utils.R        # Stage 06 center_stage06_photometry_by_institution(), feature exclusion, pairwise gap tests & dichotomous key builder (<470 lines)
    └── tests/                                       # Parallel stage-aware QA suite (62 <500-line stage-aligned test_*.py modules covering Steps 01 to 07, SQLite, CLI, FSUS keys, parallel 1-vs-N parity, and 300-DPI PNG figure contracts; orchestrated by run_audit.py with _audit_parallel_utils.py, _sqlite_test_fixtures.py, _r_session.py/_r_session_preload.py, and centralized AST/POSIX/domain hygiene via test_code_hygiene.py and _hygiene_specs.py)
```

## Verification, Reproducibility, and Troubleshooting

Developer workflow conventions, R script line-count budgets, and pre-commit QA rules are documented in [`CONTRIBUTING.md`](CONTRIBUTING.md).

### Running the Automated Audit Suite

```bash
# Run the full parallel hermetic Python + warm-R suite including canonical 300-DPI PNG plates
.venv/bin/python scripts/tests/run_audit.py

# Run all Python, SQLite, and warm-R statistical checks while skipping 300-DPI PNG rendering
.venv/bin/python scripts/tests/run_audit.py --skip-figures

# Run rapid Python-only preflight checks (skips Rscript workers cleanly)
.venv/bin/python scripts/tests/run_audit.py --fast

# Run only hygiene + stage suites impacted by current git changes, or opt into live DB / deep calibration
.venv/bin/python scripts/tests/run_audit.py --changed
.venv/bin/python scripts/tests/run_audit.py --live-data --deep-statistical

# Or run a targeted test module via unittest
.venv/bin/python -m unittest scripts/tests/test_code_hygiene.py
```

### Reproducibility Guarantees
* **Deterministic Seeding Without Global RNG Corruption:** Step 03 through Step 07 Complex Discovery isolate random number generator state (`on.exit` `.Random.seed` restoration around permutation and `igraph` community calls) so stochastic permutations remain reproducible under `--seed`.
* **Zero Silent Synthetic Fallbacks:** When `demo` mode is off (`--demo` omitted), empty SOLUS100 or 3DEP directories return honest `NA` columns and never fabricate synthetic environmental values, whereas `--demo` runs isolate all SQLite writes inside `demo_ephemeral.sqlite`.

### Common Troubleshooting
* **`CUDAExecutionProvider` Missing During Step 02:** Run `LeafMachine3/.venv/bin/python -c "import onnxruntime as ort; print(ort.get_available_providers())"`. If only `CPUExecutionProvider` appears on a machine with an NVIDIA GPU, re-run `bash setup_leafmachine3.sh` after confirming `nvidia-smi` succeeds.
* **Missing GDAL / PROJ / HarfBuzz Headers During R Package Compilation:** Install `libgdal-dev`, `libgeos-dev`, `libproj-dev`, `libudunits2-dev`, `libharfbuzz-dev`, and `libfribidi-dev` via `apt-get` (or `brew install pkg-config gdal geos proj udunits` on macOS) before installing `sf` paired with `terra` plus `ragg`.
* **Refreshing Downstream Analyses After Re-Curation:** Run `./run_pipeline.sh --purge-runs-only` (followed by `./run_pipeline.sh --skip-harvest --start-step 3` or `bash resolve_packera_dubia_complex.sh --skip-harvest`) to start a clean Tier B run from existing Step 02 contours and ECT arrays without repeating image downloads or GPU segmentation. To recalibrate leaf zones paired with read-only void QC and `bbox_x1..bbox_y2`-backed photometry across already segmented sheets on CPU before purging Tier B runs, execute `.venv/bin/python scripts/vision/rescore_step02_qc_and_zones.py --db data/plantmatics.sqlite --data-dir data --recompute-photometry`.

## Acknowledgments and Upstream Attribution

Plantmatics builds directly on the open-source herbarium computer vision ecosystem created by **William N. Weaver** (University of Michigan) and **Stephen A. Smith**. Step 02 executes **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** ([leafmachine.org](https://leafmachine.org)) strictly untouched as its vision engine for organ detection and instance leaf segmentation paired with 31-keypoint pose skeletons and ruler calibration. It also relies directly on LeafMachine3's `UNet++` specimen cleanup and Euler Characteristic Transform extraction. Optional local *Packera*-adapted ONNX checkpoints derive via transfer learning from William N. Weaver's pinned open-weight models published on [Hugging Face (`phyloforfun`)](https://huggingface.co/phyloforfun). I am grateful to William N. Weaver for making LeafMachine3 and its pretrained checkpoints openly available to the herbarium systematics community.

I also acknowledge Dr. Alan S. Weakley and the University of North Carolina at Chapel Hill Herbarium (`NCU`) for taxonomic guidance and curation access. Steps 01 through 06 likewise depend on open biodiversity and geospatial data providers including GBIF and iDigBio alongside USDA-NRCS SOLUS100 and SSURGO, plus USGS `DS-801` paired with USFWS NWI and the Moore-Pollard et al. (2026) *Packera* phylogenomic backbone.

## License and Citation

Pipeline orchestration, morphometric modeling, spatial niche analysis, and taxonomic synthesis code in **Plantmatics** (`https://github.com/Plantatsrophe/Plantmatics`) are released under the [MIT License](LICENSE). **[LeafMachine3](https://github.com/Gene-Weaver/LeafMachine3)** (William N. Weaver, `https://leafmachine.org`) is distributed separately under the GNU Affero General Public License v3.0 (`AGPL-3.0-only`) and is installed externally via `setup_leafmachine3.sh` without modifying upstream source code.

Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff). When citing this pipeline or its Step 02 computer vision outputs, cite [`docs/TAXONOMIC_SOP.md`](docs/TAXONOMIC_SOP.md) (`UNC-BOT-SOP-2026-04-REV5`) alongside both LeafMachine references requested by William N. Weaver:
* Weaver, W. N., & Smith, S. A. (2023). From leaves to labels: Building modular machine learning networks for rapid herbarium specimen analysis with LeafMachine2. *Applications in Plant Sciences*, 11(5), e11548. https://doi.org/10.1002/aps3.11548
* Weaver, W. N. (2026). LeafMachine3. https://github.com/Gene-Weaver/LeafMachine3 (https://leafmachine.org)

For topological ECT shape descriptors, cite Ayub et al. (2026; `doi: 10.64898/2026.04.13.718293`). For public *Packera* phylogenomic backbones and complete plastomes consumed by Step 06, cite Moore-Pollard, Ellestad, and Mandel (2026, *Systematic Biology*, `doi: 10.1093/sysbio/syag041`; Dryad dataset `doi: 10.5061/dryad.bg79cnppn`). For public nrITS/ETS and nuclear `waxy` reference alignments, cite Boufford et al. (2014, *Systematic Botany*) alongside Bain and Golden (2000) and Pelser et al. (2007).
