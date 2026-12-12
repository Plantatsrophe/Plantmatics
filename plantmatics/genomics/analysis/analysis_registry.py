"""Declarative 21-module genetic analysis catalog, 6 presets, and capability compatibility gate (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from plantmatics.core.runtime.io_utils import resolve_bio_binary

BUNDLED_BIO_TOOLCHAIN: Tuple[str, ...] = (
    "mafft",
    "iqtree2",
    "astral-pro3",
    "Dsuite",
    "bpp",
    "minimap2",
    "samtools",
    "bcftools",
)

GENETIC_ANALYSIS_GROUPS: Tuple[Dict[str, str], ...] = (
    {"id": "qc_alignment_ploidy", "title": "1. QC, Alignment & Ploidy Screening"},
    {"id": "structure_diversity", "title": "2. Population Structure, Ordination & Diversity"},
    {"id": "phylogenetics", "title": "3. Phylogenetics & Gene-Tree Concordance"},
    {"id": "hybrids_reticulation", "title": "4. Hybridization, Reticulation & Cytonuclear Audit"},
    {"id": "coalescent_evomodes", "title": "5. Multispecies Coalescent & Evolutionary Modes"},
    {"id": "landscape_synthesis", "title": "6. Landscape Genomics & Step 07 Handoff"},
)


@dataclass(frozen=True)
class GeneticAnalysisSpec:
    """Metadata, mathematical requirements, and parameter schema for one selectable Step 06 module."""

    analysis_id: str
    group_id: str
    title: str
    description: str
    required_any_capabilities: Tuple[str, ...] = ()
    required_all_capabilities: Tuple[str, ...] = ()
    min_samples: int = 3
    min_taxa: int = 1
    min_loci: int = 0
    requires_outgroup: bool = False
    prerequisites: Tuple[str, ...] = ()
    optional_binary: str = ""
    runtime_tier: str = "fast"
    default_params: Dict[str, Any] = field(default_factory=dict)
    param_schema: Tuple[Dict[str, Any], ...] = ()
    inapplicable_hint: str = ""

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        for k in ("required_any_capabilities", "required_all_capabilities", "prerequisites", "param_schema"):
            d[k] = list(d[k])
        return d


GENETIC_ANALYSIS_CATALOG: Tuple[GeneticAnalysisSpec, ...] = (
    # Group 1: QC, Alignment & Ploidy
    GeneticAnalysisSpec(
        "qc_missing_and_maf", "qc_alignment_ploidy",
        "Sample & Locus QC, MAF & Replicate Concordance",
        "Filters high-missingness samples/loci, enforces minor-allele frequency floors, and scores biological replicate agreement.",
        required_any_capabilities=("variant_matrix", "alignment_set", "ssr_markers", "aflp_markers"),
        min_samples=2,
        default_params={"max_missing_rate": 0.40, "min_maf": 0.02},
        param_schema=(
            {"key": "max_missing_rate", "label": "Max Missingness", "type": "number", "min": 0.05, "max": 0.95, "step": 0.05},
            {"key": "min_maf", "label": "Min Allele Freq (MAF)", "type": "number", "min": 0.0, "max": 0.25, "step": 0.01},
        ),
        inapplicable_hint="Requires variant calls, DNA alignments, SSR, or AFLP markers.",
    ),
    GeneticAnalysisSpec(
        "auto_align_and_trim", "qc_alignment_ploidy",
        "Multiple Sequence Alignment & Gap Trimming",
        "Aligns unaligned FASTA or .ab1 chromatogram sequences in parallel with MAFFT and trims gappy columns.",
        required_all_capabilities=("alignment_set",),
        min_samples=2,
        optional_binary="mafft",
        runtime_tier="moderate",
        default_params={"trim_gap_fraction": 0.50, "ab1_min_qual": 20},
        param_schema=(
            {"key": "trim_gap_fraction", "label": "Max Column Gap Fraction", "type": "number", "min": 0.1, "max": 0.95, "step": 0.05},
            {"key": "ab1_min_qual", "label": "Sanger .ab1 Min Phred Q", "type": "number", "min": 10, "max": 40, "step": 2},
        ),
        inapplicable_hint="Requires DNA sequences or Sanger .ab1 chromatogram files.",
    ),
    GeneticAnalysisSpec(
        "hdplot_paralog_filter", "qc_alignment_ploidy",
        "HDplot Paralog & Homeolog Screening",
        "Screens collapsed paralogs using heterozygosity (H) and allele read-ratio deviation (D) before ploidy calling.",
        required_all_capabilities=("variant_matrix", "read_depths"),
        min_samples=4,
        prerequisites=("qc_missing_and_maf",),
        default_params={"max_het_h": 0.60, "max_abs_d": 4.0},
        param_schema=(
            {"key": "max_het_h", "label": "Max Heterozygosity H", "type": "number", "min": 0.3, "max": 0.95, "step": 0.05},
            {"key": "max_abs_d", "label": "Max |D| Read Ratio Z", "type": "number", "min": 1.5, "max": 10.0, "step": 0.5},
        ),
        inapplicable_hint="Requires allele read depths (AD or RO/AO) in VCF.",
    ),
    GeneticAnalysisSpec(
        "ploidy_cytotype_inference", "qc_alignment_ploidy",
        "Ploidy Inference & Cytology Reconciliation",
        "Infers cytotypes from Beta-Binomial/nQuire allele balance, polyploid dosages, and flow-cytometry or CCDB priors.",
        required_any_capabilities=("read_depths", "bam_reads", "cytology_table", "polyploid_gt"),
        min_samples=2,
        runtime_tier="moderate",
        default_params={"use_cytology_priors": True},
        param_schema=({"key": "use_cytology_priors", "label": "Anchor With Cytology / CCDB Priors", "type": "boolean"},),
        inapplicable_hint="Requires allele read depths, BAM files, polyploid genotypes, or a cytology/flow-cytometry table.",
    ),
    GeneticAnalysisSpec(
        "ld_thinning_contig", "qc_alignment_ploidy",
        "Linkage Pruning (1 SNP per Contig)",
        "Retains one highest-information SNP per contig or window to satisfy unlinked-site assumptions.",
        required_all_capabilities=("variant_matrix", "contig_positions"),
        min_samples=3, min_loci=10,
        prerequisites=("qc_missing_and_maf",),
        default_params={"max_snps_per_contig": 1},
        param_schema=({"key": "max_snps_per_contig", "label": "SNPs per Contig", "type": "number", "min": 1, "max": 5, "step": 1},),
        inapplicable_hint="Requires a variant matrix with contig/chromosome positions.",
    ),
    # Group 2: Structure & Diversity
    GeneticAnalysisSpec(
        "distance_pcoa_pam", "structure_diversity",
        "Genetic Distance Matrix, PCoA & PAM Clustering",
        "Computes allele-sharing, Bruvo (SSR), Jaccard (AFLP), or DNA distances with PCoA ordination and PAM medoids.",
        required_any_capabilities=("variant_matrix", "alignment_set", "ssr_markers", "aflp_markers", "distance_matrix", "tree_set"),
        min_samples=3,
        default_params={"pcoa_axes": 5, "ssr_repeat_motif": 2},
        param_schema=(
            {"key": "pcoa_axes", "label": "PCoA Axes", "type": "number", "min": 2, "max": 10, "step": 1},
            {"key": "ssr_repeat_motif", "label": "SSR Repeat Motif (bp)", "type": "number", "min": 1, "max": 6, "step": 1},
        ),
        inapplicable_hint="Requires at least 3 samples with variants, sequences, SSR/AFLP markers, trees, or a distance matrix.",
    ),
    GeneticAnalysisSpec(
        "popgen_diversity_fst", "structure_diversity",
        "Genetic Diversity (Ho, He, FIS, pi, Tajima D), FST & AMOVA",
        "Calculates per-taxon diversity, inbreeding, nucleotide diversity, pairwise Hudson/Weir-Cockerham FST, and AMOVA.",
        required_any_capabilities=("variant_matrix", "alignment_set", "ssr_markers"),
        min_samples=4,
        prerequisites=("qc_missing_and_maf",),
        default_params={"n_amova_perms": 199},
        param_schema=({"key": "n_amova_perms", "label": "AMOVA Permutations", "type": "number", "min": 49, "max": 999, "step": 50},),
        inapplicable_hint="Requires at least 4 samples with variants, alignments, or microsatellite loci.",
    ),
    GeneticAnalysisSpec(
        "admixture_k_ibd_gate", "structure_diversity",
        "Ancestry / Admixture K Selection + Spatial IBD Gate",
        "Selects optimal ancestry clusters (K) via cross-entropy or imports .Q files, gated against isolation-by-distance.",
        required_any_capabilities=("variant_matrix", "ssr_markers", "aflp_markers", "precomputed_q"),
        min_samples=4,
        runtime_tier="moderate",
        default_params={"k_max": 8, "apply_ibd_gate": True},
        param_schema=(
            {"key": "k_max", "label": "Maximum K", "type": "number", "min": 2, "max": 15, "step": 1},
            {"key": "apply_ibd_gate", "label": "Spatial IBD Clinal Gate", "type": "boolean"},
        ),
        inapplicable_hint="Requires >= 4 samples with variant/marker data or a precomputed .Q ancestry file.",
    ),
    GeneticAnalysisSpec(
        "loro_shrinkage_dapc_osr", "structure_diversity",
        "Out-of-Fold Shrinkage DAPC & Open-Set Novelty Gate",
        "Runs replicate-blocked shrinkage DAPC (K-1 cap, temperature calibration) and orthogonal-subspace novel-taxon rejection.",
        required_any_capabilities=("variant_matrix", "alignment_set", "ssr_markers", "aflp_markers", "distance_matrix"),
        min_samples=4, min_taxa=2,
        prerequisites=("distance_pcoa_pam",),
        default_params={"dapc_max_axes": 5},
        param_schema=({"key": "dapc_max_axes", "label": "Max Discriminant Axes", "type": "number", "min": 1, "max": 10, "step": 1},),
        inapplicable_hint="Requires >= 4 samples across at least 2 named reference taxa.",
    ),
    GeneticAnalysisSpec(
        "finerad_coancestry", "structure_diversity",
        "Microhaplotype / SNP Coancestry Matrix",
        "Computes nearest-neighbor shared-ancestry coancestry blocks and lineage exclusivity clusters.",
        required_all_capabilities=("variant_matrix",),
        min_samples=4, min_loci=30,
        prerequisites=("qc_missing_and_maf",),
        runtime_tier="moderate",
        inapplicable_hint="Requires a variant matrix with at least 30 loci across >= 4 samples.",
    ),
    # Group 3: Phylogenetics
    GeneticAnalysisSpec(
        "ml_trees_concat_and_gene", "phylogenetics",
        "ML Concatenated & Per-Locus Gene Trees (IQ-TREE 2)",
        "Infers maximum-likelihood concatenated and per-locus trees with ModelFinder and ultrafast bootstrap support.",
        required_any_capabilities=("alignment_set", "variant_matrix"),
        min_samples=4,
        optional_binary="iqtree2",
        runtime_tier="heavy",
        default_params={"substitution_model": "MFP", "ufboot_reps": 1000},
        param_schema=(
            {"key": "substitution_model", "label": "Substitution Model", "type": "select", "options": ["MFP", "GTR+G", "HKY+G", "JC"]},
            {"key": "ufboot_reps", "label": "Bootstrap Replicates", "type": "number", "min": 100, "max": 2000, "step": 100},
        ),
        inapplicable_hint="Requires >= 4 samples with DNA alignments or SNP variants.",
    ),
    GeneticAnalysisSpec(
        "coalescent_species_tree", "phylogenetics",
        "Coalescent Species Tree & Quartet Concordance (ASTRAL-Pro3)",
        "Summarizes multi-locus gene trees into a coalescent species tree with gene/site concordance factors (gCF/sCF).",
        required_any_capabilities=("multi_locus_alignments", "multi_gene_trees"),
        min_samples=4,
        optional_binary="astral-pro3",
        runtime_tier="moderate",
        inapplicable_hint="Requires >= 3 locus alignments or a multi-tree gene-tree file (>= 3 trees).",
    ),
    GeneticAnalysisSpec(
        "single_locus_barcode_delim", "phylogenetics",
        "DNA Barcode Gap, Monophyly & ASAP Distance Clustering",
        "Evaluates intraspecific vs. interspecific barcode gap ratios, reciprocal monophyly, and ASAP-style distance partitions.",
        required_all_capabilities=("alignment_set",),
        min_samples=4, min_taxa=2,
        default_params={"distance_model": "K80"},
        param_schema=({"key": "distance_model", "label": "DNA Distance Model", "type": "select", "options": ["K80", "TN93", "raw"]},),
        inapplicable_hint="Requires DNA alignments spanning at least 2 taxa (>= 4 sequences).",
    ),
    # Group 4: Hybrids & Reticulation
    GeneticAnalysisSpec(
        "hybrid_triangle_h_q12", "hybrids_reticulation",
        "Hybrid Index (h) vs. Heterozygosity (Q12) Triangle",
        "Classifies F1, F2, backcrosses, and divergent non-hybrid lineages using parental allele frequency triangles.",
        required_all_capabilities=("codominant_variants",),
        min_samples=5, min_taxa=2, min_loci=10,
        prerequisites=("qc_missing_and_maf",),
        default_params={"min_parental_delta": 0.50},
        param_schema=({"key": "min_parental_delta", "label": "Min Parental Allele Delta", "type": "number", "min": 0.25, "max": 0.95, "step": 0.05},),
        inapplicable_hint="Requires codominant variants (SNPs or SSRs, >= 10 loci) across at least 2 parental taxa.",
    ),
    GeneticAnalysisSpec(
        "fbranch_introgression", "hybrids_reticulation",
        "Patterson's D, f4-Ratio & f-branch Introgression",
        "Tests localized reticulation across species-tree branches using tree-guided ABBA-BABA statistics.",
        required_all_capabilities=("biallelic_snps", "outgroup"),
        min_samples=4, min_taxa=4, min_loci=20,
        requires_outgroup=True,
        prerequisites=("qc_missing_and_maf",),
        optional_binary="Dsuite",
        runtime_tier="moderate",
        inapplicable_hint="Requires biallelic SNPs (>= 20 loci), at least 4 taxa, and an assigned Outgroup.",
    ),
    GeneticAnalysisSpec(
        "quartet_reticulation_gamma", "hybrids_reticulation",
        "Quartet Concordance & Minor Inheritance (gamma)",
        "Computes unrooted quartet concordance factors and SNaQ-style minor hybrid inheritance proportions.",
        required_any_capabilities=("biallelic_snps", "multi_gene_trees"),
        min_samples=4, min_taxa=4,
        runtime_tier="moderate",
        inapplicable_hint="Requires biallelic SNPs or multi-locus gene trees across >= 4 taxa.",
    ),
    GeneticAnalysisSpec(
        "cytonuclear_discordance", "hybrids_reticulation",
        "Cytonuclear Discordance Audit (Nuclear vs. Plastid / ITS)",
        "Compares nuclear vs. organellar/nrDNA topologies (RF distance and per-sample mismatch) to flag chloroplast capture.",
        required_all_capabilities=("multi_compartment",),
        min_samples=3,
        inapplicable_hint="Requires data from at least 2 distinct compartments (for example nuclear + plastid or ITS).",
    ),
    # Group 5: Coalescent & Evolutionary Modes
    GeneticAnalysisSpec(
        "coalescent_gdi_and_bpp", "coalescent_evomodes",
        "Bidirectional Coalescent gdi, SVDquartets & Optional BPP",
        "Estimates genealogical divergence (gdi = 1 - exp(-2*tau/theta)), contig-split OOF gdi, and optional BPP Bayes factors.",
        required_any_capabilities=("invariant_sites", "biallelic_snps"),
        min_samples=4, min_taxa=2,
        optional_binary="bpp",
        runtime_tier="heavy",
        default_params={"run_bpp_mcmc": False, "n_bootstrap_loci": 100},
        param_schema=(
            {"key": "run_bpp_mcmc", "label": "Run Full BPP MCMC (Slower)", "type": "boolean"},
            {"key": "n_bootstrap_loci", "label": "Locus Bootstraps", "type": "number", "min": 20, "max": 500, "step": 20},
        ),
        inapplicable_hint="Requires alignments with invariant sites or biallelic SNP data across >= 2 taxa.",
    ),
    GeneticAnalysisSpec(
        "evolutionary_mode_engine", "coalescent_evomodes",
        "Vascular Evolutionary Mode Engine (MSC / Allopolyploid / Clonal / Syngameon)",
        "Diagnoses or applies sexual MSC, allopolyploid subgenome additivity, apomictic MLG, or homoploid syngameon delimitation.",
        required_any_capabilities=("variant_matrix", "ssr_markers", "alignment_set"),
        min_samples=4,
        default_params={"evolutionary_mode": "auto"},
        param_schema=({
            "key": "evolutionary_mode", "label": "Evolutionary Mode", "type": "select",
            "options": ["auto", "bifurcating_sexual_msc", "allopolyploid_subgenome_reticulation", "apomictic_clonal_microspecies", "homoploid_syngameon"],
        },),
        inapplicable_hint="Requires >= 4 samples with variants, SSRs, or DNA alignments.",
    ),
    # Group 6: Landscape & Step 07 Export
    GeneticAnalysisSpec(
        "landscape_mmrr_feems", "landscape_synthesis",
        "Spatial Landscape Genomics (Mantel, MMRR IBD vs. IBE & Migration)",
        "Partitions genetic divergence into Isolation-by-Distance vs. Isolation-by-Environment and maps migration corridors.",
        required_all_capabilities=("georeferenced_samples",),
        required_any_capabilities=("variant_matrix", "alignment_set", "ssr_markers", "aflp_markers", "distance_matrix"),
        min_samples=6,
        prerequisites=("distance_pcoa_pam",),
        runtime_tier="moderate",
        default_params={"n_permutations": 499},
        param_schema=({"key": "n_permutations", "label": "MMRR Permutations", "type": "number", "min": 99, "max": 1999, "step": 100},),
        inapplicable_hint="Requires at least 6 georeferenced samples linked to coordinates.",
    ),
    GeneticAnalysisSpec(
        "step07_congruence_export", "landscape_synthesis",
        "Multimodal Congruence, Step 07 SQLite Handoff & Adaptive 300-DPI Plates",
        "Exports genomic assignments into SQLite Schema 20261127 for Step 07 synthesis and renders selected-only 300-DPI PNG plates.",
        required_any_capabilities=("variant_matrix", "alignment_set", "tree_set", "distance_matrix", "precomputed_q", "cytology_table"),
        min_samples=1,
        inapplicable_hint="Requires at least one parsed genetic or cytological input.",
    ),
)

_SPEC_BY_ID: Dict[str, GeneticAnalysisSpec] = {s.analysis_id: s for s in GENETIC_ANALYSIS_CATALOG}

GENETIC_ANALYSIS_PRESETS: Tuple[Dict[str, Any], ...] = (
    {
        "preset_id": "auto_recommended",
        "title": "Auto-Recommended",
        "subtitle": "Enables every scientifically valid analysis for your detected files.",
        "analysis_ids": [s.analysis_id for s in GENETIC_ANALYSIS_CATALOG],
    },
    {
        "preset_id": "fast_triage",
        "title": "Fast Triage",
        "subtitle": "Rapid QC, PCoA, DAPC, barcode gap, and Step 07 voucher triage (< 1 min).",
        "analysis_ids": [
            "qc_missing_and_maf", "auto_align_and_trim", "distance_pcoa_pam",
            "loro_shrinkage_dapc_osr", "single_locus_barcode_delim", "step07_congruence_export",
        ],
    },
    {
        "preset_id": "popgen_hybrids",
        "title": "PopGen & Hybrids",
        "subtitle": "Paralog screen, ploidy, FST/diversity, Admixture K, hybrid triangle, f-branch, and MMRR.",
        "analysis_ids": [
            "qc_missing_and_maf", "hdplot_paralog_filter", "ploidy_cytotype_inference", "ld_thinning_contig",
            "distance_pcoa_pam", "popgen_diversity_fst", "admixture_k_ibd_gate", "loro_shrinkage_dapc_osr",
            "finerad_coancestry", "hybrid_triangle_h_q12", "fbranch_introgression", "landscape_mmrr_feems",
            "step07_congruence_export",
        ],
    },
    {
        "preset_id": "phylogenomics_msc",
        "title": "Phylogenomics & MSC",
        "subtitle": "MAFFT alignment, IQ-TREE 2, ASTRAL species tree, quartets, cytonuclear audit, and gdi/BPP.",
        "analysis_ids": [
            "qc_missing_and_maf", "auto_align_and_trim", "distance_pcoa_pam", "ml_trees_concat_and_gene",
            "coalescent_species_tree", "single_locus_barcode_delim", "quartet_reticulation_gamma",
            "cytonuclear_discordance", "coalescent_gdi_and_bpp", "step07_congruence_export",
        ],
    },
    {
        "preset_id": "polyploid_clonal",
        "title": "Polyploid & Clonal",
        "subtitle": "Ploidy/cytology reconciliation, SSR/SNP distances, hybrid index, and 4 vascular evolutionary modes.",
        "analysis_ids": [
            "qc_missing_and_maf", "hdplot_paralog_filter", "ploidy_cytotype_inference", "distance_pcoa_pam",
            "popgen_diversity_fst", "admixture_k_ibd_gate", "hybrid_triangle_h_q12",
            "cytonuclear_discordance", "evolutionary_mode_engine", "step07_congruence_export",
        ],
    },
    {
        "preset_id": "prebuilt_import",
        "title": "Import Pre-Built Only",
        "subtitle": "Ingest external trees, .Q matrices, distances, or cytology straight into Step 07 synthesis.",
        "analysis_ids": [
            "distance_pcoa_pam", "admixture_k_ibd_gate", "coalescent_species_tree",
            "cytonuclear_discordance", "ploidy_cytotype_inference", "step07_congruence_export",
        ],
    },
)


def get_analysis_spec(analysis_id: str) -> Optional[GeneticAnalysisSpec]:
    return _SPEC_BY_ID.get(str(analysis_id).strip())


def detect_bundled_bio_toolchain() -> Dict[str, Dict[str, Any]]:
    """Report availability of all 8 bundled bioinformatics binaries."""
    out: Dict[str, Dict[str, Any]] = {}
    for name in BUNDLED_BIO_TOOLCHAIN:
        resolved = resolve_bio_binary(name)
        out[name] = {"available": bool(resolved), "path": str(resolved) if resolved else ""}
    return out


def evaluate_analysis_compatibility(
    profile: Mapping[str, Any],
    *,
    toolchain: Optional[Mapping[str, Mapping[str, Any]]] = None,
) -> List[Dict[str, Any]]:
    """Evaluate mathematical applicability, lock reasons, and cautions for all 21 analyses."""
    caps = set(profile.get("capabilities") or [])
    n_samp = int(profile.get("n_samples") or 0)
    n_taxa = int(profile.get("n_taxa") or 0)
    n_loci = int(profile.get("n_loci") or 0)
    has_out = bool(profile.get("has_outgroup"))
    has_inv = bool(profile.get("has_invariant_sites"))
    has_unaln = bool(profile.get("has_unaligned_sequences"))
    tools = toolchain if toolchain is not None else detect_bundled_bio_toolchain()

    results: List[Dict[str, Any]] = []
    for spec in GENETIC_ANALYSIS_CATALOG:
        reasons: List[str] = []
        if spec.required_all_capabilities:
            missing_all = [c for c in spec.required_all_capabilities if c not in caps]
            if missing_all:
                reasons.append(spec.inapplicable_hint or f"Missing required capability: {', '.join(missing_all)}.")
        if spec.required_any_capabilities and not any(c in caps for c in spec.required_any_capabilities):
            reasons.append(spec.inapplicable_hint or f"Requires one of: {', '.join(spec.required_any_capabilities)}.")
        if n_samp < spec.min_samples:
            reasons.append(f"Requires at least {spec.min_samples} active samples (found {n_samp}).")
        if n_taxa < spec.min_taxa:
            reasons.append(f"Requires at least {spec.min_taxa} named taxa (found {n_taxa}).")
        if spec.min_loci > 0 and n_loci < spec.min_loci:
            reasons.append(f"Requires at least {spec.min_loci} loci (found {n_loci}).")
        if spec.requires_outgroup and not has_out:
            reasons.append("Requires at least one Outgroup sample assigned in the Sample Map.")

        applicable = len(reasons) == 0
        caution = ""
        if applicable and spec.analysis_id == "coalescent_gdi_and_bpp" and not has_inv:
            caution = "SNP-only input lacks invariant sites: results carry an ascertainment-bias stamp."
        if applicable and spec.analysis_id == "auto_align_and_trim" and not has_unaln:
            caution = "All loaded alignments already have uniform lengths (will only trim gappy columns if enabled)."

        bin_avail = True
        if spec.optional_binary:
            bin_avail = bool((tools.get(spec.optional_binary) or {}).get("available", False))

        rec = applicable and not (spec.analysis_id == "auto_align_and_trim" and not has_unaln)
        item = spec.to_dict()
        item.update({
            "applicable": applicable,
            "recommended": rec,
            "locked_reason": reasons[0] if reasons else "",
            "caution_note": caution,
            "binary_available": bin_avail,
            "engine_mode": (f"Native ({spec.optional_binary})" if (spec.optional_binary and bin_avail) else "Built-in Engine"),
        })
        results.append(item)
    return results
