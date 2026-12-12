"""Canonical 5-layer Molecular IR (`MolecularDatasetBundle`) and capability profiler (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple, Union

import numpy as np
import pandas as pd

from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.genomics.intake.adapters_sequences import (
    ParsedAlignment,
    align_sequences_parallel,
    extract_snps_from_alignments,
    parse_sequence_file,
)
from plantmatics.genomics.intake.adapters_trees_markers import (
    ParsedMarkerDistance,
    ParsedTreeSet,
    parse_aflp_binary_table,
    parse_cytology_table,
    parse_distance_matrix,
    parse_precomputed_q_matrix,
    parse_ssr_table,
    parse_trees_file,
)
from plantmatics.genomics.intake.adapters_variants import ParsedVariantMatrix, parse_variant_file
from plantmatics.genomics.intake.format_sniffer import DetectedGeneticFile, scan_genetic_inputs
from plantmatics.genomics.intake.raw_reads_bridge import RawReadsPlan, inspect_raw_read_files
from plantmatics.genomics.intake.sample_voucher_mapper import (
    SampleLinkRecord,
    apply_sample_overrides,
    build_sample_linkage_table,
)


@dataclass
class GeneticDatasetProfile:
    """Capability-rich dataset profile driving the 21-analysis compatibility matrix and Studio UI."""

    files: List[Dict[str, Any]]
    n_samples: int
    n_taxa: int
    n_loci: int
    n_alignments: int
    n_trees: int
    compartments: List[str]
    marker_types: List[str]
    capabilities: List[str]
    has_outgroup: bool
    has_read_depths: bool
    has_invariant_sites: bool
    has_unaligned_sequences: bool
    has_georef: bool
    n_georef_samples: int
    has_polyploids: bool
    n_linked_vouchers: int
    raw_reads: Dict[str, Any] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class MolecularDatasetBundle:
    """Unified 5-layer canonical container merged across arbitrary user genetic files."""

    detected_files: List[DetectedGeneticFile]
    profile: GeneticDatasetProfile
    samples: List[SampleLinkRecord]
    variant_matrix: Optional[ParsedVariantMatrix] = None
    alignments: List[ParsedAlignment] = field(default_factory=list)
    trees: List[ParsedTreeSet] = field(default_factory=list)
    distance_matrix: Optional[ParsedMarkerDistance] = None
    precomputed_q: Optional[pd.DataFrame] = None
    cytology_rows: List[Dict[str, Any]] = field(default_factory=list)
    raw_reads_plan: RawReadsPlan = field(default_factory=RawReadsPlan)


def _merge_variant_matrices(mats: Sequence[ParsedVariantMatrix]) -> Optional[ParsedVariantMatrix]:
    valid = [m for m in mats if m.sample_ids and m.dosage_mat.size > 0]
    if not valid:
        return None
    if len(valid) == 1:
        return valid[0]
    all_sids = sorted({s for m in valid for s in m.sample_ids})
    sid_idx = {s: i for i, s in enumerate(all_sids)}
    lids, contigs, positions = [], [], []
    dos_blocks, ref_blocks, alt_blocks = [], [], []
    any_dp = any(m.has_read_depths for m in valid)
    for mi, m in enumerate(valid):
        n_l = m.dosage_mat.shape[1]
        d_blk = np.full((len(all_sids), n_l), np.nan, dtype=np.float32)
        r_blk = np.full((len(all_sids), n_l), np.nan, dtype=np.float32)
        a_blk = np.full((len(all_sids), n_l), np.nan, dtype=np.float32)
        for ri, s in enumerate(m.sample_ids):
            ti = sid_idx[s]
            d_blk[ti, :] = m.dosage_mat[ri, :]
            if m.has_read_depths and m.ref_depth_mat.shape == m.dosage_mat.shape:
                r_blk[ti, :] = m.ref_depth_mat[ri, :]
                a_blk[ti, :] = m.alt_depth_mat[ri, :]
        dos_blocks.append(d_blk)
        ref_blocks.append(r_blk)
        alt_blocks.append(a_blk)
        pref = f"m{mi}_" if len(valid) > 1 else ""
        lids.extend(f"{pref}{lid}" for lid in m.locus_ids)
        contigs.extend(m.contigs if len(m.contigs) == n_l else m.locus_ids)
        positions.extend(m.positions if len(m.positions) == n_l else [0] * n_l)
    return ParsedVariantMatrix(
        sample_ids=all_sids, locus_ids=lids,
        dosage_mat=np.hstack(dos_blocks).astype(np.float32),
        ref_depth_mat=np.hstack(ref_blocks).astype(np.float32) if any_dp else np.empty((0, 0), dtype=np.float32),
        alt_depth_mat=np.hstack(alt_blocks).astype(np.float32) if any_dp else np.empty((0, 0), dtype=np.float32),
        contigs=contigs, positions=positions,
        marker_type=valid[0].marker_type,
        has_read_depths=any_dp,
        has_invariant_sites=any(m.has_invariant_sites for m in valid),
        inferred_max_ploidy=max(m.inferred_max_ploidy for m in valid),
        source_format="merged_variants",
    )


def build_molecular_bundle(
    inputs: Sequence[Union[str, Path]],
    *,
    target_genus: str = "",
    db_path: Optional[Path] = None,
    compartment_overrides: Optional[Mapping[str, str]] = None,
    sample_overrides: Sequence[Mapping[str, Any]] = (),
    ssr_repeat_motif_len: float = 2.0,
    auto_align: bool = False,
    stage_dir: Optional[Path] = None,
) -> MolecularDatasetBundle:
    """Sniff, parse, and merge arbitrary genetic inputs into one canonical `MolecularDatasetBundle`."""
    detected = scan_genetic_inputs(inputs)
    comp_ov = {str(k): str(v) for k, v in (compartment_overrides or {}).items()}
    variants: List[ParsedVariantMatrix] = []
    alignments: List[ParsedAlignment] = []
    trees: List[ParsedTreeSet] = []
    distances: List[ParsedMarkerDistance] = []
    q_tables: List[pd.DataFrame] = []
    cytology_rows: List[Dict[str, Any]] = []
    metadata_paths: List[Path] = []
    warnings: List[str] = []

    sample_comps: Dict[str, Set[str]] = {}
    def _tag_samples(sids: Sequence[str], comp: str) -> None:
        for s in sids:
            sample_comps.setdefault(s, set()).add(comp)

    for df_rec in detected:
        p = Path(df_rec.path)
        comp = comp_ov.get(df_rec.path) or comp_ov.get(df_rec.filename) or df_rec.compartment
        try:
            if df_rec.family == "variants":
                vm = parse_variant_file(p, df_rec.format_id)
                variants.append(vm)
                _tag_samples(vm.sample_ids, comp)
            elif df_rec.family == "sequences":
                alns = parse_sequence_file(p, df_rec.format_id, compartment=comp)
                for a in alns:
                    alignments.append(a)
                    _tag_samples(list(a.sequences.keys()), a.compartment)
            elif df_rec.family == "trees":
                ts = parse_trees_file(p, df_rec.format_id, compartment=comp)
                trees.append(ts)
                _tag_samples(ts.tip_labels, ts.compartment)
            elif df_rec.format_id == "ssr_table":
                vm, dm = parse_ssr_table(p, repeat_motif_len=ssr_repeat_motif_len)
                variants.append(vm)
                distances.append(dm)
                _tag_samples(vm.sample_ids, "nuclear")
            elif df_rec.format_id == "aflp_binary":
                vm, dm = parse_aflp_binary_table(p)
                variants.append(vm)
                distances.append(dm)
                _tag_samples(vm.sample_ids, "nuclear")
            elif df_rec.family == "distance":
                dm = parse_distance_matrix(p)
                distances.append(dm)
                _tag_samples(dm.sample_ids, comp)
            elif df_rec.family == "ancestry":
                qdf = parse_precomputed_q_matrix(p)
                if not qdf.empty:
                    q_tables.append(qdf)
                    _tag_samples(qdf["genetic_sample_id"].tolist(), "nuclear")
            elif df_rec.family == "cytology":
                crows = parse_cytology_table(p)
                cytology_rows.extend(crows)
                _tag_samples([r["genetic_sample_id"] for r in crows if r.get("genetic_sample_id")], "cytology")
            elif df_rec.format_id == "sample_metadata_table":
                metadata_paths.append(p)
        except Exception as exc:
            warnings.append(f"Could not parse {df_rec.filename} ({df_rec.format_id}): {exc}")

    if auto_align and alignments:
        alignments = align_sequences_parallel(alignments, stage_dir=(stage_dir / "aligned_loci" if stage_dir else None))

    # Merge sequences into SNPs when no explicit variant matrix exists and aligned nuclear/organellar sequences exist
    merged_vm = _merge_variant_matrices(variants)
    if merged_vm is None and alignments:
        aln_vm = extract_snps_from_alignments(alignments)
        if aln_vm.dosage_mat.size > 0:
            merged_vm = aln_vm

    raw_plan = inspect_raw_read_files(detected)
    for grp in raw_plan.groups:
        _tag_samples([grp.sample_id], "nuclear")
    if raw_plan.hpc_advisory:
        warnings.append(raw_plan.hpc_advisory_message)

    all_sids = sorted(sample_comps.keys())
    samples = build_sample_linkage_table(
        all_sids,
        sample_compartments={k: sorted(v) for k, v in sample_comps.items()},
        metadata_paths=metadata_paths,
        cytology_rows=cytology_rows,
        db_path=db_path,
        target_genus=target_genus,
    )
    if sample_overrides:
        samples = apply_sample_overrides(samples, sample_overrides)

    active_samples = [s for s in samples if s.role_in_run != "exclude"]
    taxa_set = {s.species_standardized for s in active_samples if s.species_standardized}
    has_outgroup = any(s.role_in_run == "outgroup" for s in active_samples)
    n_georef = sum(1 for s in active_samples if s.decimalLatitude is not None and s.decimalLongitude is not None)
    has_poly = bool(
        any((s.ploidy_level or 2) >= 3 for s in active_samples)
        or (merged_vm is not None and merged_vm.inferred_max_ploidy >= 3)
    )
    comps = sorted({c for s in active_samples for c in s.compartments.split(",") if c and c != "unknown"})
    bio_comps = [c for c in comps if c in ("nuclear", "plastid", "mitochondrial", "nrDNA_ITS")]
    marker_types = sorted({m.marker_type for m in variants} | ({merged_vm.marker_type} if merged_vm else set()))

    caps: Set[str] = set()
    if merged_vm is not None and merged_vm.dosage_mat.size > 0:
        caps.add("variant_matrix")
        if merged_vm.marker_type in ("snp", "microhaplotype"):
            caps.add("biallelic_snps")
            caps.add("codominant_variants")
        if merged_vm.marker_type == "ssr":
            caps.add("ssr_markers")
            caps.add("codominant_variants")
        if merged_vm.marker_type == "dominant_binary":
            caps.add("aflp_markers")
        if merged_vm.has_read_depths:
            caps.add("read_depths")
        if merged_vm.has_invariant_sites:
            caps.add("invariant_sites")
        if merged_vm.contigs and any(p > 0 for p in merged_vm.positions):
            caps.add("contig_positions")
    if alignments:
        caps.add("alignment_set")
        caps.add("invariant_sites")
        if len(alignments) >= 3:
            caps.add("multi_locus_alignments")
        if any(not a.is_aligned for a in alignments):
            caps.add("unaligned_sequences")
    if trees:
        caps.add("tree_set")
        if sum(t.n_trees for t in trees) >= 3:
            caps.add("multi_gene_trees")
    if distances:
        caps.add("distance_matrix")
    if q_tables:
        caps.add("precomputed_q")
    if cytology_rows or any(s.ploidy_level is not None for s in active_samples):
        caps.add("cytology_table")
    if has_poly:
        caps.add("polyploid_gt")
    if raw_plan.groups:
        caps.add("raw_reads")
        if any(g.read_type in ("bam", "cram") for g in raw_plan.groups):
            caps.add("bam_reads")
    if len(bio_comps) >= 2:
        caps.add("multi_compartment")
    if has_outgroup:
        caps.add("outgroup")
    if n_georef >= 6:
        caps.add("georeferenced_samples")

    n_loci_tot = (
        int(merged_vm.dosage_mat.shape[1]) if (merged_vm is not None and merged_vm.dosage_mat.size > 0)
        else sum(a.seq_length for a in alignments)
    )
    profile = GeneticDatasetProfile(
        files=[d.to_dict() for d in detected],
        n_samples=len(active_samples),
        n_taxa=len(taxa_set),
        n_loci=n_loci_tot,
        n_alignments=len(alignments),
        n_trees=sum(t.n_trees for t in trees),
        compartments=comps,
        marker_types=marker_types,
        capabilities=sorted(caps),
        has_outgroup=has_outgroup,
        has_read_depths=("read_depths" in caps),
        has_invariant_sites=("invariant_sites" in caps),
        has_unaligned_sequences=("unaligned_sequences" in caps),
        has_georef=(n_georef > 0),
        n_georef_samples=n_georef,
        has_polyploids=has_poly,
        n_linked_vouchers=sum(1 for s in active_samples if s.catalogNumber),
        raw_reads=raw_plan.to_dict(),
        warnings=warnings,
    )
    bundle = MolecularDatasetBundle(
        detected_files=detected, profile=profile, samples=samples,
        variant_matrix=merged_vm, alignments=alignments, trees=trees,
        distance_matrix=(distances[0] if distances else None),
        precomputed_q=(q_tables[0] if q_tables else None),
        cytology_rows=cytology_rows, raw_reads_plan=raw_plan,
    )
    if stage_dir is not None:
        stage_molecular_bundle(bundle, stage_dir)
    return bundle


def stage_molecular_bundle(bundle: MolecularDatasetBundle, stage_dir: Path) -> Dict[str, str]:
    """Write canonical Step 06 staged files (`parsed_genomic_samples.csv`, dosage TSV, manifests)."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    written: Dict[str, str] = {}
    prof_p = stage_dir / "genetic_dataset_profile.json"
    atomic_write_text(prof_p, json.dumps(bundle.profile.to_dict(), indent=2) + "\n")
    written["profile"] = str(prof_p)

    # Write standardized parsed_genomic_samples.csv compatible with existing Step 06 R engines
    sample_rows = []
    for s in bundle.samples:
        if s.role_in_run == "exclude":
            continue
        d = s.to_dict()
        d["geno_quality_pass"] = 1
        d["population_id"] = d["species_standardized"] or d["genetic_sample_id"]
        sample_rows.append(d)
    samp_p = stage_dir / "parsed_genomic_samples.csv"
    pd.DataFrame(sample_rows).to_csv(samp_p, index=False)
    written["samples"] = str(samp_p)

    if bundle.variant_matrix is not None and bundle.variant_matrix.dosage_mat.size > 0:
        vm = bundle.variant_matrix
        dos_df = pd.DataFrame(vm.dosage_mat, columns=vm.locus_ids)
        dos_df.insert(0, "genetic_sample_id", vm.sample_ids)
        dos_p = stage_dir / "allele_dosage_matrix.tsv"
        dos_df.to_csv(dos_p, sep="\t", index=False)
        written["dosage"] = str(dos_p)

    if bundle.distance_matrix is not None and bundle.distance_matrix.distance_mat.size > 0:
        dm = bundle.distance_matrix
        d_df = pd.DataFrame(dm.distance_mat, columns=dm.sample_ids)
        d_df.insert(0, "genetic_sample_id", dm.sample_ids)
        dist_p = stage_dir / "precomputed_distance_matrix.tsv"
        d_df.to_csv(dist_p, sep="\t", index=False)
        written["distance"] = str(dist_p)

    if bundle.precomputed_q is not None and not bundle.precomputed_q.empty:
        q_p = stage_dir / "precomputed_admixture_q.tsv"
        bundle.precomputed_q.to_csv(q_p, sep="\t", index=False)
        written["precomputed_q"] = str(q_p)

    if bundle.alignments:
        aln_dir = stage_dir / "staged_alignments"
        aln_dir.mkdir(parents=True, exist_ok=True)
        aln_meta = []
        for a in bundle.alignments:
            out_fa = aln_dir / f"{a.locus_id}.fasta"
            atomic_write_text(out_fa, "".join(f">{k}\n{v}\n" for k, v in a.sequences.items()))
            aln_meta.append({
                "locus_id": a.locus_id, "compartment": a.compartment, "is_aligned": a.is_aligned,
                "seq_length": a.seq_length, "n_taxa": a.n_taxa, "missing_fraction": a.missing_fraction,
                "path": str(out_fa), "partitions": a.partitions,
            })
        am_p = stage_dir / "alignments_manifest.json"
        atomic_write_text(am_p, json.dumps(aln_meta, indent=2) + "\n")
        written["alignments_manifest"] = str(am_p)

    if bundle.trees:
        tr_meta = [
            {"tree_id": t.tree_id, "compartment": t.compartment, "n_trees": t.n_trees,
             "n_tips": len(t.tip_labels), "path": t.source_path}
            for t in bundle.trees
        ]
        tm_p = stage_dir / "trees_manifest.json"
        atomic_write_text(tm_p, json.dumps(tr_meta, indent=2) + "\n")
        written["trees_manifest"] = str(tm_p)

    return written


def inspect_genetic_inputs(
    inputs: Sequence[Union[str, Path]],
    *,
    target_genus: str = "",
    db_path: Optional[Path] = None,
    compartment_overrides: Optional[Mapping[str, str]] = None,
    sample_overrides: Sequence[Mapping[str, Any]] = (),
) -> Dict[str, Any]:
    """Fast inspection entrypoint returning profile + editable sample-map payload for Studio."""
    bundle = build_molecular_bundle(
        inputs,
        target_genus=target_genus,
        db_path=db_path,
        compartment_overrides=compartment_overrides,
        sample_overrides=sample_overrides,
        auto_align=False,
    )
    return {
        "profile": bundle.profile.to_dict(),
        "samples": [s.to_dict() for s in bundle.samples],
    }
