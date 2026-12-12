"""Content-based format sniffer for 20+ vascular-plant genetic file formats (`Plantmatics 2.0`).

Inspects magic bytes, headers, and structural tokens rather than relying solely on filename
extensions, handling compressed files and multi-locus Hyb-Seq directories deterministically.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
import gzip
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from plantmatics.core.config.config import resolve_max_workers

_PLASTID_TOKENS = (
    "plastid", "plastome", "cpdna", "chloroplast", "rbcl", "matk", "trnl", "trnf",
    "trnh", "psba", "ndhf", "ycf1", "rpl32", "atpb", "psbj", "peta",
)
_MITO_TOKENS = ("mitochond", "mtdna", "cox1", "coi", "nad1", "nad5", "atp1", "matr")
_ITS_TOKENS = ("its1", "its2", "nrdna", "ets", "18s", "26s", "5.8s", "_its", "-its", "its.")
_NUCLEAR_TOKENS = (
    "angiosperms353", "a353", "goflag", "paraloss", "waxy", "rad", "nextrad",
    "ddrad", "gbs", "hybseq", "exon", "nuclear", "snp", "vcf", "ssr", "microsat",
    "aflp", "issr", "dart", "plink", "structure",
)
_CYTO_TOKENS = ("cytology", "ploidy", "chromosome", "flow_cyt", "flowcyt", "cvalue", "genome_size")
_TRANSIENT_EXTS = (".tmp", ".part", ".crdownload", ".bak", ".bai", ".csi", ".tbi", ".fai", ".idx")
_DNA_CHARS = frozenset("ACGTUNRYSWKMBDHV-?.")


@dataclass(frozen=True)
class DetectedGeneticFile:
    """Sniffed metadata for a single genetic file or staged artifact."""

    path: str
    filename: str
    format_id: str
    family: str
    compartment: str
    is_compressed: bool = False
    is_aligned: Optional[bool] = None
    estimated_samples: int = 0
    estimated_loci: int = 0
    has_read_depths: bool = False
    has_invariant_sites: bool = False
    has_partitions: bool = False
    size_bytes: int = 0
    summary: str = ""
    warnings: Tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["warnings"] = list(self.warnings)
        return d


def infer_genomic_compartment(path: Path, header_text: str = "") -> str:
    """Infer genomic compartment (`nuclear`, `plastid`, `mitochondrial`, `nrDNA_ITS`, `cytology`)."""
    blob = f"{path.parent.name} {path.name} {header_text[:600]}".lower()
    if any(tok in blob for tok in _CYTO_TOKENS):
        return "cytology"
    if "/organelle=\"plastid" in blob or any(tok in blob for tok in _PLASTID_TOKENS):
        return "plastid"
    if "/organelle=\"mitochondrion" in blob or any(tok in blob for tok in _MITO_TOKENS):
        return "mitochondrial"
    if re.search(r"(^|[^a-z])its([12]?|[^a-z]|$)", blob) or any(tok in blob for tok in _ITS_TOKENS):
        return "nrDNA_ITS"
    if any(tok in blob for tok in _NUCLEAR_TOKENS):
        return "nuclear"
    return "nuclear"


def _peek_bytes_and_lines(path: Path, max_lines: int = 120) -> Tuple[bytes, List[str], bool]:
    """Read magic bytes and up to `max_lines` decoded text lines (transparently handling `.gz`)."""
    try:
        with open(path, "rb") as raw_fh:
            magic = raw_fh.read(16)
    except OSError:
        return b"", [], False
    is_gz = magic.startswith(b"\x1f\x8b")
    if magic.startswith((b"ABIF", b".scf", b"BAM\x01", b"BCF\x02", b"\x6c\x1b\x01", b"\x89HDF")):
        return magic, [], is_gz
    if is_gz:
        try:
            with gzip.open(path, "rb") as gfh:
                inner = gfh.read(16)
            if inner.startswith((b"BAM\x01", b"BCF\x02")):
                return inner, [], True
        except OSError:
            return magic, [], True
    lines: List[str] = []
    opener = gzip.open if is_gz else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for _ in range(max_lines):
                ln = fh.readline()
                if not ln:
                    break
                lines.append(ln.rstrip("\r\n"))
    except OSError:
        pass
    return magic, lines, is_gz


def _looks_like_newick(text: str) -> bool:
    s = text.strip()
    return s.startswith("(") and ");" in s and s.count("(") == s.count(")")


def _sniff_tabular_csv_tsv(path: Path, lines: List[str], size_b: int, is_gz: bool) -> DetectedGeneticFile:
    non_empty = [ln for ln in lines if ln.strip() and not ln.strip().startswith("#")]
    if not non_empty:
        return DetectedGeneticFile(str(path), path.name, "unknown_table", "metadata", "unknown", is_gz, size_bytes=size_b)
    hdr = non_empty[0]
    sep = "\t" if hdr.count("\t") >= hdr.count(",") else ","
    cols = [c.strip().strip('"').lower() for c in hdr.split(sep)]
    low_name = path.name.lower()
    col_set = set(cols)

    # 1. DArTseq CSV (1-row, 2-row, or SilicoDArT)
    if any(k in col_set for k in ("alleleid", "cloneid")) or any("alleleid" in ln.lower() for ln in non_empty[:8]):
        return DetectedGeneticFile(
            str(path), path.name, "dartseq_csv", "variants", "nuclear", is_gz,
            estimated_samples=max(0, len(cols) - 10), estimated_loci=max(1, len(non_empty) - 1),
            size_bytes=size_b, summary="DArTseq SNP / SilicoDArT table",
        )

    # 2. Cytology / flow-cytometry table
    if any(k in col_set for k in ("ploidy", "ploidy_level", "chromosome_number", "2n", "2c_pg", "c_value", "genome_size_pg")) or any(t in low_name for t in _CYTO_TOKENS):
        return DetectedGeneticFile(
            str(path), path.name, "cytology_table", "cytology", "cytology", is_gz,
            estimated_samples=max(0, len(non_empty) - 1), estimated_loci=1,
            size_bytes=size_b, summary="Cytology / flow-cytometry ploidy table",
        )

    # 3. Sample metadata / voucher mapping sheet
    if any(k in col_set for k in ("species_standardized", "scientificname", "catalognumber", "role_in_run", "decimallatitude", "voucher", "taxon", "outgroup")) and len(cols) <= 25:
        return DetectedGeneticFile(
            str(path), path.name, "sample_metadata_table", "metadata", "unknown", is_gz,
            estimated_samples=max(0, len(non_empty) - 1), size_bytes=size_b,
            summary="Sample-to-voucher & taxon metadata sheet",
        )

    # 4. Inspect numeric payload of rows 1..15 to distinguish Distance, Q-matrix, AFLP, SSR, Dosage
    num_rows: List[List[float]] = []
    has_slash_allele = False
    for ln in non_empty[1:25]:
        cells = [c.strip().strip('"') for c in ln.split(sep)]
        if len(cells) < 2:
            continue
        vals: List[float] = []
        for c in cells[1:]:
            if "/" in c and all(p.isdigit() for p in c.split("/") if p):
                has_slash_allele = True
                continue
            try:
                vals.append(float(c))
            except ValueError:
                pass
        if vals:
            num_rows.append(vals)

    flat = [v for r in num_rows for v in r]
    if has_slash_allele or "ssr" in low_name or "microsat" in low_name or (flat and max(flat) > 50.0 and all(v == int(v) for v in flat[:40])):
        return DetectedGeneticFile(
            str(path), path.name, "ssr_table", "markers", "nuclear", is_gz,
            estimated_samples=max(0, len(non_empty) - 1), estimated_loci=max(1, len(cols) - 1),
            size_bytes=size_b, summary="Microsatellite (SSR) allele-size table",
        )

    if flat and ("dist" in low_name or (len(cols) - 1 == len(non_empty) - 1 and len(num_rows) >= 3 and abs(num_rows[0][0]) < 1e-9)):
        return DetectedGeneticFile(
            str(path), path.name, "distance_matrix", "distance", infer_genomic_compartment(path), is_gz,
            estimated_samples=max(0, len(non_empty) - 1), size_bytes=size_b,
            summary="Precomputed pairwise genetic distance matrix",
        )

    if flat and ("meanq" in low_name or low_name.endswith(".q") or "admixture" in low_name or (
        2 <= len(num_rows[0]) <= 15 and all(0.0 <= v <= 1.001 for v in flat) and all(abs(sum(r) - 1.0) <= 0.05 for r in num_rows[:10])
    )):
        return DetectedGeneticFile(
            str(path), path.name, "admixture_q", "ancestry", "nuclear", is_gz,
            estimated_samples=len(non_empty) - (0 if all(c.replace(".", "", 1).isdigit() for c in cols) else 1),
            estimated_loci=len(num_rows[0]), size_bytes=size_b, summary="Precomputed ancestry Q-matrix",
        )

    if flat and ("aflp" in low_name or "issr" in low_name or (set(flat) <= {0.0, 1.0} and "dosage" not in low_name and "polyrad" not in low_name and "updog" not in low_name and len(cols) >= 6)):
        return DetectedGeneticFile(
            str(path), path.name, "aflp_binary", "markers", "nuclear", is_gz,
            estimated_samples=max(0, len(non_empty) - 1), estimated_loci=max(1, len(cols) - 1),
            size_bytes=size_b, summary="Dominant binary marker matrix (AFLP/ISSR)",
        )

    if flat and all(-1.0 <= v <= 12.0 for v in flat):
        return DetectedGeneticFile(
            str(path), path.name, "dosage_table", "variants", "nuclear", is_gz,
            estimated_samples=max(0, len(non_empty) - 1), estimated_loci=max(1, len(cols) - 1),
            size_bytes=size_b, summary="Allele dosage matrix (polyploid-safe)",
        )

    return DetectedGeneticFile(
        str(path), path.name, "sample_metadata_table", "metadata", "unknown", is_gz,
        estimated_samples=max(0, len(non_empty) - 1), size_bytes=size_b, summary="Tabular sample metadata",
    )


def sniff_genetic_file(path: Union[str, Path]) -> DetectedGeneticFile:
    """Classify a single genetic file by inspecting magic bytes, headers, and structure."""
    p = Path(path)
    low = p.name.lower()
    size_b = p.stat().st_size if p.is_file() else 0
    if any(low.endswith(ext) for ext in _TRANSIENT_EXTS):
        return DetectedGeneticFile(str(p), p.name, "ignored_index", "metadata", "unknown", size_bytes=size_b)

    magic, lines, is_gz = _peek_bytes_and_lines(p)
    first = next((ln.strip() for ln in lines if ln.strip()), "")
    blob = "\n".join(lines[:40])

    # Binary magic signatures
    if magic.startswith(b"ABIF") or low.endswith(".ab1"):
        return DetectedGeneticFile(str(p), p.name, "sanger_ab1", "sequences", infer_genomic_compartment(p), False, False, 1, 1, size_bytes=size_b, summary="Sanger AB1 chromatogram trace")
    if magic.startswith(b".scf") or low.endswith(".scf"):
        return DetectedGeneticFile(str(p), p.name, "sanger_scf", "sequences", infer_genomic_compartment(p), False, False, 1, 1, size_bytes=size_b, summary="Sanger SCF chromatogram trace")
    if magic.startswith(b"BAM\x01") or low.endswith((".bam", ".cram")):
        fmt = "cram" if low.endswith(".cram") else "bam"
        return DetectedGeneticFile(str(p), p.name, fmt, "raw_reads", "nuclear", True, size_bytes=size_b, summary=f"Mapped sequencing reads ({fmt.upper()})")
    if magic.startswith(b"BCF\x02") or low.endswith(".bcf"):
        return DetectedGeneticFile(str(p), p.name, "bcf", "variants", "nuclear", True, has_read_depths=True, size_bytes=size_b, summary="Binary Variant Call Format (BCF)")
    if magic.startswith(b"\x6c\x1b\x01") or low.endswith(".bed"):
        return DetectedGeneticFile(str(p), p.name, "plink_bed", "variants", "nuclear", False, size_bytes=size_b, summary="PLINK binary genotype matrix (.bed/.bim/.fam)")
    if magic.startswith(b"\x89HDF") or low.endswith(".hdf5"):
        return DetectedGeneticFile(str(p), p.name, "ipyrad_hdf5", "variants", "nuclear", True, size_bytes=size_b, summary="ipyrad HDF5 SNP database")

    # Text-based genetic formats
    if first.startswith("##fileformat=VCF") or any(ln.startswith("#CHROM\tPOS") for ln in lines[:80]):
        n_samp, n_var, has_dp, has_inv = 0, 0, False, False
        for ln in lines:
            if ln.startswith("#CHROM\t"):
                n_samp = max(0, len(ln.split("\t")) - 9)
            elif ln and not ln.startswith("#"):
                parts = ln.split("\t")
                if len(parts) >= 9:
                    n_var += 1
                    if parts[4].strip() in (".", "<NON_REF>"):
                        has_inv = True
                    fmt_tags = set(parts[8].split(":"))
                    if fmt_tags & {"AD", "RO", "AO"}:
                        has_dp = True
        return DetectedGeneticFile(
            str(p), p.name, "vcf", "variants", infer_genomic_compartment(p, blob), is_gz,
            estimated_samples=n_samp, estimated_loci=n_var, has_read_depths=has_dp,
            has_invariant_sites=has_inv, size_bytes=size_b,
            summary=f"VCF variant calls ({n_samp} samples{', depths' if has_dp else ''}{', invariant sites' if has_inv else ''})",
        )

    if first.startswith("@HD") or first.startswith("@SQ") or low.endswith(".sam"):
        return DetectedGeneticFile(str(p), p.name, "sam", "raw_reads", "nuclear", is_gz, size_bytes=size_b, summary="SAM mapped alignment reads")

    if len(lines) >= 4 and lines[0].startswith("@") and lines[2].startswith("+") and low.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return DetectedGeneticFile(str(p), p.name, "fastq", "raw_reads", "nuclear", is_gz, estimated_samples=1, size_bytes=size_b, summary="Raw sequencing reads (FASTQ)")

    if first.upper().startswith("#NEXUS"):
        low_blob = blob.lower()
        has_parts = "charset" in low_blob or "begin sets" in low_blob
        if "begin trees" in low_blob and "matrix" not in low_blob:
            n_tr = sum(1 for ln in lines if re.match(r"^\s*tree\s+", ln, re.I))
            return DetectedGeneticFile(str(p), p.name, "nexus_trees", "trees", infer_genomic_compartment(p, blob), is_gz, estimated_loci=max(1, n_tr), size_bytes=size_b, summary=f"NEXUS tree file ({max(1, n_tr)} tree(s))")
        return DetectedGeneticFile(str(p), p.name, "nexus_alignment", "sequences", infer_genomic_compartment(p, blob), is_gz, is_aligned=True, has_invariant_sites=True, has_partitions=has_parts, size_bytes=size_b, summary="NEXUS sequence alignment" + (" with CHARSET partitions" if has_parts else ""))

    if first.startswith("LOCUS ") or first.startswith("ID   "):
        fmt = "genbank" if first.startswith("LOCUS ") else "embl"
        return DetectedGeneticFile(str(p), p.name, fmt, "sequences", infer_genomic_compartment(p, blob), is_gz, is_aligned=False, has_invariant_sites=True, estimated_samples=1, size_bytes=size_b, summary=f"{fmt.upper()} annotated sequence record")

    if first.startswith("# STOCKHOLM"):
        return DetectedGeneticFile(str(p), p.name, "stockholm", "sequences", infer_genomic_compartment(p, blob), is_gz, is_aligned=True, has_invariant_sites=True, size_bytes=size_b, summary="Stockholm sequence alignment")

    if first.upper().startswith(("CLUSTAL", "MUSCLE")):
        return DetectedGeneticFile(str(p), p.name, "clustal", "sequences", infer_genomic_compartment(p, blob), is_gz, is_aligned=True, has_invariant_sites=True, size_bytes=size_b, summary="CLUSTAL multiple sequence alignment")

    if first.startswith(">"):
        lens: List[int] = []
        cur = 0
        for ln in lines:
            s = ln.strip()
            if s.startswith(">"):
                if cur > 0:
                    lens.append(cur)
                cur = 0
            elif s:
                cur += len(s)
        if cur > 0:
            lens.append(cur)
        is_aln = len(lens) >= 2 and len(set(lens[:-1] if len(lens) > 2 else lens)) == 1
        return DetectedGeneticFile(
            str(p), p.name, "fasta", "sequences", infer_genomic_compartment(p, blob), is_gz,
            is_aligned=is_aln, estimated_samples=max(1, sum(1 for ln in lines if ln.startswith(">"))),
            estimated_loci=1, has_invariant_sites=True, size_bytes=size_b,
            summary=f"FASTA {'alignment' if is_aln else 'unaligned sequences'}",
        )

    if (m_phy := re.match(r"^\s*(\d+)\s+(\d+)\s*$", first)):
        n_tx, n_sites = int(m_phy.group(1)), int(m_phy.group(2))
        fmt = "ipyrad_usnps" if low.endswith((".usnps", ".snps")) else "phylip"
        fam = "variants" if fmt == "ipyrad_usnps" else "sequences"
        return DetectedGeneticFile(
            str(p), p.name, fmt, fam, infer_genomic_compartment(p, blob), is_gz,
            is_aligned=True, estimated_samples=n_tx, estimated_loci=(n_sites if fam == "variants" else 1),
            has_invariant_sites=(fam == "sequences"), size_bytes=size_b,
            summary=f"{'ipyrad SNP matrix' if fmt == 'ipyrad_usnps' else 'PHYLIP alignment'} ({n_tx} taxa, {n_sites} sites)",
        )

    if _looks_like_newick(first) or low.endswith((".nwk", ".tre", ".tree", ".treefile", ".newick")):
        n_trees = max(1, sum(1 for ln in lines if _looks_like_newick(ln)))
        fmt = "multi_gene_trees" if n_trees > 1 else "newick_tree"
        return DetectedGeneticFile(str(p), p.name, fmt, "trees", infer_genomic_compartment(p, blob), is_gz, estimated_loci=n_trees, size_bytes=size_b, summary=f"Newick {'gene-tree set' if n_trees > 1 else 'phylogeny'} ({n_trees} tree(s))")

    if any(ln.strip().lower() == "pop" for ln in lines[:40]) and any("," in ln for ln in lines[2:40]):
        return DetectedGeneticFile(str(p), p.name, "genepop", "variants", "nuclear", is_gz, size_bytes=size_b, summary="GenePop population genetics matrix")

    if low.endswith(".ped"):
        return DetectedGeneticFile(str(p), p.name, "plink_ped", "variants", "nuclear", is_gz, estimated_samples=len(lines), size_bytes=size_b, summary="PLINK text genotype file (.ped)")
    if low.endswith((".map", ".bim", ".fam")):
        return DetectedGeneticFile(str(p), p.name, f"plink_{low.rsplit('.', 1)[-1]}", "metadata", "nuclear", is_gz, size_bytes=size_b, summary=f"PLINK companion index (.{low.rsplit('.', 1)[-1]})")
    if low.endswith((".str", ".stru", ".structure")):
        return DetectedGeneticFile(str(p), p.name, "structure", "variants", "nuclear", is_gz, estimated_samples=len(lines), size_bytes=size_b, summary="STRUCTURE / fastSTRUCTURE genotype matrix")
    if low.endswith(".loci") or any(ln.startswith("//") for ln in lines[:60]):
        return DetectedGeneticFile(str(p), p.name, "ipyrad_loci", "sequences", "nuclear", is_gz, is_aligned=True, has_invariant_sites=True, size_bytes=size_b, summary="ipyrad multi-locus sequence file (.loci)")
    if low.endswith((".q", ".meanq")):
        return DetectedGeneticFile(str(p), p.name, "admixture_q", "ancestry", "nuclear", is_gz, estimated_samples=len(lines), size_bytes=size_b, summary="Precomputed ancestry Q-matrix")
    if low.endswith((".part", ".partitions")):
        return DetectedGeneticFile(str(p), p.name, "partition_file", "partitions", "nuclear", is_gz, has_partitions=True, size_bytes=size_b, summary="Locus partition definition file")
    if low.endswith((".csv", ".tsv", ".txt", ".dist")):
        return _sniff_tabular_csv_tsv(p, lines, size_b, is_gz)

    return DetectedGeneticFile(str(p), p.name, "unknown", "metadata", "unknown", is_gz, size_bytes=size_b, summary="Unrecognized file format")


def scan_genetic_inputs(
    inputs: Sequence[Union[str, Path]],
    *,
    max_workers: Optional[int] = None,
) -> List[DetectedGeneticFile]:
    """Deterministically scan files and directories in parallel into `DetectedGeneticFile` records."""
    file_paths: List[Path] = []
    seen: set = set()
    for item in inputs:
        p = Path(item).expanduser()
        if not p.exists():
            continue
        if p.is_file():
            rp = p.resolve()
            if rp not in seen:
                seen.add(rp)
                file_paths.append(rp)
        elif p.is_dir():
            for child in sorted(p.rglob("*")):
                if child.is_file():
                    rp = child.resolve()
                    if rp not in seen:
                        seen.add(rp)
                        file_paths.append(rp)
    if not file_paths:
        return []
    n_w = min(resolve_max_workers(max_workers, cap=16), len(file_paths))
    if n_w <= 1 or len(file_paths) < 6:
        detected = [sniff_genetic_file(fp) for fp in file_paths]
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            detected = list(pool.map(sniff_genetic_file, file_paths))
    return [d for d in detected if d.format_id != "ignored_index"]
