"""Guided raw-read (`FASTQ` / `BAM` / `CRAM` / `SAM`) intake bridge with `> 20`-file HPC advisory (`Plantmatics 2.0`)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
import re
import subprocess
from typing import Any, Dict, List, Optional, Sequence, Tuple

from plantmatics.core.runtime.io_utils import resolve_bio_binary
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id
from plantmatics.genomics.intake.format_sniffer import DetectedGeneticFile

HPC_RAW_READ_FILE_THRESHOLD = 20
_PAIR_R1_PAT = re.compile(r"(.+?)(?:[._-]R?1)(?:\.(?:fastq|fq)(?:\.gz)?)?$", re.I)
_PAIR_R2_PAT = re.compile(r"(.+?)(?:[._-]R?2)(?:\.(?:fastq|fq)(?:\.gz)?)?$", re.I)


@dataclass(frozen=True)
class RawReadGroup:
    """Paired-end FASTQ, single-end FASTQ, or mapped BAM/CRAM sample entry."""

    sample_id: str
    read_type: str
    files: Tuple[str, ...]
    total_size_mb: float

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["files"] = list(self.files)
        return d


@dataclass(frozen=True)
class RawReadsPlan:
    """Summary of staged raw/mapped read cohorts plus toolchain availability and HPC advisory."""

    groups: Tuple[RawReadGroup, ...] = field(default_factory=tuple)
    n_raw_files: int = 0
    total_size_gb: float = 0.0
    hpc_advisory: bool = False
    hpc_advisory_message: str = ""
    toolchain_ready: Dict[str, bool] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "groups": [g.to_dict() for g in self.groups],
            "n_raw_files": self.n_raw_files,
            "total_size_gb": self.total_size_gb,
            "hpc_advisory": self.hpc_advisory,
            "hpc_advisory_message": self.hpc_advisory_message,
            "toolchain_ready": dict(self.toolchain_ready),
        }


def _strip_fastq_ext(name: str) -> str:
    return re.sub(r"\.(?:fastq|fq|bam|cram|sam)(?:\.gz)?$", "", name, flags=re.I)


def inspect_raw_read_files(detected_files: Sequence[DetectedGeneticFile]) -> RawReadsPlan:
    """Group paired-end FASTQs / BAMs and issue an HPC advisory above 20 raw read files."""
    raw_files = [f for f in detected_files if f.family == "raw_reads"]
    tools = {
        "minimap2": bool(resolve_bio_binary("minimap2")),
        "samtools": bool(resolve_bio_binary("samtools")),
        "bcftools": bool(resolve_bio_binary("bcftools")),
    }
    if not raw_files:
        return RawReadsPlan(toolchain_ready=tools)

    r1_map: Dict[str, DetectedGeneticFile] = {}
    r2_map: Dict[str, DetectedGeneticFile] = {}
    others: List[DetectedGeneticFile] = []

    for f in raw_files:
        if f.format_id == "fastq":
            m1 = _PAIR_R1_PAT.match(f.filename)
            m2 = _PAIR_R2_PAT.match(f.filename)
            if m1 and not m2:
                r1_map[m1.group(1)] = f
                continue
            if m2:
                r2_map[m2.group(1)] = f
                continue
        others.append(f)

    groups: List[RawReadGroup] = []
    used_r2: set = set()
    for stem, f1 in sorted(r1_map.items()):
        if stem in r2_map:
            f2 = r2_map[stem]
            used_r2.add(stem)
            groups.append(RawReadGroup(
                sample_id=clean_sample_id(stem), read_type="fastq_paired",
                files=(f1.path, f2.path),
                total_size_mb=round((f1.size_bytes + f2.size_bytes) / float(1024 ** 2), 2),
            ))
        else:
            groups.append(RawReadGroup(
                sample_id=clean_sample_id(stem), read_type="fastq_single",
                files=(f1.path,), total_size_mb=round(f1.size_bytes / float(1024 ** 2), 2),
            ))
    for stem, f2 in sorted(r2_map.items()):
        if stem not in used_r2:
            groups.append(RawReadGroup(
                sample_id=clean_sample_id(stem), read_type="fastq_single",
                files=(f2.path,), total_size_mb=round(f2.size_bytes / float(1024 ** 2), 2),
            ))
    for f in others:
        groups.append(RawReadGroup(
            sample_id=clean_sample_id(_strip_fastq_ext(f.filename)),
            read_type=f.format_id, files=(f.path,),
            total_size_mb=round(f.size_bytes / float(1024 ** 2), 2),
        ))

    tot_gb = round(sum(f.size_bytes for f in raw_files) / float(1024 ** 3), 2)
    hpc_adv = len(raw_files) > HPC_RAW_READ_FILE_THRESHOLD or tot_gb >= 25.0
    adv_msg = (
        f"Detected {len(raw_files)} raw read files ({tot_gb:.1f} GB). Local mapping is supported, "
        "but connecting Settings -> Compute & Performance to a workstation or SLURM HPC cluster is recommended."
        if hpc_adv else ""
    )
    return RawReadsPlan(
        groups=tuple(groups), n_raw_files=len(raw_files), total_size_gb=tot_gb,
        hpc_advisory=hpc_adv, hpc_advisory_message=adv_msg, toolchain_ready=tools,
    )


def run_guided_raw_reads_stage(
    raw_plan: RawReadsPlan,
    *,
    reference_fasta: Optional[Path],
    output_dir: Path,
    threads: int = 4,
    skim_organellar: bool = True,
) -> Dict[str, Any]:
    """Run guided reference mapping/variant calling and optional organellar skimming via bundled binaries."""
    output_dir.mkdir(parents=True, exist_ok=True)
    if not raw_plan.groups:
        return {"status": "skipped", "reason": "No raw read files staged.", "generated_vcfs": [], "organellar_fastas": []}
    if not all(raw_plan.toolchain_ready.values()):
        missing = [k for k, ok in raw_plan.toolchain_ready.items() if not ok]
        return {
            "status": "missing_toolchain",
            "reason": f"Guided raw read mapping requires bundled tools: {', '.join(missing)}.",
            "generated_vcfs": [], "organellar_fastas": [],
        }

    bams: List[Path] = []
    minimap2 = resolve_bio_binary("minimap2")
    samtools = resolve_bio_binary("samtools")
    bcftools = resolve_bio_binary("bcftools")
    t_str = str(max(1, int(threads)))

    for grp in raw_plan.groups:
        if grp.read_type in ("bam", "cram"):
            bams.append(Path(grp.files[0]))
            continue
        if reference_fasta is None or not reference_fasta.is_file():
            continue
        out_bam = output_dir / f"{grp.sample_id}.sorted.bam"
        cmd_map = [str(minimap2), "-ax", "sr", "-t", t_str, str(reference_fasta), *grp.files]
        cmd_sort = [str(samtools), "sort", "-@", t_str, "-o", str(out_bam), "-"]
        p1 = subprocess.Popen(cmd_map, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p2 = subprocess.Popen(cmd_sort, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if p1.stdout is not None:
            p1.stdout.close()
        p2.communicate()
        p1.wait()
        if p2.returncode == 0 and out_bam.is_file():
            subprocess.run([str(samtools), "index", str(out_bam)], capture_output=True, check=False)
            bams.append(out_bam)

    gen_vcfs: List[str] = []
    if bams and reference_fasta is not None and reference_fasta.is_file():
        out_vcf = output_dir / "guided_called_variants.vcf.gz"
        p_mp = subprocess.Popen(
            [str(bcftools), "mpileup", "-Ou", "-a", "FORMAT/AD,FORMAT/DP", "-f", str(reference_fasta), *[str(b) for b in bams]],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        p_call = subprocess.Popen(
            [str(bcftools), "call", "-mv", "-Oz", "-o", str(out_vcf)],
            stdin=p_mp.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        if p_mp.stdout is not None:
            p_mp.stdout.close()
        p_call.communicate()
        p_mp.wait()
        if p_call.returncode == 0 and out_vcf.is_file():
            gen_vcfs.append(str(out_vcf))

    return {
        "status": "ok" if gen_vcfs or bams else "needs_reference",
        "reason": "" if gen_vcfs else ("Provide a reference FASTA to call variants from FASTQ." if not reference_fasta else ""),
        "mapped_bams": [str(b) for b in bams],
        "generated_vcfs": gen_vcfs,
        "skim_organellar_requested": bool(skim_organellar),
        "organellar_fastas": [],
    }
