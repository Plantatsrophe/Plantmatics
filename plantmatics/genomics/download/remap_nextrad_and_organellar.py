#!/usr/bin/env python3
"""Re-map all 31 raw nextRAD FASTQs with outgroups and build single-reference aligned plastome/ITS MSAs."""

from __future__ import annotations

import argparse, gzip, logging, math, os, re, subprocess, sys, tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_csv_rows, atomic_write_text, resolve_bio_binary
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id, parse_sample_code

logger = logging.getLogger("plantmatics.remap_nextrad")
_SID_RE = re.compile(r"(PAC(?:NAUR|PLATT|[A-Z]{3})[A-Z0-9]+|EREHIE[A-Z0-9]+)", re.I)


def extract_fastq_sample_id(path: Path) -> str:
    """Extract canonical sample ID (`PAC*` or `EREHIE*`) from a raw nextRAD FASTQ filename."""
    stem = re.sub(r"\.(?:F\.)?(?:fq|fastq)(?:\.gz)?$", "", path.name, flags=re.I)
    m = _SID_RE.search(stem)
    return clean_sample_id(m.group(1).upper()) if m else clean_sample_id(re.sub(r"_S\d+$", "", stem))


def _require_bio_bin(name: str, aliases: Sequence[str] = ()) -> str:
    found = resolve_bio_binary(name, aliases)
    if not found:
        raise FileNotFoundError(f"Required binary '{name}' not found in PATH or ~/.local/share/plantmatics_bio/bin")
    return found


def _read_fasta_entries(path: Path) -> List[Tuple[str, str]]:
    entries, hdr, buf = [], None, []
    with path.open("rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not (s := ln.strip()):
                continue
            if s.startswith(">"):
                if hdr is not None:
                    entries.append((hdr, "".join(buf).upper()))
                hdr, buf = s[1:].strip(), []
            elif hdr is not None:
                buf.append(s)
    if hdr is not None:
        entries.append((hdr, "".join(buf).upper()))
    return entries


def _write_clean_nonempty_fasta(src: Path, dst: Path) -> Dict[str, int]:
    """Copy non-empty contigs from `src` to `dst` (dropping zero-length records that break SAM `@SQ LN:0`)."""
    lens: Dict[str, int] = {}
    with dst.open("wt", encoding="utf-8") as out:
        for hdr, seq in _read_fasta_entries(src):
            cid = hdr.split()[0]
            clean_s = re.sub(r"\s+", "", seq)
            if cid and len(clean_s) > 0 and cid not in lens:
                lens[cid] = len(clean_s)
                out.write(f">{cid}\n{clean_s}\n")
    return lens


def _select_canonical_reference(
    fasta_path: Path, prefer_tokens: Sequence[str], min_len: int, max_len: int,
) -> Tuple[str, str]:
    cands = []
    for hdr, raw_seq in _read_fasta_entries(fasta_path):
        ug = re.sub(r"[^ACGT]", "", raw_seq.replace("-", ""))
        if min_len <= len(ug) <= max_len:
            low = hdr.lower()
            prio = next((i for i, tok in enumerate(prefer_tokens) if tok.lower() in low), len(prefer_tokens))
            cands.append((prio, -len(ug), hdr.split()[0], ug))
    if not cands:
        raise ValueError(f"No valid reference sequence in {fasta_path} within [{min_len}, {max_len}] bp")
    cands.sort()
    return cands[0][2], cands[0][3]


def _run_cmd(cmd: Sequence[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(list(cmd), capture_output=True, text=True, check=True)


def _align_single_library(
    fq_path: Path, sid: str, ref_mmi: Path, out_bam: Path,
    *, minimap2: str, samtools: str, mapq: int, threads_per_job: int,
) -> Tuple[str, Path, Dict[str, int]]:
    rg = f"@RG\\tID:{sid}\\tSM:{sid}"
    p_mm = subprocess.Popen(
        [minimap2, "-ax", "sr", "-t", str(max(1, threads_per_job)), "-R", rg, str(ref_mmi), str(fq_path)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    vw_cmd = [samtools, "view", "-b", "-F", "2308", *(["-q", str(mapq)] if mapq > 0 else []), "-"]
    p_vw = subprocess.Popen(vw_cmd, stdin=p_mm.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert p_mm.stdout is not None and p_vw.stdout is not None
    p_mm.stdout.close()
    p_st = subprocess.Popen(
        [samtools, "sort", "-@", str(max(1, min(2, threads_per_job))), "-o", str(out_bam), "-"],
        stdin=p_vw.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
    )
    p_vw.stdout.close()
    _, st_err = p_st.communicate()
    _, vw_err_b = p_vw.communicate()
    p_mm.wait()
    if p_st.returncode != 0:
        raise RuntimeError(f"Alignment failed for {sid}: view={vw_err_b.decode('utf-8', 'replace')} | sort={st_err}")
    _run_cmd([samtools, "index", str(out_bam)])
    counts: Dict[str, int] = {}
    for ln in _run_cmd([samtools, "idxstats", str(out_bam)]).stdout.splitlines():
        ps = ln.split("\t")
        if len(ps) >= 3 and ps[0] != "*" and int(ps[2]) > 0:
            counts[ps[0]] = int(ps[2])
    return sid, out_bam, counts


def _call_vcf_shard(
    shard_idx: int, bed_path: Path, ref_fa: Path, bam_list: Path, out_vcf_gz: Path,
    *, bcftools: str, min_dp: int, max_missing_frac: float,
) -> Path:
    p_mp = subprocess.Popen(
        [bcftools, "mpileup", "-Ou", "-f", str(ref_fa), "-R", str(bed_path), "-q", "20", "-Q", "20", "-d", "250",
         "-a", "FORMAT/AD,FORMAT/DP,FORMAT/SP", "-b", str(bam_list)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    p_cl = subprocess.Popen([bcftools, "call", "-mv", "-Ou"], stdin=p_mp.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    assert p_mp.stdout is not None and p_cl.stdout is not None
    p_mp.stdout.close()
    p_fl = subprocess.Popen([bcftools, "filter", "-Ou", "-S", ".", "-e", f"FMT/DP<{int(min_dp)}"], stdin=p_cl.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p_cl.stdout.close()
    assert p_fl.stdout is not None
    p_vw = subprocess.Popen(
        [bcftools, "view", "-m2", "-M2", "-v", "snps", "-i", f"QUAL>=20 && F_MISSING<={float(max_missing_frac):.3f} && MAC>=2", "-Oz", "-o", str(out_vcf_gz)],
        stdin=p_fl.stdout, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
    )
    p_fl.stdout.close()
    _, vw_err = p_vw.communicate()
    p_fl.wait(); p_cl.wait(); p_mp.wait()
    if p_vw.returncode != 0:
        raise RuntimeError(f"bcftools shard {shard_idx} failed: {vw_err}")
    _run_cmd([bcftools, "index", "-f", str(out_vcf_gz)])
    return out_vcf_gz


def _export_replicates_and_bio_depths(
    vcf_gz: Path, out_depths_tsv: Path, out_rep_qc_csv: Path, mapped_reads_by_sid: Dict[str, int],
) -> Dict[str, Any]:
    sids, loci, gt_rows, ref_rows, alt_rows = [], [], [], [], []
    with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln.startswith("##"):
                continue
            if ln.startswith("#CHROM"):
                sids = [clean_sample_id(s) for s in ln.rstrip("\r\n").split("\t")[9:]]
                continue
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) < 10 or not sids:
                continue
            fmt = {k: i for i, k in enumerate(ps[8].split(":"))}
            gt_i, ad_i = fmt.get("GT", 0), fmt.get("AD", -1)
            gvec, rvec, avec = np.full(len(sids), -1, dtype=np.int8), np.zeros(len(sids), dtype=np.int32), np.zeros(len(sids), dtype=np.int32)
            for si, cell in enumerate(ps[9 : 9 + len(sids)]):
                fs = cell.split(":")
                gt = fs[gt_i] if 0 <= gt_i < len(fs) else "./."
                if "." not in gt and len(als := re.split(r"[/|]", gt)) == 2 and als[0].isdigit() and als[1].isdigit():
                    gvec[si] = int(als[0] != "0") + int(als[1] != "0")
                if 0 <= ad_i < len(fs) and "," in fs[ad_i]:
                    p0, p1 = fs[ad_i].split(",", 1)
                    p1 = p1.split(",", 1)[0]
                    if p0.isdigit() and p1.isdigit():
                        rvec[si], avec[si] = int(p0), int(p1)
            loci.append(f"{ps[0]}_{ps[1]}"); gt_rows.append(gvec); ref_rows.append(rvec); alt_rows.append(avec)

    n_s, n_l = len(sids), len(loci)
    gt_mat = np.vstack(gt_rows).T if gt_rows else np.empty((n_s, 0), dtype=np.int8)
    ref_mat = np.vstack(ref_rows).T if ref_rows else np.empty((n_s, 0), dtype=np.int32)
    alt_mat = np.vstack(alt_rows).T if alt_rows else np.empty((n_s, 0), dtype=np.int32)
    by_bio: Dict[str, List[int]] = defaultdict(list)
    for i, sid in enumerate(sids):
        by_bio[str(parse_sample_code(sid).get("replicate_pair_id") or sid)].append(i)

    qc_rows: List[Dict[str, Any]] = []
    for bio_id, idxs in sorted(by_bio.items()):
        ia = idxs[0]
        ib = idxs[1] if len(idxs) >= 2 else None
        sp_std = str(parse_sample_code(sids[ia]).get("species_standardized") or "")
        dp_a = ref_mat[ia] + alt_mat[ia]
        row: Dict[str, Any] = {
            "bio_individual_id": bio_id, "species_standardized": sp_std,
            "library_a": sids[ia], "library_b": sids[ib] if ib is not None else "",
            "mapped_reads_a": mapped_reads_by_sid.get(sids[ia], 0),
            "mapped_reads_b": mapped_reads_by_sid.get(sids[ib], 0) if ib is not None else 0,
            "n_called_a": int(np.sum(gt_mat[ia] >= 0)),
            "n_called_b": int(np.sum(gt_mat[ib] >= 0)) if ib is not None else 0,
            "n_shared_called": 0, "exact_gt_concordance": "",
            "mean_dp_a": round(float(np.mean(dp_a[gt_mat[ia] >= 0])), 2) if np.any(gt_mat[ia] >= 0) else "",
            "mean_dp_b": "",
        }
        if ib is not None:
            sh = (gt_mat[ia] >= 0) & (gt_mat[ib] >= 0)
            dp_b = ref_mat[ib] + alt_mat[ib]
            row["n_shared_called"] = int(np.sum(sh))
            if np.any(sh):
                row["exact_gt_concordance"] = round(float(np.mean(gt_mat[ia, sh] == gt_mat[ib, sh])), 4)
            if np.any(gt_mat[ib] >= 0):
                row["mean_dp_b"] = round(float(np.mean(dp_b[gt_mat[ib] >= 0])), 2)
        qc_rows.append(row)

    atomic_write_csv_rows(
        out_rep_qc_csv,
        ["bio_individual_id", "species_standardized", "library_a", "library_b", "mapped_reads_a", "mapped_reads_b",
         "n_called_a", "n_called_b", "n_shared_called", "exact_gt_concordance", "mean_dp_a", "mean_dp_b"],
        qc_rows,
    )
    lines = ["\t".join(["bio_individual_id", "member_libraries", *loci])]
    for bio_id, idxs in sorted(by_bio.items()):
        r_sum, a_sum = np.sum(ref_mat[idxs, :], axis=0), np.sum(alt_mat[idxs, :], axis=0)
        lines.append("\t".join([bio_id, ";".join(sids[i] for i in idxs), *(f"{int(r)},{int(a)}" if (r + a) > 0 else "." for r, a in zip(r_sum, a_sum))]))
    atomic_write_text(out_depths_tsv, "\n".join(lines) + "\n")
    og_called = {sids[i]: int(np.sum(gt_mat[i] >= 0)) for i in range(n_s) if sids[i].startswith("EREHIE")}
    return {"n_samples": n_s, "n_loci": n_l, "n_bio_individuals": len(by_bio), "outgroup_called": og_called}


def _consensus_from_bam(bam_path: Path, ref_len: int, *, samtools: str, min_dp: int = 2, min_frac: float = 0.65) -> Tuple[str, int, float]:
    proc = _run_cmd([samtools, "mpileup", "-aa", "-Q", "15", "-d", "500", str(bam_path)])
    arr, dp_sum, called = ["N"] * ref_len, 0, 0
    for ln in proc.stdout.splitlines():
        ps = ln.split("\t")
        if len(ps) < 5 or int(ps[3]) < min_dp or not (0 <= (pos := int(ps[1]) - 1) < ref_len):
            continue
        raw, cleaned, i, m = ps[4].upper(), [], 0, len(ps[4])
        while i < m:
            ch = raw[i]
            if ch == "^":
                i += 2; continue
            if ch in "+-":
                i += 1; digs = []
                while i < m and raw[i].isdigit():
                    digs.append(raw[i]); i += 1
                i += int("".join(digs)) if digs else 0; continue
            if ch in "ACGT":
                cleaned.append(ch)
            i += 1
        if len(cleaned) < min_dp:
            continue
        cnt = {b: cleaned.count(b) for b in "ACGT"}
        best_b, best_c = max(cnt.items(), key=lambda kv: kv[1])
        tot = sum(cnt.values())
        if best_c / float(max(1, tot)) >= min_frac:
            arr[pos] = best_b; called += 1; dp_sum += tot
    return "".join(arr), called, (dp_sum / float(max(1, called))) if called > 0 else 0.0


def build_aligned_organellar_msa(
    fastq_items: Sequence[Tuple[str, Path]], ref_name: str, ref_seq: str, out_fasta: Path, locus_label: str,
    *, minimap2: str, samtools: str, threads: int, min_called_bases: int,
) -> List[Dict[str, Any]]:
    with tempfile.TemporaryDirectory(prefix=f"pm_{locus_label}_") as td:
        td_p = Path(td)
        ref_fa, ref_mmi = td_p / f"{locus_label}_ref.fasta", td_p / f"{locus_label}_ref.mmi"
        ref_fa.write_text(f">{ref_name}\n{ref_seq}\n", encoding="utf-8")
        _run_cmd([minimap2, "-d", str(ref_mmi), "-x", "sr", str(ref_fa)])
        n_jobs = max(1, min(len(fastq_items), max(1, threads // 2)))
        tpj = max(1, threads // n_jobs)

        def _one(item: Tuple[str, Path]) -> Tuple[str, str, int, float]:
            sid, fq = item
            bam = td_p / f"{sid}.bam"
            _align_single_library(fq, sid, ref_mmi, bam, minimap2=minimap2, samtools=samtools, mapq=0, threads_per_job=tpj)
            seq, n_call, mean_dp = _consensus_from_bam(bam, len(ref_seq), samtools=samtools, min_dp=2, min_frac=0.65)
            return sid, seq, n_call, mean_dp

        with ThreadPoolExecutor(max_workers=n_jobs) as pool:
            results = list(pool.map(_one, fastq_items))

    qc_rows, kept = [], []
    for sid, seq, n_call, mean_dp in sorted(results, key=lambda x: x[0]):
        qc_rows.append({
            "locus": locus_label, "genetic_sample_id": sid, "reference_id": ref_name, "reference_len_bp": len(ref_seq),
            "called_bases": n_call, "pct_reference_covered": round(100.0 * n_call / max(1, len(ref_seq)), 3),
            "mean_called_depth": round(mean_dp, 2), "retained_in_msa": 1 if n_call >= min_called_bases else 0,
        })
        if n_call >= min_called_bases:
            kept.append((sid, seq))
    if len(kept) >= 3:
        mat = np.array([list(sq) for _, sq in kept], dtype="U1")
        n_called_col = np.sum(np.isin(mat, ["A", "C", "G", "T"]), axis=0)
        keep_cols = np.flatnonzero(n_called_col >= max(2, int(math.ceil(0.25 * len(kept)))))
        if keep_cols.size < min_called_bases:
            keep_cols = np.flatnonzero(n_called_col >= 2)
        trimmed = [(sid, "".join(mat[i, keep_cols].tolist())) for i, (sid, _) in enumerate(kept)]
        atomic_write_text(out_fasta, "".join(f">{sid}\n{sq}\n" for sid, sq in trimmed))
        logger.info("Wrote aligned %s MSA (%d samples x %d homologous sites) -> %s", locus_label, len(trimmed), int(keep_cols.size), out_fasta)
    return qc_rows


def run_remap_and_organellar(
    *, raw_reads_dir: Path, rad_ref: Path, vcf_ref_contigs: Optional[Path],
    out_vcf_gz: Path, out_depths_tsv: Path, out_rep_qc_csv: Path,
    plastome_refs: Path, its_refs: Path, organellar_out_dir: Path,
    threads: Optional[int] = None, min_dp: int = 6, max_missing_frac: float = 0.70, min_samples_per_contig: int = 10,
) -> Dict[str, Any]:
    threads = resolve_max_workers(default=58) if threads is None else (1 if os.environ.get("PLANTMATICS_IN_FORK_WORKER", "").strip() == "1" else max(1, int(threads)))
    minimap2, samtools, bcftools = _require_bio_bin("minimap2"), _require_bio_bin("samtools"), _require_bio_bin("bcftools")
    fqs = sorted(p for p in raw_reads_dir.iterdir() if p.is_file() and re.search(r"\.(?:fq|fastq)(?:\.gz)?$", p.name, re.I))
    if not fqs:
        raise FileNotFoundError(f"No FASTQ files found in {raw_reads_dir}")
    fastq_items = [(extract_fastq_sample_id(p), p) for p in fqs]
    logger.info("Discovered %d raw nextRAD FASTQ libraries (threads=%d).", len(fastq_items), threads)

    with tempfile.TemporaryDirectory(prefix="pm_nextrad_remap_") as td:
        td_p = Path(td)
        ref_clean, ref_mmi = td_p / "ref_packera_clean.fasta", td_p / "ref_packera.mmi"
        contig_lens = _write_clean_nonempty_fasta(rad_ref, ref_clean)
        _run_cmd([samtools, "faidx", str(ref_clean)])
        _run_cmd([minimap2, "-d", str(ref_mmi), "-x", "sr", str(ref_clean)])

        n_jobs = max(1, min(len(fastq_items), max(1, threads // 3)))
        tpj = max(1, threads // n_jobs)
        logger.info("Aligning %d libraries to %d non-empty contigs (%d jobs x %d threads)...", len(fastq_items), len(contig_lens), n_jobs, tpj)
        with ThreadPoolExecutor(max_workers=n_jobs) as pool:
            aln_res = [f.result() for f in [
                pool.submit(_align_single_library, fq, sid, ref_mmi, td_p / f"{sid}.bam", minimap2=minimap2, samtools=samtools, mapq=20, threads_per_job=tpj)
                for sid, fq in fastq_items
            ]]
        aln_res.sort(key=lambda x: x[0])
        bam_list = td_p / "bams.txt"
        bam_list.write_text("\n".join(str(b) for _, b, _ in aln_res) + "\n", encoding="utf-8")

        contig_cov_samples: Dict[str, int] = defaultdict(int)
        mapped_reads_by_sid: Dict[str, int] = {}
        for sid, _, cnts in aln_res:
            mapped_reads_by_sid[sid] = int(sum(cnts.values()))
            for ctg, c in cnts.items():
                if c >= 3:
                    contig_cov_samples[ctg] += 1

        target_contigs = {c for c, ns in contig_cov_samples.items() if ns >= min_samples_per_contig and c in contig_lens}
        if vcf_ref_contigs and vcf_ref_contigs.is_file():
            target_contigs.update(cid for hdr, _ in _read_fasta_entries(vcf_ref_contigs) if (cid := hdr.split()[0]) in contig_lens)
        sorted_contigs = sorted(target_contigs)
        logger.info("Joint calling variants across %d qualifying RAD contigs...", len(sorted_contigs))

        n_shards = max(1, min(28, threads // 2, len(sorted_contigs)))
        shard_jobs = []
        for si, arr in enumerate(np.array_split(np.array(sorted_contigs, dtype=object), n_shards)):
            if arr.size == 0:
                continue
            bed_p = td_p / f"shard_{si:02d}.bed"
            bed_p.write_text("".join(f"{c}\t0\t{contig_lens[c]}\n" for c in arr.tolist()), encoding="utf-8")
            shard_jobs.append((si, bed_p, td_p / f"shard_{si:02d}.vcf.gz"))

        with ThreadPoolExecutor(max_workers=len(shard_jobs)) as pool:
            shard_vcfs = list(pool.map(
                lambda sj: _call_vcf_shard(sj[0], sj[1], ref_clean, bam_list, sj[2], bcftools=bcftools, min_dp=min_dp, max_missing_frac=max_missing_frac),
                shard_jobs,
            ))

        out_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
        tmp_vcf = out_vcf_gz.parent / f".{out_vcf_gz.name}.tmp"
        _run_cmd([bcftools, "concat", "-a", "-D", "--threads", str(min(16, threads)), "-Oz", "-o", str(tmp_vcf), *(str(p) for p in shard_vcfs)])
        os.replace(tmp_vcf, out_vcf_gz)
        _run_cmd([bcftools, "index", "-f", "-t", str(out_vcf_gz)])

    vcf_summary = _export_replicates_and_bio_depths(out_vcf_gz, out_depths_tsv, out_rep_qc_csv, mapped_reads_by_sid)
    cp_name, cp_seq = _select_canonical_reference(plastome_refs, ("Packera_dubia", "Packera_millefolium", "Packera_pauciflora"), 100000, 175000)
    its_name, its_seq = _select_canonical_reference(its_refs, ("KJ418347", "KF584246", "Packera_aurea", "Packera_dubia"), 450, 900)
    organellar_out_dir.mkdir(parents=True, exist_ok=True)
    cp_qc = build_aligned_organellar_msa(fastq_items, cp_name, cp_seq, organellar_out_dir / "skimmed_plastid_aligned.fasta", "plastid", minimap2=minimap2, samtools=samtools, threads=threads, min_called_bases=100)
    its_qc = build_aligned_organellar_msa(fastq_items, its_name, its_seq, organellar_out_dir / "skimmed_its_aligned.fasta", "its", minimap2=minimap2, samtools=samtools, threads=threads, min_called_bases=80)
    atomic_write_csv_rows(
        organellar_out_dir / "skimmed_organellar_alignment_qc.csv",
        ["locus", "genetic_sample_id", "reference_id", "reference_len_bp", "called_bases", "pct_reference_covered", "mean_called_depth", "retained_in_msa"],
        cp_qc + its_qc,
    )
    logger.info("Completed 31-sample nextRAD re-mapping (%d loci, outgroups=%s) + organellar MSAs.", vcf_summary["n_loci"], vcf_summary["outgroup_called"])
    return vcf_summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    ap = argparse.ArgumentParser(description="Re-map 31 nextRAD libraries with outgroups and build aligned plastome/ITS MSAs.")
    ap.add_argument("--raw-reads-dir", type=Path, default=PROJECT_ROOT / "data/genomics/nextrad_raw_reads")
    ap.add_argument("--rad-ref", type=Path, default=PROJECT_ROOT / "data/genomics/snpsaurus_nextrad/ref_packera.fasta")
    ap.add_argument("--vcf-ref-contigs", type=Path, default=PROJECT_ROOT / "data/genomics/snpsaurus_nextrad/vcfref_packera_rm.txt.fasta")
    ap.add_argument("--out-vcf", type=Path, default=PROJECT_ROOT / "data/genomics/snpsaurus_nextrad/packera_outgroup_remapped.vcf.gz")
    ap.add_argument("--out-depths-tsv", type=Path, default=PROJECT_ROOT / "data/genomics/snpsaurus_nextrad/packera_bio_individual_depths.tsv")
    ap.add_argument("--out-rep-qc-csv", type=Path, default=PROJECT_ROOT / "data/genomics/snpsaurus_nextrad/packera_replicate_concordance.csv")
    ap.add_argument("--plastome-refs", type=Path, default=PROJECT_ROOT / "data/genomics/public_organellar_and_loci/public_packera_18complete_plastomes.fasta")
    ap.add_argument("--its-refs", type=Path, default=PROJECT_ROOT / "data/genomics/public_organellar_and_loci/public_packera_its_ets.fasta")
    ap.add_argument("--organellar-out-dir", type=Path, default=PROJECT_ROOT / "data/genomics/public_organellar_and_loci")
    ap.add_argument("-j", "--threads", type=int, default=resolve_max_workers(default=58))
    args = ap.parse_args(argv)
    run_remap_and_organellar(
        raw_reads_dir=args.raw_reads_dir, rad_ref=args.rad_ref, vcf_ref_contigs=args.vcf_ref_contigs,
        out_vcf_gz=args.out_vcf, out_depths_tsv=args.out_depths_tsv, out_rep_qc_csv=args.out_rep_qc_csv,
        plastome_refs=args.plastome_refs, its_refs=args.its_refs, organellar_out_dir=args.organellar_out_dir,
        threads=args.threads,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
