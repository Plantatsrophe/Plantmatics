#!/usr/bin/env python3
"""Per-voucher nuclear ParaLoss-1272 exon consensus affinity against Dryad Packera alignments."""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv, gzip, io, math, re, subprocess, sys, tarfile, tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path: sys.path.insert(0, str(PROJECT_ROOT))
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_bytes, resolve_bio_binary
from plantmatics.genomics.ingest.step06_rad_paraloss_homology import _read_fasta_dict, _revcomp, map_rad_contigs_to_paraloss
from plantmatics.genomics.ingest.step06_sample_metadata_utils import clean_sample_id, discover_genomic_inputs
from plantmatics.genomics.ingest.step06_synonym_utils import extract_species_from_seed_key
from plantmatics.genomics.ingest.step06_vcf_dosage_utils import _extract_cell_depths

QUERY_PARALOSS_AFFINITY_COLS: Tuple[str, ...] = (
    "genetic_sample_id", "replicate_pair_id", "population_id", "taxon_or_query", "is_query",
    "n_shared_nuclear_loci", "shared_nuclear_bp", "nearest_nuclear_species", "nearest_p_dist",
    "nearest_jc69_dist", "second_nuclear_species", "second_p_dist", "dist_paupercula",
    "dist_anonyma", "dist_millefolium", "dist_obovata", "dist_aurea", "dist_dubia", "dist_schweinitziana",
)
_TARGET_CONGENERS = (
    ("dist_paupercula", "Packera paupercula"), ("dist_anonyma", "Packera anonyma"), ("dist_millefolium", "Packera millefolium"),
    ("dist_obovata", "Packera obovata"), ("dist_aurea", "Packera aurea"), ("dist_dubia", "Packera dubia"), ("dist_schweinitziana", "Packera schweinitziana"),
)
_TRUTHY, _ACGT, _CIGAR_RE = frozenset({"1", "TRUE", "True", "true"}), frozenset({"A", "C", "G", "T"}), re.compile(r"(\d+)([MIDNSHP=X])")
_HET_IUPAC = {"AG": "R", "GA": "R", "CT": "Y", "TC": "Y", "GC": "S", "CG": "S", "AT": "W", "TA": "W", "GT": "K", "TG": "K", "AC": "M", "CA": "M"}
_IUPAC_RC = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
_Q_LUT, _R_LUT = np.full(256, -1, dtype=np.int8), np.full(256, -1, dtype=np.int8)
_Q_LUT[np.frombuffer(b"ACGTRYSWKM", dtype=np.uint8)], _R_LUT[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(10, dtype=np.int8), np.arange(4, dtype=np.int8)
_MM_MAT = np.array([
    [0.0, 1.0, 1.0, 1.0], [1.0, 0.0, 1.0, 1.0], [1.0, 1.0, 0.0, 1.0], [1.0, 1.0, 1.0, 0.0], [0.5, 1.0, 0.5, 1.0],
    [1.0, 0.5, 1.0, 0.5], [1.0, 0.5, 0.5, 1.0], [0.5, 1.0, 1.0, 0.5], [1.0, 1.0, 0.5, 0.5], [0.5, 0.5, 1.0, 1.0],
], dtype=np.float32)


def _load_single_copy_map(gdir: Path) -> Dict[str, str]:
    mp = next((p for p in (gdir / "public_catalogs" / "public_packera_rad_paraloss_map.tsv", gdir / "public_packera_rad_paraloss_map.tsv") if p.is_file() and p.stat().st_size > 0), None)
    if mp is None and (cand_s := map_rad_contigs_to_paraloss(gdir).get("out_tsv")):
        mp = Path(cand_s) if Path(cand_s).is_file() and Path(cand_s).stat().st_size > 0 else None
    if mp is None: return {}
    out: Dict[str, str] = {}
    with mp.open("r", encoding="utf-8", errors="ignore", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cid, loc = str(r.get("contig_id") or "").strip(), str(r.get("paraloss_locus") or "").strip()
            if not cid or not loc: continue
            try: wt = float(r.get("locus_paralogy_weight") or 0.0)
            except ValueError: wt = 0.0
            if str(r.get("paralogy_class") or "").strip().lower() == "single_copy" or wt >= 1.4: out[cid] = loc
    return out


def _load_passing_samples(samples_csv: Path) -> List[Dict[str, Any]]:
    if not samples_csv.is_file(): return []
    out, seen = [], set()
    with samples_csv.open("r", encoding="utf-8-sig", errors="ignore", newline="") as fh:
        for r in csv.DictReader(fh):
            sid = str(r.get("genetic_sample_id") or "").strip()
            if not sid or sid in seen or str(r.get("geno_quality_pass") or "").strip() not in _TRUTHY: continue
            seen.add(sid); pop_id, sp = str(r.get("population_id") or "").strip(), str(r.get("species_standardized") or "").strip()
            is_q = 1 if str(r.get("is_putative_novel_or_hybrid_query") or "").strip() in _TRUTHY else 0
            out.append({"genetic_sample_id": sid, "replicate_pair_id": str(r.get("replicate_pair_id") or "").strip(), "population_id": pop_id, "taxon_or_query": f"{sp} ({pop_id})" if (is_q and pop_id) else (sp or sid), "is_query": is_q})
    return out


def _parse_vcf_contig_calls(vcf_p: Path, mapped: Dict[str, str], ref_fa: Dict[str, str], pass_rows: Sequence[Dict[str, Any]]) -> Tuple[Dict[str, Set[str]], Dict[str, Dict[str, Dict[int, str]]]]:
    opener = gzip.open if vcf_p.name.lower().endswith(".gz") else open
    called, subs, active_cols, fmt_cache = {r["genetic_sample_id"]: set() for r in pass_rows}, {r["genetic_sample_id"]: {} for r in pass_rows}, [], {}
    with opener(vcf_p, "rt", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("##"): continue
            if line.startswith("#CHROM"):
                vcols = {clean_sample_id(s): i for i, s in enumerate(line.rstrip("\r\n").split("\t")[9:])}
                active_cols = [(vcols[cs], r["genetic_sample_id"]) for r in pass_rows if (cs := clean_sample_id(r["genetic_sample_id"])) in vcols]
                if not active_cols: break
                continue
            if (tab1 := line.find("\t")) <= 0 or line[:tab1] not in mapped or not active_cols: continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 10: continue
            try: pos0 = int(parts[1]) - 1
            except ValueError: continue
            chrom, ref_b = parts[0], parts[3].upper()
            if not (0 <= pos0 < len(ref_fa[chrom])): continue
            alleles, is_snp_ref, fmt_raw = ([ref_b] + [a.upper() for a in parts[4].split(",")]), (ref_b in _ACGT), parts[8]
            if (fhit := fmt_cache.get(fmt_raw)) is None:
                fidx = {tag: i for i, tag in enumerate(fmt_raw.split(":"))}
                fhit = fmt_cache[fmt_raw] = (fidx, fidx.get("GT", -1), fidx.get("PF", -1), fidx.get("FT", -1))
            fmt_idx, gt_i, pf_i, ft_i = fhit; n_parts = len(parts)
            for v_idx, sid in active_cols:
                if (col_i := 9 + v_idx) >= n_parts: continue
                fields = parts[col_i].split(":"); n_f = len(fields)
                if (0 <= pf_i < n_f and fields[pf_i].strip().upper() == "FAIL") or (0 <= ft_i < n_f and fields[ft_i].strip().upper() not in ("", ".", "PASS")): continue
                gt_tok = fields[gt_i] if 0 <= gt_i < n_f else "."
                if not gt_tok or "." in gt_tok: continue
                try: a_idxs = [int(x) for x in gt_tok.replace("|", "/").split("/") if x != ""]
                except ValueError: continue
                if not a_idxs: continue
                nr, na = _extract_cell_depths(fields, fmt_idx, sum(1 for a in a_idxs if a > 0) / float(len(a_idxs)))
                if not (math.isfinite(nr) and math.isfinite(na)) or (nr + na) < 4.0: continue
                called[sid].add(chrom)
                if is_snp_ref:
                    uniq = sorted(set(a_idxs))
                    if len(uniq) == 1 and 0 < uniq[0] < len(alleles) and (ab := alleles[uniq[0]]) in _ACGT: subs[sid].setdefault(chrom, {})[pos0] = ab
                    elif len(uniq) == 2 and 0 <= uniq[0] < len(alleles) and 0 <= uniq[1] < len(alleles) and alleles[uniq[0]] in _ACGT and alleles[uniq[1]] in _ACGT and (code := _HET_IUPAC.get(alleles[uniq[0]] + alleles[uniq[1]])):
                        subs[sid].setdefault(chrom, {})[pos0] = code
    return called, subs


def _eval_aln(st: str, q_ori: str, q_arr: np.ndarray, t_arr: np.ndarray, cons_u8: np.ndarray, keep_cols: np.ndarray) -> Optional[Tuple[str, np.ndarray, np.ndarray, int, int, float]]:
    if q_arr.size < 40: return None
    q_b = np.frombuffer(q_ori.encode("ascii", errors="replace"), dtype=np.uint8)[q_arr]; vq = _R_LUT[q_b] >= 0
    if (nv := int(np.count_nonzero(vq))) < 40: return None
    nm = int(np.count_nonzero(vq & (q_b == cons_u8[t_arr]))); return (st, q_arr, keep_cols[t_arr].astype(np.int32), nv, nm, nm / float(nv))


def _ungapped_kmer_align(cids: Sequence[str], ref_fa: Dict[str, str], cons_str: str, cons_u8: np.ndarray, keep_cols: np.ndarray, k: int = 15) -> Dict[str, Tuple[str, np.ndarray, np.ndarray, int, int, float]]:
    q_kidx: Dict[str, List[Tuple[str, str, int]]] = defaultdict(list)
    for cid in cids:
        for st, qs in (("+", ref_fa[cid]), ("-", _revcomp(ref_fa[cid]))):
            for qi in range(max(0, len(qs) - k + 1)):
                if len(km := qs[qi : qi + k]) == k and all(ch in _ACGT for ch in km): q_kidx[km].append((cid, st, qi))
    if not q_kidx: return {}
    hits, cons_len, out = defaultdict(Counter), len(cons_str), {}
    for ti in range(max(0, cons_len - k + 1)):
        for cid, st, qi in q_kidx.get(cons_str[ti : ti + k], ()): hits[(cid, st)][ti - qi] += 1
    for cid in cids:
        if (best := min(((-cnt, so, off, st) for so, st in ((0, "+"), (1, "-")) if (cm := hits.get((cid, st))) for off, cnt in [min(cm.items(), key=lambda kv: (-kv[1], kv[0]))]), default=None)) is None: continue
        off, st = best[2], best[3]; qseq = ref_fa[cid] if st == "+" else _revcomp(ref_fa[cid]); q0, q1 = max(0, -off), min(len(qseq), cons_len - off)
        if (ev := _eval_aln(st, qseq, np.arange(q0, q1, dtype=np.int32), np.arange(off + q0, off + q1, dtype=np.int32), cons_u8, keep_cols)) is not None: out[cid] = ev
    return out


def _minimap2_align_contigs(mm2_bin: str, cids: Sequence[str], ref_fa: Dict[str, str], cons_str: str, cons_u8: np.ndarray, keep_cols: np.ndarray) -> Dict[str, Tuple[str, np.ndarray, np.ndarray, int, int, float]]:
    if not cids or not cons_str: return {}
    cons_len, out, rank_best = len(cons_str), {}, {}
    with tempfile.TemporaryDirectory(prefix="pm_mm2_pl_") as td:
        tgt_fa, qry_fa = Path(td) / "t.fa", Path(td) / "q.fa"
        tgt_fa.write_text(f">c\n{cons_str}\n", encoding="ascii"); qry_fa.write_text("".join(f">{c}\n{ref_fa[c]}\n" for c in cids), encoding="ascii")
        proc = subprocess.run([mm2_bin, "-x", "sr", "-c", "-k", "15", "-w", "5", "-t", "1", str(tgt_fa), str(qry_fa)], capture_output=True, text=True, check=False)
        if proc.returncode != 0: return {}
        for ln in proc.stdout.splitlines():
            parts = ln.split("\t")
            if len(parts) < 12 or (cid := parts[0].strip()) not in ref_fa or (st := parts[4]) not in ("+", "-") or not (cg_tag := next((t for t in parts[12:] if t.startswith("cg:Z:")), "")): continue
            qs, qe, ts, q_ori = int(parts[2]), int(parts[3]), int(parts[7]), (ref_fa[cid] if st == "+" else _revcomp(ref_fa[cid]))
            qlen, qi, ti, ql, tl = len(q_ori), 0, 0, [], []
            for len_s, op in _CIGAR_RE.findall(cg_tag[5:]):
                ln_op = int(len_s)
                if op in ("M", "=", "X"):
                    bq, bt = (qs + qi) if st == "+" else (qlen - qe + qi), ts + ti; d0, d1 = max(0, -bq, -bt), min(ln_op, qlen - bq, cons_len - bt)
                    if d1 > d0: ql.extend(range(bq + d0, bq + d1)); tl.extend(range(bt + d0, bt + d1))
                    qi += ln_op; ti += ln_op
                elif op == "I": qi += ln_op
                elif op in ("D", "N"): ti += ln_op
            if (ev := _eval_aln(st, q_ori, np.asarray(ql, dtype=np.int32), np.asarray(tl, dtype=np.int32), cons_u8, keep_cols)) is None: continue
            rk = (1 if "tp:A:P" in parts[12:] else 0, ev[4], ev[3], ev[5])
            if cid not in rank_best or rk > rank_best[cid]: rank_best[cid], out[cid] = rk, ev
    return out


def _load_and_align_loci(tar_p: Path, mapped: Dict[str, str], called_contigs: Set[str], ref_fa: Dict[str, str]) -> Dict[str, Tuple[str, np.ndarray, np.ndarray, List[Tuple[str, List[int]]]]]:
    loc_to_cids: Dict[str, List[str]] = defaultdict(list)
    for cid in sorted(called_contigs):
        if cid in mapped and cid in ref_fa: loc_to_cids[mapped[cid]].append(cid)
    if not loc_to_cids: return {}
    mm2_bin, bases_u8, aligned = resolve_bio_binary("minimap2"), np.array([65, 67, 71, 84], dtype=np.uint8), {}
    try: tf = tarfile.open(tar_p, "r:gz")
    except (OSError, tarfile.TarError): return {}
    with tf:
        members = [m for m in tf.getmembers() if m.isfile()]
        by_exact, by_stem, by_stem_lo = {m.name.lstrip("./"): m for m in members}, {Path(m.name).stem: m for m in reversed(members)}, {Path(m.name).stem.lower(): m for m in reversed(members)}
        for loc_id, loc_cids in sorted(loc_to_cids.items()):
            mem = by_exact.get(f"loci/{loc_id}.fasta") or by_exact.get(f"{loc_id}.fasta") or by_stem.get(loc_id) or by_stem_lo.get(loc_id.lower())
            if mem is None or (raw_fh := tf.extractfile(mem)) is None: continue
            recs, cur_sp, buf = [], "", []
            with io.TextIOWrapper(raw_fh, encoding="utf-8", errors="ignore") as txt_fh:
                for ln in txt_fh:
                    if not (s := ln.strip()): continue
                    if s.startswith(">"):
                        if cur_sp and buf: recs.append((cur_sp, "".join(buf).upper()))
                        sp = extract_species_from_seed_key(s[1:].strip()); cur_sp, buf = (sp if sp.startswith("Packera ") else ""), []
                    elif cur_sp: buf.append(s.replace(" ", ""))
            if cur_sp and buf: recs.append((cur_sp, "".join(buf).upper()))
            if not recs: continue
            msa_len = max(len(sq) for _, sq in recs); mat, sp_map = np.full((len(recs), msa_len), ord("-"), dtype=np.uint8), defaultdict(list)
            for idx, (sp, sq) in enumerate(recs):
                b_sq = sq.encode("ascii", errors="replace"); mat[idx, : len(b_sq)] = np.frombuffer(b_sq, dtype=np.uint8); sp_map[sp].append(idx)
            recs.clear(); counts = np.stack([np.count_nonzero(mat == bv, axis=0) for bv in bases_u8]); max_idx = np.argmax(counts, axis=0)
            if (keep_cols := np.flatnonzero(counts[max_idx, np.arange(msa_len)] > 0)).size < 40: continue
            cons_u8 = bases_u8[max_idx[keep_cols]]; cons_str = cons_u8.tobytes().decode("ascii")
            chosen = _minimap2_align_contigs(mm2_bin, loc_cids, ref_fa, cons_str, cons_u8, keep_cols) if mm2_bin else {}
            if miss_a := [c for c in loc_cids if c not in chosen or chosen[c][3] < 40]:
                for c, ra in _ungapped_kmer_align(miss_a, ref_fa, cons_str, cons_u8, keep_cols, k=15).items():
                    if ra[3] >= 40 and ra[5] >= 0.60: chosen[c] = ra
            if still_short := [c for c in loc_cids if c not in chosen or chosen[c][3] < 40]:
                for c, r11 in _ungapped_kmer_align(still_short, ref_fa, cons_str, cons_u8, keep_cols, k=11).items():
                    if r11[3] >= 40 and r11[5] >= 0.60: chosen[c] = r11
            sp_groups = sorted(sp_map.items())
            aligned.update({c: (st, q_arr, _R_LUT[mat[:, m_arr]], sp_groups) for c, (st, q_arr, m_arr, nv, _nm, ident) in chosen.items() if nv >= 40 and ident >= 0.60})
    return aligned


def _score_sample_row(meta: Dict[str, Any], called_cids: Sequence[str], contig_subs: Dict[str, Dict[int, str]], ref_fa: Dict[str, str], aligned_data: Dict[str, Tuple[str, np.ndarray, np.ndarray, List[Tuple[str, List[int]]]]]) -> Dict[str, Any]:
    sp_mm, sp_bp, sp_loci = defaultdict(float), defaultdict(int), defaultdict(int)
    for cid in called_cids:
        if (aln := aligned_data.get(cid)) is None: continue
        st, q_arr, r_mat, sp_groups = aln
        cons_q = "".join(c_subs.get(i, ch) for i, ch in enumerate(ref_fa[cid])) if (c_subs := contig_subs.get(cid)) else ref_fa[cid]
        q_codes = _Q_LUT[np.frombuffer((cons_q if st == "+" else cons_q.translate(_IUPAC_RC)[::-1]).encode("ascii", errors="replace"), dtype=np.uint8)[q_arr]]
        if int(np.count_nonzero(q_valid := q_codes >= 0)) < 40: continue
        qc, r_sub = q_codes[q_valid], r_mat[:, q_valid]; v_mask = r_sub >= 0; bp_vec = np.count_nonzero(v_mask, axis=1)
        if not np.any(bp_vec >= 40): continue
        mm_vec = np.sum(np.where(v_mask, _MM_MAT[qc[None, :], np.where(v_mask, r_sub, 0)], 0.0), axis=1, dtype=np.float64)
        for sp, r_idxs in sp_groups:
            if (best := max(((int(bp_vec[ri]), -float(mm_vec[ri])) for ri in r_idxs if int(bp_vec[ri]) >= 40), default=None)) is not None:
                sp_bp[sp] += best[0]; sp_mm[sp] -= best[1]; sp_loci[sp] += 1
    eligible = {sp: (sp_mm[sp] / float(bp), bp, sp_loci[sp]) for sp, bp in sp_bp.items() if bp >= 40}
    n1_sp = n2_sp = n1_p = n1_jc = n2_p = ""; n1_loci = n1_bp = 0
    if eligible:
        min_loci, min_bp = max(1, math.ceil(0.5 * max(v[2] for v in eligible.values()))), max(40, int(0.5 * max(v[1] for v in eligible.values())))
        pool_r = sorted([(sp, v[0], v[1], v[2]) for sp, v in eligible.items() if v[2] >= min_loci and v[1] >= min_bp] or [(sp, v[0], v[1], v[2]) for sp, v in eligible.items()], key=lambda x: (x[1], -x[2], x[0]))
        n1_sp, p1, n1_bp, n1_loci = pool_r[0]; n1_p, n1_jc = f"{p1:.5f}", f"{max(0.0, -0.75 * math.log(1.0 - (4.0 / 3.0) * min(p1, 0.74))):.5f}"
        if len(pool_r) >= 2: n2_sp, n2_p = pool_r[1][0], f"{pool_r[1][1]:.5f}"
    row = {**meta, "n_shared_nuclear_loci": n1_loci, "shared_nuclear_bp": n1_bp, "nearest_nuclear_species": n1_sp, "nearest_p_dist": n1_p, "nearest_jc69_dist": n1_jc, "second_nuclear_species": n2_sp, "second_p_dist": n2_p}
    for col_name, sp_name in _TARGET_CONGENERS: row[col_name] = f"{eligible[sp_name][0]:.5f}" if sp_name in eligible else ""
    return row


def compute_query_paraloss_nuclear_affinity(genomics_dir: Path, out_dir: Path, *, parsed_samples_csv: Optional[Path] = None, max_workers: Optional[int] = None) -> List[Dict[str, Any]]:
    """Score each passing nextRAD library against Dryad ParaLoss-1272 nuclear exon alignments."""
    gdir, odir = Path(genomics_dir), Path(out_dir)
    if not (mapped := _load_single_copy_map(gdir)): return []
    rad_p = next((p for p in (gdir / "snpsaurus_nextrad" / "ref_packera.fasta", gdir / "ref_packera.fasta") if p.is_file()), next((p for p in sorted((gdir / "snpsaurus_nextrad").glob("*.fasta")) if p.is_file()), None) if (gdir / "snpsaurus_nextrad").is_dir() else None)
    if rad_p is None: return []
    ref_fa = {k.split()[0]: v for k, v in _read_fasta_dict(rad_p).items() if k.split()[0] in mapped}
    if not (mapped := {c: loc for c, loc in mapped.items() if c in ref_fa}) or not (pass_rows := _load_passing_samples(Path(parsed_samples_csv) if parsed_samples_csv is not None else (odir / "parsed_genomic_samples.csv"))): return []
    vcf_c = gdir / "snpsaurus_nextrad" / "packera_outgroup_remapped.vcf.gz"
    vcf_p = vcf_c if vcf_c.is_file() else (vfiles[0] if (vfiles := discover_genomic_inputs(gdir).variant_files) else None)
    tar_p = next((p for p in (gdir / "public_nuclear_backbone" / "public_packera_hybseq_loci.tar.gz", gdir / "public_packera_hybseq_loci.tar.gz") if p.is_file()), None)
    if vcf_p is None or tar_p is None: return []
    sample_called, sample_subs = _parse_vcf_contig_calls(vcf_p, mapped, ref_fa, pass_rows)
    aligned_data = _load_and_align_loci(tar_p, mapped, set().union(*sample_called.values()) if sample_called else set(), ref_fa)
    n_w = resolve_max_workers(default=8, cap=16) if max_workers is None else max(1, min(16, int(max_workers)))
    def _score_one(meta: Dict[str, Any]) -> Dict[str, Any]: return _score_sample_row(meta, sorted(sample_called.get(meta["genetic_sample_id"], ())), sample_subs.get(meta["genetic_sample_id"], {}), ref_fa, aligned_data)
    if n_w > 1 and len(pass_rows) > 1:
        with ThreadPoolExecutor(max_workers=min(n_w, len(pass_rows))) as pool: out_rows = list(pool.map(_score_one, pass_rows))
    else: out_rows = [_score_one(pr) for pr in pass_rows]
    odir.mkdir(parents=True, exist_ok=True); buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(QUERY_PARALOSS_AFFINITY_COLS), extrasaction="ignore", lineterminator="\n"); w.writeheader(); w.writerows(out_rows)
    atomic_write_bytes(odir / "query_paraloss1272_nuclear_affinity.csv", buf.getvalue().encode("utf-8"))
    return out_rows
