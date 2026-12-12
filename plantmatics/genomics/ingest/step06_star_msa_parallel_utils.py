"""Parallel pairwise star-MSA alignment helpers (MAFFT threads / banded NW processes) for Step 06."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import os
from pathlib import Path
import re
import subprocess
import tempfile
from typing import List, Sequence, Set, Tuple

import numpy as np

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import resolve_bio_binary


def _kmers_11(seq: str) -> Set[str]:
    s = re.sub(r"[^ACGT]", "", seq.upper())
    return {s[i : i + 11] for i in range(max(0, len(s) - 10))} if len(s) >= 11 else set()


def _mafft_or_seeded_align_pair(ref: str, qry: str) -> Tuple[str, str]:
    if mafft_bin := resolve_bio_binary("mafft"):
        try:
            with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False, encoding="utf-8") as tf:
                tf.write(f">r\n{ref}\n>q\n{qry}\n")
                tmp_p = Path(tf.name)
            try:
                proc = subprocess.run([mafft_bin, "--quiet", "--auto", str(tmp_p)], capture_output=True, text=True, timeout=30, check=False)
                if proc.returncode == 0 and ">" in proc.stdout:
                    parts = ["".join(b.splitlines()[1:]).upper() for b in proc.stdout.split(">")[1:]]
                    if len(parts) == 2 and len(parts[0]) == len(parts[1]) and len(parts[0]) > 0:
                        return parts[0], parts[1]
            finally:
                tmp_p.unlink(missing_ok=True)
        except Exception:
            pass
    k_len, r_pos, dup_k = 13, {}, set()
    for i in range(0, len(ref) - k_len + 1, 4):
        km = ref[i : i + k_len]
        if "N" not in km:
            dup_k.add(km) if km in r_pos else r_pos.setdefault(km, i)
    anchors, pr, pq = [], -1, -1
    for j in range(0, len(qry) - k_len + 1, 4):
        km = qry[j : j + k_len]
        if km not in dup_k and (ri := r_pos.get(km)) is not None and ri >= pr and j >= pq and abs((ri - pr) - (j - pq)) <= 400:
            anchors.append((ri, j))
            pr, pq = ri + k_len, j + k_len
    out_r, out_q, cr, cq = [], [], 0, 0
    for ar_i, aq_i in [*anchors, (len(ref), len(qry))]:
        sr, sq = ref[cr:ar_i], qry[cq:aq_i]
        while len(sr) > 2200 or len(sq) > 2200:
            c1, c2 = min(len(sr), 2000), min(len(sq), 2000)
            p_r, p_q = _banded_nw_align_pair(sr[:c1], sq[:c2], band=64)
            out_r.append(p_r); out_q.append(p_q)
            sr, sq = sr[c1:], sq[c2:]
        if sr or sq:
            p_r, p_q = _banded_nw_align_pair(sr, sq, band=64)
            out_r.append(p_r); out_q.append(p_q)
        if ar_i < len(ref) and aq_i < len(qry):
            out_r.append(ref[ar_i : ar_i + k_len]); out_q.append(qry[aq_i : aq_i + k_len])
            cr, cq = ar_i + k_len, aq_i + k_len
    return "".join(out_r), "".join(out_q)


def _banded_nw_align_pair(ref: str, qry: str, band: int = 80) -> Tuple[str, str]:
    n, m = len(ref), len(qry)
    band = max(band, abs(n - m) + 32)
    if n > 2500 or m > 2500:
        return _mafft_or_seeded_align_pair(ref, qry)
    dp = np.full((n + 1, m + 1), -10**9, dtype=np.int32)
    bt = np.zeros((n + 1, m + 1), dtype=np.int8)
    dp[0, 0] = 0
    for i in range(1, min(n, band) + 1):
        dp[i, 0], bt[i, 0] = -2 * i, 1
    for j in range(1, min(m, band) + 1):
        dp[0, j], bt[0, j] = -2 * j, 2
    for i in range(1, n + 1):
        ri = ref[i - 1]
        for j in range(max(1, i - band), min(m, i + band) + 1):
            sm = dp[i - 1, j - 1] + (2 if ri == qry[j - 1] else -1)
            su, sl = dp[i - 1, j] - 2, dp[i, j - 1] - 2
            dp[i, j], bt[i, j] = (sm, 0) if (sm >= su and sm >= sl) else ((su, 1) if su >= sl else (sl, 2))
    ar, aq, i, j = [], [], n, m
    while i > 0 or j > 0:
        mv = int(bt[i, j]) if (i > 0 and j > 0) else (1 if i > 0 else 2)
        if mv == 0:
            ar.append(ref[i - 1]); aq.append(qry[j - 1]); i -= 1; j -= 1
        elif mv == 1:
            ar.append(ref[i - 1]); aq.append("-"); i -= 1
        else:
            ar.append("-"); aq.append(qry[j - 1]); j -= 1
    return "".join(reversed(ar)), "".join(reversed(aq))


def _slice_homologous(ref: str, sq: str) -> str:
    if len(sq) <= int(2.2 * len(ref)):
        return sq
    rk = _kmers_11(ref)
    hits = [i for i in range(0, max(1, len(sq) - 10), 11) if sq[i : i + 11] in rk]
    mid = int(np.median(hits)) if hits else (len(sq) // 2)
    st = max(0, min(len(sq) - len(ref), mid - len(ref) // 2))
    return sq[st : st + len(ref) + 60]


def _init_nw_worker() -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["PLANTMATICS_IN_FORK_WORKER"] = "1"


def _align_pair_task(pair: Tuple[str, str]) -> Tuple[str, str]:
    return _banded_nw_align_pair(pair[0], pair[1])


def align_star_msa_pairs(ref_seq: str, seqs_use: Sequence[str], ref_idx: int) -> List[Tuple[str, str]]:
    """Align all sequences against `ref_seq` in parallel while preserving exact input sequence order."""
    n_seq = len(seqs_use)
    tasks: List[Tuple[int, str]] = [(i, seqs_use[i]) for i in range(n_seq) if i != ref_idx]
    pairs: List[Tuple[str, str]] = [(ref_seq, ref_seq)] * n_seq
    if not tasks:
        return pairs

    n_w = min(resolve_max_workers(), len(tasks))
    uses_mafft = bool((len(ref_seq) > 2500 or any(len(s) > 2500 for _, s in tasks)) and resolve_bio_binary("mafft"))
    arg_pairs = [(ref_seq, s) for _, s in tasks]
    if n_w > 1 and len(tasks) >= 4:
        if uses_mafft:
            with ThreadPoolExecutor(max_workers=n_w) as pool:
                aligned = list(pool.map(_align_pair_task, arg_pairs))
        else:
            try:
                with ProcessPoolExecutor(max_workers=n_w, initializer=_init_nw_worker) as pool:
                    aligned = list(pool.map(_align_pair_task, arg_pairs))
            except Exception:
                aligned = [_align_pair_task(ap) for ap in arg_pairs]
    else:
        aligned = [_align_pair_task(ap) for ap in arg_pairs]

    for (orig_i, _), res_pair in zip(tasks, aligned):
        pairs[orig_i] = res_pair
    return pairs
