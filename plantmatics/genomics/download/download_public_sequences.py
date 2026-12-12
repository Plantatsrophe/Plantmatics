#!/usr/bin/env python3
"""
Module: plantmatics/genomics/download/download_public_sequences.py
Project: Plantmatics - Packera Species Delimitation & Morphometrics Pipeline
Description: Retrieves public Packera sequences, phylogenomic trees, PhyTop
  conflict tables, SRA/ENA manifests, and BOLD barcodes into relational
  subdirectories under `data/genomics/` via tmpdir staging.
"""

from __future__ import annotations

import argparse, csv, importlib, json, os, re, sys, tempfile, threading, time
import urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_bytes, ensure_flat_filename, http_request_bytes
from plantmatics.genomics.ingest.step06_synonym_utils import CANONICAL_SENECIO_PACKERA_SYNONYMS, canonical_taxon_equiv_key, normalize_public_header_binomial

_UA = "Plantmatics/1.0 (https://github.com/plantmatics; mailto:plantmatics@users.noreply.github.com)"
_SRA_BIOPROJECTS = ("PRJNA907383", "PRJNA978568", "PRJNA540287", "PRJNA516161", "PRJNA1046046")

try:
    from plantmatics.genomics.download.ena_paraloss_discovery import SRA_MANIFEST_COLS, fetch_compositae_paraloss1272_catalog, fetch_ena_tax_tree_sra_rows
    from plantmatics.genomics.download.step06_dryad_backbone_utils import (
        _DRYAD_DOI, _DRYAD_EXACT_MAP, _DRYAD_ZIPS, _CrossHostAuthStripRedirectHandler,
        _fetch_dryad_packera_files, _load_dotenv_defaults, _resolve_dryad_bearer_token, _route_dryad_file,
    )
except ImportError:
    from ena_paraloss_discovery import SRA_MANIFEST_COLS, fetch_compositae_paraloss1272_catalog, fetch_ena_tax_tree_sra_rows  # type: ignore[no-redef]
    from step06_dryad_backbone_utils import (  # type: ignore[no-redef]
        _DRYAD_DOI, _DRYAD_EXACT_MAP, _DRYAD_ZIPS, _CrossHostAuthStripRedirectHandler,
        _fetch_dryad_packera_files, _load_dotenv_defaults, _resolve_dryad_bearer_token, _route_dryad_file,
    )

_obtain_dryad_token = _resolve_dryad_bearer_token
_fetch_dryad = _fetch_dryad_packera_files


def _resolve_target_meta(attr: str, env_key: str, default: str) -> str:
    try:
        from plantmatics.core.config import config as _cfg
        if callable(fn := getattr(_cfg, attr, None)) and (val := str(fn()).strip()): return val
    except Exception: pass
    return (os.environ.get(f"PLANTMATICS_{env_key}") or os.environ.get(f"PACKERA_{env_key}") or default).strip() or default


def _build_ncbi_nuccore_term(target_genus: str = "Packera") -> str:
    genus = str(target_genus or "Packera").strip() or "Packera"
    if genus.lower() != "packera": return f'"{genus}"[Organism] AND 120:200000[SLEN]'
    target_keys: set[str] = set()
    try:
        from plantmatics.harvest.spatial.step01_biogeography_utils import resolve_eastern_resident_whitelist, resolve_transcontinental_taxa
        target_keys = {key for tx in (*resolve_eastern_resident_whitelist(), *resolve_transcontinental_taxa()) if (key := canonical_taxon_equiv_key(tx))}
    except Exception: target_keys = set()
    senecio_syns = sorted({syn.capitalize() for syn, canon in CANONICAL_SENECIO_PACKERA_SYNONYMS.items() if syn.startswith("senecio ") and (not target_keys or canonical_taxon_equiv_key(canon) in target_keys)})
    terms = ['"Packera"[Organism]', *(f'"{s}"[Organism]' for s in senecio_syns)]
    return f"({' OR '.join(terms)}) AND 120:200000[SLEN]"


_NCBI_TERM = _build_ncbi_nuccore_term("Packera")
_normalize_taxon_binomial = normalize_public_header_binomial
_LAST_NCBI_CALL = [0.0]
_NCBI_LOCK = threading.Lock()


_PUBLIC_NUCLEAR_BACKBONE_FILES = frozenset({
    "public_packera_MO_Astral_lpp.tre", "public_packera_ASTRALPro_Astral_lpp.tre",
    "public_packera_wASTRAL_Astral_lpp.tre", "public_packera_MO_concat_best.fasta", "public_packera_1to1_concat_best.fasta",
    "public_packera_MO_genetrees.tre", "public_packera_1to1_genetrees.tre",
    "public_packera_hybseq_loci.tar.gz", "public_packera_paralog_reference.fasta",
})
_PUBLIC_ORGANELLAR_LOCI_FILES = frozenset({
    "public_packera_111mapping_plastomes.fasta", "public_packera_111mapping_plastomes.tre",
    "public_packera_18complete_plastomes.fasta", "public_packera_plastomes_and_cpdna.fasta",
    "public_packera_its_ets.fasta", "public_packera_waxy_nuclear.fasta", "public_packera_bold_barcodes.fasta",
})


def _resolve_public_dest(genomics_dir: Path, filename: str) -> Path:
    clean_name = ensure_flat_filename(filename)
    if not clean_name.startswith("public_packera_"):
        raise ValueError(f"Public genomics filename must start with 'public_packera_': {filename!r}")
    subdir = (
        "public_phytop_conflict" if clean_name.startswith("public_packera_PhyTop_") else
        "public_reltime_trees" if clean_name.startswith("public_packera_RelTime_") else
        "public_nuclear_backbone" if clean_name in _PUBLIC_NUCLEAR_BACKBONE_FILES else
        "public_organellar_and_loci" if clean_name in _PUBLIC_ORGANELLAR_LOCI_FILES else
        "public_catalogs"
    )
    target_dir = genomics_dir if genomics_dir.name == subdir else (genomics_dir / subdir)
    dest = target_dir.resolve() / clean_name
    if dest.exists() and dest.is_dir():
        raise ValueError(f"Refusing directory collision inside genomics directory: {dest}")
    return target_dir / clean_name


def _atomic_save(genomics_dir: Path, filename: str, source: Union[bytes, Path], force: bool = False) -> Tuple[Path, bool]:
    dest = _resolve_public_dest(genomics_dir, filename)
    if not force and dest.exists() and dest.is_file() and dest.stat().st_size > 0:
        return dest, False
    payload = Path(source).read_bytes() if isinstance(source, Path) else source
    return atomic_write_bytes(dest, payload), True


def _http_request(url: str, *, headers: Optional[Dict[str, str]] = None, timeout: int = 60,
                  opener: Optional[urllib.request.OpenerDirector] = None, data: Optional[bytes] = None, dest: Optional[Path] = None) -> bytes:
    return http_request_bytes(
        url, headers=headers, timeout=timeout, opener=opener, data=data, dest=dest, user_agent=_UA, gunzip=True,
    )


def _ncbi_get(endpoint: str, params: Dict[str, Any]) -> bytes:
    delay = 0.12 if os.environ.get("NCBI_API_KEY", "").strip() else 0.35
    with _NCBI_LOCK:
        now = time.monotonic()
        if _LAST_NCBI_CALL[0] > 0.0 and (now - _LAST_NCBI_CALL[0]) < delay:
            time.sleep(delay - (now - _LAST_NCBI_CALL[0]))
        _LAST_NCBI_CALL[0] = time.monotonic()
    q = {**params, "tool": "plantmatics", "email": "plantmatics@users.noreply.github.com"}
    if api_key := os.environ.get("NCBI_API_KEY", "").strip():
        q["api_key"] = api_key
    return _http_request(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}?{urllib.parse.urlencode(q)}", timeout=90)


def _parse_fasta_text(text: str) -> List[Tuple[str, str]]:
    """Parse FASTA headers and uppercase letter sequences from text."""
    recs: List[Tuple[str, str]] = []
    hdr, seq_parts = "", []
    for raw in text.splitlines():
        if not (s := raw.strip()): continue
        if s.startswith(">"):
            if hdr and seq_parts: recs.append((hdr, "".join(seq_parts)))
            hdr, seq_parts = s, []
        else: seq_parts.append(re.sub(r"[^A-Za-z]", "", s).upper())
    if hdr and seq_parts: recs.append((hdr, "".join(seq_parts)))
    return recs


def _classify_ncbi_record(raw_hdr: str, seq: str) -> Tuple[Optional[str], str]:
    toks = raw_hdr.lstrip(">").strip().split(None, 1)
    acc, orig_desc = (toks[0] if toks else "UNKNOWN"), (toks[1] if len(toks) > 1 else "")
    out_hdr = f">{acc}|{_normalize_taxon_binomial(f'{acc} {orig_desc}')} {orig_desc}".rstrip()
    hlow = raw_hdr.lower()
    if len(seq) >= 100000 or re.search(r"plastom|chloroplast|plastid|rbcl|matk|psba|trnh|trnl|trnf|ndhf|rpl16|rps16|trnk", hlow): cat: Optional[str] = "cp"
    elif re.search(r"\bits\b|its1|5\.8s|its2|\bets\b|18s|26s|internal transcribed|external transcribed|ribosomal", hlow): cat = "its"
    elif re.search(r"\bwaxy\b|\bgbssi\b|granule-bound starch|starch synthase", hlow): cat = "waxy"
    elif re.search(r"cpdna|atpb|ycf|rpoc|rpoa|psb|ndh|trn|pet|rpl|rps|accd|ccsa", hlow) or len(seq) >= 10000: cat = "cp"
    else: cat = None
    return cat, f"{out_hdr}\n{seq}\n"


def _fetch_ncbi_nuccore(genomics_dir: Path, force: bool, target_genus: str = "Packera") -> Dict[str, int]:
    term = _NCBI_TERM if str(target_genus or "Packera").strip().lower() == "packera" else _build_ncbi_nuccore_term(target_genus)
    es = json.loads(_ncbi_get("esearch.fcgi", {"db": "nuccore", "term": term, "retmax": 400, "usehistory": "y", "retmode": "json"}).decode("utf-8", errors="replace")).get("esearchresult", {})
    total, webenv, qkey = int(es.get("count") or 0), str(es.get("webenv") or ""), str(es.get("querykey") or "")
    idlist, chunks = [str(x) for x in (es.get("idlist") or [])], []
    if webenv and qkey and total > 0:
        for start in range(0, min(total, 2000), 200):
            chunks.append(_ncbi_get("efetch.fcgi", {"db": "nuccore", "WebEnv": webenv, "query_key": qkey, "retstart": start, "retmax": 200, "rettype": "fasta", "retmode": "text"}).decode("utf-8", errors="replace"))
    elif idlist:
        for start in range(0, len(idlist), 200):
            chunks.append(_ncbi_get("efetch.fcgi", {"db": "nuccore", "id": ",".join(idlist[start : start + 200]), "rettype": "fasta", "retmode": "text"}).decode("utf-8", errors="replace"))
    buckets: Dict[str, List[str]] = {"cp": [], "its": [], "waxy": []}
    for raw_hdr, seq in _parse_fasta_text("\n".join(chunks)):
        cat, entry = _classify_ncbi_record(raw_hdr, seq)
        if cat in buckets:
            buckets[cat].append(entry)
    counts: Dict[str, int] = {}
    for key, fname, ckey in (("cp", "public_packera_plastomes_and_cpdna.fasta", "nuccore_plastid"), ("its", "public_packera_its_ets.fasta", "nuccore_its"), ("waxy", "public_packera_waxy_nuclear.fasta", "nuccore_waxy")):
        counts[ckey] = len(buckets[key])
        if buckets[key]:
            _atomic_save(genomics_dir, fname, "".join(buckets[key]).encode("utf-8"), force=force)
    return counts


def _fetch_sra_manifest(genomics_dir: Path, tmpd: Path, force: bool, target_genus: Optional[str] = None, max_workers: Optional[int] = None) -> List[Dict[str, str]]:
    genus = str(target_genus or _resolve_target_meta("resolve_target_genus", "TARGET_GENUS", "Packera")).strip() or "Packera"
    rows = fetch_ena_tax_tree_sra_rows(
        genus, _SRA_BIOPROJECTS, http_get_fn=_http_request, ncbi_get_fn=_ncbi_get, max_workers=max_workers,
    )
    tmp_csv = tmpd / "sra_runs.csv"
    with open(tmp_csv, "w", encoding="utf-8", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(SRA_MANIFEST_COLS))
        wr.writeheader()
        wr.writerows(rows)
    _atomic_save(genomics_dir, "public_packera_sra_runs.csv", tmp_csv, force=force)
    return rows


def _skim_sra_accessions(accessions: Sequence[str], sra_rows: Sequence[Dict[str, str]], genomics_dir: Path, tmpd: Path, max_workers: Optional[int] = None) -> int:
    targets = {a.strip().upper() for a in accessions if a and a.strip()}
    if not targets:
        return 0
    rows = list(sra_rows)
    sra_csv = next((p for p in (_resolve_public_dest(genomics_dir, "public_packera_sra_runs.csv"), genomics_dir / "public_packera_sra_runs.csv") if p.is_file()), None)
    if not rows and sra_csv is not None:
        with open(sra_csv, "rt", encoding="utf-8", errors="replace") as fh:
            rows = list(csv.DictReader(fh))
    skim_dir = tmpd / "skim_fastqs"
    skim_dir.mkdir(parents=True, exist_ok=True)
    dl_jobs: List[Tuple[str, Path]] = []
    for r in rows:
        if (acc := str(r.get("run_accession", "")).strip()).upper() not in targets:
            continue
        for idx, raw_u in enumerate(str(r.get("fastq_ftp", "")).split(";")):
            if not (u := raw_u.strip()):
                continue
            dl_url = u if u.startswith(("http://", "https://")) else f"https://{u.lstrip('/')}"
            fname = Path(urllib.parse.urlparse(dl_url).path).name or f"{acc}_{idx}.fastq.gz"
            dl_jobs.append((dl_url, skim_dir / fname))

    def _dl_one(job: Tuple[str, Path]) -> int:
        dl_url, dest = job
        try:
            _http_request(dl_url, timeout=180, dest=dest)
            return 1
        except Exception as exc:
            print(f"[WARN] Failed streaming SRA FASTQ {dl_url}: {exc}", file=sys.stderr)
            return 0

    http_mocked = bool(hasattr(_http_request, "_mock_name") or hasattr(_http_request, "assert_called") or getattr(_http_request, "__module__", "") != __name__)
    cap_w = 8 if max_workers is None else min(8, max(1, int(max_workers)))
    n_w = min(resolve_max_workers(default=cap_w, cap=cap_w), len(dl_jobs)) if (dl_jobs and not http_mocked) else 1
    if n_w > 1 and len(dl_jobs) > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            downloaded = sum(pool.map(_dl_one, dl_jobs))
    else:
        downloaded = sum(_dl_one(j) for j in dl_jobs)
    if downloaded > 0:
        if (pr := str(Path(__file__).resolve().parents[3])) not in sys.path:
            sys.path.insert(0, pr)
        importlib.import_module("plantmatics.genomics.download.skim_offtarget_organellar").run_offtarget_organellar_skim(skim_dir, genomics_dir, threads=max_workers)
    return downloaded


def _format_bold_fasta(raw_text: str) -> Tuple[str, int]:
    if raw_text.lstrip().startswith(">"):
        out = []
        for hdr, seq in _parse_fasta_text(raw_text):
            if seq_c := seq.replace("-", "").strip():
                parts = [p.strip() for p in hdr.lstrip(">").split("|")]
                mk = next((p for p in parts[1:] if re.search(r"^(its|rbcl|matk|psba|trnh)", p, re.I)), "")
                out.append(f">{parts[0].split()[0]}|{_normalize_taxon_binomial(hdr)}{f'|{mk}' if mk else ''}\n{seq_c}\n")
        return "".join(out), len(out)
    try:
        parsed = json.loads(raw_text)
        objs = parsed if isinstance(parsed, list) else next((parsed[k] for k in ("records", "data", "documents") if isinstance(parsed, dict) and isinstance(parsed.get(k), list)), [])
    except json.JSONDecodeError:
        objs = [json.loads(ln) for ln in raw_text.splitlines() if ln.strip().startswith("{")]
    out_lines = []
    for rec in objs:
        if isinstance(rec, dict) and (seq_c := str(rec.get("nuc") or "").replace("-", "").strip().upper()):
            rid = str(rec.get("record_id") or rec.get("processid") or rec.get("id") or "BOLD").strip()
            tax = _normalize_taxon_binomial(str(rec.get("species") or rec.get("identification") or "Packera_sp"))
            mk = re.sub(r"\s+", "_", str(rec.get("marker_code") or rec.get("markercode") or "UNK").strip() or "UNK")
            out_lines.append(f">{rid}|{tax}|{mk}\n{seq_c}\n")
    return "".join(out_lines), len(out_lines)


def _fetch_bold(genomics_dir: Path, force: bool) -> int:
    try:
        q_raw = _http_request("https://portal.boldsystems.org/api/query?query=tax%3Agenus%3APackera&extent=full", timeout=60).decode("utf-8", errors="replace")
        if q_raw.lstrip().startswith(">"):
            fasta_txt, n_rec = _format_bold_fasta(q_raw)
        else:
            if not (qid := str(json.loads(q_raw).get("query_id") or "").strip()):
                raise ValueError("Missing query_id from BOLD v5 response")
            fasta_txt, n_rec = _format_bold_fasta(_http_request(f"https://portal.boldsystems.org/api/documents/{urllib.parse.quote(qid, safe='')}?length=2000", timeout=90).decode("utf-8", errors="replace"))
    except Exception as exc:
        print(f"[WARN] BOLD v5 query failed ({exc}); trying legacy BOLD API.", file=sys.stderr)
        try:
            fasta_txt, n_rec = _format_bold_fasta(_http_request("http://www.boldsystems.org/index.php/API_Public/sequence?taxon=Packera", timeout=60).decode("utf-8", errors="replace"))
        except Exception as exc2:
            print(f"[WARN] BOLD barcode retrieval unavailable: {exc2}", file=sys.stderr)
            return 0
    if fasta_txt:
        _atomic_save(genomics_dir, "public_packera_bold_barcodes.fasta", fasta_txt.encode("utf-8"), force=force)
    return n_rec


def download_public_sequences(
    genomics_dir: Path, sources: Sequence[str] = ("ncbi", "dryad", "bold"),
    dryad_zip_dir: Optional[Path] = None, skim_sra_accessions: Optional[Sequence[str]] = None,
    force: bool = False, target_genus: Optional[str] = None, target_family: Optional[str] = None,
    max_workers: Optional[int] = None,
) -> Dict[str, Any]:
    """Download public reference sequences, ENA taxon-tree SRA manifests, and ParaLoss-1272 loci into `genomics_dir`."""
    _load_dotenv_defaults()
    genomics_dir = Path(genomics_dir)
    genomics_dir.mkdir(parents=True, exist_ok=True)
    genus = str(target_genus or _resolve_target_meta("resolve_target_genus", "TARGET_GENUS", "Packera")).strip() or "Packera"
    family = str(target_family or _resolve_target_meta("resolve_target_family", "TARGET_FAMILY", "Asteraceae")).strip() or "Asteraceae"
    src_list = [s.strip().lower() for raw in sources for s in str(raw).split(",") if s.strip()] or ["ncbi", "dryad", "bold"]
    counts = {"nuccore_plastid": 0, "nuccore_its": 0, "nuccore_waxy": 0, "sra_runs": 0, "paraloss1272_loci": 0, "dryad_files": 0, "bold_records": 0, "sra_skimmed_fastqs": 0}
    dryad_status = "skipped"
    prev_sources: List[str] = []
    manifest_path = next((p for p in (_resolve_public_dest(genomics_dir, "public_packera_sources_manifest.json"), genomics_dir / "public_packera_sources_manifest.json") if p.is_file()), _resolve_public_dest(genomics_dir, "public_packera_sources_manifest.json"))
    if manifest_path.is_file():
        try:
            prev = json.loads(manifest_path.read_text(encoding="utf-8"))
            if isinstance(prev.get("counts"), dict):
                counts.update({k: int(v) for k, v in prev["counts"].items() if k in counts and isinstance(v, int)})
            if "dryad" not in src_list and isinstance(prev.get("dryad_status"), str) and prev["dryad_status"] != "skipped":
                dryad_status = prev["dryad_status"]
            if isinstance(prev.get("sources_run"), list):
                prev_sources = [str(s).strip().lower() for s in prev["sources_run"] if str(s).strip()]
        except Exception:
            pass
    with tempfile.TemporaryDirectory(prefix="plantmatics_pub_") as tmp_str:
        tmpd, sra_rows = Path(tmp_str), []
        if "ncbi" in src_list:
            try:
                counts.update(_fetch_ncbi_nuccore(genomics_dir, force=force, target_genus=genus))
            except Exception as exc:
                print(f"[WARN] NCBI nuccore fetch failed: {exc}", file=sys.stderr)
        if "ncbi" in src_list or "sra" in src_list:
            sra_rows = _fetch_sra_manifest(genomics_dir, tmpd, force=force, target_genus=genus, max_workers=max_workers)
            counts["sra_runs"] = len(sra_rows)
        if "ncbi" in src_list or "paraloss" in src_list:
            counts["paraloss1272_loci"] = fetch_compositae_paraloss1272_catalog(genomics_dir, family, _atomic_save, http_get_fn=_http_request, force=force)
        if skim_sra_accessions:
            counts["sra_skimmed_fastqs"] = _skim_sra_accessions([a.strip() for raw in skim_sra_accessions for a in str(raw).split(",") if a.strip()], sra_rows, genomics_dir, tmpd, max_workers=max_workers)
        if "dryad" in src_list:
            dryad_status, counts["dryad_files"] = _fetch_dryad_packera_files(
                genomics_dir, tmpd, dryad_zip_dir=dryad_zip_dir, force=force,
                http_request_fn=_http_request, resolve_dest_fn=_resolve_public_dest,
                atomic_save_fn=_atomic_save, token_fn=_resolve_dryad_bearer_token,
                max_workers=max_workers,
            )
        if "bold" in src_list:
            counts["bold_records"] = _fetch_bold(genomics_dir, force=force)
    files_meta = {p.relative_to(genomics_dir).as_posix(): {"size_bytes": p.stat().st_size} for p in sorted(genomics_dir.rglob("public_packera_*")) if p.is_file() and p.name != "public_packera_sources_manifest.json"}
    summary: Dict[str, Any] = {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "genomics_dir": str(genomics_dir), "target_genus": genus, "target_family": family, "sources_run": list(dict.fromkeys([*prev_sources, *src_list])), "dryad_status": dryad_status, "counts": counts, "files": files_meta}
    _atomic_save(genomics_dir, "public_packera_sources_manifest.json", json.dumps(summary, indent=2).encode("utf-8"), force=True)
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Download public Packera reference sequences into relational data/genomics/ subdirectories.")
    parser.add_argument("--genomics-dir", type=Path, default=Path(__file__).resolve().parents[3] / "data" / "genomics")
    parser.add_argument("--sources", nargs="+", default=["ncbi", "dryad", "bold"], help="Sources to query (ncbi, dryad, bold, paraloss)")
    parser.add_argument("--genus", default=_resolve_target_meta("resolve_target_genus", "TARGET_GENUS", "Packera"), help="Target genus for dynamic ENA taxon-tree SRA discovery")
    parser.add_argument("--family", default="Asteraceae", help="Target botanical family for Compositae-ParaLoss-1272 locus weighting")
    parser.add_argument("--dryad-zip-dir", type=Path, default=None, help="Directory with manually downloaded Dryad .zip archives")
    parser.add_argument("--skim-sra-accessions", nargs="+", default=None, help="SRA/ENA run accessions to stream-skim via skim_offtarget_organellar")
    parser.add_argument("--force", action="store_true", default=False, help="Overwrite existing non-empty public_packera_* files")
    parser.add_argument("-j", "--workers", type=int, default=None, help="Maximum concurrent HTTP worker threads (default: auto)")
    args = parser.parse_args(list(argv) if argv is not None else None)
    summary = download_public_sequences(args.genomics_dir, sources=args.sources, dryad_zip_dir=args.dryad_zip_dir, skim_sra_accessions=args.skim_sra_accessions, force=bool(args.force), target_genus=args.genus, target_family=args.family, max_workers=args.workers)
    print(f"[INFO] Public Packera download summary: {json.dumps({'dryad_status': summary.get('dryad_status'), 'counts': summary.get('counts')})}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
