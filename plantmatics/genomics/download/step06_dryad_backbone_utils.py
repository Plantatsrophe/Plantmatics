#!/usr/bin/env python3
"""Dryad API authentication, archive routing, SHA-256 verification, and safe extraction for Packera backbones."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import json
import os
import re
import shutil
import sys
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import (
    CrossHostAuthStripRedirectHandler,
    http_request_bytes,
    load_dotenv_defaults,
)
from plantmatics.genomics.download.step06_dryad_alignment_bundle import package_dryad_nuclear_alignments

_UA = "Plantmatics/1.0 (https://github.com/plantmatics; mailto:plantmatics@users.noreply.github.com)"
_DRYAD_DOI = "doi%3A10.5061%2Fdryad.bg79cnppn"
_DRYAD_ZIPS = ("speciestree_files.zip", "PhyTop_results.zip", "RelTime_trees.zip", "alignment_files.zip")
_DRYAD_EXACT_MAP: Dict[str, str] = {
    "18complete_packera_plastomes.fasta": "public_packera_18complete_plastomes.fasta",
    "111mapping_packera_plastomes.fasta": "public_packera_111mapping_plastomes.fasta",
    "mo_astral_lpp.tre": "public_packera_MO_Astral_lpp.tre",
    "astralpro_astral_lpp.tre": "public_packera_ASTRALPro_Astral_lpp.tre",
    "wastral_astral_lpp.tre": "public_packera_wASTRAL_Astral_lpp.tre",
    "111mapping_packera_plastomes.tre": "public_packera_111mapping_plastomes.tre",
    "mo_concat_best.fasta": "public_packera_MO_concat_best.fasta",
    "1-to-1_concat_best.fasta": "public_packera_1to1_concat_best.fasta",
}


_CrossHostAuthStripRedirectHandler = CrossHostAuthStripRedirectHandler
_load_dotenv_defaults = load_dotenv_defaults


def _default_http_request(
    url: str, *, headers: Optional[Dict[str, str]] = None, timeout: int = 60,
    opener: Optional[urllib.request.OpenerDirector] = None, data: Optional[bytes] = None, dest: Optional[Path] = None,
) -> bytes:
    mod = sys.modules.get("plantmatics.genomics.download.download_public_sequences")
    fn = getattr(mod, "_http_request", None) if mod is not None else None
    if callable(fn):
        return fn(url, headers=headers, timeout=timeout, opener=opener, data=data, dest=dest)
    return http_request_bytes(
        url, headers=headers, timeout=timeout, opener=opener, data=data, dest=dest, user_agent=_UA, gunzip=True,
    )


def _resolve_dryad_bearer_token(http_request_fn: Optional[Callable[..., bytes]] = None) -> str:
    """Resolve a Dryad API bearer token from environment/dotenv or OAuth2 client credentials."""
    _load_dotenv_defaults()
    if tok := os.environ.get("DRYAD_API_TOKEN", "").strip():
        return tok
    cid, csec = os.environ.get("DRYAD_CLIENT_ID", "").strip(), os.environ.get("DRYAD_CLIENT_SECRET", "").strip()
    if cid and csec:
        req_fn = http_request_fn or _default_http_request
        body = urllib.parse.urlencode({"client_id": cid, "client_secret": csec, "grant_type": "client_credentials"}).encode("utf-8")
        raw = req_fn("https://datadryad.org/oauth/token", headers={"Content-Type": "application/x-www-form-urlencoded"}, data=body)
        return str(json.loads(raw.decode("utf-8")).get("access_token") or "").strip()
    return ""


def _route_dryad_file(src: Path, zip_name: str) -> Optional[str]:
    """Map an extracted Dryad member file to its canonical `public_packera_*` destination basename."""
    low, zlow = src.name.lower(), zip_name.lower()
    if "__macosx" in str(src).lower() or src.name.startswith("._"):
        return None
    if low in _DRYAD_EXACT_MAP:
        return _DRYAD_EXACT_MAP[low]
    if ("phytop" in zlow or "phytop" in low) and low.endswith((".tsv", ".csv", ".tree", ".tre", ".nwk")):
        stem_clean = re.sub(r"_phytop(\.info)?$", "", src.stem, flags=re.IGNORECASE)
        method = (
            "ASTRALPro" if ("astralpro" in low or "astral-pro" in low)
            else "wASTRAL" if "wastral" in low
            else "HybPiper-df" if "hybpiper" in low
            else "MO" if re.search(r"(^|[^a-z0-9])mo([^a-z0-9]|$)", low)
            else (re.sub(r"[^A-Za-z0-9_-]+", "_", stem_clean).strip("_") or "table")
        )
        ext = ".tre" if low.endswith((".tree", ".tre", ".nwk")) else ".tsv"
        return f"public_packera_PhyTop_{method}{ext}"
    if ("reltime" in zlow or "reltime" in low) and low.endswith((".tre", ".nwk", ".tree")):
        return f"public_packera_RelTime_{re.sub(r'[^A-Za-z0-9_.-]+', '_', src.stem).strip('_') or 'tree'}.tre"
    return None


def _is_live_default_http(fn: Any) -> bool:
    if fn is None: return True
    if hasattr(fn, "_mock_name") or hasattr(fn, "assert_called"): return False
    return getattr(fn, "__module__", "") == "plantmatics.genomics.download.download_public_sequences" and getattr(fn, "__name__", "") == "_http_request"


def _fetch_dryad_packera_files(
    genomics_dir: Path, tmpd: Path, dryad_zip_dir: Optional[Path], force: bool,
    *,
    http_request_fn: Optional[Callable[..., bytes]] = None,
    resolve_dest_fn: Optional[Callable[[Path, str], Path]] = None,
    atomic_save_fn: Optional[Callable[..., Tuple[Path, bool]]] = None,
    token_fn: Optional[Callable[[], str]] = None,
    max_workers: Optional[int] = None,
) -> Tuple[str, int]:
    """Retrieve, hash-verify, zip-slip-guard, and route Packera Dryad archives into `genomics_dir`."""
    req_fn = http_request_fn or _default_http_request
    if resolve_dest_fn is None or atomic_save_fn is None:
        from plantmatics.genomics.download import download_public_sequences as _dl_pub
        resolve_dest_fn = resolve_dest_fn or _dl_pub._resolve_public_dest
        atomic_save_fn = atomic_save_fn or _dl_pub._atomic_save
    manifest_files: List[Dict[str, Any]] = []
    default_m = resolve_dest_fn(genomics_dir, "public_packera_dryad_manifest.json")
    manifest_path = next((p for p in (default_m, genomics_dir / "public_packera_dryad_manifest.json") if p.is_file()), default_m)
    try:
        v_raw = req_fn(f"https://datadryad.org/api/v2/datasets/{_DRYAD_DOI}/versions", timeout=45)
        if v_list := json.loads(v_raw.decode("utf-8")).get("_embedded", {}).get("stash:versions", []):
            v_href = v_list[-1]["_links"]["self"]["href"]
            f_raw = req_fn(urllib.parse.urljoin("https://datadryad.org", v_href.rstrip("/") + "/files?per_page=100"), timeout=45)
            for item in json.loads(f_raw.decode("utf-8")).get("_embedded", {}).get("stash:files", []):
                dl_href = item.get("_links", {}).get("stash:download", {}).get("href") or (f"/api/v2/files/{item['id']}/download" if item.get("id") is not None else "")
                manifest_files.append({k: item.get(k, "") for k in ("id", "path", "size", "digestType", "digest")} | {"download_href": dl_href})
            atomic_save_fn(genomics_dir, "public_packera_dryad_manifest.json", json.dumps({"doi": "10.5061/dryad.bg79cnppn", "files": manifest_files}, indent=2).encode("utf-8"), force=force)
    except Exception as exc:
        print(f"[WARN] Dryad manifest fetch failed ({exc}).", file=sys.stderr)
        if manifest_path.is_file():
            try:
                manifest_files = json.loads(manifest_path.read_text(encoding="utf-8")).get("files", [])
            except Exception:
                manifest_files = []

    by_name = {Path(str(m.get("path", ""))).name: m for m in manifest_files if m.get("path")}
    staged_zips: List[Path] = []
    status = "manifest_only_auth_required"
    if dryad_zip_dir is not None and dryad_zip_dir.is_dir():
        for zname in _DRYAD_ZIPS:
            cand = next((p for p in dryad_zip_dir.iterdir() if p.is_file() and p.name.lower() == zname.lower()), None)
            if cand is not None:
                shutil.copy2(cand, tmpd / zname)
                staged_zips.append(tmpd / zname)
        if staged_zips:
            status = "local_zip_dir"

    cap_w = 4 if max_workers is None else min(4, max(1, int(max_workers)))
    live_http = _is_live_default_http(http_request_fn)
    if not staged_zips:
        try:
            tok = token_fn() if token_fn is not None else _resolve_dryad_bearer_token(http_request_fn=req_fn)
            if tok:
                dl_items = [(zn, str(meta["download_href"])) for zn in _DRYAD_ZIPS if (meta := by_name.get(zn)) and meta.get("download_href")]
                def _dl_zip(item: Tuple[str, str]) -> Path:
                    zn, href = item; op = urllib.request.build_opener(_CrossHostAuthStripRedirectHandler())
                    req_fn(urllib.parse.urljoin("https://datadryad.org", href), headers={"Authorization": f"Bearer {tok}"}, timeout=180, opener=op, dest=tmpd / zn)
                    return tmpd / zn
                n_dl = min(resolve_max_workers(default=cap_w, cap=cap_w), len(dl_items)) if (live_http and len(dl_items) > 1) else 1
                if n_dl > 1:
                    with ThreadPoolExecutor(max_workers=n_dl) as pool: staged_zips = list(pool.map(_dl_zip, dl_items))
                else: staged_zips = [_dl_zip(it) for it in dl_items]
                if staged_zips: status = "downloaded"
        except urllib.error.HTTPError as exc:
            if exc.code in (401, 403): staged_zips.clear()
            else: raise

    if not staged_zips:
        pw_avail = importlib.util.find_spec("playwright") is not None
        print(f'[INFO] Dryad archives require authentication (playwright_installed={pw_avail}). Set DRYAD_API_TOKEN and run: export DRYAD_API_TOKEN="<token>" && .venv/bin/python main.py download-public-genomics --genomics-dir data/genomics or pass --dryad-zip-dir <DIR>.')
        return status, 0

    def _verify_and_unpack(zp: Path) -> Tuple[Path, Path]:
        meta = by_name.get(zp.name, {})
        if str(meta.get("digestType", "")).lower() in ("sha-256", "sha256") and meta.get("digest"):
            h = hashlib.sha256()
            with open(zp, "rb") as fh:
                for chunk in iter(lambda: fh.read(65536), b""): h.update(chunk)
            if h.hexdigest().lower() != str(meta["digest"]).strip().lower():
                raise ValueError(f"SHA-256 mismatch for {zp.name}: expected {meta['digest']}, got {h.hexdigest()}")
        unpack_dir = tmpd / f"unpack_{zp.stem}"; unpack_dir.mkdir(parents=True, exist_ok=True); unpack_res = unpack_dir.resolve()
        with zipfile.ZipFile(zp, "r") as zf:
            for member in zf.infolist():
                target = (unpack_dir / member.filename).resolve()
                if target != unpack_res and unpack_res not in target.parents:
                    raise ValueError(f"Unsafe zip-slip entry in {zp.name}: {member.filename!r}")
            zf.extractall(unpack_dir)
        return zp, unpack_dir

    n_un = min(resolve_max_workers(default=cap_w, cap=cap_w), len(staged_zips)) if len(staged_zips) > 1 else 1
    if n_un > 1:
        with ThreadPoolExecutor(max_workers=n_un) as pool: unpacked = list(pool.map(_verify_and_unpack, staged_zips))
    else: unpacked = [_verify_and_unpack(zp) for zp in staged_zips]
    n_extracted = 0
    _gt_aliases = {"public_packera_MO_concat_best.fasta": "public_packera_MO_genetrees.tre", "public_packera_1to1_concat_best.fasta": "public_packera_1to1_genetrees.tre"}
    for zp, unpack_dir in unpacked:
        for fp in sorted(unpack_dir.rglob("*")):
            if fp.is_file() and (out_name := _route_dryad_file(fp, zp.name)):
                atomic_save_fn(genomics_dir, out_name, fp, force=force); n_extracted += 1
                if (alias := _gt_aliases.get(out_name)) and detect_dryad_file_kind(fp) == "multi_newick_genetrees":
                    atomic_save_fn(genomics_dir, alias, fp, force=force); n_extracted += 1
        if zp.name.lower() == "alignment_files.zip":
            arc_res = package_dryad_nuclear_alignments(unpack_dir, genomics_dir, atomic_save_fn=atomic_save_fn, force=force)
            n_extracted += int(arc_res.get("n_loci_bundled", 0) > 0) + int(arc_res.get("n_targets_written", 0) > 0)
    return status, n_extracted


_obtain_dryad_token = _resolve_dryad_bearer_token
_fetch_dryad = _fetch_dryad_packera_files


def detect_dryad_file_kind(path: Path) -> str:
    """Classify a staged Dryad file as `dna_fasta_alignment`, `multi_newick_genetrees`, `species_tree`, or `other`."""
    if not path.is_file():
        return "other"
    try:
        head_lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines()[:40] if ln.strip()]
    except OSError:
        return "other"
    if not head_lines:
        return "other"
    if head_lines[0].startswith(">"):
        return "dna_fasta_alignment"
    nwk_cnt = sum(1 for ln in head_lines if ln.startswith("(") and ";" in ln)
    if nwk_cnt >= 2:
        return "multi_newick_genetrees"
    if nwk_cnt == 1 or head_lines[0].upper().startswith("#NEXUS"):
        return "species_tree"
    return "other"

