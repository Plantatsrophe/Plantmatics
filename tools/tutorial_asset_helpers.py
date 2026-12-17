"""Helper utilities for staging real museum scans, clipped GeoTIFFs, and NCBI/CCDB datasets."""

from __future__ import annotations

from io import BytesIO
import json
from pathlib import Path
import re
import ssl
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple
import urllib.parse
import urllib.request

import numpy as np
from PIL import Image

from plantmatics.core.runtime.tls_utils import build_verified_ssl_context

_UA = "PlantmaticsStudio/1.3 (+https://github.com/Plantatsrophe/Plantmatics)"


def http_get_bytes(url: str, *, timeout: int = 12, retries: int = 1) -> bytes:
    """Download bytes over verified TLS with bounded retries."""
    ctx: ssl.SSLContext = build_verified_ssl_context()
    last_err: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": _UA})
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"HTTP fetch failed for {url}: {last_err}") from last_err


def http_get_json(url: str, *, timeout: int = 25) -> Any:
    return json.loads(http_get_bytes(url, timeout=timeout).decode("utf-8"))


def save_archival_webp(src: Path | bytes, dst: Path, *, max_height: int = 2400, quality: int = 82) -> Tuple[int, int]:
    """Encode an herbarium sheet to high-resolution archival WebP preserving ruler tick fidelity."""
    im = Image.open(BytesIO(src) if isinstance(src, (bytes, bytearray)) else src).convert("RGB")
    w, h = im.size
    if h > max_height:
        scale = float(max_height) / float(h)
        im = im.resize((max(1, int(round(w * scale))), int(max_height)), Image.Resampling.LANCZOS)
    dst.parent.mkdir(parents=True, exist_ok=True)
    im.save(dst, format="WEBP", quality=quality, method=5)
    return im.size


def gbif_search(params: Dict[str, Any]) -> List[Dict[str, Any]]:
    url = "https://api.gbif.org/v1/occurrence/search?" + urllib.parse.urlencode(params, doseq=True)
    data = http_get_json(url, timeout=25)
    return list(data.get("results") or [])


def extract_media_url(rec: Dict[str, Any]) -> str:
    for md in rec.get("media") or ():
        ident = str(md.get("identifier") or "").strip()
        if ident.startswith("http"):
            return ident
    return ""


def fetch_gbif_type_candidate(
    species_key: int,
    canonical_species: str,
    *,
    preferred_statuses: Sequence[str] = ("Holotype", "Isotype", "Lectotype", "Syntype", "Type", "OriginalMaterial"),
) -> Optional[Tuple[Dict[str, Any], bytes]]:
    """Fetch one real digitized Type specimen from GBIF with a verified downloadable herbarium scan."""
    for ts in preferred_statuses:
        hits = gbif_search({
            "speciesKey": species_key,
            "mediaType": "StillImage",
            "basisOfRecord": "PRESERVED_SPECIMEN",
            "typeStatus": ts,
            "limit": 12,
        })
        for h in hits[:6]:
            m_url = extract_media_url(h)
            if not m_url:
                continue
            try:
                raw = http_get_bytes(m_url, timeout=12, retries=0)
                im = Image.open(BytesIO(raw))
                if min(im.size) < 600:
                    continue
                return _gbif_row_to_manifest_entry(h, canonical_species, forced_type_status=ts), raw
            except Exception:
                continue
    return None


def fetch_gbif_highres_voucher(
    species_key: int,
    canonical_species: str,
    *,
    catalog_number: str = "",
    institution_code: str = "",
    exclude_cats: Sequence[str] = (),
) -> Optional[Tuple[Dict[str, Any], bytes]]:
    """Fetch a high-resolution georeferenced herbarium scan from GBIF (by catalogNumber or speciesKey)."""
    params: Dict[str, Any] = {
        "speciesKey": species_key,
        "mediaType": "StillImage",
        "basisOfRecord": "PRESERVED_SPECIMEN",
        "limit": 20,
    }
    if catalog_number:
        params["catalogNumber"] = catalog_number
        if institution_code:
            params["institutionCode"] = institution_code
    else:
        params["country"] = "US"
        params["hasCoordinate"] = "true"
    hits = gbif_search(params)
    excl = {c.lower() for c in exclude_cats}
    for h in hits[:6]:
        cat = str(h.get("catalogNumber") or "").strip()
        if not cat or cat.lower() in excl:
            continue
        ev_date = str(h.get("eventDate") or "").strip()[:10]
        if ev_date.startswith("2026-"):
            continue
        m_url = extract_media_url(h)
        if not m_url:
            continue
        try:
            raw = http_get_bytes(m_url, timeout=12, retries=0)
            im = Image.open(BytesIO(raw))
            if max(im.size) < 1200:
                continue
            return _gbif_row_to_manifest_entry(h, canonical_species), raw
        except Exception:
            continue
    return None


def _gbif_row_to_manifest_entry(
    h: Dict[str, Any],
    canonical_species: str,
    *,
    forced_type_status: str = "",
) -> Dict[str, Any]:
    ts_raw = str(forced_type_status or h.get("typeStatus") or "").strip()
    is_type = bool(ts_raw and ts_raw.lower() not in {"notatype", "not a type", "none"})
    ev_date = str(h.get("eventDate") or "").strip()
    if "T" in ev_date:
        ev_date = ev_date.split("T", 1)[0]
    lat = h.get("decimalLatitude")
    lon = h.get("decimalLongitude")
    return {
        "catalogNumber": str(h.get("catalogNumber") or f"GBIF_{h.get('key', '')}").strip(),
        "species": canonical_species,
        "species_raw": str(h.get("scientificName") or canonical_species).strip(),
        "institutionCode": str(h.get("institutionCode") or "HERB").strip(),
        "recordedBy": str(h.get("recordedBy") or "Herbarium Collector").strip()[:120],
        "recordNumber": str(h.get("recordNumber") or "s.n.").strip()[:40],
        "eventDate": ev_date[:10] if ev_date else "s.d.",
        "identifiedBy": str(h.get("identifiedBy") or "").strip()[:120],
        "countryCode": str(h.get("countryCode") or "US").strip(),
        "stateProvince": str(h.get("stateProvince") or "").strip(),
        "county": str(h.get("county") or "").strip(),
        "locality": str(h.get("locality") or h.get("verbatimLocality") or "Herbarium voucher locality").strip()[:220],
        "decimalLatitude": round(float(lat), 5) if lat is not None else None,
        "decimalLongitude": round(float(lon), 5) if lon is not None else None,
        "determiner_tier": "Tier_0_Type_Anchor" if is_type else "Tier_1_Gold",
        "is_type_specimen": is_type,
        "type_status": ts_raw if is_type else "",
        "datasetKey": str(h.get("datasetKey") or "").strip(),
        "gbifID": str(h.get("key") or ""),
        "source_media_url": extract_media_url(h),
    }


def fetch_ncbi_fasta_for_species(
    species_list: Sequence[str],
    gene_query: str,
    *,
    max_per_species: int = 4,
) -> List[Tuple[str, str, str]]:
    """Fetch real public NCBI GenBank nucleotide sequences via E-utilities (returns [(acc, species, seq)])."""
    out: List[Tuple[str, str, str]] = []
    for sp in species_list:
        q_sp = sp.replace("×", "").replace("  ", " ").strip()
        term = f'"{q_sp}"[Organism] AND ({gene_query}) AND 250:2500[SLEN]'
        es_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
            + urllib.parse.urlencode({"db": "nuccore", "term": term, "retmax": max_per_species, "retmode": "json"})
        )
        ids = list((http_get_json(es_url).get("esearchresult") or {}).get("idlist") or [])
        if not ids:
            continue
        time.sleep(0.35)
        ef_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            + urllib.parse.urlencode({"db": "nuccore", "id": ",".join(ids), "rettype": "fasta", "retmode": "text"})
        )
        txt = http_get_bytes(ef_url, timeout=25).decode("utf-8", errors="replace")
        cur_acc, cur_seq = "", []
        for ln in txt.splitlines():
            s = ln.strip()
            if s.startswith(">"):
                if cur_acc and cur_seq:
                    out.append((cur_acc, sp, "".join(cur_seq).upper()))
                cur_acc = s[1:].split()[0].strip()
                cur_seq = []
            elif s:
                cur_seq.append(re.sub(r"[^ACGTN-]", "", s.upper()))
        if cur_acc and cur_seq:
            out.append((cur_acc, sp, "".join(cur_seq).upper()))
        time.sleep(0.35)
    return out


def align_and_export_fasta_vcf(
    records: Sequence[Tuple[str, str, str]],
    fasta_out: Path,
    vcf_out: Path,
    *,
    locus_name: str = "ITS_rbcL",
    max_len: int = 600,
) -> int:
    """Trim/align real public GenBank sequences to shared core length and emit FASTA + empirical polymorphic VCF."""
    if not records:
        return 0
    lengths = [len(seq) for _, _, seq in records if len(seq) >= 180]
    if not lengths:
        return 0
    core_len = min(max_len, min(lengths))
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    aligned: List[Tuple[str, str]] = []
    fasta_lines: List[str] = []
    for idx, (acc, sp, seq) in enumerate(records, start=1):
        if len(seq) < core_len:
            continue
        sp_tok = re.sub(r"[^A-Za-z0-9]+", "_", sp.replace("×", "x")).strip("_")
        sid = f"{sp_tok}__{re.sub(r'[^A-Za-z0-9_.-]+', '_', acc)}"
        trimmed = seq[:core_len]
        aligned.append((sid, trimmed))
        fasta_lines.append(f">{sid} {sp} [GenBank:{acc}]")
        fasta_lines.append(trimmed)
    fasta_out.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")

    # Emit genuine polymorphic SNP VCF derived directly from the real nucleotide sites
    sample_names = [sid for sid, _ in aligned]
    vcf_lines = [
        "##fileformat=VCFv4.2",
        f"##source=PlantmaticsEmpiricalGenBank_{locus_name}",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_names),
    ]
    n_snps = 0
    for pos in range(core_len):
        bases = [seq[pos] for _, seq in aligned]
        valid = [b for b in bases if b in {"A", "C", "G", "T"}]
        uniq = sorted(set(valid))
        if len(uniq) < 2:
            continue
        ref = max(uniq, key=lambda b: valid.count(b))
        alts = [b for b in uniq if b != ref]
        alt_idx = {b: i + 1 for i, b in enumerate(alts)}
        gts: List[str] = []
        for b in bases:
            if b == ref:
                gts.append("0/0")
            elif b in alt_idx:
                g = alt_idx[b]
                gts.append(f"{g}/{g}")
            else:
                gts.append("./.")
        vcf_lines.append(f"{locus_name}\t{pos + 1}\t.\t{ref}\t{','.join(alts)}\t60\tPASS\t.\tGT\t" + "\t".join(gts))
        n_snps += 1
    vcf_out.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")
    return n_snps


def _resolve_gdalwarp() -> str:
    import shutil

    found = shutil.which("gdalwarp")
    if found:
        return found
    for cand in (
        Path(__file__).resolve().parents[1] / ".pixi" / "envs" / "default" / "bin" / "gdalwarp",
        Path("/usr/bin/gdalwarp"),
    ):
        if cand.is_file():
            return str(cand)
    raise FileNotFoundError("gdalwarp binary not found in PATH or .pixi environment.")


def clip_real_eastern_na_geotiffs(
    src_env_root: Path,
    dst_env_root: Path,
    *,
    bbox: Tuple[float, float, float, float] = (-102.0, 24.0, -68.0, 49.0),
) -> List[str]:
    """Clip real WorldClim v2.1 (2.5m) and SOLUS 100m soil GeoTIFFs to Eastern/Central NA via GDAL."""
    import subprocess

    gdalwarp = _resolve_gdalwarp()
    dst_clim = dst_env_root / "climate" / "wc2.1_2.5m"
    dst_solus = dst_env_root / "solus_100m"
    dst_clim.mkdir(parents=True, exist_ok=True)
    dst_solus.mkdir(parents=True, exist_ok=True)
    xmin, ymin, xmax, ymax = bbox
    written: List[str] = []

    wc_src_dir = src_env_root / "climate" / "wc2.1_2.5m"
    for bio_n in (1, 4, 5, 6, 12, 15):
        src_tif = wc_src_dir / f"wc2.1_2.5m_bio_{bio_n}.tif"
        dst_tif = dst_clim / f"wc2.1_2.5m_bio_{bio_n}.tif"
        if src_tif.is_file():
            subprocess.run([
                gdalwarp, "-q", "-overwrite", "-te", str(xmin), str(ymin), str(xmax), str(ymax),
                "-tr", "0.083333333", "0.083333333", "-r", "bilinear",
                "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2",
                str(src_tif), str(dst_tif),
            ], check=True)
            written.append(str(dst_tif))

    solus_src_dir = src_env_root / "solus_100m"
    solus_names = (
        "ph1to1h2o_5_cm_p.tif",
        "sandtotal_5_cm_p.tif",
        "claytotal_5_cm_p.tif",
        "silttotal_5_cm_p.tif",
        "anylithicdpt_cm_p.tif",
    )
    for nm in solus_names:
        src_tif = solus_src_dir / nm
        if not src_tif.is_file():
            continue
        dst_tif = dst_solus / nm
        subprocess.run([
            gdalwarp, "-q", "-overwrite", "-t_srs", "EPSG:4326",
            "-te", str(xmin), str(ymin), str(xmax), str(ymax),
            "-tr", "0.083333333", "0.083333333", "-r", "average",
            "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2",
            str(src_tif), str(dst_tif),
        ], check=True)
        written.append(str(dst_tif))
    return written
