"""Universal vascular-plant molecular bait-kit registry (`Angiosperms353`, `GoFlag 451`) and cohort intake."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union
from urllib import parse as _uparse

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.config.config import resolve_max_workers
from plantmatics.core.runtime.io_utils import atomic_write_text, default_http_get, to_text
from plantmatics.genomics.download.ena_paraloss_discovery import fetch_ena_tax_tree_sra_rows, resolve_ena_ncbi_taxid

KEW_PAFTOL_API_BASE = "https://treeoflife.kew.org/api/v1/samples"
_USER_AGENT = "Plantmatics-BaitKits/2.0 (UNC-Chapel Hill Herbarium)"

VASCULAR_BAIT_KIT_REGISTRY: Dict[str, Dict[str, Any]] = {
    "Angiosperms353": {
        "kit_id": "Angiosperms353",
        "display_name": "Angiosperms353 Universal Flowering-Plant Nuclear Capture Kit",
        "target_loci": 353,
        "clades": ["angiosperm_eudicot", "angiosperm_woody", "angiosperm_monocot"],
        "reference_doi": "10.1093/sysbio/syy086",
        "public_portal": "kew_tree_of_life",
        "paralogy_screening": "hybpiper_and_hdplot",
    },
    "GoFlag_451": {
        "kit_id": "GoFlag_451",
        "display_name": "GoFlag 451 Flagellate Land-Plant Nuclear Exon Capture Kit",
        "target_loci": 451,
        "clades": ["pteridophyte", "gymnosperm"],
        "reference_doi": "10.1002/aps3.11404",
        "public_portal": "ena_tax_tree",
        "paralogy_screening": "subgenome_phasing_and_hdplot",
    },
    "Compositae_ParaLoss_1272": {
        "kit_id": "Compositae_ParaLoss_1272",
        "display_name": "Compositae-ParaLoss-1272 Asteraceae Exon Capture Kit",
        "target_loci": 1272,
        "clades": ["angiosperm_eudicot"],
        "families": ["Asteraceae"],
        "reference_doi": "10.1002/ajb2.16204",
        "public_portal": "ena_tax_tree",
        "paralogy_screening": "paraloss_weighted_hdplot",
    },
    "Custom_HybSeq_Or_RADseq": {
        "kit_id": "Custom_HybSeq_Or_RADseq",
        "display_name": "Custom Family Hyb-Seq Alignments or Unreferenced RADseq VCFs",
        "target_loci": 0,
        "clades": ["tracheophyta"],
        "reference_doi": "",
        "public_portal": "local_staged",
        "paralogy_screening": "hdplot_before_ploidy",
    },
    "Sanger_Plastome_Or_Zero_DNA": {
        "kit_id": "Sanger_Plastome_Or_Zero_DNA",
        "display_name": "Multi-Locus Sanger / Plastome Skimming or Zero-DNA Fallback",
        "target_loci": 4,
        "clades": ["tracheophyta"],
        "reference_doi": "",
        "public_portal": "ncbi_and_bold",
        "paralogy_screening": "organellar_haploid_filter",
    },
}


def select_recommended_bait_kits(
    *,
    target_genus: str,
    target_family: Optional[str] = None,
    bauplan_id: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Return ordered recommended molecular bait kits for the active vascular-plant clade."""
    prof = resolve_bauplan_profile(
        bauplan_id=bauplan_id,
        target_genus=target_genus,
        target_family=target_family,
    )
    fam_low = str(target_family or "").strip().lower()
    ordered_ids: List[str] = []
    if fam_low == "asteraceae" or str(target_genus).strip().lower() == "packera":
        ordered_ids.append("Compositae_ParaLoss_1272")
    for kit_id in prof.default_bait_kits:
        if kit_id in VASCULAR_BAIT_KIT_REGISTRY and kit_id not in ordered_ids:
            ordered_ids.append(kit_id)
    if prof.major_clade in ("pteridophyte", "gymnosperm") and "GoFlag_451" not in ordered_ids:
        ordered_ids.insert(0, "GoFlag_451")
    elif prof.major_clade.startswith("angiosperm") and "Angiosperms353" not in ordered_ids:
        ordered_ids.append("Angiosperms353")
    for fallback_id in ("Custom_HybSeq_Or_RADseq", "Sanger_Plastome_Or_Zero_DNA"):
        if fallback_id not in ordered_ids:
            ordered_ids.append(fallback_id)
    return [dict(VASCULAR_BAIT_KIT_REGISTRY[k]) for k in ordered_ids]


def _http_json(url: str, *, http_get_fn: Optional[Callable[..., Any]] = None) -> Optional[Any]:
    try:
        if http_get_fn is not None:
            raw = http_get_fn(url)
            if isinstance(raw, (dict, list)):
                return raw
            txt = to_text(raw) if isinstance(raw, (bytes, bytearray, str)) else ""
            return json.loads(txt) if txt.strip() else None
        raw_b = default_http_get(url, timeout=25.0, user_agent=_USER_AGENT, headers={"Accept": "application/json"})
        txt = to_text(raw_b).strip()
        return json.loads(txt) if txt else None
    except Exception:
        return None


def discover_kew_angiosperms353_samples(
    target_genus: str,
    *,
    http_get_fn: Optional[Callable[..., Any]] = None,
    min_genes_recovered: int = 100,
) -> List[Dict[str, Any]]:
    """Query the Kew Tree of Life Explorer API for `Angiosperms353` recovered samples in `target_genus`."""
    genus = str(target_genus or "").strip()
    if not genus:
        return []
    url = f"{KEW_PAFTOL_API_BASE}?genus={_uparse.quote(genus)}&page_size=250"
    payload = _http_json(url, http_get_fn=http_get_fn)
    items = payload.get("results") if isinstance(payload, Mapping) else (payload if isinstance(payload, list) else [])
    out: List[Dict[str, Any]] = []
    for item in items or []:
        if not isinstance(item, Mapping):
            continue
        genes_n = int(item.get("genes_recovered") or item.get("num_genes") or 0)
        if genes_n < int(min_genes_recovered):
            continue
        sp = str(item.get("species") or item.get("scientific_name") or "").strip()
        if sp and not sp.lower().startswith(genus.lower()):
            sp = f"{genus} {sp}"
        out.append({
            "sample_id": str(item.get("sample_id") or item.get("paftol_id") or item.get("id") or "").strip(),
            "species_standardized": sp,
            "bait_kit": "Angiosperms353",
            "genes_recovered": genes_n,
            "specimen_voucher": str(item.get("voucher") or item.get("specimen_voucher") or "").strip(),
            "ena_run_accession": str(item.get("ena_accession") or item.get("run_accession") or "").strip(),
            "source_portal": "kew_tree_of_life",
        })
    return [r for r in out if r["sample_id"]]


def _scan_local_molecular_files(genomics_dir: Optional[Union[str, Path]]) -> Dict[str, List[str]]:
    found: Dict[str, List[str]] = {"vcf": [], "hybseq_alignments": [], "sanger_fasta": []}
    if not genomics_dir:
        return found
    gdir = Path(genomics_dir)
    if not gdir.is_dir():
        return found
    for p in sorted(gdir.rglob("*")):
        if not p.is_file():
            continue
        low = p.name.lower()
        if low.endswith(".vcf") or low.endswith(".vcf.gz"):
            found["vcf"].append(str(p))
        elif low.endswith((".nex", ".nexus", ".phy", ".phylip", ".treefile")):
            found["hybseq_alignments"].append(str(p))
        elif low.endswith((".fa", ".fasta", ".fna")):
            found["sanger_fasta"].append(str(p))
    return found


def discover_universal_molecular_cohort(
    target_genus: str,
    *,
    target_family: Optional[str] = None,
    bauplan_id: Optional[str] = None,
    genomics_dir: Optional[Union[str, Path]] = None,
    seed_bioprojects: Sequence[str] = (),
    http_get_fn: Optional[Callable[..., Any]] = None,
    max_workers: Optional[int] = None,
    output_manifest_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Resolve 4-tier molecular intake across local VCFs, Angiosperms353, GoFlag 451, and Sanger/zero-DNA."""
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus, target_family=target_family)
    kits = select_recommended_bait_kits(
        target_genus=target_genus,
        target_family=target_family,
        bauplan_id=prof.bauplan_id,
    )
    primary_kit = kits[0]["kit_id"]
    local_files = _scan_local_molecular_files(genomics_dir)

    tasks: List[Tuple[str, Callable[[], Any]]] = []
    if any(k["kit_id"] == "Angiosperms353" for k in kits[:2]):
        tasks.append(("kew_a353", lambda: discover_kew_angiosperms353_samples(target_genus, http_get_fn=http_get_fn)))
    tasks.append((
        "ena_sra",
        lambda: fetch_ena_tax_tree_sra_rows(
            target_genus,
            seed_bioprojects=seed_bioprojects,
            http_get_fn=http_get_fn,
            max_workers=1,
        ),
    ))
    base_cap = min(len(tasks), 4)
    eff_cap = min(base_cap, int(max_workers)) if (max_workers is not None and int(max_workers) >= 1) else base_cap
    n_w = resolve_max_workers(cap=max(1, eff_cap))
    if n_w <= 1 or len(tasks) < 2:
        task_results = {nm: fn() for nm, fn in tasks}
    else:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            futs = [(nm, pool.submit(fn)) for nm, fn in tasks]
            task_results = {nm: f.result() for nm, f in futs}

    a353_samples = list(task_results.get("kew_a353") or [])
    ena_rows = list(task_results.get("ena_sra") or [])
    ena_taxid = resolve_ena_ncbi_taxid(target_genus, http_get_fn=http_get_fn)

    goflag_runs = [
        r for r in ena_rows
        if any(tok in f"{r.get('library_name', '')} {r.get('bioproject', '')}".lower() for tok in ("goflag", "flagellate", "451", "hyb"))
    ]
    if local_files["vcf"] or local_files["hybseq_alignments"]:
        active_tier = "Tier_1_Local_VCF_Or_HybSeq"
    elif a353_samples or goflag_runs or len(ena_rows) >= 3:
        active_tier = "Tier_2_Public_BaitKit_HybSeq"
    elif local_files["sanger_fasta"] or ena_rows:
        active_tier = "Tier_3_Public_MultiLocus_Sanger"
    else:
        active_tier = "Tier_4_Zero_DNA_Fallback"

    manifest = {
        "target_genus": str(target_genus).strip(),
        "bauplan_id": prof.bauplan_id,
        "recommended_evolutionary_mode": prof.default_evolutionary_mode,
        "primary_bait_kit": primary_kit,
        "recommended_kits": [k["kit_id"] for k in kits],
        "active_molecular_tier": active_tier,
        "ena_taxid": ena_taxid,
        "local_files": local_files,
        "kew_angiosperms353_count": len(a353_samples),
        "kew_angiosperms353_samples": a353_samples,
        "ena_read_run_count": len(ena_rows),
        "goflag_candidate_run_count": len(goflag_runs),
    }
    if output_manifest_path is not None:
        atomic_write_text(Path(output_manifest_path), json.dumps(manifest, indent=2, sort_keys=True))
    return manifest
