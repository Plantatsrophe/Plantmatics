"""Dynamic Materials-and-Methods + BibTeX generator and GBIF Derived Dataset DOI minter."""

from __future__ import annotations

import base64
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Union
from urllib import request as _ureq

from plantmatics.core.config.bauplan_registry import resolve_bauplan_profile
from plantmatics.core.runtime.io_utils import atomic_write_text

GBIF_DERIVED_DATASET_API = "https://api.gbif.org/v1/derivedDataset"

_BIBTEX_BANK: Dict[str, str] = {
    "deQueiroz2007": (
        "@article{deQueiroz2007,\n  author={de Queiroz, Kevin},\n  title={Species concepts and species delimitation},\n"
        "  journal={Systematic Biology},\n  year={2007},\n  volume={56},\n  pages={879--886},\n  doi={10.1080/10635150701701083}\n}"
    ),
    "Weaver2024LM3": (
        "@article{Weaver2024LM3,\n  author={Weaver, William N. and Smith, Stephen A.},\n  title={From leaves to labels: building modular machine learning networks for rapid herbarium specimen analysis (LeafMachine3 lineage)},\n"
        "  journal={Applications in Plant Sciences},\n  year={2023},\n  volume={11},\n  pages={e11548}\n}"
    ),
    "Claude2008": (
        "@book{Claude2008,\n  author={Claude, Julien},\n  title={Morphometrics with R},\n  publisher={Springer},\n  year={2008}\n}"
    ),
    "Klingenberg2016": (
        "@article{Klingenberg2016,\n  author={Klingenberg, Christian Peter},\n  title={Size, shape, and form: concepts of allometry in geometric morphometrics},\n"
        "  journal={Development Genes and Evolution},\n  year={2016},\n  volume={226},\n  pages={113--137}\n}"
    ),
    "Scrucca2016": (
        "@article{Scrucca2016,\n  author={Scrucca, Luca and Fop, Michael and Murphy, T. Brendan and Raftery, Adrian E.},\n  title={mclust 5: Clustering, classification and density estimation using Gaussian finite mixture models},\n"
        "  journal={The R Journal},\n  year={2016},\n  volume={8},\n  pages={289--317}\n}"
    ),
    "Karger2017CHELSA": (
        "@article{Karger2017CHELSA,\n  author={Karger, Dirk N. and others},\n  title={Climatologies at high resolution for the earth's land surface areas},\n"
        "  journal={Scientific Data},\n  year={2017},\n  volume={4},\n  pages={170122}\n}"
    ),
    "Poggio2021SoilGrids": (
        "@article{Poggio2021SoilGrids,\n  author={Poggio, Laura and others},\n  title={SoilGrids 2.0: producing soil information for the globe with quantified spatial uncertainty},\n"
        "  journal={SOIL},\n  year={2021},\n  volume={7},\n  pages={217--240}\n}"
    ),
    "Johnson2019Angiosperms353": (
        "@article{Johnson2019Angiosperms353,\n  author={Johnson, Matthew G. and others},\n  title={A universal probe set for targeted sequencing of 353 nuclear genes from any flowering plant designed using k-medoids clustering},\n"
        "  journal={Systematic Biology},\n  year={2019},\n  volume={68},\n  pages={594--606}\n}"
    ),
    "Breinholt2021GoFlag": (
        "@article{Breinholt2021GoFlag,\n  author={Breinholt, Jesse W. and others},\n  title={A target enrichment probe set for resolving the flagellate land plant tree of life},\n"
        "  journal={Applications in Plant Sciences},\n  year={2021},\n  volume={9},\n  pages={e11406}\n}"
    ),
    "IUCN2024": (
        "@misc{IUCN2024,\n  author={{IUCN Standards and Petitions Committee}},\n  title={Guidelines for Using the IUCN Red List Categories and Criteria, Version 16},\n  year={2024}\n}"
    ),
}


def build_gbif_derived_dataset_payload(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    title: str,
    description: str,
    source_url: str,
    original_download_doi: Optional[str] = None,
) -> Dict[str, Any]:
    """Aggregate exact `datasetKey -> count` contributions for GBIF Derived Dataset DOI minting."""
    counts: Counter[str] = Counter()
    for v in vouchers:
        dk = str(v.get("datasetKey") or v.get("dataset_key") or "").strip()
        if dk:
            counts[dk] += 1
    related = dict(sorted(counts.items()))
    payload: Dict[str, Any] = {
        "title": str(title).strip(),
        "description": str(description).strip(),
        "sourceUrl": str(source_url).strip(),
        "relatedDatasets": related,
        "mode": "API_V1_DERIVED_DATASET",
        "n_datasets": len(related),
        "n_vouchers_attributed": sum(related.values()),
    }
    if original_download_doi:
        payload["originalDownloadDOI"] = str(original_download_doi).strip()
    return payload


def mint_gbif_derived_dataset_doi(
    payload: Mapping[str, Any],
    *,
    username: Optional[str] = None,
    password: Optional[str] = None,
    http_post_fn: Optional[Callable[[str, Dict[str, Any], Dict[str, str]], Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Submit a Derived Dataset payload to GBIF v1 API and return the minted DOI and citation."""
    if not payload.get("relatedDatasets"):
        raise ValueError("Cannot mint a GBIF Derived Dataset DOI with zero contributing datasetKeys.")
    api_body = {
        "title": payload["title"],
        "description": payload["description"],
        "sourceUrl": payload["sourceUrl"],
        "relatedDatasets": dict(payload["relatedDatasets"]),
    }
    if payload.get("originalDownloadDOI"):
        api_body["originalDownloadDOI"] = payload["originalDownloadDOI"]

    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    if username and password:
        tok = base64.b64encode(f"{username}:{password}".encode("utf-8")).decode("ascii")
        headers["Authorization"] = f"Basic {tok}"

    if http_post_fn is not None:
        resp = http_post_fn(GBIF_DERIVED_DATASET_API, api_body, headers)
    else:
        if not (username and password):
            raise ValueError("GBIF credentials (username and password) are required for live DOI minting.")
        req = _ureq.Request(
            GBIF_DERIVED_DATASET_API,
            data=json.dumps(api_body).encode("utf-8"),
            headers=headers,
            method="POST",
        )
        with _ureq.urlopen(req, timeout=30.0) as fh:
            resp = json.loads(fh.read().decode("utf-8"))

    doi = str(resp.get("doi") or "").strip()
    citation = str(resp.get("citation") or f"Derived dataset GBIF.org ({datetime.now(timezone.utc).strftime('%d %B %Y')}) Filtered export of {payload['n_vouchers_attributed']} herbarium records https://doi.org/{doi}").strip()
    return {
        "doi": doi,
        "citation": citation,
        "n_datasets": int(payload.get("n_datasets", len(api_body["relatedDatasets"]))),
        "n_vouchers_attributed": int(payload.get("n_vouchers_attributed", sum(api_body["relatedDatasets"].values()))),
        "raw_response": resp,
    }


def generate_dynamic_methods_and_bibtex(
    *,
    target_genus: str,
    active_modalities: Sequence[str],
    bauplan_id: str = "auto",
    evolutionary_mode: str = "auto",
    voucher_count: int = 0,
    exploratory_custom_threshold: bool = False,
    custom_threshold_overrides: Optional[Mapping[str, Any]] = None,
    formal_species_split_eligible: bool = True,
    gbif_derived_doi: Optional[str] = None,
    include_iucn: bool = False,
    out_md_path: Optional[Union[str, Path]] = None,
    out_bib_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Generate a tailored Materials and Methods narrative and synchronized BibTeX bibliography."""
    mods = {str(m).strip().lower() for m in active_modalities}
    prof = resolve_bauplan_profile(bauplan_id=bauplan_id, target_genus=target_genus)
    cited: List[str] = ["deQueiroz2007"]
    paras: List[str] = [
        f"## Materials and Methods ({target_genus})",
        "",
        f"I executed an integrative taxonomic revision of *{target_genus}* across {int(voucher_count)} physical herbarium vouchers using Plantmatics 2.0 under the `{prof.bauplan_id}` vascular-plant bauplan profile (de Queiroz 2007).",
    ]

    if "harvest" in mods:
        doi_clause = f" Contributing herbarium specimen records are permanently credited via GBIF Derived Dataset DOI `https://doi.org/{gbif_derived_doi}`." if gbif_derived_doi else ""
        paras.append(
            f"Occurrence metadata and archival scans were filtered strictly to preserved physical vouchers with duplicate exsiccatae stratification and authority tiering.{doi_clause}"
        )

    if "vision" in mods:
        cited.append("Weaver2024LM3")
        paras.append(
            f"Whole-sheet organ segmentation and calibrated physical scale extraction ran through LeafMachine3 ONNX Runtime paired with the `{prof.repro_phenophase_modality}` reproductive phenophase sidecar (Weaver and Smith 2023)."
        )

    if "morphometrics" in mods:
        cited.extend(["Claude2008", "Klingenberg2016", "Scrucca2016"])
        paras.append(
            "Verified intact organ contours entered homologous Elliptic Fourier Analysis and Euler Characteristic Transform decomposition with Klingenberg slope-homogeneity testing and Escofier-Pages multi-block scaling (Claude 2008; Klingenberg 2016). Unsupervised Gaussian mixture modeling and deme-blocked shrinkage canonical discriminant analysis evaluated morphological cohesion (Scrucca et al. 2016)."
        )

    if "ecology" in mods:
        cited.extend(["Karger2017CHELSA", "Poggio2021SoilGrids"])
        paras.append(
            f"Ecological niche divergence integrated CHELSA v2.1 bioclimatic rasters with trapezoidal SoilGrids 2.0 rhizosphere horizons across `{prof.rhizosphere_depth_profile.depth_min_cm}` to `{prof.rhizosphere_depth_profile.depth_max_cm} cm` (`{prof.rhizosphere_depth_profile.regime}`) under spatial block cross-validation and circular all-biome phenology modeling (Karger et al. 2017; Poggio et al. 2021)."
        )

    if "genomics" in mods:
        eff_evo = prof.default_evolutionary_mode if evolutionary_mode == "auto" else evolutionary_mode
        if prof.major_clade in ("pteridophyte", "gymnosperm"):
            cited.append("Breinholt2021GoFlag")
            kit_ref = "GoFlag 451 (Breinholt et al. 2021)"
        else:
            cited.append("Johnson2019Angiosperms353")
            kit_ref = "Angiosperms353 (Johnson et al. 2019)"
        paras.append(
            f"Molecular lineage delimitation prioritized {kit_ref} nuclear capture alongside paralog-screened dosage matrices under the `{eff_evo}` evolutionary delimitation engine."
        )

    if not formal_species_split_eligible:
        paras.append(
            "**Partial-Modality Scope Disclosure:** Fewer than two independent evidentiary streams were active in this run, so outputs cover exploratory morphometric clustering, curatorial MisID triage, and identification keys rather than formal species-rank splitting."
        )

    if exploratory_custom_threshold:
        ov_str = json.dumps(dict(custom_threshold_overrides or {}), sort_keys=True)
        paras.append(
            f"**[Exploratory Custom-Threshold Badge]:** Non-standard statistical thresholds were enabled in the Modular Analysis Composer (`{ov_str}`). Out-of-fold cross-validation and spatial IBD null models remained enforced."
        )

    if include_iucn:
        cited.append("IUCN2024")
        paras.append(
            "Preliminary conservation status followed IUCN Red List Criterion B (`EOO` and minimum-covering `2 x 2 km` `AOO` in equal-area projection; IUCN 2024), encrypting sensitive localities inside an authenticated AES-256-GCM vault and fuzzing public coordinates onto a `0.1 deg` grid."
        )

    bib_entries: List[str] = [_BIBTEX_BANK[k] for k in dict.fromkeys(cited) if k in _BIBTEX_BANK]
    if gbif_derived_doi:
        yr = datetime.now(timezone.utc).year
        bib_entries.append(
            f"@misc{{GBIFDerived{yr},\n  author={{GBIF.org}},\n  title={{Derived dataset for {target_genus} herbarium study}},\n  year={{{yr}}},\n  doi={{{gbif_derived_doi}}}\n}}"
        )

    methods_md = "\n\n".join(paras) + "\n"
    bibtex_str = "\n\n".join(bib_entries) + "\n"

    if out_md_path is not None:
        atomic_write_text(Path(out_md_path), methods_md)
    if out_bib_path is not None:
        atomic_write_text(Path(out_bib_path), bibtex_str)

    return {
        "methods_markdown": methods_md,
        "bibtex": bibtex_str,
        "cited_keys": list(dict.fromkeys(cited)),
        "exploratory_custom_threshold": bool(exploratory_custom_threshold),
    }
