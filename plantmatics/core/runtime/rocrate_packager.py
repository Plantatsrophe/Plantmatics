"""Portable `.plantmatics` RO-Crate 1.1 study bundler and zero-compute Reviewer Reader validator."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import mimetypes
import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union
import zipfile

from plantmatics.publication.monograph.iucn_redlist_redaction import (
    compute_iucn_criterion_b_metrics,
    encrypt_sensitive_localities_vault,
    redact_public_voucher_coordinates,
)

RO_CRATE_CONTEXT_1_1 = "https://w3id.org/ro/crate/1.1/context"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _csv_bytes_from_rows(rows: Sequence[Mapping[str, Any]]) -> bytes:
    if not rows:
        return b""
    cols: List[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen:
                seen.add(k)
                cols.append(str(k))
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in cols})
    return buf.getvalue().encode("utf-8")


def build_plantmatics_rocrate(
    out_bundle_path: Union[str, Path],
    *,
    study_title: str,
    run_id: str,
    target_genus: str,
    bauplan_id: str = "herb_rosette_cauline",
    evolutionary_mode: str = "bifurcating_sexual_msc",
    author_name: str = "Plantmatics Investigator",
    author_orcid: Optional[str] = None,
    gbif_derived_doi: Optional[str] = None,
    exploratory_custom_threshold: bool = False,
    vouchers: Sequence[Mapping[str, Any]] = (),
    artifact_files: Sequence[Union[str, Path]] = (),
    methods_markdown: str = "",
    bibtex_text: str = "",
    public_reviewer_mode: bool = True,
    vault_passphrase: Optional[str] = None,
    redaction_grid_deg: float = 0.1,
) -> Dict[str, Any]:
    """Assemble a self-contained `.plantmatics` RO-Crate 1.1 archive with optional locality redaction."""
    out_p = Path(out_bundle_path)
    if out_p.suffix.lower() not in {".plantmatics", ".zip"}:
        out_p = out_p.with_suffix(".plantmatics")
    out_p.parent.mkdir(parents=True, exist_ok=True)

    iucn_metrics = compute_iucn_criterion_b_metrics(vouchers) if vouchers else {}
    sensitive_taxa = [
        tx for tx, info in iucn_metrics.items() if bool(info.get("requires_locality_redaction"))
    ]
    export_vouchers = (
        redact_public_voucher_coordinates(vouchers, sensitive_taxa=sensitive_taxa, grid_deg=redaction_grid_deg)
        if (public_reviewer_mode and vouchers)
        else [dict(v) for v in vouchers]
    )

    payloads: Dict[str, Tuple[bytes, str]] = {}
    if export_vouchers:
        payloads["data/vouchers_public.csv"] = (_csv_bytes_from_rows(export_vouchers), "text/csv")
    if iucn_metrics:
        payloads["reports/iucn_criterion_b_summary.json"] = (
            json.dumps(iucn_metrics, indent=2, sort_keys=True).encode("utf-8"),
            "application/json",
        )
    if methods_markdown.strip():
        payloads["manuscript/methods.md"] = (methods_markdown.encode("utf-8"), "text/markdown")
    if bibtex_text.strip():
        payloads["manuscript/references.bib"] = (bibtex_text.encode("utf-8"), "application/x-bibtex")
    if vault_passphrase and vouchers and sensitive_taxa:
        vault_obj = encrypt_sensitive_localities_vault(
            vouchers,
            passphrase=vault_passphrase,
            sensitive_taxa=sensitive_taxa,
        )
        payloads["vault/locality_vault.enc.json"] = (
            json.dumps(vault_obj, indent=2, sort_keys=True).encode("utf-8"),
            "application/json",
        )

    figure_entries: List[str] = []
    for raw_f in artifact_files:
        fp = Path(raw_f)
        if not fp.is_file():
            continue
        ext = fp.suffix.lower()
        sub = "figures" if ext == ".png" else ("manuscript" if ext in {".xml", ".docx", ".tex", ".md", ".bib"} else "artifacts")
        arc_name = f"{sub}/{fp.name}"
        if arc_name in payloads:
            arc_name = f"{sub}/{fp.stem}_{len(payloads)}{ext}"
        mime = mimetypes.guess_type(fp.name)[0] or "application/octet-stream"
        payloads[arc_name] = (fp.read_bytes(), mime)
        if ext == ".png":
            figure_entries.append(arc_name)

    reader_index = {
        "schema": "plantmatics.reader_index.v2",
        "zero_compute_reader_mode": True,
        "study_title": study_title,
        "run_id": run_id,
        "target_genus": target_genus,
        "bauplan_id": bauplan_id,
        "evolutionary_mode": evolutionary_mode,
        "gbif_derived_doi": gbif_derived_doi,
        "exploratory_custom_threshold": bool(exploratory_custom_threshold),
        "public_reviewer_mode": bool(public_reviewer_mode),
        "n_vouchers": len(export_vouchers),
        "redacted_taxa": sensitive_taxa,
        "iucn_summary": iucn_metrics,
        "figures": sorted(figure_entries),
        "vouchers_preview": export_vouchers[:500],
    }
    payloads["reader_index.json"] = (
        json.dumps(reader_index, indent=2, sort_keys=True).encode("utf-8"),
        "application/json",
    )

    integrity: Dict[str, Dict[str, Any]] = {}
    has_part: List[Dict[str, str]] = []
    file_entities: List[Dict[str, Any]] = []
    for arc_name in sorted(payloads):
        raw_b, mime = payloads[arc_name]
        sha = _sha256_bytes(raw_b)
        integrity[arc_name] = {"sha256": sha, "size_bytes": len(raw_b), "encodingFormat": mime}
        has_part.append({"@id": arc_name})
        file_entities.append({
            "@id": arc_name,
            "@type": "File",
            "name": Path(arc_name).name,
            "encodingFormat": mime,
            "contentSize": str(len(raw_b)),
            "sha256": sha,
        })

    payloads["integrity_manifest.json"] = (
        json.dumps({"schema": "plantmatics.integrity.v2", "files": integrity}, indent=2, sort_keys=True).encode("utf-8"),
        "application/json",
    )
    has_part.append({"@id": "integrity_manifest.json"})
    file_entities.append({
        "@id": "integrity_manifest.json",
        "@type": "File",
        "name": "integrity_manifest.json",
        "encodingFormat": "application/json",
    })

    author_id = f"https://orcid.org/{author_orcid}" if (author_orcid and not str(author_orcid).startswith("http")) else (author_orcid or "#author")
    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    ro_crate_meta = {
        "@context": RO_CRATE_CONTEXT_1_1,
        "@graph": [
            {
                "@id": "ro-crate-metadata.json",
                "@type": "CreativeWork",
                "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
                "about": {"@id": "./"},
            },
            {
                "@id": "./",
                "@type": "Dataset",
                "name": study_title,
                "description": f"Plantmatics reproducible vascular-plant study bundle for {target_genus} (run {run_id}).",
                "datePublished": now_iso,
                "license": "https://spdx.org/licenses/AGPL-3.0-only.html",
                "author": {"@id": author_id},
                "identifier": gbif_derived_doi or f"urn:plantmatics:run:{run_id}",
                "keywords": ["Plantmatics", target_genus, bauplan_id, evolutionary_mode],
                "hasPart": has_part,
            },
            {
                "@id": author_id,
                "@type": "Person",
                "name": author_name,
            },
            *file_entities,
        ],
    }
    payloads["ro-crate-metadata.json"] = (
        json.dumps(ro_crate_meta, indent=2, sort_keys=True).encode("utf-8"),
        "application/ld+json",
    )

    tmp_zip = out_p.parent / f"{out_p.name}.{os.getpid()}.tmp.zip"
    with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for arc_name in sorted(payloads):
            zf.writestr(arc_name, payloads[arc_name][0])
    os.replace(tmp_zip, out_p)

    return {
        "bundle_path": str(out_p),
        "n_files": len(payloads),
        "n_vouchers": len(export_vouchers),
        "redacted_taxa": sensitive_taxa,
        "has_encrypted_vault": "vault/locality_vault.enc.json" in payloads,
        "bundle_sha256": _sha256_bytes(out_p.read_bytes()),
    }


def inspect_plantmatics_rocrate(bundle_path: Union[str, Path]) -> Dict[str, Any]:
    """Verify RO-Crate 1.1 metadata and SHA-256 integrity of a `.plantmatics` bundle for Reader Mode."""
    bp = Path(bundle_path)
    if not bp.is_file():
        raise FileNotFoundError(f"RO-Crate bundle not found: {bp}")
    with zipfile.ZipFile(bp, "r") as zf:
        names = set(zf.namelist())
        for req in ("ro-crate-metadata.json", "reader_index.json", "integrity_manifest.json"):
            if req not in names:
                raise ValueError(f"Invalid .plantmatics RO-Crate archive: missing '{req}'")
        ro_meta = json.loads(zf.read("ro-crate-metadata.json").decode("utf-8"))
        reader_idx = json.loads(zf.read("reader_index.json").decode("utf-8"))
        integ = json.loads(zf.read("integrity_manifest.json").decode("utf-8"))

        if ro_meta.get("@context") != RO_CRATE_CONTEXT_1_1:
            raise ValueError(f"Unexpected RO-Crate @context: {ro_meta.get('@context')}")

        verified = 0
        mismatches: List[str] = []
        for fname, info in (integ.get("files") or {}).items():
            if fname not in names:
                mismatches.append(f"missing:{fname}")
                continue
            actual = _sha256_bytes(zf.read(fname))
            if actual != str(info.get("sha256") or ""):
                mismatches.append(f"sha256_mismatch:{fname}")
            else:
                verified += 1

    return {
        "valid": len(mismatches) == 0,
        "verified_files": verified,
        "integrity_mismatches": mismatches,
        "study_title": reader_idx.get("study_title"),
        "run_id": reader_idx.get("run_id"),
        "target_genus": reader_idx.get("target_genus"),
        "bauplan_id": reader_idx.get("bauplan_id"),
        "public_reviewer_mode": bool(reader_idx.get("public_reviewer_mode")),
        "redacted_taxa": list(reader_idx.get("redacted_taxa") or []),
        "reader_index": reader_idx,
    }
