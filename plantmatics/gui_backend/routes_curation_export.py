"""FastAPI router for vouchered curation, herbarium write-back, keys/protologues, IUCN, and RO-Crate."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.publication.monograph.iucn_redlist_redaction import (
    compute_iucn_criterion_b_metrics,
    encrypt_sensitive_localities_vault,
    redact_public_voucher_coordinates,
)
from plantmatics.publication.monograph.methods_gbif_doi import (
    build_gbif_derived_dataset_payload,
    generate_dynamic_methods_and_bibtex,
)
from plantmatics.publication.monograph.monograph_docx_and_taxpub import (
    build_comparative_diagnosis_table,
    export_protologue_docx,
    export_protologue_latex,
    export_taxpub_jats_xml,
)
from plantmatics.publication.monograph.monograph_keys_and_protologues import (
    build_empirical_po_character_matrix,
    build_generic_dichotomous_leads,
    export_delta_multiaccess_bundle,
    export_lucid_multiaccess_json,
    format_icn_specimens_examined,
    render_multistyle_dichotomous_key,
)
from plantmatics.core.runtime.rocrate_packager import build_plantmatics_rocrate, inspect_plantmatics_rocrate
from plantmatics.gui_backend.curation_exporters import (
    export_herbarium_dwc_writeback,
    render_archival_annotation_slips,
)
from plantmatics.gui_backend.curation_service import (
    get_curatorial_history,
    import_local_herbarium_scans,
    record_curatorial_action_safe,
)
from plantmatics.gui_backend.routes_security_io import resolve_vault_passphrase
from plantmatics.gui_backend.type_designation_service import build_concept_type_citation_for_export

router = APIRouter(prefix="/api/v2")


class CuratorialActionRequest(BaseModel):
    catalogNumber: str
    action_type: str
    curator_name: str
    plant_individual_id: int = 0
    target_entity_id: Optional[str] = None
    previous_value: Any = None
    new_value: Any = None
    curator_orcid: Optional[str] = None
    rationale: Optional[str] = None
    run_id: Optional[str] = None
    client_mode: str = "gui"
    apply_db_mutation: bool = True


class LocalScanImportRequest(BaseModel):
    scan_paths: List[str]
    metadata_csv: Optional[str] = None
    ocr_text_by_file: Optional[Dict[str, str]] = None
    institution_code: str = "LOCAL"
    curator_name: str = "Curator"
    curator_orcid: Optional[str] = None
    copy_into_dir: Optional[str] = None


class DwcExportRequest(BaseModel):
    target_portal: str = "symbiota"
    output_csv_path: str
    catalog_numbers: Optional[List[str]] = None


class AnnotationSlipRequest(BaseModel):
    entries: List[Dict[str, Any]]
    output_png_path: Optional[str] = None
    output_pdf_path: Optional[str] = None
    herbarium_header: str = "UNIVERSITY OF NORTH CAROLINA HERBARIUM (NCU) | ANNOTATION SLIP"


class MonographExportRequest(BaseModel):
    focal_taxon: str
    sister_taxa: List[str] = Field(default_factory=list)
    authorship: str = ""
    taxon_status: str = "sp. nov."
    key_style: str = "fsus"
    diagnosis: str = ""
    description: str = ""
    distribution: str = ""
    custom_key_markdown: Optional[str] = None
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    verified_catalog_numbers: List[str] = Field(default_factory=list)
    output_dir: str
    redact_locality_details: bool = False
    concept_id: Optional[str] = None
    type_citation: str = ""
    include_verbatim_type_locality: bool = False


class MethodsAndIucnRequest(BaseModel):
    target_genus: str
    active_modalities: List[str]
    bauplan_id: str = "auto"
    evolutionary_mode: str = "auto"
    exploratory_custom_threshold: bool = False
    custom_threshold_overrides: Optional[Dict[str, Any]] = None
    formal_species_split_eligible: bool = True
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    dataset_title: str = "Plantmatics Study Dataset"
    dataset_description: str = "Filtered physical herbarium voucher study"
    source_url: str = "https://github.com/Plantastrophe/Plantmatics"
    vault_passphrase: Optional[str] = None
    output_dir: Optional[str] = None


class RocrateBuildRequest(BaseModel):
    output_bundle_path: str
    study_title: str
    run_id: str
    target_genus: str
    bauplan_id: str = "herb_rosette_cauline"
    evolutionary_mode: str = "bifurcating_sexual_msc"
    author_name: str = "Plantmatics Investigator"
    author_orcid: Optional[str] = None
    gbif_derived_doi: Optional[str] = None
    exploratory_custom_threshold: bool = False
    vouchers: List[Dict[str, Any]] = Field(default_factory=list)
    artifact_files: List[str] = Field(default_factory=list)
    methods_markdown: str = ""
    bibtex_text: str = ""
    public_reviewer_mode: bool = True
    vault_passphrase: Optional[str] = None


class RocrateInspectRequest(BaseModel):
    bundle_path: str


def _db_from_req(request: Request) -> Path:
    return Path(request.app.state.db_path)


@router.post("/curation/action")
def api_record_curatorial_action(body: CuratorialActionRequest, request: Request) -> Dict[str, Any]:
    try:
        return record_curatorial_action_safe(
            _db_from_req(request),
            catalog_number=body.catalogNumber,
            action_type=body.action_type,
            curator_name=body.curator_name,
            plant_individual_id=body.plant_individual_id,
            target_entity_id=body.target_entity_id,
            previous_value=body.previous_value,
            new_value=body.new_value,
            curator_orcid=body.curator_orcid,
            rationale=body.rationale,
            run_id=body.run_id,
            client_mode=body.client_mode,
            apply_db_mutation=body.apply_db_mutation,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.get("/curation/history")
def api_get_curatorial_history(request: Request, catalogNumber: Optional[str] = None) -> Dict[str, Any]:
    rows = get_curatorial_history(_db_from_req(request), catalog_number=catalogNumber)
    return {"n_actions": len(rows), "actions": rows}


@router.post("/curation/import-local")
def api_import_local_scans(body: LocalScanImportRequest, request: Request) -> Dict[str, Any]:
    try:
        return import_local_herbarium_scans(
            body.scan_paths,
            db_path=_db_from_req(request),
            metadata_csv=body.metadata_csv,
            ocr_text_by_file=body.ocr_text_by_file,
            institution_code=body.institution_code,
            curator_name=body.curator_name,
            curator_orcid=body.curator_orcid,
            copy_into_dir=body.copy_into_dir,
        )
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/curation/export-dwc")
def api_export_dwc(body: DwcExportRequest, request: Request) -> Dict[str, Any]:
    try:
        return export_herbarium_dwc_writeback(
            _db_from_req(request),
            body.output_csv_path,
            target_portal=body.target_portal,
            catalog_numbers=body.catalog_numbers,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/curation/annotation-slips")
def api_annotation_slips(body: AnnotationSlipRequest) -> Dict[str, Any]:
    return render_archival_annotation_slips(
        body.entries,
        out_png_path=body.output_png_path,
        out_pdf_path=body.output_pdf_path,
        herbarium_header=body.herbarium_header,
    )


@router.post("/publication/keys-and-protologue")
def api_export_keys_and_protologue(body: MonographExportRequest, request: Request) -> Dict[str, Any]:
    try:
        out_dir = Path(body.output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        cmat = build_empirical_po_character_matrix(body.vouchers)
        leads = build_generic_dichotomous_leads(cmat)
        if body.custom_key_markdown and body.custom_key_markdown.strip():
            key_md = body.custom_key_markdown
            ranked_chars = []
        else:
            key_md = render_multistyle_dichotomous_key(leads, style=body.key_style, title=f"Key to {body.focal_taxon} Complex")
            msess = getattr(request.app.state, "morph_session", None)
            ranked_chars = list(msess.get("diagnostic_key_preview") or []) if isinstance(msess, dict) else []
            if ranked_chars:
                lines_k = ["\n### Diagnostic Morphometric & Discrete Key Characters (Morphometrics Studio)"]
                for rc in ranked_chars[:6]:
                    lines_k.append(f"- **{rc['character_name']}** ({rc['character_type']}, score {rc['separation_score']:.2f}): {rc['summary']}")
                key_md = key_md.rstrip() + "\n" + "\n".join(lines_k) + "\n"
        delta_paths = export_delta_multiaccess_bundle(cmat, out_dir / "delta")
        lucid_path = export_lucid_multiaccess_json(cmat, out_dir / "lucid_multiaccess.json")
        spec_exam = format_icn_specimens_examined(
            body.vouchers,
            verified_catalog_numbers=body.verified_catalog_numbers,
            redact_locality_details=body.redact_locality_details,
        )
        comp_tbl = build_comparative_diagnosis_table(body.focal_taxon, body.sister_taxa, cmat)
        ws_root = Path(getattr(request.app.state, "workspace_root", Path.cwd())).resolve()
        act_st = getattr(request.app.state, "active_study", None)
        st_dir = Path(str(act_st["study_dir"])) if isinstance(act_st, dict) and act_st.get("study_dir") else None
        t_info = build_concept_type_citation_for_export(
            db_path=_db_from_req(request), workspace_root=ws_root, concept_id=body.concept_id,
            focal_taxon=body.focal_taxon, vouchers=body.vouchers, redact_locality_details=body.redact_locality_details,
            include_verbatim_type_locality=body.include_verbatim_type_locality, study_dir=st_dir,
        )
        eff_type_cit = body.type_citation.strip() or t_info["type_citation"]
        treat = {
            "taxon_name": body.focal_taxon,
            "authorship": body.authorship,
            "taxon_status": body.taxon_status,
            "type_citation": eff_type_cit,
            "diagnosis": body.diagnosis,
            "description": body.description,
            "distribution": body.distribution,
            "specimens_examined": spec_exam,
            "key_markdown": key_md,
            "comparative_table": comp_tbl,
        }
        xml_p = export_taxpub_jats_xml(treat, out_dir / "protologue_taxpub.xml")
        tex_p = export_protologue_latex(treat, out_dir / "protologue.tex")
        docx_p = export_protologue_docx(treat, out_dir / "protologue.docx")
        return {
            "key_markdown": key_md,
            "ranked_morph_key_characters": ranked_chars,
            "specimens_examined": spec_exam,
            "type_citation": eff_type_cit,
            "type_locality_redacted": bool(t_info["type_locality_redacted"]),
            "has_primary_type": bool(t_info["has_primary_type"] or eff_type_cit),
            "delta_paths": delta_paths,
            "lucid_json_path": lucid_path,
            "taxpub_xml_path": xml_p,
            "latex_path": tex_p,
            "docx_path": docx_p,
        }
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.post("/publication/methods-and-iucn")
def api_methods_and_iucn(body: MethodsAndIucnRequest, request: Request) -> Dict[str, Any]:
    iucn = compute_iucn_criterion_b_metrics(body.vouchers)
    sens_taxa = [tx for tx, info in iucn.items() if bool(info.get("requires_locality_redaction"))]
    redacted = redact_public_voucher_coordinates(body.vouchers, sensitive_taxa=sens_taxa)
    gbif_payload = build_gbif_derived_dataset_payload(
        body.vouchers,
        title=body.dataset_title,
        description=body.dataset_description,
        source_url=body.source_url,
    )
    out_d = Path(body.output_dir) if body.output_dir else None
    methods = generate_dynamic_methods_and_bibtex(
        target_genus=body.target_genus,
        active_modalities=body.active_modalities,
        bauplan_id=body.bauplan_id,
        evolutionary_mode=body.evolutionary_mode,
        voucher_count=len(body.vouchers),
        exploratory_custom_threshold=body.exploratory_custom_threshold,
        custom_threshold_overrides=body.custom_threshold_overrides,
        formal_species_split_eligible=body.formal_species_split_eligible,
        include_iucn=bool(iucn),
        out_md_path=(out_d / "methods.md") if out_d else None,
        out_bib_path=(out_d / "references.bib") if out_d else None,
    )
    vault_meta = None
    eff_pass = resolve_vault_passphrase(request, body.vault_passphrase)
    if eff_pass and sens_taxa:
        vault_meta = encrypt_sensitive_localities_vault(
            body.vouchers,
            passphrase=eff_pass,
            sensitive_taxa=sens_taxa,
            out_vault_path=(out_d / "locality_vault.enc.json") if out_d else None,
        )
    return {
        "methods": methods,
        "gbif_derived_payload": gbif_payload,
        "iucn_metrics": iucn,
        "sensitive_taxa": sens_taxa,
        "public_vouchers_redacted": redacted,
        "vault_encrypted": vault_meta is not None,
    }


@router.post("/publication/rocrate")
def api_build_rocrate(body: RocrateBuildRequest, request: Request) -> Dict[str, Any]:
    return build_plantmatics_rocrate(
        body.output_bundle_path,
        study_title=body.study_title,
        run_id=body.run_id,
        target_genus=body.target_genus,
        bauplan_id=body.bauplan_id,
        evolutionary_mode=body.evolutionary_mode,
        author_name=body.author_name,
        author_orcid=body.author_orcid,
        gbif_derived_doi=body.gbif_derived_doi,
        exploratory_custom_threshold=body.exploratory_custom_threshold,
        vouchers=body.vouchers,
        artifact_files=body.artifact_files,
        methods_markdown=body.methods_markdown,
        bibtex_text=body.bibtex_text,
        public_reviewer_mode=body.public_reviewer_mode,
        vault_passphrase=resolve_vault_passphrase(request, body.vault_passphrase),
    )


@router.post("/reader/inspect")
def api_inspect_rocrate(body: RocrateInspectRequest) -> Dict[str, Any]:
    try:
        return inspect_plantmatics_rocrate(body.bundle_path)
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@router.get("/curation/followup-annotations")
def api_get_followup_annotations(request: Request, followup_dir: Optional[str] = None) -> Dict[str, Any]:
    """Load post-delimitation follow-up annotation queue, IUCN EOO/AOO summary, and RFC 7946 GeoJSON."""
    target_dir: Optional[Path] = Path(followup_dir).resolve() if followup_dir else None
    if target_dir is None:
        act = getattr(request.app.state, "active_study", None)
        base_root = Path(str(act["study_dir"])) if isinstance(act, dict) and act.get("study_dir") else Path(getattr(request.app.state, "workspace_root", Path.cwd())).resolve()
        runs_root = base_root / "runs"
        if runs_root.is_dir():
            cands = sorted(runs_root.rglob("followup_recruitment_manifest.json"), key=lambda p: p.stat().st_mtime, reverse=True)
            if cands:
                target_dir = cands[0].parent
    if target_dir is None or not target_dir.is_dir():
        return {"available": False, "followup_dir": None, "manifest": {}, "annotation_queue": [], "iucn_summary": [], "range_geojson": {"type": "FeatureCollection", "features": []}}

    def _read_csv(p: Path) -> List[Dict[str, Any]]:
        if not p.is_file() or p.stat().st_size <= 4:
            return []
        with p.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            return list(csv.DictReader(fh))

    man_p = target_dir / "followup_recruitment_manifest.json"
    geo_p = target_dir / "Delimited_Taxa_Range_Features.geojson"
    manifest = json.loads(man_p.read_text(encoding="utf-8")) if man_p.is_file() else {}
    geojson = json.loads(geo_p.read_text(encoding="utf-8")) if geo_p.is_file() else {"type": "FeatureCollection", "features": []}
    return {
        "available": True,
        "followup_dir": str(target_dir),
        "manifest": manifest,
        "annotation_queue": _read_csv(target_dir / "Delimited_Taxa_Annotation_Queue.csv"),
        "iucn_summary": _read_csv(target_dir / "Delimited_Taxa_Range_and_IUCN_Summary.csv"),
        "range_geojson": geojson,
    }
