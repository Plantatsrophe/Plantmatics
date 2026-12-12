"""FastAPI endpoints for Universal Genetic Data Intake, Sample Mapping, & 21-Analysis Picker (`Plantmatics 2.0`)."""

from __future__ import annotations

import base64
import json
from pathlib import Path
import re
from typing import Any, Dict, List, Optional
import uuid

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.core.db.store.db import get_db_connection, upsert_cytological_records
from plantmatics.core.runtime.io_utils import atomic_write_text
from plantmatics.genomics.ingest.universal_cytology_engine import (
    infer_genus_base_x,
    parse_byo_cytology_csv,
)
from plantmatics.genomics.analysis.analysis_dispatcher import (
    compile_genomics_analysis_plan,
    write_genomics_plan,
)
from plantmatics.genomics.analysis.analysis_registry import (
    BUNDLED_BIO_TOOLCHAIN,
    GENETIC_ANALYSIS_CATALOG,
    GENETIC_ANALYSIS_GROUPS,
    GENETIC_ANALYSIS_PRESETS,
    detect_bundled_bio_toolchain,
)
from plantmatics.genomics.intake.canonical_bundle import inspect_genetic_inputs

router = APIRouter(prefix="/api/v2/genomics", tags=["genomics"])
_SAFE_FN = re.compile(r"[^A-Za-z0-9._-]+")


class UploadedGeneticFile(BaseModel):
    filename: str
    content_text: Optional[str] = None
    content_base64: Optional[str] = None


class GenomicsInspectRequest(BaseModel):
    paths: List[str] = Field(default_factory=list)
    upload_files: List[UploadedGeneticFile] = Field(default_factory=list)
    target_genus: str = ""
    compartment_overrides: Dict[str, str] = Field(default_factory=dict)
    sample_overrides: List[Dict[str, Any]] = Field(default_factory=list)
    preset_id: str = "auto_recommended"


class GenomicsSampleMapRequest(BaseModel):
    sample_overrides: List[Dict[str, Any]] = Field(default_factory=list)
    compartment_overrides: Optional[Dict[str, str]] = None
    target_genus: Optional[str] = None
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None


class GenomicsPlanRequest(BaseModel):
    preset_id: Optional[str] = None
    selected_analyses: Optional[List[str]] = None
    param_overrides: Dict[str, Dict[str, Any]] = Field(default_factory=dict)
    strict_reject_inapplicable: bool = False


class GenomicsDemoRequest(BaseModel):
    target_genus: str = "Packera"


class GenomicsCytologyConfigRequest(BaseModel):
    target_genus: str = ""
    target_family: str = ""
    explicit_base_x: Optional[int] = None
    holocentric: Optional[bool] = None
    cytology_csv_text: Optional[str] = None
    cytology_csv_path: Optional[str] = None
    sample_2n_counts: List[int] = Field(default_factory=list)


def _inbox_root(request: Request) -> Path:
    ws = Path(request.app.state.workspace_root)
    out = ws / "data" / ".genomics_inbox"
    out.mkdir(parents=True, exist_ok=True)
    return out


def _stage_uploads(request: Request, uploads: List[UploadedGeneticFile]) -> List[str]:
    if not uploads:
        return []
    sess_dir = _inbox_root(request) / f"upload_{uuid.uuid4().hex[:10]}"
    sess_dir.mkdir(parents=True, exist_ok=True)
    staged: List[str] = []
    for item in uploads:
        safe = _SAFE_FN.sub("_", Path(item.filename).name).strip("._") or "genetic_input.txt"
        dst = sess_dir / safe
        if item.content_base64:
            dst.write_bytes(base64.b64decode(item.content_base64))
        elif item.content_text is not None:
            atomic_write_text(dst, item.content_text)
        else:
            continue
        staged.append(str(dst))
    return staged


def _build_demo_multiformat_files(target_genus: str) -> List[UploadedGeneticFile]:
    g = re.sub(r"[^A-Za-z]", "", target_genus or "Packera") or "Packera"
    samps = [
        f"{g}_alpha_01", f"{g}_alpha_02", f"{g}_alpha_03",
        f"{g}_beta_01", f"{g}_beta_02", f"{g}_beta_03",
        f"{g}_hyb_01", "Outgroup_sp_01",
    ]
    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samps),
    ]
    for loc in range(1, 61):
        calls = []
        for idx in range(len(samps)):
            if idx < 3:
                gt, ad = ("0/0", "24,0") if loc % 5 != 0 else ("0/1", "12,12")
            elif idx < 6:
                gt, ad = ("1/1", "0,26") if loc % 4 != 0 else ("0/1", "11,13")
            elif idx == 6:
                gt, ad = ("0/1", "14,14")
            else:
                gt, ad = ("0/0", "22,0") if loc % 2 == 0 else ("1/1", "0,22")
            calls.append(f"{gt}:{ad}:26")
        vcf_lines.append(f"ctg{loc}\t{100 + loc}\tsnp_{loc}\tA\tG\t60\tPASS\t.\tGT:AD:DP\t" + "\t".join(calls))

    plastid_fa = "\n".join([
        f">{samps[0]}\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAAGCTGGTGTTAAAGATTAT",
        f">{samps[1]}\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAAGCTGGTGTTAAAGATTAT",
        f">{samps[2]}\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAAGCTGGTGTTAAAGATTAC",
        f">{samps[3]}\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAAGCTGGTGTTAAAGATTGG",
        f">{samps[4]}\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAAGCTGGTGTTAAAGATTGG",
        f">{samps[5]}\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAAGCTGGTGTTAAAGATTGT",
        f">{samps[6]}\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAAGCTGGTGTTAAAGATTGG",
        f">{samps[7]}\nATGTCACCACAAACAGAGACGAAAGCAAGTGTTGGATTCCAAGCTGGTGTGAAAGATTCC",
    ]) + "\n"

    cyto_csv = "\n".join([
        "genetic_sample_id,species_standardized,ploidy_level,2n,2c_pg",
        f"{samps[0]},{g} alpha,2,46,2.1",
        f"{samps[1]},{g} alpha,2,46,2.1",
        f"{samps[3]},{g} beta,4,92,4.2",
        f"{samps[4]},{g} beta,4,92,4.3",
        f"{samps[6]},{g} sp. nov.,4,92,4.1",
    ]) + "\n"

    meta_csv = "\n".join([
        "genetic_sample_id,species_standardized,role_in_run,decimalLatitude,decimalLongitude",
        f"{samps[0]},{g} alpha,ingroup,35.91,-79.05",
        f"{samps[1]},{g} alpha,ingroup,35.88,-79.12",
        f"{samps[2]},{g} alpha,ingroup,35.95,-79.01",
        f"{samps[3]},{g} beta,ingroup,34.62,-80.52",
        f"{samps[4]},{g} beta,ingroup,34.58,-80.49",
        f"{samps[5]},{g} beta,ingroup,34.67,-80.55",
        f"{samps[6]},{g} sp. nov.,putative_hybrid,35.20,-79.80",
        f"{samps[7]},Outgroup species,outgroup,36.10,-78.90",
    ]) + "\n"

    return [
        UploadedGeneticFile(filename=f"{g.lower()}_radseq_snps.vcf", content_text="\n".join(vcf_lines) + "\n"),
        UploadedGeneticFile(filename=f"{g.lower()}_plastid_rbcL.fasta", content_text=plastid_fa),
        UploadedGeneticFile(filename=f"{g.lower()}_cytology_flow.csv", content_text=cyto_csv),
        UploadedGeneticFile(filename=f"{g.lower()}_sample_metadata.csv", content_text=meta_csv),
    ]


@router.get("/analyses")
def api_genomics_analyses(request: Request) -> Dict[str, Any]:
    """Return full 21-analysis catalog, 6 presets, 8-binary toolchain status, and active session."""
    sess = getattr(request.app.state, "genomics_session", None)
    return {
        "groups": list(GENETIC_ANALYSIS_GROUPS),
        "catalog": [s.to_dict() for s in GENETIC_ANALYSIS_CATALOG],
        "presets": list(GENETIC_ANALYSIS_PRESETS),
        "bundled_bio_toolchain": list(BUNDLED_BIO_TOOLCHAIN),
        "toolchain": detect_bundled_bio_toolchain(),
        "active_session": sess,
    }


@router.post("/inspect")
def api_genomics_inspect(req: GenomicsInspectRequest, request: Request) -> Dict[str, Any]:
    """Sniff, parse, and merge arbitrary local paths or uploaded genetic files into one session."""
    staged = _stage_uploads(request, req.upload_files)
    all_paths = [p for p in req.paths if str(p).strip()] + staged
    if not all_paths:
        raise HTTPException(status_code=422, detail="Provide at least one genetic file path or uploaded file.")

    insp = inspect_genetic_inputs(
        all_paths,
        target_genus=req.target_genus,
        db_path=Path(request.app.state.db_path),
        compartment_overrides=req.compartment_overrides,
        sample_overrides=req.sample_overrides,
    )
    plan = compile_genomics_analysis_plan(insp["profile"], preset_id=req.preset_id)
    plan_path = write_genomics_plan(plan, _inbox_root(request) / "active_genomics_plan.json")
    sess = {
        "paths": all_paths,
        "target_genus": req.target_genus,
        "compartment_overrides": dict(req.compartment_overrides),
        "sample_overrides": list(req.sample_overrides),
        "profile": insp["profile"],
        "samples": insp["samples"],
        "plan": plan,
        "plan_path": str(plan_path),
    }
    request.app.state.genomics_session = sess
    return sess


@router.post("/demo-load")
def api_genomics_demo_load(req: GenomicsDemoRequest, request: Request) -> Dict[str, Any]:
    """Load an interactive multi-format example bundle (VCF + plastid FASTA + cytology + metadata)."""
    uploads = _build_demo_multiformat_files(req.target_genus)
    return api_genomics_inspect(
        GenomicsInspectRequest(upload_files=uploads, target_genus=req.target_genus, preset_id="auto_recommended"),
        request,
    )


@router.post("/sample-map")
def api_genomics_sample_map(req: GenomicsSampleMapRequest, request: Request) -> Dict[str, Any]:
    """Update sample-to-voucher links, outgroup/role tags, or compartments and recompute compatibility."""
    sess = getattr(request.app.state, "genomics_session", None)
    if not sess or not sess.get("paths"):
        raise HTTPException(status_code=400, detail="Inspect genetic files first before editing the Sample Map.")
    comp_ov = req.compartment_overrides if req.compartment_overrides is not None else sess.get("compartment_overrides", {})
    genus = req.target_genus if req.target_genus is not None else sess.get("target_genus", "")
    insp = inspect_genetic_inputs(
        sess["paths"],
        target_genus=genus,
        db_path=Path(request.app.state.db_path),
        compartment_overrides=comp_ov,
        sample_overrides=req.sample_overrides,
    )
    plan = compile_genomics_analysis_plan(
        insp["profile"],
        selected_analyses=req.selected_analyses,
        preset_id=(req.preset_id or sess.get("plan", {}).get("preset_id") or "auto_recommended"),
    )
    plan_path = write_genomics_plan(plan, _inbox_root(request) / "active_genomics_plan.json")
    sess.update({
        "target_genus": genus,
        "compartment_overrides": dict(comp_ov),
        "sample_overrides": list(req.sample_overrides),
        "profile": insp["profile"],
        "samples": insp["samples"],
        "plan": plan,
        "plan_path": str(plan_path),
    })
    request.app.state.genomics_session = sess
    return sess


@router.post("/plan")
def api_genomics_plan(req: GenomicsPlanRequest, request: Request) -> Dict[str, Any]:
    """Validate and save user-selected genetic analyses and parameter overrides for Step 06."""
    sess = getattr(request.app.state, "genomics_session", None)
    if not sess or not sess.get("profile"):
        raise HTTPException(status_code=400, detail="Inspect genetic files first before saving an analysis plan.")
    try:
        plan = compile_genomics_analysis_plan(
            sess["profile"],
            selected_analyses=req.selected_analyses,
            preset_id=req.preset_id,
            param_overrides=req.param_overrides,
            strict_reject_inapplicable=req.strict_reject_inapplicable,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    plan_path = write_genomics_plan(plan, _inbox_root(request) / "active_genomics_plan.json")
    sess["plan"] = plan
    sess["plan_path"] = str(plan_path)
    request.app.state.genomics_session = sess
    return {"plan": plan, "plan_path": str(plan_path), "profile": sess["profile"]}


@router.post("/cytology")
def api_genomics_cytology_config(req: GenomicsCytologyConfigRequest, request: Request) -> Dict[str, Any]:
    """Configure dynamic base-x / holocentric cytology overrides and ingest BYO Cytology/Flow-Cytometry CSV."""
    if req.cytology_csv_text and req.cytology_csv_text.strip():
        parsed = parse_byo_cytology_csv(
            req.cytology_csv_text, is_raw_text=True, target_genus=req.target_genus,
            target_family=req.target_family, explicit_base_x=req.explicit_base_x, holocentric=req.holocentric,
        )
    elif req.cytology_csv_path and Path(req.cytology_csv_path).is_file():
        parsed = parse_byo_cytology_csv(
            Path(req.cytology_csv_path), is_raw_text=False, target_genus=req.target_genus,
            target_family=req.target_family, explicit_base_x=req.explicit_base_x, holocentric=req.holocentric,
        )
    else:
        inf = infer_genus_base_x(
            req.sample_2n_counts, target_genus=req.target_genus, target_family=req.target_family,
            explicit_base_x=req.explicit_base_x, holocentric=req.holocentric,
        )
        parsed = {"inference": inf, "n_records": 0, "n_taxa": 0, "records": []}

    persisted_n = 0
    if parsed["records"] and getattr(request.app.state, "db_path", None):
        conn = get_db_connection(db_path=Path(request.app.state.db_path), init_schema=True)
        try:
            persisted_n = int(upsert_cytological_records(conn, parsed["records"], demo=False))
        finally:
            conn.close()

    cyto_state = {
        "target_genus": req.target_genus,
        "target_family": req.target_family,
        "explicit_base_x": req.explicit_base_x,
        "holocentric_override": req.holocentric,
        "inference": parsed["inference"],
        "n_records": parsed["n_records"],
        "n_taxa": parsed["n_taxa"],
        "persisted_db_rows": persisted_n,
        "sample_records": parsed["records"][:12],
    }
    request.app.state.cytology_config = cyto_state
    sess = getattr(request.app.state, "genomics_session", None)
    if isinstance(sess, dict):
        sess["cytology_config"] = cyto_state
    return cyto_state
