"""FastAPI endpoints for ICN-compliant GUI type specimen designation."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, Request
from pydantic import BaseModel, Field

from plantmatics.gui_backend.type_designation_service import (
    list_typification_concepts,
    revoke_designation_safe,
    save_designation_and_refresh,
    score_type_candidates,
)

router = APIRouter(prefix="/api/v2/curation")


class SecondaryTypeItem(BaseModel):
    catalogNumber: str
    institutionCode: str = ""
    plant_individual_id: int = 0


class SaveTypeDesignationRequest(BaseModel):
    concept_id: str
    target_taxon_label: str = ""
    source_stage: str = "Phase_C2_Novel"
    parent_species: str = ""
    is_published_name: Optional[bool] = None
    effectively_published: bool = False
    working_taxon_name: str = ""
    proposed_authorship: str = ""
    type_status: str = "Holotype"
    catalogNumber: str
    plant_individual_id: int = 0
    ramet_confirmed: bool = False
    institutionCode: str = ""
    interprets_type_catalog: str = ""
    isotypes: List[SecondaryTypeItem] = Field(default_factory=list)
    paratypes: List[SecondaryTypeItem] = Field(default_factory=list)
    curator_name: str = "Curator"
    curator_orcid: Optional[str] = None
    rationale: str = ""
    demote_previous_primary_to_paratype: bool = True
    followup_dir: Optional[str] = None
    refresh_maps_async: bool = True


def _study_context(request: Request) -> tuple[Path, Path, Optional[Path], str]:
    db_p = Path(request.app.state.db_path)
    ws_p = Path(getattr(request.app.state, "workspace_root", Path.cwd())).resolve()
    act = getattr(request.app.state, "active_study", None)
    st_dir = Path(str(act["study_dir"])) if isinstance(act, dict) and act.get("study_dir") else None
    hdr = str(act.get("herbarium_header") or "").strip() if isinstance(act, dict) else ""
    return db_p, ws_p, st_dir, hdr


@router.get("/type-designations")
def api_list_type_designations(request: Request, followup_dir: Optional[str] = None) -> Dict[str, Any]:
    db_p, ws_p, st_dir, _ = _study_context(request)
    return list_typification_concepts(db_path=db_p, workspace_root=ws_p, followup_dir=followup_dir, study_dir=st_dir)


@router.get("/type-candidates")
def api_get_type_candidates(
    request: Request,
    concept_id: str,
    followup_dir: Optional[str] = None,
    include_all_study_vouchers: bool = False,
    q: str = "",
) -> Dict[str, Any]:
    db_p, ws_p, st_dir, _ = _study_context(request)
    return score_type_candidates(
        db_path=db_p,
        workspace_root=ws_p,
        concept_id=concept_id,
        followup_dir=followup_dir,
        study_dir=st_dir,
        include_all_study_vouchers=include_all_study_vouchers,
        search_query=q,
    )


@router.post("/type-designations")
def api_save_type_designation(body: SaveTypeDesignationRequest, request: Request) -> Dict[str, Any]:
    db_p, ws_p, st_dir, hdr = _study_context(request)
    payload = body.model_dump()
    return save_designation_and_refresh(
        db_path=db_p,
        workspace_root=ws_p,
        payload=payload,
        followup_dir=body.followup_dir,
        study_dir=st_dir,
        herbarium_header=hdr,
        refresh_maps_async=body.refresh_maps_async,
    )


@router.delete("/type-designations/{designation_id}")
def api_revoke_type_designation(
    designation_id: int,
    request: Request,
    curator_name: str = "Curator",
    curator_orcid: Optional[str] = None,
    rationale: str = "",
    followup_dir: Optional[str] = None,
) -> Dict[str, Any]:
    db_p, ws_p, st_dir, hdr = _study_context(request)
    return revoke_designation_safe(
        db_p, designation_id, curator_name=curator_name, curator_orcid=curator_orcid, rationale=rationale,
        workspace_root=ws_p, followup_dir=followup_dir, study_dir=st_dir, herbarium_header=hdr,
    )
