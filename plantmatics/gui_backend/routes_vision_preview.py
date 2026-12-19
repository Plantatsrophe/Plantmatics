"""FastAPI router for Single-Sheet Live LeafMachine3 ONNX vision preview on Specimen Bench."""

from __future__ import annotations

import base64
import os
from pathlib import Path
from typing import Any, Dict

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import JSONResponse
from pydantic import AliasChoices, BaseModel, ConfigDict, Field

from plantmatics.gui_backend.single_sheet_vision import (
    MissingVisionModelsError,
    inspect_vision_models_ready,
    run_single_sheet_vision_preview,
)
from plantmatics.gui_backend.study_hydration import resolve_safe_study_media_path, resolve_study_dir

router = APIRouter(prefix="/api/v2/vision", tags=["vision_preview"])

_ALLOWED_IMAGE_EXTS = {".jpg", ".jpeg", ".png", ".tif", ".tiff", ".webp"}
_MAX_UPLOAD_BYTES = 45 * 1024 * 1024


class SingleSheetPreviewRequest(BaseModel):
    filename: str = Field(default="herbarium_sheet.jpg")
    image_base64: str = Field(default="")
    run_onnx: bool = Field(default=True)
    max_preview_dim: int = Field(default=2048, ge=320, le=3200)


class StudyVoucherVisionRequest(BaseModel):
    model_config = ConfigDict(populate_by_name=True)

    study_id: str
    catalogNumber: str = Field(validation_alias=AliasChoices("catalogNumber", "catalog_number"))
    max_preview_dim: int = Field(default=2048, ge=320, le=3200)


def _studies_root(request: Request) -> Path:
    from plantmatics.gui_backend.user_workspace_context import get_user_studies_root
    return get_user_studies_root(request)


@router.get("/models-ready")
def api_vision_models_ready() -> Dict[str, Any]:
    """Return LeafMachine3 ONNX readiness and active ExecutionProvider for live single-sheet preview."""
    return inspect_vision_models_ready()


@router.post("/preview-sheet")
def api_vision_preview_sheet(body: SingleSheetPreviewRequest) -> Any:
    """Run real LeafMachine3 ONNX models on a dropped herbarium sheet (blocks if core weights are missing)."""
    ext = Path(str(body.filename or "sheet.jpg")).suffix.lower()
    if ext and ext not in _ALLOWED_IMAGE_EXTS:
        raise HTTPException(
            status_code=422,
            detail=f"Unsupported herbarium image format '{ext}'. Allowed: .jpg, .png, .tif, .webp.",
        )
    raw_b64 = str(body.image_base64 or "").strip()
    if "," in raw_b64 and raw_b64.startswith("data:"):
        raw_b64 = raw_b64.split(",", 1)[1]
    if not raw_b64:
        raise HTTPException(status_code=422, detail="Missing image_base64 payload.")
    try:
        img_bytes = base64.b64decode(raw_b64, validate=False)
    except Exception as exc:
        raise HTTPException(status_code=422, detail=f"Invalid base64 image encoding: {exc}") from exc
    if len(img_bytes) == 0 or len(img_bytes) > _MAX_UPLOAD_BYTES:
        raise HTTPException(status_code=422, detail="Herbarium sheet image must be between 1 byte and 45 MB.")
    try:
        return run_single_sheet_vision_preview(
            img_bytes,
            filename=Path(body.filename or "sheet.jpg").name,
            run_onnx=body.run_onnx,
            max_preview_dim=body.max_preview_dim,
        )
    except MissingVisionModelsError as exc:
        return JSONResponse(
            status_code=428,
            content={
                "error_code": "PM-VISION-MODELS-REQUIRED",
                "detail": str(exc),
                "missing_models": exc.missing_models,
            },
        )
    except Exception as exc:
        raise HTTPException(status_code=422, detail=f"Could not decode or analyze herbarium sheet: {exc}") from exc


@router.post("/preview-study-voucher")
def api_vision_preview_study_voucher(body: StudyVoucherVisionRequest, request: Request) -> Any:
    """Run real LeafMachine3 ONNX vision directly on an active study voucher's staged herbarium scan."""
    root = _studies_root(request)
    try:
        study_dir = resolve_study_dir(root, body.study_id)
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    cand_rel = ""
    for ext in (".webp", ".jpg", ".jpeg", ".png", ".tif", ".tiff"):
        p = study_dir / "data" / "raw_vouchers" / f"{body.catalogNumber}{ext}"
        if p.is_file():
            cand_rel = p.relative_to(study_dir).as_posix()
            break
    if not cand_rel:
        raise HTTPException(status_code=404, detail=f"Raw voucher scan for '{body.catalogNumber}' not found in study '{body.study_id}'.")
    img_p = resolve_safe_study_media_path(study_dir, cand_rel)
    try:
        return run_single_sheet_vision_preview(
            img_p.read_bytes(),
            filename=img_p.name,
            run_onnx=True,
            max_preview_dim=body.max_preview_dim,
        )
    except MissingVisionModelsError as exc:
        return JSONResponse(
            status_code=428,
            content={
                "error_code": "PM-VISION-MODELS-REQUIRED",
                "detail": str(exc),
                "missing_models": exc.missing_models,
            },
        )
    except Exception as exc:
        raise HTTPException(status_code=422, detail=f"ONNX single-sheet preview failed: {exc}") from exc
