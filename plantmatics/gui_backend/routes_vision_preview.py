"""FastAPI router for Single-Sheet Drop & Run Vision live ONNX preview on Specimen Bench."""

from __future__ import annotations

import base64
from pathlib import Path
from typing import Any, Dict

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from plantmatics.gui_backend.single_sheet_vision import (
    inspect_vision_models_ready,
    run_single_sheet_vision_preview,
)

router = APIRouter(prefix="/api/v2/vision", tags=["vision_preview"])

_ALLOWED_IMAGE_EXTS = {".jpg", ".jpeg", ".png", ".tif", ".tiff", ".webp"}
_MAX_UPLOAD_BYTES = 45 * 1024 * 1024  # 45 MB high-res herbarium sheet cap


class SingleSheetPreviewRequest(BaseModel):
    filename: str = Field(default="herbarium_sheet.jpg")
    image_base64: str = Field(default="")
    run_onnx: bool = Field(default=True)
    max_preview_dim: int = Field(default=1600, ge=320, le=3200)


@router.get("/models-ready")
def api_vision_models_ready() -> Dict[str, Any]:
    """Return LeafMachine3 ONNX readiness and active ExecutionProvider for live single-sheet preview."""
    return inspect_vision_models_ready()


@router.post("/preview-sheet")
def api_vision_preview_sheet(body: SingleSheetPreviewRequest) -> Dict[str, Any]:
    """Run LeafMachine3 ONNX models (or fallback) on a dropped herbarium sheet image."""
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
    except Exception as exc:
        raise HTTPException(status_code=422, detail=f"Could not decode or analyze herbarium sheet: {exc}") from exc
