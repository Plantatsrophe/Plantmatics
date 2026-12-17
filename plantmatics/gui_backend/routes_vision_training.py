"""FastAPI router for the Guided 5-Step Two-Tier Vision Model Training Studio."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional
import uuid

from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from plantmatics.gui_backend.sidecar_plugin_service import build_pmplugin_bundle
from plantmatics.gui_backend.vision_training_helpers import (
    resolve_study_voucher_image_path,
    seed_starter_annotations_from_step02,
)
from plantmatics.vision.training.vision_dataset_exporter import (
    export_tier2_training_bundle,
    import_external_onnx_sidecar,
    register_trained_sidecar_in_study,
)
from plantmatics.vision.training.vision_training_engine import (
    compute_label_balance_audit,
    rank_active_learning_queue,
    train_tier1_sidecar_model,
)
from plantmatics.vision.training.vision_training_templates import (
    build_custom_trait_schema_spec,
    list_vision_training_templates,
)

router = APIRouter(prefix="/api/v2/vision-training")


class CreateTrainingSessionRequest(BaseModel):
    template_id: str
    trait_name: str
    organ_target: str = "target_organ"
    bauplan_id: str = "herb_rosette_cauline"
    class_labels: List[str] = Field(default_factory=list)
    ordinal_anchors: List[Dict[str, Any]] = Field(default_factory=list)
    unit: Optional[str] = None
    landmark_names: List[str] = Field(default_factory=list)
    candidate_vouchers: List[Dict[str, Any]] = Field(default_factory=list)


class UpsertAnnotationRequest(BaseModel):
    annotation_id: Optional[str] = None
    catalogNumber: str
    species: str = "Unknown"
    institutionCode: str = "LOCAL"
    recordedBy: str = ""
    recordNumber: str = ""
    pixels_per_mm: Optional[float] = None
    image_path: str = ""
    is_hard_negative: bool = False
    hard_negative_kind: Optional[str] = None
    label: Optional[str] = None
    ordinal_score: Optional[int] = None
    value: Optional[float] = None
    boxes: List[Dict[str, Any]] = Field(default_factory=list)
    keypoints: List[Dict[str, Any]] = Field(default_factory=list)


class RunTrainingRequest(BaseModel):
    leave_one_herbarium_out: bool = False
    n_splits: int = 5
    author_name: str = "Curator"
    author_orcid: Optional[str] = None


class Tier2ExportRequest(BaseModel):
    output_dir: Optional[str] = None
    export_format: str = "yolo_coco"
    include_slurm_script: bool = True
    gpu_partition: str = "gpu"
    epochs: int = 80


class ImportOnnxRequest(BaseModel):
    onnx_path: str


class PackageAndActivateRequest(BaseModel):
    output_plugin_path: Optional[str] = None
    plugin_id: Optional[str] = None
    display_name: Optional[str] = None
    author_name: str = "Curator"
    author_orcid: Optional[str] = None
    study_dir: Optional[str] = None


def _session_store(request: Request) -> Dict[str, Dict[str, Any]]:
    store = getattr(request.app.state, "vision_training_sessions", None)
    if not isinstance(store, dict):
        store = {}
        request.app.state.vision_training_sessions = store
    return store


def _get_session_or_404(request: Request, session_id: str) -> Dict[str, Any]:
    sess = _session_store(request).get(session_id)
    if sess is None:
        raise HTTPException(status_code=404, detail=f"Vision training session '{session_id}' not found.")
    return sess


def _session_snapshot(sess: Dict[str, Any]) -> Dict[str, Any]:
    schema = sess["trait_schema"]
    anns = sess["annotations"]
    return {
        "session_id": sess["session_id"],
        "trait_schema": schema,
        "annotations": anns,
        "label_balance": compute_label_balance_audit(anns, schema),
        "active_learning_queue": rank_active_learning_queue(sess.get("candidate_vouchers") or [], anns, schema)[:12],
        "imported_onnx": sess.get("imported_onnx"),
        "last_training": sess.get("last_training"),
        "last_tier2_export": sess.get("last_tier2_export"),
        "last_package": sess.get("last_package"),
    }


@router.get("/templates")
def api_vision_training_templates(bauplan_id: Optional[str] = None) -> Dict[str, Any]:
    return list_vision_training_templates(bauplan_id=bauplan_id)


@router.post("/sessions")
def api_create_training_session(body: CreateTrainingSessionRequest, request: Request) -> Dict[str, Any]:
    try:
        schema = build_custom_trait_schema_spec(
            template_id=body.template_id,
            trait_name=body.trait_name,
            organ_target=body.organ_target,
            bauplan_id=body.bauplan_id,
            class_labels=body.class_labels or None,
            ordinal_anchors=body.ordinal_anchors or None,
            unit=body.unit,
            landmark_names=body.landmark_names or None,
        )
    except (ValueError, KeyError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    sid = f"vtrain_{uuid.uuid4().hex[:10]}"
    sess: Dict[str, Any] = {
        "session_id": sid,
        "trait_schema": schema,
        "candidate_vouchers": list(body.candidate_vouchers),
        "annotations": [],
        "imported_onnx": None,
        "last_training": None,
        "last_tier2_export": None,
        "last_package": None,
    }
    _session_store(request)[sid] = sess
    return _session_snapshot(sess)


@router.get("/sessions/{session_id}")
def api_get_training_session(session_id: str, request: Request) -> Dict[str, Any]:
    return _session_snapshot(_get_session_or_404(request, session_id))


@router.post("/sessions/{session_id}/annotations")
def api_upsert_training_annotation(session_id: str, body: UpsertAnnotationRequest, request: Request) -> Dict[str, Any]:
    sess = _get_session_or_404(request, session_id)
    rec = body.model_dump()
    if not str(rec.get("image_path") or "").strip():
        act = getattr(request.app.state, "active_study", None)
        st_dir = Path(str(act["study_dir"])) if isinstance(act, dict) and act.get("study_dir") else None
        db_raw = getattr(request.app.state, "db_path", None)
        db_p = Path(str(db_raw)) if db_raw else None
        resolved_img = resolve_study_voucher_image_path(db_p, st_dir, body.catalogNumber)
        if resolved_img:
            rec["image_path"] = resolved_img
    ann_id = str(rec.get("annotation_id") or f"ann_{uuid.uuid4().hex[:8]}")
    rec["annotation_id"] = ann_id
    anns: List[Dict[str, Any]] = sess["annotations"]
    replaced = False
    for idx, cur in enumerate(anns):
        if cur.get("annotation_id") == ann_id or (
            not body.annotation_id and cur.get("catalogNumber") == body.catalogNumber and bool(cur.get("is_hard_negative")) == bool(body.is_hard_negative)
        ):
            anns[idx] = rec
            replaced = True
            break
    if not replaced:
        anns.append(rec)
    return _session_snapshot(sess)


@router.post("/sessions/{session_id}/seed-starter")
def api_seed_starter_annotations(session_id: str, request: Request) -> Dict[str, Any]:
    """Hydrate starter annotations strictly from real Step 02 organ detections in the active study."""
    sess = _get_session_or_404(request, session_id)
    act = getattr(request.app.state, "active_study", None)
    st_dir = Path(str(act["study_dir"])) if isinstance(act, dict) and act.get("study_dir") else None
    db_raw = getattr(request.app.state, "db_path", None)
    db_p = Path(str(db_raw)) if db_raw else None
    sess["annotations"] = seed_starter_annotations_from_step02(
        schema=sess["trait_schema"],
        db_path=db_p,
        study_dir=st_dir,
    )
    return _session_snapshot(sess)


@router.post("/sessions/{session_id}/train")
def api_run_tier1_training(session_id: str, body: RunTrainingRequest, request: Request) -> Dict[str, Any]:
    sess = _get_session_or_404(request, session_id)
    try:
        res = train_tier1_sidecar_model(
            sess["annotations"],
            sess["trait_schema"],
            leave_one_herbarium_out=body.leave_one_herbarium_out,
            n_splits=body.n_splits,
            author_name=body.author_name,
            author_orcid=body.author_orcid,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    sess["last_training"] = res
    return {"training_result": res, "session": _session_snapshot(sess)}


@router.post("/sessions/{session_id}/export-tier2")
def api_export_tier2_bundle(session_id: str, body: Tier2ExportRequest, request: Request) -> Dict[str, Any]:
    sess = _get_session_or_404(request, session_id)
    ws_root = Path(request.app.state.workspace_root)
    slug = str(sess["trait_schema"]["column_slug"])
    out_dir = Path(body.output_dir) if body.output_dir else (ws_root / "exports" / "tier2_vision_datasets" / f"{slug}_{session_id}")
    try:
        res = export_tier2_training_bundle(
            sess,
            out_dir,
            export_format=body.export_format,
            include_slurm_script=body.include_slurm_script,
            gpu_partition=body.gpu_partition,
            epochs=body.epochs,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    sess["last_tier2_export"] = res
    return res


@router.post("/sessions/{session_id}/import-onnx")
def api_import_onnx_sidecar(session_id: str, body: ImportOnnxRequest, request: Request) -> Dict[str, Any]:
    sess = _get_session_or_404(request, session_id)
    ws_root = Path(request.app.state.workspace_root)
    dest_dir = ws_root / "models" / "custom_sidecars"
    try:
        res = import_external_onnx_sidecar(
            body.onnx_path,
            dest_dir=dest_dir,
            trait_slug=str(sess["trait_schema"]["column_slug"]),
        )
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    sess["imported_onnx"] = res
    return res


@router.post("/sessions/{session_id}/package-and-activate")
def api_package_and_activate(session_id: str, body: PackageAndActivateRequest, request: Request) -> Dict[str, Any]:
    sess = _get_session_or_404(request, session_id)
    last_tr = sess.get("last_training")
    if not isinstance(last_tr, dict) or not last_tr.get("scorecard"):
        raise HTTPException(status_code=422, detail="Run Tier 1 training & 4-Gate validation before packaging.")
    schema = sess["trait_schema"]
    slug = str(schema["column_slug"])
    plugin_id = str(body.plugin_id or f"{slug}_{schema['bauplan_id']}_v1").strip()
    display_name = str(body.display_name or f"{schema['trait_name']} Sidecar").strip()

    act_study = getattr(request.app.state, "active_study", None)
    eff_study_dir = Path(body.study_dir) if body.study_dir else (
        Path(str(act_study["study_dir"])) if isinstance(act_study, dict) and act_study.get("study_dir")
        else Path(request.app.state.workspace_root) / "exports" / "custom_sidecars"
    )
    out_path = Path(body.output_plugin_path) if body.output_plugin_path else (eff_study_dir / "exports" / f"{plugin_id}.pmplugin")
    onnx_p = (sess.get("imported_onnx") or {}).get("onnx_path")
    try:
        pkg = build_pmplugin_bundle(
            out_path,
            plugin_id=plugin_id,
            display_name=display_name,
            bauplan_id=str(schema["bauplan_id"]),
            organ_target=str(schema["organ_target"]),
            author_name=body.author_name,
            author_orcid=body.author_orcid,
            audit_scorecard=last_tr["scorecard"],
            onnx_weights_path=onnx_p,
            botanical_model_card=last_tr.get("botanical_model_card"),
            custom_trait_schema=schema,
        )
    except (ValueError, KeyError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc

    reg = register_trained_sidecar_in_study(
        eff_study_dir,
        plugin_id=plugin_id,
        plugin_path=pkg["plugin_path"],
        trait_schema=schema,
        model_card=last_tr.get("botanical_model_card") or {},
    )
    combined = {**pkg, "study_registration": reg, "botanical_model_card": last_tr.get("botanical_model_card")}
    sess["last_package"] = combined
    return combined
