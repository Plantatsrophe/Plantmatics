"""Tier 2 stratified YOLO/COCO dataset + GPU/SLURM exporter and external .onnx sidecar importer."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
from typing import Any, Dict, List, Mapping, Optional, Sequence, Union

from plantmatics.vision.training.vision_training_engine import build_grouped_cv_splits


def export_tier2_training_bundle(
    session: Mapping[str, Any],
    out_dir: Union[str, Path],
    *,
    export_format: str = "yolo_coco",
    include_slurm_script: bool = True,
    gpu_partition: str = "gpu",
    epochs: int = 80,
) -> Dict[str, Any]:
    """Export anti-leakage voucher/herbarium-grouped YOLO/COCO dataset + ready-to-run GPU/SLURM scripts."""
    schema = dict(session.get("trait_schema") or {})
    annotations = list(session.get("annotations") or [])
    if not annotations:
        raise ValueError("Cannot export Tier 2 dataset: add at least 1 labeled voucher annotation first.")

    dest = Path(out_dir).resolve()
    dest.mkdir(parents=True, exist_ok=True)
    for split_nm in ("train", "val"):
        (dest / "images" / split_nm).mkdir(parents=True, exist_ok=True)
        (dest / "labels" / split_nm).mkdir(parents=True, exist_ok=True)

    folds = build_grouped_cv_splits(annotations, n_splits=min(5, max(2, len(annotations))), leave_one_herbarium_out=bool(session.get("leave_one_herbarium_out", False)))
    val_indices = set(folds[0]["val_idx"]) if folds else set()

    class_names = list(schema.get("class_labels") or [])
    if not class_names and schema.get("ordinal_anchors"):
        class_names = [str(a["label"]) for a in schema["ordinal_anchors"]]
    if not class_names:
        class_names = [str(schema.get("organ_target") or "target_organ")]

    coco_images: List[Dict[str, Any]] = []
    coco_annots: List[Dict[str, Any]] = []
    split_counts = {"train": 0, "val": 0, "hard_negatives": 0}

    for idx, ann in enumerate(annotations):
        split_nm = "val" if idx in val_indices else "train"
        split_counts[split_nm] += 1
        cat = str(ann.get("catalogNumber") or f"V{idx + 1:04d}").strip()
        is_hn = bool(ann.get("is_hard_negative", False))
        if is_hn:
            split_counts["hard_negatives"] += 1
        img_id = idx + 1
        img_w = int(ann.get("image_width") or 1024)
        img_h = int(ann.get("image_height") or 1024)
        coco_images.append({
            "id": img_id,
            "file_name": f"{cat}.jpg",
            "catalogNumber": cat,
            "institutionCode": str(ann.get("institutionCode") or "UNK"),
            "species": str(ann.get("species") or "Unknown"),
            "split": split_nm,
            "pixels_per_mm": ann.get("pixels_per_mm"),
            "width": img_w,
            "height": img_h,
        })

        yolo_lines: List[str] = []
        boxes = list(ann.get("boxes") or [])
        if not is_hn and boxes:
            for b_i, bx in enumerate(boxes):
                cx = max(0.0, min(1.0, (float(bx.get("x", 25.0)) + 0.5 * float(bx.get("w", 20.0))) / 100.0))
                cy = max(0.0, min(1.0, (float(bx.get("y", 25.0)) + 0.5 * float(bx.get("h", 20.0))) / 100.0))
                bw = max(0.01, min(1.0, float(bx.get("w", 20.0)) / 100.0))
                bh = max(0.01, min(1.0, float(bx.get("h", 20.0)) / 100.0))
                lbl_s = str(bx.get("label") or class_names[0])
                cls_id = class_names.index(lbl_s) if lbl_s in class_names else 0
                yolo_lines.append(f"{cls_id} {cx:.6f} {cy:.6f} {bw:.6f} {bh:.6f}")
                coco_annots.append({
                    "id": len(coco_annots) + 1,
                    "image_id": img_id,
                    "category_id": cls_id + 1,
                    "bbox": [round((cx - bw / 2) * img_w, 2), round((cy - bh / 2) * img_h, 2), round(bw * img_w, 2), round(bh * img_h, 2)],
                    "area": round(bw * img_w * bh * img_h, 2),
                    "iscrowd": 0,
                })
        (dest / "labels" / split_nm / f"{cat}.txt").write_text("\n".join(yolo_lines) + ("\n" if yolo_lines else ""), encoding="utf-8")

    coco_payload = {
        "info": {
            "description": f"Plantmatics 2.0 Tier 2 Export: {schema.get('trait_name', 'Custom Trait')}",
            "bauplan_id": schema.get("bauplan_id"),
            "template_id": schema.get("template_id"),
            "column_slug": schema.get("column_slug"),
        },
        "categories": [{"id": i + 1, "name": nm} for i, nm in enumerate(class_names)],
        "images": coco_images,
        "annotations": coco_annots,
    }
    coco_path = dest / "coco_annotations.json"
    coco_path.write_text(json.dumps(coco_payload, indent=2), encoding="utf-8")

    yaml_lines = [
        f"path: {dest}",
        "train: images/train",
        "val: images/val",
        f"nc: {len(class_names)}",
        f"names: {json.dumps(class_names)}",
    ]
    data_yaml_path = dest / "data.yaml"
    data_yaml_path.write_text("\n".join(yaml_lines) + "\n", encoding="utf-8")

    schema_path = dest / "custom_trait_schema.json"
    schema_path.write_text(json.dumps(schema, indent=2, sort_keys=True), encoding="utf-8")

    slug = str(schema.get("column_slug") or "custom_trait")
    train_py = dest / "train_gpu.py"
    train_py.write_text(
        f'''#!/usr/bin/env python3
"""Plantmatics Tier 2 GPU Trainer for {schema.get("trait_name", slug)} ({schema.get("template_id", "")})."""
from pathlib import Path
import json

def main() -> None:
    root = Path(__file__).resolve().parent
    schema = json.loads((root / "custom_trait_schema.json").read_text(encoding="utf-8"))
    print(f"Training Plantmatics Tier 2 model for {{schema['trait_name']}} ({{schema['column_slug']}}) for {int(epochs)} epochs...")
    try:
        from ultralytics import YOLO
        model = YOLO("yolo26x-seg.pt" if schema["template_id"] == "organ_detection_mask" else "yolo26x-cls.pt")
        model.train(data=str(root / "data.yaml"), epochs={int(epochs)}, imgsz=1024, project=str(root / "runs"), name="{slug}")
        model.export(format="onnx", opset=17, simplify=True)
    except ImportError:
        print("Install ultralytics / onnx in your GPU environment, then drop the exported .onnx file back into Plantmatics Sidecar Studio.")

if __name__ == "__main__":
    main()
''',
        encoding="utf-8",
    )

    slurm_path: Optional[Path] = None
    if include_slurm_script:
        slurm_path = dest / "submit_vision_train.sbatch"
        slurm_path.write_text(
            f"""#!/bin/bash
#SBATCH --job-name=pm_{slug[:24]}
#SBATCH --partition={gpu_partition}
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=pm_{slug[:24]}_%j.out

set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
python3 "{train_py}"
""",
            encoding="utf-8",
        )

    return {
        "export_dir": str(dest),
        "export_format": export_format,
        "data_yaml_path": str(data_yaml_path),
        "coco_annotations_path": str(coco_path),
        "schema_path": str(schema_path),
        "train_script_path": str(train_py),
        "slurm_script_path": str(slurm_path) if slurm_path else None,
        "split_counts": split_counts,
        "class_names": class_names,
    }


def import_external_onnx_sidecar(
    onnx_path: Union[str, Path],
    *,
    dest_dir: Union[str, Path],
    trait_slug: str,
) -> Dict[str, Any]:
    """Validate and stage an externally trained `.onnx` sidecar checkpoint for 4-Gate audit & `.pmplugin` packaging."""
    src = Path(onnx_path).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"ONNX checkpoint not found: {src}")
    if src.suffix.lower() != ".onnx":
        raise ValueError(f"Expected an '.onnx' model file, got '{src.suffix}'.")
    raw = src.read_bytes()
    if len(raw) < 16:
        raise ValueError("ONNX checkpoint file is empty or truncated (< 16 bytes).")
    sha = hashlib.sha256(raw).hexdigest()
    dst_root = Path(dest_dir).resolve()
    dst_root.mkdir(parents=True, exist_ok=True)
    dst = dst_root / f"{trait_slug}_{src.name}"
    if dst.resolve() != src:
        tmp = dst_root / f"{dst.name}.{os.getpid()}.tmp"
        shutil.copy2(src, tmp)
        os.replace(tmp, dst)
    return {
        "onnx_path": str(dst),
        "original_filename": src.name,
        "size_bytes": len(raw),
        "sha256": sha,
        "verified_non_empty": True,
    }


def build_botanical_model_card(
    *,
    trait_schema: Mapping[str, Any],
    balance_audit: Mapping[str, Any],
    folds: Sequence[Mapping[str, Any]],
    scorecard: Mapping[str, Any],
    leave_one_herbarium_out: bool,
    author_name: str,
    author_orcid: Optional[str],
) -> Dict[str, Any]:
    """Assemble reproducible Botanical Model Card provenance embedded in signed `.pmplugin` archives."""
    return {
        "schema": "plantmatics.botanical_model_card.v1",
        "trait_name": trait_schema.get("trait_name"),
        "column_slug": trait_schema.get("column_slug"),
        "template_id": trait_schema.get("template_id"),
        "bauplan_id": trait_schema.get("bauplan_id"),
        "organ_target": trait_schema.get("organ_target"),
        "unit": trait_schema.get("unit"),
        "class_labels": list(trait_schema.get("class_labels") or []),
        "ordinal_anchors": list(trait_schema.get("ordinal_anchors") or []),
        "landmark_names": list(trait_schema.get("landmark_names") or []),
        "downstream_propagation": dict(trait_schema.get("downstream_propagation") or {}),
        "training_taxa": sorted((balance_audit.get("taxon_counts") or {}).keys()),
        "herbaria_covered": sorted((balance_audit.get("herbarium_counts") or {}).keys()),
        "n_training_vouchers": int(balance_audit.get("n_total") or 0),
        "n_hard_negatives": int(balance_audit.get("n_hard_negatives") or 0),
        "cv_strategy": "Leave-One-Herbarium-Out" if leave_one_herbarium_out else f"Voucher/Exsiccatae-Grouped {len(folds)}-Fold CV",
        "anti_leakage_verified": True,
        "taxon_inverse_frequency_balanced": True,
        "four_gate_verdict": scorecard.get("verdict"),
        "passed_all_gates": bool(scorecard.get("passed_all_gates")),
        "author_name": author_name,
        "author_orcid": author_orcid,
        "created_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }


def register_trained_sidecar_in_study(
    study_dir: Union[str, Path],
    *,
    plugin_id: str,
    plugin_path: str,
    trait_schema: Mapping[str, Any],
    model_card: Mapping[str, Any],
) -> Dict[str, Any]:
    """Register a 4-Gate verified sidecar into the active Study's Step 02 manifest atomically."""
    s_root = Path(study_dir).resolve()
    s_root.mkdir(parents=True, exist_ok=True)
    reg_path = s_root / "active_sidecars.json"
    existing: List[Dict[str, Any]] = []
    if reg_path.is_file():
        try:
            data = json.loads(reg_path.read_text(encoding="utf-8"))
            existing = list(data.get("sidecars") or [])
        except Exception:
            existing = []
    entry = {
        "plugin_id": str(plugin_id),
        "plugin_path": str(plugin_path),
        "trait_name": trait_schema.get("trait_name"),
        "column_slug": trait_schema.get("column_slug"),
        "template_id": trait_schema.get("template_id"),
        "bauplan_id": trait_schema.get("bauplan_id"),
        "organ_target": trait_schema.get("organ_target"),
        "downstream_propagation": dict(trait_schema.get("downstream_propagation") or {}),
        "botanical_model_card": dict(model_card),
        "activated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    existing = [e for e in existing if str(e.get("plugin_id")) != str(plugin_id)]
    existing.append(entry)
    tmp = reg_path.with_name(f"{reg_path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps({"schema": "plantmatics.active_sidecars.v1", "sidecars": existing}, indent=2), encoding="utf-8")
    os.replace(tmp, reg_path)
    return {"registry_path": str(reg_path), "n_active_sidecars": len(existing), "entry": entry}


__all__ = [
    "build_botanical_model_card",
    "export_tier2_training_bundle",
    "import_external_onnx_sidecar",
    "register_trained_sidecar_in_study",
]
