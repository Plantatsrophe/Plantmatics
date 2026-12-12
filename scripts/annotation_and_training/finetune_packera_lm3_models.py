#!/usr/bin/env python3
"""
Fine-tune LeafMachine3 YOLO26x plant_detector, leaf_segmenter, and landmark_detector
starting from pinned Hugging Face PyTorch `best.pt` weights on the QA-curated Packera
dataset, and export drop-in ONNX weights into an isolated custom model directory
without modifying any files inside LeafMachine3/.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import urllib.request
from pathlib import Path
from typing import Any, Dict, Tuple

os.environ.setdefault("YOLO_AUTOINSTALL", "False")

LM3_PT_SPECS: Dict[str, Dict[str, Any]] = {
    "plant_detector": {
        "repo_id": "phyloforfun/lm3_plant_detector__yolo26x_det_1280",
        "revision": "86fcde82e671ca025a9d3d8be09ebe861599851b",
        "sha256": "30c51c1fe6510abb301aa56401213c12f58f87b8d1fc973c203da641ac0b9cbd",
        "dataset_sub": "yolo_det/data.yaml",
        "imgsz": 1280,
        "batch": 4,
        "lr0": 0.00003,
        "freeze": 23,
        "frozen_bn": True,
        "patience": 0,
        "extra": {
            "degrees": 5.0, "scale": 0.15, "flipud": 0.5, "fliplr": 0.5,
            "mosaic": 0.0, "erasing": 0.0, "hsv_h": 0.01, "hsv_s": 0.25, "hsv_v": 0.15,
        },
    },
    "leaf_segmenter": {
        "repo_id": "phyloforfun/lm3_leaf_segmenter__yolo26x_seg_1024",
        "revision": "b2a612c3e889146e7563666c094e2c0268df4f8f",
        "sha256": "3e644b672de9a6c8a210e640838ecbd9d94172e6d9a6b998c5aeec67f01d9049",
        "dataset_sub": "yolo_seg/data.yaml",
        "imgsz": 1024,
        "batch": 4,
        "lr0": 0.0001,
        "freeze": 10,
        "extra": {
            "overlap_mask": True, "mask_ratio": 4, "degrees": 15.0, "scale": 0.2,
            "flipud": 0.5, "fliplr": 0.5, "mosaic": 0.0, "copy_paste": 0.0,
            "erasing": 0.0, "hsv_h": 0.01, "hsv_s": 0.35, "hsv_v": 0.25,
        },
    },
    "landmark_detector": {
        "repo_id": "phyloforfun/lm3_landmark_detector__yolo26x_pose_640_canonical",
        "revision": "f90f952717cf4190f64d19dffc7f3410eafe4dcd",
        "sha256": "2a4f48fff9b68f888987960899b2e3ee746d236cd26e492b1c5ea02904b9f40b",
        "dataset_sub": "yolo_pose/data.yaml",
        "imgsz": 640,
        "batch": 8,
        "lr0": 0.00015,
        "freeze": 10,
        "extra": {
            "degrees": 180.0, "scale": 0.2, "shear": 0.0, "perspective": 0.0,
            "flipud": 0.0, "fliplr": 0.5, "mosaic": 0.0, "mixup": 0.0,
            "erasing": 0.0, "hsv_h": 0.01, "hsv_s": 0.35, "hsv_v": 0.25,
            "box": 2.0, "cls": 0.5, "dfl": 1.5, "pose": 20.0, "kobj": 2.0, "single_cls": True,
        },
    },
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_base_pt(stage: str, cache_dir: Path) -> Path:
    """Download and SHA256-verify the official pinned LeafMachine3 PyTorch `best.pt`."""
    spec = LM3_PT_SPECS[stage]
    dst = cache_dir / stage / "base_best.pt"
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.is_file() and _sha256_file(dst) == spec["sha256"]:
        print(f"[Cache] Verified base PyTorch checkpoint: {dst}")
        return dst
    url = f"https://huggingface.co/{spec['repo_id']}/resolve/{spec['revision']}/pytorch/best.pt"
    tmp = dst.with_suffix(".pt.tmp")
    print(f"[Download] Fetching {stage} base weights from {url} ...")
    urllib.request.urlretrieve(url, str(tmp))
    got = _sha256_file(tmp)
    if got != spec["sha256"]:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"SHA256 mismatch for {stage}: expected {spec['sha256']}, got {got}")
    tmp.replace(dst)
    print(f"[Download] Verified SHA256 for {dst}")
    return dst


def train_and_export_stage(
    stage: str,
    dataset_root: Path,
    base_cache_dir: Path,
    runs_root: Path,
    export_root: Path,
    *,
    epochs: int,
    device: str,
    workers: int,
    dry_run: bool,
    freeze_override: int | None = None,
    lr0_override: float | None = None,
    cls_override: float | None = None,
    run_name: str | None = None,
    init_weights: Path | None = None,
) -> Tuple[Path, Path]:
    """Fine-tune one YOLO26x stage with conservative transfer learning and export to ONNX."""
    spec = LM3_PT_SPECS[stage]
    freeze_val = int(spec["freeze"]) if freeze_override is None else int(freeze_override)
    lr0_val = float(spec["lr0"]) if lr0_override is None else float(lr0_override)
    exp_name = run_name or f"packera_ft_{stage}"
    data_yaml = (dataset_root / spec["dataset_sub"]).resolve()
    if not data_yaml.is_file():
        raise FileNotFoundError(f"Missing dataset YAML for {stage}: {data_yaml}")
    if dry_run:
        print(f"[DryRun] stage={stage} data={data_yaml} imgsz={spec['imgsz']} epochs={epochs} lr0={lr0_val} freeze={freeze_val} name={exp_name}")
        return export_root / stage / "best.pt", export_root / stage / "model.onnx"

    from ultralytics import YOLO

    base_pt = init_weights.resolve() if (init_weights is not None and init_weights.is_file()) else ensure_base_pt(stage, base_cache_dir)
    print(f"[Init] Starting {stage} from checkpoint: {base_pt}")
    model = YOLO(str(base_pt))
    if spec.get("frozen_bn"):
        import torch.nn as nn

        def _freeze_bn_stats(trainer: Any) -> None:
            for mod in trainer.model.modules():
                if isinstance(mod, nn.modules.batchnorm._BatchNorm):
                    mod.eval()

        model.add_callback("on_train_epoch_start", _freeze_bn_stats)
        model.add_callback("on_train_batch_start", _freeze_bn_stats)

    train_kwargs: Dict[str, Any] = {
        "data": str(data_yaml),
        "epochs": int(epochs),
        "imgsz": int(spec["imgsz"]),
        "batch": int(spec["batch"]),
        "device": device,
        "workers": int(workers),
        "lr0": lr0_val,
        "lrf": 0.05,
        "optimizer": "AdamW",
        "warmup_epochs": 2.0,
        "warmup_bias_lr": min(0.0005, 2.0 * lr0_val),
        "cos_lr": True,
        "patience": int(spec.get("patience", 22)),
        "freeze": freeze_val,
        "project": str(runs_root.resolve()),
        "name": exp_name,
        "exist_ok": True,
        **spec["extra"],
    }
    if cls_override is not None:
        train_kwargs["cls"] = float(cls_override)
    print(f"[Train] Launching {stage} fine-tuning: {train_kwargs}")
    res = model.train(**train_kwargs)
    best_pt = Path(res.save_dir) / "weights" / "best.pt"
    if not best_pt.is_file():
        raise FileNotFoundError(f"Expected trained checkpoint missing: {best_pt}")

    ft_model = YOLO(str(best_pt))
    try:
        import onnxslim  # noqa: F401
        use_simplify = True
    except Exception:
        use_simplify = False
    onnx_out = Path(
        ft_model.export(
            format="onnx",
            imgsz=int(spec["imgsz"]),
            dynamic=True,
            nms=False,
            opset=17,
            simplify=use_simplify,
        )
    )
    stage_export_dir = export_root / stage
    stage_export_dir.mkdir(parents=True, exist_ok=True)
    final_pt = stage_export_dir / "best.pt"
    final_onnx = stage_export_dir / "model.onnx"
    shutil.copy2(best_pt, final_pt)
    shutil.copy2(onnx_out, final_onnx)
    print(f"[Export] Saved fine-tuned weights -> {final_onnx}")
    return final_pt, final_onnx


def main() -> None:
    parser = argparse.ArgumentParser(description="Fine-tune Packera LeafMachine3 YOLO26x stages after QA approval.")
    parser.add_argument("--dataset-root", type=Path, required=True)
    parser.add_argument("--stages", type=str, default="leaf_segmenter,landmark_detector,plant_detector")
    parser.add_argument("--epochs", type=int, default=45)
    parser.add_argument("--device", type=str, default="0")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--export-root", type=Path, default=None)
    parser.add_argument("--freeze", type=int, default=None, help="Optional override for YOLO freeze layer index")
    parser.add_argument("--lr0", type=float, default=None, help="Optional override for initial learning rate")
    parser.add_argument("--cls-gain", type=float, default=None, help="Optional override for YOLO cls loss gain")
    parser.add_argument("--run-name", type=str, default=None, help="Optional override for training run name")
    parser.add_argument("--init-weights", type=Path, default=None, help="Optional local .pt checkpoint override")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    ds_root = args.dataset_root.resolve()
    base_cache = ds_root / "base_weights_cache"
    runs_root = ds_root / "training_runs"
    export_root = args.export_root.resolve() if args.export_root is not None else (ds_root / "exported_models")
    for st in [s.strip() for s in args.stages.split(",") if s.strip()]:
        if st not in LM3_PT_SPECS:
            raise SystemExit(f"Unknown stage '{st}'; choose from {sorted(LM3_PT_SPECS)}")
        train_and_export_stage(
            st, ds_root, base_cache, runs_root, export_root,
            epochs=args.epochs, device=args.device, workers=args.workers, dry_run=args.dry_run,
            freeze_override=args.freeze, lr0_override=args.lr0, cls_override=args.cls_gain,
            run_name=args.run_name, init_weights=args.init_weights,
        )


if __name__ == "__main__":
    main()

