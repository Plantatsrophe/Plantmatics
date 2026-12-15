#!/usr/bin/env python3
"""Plantmatics Tier 2 GPU Trainer for Indusium Margin Ciliation (coral_ordinal)."""
from pathlib import Path
import json

def main() -> None:
    root = Path(__file__).resolve().parent
    schema = json.loads((root / "custom_trait_schema.json").read_text(encoding="utf-8"))
    print(f"Training Plantmatics Tier 2 model for {schema['trait_name']} ({schema['column_slug']}) for 80 epochs...")
    try:
        from ultralytics import YOLO
        model = YOLO("yolo26x-seg.pt" if schema["template_id"] == "organ_detection_mask" else "yolo26x-cls.pt")
        model.train(data=str(root / "data.yaml"), epochs=80, imgsz=1024, project=str(root / "runs"), name="custom_indusium_margin_ciliation")
        model.export(format="onnx", opset=17, simplify=True)
    except ImportError:
        print("Install ultralytics / onnx in your GPU environment, then drop the exported .onnx file back into Plantmatics Sidecar Studio.")

if __name__ == "__main__":
    main()
