"""Cross-platform ONNX Runtime ExecutionProvider auto-selection and SessionOptions helpers.

Selects hardware-accelerated execution providers across Linux, Windows, and macOS in deterministic
priority order (`CUDA` -> Windows `DirectML` -> macOS `Core ML` -> Linux `ROCm` -> `CPU` fallback)
while honoring `PLANTMATICS_ONNX_PROVIDER` overrides and fork-worker thread caps.
"""

from __future__ import annotations

import os
from typing import Any, List, Optional, Sequence, Set


_PROVIDER_ALIASES = {
    "cuda": "CUDAExecutionProvider",
    "gpu": "CUDAExecutionProvider",
    "dml": "DmlExecutionProvider",
    "directml": "DmlExecutionProvider",
    "coreml": "CoreMLExecutionProvider",
    "mps": "CoreMLExecutionProvider",
    "rocm": "ROCMExecutionProvider",
    "cpu": "CPUExecutionProvider",
}

_ACCELERATOR_PRIORITY = (
    "CUDAExecutionProvider",
    "DmlExecutionProvider",
    "CoreMLExecutionProvider",
    "ROCMExecutionProvider",
)


def resolve_onnx_providers(
    available_providers: Optional[Sequence[str]] = None,
    *,
    force_cpu: bool = False,
    preferred_provider: Optional[str] = None,
) -> List[str]:
    """Return an ordered ONNX Runtime provider fallback list ending with `CPUExecutionProvider`."""
    if force_cpu:
        return ["CPUExecutionProvider"]

    avail: Set[str]
    if available_providers is not None:
        avail = {str(p).strip() for p in available_providers if str(p).strip()}
    else:
        try:
            import onnxruntime as ort
            avail = set(ort.get_available_providers())
        except Exception:
            return ["CPUExecutionProvider"]

    raw_pref = (
        str(preferred_provider or "").strip()
        or os.environ.get("PLANTMATICS_ONNX_PROVIDER", "").strip()
    ).lower()
    if raw_pref and raw_pref != "auto":
        mapped = _PROVIDER_ALIASES.get(raw_pref, str(preferred_provider or "").strip())
        if mapped == "CPUExecutionProvider":
            return ["CPUExecutionProvider"]
        if mapped in avail:
            return [mapped, "CPUExecutionProvider"]

    selected: List[str] = [p for p in _ACCELERATOR_PRIORITY if p in avail]
    if selected:
        return [selected[0], "CPUExecutionProvider"]
    return ["CPUExecutionProvider"]


def build_onnx_session_options(ort_module: Any, default_intra_threads: int = 4) -> Any:
    """Create fork-safe ONNX Runtime `SessionOptions` pinning threads inside worker pools."""
    opts = ort_module.SessionOptions()
    in_worker = os.environ.get("PLANTMATICS_IN_FORK_WORKER", "0").strip() == "1"
    opts.intra_op_num_threads = 1 if in_worker else max(1, int(default_intra_threads))
    opts.inter_op_num_threads = 1
    return opts
