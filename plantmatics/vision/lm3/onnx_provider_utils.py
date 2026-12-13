"""Cross-platform ONNX Runtime ExecutionProvider auto-selection and SessionOptions helpers.

Selects hardware-accelerated execution providers across Linux, Windows, and macOS in deterministic
priority order (`CUDA` -> Windows `DirectML` -> macOS `Core ML` -> Linux `ROCm` -> `CPU` fallback)
while honoring `PLANTMATICS_ONNX_PROVIDER` overrides and fork-worker thread caps.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
from typing import Any, Callable, List, Optional, Sequence, Set, Tuple, TypeVar

_T = TypeVar("_T")
_R = TypeVar("_R")
_OOM_MARKERS = ("out of memory", "cuda_error_out_of_memory", "bfcarena", "alloc failed", "e_outofmemory", "dxgi_error_device", "mps", "memory limit")
_FAILED_ACCEL_PROVIDERS: Set[str] = set()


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


def resolve_onnx_fp16_enabled(providers: Sequence[str]) -> bool:
    """Return True strictly when user enabled opt-in FP16 Fast GPU and an accelerator is active."""
    flag = os.environ.get("PLANTMATICS_ONNX_FP16", "0").strip().lower() in ("1", "true", "yes")
    if not flag or not providers:
        return False
    return str(providers[0]) != "CPUExecutionProvider"


def _resolve_onnx_opt_cache_path(model_path: Optional[Path]) -> Optional[Path]:
    if model_path is None or os.environ.get("PLANTMATICS_DISABLE_ONNX_OPT_CACHE", "0").strip() == "1":
        return None
    try:
        mp = Path(model_path).resolve()
        if not mp.is_file():
            return None
        st = mp.stat()
        sig = hashlib.sha256(f"{mp}:{st.st_size}:{st.st_mtime_ns}".encode("utf-8")).hexdigest()[:12]
        cache_root = os.environ.get("PLANTMATICS_CACHE_DIR", "").strip()
        base = Path(cache_root) if cache_root else (Path(__file__).resolve().parents[3] / "data" / ".pipeline_cache")
        opt_dir = base / "onnx_opt"
        opt_dir.mkdir(parents=True, exist_ok=True)
        return opt_dir / f"{mp.stem}_{sig}.opt.onnx"
    except OSError:
        return None


def build_onnx_session_options(
    ort_module: Any,
    default_intra_threads: int = 4,
    *,
    model_path: Optional[Path] = None,
) -> Any:
    """Create fork-safe ONNX Runtime `SessionOptions` with optional persistent graph opt cache."""
    opts = ort_module.SessionOptions()
    in_worker = os.environ.get("PLANTMATICS_IN_FORK_WORKER", "0").strip() == "1"
    opts.intra_op_num_threads = 1 if in_worker else max(1, int(default_intra_threads))
    opts.inter_op_num_threads = 1
    if hasattr(ort_module, "GraphOptimizationLevel"):
        opts.graph_optimization_level = ort_module.GraphOptimizationLevel.ORT_ENABLE_ALL
    opt_p = _resolve_onnx_opt_cache_path(model_path)
    if opt_p is not None and not opt_p.is_file():
        tmp_opt = opt_p.parent / f"{opt_p.name}.{os.getpid()}.tmp"
        opts.optimized_model_filepath = str(tmp_opt)
    return opts


def create_optimized_onnx_session(
    ort_module: Any,
    model_path: Path,
    providers: Sequence[str],
    *,
    default_intra_threads: int = 4,
) -> Any:
    """Load an ONNX session with graph-opt caching and optional FP16 accelerator hints."""
    mp = Path(model_path)
    opt_p = _resolve_onnx_opt_cache_path(mp)
    load_target = opt_p if (opt_p is not None and opt_p.is_file() and opt_p.stat().st_size > 0) else mp
    opts = build_onnx_session_options(
        ort_module,
        default_intra_threads=default_intra_threads,
        model_path=None if load_target == opt_p else mp,
    )
    eff_provs: List[Any] = [p for p in providers if str(p) == "CPUExecutionProvider" or str(p) not in _FAILED_ACCEL_PROVIDERS]
    if not eff_provs:
        eff_provs = ["CPUExecutionProvider"]
    req_top = str(eff_provs[0]) if eff_provs else "CPUExecutionProvider"
    if resolve_onnx_fp16_enabled(eff_provs) and eff_provs:
        top = str(eff_provs[0])
        if top == "CUDAExecutionProvider":
            eff_provs = [("CUDAExecutionProvider", {"cudnn_conv_algo_search": "HEURISTIC"}), *eff_provs[1:]]
        elif top == "CoreMLExecutionProvider":
            eff_provs = [("CoreMLExecutionProvider", {"MLComputeUnits": "ALL"}), *eff_provs[1:]]
    try:
        sess = ort_module.InferenceSession(str(load_target), sess_options=opts, providers=eff_provs)
    except Exception:
        sess = ort_module.InferenceSession(str(mp), sess_options=build_onnx_session_options(ort_module, default_intra_threads), providers=["CPUExecutionProvider"])
    if req_top != "CPUExecutionProvider":
        try:
            if req_top not in set(sess.get_providers()):
                _FAILED_ACCEL_PROVIDERS.add(req_top)
        except Exception:
            pass
    if opt_p is not None and not opt_p.is_file():
        tmp_opt = Path(getattr(opts, "optimized_model_filepath", "") or "")
        if tmp_opt.is_file() and tmp_opt.stat().st_size > 0:
            try:
                os.replace(tmp_opt, opt_p)
            except OSError:
                tmp_opt.unlink(missing_ok=True)
    return sess


def is_onnx_oom_error(exc: BaseException) -> bool:
    """Return True when an exception indicates GPU/accelerator VRAM exhaustion or device reset."""
    if isinstance(exc, MemoryError):
        return True
    msg = str(exc).lower()
    return any(tok in msg for tok in _OOM_MARKERS)


def run_onnx_with_oom_backoff(
    items: Sequence[_T],
    run_batch_fn: Callable[[Sequence[_T], bool], Sequence[_R]],
    *,
    initial_batch_size: int = 16,
    allow_backoff: Optional[bool] = None,
    on_fallback: Optional[Callable[[str], None]] = None,
) -> List[_R]:
    """Execute batched ONNX inference with automatic batch-halving and CPU fallback on VRAM OOM."""
    if not items:
        return []
    backoff_on = (os.environ.get("PLANTMATICS_AUTO_OOM_BACKOFF", "1").strip() != "0") if allow_backoff is None else bool(allow_backoff)
    bs = max(1, int(initial_batch_size))
    force_cpu = False
    out: List[_R] = []
    idx = 0
    while idx < len(items):
        chunk = items[idx : idx + bs]
        try:
            out.extend(run_batch_fn(chunk, force_cpu))
            idx += len(chunk)
        except Exception as exc:
            if not backoff_on or not is_onnx_oom_error(exc):
                raise
            if bs > 1:
                bs = max(1, bs // 2)
                if on_fallback:
                    on_fallback(f"Reduced vision batch size to {bs} after GPU memory pressure.")
            elif not force_cpu:
                force_cpu = True
                if on_fallback:
                    on_fallback("Switched vision batch to CPUExecutionProvider after GPU OOM at batch size 1.")
            else:
                raise
    return out
