#!/usr/bin/env python3
"""
Fixed colorblind-safe (Okabe-Ito + Paul Tol) species color and hollow-marker
registry loader backed by `plantmatics/figures/shared/taxon_palette_registry.json`.

Guarantees identical `(color, marker)` identity for every species across all
figures and runs, with a deterministic cross-language fallback hash for
unregistered Western/outgroup species or novel taxa.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, Sequence, Tuple

_REGISTRY_PATH = Path(__file__).resolve().parent / "taxon_palette_registry.json"
_REGISTRY_CACHE: Dict[str, Any] | None = None


def _load_registry() -> Dict[str, Any]:
    global _REGISTRY_CACHE
    if _REGISTRY_CACHE is None:
        _REGISTRY_CACHE = json.loads(_REGISTRY_PATH.read_text(encoding="utf-8"))
    return _REGISTRY_CACHE


def _normalize_taxon_key(raw_name: Any) -> str:
    """Normalize whitespace and nothospecies spacing to match registry keys."""
    s = re.sub(r"\s+", " ", str(raw_name or "").strip())
    if not s:
        return "Unassigned_Packera"
    s = re.sub(r"^([A-Z][a-z]+)\s+[×x]\s+([a-z][a-z-]+)\b", r"\1 ×\2", s)
    reg = _load_registry()
    aliases = reg.get("aliases", {})
    if s in aliases:
        return str(aliases[s])
    return s


def _portable_taxon_hash(key_lower: str) -> int:
    """Deterministic polynomial hash matching pure base R (31-bit positive int)."""
    h = 0
    for ch in key_lower.encode("utf-8"):
        h = (h * 31 + ch) % 2147483647
    return h


def get_fixed_taxon_style_py(taxon_name: Any) -> Tuple[str, str]:
    """Return locked `(hex_color, matplotlib_hollow_marker)` for a taxon."""
    reg = _load_registry()
    key = _normalize_taxon_key(taxon_name)
    taxa_map = reg.get("taxa", {})
    entry = taxa_map.get(key)
    if entry is not None:
        return str(entry["color"]), str(entry["py_marker"])

    colors = reg["fallback_cvd_colors"]
    shapes = reg["hollow_shapes"]
    h = _portable_taxon_hash(key.lower())
    n_c, n_s = len(colors), len(shapes)
    c_idx = h % n_c
    s_idx = (h // n_c) % n_s
    return str(colors[c_idx]), str(shapes[s_idx]["py"])


def get_fixed_taxon_palette_py(taxa_seq: Sequence[Any]) -> Dict[str, Tuple[str, str]]:
    """Map an arbitrary sequence of taxon names to their fixed `(color, marker)` styles."""
    out: Dict[str, Tuple[str, str]] = {}
    for raw in taxa_seq:
        s = str(raw or "").strip()
        if s and s not in out:
            out[s] = get_fixed_taxon_style_py(s)
    return out


__all__ = ["get_fixed_taxon_style_py", "get_fixed_taxon_palette_py"]
