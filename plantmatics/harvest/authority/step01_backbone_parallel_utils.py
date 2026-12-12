"""Bounded parallel HTTP fetch helpers for Step 01 taxonomic backbone downloads."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from typing import Any, Callable, List, Optional, Sequence, Tuple, TypeVar

from plantmatics.core.config.config import resolve_max_workers

T = TypeVar("T")
R = TypeVar("R")


def _resolve_backbone_workers(n_items: int, max_workers: Optional[int] = None) -> int:
    if n_items <= 1:
        return 1
    cap_w = 8 if max_workers is None else min(8, max(1, int(max_workers)))
    return min(resolve_max_workers(default=cap_w, cap=cap_w), n_items)


def parallel_fetch_items(
    items: Sequence[T],
    fetch_fn: Callable[[T], R],
    *,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None,
) -> List[Tuple[T, R]]:
    """Fetch `items` via bounded `ThreadPoolExecutor.map` (strictly serial when `http_get_fn` is injected)."""
    seq = list(items)
    if not seq:
        return []
    if http_get_fn is not None:
        return [(it, fetch_fn(it)) for it in seq]
    n_w = _resolve_backbone_workers(len(seq), max_workers=max_workers)
    if n_w > 1:
        with ThreadPoolExecutor(max_workers=n_w) as pool:
            results = list(pool.map(fetch_fn, seq))
        return list(zip(seq, results))
    return [(it, fetch_fn(it)) for it in seq]


def parallel_fetch_with_probe(
    items: Sequence[T],
    fetch_fn: Callable[[T], R],
    is_valid_probe_fn: Callable[[R], bool],
    *,
    http_get_fn: Optional[Callable[[str], Any]] = None,
    max_workers: Optional[int] = None,
) -> List[Tuple[T, R]]:
    """Probe the first item serially; if valid, fetch remaining items concurrently in deterministic order."""
    seq = list(items)
    if not seq:
        return []
    first_item = seq[0]
    first_res = fetch_fn(first_item)
    if not is_valid_probe_fn(first_res):
        return [(first_item, first_res)]
    rest = seq[1:]
    if not rest:
        return [(first_item, first_res)]
    return [(first_item, first_res), *parallel_fetch_items(rest, fetch_fn, http_get_fn=http_get_fn, max_workers=max_workers)]
