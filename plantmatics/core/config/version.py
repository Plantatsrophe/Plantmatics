"""Single-source Plantmatics semantic version and SemVer 2.0.0 comparator."""

from __future__ import annotations

import re
from typing import List, Tuple, Union

PLANTMATICS_VERSION = "1.4.2"
# Minimum desktop shell / embedded runtime version required by this app release.
# Bump only when gui/src-tauri/ or embedded Python/R runtime dependencies change.
MIN_SHELL_VERSION = "1.2.2"

_SEMVER_RE = re.compile(
    r"^v?(?P<major>0|[1-9]\d*)\.(?P<minor>0|[1-9]\d*)\.(?P<patch>0|[1-9]\d*)"
    r"(?:-(?P<pre>[0-9A-Za-z.-]+))?"
    r"(?:\+[0-9A-Za-z.-]+)?$"
)


def parse_semver(version: str) -> Tuple[int, int, int, Tuple[Union[int, str], ...]]:
    """Parse a SemVer 2.0.0 version string into comparable numeric and prerelease components."""
    raw = str(version or "").strip()
    m = _SEMVER_RE.match(raw)
    if not m:
        raise ValueError(f"Invalid semantic version: '{version}'")
    major = int(m.group("major"))
    minor = int(m.group("minor"))
    patch = int(m.group("patch"))
    pre_raw = m.group("pre")
    if not pre_raw:
        return (major, minor, patch, ())
    parts: List[Union[int, str]] = []
    for tok in pre_raw.split("."):
        parts.append(int(tok) if tok.isdigit() else tok)
    return (major, minor, patch, tuple(parts))


def compare_semver(a: str, b: str) -> int:
    """Compare two SemVer 2.0.0 strings: return -1 if a < b, 0 if a == b, 1 if a > b."""
    ma, na, pa, prea = parse_semver(a)
    mb, nb, pb, preb = parse_semver(b)
    if (ma, na, pa) != (mb, nb, pb):
        return -1 if (ma, na, pa) < (mb, nb, pb) else 1
    if not prea and not preb:
        return 0
    if not prea:
        return 1
    if not preb:
        return -1
    for xa, xb in zip(prea, preb):
        if xa == xb:
            continue
        if isinstance(xa, int) and isinstance(xb, int):
            return -1 if xa < xb else 1
        if isinstance(xa, int):
            return -1
        if isinstance(xb, int):
            return 1
        return -1 if str(xa) < str(xb) else 1
    if len(prea) != len(preb):
        return -1 if len(prea) < len(preb) else 1
    return 0


def is_newer_version(candidate: str, current: str = PLANTMATICS_VERSION) -> bool:
    """Return True strictly when candidate is a newer SemVer release than current."""
    return compare_semver(candidate, current) > 0
