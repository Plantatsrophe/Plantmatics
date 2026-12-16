"""Static CSS class-reference and design-token integrity checks for Phase 5."""

from __future__ import annotations

from pathlib import Path
import re

PROJECT_ROOT = Path(__file__).resolve().parents[2]
GUI_SRC = PROJECT_ROOT / "gui" / "src"
STYLES_DIR = GUI_SRC / "styles"


def _collect_defined_css_classes_and_vars() -> tuple[set[str], set[str]]:
    classes: set[str] = set()
    css_vars: set[str] = set()
    for css_file in STYLES_DIR.glob("*.css"):
        txt = css_file.read_text(encoding="utf-8")
        classes.update(re.findall(r"\.([a-zA-Z_][a-zA-Z0-9_-]*)", txt))
        css_vars.update(re.findall(r"(--[a-zA-Z0-9_-]+)\s*:", txt))
    return classes, css_vars


def test_required_semantic_css_tokens_and_classes_exist() -> None:
    classes, css_vars = _collect_defined_css_classes_and_vars()
    for var_name in ("--bg-surface", "--text-secondary", "--status-warn", "--status-error", "--stream-pass", "--stream-conflict"):
        assert var_name in css_vars, f"Missing CSS variable definition: {var_name}"
    for cls_name in (
        "workspace-fluid",
        "form-grid-auto",
        "form-grid-auto-wide",
        "form-row-inline",
        "segmented-control",
        "segmented-btn",
        "badge-pill",
        "status-badge",
        "reading-sheet-prose",
    ):
        assert cls_name in classes, f"Missing CSS class definition: .{cls_name}"


def test_no_undefined_legacy_segmented_tab_classes_in_tsx() -> None:
    bad: list[str] = []
    for tsx in GUI_SRC.rglob("*.tsx"):
        txt = tsx.read_text(encoding="utf-8")
        if "segmented-tabs" in txt or '"seg-btn' in txt or "`seg-btn" in txt:
            bad.append(str(tsx.relative_to(PROJECT_ROOT)))
    assert bad == [], f"Undefined legacy segmented classes found in: {bad}"
