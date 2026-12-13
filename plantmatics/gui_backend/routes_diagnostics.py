"""FastAPI router for PM-<DOMAIN>-<NNN> error catalog lookup and sanitized bug report exports."""

from __future__ import annotations

from pathlib import Path
import platform
import subprocess
import sys
from typing import Any, Dict, List, Optional
import webbrowser

from fastapi import APIRouter, Request
from pydantic import BaseModel, Field

from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.core.errors import (
    PlantmaticsError,
    build_bug_report_markdown_and_github_url,
    export_error_catalog_payload,
    export_sanitized_diagnostic_zip,
    is_allowed_github_issue_url,
)
from plantmatics.core.runtime.hardware_profiler import detect_hardware_snapshot

router = APIRouter(prefix="/api/v2")


class BugReportRequest(BaseModel):
    title: str = ""
    summary: str = ""
    steps_to_reproduce: str = ""
    expected_behavior: str = ""
    selected_error: Optional[Dict[str, Any]] = None
    session_errors: List[Dict[str, Any]] = Field(default_factory=list)
    study_scope: Dict[str, Any] = Field(default_factory=dict)


class OpenGitHubIssueRequest(BaseModel):
    github_issue_url: str


def _collect_safe_environment_snapshot(request: Request) -> Dict[str, Any]:
    env: Dict[str, Any] = {
        "Plantmatics Version": PLANTMATICS_VERSION,
        "Python": platform.python_version(),
        "OS": platform.platform(),
    }
    try:
        hw = detect_hardware_snapshot(storage_path=Path(request.app.state.workspace_root))
        env["Hardware Tier"] = hw.hardware_tier_label
        env["CPU / Cores"] = f"{hw.cpu_model} ({hw.physical_cores}P/{hw.logical_cores}L)"
        env["RAM"] = f"{hw.total_ram_gib:.1f} GiB total ({hw.available_ram_gib:.1f} GiB free)"
        env["ONNX Provider"] = f"{hw.primary_provider} ({hw.gpu_name or 'CPU'})"
    except Exception:
        pass
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("target_genus"):
        env["Active Study Genus"] = str(act.get("target_genus"))
    return env


def _resolve_diagnostics_output_dir(request: Request) -> Path:
    act = getattr(request.app.state, "active_study", None)
    if isinstance(act, dict) and act.get("exports_dir"):
        return Path(str(act["exports_dir"])).resolve() / "diagnostics"
    return Path(request.app.state.workspace_root).resolve() / "outputs" / "diagnostics"


@router.get("/errors/catalog")
def api_error_catalog() -> Dict[str, Any]:
    """Return all registered PM-<DOMAIN>-<NNN> domains, bands, and codes."""
    return export_error_catalog_payload()


@router.post("/diagnostics/bug-report/preview")
def api_bug_report_preview(body: BugReportRequest, request: Request) -> Dict[str, Any]:
    """Build a live auto-redacted Markdown bug report preview and pre-filled GitHub Issue URL."""
    env = _collect_safe_environment_snapshot(request)
    return build_bug_report_markdown_and_github_url(
        title=body.title,
        summary=body.summary,
        steps_to_reproduce=body.steps_to_reproduce,
        expected_behavior=body.expected_behavior,
        selected_error=body.selected_error,
        session_errors=body.session_errors,
        environment=env,
        study_scope=body.study_scope,
    )


@router.post("/diagnostics/bug-report/export-zip")
def api_bug_report_export_zip(body: BugReportRequest, request: Request) -> Dict[str, Any]:
    """Export an offline sanitized diagnostic `.zip` bundle with scrubbed paths, secrets, and coordinates."""
    env = _collect_safe_environment_snapshot(request)
    out_dir = _resolve_diagnostics_output_dir(request)
    return export_sanitized_diagnostic_zip(
        out_dir,
        title=body.title,
        summary=body.summary,
        steps_to_reproduce=body.steps_to_reproduce,
        expected_behavior=body.expected_behavior,
        selected_error=body.selected_error,
        session_errors=body.session_errors,
        environment=env,
        study_scope=body.study_scope,
    )


@router.post("/diagnostics/bug-report/open-github")
def api_bug_report_open_github(body: OpenGitHubIssueRequest) -> Dict[str, Any]:
    """Open the validated pre-filled GitHub Issue URL in the OS default browser."""
    url = str(body.github_issue_url or "").strip()
    if not is_allowed_github_issue_url(url):
        raise PlantmaticsError(
            "PM-AUTH-403",
            "Refused to open URL outside the official Plantmatics GitHub Issues repository.",
            remediation="Use the generated Plantmatics GitHub Issue link from the Report a Bug tab.",
        )
    opened = False
    try:
        if sys.platform.startswith("linux"):
            subprocess.Popen(["xdg-open", url], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            opened = True
        elif sys.platform == "darwin":
            subprocess.Popen(["open", url], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            opened = True
        else:
            opened = bool(webbrowser.open(url, new=2))
    except Exception:
        opened = False
    return {"opened": opened, "github_issue_url": url}
