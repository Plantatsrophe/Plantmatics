"""Unified Plantmatics PM-<DOMAIN>-<NNN> error catalog and sanitized bug report bundler."""

from __future__ import annotations

from plantmatics.core.errors.bug_report_bundle import (
    GITHUB_ISSUES_NEW_URL,
    build_bug_report_markdown_and_github_url,
    export_sanitized_diagnostic_zip,
    is_allowed_github_issue_url,
    sanitize_diagnostic_payload,
    sanitize_diagnostic_text,
)
from plantmatics.core.errors.error_catalog import (
    ERROR_CATALOG,
    ERROR_DOMAINS,
    ErrorSpec,
    PlantmaticsError,
    classify_exception_to_error_spec,
    export_error_catalog_payload,
    format_cli_error_banner,
    get_error_spec,
    render_error_codes_markdown,
)

__all__ = (
    "ERROR_CATALOG",
    "ERROR_DOMAINS",
    "ErrorSpec",
    "GITHUB_ISSUES_NEW_URL",
    "PlantmaticsError",
    "build_bug_report_markdown_and_github_url",
    "classify_exception_to_error_spec",
    "export_error_catalog_payload",
    "export_sanitized_diagnostic_zip",
    "format_cli_error_banner",
    "get_error_spec",
    "is_allowed_github_issue_url",
    "render_error_codes_markdown",
    "sanitize_diagnostic_payload",
    "sanitize_diagnostic_text",
)
