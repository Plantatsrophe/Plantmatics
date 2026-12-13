"""Strict auto-redaction, pre-filled GitHub Issue URL builder, and sanitized diagnostic .zip packager."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence
from urllib import parse as _uparse
import zipfile

GITHUB_ISSUES_NEW_URL = "https://github.com/Plantatsrophe/Plantmatics/issues/new"
_MAX_GITHUB_URL_LEN = 5800

_SECRET_KEY_RE = re.compile(
    r"(?:password|passphrase|secret|api[_-]?key|access[_-]?token|bearer|authorization|vault|private[_-]?key)",
    re.IGNORECASE,
)
_COORD_KEY_RE = re.compile(
    r"(?:decimallatitude|decimallongitude|latitude|longitude|coords?|locality)",
    re.IGNORECASE,
)
_BEARER_INLINE_RE = re.compile(r"\bBearer\s+[A-Za-z0-9._~+/=-]{6,}", re.IGNORECASE)
_KV_SECRET_RE = re.compile(
    r"((?:api[_-]?key|token|password|passphrase|secret|vaultPassphrase|authorization)\s*[\"']?\s*[:=]\s*[\"']?)([^\"',\s}&;]{4,})",
    re.IGNORECASE,
)
_KNOWN_TOKEN_RE = re.compile(r"\b(?:ghp_[A-Za-z0-9]{16,}|github_pat_[A-Za-z0-9_]{16,}|sk-[A-Za-z0-9]{16,})\b")
_POSIX_HOME_RE = re.compile(r"/(?:home|Users)/[A-Za-z0-9._-]+")
_WIN_HOME_RE = re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s\"']+", re.IGNORECASE)
_COORD_PAIR_RE = re.compile(
    r"(?<!\d)(-?(?:[0-8]?\d(?:\.\d{2,})|90(?:\.0+)?))\s*,\s*(-?(?:1[0-7]\d(?:\.\d{2,})|[0-9]?\d(?:\.\d{2,})|180(?:\.0+)?))(?!\d)"
)
_LABELED_COORD_RE = re.compile(
    r"((?:decimal)?(?:lat(?:itude)?|lon(?:gitude)?)\s*[\"']?\s*[:=]\s*[\"']?)-?\d{1,3}\.\d{2,}",
    re.IGNORECASE,
)


def is_allowed_github_issue_url(url: str) -> bool:
    """Validate that a browser-launch URL targets only the official Plantmatics GitHub Issues endpoint."""
    u = str(url or "").strip()
    return u.startswith(GITHUB_ISSUES_NEW_URL) and (len(u) == len(GITHUB_ISSUES_NEW_URL) or u[len(GITHUB_ISSUES_NEW_URL)] == "?")


def sanitize_diagnostic_text(text: Any) -> str:
    """Scrub secrets, sensitive lat/lon coordinates, and local home-directory paths from text."""
    s = str(text or "")
    if not s:
        return ""
    home_str = str(Path.home())
    if len(home_str) > 3:
        s = s.replace(home_str, "~")
        s = s.replace(home_str.replace("\\", "/"), "~")
    s = _POSIX_HOME_RE.sub("~", s)
    s = _WIN_HOME_RE.sub("~", s)
    s = _BEARER_INLINE_RE.sub("Bearer [REDACTED_SECRET]", s)
    s = _KV_SECRET_RE.sub(r"\1[REDACTED_SECRET]", s)
    s = _KNOWN_TOKEN_RE.sub("[REDACTED_SECRET]", s)
    s = _LABELED_COORD_RE.sub(r"\1[REDACTED_COORDINATES]", s)
    s = _COORD_PAIR_RE.sub("[REDACTED_COORDINATES]", s)
    return s


def sanitize_diagnostic_payload(obj: Any) -> Any:
    """Recursively sanitize nested dicts and lists for safe bug-report export."""
    if isinstance(obj, Mapping):
        out: Dict[str, Any] = {}
        for k, v in obj.items():
            k_str = str(k)
            if _SECRET_KEY_RE.search(k_str):
                out[k_str] = "[REDACTED_SECRET]"
            elif _COORD_KEY_RE.search(k_str):
                out[k_str] = "[REDACTED_COORDINATES]"
            else:
                out[k_str] = sanitize_diagnostic_payload(v)
        return out
    if isinstance(obj, (list, tuple)):
        return [sanitize_diagnostic_payload(item) for item in obj]
    if isinstance(obj, str):
        return sanitize_diagnostic_text(obj)
    return obj


def build_bug_report_markdown_and_github_url(
    *,
    title: str,
    summary: str,
    steps_to_reproduce: str = "",
    expected_behavior: str = "",
    selected_error: Optional[Mapping[str, Any]] = None,
    session_errors: Sequence[Mapping[str, Any]] = (),
    environment: Optional[Mapping[str, Any]] = None,
    study_scope: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Assemble an auto-redacted Markdown bug report and safe pre-filled GitHub Issue URL."""
    clean_err = sanitize_diagnostic_payload(dict(selected_error)) if selected_error else None
    clean_errs = [sanitize_diagnostic_payload(dict(e)) for e in list(session_errors)[:15]]
    clean_env = sanitize_diagnostic_payload(dict(environment or {}))
    clean_scope = sanitize_diagnostic_payload(dict(study_scope or {}))

    code_prefix = f"[{clean_err.get('code')}] " if (clean_err and clean_err.get("code")) else ""
    raw_title = sanitize_diagnostic_text(title).strip() or (
        f"{clean_err.get('reason') or 'Unexpected Studio Error'}" if clean_err else "Plantmatics Studio Bug Report"
    )
    eff_title = f"{code_prefix}{raw_title}" if (code_prefix and not raw_title.startswith(code_prefix)) else raw_title

    md_lines: List[str] = [
        f"# {eff_title}",
        "",
        "## Summary",
        sanitize_diagnostic_text(summary).strip() or "Describe what happened when the issue occurred.",
        "",
    ]
    if clean_err:
        md_lines.extend([
            "## Triggering Error",
            f"- **Error Code:** `{clean_err.get('code') or 'PM-SYS-500'}`",
            f"- **Reason:** {clean_err.get('reason') or 'Unknown Error'}",
            f"- **Detail:** {clean_err.get('detail') or ''}",
            f"- **Suggested Fix:** {clean_err.get('remediation') or ''}",
        ])
        if clean_err.get("technicalDetails"):
            md_lines.extend([
                "",
                "```text",
                str(clean_err["technicalDetails"])[:1600],
                "```",
            ])
        md_lines.append("")

    if steps_to_reproduce.strip():
        md_lines.extend(["## Steps to Reproduce", sanitize_diagnostic_text(steps_to_reproduce).strip(), ""])
    if expected_behavior.strip():
        md_lines.extend(["## Expected Behavior", sanitize_diagnostic_text(expected_behavior).strip(), ""])

    md_lines.append("## Environment & Study Scope (Auto-Redacted)")
    for k, v in clean_env.items():
        if v not in (None, ""):
            md_lines.append(f"- **{k}:** `{v}`")
    for k, v in clean_scope.items():
        if v not in (None, ""):
            md_lines.append(f"- **{k}:** `{v}`")
    md_lines.append("")

    if clean_errs:
        md_lines.append("## Recent Session Errors (Redacted)")
        for idx, item in enumerate(clean_errs[:8], start=1):
            md_lines.append(
                f"{idx}. `{item.get('code') or 'PM-SYS-500'}` ({item.get('timestampIso') or ''}) "
                f"**{item.get('reason') or 'Error'}**: {str(item.get('detail') or '')[:220]}"
            )
        md_lines.append("")

    md_lines.append("_Auto-redacted: credentials, API tokens, vault passphrases, sensitive coordinates, and local home paths were scrubbed._")
    markdown = "\n".join(md_lines)

    body_for_url = markdown
    if len(body_for_url) > 3600:
        body_for_url = body_for_url[:3450] + "\n\n_(Truncated for URL length; attach the exported Plantmatics diagnostic `.zip` bundle for complete traces.)_"
    qs = _uparse.urlencode({"title": eff_title[:160], "labels": "bug", "body": body_for_url})
    github_url = f"{GITHUB_ISSUES_NEW_URL}?{qs}"
    if len(github_url) > _MAX_GITHUB_URL_LEN:
        short_qs = _uparse.urlencode({"title": eff_title[:120], "labels": "bug", "body": body_for_url[:1800]})
        github_url = f"{GITHUB_ISSUES_NEW_URL}?{short_qs}"

    return {
        "title": eff_title,
        "markdown": markdown,
        "github_issue_url": github_url,
        "environment": clean_env,
        "study_scope": clean_scope,
        "session_errors": clean_errs,
        "redaction_summary": {
            "secrets_scrubbed": True,
            "coordinates_redacted": True,
            "home_paths_masked": True,
        },
    }


def export_sanitized_diagnostic_zip(
    output_dir: Path,
    *,
    title: str,
    summary: str,
    steps_to_reproduce: str = "",
    expected_behavior: str = "",
    selected_error: Optional[Mapping[str, Any]] = None,
    session_errors: Sequence[Mapping[str, Any]] = (),
    environment: Optional[Mapping[str, Any]] = None,
    study_scope: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Atomically write a sanitized diagnostic `.zip` bundle for offline bug submission."""
    built = build_bug_report_markdown_and_github_url(
        title=title,
        summary=summary,
        steps_to_reproduce=steps_to_reproduce,
        expected_behavior=expected_behavior,
        selected_error=selected_error,
        session_errors=session_errors,
        environment=environment,
        study_scope=study_scope,
    )
    out_dir = Path(output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    zip_path = out_dir / f"plantmatics_bug_report_{ts}.zip"
    tmp_path = out_dir / f"{zip_path.name}.{os.getpid()}.tmp"

    manifest = {
        "created_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "title": built["title"],
        "redaction_summary": built["redaction_summary"],
        "files": ["bug_report.md", "environment_redacted.json", "session_errors_redacted.json", "redaction_manifest.json"],
    }
    try:
        with zipfile.ZipFile(tmp_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("bug_report.md", built["markdown"])
            zf.writestr(
                "environment_redacted.json",
                json.dumps({"environment": built["environment"], "study_scope": built["study_scope"]}, indent=2, sort_keys=True),
            )
            zf.writestr(
                "session_errors_redacted.json",
                json.dumps({"selected_error": sanitize_diagnostic_payload(selected_error), "session_errors": built["session_errors"]}, indent=2, sort_keys=True),
            )
            zf.writestr("redaction_manifest.json", json.dumps(manifest, indent=2, sort_keys=True))
        os.replace(tmp_path, zip_path)
    finally:
        if tmp_path.exists():
            tmp_path.unlink(missing_ok=True)

    return {
        "zip_path": str(zip_path),
        "size_bytes": int(zip_path.stat().st_size),
        "title": built["title"],
        "markdown": built["markdown"],
        "github_issue_url": built["github_issue_url"],
        "redaction_summary": built["redaction_summary"],
    }
