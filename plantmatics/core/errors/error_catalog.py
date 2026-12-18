"""Single-source Plantmatics PM-<DOMAIN>-<NNN> error catalog and exception classifier."""

from __future__ import annotations

from dataclasses import dataclass
import sqlite3
import subprocess
from typing import Any, Dict, List, Mapping, Optional, Tuple


@dataclass(frozen=True)
class ErrorSpec:
    """Immutable specification for one deterministic Plantmatics error code."""

    code: str
    domain: str
    band: str
    reason: str
    remediation: str
    http_status: int

    def to_dict(self) -> Dict[str, Any]:
        return {
            "code": self.code,
            "domain": self.domain,
            "band": self.band,
            "reason": self.reason,
            "remediation": self.remediation,
            "http_status": int(self.http_status),
        }


class PlantmaticsError(Exception):
    """Domain exception carrying a registered PM-<DOMAIN>-<NNN> code and remediation hint."""

    def __init__(
        self,
        code: str,
        detail: str,
        *,
        remediation: Optional[str] = None,
        technical_details: Optional[str] = None,
        http_status: Optional[int] = None,
    ) -> None:
        super().__init__(detail)
        spec = get_error_spec(code)
        self.code = spec.code
        self.reason = spec.reason
        self.detail = str(detail or spec.reason).strip()
        self.remediation = str(remediation or spec.remediation).strip()
        self.technical_details = str(technical_details or "").strip() or None
        self.http_status = int(http_status if http_status is not None else spec.http_status)


ERROR_DOMAINS: Tuple[Dict[str, str], ...] = (
    {"prefix": "PM-NET", "label": "Network & Backend Transport", "scope": "Local/SSH backend reachability, external portals, and air-gapped network locks"},
    {"prefix": "PM-AUTH", "label": "Authentication & Authority", "scope": "Bearer tokens, portal API keys, IUCN vault passphrases, and specialist rosters"},
    {"prefix": "PM-SCOPE", "label": "Study Scope & Planning", "scope": "Taxonomic genus scope, bauplan profiles, evolutionary modes, and study projects"},
    {"prefix": "PM-GUARD", "label": "Scientific Policy Guardrails", "scope": "Anti-leakage OOF CV locks, 300-DPI PNG policy, and 4-Gate sidecar firewalls"},
    {"prefix": "PM-HARV", "label": "Step 01 Voucher Harvester", "scope": "Global portal intake, custom herbarium endpoints, JSTOR/IIIF drop-ins, and BYO tables"},
    {"prefix": "PM-VIS", "label": "Step 02 Vision & Sidecars", "scope": "LeafMachine3 ONNX segmentation, custom trait training, and scale calibration"},
    {"prefix": "PM-MORPH", "label": "Steps 03-04 Morphometrics", "scope": "EFA/ECT outlines, landmark geometry, MFA trait blocks, and GMM-CDA"},
    {"prefix": "PM-ECO", "label": "Step 05 Ecology & SDMs", "scope": "Coordinate hygiene, rhizosphere layers, niche overlap, and SDM projections"},
    {"prefix": "PM-GENO", "label": "Step 06 Genomics & Cytology", "scope": "VCF/sequence intake, Sample Map links, ploidy inference, and phylogenomics"},
    {"prefix": "PM-SYN", "label": "Step 07 Synthesis & Figures", "scope": "Integrative triage, novel taxa consensus, recruitment, and adaptive plates"},
    {"prefix": "PM-PUB", "label": "Curation, Keys & Archives", "scope": "Curatorial ledger, Darwin Core write-back, annotation slips, .pmplugin, and RO-Crate"},
    {"prefix": "PM-SYS", "label": "Compute, SQLite & Runtime", "scope": "Hardware presets, storage paths, SQLite WAL I/O, Warm-R workers, updates, and jobs"},
)

_RAW_SPECS: Tuple[ErrorSpec, ...] = (
    # PM-NET: Network & Backend Transport
    ErrorSpec("PM-NET-501", "PM-NET", "runtime", "Backend Server Unreachable", "Verify the local Plantmatics backend is running or check your SSH tunnel URL in Settings -> Compute & HPC.", 503),
    ErrorSpec("PM-NET-502", "PM-NET", "runtime", "External Portal Lookup Failed", "Check internet connectivity or switch to offline mode in Settings.", 502),
    ErrorSpec("PM-NET-503", "PM-NET", "runtime", "Air-Gapped Network Block", "This build is running in air-gapped offline mode; use pre-bundled assets or disable air-gapped mode.", 503),
    ErrorSpec("PM-NET-504", "PM-NET", "runtime", "Request Timed Out", "Retry the operation or check remote portal latency and backend load.", 504),
    # PM-AUTH: Authentication, Credentials & Authority
    ErrorSpec("PM-AUTH-001", "PM-AUTH", "validation", "Invalid Credential or Authority Input", "Check the submitted API key fields or target genus before retrying.", 422),
    ErrorSpec("PM-AUTH-401", "PM-AUTH", "resource", "Unauthorized Bearer Token", "Enter the matching API Bearer token in Settings -> Compute & HPC.", 401),
    ErrorSpec("PM-AUTH-402", "PM-AUTH", "resource", "Researcher Sign-In Required", "Sign in to your local researcher profile to access studies and tools.", 401),
    ErrorSpec("PM-AUTH-403", "PM-AUTH", "resource", "Access or Path Permission Denied", "Select a path inside your active study or workspace directory with read/write permissions.", 403),
    ErrorSpec("PM-AUTH-404", "PM-AUTH", "resource", "Credential or Authority Entry Not Found", "Refresh the portal credential list and verify the service identifier.", 404),
    # PM-SCOPE: Study Projects & Taxonomic Scope
    ErrorSpec("PM-SCOPE-001", "PM-SCOPE", "validation", "Invalid Taxonomic Scope", "Enter a valid Latin vascular-plant genus name (letters only) with a supported bauplan and evolutionary mode.", 422),
    ErrorSpec("PM-SCOPE-002", "PM-SCOPE", "validation", "Invalid Study Request Payload", "Check required study title, file path, and column-mapping fields.", 400),
    ErrorSpec("PM-SCOPE-404", "PM-SCOPE", "resource", "Study or Voucher Not Found", "Refresh the study list or verify that the requested catalog number exists in the active SQLite database.", 404),
    # PM-GUARD: Scientific & Archival Policy Guardrails
    ErrorSpec("PM-GUARD-201", "PM-GUARD", "guardrail", "Anti-Leakage Guardrail Lock", "Out-of-fold spatial block cross-validation cannot be disabled; keep OOF-CV enabled for valid delimitation.", 422),
    ErrorSpec("PM-GUARD-202", "PM-GUARD", "guardrail", "Publication Figure Format Policy", "PDF figure exports are disabled by policy; choose 300-DPI PNG, SVG, or 300-DPI TIFF.", 422),
    ErrorSpec("PM-GUARD-203", "PM-GUARD", "guardrail", "Sidecar 4-Gate Validity Rejection", "Inspect the failing gate metrics and retrain with cleaner multi-herbarium labels before packaging.", 422),
    # PM-HARV: Step 01 Harvester
    ErrorSpec("PM-HARV-001", "PM-HARV", "validation", "Invalid Herbarium Portal Configuration", "Enter both a portal name and a valid https:// base URL.", 422),
    ErrorSpec("PM-HARV-002", "PM-HARV", "validation", "Missing Drop-In Manifest or Reference", "Provide at least one IIIF manifest URL or JSTOR Global Plants reference before importing.", 422),
    ErrorSpec("PM-HARV-404", "PM-HARV", "resource", "Custom Portal Not Found", "Reload the portal list to sync stored custom endpoints.", 404),
    ErrorSpec("PM-HARV-501", "PM-HARV", "runtime", "Voucher Harvest Execution Failed", "Verify selected portals, geographic filters, and network access, then retry.", 500),
    # PM-VIS: Step 02 Vision & Sidecar Studio
    ErrorSpec("PM-VIS-001", "PM-VIS", "validation", "Invalid Vision or Sidecar Parameters", "Provide a valid trait schema, image path, or .onnx checkpoint path.", 422),
    ErrorSpec("PM-VIS-102", "PM-VIS", "workflow", "Training Prerequisite Incomplete", "Complete Tier 1 training and 4-Gate validation before packaging or activating a custom model.", 422),
    ErrorSpec("PM-VIS-404", "PM-VIS", "resource", "Vision Session or Checkpoint Not Found", "Initialize a training session or verify that the .onnx file exists on disk.", 404),
    ErrorSpec("PM-VIS-501", "PM-VIS", "runtime", "LeafMachine3 ONNX Runtime Failure", "Check LeafMachine3/.venv weights, GPU/CPU provider settings, and input image readability.", 500),
    # PM-MORPH: Steps 03-04 Morphometrics
    ErrorSpec("PM-MORPH-001", "PM-MORPH", "validation", "Invalid Morphometric Input or Plan", "Provide at least one supported morphometric file and valid analysis selections.", 422),
    ErrorSpec("PM-MORPH-101", "PM-MORPH", "workflow", "Morphometric Inspection Required", "Inspect or load morphometric input files before editing bauplan routing or saving a plan.", 400),
    ErrorSpec("PM-MORPH-501", "PM-MORPH", "runtime", "Morphometrics Stage Failed", "Inspect contour masks, scale calibrations, and R Momocs/mclust logs in Technical Details.", 500),
    # PM-ECO: Step 05 Ecology & SDMs
    ErrorSpec("PM-ECO-001", "PM-ECO", "validation", "Invalid Ecological Input or Plan", "Provide valid occurrence tables or raster paths and supported analysis options.", 422),
    ErrorSpec("PM-ECO-101", "PM-ECO", "workflow", "Ecological Inspection Required", "Inspect or load ecological inputs before adjusting coordinate hygiene or saving a plan.", 400),
    ErrorSpec("PM-ECO-501", "PM-ECO", "runtime", "Ecology Stage Failed", "Verify environmental rasters in data/environmental/ and check clean georeferenced coordinates.", 500),
    # PM-GENO: Step 06 Genomics & Cytology
    ErrorSpec("PM-GENO-001", "PM-GENO", "validation", "Invalid Genetic or Cytology Input", "Provide at least one valid sequence/VCF file or positive integer base chromosome number x.", 422),
    ErrorSpec("PM-GENO-101", "PM-GENO", "workflow", "Genomics Inspection Required", "Inspect or load genetic files before editing the Sample Map or saving an analysis plan.", 400),
    ErrorSpec("PM-GENO-501", "PM-GENO", "runtime", "Genomics Stage Failed", "Verify bioinformatics binaries via 'python main.py check-env' and check input VCF/FASTA formatting.", 500),
    # PM-SYN: Step 07 Synthesis & Figures
    ErrorSpec("PM-SYN-001", "PM-SYN", "validation", "Invalid Synthesis or Figure Request", "Check the selected figure plate, export format (png/svg/tiff), and synthesis parameters.", 422),
    ErrorSpec("PM-SYN-404", "PM-SYN", "resource", "Synthesis Run Output Not Found", "Run the analysis pipeline first so Step 07 synthesis tables and manifests exist.", 404),
    ErrorSpec("PM-SYN-501", "PM-SYN", "runtime", "Synthesis Stage Failed", "Review upstream modality outputs and Technical Details for the failing Step 07 script.", 500),
    # PM-PUB: Curation, Exports, Plugins & RO-Crate
    ErrorSpec("PM-PUB-001", "PM-PUB", "validation", "Invalid Curation or Export Request", "Verify curator identity, output path, and requested export portal format.", 422),
    ErrorSpec("PM-PUB-010", "PM-PUB", "validation", "Missing Herbarium Institution Code (ICN Art. 40.7)", "Specify the conserving herbarium institution code (for example, NCU, GH, US) before saving a type designation.", 422),
    ErrorSpec("PM-PUB-011", "PM-PUB", "validation", "Ambiguous Multi-Ramet Type Mount (ICN Art. 8.2)", "Select the specific plant individual (ramet) on this multi-specimen herbarium sheet before designating it as a type.", 422),
    ErrorSpec("PM-PUB-012", "PM-PUB", "validation", "Invalid ICN Type Category or Missing Epitype Reference", "Choose a type category permitted for this taxon's publication status, and cite the interpreted primary type when designating an Epitype (ICN Art. 9.9).", 422),
    ErrorSpec("PM-PUB-013", "PM-PUB", "validation", "Unvouchered or Missing Physical Type Specimen", "Select a verified physical herbarium voucher from the study database; citizen-science observations cannot serve as nomenclatural types.", 422),
    ErrorSpec("PM-PUB-203", "PM-PUB", "guardrail", "Archive Integrity Verification Failed", "The .pmplugin or RO-Crate SHA-256 checksum does not match; re-export or re-download the bundle.", 422),
    ErrorSpec("PM-PUB-404", "PM-PUB", "resource", "Archive or Bundle File Not Found", "Confirm the .pmplugin or .plantmatics archive path exists on disk.", 404),
    # PM-SYS: Compute, Storage, SQLite, Updates & Jobs
    ErrorSpec("PM-SYS-001", "PM-SYS", "validation", "Invalid Compute or Update Setting", "Verify storage directory paths, worker counts, and update feed URLs.", 422),
    ErrorSpec("PM-SYS-002", "PM-SYS", "validation", "Malformed Request Schema", "One or more request parameters failed schema validation; check field values and types.", 422),
    ErrorSpec("PM-SYS-404", "PM-SYS", "resource", "Job, Tutorial, or Asset Not Found", "Refresh the view or verify that the requested job, tutorial, or download ID still exists.", 404),
    ErrorSpec("PM-SYS-500", "PM-SYS", "runtime", "Unexpected Internal Error", "Copy the error details or use Report a Bug in the Help dialog to capture diagnostics.", 500),
    ErrorSpec("PM-SYS-502", "PM-SYS", "runtime", "SQLite Database Error", "Verify disk space, file permissions, and WAL integrity on the active plantmatics.sqlite file.", 500),
    ErrorSpec("PM-SYS-504", "PM-SYS", "runtime", "Warm-R or Subprocess Execution Error", "Run 'python main.py check-env' to confirm R packages and external binaries are available.", 500),
)

ERROR_CATALOG: Dict[str, ErrorSpec] = {s.code: s for s in _RAW_SPECS}

_ROUTE_PREFIX_TO_DOMAIN: Tuple[Tuple[str, str], ...] = (
    ("/api/v2/authority", "PM-AUTH"),
    ("/api/v2/composer", "PM-SCOPE"),
    ("/api/v2/projects", "PM-SCOPE"),
    ("/api/v2/bauplans", "PM-SCOPE"),
    ("/api/v2/harvester", "PM-HARV"),
    ("/api/v2/vision", "PM-VIS"),
    ("/api/v2/sidecar", "PM-VIS"),
    ("/api/v2/morphometrics", "PM-MORPH"),
    ("/api/v2/ecology", "PM-ECO"),
    ("/api/v2/genomics", "PM-GENO"),
    ("/api/v2/synthesis", "PM-SYN"),
    ("/api/v2/figures", "PM-SYN"),
    ("/api/v2/curation", "PM-PUB"),
    ("/api/v2/publication", "PM-PUB"),
    ("/api/v2/plugins", "PM-PUB"),
    ("/api/v2/reader", "PM-PUB"),
    ("/api/v2/compute", "PM-SYS"),
    ("/api/v2/updates", "PM-SYS"),
    ("/api/v2/install", "PM-SYS"),
    ("/api/v2/downloads", "PM-SYS"),
    ("/api/v2/tutorials", "PM-SYS"),
    ("/api/v2/jobs", "PM-SYS"),
    ("/api/v2/diagnostics", "PM-SYS"),
    ("/api/v2/errors", "PM-SYS"),
)

_STAGE_TO_DOMAIN: Dict[str, str] = {
    "harvest": "PM-HARV", "step01": "PM-HARV", "01": "PM-HARV",
    "segment": "PM-VIS", "vision": "PM-VIS", "step02": "PM-VIS", "02": "PM-VIS",
    "morphometrics": "PM-MORPH", "step03": "PM-MORPH", "step04": "PM-MORPH", "03": "PM-MORPH", "04": "PM-MORPH",
    "ecology": "PM-ECO", "download-env": "PM-ECO", "step05": "PM-ECO", "05": "PM-ECO",
    "genomics": "PM-GENO", "skim-organellar": "PM-GENO", "step06": "PM-GENO", "06": "PM-GENO",
    "synthesis": "PM-SYN", "analyze": "PM-SYN", "monograph": "PM-SYN", "complex": "PM-SYN", "novel": "PM-SYN", "step07": "PM-SYN", "07": "PM-SYN",
}


def get_error_spec(code: str) -> ErrorSpec:
    """Return a registered `ErrorSpec` by code, falling back cleanly to `PM-SYS-500`."""
    return ERROR_CATALOG.get(str(code or "").strip().upper(), ERROR_CATALOG["PM-SYS-500"])


def _domain_for_context(request_path: str = "", stage_hint: str = "") -> str:
    p_low = str(request_path or "").strip().lower()
    for prefix, dom in _ROUTE_PREFIX_TO_DOMAIN:
        if p_low.startswith(prefix):
            return dom
    s_low = str(stage_hint or "").strip().lower()
    for tok, dom in _STAGE_TO_DOMAIN.items():
        if tok in s_low:
            return dom
    return "PM-SYS"


def _pick_code(domain: str, status: int, msg_low: str, exc: BaseException) -> str:
    if isinstance(exc, sqlite3.Error) or "sqlite" in msg_low or "database is locked" in msg_low:
        return "PM-SYS-502"
    if exc.__class__.__name__ == "AirGappedNetworkError" or "air-gapped" in msg_low or "airgapped" in msg_low:
        return "PM-NET-503"
    if status == 401 or "bearer token" in msg_low or "unauthorized" in msg_low:
        return "PM-AUTH-401"
    if status == 403 or isinstance(exc, PermissionError) or "outside allowed" in msg_low or "permission denied" in msg_low:
        return "PM-AUTH-403"
    if any(k in msg_low for k in ("oof", "anti-leakage", "leakage", "spatial block cv", "cross-validation cannot")):
        return "PM-GUARD-201"
    if "pdf figure" in msg_low or "pdf exports are disabled" in msg_low or "300-dpi png" in msg_low:
        return "PM-GUARD-202"
    if "4-gate" in msg_low or "four-gate" in msg_low or "rejected_failed_audit" in msg_low:
        return "PM-VIS-102" if "before packaging" in msg_low else "PM-GUARD-203"
    if "sha-256" in msg_low or "checksum" in msg_low or "tamper" in msg_low:
        return "PM-PUB-203"
    if "inspect genetic files first" in msg_low:
        return "PM-GENO-101"
    if "inspect ecological inputs first" in msg_low:
        return "PM-ECO-101"
    if "inspect morphometric inputs first" in msg_low:
        return "PM-MORPH-101"
    if status == 404 or isinstance(exc, FileNotFoundError) or "not found" in msg_low:
        cand = f"{domain}-404"
        return cand if cand in ERROR_CATALOG else "PM-SYS-404"
    if status in (400, 422) or isinstance(exc, (ValueError, KeyError)):
        if domain == "PM-SCOPE" and status == 400:
            return "PM-SCOPE-002"
        if exc.__class__.__name__ == "RequestValidationError":
            return "PM-SYS-002"
        cand = f"{domain}-001"
        return cand if cand in ERROR_CATALOG else "PM-SYS-001"
    if status == 503:
        return "PM-NET-503"
    if status == 504 or isinstance(exc, TimeoutError) or "timed out" in msg_low:
        return "PM-NET-504"
    if isinstance(exc, subprocess.CalledProcessError) or "rscript" in msg_low or "warm-r" in msg_low:
        cand = f"{domain}-501"
        return cand if cand in ERROR_CATALOG else "PM-SYS-504"
    cand_501 = f"{domain}-501"
    return cand_501 if cand_501 in ERROR_CATALOG else "PM-SYS-500"


def classify_exception_to_error_spec(
    exc: BaseException,
    *,
    request_path: str = "",
    stage_hint: str = "",
    status_code: Optional[int] = None,
    detail_override: Optional[str] = None,
    technical_details: Optional[str] = None,
) -> Dict[str, Any]:
    """Map any Python, FastAPI, or pipeline exception into the standard 4-field error envelope."""
    if isinstance(exc, PlantmaticsError):
        return {
            "detail": exc.detail,
            "error_code": exc.code,
            "reason": exc.reason,
            "remediation": exc.remediation,
            "technical_details": exc.technical_details or technical_details,
            "http_status": exc.http_status,
        }
    raw_detail = str(detail_override if detail_override is not None else getattr(exc, "detail", None) or str(exc) or exc.__class__.__name__).strip()
    eff_status = int(status_code if status_code is not None else getattr(exc, "status_code", 500) or 500)
    domain = _domain_for_context(request_path=request_path, stage_hint=stage_hint)
    code = _pick_code(domain, eff_status, raw_detail.lower(), exc)
    spec = get_error_spec(code)
    tech = technical_details
    if not tech and request_path:
        tech = f"{request_path} (HTTP {eff_status})"
    return {
        "detail": raw_detail or spec.reason,
        "error_code": spec.code,
        "reason": spec.reason,
        "remediation": spec.remediation,
        "technical_details": tech,
        "http_status": eff_status,
    }


def format_cli_error_banner(exc: BaseException, *, subcommand: str = "") -> str:
    """Format a concise deterministic CLI error diagnostic line."""
    info = classify_exception_to_error_spec(exc, stage_hint=subcommand)
    return f"[{info['error_code']}] {info['reason']}: {info['detail']} | Fix: {info['remediation']}"


def export_error_catalog_payload() -> Dict[str, Any]:
    """Return the complete JSON-serializable catalog for `GET /api/v2/errors/catalog`."""
    return {
        "domains": list(ERROR_DOMAINS),
        "bands": [
            {"range": "001-099", "label": "Input & Parameter Validation"},
            {"range": "100-199", "label": "Workflow State & Prerequisite Order"},
            {"range": "200-299", "label": "Scientific & Archival Policy Guardrails"},
            {"range": "400-499", "label": "Authentication, Permissions, & Missing Resources"},
            {"range": "500-599", "label": "Runtime, SQLite, Subprocess, & Network Transport"},
        ],
        "codes": [s.to_dict() for s in _RAW_SPECS],
    }


def render_error_codes_markdown() -> str:
    """Render `docs/ERROR_CODES.md` deterministically from the single-source Python catalog."""
    lines: List[str] = [
        "# Plantmatics Error Code Reference (`PM-<DOMAIN>-<NNN>`)",
        "",
        "I maintain this single-source error reference from `plantmatics/core/errors/error_catalog.py`. "
        "Every Studio UI check, FastAPI route, WebSocket DAG job, and CLI command emits one of these deterministic codes alongside a plain-English reason and remediation step.",
        "",
        "## Number Band Convention",
        "",
        "| Band | Category | Meaning |",
        "| :--- | :--- | :--- |",
        "| `001-099` | Input & Parameter Validation | Missing, malformed, or out-of-range user input |",
        "| `100-199` | Workflow Prerequisite Order | Operation requested before a required upstream inspection or training step |",
        "| `200-299` | Scientific & Archival Guardrails | Non-negotiable anti-leakage, 300-DPI PNG, 4-Gate, or SHA-256 integrity policy block |",
        "| `400-499` | Auth, Permissions, & Resources | Invalid Bearer token, blocked path access, or missing study/voucher/file |",
        "| `500-599` | Runtime, Subprocess, & Network | Backend unreachable, air-gapped block, SQLite lock, LeafMachine3 ONNX, or Warm-R error |",
        "",
        "## Subsystem Prefixes",
        "",
        "| Prefix | Subsystem | Scope |",
        "| :--- | :--- | :--- |",
    ]
    for dom in ERROR_DOMAINS:
        lines.append(f"| `{dom['prefix']}` | {dom['label']} | {dom['scope']} |")
    lines.extend([
        "",
        "## Complete Error Code Table",
        "",
        "| Code | HTTP | Reason | Remediation |",
        "| :--- | :---: | :--- | :--- |",
    ])
    for spec in _RAW_SPECS:
        lines.append(f"| `{spec.code}` | `{spec.http_status}` | {spec.reason} | {spec.remediation} |")
    lines.append("")
    return "\n".join(lines)
