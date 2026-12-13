export interface StructuredErrorInfo {
  code: string;
  reason: string;
  detail: string;
  remediation?: string;
  technicalDetails?: string;
  httpStatus?: number;
  timestampIso: string;
}

export interface ErrorCatalogEntry {
  code: string;
  domain: string;
  band: string;
  reason: string;
  remediation: string;
  http_status: number;
}

export interface ErrorCatalogPayload {
  domains: Array<{ prefix: string; label: string; scope: string }>;
  bands: Array<{ range: string; label: string }>;
  codes: ErrorCatalogEntry[];
}

export const OFFLINE_ERROR_CATALOG: ErrorCatalogEntry[] = [
  { code: "PM-NET-501", domain: "PM-NET", band: "runtime", reason: "Backend Server Unreachable", remediation: "Verify the local Plantmatics backend is running or check your SSH tunnel URL in Settings -> Compute & HPC.", http_status: 503 },
  { code: "PM-NET-503", domain: "PM-NET", band: "runtime", reason: "Air-Gapped Network Block", remediation: "This build is running in air-gapped offline mode; use pre-bundled assets or disable air-gapped mode.", http_status: 503 },
  { code: "PM-NET-504", domain: "PM-NET", band: "runtime", reason: "Request Timed Out", remediation: "Retry the operation or check remote portal latency and backend load.", http_status: 504 },
  { code: "PM-AUTH-401", domain: "PM-AUTH", band: "resource", reason: "Unauthorized Bearer Token", remediation: "Enter the matching API Bearer token in Settings -> Compute & HPC.", http_status: 401 },
  { code: "PM-AUTH-403", domain: "PM-AUTH", band: "resource", reason: "Access or Path Permission Denied", remediation: "Select a path inside your active study or workspace directory with read/write permissions.", http_status: 403 },
  { code: "PM-SCOPE-001", domain: "PM-SCOPE", band: "validation", reason: "Invalid Taxonomic Scope", remediation: "Enter a valid Latin vascular-plant genus name (letters only) with a supported bauplan and evolutionary mode.", http_status: 422 },
  { code: "PM-GUARD-201", domain: "PM-GUARD", band: "guardrail", reason: "Anti-Leakage Guardrail Lock", remediation: "Out-of-fold spatial block cross-validation cannot be disabled; keep OOF-CV enabled for valid delimitation.", http_status: 422 },
  { code: "PM-GUARD-202", domain: "PM-GUARD", band: "guardrail", reason: "Publication Figure Format Policy", remediation: "PDF figure exports are disabled by policy; choose 300-DPI PNG, SVG, or 300-DPI TIFF.", http_status: 422 },
  { code: "PM-GUARD-203", domain: "PM-GUARD", band: "guardrail", reason: "Sidecar 4-Gate Validity Rejection", remediation: "Inspect the failing gate metrics and retrain with cleaner multi-herbarium labels before packaging.", http_status: 422 },
  { code: "PM-HARV-001", domain: "PM-HARV", band: "validation", reason: "Invalid Herbarium Portal Configuration", remediation: "Enter both a portal name and a valid https:// base URL.", http_status: 422 },
  { code: "PM-HARV-002", domain: "PM-HARV", band: "validation", reason: "Missing Drop-In Manifest or Reference", remediation: "Provide at least one IIIF manifest URL or JSTOR Global Plants reference before importing.", http_status: 422 },
  { code: "PM-VIS-001", domain: "PM-VIS", band: "validation", reason: "Invalid Vision or Sidecar Parameters", remediation: "Provide a valid trait schema, image path, or .onnx checkpoint path.", http_status: 422 },
  { code: "PM-MORPH-101", domain: "PM-MORPH", band: "workflow", reason: "Morphometric Inspection Required", remediation: "Inspect or load morphometric input files before editing bauplan routing or saving a plan.", http_status: 400 },
  { code: "PM-ECO-101", domain: "PM-ECO", band: "workflow", reason: "Ecological Inspection Required", remediation: "Inspect or load ecological inputs before adjusting coordinate hygiene or saving a plan.", http_status: 400 },
  { code: "PM-GENO-101", domain: "PM-GENO", band: "workflow", reason: "Genomics Inspection Required", remediation: "Inspect or load genetic files before editing the Sample Map or saving an analysis plan.", http_status: 400 },
  { code: "PM-PUB-010", domain: "PM-PUB", band: "validation", reason: "Missing Herbarium Institution Code (ICN Art. 40.7)", remediation: "Specify the conserving herbarium institution code (for example, NCU, GH, US) before saving a type designation.", http_status: 422 },
  { code: "PM-PUB-011", domain: "PM-PUB", band: "validation", reason: "Ambiguous Multi-Ramet Type Mount (ICN Art. 8.2)", remediation: "Select the specific plant individual (ramet) on this multi-specimen herbarium sheet before designating it as a type.", http_status: 422 },
  { code: "PM-PUB-012", domain: "PM-PUB", band: "validation", reason: "Invalid ICN Type Category or Missing Epitype Reference", remediation: "Choose a type category permitted for this taxon's publication status, and cite the interpreted primary type when designating an Epitype (ICN Art. 9.9).", http_status: 422 },
  { code: "PM-PUB-013", domain: "PM-PUB", band: "validation", reason: "Unvouchered or Missing Physical Type Specimen", remediation: "Select a verified physical herbarium voucher from the study database; citizen-science observations cannot serve as nomenclatural types.", http_status: 422 },
  { code: "PM-PUB-203", domain: "PM-PUB", band: "guardrail", reason: "Archive Integrity Verification Failed", remediation: "The .pmplugin or RO-Crate SHA-256 checksum does not match; re-export or re-download the bundle.", http_status: 422 },
  { code: "PM-SYS-404", domain: "PM-SYS", band: "resource", reason: "Job, Tutorial, or Asset Not Found", remediation: "Refresh the view or verify that the requested job, tutorial, or download ID still exists.", http_status: 404 },
  { code: "PM-SYS-500", domain: "PM-SYS", band: "runtime", reason: "Unexpected Internal Error", remediation: "Copy the error details or use Report a Bug in the Help dialog to capture diagnostics.", http_status: 500 },
  { code: "PM-SYS-502", domain: "PM-SYS", band: "runtime", reason: "SQLite Database Error", remediation: "Verify disk space, file permissions, and WAL integrity on the active plantmatics.sqlite file.", http_status: 500 },
  { code: "PM-SYS-504", domain: "PM-SYS", band: "runtime", reason: "Warm-R or Subprocess Execution Error", remediation: "Run 'python main.py check-env' to confirm R packages and external binaries are available.", http_status: 500 },
];

const _OFFLINE_BY_CODE = new Map<string, ErrorCatalogEntry>(OFFLINE_ERROR_CATALOG.map((e) => [e.code, e]));
const _RECENT_STRUCTURED_CACHE: StructuredErrorInfo[] = [];

export function registerClientError(info: Omit<StructuredErrorInfo, "timestampIso"> & { timestampIso?: string }): StructuredErrorInfo {
  const full: StructuredErrorInfo = {
    code: info.code || "PM-SYS-500",
    reason: info.reason || _OFFLINE_BY_CODE.get(info.code)?.reason || "Unexpected Error",
    detail: info.detail || info.reason || "Operation failed.",
    remediation: info.remediation || _OFFLINE_BY_CODE.get(info.code)?.remediation,
    technicalDetails: info.technicalDetails,
    httpStatus: info.httpStatus,
    timestampIso: info.timestampIso || new Date().toISOString(),
  };
  _RECENT_STRUCTURED_CACHE.unshift(full);
  if (_RECENT_STRUCTURED_CACHE.length > 16) _RECENT_STRUCTURED_CACHE.length = 16;
  return full;
}

export class PlantmaticsClientError extends Error {
  readonly code: string;
  readonly reason: string;
  readonly detail: string;
  readonly remediation?: string;
  readonly technicalDetails?: string;
  readonly httpStatus?: number;
  readonly structured: StructuredErrorInfo;

  constructor(info: Omit<StructuredErrorInfo, "timestampIso">) {
    super(info.detail);
    this.name = "PlantmaticsClientError";
    this.code = info.code;
    this.reason = info.reason;
    this.detail = info.detail;
    this.remediation = info.remediation;
    this.technicalDetails = info.technicalDetails;
    this.httpStatus = info.httpStatus;
    this.structured = registerClientError(info);
  }
}

export function buildApiResponseError(
  status: number,
  path: string,
  data: Record<string, unknown>,
): PlantmaticsClientError {
  const code = String(data.error_code || (status === 401 ? "PM-AUTH-401" : status === 404 ? "PM-SYS-404" : status === 503 ? "PM-NET-503" : status >= 500 ? "PM-SYS-500" : "PM-SYS-002"));
  const spec = _OFFLINE_BY_CODE.get(code);
  const detail = String(data.detail || spec?.reason || `HTTP ${status}`);
  const reason = String(data.reason || spec?.reason || `Request Error (HTTP ${status})`);
  const remediation = String(data.remediation || spec?.remediation || "");
  const technicalDetails = String(data.technical_details || `${path} (HTTP ${status})`);
  return new PlantmaticsClientError({ code, reason, detail, remediation: remediation || undefined, technicalDetails, httpStatus: status });
}

export function buildTransportError(err: unknown, path: string): PlantmaticsClientError {
  if (err instanceof PlantmaticsClientError) return err;
  const raw = err instanceof Error ? err.message : String(err);
  const isTimeout = /abort|timeout|timed out/i.test(raw);
  const code = isTimeout ? "PM-NET-504" : "PM-NET-501";
  const spec = _OFFLINE_BY_CODE.get(code)!;
  return new PlantmaticsClientError({
    code,
    reason: spec.reason,
    detail: isTimeout ? `Request to ${path} timed out.` : `Could not reach the Plantmatics backend (${raw}).`,
    remediation: spec.remediation,
    technicalDetails: `${path} -> ${raw}`,
    httpStatus: spec.http_status,
  });
}

function lookupRecentByMessage(msg: string): StructuredErrorInfo | null {
  const now = Date.now();
  const clean = msg.trim();
  for (const item of _RECENT_STRUCTURED_CACHE) {
    const ageMs = now - Date.parse(item.timestampIso);
    if (ageMs > 12_000) continue;
    if (clean === item.detail || (item.detail.length >= 6 && clean.includes(item.detail)) || clean.includes(item.code)) {
      return { ...item, detail: clean };
    }
  }
  return null;
}

export function normalizeErrorToStructured(input: unknown): StructuredErrorInfo {
  if (input instanceof PlantmaticsClientError) return input.structured;
  const msg = input instanceof Error ? input.message : String(input || "Unexpected error.");
  const cached = lookupRecentByMessage(msg);
  if (cached) return cached;

  const tagMatch = msg.match(/\[(PM-[A-Z]+-\d{3})\]\s*/);
  let code = tagMatch ? tagMatch[1] : "";
  const stripped = tagMatch ? msg.replace(tagMatch[0], "").trim() : msg.trim();
  if (!code) {
    if (/valid latin genus|study scope/i.test(stripped)) code = "PM-SCOPE-001";
    else if (/portal name and base url|invalid portal url/i.test(stripped)) code = "PM-HARV-001";
    else if (/iiif manifest|jstor reference/i.test(stripped)) code = "PM-HARV-002";
    else if (/\.onnx/i.test(stripped)) code = "PM-VIS-001";
    else if (/air-gapped|airgapped/i.test(stripped)) code = "PM-NET-503";
    else if (/failed to fetch|offline|unreachable|connection failed/i.test(stripped)) code = "PM-NET-501";
    else if (/timed out|timeout/i.test(stripped)) code = "PM-NET-504";
    else if (/oof|leakage/i.test(stripped)) code = "PM-GUARD-201";
    else if (/pdf/i.test(stripped)) code = "PM-GUARD-202";
    else if (/4-gate|rejected/i.test(stripped)) code = "PM-GUARD-203";
    else if (/sqlite/i.test(stripped)) code = "PM-SYS-502";
    else code = "PM-SYS-500";
  }
  const spec = _OFFLINE_BY_CODE.get(code) || _OFFLINE_BY_CODE.get("PM-SYS-500")!;
  return {
    code: spec.code,
    reason: spec.reason,
    detail: stripped || spec.reason,
    remediation: spec.remediation,
    timestampIso: new Date().toISOString(),
  };
}

export function formatErrorForClipboard(err: StructuredErrorInfo): string {
  const lines = [
    `[${err.code}] ${err.reason}`,
    `Detail: ${err.detail}`,
    ...(err.remediation ? [`Fix: ${err.remediation}`] : []),
    ...(err.technicalDetails ? [`Technical Details: ${err.technicalDetails}`] : []),
    `Timestamp: ${err.timestampIso}`,
  ];
  return lines.join("\n");
}

export function sanitizeClientPreviewText(text: string): string {
  return String(text || "")
    .replace(/\/(?:home|Users)\/[A-Za-z0-9._-]+/g, "~")
    .replace(/[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s"']+/gi, "~")
    .replace(/\bBearer\s+[A-Za-z0-9._~+/=-]{6,}/gi, "Bearer [REDACTED_SECRET]")
    .replace(/((?:api[_-]?key|token|password|passphrase|secret|vaultPassphrase)\s*["']?\s*[:=]\s*["']?)([^"',\s}&;]{4,})/gi, "$1[REDACTED_SECRET]")
    .replace(/\b(?:ghp_[A-Za-z0-9]{16,}|github_pat_[A-Za-z0-9_]{16,}|sk-[A-Za-z0-9]{16,})\b/g, "[REDACTED_SECRET]")
    .replace(/(?<!\d)-?(?:[0-8]?\d\.\d{2,}|90\.0+)\s*,\s*-?(?:1[0-7]\d\.\d{2,}|[0-9]?\d\.\d{2,}|180\.0+)(?!\d)/g, "[REDACTED_COORDINATES]");
}
