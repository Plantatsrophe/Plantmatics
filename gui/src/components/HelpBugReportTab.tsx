import { useEffect, useMemo, useState } from "react";
import { Check, Copy, ExternalLink, FileArchive, ShieldCheck } from "lucide-react";
import { diagnosticsApi } from "../api/diagnosticsApi";
import { sanitizeClientPreviewText, type StructuredErrorInfo } from "../utils/errorCatalog";

const GITHUB_NEW_ISSUE_BASE = "https://github.com/Plantatsrophe/Plantmatics/issues/new";

interface HelpBugReportTabProps {
  sessionErrors: StructuredErrorInfo[];
  prefillError?: StructuredErrorInfo | null;
  studyScope: Record<string, unknown>;
  onToast: (msg: string) => void;
}

function buildLocalFallbackReport(args: {
  title: string;
  summary: string;
  steps: string;
  expected: string;
  selected: StructuredErrorInfo | null;
  scope: Record<string, unknown>;
}): { markdown: string; githubUrl: string } {
  const codeTag = args.selected ? `[${args.selected.code}] ` : "";
  const cleanTitle = sanitizeClientPreviewText(args.title).trim() || (args.selected ? args.selected.reason : "Plantmatics Studio Bug Report");
  const fullTitle = cleanTitle.startsWith(codeTag) ? cleanTitle : `${codeTag}${cleanTitle}`;
  const lines = [
    `# ${fullTitle}`,
    "",
    "## Summary",
    sanitizeClientPreviewText(args.summary).trim() || "Describe what happened when the issue occurred.",
    "",
  ];
  if (args.selected) {
    lines.push(
      "## Triggering Error",
      `- **Error Code:** \`${args.selected.code}\``,
      `- **Reason:** ${sanitizeClientPreviewText(args.selected.reason)}`,
      `- **Detail:** ${sanitizeClientPreviewText(args.selected.detail)}`,
      ...(args.selected.remediation ? [`- **Suggested Fix:** ${sanitizeClientPreviewText(args.selected.remediation)}`] : []),
      ...(args.selected.technicalDetails ? ["", "```text", sanitizeClientPreviewText(args.selected.technicalDetails).slice(0, 1200), "```"] : []),
      "",
    );
  }
  if (args.steps.trim()) lines.push("## Steps to Reproduce", sanitizeClientPreviewText(args.steps).trim(), "");
  if (args.expected.trim()) lines.push("## Expected Behavior", sanitizeClientPreviewText(args.expected).trim(), "");
  lines.push("## Study Scope (Auto-Redacted)");
  for (const [k, v] of Object.entries(args.scope)) {
    if (v !== null && v !== undefined && String(v).trim()) {
      lines.push(`- **${k}:** \`${sanitizeClientPreviewText(String(v))}\``);
    }
  }
  lines.push("", "_Auto-redacted: secrets, sensitive coordinates, and home paths scrubbed._");
  const markdown = lines.join("\n");
  const params = new URLSearchParams({ title: fullTitle.slice(0, 150), labels: "bug", body: markdown.slice(0, 3200) });
  return { markdown, githubUrl: `${GITHUB_NEW_ISSUE_BASE}?${params.toString()}` };
}

export function HelpBugReportTab({ sessionErrors, prefillError, studyScope, onToast }: HelpBugReportTabProps) {
  const [selectedIdx, setSelectedIdx] = useState<string>(prefillError ? "prefill" : sessionErrors.length > 0 ? "0" : "none");
  const [title, setTitle] = useState(prefillError ? `${prefillError.reason}` : "");
  const [summary, setSummary] = useState(prefillError ? prefillError.detail : "");
  const [steps, setSteps] = useState("");
  const [expected, setExpected] = useState("");
  const [previewMd, setPreviewMd] = useState("");
  const [githubUrl, setGithubUrl] = useState(GITHUB_NEW_ISSUE_BASE);
  const [exportedZipPath, setExportedZipPath] = useState("");
  const [copied, setCopied] = useState(false);
  const [busyZip, setBusyZip] = useState(false);
  const [busyGh, setBusyGh] = useState(false);

  useEffect(() => {
    if (prefillError) {
      setSelectedIdx("prefill");
      setTitle(prefillError.reason);
      setSummary(prefillError.detail);
      setExportedZipPath("");
    }
  }, [prefillError]);

  const selectedError: StructuredErrorInfo | null = useMemo(() => {
    if (selectedIdx === "none") return null;
    if (selectedIdx === "prefill" && prefillError) return prefillError;
    const idx = Number(selectedIdx);
    return Number.isInteger(idx) && idx >= 0 && idx < sessionErrors.length ? sessionErrors[idx] : null;
  }, [selectedIdx, prefillError, sessionErrors]);

  const fallback = useMemo(
    () => buildLocalFallbackReport({ title, summary, steps, expected, selected: selectedError, scope: studyScope }),
    [title, summary, steps, expected, selectedError, studyScope],
  );

  useEffect(() => {
    let active = true;
    const timer = window.setTimeout(() => {
      void diagnosticsApi
        .previewBugReport({
          title,
          summary,
          steps_to_reproduce: steps,
          expected_behavior: expected,
          selected_error: selectedError,
          session_errors: sessionErrors.slice(0, 10),
          study_scope: studyScope,
        })
        .then((res) => {
          if (active) {
            setPreviewMd(res.markdown);
            setGithubUrl(res.github_issue_url);
          }
        })
        .catch(() => {
          if (active) {
            setPreviewMd(fallback.markdown);
            setGithubUrl(fallback.githubUrl);
          }
        });
    }, 180);
    return () => {
      active = false;
      window.clearTimeout(timer);
    };
  }, [title, summary, steps, expected, selectedError, sessionErrors, studyScope, fallback]);

  const effMarkdown = previewMd || fallback.markdown;
  const effGithubUrl = githubUrl || fallback.githubUrl;

  async function handleCopyMarkdown() {
    try {
      await navigator.clipboard.writeText(effMarkdown);
      setCopied(true);
      window.setTimeout(() => setCopied(false), 1800);
      onToast("Copied auto-redacted Markdown bug report to clipboard.");
    } catch (err) {
      onToast(`Failed to copy bug report: ${err instanceof Error ? err.message : String(err)}`);
    }
  }

  async function handleOpenGitHub() {
    setBusyGh(true);
    try {
      const res = await diagnosticsApi.openGitHubIssue(effGithubUrl);
      if (!res.opened) window.open(effGithubUrl, "_blank", "noopener,noreferrer");
      onToast("Opened pre-filled GitHub Issue form in your browser.");
    } catch {
      window.open(effGithubUrl, "_blank", "noopener,noreferrer");
      onToast("Opened pre-filled GitHub Issue form in browser window.");
    } finally {
      setBusyGh(false);
    }
  }

  async function handleExportZip() {
    setBusyZip(true);
    try {
      const res = await diagnosticsApi.exportBugReportZip({
        title,
        summary,
        steps_to_reproduce: steps,
        expected_behavior: expected,
        selected_error: selectedError,
        session_errors: sessionErrors.slice(0, 15),
        study_scope: studyScope,
      });
      setExportedZipPath(res.zip_path);
      onToast(`Exported sanitized diagnostic bundle (${(res.size_bytes / 1024).toFixed(1)} KB) to ${res.zip_path}.`);
    } catch (err) {
      onToast(`Failed to export diagnostic bundle: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusyZip(false);
    }
  }

  return (
    <div style={{ display: "grid", gap: 11 }} data-testid="help-bug-report-panel">
      <div className="guardrail-banner ok" style={{ marginBottom: 0, padding: "8px 11px", fontSize: 11.5 }}>
        <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
          <ShieldCheck size={14} color="var(--stream-pass)" />
          <span>Auto-redacted before export: API keys, Bearer tokens, vault passphrases, sensitive coordinates, and home paths (`~`) are stripped automatically.</span>
        </span>
      </div>

      <div className="grid-2" style={{ gap: 10 }}>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Attach Session Error</span>
          <select
            className="select-ctrl"
            data-testid="bug-report-error-select"
            value={selectedIdx}
            onChange={(e) => {
              const v = e.target.value;
              setSelectedIdx(v);
              const picked = v === "prefill" ? prefillError : v === "none" ? null : sessionErrors[Number(v)];
              if (picked) {
                setTitle(picked.reason);
                setSummary(picked.detail);
              }
            }}
          >
            {prefillError && <option value="prefill">[{prefillError.code}] {prefillError.reason}</option>}
            {sessionErrors.map((err, idx) => (
              <option key={`${err.code}-${err.timestampIso}-${idx}`} value={String(idx)}>
                [{err.code}] {err.reason} ({new Date(err.timestampIso).toLocaleTimeString()})
              </option>
            ))}
            <option value="none">General bug (no specific error code)</option>
          </select>
        </label>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Short Bug Title</span>
          <input className="input-ctrl" data-testid="bug-report-title-input" value={title} onChange={(e) => setTitle(e.target.value)} placeholder="e.g. Apply Scope rejected valid genus" />
        </label>
      </div>

      <label style={{ display: "grid", gap: 4 }}>
        <span className="muted" style={{ fontSize: 11.5 }}>What Happened (Summary)</span>
        <textarea className="input-ctrl" rows={2} data-testid="bug-report-summary-input" value={summary} onChange={(e) => setSummary(e.target.value)} placeholder="Describe what you clicked and what went wrong..." />
      </label>

      <div className="grid-2" style={{ gap: 10 }}>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Steps to Reproduce (Optional)</span>
          <textarea className="input-ctrl" rows={2} value={steps} onChange={(e) => setSteps(e.target.value)} placeholder="1. Open Settings -> Project & Authority..." />
        </label>
        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11.5 }}>Expected Behavior (Optional)</span>
          <textarea className="input-ctrl" rows={2} value={expected} onChange={(e) => setExpected(e.target.value)} placeholder="What should have happened instead?" />
        </label>
      </div>

      <div>
        <div className="muted" style={{ fontSize: 11.5, marginBottom: 4 }}>Live Auto-Redacted Markdown Preview</div>
        <pre className="toast-tech-pre" style={{ maxHeight: 145, margin: 0 }} data-testid="bug-report-preview">
          {effMarkdown}
        </pre>
      </div>

      <div style={{ display: "flex", flexWrap: "wrap", gap: 8 }}>
        <button type="button" className="btn btn-primary" data-testid="bug-report-open-github-btn" disabled={busyGh} onClick={() => void handleOpenGitHub()}>
          <ExternalLink size={14} /> {busyGh ? "Opening..." : "Open Pre-Filled GitHub Issue"}
        </button>
        <button type="button" className="btn" data-testid="bug-report-copy-btn" onClick={() => void handleCopyMarkdown()}>
          {copied ? <Check size={14} /> : <Copy size={14} />} {copied ? "Copied Markdown" : "Copy Markdown Report"}
        </button>
        <button type="button" className="btn" data-testid="bug-report-export-zip-btn" disabled={busyZip} onClick={() => void handleExportZip()}>
          <FileArchive size={14} /> {busyZip ? "Exporting..." : "Export Diagnostic .zip"}
        </button>
      </div>

      {exportedZipPath && (
        <div className="muted mono-num" style={{ fontSize: 11 }} data-testid="bug-report-zip-path">
          Saved offline bundle: {exportedZipPath}
        </div>
      )}
    </div>
  );
}
