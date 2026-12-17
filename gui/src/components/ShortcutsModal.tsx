import { useEffect, useMemo, useState } from "react";
import { AlertCircle, Bug, Copy, Keyboard, Scale, Search, Trash2, X } from "lucide-react";
import { diagnosticsApi } from "../api/diagnosticsApi";
import {
  formatErrorForClipboard,
  OFFLINE_ERROR_CATALOG,
  type ErrorCatalogEntry,
  type StructuredErrorInfo,
} from "../utils/errorCatalog";
import { modKeyLabel } from "../utils/formatters";
import { HelpBugReportTab } from "./HelpBugReportTab";
import { HelpLegalNoticesTab } from "./HelpLegalNoticesTab";
import { ModalShell } from "./ModalShell";

export type HelpModalTabId = "shortcuts" | "errors" | "bug" | "licenses";

interface ShortcutsModalProps {
  open: boolean;
  initialTab?: HelpModalTabId;
  prefillError?: StructuredErrorInfo | null;
  sessionErrors?: StructuredErrorInfo[];
  studyScope?: Record<string, unknown>;
  onClearSessionErrors?: () => void;
  onToast?: (msg: string) => void;
  onClose: () => void;
}

const MOD = modKeyLabel();

const SHORTCUT_GROUPS: Array<{ title: string; items: Array<{ keys: string[]; desc: string }> }> = [
  {
    title: "Global Studio Navigation",
    items: [
      { keys: [MOD, "K"], desc: "Open Command Palette" },
      { keys: [MOD, "B"], desc: "Toggle Collapsible Sidebar" },
      { keys: [MOD, "Z"], desc: "Undo Last Curatorial Action" },
      { keys: ["?"], desc: "Open Help, Error Codes & Bug Reporter" },
      { keys: ["Esc"], desc: "Close Active Dialog or Popover" },
    ],
  },
  {
    title: "Specimen Bench Darkroom",
    items: [
      { keys: ["J", "↓"], desc: "Next Voucher in Filmstrip" },
      { keys: ["K", "↑"], desc: "Previous Voucher in Filmstrip" },
      { keys: ["A"], desc: "Approve Current Determination" },
      { keys: ["R"], desc: "Focus Searchable Taxon Reassign" },
      { keys: ["C"], desc: "Toggle 2-Click Vernier Caliper" },
      { keys: ["M"], desc: "Toggle Organ Segmentation Masks" },
      { keys: ["T"], desc: "Toggle 50/50 Holotype Split Compare" },
      { keys: ["Space"], desc: "Reset Sheet Zoom to Fit" },
    ],
  },
  {
    title: "Triage, Maps & Tutorials",
    items: [
      { keys: ["P"], desc: "Toggle Linked Brushing vs. 300-DPI Plate" },
      { keys: ["Alt+←", "Alt+→"], desc: "Step Backward / Forward in Active Tutorial" },
    ],
  },
];

export function ShortcutsModal({
  open,
  initialTab = "shortcuts",
  prefillError = null,
  sessionErrors = [],
  studyScope = {},
  onClearSessionErrors,
  onToast,
  onClose,
}: ShortcutsModalProps) {
  const [tab, setTab] = useState<HelpModalTabId>(initialTab);
  const [bugSeed, setBugSeed] = useState<StructuredErrorInfo | null>(prefillError);
  const [catalog, setCatalog] = useState<ErrorCatalogEntry[]>(OFFLINE_ERROR_CATALOG);
  const [query, setQuery] = useState("");

  useEffect(() => {
    if (!open) return;
    setTab(initialTab);
    setBugSeed(prefillError || null);
    void diagnosticsApi
      .getErrorCatalog()
      .then((res) => {
        if (res.codes?.length) setCatalog(res.codes);
      })
      .catch(() => undefined);
  }, [open, initialTab, prefillError]);

  const filteredCodes = useMemo(() => {
    const q = query.trim().toLowerCase();
    if (!q) return catalog;
    return catalog.filter(
      (c) =>
        c.code.toLowerCase().includes(q) ||
        c.domain.toLowerCase().includes(q) ||
        c.reason.toLowerCase().includes(q) ||
        c.remediation.toLowerCase().includes(q),
    );
  }, [catalog, query]);

  const emitToast = (msg: string) => onToast?.(msg);

  return (
    <ModalShell open={open} ariaLabel="Help, Error Codes & Bug Report" testId="shortcuts-modal" width="min(760px, 94vw)" onClose={onClose}>
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginBottom: 12 }}>
        <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
          <Keyboard size={18} color="var(--accent-botanical)" />
          <h2 style={{ margin: 0, fontSize: 17, fontWeight: 700 }}>Help, Error Codes &amp; Bug Report</h2>
        </div>
        <button type="button" className="icon-btn" aria-label="Close Help Dialog" onClick={onClose}>
          <X size={16} />
        </button>
      </div>

      <div className="segmented-control" style={{ marginBottom: 14 }}>
        <button type="button" data-testid="help-tab-shortcuts" className={`segmented-btn ${tab === "shortcuts" ? "active" : ""}`} onClick={() => setTab("shortcuts")}>
          <Keyboard size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> Shortcuts
        </button>
        <button type="button" data-testid="help-tab-errors" className={`segmented-btn ${tab === "errors" ? "active" : ""}`} onClick={() => setTab("errors")}>
          <AlertCircle size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> Error Codes &amp; Log
          {sessionErrors.length > 0 && <span className="attention-badge mono-num" style={{ marginLeft: 6 }}>{sessionErrors.length}</span>}
        </button>
        <button type="button" data-testid="help-tab-bug" className={`segmented-btn ${tab === "bug" ? "active" : ""}`} onClick={() => setTab("bug")}>
          <Bug size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> Report a Bug
        </button>
        <button type="button" data-testid="help-tab-licenses" className={`segmented-btn ${tab === "licenses" ? "active" : ""}`} onClick={() => setTab("licenses")}>
          <Scale size={13} style={{ marginRight: 5, verticalAlign: -2 }} /> Legal &amp; Licenses
        </button>
      </div>

      {tab === "shortcuts" && (
        <div style={{ display: "flex", flexDirection: "column", gap: 12 }}>
          {SHORTCUT_GROUPS.map((grp) => (
            <div key={grp.title} className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12 }}>
              <div className="sidebar-section-label" style={{ paddingLeft: 0, marginBottom: 8 }}>{grp.title}</div>
              <div style={{ display: "grid", gap: 7 }}>
                {grp.items.map((it) => (
                  <div key={it.desc} style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 10 }}>
                    <span style={{ fontSize: 12.5 }}>{it.desc}</span>
                    <span style={{ display: "inline-flex", gap: 4 }}>
                      {it.keys.map((k) => (
                        <span key={k} className="kbd-pill">{k}</span>
                      ))}
                    </span>
                  </div>
                ))}
              </div>
            </div>
          ))}
        </div>
      )}

      {tab === "errors" && (
        <div style={{ display: "grid", gap: 12 }} data-testid="help-errors-panel">
          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12 }}>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 8 }}>
              <div className="sidebar-section-label" style={{ padding: 0 }}>Recent Session Errors ({sessionErrors.length})</div>
              {sessionErrors.length > 0 && onClearSessionErrors && (
                <button type="button" className="btn btn-ghost toast-mini-btn" onClick={onClearSessionErrors}>
                  <Trash2 size={11} /> Clear Log
                </button>
              )}
            </div>
            {sessionErrors.length === 0 ? (
              <div className="muted" style={{ fontSize: 12 }}>No errors recorded during this Studio session.</div>
            ) : (
              <div style={{ display: "grid", gap: 8, maxHeight: 170, overflowY: "auto" }}>
                {sessionErrors.map((err, idx) => (
                  <div key={`${err.code}-${err.timestampIso}-${idx}`} style={{ padding: 8, borderRadius: 8, border: "1px solid var(--border-subtle)", background: "var(--bg-panel)" }}>
                    <div className="toast-header-row" style={{ justifyContent: "space-between" }}>
                      <span className="toast-header-row">
                        <span className="toast-code-badge mono-num">{err.code}</span>
                        <strong style={{ fontSize: 12 }}>{err.reason}</strong>
                      </span>
                      <span className="muted mono-num" style={{ fontSize: 10.5 }}>{new Date(err.timestampIso).toLocaleTimeString()}</span>
                    </div>
                    <div style={{ fontSize: 12, marginTop: 4 }}>{err.detail}</div>
                    <div className="toast-actions-row">
                      <button
                        type="button"
                        className="btn toast-mini-btn"
                        onClick={() => {
                          void navigator.clipboard.writeText(formatErrorForClipboard(err)).then(() => emitToast(`Copied ${err.code} details.`));
                        }}
                      >
                        <Copy size={11} /> Copy
                      </button>
                      <button
                        type="button"
                        className="btn toast-mini-btn"
                        onClick={() => {
                          setBugSeed(err);
                          setTab("bug");
                        }}
                      >
                        <Bug size={11} /> Report Bug
                      </button>
                    </div>
                  </div>
                ))}
              </div>
            )}
          </div>

          <div className="panel-card" style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12 }}>
            <div style={{ display: "flex", alignItems: "center", gap: 8, marginBottom: 8 }}>
              <Search size={14} color="var(--text-muted)" />
              <input
                className="input-ctrl"
                style={{ flex: 1, padding: "5px 9px", fontSize: 12 }}
                data-testid="error-catalog-search"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
                placeholder="Search PM-<DOMAIN>-<NNN> codes, reasons, or fixes (e.g. PM-SCOPE, PM-GUARD, SQLite)..."
              />
            </div>
            <div style={{ maxHeight: 220, overflowY: "auto", border: "1px solid var(--border-subtle)", borderRadius: 6 }}>
              <table className="data-table" data-testid="error-catalog-table">
                <thead>
                  <tr><th>Code</th><th>Reason</th><th>How to Fix</th></tr>
                </thead>
                <tbody>
                  {filteredCodes.map((c) => (
                    <tr key={c.code}>
                      <td><span className="toast-code-badge mono-num">{c.code}</span></td>
                      <td style={{ fontWeight: 600 }}>{c.reason}</td>
                      <td className="muted" style={{ fontSize: 11.5 }}>{c.remediation}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      )}

      {tab === "bug" && (
        <HelpBugReportTab
          sessionErrors={sessionErrors}
          prefillError={bugSeed}
          studyScope={studyScope}
          onToast={emitToast}
        />
      )}

      {tab === "licenses" && <HelpLegalNoticesTab />}
    </ModalShell>
  );
}
