import { useEffect, useRef, useState } from "react";
import { Archive, ArrowLeftCircle, Check, ChevronDown, FolderDown, FolderOpen, FolderPlus, LogOut, RotateCcw, Save } from "lucide-react";
import type { StudySummary } from "../hooks/useSessionPersistence";
import { isTauriDesktop } from "../utils/nativeFiles";

interface StudySwitcherPopoverProps {
  isLiveStudy: boolean;
  isSandboxStudy?: boolean;
  sandboxTitle?: string;
  activeStudyId?: string;
  activeStudyName?: string;
  activeGenus: string;
  lastLiveStudy?: StudySummary | null;
  recentStudies: StudySummary[];
  onSelectStudy?: (study: StudySummary) => void;
  onResetSandbox?: () => void;
  onExitSandbox?: () => void;
  onOpenNewStudy?: () => void;
  onSaveProject?: () => Promise<unknown>;
  onExportPmproj?: () => Promise<void>;
  onImportPmproj?: (file?: File) => Promise<unknown>;
  onImportRocrate?: (file?: File) => Promise<void>;
}

export function StudySwitcherPopover(props: StudySwitcherPopoverProps) {
  const [open, setOpen] = useState(false);
  const wrapRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (!open) return;
    function onDocClick(e: MouseEvent) {
      if (wrapRef.current && !wrapRef.current.contains(e.target as Node)) setOpen(false);
    }
    function onKey(e: KeyboardEvent) {
      if (e.key === "Escape") setOpen(false);
    }
    document.addEventListener("mousedown", onDocClick);
    window.addEventListener("keydown", onKey);
    return () => {
      document.removeEventListener("mousedown", onDocClick);
      window.removeEventListener("keydown", onKey);
    };
  }, [open]);

  const label = props.isSandboxStudy
    ? `Sandbox Mini-Run: ${props.sandboxTitle || props.activeStudyName || props.activeGenus}`
    : props.isLiveStudy
      ? `Live Study: ${props.activeStudyName || props.activeGenus}`
      : "No Study Active";

  return (
    <div ref={wrapRef} style={{ position: "relative", display: "inline-flex" }}>
      <button
        type="button"
        className="chip"
        data-testid="study-mode-pill"
        aria-haspopup="menu"
        aria-expanded={open}
        title="Switch Live Study, create a new study, or manage active Sandbox Mini-Run"
        style={{
          cursor: "pointer",
          borderColor: props.isLiveStudy
            ? "rgba(0,158,115,0.45)"
            : props.isSandboxStudy
              ? "rgba(86,180,233,0.45)"
              : "var(--border-subtle)",
          color: props.isLiveStudy
            ? "var(--stream-pass)"
            : props.isSandboxStudy
              ? "var(--stream-info)"
              : "var(--text-secondary)",
        }}
        onClick={() => setOpen((v) => !v)}
      >
        <span>{label}</span>
        <ChevronDown size={12} aria-hidden="true" />
      </button>

      {open && (
        <div
          role="menu"
          data-testid="study-switcher-popover"
          style={{
            position: "absolute",
            top: "calc(100% + 6px)",
            left: 0,
            zIndex: 55,
            minWidth: 280,
            maxWidth: "min(340px, 90vw)",
            padding: 10,
            borderRadius: 12,
            background: "var(--bg-panel)",
            border: "1px solid var(--border-strong)",
            boxShadow: "var(--shadow-floating)",
            display: "grid",
            gap: 6,
          }}
        >
          {props.isSandboxStudy && (
            <div style={{ display: "grid", gap: 4, paddingBottom: 6, borderBottom: "1px solid var(--border-subtle)" }}>
              {props.onResetSandbox && (
                <button
                  type="button"
                  role="menuitem"
                  className="btn btn-warn"
                  data-testid="sandbox-reset-wipe-btn"
                  style={{ justifyContent: "flex-start", padding: "6px 10px", fontSize: 12 }}
                  onClick={() => {
                    props.onResetSandbox?.();
                    setOpen(false);
                  }}
                >
                  <RotateCcw size={13} /> Reset &amp; Wipe Run
                </button>
              )}
              {props.lastLiveStudy && props.onSelectStudy ? (
                <button
                  type="button"
                  role="menuitem"
                  className="btn btn-primary"
                  data-testid="exit-sandbox-return-study-btn"
                  style={{ justifyContent: "flex-start", padding: "7px 10px", fontSize: 12 }}
                  onClick={() => {
                    props.onSelectStudy?.(props.lastLiveStudy!);
                    setOpen(false);
                  }}
                >
                  <ArrowLeftCircle size={14} /> Exit Sandbox → {props.lastLiveStudy.name}
                </button>
              ) : props.onExitSandbox ? (
                <button
                  type="button"
                  role="menuitem"
                  className="btn btn-ghost"
                  data-testid="exit-sandbox-btn"
                  style={{ justifyContent: "flex-start", padding: "6px 10px", fontSize: 12 }}
                  onClick={() => {
                    props.onExitSandbox?.();
                    setOpen(false);
                  }}
                >
                  <LogOut size={13} /> Exit Sandbox
                </button>
              ) : null}
            </div>
          )}

          <div className="muted" style={{ fontSize: 10.5, fontWeight: 700, letterSpacing: "0.06em", textTransform: "uppercase", padding: "2px 4px" }}>
            Live Studies ({props.recentStudies.length})
          </div>

          {props.recentStudies.length === 0 ? (
            <div className="muted" style={{ fontSize: 12, padding: "4px 6px" }}>
              No live studies yet. Create one below to work with your own vouchers.
            </div>
          ) : (
            <div style={{ maxHeight: 200, overflowY: "auto", display: "grid", gap: 3 }}>
              {props.recentStudies.map((st) => {
                const isCur = props.isLiveStudy && st.study_id === props.activeStudyId;
                return (
                  <button
                    key={st.study_id}
                    type="button"
                    role="menuitem"
                    className={`palette-row ${isCur ? "selected" : ""}`}
                    style={{ padding: "6px 8px", fontSize: 12 }}
                    onClick={() => {
                      props.onSelectStudy?.(st);
                      setOpen(false);
                    }}
                  >
                    <span style={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                      <strong>{st.name}</strong>{" "}
                      <span className="muted taxon-serif">({st.target_genus})</span>
                    </span>
                    {isCur && <Check size={13} color="var(--stream-pass)" />}
                  </button>
                );
              })}
            </div>
          )}

          <div style={{ borderTop: "1px solid var(--border-subtle)", paddingTop: 6, display: "grid", gap: 4 }}>
            {props.onOpenNewStudy && (
              <button
                type="button"
                role="menuitem"
                className="btn"
                data-testid="switcher-new-study-btn"
                style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
                onClick={() => {
                  props.onOpenNewStudy?.();
                  setOpen(false);
                }}
              >
                <FolderPlus size={13} /> New Study...
              </button>
            )}
            {props.isLiveStudy && props.onSaveProject && (
              <button
                type="button"
                role="menuitem"
                className="btn btn-ghost"
                data-testid="switcher-save-project-btn"
                style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
                onClick={() => { void props.onSaveProject?.(); setOpen(false); }}
              >
                <Save size={13} /> Save Project (Ctrl+S)
              </button>
            )}
            {props.isLiveStudy && props.onExportPmproj && (
              <button
                type="button"
                role="menuitem"
                className="btn btn-ghost"
                data-testid="switcher-export-pmproj-btn"
                style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
                onClick={() => { void props.onExportPmproj?.(); setOpen(false); }}
              >
                <FolderDown size={13} /> Save Project File (.pmproj)...
              </button>
            )}
            {props.onImportPmproj && (
              isTauriDesktop() ? (
                <button
                  type="button"
                  role="menuitem"
                  className="btn btn-ghost"
                  data-testid="switcher-import-pmproj-btn"
                  style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
                  onClick={() => { void props.onImportPmproj?.(); setOpen(false); }}
                >
                  <FolderOpen size={13} /> Open Project File (.pmproj)...
                </button>
              ) : (
                <label className="btn btn-ghost" data-testid="switcher-import-pmproj-btn" style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12, cursor: "pointer" }}>
                  <FolderOpen size={13} /> Open Project File (.pmproj)...
                  <input
                    type="file"
                    accept=".pmproj,.zip"
                    style={{ display: "none" }}
                    onChange={(e) => {
                      const f = e.target.files?.[0];
                      if (f) void props.onImportPmproj?.(f);
                      e.target.value = "";
                      setOpen(false);
                    }}
                  />
                </label>
              )
            )}
            {props.onImportRocrate && (
              isTauriDesktop() ? (
                <button
                  type="button"
                  role="menuitem"
                  className="btn btn-ghost"
                  style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
                  onClick={() => {
                    void props.onImportRocrate?.();
                    setOpen(false);
                  }}
                >
                  <Archive size={13} /> Open .plantmatics Archive...
                </button>
              ) : (
                <label className="btn btn-ghost" style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12, cursor: "pointer" }}>
                  <Archive size={13} /> Open .plantmatics Archive...
                  <input
                    type="file"
                    accept=".plantmatics,.zip"
                    style={{ display: "none" }}
                    onChange={(e) => {
                      const f = e.target.files?.[0];
                      if (f) void props.onImportRocrate?.(f);
                      e.target.value = "";
                      setOpen(false);
                    }}
                  />
                </label>
              )
            )}
          </div>
        </div>
      )}
    </div>
  );
}
