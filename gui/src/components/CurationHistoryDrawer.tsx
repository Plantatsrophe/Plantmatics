import { useEffect, useRef } from "react";
import { History, Undo2, X } from "lucide-react";
import { formatShortcut } from "../utils/formatters";

const FOCUSABLE_SEL =
  'button:not([disabled]), [href], input:not([disabled]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])';

export interface AuditHistoryEntry {
  action_id?: number;
  catalogNumber: string;
  action_type: string;
  curator_name: string;
  curator_orcid?: string;
  rationale?: string;
  timestamp_utc?: string;
}

interface CurationHistoryDrawerProps {
  open: boolean;
  entries: AuditHistoryEntry[];
  canUndo: boolean;
  onUndoLast: () => void;
  onClose: () => void;
}

export function CurationHistoryDrawer(props: CurationHistoryDrawerProps) {
  const drawerRef = useRef<HTMLDivElement>(null);
  const prevFocusRef = useRef<HTMLElement | null>(null);
  const onCloseRef = useRef(props.onClose);
  onCloseRef.current = props.onClose;

  useEffect(() => {
    if (!props.open) return;
    prevFocusRef.current = document.activeElement as HTMLElement | null;
    const drawer = drawerRef.current;
    const tid = window.setTimeout(() => {
      if (!drawer) return;
      const first = drawer.querySelector<HTMLElement>(FOCUSABLE_SEL);
      if (first && !drawer.contains(document.activeElement)) first.focus();
    }, 15);
    function onKey(e: KeyboardEvent) {
      if (e.key === "Escape") {
        e.preventDefault();
        e.stopImmediatePropagation();
        onCloseRef.current();
        return;
      }
      if (e.key === "Tab" && drawer) {
        const nodes = Array.from(drawer.querySelectorAll<HTMLElement>(FOCUSABLE_SEL));
        if (nodes.length === 0) return;
        const first = nodes[0];
        const last = nodes[nodes.length - 1];
        if (e.shiftKey && document.activeElement === first) {
          e.preventDefault();
          last.focus();
        } else if (!e.shiftKey && document.activeElement === last) {
          e.preventDefault();
          first.focus();
        }
      }
    }
    window.addEventListener("keydown", onKey, true);
    return () => {
      window.clearTimeout(tid);
      window.removeEventListener("keydown", onKey, true);
      prevFocusRef.current?.focus?.();
    };
  }, [props.open]);

  if (!props.open) return null;

  return (
    <div
      className="slide-drawer-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label="ORCID Curatorial Audit History"
      data-testid="curation-history-drawer"
      onClick={props.onClose}
    >
      <div ref={drawerRef} className="slide-drawer" onClick={(e) => e.stopPropagation()}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
          <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
            <History size={17} color="var(--accent-botanical)" />
            <h2 style={{ margin: 0, fontSize: 16, fontWeight: 700 }}>ORCID Curatorial Ledger</h2>
          </div>
          <button type="button" className="icon-btn" aria-label="Close audit history" onClick={props.onClose}>
            <X size={15} />
          </button>
        </div>

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
          <span className="muted" style={{ fontSize: 12 }}>
            Append-only SQLite provenance log ({props.entries.length} actions)
          </span>
          <button
            type="button"
            className="btn"
            data-testid="history-undo-btn"
            disabled={!props.canUndo}
            onClick={props.onUndoLast}
          >
            <Undo2 size={13} /> Undo Last ({formatShortcut("Mod+Z")})
          </button>
        </div>

        <div style={{ display: "flex", flexDirection: "column", gap: 8 }}>
          {props.entries.length === 0 ? (
            <div className="panel-card muted" style={{ background: "var(--bg-canvas)", boxShadow: "none", fontSize: 12.5 }}>
              No curatorial decisions recorded yet in this session. Every approval, reassignment, caliper calibration, and mask QC edit logs here automatically.
            </div>
          ) : (
            props.entries.map((entry, idx) => (
              <div
                key={`${entry.action_id ?? idx}-${entry.catalogNumber}`}
                className="panel-card"
                style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 11 }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", fontSize: 11.5, marginBottom: 3 }}>
                  <strong className="mono-num">{entry.catalogNumber}</strong>
                  <span className="status-badge info" style={{ fontSize: 10 }}>
                    {entry.action_type.replace(/_/g, " ")}
                  </span>
                </div>
                {entry.rationale && <div style={{ fontSize: 12 }}>{entry.rationale}</div>}
                <div className="muted" style={{ fontSize: 11, marginTop: 4 }}>
                  {entry.curator_name} {entry.curator_orcid ? `(${entry.curator_orcid})` : ""}
                  {entry.timestamp_utc ? ` • ${entry.timestamp_utc.slice(0, 19).replace("T", " ")}` : ""}
                </div>
              </div>
            ))
          )}
        </div>
      </div>
    </div>
  );
}
