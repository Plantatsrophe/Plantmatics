import { useState } from "react";
import { Check, Copy, Edit2, FolderDown, FolderOpen, Trash2, X } from "lucide-react";
import type { StudySummary } from "../hooks/useSessionPersistence";
import { formatBauplanLabel } from "../utils/formatters";
import { formatGeographicScopeBadge, formatTaxonScopeBadge } from "../utils/projectScope";

interface WelcomeHubStudyCardProps {
  study: StudySummary;
  active: boolean;
  onSelect: (study: StudySummary) => void;
  onReveal: (path: string) => void;
  onRename?: (studyId: string, newName: string) => Promise<void>;
  onDuplicate?: (studyId: string) => Promise<void>;
  onExportPmproj?: (studyId: string, studyName: string) => Promise<void>;
  onDelete?: (studyId: string) => Promise<void>;
}

export function WelcomeHubStudyCard(props: WelcomeHubStudyCardProps) {
  const { study: st, active } = props;
  const [renaming, setRenaming] = useState(false);
  const [draftName, setDraftName] = useState(st.name);
  const [confirmDelete, setConfirmDelete] = useState(false);
  const [busy, setBusy] = useState(false);

  async function saveRename() {
    const clean = draftName.trim();
    if (!clean || !props.onRename) {
      setRenaming(false);
      return;
    }
    setBusy(true);
    try {
      await props.onRename(st.study_id, clean);
      setRenaming(false);
    } finally {
      setBusy(false);
    }
  }

  return (
    <article
      className="panel-card"
      data-testid={`study-card-${st.study_id}`}
      style={{
        background: active ? "var(--accent-soft)" : "var(--bg-canvas)",
        borderColor: active ? "var(--accent-botanical)" : "var(--border-subtle)",
        boxShadow: "none",
        display: "flex",
        flexDirection: "column",
        gap: 6,
        padding: 14,
      }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
        {renaming ? (
          <div style={{ display: "flex", gap: 4, flex: 1, minWidth: 0 }}>
            <input
              className="input-ctrl"
              data-testid={`study-rename-input-${st.study_id}`}
              style={{ padding: "3px 7px", fontSize: 12.5, flex: 1 }}
              value={draftName}
              onChange={(e) => setDraftName(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === "Enter") void saveRename();
                if (e.key === "Escape") setRenaming(false);
              }}
            />
            <button type="button" className="icon-btn" style={{ width: 26, height: 26 }} disabled={busy} aria-label="Save study name" onClick={() => void saveRename()}>
              <Check size={12} />
            </button>
            <button type="button" className="icon-btn" style={{ width: 26, height: 26 }} aria-label="Cancel rename" onClick={() => setRenaming(false)}>
              <X size={12} />
            </button>
          </div>
        ) : (
          <strong style={{ fontSize: 14, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>{st.name}</strong>
        )}
        <span className="taxon-serif chip active" style={{ flexShrink: 0 }}>
          {formatTaxonScopeBadge(st.target_genus, st.target_species, st.target_family, st.target_genera)}
        </span>
      </div>
      <div className="muted" style={{ fontSize: 11.5 }}>
        {formatGeographicScopeBadge(st.geographic_scope, st.countries, st.states_provinces, st.tdwg_regions)} • {formatBauplanLabel(st.bauplan_id)} • Updated {st.updated_at.slice(0, 10)}
      </div>

      {confirmDelete ? (
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 6, marginTop: 6, padding: "6px 8px", borderRadius: 8, background: "rgba(213,94,0,0.12)", border: "1px solid rgba(213,94,0,0.35)" }}>
          <span style={{ fontSize: 11.5 }}>Delete study folder?</span>
          <div style={{ display: "flex", gap: 5 }}>
            <button type="button" className="btn btn-ghost" style={{ padding: "3px 8px", fontSize: 11 }} onClick={() => setConfirmDelete(false)}>Cancel</button>
            <button
              type="button"
              className="btn btn-warn"
              data-testid={`study-confirm-delete-${st.study_id}`}
              style={{ padding: "3px 8px", fontSize: 11 }}
              disabled={busy}
              onClick={async () => {
                if (!props.onDelete) return;
                setBusy(true);
                try { await props.onDelete(st.study_id); } finally { setBusy(false); setConfirmDelete(false); }
              }}
            >
              Delete
            </button>
          </div>
        </div>
      ) : (
        <div style={{ display: "flex", gap: 6, marginTop: 6, flexWrap: "wrap" }}>
          <button type="button" className="btn btn-primary" style={{ flex: 1, padding: "6px 10px", fontSize: 12 }} onClick={() => props.onSelect(st)}>
            Open Study
          </button>
          <button type="button" className="icon-btn" style={{ width: 30, height: 30 }} title="Reveal study folder" aria-label={`Reveal folder for ${st.name}`} onClick={() => props.onReveal(st.study_dir)}>
            <FolderOpen size={13} />
          </button>
          {props.onExportPmproj && (
            <button
              type="button"
              className="icon-btn"
              style={{ width: 30, height: 30 }}
              data-testid={`study-export-pmproj-btn-${st.study_id}`}
              title="Save Project File (.pmproj)"
              aria-label={`Save .pmproj file for ${st.name}`}
              disabled={busy}
              onClick={async () => {
                setBusy(true);
                try { await props.onExportPmproj?.(st.study_id, st.name); } finally { setBusy(false); }
              }}
            >
              <FolderDown size={13} />
            </button>
          )}
          {props.onRename && (
            <button type="button" className="icon-btn" style={{ width: 30, height: 30 }} data-testid={`study-rename-btn-${st.study_id}`} title="Rename study" aria-label={`Rename ${st.name}`} onClick={() => { setDraftName(st.name); setRenaming(true); }}>
              <Edit2 size={13} />
            </button>
          )}
          {props.onDuplicate && (
            <button
              type="button"
              className="icon-btn"
              style={{ width: 30, height: 30 }}
              data-testid={`study-duplicate-btn-${st.study_id}`}
              title="Duplicate study"
              aria-label={`Duplicate ${st.name}`}
              disabled={busy}
              onClick={async () => {
                setBusy(true);
                try { await props.onDuplicate?.(st.study_id); } finally { setBusy(false); }
              }}
            >
              <Copy size={13} />
            </button>
          )}
          {props.onDelete && (
            <button type="button" className="icon-btn" style={{ width: 30, height: 30 }} data-testid={`study-delete-btn-${st.study_id}`} title="Delete study" aria-label={`Delete ${st.name}`} onClick={() => setConfirmDelete(true)}>
              <Trash2 size={13} />
            </button>
          )}
        </div>
      )}
    </article>
  );
}
