import { useEffect, useRef, useState } from "react";
import { ChevronDown, FolderDown, Lock, Save, Settings, User } from "lucide-react";
import type { ResearcherProfile } from "../types/authAndProjectState";

interface UserProfileMenuPopoverProps {
  activeUser: ResearcherProfile | null;
  hasUsers: boolean;
  isLiveStudy: boolean;
  savingProject?: boolean;
  lastSavedAt?: string;
  onSaveProject?: () => Promise<unknown>;
  onExportPmproj?: () => Promise<void>;
  onOpenProfileSettings: () => void;
  onOpenAuthGate: () => void;
  onLockSwitchUser: () => Promise<void>;
}

export function UserProfileMenuPopover(props: UserProfileMenuPopoverProps) {
  const [open, setOpen] = useState(false);
  const wrapRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (!open) return;
    const onDoc = (e: MouseEvent) => {
      if (wrapRef.current && !wrapRef.current.contains(e.target as Node)) setOpen(false);
    };
    const onKey = (e: KeyboardEvent) => {
      if (e.key === "Escape") setOpen(false);
    };
    document.addEventListener("mousedown", onDoc);
    window.addEventListener("keydown", onKey);
    return () => {
      document.removeEventListener("mousedown", onDoc);
      window.removeEventListener("keydown", onKey);
    };
  }, [open]);

  if (!props.activeUser) {
    return (
      <button
        type="button"
        className="btn"
        data-testid="topbar-signin-btn"
        style={{ padding: "5px 10px", fontSize: 12 }}
        onClick={props.onOpenAuthGate}
      >
        <User size={13} /> {props.hasUsers ? "Sign In" : "Profiles"}
      </button>
    );
  }

  const initials = (props.activeUser.display_name || props.activeUser.username)
    .split(/\s+/)
    .slice(0, 2)
    .map((s) => s[0]?.toUpperCase() || "")
    .join("");

  return (
    <div ref={wrapRef} style={{ position: "relative", display: "inline-flex" }}>
      <button
        type="button"
        className="btn"
        data-testid="topbar-user-menu-btn"
        aria-haspopup="menu"
        aria-expanded={open}
        title={`Signed in as ${props.activeUser.display_name} (@${props.activeUser.username})`}
        style={{ padding: "4px 9px", fontSize: 12, gap: 6 }}
        onClick={() => setOpen((v) => !v)}
      >
        <span
          style={{
            width: 20,
            height: 20,
            borderRadius: 99,
            background: "var(--accent-soft)",
            border: "1px solid var(--accent-botanical)",
            color: "var(--accent-botanical)",
            fontSize: 10,
            fontWeight: 700,
            display: "inline-grid",
            placeItems: "center",
          }}
        >
          {initials || "R"}
        </span>
        <span style={{ maxWidth: 110, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
          {props.activeUser.display_name}
        </span>
        <ChevronDown size={12} aria-hidden="true" />
      </button>

      {open && (
        <div
          role="menu"
          data-testid="user-profile-popover"
          style={{
            position: "absolute",
            top: "calc(100% + 6px)",
            right: 0,
            zIndex: 60,
            minWidth: 245,
            padding: 10,
            borderRadius: 12,
            background: "var(--bg-panel)",
            border: "1px solid var(--border-strong)",
            boxShadow: "var(--shadow-floating)",
            display: "grid",
            gap: 6,
          }}
        >
          <div style={{ padding: "2px 4px 6px", borderBottom: "1px solid var(--border-subtle)" }}>
            <div style={{ fontWeight: 700, fontSize: 13 }}>{props.activeUser.display_name}</div>
            <div className="muted" style={{ fontSize: 11.5 }}>
              @{props.activeUser.username}
              {props.activeUser.herbarium_header ? ` • ${props.activeUser.herbarium_header}` : ""}
            </div>
            {props.lastSavedAt && props.isLiveStudy && (
              <div className="muted" style={{ fontSize: 10.5, marginTop: 2 }}>
                Project saved {props.lastSavedAt.replace("T", " ").replace("Z", " UTC")}
              </div>
            )}
          </div>

          {props.isLiveStudy && props.onSaveProject && (
            <button
              type="button"
              role="menuitem"
              className="btn"
              data-testid="usermenu-save-project-btn"
              disabled={props.savingProject}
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
              className="btn"
              data-testid="usermenu-export-pmproj-btn"
              disabled={props.savingProject}
              style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
              onClick={() => { void props.onExportPmproj?.(); setOpen(false); }}
            >
              <FolderDown size={13} /> Save Project File (.pmproj)…
            </button>
          )}

          <button
            type="button"
            role="menuitem"
            className="btn btn-ghost"
            data-testid="usermenu-profile-settings-btn"
            style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
            onClick={() => { props.onOpenProfileSettings(); setOpen(false); }}
          >
            <Settings size={13} /> Profile &amp; Password
          </button>

          <button
            type="button"
            role="menuitem"
            className="btn btn-warn"
            data-testid="usermenu-lock-switch-btn"
            style={{ justifyContent: "flex-start", padding: "6px 9px", fontSize: 12 }}
            onClick={() => { void props.onLockSwitchUser(); setOpen(false); }}
          >
            <Lock size={13} /> Lock / Switch Researcher
          </button>
        </div>
      )}
    </div>
  );
}
