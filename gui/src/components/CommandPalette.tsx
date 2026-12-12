import { useEffect, useRef, useState } from "react";
import { Search, X } from "lucide-react";

export interface PaletteCommand {
  id: string;
  group: string;
  label: string;
  shortcut?: string;
  run: () => void;
}

interface CommandPaletteProps {
  open: boolean;
  commands: PaletteCommand[];
  onClose: () => void;
}

export function CommandPalette({ open, commands, onClose }: CommandPaletteProps) {
  const [query, setQuery] = useState("");
  const inputRef = useRef<HTMLInputElement>(null);

  useEffect(() => {
    if (open) {
      setQuery("");
      setTimeout(() => inputRef.current?.focus(), 10);
    }
  }, [open]);

  if (!open) return null;

  const q = query.trim().toLowerCase();
  const matches = commands.filter(
    (c) => !q || c.label.toLowerCase().includes(q) || c.group.toLowerCase().includes(q),
  );

  return (
    <div
      className="modal-backdrop"
      role="dialog"
      aria-modal="true"
      aria-label="Plantmatics Command Palette"
      data-testid="command-palette-dialog"
      onClick={onClose}
    >
      <div className="modal-card" onClick={(e) => e.stopPropagation()}>
        <div style={{ display: "flex", alignItems: "center", gap: 8, marginBottom: 10 }}>
          <Search size={15} color="var(--text-muted)" aria-hidden="true" />
          <input
            ref={inputRef}
            className="input-ctrl"
            data-testid="command-palette-input"
            style={{ flex: 1 }}
            placeholder="Jump to workspace, tutorial, theme, or curator hotkey..."
            value={query}
            onChange={(e) => setQuery(e.target.value)}
            onKeyDown={(e) => {
              if (e.key === "Escape") onClose();
              if (e.key === "Enter" && matches.length > 0) {
                matches[0].run();
                onClose();
              }
            }}
          />
          <button type="button" className="btn" aria-label="Close command palette" onClick={onClose}>
            <X size={14} />
          </button>
        </div>

        <div style={{ display: "flex", flexDirection: "column", gap: 5 }}>
          {matches.map((cmd) => (
            <button
              key={cmd.id}
              type="button"
              className="btn"
              data-testid={`palette-cmd-${cmd.id}`}
              style={{ justifyContent: "space-between", width: "100%", textAlign: "left" }}
              onClick={() => {
                cmd.run();
                onClose();
              }}
            >
              <span>
                <span className="muted" style={{ marginRight: 8, fontSize: 11 }}>
                  [{cmd.group}]
                </span>
                {cmd.label}
              </span>
              {cmd.shortcut && (
                <span className="mono-num muted" style={{ fontSize: 11 }}>
                  {cmd.shortcut}
                </span>
              )}
            </button>
          ))}
          {matches.length === 0 && <div className="muted">No matching commands.</div>}
        </div>
      </div>
    </div>
  );
}
