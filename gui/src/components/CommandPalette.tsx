import { useEffect, useRef, useState } from "react";
import { Search, X } from "lucide-react";
import { ModalShell } from "./ModalShell";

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
  const [selectedIdx, setSelectedIdx] = useState(0);
  const [recentIds, setRecentIds] = useState<string[]>([]);
  const inputRef = useRef<HTMLInputElement>(null);

  useEffect(() => {
    if (open) {
      setQuery("");
      setSelectedIdx(0);
      window.setTimeout(() => inputRef.current?.focus(), 20);
    }
  }, [open]);

  const q = query.trim().toLowerCase();
  const baseMatches = commands.filter(
    (c) => !q || c.label.toLowerCase().includes(q) || c.group.toLowerCase().includes(q),
  );
  const matches = !q && recentIds.length > 0
    ? [
        ...recentIds
          .map((id) => baseMatches.find((c) => c.id === id))
          .filter((c): c is PaletteCommand => Boolean(c))
          .map((c) => ({ ...c, group: "Recent" })),
        ...baseMatches.filter((c) => !recentIds.includes(c.id)),
      ]
    : baseMatches;

  useEffect(() => {
    setSelectedIdx(0);
  }, [query]);

  function executeCommand(cmd: PaletteCommand) {
    setRecentIds((prev) => [cmd.id, ...prev.filter((id) => id !== cmd.id)].slice(0, 3));
    cmd.run();
    onClose();
  }

  return (
    <ModalShell
      open={open}
      ariaLabel="Plantmatics Command Palette"
      testId="command-palette-dialog"
      width="min(620px, 92vw)"
      onClose={onClose}
    >
      <div style={{ display: "flex", alignItems: "center", gap: 8, marginBottom: 12 }}>
        <Search size={15} color="var(--text-muted)" aria-hidden="true" />
        <input
          ref={inputRef}
          className="input-ctrl"
          data-testid="command-palette-input"
          style={{ flex: 1 }}
          placeholder="Jump to workspace, tutorial, shortcut, or action..."
          value={query}
          onChange={(e) => setQuery(e.target.value)}
          onKeyDown={(e) => {
            if (e.key === "ArrowDown") {
              e.preventDefault();
              setSelectedIdx((i) => Math.min(Math.max(0, matches.length - 1), i + 1));
            } else if (e.key === "ArrowUp") {
              e.preventDefault();
              setSelectedIdx((i) => Math.max(0, i - 1));
            } else if (e.key === "Enter" && matches.length > 0) {
              e.preventDefault();
              executeCommand(matches[Math.min(selectedIdx, matches.length - 1)]);
            }
          }}
        />
        <button type="button" className="icon-btn" aria-label="Close command palette" onClick={onClose}>
          <X size={14} />
        </button>
      </div>

      <div style={{ display: "flex", flexDirection: "column", gap: 3, maxHeight: 340, overflowY: "auto" }}>
        {matches.map((cmd, idx) => (
          <button
            key={`${cmd.group}-${cmd.id}`}
            type="button"
            className={`palette-row ${idx === selectedIdx ? "selected" : ""}`}
            data-testid={`palette-cmd-${cmd.id}`}
            onMouseEnter={() => setSelectedIdx(idx)}
            onClick={() => executeCommand(cmd)}
          >
            <span>
              <span className="muted" style={{ marginRight: 8, fontSize: 11, fontWeight: 600 }}>
                {cmd.group}
              </span>
              {cmd.label}
            </span>
            {cmd.shortcut && <span className="kbd-pill">{cmd.shortcut}</span>}
          </button>
        ))}
        {matches.length === 0 && <div className="muted" style={{ padding: 12 }}>No matching commands.</div>}
      </div>

      <div className="muted" style={{ fontSize: 11, marginTop: 10, display: "flex", gap: 12 }}>
        <span><span className="kbd-pill">↑</span> <span className="kbd-pill">↓</span> Navigate</span>
        <span><span className="kbd-pill">↵</span> Execute</span>
        <span><span className="kbd-pill">Esc</span> Close</span>
      </div>
    </ModalShell>
  );
}
