import { Keyboard, X } from "lucide-react";
import { ModalShell } from "./ModalShell";

interface ShortcutsModalProps {
  open: boolean;
  onClose: () => void;
}

const SHORTCUT_GROUPS: Array<{ title: string; items: Array<{ keys: string[]; desc: string }> }> = [
  {
    title: "Global Studio Navigation",
    items: [
      { keys: ["Ctrl/⌘", "K"], desc: "Open Command Palette" },
      { keys: ["Ctrl/⌘", "B"], desc: "Toggle Collapsible Sidebar" },
      { keys: ["Ctrl/⌘", "Z"], desc: "Undo Last Curatorial Action" },
      { keys: ["?"], desc: "Show Keyboard Shortcuts" },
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
      { keys: ["←", "→"], desc: "Step Backward / Forward in Active Tutorial" },
    ],
  },
];

export function ShortcutsModal({ open, onClose }: ShortcutsModalProps) {
  return (
    <ModalShell open={open} ariaLabel="Keyboard Shortcuts" testId="shortcuts-modal" width="min(620px, 92vw)" onClose={onClose}>
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginBottom: 14 }}>
        <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
          <Keyboard size={18} color="var(--accent-botanical)" />
          <h2 style={{ margin: 0, fontSize: 17, fontWeight: 700 }}>Keyboard Shortcuts</h2>
        </div>
        <button type="button" className="icon-btn" aria-label="Close Shortcuts" onClick={onClose}>
          <X size={16} />
        </button>
      </div>
      <div style={{ display: "flex", flexDirection: "column", gap: 14 }}>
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
    </ModalShell>
  );
}
