import { EyeOff, Maximize2, RotateCcw, Tag, X } from "lucide-react";
import type { MicroOrganImage } from "../types/plantmatics";

export interface OrganRegion {
  id: string;
  label: string;
  zone: "basal" | "cauline" | "reproductive";
  x: number;
  y: number;
  w: number;
  h: number;
  excluded?: boolean;
}

export const DEFAULT_ORGAN_REGIONS: OrganRegion[] = [
  { id: "org_basal_1", label: "Basal Leaf #1", zone: "basal", x: 26, y: 54, w: 22, h: 24 },
  { id: "org_cauline_2", label: "Cauline Leaf #2", zone: "cauline", x: 46, y: 34, w: 20, h: 19 },
  { id: "org_repro_3", label: "Reproductive Organ #3", zone: "reproductive", x: 41, y: 14, w: 22, h: 16 },
];

export function zoneColor(zone: OrganRegion["zone"]): string {
  if (zone === "basal") return "#009E73";
  if (zone === "cauline") return "#56B4E9";
  return "#E69F00";
}

interface OrganQcPopoverProps {
  organ: OrganRegion;
  onToggleExclude: (id: string) => void;
  onChangeZone: (id: string, zone: OrganRegion["zone"]) => void;
  onClose: () => void;
}

export function OrganQcPopover({ organ, onToggleExclude, onChangeZone, onClose }: OrganQcPopoverProps) {
  return (
    <div
      className="organ-popover"
      data-testid="organ-qc-popover"
      style={{ left: `${Math.min(62, Math.max(8, organ.x))}%`, top: `${Math.min(68, Math.max(10, organ.y))}%` }}
      onClick={(e) => e.stopPropagation()}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 7 }}>
        <strong style={{ fontSize: 12 }}>{organ.label}</strong>
        <button type="button" className="icon-btn" style={{ width: 22, height: 22 }} aria-label="Close organ editor" onClick={onClose}>
          <X size={12} />
        </button>
      </div>
      <div style={{ display: "flex", gap: 4, marginBottom: 8, flexWrap: "wrap" }}>
        {(["basal", "cauline", "reproductive"] as const).map((z) => (
          <button
            key={z}
            type="button"
            className={`chip ${organ.zone === z ? "active" : ""}`}
            data-testid={`organ-zone-${z}`}
            style={{ fontSize: 10.5, padding: "2px 7px", borderColor: organ.zone === z ? zoneColor(z) : undefined }}
            onClick={() => onChangeZone(organ.id, z)}
          >
            <Tag size={10} /> {z}
          </button>
        ))}
      </div>
      <button
        type="button"
        className={`btn ${organ.excluded ? "btn-primary" : "btn-warn"}`}
        data-testid="organ-toggle-exclude-btn"
        style={{ width: "100%", padding: "5px 10px", fontSize: 11.5 }}
        onClick={() => onToggleExclude(organ.id)}
      >
        {organ.excluded ? <RotateCcw size={12} /> : <EyeOff size={12} />}
        {organ.excluded ? "Restore Organ to MFA" : "Exclude Damaged Organ"}
      </button>
    </div>
  );
}

interface FloatingMicroLoupeProps {
  micro: MicroOrganImage;
  swapped: boolean;
  onSwapMain: () => void;
  onClose: () => void;
}

export function FloatingMicroLoupe({ micro, swapped, onSwapMain, onClose }: FloatingMicroLoupeProps) {
  return (
    <div className="micro-loupe-card" data-testid="micro-loupe-card" onClick={(e) => e.stopPropagation()}>
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", padding: "7px 10px", borderBottom: "1px solid rgba(255,255,255,0.1)" }}>
        <div>
          <div style={{ fontSize: 12, fontWeight: 650, color: "#F7E3B8" }}>{micro.organ}</div>
          <div className="muted" style={{ fontSize: 10.5 }}>{micro.magnification} • Dissecting Scope</div>
        </div>
        <div style={{ display: "flex", gap: 4 }}>
          <button
            type="button"
            className="icon-btn"
            style={{ width: 24, height: 24 }}
            data-testid="micro-loupe-swap-btn"
            title={swapped ? "Return to full sheet" : "Inspect on main stage"}
            onClick={onSwapMain}
          >
            <Maximize2 size={12} />
          </button>
          <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Close micro loupe" onClick={onClose}>
            <X size={12} />
          </button>
        </div>
      </div>
      <div style={{ height: 148, background: "#090B0E", display: "flex", alignItems: "center", justifyContent: "center", overflow: "hidden" }}>
        <img src={micro.image_uri} alt={micro.organ} style={{ width: "100%", height: "100%", objectFit: "cover" }} />
      </div>
    </div>
  );
}

interface NavigatorMinimapProps {
  imageUri: string;
  zoomPct: number;
  panX: number;
  panY: number;
}

export function NavigatorMinimap({ imageUri, zoomPct, panX, panY }: NavigatorMinimapProps) {
  const frac = Math.min(1, 100 / Math.max(100, zoomPct));
  const boxW = Math.max(18, Math.round(frac * 100));
  const boxH = Math.max(18, Math.round(frac * 100));
  const left = Math.max(0, Math.min(100 - boxW, 50 - boxW / 2 - panX / 8));
  const top = Math.max(0, Math.min(100 - boxH, 50 - boxH / 2 - panY / 8));

  return (
    <div className="navigator-minimap" data-testid="lightbox-minimap" aria-hidden="true">
      <img src={imageUri} alt="" style={{ width: "100%", height: "100%", objectFit: "cover", opacity: 0.72 }} />
      <div
        style={{
          position: "absolute",
          left: `${left}%`,
          top: `${top}%`,
          width: `${boxW}%`,
          height: `${boxH}%`,
          border: "1.5px solid #D8A95B",
          background: "rgba(216, 169, 91, 0.16)",
          borderRadius: 2,
        }}
      />
    </div>
  );
}
