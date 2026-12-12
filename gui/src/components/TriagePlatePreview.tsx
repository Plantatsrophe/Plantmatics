import { useRef, useState } from "react";
import { Download } from "lucide-react";
import type { SandboxVoucher } from "../types/plantmatics";

interface TriagePlatePreviewProps {
  activeGenus: string;
  vouchers: SandboxVoucher[];
  minX: number;
  maxX: number;
  minY: number;
  maxY: number;
  minLon: number;
  maxLon: number;
  minLat: number;
  maxLat: number;
  colorOf: (taxon: string) => string;
  onToast?: (msg: string) => void;
}

export function TriagePlatePreview(props: TriagePlatePreviewProps) {
  const [plateKind, setPlateKind] = useState<"synthesis" | "niche" | "morph">("synthesis");
  const plateSvgRef = useRef<SVGSVGElement>(null);

  function handleSavePlate() {
    const svgEl = plateSvgRef.current;
    if (!svgEl) return;
    const serialized = new XMLSerializer().serializeToString(svgEl);
    const blob = new Blob([serialized], { type: "image/svg+xml;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `Figure_7A_${props.activeGenus}_${plateKind}_300dpi.svg`;
    a.click();
    URL.revokeObjectURL(url);
    props.onToast?.(`Exported ${props.activeGenus} publication plate (${plateKind}).`);
  }

  return (
    <section className="reading-sheet" data-testid="publication-plate-300dpi">
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10, marginBottom: 14 }}>
        <div>
          <h2 style={{ margin: 0, fontFamily: "var(--font-serif)" }}>
            Figure 7A. Integrative Taxonomic Synthesis Plate (<span className="taxon-serif">{props.activeGenus}</span>)
          </h2>
          <div style={{ fontSize: 12, color: "var(--reading-muted)" }}>
            300-DPI Manuscript Specification • Okabe-Ito Palette • ICN Italics • Double-Ringed Type Symbols
          </div>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
          <select
            className="select-ctrl"
            aria-label="Select publication plate"
            style={{ background: "#FFFFFF", color: "#1B2025", borderColor: "#C9BDA4" }}
            value={plateKind}
            onChange={(e) => setPlateKind(e.target.value as typeof plateKind)}
          >
            <option value="synthesis">Plate 7A: Morphospace + Range</option>
            <option value="niche">Plate 5A: Rhizosphere Niche</option>
            <option value="morph">Plate 4B: Dual-Stream MFA</option>
          </select>
          <button type="button" className="btn btn-primary" data-testid="save-300dpi-plate-btn" onClick={handleSavePlate}>
            <Download size={14} /> Export Plate
          </button>
        </div>
      </div>
      <svg ref={plateSvgRef} viewBox="0 0 820 300" style={{ width: "100%", maxHeight: 360, background: "#FFFFFF", border: "1px solid #D4CEC2", borderRadius: 8 }}>
        <text x="20" y="24" fontSize="13" fontWeight="700" fill="#1B2025">
          {plateKind === "niche" ? "A. Edaphic & Climate PCA Space" : "A. Multivariate Morphospace (EFA + ECT + Micro MFA)"}
        </text>
        <text x="430" y="24" fontSize="13" fontWeight="700" fill="#1B2025">B. Equal-Area Geographic Distribution</text>
        <rect x="20" y="36" width="370" height="238" fill="#FAF9F6" stroke="#222" strokeWidth="1" />
        <rect x="430" y="36" width="370" height="238" fill="#FAF9F6" stroke="#222" strokeWidth="1" />
        {props.vouchers.map((v) => {
          const col = props.colorOf(v.species_standardized);
          return (
            <g key={v.catalogNumber}>
              <circle
                cx={20 + ((v.PC1 - props.minX) / Math.max(0.1, props.maxX - props.minX)) * 340 + 15}
                cy={260 - ((v.PC2 - props.minY) / Math.max(0.1, props.maxY - props.minY)) * 205}
                r="5"
                fill="none"
                stroke={col}
                strokeWidth="2"
              />
              <circle
                cx={430 + ((v.decimalLongitude - props.minLon) / Math.max(0.1, props.maxLon - props.minLon)) * 340 + 15}
                cy={260 - ((v.decimalLatitude - props.minLat) / Math.max(0.1, props.maxLat - props.minLat)) * 205}
                r="5"
                fill="none"
                stroke={col}
                strokeWidth="2"
              />
            </g>
          );
        })}
      </svg>
    </section>
  );
}
