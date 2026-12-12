import { useEffect, useRef, useState } from "react";
import { Eye, EyeOff, Hand, Microscope, RotateCcw, Ruler, Scissors, ZoomIn, ZoomOut } from "lucide-react";
import OpenSeadragon from "openseadragon";
import { tr } from "../i18n/translations";
import type { LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface DeepZoomCanvasProps {
  voucher: SandboxVoucher;
  locale: LocaleCode;
  toolMode: "pan" | "caliper" | "mask_qc";
  showMask: boolean;
  onChangeToolMode: (m: "pan" | "caliper" | "mask_qc") => void;
  onToggleMask: () => void;
  onSaveCaliper: (p1: [number, number], p2: [number, number], knownMm: number, ppm: number) => Promise<void>;
  onExcludeMask: () => Promise<void>;
}

export function DeepZoomCanvas(props: DeepZoomCanvasProps) {
  const osdRef = useRef<HTMLDivElement>(null);
  const viewerRef = useRef<ReturnType<typeof OpenSeadragon> | null>(null);
  const [zoomPct, setZoomPct] = useState(100);
  const [showMicro, setShowMicro] = useState(true);
  const [caliperPts, setCaliperPts] = useState<Array<[number, number]>>([]);
  const [knownMm, setKnownMm] = useState(50);
  const [lastMeasure, setLastMeasure] = useState<string>("");
  const [midBadge, setMidBadge] = useState<string>("");

  useEffect(() => {
    setCaliperPts([]);
    setLastMeasure("");
    setMidBadge("");
    if (!osdRef.current) return;
    try {
      viewerRef.current?.destroy();
      const v = OpenSeadragon({
        element: osdRef.current,
        showNavigationControl: false,
        minZoomImageRatio: 0.6,
        maxZoomPixelRatio: 6,
        tileSources: { type: "image", url: props.voucher.sheet_image_uri },
      });
      viewerRef.current = v;
    } catch {
      viewerRef.current = null;
    }
    return () => {
      try {
        viewerRef.current?.destroy();
      } catch {
        // ignore teardown errors
      }
      viewerRef.current = null;
    };
  }, [props.voucher.catalogNumber, props.voucher.sheet_image_uri]);

  function handleOverlayClick(e: React.MouseEvent<SVGSVGElement>) {
    if (props.toolMode !== "caliper") return;
    const rect = e.currentTarget.getBoundingClientRect();
    const x = Math.round(e.clientX - rect.left);
    const y = Math.round(e.clientY - rect.top);
    if (caliperPts.length === 0 || caliperPts.length >= 2) {
      setCaliperPts([[x, y]]);
      setLastMeasure("Click second scale endpoint...");
      setMidBadge("");
    } else {
      const p1 = caliperPts[0];
      const p2: [number, number] = [x, y];
      setCaliperPts([p1, p2]);
      const pxDist = Math.hypot(p2[0] - p1[0], p2[1] - p1[1]);
      const ppm = Number((pxDist / Math.max(0.1, knownMm)).toFixed(3));
      const mmLen = Number((pxDist / Math.max(0.1, props.voucher.pixels_per_mm)).toFixed(1));
      setLastMeasure(`${pxDist.toFixed(1)} px • ${ppm} px/mm (${mmLen} mm @ calibrated scale)`);
      setMidBadge(`${mmLen} mm • ${ppm} px/mm`);
      void props.onSaveCaliper(p1, p2, knownMm, ppm);
    }
  }

  function applyZoom(delta: number) {
    setZoomPct((z) => Math.max(50, Math.min(400, z + delta)));
    try {
      viewerRef.current?.viewport.zoomBy(delta > 0 ? 1.25 : 0.8);
    } catch {
      // fallback zoom uses CSS transform
    }
  }

  // Compute perpendicular vernier caliper end-cap vectors
  let vernier: { p1a: [number, number]; p1b: [number, number]; p2a: [number, number]; p2b: [number, number]; mid: [number, number] } | null = null;
  if (caliperPts.length === 2) {
    const [p1, p2] = caliperPts;
    const dx = p2[0] - p1[0];
    const dy = p2[1] - p1[1];
    const len = Math.max(1, Math.hypot(dx, dy));
    const nx = (-dy / len) * 11;
    const ny = (dx / len) * 11;
    vernier = {
      p1a: [p1[0] - nx, p1[1] - ny],
      p1b: [p1[0] + nx, p1[1] + ny],
      p2a: [p2[0] - nx, p2[1] - ny],
      p2b: [p2[0] + nx, p2[1] + ny],
      mid: [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2],
    };
  }

  return (
    <section className="lightbox-stage" aria-label="Dark-Room Herbarium Sheet Lightbox">
      <div className="floating-hud" role="toolbar" aria-label="Lightbox Inspection Tools">
        <button
          type="button"
          className={`chip ${props.toolMode === "pan" ? "active" : ""}`}
          data-testid="pan-tool-btn"
          aria-pressed={props.toolMode === "pan"}
          onClick={() => props.onChangeToolMode("pan")}
        >
          <Hand size={12} /> Pan
        </button>
        <button
          type="button"
          className={`chip ${props.toolMode === "caliper" ? "active" : ""}`}
          data-testid="caliper-tool-btn"
          aria-pressed={props.toolMode === "caliper"}
          onClick={() => props.onChangeToolMode("caliper")}
        >
          <Ruler size={12} /> {tr(props.locale, "caliperTool")}
        </button>
        <button
          type="button"
          className={`chip ${props.showMask ? "active" : ""}`}
          data-testid="mask-toggle-btn"
          aria-pressed={props.showMask}
          onClick={props.onToggleMask}
        >
          {props.showMask ? <Eye size={12} /> : <EyeOff size={12} />} {tr(props.locale, "maskOverlay")}
        </button>
        <button
          type="button"
          className="chip"
          data-testid="mask-qc-exclude-btn"
          onClick={() => void props.onExcludeMask()}
        >
          <Scissors size={12} /> Flag Mask
        </button>
        <button
          type="button"
          className={`chip ${showMicro ? "active" : ""}`}
          data-testid="micro-strip-btn"
          aria-pressed={showMicro}
          onClick={() => setShowMicro((v) => !v)}
        >
          <Microscope size={12} /> Detail ({props.voucher.micro_images.length})
        </button>
      </div>

      {props.toolMode === "caliper" && (
        <div
          data-testid="caliper-hud"
          style={{
            position: "absolute",
            top: 56,
            left: "50%",
            transform: "translateX(-50%)",
            zIndex: 16,
            background: "rgba(16, 20, 25, 0.94)",
            border: "1px solid rgba(216, 169, 91, 0.65)",
            borderRadius: 10,
            padding: "6px 12px",
            display: "flex",
            alignItems: "center",
            gap: 8,
            fontSize: 12,
            boxShadow: "var(--shadow-floating)",
          }}
        >
          <span>Reference Bar (mm):</span>
          <input
            type="number"
            className="input-ctrl mono-num"
            style={{ width: 64, padding: "2px 7px" }}
            value={knownMm}
            onChange={(e) => setKnownMm(Number(e.target.value) || 50)}
          />
          <span className="mono-num" data-testid="caliper-readout" style={{ color: "var(--accent-type-gold)" }}>
            {lastMeasure || "Click 2 endpoints across the mounted scale bar"}
          </span>
        </div>
      )}

      <div style={{ position: "relative", flex: 1, minHeight: 380, overflow: "hidden", display: "flex", alignItems: "center", justifyContent: "center", padding: 18 }}>
        <div ref={osdRef} style={{ position: "absolute", inset: 0, opacity: 0.01, pointerEvents: "none" }} />
        <div className="archival-mat" style={{ transform: `scale(${zoomPct / 100})`, transition: "transform 160ms ease" }}>
          <img
            src={props.voucher.sheet_image_uri}
            alt={`Herbarium voucher ${props.voucher.catalogNumber} (${props.voucher.species_standardized})`}
            style={{
              maxHeight: "62vh",
              maxWidth: "100%",
              objectFit: "contain",
              borderRadius: 3,
              display: "block",
            }}
          />
        </div>

        <svg
          data-testid="caliper-interactive-layer"
          onClick={handleOverlayClick}
          style={{
            position: "absolute",
            inset: 0,
            width: "100%",
            height: "100%",
            cursor: props.toolMode === "caliper" ? "crosshair" : "grab",
          }}
        >
          {props.showMask && (
            <rect
              x="29%"
              y="18%"
              width="42%"
              height="62%"
              rx="12"
              fill="rgba(0, 158, 115, 0.07)"
              stroke="#009E73"
              strokeWidth="2"
              strokeDasharray="7 5"
            />
          )}
          {vernier && (
            <g data-testid="vernier-caliper-graphic">
              <line x1={caliperPts[0][0]} y1={caliperPts[0][1]} x2={caliperPts[1][0]} y2={caliperPts[1][1]} stroke="#D8A95B" strokeWidth="2.6" />
              <line x1={vernier.p1a[0]} y1={vernier.p1a[1]} x2={vernier.p1b[0]} y2={vernier.p1b[1]} stroke="#D8A95B" strokeWidth="2.6" />
              <line x1={vernier.p2a[0]} y1={vernier.p2a[1]} x2={vernier.p2b[0]} y2={vernier.p2b[1]} stroke="#D8A95B" strokeWidth="2.6" />
              {midBadge && (
                <g transform={`translate(${vernier.mid[0]}, ${vernier.mid[1] - 20})`}>
                  <rect x="-78" y="-13" width="156" height="24" rx="12" fill="rgba(16,20,25,0.92)" stroke="#D8A95B" strokeWidth="1.2" />
                  <text x="0" y="3" textAnchor="middle" fill="#F7E3B8" fontSize="11" fontWeight="600" fontFamily="monospace">
                    {midBadge}
                  </text>
                </g>
              )}
            </g>
          )}
          {caliperPts.map((pt, i) => (
            <circle key={i} cx={pt[0]} cy={pt[1]} r="4.5" fill="#D8A95B" stroke="#0B0D10" strokeWidth="1.8" />
          ))}
        </svg>
      </div>

      {showMicro && props.voucher.micro_images.length > 0 && (
        <div
          style={{
            display: "flex",
            gap: 10,
            padding: "8px 14px",
            background: "#12161B",
            borderTop: "1px solid rgba(255,255,255,0.08)",
            alignItems: "center",
          }}
        >
          <span className="muted" style={{ fontSize: 11, fontWeight: 600 }}>Detail Views:</span>
          {props.voucher.micro_images.map((m, idx) => (
            <div key={idx} style={{ display: "flex", alignItems: "center", gap: 9, background: "#1A2027", padding: "5px 9px", borderRadius: 8 }}>
              <img src={m.image_uri} alt={m.organ} style={{ width: 62, height: 42, borderRadius: 5, objectFit: "cover" }} />
              <div>
                <div style={{ fontSize: 12, fontWeight: 600 }}>{m.organ}</div>
                <div className="muted" style={{ fontSize: 10.5 }}>{m.magnification}</div>
              </div>
            </div>
          ))}
        </div>
      )}

      <div
        style={{
          display: "flex",
          alignItems: "center",
          justifyContent: "space-between",
          padding: "7px 14px",
          background: "#0E1115",
          borderTop: "1px solid rgba(255,255,255,0.07)",
          fontSize: 11.5,
        }}
      >
        <span className="mono-num">
          {props.voucher.catalogNumber} • {props.voucher.institutionCode} • Scale {props.voucher.pixels_per_mm} px/mm
        </span>
        <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Zoom out" onClick={() => applyZoom(-25)}><ZoomOut size={13} /></button>
          <span className="mono-num">{zoomPct}%</span>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Zoom in" onClick={() => applyZoom(25)}><ZoomIn size={13} /></button>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Reset zoom" onClick={() => setZoomPct(100)}><RotateCcw size={13} /></button>
        </div>
      </div>
    </section>
  );
}
