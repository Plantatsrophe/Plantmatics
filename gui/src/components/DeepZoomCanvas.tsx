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

  useEffect(() => {
    setCaliperPts([]);
    setLastMeasure("");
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
        // ignore teardown errors in headless canvases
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
    } else {
      const p1 = caliperPts[0];
      const p2: [number, number] = [x, y];
      setCaliperPts([p1, p2]);
      const pxDist = Math.hypot(p2[0] - p1[0], p2[1] - p1[1]);
      const ppm = Number((pxDist / Math.max(0.1, knownMm)).toFixed(3));
      const mmLen = Number((pxDist / Math.max(0.1, props.voucher.pixels_per_mm)).toFixed(2));
      setLastMeasure(`${pxDist.toFixed(1)} px -> ${ppm} px/mm (or ${mmLen} mm @ calibrated scale)`);
      void props.onSaveCaliper(p1, p2, knownMm, ppm);
    }
  }

  function applyZoom(delta: number) {
    setZoomPct((z) => Math.max(50, Math.min(400, z + delta)));
    try {
      viewerRef.current?.viewport.zoomBy(delta > 0 ? 1.25 : 0.8);
    } catch {
      // fallback zoom state handled by CSS transform
    }
  }

  return (
    <section className="lightbox-stage" aria-label="Dark-Room Herbarium Sheet Lightbox">
      <div className="floating-hud" role="toolbar" aria-label="Lightbox Inspection Tools">
        <button
          type="button"
          className={`chip ${props.toolMode === "pan" ? "active" : ""}`}
          data-testid="pan-tool-btn"
          onClick={() => props.onChangeToolMode("pan")}
        >
          <Hand size={12} /> Pan
        </button>
        <button
          type="button"
          className={`chip ${props.toolMode === "caliper" ? "active" : ""}`}
          data-testid="caliper-tool-btn"
          onClick={() => props.onChangeToolMode("caliper")}
        >
          <Ruler size={12} /> {tr(props.locale, "caliperTool")}
        </button>
        <button
          type="button"
          className={`chip ${props.showMask ? "active" : ""}`}
          data-testid="mask-toggle-btn"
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
          <Scissors size={12} /> Flag Mask QC
        </button>
        <button
          type="button"
          className={`chip ${showMicro ? "active" : ""}`}
          data-testid="micro-strip-btn"
          onClick={() => setShowMicro((v) => !v)}
        >
          <Microscope size={12} /> Micro ({props.voucher.micro_images.length})
        </button>
      </div>

      {props.toolMode === "caliper" && (
        <div
          data-testid="caliper-hud"
          style={{
            position: "absolute",
            top: 52,
            left: "50%",
            transform: "translateX(-50%)",
            zIndex: 16,
            background: "rgba(20, 23, 26, 0.94)",
            border: "1px solid var(--stream-caution)",
            borderRadius: 8,
            padding: "5px 10px",
            display: "flex",
            alignItems: "center",
            gap: 8,
            fontSize: 11.5,
          }}
        >
          <span>Known Bar (mm):</span>
          <input
            type="number"
            className="input-ctrl mono-num"
            style={{ width: 64, padding: "2px 6px" }}
            value={knownMm}
            onChange={(e) => setKnownMm(Number(e.target.value) || 50)}
          />
          <span className="mono-num" data-testid="caliper-readout" style={{ color: "var(--stream-caution)" }}>
            {lastMeasure || "Click 2 points on scale bar or organ"}
          </span>
        </div>
      )}

      <div style={{ position: "relative", flex: 1, minHeight: 380, overflow: "hidden", display: "flex", alignItems: "center", justifyContent: "center" }}>
        <div ref={osdRef} style={{ position: "absolute", inset: 0, opacity: 0.01, pointerEvents: "none" }} />
        <img
          src={props.voucher.sheet_image_uri}
          alt={`Herbarium voucher ${props.voucher.catalogNumber} (${props.voucher.species_standardized})`}
          style={{
            maxHeight: "100%",
            maxWidth: "100%",
            objectFit: "contain",
            transform: `scale(${zoomPct / 100})`,
            transition: "transform 140ms ease",
            filter: props.showMask ? "none" : "saturate(0.92)",
          }}
        />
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
              x="28%"
              y="18%"
              width="44%"
              height="62%"
              rx="12"
              fill="rgba(0, 158, 115, 0.08)"
              stroke="#009E73"
              strokeWidth="2"
              strokeDasharray="7 5"
            />
          )}
          {caliperPts.length === 2 && (
            <line
              x1={caliperPts[0][0]}
              y1={caliperPts[0][1]}
              x2={caliperPts[1][0]}
              y2={caliperPts[1][1]}
              stroke="#E69F00"
              strokeWidth="3"
            />
          )}
          {caliperPts.map((pt, i) => (
            <circle key={i} cx={pt[0]} cy={pt[1]} r="5" fill="#E69F00" stroke="#0E1114" strokeWidth="2" />
          ))}
        </svg>
      </div>

      {showMicro && props.voucher.micro_images.length > 0 && (
        <div
          style={{
            display: "flex",
            gap: 10,
            padding: "8px 12px",
            background: "#13171C",
            borderTop: "1px solid #262E37",
            alignItems: "center",
          }}
        >
          <span className="muted" style={{ fontSize: 11, fontWeight: 600 }}>Layer B Micro-Organs:</span>
          {props.voucher.micro_images.map((m, idx) => (
            <div key={idx} style={{ display: "flex", alignItems: "center", gap: 8, background: "#1C2127", padding: "4px 8px", borderRadius: 6 }}>
              <img src={m.image_uri} alt={m.organ} style={{ width: 62, height: 42, borderRadius: 4, objectFit: "cover" }} />
              <div>
                <div style={{ fontSize: 11.5, fontWeight: 600 }}>{m.organ}</div>
                <div className="mono-num muted" style={{ fontSize: 10.5 }}>{m.magnification} calibrated</div>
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
          padding: "6px 12px",
          background: "#101317",
          borderTop: "1px solid #242C35",
          fontSize: 11.5,
        }}
      >
        <span className="mono-num">
          {props.voucher.catalogNumber} • {props.voucher.institutionCode} • Scale: {props.voucher.pixels_per_mm} px/mm
        </span>
        <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
          <button type="button" className="btn" aria-label="Zoom out" onClick={() => applyZoom(-25)}><ZoomOut size={12} /></button>
          <span className="mono-num">{zoomPct}%</span>
          <button type="button" className="btn" aria-label="Zoom in" onClick={() => applyZoom(25)}><ZoomIn size={12} /></button>
          <button type="button" className="btn" aria-label="Reset zoom" onClick={() => setZoomPct(100)}><RotateCcw size={12} /></button>
        </div>
      </div>
    </section>
  );
}
