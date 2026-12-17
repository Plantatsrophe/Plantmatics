import { useEffect, useRef, useState } from "react";
import { ClipboardList, Columns2, Crosshair, Eye, EyeOff, Hand, Link2, Microscope, RotateCcw, Ruler, Scissors, Sparkles, ZoomIn, ZoomOut } from "lucide-react";
import { tr } from "../i18n/translations";
import type { VisionPreviewResult } from "../api/visionPreviewApi";
import type { LocaleCode, MicroOrganImage, SandboxVoucher } from "../types/plantmatics";
import { resolveMediaUrl } from "../utils/mediaUrl";
import { LandmarkBenchDrawer, type BenchTraitEntry, type PlacedLandmark } from "./LandmarkBenchDrawer";
import { LightboxOrganMasksSvg } from "./LightboxOrganMasksSvg";
import { VisionPreviewOverlaySvg } from "./VisionPreviewOverlaySvg";
import {
  FloatingMicroLoupe,
  getBauplanOrganConfig,
  NavigatorMinimap,
  OrganQcPopover,
  type OrganRegion,
} from "./LightboxOverlays";

interface DeepZoomCanvasProps {
  voucher: SandboxVoucher;
  holotypeVoucher: SandboxVoucher | null;
  activeBauplanId?: string;
  locale: LocaleCode;
  toolMode: "pan" | "caliper" | "landmark" | "mask_qc";
  showMask: boolean;
  compareType: boolean;
  onChangeToolMode: (m: "pan" | "caliper" | "landmark" | "mask_qc") => void;
  onToggleMask: () => void;
  onToggleCompareType: () => void;
  onSaveCaliper: (p1: [number, number], p2: [number, number], knownMm: number, ppm: number) => Promise<void>;
  onExcludeMask: (organId?: string, detail?: string) => Promise<void>;
  onOverrideOrganZone: (organId: string, zone: string) => Promise<void>;
  onSaveLandmarks?: (landmarks: PlacedLandmark[]) => Promise<void>;
  onSaveBenchTraits?: (entries: BenchTraitEntry[]) => Promise<void>;
  visionPreview?: VisionPreviewResult | null;
  liveVisionBusy?: boolean;
  onRunLiveVision?: () => void;
}

export function DeepZoomCanvas(props: DeepZoomCanvasProps) {
  const bauplanCfg = getBauplanOrganConfig(props.activeBauplanId);
  const stageRef = useRef<HTMLDivElement>(null);
  const [zoomPct, setZoomPct] = useState(100);
  const [pan, setPan] = useState<{ x: number; y: number }>({ x: 0, y: 0 });
  const [dragging, setDragging] = useState(false);
  const dragStartRef = useRef<{ mx: number; my: number; px: number; py: number } | null>(null);
  const [syncSplit, setSyncSplit] = useState(true);
  const [showMicroStrip, setShowMicroStrip] = useState(true);
  const [activeMicro, setActiveMicro] = useState<MicroOrganImage | null>(null);
  const [swapMicroToStage, setSwapMicroToStage] = useState(false);
  const [organs, setOrgans] = useState<OrganRegion[]>(() =>
    props.voucher.organ_regions?.length ? props.voucher.organ_regions.map((o) => ({ ...o })) : [],
  );
  const [imgNaturalSize, setImgNaturalSize] = useState<{ w: number; h: number }>({ w: 1000, h: 1400 });
  const [selectedOrganId, setSelectedOrganId] = useState<string>("");
  const [caliperPts, setCaliperPts] = useState<Array<[number, number]>>([]);
  const [landmarks, setLandmarks] = useState<PlacedLandmark[]>([]);
  const [drawerOpen, setDrawerOpen] = useState(false);
  const [drawerTab, setDrawerTab] = useState<"landmarks" | "bench">("landmarks");
  const [knownMm, setKnownMm] = useState(50);
  const [lastMeasure, setLastMeasure] = useState<string>("");
  const [midBadge, setMidBadge] = useState<string>("");

  useEffect(() => {
    setZoomPct(100);
    setPan({ x: 0, y: 0 });
    setCaliperPts([]);
    setLandmarks([]);
    setLastMeasure("");
    setMidBadge("");
    setSelectedOrganId("");
    setActiveMicro(null);
    setSwapMicroToStage(false);
    setOrgans(
      props.voucher.organ_regions?.length
        ? props.voucher.organ_regions.map((o) => ({ ...o }))
        : [],
    );
  }, [props.voucher.catalogNumber, props.activeBauplanId, props.voucher.organ_regions]);

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      if (e.code === "Space") {
        e.preventDefault();
        setZoomPct(100);
        setPan({ x: 0, y: 0 });
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  function applyZoom(delta: number) {
    setZoomPct((z) => {
      const next = Math.max(50, Math.min(600, z + delta));
      if (next <= 100) setPan({ x: 0, y: 0 });
      return next;
    });
  }

  function handleWheel(e: React.WheelEvent<HTMLDivElement>) {
    e.preventDefault();
    applyZoom(e.deltaY < 0 ? 25 : -25);
  }

  function handlePointerDown(e: React.PointerEvent<HTMLDivElement>) {
    if (props.toolMode !== "pan" || e.button !== 0) return;
    if ((e.target as HTMLElement | null)?.closest("button, input, select, .organ-popover, .micro-loupe-card")) return;
    setDragging(true);
    dragStartRef.current = { mx: e.clientX, my: e.clientY, px: pan.x, py: pan.y };
  }

  function handlePointerMove(e: React.PointerEvent<HTMLDivElement>) {
    if (!dragging || !dragStartRef.current) return;
    const dx = e.clientX - dragStartRef.current.mx;
    const dy = e.clientY - dragStartRef.current.my;
    setPan({ x: dragStartRef.current.px + dx, y: dragStartRef.current.py + dy });
  }

  function handlePointerUp() {
    setDragging(false);
    dragStartRef.current = null;
  }

  function handleOverlayClick(e: React.MouseEvent<SVGSVGElement>) {
    setSelectedOrganId("");
    const rect = e.currentTarget.getBoundingClientRect();
    const x = Math.round(((e.clientX - rect.left) / Math.max(1, rect.width)) * imgNaturalSize.w);
    const y = Math.round(((e.clientY - rect.top) / Math.max(1, rect.height)) * imgNaturalSize.h);
    if (props.toolMode === "landmark") {
      setLandmarks((prev) => {
        const idx = prev.length + 1;
        const name = bauplanCfg.defaultLandmarks[idx - 1] || `Landmark ${idx}`;
        return [...prev, { index: idx, name, x, y }];
      });
      setDrawerTab("landmarks");
      setDrawerOpen(true);
      return;
    }
    if (props.toolMode !== "caliper") return;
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
      const mmLen = Number((pxDist / Math.max(0.1, props.voucher.pixels_per_mm || ppm)).toFixed(1));
      setLastMeasure(`${pxDist.toFixed(1)} native px • ${ppm} px/mm (${mmLen} mm @ calibrated scale)`);
      setMidBadge(`${mmLen} mm • ${ppm} px/mm`);
      void props.onSaveCaliper(p1, p2, knownMm, ppm);
    }
  }

  const svgScale = Math.max(0.8, imgNaturalSize.w / 680);
  let vernier: { p1a: [number, number]; p1b: [number, number]; p2a: [number, number]; p2b: [number, number]; mid: [number, number] } | null = null;
  if (caliperPts.length === 2) {
    const [p1, p2] = caliperPts;
    const dx = p2[0] - p1[0];
    const dy = p2[1] - p1[1];
    const len = Math.max(1, Math.hypot(dx, dy));
    const tick = 11 * svgScale;
    const nx = (-dy / len) * tick;
    const ny = (dx / len) * tick;
    vernier = {
      p1a: [p1[0] - nx, p1[1] - ny],
      p1b: [p1[0] + nx, p1[1] + ny],
      p2a: [p2[0] - nx, p2[1] - ny],
      p2b: [p2[0] + nx, p2[1] + ny],
      mid: [(p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2],
    };
  }

  const selectedOrgan = organs.find((o) => o.id === selectedOrganId) || null;
  const stageImageUri = resolveMediaUrl(swapMicroToStage && activeMicro ? activeMicro.image_uri : props.voucher.sheet_image_uri);
  const transformStr = `translate(${pan.x}px, ${pan.y}px) scale(${zoomPct / 100})`;
  const refVoucher = props.holotypeVoucher || props.voucher;

  return (
    <section className="lightbox-stage" aria-label="Dark-Room Herbarium Sheet Lightbox">
      <div className="floating-hud" role="toolbar" aria-label="Lightbox Inspection Tools">
        <button type="button" className={`chip ${props.toolMode === "pan" ? "active" : ""}`} data-testid="pan-tool-btn" aria-pressed={props.toolMode === "pan"} onClick={() => props.onChangeToolMode("pan")}>
          <Hand size={12} /> Pan
        </button>
        <button type="button" className={`chip ${props.toolMode === "caliper" ? "active" : ""}`} data-testid="caliper-tool-btn" aria-pressed={props.toolMode === "caliper"} onClick={() => props.onChangeToolMode("caliper")}>
          <Ruler size={12} /> {tr(props.locale, "caliperTool")}
        </button>
        <button
          type="button"
          className={`chip ${props.toolMode === "landmark" ? "active" : ""}`}
          data-testid="landmark-tool-btn"
          aria-pressed={props.toolMode === "landmark"}
          onClick={() => {
            const next = props.toolMode === "landmark" ? "pan" : "landmark";
            props.onChangeToolMode(next);
            if (next === "landmark") { setDrawerTab("landmarks"); setDrawerOpen(true); }
          }}
        >
          <Crosshair size={12} /> Landmarks ({landmarks.length})
        </button>
        <button
          type="button"
          className={`chip ${drawerOpen && drawerTab === "bench" ? "active" : ""}`}
          data-testid="bench-traits-drawer-btn"
          onClick={() => { setDrawerTab("bench"); setDrawerOpen((v) => (drawerTab === "bench" ? !v : true)); }}
        >
          <ClipboardList size={12} /> Bench Traits
        </button>
        <button type="button" className={`chip ${props.showMask ? "active" : ""}`} data-testid="mask-toggle-btn" aria-pressed={props.showMask} onClick={props.onToggleMask}>
          {props.showMask ? <Eye size={12} /> : <EyeOff size={12} />} {tr(props.locale, "maskOverlay")}
        </button>
        <button type="button" className={`chip ${props.compareType ? "active" : ""}`} data-testid="compare-type-btn" aria-pressed={props.compareType} title="Compare active voucher side-by-side with Holotype (T)" onClick={props.onToggleCompareType}>
          <Columns2 size={12} /> Compare Type (T)
        </button>
        <button type="button" className="chip" data-testid="mask-qc-exclude-btn" onClick={() => void props.onExcludeMask(selectedOrganId || "sheet_mask")}>
          <Scissors size={12} /> Flag Mask
        </button>
        <button type="button" className={`chip ${showMicroStrip ? "active" : ""}`} data-testid="micro-strip-btn" aria-pressed={showMicroStrip} onClick={() => setShowMicroStrip((v) => !v)}>
          <Microscope size={12} /> Detail ({props.voucher.micro_images.length})
        </button>
      </div>

      {props.toolMode === "caliper" && (
        <div
          data-testid="caliper-hud"
          style={{
            background: "rgba(16, 20, 25, 0.96)", borderBottom: "1px solid rgba(216, 169, 91, 0.45)",
            padding: "6px 14px", display: "flex", alignItems: "center", justifyContent: "center", flexWrap: "wrap", gap: 8, fontSize: 12, flexShrink: 0,
          }}
        >
          <span>Reference Bar (mm):</span>
          <input type="number" className="input-ctrl mono-num" style={{ width: 68, padding: "2px 7px" }} value={knownMm} onChange={(e) => setKnownMm(Number(e.target.value) || 50)} />
          <span className="mono-num" data-testid="caliper-readout" style={{ color: "var(--accent-type-gold)" }}>
            {lastMeasure || "Click 2 endpoints across the mounted scale bar"}
          </span>
        </div>
      )}

      <div className={props.compareType ? "lightbox-split" : "lightbox-pane"} style={{ flex: 1, minHeight: 340 }}>
        <div
          ref={stageRef}
          className="lightbox-pane"
          data-testid="active-sheet-viewport"
          onWheel={handleWheel}
          onPointerDown={handlePointerDown}
          onPointerMove={handlePointerMove}
          onPointerUp={handlePointerUp}
          onPointerLeave={handlePointerUp}
          onDoubleClick={() => applyZoom(50)}
          style={{
            width: "100%", height: "100%", padding: 14,
            cursor: props.toolMode === "caliper" || props.toolMode === "landmark" ? "crosshair" : dragging ? "grabbing" : "grab",
            userSelect: "none",
          }}
        >
          <div
            className="archival-mat"
            style={{
              position: "relative",
              transform: transformStr,
              transition: dragging ? "none" : "transform 130ms ease-out",
            }}
          >
            <div style={{ position: "relative", display: "inline-block", lineHeight: 0, maxHeight: "100%", maxWidth: "100%" }}>
              <img
                className="lightbox-sheet-img"
                src={stageImageUri}
                draggable={false}
                alt={`Herbarium voucher ${props.voucher.catalogNumber} (${props.voucher.species_standardized})`}
                onLoad={(e) => {
                  const nw = e.currentTarget.naturalWidth;
                  const nh = e.currentTarget.naturalHeight;
                  if (nw > 0 && nh > 0) setImgNaturalSize({ w: nw, h: nh });
                }}
              />
              {props.showMask && !swapMicroToStage && props.visionPreview && (
                <VisionPreviewOverlaySvg
                  preview={props.visionPreview}
                  pointerEventsNone={props.toolMode === "caliper" || props.toolMode === "landmark"}
                />
              )}
              {props.showMask && !swapMicroToStage && !props.visionPreview && organs.length > 0 && (
                <LightboxOrganMasksSvg
                  organs={organs}
                  activeBauplanId={props.activeBauplanId}
                  selectedOrganId={selectedOrganId}
                  pointerEventsNone={props.toolMode === "caliper" || props.toolMode === "landmark"}
                  onSelectOrgan={(id) => {
                    setActiveMicro(null);
                    setSelectedOrganId((cur) => (cur === id ? "" : id));
                  }}
                />
              )}
              <svg
                data-testid="caliper-interactive-layer"
                viewBox={`0 0 ${imgNaturalSize.w} ${imgNaturalSize.h}`}
                preserveAspectRatio="none"
                onClick={handleOverlayClick}
                style={{
                  position: "absolute", inset: 0, width: "100%", height: "100%",
                  pointerEvents: props.toolMode === "caliper" || props.toolMode === "landmark" ? "auto" : "none",
                  cursor: props.toolMode === "caliper" || props.toolMode === "landmark" ? "crosshair" : "default",
                }}
              >
                {landmarks.map((lm) => (
                  <g key={lm.index} data-testid={`placed-landmark-${lm.index}`} transform={`translate(${lm.x}, ${lm.y})`}>
                    <circle r={6 * svgScale} fill="rgba(86,180,233,0.28)" stroke="#56B4E9" strokeWidth={1.8 * svgScale} />
                    <circle r={2 * svgScale} fill="#F7E3B8" />
                    <text x={9 * svgScale} y={-5 * svgScale} fill="#F7E3B8" fontSize={10.5 * svgScale} fontWeight="700" fontFamily="monospace">LM{lm.index}</text>
                  </g>
                ))}
                {vernier && (
                  <g data-testid="vernier-caliper-graphic">
                    <line x1={caliperPts[0][0]} y1={caliperPts[0][1]} x2={caliperPts[1][0]} y2={caliperPts[1][1]} stroke="#D8A95B" strokeWidth={2.6 * svgScale} />
                    <line x1={vernier.p1a[0]} y1={vernier.p1a[1]} x2={vernier.p1b[0]} y2={vernier.p1b[1]} stroke="#D8A95B" strokeWidth={2.6 * svgScale} />
                    <line x1={vernier.p2a[0]} y1={vernier.p2a[1]} x2={vernier.p2b[0]} y2={vernier.p2b[1]} stroke="#D8A95B" strokeWidth={2.6 * svgScale} />
                    {midBadge && (
                      <g transform={`translate(${vernier.mid[0]}, ${vernier.mid[1] - 20 * svgScale})`}>
                        <rect x={-78 * svgScale} y={-13 * svgScale} width={156 * svgScale} height={24 * svgScale} rx={12 * svgScale} fill="rgba(16,20,25,0.92)" stroke="#D8A95B" strokeWidth={1.2 * svgScale} />
                        <text x="0" y={3 * svgScale} textAnchor="middle" fill="#F7E3B8" fontSize={11 * svgScale} fontWeight="600" fontFamily="monospace">
                          {midBadge}
                        </text>
                      </g>
                    )}
                  </g>
                )}
                {caliperPts.map((pt, i) => (
                  <circle key={i} cx={pt[0]} cy={pt[1]} r={4.5 * svgScale} fill="#D8A95B" stroke="#0B0D10" strokeWidth={1.8 * svgScale} />
                ))}
              </svg>
            </div>
          </div>

          {selectedOrgan && (
            <OrganQcPopover
              organ={selectedOrgan}
              bauplanId={props.activeBauplanId}
              onToggleExclude={(id) => {
                setOrgans((prev) => prev.map((o) => (o.id === id ? { ...o, excluded: !o.excluded } : o)));
                void props.onExcludeMask(id, `${selectedOrgan.label} toggled in lightbox QC`);
              }}
              onChangeZone={(id, zone) => {
                setOrgans((prev) => prev.map((o) => (o.id === id ? { ...o, zone } : o)));
                void props.onOverrideOrganZone(id, zone);
              }}
              onClose={() => setSelectedOrganId("")}
            />
          )}

          {activeMicro && (
            <FloatingMicroLoupe
              micro={activeMicro}
              swapped={swapMicroToStage}
              onSwapMain={() => setSwapMicroToStage((v) => !v)}
              onClose={() => {
                setActiveMicro(null);
                setSwapMicroToStage(false);
              }}
            />
          )}

          {props.showMask && !swapMicroToStage && !props.visionPreview && organs.length === 0 && (
            <div data-testid="unsegmented-voucher-banner" onClick={(e) => e.stopPropagation()} style={{ position: "absolute", top: 12, left: "50%", transform: "translateX(-50%)", zIndex: 15, display: "flex", alignItems: "center", gap: 8, padding: "6px 12px", borderRadius: 999, background: "rgba(16, 20, 25, 0.92)", border: "1px solid rgba(216, 169, 91, 0.45)", color: "#F0F4F8", fontSize: 11.5, whiteSpace: "nowrap" }}>
              <span>Unsegmented voucher — run Step 02 Vision</span>
              {props.onRunLiveVision && (
                <button type="button" className="btn btn-primary" data-testid="run-live-onnx-vision-btn" disabled={props.liveVisionBusy} style={{ padding: "3px 9px", fontSize: 11 }} onClick={props.onRunLiveVision}>
                  <Sparkles size={11} /> {props.liveVisionBusy ? "Running ONNX..." : "Run Live ONNX Vision"}
                </button>
              )}
            </div>
          )}

          {zoomPct > 100 && <NavigatorMinimap imageUri={stageImageUri} zoomPct={zoomPct} panX={pan.x} panY={pan.y} />}
        </div>

        {props.compareType && (
          <div className="lightbox-pane" data-testid="holotype-split-pane" style={{ padding: 14, flexDirection: "column", justifyContent: "flex-start" }}>
            <div style={{ width: "100%", display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6, flexWrap: "wrap", marginBottom: 8, zIndex: 14 }}>
              <span className="status-badge gold">TYPE REFERENCE • {refVoucher.catalogNumber}</span>
              <button
                type="button"
                className={`chip ${syncSplit ? "active" : ""}`}
                data-testid="sync-split-zoom-btn"
                aria-pressed={syncSplit}
                onClick={() => setSyncSplit((v) => !v)}
              >
                <Link2 size={11} /> {syncSplit ? "Zoom Synced" : "Independent"}
              </button>
            </div>
            <div
              className="archival-mat"
              style={{
                margin: "auto",
                transform: syncSplit ? transformStr : "scale(1)",
                transition: dragging ? "none" : "transform 130ms ease-out",
              }}
            >
              <img
                className="lightbox-ref-img"
                src={resolveMediaUrl(refVoucher.sheet_image_uri)}
                draggable={false}
                alt={`Holotype reference ${refVoucher.catalogNumber}`}
              />
            </div>
          </div>
        )}
      </div>

      {drawerOpen && (
        <LandmarkBenchDrawer
          catalogNumber={props.voucher.catalogNumber}
          pixelsPerMm={props.voucher.pixels_per_mm || 0}
          bauplanId={bauplanCfg.bauplanId}
          defaultLandmarkNames={bauplanCfg.defaultLandmarks}
          activeTab={drawerTab}
          landmarks={landmarks}
          onChangeTab={setDrawerTab}
          onRenameLandmark={(index, name) => setLandmarks((p) => p.map((lm) => (lm.index === index ? { ...lm, name } : lm)))}
          onUndoLandmark={() => setLandmarks((p) => p.slice(0, -1))}
          onClearLandmarks={() => setLandmarks([])}
          onSaveLandmarks={async () => { if (props.onSaveLandmarks) await props.onSaveLandmarks(landmarks); }}
          onSaveBenchTraits={async (entries) => { if (props.onSaveBenchTraits) await props.onSaveBenchTraits(entries); }}
          onClose={() => { setDrawerOpen(false); if (props.toolMode === "landmark") props.onChangeToolMode("pan"); }}
        />
      )}

      {showMicroStrip && props.voucher.micro_images.length > 0 && (
        <div style={{ display: "flex", gap: 10, padding: "8px 14px", background: "#12161B", borderTop: "1px solid rgba(255,255,255,0.08)", alignItems: "center" }}>
          <span className="muted" style={{ fontSize: 11, fontWeight: 600 }}>Detail Views:</span>
          {props.voucher.micro_images.map((m, idx) => {
            const isSel = activeMicro?.image_uri === m.image_uri;
            return (
              <button
                key={idx}
                type="button"
                data-testid={`micro-thumb-${idx}`}
                onClick={() => { setSelectedOrganId(""); setActiveMicro((cur) => (cur?.image_uri === m.image_uri ? null : m)); }}
                style={{
                  display: "flex", alignItems: "center", gap: 9, background: isSel ? "rgba(216,169,91,0.18)" : "#1A2027",
                  border: `1px solid ${isSel ? "#D8A95B" : "transparent"}`, color: "#F0F4F8", padding: "5px 9px",
                  borderRadius: 8, cursor: "pointer", textAlign: "left",
                }}
              >
                <img src={resolveMediaUrl(m.image_uri)} alt={m.organ} style={{ width: 62, height: 42, borderRadius: 5, objectFit: "cover" }} />
                <div>
                  <div style={{ fontSize: 12, fontWeight: 600 }}>{m.organ}</div>
                  <div className="muted" style={{ fontSize: 10.5 }}>{m.magnification}</div>
                </div>
              </button>
            );
          })}
        </div>
      )}

      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", padding: "7px 14px", background: "#0E1115", borderTop: "1px solid rgba(255,255,255,0.07)", fontSize: 11.5 }}>
        <span className="mono-num">
          {props.voucher.catalogNumber} • {props.voucher.institutionCode} •{" "}
          {props.voucher.pixels_per_mm && props.voucher.pixels_per_mm > 0
            ? `Scale ${props.voucher.pixels_per_mm} px/mm`
            : "Scale: Uncalibrated"}
        </span>
        <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Zoom out" onClick={() => applyZoom(-25)}><ZoomOut size={13} /></button>
          <span className="mono-num" data-testid="lightbox-zoom-pct">{zoomPct}%</span>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Zoom in" onClick={() => applyZoom(25)}><ZoomIn size={13} /></button>
          <button type="button" className="icon-btn" style={{ width: 28, height: 28 }} aria-label="Reset zoom" title="Fit to screen (Space)" onClick={() => { setZoomPct(100); setPan({ x: 0, y: 0 }); }}><RotateCcw size={13} /></button>
        </div>
      </div>
    </section>
  );
}
