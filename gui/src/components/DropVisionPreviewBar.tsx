import { useRef, useState } from "react";
import { Cpu, Ruler, ScanSearch, Sparkles, UploadCloud, X } from "lucide-react";
import { runSingleSheetVisionPreview, type VisionPreviewResult } from "../api/visionPreviewApi";

interface DropVisionPreviewBarProps {
  compact?: boolean;
  activePreview: VisionPreviewResult | null;
  onPreviewReady: (result: VisionPreviewResult) => void;
  onClearPreview?: () => void;
}

export function DropVisionPreviewBar(props: DropVisionPreviewBarProps) {
  const inputRef = useRef<HTMLInputElement | null>(null);
  const [dragOver, setDragOver] = useState(false);
  const [running, setRunning] = useState(false);
  const [errorMsg, setErrorMsg] = useState("");

  async function processFile(file: File | null | undefined) {
    if (!file) return;
    setRunning(true);
    setErrorMsg("");
    try {
      const res = await runSingleSheetVisionPreview(file, true);
      props.onPreviewReady(res);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : "Failed to analyze herbarium sheet.");
    } finally {
      setRunning(false);
      if (inputRef.current) inputRef.current.value = "";
    }
  }

  function handleDrop(e: React.DragEvent<HTMLDivElement>) {
    e.preventDefault();
    setDragOver(false);
    const f = e.dataTransfer?.files?.[0];
    if (f) void processFile(f);
  }

  const prev = props.activePreview;

  return (
    <div
      data-testid="drop-vision-preview-zone"
      onDragOver={(e) => {
        e.preventDefault();
        setDragOver(true);
      }}
      onDragLeave={() => setDragOver(false)}
      onDrop={handleDrop}
      style={{
        border: `1.5px dashed ${dragOver ? "var(--accent-botanical)" : "var(--border-subtle)"}`,
        background: dragOver ? "rgba(63, 163, 122, 0.12)" : "var(--bg-canvas)",
        borderRadius: 10,
        padding: props.compact ? "8px 10px" : "14px 16px",
        display: "grid",
        gap: 6,
      }}
    >
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 8, flexWrap: "wrap" }}>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 6, minWidth: 0 }}>
          <ScanSearch size={14} color="var(--accent-botanical)" />
          <strong style={{ fontSize: props.compact ? 11.8 : 13 }}>
            {running ? "Running LeafMachine3 Vision..." : "Drop & Run Vision Preview"}
          </strong>
          {!props.compact && (
            <span className="muted" style={{ fontSize: 11.5 }}>
              Drag-and-drop any herbarium sheet (.jpg, .png, .tif, .webp) for live ONNX leaf masks, landmarks, &amp; ruler calibration.
            </span>
          )}
        </div>
        <div style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
          <input
            ref={inputRef}
            type="file"
            accept=".jpg,.jpeg,.png,.tif,.tiff,.webp"
            data-testid="drop-vision-file-input"
            style={{ display: "none" }}
            onChange={(e) => void processFile(e.target.files?.[0])}
          />
          <button
            type="button"
            className="btn btn-primary"
            data-testid="drop-vision-pick-btn"
            disabled={running}
            style={{ padding: "4px 9px", fontSize: 11.5 }}
            onClick={() => inputRef.current?.click()}
          >
            <UploadCloud size={12} /> {running ? "Analyzing..." : "Pick Sheet"}
          </button>
          {prev && props.onClearPreview && (
            <button
              type="button"
              className="btn"
              data-testid="drop-vision-clear-btn"
              style={{ padding: "4px 8px", fontSize: 11 }}
              onClick={props.onClearPreview}
            >
              <X size={11} /> Exit Preview
            </button>
          )}
        </div>
      </div>

      {errorMsg && (
        <div data-testid="drop-vision-error" style={{ fontSize: 11.5, color: "var(--stream-conflict)" }}>
          {errorMsg}
        </div>
      )}

      {prev && (
        <div
          data-testid="drop-vision-summary"
          style={{
            display: "flex",
            alignItems: "center",
            gap: 6,
            flexWrap: "wrap",
            fontSize: 11,
            paddingTop: 4,
            borderTop: "1px solid var(--border-subtle)",
          }}
        >
          <span className="badge-pill" style={{ background: "rgba(63,163,122,0.16)", color: "var(--accent-botanical)" }}>
            <Sparkles size={10} /> {prev.detections.length} organ mask(s) · {prev.landmarks.length} landmark(s)
          </span>
          <span className="badge-pill" data-testid="drop-vision-ruler-badge">
            <Ruler size={10} />{" "}
            {prev.ruler.calibrated && prev.ruler.pixels_per_mm
              ? `${prev.ruler.pixels_per_mm} px/mm`
              : "Ruler uncalibrated (use 2-click caliper)"}
          </span>
          <span className="badge-pill">
            <Cpu size={10} /> {prev.engine === "leafmachine3_onnx" ? `LM3 ONNX (${prev.onnx_provider})` : `Preview (${prev.engine})`} · {prev.elapsed_ms} ms
          </span>
          {prev.missing_models.length > 0 && (
            <span className="muted" style={{ fontSize: 10.5 }}>
              ({prev.missing_models.length} model(s) not downloaded yet)
            </span>
          )}
        </div>
      )}
    </div>
  );
}
