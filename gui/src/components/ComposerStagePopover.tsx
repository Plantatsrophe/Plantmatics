import { Settings, X } from "lucide-react";
import type { WorkspaceId } from "../types/plantmatics";
import { formatBauplanLabel } from "../utils/formatters";

interface ComposerStagePopoverProps {
  stageId: string;
  stageTitle: string;
  activeBauplanId: string;
  benchCsv: string;
  ecoEngine: "spatial_rf_maxent" | "fast_point_niche";
  baitKit: "angiosperms353" | "goflag451" | "radseq_vcf";
  customGeoTiff: string;
  onChangeBenchCsv: (val: string) => void;
  onChangeEcoEngine: (val: "spatial_rf_maxent" | "fast_point_niche") => void;
  onChangeBaitKit: (val: "angiosperms353" | "goflag451" | "radseq_vcf") => void;
  onChangeCustomGeoTiff: (val: string) => void;
  onNavigateWorkspace: (ws: WorkspaceId) => void;
  onOpenAnalysisSettings: () => void;
  onClose: () => void;
}

export function ComposerStagePopover(props: ComposerStagePopoverProps) {
  const { stageId } = props;
  return (
    <div className="stage-popover" data-testid={`stage-popover-${stageId}`}>
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
        <strong style={{ fontSize: 11.5 }}>{props.stageTitle} Options</strong>
        <button type="button" className="icon-btn" style={{ width: 20, height: 20 }} aria-label="Close stage options" onClick={props.onClose}>
          <X size={11} />
        </button>
      </div>

      {stageId === "morphometrics" && (
        <div style={{ display: "grid", gap: 6 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11 }}>Layer C Bench-Anatomy CSV</span>
            <input className="input-ctrl" style={{ padding: "4px 8px", fontSize: 11.5 }} data-testid="stage-bench-csv-input" placeholder="Attach optional bench traits CSV..." value={props.benchCsv} onChange={(e) => props.onChangeBenchCsv(e.target.value)} />
          </label>
          <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-morph-btn" onClick={() => props.onNavigateWorkspace("morphometrics_studio")}>
            Open Morphometrics Studio (12 Habits & 22 Analyses)
          </button>
        </div>
      )}

      {stageId === "ecology" && (
        <div style={{ display: "grid", gap: 6 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11 }}>Niche Modeling Engine</span>
            <select className="select-ctrl" style={{ padding: "4px 7px", fontSize: 11.5 }} value={props.ecoEngine} onChange={(e) => props.onChangeEcoEngine(e.target.value as "spatial_rf_maxent" | "fast_point_niche")}>
              <option value="spatial_rf_maxent">Spatial RF + Continuous SDM Projection</option>
              <option value="fast_point_niche">Fast Point-Niche (Skip Continuous SDM Grid)</option>
            </select>
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11 }}>Custom Local GeoTIFF Layer</span>
            <input className="input-ctrl" style={{ padding: "4px 8px", fontSize: 11.5 }} placeholder="Optional custom raster (.tif)" value={props.customGeoTiff} onChange={(e) => props.onChangeCustomGeoTiff(e.target.value)} />
          </label>
          <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-ecology-btn" onClick={() => props.onNavigateWorkspace("ecology_studio")}>
            Open Ecology Studio (Import Layers & Pick 20 Analyses)
          </button>
        </div>
      )}

      {stageId === "genomics" && (
        <div style={{ display: "grid", gap: 6 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11 }}>Molecular Intake Kit</span>
            <select className="select-ctrl" style={{ padding: "4px 7px", fontSize: 11.5 }} value={props.baitKit} onChange={(e) => props.onChangeBaitKit(e.target.value as "angiosperms353" | "goflag451" | "radseq_vcf")}>
              <option value="angiosperms353">Angiosperms353 (Kew Tree of Life)</option>
              <option value="goflag451">GoFlag 451 (Ferns / Gymnosperms)</option>
              <option value="radseq_vcf">RADseq / nextRAD VCF + polyRAD</option>
            </select>
          </label>
          <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-genomics-btn" onClick={() => props.onNavigateWorkspace("genomics_studio")}>
            Open Genomics Studio (Import & Pick 21 Analyses)
          </button>
        </div>
      )}

      {stageId === "harvest" && (
        <button type="button" className="btn btn-primary" style={{ padding: "4px 8px", fontSize: 11 }} data-testid="composer-open-harvester-btn" onClick={() => props.onNavigateWorkspace("voucher_harvester")}>
          Open Global Voucher Harvester (Portals, IIIF & API Keys)
        </button>
      )}

      {(stageId === "vision" || stageId === "synthesis") && (
        <div className="muted" style={{ fontSize: 11.5 }}>
          Configured automatically from your active Bauplan ({formatBauplanLabel(props.activeBauplanId)}). Use global Settings for authority rosters or custom thresholds.
        </div>
      )}

      <button type="button" className="btn btn-ghost" style={{ padding: "4px 8px", fontSize: 11 }} onClick={props.onOpenAnalysisSettings}>
        <Settings size={11} /> Open Global Analysis Guardrails
      </button>
    </div>
  );
}
