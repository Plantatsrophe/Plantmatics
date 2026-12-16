import { ShieldCheck, Sliders } from "lucide-react";
import { HarvesterBboxMap } from "./HarvesterBboxMap";

interface HarvesterGeoQualityPanelProps {
  countriesText: string;
  statesText: string;
  tdwgText: string;
  bboxText: string;
  maxRecords: number;
  maxUncertaintyM: number;
  minMegapixels: number;
  retainUngeoref: boolean;
  expandSynonyms: boolean;
  requestGbifDoi: boolean;
  gbifAcctReady: boolean;
  onChangeCountries: (v: string) => void;
  onChangeStates: (v: string) => void;
  onChangeTdwg: (v: string) => void;
  onChangeBbox: (v: string) => void;
  onChangeMaxRecords: (n: number) => void;
  onChangeMaxUncertainty: (n: number) => void;
  onChangeMinMp: (n: number) => void;
  onToggleRetainUngeoref: (b: boolean) => void;
  onToggleExpandSynonyms: (b: boolean) => void;
  onToggleGbifDoi: () => void;
}

export function HarvesterGeoQualityPanel(props: HarvesterGeoQualityPanelProps) {
  return (
    <div style={{ display: "grid", gap: 14 }}>
      <div className="panel-card" style={{ boxShadow: "none", display: "grid", gap: 12 }}>
        <div style={{ fontWeight: 650, fontSize: 13.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <Sliders size={15} color="var(--accent-botanical)" /> Global Geographic Filters & Resolution Thresholds
        </div>

        <div className="grid-2" style={{ gap: 10 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>ISO Country / Country Name Filter (comma-separated, e.g. AU, NZ, Brazil)</span>
            <input
              className="input-ctrl"
              data-testid="harvester-countries-input"
              value={props.countriesText}
              onChange={(e) => props.onChangeCountries(e.target.value)}
              placeholder="Leave blank for all countries in selected region"
            />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>State / Province Filter (comma-separated, e.g. North Carolina, TAS)</span>
            <input
              className="input-ctrl"
              data-testid="harvester-states-input"
              value={props.statesText}
              onChange={(e) => props.onChangeStates(e.target.value)}
              placeholder="Leave blank for all states or provinces"
            />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>TDWG Botanical Regions (comma-separated, e.g. TAS, NSW, NCA)</span>
            <input
              className="input-ctrl"
              value={props.tdwgText}
              onChange={(e) => props.onChangeTdwg(e.target.value)}
              placeholder="WCVP TDWG Level-3 codes"
            />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Bounding Box (minLon, minLat, maxLon, maxLat)</span>
            <input
              className="input-ctrl mono-num"
              data-testid="harvester-bbox-input"
              value={props.bboxText}
              onChange={(e) => props.onChangeBbox(e.target.value)}
              placeholder="e.g. 143,-44,149,-39"
            />
          </label>
        </div>

        <HarvesterBboxMap bboxText={props.bboxText} onChangeBbox={props.onChangeBbox} />

        <div className="grid-3" style={{ gap: 12 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Max Vouchers per Taxon: <strong className="mono-num">{props.maxRecords}</strong></span>
            <input type="range" min={50} max={5000} step={50} value={props.maxRecords} onChange={(e) => props.onChangeMaxRecords(Number(e.target.value))} />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Max GPS Uncertainty: <strong className="mono-num">{props.maxUncertaintyM} m</strong></span>
            <input type="range" min={500} max={25000} step={500} value={props.maxUncertaintyM} onChange={(e) => props.onChangeMaxUncertainty(Number(e.target.value))} />
          </label>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 12 }}>Min Sheet Resolution: <strong className="mono-num">{props.minMegapixels} MP</strong></span>
            <input type="range" min={1} max={16} step={1} value={props.minMegapixels} onChange={(e) => props.onChangeMinMp(Number(e.target.value))} />
          </label>
        </div>
      </div>

      <div className="panel-card" style={{ boxShadow: "none", display: "grid", gap: 10 }}>
        <div style={{ fontWeight: 650, fontSize: 13.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
          <ShieldCheck size={15} color="var(--accent-botanical)" /> Scientific Hygiene & 4-Layer Cross-Portal Deduplication
        </div>
        <label style={{ display: "flex", alignItems: "center", gap: 9, fontSize: 12.5, cursor: "pointer" }}>
          <input type="checkbox" checked={props.expandSynonyms} onChange={(e) => props.onToggleExpandSynonyms(e.target.checked)} />
          <span>Expand taxonomic synonyms and basionyms automatically via WCVP / World Ferns / GBIF Backbone</span>
        </label>
        <label style={{ display: "flex", alignItems: "center", gap: 9, fontSize: 12.5, cursor: "pointer" }}>
          <input type="checkbox" checked={props.retainUngeoref} onChange={(e) => props.onToggleRetainUngeoref(e.target.checked)} />
          <span>Retain un-georeferenced historical sheets for morphometrics (auto-excluded from spatial SDM)</span>
        </label>
        <label style={{ display: "flex", alignItems: "center", gap: 9, fontSize: 12.5, cursor: "pointer" }}>
          <input type="checkbox" data-testid="harvester-gbif-doi-toggle" checked={props.requestGbifDoi} onChange={props.onToggleGbifDoi} />
          <span>
            Request Official Citable GBIF DOI Download ({props.gbifAcctReady ? "GBIF account connected" : "prompts for free GBIF.org login"})
          </span>
        </label>
        <div className="muted" style={{ fontSize: 12 }}>
          Active automatically: Non-voucher field photos (e.g. iNaturalist) are blocked; global Index Herbariorum rooftop coordinates are quarantined; non-native TDWG occurrences are flagged non-destructively; overlapping sheets across portals fuse by Persistent PID, Institution+Barcode, Exsiccatae gathering, and SHA-256 while retaining backup URLs for download rescue.
        </div>
      </div>
    </div>
  );
}
