import { Archive, BookOpen, FileSpreadsheet, FolderOpen, Printer, Settings } from "lucide-react";
import { tr } from "../i18n/translations";
import type { LocaleCode } from "../types/plantmatics";

export type FloraKeyStyle = "fsus" | "fna" | "phytokeys" | "systematic_botany" | "phytotaxa" | "flora_europaea" | "flora_of_australia" | "kew_bulletin";
export type SlipBatchScope = "all" | "verified" | "reassigned" | "types" | "first12";

interface PublicationStudioHeaderProps {
  locale: LocaleCode;
  keyStyle: FloraKeyStyle;
  dwcPortal: "symbiota" | "specify7" | "brahms";
  slipBatch: SlipBatchScope;
  voucherCount: number;
  verifiedCount: number;
  busy: boolean;
  exportPct: number;
  exportLabel: string;
  onChangeKeyStyle: (s: FloraKeyStyle) => void;
  onChangeDwcPortal: (p: "symbiota" | "specify7" | "brahms") => void;
  onChangeSlipBatch: (b: SlipBatchScope) => void;
  onOpenVaultSettings: () => void;
  onGenerateMonograph: () => void;
  onBuildRocrate: () => void;
  onExportDwc: () => void;
  onExportSlips: () => void;
  onRevealExports: () => void;
}

export function PublicationStudioHeader(props: PublicationStudioHeaderProps) {
  return (
    <section className="panel-card">
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 12 }}>
        <div>
          <strong style={{ fontSize: 15 }}>{tr(props.locale, "pubStudioTitle")}</strong>
          <div className="muted" style={{ fontSize: 12.5 }}>
            Warm archival paper surface for dichotomous keys, protologues, IUCN protection, and zero-compute peer review.
          </div>
        </div>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <select className="select-ctrl" aria-label="Dichotomous key style" data-testid="key-style-select" value={props.keyStyle} onChange={(e) => props.onChangeKeyStyle(e.target.value as FloraKeyStyle)}>
            <option value="fsus">FSUS Indented Style</option>
            <option value="fna">Flora of North America</option>
            <option value="phytokeys">PhytoKeys Bracketed</option>
            <option value="systematic_botany">Systematic Botany</option>
            <option value="phytotaxa">Phytotaxa</option>
            <option value="flora_europaea">Flora Europaea</option>
            <option value="flora_of_australia">Flora of Australia</option>
            <option value="kew_bulletin">Kew Bulletin</option>
          </select>
          <button type="button" className="icon-btn" title="Configure IUCN Vault Passphrase in Settings" onClick={props.onOpenVaultSettings}>
            <Settings size={15} />
          </button>
          <button type="button" className="btn btn-primary" data-testid="export-monograph-btn" disabled={props.busy} onClick={props.onGenerateMonograph}>
            <BookOpen size={14} /> Generate Monograph &amp; IUCN
          </button>
          <button type="button" className="btn" data-testid="reader-inspect-btn" disabled={props.busy} onClick={props.onBuildRocrate}>
            <Archive size={14} /> Verify RO-Crate
          </button>
        </div>
      </div>

      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 8, marginTop: 12, paddingTop: 10, borderTop: "1px solid var(--border-subtle)" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
          <select className="select-ctrl" aria-label="Herbarium portal write-back format" style={{ padding: "5px 9px", fontSize: 12 }} value={props.dwcPortal} onChange={(e) => props.onChangeDwcPortal(e.target.value as "symbiota" | "specify7" | "brahms")}>
            <option value="symbiota">Symbiota DwC CSV</option>
            <option value="specify7">Specify 7 DwC CSV</option>
            <option value="brahms">BRAHMS DwC CSV</option>
          </select>
          <button type="button" className="btn" style={{ padding: "6px 11px", fontSize: 12 }} data-testid="export-dwc-btn" disabled={props.busy} onClick={props.onExportDwc}>
            <FileSpreadsheet size={13} /> Export Herbarium Write-Back
          </button>
          <select className="select-ctrl" aria-label="Annotation slip batch scope" data-testid="slip-batch-select" style={{ padding: "5px 9px", fontSize: 12 }} value={props.slipBatch} onChange={(e) => props.onChangeSlipBatch(e.target.value as SlipBatchScope)}>
            <option value="all">All Vouchers ({props.voucherCount})</option>
            <option value="verified">Verified Only ({props.verifiedCount})</option>
            <option value="reassigned">Reassigned Only</option>
            <option value="types">Type Specimens Only</option>
            <option value="first12">Sample (First 12)</option>
          </select>
          <button type="button" className="btn" style={{ padding: "6px 11px", fontSize: 12 }} data-testid="export-slips-btn" disabled={props.busy} onClick={props.onExportSlips}>
            <Printer size={13} /> Printable Annotation Slips
          </button>
        </div>
        <button type="button" className="btn btn-ghost" style={{ padding: "6px 11px", fontSize: 12 }} data-testid="reveal-exports-btn" onClick={props.onRevealExports}>
          <FolderOpen size={13} /> Reveal Exports Folder
        </button>
      </div>

      {props.exportPct > 0 && (
        <div style={{ marginTop: 12 }} data-testid="export-progress-bar">
          <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12, marginBottom: 5 }}>
            <span className="muted">{props.exportLabel}</span>
            <span className="mono-num" style={{ color: "var(--accent-botanical)", fontWeight: 600 }}>{props.exportPct}%</span>
          </div>
          <div className="progress-track">
            <div className={`progress-fill ${props.busy ? "active" : ""}`} style={{ width: `${props.exportPct}%` }} />
          </div>
        </div>
      )}
    </section>
  );
}
