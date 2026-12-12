import { useState } from "react";
import { AlertTriangle, Check, CheckCircle2, Circle, ExternalLink, HelpCircle, Info, Shield } from "lucide-react";
import { tr } from "../i18n/translations";
import type { EvidencePill, LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface EvidenceInspectorProps {
  voucher: SandboxVoucher;
  locale: LocaleCode;
  verifiedCatalogs: string[];
  onApprove: (curator: string, orcid: string, rationale: string) => Promise<void>;
  onReassign: (newTaxon: string, curator: string, orcid: string, rationale: string) => Promise<void>;
  onJumpToPlot: () => void;
}

function PillIcon({ status }: { status: EvidencePill["status"] }) {
  if (status === "pass") return <Check size={12} color="var(--stream-pass)" aria-hidden="true" />;
  if (status === "conflict") return <AlertTriangle size={12} color="var(--stream-conflict)" aria-hidden="true" />;
  if (status === "caution") return <HelpCircle size={12} color="var(--stream-caution)" aria-hidden="true" />;
  if (status === "info") return <Info size={12} color="var(--stream-info)" aria-hidden="true" />;
  return <Circle size={11} color="var(--stream-neutral)" aria-hidden="true" />;
}

export function EvidenceInspector(props: EvidenceInspectorProps) {
  const [activeStream, setActiveStream] = useState<string>("Morph");
  const [curator, setCurator] = useState("Brandon Fuller");
  const [orcid, setOrcid] = useState("0000-0002-1234-5678");
  const [rationale, setRationale] = useState("Verified diagnostic leaf/reproductive morphology on lightbox.");
  const [actionMsg, setActionMsg] = useState("");

  const activePill = props.voucher.pills.find((p) => p.stream === activeStream) || props.voucher.pills[0];
  const isVerified = props.verifiedCatalogs.includes(props.voucher.catalogNumber);

  async function doApprove() {
    await props.onApprove(curator, orcid, rationale);
    setActionMsg(`Approved & stamped (!) in ORCID ledger for ${props.voucher.catalogNumber}.`);
  }

  async function doReassign() {
    const target = props.voucher.recommended_taxon || props.voucher.species_standardized;
    await props.onReassign(target, curator, orcid, rationale);
    setActionMsg(`Reassigned ${props.voucher.catalogNumber} -> ${target} (ORCID ledger saved).`);
  }

  return (
    <aside
      className="panel-card"
      aria-label={tr(props.locale, "benchInspector")}
      style={{ display: "flex", flexDirection: "column", gap: 11, overflowY: "auto" }}
    >
      <div>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 6 }}>
          <span className="mono-num muted" style={{ fontSize: 11 }}>
            {props.voucher.catalogNumber} ({props.voucher.institutionCode}{isVerified ? "!" : ""})
          </span>
          <span
            className="chip"
            style={{
              borderColor: props.voucher.is_type_specimen ? "var(--accent-type-gold)" : "var(--border-subtle)",
              color: props.voucher.is_type_specimen ? "var(--accent-type-gold)" : "var(--text-primary)",
            }}
          >
            <Shield size={11} /> {props.voucher.determiner_tier}
          </span>
        </div>

        <h2 className="taxon-serif" style={{ margin: "4px 0 2px", fontSize: 18 }} data-testid="inspector-taxon-name">
          {props.voucher.species_standardized}
        </h2>
        <div className="muted" style={{ fontSize: 12 }}>
          {props.voucher.recordedBy} #{props.voucher.recordNumber} • {props.voucher.eventDate} • {props.voucher.county} Co., {props.voucher.stateProvince}
        </div>
        <div className="mono-num muted" style={{ fontSize: 11 }}>
          {props.voucher.decimalLatitude.toFixed(4)}, {props.voucher.decimalLongitude.toFixed(4)} • Triage: {props.voucher.triage_status}
        </div>
      </div>

      <div>
        <div style={{ fontSize: 11.5, fontWeight: 600, marginBottom: 6 }}>
          5-Stream Evidence Pill Strip ({tr(props.locale, "whyVerdict")})
        </div>
        <div className="pill-strip" data-testid="evidence-pills">
          {props.voucher.pills.map((pill) => (
            <button
              key={pill.stream}
              type="button"
              className={`evidence-pill ${activePill?.stream === pill.stream ? "active" : ""}`}
              data-testid={`evidence-pill-${pill.stream}`}
              style={{ borderColor: pill.color }}
              onClick={() => setActiveStream(pill.stream)}
            >
              <PillIcon status={pill.status} />
              <span>{pill.stream}</span>
            </button>
          ))}
        </div>
      </div>

      {activePill && (
        <div
          className="panel-card"
          data-testid="why-verdict-drawer"
          style={{ background: "var(--bg-canvas)", borderLeft: `3px solid ${activePill.color}`, padding: 10 }}
        >
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 4 }}>
            <strong style={{ fontSize: 12.5 }}>{activePill.stream}: {activePill.metric_label}</strong>
            <span className="mono-num" style={{ color: activePill.color, fontWeight: 700 }}>
              {activePill.metric_value}
            </span>
          </div>
          <div className="mono-num muted" style={{ fontSize: 11, marginBottom: 6 }}>
            Cutoff: {activePill.cutoff}
          </div>
          <p style={{ margin: "0 0 8px", fontSize: 12 }}>{activePill.explanation}</p>
          <button type="button" className="btn" data-testid="jump-to-plot-btn" onClick={props.onJumpToPlot}>
            <ExternalLink size={12} /> Jump to Linked Plot ({activePill.target_plate})
          </button>
        </div>
      )}

      <div className="panel-card" style={{ background: "var(--bg-canvas)", display: "grid", gap: 7, padding: 10 }}>
        <strong style={{ fontSize: 12 }}>ORCID Curatorial Decision Ledger</strong>
        <div className="grid-2" style={{ gap: 6 }}>
          <input className="input-ctrl" aria-label="Curator name" value={curator} onChange={(e) => setCurator(e.target.value)} />
          <input className="input-ctrl mono-num" aria-label="Curator ORCID" value={orcid} onChange={(e) => setOrcid(e.target.value)} />
        </div>
        <input className="input-ctrl" aria-label="Curatorial rationale" value={rationale} onChange={(e) => setRationale(e.target.value)} />
        <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
          <button
            type="button"
            className="btn btn-primary"
            data-testid="curation-approve-btn"
            style={{ flex: 1 }}
            onClick={() => void doApprove()}
          >
            <CheckCircle2 size={13} /> {tr(props.locale, "approveAction")}
          </button>
          <button
            type="button"
            className="btn btn-warn"
            data-testid="curation-reassign-btn"
            style={{ flex: 1 }}
            onClick={() => void doReassign()}
          >
            {tr(props.locale, "reassignAction")}: <span className="taxon-serif">{props.voucher.recommended_taxon}</span>
          </button>
        </div>
        {actionMsg && (
          <div className="mono-num" data-testid="curation-status-msg" style={{ fontSize: 11, color: "var(--stream-pass)" }}>
            {actionMsg}
          </div>
        )}
      </div>
    </aside>
  );
}
