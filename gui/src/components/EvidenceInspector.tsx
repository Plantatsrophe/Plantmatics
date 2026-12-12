import { useState } from "react";
import { AlertTriangle, Check, CheckCircle2, Circle, ExternalLink, HelpCircle, Info, Settings, Shield } from "lucide-react";
import { tr } from "../i18n/translations";
import type { CuratorProfile, EvidencePill, LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface EvidenceInspectorProps {
  voucher: SandboxVoucher;
  curator: CuratorProfile;
  locale: LocaleCode;
  verifiedCatalogs: string[];
  onApprove: (rationale: string) => Promise<void>;
  onReassign: (newTaxon: string, rationale: string) => Promise<void>;
  onJumpToPlot: () => void;
  onOpenCuratorSettings: () => void;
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
  const [rationale, setRationale] = useState("Verified diagnostic foliar and reproductive traits on sheet lightbox.");
  const [actionMsg, setActionMsg] = useState("");

  const activePill = props.voucher.pills.find((p) => p.stream === activeStream) || props.voucher.pills[0];
  const isVerified = props.verifiedCatalogs.includes(props.voucher.catalogNumber);

  async function doApprove() {
    await props.onApprove(rationale);
    setActionMsg(`Approved & verified (${props.voucher.institutionCode}!) for ${props.voucher.catalogNumber}.`);
  }

  async function doReassign() {
    const target = props.voucher.recommended_taxon || props.voucher.species_standardized;
    await props.onReassign(target, rationale);
    setActionMsg(`Reassigned ${props.voucher.catalogNumber} to ${target}.`);
  }

  return (
    <aside
      className="panel-card"
      aria-label={tr(props.locale, "benchInspector")}
      style={{ display: "flex", flexDirection: "column", gap: 13, overflowY: "auto" }}
    >
      <div>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 6 }}>
          <span className="mono-num muted" style={{ fontSize: 11.5, fontWeight: 600 }}>
            {props.voucher.catalogNumber} ({props.voucher.institutionCode}{isVerified ? "!" : ""})
          </span>
          <span
            className="chip"
            style={{
              borderColor: props.voucher.is_type_specimen ? "var(--accent-type-gold)" : "var(--border-subtle)",
              color: props.voucher.is_type_specimen ? "var(--accent-type-gold)" : "var(--text-primary)",
            }}
          >
            <Shield size={11} /> {props.voucher.determiner_tier.replace(/_/g, " ")}
          </span>
        </div>

        <h2 className="taxon-serif" style={{ margin: "6px 0 3px", fontSize: 20 }} data-testid="inspector-taxon-name">
          {props.voucher.species_standardized}
        </h2>
        <div className="muted" style={{ fontSize: 12.5 }}>
          {props.voucher.recordedBy} #{props.voucher.recordNumber} • {props.voucher.eventDate}
        </div>
        <div className="muted" style={{ fontSize: 12 }}>
          {props.voucher.county ? `${props.voucher.county}, ` : ""}{props.voucher.stateProvince} •{" "}
          <span className="mono-num">
            {props.voucher.decimalLatitude.toFixed(3)}, {props.voucher.decimalLongitude.toFixed(3)}
          </span>
        </div>
      </div>

      <div>
        <div style={{ fontSize: 12, fontWeight: 600, marginBottom: 7 }}>
          5-Stream Evidence ({tr(props.locale, "whyVerdict")})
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
          style={{ background: "var(--bg-canvas)", borderLeft: `3px solid ${activePill.color}`, padding: 12, boxShadow: "none" }}
        >
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 4 }}>
            <strong style={{ fontSize: 12.5 }}>{activePill.stream} • {activePill.metric_label}</strong>
            <span className="mono-num" style={{ color: activePill.color, fontWeight: 700 }}>
              {activePill.metric_value}
            </span>
          </div>
          <div className="muted" style={{ fontSize: 11, marginBottom: 6 }}>Reference Cutoff: {activePill.cutoff}</div>
          <p style={{ margin: "0 0 10px", fontSize: 12.5 }}>{activePill.explanation}</p>
          <button type="button" className="btn" data-testid="jump-to-plot-btn" onClick={props.onJumpToPlot}>
            <ExternalLink size={13} /> View in Morphospace & Map
          </button>
        </div>
      )}

      <div className="panel-card" style={{ background: "var(--bg-canvas)", display: "grid", gap: 9, padding: 12, boxShadow: "none" }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
          <strong style={{ fontSize: 12.5 }}>Curatorial Decision</strong>
          <button
            type="button"
            className="chip"
            title="Edit Curator Name and ORCID in Settings"
            onClick={props.onOpenCuratorSettings}
          >
            <Settings size={11} /> {props.curator.curatorName}
          </button>
        </div>
        <input
          className="input-ctrl"
          aria-label="Curatorial note"
          value={rationale}
          onChange={(e) => setRationale(e.target.value)}
        />
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
          <button
            type="button"
            className="btn btn-primary"
            data-testid="curation-approve-btn"
            style={{ flex: 1 }}
            onClick={() => void doApprove()}
          >
            <CheckCircle2 size={14} /> {tr(props.locale, "approveAction")}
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
          <div data-testid="curation-status-msg" style={{ fontSize: 12, color: "var(--stream-pass)", fontWeight: 500 }}>
            {actionMsg}
          </div>
        )}
      </div>
    </aside>
  );
}
