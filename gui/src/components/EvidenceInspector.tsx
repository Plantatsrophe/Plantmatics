import { useEffect, useRef, useState } from "react";
import {
  AlertTriangle,
  Award,
  Check,
  CheckCircle2,
  Circle,
  ExternalLink,
  HelpCircle,
  History,
  Info,
  MessageSquarePlus,
  Printer,
  Settings,
  Shield,
} from "lucide-react";
import { tr } from "../i18n/translations";
import type { CuratorProfile, EvidencePill, LocaleCode, SandboxVoucher } from "../types/plantmatics";
import { formatTierLabel, formatTriageBadge } from "../utils/formatters";
import { GlossaryTip } from "./GlossaryTip";

interface EvidenceInspectorProps {
  voucher: SandboxVoucher;
  allTaxa: string[];
  activeGenus: string;
  curator: CuratorProfile;
  locale: LocaleCode;
  verifiedCatalogs: string[];
  autoAdvance: boolean;
  onToggleAutoAdvance: () => void;
  onApprove: (rationale: string) => Promise<void>;
  onReassign: (newTaxon: string, rationale: string) => Promise<void>;
  onJumpToPlot: () => void;
  onOpenHistory: () => void;
  onPrintSlip: () => Promise<void>;
  onOpenCuratorSettings: () => void;
  onDesignateType?: () => void;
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
  const [showNoteInput, setShowNoteInput] = useState(false);
  const [rationale, setRationale] = useState("Verified diagnostic foliar and reproductive traits on lightbox.");
  const [reassignDraft, setReassignDraft] = useState<string>(props.voucher.recommended_taxon || props.voucher.species_standardized);
  const [actionMsg, setActionMsg] = useState("");
  const [slipTaxon, setSlipTaxon] = useState<string>("");
  const reassignRef = useRef<HTMLInputElement>(null);
  const doApproveRef = useRef<() => Promise<void>>(async () => {});

  useEffect(() => {
    setReassignDraft(props.voucher.recommended_taxon || props.voucher.species_standardized);
    setActionMsg("");
    setSlipTaxon("");
  }, [props.voucher.catalogNumber, props.voucher.recommended_taxon, props.voucher.species_standardized]);

  useEffect(() => {
    function onKey(e: KeyboardEvent) {
      const tag = (e.target as HTMLElement | null)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" || e.ctrlKey || e.metaKey) return;
      const k = e.key.toLowerCase();
      if (k === "a") {
        e.preventDefault();
        void doApproveRef.current();
      } else if (k === "r") {
        e.preventDefault();
        reassignRef.current?.focus();
        reassignRef.current?.select();
      }
    }
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  const activePill = props.voucher.pills.find((p) => p.stream === activeStream) || props.voucher.pills[0];
  const isVerified = props.verifiedCatalogs.includes(props.voucher.catalogNumber);
  const triageBadge = formatTriageBadge(props.voucher.triage_status);
  const taxonSuggestions = Array.from(
    new Set([
      props.voucher.recommended_taxon,
      ...props.allTaxa,
      `${props.activeGenus} sp. nov.`,
      `${props.activeGenus} × hybrid`,
    ].filter(Boolean)),
  );

  async function doApprove() {
    await props.onApprove(rationale);
    setSlipTaxon(props.voucher.species_standardized);
    setActionMsg(`Approved & verified (${props.voucher.institutionCode}!) for ${props.voucher.catalogNumber}.`);
  }
  doApproveRef.current = doApprove;

  async function doReassign() {
    const target = reassignDraft.trim() || props.voucher.recommended_taxon || props.voucher.species_standardized;
    await props.onReassign(target, rationale);
    setSlipTaxon(target);
    setActionMsg(`Reassigned ${props.voucher.catalogNumber} to ${target}.`);
  }

  const glossaryKey =
    activePill?.stream === "Niche"
      ? "schoener_d"
      : activePill?.stream === "Morph"
        ? "efa_ect"
        : activePill?.stream === "Type"
          ? "tier_1b"
          : "oof_cda";

  return (
    <aside
      className="panel-card"
      aria-label={tr(props.locale, "benchInspector")}
      style={{ display: "flex", flexDirection: "column", gap: 12, overflowY: "auto" }}
    >
      <div>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 6, flexWrap: "wrap" }}>
          <span className="mono-num muted" style={{ fontSize: 11.5, fontWeight: 600 }}>
            {props.voucher.catalogNumber} ({props.voucher.institutionCode}{isVerified ? "!" : ""})
          </span>
          <span className={`status-badge ${triageBadge.tone}`}>
            <span>{triageBadge.symbol}</span> {triageBadge.label}
          </span>
        </div>

        <h2 className="taxon-serif" style={{ margin: "6px 0 4px", fontSize: 21 }} data-testid="inspector-taxon-name">
          {props.voucher.species_standardized}
        </h2>
        <div className="muted" style={{ fontSize: 12.5 }}>
          {props.voucher.recordedBy} #{props.voucher.recordNumber} • {props.voucher.eventDate}
        </div>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", marginTop: 6, gap: 6 }}>
          <span className="muted" style={{ fontSize: 12 }}>
            {props.voucher.county ? `${props.voucher.county}, ` : ""}{props.voucher.stateProvince}
          </span>
          <span className="chip" style={{ fontSize: 11 }}>
            <Shield size={11} color={props.voucher.is_type_specimen ? "var(--accent-type-gold)" : undefined} />
            {props.voucher.designated_type_status || formatTierLabel(props.voucher.determiner_tier)}
          </span>
        </div>
      </div>

      <div>
        <div style={{ fontSize: 12, fontWeight: 600, marginBottom: 7, display: "flex", alignItems: "center", gap: 6 }}>
          <span>5-Stream Evidence ({tr(props.locale, "whyVerdict")})</span>
          <GlossaryTip termKey={glossaryKey} />
        </div>
        <div className="pill-strip" data-testid="evidence-pills">
          {props.voucher.pills.map((pill) => (
            <button
              key={pill.stream}
              type="button"
              className={`evidence-pill ${activePill?.stream === pill.stream ? "active" : ""}`}
              data-testid={`evidence-pill-${pill.stream}`}
              aria-pressed={activePill?.stream === pill.stream}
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
          <button type="button" className="btn btn-ghost" data-testid="jump-to-plot-btn" onClick={props.onJumpToPlot}>
            <ExternalLink size={13} /> View in Morphospace & Map
          </button>
        </div>
      )}

      <div className="panel-card" style={{ background: "var(--bg-canvas)", display: "grid", gap: 9, padding: 12, boxShadow: "none" }}>
        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 4 }}>
          <strong style={{ fontSize: 12.5 }}>Curatorial Decision</strong>
          <div style={{ display: "flex", gap: 5 }}>
            <button type="button" className="chip" data-testid="open-curation-history-btn" title="Open ORCID Ledger History" onClick={props.onOpenHistory}>
              <History size={11} /> History
            </button>
            <button type="button" className="chip" onClick={() => setShowNoteInput((v) => !v)}>
              <MessageSquarePlus size={11} /> {showNoteInput ? "Hide" : "Note"}
            </button>
            <button type="button" className="chip" title="Edit Curator ORCID in Settings" onClick={props.onOpenCuratorSettings}>
              <Settings size={11} />
            </button>
          </div>
        </div>

        <label style={{ display: "grid", gap: 4 }}>
          <span className="muted" style={{ fontSize: 11 }}>Target Determination (Searchable • Press R)</span>
          <input
            ref={reassignRef}
            list="plantmatics-taxa-list"
            className="input-ctrl taxon-serif"
            data-testid="reassign-taxon-input"
            value={reassignDraft}
            onChange={(e) => setReassignDraft(e.target.value)}
            placeholder="Type species, sp. nov., or hybrid..."
          />
          <datalist id="plantmatics-taxa-list">
            {taxonSuggestions.map((tx) => (
              <option key={tx} value={tx} />
            ))}
          </datalist>
        </label>

        {showNoteInput && (
          <input
            className="input-ctrl"
            aria-label="Curatorial note"
            value={rationale}
            onChange={(e) => setRationale(e.target.value)}
          />
        )}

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
            {tr(props.locale, "reassignAction")}: <span className="taxon-serif">{reassignDraft || props.voucher.recommended_taxon}</span>
          </button>
        </div>

        {props.onDesignateType && (
          <button
            type="button"
            className="btn"
            data-testid="bench-designate-type-btn"
            style={{ width: "100%", justifyContent: "center", borderColor: "var(--accent-type-gold)" }}
            onClick={props.onDesignateType}
          >
            <Award size={14} color="var(--accent-type-gold)" /> Designate Type Specimen...
          </button>
        )}

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 11.5 }}>
          <span className="muted">Auto-advance to next flagged sheet</span>
          <button
            type="button"
            role="switch"
            aria-checked={props.autoAdvance}
            aria-label="Auto-advance to next flagged sheet"
            className="mac-switch"
            data-testid="bench-auto-advance-toggle"
            onClick={props.onToggleAutoAdvance}
          >
            <span className="mac-switch-knob" />
          </button>
        </div>

        {actionMsg && (
          <div data-testid="curation-status-msg" style={{ fontSize: 12, color: "var(--stream-pass)", fontWeight: 500 }}>
            {actionMsg}
          </div>
        )}

        {(isVerified || slipTaxon) && (
          <div className="annotation-slip-preview" data-testid="archival-annotation-slip">
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", borderBottom: "1px solid #C9BDA4", paddingBottom: 3, marginBottom: 5 }}>
              <span style={{ fontSize: 9.5, letterSpacing: "0.08em", textTransform: "uppercase" }}>
                Archival Annotation Slip • {props.voucher.institutionCode}
              </span>
              <button
                type="button"
                data-testid="export-slip-btn"
                onClick={() => void props.onPrintSlip()}
                style={{ background: "none", border: "none", cursor: "pointer", color: "#1F7A55", display: "inline-flex", alignItems: "center", gap: 3, fontSize: 10.5, fontWeight: 600 }}
              >
                <Printer size={11} /> Export 300-DPI Slip
              </button>
            </div>
            <div className="taxon-serif" style={{ fontSize: 14, fontWeight: 600 }}>
              {slipTaxon || props.voucher.species_standardized}
            </div>
            <div style={{ fontSize: 11, marginTop: 4 }}>
              Det. {props.curator.curatorName} (ORCID {props.curator.curatorOrcid}) • {new Date().toISOString().slice(0, 10)}
            </div>
          </div>
        )}
      </div>
    </aside>
  );
}
