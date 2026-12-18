import { useEffect, useState } from "react";
import { AlertTriangle, BookOpen, CheckCircle2, Cpu, Download, Lock, Package, Search, ShieldCheck, Sparkles, Trash2, XCircle } from "lucide-react";
import { apiClient } from "../api/client";
import { visionTrainingApi, type TrainingTutorialStep } from "../api/visionTrainingApi";
import { GlossaryTip } from "../components/GlossaryTip";
import { VisionTrainingTutorialModal } from "../components/VisionTrainingTutorialModal";
import { VisionTrainingWizard } from "../components/VisionTrainingWizard";
import { tr } from "../i18n/translations";
import { resolveMediaUrl } from "../utils/mediaUrl";
import { useTutorialUiAction } from "../utils/tutorialEvents";
import type {
  CommunityPlugin,
  CuratorProfile,
  DownloadAsset,
  LocaleCode,
  SandboxVoucher,
  SidecarAuditResult,
} from "../types/plantmatics";

interface SidecarBox {
  id: number;
  x: number;
  y: number;
  w: number;
  h: number;
  label: string;
}

interface SidecarPluginStudioProps {
  locale: LocaleCode;
  activeBauplanId: string;
  curator: CuratorProfile;
  sampleVoucher: SandboxVoucher | null;
  vouchers?: SandboxVoucher[];
  hubPlugins: CommunityPlugin[];
  downloads: DownloadAsset[];
  studyExportsDir?: string;
  onDownloadPluginPack: (plugin: CommunityPlugin) => Promise<void>;
  onToast: (msg: string) => void;
}

export function SidecarPluginStudio(props: SidecarPluginStudioProps) {
  const [studioMode, setStudioMode] = useState<"auditor_hub" | "training_wizard">("auditor_hub");
  const [tutorialOpen, setTutorialOpen] = useState(false);
  const [tutorialSteps, setTutorialSteps] = useState<TrainingTutorialStep[]>([]);
  const [wizardJumpStep, setWizardJumpStep] = useState<number | undefined>(undefined);
  const [organTarget, setOrganTarget] = useState("leaf_lamina");
  const [boxes, setBoxes] = useState<SidecarBox[]>(() =>
    (props.sampleVoucher?.organ_regions || []).slice(0, 6).map((org, idx) => ({
      id: idx + 1,
      x: org.x,
      y: org.y,
      w: org.w,
      h: org.h,
      label: org.label || org.zone,
    })),
  );
  const [selectedBoxId, setSelectedBoxId] = useState<number | null>(null);
  const [draftBox, setDraftBox] = useState<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  const [hubQuery, setHubQuery] = useState("");
  const [audit, setAudit] = useState<SidecarAuditResult | null>(null);
  const [auditPct, setAuditPct] = useState(0);
  const [pkgMsg, setPkgMsg] = useState("");
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    void visionTrainingApi.getTemplates(props.activeBauplanId).then((r) => setTutorialSteps(r.tutorial_steps)).catch(() => null);
  }, [props.activeBauplanId]);
  useTutorialUiAction("sidecar_studio", (a) => { if (a.tab === "auditor_hub" || a.tab === "training_wizard") setStudioMode(a.tab); });

  useEffect(() => {
    setBoxes(
      (props.sampleVoucher?.organ_regions || []).slice(0, 6).map((org, idx) => ({
        id: idx + 1,
        x: org.x,
        y: org.y,
        w: org.w,
        h: org.h,
        label: org.label || org.zone,
      })),
    );
  }, [props.sampleVoucher?.catalogNumber, props.sampleVoucher?.organ_regions]);

  async function runAudit(preset: "empirical" | "permuted_null") {
    setBusy(true);
    setPkgMsg("");
    setAuditPct(42);
    try {
      const res = await apiClient.runSidecarAudit({
        trait_name: `${organTarget} morphology`,
        bauplan_id: props.activeBauplanId,
        organ_target: organTarget,
        preset,
      });
      setAudit(res);
      setAuditPct(100);
      props.onToast(
        res.passed_all_gates
          ? "Sidecar passed all 4 empirical Trait Validity Gates; .pmplugin export unlocked."
          : preset === "permuted_null"
            ? "4-Gate Firewall correctly rejected label-permuted null control on real organ crops."
            : "4-Gate Firewall flagged low repeatability/calibration on active study organ crops.",
      );
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setPkgMsg(em);
      props.onToast(`Sidecar 4-gate audit failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handlePackagePlugin() {
    if (!audit) return;
    setBusy(true);
    try {
      const baseDir = props.studyExportsDir || "exports/plugins";
      const outPath = `${baseDir}/plantmatics_${props.activeBauplanId}_${organTarget}.pmplugin`;
      const res = await apiClient.buildPmplugin({
        output_plugin_path: outPath,
        plugin_id: `custom_${props.activeBauplanId}_${organTarget}`,
        display_name: `Custom ${organTarget} Sidecar`,
        bauplan_id: props.activeBauplanId,
        organ_target: organTarget,
        author_name: props.curator.curatorName,
        author_orcid: props.curator.curatorOrcid,
        audit_scorecard: audit,
      });
      setPkgMsg(`Signed .pmplugin bundle ready (${String(res.plugin_id)} • SHA-256 verified)`);
      props.onToast("Signed .pmplugin community bundle created.");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setPkgMsg(`Blocked: ${em}`);
      props.onToast(`Plugin packaging blocked: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  function toPctPoint(e: React.PointerEvent<HTMLDivElement>) {
    const r = e.currentTarget.getBoundingClientRect();
    return {
      x: Math.max(0, Math.min(100, ((e.clientX - r.left) / Math.max(1, r.width)) * 100)),
      y: Math.max(0, Math.min(100, ((e.clientY - r.top) / Math.max(1, r.height)) * 100)),
    };
  }

  const filteredPlugins = props.hubPlugins.filter((pl) => {
    const q = hubQuery.trim().toLowerCase();
    if (!q) return true;
    return `${pl.name} ${pl.target_clade} ${pl.author} ${pl.bauplan_id}`.toLowerCase().includes(q);
  });

  return (
    <div className="workspace-fluid">
      <div className="panel-card" style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 10, padding: "11px 16px" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <button
            type="button"
            className={`chip ${studioMode === "auditor_hub" ? "active" : ""}`}
            data-testid="open-auditor-hub-tab-btn"
            onClick={() => setStudioMode("auditor_hub")}
          >
            <ShieldCheck size={12} /> 4-Gate Auditor & Plugin Hub
          </button>
          <button
            type="button"
            className={`chip ${studioMode === "training_wizard" ? "active" : ""}`}
            data-testid="open-training-wizard-tab-btn"
            onClick={() => setStudioMode("training_wizard")}
          >
            <Sparkles size={12} /> Guided 5-Step Vision Model Training Studio
          </button>
        </div>
        <button
          type="button"
          className="btn"
          data-testid="start-training-tutorial-btn"
          style={{ padding: "5px 11px", fontSize: 12 }}
          onClick={() => setTutorialOpen(true)}
        >
          <BookOpen size={13} /> Train Your First Model Tutorial
        </button>
      </div>

      {studioMode === "training_wizard" ? (
        <VisionTrainingWizard
          activeBauplanId={props.activeBauplanId}
          curator={props.curator}
          vouchers={props.vouchers || (props.sampleVoucher ? [props.sampleVoucher] : [])}
          studyExportsDir={props.studyExportsDir}
          externalStep={wizardJumpStep}
          onOpenTutorial={() => setTutorialOpen(true)}
          onToast={props.onToast}
        />
      ) : (
      <div className="grid-golden">
        <section className="panel-card" style={{ display: "flex", flexDirection: "column", gap: 12 }}>
          <h2 className="panel-title">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
              <Cpu size={16} color="var(--accent-botanical)" />
              {tr(props.locale, "sidecarTitle")}
              <GlossaryTip termKey="icc_gate" />
            </span>
          </h2>

          <div style={{ display: "flex", gap: 8, alignItems: "center", justifyContent: "space-between", flexWrap: "wrap" }}>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
              <span className="muted">Target Organ</span>
              <input className="input-ctrl" value={organTarget} onChange={(e) => setOrganTarget(e.target.value)} />
            </label>
            <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
              <span className="chip" data-testid="sidecar-box-count">Annotated Regions: {boxes.length}</span>
              {selectedBoxId !== null && (
                <button
                  type="button"
                  className="btn btn-warn"
                  data-testid="sidecar-delete-box-btn"
                  style={{ padding: "4px 9px", fontSize: 11.5 }}
                  onClick={() => {
                    setBoxes((prev) => prev.filter((b) => b.id !== selectedBoxId));
                    setSelectedBoxId(null);
                  }}
                >
                  <Trash2 size={12} /> Delete Box
                </button>
              )}
            </div>
          </div>

          <div
            data-testid="sidecar-annotator-canvas"
            className="sidecar-canvas-stage"
            onPointerDown={(e) => {
              const pt = toPctPoint(e);
              setSelectedBoxId(null);
              setDraftBox({ x0: pt.x, y0: pt.y, x1: pt.x, y1: pt.y });
            }}
            onPointerMove={(e) => {
              if (!draftBox) return;
              const pt = toPctPoint(e);
              setDraftBox((prev) => (prev ? { ...prev, x1: pt.x, y1: pt.y } : null));
            }}
            onPointerUp={() => {
              if (!draftBox) return;
              const x = Math.min(draftBox.x0, draftBox.x1);
              const y = Math.min(draftBox.y0, draftBox.y1);
              const w = Math.max(8, Math.abs(draftBox.x1 - draftBox.x0));
              const h = Math.max(8, Math.abs(draftBox.y1 - draftBox.y0));
              const id = Date.now();
              setBoxes((prev) => [...prev, { id, x, y, w, h, label: organTarget }]);
              setSelectedBoxId(id);
              setDraftBox(null);
            }}
          >
            {props.sampleVoucher && (
              <img
                src={resolveMediaUrl(props.sampleVoucher.sheet_image_uri)}
                draggable={false}
                alt="Real herbarium sheet organ annotator"
                style={{ height: "100%", objectFit: "contain" }}
              />
            )}
            <div
              style={{
                position: "absolute",
                bottom: 10,
                left: "50%",
                transform: "translateX(-50%)",
                padding: "4px 10px",
                borderRadius: 999,
                fontSize: 11,
                background: "rgba(16,20,25,0.85)",
                color: "#E6EDF5",
                border: "1px solid rgba(255,255,255,0.14)",
                pointerEvents: "none",
              }}
            >
              Drag to draw an organ box • Click a box to select or delete
            </div>
            {boxes.map((b) => {
              const sel = b.id === selectedBoxId;
              return (
                <div
                  key={b.id}
                  onPointerDown={(ev) => {
                    ev.stopPropagation();
                    setSelectedBoxId(b.id);
                  }}
                  style={{
                    position: "absolute",
                    left: `${b.x}%`,
                    top: `${b.y}%`,
                    width: `${b.w}%`,
                    height: `${b.h}%`,
                    border: `2px solid ${sel ? "#56B4E9" : "var(--stream-caution)"}`,
                    background: sel ? "rgba(86,180,233,0.2)" : "rgba(230,159,0,0.18)",
                    borderRadius: 6,
                    cursor: "pointer",
                  }}
                >
                  <span style={{ position: "absolute", top: -18, left: 0, fontSize: 10, padding: "1px 5px", borderRadius: 4, background: "rgba(16,20,25,0.9)", color: "#F7E3B8", whiteSpace: "nowrap" }}>
                    {b.label}
                  </span>
                </div>
              );
            })}
            {draftBox && (
              <div
                style={{
                  position: "absolute",
                  left: `${Math.min(draftBox.x0, draftBox.x1)}%`,
                  top: `${Math.min(draftBox.y0, draftBox.y1)}%`,
                  width: `${Math.abs(draftBox.x1 - draftBox.x0)}%`,
                  height: `${Math.abs(draftBox.y1 - draftBox.y0)}%`,
                  border: "2px dashed #56B4E9",
                  background: "rgba(86,180,233,0.14)",
                  borderRadius: 6,
                  pointerEvents: "none",
                }}
              />
            )}
          </div>

          <div style={{ display: "flex", gap: 8, flexWrap: "wrap", alignItems: "center" }}>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="sidecar-audit-clean-btn"
              disabled={busy}
              onClick={() => void runAudit("empirical")}
            >
              <ShieldCheck size={14} /> Audit Active Study Organ Crops
            </button>
            <button
              type="button"
              className="btn"
              data-testid="package-pmplugin-btn"
              title={!audit?.passed_all_gates ? "Locked until all 4 Trait Validity Gates pass" : "Package signed .pmplugin bundle"}
              disabled={!audit?.passed_all_gates || busy}
              onClick={() => void handlePackagePlugin()}
            >
              <Package size={14} /> Package .pmplugin
            </button>
            <button
              type="button"
              className="btn btn-ghost"
              data-testid="sidecar-audit-noisy-btn"
              style={{ marginLeft: "auto", fontSize: 11.5 }}
              disabled={busy}
              onClick={() => void runAudit("permuted_null")}
            >
              <AlertTriangle size={12} /> Test Firewall (Permuted Null Control)
            </button>
          </div>
          {!audit?.passed_all_gates && (
            <div className="constraint-note" data-testid="pmplugin-lock-note">
              <Lock size={12} /> Packaging unlocks only after all 4 Trait Validity Gates pass.
            </div>
          )}

          {auditPct > 0 && (
            <div className="progress-track">
              <div className={`progress-fill ${busy ? "active" : ""}`} style={{ width: `${auditPct}%` }} />
            </div>
          )}

          {audit && (
            <div
              className={`guardrail-banner ${audit.passed_all_gates ? "ok" : "err"}`}
              data-testid="sidecar-audit-verdict"
              style={{ flexDirection: "column", alignItems: "stretch", marginBottom: 0 }}
            >
              <strong style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
                {audit.passed_all_gates ? <CheckCircle2 size={16} color="var(--stream-pass)" /> : <XCircle size={16} color="var(--stream-conflict)" />}
                {audit.verdict}
              </strong>
              <div style={{ display: "grid", gap: 6, marginTop: 8 }}>
                {audit.gates.map((g) => (
                  <div key={g.gate} style={{ fontSize: 12.5, display: "flex", justifyContent: "space-between", gap: 8 }}>
                    <span><strong>{g.passed ? "PASS" : "FAIL"}</strong> • {g.gate}</span>
                    <span className="mono-num">{g.metric}: {g.value} ({g.threshold})</span>
                  </div>
                ))}
              </div>
            </div>
          )}

          {pkgMsg && <div data-testid="pmplugin-export-msg" style={{ fontSize: 12.5, color: "var(--stream-pass)", fontWeight: 500 }}>{pkgMsg}</div>}
        </section>

        <section className="panel-card" style={{ display: "flex", flexDirection: "column", gap: 12 }}>
          <h2 className="panel-title">
            <span>{tr(props.locale, "pluginHub")}</span>
            <span className="muted" style={{ fontSize: 12, fontWeight: 500 }}>4-Gate Verified Packs</span>
          </h2>
          <div style={{ position: "relative" }}>
            <Search size={13} color="var(--text-muted)" style={{ position: "absolute", left: 10, top: 10 }} />
            <input
              className="input-ctrl"
              data-testid="hub-search-input"
              style={{ width: "100%", paddingLeft: 30, fontSize: 12.5 }}
              placeholder="Search community .pmplugin packs by clade, organ, or author..."
              value={hubQuery}
              onChange={(e) => setHubQuery(e.target.value)}
            />
          </div>
          <div style={{ display: "flex", flexDirection: "column", gap: 10 }}>
            {filteredPlugins.map((pl) => {
              const dl = props.downloads.find((d) => d.asset_id === pl.plugin_id);
              const isDl = dl?.status === "downloading" || dl?.status === "verifying";
              const installed = dl?.status === "installed";
              return (
                <article
                  key={pl.plugin_id}
                  className="panel-card"
                  data-testid={`hub-plugin-${pl.plugin_id}`}
                  style={{ background: "var(--bg-canvas)", boxShadow: "none", display: "flex", flexDirection: "column", gap: 7, padding: 14 }}
                >
                  <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                    <strong style={{ fontSize: 13.5 }}>{pl.name}</strong>
                    <span className="chip active">4-Gate Verified</span>
                  </div>
                  <div className="muted" style={{ fontSize: 12 }}>{pl.target_clade} • {pl.author}</div>
                  <div className="mono-num muted" style={{ fontSize: 11.5 }}>
                    ICC {pl.gate_scores.icc} • IoU {pl.gate_scores.mean_iou} • OOF r {pl.gate_scores.oof_r} • {pl.size_mb} MB
                  </div>
                  {dl && (
                    <div style={{ display: "flex", alignItems: "center", gap: 8 }}>
                      <div className="progress-track" style={{ flex: 1 }}>
                        <div className={`progress-fill ${isDl ? "active" : ""}`} style={{ width: `${dl.pct}%` }} />
                      </div>
                      <span className="mono-num muted" style={{ fontSize: 11 }}>{Math.round(dl.pct)}%</span>
                    </div>
                  )}
                  <div style={{ display: "flex", justifyContent: "flex-end" }}>
                    <button
                      type="button"
                      className={`btn ${installed ? "" : "btn-primary"}`}
                      data-testid={`install-plugin-${pl.plugin_id}`}
                      disabled={isDl}
                      onClick={() => void props.onDownloadPluginPack(pl)}
                    >
                      {installed ? <CheckCircle2 size={14} color="var(--stream-pass)" /> : <Download size={14} />}
                      {installed ? "Installed & Active" : isDl ? "Downloading..." : "Download & Activate"}
                    </button>
                  </div>
                </article>
              );
            })}
          </div>
        </section>
      </div>
      )}

      <VisionTrainingTutorialModal
        open={tutorialOpen}
        steps={tutorialSteps}
        onJumpToStep={(wStep) => {
          setStudioMode("training_wizard");
          setWizardJumpStep(wStep);
        }}
        onClose={() => setTutorialOpen(false)}
      />
    </div>
  );
}
