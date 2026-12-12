import { useState } from "react";
import { AlertTriangle, CheckCircle2, Cpu, Download, Lock, Package, ShieldCheck, XCircle } from "lucide-react";
import { apiClient } from "../api/client";
import { tr } from "../i18n/translations";
import type {
  CommunityPlugin,
  CuratorProfile,
  DownloadAsset,
  LocaleCode,
  SandboxVoucher,
  SidecarAuditResult,
} from "../types/plantmatics";

interface SidecarPluginStudioProps {
  locale: LocaleCode;
  activeBauplanId: string;
  curator: CuratorProfile;
  sampleVoucher: SandboxVoucher | null;
  hubPlugins: CommunityPlugin[];
  downloads: DownloadAsset[];
  onDownloadPluginPack: (plugin: CommunityPlugin) => Promise<void>;
  onToast: (msg: string) => void;
}

export function SidecarPluginStudio(props: SidecarPluginStudioProps) {
  const [organTarget, setOrganTarget] = useState("capitulum_involucre");
  const [boxes, setBoxes] = useState<Array<{ x: number; y: number }>>([
    { x: 46, y: 24 },
    { x: 38, y: 68 },
  ]);
  const [audit, setAudit] = useState<SidecarAuditResult | null>(null);
  const [auditPct, setAuditPct] = useState(0);
  const [pkgMsg, setPkgMsg] = useState("");
  const [busy, setBusy] = useState(false);

  async function runAudit(preset: "clean" | "noisy_synthetic") {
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
          ? "Sidecar passed all 4 Trait Validity Gates; .pmplugin export unlocked."
          : "4-Gate Firewall rejected noisy synthetic sidecar.",
      );
    } catch (err) {
      setPkgMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }

  async function handlePackagePlugin() {
    if (!audit) return;
    setBusy(true);
    try {
      const outPath = `/tmp/plantmatics_${props.activeBauplanId}_${organTarget}.pmplugin`;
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
      setPkgMsg(`Blocked: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 16, maxWidth: 1380, margin: "0 auto" }}>
      <div className="grid-golden">
        <section className="panel-card" style={{ display: "flex", flexDirection: "column", gap: 12 }}>
          <h2 className="panel-title">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
              <Cpu size={16} color="var(--accent-botanical)" />
              {tr(props.locale, "sidecarTitle")}
            </span>
          </h2>

          <div style={{ display: "flex", gap: 10, alignItems: "center", justifyContent: "space-between", flexWrap: "wrap" }}>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
              <span className="muted">Target Organ</span>
              <input className="input-ctrl" value={organTarget} onChange={(e) => setOrganTarget(e.target.value)} />
            </label>
            <span className="chip">Annotated Regions: {boxes.length}</span>
          </div>

          <div
            data-testid="sidecar-annotator-canvas"
            style={{
              position: "relative",
              height: 240,
              background: "var(--bg-lightbox)",
              borderRadius: 12,
              border: "1px solid var(--border-subtle)",
              overflow: "hidden",
              cursor: "crosshair",
              display: "flex",
              alignItems: "center",
              justifyContent: "center",
            }}
            onClick={(e) => {
              const r = e.currentTarget.getBoundingClientRect();
              const x = Math.round(((e.clientX - r.left) / r.width) * 100);
              const y = Math.round(((e.clientY - r.top) / r.height) * 100);
              setBoxes((b) => [...b, { x, y }]);
            }}
          >
            {props.sampleVoucher && (
              <img
                src={props.sampleVoucher.sheet_image_uri}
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
              Click anywhere on specimen to place an organ training box
            </div>
            {boxes.map((b, idx) => (
              <div
                key={idx}
                style={{
                  position: "absolute",
                  left: `${b.x}%`,
                  top: `${b.y}%`,
                  width: 48,
                  height: 38,
                  transform: "translate(-50%, -50%)",
                  border: "2px solid var(--stream-caution)",
                  background: "rgba(230,159,0,0.18)",
                  borderRadius: 6,
                  pointerEvents: "none",
                }}
              />
            ))}
          </div>

          <div style={{ display: "flex", gap: 8, flexWrap: "wrap" }}>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="sidecar-audit-clean-btn"
              disabled={busy}
              onClick={() => void runAudit("clean")}
            >
              <ShieldCheck size={14} /> {tr(props.locale, "auditClean")}
            </button>
            <button
              type="button"
              className="btn btn-warn"
              data-testid="sidecar-audit-noisy-btn"
              disabled={busy}
              onClick={() => void runAudit("noisy_synthetic")}
            >
              <AlertTriangle size={14} /> {tr(props.locale, "auditNoisy")}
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
          <div style={{ display: "flex", flexDirection: "column", gap: 10 }}>
            {props.hubPlugins.map((pl) => {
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
    </div>
  );
}
