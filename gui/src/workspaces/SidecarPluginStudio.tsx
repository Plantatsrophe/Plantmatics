import { useState } from "react";
import { AlertTriangle, CheckCircle2, Cpu, Download, Package, ShieldCheck, XCircle } from "lucide-react";
import { apiClient } from "../api/client";
import { tr } from "../i18n/translations";
import type { CommunityPlugin, LocaleCode, SandboxVoucher, SidecarAuditResult } from "../types/plantmatics";

interface SidecarPluginStudioProps {
  locale: LocaleCode;
  activeBauplanId: string;
  sampleVoucher: SandboxVoucher | null;
  hubPlugins: CommunityPlugin[];
  onInstallPluginBauplan: (plugin: CommunityPlugin) => void;
  onLog: (msg: string) => void;
}

export function SidecarPluginStudio(props: SidecarPluginStudioProps) {
  const [organTarget, setOrganTarget] = useState("capitulum_involucre");
  const [boxes, setBoxes] = useState<Array<{ x: number; y: number }>>([
    { x: 46, y: 20 },
    { x: 35, y: 74 },
  ]);
  const [audit, setAudit] = useState<SidecarAuditResult | null>(null);
  const [pkgMsg, setPkgMsg] = useState("");
  const [busy, setBusy] = useState(false);

  async function runAudit(preset: "clean" | "noisy_synthetic") {
    setBusy(true);
    setPkgMsg("");
    try {
      const res = await apiClient.runSidecarAudit({
        trait_name: `${organTarget} length/shape`,
        bauplan_id: props.activeBauplanId,
        organ_target: organTarget,
        preset,
      });
      setAudit(res);
      props.onLog(`[Sidecar 4-Gate Audit] ${preset} sidecar verdict: ${res.verdict}`);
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
        author_name: "Brandon Fuller",
        author_orcid: "0000-0002-1234-5678",
        audit_scorecard: audit,
      });
      setPkgMsg(`Packaged 4-Gate verified .pmplugin -> ${String(res.plugin_path)} (SHA256 ${String(res.bundle_sha256).slice(0, 12)}...)`);
      props.onLog(`[.pmplugin] Built signed plugin bundle: ${String(res.plugin_path)}`);
    } catch (err) {
      setPkgMsg(`Blocked: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12, maxWidth: 1440, margin: "0 auto" }}>
      <div className="grid-2">
        <section className="panel-card" style={{ display: "flex", flexDirection: "column", gap: 10 }}>
          <h2 className="panel-title">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <Cpu size={16} color="var(--accent-botanical)" />
              {tr(props.locale, "sidecarTitle")}
            </span>
          </h2>

          <div style={{ display: "flex", gap: 8, alignItems: "center", flexWrap: "wrap" }}>
            <label style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <span className="muted">Target Organ:</span>
              <input
                className="input-ctrl mono-num"
                value={organTarget}
                onChange={(e) => setOrganTarget(e.target.value)}
              />
            </label>
            <span className="mono-num muted">Few-Shot Boxes: {boxes.length}</span>
          </div>

          <div
            data-testid="sidecar-annotator-canvas"
            style={{
              position: "relative",
              height: 220,
              background: "var(--bg-lightbox)",
              borderRadius: 8,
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
                alt="Few-shot organ annotation target"
                style={{ height: "100%", objectFit: "contain", opacity: 0.85 }}
              />
            )}
            {boxes.map((b, idx) => (
              <div
                key={idx}
                style={{
                  position: "absolute",
                  left: `${b.x}%`,
                  top: `${b.y}%`,
                  width: 44,
                  height: 36,
                  transform: "translate(-50%, -50%)",
                  border: "2px solid var(--stream-caution)",
                  background: "rgba(230,159,0,0.18)",
                  borderRadius: 4,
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
              disabled={!audit?.passed_all_gates || busy}
              onClick={() => void handlePackagePlugin()}
            >
              <Package size={14} /> Export Signed .pmplugin
            </button>
          </div>

          {audit && (
            <div
              className={`guardrail-banner ${audit.passed_all_gates ? "ok" : "err"}`}
              data-testid="sidecar-audit-verdict"
              style={{ flexDirection: "column", alignItems: "stretch", marginBottom: 0 }}
            >
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                <strong style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                  {audit.passed_all_gates ? <CheckCircle2 size={16} color="var(--stream-pass)" /> : <XCircle size={16} color="var(--stream-conflict)" />}
                  Verdict: {audit.verdict}
                </strong>
                <span className="mono-num muted" style={{ fontSize: 11 }}>
                  sig: {audit.scorecard_signature.slice(0, 12)}
                </span>
              </div>
              <div style={{ display: "grid", gap: 5, marginTop: 6 }}>
                {audit.gates.map((g) => (
                  <div key={g.gate} style={{ fontSize: 12, display: "flex", justifyContent: "space-between", gap: 8 }}>
                    <span>
                      <strong>{g.passed ? "PASS" : "FAIL"}</strong> — {g.gate}
                    </span>
                    <span className="mono-num">
                      {g.metric}: {g.value} ({g.threshold})
                    </span>
                  </div>
                ))}
              </div>
            </div>
          )}

          {pkgMsg && <div className="mono-num" data-testid="pmplugin-export-msg" style={{ fontSize: 11.5 }}>{pkgMsg}</div>}
        </section>

        <section className="panel-card" style={{ display: "flex", flexDirection: "column", gap: 10 }}>
          <h2 className="panel-title">
            <span>{tr(props.locale, "pluginHub")}</span>
            <span className="mono-num muted" style={{ fontSize: 11 }}>4-Gate Signed Bundles</span>
          </h2>
          <div style={{ display: "flex", flexDirection: "column", gap: 8 }}>
            {props.hubPlugins.map((pl) => (
              <article
                key={pl.plugin_id}
                className="panel-card"
                data-testid={`hub-plugin-${pl.plugin_id}`}
                style={{ background: "var(--bg-canvas)", display: "flex", flexDirection: "column", gap: 6 }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                  <strong>{pl.name}</strong>
                  <span className="chip active" style={{ fontSize: 10.5 }}>4-Gate Verified</span>
                </div>
                <div className="muted" style={{ fontSize: 12 }}>{pl.target_clade} • {pl.author}</div>
                <div className="mono-num muted" style={{ fontSize: 11 }}>
                  ICC {pl.gate_scores.icc} • IoU {pl.gate_scores.mean_iou} • OOF r {pl.gate_scores.oof_r} • Drift {pl.gate_scores.scale_drift_pct}%
                </div>
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                  <span className="mono-num muted" style={{ fontSize: 10.5 }}>{pl.repository} ({pl.size_mb} MB)</span>
                  <button
                    type="button"
                    className="btn"
                    data-testid={`install-plugin-${pl.plugin_id}`}
                    onClick={() => props.onInstallPluginBauplan(pl)}
                  >
                    <Download size={13} /> Activate Pack
                  </button>
                </div>
              </article>
            ))}
          </div>
        </section>
      </div>
    </div>
  );
}
