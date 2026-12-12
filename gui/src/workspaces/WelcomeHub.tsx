import { useState } from "react";
import { ArrowRight, CheckCircle2, GraduationCap, Link2, Sparkles } from "lucide-react";
import { apiClient } from "../api/client";
import { tr } from "../i18n/translations";
import type { GoalRecipe, LocaleCode, TutorialSummary } from "../types/plantmatics";

interface WelcomeHubProps {
  locale: LocaleCode;
  tutorials: TutorialSummary[];
  recipes: GoalRecipe[];
  completedTutorials: string[];
  onStartTutorial: (tutorialId: string) => Promise<void>;
  onSelectRecipe: (recipe: GoalRecipe) => void;
  onLog: (msg: string) => void;
  onConnectionTested: (ok: boolean) => void;
}

export function WelcomeHub(props: WelcomeHubProps) {
  const [sshUrl, setSshUrl] = useState(apiClient.getConnection().baseUrl || "");
  const [sshToken, setSshToken] = useState(apiClient.getConnection().apiToken || "");
  const [connMsg, setConnMsg] = useState<string>("");

  async function handleTestRemote() {
    apiClient.setConnection({ baseUrl: sshUrl.trim(), apiToken: sshToken.trim() || undefined });
    try {
      const res = await apiClient.health();
      setConnMsg(`Connected: Plantmatics ${res.version} (SSH attach ready)`);
      props.onConnectionTested(true);
      props.onLog(`[Remote/Local API] Verified backend health (${res.version})`);
    } catch (err) {
      const msg = err instanceof Error ? err.message : String(err);
      setConnMsg(`Connection failed: ${msg}`);
      props.onConnectionTested(false);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14, maxWidth: 1380, margin: "0 auto" }}>
      <section className="panel-card" style={{ borderColor: "rgba(63,163,122,0.45)" }}>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 12 }}>
          <div>
            <h1 style={{ margin: "0 0 6px", fontSize: 20, fontWeight: 700 }} data-testid="welcome-heading">
              {tr(props.locale, "welcomeHero")}
            </h1>
            <p className="muted" style={{ margin: 0, maxWidth: 780 }}>
              {tr(props.locale, "welcomeSub")}
            </p>
          </div>
          <div style={{ display: "flex", gap: 8 }}>
            <span className="chip">Dark-Room Microscopy Studio</span>
            <span className="chip">Hybrid Lightbox Reader</span>
            <span className="chip">Zero-Leakage Guardrails</span>
          </div>
        </div>
      </section>

      <section className="panel-card" aria-labelledby="tutorials-heading">
        <h2 id="tutorials-heading" className="panel-title">
          <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
            <GraduationCap size={16} color="var(--stream-info)" aria-hidden="true" />
            {tr(props.locale, "offlineTutorials")}
          </span>
          <span className="muted mono-num" style={{ fontSize: 11 }}>
            100% offline • 15–18 vouchers each
          </span>
        </h2>

        <div className="grid-3">
          {props.tutorials.map((tut) => {
            const done = props.completedTutorials.includes(tut.tutorial_id);
            return (
              <article
                key={tut.tutorial_id}
                className="panel-card"
                data-testid={`tutorial-card-${tut.tutorial_id}`}
                style={{ background: "var(--bg-canvas)", display: "flex", flexDirection: "column", gap: 8 }}
              >
                <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
                  <span className="brand-badge taxon-serif">{tut.target_genus}</span>
                  <span className="mono-num muted" style={{ fontSize: 11 }}>
                    {tut.estimated_minutes} min • {tut.n_vouchers} sheets
                  </span>
                </div>
                <div style={{ fontWeight: 600, fontSize: 14 }}>{tut.title}</div>
                <div className="muted" style={{ fontSize: 12, flex: 1 }}>
                  {tut.subtitle}
                </div>
                <div className="mono-num muted" style={{ fontSize: 11 }}>
                  {tut.bauplan_id} • {tut.evolutionary_mode}
                </div>
                <button
                  type="button"
                  className="btn btn-primary"
                  data-testid={`launch-tutorial-${tut.tutorial_id}`}
                  onClick={() => void props.onStartTutorial(tut.tutorial_id)}
                >
                  {done ? <CheckCircle2 size={14} /> : <ArrowRight size={14} />}
                  {done ? "Replay 3-Min Tour" : tr(props.locale, "launchTutorial")}
                </button>
              </article>
            );
          })}
        </div>
      </section>

      <section className="panel-card" aria-labelledby="recipes-heading">
        <h2 id="recipes-heading" className="panel-title">
          <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
            <Sparkles size={16} color="var(--accent-type-gold)" aria-hidden="true" />
            {tr(props.locale, "goalRecipes")}
          </span>
        </h2>

        <div className="grid-3">
          {props.recipes.map((rec) => (
            <button
              key={rec.recipe_id}
              type="button"
              className="panel-card"
              data-testid={`welcome-recipe-${rec.recipe_id}`}
              style={{
                background: "var(--bg-canvas)",
                color: "var(--text-primary)",
                textAlign: "left",
                cursor: "pointer",
                display: "flex",
                flexDirection: "column",
                gap: 6,
              }}
              onClick={() => props.onSelectRecipe(rec)}
            >
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
                <strong style={{ fontSize: 13.5 }}>{rec.title}</strong>
                <span
                  className="mono-num"
                  style={{
                    fontSize: 10.5,
                    padding: "2px 6px",
                    borderRadius: 999,
                    background: rec.formal_species_split_eligible ? "rgba(0,158,115,0.18)" : "rgba(230,159,0,0.18)",
                    color: rec.formal_species_split_eligible ? "var(--stream-pass)" : "var(--stream-caution)",
                  }}
                >
                  {rec.formal_species_split_eligible ? "Formal Split OK" : "Exploratory / Key"}
                </span>
              </div>
              <div className="muted" style={{ fontSize: 12 }}>{rec.subtitle}</div>
              <div className="mono-num muted" style={{ fontSize: 11 }}>
                Streams: {rec.modalities.join(" -> ")}
              </div>
            </button>
          ))}
        </div>
      </section>

      <section className="panel-card" aria-labelledby="ssh-heading">
        <h2 id="ssh-heading" className="panel-title">
          <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
            <Link2 size={15} color="var(--accent-botanical)" aria-hidden="true" />
            Local Desktop Engine / Remote SSH HPC Attach
          </span>
        </h2>
        <div style={{ display: "flex", gap: 8, flexWrap: "wrap", alignItems: "center" }}>
          <input
            className="input-ctrl"
            style={{ flex: "1 1 280px" }}
            aria-label="Backend URL"
            placeholder="Blank for local Vite proxy, or http://127.0.0.1:8765"
            value={sshUrl}
            onChange={(e) => setSshUrl(e.target.value)}
          />
          <input
            className="input-ctrl"
            type="password"
            style={{ flex: "1 1 220px" }}
            aria-label="Optional Bearer API Token"
            placeholder="Optional Bearer token (SSH tunnel)"
            value={sshToken}
            onChange={(e) => setSshToken(e.target.value)}
          />
          <button type="button" className="btn" data-testid="test-backend-btn" onClick={() => void handleTestRemote()}>
            Verify Connection
          </button>
          {connMsg && <span className="mono-num muted">{connMsg}</span>}
        </div>
      </section>
    </div>
  );
}
