import { useState } from "react";
import { ArrowRight, CheckCircle2, DownloadCloud, GraduationCap, PackagePlus, Settings, Sparkles } from "lucide-react";
import { tr } from "../i18n/translations";
import type { GoalRecipe, InstallStatusResponse, LocaleCode, TutorialSummary } from "../types/plantmatics";

interface WelcomeHubProps {
  locale: LocaleCode;
  tutorials: TutorialSummary[];
  recipes: GoalRecipe[];
  completedTutorials: string[];
  installStatus: InstallStatusResponse | null;
  onStartTutorial: (tutorialId: string) => Promise<void>;
  onSelectRecipe: (recipe: GoalRecipe) => void;
  onOpenInstallWizard: () => void;
  onOpenDownloads: () => void;
  onOpenSettings: () => void;
}

export function WelcomeHub(props: WelcomeHubProps) {
  const [loadingId, setLoadingId] = useState<string>("");
  const [loadPct, setLoadPct] = useState<number>(0);

  async function launchWithProgress(id: string) {
    setLoadingId(id);
    setLoadPct(35);
    const timer = window.setTimeout(() => setLoadPct(78), 110);
    try {
      await props.onStartTutorial(id);
      setLoadPct(100);
    } finally {
      window.clearTimeout(timer);
      setLoadingId("");
      setLoadPct(0);
    }
  }

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 18, maxWidth: 1360, margin: "0 auto" }}>
      <section className="hero-card">
        <div style={{ display: "flex", alignItems: "flex-end", justifyContent: "space-between", flexWrap: "wrap", gap: 16 }}>
          <div style={{ maxWidth: 740 }}>
            <div style={{ fontSize: 11.5, fontWeight: 700, letterSpacing: "0.08em", textTransform: "uppercase", color: "var(--accent-botanical)", marginBottom: 6 }}>
              Plantmatics 2.0 • Vascular Plant Studio
            </div>
            <h1 style={{ margin: "0 0 8px", fontSize: 25, fontWeight: 750, letterSpacing: "-0.025em" }} data-testid="welcome-heading">
              {tr(props.locale, "welcomeHero")}
            </h1>
            <p className="muted" style={{ margin: 0, fontSize: 14 }}>
              {tr(props.locale, "welcomeSub")}
            </p>
          </div>
          <div style={{ display: "flex", gap: 10, flexWrap: "wrap" }}>
            <button type="button" className="btn" data-testid="welcome-install-wizard-btn" onClick={props.onOpenInstallWizard}>
              <PackagePlus size={15} />
              {props.installStatus
                ? `Model Installer (${props.installStatus.installed_count}/${props.installStatus.total_count})`
                : "Model Installer"}
            </button>
            <button type="button" className="btn" data-testid="welcome-downloads-btn" onClick={props.onOpenDownloads}>
              <DownloadCloud size={15} /> Downloads
            </button>
            <button type="button" className="btn btn-primary" data-testid="welcome-settings-btn" onClick={props.onOpenSettings}>
              <Settings size={15} /> Project Setup
            </button>
          </div>
        </div>
      </section>

      <section className="panel-card" aria-labelledby="tutorials-heading">
        <h2 id="tutorials-heading" className="panel-title">
          <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
            <GraduationCap size={17} color="var(--stream-info)" aria-hidden="true" />
            {tr(props.locale, "offlineTutorials")}
          </span>
          <span className="muted" style={{ fontSize: 12, fontWeight: 500 }}>
            Real museum herbarium sheets • Works 100% offline
          </span>
        </h2>

        <div className="grid-3">
          {props.tutorials.map((tut) => {
            const done = props.completedTutorials.includes(tut.tutorial_id);
            const busy = loadingId === tut.tutorial_id;
            return (
              <article key={tut.tutorial_id} className="tutorial-card" data-testid={`tutorial-card-${tut.tutorial_id}`}>
                <div className="tutorial-cover">
                  {tut.cover_image_uri && (
                    <img
                      src={tut.cover_image_uri}
                      alt={`Real herbarium sheet preview for ${tut.target_genus}`}
                      data-testid={`tutorial-cover-${tut.tutorial_id}`}
                    />
                  )}
                  <div
                    style={{
                      position: "absolute",
                      inset: 0,
                      background: "linear-gradient(180deg, rgba(11,13,16,0.08) 35%, rgba(11,13,16,0.88) 100%)",
                      display: "flex",
                      alignItems: "flex-end",
                      justifyContent: "space-between",
                      padding: "10px 14px",
                    }}
                  >
                    <span className="taxon-serif" style={{ fontSize: 16, fontWeight: 600, color: "#FFFFFF" }}>
                      {tut.target_genus}
                    </span>
                    <span className="chip" style={{ background: "rgba(17,20,24,0.82)", color: "#E6EDF5", borderColor: "rgba(255,255,255,0.16)" }}>
                      {tut.estimated_minutes} min • {tut.n_vouchers} real sheets
                    </span>
                  </div>
                </div>

                <div style={{ padding: 15, display: "flex", flexDirection: "column", gap: 8, flex: 1 }}>
                  <div style={{ fontWeight: 650, fontSize: 14.5, letterSpacing: "-0.01em" }}>{tut.title}</div>
                  <div className="muted" style={{ fontSize: 12.5, flex: 1 }}>{tut.subtitle}</div>
                  {busy && (
                    <div className="progress-track" data-testid="tutorial-load-progress">
                      <div className="progress-fill active" style={{ width: `${loadPct}%` }} />
                    </div>
                  )}
                  <button
                    type="button"
                    className="btn btn-primary"
                    data-testid={`launch-tutorial-${tut.tutorial_id}`}
                    disabled={busy}
                    onClick={() => void launchWithProgress(tut.tutorial_id)}
                  >
                    {done ? <CheckCircle2 size={15} /> : <ArrowRight size={15} />}
                    {busy ? "Preparing Herbarium Cohort..." : done ? "Replay 3-Min Tour" : tr(props.locale, "launchTutorial")}
                  </button>
                </div>
              </article>
            );
          })}
        </div>
      </section>

      <section className="panel-card" aria-labelledby="recipes-heading">
        <h2 id="recipes-heading" className="panel-title">
          <span style={{ display: "inline-flex", alignItems: "center", gap: 8 }}>
            <Sparkles size={17} color="var(--accent-type-gold)" aria-hidden="true" />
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
                boxShadow: "none",
                display: "flex",
                flexDirection: "column",
                gap: 7,
              }}
              onClick={() => props.onSelectRecipe(rec)}
            >
              <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8 }}>
                <strong style={{ fontSize: 14 }}>{rec.title}</strong>
                <span
                  className="chip"
                  style={{
                    borderColor: rec.formal_species_split_eligible ? "rgba(0,158,115,0.4)" : "rgba(230,159,0,0.4)",
                    color: rec.formal_species_split_eligible ? "var(--stream-pass)" : "var(--stream-caution)",
                  }}
                >
                  {rec.formal_species_split_eligible ? "Species Split OK" : "Exploratory"}
                </span>
              </div>
              <div className="muted" style={{ fontSize: 12.5 }}>{rec.subtitle}</div>
            </button>
          ))}
        </div>
      </section>
    </div>
  );
}
