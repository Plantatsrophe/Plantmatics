import { useState } from "react";

export type GlossaryKey = "schoener_d" | "efa_ect" | "oof_cda" | "icc_gate" | "iucn_eoo" | "tier_1b";

const GLOSSARY: Record<GlossaryKey, { title: string; summary: string; fieldNote: string }> = {
  schoener_d: {
    title: "Schoener's D (Niche Overlap)",
    summary: "Measures how strongly two plant lineages share climate and soil space, ranging from 0 (disjoint habitats) to 1 (identical).",
    fieldNote: "Tested against Nunes-Pearson spatial null models so smooth geographic gradients never trigger false ecological splits.",
  },
  efa_ect: {
    title: "Fourier EFA & Euler Characteristic (ECT)",
    summary: "Captures whole-leaf outline curvature (EFA) alongside multi-angle lobing and dissection topology (ECT) independent of leaf size.",
    fieldNote: "Separates crenate-ovate leaves from pinnatisect or lobed blades while staying invariant to mounting rotation.",
  },
  oof_cda: {
    title: "Out-of-Fold Shrinkage CDA",
    summary: "Predicts specimen taxon membership strictly on held-out spatial demes that the classifier never saw during training.",
    fieldNote: "Prevents overfitting and exposes misidentified herbarium sheets with honest posterior probabilities.",
  },
  icc_gate: {
    title: "4-Gate Trait Validity Audit (ICC / CCC)",
    summary: "Verifies duplicate-sheet repeatability (ICC >= 0.70), herbarium nuisance neutrality, perturbation stability, and Type specimen controls.",
    fieldNote: "Automatically quarantines noisy custom sidecar traits before they can pollute morphospace.",
  },
  iucn_eoo: {
    title: "IUCN Criterion B (EOO & AOO)",
    summary: "Computes Extent of Occurrence (convex hull km²) and 2x2 km Area of Occupancy strictly on purified physical vouchers.",
    fieldNote: "Sensitive rare taxa automatically receive 0.1° public coordinate fuzzing and AES-256-GCM encrypted locality vaults.",
  },
  tier_1b: {
    title: "Tier 1b Author Hypothesis",
    summary: "Isolates your own working determinations at 0.75 falsifiable discovery weight alongside historical monographers and Type specimens.",
    fieldNote: "Prevents circular confirmation bias when evaluating putative new species or resurrected varieties.",
  },
};

export function GlossaryTip({ termKey }: { termKey: GlossaryKey }) {
  const [open, setOpen] = useState(false);
  const entry = GLOSSARY[termKey];

  return (
    <span
      style={{ position: "relative", display: "inline-flex", alignItems: "center" }}
      onMouseEnter={() => setOpen(true)}
      onMouseLeave={() => setOpen(false)}
    >
      <button
        type="button"
        className="glossary-trigger"
        data-testid={`glossary-btn-${termKey}`}
        aria-label={`Explain ${entry.title}`}
        aria-expanded={open}
        onClick={(e) => {
          e.stopPropagation();
          setOpen((v) => !v);
        }}
        onBlur={() => window.setTimeout(() => setOpen(false), 180)}
      >
        ?
      </button>
      {open && (
        <div className="glossary-popover" role="tooltip" data-testid={`glossary-card-${termKey}`}>
          <strong style={{ display: "block", fontSize: 12.5, marginBottom: 4, color: "var(--accent-botanical)" }}>
            {entry.title}
          </strong>
          <div style={{ lineHeight: 1.45, marginBottom: 5 }}>{entry.summary}</div>
          <div className="muted" style={{ fontSize: 11, lineHeight: 1.4 }}>{entry.fieldNote}</div>
        </div>
      )}
    </span>
  );
}
