import { useEffect, useState } from "react";
import { AlertTriangle, Award, CheckCircle2, Lock } from "lucide-react";
import { typeDesignationsApi } from "../api/typeDesignationsApi";
import type { TypeModalRequest, TypificationConcept } from "../types/typeDesignation";

interface TypeReadinessBarProps {
  selectedConceptId: string;
  includeVerbatimTypeLocality: boolean;
  typeDesigRev?: number;
  onChangeConcept: (concept: TypificationConcept | null) => void;
  onToggleVerbatimTypeLocality: (val: boolean) => void;
  onOpenTypeModal?: (req: TypeModalRequest) => void;
}

export function TypeReadinessBar(props: TypeReadinessBarProps) {
  const [concepts, setConcepts] = useState<TypificationConcept[]>([]);

  useEffect(() => {
    let alive = true;
    typeDesignationsApi
      .listTypeDesignations()
      .then((res) => {
        if (!alive) return;
        setConcepts(res.concepts);
        if (props.selectedConceptId) {
          const hit = res.concepts.find((c) => c.concept_id === props.selectedConceptId) || null;
          props.onChangeConcept(hit);
        }
      })
      .catch(() => {
        if (alive) setConcepts([]);
      });
    return () => {
      alive = false;
    };
  }, [props.typeDesigRev]);

  const active = concepts.find((c) => c.concept_id === props.selectedConceptId) || null;
  const prim = active?.primary_designation || null;
  const nIso = active ? active.designations.filter((d) => d.type_status === "Isotype" || d.type_status === "Isolectotype").length : 0;
  const nPara = active ? active.designations.filter((d) => d.type_status === "Paratype").length : 0;

  return (
    <section
      className="panel-card"
      data-testid="pub-type-readiness-bar"
      style={{ display: "flex", flexDirection: "column", gap: 9, padding: "11px 14px" }}
    >
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10 }}>
        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          <Award size={15} color="var(--accent-type-gold)" />
          <strong style={{ fontSize: 13 }}>ICN Type Readiness & Protologue Target</strong>
          <select
            className="select-ctrl"
            aria-label="Focal taxon concept for protologue"
            data-testid="pub-focal-concept-select"
            style={{ fontSize: 12, padding: "4px 8px" }}
            value={props.selectedConceptId}
            onChange={(e) => {
              const cid = e.target.value;
              props.onChangeConcept(concepts.find((c) => c.concept_id === cid) || null);
            }}
          >
            <option value="">Default Cohort Taxon</option>
            {concepts.map((c) => (
              <option key={c.concept_id} value={c.concept_id}>
                {c.needs_type ? "[Needs Type] " : "[Type Ready] "}
                {c.display_taxon_label} ({c.source_stage})
              </option>
            ))}
          </select>
        </div>

        <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
          {active && prim && (
            <span className="status-badge pass" data-testid="pub-type-ready-badge">
              <CheckCircle2 size={12} /> {prim.type_status_badge}: {prim.catalogNumber} ({prim.institutionCode})
              {nIso > 0 ? ` + ${nIso} iso` : ""}
              {nPara > 0 ? ` + ${nPara} para` : ""}
            </span>
          )}
          {active && !prim && active.needs_type && (
            <span className="status-badge warn" data-testid="pub-type-missing-badge">
              <AlertTriangle size={12} />
              {active.is_published_name
                ? "No linked type specimen yet"
                : "ICN Art. 40: Designate Holotype before publication"}
            </span>
          )}
          {props.onOpenTypeModal && (
            <button
              type="button"
              className="btn"
              data-testid="pub-assign-type-btn"
              style={{ padding: "5px 10px", fontSize: 12 }}
              onClick={() =>
                props.onOpenTypeModal?.(
                  active
                    ? {
                        conceptId: active.concept_id,
                        fallbackLabel: active.display_taxon_label,
                        isPublishedName: active.is_published_name,
                        sourceStage: active.source_stage,
                        parentSpecies: active.parent_species,
                      }
                    : {},
                )
              }
            >
              <Award size={13} color="var(--accent-type-gold)" /> {prim ? "Edit Type..." : "Assign Type..."}
            </button>
          )}
        </div>
      </div>

      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 8, fontSize: 11.5 }}>
        <label style={{ display: "inline-flex", alignItems: "center", gap: 6, cursor: "pointer" }}>
          <input
            type="checkbox"
            data-testid="pub-verbatim-type-locality-checkbox"
            checked={props.includeVerbatimTypeLocality}
            onChange={(e) => props.onToggleVerbatimTypeLocality(e.target.checked)}
          />
          <span>Include verbatim type locality in private manuscript draft</span>
        </label>
        <span className="muted" style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
          <Lock size={11} /> IUCN CR/EN exact GPS & micro-site stay redacted by default and in all public RO-Crates.
        </span>
      </div>
    </section>
  );
}
