import { useEffect, useState } from "react";
import { AlertTriangle, Award, CheckCircle2, Compass, Dna, MapPin, RefreshCw, ShieldCheck, Sparkles } from "lucide-react";
import { apiClient } from "../api/client";
import { typeDesignationsApi } from "../api/typeDesignationsApi";
import { tr } from "../i18n/translations";
import type { LocaleCode } from "../types/plantmatics";
import type { TypeModalRequest, TypificationConcept } from "../types/typeDesignation";
import type {
  EvolutionaryModeSpec,
  FollowupAnnotationsResponse,
  SynthesisEvaluateResponse,
  SynthesisScenarioPreset,
} from "../types/synthesis";

interface NovelTaxaSynthesisTabProps {
  locale?: LocaleCode;
  evalResult: SynthesisEvaluateResponse | null;
  evolutionaryModes: EvolutionaryModeSpec[];
  scenarios: SynthesisScenarioPreset[];
  selectedScenario: string;
  selectedEvoMode: string;
  scaleCalibrated: boolean;
  singleLocusOnly: boolean;
  busy: boolean;
  typeDesigRev?: number;
  onChangeScenario: (id: string) => void;
  onChangeEvoMode: (modeId: string) => void;
  onToggleScaleCalibrated: (val: boolean) => void;
  onToggleSingleLocus: (val: boolean) => void;
  onReevaluate: () => void;
  onOpenPlateCustomizer: () => void;
  onInspectVoucher?: (catalogNumber: string) => void;
  onOpenTypeModal?: (req: TypeModalRequest) => void;
}

function streamBadgeTone(status: string): { bg: string; fg: string; border: string } {
  if (status === "DIVERGENT") return { bg: "rgba(109, 40, 217, 0.14)", fg: "#A78BFA", border: "rgba(139, 92, 246, 0.45)" };
  if (status === "PARTIAL") return { bg: "rgba(230, 159, 0, 0.14)", fg: "#F59E0B", border: "rgba(245, 158, 11, 0.45)" };
  if (status === "HYBRID") return { bg: "rgba(213, 94, 0, 0.15)", fg: "#FB923C", border: "rgba(251, 146, 60, 0.45)" };
  if (status === "NESTED") return { bg: "rgba(0, 114, 178, 0.14)", fg: "#38BDF8", border: "rgba(56, 189, 248, 0.45)" };
  return { bg: "rgba(148, 163, 184, 0.1)", fg: "#94A3B8", border: "rgba(148, 163, 184, 0.3)" };
}

export function NovelTaxaSynthesisTab(props: NovelTaxaSynthesisTabProps) {
  const loc: LocaleCode = props.locale || "en";
  const man = props.evalResult?.manifest;
  const entities = props.evalResult?.entities || [];
  const [followup, setFollowup] = useState<FollowupAnnotationsResponse | null>(null);
  const [typeConcepts, setTypeConcepts] = useState<TypificationConcept[]>([]);
  const [untypifiedOnly, setUntypifiedOnly] = useState(false);

  useEffect(() => {
    let active = true;
    apiClient.getFollowupAnnotations().then((res) => {
      if (active) setFollowup(res);
    }).catch(() => {
      if (active) setFollowup(null);
    });
    typeDesignationsApi.listTypeDesignations().then((res) => {
      if (active) setTypeConcepts(res.concepts);
    }).catch(() => {
      if (active) setTypeConcepts([]);
    });
    return () => { active = false; };
  }, [props.typeDesigRev]);

  const conceptById = Object.fromEntries(typeConcepts.map((c) => [c.concept_id, c]));
  const untypifiedCount = typeConcepts.filter((c) => c.needs_type).length;
  const visibleEntities = untypifiedOnly ? entities.filter((e) => conceptById[e.novel_entity_id]?.needs_type ?? true) : entities;
  const visibleIucnRows = (followup?.iucn_summary || []).filter((ir) => !untypifiedOnly || (conceptById[ir.concept_id]?.needs_type ?? true));

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14 }} data-testid="novel-synthesis-tab">
      <section className="panel-card">
        <div className="panel-title" style={{ marginBottom: 10, flexWrap: "wrap", gap: 8 }}>
          <span style={{ display: "inline-flex", alignItems: "center", gap: 7 }}>
            <Sparkles size={15} color="var(--accent-botanical)" />
            {tr(loc, "synthTitle")}
          </span>
          <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
            {typeConcepts.length > 0 && (
              <button
                type="button"
                className={`chip ${untypifiedOnly ? "active" : ""}`}
                data-testid="synth-untypified-filter-btn"
                onClick={() => setUntypifiedOnly((v) => !v)}
              >
                <Award size={12} color="var(--accent-type-gold)" /> Untypified Only ({untypifiedCount})
              </button>
            )}
            <button
              type="button"
              className="btn btn-primary"
              data-testid="reevaluate-synthesis-btn"
              disabled={props.busy}
              onClick={props.onReevaluate}
            >
              <RefreshCw size={13} /> {props.busy ? "Evaluating..." : tr(loc, "synthReevaluate")}
            </button>
            <button
              type="button"
              className="btn"
              data-testid="jump-plate-customizer-btn"
              onClick={props.onOpenPlateCustomizer}
            >
              {tr(loc, "synthCustomizePlate")}
            </button>
          </div>
        </div>

        <div className="grid-2" style={{ gap: 12, marginBottom: 12 }}>
          <label style={{ display: "flex", flexDirection: "column", gap: 5, fontSize: 12 }}>
            <span className="muted">{tr(loc, "synthScenarioLabel")}</span>
            <select
              className="select-ctrl"
              data-testid="synthesis-scenario-select"
              value={props.selectedScenario}
              onChange={(e) => props.onChangeScenario(e.target.value)}
            >
              {props.scenarios.map((sc) => (
                <option key={sc.scenario_id} value={sc.scenario_id}>
                  {sc.label}
                </option>
              ))}
            </select>
          </label>

          <label style={{ display: "flex", flexDirection: "column", gap: 5, fontSize: 12 }}>
            <span className="muted">{tr(loc, "synthEvoModeLabel")}</span>
            <select
              className="select-ctrl"
              data-testid="synthesis-evo-mode-select"
              value={props.selectedEvoMode}
              onChange={(e) => props.onChangeEvoMode(e.target.value)}
            >
              {props.evolutionaryModes.map((m) => (
                <option key={m.mode_id} value={m.mode_id}>
                  {m.label}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div style={{ display: "flex", alignItems: "center", gap: 16, flexWrap: "wrap", padding: "9px 12px", borderRadius: 10, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)" }}>
          <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12, cursor: "pointer" }}>
            <input
              type="checkbox"
              data-testid="scale-calibrated-checkbox"
              checked={props.scaleCalibrated}
              onChange={(e) => props.onToggleScaleCalibrated(e.target.checked)}
            />
            <span>Calibrated physical mm scale bar present</span>
          </label>
          <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12, cursor: "pointer" }}>
            <input
              type="checkbox"
              data-testid="single-locus-cap-checkbox"
              checked={props.singleLocusOnly}
              onChange={(e) => props.onToggleSingleLocus(e.target.checked)}
            />
            <span>Simulate single-locus Sanger barcode only (ITS / matK / rbcL)</span>
          </label>
        </div>
      </section>

      {man && (
        <section className="panel-card" data-testid="evidence-manifest-card">
          <div className="panel-title" style={{ marginBottom: 10 }}>
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <ShieldCheck size={14} color="var(--accent-botanical)" />
              Active Step 07 Evidence Manifest ({man.target_genus} • {man.bauplan_display_name})
            </span>
            <span className="mono-num" style={{ fontSize: 11.5, color: "var(--accent-botanical)" }} data-testid="manifest-crs-badge">
              <Compass size={12} style={{ verticalAlign: "middle", marginRight: 4 }} />
              {man.map_projection.crs_label}
            </span>
          </div>

          <div style={{ display: "flex", flexWrap: "wrap", gap: 8, marginBottom: 10 }}>
            <span className="status-badge info">Morphology: {man.primary_morph_source}</span>
            <span className="status-badge info">Ecology: {man.primary_eco_source}</span>
            <span className="status-badge info">Molecular: {man.molecular_tier}</span>
            <span className="status-badge pass">
              Active Streams ({man.n_active_streams}): {man.active_streams.join(", ") || "Morphology"}
            </span>
            {!man.scale_calibrated_mm && (
              <span className="status-badge warn" data-testid="scale-firewall-badge">
                <AlertTriangle size={12} /> Scale Calibration Firewall Active (mm size tests skipped)
              </span>
            )}
            {man.single_locus_cap_active && (
              <span className="status-badge warn" data-testid="single-locus-cap-badge">
                <Dna size={12} /> Single-Locus Corroboration Cap Active
              </span>
            )}
          </div>

          <div className="muted" style={{ fontSize: 12 }}>
            Mode rationale: <strong>{man.evolutionary_mode_spec.label}</strong> — {man.evolutionary_mode_spec.description}
          </div>
        </section>
      )}

      <div style={{ display: "grid", gap: 12 }} data-testid="novel-entity-cards-list">
        {visibleEntities.map((ent) => {
          const tc = conceptById[ent.novel_entity_id];
          const prim = tc?.primary_designation;
          const streamPairs: Array<[string, string]> = [
            ["Morphology", ent.stream_morphology],
            ["Ecology", ent.stream_ecology],
            ["Phenology", ent.stream_phenology],
            ["Genomics", ent.stream_phylogenomics],
            ["Cytology", ent.stream_cytology],
          ].filter(([, st]) => st !== "MISSING") as Array<[string, string]>;

          return (
            <section key={ent.novel_entity_id} className="panel-card" data-testid={`novel-entity-card-${ent.novel_entity_id}`}>
              <div style={{ display: "flex", alignItems: "flex-start", justifyContent: "space-between", flexWrap: "wrap", gap: 10, marginBottom: 10 }}>
                <div>
                  <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
                    <strong className="mono-num" style={{ fontSize: 14 }}>{ent.novel_entity_id}</strong>
                    <span className="status-badge pass" data-testid="entity-recommended-rank">{ent.recommended_rank}</span>
                    {prim ? (
                      <span className="status-badge pass" style={{ borderColor: "var(--accent-type-gold)", color: "var(--accent-type-gold)" }} data-testid={`entity-type-badge-${ent.novel_entity_id}`}>
                        <Award size={11} /> {prim.type_status_badge}: {prim.catalogNumber}
                      </span>
                    ) : (
                      <span className="status-badge warn" data-testid={`entity-type-badge-${ent.novel_entity_id}`}>
                        Needs Type Specimen
                      </span>
                    )}
                    <span className="mono-num muted" style={{ fontSize: 11.5 }}>
                      Consensus {ent.consensus_fraction} • n = {ent.n_vouchers}
                    </span>
                  </div>
                  <div className="taxon-serif" style={{ fontSize: 14.5, marginTop: 4 }} data-testid="entity-recommended-label">
                    {tc?.display_taxon_label || ent.recommended_label}
                  </div>
                </div>
                <div style={{ display: "flex", flexDirection: "column", alignItems: "flex-end", gap: 5 }}>
                  <div className="muted" style={{ fontSize: 11.5, textAlign: "right" }}>
                    Nearest sister: <span className="taxon-serif">{ent.target_parent_or_sister}</span> ({ent.decimalLatitude.toFixed(2)}°, {ent.decimalLongitude.toFixed(2)}°)
                  </div>
                  {props.onOpenTypeModal && (
                    <button
                      type="button"
                      className="btn"
                      data-testid={`assign-type-btn-${ent.novel_entity_id}`}
                      style={{ padding: "4px 9px", fontSize: 11.5 }}
                      onClick={() => props.onOpenTypeModal?.({
                        conceptId: ent.novel_entity_id,
                        fallbackLabel: ent.recommended_label,
                        isPublishedName: false,
                        sourceStage: "Phase_C2_Novel",
                        parentSpecies: ent.target_parent_or_sister,
                      })}
                    >
                      <Award size={12} color="var(--accent-type-gold)" /> {prim ? "Edit Type..." : "Assign Type..."}
                    </button>
                  )}
                </div>
              </div>

              <div style={{ display: "flex", gap: 7, flexWrap: "wrap", marginBottom: 12 }}>
                {streamPairs.map(([label, st]) => {
                  const tone = streamBadgeTone(st);
                  return (
                    <span
                      key={label}
                      style={{
                        fontSize: 11.5,
                        fontWeight: 600,
                        padding: "4px 9px",
                        borderRadius: 999,
                        background: tone.bg,
                        color: tone.fg,
                        border: `1px solid ${tone.border}`,
                      }}
                    >
                      {label}: {st}
                    </span>
                  );
                })}
              </div>

              <div style={{ padding: "10px 12px", borderRadius: 10, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)" }}>
                <div style={{ fontSize: 11.5, fontWeight: 700, marginBottom: 6, display: "flex", alignItems: "center", gap: 6 }}>
                  <CheckCircle2 size={13} color="var(--accent-botanical)" />
                  Bauplan-Tailored Follow-Up Checklist ({man?.primary_organ_label || "voucher organs"})
                </div>
                <ul style={{ margin: 0, paddingLeft: 18, fontSize: 12, lineHeight: 1.55 }} data-testid="entity-followup-checklist">
                  {ent.follow_up_checklist.map((item, idx) => (
                    <li key={idx}>{item}</li>
                  ))}
                </ul>
              </div>
            </section>
          );
        })}
      </div>

      {followup?.available && (followup.iucn_summary.length > 0 || followup.annotation_queue.length > 0) && (
        <section className="panel-card" data-testid="followup-recruitment-panel">
          <div className="panel-title" style={{ marginBottom: 10 }}>
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <MapPin size={14} color="var(--accent-botanical)" />
              Post-Delimitation Voucher Recruitment & Range Summary
            </span>
            <span className="mono-num muted" style={{ fontSize: 11.5 }}>
              {followup.iucn_summary.length} taxa • {followup.annotation_queue.length} flagged sheets
            </span>
          </div>
          {visibleIucnRows.length > 0 && (
            <div style={{ display: "grid", gap: 8, marginBottom: 12 }}>
              {visibleIucnRows.map((ir) => {
                const tc = conceptById[ir.concept_id];
                const prim = tc?.primary_designation;
                return (
                  <div key={ir.concept_id} style={{ padding: "8px 10px", borderRadius: 8, background: "var(--bg-canvas)", border: "1px solid var(--border-subtle)", display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8, fontSize: 12 }}>
                    <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
                      <strong className="taxon-serif">{tc?.display_taxon_label || ir.formal_or_provisional_name}</strong>
                      <span className="muted">({ir.source_stage})</span>
                      {prim ? (
                        <span className="status-badge pass" style={{ fontSize: 10.5, color: "var(--accent-type-gold)" }}>
                          <Award size={10} /> {prim.type_status_badge}: {prim.catalogNumber}
                        </span>
                      ) : tc?.needs_type ? (
                        <span className="status-badge warn" style={{ fontSize: 10.5 }}>Needs Type</span>
                      ) : null}
                    </div>
                    <div className="mono-num" style={{ display: "flex", gap: 8, alignItems: "center", flexWrap: "wrap" }}>
                      <span>Recruits: {ir.n_high_confidence_recruits} hi / {ir.n_manual_review_recruits} rev</span>
                      <span>EOO: {ir.pre_eoo_km2} -&gt; {ir.post_eoo_km2} km2</span>
                      <span className="status-badge info">{ir.iucn_preliminary_category} / {ir.natureserve_g_rank_est}</span>
                      {props.onOpenTypeModal && (
                        <button
                          type="button"
                          className="btn"
                          data-testid={`followup-assign-type-${ir.concept_id}`}
                          style={{ padding: "3px 8px", fontSize: 11 }}
                          onClick={() => props.onOpenTypeModal?.({
                            conceptId: ir.concept_id,
                            fallbackLabel: ir.formal_or_provisional_name,
                            isPublishedName: ir.source_stage === "Stage_6B_Historical",
                            sourceStage: ir.source_stage,
                            parentSpecies: ir.parent_species,
                          })}
                        >
                          <Award size={11} color="var(--accent-type-gold)" /> {prim ? "Edit Type" : "Assign Type"}
                        </button>
                      )}
                    </div>
                  </div>
                );
              })}
            </div>
          )}
          {followup.annotation_queue.length > 0 && (
            <div style={{ maxHeight: 210, overflowY: "auto", fontSize: 11.5 }}>
              {followup.annotation_queue.slice(0, 25).map((qr) => (
                <div key={`${qr.concept_id}-${qr.catalogNumber}`} style={{ display: "flex", justifyContent: "space-between", alignItems: "center", padding: "5px 4px", borderBottom: "1px solid var(--border-subtle)", gap: 8 }}>
                  <span>
                    <strong className="mono-num">{qr.catalogNumber}</strong> ({qr.institutionCode || "UNK"}) -&gt; <span className="taxon-serif">{qr.formal_or_provisional_name}</span>
                  </span>
                  <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
                    <span className={`status-badge ${qr.annotation_tier === "High_Confidence_Annotation_Reassign" ? "pass" : "warn"}`}>
                      P={qr.oof_posterior_prob}
                    </span>
                    {props.onInspectVoucher && (
                      <button type="button" className="btn" style={{ padding: "2px 7px", fontSize: 11 }} onClick={() => props.onInspectVoucher?.(qr.catalogNumber)}>
                        Inspect
                      </button>
                    )}
                  </span>
                </div>
              ))}
            </div>
          )}
        </section>
      )}
    </div>
  );
}
