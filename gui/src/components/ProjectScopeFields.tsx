import { useState } from "react";
import { ChevronDown, ChevronRight, Globe2, Info, X } from "lucide-react";
import type { BauplanProfile } from "../types/plantmatics";
import {
  GEOGRAPHIC_SCOPE_GROUPS,
  getGeographicScopeOption,
  parseCommaSeparatedSpecies,
  parseCsvList,
  parseHigherTaxonInput,
  removeSpeciesTokenFromText,
  toggleCsvChip,
  type ProjectScopeDraft,
} from "../utils/projectScope";

interface ProjectScopeFieldsProps {
  value: ProjectScopeDraft;
  onChange: (next: ProjectScopeDraft) => void;
  bauplanId: string;
  onChangeBauplanId: (id: string) => void;
  bauplans: BauplanProfile[];
  genusTestId?: string;
}

export function ProjectScopeFields(props: ProjectScopeFieldsProps) {
  const { value, onChange } = props;
  const hasAdvanced = Boolean(
    value.statesProvincesText.trim() || value.tdwgRegionsText.trim() || value.bboxText.trim(),
  );
  const [advancedOpen, setAdvancedOpen] = useState(hasAdvanced);

  const higher = parseHigherTaxonInput(value.targetHigherTaxon, value.taxonRankMode);
  const parsedSpecies = parseCommaSeparatedSpecies(
    value.targetSpeciesText,
    higher.targetGenus,
    higher.targetGenera,
  );
  const activeGeoOpt = getGeographicScopeOption(value.geographicScope);
  const activeCountries = parseCsvList(value.countriesText, true);

  function patch(partial: Partial<ProjectScopeDraft>) {
    onChange({ ...value, ...partial });
  }

  return (
    <div style={{ display: "grid", gap: 12 }}>
      <div className="grid-2" style={{ gap: 10 }}>
        <div style={{ display: "grid", gap: 5 }}>
          <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 6 }}>
            <span className="muted" style={{ fontSize: 12 }}>
              {value.taxonRankMode === "family" ? "Target Plant Family" : "Target Vascular Genus"}
            </span>
            <div className="segmented-tabs" role="group" aria-label="Higher Taxon Rank" style={{ padding: 1 }}>
              <button
                type="button"
                className={`seg-btn ${value.taxonRankMode === "genus" ? "active" : ""}`}
                data-testid="project-rank-genus"
                style={{ padding: "2px 7px", fontSize: 10.5 }}
                onClick={() => patch({ taxonRankMode: "genus" })}
              >
                Genus
              </button>
              <button
                type="button"
                className={`seg-btn ${value.taxonRankMode === "family" ? "active" : ""}`}
                data-testid="project-rank-family"
                style={{ padding: "2px 7px", fontSize: 10.5 }}
                onClick={() => patch({ taxonRankMode: "family" })}
              >
                Family
              </button>
            </div>
          </div>
          <input
            className="input-ctrl taxon-serif"
            data-testid={props.genusTestId || "new-study-genus-input"}
            value={value.targetHigherTaxon}
            onChange={(e) => patch({ targetHigherTaxon: e.target.value })}
            placeholder={
              value.taxonRankMode === "family"
                ? "e.g. Asteraceae, Fagaceae, Cyperaceae"
                : "e.g. Packera, Quercus, or sister genera Packera, Senecio"
            }
          />
        </div>

        <label style={{ display: "grid", gap: 5, alignContent: "start" }}>
          <span className="muted" style={{ fontSize: 12 }}>Morphological Bauplan</span>
          <select
            className="select-ctrl"
            data-testid="project-bauplan-select"
            value={props.bauplanId}
            onChange={(e) => props.onChangeBauplanId(e.target.value)}
          >
            <option value="auto">
              Auto-detect from {value.taxonRankMode === "family" ? "Family" : "Genus"} (Recommended)
            </option>
            {props.bauplans.map((b) => (
              <option key={b.bauplan_id} value={b.bauplan_id}>{b.display_name}</option>
            ))}
          </select>
        </label>
      </div>

      <div style={{ display: "grid", gap: 6 }}>
        <div
          style={{
            display: "grid",
            gridTemplateColumns: "minmax(220px, 1.25fr) minmax(200px, 1fr)",
            gap: 10,
            alignItems: "stretch",
          }}
        >
          <label style={{ display: "grid", gap: 5, alignContent: "start" }}>
            <span className="muted" style={{ fontSize: 12 }}>Focal or Specific Species (Optional)</span>
            <input
              className="input-ctrl taxon-serif"
              data-testid="project-species-input"
              value={value.targetSpeciesText}
              onChange={(e) => patch({ targetSpeciesText: e.target.value })}
              placeholder={`e.g. ${higher.targetGenus} dubia, ${higher.targetGenus} aurea`}
            />
          </label>

          <div
            data-testid="project-species-instructions"
            style={{
              background: "var(--bg-canvas)",
              border: "1px solid var(--border-subtle)",
              borderRadius: 8,
              padding: "7px 10px",
              fontSize: 11.5,
              lineHeight: 1.4,
              display: "flex",
              gap: 7,
              alignItems: "flex-start",
            }}
          >
            <Info size={14} color="var(--accent-botanical)" style={{ flexShrink: 0, marginTop: 1 }} />
            <div className="muted">
              <strong style={{ color: "var(--text-primary)" }}>Comma-separated species:</strong> Enter one focal species or separate multiple names with commas (e.g. <em>Packera dubia, Packera aurea</em> or bare epithets <em>dubia, aurea</em>). Leave blank for the entire {value.taxonRankMode}.
            </div>
          </div>
        </div>

        <div
          data-testid="project-species-chips"
          style={{ display: "flex", gap: 6, flexWrap: "wrap", alignItems: "center" }}
        >
          {parsedSpecies.length === 0 ? (
            <span className="chip" style={{ fontSize: 11 }}>
              Scope: Entire {value.taxonRankMode} <em style={{ marginLeft: 3 }}>{higher.targetGenera.length > 1 ? higher.targetGenera.join(", ") : higher.targetGenus}</em>
            </span>
          ) : (
            <>
              <span className="muted" style={{ fontSize: 11 }}>
                {parsedSpecies.length === 1 ? "Focal species (1):" : `Selected species (${parsedSpecies.length}):`}
              </span>
              {parsedSpecies.map((sp) => (
                <span
                  key={sp}
                  className="chip active taxon-serif"
                  data-testid={`species-chip-${sp.toLowerCase().replace(/[^a-z0-9]+/g, "_")}`}
                  style={{ fontSize: 11.5, display: "inline-flex", alignItems: "center", gap: 4 }}
                >
                  {sp}
                  <button
                    type="button"
                    aria-label={`Remove ${sp}`}
                    onClick={() =>
                      patch({
                        targetSpeciesText: removeSpeciesTokenFromText(
                          value.targetSpeciesText,
                          sp,
                          higher.targetGenus,
                          higher.targetGenera,
                        ),
                      })
                    }
                    style={{
                      background: "none",
                      border: "none",
                      color: "inherit",
                      padding: 0,
                      cursor: "pointer",
                      display: "inline-flex",
                    }}
                  >
                    <X size={11} />
                  </button>
                </span>
              ))}
            </>
          )}
        </div>

        {parsedSpecies.length === 1 && (
          <label
            style={{ display: "inline-flex", alignItems: "center", gap: 7, fontSize: 12, cursor: "pointer" }}
            data-testid="project-auto-neighbors-row"
          >
            <input
              type="checkbox"
              data-testid="project-auto-neighbors-checkbox"
              checked={value.autoRecruitNeighbors}
              onChange={(e) => patch({ autoRecruitNeighbors: e.target.checked })}
            />
            <span>Also auto-recruit closest sympatric confusion neighbors for complex triage</span>
          </label>
        )}
      </div>

      <div
        className="panel-card"
        style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 11, display: "grid", gap: 9 }}
      >
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", gap: 8 }}>
          <span style={{ fontSize: 12.5, fontWeight: 650, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Globe2 size={14} color="var(--accent-botanical)" /> Geographic Scope Filter
          </span>
          <span className="muted" style={{ fontSize: 11 }}>
            Types of target taxa are always retained as anchors
          </span>
        </div>

        <div className="grid-2" style={{ gap: 10 }}>
          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>Continent or Biogeographic Region</span>
            <select
              className="select-ctrl"
              data-testid="project-geo-scope-select"
              value={value.geographicScope}
              onChange={(e) => patch({ geographicScope: e.target.value })}
            >
              {GEOGRAPHIC_SCOPE_GROUPS.map((grp) => (
                <optgroup key={grp.groupId} label={grp.groupLabel}>
                  {grp.options.map((opt) => (
                    <option key={opt.id} value={opt.id}>{opt.label}</option>
                  ))}
                </optgroup>
              ))}
            </select>
          </label>

          <label style={{ display: "grid", gap: 4 }}>
            <span className="muted" style={{ fontSize: 11.5 }}>Country Filter (Optional, comma-separated)</span>
            <input
              className="input-ctrl"
              data-testid="project-countries-input"
              value={value.countriesText}
              onChange={(e) => patch({ countriesText: e.target.value })}
              placeholder="e.g. US, CA or Australia, New Zealand"
            />
          </label>
        </div>

        <div style={{ display: "flex", gap: 5, flexWrap: "wrap", alignItems: "center" }}>
          <span className="muted" style={{ fontSize: 11 }}>Quick countries:</span>
          {activeGeoOpt.quickCountries.map((c) => {
            const active = activeCountries.includes(c.code);
            return (
              <button
                key={c.code}
                type="button"
                className={`chip ${active ? "active" : ""}`}
                data-testid={`quick-country-${c.code}`}
                style={{ fontSize: 11, padding: "2px 7px" }}
                onClick={() => patch({ countriesText: toggleCsvChip(value.countriesText, c.code) })}
              >
                {c.code} · {c.name}
              </button>
            );
          })}
          <button
            type="button"
            className="btn btn-ghost"
            data-testid="project-geo-advanced-toggle"
            style={{ marginLeft: "auto", padding: "2px 7px", fontSize: 11 }}
            onClick={() => setAdvancedOpen((o) => !o)}
          >
            {advancedOpen ? <ChevronDown size={12} /> : <ChevronRight size={12} />}
            Advanced Spatial Bounds{hasAdvanced ? " (active)" : ""}
          </button>
        </div>

        {advancedOpen && (
          <div className="grid-3" style={{ gap: 8, paddingTop: 4, borderTop: "1px solid var(--border-subtle)" }}>
            <label style={{ display: "grid", gap: 3 }}>
              <span className="muted" style={{ fontSize: 11 }}>State / Province (comma-separated)</span>
              <input
                className="input-ctrl"
                data-testid="project-states-input"
                value={value.statesProvincesText}
                onChange={(e) => patch({ statesProvincesText: e.target.value })}
                placeholder="e.g. North Carolina, Virginia"
              />
            </label>
            <label style={{ display: "grid", gap: 3 }}>
              <span className="muted" style={{ fontSize: 11 }}>TDWG Level-3 Codes (comma-separated)</span>
              <input
                className="input-ctrl"
                data-testid="project-tdwg-input"
                value={value.tdwgRegionsText}
                onChange={(e) => patch({ tdwgRegionsText: e.target.value })}
                placeholder="e.g. NCA, SCA, TAS"
              />
            </label>
            <label style={{ display: "grid", gap: 3 }}>
              <span className="muted" style={{ fontSize: 11 }}>Bounding Box (minLon, minLat, maxLon, maxLat)</span>
              <input
                className="input-ctrl mono-num"
                data-testid="project-bbox-input"
                value={value.bboxText}
                onChange={(e) => patch({ bboxText: e.target.value })}
                placeholder="e.g. 143,-44,149,-39"
              />
            </label>
          </div>
        )}
      </div>
    </div>
  );
}
