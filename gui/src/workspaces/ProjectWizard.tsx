import { useState } from "react";
import { ShieldCheck, UserCheck, Wand2 } from "lucide-react";
import { apiClient } from "../api/client";
import type { AuthorityRosterEntry, BauplanProfile } from "../types/plantmatics";

interface ProjectWizardProps {
  bauplans: BauplanProfile[];
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  onApplyProject: (genus: string, bauplanId: string, evoMode: string) => void;
  onLog: (msg: string) => void;
}

const EVO_MODES = [
  { id: "auto", label: "Auto (resolve from Bauplan & ploidy)" },
  { id: "bifurcating_sexual_msc", label: "Bifurcating Sexual MSC (Contig-split gdi + MLPE/MSR)" },
  { id: "allopolyploid_subgenome_reticulation", label: "Allopolyploid Subgenome Reticulation (Asplenium / Dryopteris)" },
  { id: "apomictic_clonal_microspecies", label: "Apomictic / Agamospermous Complex (Rubus / Crataegus)" },
  { id: "homoploid_syngameon", label: "Homoploid Syngameon (Quercus / Salix introgression)" },
];

export function ProjectWizard(props: ProjectWizardProps) {
  const [genus, setGenus] = useState(props.activeGenus);
  const [family, setFamily] = useState("Asteraceae");
  const [bauplanId, setBauplanId] = useState(props.activeBauplanId);
  const [evoMode, setEvoMode] = useState(props.activeEvoMode);
  const [investigator, setInvestigator] = useState("Brandon Fuller");
  const [orcid, setOrcid] = useState("0000-0002-1234-5678");
  const [ipniText, setIpniText] = useState("Trock, Barkley, Weakley");
  const [roster, setRoster] = useState<AuthorityRosterEntry[]>([]);
  const [status, setStatus] = useState("");

  async function handleBootstrap() {
    try {
      const ipniAuthors = ipniText.split(",").map((s) => s.trim()).filter(Boolean);
      const res = await apiClient.bootstrapAuthority({
        target_genus: genus,
        target_family: family,
        active_investigator: investigator,
        active_investigator_orcid: orcid,
        ipni_authors: ipniAuthors,
        determiner_counts: {
          [investigator]: 18,
          "A. Weakley": 24,
          "D. Trock": 32,
          "J. Nelson": 9,
        },
        offline: true,
      });
      setRoster(res.entries);
      setStatus(`Bootstrapped ${res.entries.length} specialist authority entries for ${res.target_genus}.`);
      props.onLog(`[Authority Wizard] Bootstrapped ${res.entries.length} tiers for ${res.target_genus} (Author Hypothesis isolated at 0.75).`);
    } catch (err) {
      setStatus(`Bootstrap error: ${err instanceof Error ? err.message : String(err)}`);
    }
  }

  const selectedProf = props.bauplans.find((b) => b.bauplan_id === bauplanId) || props.bauplans[0];

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14, maxWidth: 1320, margin: "0 auto" }}>
      <div className="grid-2">
        <section className="panel-card">
          <h2 className="panel-title">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <Wand2 size={15} color="var(--accent-botanical)" aria-hidden="true" />
              1. Clade Scope, Bauplan Profile & Evolutionary Mode
            </span>
          </h2>

          <div style={{ display: "grid", gap: 10 }}>
            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted">Target Genus (any Tracheophyta lineage)</span>
              <input
                className="input-ctrl taxon-serif"
                data-testid="wizard-genus-input"
                value={genus}
                onChange={(e) => setGenus(e.target.value)}
              />
            </label>

            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted">Target Family (optional fallback)</span>
              <input className="input-ctrl" value={family} onChange={(e) => setFamily(e.target.value)} />
            </label>

            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted">Declarative BauplanProfile (8 Vascular Architectures)</span>
              <select
                className="select-ctrl"
                data-testid="wizard-bauplan-select"
                value={bauplanId}
                onChange={(e) => setBauplanId(e.target.value)}
              >
                <option value="auto">Auto-detect from Genus / Family</option>
                {props.bauplans.map((b) => (
                  <option key={b.bauplan_id} value={b.bauplan_id}>
                    {b.display_name} ({b.bauplan_id})
                  </option>
                ))}
              </select>
            </label>

            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted">Evolutionary Delimitation Engine</span>
              <select
                className="select-ctrl"
                data-testid="wizard-evo-select"
                value={evoMode}
                onChange={(e) => setEvoMode(e.target.value)}
              >
                {EVO_MODES.map((m) => (
                  <option key={m.id} value={m.id}>{m.label}</option>
                ))}
              </select>
            </label>

            {selectedProf && (
              <div className="panel-card" style={{ background: "var(--bg-canvas)", fontSize: 12 }}>
                <strong>{selectedProf.display_name}</strong>
                <div className="muted">
                  Rhizosphere Depth: <span className="mono-num">{selectedProf.rhizosphere_depth_profile.depth_min_cm}–{selectedProf.rhizosphere_depth_profile.depth_max_cm} cm</span> •
                  Bait Kits: <span className="mono-num">{selectedProf.default_bait_kits.join(", ")}</span>
                </div>
                <div className="muted">
                  Cut-Branch Allowed: <span className="mono-num">{String(selectedProf.vision_routing.allow_cut_branch_sheets)}</span> •
                  Micro Organs: <span className="mono-num">{selectedProf.micro_organ_targets.join(", ")}</span>
                </div>
              </div>
            )}

            <button
              type="button"
              className="btn btn-primary"
              data-testid="wizard-apply-project-btn"
              onClick={() => props.onApplyProject(genus.trim() || "Packera", bauplanId, evoMode)}
            >
              Apply Project Scope & Open Composer
            </button>
          </div>
        </section>

        <section className="panel-card">
          <h2 className="panel-title">
            <span style={{ display: "inline-flex", alignItems: "center", gap: 6 }}>
              <UserCheck size={15} color="var(--accent-type-gold)" aria-hidden="true" />
              2. IPNI / Bionomia Taxonomic Authority Bootstrap
            </span>
          </h2>

          <div style={{ display: "grid", gap: 10 }}>
            <div className="grid-2">
              <label style={{ display: "grid", gap: 4 }}>
                <span className="muted">Active Investigator (Isolated as Tier_1b 0.75)</span>
                <input
                  className="input-ctrl"
                  data-testid="wizard-investigator-input"
                  value={investigator}
                  onChange={(e) => setInvestigator(e.target.value)}
                />
              </label>
              <label style={{ display: "grid", gap: 4 }}>
                <span className="muted">Investigator ORCID</span>
                <input className="input-ctrl mono-num" value={orcid} onChange={(e) => setOrcid(e.target.value)} />
              </label>
            </div>

            <label style={{ display: "grid", gap: 4 }}>
              <span className="muted">Seed IPNI Monographer Surnames (comma-separated)</span>
              <input className="input-ctrl" value={ipniText} onChange={(e) => setIpniText(e.target.value)} />
            </label>

            <button
              type="button"
              className="btn btn-primary"
              data-testid="wizard-bootstrap-btn"
              onClick={() => void handleBootstrap()}
            >
              <ShieldCheck size={14} /> Bootstrap Gold / Silver / Author Roster
            </button>

            {status && <div className="mono-num muted">{status}</div>}

            {roster.length > 0 && (
              <table className="data-table" data-testid="authority-roster-table">
                <thead>
                  <tr>
                    <th>Specialist</th>
                    <th>Assigned Tier</th>
                    <th>Prior Weight</th>
                    <th>Basis</th>
                  </tr>
                </thead>
                <tbody>
                  {roster.map((e) => (
                    <tr key={e.surname}>
                      <td>{e.display_name}</td>
                      <td className="mono-num">{e.tier}</td>
                      <td className="mono-num">{e.prior_weight.toFixed(2)}</td>
                      <td className="muted">{e.source_reason}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            )}
          </div>
        </section>
      </div>
    </div>
  );
}
