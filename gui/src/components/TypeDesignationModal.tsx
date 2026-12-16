import { useCallback, useEffect, useMemo, useState } from "react";
import { AlertTriangle, Award, Check, ShieldCheck, Trash2, X } from "lucide-react";
import { typeDesignationsApi } from "../api/typeDesignationsApi";
import type { CuratorProfile } from "../types/plantmatics";
import type {
  TypeCandidateVoucher,
  TypeModalRequest,
  TypificationConcept,
} from "../types/typeDesignation";
import { ModalShell } from "./ModalShell";
import { TypeCandidateListPane } from "./TypeCandidateListPane";

interface TypeDesignationModalProps {
  open: boolean;
  request: TypeModalRequest | null;
  curator: CuratorProfile;
  onClose: () => void;
  onSaved: () => void;
  onInspectVoucher?: (catalogNumber: string) => void;
  onToast: (msg: string, kind?: "success" | "error" | "info") => void;
}

const UNPUBLISHED_STATUSES = ["Holotype", "Isotype", "Paratype"];
const PUBLISHED_STATUSES = ["Holotype", "Isotype", "Syntype", "Lectotype", "Isolectotype", "Neotype", "Epitype"];

export function TypeDesignationModal(props: TypeDesignationModalProps) {
  const [concepts, setConcepts] = useState<TypificationConcept[]>([]);
  const [selectedConceptId, setSelectedConceptId] = useState("");
  const [candidates, setCandidates] = useState<TypeCandidateVoucher[]>([]);
  const [searchQ, setSearchQ] = useState("");
  const [includeAll, setIncludeAll] = useState(false);
  const [selectedCat, setSelectedCat] = useState("");
  const [typeStatus, setTypeStatus] = useState("Holotype");
  const [instCode, setInstCode] = useState("");
  const [rametId, setRametId] = useState(0);
  const [rametConfirmed, setRametConfirmed] = useState(false);
  const [interpretsRef, setInterpretsRef] = useState("");
  const [workingName, setWorkingName] = useState("");
  const [proposedAuth, setProposedAuth] = useState("");
  const [effPublished, setEffPublished] = useState(false);
  const [checkedIsotypes, setCheckedIsotypes] = useState<Record<string, boolean>>({});
  const [checkedParatypes, setCheckedParatypes] = useState<Record<string, boolean>>({});
  const [rationale, setRationale] = useState("");
  const [loading, setLoading] = useState(false);
  const [saving, setSaving] = useState(false);

  const loadConcepts = useCallback(async () => {
    setLoading(true);
    try {
      const res = await typeDesignationsApi.listTypeDesignations();
      const list = [...res.concepts];
      if (props.request?.conceptId && !list.some((c) => c.concept_id === props.request?.conceptId)) {
        const isPub = Boolean(props.request.isPublishedName);
        list.unshift({
          concept_id: props.request.conceptId,
          source_stage: props.request.sourceStage || (isPub ? "Stage_6B_Historical" : "Phase_C2_Novel"),
          target_taxon_label: props.request.fallbackLabel || props.request.conceptId,
          formal_or_provisional_name: props.request.fallbackLabel || props.request.conceptId,
          display_taxon_label: props.request.fallbackLabel || props.request.conceptId,
          parent_species: props.request.parentSpecies || "",
          taxonomic_verdict: isPub ? "Published_Taxon" : "Novel_Taxon",
          is_published_name: isPub,
          working_taxon_name: "",
          proposed_authorship: "",
          effectively_published: false,
          anchor_catalog_numbers: [],
          existing_type_catalog_numbers: [],
          iucn_preliminary_category: "DD",
          natureserve_g_rank_est: "GU",
          requires_locality_redaction: false,
          needs_type: true,
          primary_designation: null,
          designations: [],
          allowed_type_statuses: isPub ? PUBLISHED_STATUSES : UNPUBLISHED_STATUSES,
        });
      }
      setConcepts(list);
      const initCid =
        props.request?.conceptId ||
        (props.request?.preselectedCatalog
          ? list.find((c) => c.anchor_catalog_numbers.includes(props.request?.preselectedCatalog || ""))?.concept_id
          : undefined) ||
        list[0]?.concept_id ||
        "";
      setSelectedConceptId(initCid);
      setIncludeAll(Boolean(props.request?.preselectedCatalog));
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : String(err), "error");
    } finally {
      setLoading(false);
    }
  }, [props.request, props.onToast]);

  useEffect(() => {
    if (!props.open) return;
    setSearchQ("");
    setSelectedCat(props.request?.preselectedCatalog || "");
    setInterpretsRef("");
    setRationale("");
    setCheckedParatypes({});
    void loadConcepts();
  }, [props.open, props.request, loadConcepts]);

  const activeConcept = useMemo(
    () => concepts.find((c) => c.concept_id === selectedConceptId) || null,
    [concepts, selectedConceptId],
  );

  useEffect(() => {
    if (!activeConcept) return;
    const allowed = activeConcept.allowed_type_statuses?.length
      ? activeConcept.allowed_type_statuses
      : activeConcept.is_published_name
        ? PUBLISHED_STATUSES
        : UNPUBLISHED_STATUSES;
    setTypeStatus(activeConcept.primary_designation?.type_status || (activeConcept.is_published_name ? "Lectotype" : allowed[0]));
    setWorkingName(activeConcept.working_taxon_name || "");
    setProposedAuth(activeConcept.proposed_authorship || "");
    setEffPublished(Boolean(activeConcept.effectively_published));
  }, [activeConcept]);

  useEffect(() => {
    if (!props.open || !selectedConceptId) return;
    let alive = true;
    setLoading(true);
    typeDesignationsApi
      .getTypeCandidates({ conceptId: selectedConceptId, includeAllStudyVouchers: includeAll, q: searchQ })
      .then((res) => {
        if (!alive) return;
        setCandidates(res.candidates);
        setSelectedCat((prev) => {
          if (prev && res.candidates.some((c) => c.catalogNumber === prev)) return prev;
          if (props.request?.preselectedCatalog && res.candidates.some((c) => c.catalogNumber === props.request?.preselectedCatalog)) {
            return props.request.preselectedCatalog;
          }
          return activeConcept?.primary_designation?.catalogNumber || res.candidates[0]?.catalogNumber || "";
        });
      })
      .catch((err) => {
        if (alive) props.onToast(err instanceof Error ? err.message : String(err), "error");
      })
      .finally(() => {
        if (alive) setLoading(false);
      });
    return () => {
      alive = false;
    };
  }, [props.open, selectedConceptId, includeAll, searchQ, props.request?.preselectedCatalog, activeConcept?.primary_designation?.catalogNumber, props.onToast]);

  const selectedCand = useMemo(
    () => candidates.find((c) => c.catalogNumber === selectedCat) || null,
    [candidates, selectedCat],
  );

  useEffect(() => {
    if (!selectedCand) return;
    setInstCode(selectedCand.institutionCode || "");
    setRametId(selectedCand.ramet_ids.find((r) => r > 0) ?? selectedCand.ramet_ids[0] ?? 0);
    setRametConfirmed(!selectedCand.is_multi_ramet);
    const isoInit: Record<string, boolean> = {};
    for (const d of selectedCand.duplicate_isotypes) isoInit[d.catalogNumber] = true;
    setCheckedIsotypes(isoInit);
  }, [selectedCand]);

  async function handleSave() {
    if (!activeConcept || !selectedCand) return;
    setSaving(true);
    try {
      const isotypes = selectedCand.duplicate_isotypes
        .filter((d) => checkedIsotypes[d.catalogNumber])
        .map((d) => ({ catalogNumber: d.catalogNumber, institutionCode: d.institutionCode, plant_individual_id: d.plant_individual_id }));
      const paratypes = !activeConcept.is_published_name
        ? candidates
            .filter((c) => c.catalogNumber !== selectedCand.catalogNumber && checkedParatypes[c.catalogNumber])
            .map((c) => ({ catalogNumber: c.catalogNumber, institutionCode: c.institutionCode, plant_individual_id: c.ramet_ids[0] ?? 0 }))
        : [];
      const res = await typeDesignationsApi.saveTypeDesignation({
        concept_id: activeConcept.concept_id,
        target_taxon_label: activeConcept.target_taxon_label,
        source_stage: activeConcept.source_stage,
        parent_species: activeConcept.parent_species,
        is_published_name: activeConcept.is_published_name,
        effectively_published: activeConcept.is_published_name ? true : effPublished,
        working_taxon_name: workingName.trim(),
        proposed_authorship: proposedAuth.trim(),
        type_status: typeStatus,
        catalogNumber: selectedCand.catalogNumber,
        plant_individual_id: rametId,
        ramet_confirmed: rametConfirmed,
        institutionCode: instCode.trim().toUpperCase(),
        interprets_type_catalog: interpretsRef.trim(),
        isotypes,
        paratypes,
        curator_name: props.curator.curatorName || "Curator",
        curator_orcid: props.curator.curatorOrcid || undefined,
        rationale: rationale.trim() || `Designated ${typeStatus} for ${activeConcept.display_taxon_label}`,
      });
      const nSaved = res.designations.length;
      const bgNote = res.range_map_refresh_started ? " Range map refresh queued in background." : "";
      props.onToast(`Saved ${typeStatus} (${selectedCand.catalogNumber}) with ${nSaved} active type record(s).${bgNote}`, "success");
      props.onSaved();
      props.onClose();
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : String(err), "error");
    } finally {
      setSaving(false);
    }
  }

  async function handleRevoke(designationId: number, cat: string) {
    setSaving(true);
    try {
      await typeDesignationsApi.revokeTypeDesignation(designationId, {
        curatorName: props.curator.curatorName || "Curator",
        curatorOrcid: props.curator.curatorOrcid || undefined,
        rationale: `Revoked type designation for ${cat} via GUI`,
      });
      props.onToast(`Revoked type designation for ${cat}.`, "success");
      props.onSaved();
      await loadConcepts();
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : String(err), "error");
    } finally {
      setSaving(false);
    }
  }

  const allowedStatuses = activeConcept?.allowed_type_statuses || UNPUBLISHED_STATUSES;
  const paratypePool = !activeConcept?.is_published_name
    ? candidates.filter((c) => c.catalogNumber !== selectedCat && !checkedIsotypes[c.catalogNumber]).slice(0, 12)
    : [];

  return (
    <ModalShell open={props.open} ariaLabel="Assign Type Specimen" testId="type-designation-modal" width="min(980px, 95vw)" onClose={props.onClose}>
      <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", paddingBottom: 10, borderBottom: "1px solid var(--border-subtle)" }}>
        <div style={{ display: "flex", alignItems: "center", gap: 9 }}>
          <Award size={18} color="var(--accent-type-gold)" />
          <div>
            <strong style={{ fontSize: 15 }}>Assign Type Specimen (ICN Art. 9 & Art. 40)</strong>
            <div className="muted" style={{ fontSize: 11.5 }}>
              {activeConcept?.is_published_name
                ? "Published historical or accepted taxon mode (Holotype/Syntype link or Lectotype/Neotype/Epitype)"
                : "Unpublished manuscript mode ([ined.] stamped on slips, maps, and DwC until effectively published)"}
            </div>
          </div>
        </div>
        <button type="button" className="icon-btn" aria-label="Close modal" onClick={props.onClose}><X size={15} /></button>
      </div>

      <div style={{ display: "grid", gap: 10, marginTop: 12 }}>
        <label style={{ display: "grid", gap: 4, fontSize: 12 }}>
          <span className="muted">Target Novel, Promoted, or Untypified Taxon</span>
          <select
            className="select-ctrl"
            data-testid="type-modal-concept-select"
            value={selectedConceptId}
            onChange={(e) => setSelectedConceptId(e.target.value)}
          >
            {concepts.map((c) => (
              <option key={c.concept_id} value={c.concept_id}>
                {c.needs_type ? "[Needs Type] " : "[Type Linked] "}
                {c.display_taxon_label} ({c.source_stage})
              </option>
            ))}
          </select>
        </label>

        <div className="grid-2" style={{ gap: 14, alignItems: "start" }}>
          <TypeCandidateListPane
            candidates={candidates}
            selectedCat={selectedCat}
            searchQ={searchQ}
            includeAll={includeAll}
            loading={loading}
            onChangeSearch={setSearchQ}
            onToggleIncludeAll={setIncludeAll}
            onSelectCat={setSelectedCat}
            onInspectVoucher={props.onInspectVoucher ? (cat) => { props.onInspectVoucher?.(cat); props.onClose(); } : undefined}
          />

          <div style={{ display: "grid", gap: 9, background: "var(--bg-canvas)", padding: 12, borderRadius: 10, border: "1px solid var(--border-subtle)" }}>
            <div className="form-grid-auto" style={{ gap: 8 }}>
              <label style={{ display: "grid", gap: 4, fontSize: 11.5 }}>
                <span className="muted">ICN Type Category</span>
                <select className="select-ctrl" data-testid="type-status-select" value={typeStatus} onChange={(e) => setTypeStatus(e.target.value)}>
                  {allowedStatuses.map((st) => <option key={st} value={st}>{st}</option>)}
                </select>
              </label>
              <label style={{ display: "grid", gap: 4, fontSize: 11.5 }}>
                <span className="muted">Herbarium Code (Art. 40.7)</span>
                <input
                  className="input-ctrl mono-num"
                  data-testid="type-inst-input"
                  placeholder="e.g., NCU, GH, US"
                  value={instCode}
                  onChange={(e) => setInstCode(e.target.value.toUpperCase())}
                />
              </label>
            </div>

            {selectedCand?.is_multi_ramet && (
              <div style={{ padding: 8, borderRadius: 8, background: "rgba(217, 119, 6, 0.14)", border: "1px solid rgba(245, 158, 11, 0.45)", display: "grid", gap: 6 }}>
                <div style={{ fontSize: 11.5, fontWeight: 700, color: "#FBBF24", display: "flex", alignItems: "center", gap: 5 }}>
                  <AlertTriangle size={13} /> Multi-Ramet Mount Guard (ICN Art. 8.2)
                </div>
                <select className="select-ctrl" data-testid="type-ramet-select" value={String(rametId)} onChange={(e) => setRametId(Number(e.target.value))}>
                  {selectedCand.ramet_ids.map((rid) => (
                    <option key={rid} value={rid}>Plant Individual #{rid}</option>
                  ))}
                </select>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 11.5, cursor: "pointer" }}>
                  <input type="checkbox" data-testid="type-ramet-confirm" checked={rametConfirmed} onChange={(e) => setRametConfirmed(e.target.checked)} />
                  Confirm this exact plant individual as the single type element
                </label>
              </div>
            )}

            {typeStatus === "Epitype" && (
              <label style={{ display: "grid", gap: 4, fontSize: 11.5 }}>
                <span className="muted">Interprets Type Specimen (ICN Art. 9.9, required)</span>
                <input
                  className="input-ctrl"
                  data-testid="type-epitype-ref"
                  placeholder="e.g., Holotype GH00012345"
                  value={interpretsRef}
                  onChange={(e) => setInterpretsRef(e.target.value)}
                />
              </label>
            )}

            {activeConcept && !activeConcept.is_published_name && (
              <div style={{ display: "grid", gap: 7, paddingTop: 6, borderTop: "1px solid var(--border-subtle)" }}>
                <div className="form-grid-auto" style={{ gap: 8 }}>
                  <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
                    <span className="muted">Working Epithet (optional)</span>
                    <input className="input-ctrl taxon-serif" data-testid="type-working-name-input" placeholder="e.g., Packera graniticola" value={workingName} onChange={(e) => setWorkingName(e.target.value)} />
                  </label>
                  <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
                    <span className="muted">Proposed Authorship (optional)</span>
                    <input className="input-ctrl" data-testid="type-authorship-input" placeholder="e.g., Fuller" value={proposedAuth} onChange={(e) => setProposedAuth(e.target.value)} />
                  </label>
                </div>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 11.5, cursor: "pointer" }}>
                  <input type="checkbox" data-testid="type-effectively-published-checkbox" checked={effPublished} onChange={(e) => setEffPublished(e.target.checked)} />
                  <span>Effectively Published (drop <code>[ined.]</code> stamp on slips, maps, and DwC)</span>
                </label>
              </div>
            )}

            {selectedCand && selectedCand.duplicate_isotypes.length > 0 && (
              <div style={{ paddingTop: 6, borderTop: "1px solid var(--border-subtle)", display: "grid", gap: 4 }}>
                <span style={{ fontSize: 11.5, fontWeight: 600, color: "var(--accent-type-gold)" }}>
                  Auto-Detected {typeStatus === "Lectotype" ? "Isolectotypes" : "Isotypes"} (Same Gathering)
                </span>
                {selectedCand.duplicate_isotypes.map((d) => (
                  <label key={d.catalogNumber} style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 11.5, cursor: "pointer" }}>
                    <input
                      type="checkbox"
                      checked={Boolean(checkedIsotypes[d.catalogNumber])}
                      onChange={(e) => setCheckedIsotypes((prev) => ({ ...prev, [d.catalogNumber]: e.target.checked }))}
                    />
                    <span className="mono-num">{d.catalogNumber} ({d.institutionCode})</span>
                    <span className="muted">{d.recordedBy} #{d.recordNumber}</span>
                  </label>
                ))}
              </div>
            )}

            {paratypePool.length > 0 && (
              <div style={{ paddingTop: 6, borderTop: "1px solid var(--border-subtle)", display: "grid", gap: 4 }}>
                <span className="muted" style={{ fontSize: 11.5 }}>Optional Paratypes (Same Save)</span>
                <div style={{ maxHeight: 74, overflowY: "auto", display: "flex", flexWrap: "wrap", gap: 6 }}>
                  {paratypePool.map((c) => (
                    <label key={c.catalogNumber} className="chip" style={{ fontSize: 11, cursor: "pointer" }}>
                      <input
                        type="checkbox"
                        checked={Boolean(checkedParatypes[c.catalogNumber])}
                        onChange={(e) => setCheckedParatypes((prev) => ({ ...prev, [c.catalogNumber]: e.target.checked }))}
                      />
                      <span className="mono-num">{c.catalogNumber}</span>
                    </label>
                  ))}
                </div>
              </div>
            )}

            <label style={{ display: "grid", gap: 3, fontSize: 11.5 }}>
              <span className="muted">Designation Rationale (ORCID Ledger)</span>
              <input className="input-ctrl" data-testid="type-rationale-input" placeholder="Fertile holotype with calibrated basal + cauline leaves..." value={rationale} onChange={(e) => setRationale(e.target.value)} />
            </label>

            {activeConcept && activeConcept.designations.length > 0 && (
              <div style={{ paddingTop: 6, borderTop: "1px solid var(--border-subtle)", display: "grid", gap: 4 }}>
                <span className="muted" style={{ fontSize: 11 }}>Active Type Designations for this Taxon</span>
                {activeConcept.designations.map((d) => (
                  <div key={d.designation_id} style={{ display: "flex", justifyContent: "space-between", alignItems: "center", fontSize: 11.5, gap: 6 }}>
                    <span>
                      <strong style={{ color: "var(--accent-type-gold)" }}>{d.type_status_badge}</strong>:{" "}
                      <span className="mono-num">{d.catalogNumber}</span> ({d.institutionCode})
                    </span>
                    <button type="button" className="chip" style={{ fontSize: 10.5 }} disabled={saving} onClick={() => void handleRevoke(d.designation_id, d.catalogNumber)}>
                      <Trash2 size={11} /> Revoke
                    </button>
                  </div>
                ))}
              </div>
            )}
          </div>
        </div>

        <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", paddingTop: 10, borderTop: "1px solid var(--border-subtle)", gap: 10, flexWrap: "wrap" }}>
          <span className="muted" style={{ fontSize: 11.5, display: "inline-flex", alignItems: "center", gap: 5 }}>
            <ShieldCheck size={13} color="var(--accent-botanical)" />
            {selectedCand
              ? `Will stamp ${typeStatus}${activeConcept && !activeConcept.is_published_name && !effPublished ? " [ined.]" : ""} on ${selectedCand.catalogNumber} (${instCode || "?"})`
              : "Select a physical herbarium voucher to designate."}
          </span>
          <div style={{ display: "flex", gap: 8 }}>
            <button type="button" className="btn btn-ghost" onClick={props.onClose}>Cancel</button>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="type-modal-save-btn"
              disabled={saving || !activeConcept || !selectedCand}
              onClick={() => void handleSave()}
            >
              <Check size={14} /> {saving ? "Saving & Refreshing Slips..." : "Save Type Designation"}
            </button>
          </div>
        </div>
      </div>
    </ModalShell>
  );
}
