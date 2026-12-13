import { useState } from "react";
import { Archive, BookOpen, CheckCircle2, Edit3, FileCheck2, FileSpreadsheet, FolderOpen, Lock, Printer, Save, Settings, ShieldCheck } from "lucide-react";
import { apiClient } from "../api/client";
import { GlossaryTip } from "../components/GlossaryTip";
import { TypeReadinessBar } from "../components/TypeReadinessBar";
import { tr } from "../i18n/translations";
import type { CuratorProfile, LocaleCode, SandboxVoucher, TypeModalRequest, TypificationConcept } from "../types/plantmatics";
import type { CaptionMethodsBundle } from "../types/synthesis";

interface PublicationStudioProps {
  vouchers: SandboxVoucher[];
  verifiedCatalogs: string[];
  curator: CuratorProfile;
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  activeModalities: string[];
  studyExportsDir?: string;
  syncedCaptionBundle?: CaptionMethodsBundle | null;
  locale: LocaleCode;
  onRevealExports: (dir: string) => void;
  onOpenVaultSettings: () => void;
  typeDesigRev?: number;
  onOpenTypeModal?: (req: TypeModalRequest) => void;
  onToast: (msg: string) => void;
}

type FloraKeyStyle = "fsus" | "fna" | "phytokeys" | "systematic_botany" | "phytotaxa" | "flora_europaea" | "flora_of_australia" | "kew_bulletin";

export function PublicationStudio(props: PublicationStudioProps) {
  const [keyStyle, setKeyStyle] = useState<FloraKeyStyle>("fsus");
  const [dwcPortal, setDwcPortal] = useState<"symbiota" | "specify7" | "brahms">("symbiota");
  const [activeTab, setActiveTab] = useState<"key" | "specimens" | "methods" | "iucn" | "reader">("key");
  const [monoRes, setMonoRes] = useState<Record<string, unknown> | null>(null);
  const [methodsRes, setMethodsRes] = useState<Record<string, unknown> | null>(null);
  const [readerRes, setReaderRes] = useState<Record<string, unknown> | null>(null);
  const [editDraftMode, setEditDraftMode] = useState(false);
  const [draftDiagnosis, setDraftDiagnosis] = useState("");
  const [draftDescription, setDraftDescription] = useState("");
  const [draftKeyMd, setDraftKeyMd] = useState("");
  const [lastExportDir, setLastExportDir] = useState<string>("");
  const [exportPct, setExportPct] = useState<number>(0);
  const [exportLabel, setExportLabel] = useState<string>("");
  const [busy, setBusy] = useState(false);
  const [errMsg, setErrMsg] = useState("");
  const [selectedConcept, setSelectedConcept] = useState<TypificationConcept | null>(null);
  const [includeVerbatimTypeLoc, setIncludeVerbatimTypeLoc] = useState(false);

  const taxa = Array.from(new Set(props.vouchers.map((v) => v.species_standardized)));
  const focalTaxon = selectedConcept?.display_taxon_label || taxa[0] || `${props.activeGenus} sp.`;
  const sisterTaxa = taxa.filter((t) => t !== focalTaxon);
  const baseOutDir = props.studyExportsDir || `/tmp/plantmatics_gui_pub_${props.activeGenus.toLowerCase()}`;

  async function handleGenerateMonograph(useEditedDraft = false) {
    setBusy(true);
    setErrMsg("");
    setExportLabel(useEditedDraft ? "Saving edited monograph draft to .docx, TaxPub XML & LaTeX..." : "Compiling empirical Plant Ontology matrix & keys...");
    setExportPct(32);
    const effDiag = (useEditedDraft && draftDiagnosis.trim()) || `Empirical Plant Ontology diagnosis distinguishing ${focalTaxon} from sister lineages.`;
    const effDesc = (useEditedDraft && draftDescription.trim()) || `Vascular herbarium monograph draft synthesized across ${props.vouchers.length} physical vouchers.`;
    try {
      const mOut = await apiClient.exportKeysAndProtologue({
        focal_taxon: focalTaxon,
        sister_taxa: sisterTaxa,
        authorship: selectedConcept?.proposed_authorship || "Plantmatics Empirical Synthesis",
        taxon_status: selectedConcept ? (selectedConcept.is_published_name ? "stat. reval." : "sp. nov.") : "sp. reval.",
        key_style: keyStyle,
        diagnosis: effDiag,
        description: effDesc,
        distribution: "Verified physical voucher distribution.",
        custom_key_markdown: useEditedDraft && draftKeyMd.trim() ? draftKeyMd : undefined,
        vouchers: props.vouchers,
        verified_catalog_numbers: props.verifiedCatalogs,
        output_dir: baseOutDir,
        concept_id: selectedConcept?.concept_id || undefined,
        include_verbatim_type_locality: includeVerbatimTypeLoc,
      });
      setExportLabel("Computing IUCN Criterion B (EOO/AOO) & encrypting sensitive localities...");
      setExportPct(74);
      const miOut = await apiClient.exportMethodsAndIucn({
        target_genus: props.activeGenus,
        active_modalities: props.activeModalities,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        vouchers: props.vouchers,
        vault_passphrase: props.curator.vaultPassphrase || undefined,
        output_dir: baseOutDir,
      });
      setMonoRes(mOut);
      setMethodsRes(miOut);
      setDraftDiagnosis(effDiag);
      setDraftDescription(effDesc);
      setDraftKeyMd(String(mOut.key_markdown || ""));
      if (useEditedDraft) setEditDraftMode(false);
      setLastExportDir(baseOutDir);
      setExportPct(100);
      setExportLabel(useEditedDraft ? "Edited key & protologue re-exported cleanly." : "Monograph package, keys, and IUCN protection complete.");
      props.onToast(useEditedDraft ? "Saved inline edits into Word .docx, TaxPub XML, and LaTeX." : `Compiled ${keyStyle.toUpperCase()} key, TaxPub XML, Word .docx, and IUCN report.`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setErrMsg(em);
      props.onToast(`Monograph export failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleBuildAndInspectRocrate() {
    setBusy(true);
    setErrMsg("");
    setExportLabel("Packaging .plantmatics RO-Crate 1.1 archive & verifying SHA-256...");
    setExportPct(55);
    try {
      const target = `${baseOutDir}/${props.activeGenus.toLowerCase()}_study.plantmatics`;
      const mBlock = (methodsRes?.methods as Record<string, string> | undefined) || {};
      const built = await apiClient.buildRocrate({
        output_bundle_path: target,
        study_title: `${props.activeGenus} Integrative Monograph Bundle`,
        run_id: `gui_${props.activeGenus.toLowerCase()}`,
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        author_name: props.curator.curatorName,
        author_orcid: props.curator.curatorOrcid,
        vouchers: props.vouchers,
        methods_markdown: mBlock.methods_markdown || "# Methods\nGenerated from Plantmatics Studio.",
        bibtex_text: mBlock.bibtex || "",
        public_reviewer_mode: true,
        vault_passphrase: props.curator.vaultPassphrase || undefined,
      });
      const inspected = await apiClient.inspectRocrate(String(built.bundle_path || target));
      setReaderRes(inspected);
      setLastExportDir(baseOutDir);
      setActiveTab("reader");
      setExportPct(100);
      setExportLabel("RO-Crate 1.1 peer-review archive verified cleanly.");
      props.onToast("Verified .plantmatics RO-Crate 1.1 archive (SHA-256 OK).");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setErrMsg(em);
      props.onToast(`RO-Crate verification failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleExportDwc() {
    setBusy(true);
    setErrMsg("");
    try {
      const csvPath = `${baseOutDir}/determinations_${dwcPortal}.csv`;
      await apiClient.exportDwc({ target_portal: dwcPortal, output_csv_path: csvPath });
      setLastExportDir(baseOutDir);
      props.onToast(`Exported ${dwcPortal.toUpperCase()} Darwin Core determination write-back CSV.`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setErrMsg(em);
      props.onToast(`Darwin Core export failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  async function handleExportSlips() {
    setBusy(true);
    setErrMsg("");
    try {
      const entries = props.vouchers.slice(0, 12).map((v) => ({
        catalogNumber: v.catalogNumber, institutionCode: v.institutionCode, species_standardized: v.species_standardized,
        type_status_badge: v.designated_type_status || "", curator_name: props.curator.curatorName,
        curator_orcid: props.curator.curatorOrcid, date: new Date().toISOString().slice(0, 10),
      }));
      await apiClient.exportAnnotationSlips({
        entries,
        output_png_path: `${baseOutDir}/annotation_slips_300dpi.png`,
        output_pdf_path: `${baseOutDir}/annotation_slips_print.pdf`,
      });
      setLastExportDir(baseOutDir);
      props.onToast(`Rendered ${entries.length} printable archival annotation slips (300-DPI PNG & PDF).`);
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setErrMsg(em);
      props.onToast(`Annotation slip export failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  const iucnMap = (methodsRes?.iucn_metrics as Record<string, Record<string, unknown>> | undefined) || {};
  const methodsBlock = (methodsRes?.methods as Record<string, string> | undefined) || {};

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 14, maxWidth: 1360, margin: "0 auto" }}>
      <section className="panel-card">
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 12 }}>
          <div>
            <strong style={{ fontSize: 15 }}>{tr(props.locale, "pubStudioTitle")}</strong>
            <div className="muted" style={{ fontSize: 12.5 }}>
              Warm archival paper surface for dichotomous keys, protologues, IUCN protection, and zero-compute peer review.
            </div>
          </div>
          <div style={{ display: "flex", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
            <select
              className="select-ctrl"
              aria-label="Dichotomous key style"
              data-testid="key-style-select"
              value={keyStyle}
              onChange={(e) => setKeyStyle(e.target.value as typeof keyStyle)}
            >
              <option value="fsus">FSUS Indented Style</option>
              <option value="fna">Flora of North America</option>
              <option value="phytokeys">PhytoKeys Bracketed</option>
              <option value="systematic_botany">Systematic Botany</option>
              <option value="phytotaxa">Phytotaxa</option>
              <option value="flora_europaea">Flora Europaea</option>
              <option value="flora_of_australia">Flora of Australia</option>
              <option value="kew_bulletin">Kew Bulletin</option>
            </select>
            <button type="button" className="icon-btn" title="Configure IUCN Vault Passphrase in Settings" onClick={props.onOpenVaultSettings}>
              <Settings size={15} />
            </button>
            <button
              type="button"
              className="btn btn-primary"
              data-testid="export-monograph-btn"
              disabled={busy}
              onClick={() => void handleGenerateMonograph()}
            >
              <BookOpen size={14} /> Generate Monograph & IUCN
            </button>
            <button
              type="button"
              className="btn"
              data-testid="reader-inspect-btn"
              disabled={busy}
              onClick={() => void handleBuildAndInspectRocrate()}
            >
              <Archive size={14} /> Verify RO-Crate
            </button>
          </div>
        </div>

        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 8, marginTop: 12, paddingTop: 10, borderTop: "1px solid var(--border-subtle)" }}>
          <div style={{ display: "flex", alignItems: "center", gap: 7, flexWrap: "wrap" }}>
            <select
              className="select-ctrl"
              aria-label="Herbarium portal write-back format"
              style={{ padding: "5px 9px", fontSize: 12 }}
              value={dwcPortal}
              onChange={(e) => setDwcPortal(e.target.value as typeof dwcPortal)}
            >
              <option value="symbiota">Symbiota DwC CSV</option>
              <option value="specify7">Specify 7 DwC CSV</option>
              <option value="brahms">BRAHMS DwC CSV</option>
            </select>
            <button type="button" className="btn" style={{ padding: "6px 11px", fontSize: 12 }} data-testid="export-dwc-btn" disabled={busy} onClick={() => void handleExportDwc()}>
              <FileSpreadsheet size={13} /> Export Herbarium Write-Back
            </button>
            <button type="button" className="btn" style={{ padding: "6px 11px", fontSize: 12 }} data-testid="export-slips-btn" disabled={busy} onClick={() => void handleExportSlips()}>
              <Printer size={13} /> Printable Annotation Slips
            </button>
          </div>
          <button
            type="button"
            className="btn btn-ghost"
            style={{ padding: "6px 11px", fontSize: 12 }}
            data-testid="reveal-exports-btn"
            onClick={() => props.onRevealExports(lastExportDir || baseOutDir)}
          >
            <FolderOpen size={13} /> Reveal Exports Folder
          </button>
        </div>

        {exportPct > 0 && (
          <div style={{ marginTop: 12 }} data-testid="export-progress-bar">
            <div style={{ display: "flex", justifyContent: "space-between", fontSize: 12, marginBottom: 5 }}>
              <span className="muted">{exportLabel}</span>
              <span className="mono-num" style={{ color: "var(--accent-botanical)", fontWeight: 600 }}>{exportPct}%</span>
            </div>
            <div className="progress-track">
              <div className={`progress-fill ${busy ? "active" : ""}`} style={{ width: `${exportPct}%` }} />
            </div>
          </div>
        )}
      </section>

      {errMsg && <div className="guardrail-banner err" role="alert">{errMsg}</div>}

      <TypeReadinessBar selectedConceptId={selectedConcept?.concept_id || ""} includeVerbatimTypeLocality={includeVerbatimTypeLoc} typeDesigRev={props.typeDesigRev} onChangeConcept={setSelectedConcept} onToggleVerbatimTypeLocality={setIncludeVerbatimTypeLoc} onOpenTypeModal={props.onOpenTypeModal} />

      <article className="reading-sheet" data-testid="hybrid-reading-sheet" style={{ minHeight: 440, paddingTop: 18 }}>
        <div style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10, paddingBottom: 14, marginBottom: 18, borderBottom: "1px solid var(--reading-border)" }}>
          <div className="segmented-control" role="tablist" aria-label="Publication Output Views" style={{ background: "rgba(27,32,37,0.07)", borderColor: "var(--reading-border)" }}>
            {[
              ["key", "Dichotomous Key"],
              ["specimens", "Specimens Examined (!)"],
              ["methods", "Methods & BibTeX"],
              ["iucn", "IUCN & Vault"],
              ["reader", tr(props.locale, "readerMode")],
            ].map(([id, label]) => (
              <button
                key={id}
                type="button"
                role="tab"
                aria-selected={activeTab === id}
                className={`segmented-btn ${activeTab === id ? "active" : ""}`}
                data-testid={`pub-tab-${id}`}
                style={activeTab === id ? { background: "#FFFFFF", color: "#1B2025" } : { color: "var(--reading-muted)" }}
                onClick={() => setActiveTab(id as typeof activeTab)}
              >
                {label}
              </button>
            ))}
          </div>
          <span style={{ fontSize: 11.5, color: "var(--reading-muted)", fontFamily: "var(--font-serif)", fontStyle: "italic" }}>
            Hybrid Lightbox Archival Paper
          </span>
        </div>

        {activeTab === "key" && (
          <div>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8, marginBottom: 10 }}>
              <h2 style={{ margin: 0, fontFamily: "var(--font-serif)" }}>Empirical Dichotomous Key ({keyStyle.toUpperCase()})</h2>
              {monoRes && (
                <div style={{ display: "flex", gap: 7 }}>
                  <button
                    type="button"
                    className="btn"
                    data-testid="pub-toggle-edit-draft-btn"
                    style={{ padding: "5px 10px", fontSize: 12, color: "#1B2025", borderColor: "var(--reading-border)" }}
                    onClick={() => setEditDraftMode((v) => !v)}
                  >
                    <Edit3 size={12} /> {editDraftMode ? "Preview Paper" : "Edit Key & Protologue"}
                  </button>
                  {editDraftMode && (
                    <button
                      type="button"
                      className="btn btn-primary"
                      data-testid="pub-apply-edits-btn"
                      style={{ padding: "5px 11px", fontSize: 12 }}
                      disabled={busy}
                      onClick={() => void handleGenerateMonograph(true)}
                    >
                      <Save size={12} /> Save & Re-Export (.docx / TaxPub / LaTeX)
                    </button>
                  )}
                </div>
              )}
            </div>
            {monoRes ? (
              <>
                {editDraftMode ? (
                  <div style={{ display: "grid", gap: 10 }}>
                    <label style={{ display: "grid", gap: 4 }}>
                      <span style={{ fontSize: 12, fontWeight: 600 }}>Editable Diagnosis</span>
                      <textarea className="input-ctrl" data-testid="pub-edit-diagnosis" rows={2} style={{ background: "#FFFFFF", color: "#1B2025", fontFamily: "var(--font-serif)" }} value={draftDiagnosis} onChange={(e) => setDraftDiagnosis(e.target.value)} />
                    </label>
                    <label style={{ display: "grid", gap: 4 }}>
                      <span style={{ fontSize: 12, fontWeight: 600 }}>Editable Description</span>
                      <textarea className="input-ctrl" data-testid="pub-edit-description" rows={2} style={{ background: "#FFFFFF", color: "#1B2025", fontFamily: "var(--font-serif)" }} value={draftDescription} onChange={(e) => setDraftDescription(e.target.value)} />
                    </label>
                    <label style={{ display: "grid", gap: 4 }}>
                      <span style={{ fontSize: 12, fontWeight: 600 }}>Editable Dichotomous Key (Markdown)</span>
                      <textarea className="input-ctrl" data-testid="pub-edit-key" rows={8} style={{ background: "#FFFFFF", color: "#1B2025", fontFamily: "var(--font-serif)", lineHeight: 1.55 }} value={draftKeyMd} onChange={(e) => setDraftKeyMd(e.target.value)} />
                    </label>
                  </div>
                ) : (
                  <div data-testid="rendered-key-output" style={{ whiteSpace: "pre-wrap", fontFamily: "var(--font-serif)", fontSize: 15, lineHeight: 1.65 }}>
                    {String(monoRes.key_markdown || "")}
                  </div>
                )}
                <div style={{ marginTop: 18, display: "flex", gap: 8, flexWrap: "wrap" }}>
                  {["TaxPub JATS XML", "Word Monograph (.docx)", "LaTeX Protologue", "DELTA + Lucid Multi-Access"].map((fmt) => (
                    <span key={fmt} style={{ display: "inline-flex", alignItems: "center", gap: 6, padding: "5px 11px", borderRadius: 999, fontSize: 12, border: "1px solid var(--reading-border)", background: "rgba(31,122,85,0.08)" }}>
                      <FileCheck2 size={13} color="#1F7A55" /> {fmt} • Ready
                    </span>
                  ))}
                </div>
              </>
            ) : (
              <p>Click <strong>Generate Monograph & IUCN</strong> above to synthesize keys, TaxPub JATS XML, Word documents, and conservation assessments.</p>
            )}
          </div>
        )}

        {activeTab === "specimens" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>ICN Specimens Examined</h2>
            <p style={{ fontSize: 12.5, color: "var(--reading-muted)" }}>
              Specimens verified on the Specimen Bench automatically display an ICN exclamation mark (<strong>!</strong>) beside the herbarium code.
            </p>
            {Boolean(monoRes?.type_citation) && (
              <div data-testid="protologue-type-citation" style={{ marginBottom: 12, padding: "10px 12px", borderRadius: 8, border: "1px solid var(--reading-border)", background: "rgba(216, 169, 91, 0.14)", fontFamily: "var(--font-serif)", fontSize: 14, lineHeight: 1.55 }}>
                {String(monoRes?.type_citation || "")}
              </div>
            )}
            <div data-testid="specimens-examined-output" style={{ fontFamily: "var(--font-serif)", fontSize: 14.5, whiteSpace: "pre-wrap", lineHeight: 1.65 }}>
              {String(monoRes?.specimens_examined || "Generate monograph to format hierarchical ICN Specimens Examined.")}
            </div>
          </div>
        )}

        {activeTab === "methods" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>Dynamic Materials, Methods & References</h2>
            {props.syncedCaptionBundle && (
              <div style={{ marginBottom: 16, padding: "12px 14px", borderRadius: 10, border: "1px solid var(--reading-border)", background: "rgba(31,122,85,0.06)" }} data-testid="pub-synced-caption">
                <strong style={{ fontSize: 12.5, display: "block", marginBottom: 4 }}>Synchronized Adaptive Plate Caption & Methods (from 300-DPI Plate Customizer)</strong>
                <div style={{ fontFamily: "var(--font-serif)", fontSize: 13.5, lineHeight: 1.55, marginBottom: 6 }}>{props.syncedCaptionBundle.figure_caption}</div>
                <div style={{ fontFamily: "var(--font-serif)", fontSize: 13, color: "var(--reading-muted)", lineHeight: 1.5 }}>{props.syncedCaptionBundle.methods_snippet}</div>
              </div>
            )}
            <div style={{ whiteSpace: "pre-wrap", fontFamily: "var(--font-serif)", fontSize: 14.5, lineHeight: 1.65 }}>
              {methodsBlock.methods_markdown || "Click Generate Monograph & IUCN to synthesize Methods tailored to your active Composer stages."}
            </div>
          </div>
        )}

        {activeTab === "iucn" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)", display: "flex", alignItems: "center", gap: 8 }}>
              <Lock size={16} />
              <span>IUCN Criterion B (EOO / AOO) & Conservation Locality Protection</span>
              <GlossaryTip termKey="iucn_eoo" />
            </h2>
            {Object.keys(iucnMap).length > 0 ? (
              <table className="data-table" style={{ color: "var(--reading-text)" }}>
                <thead>
                  <tr><th>Taxon</th><th>EOO (km²)</th><th>AOO (km²)</th><th>IUCN</th><th>NatureServe</th><th>Protection</th></tr>
                </thead>
                <tbody>
                  {Object.entries(iucnMap).map(([tx, info]) => (
                    <tr key={tx}>
                      <td className="taxon-serif">{tx}</td>
                      <td className="mono-num">{String(info.eoo_km2)}</td>
                      <td className="mono-num">{String(info.aoo_km2)}</td>
                      <td className="mono-num"><strong>{String(info.iucn_preliminary_category)}</strong></td>
                      <td className="mono-num">{String(info.natureserve_g_rank_est)}</td>
                      <td>{info.requires_locality_redaction ? "0.1° Fuzzed + AES-256-GCM Vault" : "Public Precision"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            ) : (
              <p>Click <strong>Generate Monograph & IUCN</strong> to compute Criterion B ranges and encrypt sensitive coordinates.</p>
            )}
          </div>
        )}

        {activeTab === "reader" && (
          <div data-testid="rocrate-reader-pane">
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>
              <ShieldCheck size={17} style={{ verticalAlign: "middle", marginRight: 6 }} />
              Zero-Compute Reviewer Reader Mode
            </h2>
            {readerRes ? (
              <div style={{ display: "grid", gap: 10 }}>
                <div style={{ display: "flex", alignItems: "center", gap: 8, fontWeight: 700, color: readerRes.valid ? "#1B7A52" : "#B54708" }}>
                  <CheckCircle2 size={18} />
                  <span data-testid="rocrate-valid-status">
                    {readerRes.valid ? "RO-Crate 1.1 SHA-256 Integrity Verified" : "Integrity Check Failed"}
                  </span>
                </div>
                <div>
                  <strong>{String(readerRes.study_title)}</strong> • {String(readerRes.verified_files)} verified study artifacts • Public Reviewer Mode enabled
                </div>
                <div style={{ color: "var(--reading-muted)" }}>
                  Protected Taxa: {((readerRes.redacted_taxa as string[]) || []).join(", ") || "None"}
                </div>
              </div>
            ) : (
              <p>Click <strong>Verify RO-Crate</strong> to assemble and verify a portable `.plantmatics` archive for journal peer review.</p>
            )}
          </div>
        )}
      </article>
    </div>
  );
}
