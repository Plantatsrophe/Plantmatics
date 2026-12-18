import { useState } from "react";
import { Archive, CheckCircle2, Edit3, FileCheck2, Lock, Save, ShieldCheck } from "lucide-react";
import { apiClient } from "../api/client";
import { BotanicalMarkdownView } from "../components/BotanicalMarkdownView";
import { GlossaryTip } from "../components/GlossaryTip";
import {
  PublicationStudioHeader,
  type FloraKeyStyle,
  type SlipBatchScope,
} from "../components/PublicationStudioHeader";
import { TypeReadinessBar } from "../components/TypeReadinessBar";
import { tr } from "../i18n/translations";
import type { CuratorProfile, LocaleCode, SandboxVoucher, TypeModalRequest, TypificationConcept } from "../types/plantmatics";
import type { CaptionMethodsBundle } from "../types/synthesis";
import { isTauriDesktop, openNativePathDialog, streamBrowserFilesToPaths } from "../utils/nativeFiles";
import { useTutorialUiAction } from "../utils/tutorialEvents";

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

export function PublicationStudio(props: PublicationStudioProps) {
  const [keyStyle, setKeyStyle] = useState<FloraKeyStyle>("fsus");
  const [dwcPortal, setDwcPortal] = useState<"symbiota" | "specify7" | "brahms">("symbiota");
  const [slipBatch, setSlipBatch] = useState<SlipBatchScope>("all");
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
  useTutorialUiAction("publication_studio", (a) => { if (a.tab === "key" || a.tab === "specimens" || a.tab === "methods" || a.tab === "iucn" || a.tab === "reader") setActiveTab(a.tab); });

  const taxa = Array.from(new Set(props.vouchers.map((v) => v.species_standardized)));
  const focalTaxon = selectedConcept?.display_taxon_label || taxa[0] || `${props.activeGenus} sp.`;
  const sisterTaxa = taxa.filter((t) => t !== focalTaxon);
  const hasEmpiricalTraits = props.vouchers.some(
    (v) =>
      (v.blade_length_cm != null && v.blade_length_cm > 0) ||
      (v.blade_width_cm != null && v.blade_width_cm > 0) ||
      (v.lobe_depth_ratio != null && v.lobe_depth_ratio > 0),
  );
  const baseOutDir = props.studyExportsDir || `exports/pub_${props.activeGenus.toLowerCase().replace(/[^a-z0-9_-]+/g, "_")}`;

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
      const pool = slipBatch === "verified"
        ? props.vouchers.filter((v) => props.verifiedCatalogs.includes(v.catalogNumber))
        : slipBatch === "reassigned"
          ? props.vouchers.filter((v) => v.triage_status === "Curator_Reassigned")
          : slipBatch === "types"
            ? props.vouchers.filter((v) => v.is_type_specimen || Boolean(v.designated_type_status))
            : slipBatch === "first12"
              ? props.vouchers.slice(0, 12)
              : props.vouchers.slice(0, 500);
      const chosen = pool.length ? pool : props.vouchers.slice(0, 12);
      const entries = chosen.map((v) => ({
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

  async function handleOpenExternalRocrate(file?: File) {
    setBusy(true);
    setErrMsg("");
    try {
      let p = "";
      if (file) {
        const paths = await streamBrowserFilesToPaths([file], "rocrate");
        p = paths[0] || "";
      } else {
        const picked = await openNativePathDialog({ title: "Open .plantmatics Peer-Review Archive", multiple: false, filters: [{ name: "Plantmatics Archive", extensions: ["plantmatics", "zip"] }] });
        p = picked[0] || "";
      }
      if (!p) return;
      const inspected = await apiClient.inspectRocrate(p);
      setReaderRes(inspected);
      setActiveTab("reader");
      props.onToast(inspected.valid ? "Verified external .plantmatics RO-Crate 1.1 archive (SHA-256 OK)." : "RO-Crate SHA-256 verification flagged mismatches.");
    } catch (err) {
      const em = err instanceof Error ? err.message : String(err);
      setErrMsg(em);
      props.onToast(`RO-Crate inspection failed: ${em}`);
    } finally {
      setBusy(false);
    }
  }

  const iucnMap = (methodsRes?.iucn_metrics as Record<string, Record<string, unknown>> | undefined) || {};
  const methodsBlock = (methodsRes?.methods as Record<string, string> | undefined) || {};

  return (
    <div className="workspace-fluid" style={{ gap: 14 }}>
      <PublicationStudioHeader
        locale={props.locale}
        keyStyle={keyStyle}
        dwcPortal={dwcPortal}
        slipBatch={slipBatch}
        voucherCount={props.vouchers.length}
        verifiedCount={props.verifiedCatalogs.length}
        busy={busy}
        exportPct={exportPct}
        exportLabel={exportLabel}
        onChangeKeyStyle={setKeyStyle}
        onChangeDwcPortal={setDwcPortal}
        onChangeSlipBatch={setSlipBatch}
        onOpenVaultSettings={props.onOpenVaultSettings}
        onGenerateMonograph={() => void handleGenerateMonograph()}
        onBuildRocrate={() => void handleBuildAndInspectRocrate()}
        onExportDwc={() => void handleExportDwc()}
        onExportSlips={() => void handleExportSlips()}
        onRevealExports={() => props.onRevealExports(lastExportDir || baseOutDir)}
      />

      {errMsg && <div className="guardrail-banner err" role="alert">{errMsg}</div>}
      {props.vouchers.length > 0 && !hasEmpiricalTraits && (
        <div className="guardrail-banner warn" data-testid="publication-prerun-banner">
          Run Steps 02-04 in Analysis Composer to populate measured leaf/organ traits for quantitative dichotomous keys; ICN Specimens Examined, Type Citations, IUCN EOO/AOO, and RO-Crate archival packaging are ready now.
        </div>
      )}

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
                  <BotanicalMarkdownView markdown={String(monoRes.key_markdown || "")} testId="rendered-key-output" />
                )}
                <div style={{ marginTop: 18, display: "flex", gap: 8, flexWrap: "wrap" }}>
                  {[
                    ["TaxPub JATS XML", String(monoRes.taxpub_xml_path || baseOutDir)],
                    ["Word Monograph (.docx)", String(monoRes.docx_path || baseOutDir)],
                    ["LaTeX Protologue", String(monoRes.latex_path || baseOutDir)],
                    ["DELTA + Lucid Multi-Access", String(monoRes.lucid_json_path || baseOutDir)],
                  ].map(([fmt, targetPath]) => (
                    <button
                      key={fmt}
                      type="button"
                      className="btn"
                      onClick={() => props.onRevealExports(targetPath)}
                      style={{ padding: "5px 11px", borderRadius: 999, fontSize: 12, borderColor: "var(--reading-border)", background: "rgba(31,122,85,0.08)", color: "#1B2025" }}
                    >
                      <FileCheck2 size={13} color="#1F7A55" /> {fmt} • Open
                    </button>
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
            <BotanicalMarkdownView
              markdown={String(monoRes?.specimens_examined || "Generate monograph to format hierarchical ICN Specimens Examined.")}
              testId="specimens-examined-output"
            />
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
            <BotanicalMarkdownView
              markdown={methodsBlock.methods_markdown || "Click Generate Monograph & IUCN to synthesize Methods tailored to your active Composer stages."}
            />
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
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", flexWrap: "wrap", gap: 8, marginBottom: 10 }}>
              <h2 style={{ margin: 0, fontFamily: "var(--font-serif)" }}>
                <ShieldCheck size={17} style={{ verticalAlign: "middle", marginRight: 6 }} />
                Zero-Compute Reviewer Reader Mode
              </h2>
              {isTauriDesktop() ? (
                <button type="button" className="btn" data-testid="reader-open-external-btn" style={{ color: "#1B2025", borderColor: "var(--reading-border)" }} disabled={busy} onClick={() => void handleOpenExternalRocrate()}>
                  <Archive size={13} /> Open .plantmatics Archive...
                </button>
              ) : (
                <label className="btn" data-testid="reader-open-external-btn" style={{ color: "#1B2025", borderColor: "var(--reading-border)", cursor: "pointer" }}>
                  <Archive size={13} /> Open .plantmatics Archive...
                  <input type="file" accept=".plantmatics,.zip" style={{ display: "none" }} onChange={(e) => { const f = e.target.files?.[0]; if (f) void handleOpenExternalRocrate(f); e.target.value = ""; }} />
                </label>
              )}
            </div>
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
