import { useState } from "react";
import { Archive, BookOpen, CheckCircle2, FileText, Lock, ShieldCheck } from "lucide-react";
import { apiClient } from "../api/client";
import { tr } from "../i18n/translations";
import type { LocaleCode, SandboxVoucher } from "../types/plantmatics";

interface PublicationStudioProps {
  vouchers: SandboxVoucher[];
  verifiedCatalogs: string[];
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  activeModalities: string[];
  locale: LocaleCode;
  onLog: (msg: string) => void;
}

export function PublicationStudio(props: PublicationStudioProps) {
  const [keyStyle, setKeyStyle] = useState<"fsus" | "fna" | "phytokeys" | "systematic_botany">("fsus");
  const [vaultPass, setVaultPass] = useState("HerbariumVault#2027");
  const [activeTab, setActiveTab] = useState<"key" | "specimens" | "methods" | "iucn" | "reader">("key");
  const [monoRes, setMonoRes] = useState<Record<string, unknown> | null>(null);
  const [methodsRes, setMethodsRes] = useState<Record<string, unknown> | null>(null);
  const [readerRes, setReaderRes] = useState<Record<string, unknown> | null>(null);
  const [bundlePath, setBundlePath] = useState<string>("");
  const [busy, setBusy] = useState(false);
  const [errMsg, setErrMsg] = useState("");

  const taxa = Array.from(new Set(props.vouchers.map((v) => v.species_standardized)));
  const focalTaxon = taxa[0] || `${props.activeGenus} sp.`;
  const sisterTaxa = taxa.slice(1);

  async function handleGenerateMonograph() {
    setBusy(true);
    setErrMsg("");
    try {
      const outDir = `/tmp/plantmatics_gui_pub_${props.activeGenus.toLowerCase()}`;
      const [mOut, miOut] = await Promise.all([
        apiClient.exportKeysAndProtologue({
          focal_taxon: focalTaxon,
          sister_taxa: sisterTaxa,
          authorship: "Plantmatics 2.0 Empirical Synthesis",
          taxon_status: "sp. reval.",
          key_style: keyStyle,
          diagnosis: `Empirical Plant Ontology diagnosis distinguishing ${focalTaxon} from sister lineages.`,
          description: `Vascular herbarium monograph draft synthesized across ${props.vouchers.length} physical vouchers.`,
          distribution: "Verified physical voucher distribution.",
          vouchers: props.vouchers,
          verified_catalog_numbers: props.verifiedCatalogs,
          output_dir: outDir,
        }),
        apiClient.exportMethodsAndIucn({
          target_genus: props.activeGenus,
          active_modalities: props.activeModalities,
          bauplan_id: props.activeBauplanId,
          evolutionary_mode: props.activeEvoMode,
          vouchers: props.vouchers,
          vault_passphrase: vaultPass || undefined,
          output_dir: outDir,
        }),
      ]);
      setMonoRes(mOut);
      setMethodsRes(miOut);
      props.onLog(`[Publication Studio] Synthesized ${keyStyle.toUpperCase()} key, DELTA/Lucid, TaxPub XML, Word .docx, Methods, & IUCN Criterion B metrics.`);
    } catch (err) {
      setErrMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }

  async function handleBuildAndInspectRocrate() {
    setBusy(true);
    setErrMsg("");
    try {
      const target = `/tmp/plantmatics_gui_${props.activeGenus.toLowerCase()}_study.plantmatics`;
      const mBlock = (methodsRes?.methods as Record<string, string> | undefined) || {};
      const built = await apiClient.buildRocrate({
        output_bundle_path: target,
        study_title: `${props.activeGenus} Integrative Monograph Bundle`,
        run_id: `gui_${props.activeGenus.toLowerCase()}`,
        target_genus: props.activeGenus,
        bauplan_id: props.activeBauplanId,
        evolutionary_mode: props.activeEvoMode,
        vouchers: props.vouchers,
        methods_markdown: mBlock.methods_markdown || "# Methods\nGenerated from Plantmatics 2.0 Studio.",
        bibtex_text: mBlock.bibtex || "",
        public_reviewer_mode: true,
        vault_passphrase: vaultPass || undefined,
      });
      const bp = String(built.bundle_path || target);
      setBundlePath(bp);
      const inspected = await apiClient.inspectRocrate(bp);
      setReaderRes(inspected);
      setActiveTab("reader");
      props.onLog(`[RO-Crate Reader] Verified ${String(inspected.verified_files)} files (SHA-256 integrity=${String(inspected.valid)}).`);
    } catch (err) {
      setErrMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(false);
    }
  }

  const iucnMap = (methodsRes?.iucn_metrics as Record<string, Record<string, unknown>> | undefined) || {};
  const methodsBlock = (methodsRes?.methods as Record<string, string> | undefined) || {};

  return (
    <div style={{ display: "flex", flexDirection: "column", gap: 12, maxWidth: 1380, margin: "0 auto" }}>
      <section className="panel-card" style={{ display: "flex", alignItems: "center", justifyContent: "space-between", flexWrap: "wrap", gap: 10 }}>
        <div>
          <strong style={{ fontSize: 14 }}>{tr(props.locale, "pubStudioTitle")}</strong>
          <div className="muted" style={{ fontSize: 12 }}>
            Hybrid Lightbox warm-paper surface for keys, TaxPub JATS XML, Word .docx, LaTeX, IUCN AES-256-GCM redaction, and zero-compute Reader Mode.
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
          </select>
          <input
            className="input-ctrl"
            type="password"
            aria-label="IUCN AES-256-GCM Vault Passphrase"
            style={{ width: 170 }}
            value={vaultPass}
            onChange={(e) => setVaultPass(e.target.value)}
            placeholder="Vault passphrase"
          />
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
            <Archive size={14} /> Package & Verify RO-Crate
          </button>
        </div>
      </section>

      {errMsg && <div className="guardrail-banner err" role="alert">{errMsg}</div>}

      <div style={{ display: "flex", gap: 6, flexWrap: "wrap" }}>
        {[
          ["key", "Dichotomous Key & Exports"],
          ["specimens", "ICN Specimens Examined (!)"],
          ["methods", "Dynamic Methods & BibTeX"],
          ["iucn", "IUCN EOO/AOO & Vault"],
          ["reader", tr(props.locale, "readerMode")],
        ].map(([id, label]) => (
          <button
            key={id}
            type="button"
            className={`chip ${activeTab === id ? "active" : ""}`}
            data-testid={`pub-tab-${id}`}
            onClick={() => setActiveTab(id as typeof activeTab)}
          >
            {label}
          </button>
        ))}
      </div>

      <article className="reading-sheet" data-testid="hybrid-reading-sheet" style={{ minHeight: 420 }}>
        {activeTab === "key" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>
              Empirical Dichotomous Key ({keyStyle.toUpperCase()}) & Multi-Format Exports
            </h2>
            {monoRes ? (
              <>
                <pre data-testid="rendered-key-output" style={{ whiteSpace: "pre-wrap", fontFamily: "var(--font-serif)", fontSize: 14 }}>
                  {String(monoRes.key_markdown || "")}
                </pre>
                <div style={{ marginTop: 14, display: "flex", gap: 8, flexWrap: "wrap", fontSize: 12 }}>
                  <span><FileText size={13} /> TaxPub XML: <code>{String(monoRes.taxpub_xml_path)}</code></span>
                  <span>Word .docx: <code>{String(monoRes.docx_path)}</code></span>
                  <span>LaTeX: <code>{String(monoRes.latex_path)}</code></span>
                  <span>Lucid JSON: <code>{String(monoRes.lucid_json_path)}</code></span>
                </div>
              </>
            ) : (
              <p>Click <strong>Generate Monograph & IUCN</strong> above to compile keys, DELTA/Lucid bundles, TaxPub JATS XML, LaTeX, and Word .docx from the active cohort.</p>
            )}
          </div>
        )}

        {activeTab === "specimens" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>ICN Specimens Examined</h2>
            <p style={{ fontSize: 12, color: "var(--reading-muted)" }}>
              Vouchers approved on the Specimen Bench receive an automatic ICN exclamation mark (<code>!</code>) next to their herbarium code.
            </p>
            <div data-testid="specimens-examined-output" style={{ fontFamily: "var(--font-serif)", fontSize: 14, whiteSpace: "pre-wrap" }}>
              {String(monoRes?.specimens_examined || "Generate monograph to format hierarchical ICN Specimens Examined.")}
            </div>
          </div>
        )}

        {activeTab === "methods" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>Dynamic Materials, Methods & BibTeX</h2>
            <pre style={{ whiteSpace: "pre-wrap" }}>{methodsBlock.methods_markdown || "Click Generate Monograph & IUCN to synthesize Methods tailored to active Composer stages."}</pre>
            {methodsBlock.bibtex && (
              <>
                <h3>Auto-Generated BibTeX</h3>
                <pre style={{ whiteSpace: "pre-wrap" }}>{methodsBlock.bibtex}</pre>
              </>
            )}
          </div>
        )}

        {activeTab === "iucn" && (
          <div>
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>
              <Lock size={16} style={{ verticalAlign: "middle", marginRight: 6 }} />
              IUCN Criterion B (EOO / AOO) & AES-256-GCM Locality Protection
            </h2>
            {Object.keys(iucnMap).length > 0 ? (
              <table className="data-table" style={{ color: "var(--reading-text)" }}>
                <thead>
                  <tr>
                    <th>Taxon</th>
                    <th>EOO (km²)</th>
                    <th>AOO (km²)</th>
                    <th>IUCN Category</th>
                    <th>NatureServe</th>
                    <th>Public Redaction</th>
                  </tr>
                </thead>
                <tbody>
                  {Object.entries(iucnMap).map(([tx, info]) => (
                    <tr key={tx}>
                      <td className="taxon-serif">{tx}</td>
                      <td className="mono-num">{String(info.eoo_km2)}</td>
                      <td className="mono-num">{String(info.aoo_km2)}</td>
                      <td className="mono-num"><strong>{String(info.iucn_preliminary_category)}</strong></td>
                      <td className="mono-num">{String(info.natureserve_g_rank_est)}</td>
                      <td className="mono-num">
                        {info.requires_locality_redaction ? "0.1 deg Fuzzed + AES-256-GCM Vault" : "Unredacted"}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            ) : (
              <p>Click <strong>Generate Monograph & IUCN</strong> to compute Criterion B metrics and encrypt sensitive localities.</p>
            )}
          </div>
        )}

        {activeTab === "reader" && (
          <div data-testid="rocrate-reader-pane">
            <h2 style={{ marginTop: 0, fontFamily: "var(--font-serif)" }}>
              <ShieldCheck size={17} style={{ verticalAlign: "middle", marginRight: 6 }} />
              Zero-Compute Reviewer Reader Mode (.plantmatics RO-Crate 1.1)
            </h2>
            {readerRes ? (
              <div style={{ display: "grid", gap: 10 }}>
                <div style={{ display: "flex", alignItems: "center", gap: 8, fontWeight: 700, color: readerRes.valid ? "#1B7A52" : "#B54708" }}>
                  <CheckCircle2 size={18} />
                  <span data-testid="rocrate-valid-status">
                    {readerRes.valid ? "RO-Crate 1.1 SHA-256 Integrity Verified" : "Integrity Check Failed"}
                  </span>
                </div>
                <div className="mono-num">Archive: {bundlePath}</div>
                <div className="mono-num">
                  Study: {String(readerRes.study_title)} • Verified Files: {String(readerRes.verified_files)} • Public Reviewer Mode: {String(readerRes.public_reviewer_mode)}
                </div>
                <div className="mono-num">
                  Conservation-Redacted Taxa: {((readerRes.redacted_taxa as string[]) || []).join(", ") || "None"}
                </div>
              </div>
            ) : (
              <p>Click <strong>Package & Verify RO-Crate</strong> to assemble a Zenodo/Dryad-ready `.plantmatics` archive and verify its SHA-256 checksums without re-running compute.</p>
            )}
          </div>
        )}
      </article>
    </div>
  );
}
