import { useCallback, useEffect, useState } from "react";
import { apiClient } from "../api/client";
import type { SandboxVoucher } from "../types/plantmatics";
import type {
  AdaptiveFigurePlan,
  BasePaletteSpec,
  CaptionMethodsBundle,
  EvolutionaryModeSpec,
  JournalSizePreset,
  SynthesisEvaluateResponse,
  SynthesisScenarioPreset,
} from "../types/synthesis";

export function useAdaptiveSynthesis(params: {
  activeGenus: string;
  activeBauplanId: string;
  activeEvoMode: string;
  vouchers: SandboxVoucher[];
  taxa: string[];
  studyExportsDir?: string;
  taxonColorOverrides: Record<string, string>;
  onChangeTaxonColorOverrides: (next: Record<string, string>) => void;
  onSyncCaptionBundle?: (bundle: CaptionMethodsBundle) => void;
  onToast?: (msg: string) => void;
}) {
  const [evolutionaryModes, setEvolutionaryModes] = useState<EvolutionaryModeSpec[]>([]);
  const [journalPresets, setJournalPresets] = useState<JournalSizePreset[]>([]);
  const [basePalettes, setBasePalettes] = useState<BasePaletteSpec[]>([]);
  const [scenarios, setScenarios] = useState<SynthesisScenarioPreset[]>([]);
  const [selectedScenario, setSelectedScenario] = useState<string>("active_session");
  const [selectedEvoMode, setSelectedEvoMode] = useState<string>(params.activeEvoMode || "bifurcating_sexual_msc");
  const [scaleCalibrated, setScaleCalibrated] = useState<boolean>(true);
  const [singleLocusOnly, setSingleLocusOnly] = useState<boolean>(false);

  const [selectedPresetId, setSelectedPresetId] = useState<string>("monograph_full_page");
  const [selectedPaletteId, setSelectedPaletteId] = useState<string>("okabe_ito");
  const [enabledSlots, setEnabledSlots] = useState<string[]>([
    "slot_morph",
    "slot_geo_eco",
    "slot_consensus",
    "slot_molecular_or_key",
  ]);
  const [evalResult, setEvalResult] = useState<SynthesisEvaluateResponse | null>(null);
  const [figurePlan, setFigurePlan] = useState<AdaptiveFigurePlan | null>(null);
  const [captionBundle, setCaptionBundle] = useState<CaptionMethodsBundle | null>(null);
  const [lastExportSummary, setLastExportSummary] = useState<string>("");
  const [busy, setBusy] = useState<boolean>(false);

  const refreshPlan = useCallback(
    async (
      manifestObj: Record<string, unknown> | null,
      opts?: { preset?: string; palette?: string; slots?: string[]; overrides?: Record<string, string> },
    ) => {
      try {
        const res = await apiClient.planAdaptiveFigures({
          manifest: manifestObj,
          target_genus: params.activeGenus,
          bauplan_id: params.activeBauplanId,
          evolutionary_mode: selectedEvoMode,
          enabled_slots: opts?.slots ?? enabledSlots,
          journal_preset: opts?.preset ?? selectedPresetId,
          palette_id: opts?.palette ?? selectedPaletteId,
          taxon_color_overrides: opts?.overrides ?? params.taxonColorOverrides,
          taxa: params.taxa,
          vouchers: params.vouchers,
        });
        setFigurePlan(res.figure_plan);
        setCaptionBundle(res.caption_bundle);
        params.onSyncCaptionBundle?.(res.caption_bundle);
      } catch {
        // non-fatal offline fallback
      }
    },
    [
      params.activeGenus,
      params.activeBauplanId,
      selectedEvoMode,
      enabledSlots,
      selectedPresetId,
      selectedPaletteId,
      params.taxonColorOverrides,
      params.taxa,
      params.vouchers,
      params.onSyncCaptionBundle,
    ],
  );

  const runEvaluate = useCallback(
    async (overrides?: { scenario?: string; evoMode?: string; scale?: boolean | null; singleLocus?: boolean }) => {
      setBusy(true);
      try {
        const effScenario = overrides?.scenario ?? selectedScenario;
        const useScenarioDefaults = overrides?.scenario !== undefined && overrides.scenario !== "active_session";
        const res = await apiClient.evaluateSynthesis({
          target_genus: params.activeGenus,
          bauplan_id: params.activeBauplanId,
          evolutionary_mode: useScenarioDefaults ? "auto" : (overrides?.evoMode ?? selectedEvoMode),
          scenario_id: effScenario,
          vouchers: params.vouchers,
          scale_calibrated_mm: useScenarioDefaults ? null : (overrides?.scale !== undefined ? overrides.scale : scaleCalibrated),
          single_locus_only: useScenarioDefaults ? false : (overrides?.singleLocus ?? singleLocusOnly),
        });
        setEvalResult(res);
        setSelectedEvoMode(res.manifest.evolutionary_mode);
        setScaleCalibrated(Boolean(res.manifest.scale_calibrated_mm));
        setSingleLocusOnly(Boolean(res.manifest.single_locus_cap_active));
        await refreshPlan(res.manifest as unknown as Record<string, unknown>);
      } catch (err) {
        params.onToast?.(`Synthesis evaluation warning: ${err instanceof Error ? err.message : String(err)}`);
      } finally {
        setBusy(false);
      }
    },
    [
      params.activeGenus,
      params.activeBauplanId,
      params.vouchers,
      selectedEvoMode,
      selectedScenario,
      scaleCalibrated,
      singleLocusOnly,
      refreshPlan,
      params.onToast,
    ],
  );

  useEffect(() => {
    let alive = true;
    void (async () => {
      try {
        const cat = await apiClient.getSynthesisManifest({
          target_genus: params.activeGenus,
          bauplan_id: params.activeBauplanId,
          evolutionary_mode: params.activeEvoMode,
        });
        if (!alive) return;
        setEvolutionaryModes(cat.evolutionary_modes);
        setJournalPresets(cat.journal_presets);
        setBasePalettes(cat.base_palettes);
        setScenarios(cat.scenarios);
        const ev = await apiClient.evaluateSynthesis({
          target_genus: params.activeGenus,
          bauplan_id: params.activeBauplanId,
          evolutionary_mode: params.activeEvoMode,
          scenario_id: "active_session",
          vouchers: params.vouchers,
        });
        if (!alive) return;
        setEvalResult(ev);
        setFigurePlan(ev.figure_plan);
        setCaptionBundle(ev.caption_bundle);
        params.onSyncCaptionBundle?.(ev.caption_bundle);
      } catch {
        // tolerate backend boot race
      }
    })();
    return () => {
      alive = false;
    };
  }, [params.activeGenus, params.activeBauplanId, params.activeEvoMode]);

  const handleToggleSlot = (slotId: string) => {
    const next = enabledSlots.includes(slotId)
      ? enabledSlots.filter((s) => s !== slotId)
      : [...enabledSlots, slotId];
    if (!next.length) return;
    setEnabledSlots(next);
    void refreshPlan((evalResult?.manifest as unknown as Record<string, unknown>) || null, { slots: next });
  };

  const handleChangePreset = (id: string) => {
    setSelectedPresetId(id);
    void refreshPlan((evalResult?.manifest as unknown as Record<string, unknown>) || null, { preset: id });
  };

  const handleChangePalette = (id: string) => {
    setSelectedPaletteId(id);
    void refreshPlan((evalResult?.manifest as unknown as Record<string, unknown>) || null, { palette: id });
  };

  const handleChangeTaxonColor = (taxon: string, hex: string) => {
    const next = { ...params.taxonColorOverrides, [taxon]: hex.toUpperCase() };
    params.onChangeTaxonColorOverrides(next);
    void refreshPlan((evalResult?.manifest as unknown as Record<string, unknown>) || null, { overrides: next });
  };

  const handleResetTaxonColors = () => {
    params.onChangeTaxonColorOverrides({});
    void refreshPlan((evalResult?.manifest as unknown as Record<string, unknown>) || null, { overrides: {} });
    params.onToast?.("Reset custom per-taxon colors to base color-blind-safe palette.");
  };

  const handleExportFormat = async (fmt: "png" | "svg" | "tiff") => {
    if (!evalResult || !figurePlan) return;
    setBusy(true);
    try {
      const res = await apiClient.renderAdaptivePlate({
        manifest: evalResult.manifest,
        figure_plan: figurePlan,
        format: fmt,
        output_dir: params.studyExportsDir || "",
        filename_stem: `Figure_Adaptive_${evalResult.manifest.target_genus}`,
        vouchers: params.vouchers,
        entities: evalResult.entities,
        diagnostic_characters: evalResult.diagnostic_characters,
      });
      setLastExportSummary(`Exported ${res.format.toUpperCase()} (${(res.size_bytes / 1024).toFixed(1)} KB)`);
      params.onToast?.(`Exported ${res.format.toUpperCase()} (${res.dpi} DPI) to ${res.output_path}`);
    } catch (err) {
      params.onToast?.(`Export failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  };

  const handleExportPlotData = async () => {
    if (!evalResult || !figurePlan) return;
    setBusy(true);
    try {
      const res = await apiClient.exportPlotDataBundle({
        output_dir: params.studyExportsDir || "",
        filename: `${evalResult.manifest.target_genus.toLowerCase()}_plot_data.zip`,
        vouchers: params.vouchers,
        entities: evalResult.entities,
        diagnostic_characters: evalResult.diagnostic_characters,
        manifest: evalResult.manifest,
        figure_plan: figurePlan,
        caption_bundle: captionBundle,
      });
      setLastExportSummary(`Plot Data ZIP (${res.n_files} files)`);
      params.onToast?.(`Exported tidy plot-data archive (${res.n_files} files) to ${res.bundle_path}`);
    } catch (err) {
      params.onToast?.(`Plot data export failed: ${err instanceof Error ? err.message : String(err)}`);
    } finally {
      setBusy(false);
    }
  };

  return {
    evolutionaryModes,
    journalPresets,
    basePalettes,
    scenarios,
    selectedScenario,
    selectedEvoMode,
    scaleCalibrated,
    singleLocusOnly,
    selectedPresetId,
    selectedPaletteId,
    enabledSlots,
    evalResult,
    figurePlan,
    captionBundle,
    lastExportSummary,
    busy,
    setSelectedScenario: (id: string) => {
      setSelectedScenario(id);
      void runEvaluate({ scenario: id });
    },
    setSelectedEvoMode: (id: string) => {
      setSelectedEvoMode(id);
      void runEvaluate({ evoMode: id });
    },
    setScaleCalibrated: (val: boolean) => {
      setScaleCalibrated(val);
      void runEvaluate({ scale: val });
    },
    setSingleLocusOnly: (val: boolean) => {
      setSingleLocusOnly(val);
      void runEvaluate({ singleLocus: val });
    },
    runEvaluate,
    handleToggleSlot,
    handleChangePreset,
    handleChangePalette,
    handleChangeTaxonColor,
    handleResetTaxonColors,
    handleExportFormat,
    handleExportPlotData,
  };
}
