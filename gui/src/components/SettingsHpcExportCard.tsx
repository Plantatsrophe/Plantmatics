import { useState } from "react";
import { CheckCircle2, FileCode2, Server } from "lucide-react";
import { studyIntakeHpcApi, type HpcExportResponse } from "../api/studyIntakeHpcApi";
import { tr } from "../i18n/translations";
import type { LocaleCode } from "../types/plantmatics";

interface SettingsHpcExportCardProps {
  locale?: LocaleCode;
  activeGenus?: string;
  activeBauplanId?: string;
  activeEvoMode?: string;
  modalities?: string[];
  onToast: (msg: string) => void;
}

export function SettingsHpcExportCard(props: SettingsHpcExportCardProps) {
  const loc: LocaleCode = props.locale || "en";
  const [scheduler, setScheduler] = useState<"both" | "slurm" | "pbs">("both");
  const [cpus, setCpus] = useState(16);
  const [memGb, setMemGb] = useState(64);
  const [gpus, setGpus] = useState(1);
  const [walltime, setWalltime] = useState("12:00:00");
  const [partition, setPartition] = useState("general");
  const [queue, setQueue] = useState("batch");
  const [account, setAccount] = useState("");
  const [busy, setBusy] = useState(false);
  const [exported, setExported] = useState<HpcExportResponse | null>(null);

  async function handleExport() {
    setBusy(true);
    try {
      const res = await studyIntakeHpcApi.exportHpcScripts({
        scheduler,
        target_genus: props.activeGenus || "Packera",
        bauplan_id: props.activeBauplanId || "auto",
        evolutionary_mode: props.activeEvoMode || "auto",
        modalities: props.modalities?.length ? props.modalities : ["morphology", "ecology", "genomics", "synthesis"],
        cpus,
        mem_gb: memGb,
        gpus,
        walltime,
        partition,
        queue,
        account,
      });
      setExported(res);
      props.onToast(`Exported ${res.files.length} HPC batch file(s) to ${res.output_dir}.`);
    } catch (err) {
      props.onToast(err instanceof Error ? err.message : "Could not export HPC batch scripts.");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div
      className="panel-card"
      data-testid="hpc-export-card"
      style={{ background: "var(--bg-canvas)", boxShadow: "none", padding: 12, display: "grid", gap: 9 }}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", gap: 8, flexWrap: "wrap" }}>
        <div>
          <strong style={{ fontSize: 12.5, display: "inline-flex", alignItems: "center", gap: 6 }}>
            <Server size={13} color="var(--accent-botanical)" /> {tr(loc, "hpcExporterTitle")}
          </strong>
          <div className="muted" style={{ fontSize: 11 }}>
            {tr(loc, "hpcExporterSub")}
          </div>
        </div>
        <button
          type="button"
          className="btn btn-primary"
          data-testid="export-hpc-scripts-btn"
          disabled={busy}
          onClick={() => void handleExport()}
        >
          <FileCode2 size={13} /> {busy ? "Exporting..." : tr(loc, "hpcExportBtn")}
        </button>
      </div>

      <div className="grid-3" style={{ gap: 8 }}>
        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>Scheduler</span>
          <select
            className="select-ctrl"
            data-testid="hpc-scheduler-select"
            value={scheduler}
            onChange={(e) => setScheduler(e.target.value as "both" | "slurm" | "pbs")}
          >
            <option value="both">SLURM + PBS/Torque</option>
            <option value="slurm">SLURM (.sbatch)</option>
            <option value="pbs">PBS / Torque (.pbs)</option>
          </select>
        </label>

        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>CPUs / Task</span>
          <input
            type="number"
            min={1}
            max={256}
            className="input-ctrl mono-num"
            data-testid="hpc-cpus-input"
            value={cpus}
            onChange={(e) => setCpus(Math.max(1, Number(e.target.value) || 1))}
          />
        </label>

        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>Memory (GB)</span>
          <input
            type="number"
            min={4}
            max={2048}
            className="input-ctrl mono-num"
            data-testid="hpc-mem-input"
            value={memGb}
            onChange={(e) => setMemGb(Math.max(4, Number(e.target.value) || 4))}
          />
        </label>
      </div>

      <div className="grid-3" style={{ gap: 8 }}>
        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>GPUs (0 for CPU)</span>
          <input
            type="number"
            min={0}
            max={8}
            className="input-ctrl mono-num"
            data-testid="hpc-gpus-input"
            value={gpus}
            onChange={(e) => setGpus(Math.max(0, Number(e.target.value) || 0))}
          />
        </label>

        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>Walltime (HH:MM:SS)</span>
          <input
            className="input-ctrl mono-num"
            data-testid="hpc-walltime-input"
            value={walltime}
            onChange={(e) => setWalltime(e.target.value)}
          />
        </label>

        <label style={{ display: "grid", gap: 3 }}>
          <span className="muted" style={{ fontSize: 11 }}>Partition / Queue</span>
          <input
            className="input-ctrl"
            data-testid="hpc-partition-input"
            value={scheduler === "pbs" ? queue : partition}
            onChange={(e) => (scheduler === "pbs" ? setQueue(e.target.value) : setPartition(e.target.value))}
          />
        </label>
      </div>

      <label style={{ display: "grid", gap: 3 }}>
        <span className="muted" style={{ fontSize: 11 }}>Allocation Account (optional)</span>
        <input
          className="input-ctrl"
          placeholder="e.g. botany_lab_gpu"
          value={account}
          onChange={(e) => setAccount(e.target.value)}
        />
      </label>

      {exported && (
        <div className="guardrail-banner ok" data-testid="hpc-export-result" style={{ marginBottom: 0, display: "grid", gap: 6, fontSize: 11.5 }}>
          <div style={{ display: "flex", alignItems: "center", gap: 6 }}>
            <CheckCircle2 size={13} />
            <strong>Exported {exported.files.length} cluster file(s)</strong>
          </div>
          <div className="mono-num" style={{ fontSize: 10.5, wordBreak: "break-all" }}>
            {exported.slurm_path && <div>SLURM: {exported.slurm_path}</div>}
            {exported.pbs_path && <div>PBS: {exported.pbs_path}</div>}
            <div>Manifest: {exported.manifest_path}</div>
          </div>
          {(exported.slurm_preview || exported.pbs_preview) && (
            <pre style={{ margin: 0, padding: 8, borderRadius: 6, background: "rgba(0,0,0,0.18)", fontSize: 10.5, overflowX: "auto", maxHeight: 130 }}>
              {(exported.slurm_preview || exported.pbs_preview).split("\n").slice(0, 14).join("\n")}
            </pre>
          )}
        </div>
      )}
    </div>
  );
}
