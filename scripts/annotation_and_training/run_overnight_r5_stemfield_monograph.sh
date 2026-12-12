#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/home/brandon/Plantmatics"
cd "${PROJECT_ROOT}"
PY="${PROJECT_ROOT}/.venv/bin/python"
LOG_DIR="${PROJECT_ROOT}/data/annotations/packera_stem_pose_models"
mkdir -p "${LOG_DIR}"

echo "=================================================================="
echo "[$(date '+%F %T')] OVERNIGHT STAGE 1/4: GPU Backfill (R5 + StemFieldNet v1 + BaseCls)"
echo "=================================================================="
"${PY}" -u scripts/annotation_and_training/run_gpu_corpus_r5_stemfield_v1.py --batch 8 --io-workers 12 --decode-workers 16

echo "=================================================================="
echo "[$(date '+%F %T')] OVERNIGHT STAGE 2/4: Atomic SQLite Backup & Backfill Sync"
echo "=================================================================="
"${PY}" -u scripts/annotation_and_training/sync_r5_stemfield_v1_to_sqlite.py

echo "=================================================================="
echo "[$(date '+%F %T')] OVERNIGHT STAGE 3/4: Full Eastern NA Genus Monograph Run"
echo "=================================================================="
bash resolve_eastern_na_packera.sh --skip-harvest -j 48

echo "=================================================================="
echo "[$(date '+%F %T')] OVERNIGHT STAGE 4/4: Post-Backfill Trait Validity Audit & Before/After Diff"
echo "=================================================================="
"${PY}" -u scripts/vision/audit_morphological_traits.py \
  --skip-gate3 \
  --output-dir outputs/trait_validity_audit_r5_stemfield \
  -j 24

"${PY}" -u - <<'PY'
from pathlib import Path
import pandas as pd

old_p = Path("outputs/trait_validity_audit/morphological_trait_scorecard.csv")
new_p = Path("outputs/trait_validity_audit_r5_stemfield/morphological_trait_scorecard.csv")
if old_p.is_file() and new_p.is_file():
    o = pd.read_csv(old_p).set_index("trait_name")
    n = pd.read_csv(new_p).set_index("trait_name")
    focus = [
        "plant_height_cm", "scape_to_basal_leaf_ratio",
        "capitula_count", "log1p_capitulum_count", "corymb_head_count_est",
        "corymb_span_mm", "corymb_peduncle_spacing_mm",
        "stolon_bridge_score", "root_branching_density",
        "cauline_blade_length_mm", "cauline_solidity_med", "cauline_dissection_index_med", "cauline_aspect_ratio_med",
    ]
    lines = ["=== BEFORE (Pre-R5/StemFieldNet) vs AFTER (R5 + StemFieldNet v1) TRAIT SCORECARD ==="]
    lines.append(f"{'Trait':28s} | {'OldKW':>6s} -> {'NewKW':>6s} | {'OldSN':>6s} -> {'NewSN':>6s} | {'OldICC':>6s} -> {'NewICC':>6s} | {'OldVerdict':22s} -> {'NewVerdict'}")
    lines.append("-" * 126)
    for t in focus:
        if t in o.index and t in n.index:
            orw, nrw = o.loc[t], n.loc[t]
            lines.append(
                f"{t:28s} | {float(orw['kw_eta2_15sp']):6.3f} -> {float(nrw['kw_eta2_15sp']):6.3f} | "
                f"{float(orw['signal_to_tech_ratio']):6.2f} -> {float(nrw['signal_to_tech_ratio']):6.2f} | "
                f"{float(orw['icc_cross_herbarium']):6.3f} -> {float(nrw['icc_cross_herbarium']):6.3f} | "
                f"{str(orw['audit_verdict']):22s} -> {str(nrw['audit_verdict'])}"
            )
    txt = "\n".join(lines) + "\n"
    Path("outputs/trait_validity_audit_r5_stemfield/before_vs_after_diff.txt").write_text(txt, encoding="utf-8")
    print(txt)
PY

echo "=================================================================="
echo "[$(date '+%F %T')] OVERNIGHT MONOGRAPH PIPELINE COMPLETED SUCCESSFULLY!"
echo "=================================================================="
