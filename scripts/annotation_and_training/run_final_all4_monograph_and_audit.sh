#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="/home/brandon/Plantmatics"
cd "${PROJECT_ROOT}"
PY="${PROJECT_ROOT}/.venv/bin/python"

echo "=================================================================="
echo "[$(date '+%F %T')] FINAL STAGE 1/3: Full Eastern NA Genus Monograph Refresh (All 4 Custom CV Models)"
echo "=================================================================="
bash resolve_eastern_na_packera.sh --skip-harvest -j 48

echo "=================================================================="
echo "[$(date '+%F %T')] FINAL STAGE 2/3: Post-Monograph Full Trait Validity Audit"
echo "=================================================================="
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "${PY}" -u scripts/vision/audit_morphological_traits.py \
  --skip-gate3 \
  --output-dir outputs/trait_validity_audit_all4models \
  -j 24

echo "=================================================================="
echo "[$(date '+%F %T')] FINAL STAGE 3/3: 3-Way Scorecard & Monograph Master Synthesis Diff"
echo "=================================================================="
"${PY}" -u - <<'PY'
from pathlib import Path
import pandas as pd

old_p = Path("outputs/trait_validity_audit/morphological_trait_scorecard.csv")
mid_p = Path("outputs/trait_validity_audit_r5_stemfield/morphological_trait_scorecard.csv")
new_p = Path("outputs/trait_validity_audit_all4models/morphological_trait_scorecard.csv")
if old_p.is_file() and new_p.is_file():
    o = pd.read_csv(old_p).set_index("trait_name")
    m = pd.read_csv(mid_p).set_index("trait_name") if mid_p.is_file() else pd.DataFrame()
    n = pd.read_csv(new_p).set_index("trait_name")
    focus = [
        "plant_height_cm", "scape_to_basal_leaf_ratio",
        "vest_wool_whiteness_idx", "vest_white_wool_frac", "abaxial_cie_l_sheet_delta", "axil_wool_gabor_aniso",
        "stolon_bridge_score", "root_spread_ar", "root_branching_density",
        "capitula_count", "log1p_capitulum_count", "corymb_head_count_est",
        "corymb_span_mm", "corymb_peduncle_spacing_mm",
        "cauline_blade_length_mm", "cauline_solidity_med", "cauline_dissection_index_med", "cauline_aspect_ratio_med",
    ]
    lines = ["=== BASELINE vs R5+STEMFIELD vs ALL-4-MODELS TRAIT VALIDITY SCORECARD ==="]
    lines.append(f"{'Trait':28s} | {'BaseKW':>6s} -> {'All4KW':>6s} | {'BaseSN':>6s} -> {'All4SN':>6s} | {'BaseFNAr':>8s} -> {'All4FNAr':>8s} | {'BaseVerdict':20s} -> {'All4Verdict'}")
    lines.append("-" * 136)
    for t in focus:
        if t not in n.index:
            continue
        nrw = n.loc[t]
        orw = o.loc[t] if t in o.index else {}
        def _f(row, k):
            try:
                return float(row[k])
            except Exception:
                return float("nan")
        lines.append(
            f"{t:28s} | {_f(orw, 'kw_eta2_15sp'):6.3f} -> {_f(nrw, 'kw_eta2_15sp'):6.3f} | "
            f"{_f(orw, 'signal_to_tech_ratio'):6.2f} -> {_f(nrw, 'signal_to_tech_ratio'):6.2f} | "
            f"{_f(orw, 'fna_rank_biserial_r'):+8.3f} -> {_f(nrw, 'fna_rank_biserial_r'):+8.3f} | "
            f"{str(orw.get('audit_verdict', 'NEW'))[:20]:20s} -> {str(nrw['audit_verdict'])}"
        )
    txt = "\n".join(lines) + "\n"
    Path("outputs/trait_validity_audit_all4models/before_vs_after_all4_diff.txt").write_text(txt, encoding="utf-8")
    print(txt)

# Compare Eastern NA Master Synthesis across baseline -> intermediate -> final
runs = [
    ("baseline", Path("runs/eastern_na_20261207_151054/04_monograph_synthesis/Eastern_NA_Packera_Master_Synthesis.csv")),
    ("p1_p2", Path("runs/eastern_na_20261208_033038/04_monograph_synthesis/Eastern_NA_Packera_Master_Synthesis.csv")),
    ("all4", Path("runs/latest_eastern_na/04_monograph_synthesis/Eastern_NA_Packera_Master_Synthesis.csv")),
]
for lbl, p in runs:
    if p.is_file():
        df_s = pd.read_csv(p)
        cols = [c for c in ("focal_taxon", "morph_cv_acc", "morph_oof_acc", "verdict", "primary_recommendation", "n_cryptic_lineages") if c in df_s.columns]
        print(f"\n--- Master Synthesis ({lbl}: {p.resolve().parents[1].name}, rows={len(df_s)}) ---")
        print(df_s[cols].to_string(index=False) if cols else df_s.iloc[:, :6].to_string(index=False))
PY

echo "=================================================================="
echo "[$(date '+%F %T')] ALL-4-MODELS MONOGRAPH & FINAL AUDIT COMPLETE!"
echo "=================================================================="
