"""Hermetic tests for Scale Firewall locks, selective Step 04 R GPA/FAMD/RV/Key Ranking, & adaptive plates."""

from __future__ import annotations

import json
import math
from pathlib import Path
import tempfile
import unittest

from plantmatics.morphometrics.analysis.morph_analysis_dispatcher import compile_morph_analysis_plan, write_morph_plan
from plantmatics.morphometrics.intake.canonical_morph_bundle import build_morphometric_bundle
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestModularMorphometricsAnalyses(unittest.TestCase):
    def test_scale_firewall_single_taxon_and_bauplan_efa_locks(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # Uncalibrated single-taxon continuous-only CSV (no mm suffixes, no landmarks, 1 taxon)
            csv_p = root / "uncalibrated_ratios.csv"
            csv_p.write_text(
                "catalogNumber,species_standardized,aspect_ratio,solidity\n"
                "U1,Pinus taeda,8.2,0.72\nU2,Pinus taeda,8.5,0.74\nU3,Pinus taeda,7.9,0.71\n"
                "U4,Pinus taeda,8.1,0.73\nU5,Pinus taeda,8.6,0.75\nU6,Pinus taeda,8.0,0.70\n"
                "U7,Pinus taeda,8.3,0.72\nU8,Pinus taeda,8.4,0.73\n",
                encoding="utf-8",
            )
            bundle = build_morphometric_bundle([csv_p], target_genus="Pinus", strict_scale_firewall=True)
            plan = compile_morph_analysis_plan(bundle.profile.to_dict(), preset_id="auto_recommended")
            compat = {c["analysis_id"]: c for c in plan["compatibility"]}

            # Scale-free PCA unlocked; Allometry (uncalibrated), GPA (no landmarks), CDA (1 taxon), EFA (conifer) MUST lock!
            self.assertTrue(compat["weighted_morphospace_pca"]["applicable"])
            self.assertFalse(compat["multivariate_allometry_rrpp"]["applicable"])
            self.assertIn("Scale Calibration Firewall", compat["multivariate_allometry_rrpp"]["locked_reason"])
            self.assertFalse(compat["procrustes_gpa_landmarks"]["applicable"])
            self.assertFalse(compat["supervised_oof_cda_osr"]["applicable"])
            self.assertIn("Single-taxon", compat["supervised_oof_cda_osr"]["locked_reason"])
            self.assertFalse(compat["closed_efa_harmonics"]["applicable"])

            with self.assertRaises(ValueError):
                compile_morph_analysis_plan(
                    bundle.profile.to_dict(),
                    selected_analyses=["multivariate_allometry_rrpp"],
                    strict_reject_inapplicable=True,
                )

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or --fast active")
    def test_selective_step04_r_execution_gpa_famd_modularity_key_ranking_and_plate(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            tps_lines = []
            for i in range(1, 7):
                tps_lines.extend(["LM=5", "0 0", f"{12 + i * 0.3:.2f} 18", "7 40", "0 52", "-9 20", f"ID=A{i}", "SCALE=0.05"])
                tps_lines.extend(["LM=5", "0 0", f"{24 + i * 0.3:.2f} 15", "18 28", "0 36", "-22 15", f"ID=B{i}", "SCALE=0.05"])
            tps_p = root / "shapes.tps"
            tps_p.write_text("\n".join(tps_lines) + "\n", encoding="utf-8")

            mix_lines = ["catalogNumber,species_standardized,institutionCode,typeStatus,blade_length_mm,blade_width_mm,pubescence_type,margin_state"]
            for i in range(1, 7):
                mix_lines.append(f"A{i},Taxon alpha,{'NCU' if i <= 3 else 'US'},{'Holotype' if i == 1 else ''},{60 + i * 2:.1f},{24 + i:.1f},tomentose,dentate")
                mix_lines.append(f"B{i},Taxon beta,{'NCU' if i <= 3 else 'US'},{'Holotype' if i == 1 else ''},{38 + i * 2:.1f},{44 + i:.1f},glabrous,entire")
            mix_p = root / "traits.csv"
            mix_p.write_text("\n".join(mix_lines) + "\n", encoding="utf-8")

            ol_paths = []
            for tx_p, rx, ry in (("A", 12.0, 28.0), ("B", 22.0, 18.0)):
                for i in range(1, 4):
                    op = root / f"{tx_p}{i}_outline.csv"
                    pts = ["x,y"] + [
                        f"{(rx + i) * math.cos(2 * math.pi * k / 32):.3f},{(ry + i) * math.sin(2 * math.pi * k / 32) + 2.0 * math.sin(4 * math.pi * k / 32):.3f}"
                        for k in range(32)
                    ]
                    op.write_text("\n".join(pts) + "\n", encoding="utf-8")
                    ol_paths.append(op)

            stage_dir = root / "staged"
            bundle = build_morphometric_bundle(
                [tps_p, mix_p, *ol_paths],
                bauplan_id="vine_liana_twiner",
                symmetry_mode="preserve_asymmetry",
                stage_dir=stage_dir,
            )
            plan = compile_morph_analysis_plan(
                bundle.profile.to_dict(),
                selected_analyses=[
                    "scale_calibration_firewall",
                    "closed_efa_harmonics",
                    "asymmetry_decomposition_audit",
                    "procrustes_gpa_landmarks",
                    "multivariate_allometry_rrpp",
                    "mixed_famd_gower",
                    "multiblock_escofier_mfa",
                    "unsupervised_gmm_icl_lrt",
                    "supervised_oof_cda_osr",
                    "disparity_and_modularity_rv",
                    "diagnostic_character_ranking",
                    "pairwise_permanova_rrpp",
                    "step07_morph_export_plates",
                ],
            )
            plan_path = write_morph_plan(plan, stage_dir / "selected_morph_analyses.json")
            rep_dir = root / "reports"
            tbl_dir = root / "tables"
            fig_dir = root / "figures"

            cmd = [
                "Rscript",
                str(PROJECT_ROOT / "plantmatics/morphometrics/gmm_cda/04_gmm_morphotools.R"),
                "--vouchers", str(mix_p),
                "--output-flags", str(tbl_dir / "morphometric_flags.csv"),
                "--output-report", str(rep_dir / "gmm_bayes_factors_summary.csv"),
                "--allometry-report", str(rep_dir / "allometry_significance_audit.csv"),
                "--output-plot", str(fig_dir / "fig04b_gmm_cda_morphometrics.png"),
                "--morph-plan", str(plan_path),
                "--morph-stage-dir", str(stage_dir),
            ]
            res = run_warm_r_cmd(
                cmd,
                stage_key="step04",
                cwd=PROJECT_ROOT,
                env={"PLANTMATICS_SKIP_FIGURES": "0" if figures_enabled() else "1"},
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)

            summary = json.loads((rep_dir / "step04_selected_execution_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["symmetry_mode"], "preserve_asymmetry")
            for aid in ("procrustes_gpa_landmarks", "mixed_famd_gower", "multiblock_escofier_mfa", "disparity_and_modularity_rv", "diagnostic_character_ranking"):
                self.assertIn(aid, summary["executed_analyses"])
            # Unselected vision module MUST remain skipped!
            self.assertIn("lm3_bauplan_segmentation", summary["skipped_analyses"])
            self.assertGreaterEqual(float(summary["loocv_accuracy"]), 0.90)

            for fn in ("procrustes_gpa_scores.csv", "mixed_famd_gower_scores.csv", "asymmetry_audit.csv", "morph_disparity_summary.csv", "organ_modularity_rv_summary.csv", "diagnostic_character_ranking.csv"):
                self.assertTrue((rep_dir / fn).is_file(), msg=f"Missing {fn}")

            diag_txt = (rep_dir / "diagnostic_character_ranking.csv").read_text(encoding="utf-8")
            self.assertIn("continuous", diag_txt)
            self.assertIn("discrete", diag_txt)

            if figures_enabled():
                self.assertTrue((fig_dir / "fig04_adaptive_selected_analyses.png").is_file())


if __name__ == "__main__":
    unittest.main()
