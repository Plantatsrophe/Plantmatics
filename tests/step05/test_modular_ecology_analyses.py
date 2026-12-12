"""Hermetic tests for 20-analysis spatial locks, selective Step 05 R engines, IUCN EOO/AOO, & adaptive plates."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from plantmatics.ecology.analysis.eco_analysis_dispatcher import compile_ecology_analysis_plan, write_ecology_plan
from plantmatics.ecology.intake.canonical_eco_bundle import build_ecological_bundle
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestModularEcologyAnalyses(unittest.TestCase):
    def test_low_n_sdm_lock_single_taxon_lock_and_prerequisite_resolution(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # Single-taxon, low-N (5 points) CSV with dates
            csv_p = root / "rare_endemic.csv"
            csv_p.write_text(
                "catalogNumber,species_standardized,decimalLatitude,decimalLongitude,eventDate\n"
                "R1,Packera dubia,34.62,-80.52,2024-04-12\nR2,Packera dubia,34.65,-80.48,2024-04-15\n"
                "R3,Packera dubia,34.69,-80.44,2024-04-19\nR4,Packera dubia,34.72,-80.40,2024-04-21\n"
                "R5,Packera dubia,34.75,-80.36,2024-04-25\nR6,Packera dubia,34.79,-80.32,2024-04-27\n"
                "R7,Packera dubia,34.82,-80.28,2024-04-29\n",
                encoding="utf-8",
            )
            bundle = build_ecological_bundle([csv_p], target_genus="Packera")
            plan = compile_ecology_analysis_plan(bundle.profile.to_dict(), preset_id="auto_recommended")
            compat = {c["analysis_id"]: c for c in plan["compatibility"]}

            # IUCN EOO/AOO MUST be applicable; SDM (<10 locs/taxon) & pairwise tests (1 taxon) MUST be locked!
            self.assertTrue(compat["iucn_eoo_aoo_metrics"]["applicable"])
            self.assertFalse(compat["ensemble_sdm_boyce"]["applicable"])
            self.assertIn("10 spatially unique localities", compat["ensemble_sdm_boyce"]["locked_reason"])
            self.assertFalse(compat["climate_shift_paleo_proj"]["applicable"])
            self.assertFalse(compat["schoener_d_nunes_pearson"]["applicable"])
            self.assertIn("Single-taxon", compat["schoener_d_nunes_pearson"]["locked_reason"])
            self.assertFalse(compat["allochronic_isolation_overlap"]["applicable"])

            # Strict rejection raises ValueError on locked analysis
            with self.assertRaises(ValueError):
                compile_ecology_analysis_plan(
                    bundle.profile.to_dict(),
                    selected_analyses=["ensemble_sdm_boyce"],
                    strict_reject_inapplicable=True,
                )

            # Prerequisite auto-resolution: bauplan_rhizosphere_extract auto-adds coord_hygiene_and_thinning
            sel_p = compile_ecology_analysis_plan(
                bundle.profile.to_dict(),
                selected_analyses=["bauplan_rhizosphere_extract", "iucn_eoo_aoo_metrics"],
            )
            self.assertIn("coord_hygiene_and_thinning", sel_p["selected_analyses"])
            self.assertIn("coord_hygiene_and_thinning", sel_p["auto_added_prerequisites"])

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or --fast active")
    def test_selective_step05_r_execution_iucn_soils_allochrony_community_and_plate(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            occ_p = root / "occ.csv"
            occ_rows = ["catalogNumber,species_standardized,decimalLatitude,decimalLongitude,eventDate"]
            for i in range(1, 13):
                occ_rows.append(f"A{i},Taxon alpha,{35.0 + i * 0.08:.3f},{-79.0 - i * 0.07:.3f},2024-04-{10 + i:02d}")
                occ_rows.append(f"B{i},Taxon beta,{36.0 + i * 0.08:.3f},{-81.5 - i * 0.07:.3f},2024-08-{10 + i:02d}")
            occ_p.write_text("\n".join(occ_rows) + "\n", encoding="utf-8")

            soil_p = root / "lab_soil.csv"
            soil_p.write_text(
                "catalogNumber,species_standardized,soil_pH,Ca_ppm,Mg_ppm,substrate\n"
                "A1,Taxon alpha,7.1,320,960,serpentine\nA2,Taxon alpha,7.0,340,920,serpentine\n"
                "A3,Taxon alpha,6.9,310,890,serpentine\nA4,Taxon alpha,7.2,350,980,serpentine\n"
                "B1,Taxon beta,5.0,1450,230,granite\nB2,Taxon beta,5.1,1500,240,granite\n"
                "B3,Taxon beta,4.9,1380,210,granite\nB4,Taxon beta,5.2,1520,250,granite\n",
                encoding="utf-8",
            )
            comm_p = root / "community_plots.csv"
            comm_p.write_text(
                "plot_id,species_standardized,Sp_A1,Sp_A2,Sp_B1,Sp_B2\n"
                "P1,Taxon alpha,50,40,0,0\nP2,Taxon alpha,45,35,0,0\nP3,Taxon alpha,55,30,0,0\n"
                "P4,Taxon beta,0,0,48,42\nP5,Taxon beta,0,0,52,38\nP6,Taxon beta,0,0,46,44\n",
                encoding="utf-8",
            )
            stage_dir = root / "staged"
            bundle = build_ecological_bundle(
                [occ_p, soil_p, comm_p],
                enabled_scenarios=["chelsa_cmip6_ssp585_2070"],
                stage_dir=stage_dir,
            )
            plan = compile_ecology_analysis_plan(
                bundle.profile.to_dict(),
                selected_analyses=[
                    "coord_hygiene_and_thinning",
                    "niche_pca_env_ordination",
                    "schoener_d_nunes_pearson",
                    "edaphic_substrate_contingency",
                    "circular_phenology_all_biome",
                    "allochronic_isolation_overlap",
                    "community_biotic_indval",
                    "iucn_eoo_aoo_metrics",
                    "climate_shift_paleo_proj",
                    "step07_ecology_export_plates",
                ],
            )
            plan_path = write_ecology_plan(plan, stage_dir / "selected_eco_analyses.json")
            rep_dir = root / "reports"
            tbl_dir = root / "tables"
            fig_dir = root / "figures"

            cmd = [
                "Rscript",
                str(PROJECT_ROOT / "plantmatics/ecology/niche_and_sdm/05_multimodal_spatial_rf.R"),
                "--vouchers", str(occ_p),
                "--output-flags", str(tbl_dir / "multimodal_conflict_flags.csv"),
                "--output-summary", str(rep_dir / "multimodal_spatial_rf_summary.csv"),
                "--output-plot", str(fig_dir / "fig05a_ecological_niche_and_rf_importance.png"),
                "--ecology-plan", str(plan_path),
                "--ecology-stage-dir", str(stage_dir),
            ]
            res = run_warm_r_cmd(
                cmd,
                stage_key="step05",
                cwd=PROJECT_ROOT,
                env={"PLANTMATICS_SKIP_FIGURES": "0" if figures_enabled() else "1"},
            )
            self.assertEqual(res.returncode, 0, msg=res.stderr)

            summary_p = rep_dir / "step05_selected_execution_summary.json"
            self.assertTrue(summary_p.is_file())
            summary = json.loads(summary_p.read_text(encoding="utf-8"))
            for aid in ("iucn_eoo_aoo_metrics", "edaphic_substrate_contingency", "allochronic_isolation_overlap", "community_biotic_indval", "climate_shift_paleo_proj"):
                self.assertIn(aid, summary["executed_analyses"])
            # Unselected heavy module MUST remain skipped!
            self.assertIn("potts_mrf_ecotype_discovery", summary["skipped_analyses"])

            # Verify scientific CSV outputs
            self.assertTrue((rep_dir / "iucn_range_geometry_summary.csv").is_file())
            self.assertTrue((rep_dir / "lab_soil_chemistry_summary.csv").is_file())
            self.assertTrue((rep_dir / "allochronic_overlap_summary.csv").is_file())
            self.assertTrue((rep_dir / "community_biotic_indval_summary.csv").is_file())
            self.assertTrue((rep_dir / "climate_shift_summary.csv").is_file())

            # Verify strong allochronic separation (April vs August -> Delta-4 < 0.25)
            allo_txt = (rep_dir / "allochronic_overlap_summary.csv").read_text(encoding="utf-8")
            self.assertIn("Taxon alpha", allo_txt)
            self.assertIn("TRUE", allo_txt)

            if figures_enabled():
                self.assertTrue((fig_dir / "fig05_adaptive_selected_analyses.png").is_file())


if __name__ == "__main__":
    unittest.main()
