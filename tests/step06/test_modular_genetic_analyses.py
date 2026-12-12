"""Hermetic tests for 21-analysis compatibility locks, selective R execution, diversity/FST, & barcode delim."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from plantmatics.genomics.analysis.analysis_dispatcher import compile_genomics_analysis_plan, write_genomics_plan
from plantmatics.genomics.intake.canonical_bundle import build_molecular_bundle
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class TestModularGeneticAnalyses(unittest.TestCase):
    def test_compatibility_locks_prerequisite_resolution_and_step07_tier_guardrails(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # Single-locus plastid barcode FASTA ONLY (no read depths, no outgroup, 1 compartment)
            fa_p = root / "plastid_rbcL.fasta"
            fa_p.write_text(
                ">Quercus_alba_1\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAA\n"
                ">Quercus_alba_2\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAA\n"
                ">Quercus_rubra_1\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAA\n"
                ">Quercus_rubra_2\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAA\n",
                encoding="utf-8",
            )
            bundle = build_molecular_bundle([fa_p], target_genus="Quercus")
            plan = compile_genomics_analysis_plan(bundle.profile.to_dict(), preset_id="auto_recommended")
            compat = {c["analysis_id"]: c for c in plan["compatibility"]}

            # Barcode gap MUST be applicable; HDplot, f-branch, cytonuclear, MMRR MUST be locked!
            self.assertTrue(compat["single_locus_barcode_delim"]["applicable"])
            self.assertFalse(compat["hdplot_paralog_filter"]["applicable"])
            self.assertIn("AD", compat["hdplot_paralog_filter"]["locked_reason"])
            self.assertFalse(compat["fbranch_introgression"]["applicable"])
            self.assertFalse(compat["cytonuclear_discordance"]["applicable"])
            self.assertFalse(compat["landscape_mmrr_feems"]["applicable"])
            # Single-locus plastid barcode must stay Tier 3 Advisory (not full Tier 1 nuclear weight)
            self.assertEqual(plan["step07_genomic_tier"], "Tier_3_Public_MultiLocus")
            self.assertFalse(plan["step07_full_weight_eligible"])

            # Strict rejection raises ValueError when requesting a locked module
            with self.assertRaises(ValueError):
                compile_genomics_analysis_plan(
                    bundle.profile.to_dict(),
                    selected_analyses=["hdplot_paralog_filter"],
                    strict_reject_inapplicable=True,
                )

            # Prerequisite auto-resolution: selecting popgen_diversity_fst auto-adds qc_missing_and_maf
            sel_plan = compile_genomics_analysis_plan(
                bundle.profile.to_dict(),
                selected_analyses=["popgen_diversity_fst", "single_locus_barcode_delim"],
            )
            self.assertIn("qc_missing_and_maf", sel_plan["selected_analyses"])
            self.assertIn("qc_missing_and_maf", sel_plan["auto_added_prerequisites"])

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or --fast active")
    def test_selective_r_execution_popgen_fst_barcode_gap_and_adaptive_plate(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # Build clean synthetic 2-taxon + outgroup VCF + plastid FASTA
            samps = ["TaxA_1", "TaxA_2", "TaxA_3", "TaxB_1", "TaxB_2", "TaxB_3"]
            vcf_lines = [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samps),
            ]
            for j in range(1, 25):
                calls = ["0/0:20,0" if i < 3 else "1/1:0,20" for i in range(6)]
                if j % 4 == 0:
                    calls[0] = "0/1:10,10"
                    calls[3] = "0/1:10,10"
                vcf_lines.append(f"c{j}\t{10 * j}\ts{j}\tA\tG\t50\tPASS\t.\tGT:AD\t" + "\t".join(calls))
            vcf_p = root / "test_rad.vcf"
            vcf_p.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")

            fa_p = root / "plastid_rbcL.fasta"
            fa_p.write_text(
                ">TaxA_1\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAA\n"
                ">TaxA_2\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAA\n"
                ">TaxA_3\nATGTCACCACAAACAGAGACTAAAGCAAGTGTTGGATTCAAA\n"
                ">TaxB_1\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAA\n"
                ">TaxB_2\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAA\n"
                ">TaxB_3\nATGTCACCACAAACCGAGACTAAAGCAAGTGTTGGATTCCAA\n",
                encoding="utf-8",
            )
            meta_p = root / "meta.csv"
            meta_p.write_text(
                "genetic_sample_id,species_standardized\n"
                "TaxA_1,Quercus alpha\nTaxA_2,Quercus alpha\nTaxA_3,Quercus alpha\n"
                "TaxB_1,Quercus beta\nTaxB_2,Quercus beta\nTaxB_3,Quercus beta\n",
                encoding="utf-8",
            )

            parsed_dir = root / "parsed"
            out_dir = root / "out_genomics"
            fig_dir = root / "out_figs"
            bundle = build_molecular_bundle([vcf_p, fa_p, meta_p], target_genus="Quercus", stage_dir=parsed_dir)

            # Pick ONLY 4 analyses (skipping Admixture, Coancestry, Hybrid Triangle, MMRR, Evo Modes)
            plan = compile_genomics_analysis_plan(
                bundle.profile.to_dict(),
                selected_analyses=[
                    "distance_pcoa_pam", "popgen_diversity_fst",
                    "single_locus_barcode_delim", "step07_congruence_export",
                ],
            )
            plan_path = write_genomics_plan(plan, root / "selected_analyses.json")

            r_env = {"PLANTMATICS_SKIP_FIGURES": "0"} if figures_enabled() else {"PLANTMATICS_SKIP_FIGURES": "1"}
            cmd = [
                "Rscript",
                str(PROJECT_ROOT / "plantmatics/genomics/phylo/06_genomic_phylogenomics.R"),
                "--parsed-dir", str(parsed_dir),
                "--out-dir", str(out_dir),
                "--output-figures", str(fig_dir),
                "--genomics-plan", str(plan_path),
                "--demo",
            ]
            proc = run_warm_r_cmd(cmd, stage_key="step06", env=r_env)
            self.assertEqual(proc.returncode, 0, f"Selective Step 06 R failed:\n{proc.stdout}\n{proc.stderr}")

            summary_p = out_dir / "step06_selected_execution_summary.json"
            self.assertTrue(summary_p.is_file())
            summary = json.loads(summary_p.read_text(encoding="utf-8"))
            self.assertIn("popgen_diversity_fst", summary["executed_analyses"])
            self.assertIn("single_locus_barcode_delim", summary["executed_analyses"])
            self.assertIn("admixture_k_ibd_gate", summary["skipped_analyses"])

            # Verify Hudson FST, AMOVA, and DNA barcode gap outputs exist and reflect strong divergence
            fst_txt = (out_dir / "pairwise_hudson_fst.csv").read_text(encoding="utf-8")
            self.assertIn("Quercus alpha", fst_txt)
            self.assertTrue((out_dir / "popgen_diversity_summary.csv").is_file())
            self.assertTrue((out_dir / "amova_summary.csv").is_file())
            self.assertTrue((out_dir / "barcode_gap_locus_summary.csv").is_file())
            self.assertTrue((out_dir / "asap_distance_partitions.csv").is_file())
            self.assertFalse((out_dir / "admixture_k_model_selection.csv").exists())

            if figures_enabled():
                self.assertTrue((fig_dir / "fig06_adaptive_selected_analyses.png").is_file())


if __name__ == "__main__":
    unittest.main()
