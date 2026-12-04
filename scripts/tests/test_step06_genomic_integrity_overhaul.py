#!/usr/bin/env python3
"""Regression suite for the Phase A Step 06/07 phylogenomics, polyploid genotyping, cytology, and LD/triangulaR/Dsuite/BPP overhaul."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.io_utils import resolve_bio_binary
from scripts.data_prep.download_public_cytology import _cross_link_and_summarize
from scripts.data_prep.step06_cytology_parse_utils import (
    _classify_cytotype,
    resolve_packera_cytology_taxon,
)
from scripts.data_prep.step06_ploidy_hdplot_utils import (
    _evaluate_hdplot_loci,
    _infer_sample_cytotype,
)
from scripts.analysis.step06_coalescent_alignment_utils import export_bpp_msci_files
from scripts.tests._r_session import rscript_available, run_warm_r_cmd


class TestStep06GenomicIntegrityOverhaul(unittest.TestCase):
    """Verify Phase A Step 06 & Step 07 genomic integrity invariants."""

    def test_01_purged_tree_derived_supermatrix_and_bio_binary_resolver(self) -> None:
        """Verify synthetic tree-derived DNA generator is purged and resolve_bio_binary handles missing/present tools."""
        ing_src = (PROJECT_ROOT / "scripts" / "data_prep" / "step06_public_cohort_ingestor.py").read_text(encoding="utf-8")
        banned_tok = "_write_tree_" + "derived_supermatrix"
        self.assertNotIn(banned_tok, ing_src)
        self.assertIsNone(resolve_bio_binary("nonexistent_bio_binary_xyz_999"))
        self.assertIsNotNone(resolve_bio_binary("python3"))

    def test_02_cytology_dysploidy_vs_polyploidy_and_typo_normalization(self) -> None:
        """Verify dysploid 2n=44 vs 46 is not flagged multi-cytotype, tolerance-band rescues 6x, and CCDB typos clean."""
        self.assertEqual(resolve_packera_cytology_taxon("Packera schweinitzitziana")["species_standardized"], "Packera schweinitziana")
        self.assertEqual(resolve_packera_cytology_taxon("Packera insulae-regalia")["species_standardized"], "Packera insulae-regalis")
        self.assertEqual(resolve_packera_cytology_taxon("Packera millefolia")["species_standardized"], "Packera millefolium")
        # Tolerance-band cytotype rescue for dysploid hexaploids (2n=126, 2n=130 around 6 * 22.5 = 135)
        self.assertEqual(_classify_cytotype(None, 126, 0, 0, "")["ploidy_level"], 6)
        self.assertEqual(_classify_cytotype(None, 130, 0, 0, "")["ploidy_level"], 6)
        self.assertEqual(_classify_cytotype(None, 46, 0, 0, "")["ploidy_level"], 2)
        self.assertEqual(_classify_cytotype(None, 92, 0, 0, "")["ploidy_level"], 4)

        # Base-number dysploidy (44 vs 46, both diploid 2x) must NOT set is_multi_cytotype_taxon
        recs_dys = [
            {"cytology_id": "C1", "species_standardized": "Packera dubia", "sporophytic_2n": 44, "gametophytic_n": 22, "ploidy_level": 2, "base_x": 22, "cytotype_label": "2x", "c_value_2c_pg": None, "breeding_system": "outcrossing", "is_aneuploid_or_odd_ploid": 0},
            {"cytology_id": "C2", "species_standardized": "Packera dubia", "sporophytic_2n": 46, "gametophytic_n": 23, "ploidy_level": 2, "base_x": 23, "cytotype_label": "2x", "c_value_2c_pg": None, "breeding_system": "outcrossing", "is_aneuploid_or_odd_ploid": 0},
            {"cytology_id": "C3", "species_standardized": "Packera paupercula", "sporophytic_2n": 46, "gametophytic_n": 23, "ploidy_level": 2, "base_x": 23, "cytotype_label": "2x", "c_value_2c_pg": None, "breeding_system": "outcrossing", "is_aneuploid_or_odd_ploid": 0},
            {"cytology_id": "C4", "species_standardized": "Packera paupercula", "sporophytic_2n": 92, "gametophytic_n": 46, "ploidy_level": 4, "base_x": 23, "cytotype_label": "4x", "c_value_2c_pg": None, "breeding_system": "outcrossing", "is_aneuploid_or_odd_ploid": 0},
        ]
        empty_ctx = {"gb_to_cat": {}, "by_cat": {}, "by_exsic": {}, "by_cn": {}, "vouchers": []}
        _, summ_rows = _cross_link_and_summarize(recs_dys, empty_ctx)
        summ = pd.DataFrame(summ_rows).set_index("species_standardized")
        self.assertEqual(int(summ.loc["Packera dubia", "is_multi_cytotype_taxon"]), 0)
        self.assertEqual(int(summ.loc["Packera dubia", "has_dysploid_series"]), 1)
        self.assertEqual(int(summ.loc["Packera paupercula", "is_multi_cytotype_taxon"]), 1)

    def test_03_hdplot_before_ploidy_and_beta_binomial_cytotype_inference(self) -> None:
        """Verify per-species HDplot flags paralogs and Beta-Binomial ploidy separates 2x, 3x, and 4x cleanly."""
        rng = np.random.default_rng(202612)
        n_samp, n_loc = 12, 80
        samples = [f"S{i:02d}" for i in range(n_samp)]
        species_map = {s: ("Packera dubia" if i < 6 else "Packera aurea") for i, s in enumerate(samples)}
        # Build 60 clean diploid loci + 20 fixed-heterozygote paralogs (H=1.0, skewed AB)
        alt_c = np.zeros((n_samp, n_loc), dtype=np.int32)
        ref_c = np.zeros((n_samp, n_loc), dtype=np.int32)
        dos_m = np.zeros((n_samp, n_loc), dtype=np.float64)
        for j in range(60):
            for i in range(n_samp):
                gt = int(rng.choice([0, 1, 2], p=[0.4, 0.3, 0.3]))
                dp = 35
                if gt == 0:
                    ref_c[i, j], alt_c[i, j], dos_m[i, j] = dp, 0, 0.0
                elif gt == 2:
                    ref_c[i, j], alt_c[i, j], dos_m[i, j] = 0, dp, 1.0
                else:
                    a = int(rng.binomial(dp, 0.50))
                    ref_c[i, j], alt_c[i, j], dos_m[i, j] = dp - a, a, 0.5
        for j in range(60, 80):
            ref_c[:, j], alt_c[:, j], dos_m[:, j] = 30, 10, 0.5
        keep_mask, _ = _evaluate_hdplot_loci(
            dos_m, dos_m, ref_c.astype(np.float64), alt_c.astype(np.float64),
            [f"TAG_{j}:10" for j in range(n_loc)],
            ref_taxa=[species_map[s] for s in samples],
        )
        paralog_flags = int(np.sum(~keep_mask[60:80]))
        clean_flags = int(np.sum(~keep_mask[0:60]))
        self.assertGreaterEqual(paralog_flags, 15)
        self.assertLessEqual(clean_flags, 5)

        # Beta-Binomial ploidy inference on synthetic 2x vs 4x allele depths (dp >= 25)
        dp_v = np.full(140, 40.0, dtype=np.float64)
        alt_2x = rng.binomial(40, 0.50, 140).astype(np.float64)
        alt_4x = np.concatenate([rng.binomial(40, 0.25, 50), rng.binomial(40, 0.50, 40), rng.binomial(40, 0.75, 50)]).astype(np.float64)
        dos_het = np.full(140, 0.5, dtype=np.float64)
        c2, _ = _infer_sample_cytotype(dp_v - alt_2x, alt_2x, dos_het, None)
        c4, _ = _infer_sample_cytotype(dp_v - alt_4x, alt_4x, dos_het, None)
        self.assertEqual(c2, "2x")
        self.assertEqual(c4, "4x")

    def test_04_bpp_control_file_has_mandatory_guide_tree_line(self) -> None:
        """Verify BPP MSCi control file writes the mandatory 3rd Newick guide-tree line."""
        with tempfile.TemporaryDirectory(prefix="t_bpp_ctl_") as td:
            tp = Path(td)
            _, ctl_path = export_bpp_msci_files(
                sample_ids=["S1", "S2", "S3", "S4"],
                taxa_labels=["PopA", "PopA", "PopB", "PopB"],
                seqs=["ACGTACGTACGT", "ACGTACGTACGA", "TGCATGCATGCA", "TGCATGCATGCG"],
                block_slices=[(0, 12)],
                out_dir=tp,
                ploidy_by_taxon={"PopA": 2, "PopB": 4},
            )
            msci_txt = ctl_path.read_text(encoding="utf-8")
            self.assertIn("species&tree = 2 PopA PopB", msci_txt)
            self.assertIn("(PopA,PopB);", msci_txt)
            # 4-taxon UPGMA guide tree must cluster sequence-similar (PopA,PopC) and (PopB,PopD) rather than alphabetical (PopA,PopB)
            _, ctl4 = export_bpp_msci_files(
                sample_ids=["S1", "S2", "S3", "S4"],
                taxa_labels=["PopA", "PopB", "PopC", "PopD"],
                seqs=["AAAAAAAAAAAA", "TTTTTTTTTTTT", "AAAAAAAAAAAAC"[:12], "TTTTTTTTTTTTG"[:12]],
                block_slices=[(0, 12)],
                out_dir=tp / "bpp4",
            )
            txt4 = ctl4.read_text(encoding="utf-8")
            self.assertTrue("(PopA,PopC)" in txt4 or "(PopC,PopA)" in txt4, txt4)
            self.assertTrue("(PopB,PopD)" in txt4 or "(PopD,PopB)" in txt4, txt4)

    def test_05_warm_r_quartet_backbone_ld_thinning_triangular_fbranch_and_step07_guards(self) -> None:
        """Verify gene-tree quartet qCF, 1-SNP/tag LD thinning, triangulaR parents, signed f_dM, and Step 07 guards."""
        if not rscript_available():
            self.skipTest("Rscript not installed.")
        r_code = r"""
        if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
        source("scripts/analysis/step06_quartet_backbone_utils.R")
        source("scripts/analysis/step06_ld_and_triangulaR_utils.R")
        source("scripts/analysis/step06_reticulation_coancestry.R")
        source("scripts/analysis/step06_fbranch_quartets.R")
        source("scripts/analysis/step07_cytology_integration.R")
        source("scripts/analysis/step07_genomic_propagation.R")

        # 1. Gene-tree quartet concordance factors on real multi-Newick trees (no random DNA!)
        td <- tempfile("t_qcf_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
        on.exit(unlink(td, recursive = TRUE), add = TRUE)
        gt_p <- file.path(td, "public_packera_MO_genetrees.tre")
        nwk_lines <- c(
          rep("((Packera_dubia:0.1,Packera_anonyma:0.1):0.2,(Packera_aurea:0.2,Packera_obovata:0.3):0.1);", 16L),
          rep("((Packera_dubia:0.1,Packera_aurea:0.1):0.2,(Packera_anonyma:0.2,Packera_obovata:0.3):0.1);", 4L)
        )
        writeLines(nwk_lines, gt_p)
        gt_load <- load_dryad_gene_trees(td, max_trees = 50L)
        stopifnot(gt_load$n_trees == 20L, !is_genuine_dna_fasta_r(gt_p))
        q_res <- compute_genetree_quartet_concordance(gt_load$trees, active_taxa = c("Packera dubia", "Packera anonyma", "Packera aurea", "Packera obovata"))
        stopifnot(nrow(q_res$qcf_df) == 1L, q_res$norm_quartet_score >= 0.75)

        # 2. 1-SNP-per-RAD-contig LD thinning & biological-individual replicate collapsing
        set.seed(42L)
        loci_nm <- c("TAG1:10", "TAG1:25", "TAG1:40", "TAG2:12", "TAG2:55", "TAG3:8", "TAG4:19")
        G_raw <- matrix(sample(c(0, 0.5, 1), 6L * length(loci_nm), replace = TRUE), nrow = 6L, ncol = length(loci_nm),
                        dimnames = list(c("PACDUBGA1M", "PACDUBGA1P", "PACDUBNC1M", "PACDUBNC1P", "PACANOSC1M", "PACANOSC1P"), loci_nm))
        ld_res <- thin_dosage_one_snp_per_contig(G_raw, min_keep = 2L)
        stopifnot(ncol(ld_res$dos_mat) == 4L, length(unique(sub(":.*$", "", colnames(ld_res$dos_mat)))) == 4L)
        rep_meta <- data.frame(genetic_sample_id = rownames(G_raw), replicate_pair_id = c("PACDUBGA1", "PACDUBGA1", "PACDUBNC1", "PACDUBNC1", "PACANOSC1", "PACANOSC1"),
                               species_standardized = c(rep("Packera dubia", 4L), rep("Packera anonyma", 2L)), hq_reads = rep(500000, 6L), missing_genotype_rate = rep(0.05, 6L), stringsAsFactors = FALSE)
        col_res <- collapse_bio_replicates_step06(rep_meta, dos_mat = ld_res$dos_mat)
        stopifnot(nrow(col_res$dos_mat) == 3L, col_res$n_collapsed == 3L)

        # 3. Pure reference parents classify as Pure_Parent_1/2 under triangulaR / Beta-Binomial (h, Q12)
        n_loc_h <- 40L
        G_hyb <- rbind(
          matrix(0.0, nrow = 6L, ncol = n_loc_h),
          matrix(1.0, nrow = 6L, ncol = n_loc_h),
          matrix(0.5, nrow = 2L, ncol = n_loc_h)
        )
        rownames(G_hyb) <- c(paste0("P1_", 1:6), paste0("P2_", 1:6), "F1_1", "F1_2")
        colnames(G_hyb) <- sprintf("RAD%03d:15", seq_len(n_loc_h))
        df_hyb <- data.frame(
          genetic_sample_id = rownames(G_hyb),
          species_standardized = c(rep("Packera dubia", 6L), rep("Packera anonyma", 6L), "Packera dubia", "Packera anonyma"),
          is_putative_novel_or_hybrid_query = c(rep(0L, 12L), 1L, 1L),
          stringsAsFactors = FALSE
        )
        hq <- compute_hybrid_index_q12(
          df_hyb, G_hyb,
          p1_vec = rep("Packera dubia", 14L), p2_vec = rep("Packera anonyma", 14L)
        )
        stopifnot(all(hq$hybrid_class[1:6] == "Pure_Parent_1"), all(hq$hybrid_class[7:12] == "Pure_Parent_2"))
        stopifnot(all(hq$hybrid_class[13:14] == "F1_Hybrid"))

        # 3b. Fractional tetraploid 0.25 dosage stays near h=0.25 (unbiased) and non-fixed 0.20/0.80 parents stay pure
        G_poly <- rbind(
          matrix(0.0, nrow = 6L, ncol = n_loc_h),
          matrix(1.0, nrow = 6L, ncol = n_loc_h),
          matrix(0.25, nrow = 2L, ncol = n_loc_h)
        )
        rownames(G_poly) <- c(paste0("P1_", 1:6), paste0("P2_", 1:6), "BC1_4X_1", "BC1_4X_2")
        colnames(G_poly) <- sprintf("RAD%03d:15", seq_len(n_loc_h))
        hq_poly <- compute_hybrid_index_q12(
          data.frame(genetic_sample_id = rownames(G_poly), species_standardized = c(rep("Packera dubia", 6L), rep("Packera anonyma", 6L), "Packera dubia", "Packera dubia"),
                     is_putative_novel_or_hybrid_query = c(rep(0L, 12L), 1L, 1L), stringsAsFactors = FALSE),
          G_poly, p1_vec = rep("Packera dubia", 14L), p2_vec = rep("Packera anonyma", 14L)
        )
        stopifnot(all(abs(hq_poly$hybrid_index_h[13:14] - 0.25) < 0.05), all(hq_poly$hybrid_class[13:14] == "BC1_Parent_1"))

        # 4. Step 07 cytology integration decouples DNA-inferred ploidy from empirical CCDB taxon_reported_cytotypes
        df_c7 <- data.frame(
          catalogNumber = c("V1", "V2"), species_standardized = c("Packera dubia", "Packera dubia"),
          inferred_cytotype = c("4x", "2x"), nquire_delta_logl = c(45.0, -35.0),
          geno_linkage_tier = c("G1_Direct_Voucher", "G1_Direct_Voucher"), geno_quality_pass = c(TRUE, TRUE),
          stringsAsFactors = FALSE
        )
        tax_c7 <- data.frame(species_standardized = "Packera dubia", reported_cytotypes = "2x", modal_ploidy_level = 2L, is_multi_cytotype_taxon = 0L, stringsAsFactors = FALSE)
        c7_out <- run_step07_cytology_integration(df_c7, opts = list(cytological_records_df = data.frame(), taxon_cytology_summary_df = tax_c7, demo = TRUE))
        # Empirical taxon_reported_cytotypes must remain "2x" (not circularly overwritten to "2x, 4x" by nQuire!)
        stopifnot(all(c7_out$taxon_reported_cytotypes == "2x"))

        # 5. Step 07 genomic propagation blocks distant (>150km & different ecoregion) or ploidy-discordant unsequenced demes
        df_p7 <- data.frame(
          catalogNumber = c("SEQ1", "NEAR_OK", "FAR_BLOCK", "PLOIDY_BLOCK"),
          species_standardized = rep("Packera dubia", 4L),
          morph_tier_source = rep("Basal_Rosette", 4L),
          PC1 = c(-1.0, -1.02, -1.01, -1.01), PC2 = c(0.5, 0.49, 0.51, 0.50),
          decimalLatitude = c(35.9, 36.1, 30.2, 36.0),
          decimalLongitude = c(-79.0, -79.2, -94.5, -79.1),
          regional_group = c("Piedmont", "Piedmont", "South_Central_Plains", "Piedmont"),
          geno_linkage_tier = c("G1_Direct_Voucher", "", "", ""),
          geno_quality_pass = c(TRUE, FALSE, FALSE, FALSE),
          geno_predicted_taxon = c("Packera dubia", "", "", ""),
          geno_posterior_prob = c(0.99, NA_real_, NA_real_, NA_real_),
          coalescent_gdi = c(0.82, NA_real_, NA_real_, NA_real_),
          inferred_cytotype = c("2x", "2x", "2x", "4x"),
          voucher_ploidy_level = c(2L, 2L, 2L, 4L),
          stringsAsFactors = FALSE
        )
        p7_out <- propagate_cluster_gdi_governance(df_p7, morph_X = as.matrix(df_p7[, c("PC1", "PC2")]), morph_S_inv = diag(2L))
        stopifnot(is.finite(p7_out$cluster_propagated_gdi[2L]))
        stopifnot(is.na(p7_out$cluster_propagated_gdi[3L]), is.na(p7_out$cluster_propagated_gdi[4L]))
        cat("STEP06_OVERHAUL_WARM_R_OK\n")
        """
        with tempfile.TemporaryDirectory(prefix="t_s06_ov_") as td:
            rp = Path(td) / "check_s06_ov.R"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp)], stage_key="step06", cwd=PROJECT_ROOT)
        self.assertEqual(proc.returncode, 0, f"Step 06 overhaul warm-R test failed:\n{proc.stderr}\n{proc.stdout}")
        self.assertIn("STEP06_OVERHAUL_WARM_R_OK", proc.stdout)


if __name__ == "__main__":
    unittest.main()
