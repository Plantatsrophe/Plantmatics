#!/usr/bin/env python3
"""
Batched Step 06 Warm-R integration tests (`stage_key="step06"`, `skip_figures=True`) for:
- `06_genomic_phylogenomics.R` empty no-op and populated Phase 2 execution
- Out-of-sample Gower LORO-CV PCoA projection & ParaLoss-1272 weighted allele-sharing distance
- Gene-tree quartet qCF, 1-SNP/contig LD thinning, replicate collapsing, continuous/reticulate SNPs2CF
- 6-class Bayesian AICc hybrid triangle + 4x fractional backcross dosage
- Cross-entropy K=1 vs K=3 selection, Ledoit-Wolf shrinkage, cytonuclear & spatial quarantine
- Nested MMRR (IBD-only, 5-decimal cache, smooth IBE), MLPE GLS, MSR partial RDA 1-vs-4 parity
- `persist_step06_to_sqlite()` schema 20261127 upsert, ploidy sensitivity audit, regen ordination, & cache sync
"""

from __future__ import annotations

import csv
import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db


def _build_synthetic_vcf_text(samples: list[str], locus_specs: list[tuple[str, list[tuple[str, int, int, int]]]]) -> str:
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic Depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for pos, (lid, cells) in enumerate(locus_specs, start=1):
        lines.append(f"contig_{pos}\t{100 + pos}\t{lid}\tA\tG\t99\tPASS\t.\tGT:DP:AD\t" + "\t".join(f"{gt}:{dp}:{r},{a}" for gt, dp, r, a in cells))
    return "\n".join(lines) + "\n"


class TestStep06PhylogenomicsRPipeline(unittest.TestCase):
    """Batched Warm-R verification of Step 06 phylogenomics, model selection, MLPE/MSR, and SQLite persistence."""

    @unittest.skipIf(not rscript_available(), "Rscript unavailable or PLANTMATICS_FAST_AUDIT=1")
    def test_batched_step06_phylogenomics_model_selection_mlpe_msr_and_sqlite(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            empty_geno, pop_geno, parsed_dir, step06_empty_out, step06_out, tables_dir, figs_dir = (
                tmp / "empty_geno", tmp / "pop_geno", tmp / "parsed", tmp / "step06_empty_out", tmp / "step06_out", tmp / "tables", tmp / "figures"
            )
            for d in (empty_geno, pop_geno, parsed_dir, step06_empty_out, step06_out, tables_dir, figs_dir):
                d.mkdir(parents=True, exist_ok=True)
            db_path, eco_db_path = tmp / "packera_batch.sqlite", tmp / "step06_mmrr_eco.sqlite"

            v_rows = [
                ("NCU00445952", "Packera schweinitziana", 35.82, -82.91, "Haywood", "2024-06-15", "Tier_1_Gold", 0),
                ("NCU_SCH_2", "Packera schweinitziana", 35.85, -82.88, "Haywood", "2024-06-18", "Tier_1_Gold", 0),
                ("NCU_DUB_1", "Packera dubia", 35.12, -79.22, "Moore", "2024-04-20", "Tier_1_Gold", 0),
                ("NCU_DUB_2", "Packera dubia", 35.14, -79.19, "Moore", "2024-04-22", "Tier_1_Gold", 0),
                ("NCU_MIL_1", "Packera millefolium", 35.91, -82.11, "Mitchell", "2024-05-20", "Tier_1_Gold", 0),
                ("NCU_MIL_2", "Packera millefolium", 35.93, -82.13, "Mitchell", "2024-05-22", "Tier_1_Gold", 0),
                ("NCU_F1_HYB", "Packera dubia", 35.48, -81.05, "Burke", "2024-05-15", "Tier_2_Silver", 0),
                ("V_OK_1", "Packera dubia", 35.10, -79.10, "Moore", "2024-04-10", "Tier_1_Gold", 0),
                ("V_CENT", "Packera dubia", 35.95, -80.30, "Orange", "2024-04-12", "Tier_1_Gold", 1),
            ]
            conn = open_cloned_test_db(db_path)
            try:
                for cat, sp, lat, lon, cnty, dt, tier, is_c in v_rows:
                    conn.execute("INSERT INTO vouchers (catalogNumber, recordedBy, institutionCode, scientificName, species_standardized, decimalLatitude, decimalLongitude, stateProvince, county, eventDate, determiner_tier, is_centroid_or_inst_coord) VALUES (?, 'Fuller', 'NCU', ?, ?, ?, ?, 'NC', ?, ?, ?, ?);", (cat, sp, sp, lat, lon, cnty, dt, tier, is_c))
                    conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id, rosette_centroid_x) VALUES (?, 0, 100.0);", (cat,))
                for sp_c, r_cy, m2n, mpl in (("Packera dubia", "2x, 4x", 44, 2), ("Packera schweinitziana", "4x", 44, 4)):
                    conn.execute("INSERT OR REPLACE INTO taxon_cytology_summary (species_standardized, reported_cytotypes, modal_sporophytic_2n, modal_ploidy_level) VALUES (?, ?, ?, ?);", (sp_c, r_cy, m2n, mpl))
                conn.commit()
            finally:
                conn.close()

            lats_5 = [35.20123, 35.40234, 36.10345, 36.30456, 37.50567, 37.70678, 38.80789, 39.00891, 40.10912, 40.30135]
            lons_5 = [-83.50456, -83.20567, -81.80678, -81.50789, -80.20891, -79.90912, -78.90123, -78.60234, -77.30345, -77.00456]
            ph_vals = [4.8, 7.6, 5.0, 7.5, 4.9, 7.7, 5.1, 7.4, 4.7, 7.8]
            conn_e = open_cloned_test_db(eco_db_path)
            try:
                conn_e.executemany("INSERT INTO environmental_cache (lat_lon_key, latitude, longitude, fine_soil_ph) VALUES (?, ?, ?, ?);", [(f"{la:.5f}_{lo:.5f}", la, lo, ph) for la, lo, ph in zip(lats_5, lons_5, ph_vals)])
                conn_e.commit()
            finally:
                conn_e.close()

            s_defs = [
                ("NCU00445952", "NCU00445952", "G1_Direct_Voucher", "Packera schweinitziana", 0, 35.82, -82.91, "4x", "Clade_Sch", "ITS_Sch", 0, "SCH"),
                ("PACSCHNCB1M", "NCU_SCH_2", "G1_Direct_Voucher", "Packera schweinitziana", 0, 35.85, -82.88, "4x", "Clade_Sch", "ITS_Sch", 0, "SCH"),
                ("PACSCHNCB1P", "NCU_SCH_2", "G2_Population_Voucher_Proxy", "Packera schweinitziana", 0, 35.85, -82.88, "4x", "Clade_Sch", "ITS_Sch", 0, "SCH"),
                ("PACTOMSCG1M", "NCU_DUB_1", "G1_Direct_Voucher", "Packera dubia", 0, 35.12, -79.22, "2x", "Clade_Dub", "ITS_Dub", 0, "DUB"),
                ("PACTOMVAL2M", "NCU_DUB_2", "G1_Direct_Voucher", "Packera dubia", 0, 35.14, -79.19, "2x", "Clade_Dub", "ITS_Dub", 0, "DUB"),
                ("PACMILVAL1M", "NCU_MIL_1", "G1_Direct_Voucher", "Packera millefolium", 0, 35.91, -82.11, "4x", "Clade_Mil", "ITS_Mil", 0, "MIL"),
                ("PACMILMIT1M", "NCU_MIL_2", "G1_Direct_Voucher", "Packera millefolium", 0, 35.93, -82.13, "4x", "Clade_Mil", "ITS_Mil", 0, "MIL"),
                ("PACF1HYBM", "NCU_F1_HYB", "G1_Direct_Voucher", "Packera dubia", 1, 35.48, -81.05, "2x", "Clade_Sch", "ITS_Dub", 1, "F1_DUB_SCH"),
            ]
            loci = [f"L_{i:02d}" for i in range(30)]
            with open(parsed_dir / "allele_dosage_matrix.tsv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh, delimiter="\t"); wr.writerow(["genetic_sample_id"] + loci)
                for sid, *_, mode in s_defs:
                    wr.writerow([sid] + [f"{(1.0 if li < 10 else 0.0) if mode == 'SCH' else ((1.0 if 10 <= li < 20 else 0.0) if mode == 'DUB' else ((1.0 if li >= 20 else 0.0) if mode == 'MIL' else (0.5 if li < 20 else 0.0))):.4f}" for li in range(30)])
            with open(parsed_dir / "parsed_genomic_samples.csv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["genetic_sample_id", "project_id", "catalogNumber", "linkage_tier", "taxon_code", "taxon_raw", "species_standardized", "population_id", "replicate_pair_id", "replicate_suffix", "is_putative_novel_or_hybrid_query", "decimalLatitude", "decimalLongitude", "hq_reads", "mapped_reads", "pct_mapped", "pct_repetitive", "n_missing_gt", "missing_genotype_rate", "observed_het", "n_called_loci", "geno_quality_pass", "hdplot_retained_loci", "inferred_cytotype", "nquire_delta_logl", "plastid_clade", "its_ribotype", "cytonuclear_discordant"])
                for idx, (sid, cat, tier, sp, is_q, lat, lon, cyt, plast, its_r, cytonuc, _) in enumerate(s_defs, start=1):
                    wr.writerow([sid, sid, cat, tier, sid[3:6], sp, sp, f"POP_{idx:02d}" if not sid.endswith(("M", "P")) else f"POP_{sid[:-1]}", sid[:-1] if sid[-1] in ("M", "P") else sid, sid[-1] if sid[-1] in ("M", "P") else "", str(is_q), str(lat), str(lon), "450000", "410000", "91.1", "3.2", "0", "0.00", "0.22", "30", "1", "30", cyt, "5.2", plast, its_r, str(cytonuc)])
            with open(parsed_dir / "hdplot_locus_diagnostics.tsv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh, delimiter="\t"); wr.writerow(["locus_id", "n_called_ref", "n_hets_ref", "H_obs", "het_ref_reads", "het_alt_reads", "het_total_reads", "D_read_ratio", "hdplot_keep", "filter_reason", "is_paraloss1272_single_copy", "locus_paralogy_weight"])
                for li, lid in enumerate(loci):
                    is_pl = 1 if li < 10 else 0
                    wr.writerow([lid, "8", "3", f"{0.18 + 0.01 * (li % 10):.3f}", "30", "28", "58", f"{-1.2 + 0.1 * (li % 10):.3f}", "1", "keep", str(is_pl), "1.5" if is_pl else ("0.5" if li >= 20 else "1.0")])
            with open(parsed_dir / "locus_weights.tsv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh, delimiter="\t"); wr.writerow(["locus_id", "paraloss_status", "locus_paralogy_weight"])
                for li, lid in enumerate(loci):
                    wr.writerow([lid, "single_copy" if li < 10 else ("multi_copy" if li >= 20 else "unannotated"), "1.5" if li < 10 else ("0.5" if li >= 20 else "1.0")])
            with open(parsed_dir / "cytonuclear_discordance.csv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh); wr.writerow(["genetic_sample_id", "nuclear_taxon", "plastid_clade", "its_ribotype", "cytonuclear_discordant", "public_plastome_match", "public_its_match", "waxy_lineage_match"])
                for sid, _, _, sp, _, _, _, _, plast, its_r, cytonuc, _ in s_defs:
                    wr.writerow([sid, sp, plast, its_r, str(cytonuc), "Packera schweinitziana" if sid == "PACF1HYBM" else sp, sp, sp])
            (parsed_dir / "genomic_manifest.json").write_text(json.dumps({"status": "ingested", "n_samples_total": len(s_defs), "n_loci_retained": 30}), encoding="utf-8")
            (pop_geno / "packera_batch.vcf").write_text(_build_synthetic_vcf_text([r[0] for r in s_defs], [("L_00", [("1/1" if r[11] == "SCH" else "0/0", 30, 10, 20) for r in s_defs])]), encoding="utf-8")
            (pop_geno / "RAxML_bestTree.batch").write_text("(((NCU00445952:0.01,PACSCHNCB1M:0.01,PACSCHNCB1P:0.01):0.05,(PACTOMSCG1M:0.01,PACTOMVAL2M:0.01):0.05):0.02,PACF1HYBM:0.03,(PACMILVAL1M:0.01,PACMILMIT1M:0.01):0.08);\n", encoding="utf-8")

            # 1. Step 06 empty no-op + populated Phase 2 CLI runs (skip_figures=True; canonical PNGs in test_pub_figure_audit_suite.py)
            proc_empty = run_warm_r_cmd(
                ["Rscript", "scripts/analysis/06_genomic_phylogenomics.R", "--genomics-dir", str(empty_geno), "--parsed-dir", str(tmp / "nonexistent_parsed"), "--out-dir", str(step06_empty_out), "--tables-dir", str(tmp / "empty_tables"), "--output-figures", str(tmp / "empty_figs"), "--run-id", "batch_smoke_empty", "--db", str(db_path), "--demo"],
                stage_key="step06", cwd=PROJECT_ROOT, skip_figures=True,
                env={"PLANTMATICS_DB_PATH": str(db_path), "PACKERA_SQLITE_DB": str(db_path), "PLANTMATICS_GENOMICS_DIR": str(empty_geno), "RUN_ID": "batch_smoke_empty"},
            )
            self.assertEqual(proc_empty.returncode, 0, f"Step 06 empty no-op failed:\n{proc_empty.stdout}\n{proc_empty.stderr}")
            self.assertFalse((step06_empty_out / "genomic_assignments.csv").exists())

            env_pop = {"PLANTMATICS_DB_PATH": str(db_path), "PACKERA_SQLITE_DB": str(db_path), "PLANTMATICS_GENOMICS_DIR": str(pop_geno), "RUN_ID": "batch_smoke"}
            proc_pop = run_warm_r_cmd(
                ["Rscript", "scripts/analysis/06_genomic_phylogenomics.R", "--genomics-dir", str(pop_geno), "--raw-genomics-dir", str(pop_geno), "--parsed-dir", str(parsed_dir), "--out-dir", str(step06_out), "--tables-dir", str(tables_dir), "--output-figures", str(figs_dir), "--run-id", "batch_smoke", "--db", str(db_path), "--demo"],
                stage_key="step06", cwd=PROJECT_ROOT, env=env_pop, skip_figures=True,
            )
            self.assertEqual(proc_pop.returncode, 0, f"Step 06 populated run failed:\n{proc_pop.stdout}\n{proc_pop.stderr}")

            # 2. Consolidated Step 06 Warm-R assertions (Phase 2 CSVs, Gower OOS, ParaLoss, qCF, LD/triangulaR, K-CV, Ledoit-Wolf, MMRR/MLPE/MSR, SQLite)
            batch_r = tmp / "verify_step06_all.R"
            batch_r.write_text(
                f"""
Sys.setenv(PLANTMATICS_DB_PATH = {json.dumps(str(db_path))}, PACKERA_SQLITE_DB = {json.dumps(str(db_path))}, PLANTMATICS_GENOMICS_DIR = {json.dumps(str(pop_geno))}, RUN_ID = "batch_smoke", PLANTMATICS_FORCE_NMF_CE = "1")
if (!exists("load_dryad_gene_trees", mode = "function")) source("scripts/analysis/step06_quartet_backbone_utils.R")
if (!exists("fit_mlpe_gls_r", mode = "function")) source("scripts/analysis/step06_msr_mlpe_utils.R")
if (!exists("prepare_step06_regen_ordination_r", mode = "function")) source("scripts/analysis/step06_sensitivity_and_regen_utils.R")
tmp_p <- {json.dumps(tmp.as_posix())}

for (fn in c("genomic_assignments.csv", "genomic_clade_cohesion_summary.csv", "genomic_model_metrics.csv", "genomic_multimodal_congruence_summary.csv", "coancestry_matrix_finerad.csv", "hybrid_index_q12_triangle.csv", "introgressive_fbranch_summary.csv", "quartet_concordance_factors_snps2cf.csv", "landscape_mmrr_feems_summary.csv", "feems_migration_edges.csv")) {{
  stopifnot(file.exists(file.path({json.dumps(str(step06_out))}, fn)))
}}
ga <- utils::read.csv(file.path({json.dumps(str(step06_out))}, "genomic_assignments.csv"), stringsAsFactors = FALSE); rownames(ga) <- ga$genetic_sample_id
stopifnot("NCU00445952" %in% rownames(ga), identical(ga["NCU00445952", "geno_predicted_taxon"], "Packera schweinitziana"))
stopifnot(identical(ga["PACF1HYBM", "hybrid_generation_class"], "F1_Hybrid"), is.finite(ga["PACF1HYBM", "interspecific_ancestry_q12"]) && ga["PACF1HYBM", "interspecific_ancestry_q12"] >= 0.80)
stopifnot(ga["PACMILVAL1M", "hybrid_generation_class"] != "F1_Hybrid", is.na(ga["PACMILVAL1M", "interspecific_ancestry_q12"]) || ga["PACMILVAL1M", "interspecific_ancestry_q12"] < 0.25)
mmrr_df <- utils::read.csv(file.path({json.dumps(str(step06_out))}, "landscape_mmrr_feems_summary.csv"), stringsAsFactors = FALSE)
stopifnot(isTRUE(as.logical(mmrr_df$small_n_guardrail_active[1L])), grepl("OutFLANK", mmrr_df$excluded_large_n_methods[1L]), grepl("dadi", mmrr_df$excluded_large_n_methods[1L]), grepl("HZAR", mmrr_df$excluded_large_n_methods[1L]))

# Ploidy-prior sensitivity audit written to both step06_out and tables_dir
pl_out_p <- file.path({json.dumps(str(step06_out))}, "ploidy_prior_sensitivity_audit.csv")
pl_tbl_p <- file.path({json.dumps(str(tables_dir))}, "ploidy_prior_sensitivity_audit.csv")
stopifnot(file.exists(pl_out_p), file.exists(pl_tbl_p))
pl_df <- utils::read.csv(pl_out_p, stringsAsFactors = FALSE); pl_tbl_df <- utils::read.csv(pl_tbl_p, stringsAsFactors = FALSE)
req_pl_cols <- c("cohort_scope", "n_libraries_pass", "n_individuals_ord", "n_thinned_snps", "n_non2x_libraries", "mantel_r_gower_dist", "mantel_p_gower_dist", "procrustes_r_pcoa12", "procrustes_p_pcoa12", "snmf_k_mixed", "snmf_ce_mixed", "snmf_k_uniform_2x", "snmf_ce_uniform_2x", "loro_acc_mixed", "loro_acc_uniform_2x", "max_abs_dosage_shift")
stopifnot(nrow(pl_df) >= 1L, nrow(pl_tbl_df) >= 1L, all(req_pl_cols %in% names(pl_df)), all(req_pl_cols %in% names(pl_tbl_df)))
stopifnot(is.finite(as.numeric(pl_df$mantel_r_gower_dist[1L])), as.numeric(pl_df$mantel_r_gower_dist[1L]) > 0.95, is.finite(as.numeric(pl_df$procrustes_r_pcoa12[1L])), as.numeric(pl_df$procrustes_r_pcoa12[1L]) > 0.95)

# Figure-regeneration Step 06 ordination helper parity (1-SNP/contig LD thinning + locus weights + outgroup exclusion)
rg_dir <- file.path(tmp_p, "rg_ord"); dir.create(rg_dir, showWarnings = FALSE)
rg_cn <- c(sprintf("C%02d:10", 1:16), sprintf("C%02d:25", 1:16))
rg_w <- c(rep(1.5, 8L), rep(0.5, 8L), rep(0.5, 8L), rep(1.0, 8L))
utils::write.table(data.frame(locus_id = rg_cn, paraloss_status = ifelse(rg_w > 1.2, "single_copy", ifelse(rg_w < 0.8, "multi_copy", "unannotated")), locus_paralogy_weight = rg_w), file.path(rg_dir, "locus_weights.tsv"), sep = "\\t", row.names = FALSE, quote = FALSE)
rg_ids <- c("RG_D1", "RG_D2", "RG_A1", "RG_A2", "RG_O1", "RG_O2", "RG_OG")
rg_pass <- data.frame(genetic_sample_id = rg_ids, species_standardized = c("Packera dubia", "Packera dubia", "Packera aurea", "Packera aurea", "Packera obovata", "Packera obovata", "Erechtites hieraciifolius"), role_in_run = c(rep("ingroup", 6L), "outgroup"), stringsAsFactors = FALSE)
rg_dos <- matrix(0.0, nrow = 7L, ncol = 32L, dimnames = list(rg_ids, rg_cn))
rg_dos[1:2, 1:4] <- 1.0; rg_dos[2L, 1L] <- 0.5; rg_dos[3:4, 5:8] <- 1.0; rg_dos[4L, 5L] <- 0.5; rg_dos[5:6, 25:28] <- 1.0; rg_dos[6L, 25L] <- 0.5; rg_dos[7L, ] <- 1.0
rg_res <- prepare_step06_regen_ordination_r(rg_pass, rg_dos, rg_dir, is_intra = FALSE)
lw_live <- .load_locus_weights_tsv(rg_dir, colnames(rg_dos))
ld_live <- thin_dosage_one_snp_per_contig(rg_dos, locus_weights = lw_live)
d_live <- .compute_allele_sharing_distance(ld_live$dos_mat, locus_weights = ld_live$locus_weights)$dist
pco_live <- stats::cmdscale(stats::as.dist(d_live[1:6, 1:6, drop = FALSE]), k = 4L, eig = TRUE)
ep_live <- 100.0 * pmax(0.0, pco_live$eig) / sum(pmax(0.0, pco_live$eig))
pco_raw <- stats::cmdscale(stats::as.dist(.compute_allele_sharing_distance(rg_dos)$dist), k = 4L, eig = TRUE)
ep_raw <- 100.0 * pmax(0.0, pco_raw$eig) / sum(pmax(0.0, pco_raw$eig))
stopifnot(ncol(rg_res$dos_mat) == 16L, identical(as.integer(rg_res$ord_idx), 1:6), max(abs(rg_res$eig_pct[1:2] - ep_live[1:2])) < 1e-6, rg_res$pass_df$PCo1[7L] == 0.0, rg_res$pass_df$PCo2[7L] == 0.0, max(abs(rg_res$eig_pct[1:2] - ep_raw[1:2])) > 1e-3)

# Gower OOS PCoA + ParaLoss-1272 locus weights + weighted allele-sharing distance
d_oos <- as.matrix(stats::dist(rbind(A1 = c(0, 0), A2 = c(0.1, 0), A3 = c(0, 0.1), B1 = c(4, 0), B2 = c(4.1, 0), B3 = c(4, 0.1), T_A = c(0.05, 0.05))))
g_oos <- .project_pcoa_gower_oos(d_oos[1:6, 1:6, drop = FALSE], d_oos[7L, 1:6, drop = FALSE], k_max = 3L)
stopifnot(nrow(g_oos$X_train) == 6L, nrow(g_oos$X_test) == 1L, sum((g_oos$X_test[1L, ] - colMeans(g_oos$X_train[1:3, ]))^2) < sum((g_oos$X_test[1L, ] - colMeans(g_oos$X_train[4:6, ]))^2))
lw <- .load_locus_weights_tsv({json.dumps(str(parsed_dir))}, c("L_00", "L_15", "L_25"))
stopifnot(abs(lw[["L_00"]] - 1.5) < 1e-6, abs(lw[["L_15"]] - 1.0) < 1e-6, abs(lw[["L_25"]] - 0.5) < 1e-6)
dm_wt <- rbind(S1 = rep(0.0, 20L), S2 = c(rep(1.0, 10L), rep(0.0, 10L)))
stopifnot(abs(.compute_allele_sharing_distance(dm_wt)$dist[1L, 2L] - 0.50) < 1e-6, abs(.compute_allele_sharing_distance(dm_wt, c(rep(1.5, 10L), rep(0.5, 10L)))$dist[1L, 2L] - 0.75) < 1e-4)

# Gene-tree qCF, 1-SNP/contig LD thinning, replicate collapse, continuous/symmetric/reticulate SNPs2CF
gt_dir <- file.path(tmp_p, "qcf"); dir.create(gt_dir, showWarnings = FALSE)
gt_p <- file.path(gt_dir, "public_packera_MO_genetrees.tre")
writeLines(c(rep("((Packera_dubia:0.1,Packera_anonyma:0.1):0.2,(Packera_aurea:0.2,Packera_obovata:0.3):0.1);", 16L), rep("((Packera_dubia:0.1,Packera_aurea:0.1):0.2,(Packera_anonyma:0.2,Packera_obovata:0.3):0.1);", 4L)), gt_p)
gt_l <- load_dryad_gene_trees(gt_dir, max_trees = 50L)
q_res <- compute_genetree_quartet_concordance(gt_l$trees, active_taxa = c("Packera dubia", "Packera anonyma", "Packera aurea", "Packera obovata"))
stopifnot(gt_l$n_trees == 20L, !is_genuine_dna_fasta_r(gt_p), nrow(q_res$qcf_df) == 1L, q_res$norm_quartet_score >= 0.75)

set.seed(42L)
loci_nm <- c("TAG1:10", "TAG1:25", "TAG1:40", "TAG2:12", "TAG2:55", "TAG3:8", "TAG4:19")
G_raw <- matrix(sample(c(0, 0.5, 1), 6L * 7L, replace = TRUE), 6L, 7L, dimnames = list(c("PACDUBGA1M", "PACDUBGA1P", "PACDUBNC1M", "PACDUBNC1P", "PACANOSC1M", "PACANOSC1P"), loci_nm))
ld_r <- thin_dosage_one_snp_per_contig(G_raw, min_keep = 2L)
col_r <- collapse_bio_replicates_step06(data.frame(genetic_sample_id = rownames(G_raw), replicate_pair_id = c("PACDUBGA1", "PACDUBGA1", "PACDUBNC1", "PACDUBNC1", "PACANOSC1", "PACANOSC1"), species_standardized = c(rep("Packera dubia", 4L), rep("Packera anonyma", 2L)), hq_reads = rep(500000, 6L), missing_genotype_rate = rep(0.05, 6L), stringsAsFactors = FALSE), dos_mat = ld_r$dos_mat)
stopifnot(ncol(ld_r$dos_mat) == 4L, nrow(col_r$dos_mat) == 3L, col_r$n_collapsed == 3L)

pass_cf <- data.frame(genetic_sample_id = c("QA", "QB", "QC", "QD"), species_standardized = c("TaxA", "TaxB", "TaxC", "TaxD"), stringsAsFactors = FALSE)
dos_het <- cbind(matrix(rep(c(0.5, 0.5, 0, 0), 40L), 4L), matrix(rep(c(0.5, 0, 0.5, 0), 8L), 4L), matrix(rep(c(0.5, 0, 0, 0.5), 8L), 4L)); rownames(dos_het) <- pass_cf$genetic_sample_id
cf_het <- compute_quartet_concordance_snps2cf(pass_cf, dos_het)$cf_df
stopifnot(nrow(cf_het) == 1L, cf_het$n_inform_loci[1L] > 0.0, cf_het$cf_12_34[1L] > cf_het$cf_13_24[1L], identical(cf_het$major_topology[1L], "TaxA,TaxB|TaxC,TaxD"))
dos_sym <- cbind(matrix(rep(c(1, 1, 0, 0), 60L), 4L), matrix(rep(c(1, 0, 1, 0), 20L), 4L), matrix(rep(c(1, 0, 0, 1), 20L), 4L)); rownames(dos_sym) <- pass_cf$genetic_sample_id
cf_sym <- compute_quartet_concordance_snps2cf(pass_cf, dos_sym)$cf_df
stopifnot(cf_sym$snaq_gamma_minor[1L] == 0.0, cf_sym$g_test_p[1L] >= 0.05)
dos_ret <- cbind(matrix(rep(c(1, 1, 0, 0), 65L), 4L), matrix(rep(c(1, 0, 1, 0), 27L), 4L), matrix(rep(c(1, 0, 0, 1), 8L), 4L)); rownames(dos_ret) <- pass_cf$genetic_sample_id
cf_ret <- compute_quartet_concordance_snps2cf(pass_cf, dos_ret)$cf_df
stopifnot(cf_ret$snaq_gamma_minor[1L] > 0.05, cf_ret$snaq_gamma_minor[1L] <= 0.50, cf_ret$g_test_p[1L] < 0.01)

# Hybrid triangle: pure parents, F1, 4x fractional BC1 (0.25), & 6-class Bayesian AICc
G_hyb <- rbind(matrix(0.0, 6L, 40L), matrix(1.0, 6L, 40L), matrix(0.5, 2L, 40L)); rownames(G_hyb) <- c(paste0("P1_", 1:6), paste0("P2_", 1:6), "F1_1", "F1_2"); colnames(G_hyb) <- sprintf("RAD%03d:15", 1:40)
hq1 <- compute_hybrid_index_q12(data.frame(genetic_sample_id = rownames(G_hyb), species_standardized = c(rep("Packera dubia", 6L), rep("Packera anonyma", 6L), "Packera dubia", "Packera anonyma"), is_putative_novel_or_hybrid_query = c(rep(0L, 12L), 1L, 1L), stringsAsFactors = FALSE), G_hyb, p1_vec = rep("Packera dubia", 14L), p2_vec = rep("Packera anonyma", 14L))
stopifnot(all(hq1$hybrid_class[1:6] == "Pure_Parent_1"), all(hq1$hybrid_class[7:12] == "Pure_Parent_2"), all(hq1$hybrid_class[13:14] == "F1_Hybrid"))
G_p4 <- rbind(matrix(0.0, 6L, 40L), matrix(1.0, 6L, 40L), matrix(0.25, 2L, 40L)); rownames(G_p4) <- c(paste0("P1_", 1:6), paste0("P2_", 1:6), "BC1_1", "BC1_2"); colnames(G_p4) <- sprintf("RAD%03d:15", 1:40)
hq4 <- compute_hybrid_index_q12(data.frame(genetic_sample_id = rownames(G_p4), species_standardized = c(rep("Packera dubia", 6L), rep("Packera anonyma", 6L), "Packera dubia", "Packera dubia"), is_putative_novel_or_hybrid_query = c(rep(0L, 12L), 1L, 1L), stringsAsFactors = FALSE), G_p4, p1_vec = rep("Packera dubia", 14L), p2_vec = rep("Packera anonyma", 14L))
stopifnot(all(abs(hq4$hybrid_index_h[13:14] - 0.25) < 0.05), all(hq4$hybrid_class[13:14] == "BC1_Parent_1"))

dos_tri <- rbind(matrix(rep(c(rep(0.0, 30L), rep(0.5, 10L)), each = 4L), 4L, 40L), matrix(rep(c(rep(1.0, 30L), rep(0.5, 10L)), each = 4L), 4L, 40L), c(0.5, 0.5, rep(0.0, 28L), rep(0.5, 10L)), rep(0.5, 40L), c(rep(0.0, 30L), rep(0.5, 10L)))
hids <- c(sprintf("P1_%d", 1:4), sprintf("P2_%d", 1:4), "QRY_NOISY_P1", "QRY_F1", "QRY_DIV"); rownames(dos_tri) <- hids
tri <- compute_hybrid_index_q12(dos_tri, data.frame(genetic_sample_id = hids, species_standardized = c(rep("Parent_1", 4L), rep("Parent_2", 4L), rep("Query_Sp", 3L)), is_putative_novel_or_hybrid_query = c(rep(0L, 8L), rep(1L, 3L)), stringsAsFactors = FALSE), data.frame(genetic_sample_id = hids, geno_parent_1 = "Parent_1", geno_parent_2 = "Parent_2", geno_predicted_taxon = c(rep("Parent_1", 4L), rep("Parent_2", 4L), "Parent_1", "Parent_1", "Parent_3"), geno_posterior_prob = c(rep(0.99, 8L), 0.95, 0.55, 0.96), is_geno_admixed = c(rep(FALSE, 8L), FALSE, TRUE, FALSE), stringsAsFactors = FALSE))$triangle_df
stopifnot(tri$hybrid_generation_class[9L] == "Pure_Parent_1", tri$hybrid_posterior_weight[9L] < 0.90, tri$hybrid_generation_class[10L] == "F1_Hybrid", tri$hybrid_posterior_weight[10L] >= 0.90, tri$delta_aicc_vs_pure[10L] >= 4.0, tri$hybrid_generation_class[11L] == "Divergent_NonHybrid_Lineage")

# Cross-entropy K=1 vs K=3 & Ledoit-Wolf shrinkage
set.seed(202611L)
p_pan <- stats::runif(120L, 0.25, 0.75); dos_pan <- matrix(stats::rbinom(24L * 120L, 2L, rep(p_pan, each = 24L)) / 2.0, 24L, 120L); rownames(dos_pan) <- sprintf("PAN_%02d", 1:24)
res_pan <- select_admixture_k_cross_entropy(dos_pan, d_mat = as.matrix(stats::dist(dos_pan)), k_max = 5L, n_folds = 5L, seed = 202611L, out_csv = file.path(tmp_p, "ce_pan.csv"))
p_m <- matrix(0.08, 3L, 120L); p_m[1L, 1:40] <- 0.92; p_m[2L, 41:80] <- 0.92; p_m[3L, 81:120] <- 0.92
dos_k3 <- do.call(rbind, lapply(1:3, function(g) matrix(stats::rbinom(8L * 120L, 2L, rep(p_m[g, ], each = 8L)) / 2.0, 8L, 120L))); rownames(dos_k3) <- sprintf("K3_%02d", 1:24)
res_k3 <- select_admixture_k_cross_entropy(dos_k3, d_mat = as.matrix(stats::dist(dos_k3)), k_max = 5L, n_folds = 5L, seed = 202611L, out_csv = file.path(tmp_p, "ce_k3.csv"))
sc_lw <- seq(4.0, 0.3, length.out = 40L)
stopifnot(res_pan$best_k == 1L, res_k3$best_k == 3L, res_k3$selected_k_cross_entropy < res_k3$table_df$masked_cross_entropy[1L], estimate_ledoit_wolf_lambda(sweep(matrix(rnorm(6L * 40L), 6L, 40L), 2L, sc_lw, "*")) > estimate_ledoit_wolf_lambda(sweep(matrix(rnorm(60L * 40L), 60L, 40L), 2L, sc_lw, "*")))

# Cytonuclear reconciliation & spatial quarantine
rec_df <- reconcile_step06_cytonuclear_discordance(data.frame(genetic_sample_id = c("MISID_DUB1", "CAP_SER1", "REF_DUB1"), species_standardized = c("Packera aurea", "Packera serpenticola", "Packera dubia"), plastid_clade = c("cp_1", "cp_2", "cp_1"), cytonuclear_discordant = c(1L, 0L, 0L), public_plastome_match = c("Packera dubia", "Packera aurea", "Packera dubia"), public_its_match = c("Packera dubia", "Packera serpenticola", "Packera dubia"), waxy_lineage_match = c("Packera dubia", "Packera serpenticola", "Packera dubia"), geno_predicted_taxon = c("Packera dubia", "Packera serpenticola", "Packera dubia"), geno_posterior_prob = c(0.96, 0.95, 0.98), is_geno_admixed = c(0L, 0L, 0L), stringsAsFactors = FALSE), placement_df = data.frame(genetic_sample_id = c("MISID_DUB1", "CAP_SER1"), locus = c("plastid", "plastid"), best_match_taxon = c("Packera dubia", "Packera aurea"), kmer_containment = c(0.95, 0.94), n_shared_11mers = c(110L, 120L), stringsAsFactors = FALSE))
stopifnot(identical(as.integer(rec_df$cytonuclear_discordant), c(0L, 1L, 0L)))
pq_df <- data.frame(genetic_sample_id = c("C1", "C2", "C3", "C4", "B_FLG", "B_SQL", "B_ROOF"), catalogNumber = c("V_OK_1", "V_OK_2", "V_OK_3", "V_OK_4", "V_OK_5", "V_CENT", ""), population_id = c("P1", "P1", "P2", "P2", "P3", "P3", "P4"), decimalLatitude = c(35.10, 35.40, 36.10, 36.50, 35.80, 35.95, 35.9108), decimalLongitude = c(-79.10, -79.40, -81.10, -81.50, -80.20, -80.30, -79.0505), is_centroid_or_inst_coord = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
dq_m <- as.matrix(stats::dist(matrix(rnorm(7L * 8L), 7L))); rownames(dq_m) <- colnames(dq_m) <- pq_df$genetic_sample_id
pco_q <- matrix(rnorm(7L * 3L), 7L, 3L, dimnames = list(pq_df$genetic_sample_id, paste0("PCo", 1:3)))
stopifnot(as.integer(run_step06_landscape_genomics(pq_df, dq_m, db_path = {json.dumps(str(db_path))}, demo = TRUE, n_perm = 19L)$summary_df$n_georef_samples[1L]) == 4L, as.integer(.compute_posthoc_congruence(pq_df, dq_m, pco_q, db_path = {json.dumps(str(db_path))}, run_id = "test_r", demo = TRUE)$n_samples[1L]) == 4L)

# 3-case nested MMRR (IBD-only, 5-decimal cache, smooth IBE) + MLPE GLS + MSR partial RDA 1-vs-4 parity
ls_p <- data.frame(genetic_sample_id = sprintf("LS_%02d", 1:10), species_standardized = rep("P_dubia", 10L), population_id = sprintf("POP_%d", rep(1:5, each = 2L)), decimalLatitude = c(35.20123, 35.40234, 36.10345, 36.30456, 37.50567, 37.70678, 38.80789, 39.00891, 40.10912, 40.30135), decimalLongitude = c(-83.50456, -83.20567, -81.80678, -81.50789, -80.20891, -79.90912, -78.90123, -78.60234, -77.30345, -77.00456), stringsAsFactors = FALSE)
dg_ls <- as.matrix(stats::dist(cbind(ls_p$decimalLatitude, ls_p$decimalLongitude))); dg_ls <- dg_ls / max(1e-6, max(dg_ls)); jm <- matrix(rnorm(100L, 0, 0.05), 10L); dg_ls <- pmax(dg_ls + 0.5 * (jm + t(jm)), 0); diag(dg_ls) <- 0; dimnames(dg_ls) <- list(ls_p$genetic_sample_id, ls_p$genetic_sample_id)
ls_no <- run_step06_landscape_genomics(ls_p, dg_ls, db_path = "", run_id = "ms_no", demo = FALSE, n_perm = 49L, out_dir = file.path(tmp_p, "ls_no"))
ls_ec <- run_step06_landscape_genomics(ls_p, dg_ls, db_path = {json.dumps(eco_db_path.as_posix())}, run_id = "ms_ec", demo = FALSE, n_perm = 49L, out_dir = file.path(tmp_p, "ls_ec"))
ls_psm <- ls_p; ls_psm$lithic_outcrop_index <- c(0.08, 0.92, 0.14, 0.88, 0.10, 0.95, 0.16, 0.85, 0.12, 0.90); ls_psm$wetland_seepage_index <- c(0.85, 0.10, 0.80, 0.15, 0.88, 0.08, 0.82, 0.12, 0.86, 0.11)
ls_sm <- run_step06_landscape_genomics(ls_psm, dg_ls, db_path = "", run_id = "ms_sm", demo = FALSE, n_perm = 49L, out_dir = file.path(tmp_p, "ls_sm"))
m_no <- utils::read.csv(file.path(tmp_p, "ls_no", "mmrr_model_selection.csv"), stringsAsFactors = FALSE)
m_ec <- utils::read.csv(file.path(tmp_p, "ls_ec", "mmrr_model_selection.csv"), stringsAsFactors = FALSE)
m_sm <- utils::read.csv(file.path(tmp_p, "ls_sm", "mmrr_model_selection.csv"), stringsAsFactors = FALSE)
stopifnot("IBD_only" %in% m_no$model_name, !("IBD_plus_IBE" %in% m_no$model_name), is.na(ls_no$summary_df$mmrr_beta_ibe[1L]), is.finite(ls_no$summary_df$laplacian_ibd_resid_cv_lambda[1L]), is.finite(ls_no$summary_df$mlpe_rho[1L]))
stopifnot(nrow(m_ec) >= 4L, "IBD_plus_IBE" %in% m_ec$model_name, is.finite(ls_ec$summary_df$mmrr_beta_ibe[1L]), is.finite(ls_ec$summary_df$dbmem_rda_r2_spatial[1L]))
stopifnot(nrow(m_sm) >= 4L, "IBD_plus_IBE" %in% m_sm$model_name, is.finite(ls_sm$summary_df$mmrr_beta_ibe[1L]), !("feems_cv_lambda" %in% names(ls_sm$summary_df)), !("construct_r2_spatial" %in% names(ls_sm$summary_df)))

set.seed(202612L); m_n <- 14L; lat_g <- seq(34.0, 39.5, length.out = m_n); lon_g <- seq(-83.0, -77.0, length.out = m_n) + rnorm(m_n, 0, 0.4)
eco_g <- cbind(ph = sin(seq(0, 4 * pi, length.out = m_n)) + rnorm(m_n, 0, 0.2), sand = cos(seq(0, 3 * pi, length.out = m_n)))
dg_g <- as.matrix(stats::dist(cbind(lat_g * 0.2, eco_g[, 1L] * 1.5, rnorm(m_n, 0, 0.1))))
ut_g <- upper.tri(dg_g); iu_g <- row(dg_g)[ut_g]; ju_g <- col(dg_g)[ut_g]; nu <- rnorm(m_n, 0, 1.5)
mlpe_f <- fit_mlpe_gls_r(cbind(Intercept = 1.0, IBD = scale(as.matrix(stats::dist(lat_g))[ut_g])[, 1L]), 0.6 * scale(as.matrix(stats::dist(lat_g))[ut_g])[, 1L] + nu[iu_g] + nu[ju_g] + rnorm(sum(ut_g), 0, 0.3), iu_g, ju_g, m_n)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1"); rda_1 <- compute_msr_partial_rda_r(eco_g, lat_g, lon_g, dg_g, min_localities = 10L, n_perm = 49L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4"); rda_4 <- compute_msr_partial_rda_r(eco_g, lat_g, lon_g, dg_g, min_localities = 10L, n_perm = 49L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
stopifnot(mlpe_f$rho > 0.10, identical(as.numeric(rda_1$msr_p_ibe), as.numeric(rda_4$msr_p_ibe)), abs(as.numeric(rda_1$r2_nonspatial) - as.numeric(rda_4$r2_nonspatial)) < 1e-9)

# persist_step06_to_sqlite alias & 12-column upsert
stopifnot(exists("persist_step06_to_sqlite", mode = "function"), identical(persist_step06_to_sqlite, persist_step06_genomics_to_sqlite))
p_df <- data.frame(genetic_sample_id = "NCU00445952", catalogNumber = "NCU00445952", geno_predicted_taxon = "Packera schweinitziana", geno_posterior_prob = 0.98, cytonuclear_discordant = 1L, public_plastome_match = "Packera dubia", public_its_match = "Packera schweinitziana", waxy_lineage_match = "Packera schweinitziana", exsiccatae_key = "fuller|101|2024-06-15", genbank_accession = "OQ123456", coordinateUncertainty = 250.0, is_centroid_or_inst_coord = 1L, coord_quarantine_reason = "county_centroid", typified_basionym = "Senecio robbinsii", concept_synonymy_status = "heterotypic_synonym", is_open_or_hybrid_concept = 1L, stringsAsFactors = FALSE)
persist_step06_to_sqlite(p_df, run_id = "batch_persist", db_path = {json.dumps(str(db_path))}, demo = FALSE)
# Step 06 content-addressed memoization cache roundtrip, script-hash invalidation, tables_dir sync, & active run_id SQLite relinking
if (!exists("compute_step06_phylo_cache_key_r", mode = "function")) source("scripts/analysis/step06_phylo_cache_utils.R")
Sys.setenv(PLANTMATICS_STEP06_CACHE_DIR = file.path(tmp_p, "s6_cache"))
s6_tmp_r <- file.path(tmp_p, "s6_script_probe.R"); writeLines("s6_probe <- 1L", s6_tmp_r)
ck_s6 <- compute_step06_phylo_cache_key_r(p_df, active_tier = "Tier_1_NextRAD_PopGen", focal_taxon = "Packera schweinitziana")
ck_s6_a <- compute_step06_phylo_cache_key_r(p_df, active_tier = "Tier_1_NextRAD_PopGen", focal_taxon = "Packera schweinitziana", extra_files = s6_tmp_r)
writeLines("s6_probe <- 202612L # mutated script", s6_tmp_r)
ck_s6_b <- compute_step06_phylo_cache_key_r(p_df, active_tier = "Tier_1_NextRAD_PopGen", focal_taxon = "Packera schweinitziana", extra_files = s6_tmp_r)
stopifnot(nzchar(ck_s6), !identical(ck_s6, ck_s6_a), !identical(ck_s6_a, ck_s6_b), !identical(ck_s6, ck_s6_b))
s6_src <- file.path(tmp_p, "s6_src"); s6_dst <- file.path(tmp_p, "s6_dst"); s6_tbl <- file.path(tmp_p, "s6_tbl"); s6_parsed <- file.path(tmp_p, "s6_parsed")
dir.create(s6_src, recursive = TRUE, showWarnings = FALSE); dir.create(s6_parsed, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(p_df, file.path(s6_src, "genomic_assignments.csv"), row.names = FALSE)
s6_sync_files <- c("mmrr_model_selection.csv", "landscape_mmrr_feems_summary.csv", "ploidy_prior_sensitivity_audit.csv", "query_paraloss1272_nuclear_affinity.csv")
for (sf in s6_sync_files) utils::write.csv(data.frame(k = 1L), file.path(s6_src, sf), row.names = FALSE)
utils::write.csv(data.frame(k = 1L), file.path(s6_parsed, "query_paraloss1272_nuclear_affinity.csv"), row.names = FALSE)
stopifnot(isTRUE(save_step06_phylo_cache_r(ck_s6, s6_src, persist_df = p_df, demo = FALSE)))
hit_s6 <- try_restore_step06_phylo_cache_r(ck_s6, s6_dst, tables_dir = s6_tbl, parsed_dir = s6_parsed, run_id = "batch_cache_hit", db_path = {json.dumps(str(db_path))}, demo = FALSE)
stopifnot(isTRUE(hit_s6$hit), file.exists(file.path(s6_dst, "genomic_assignments.csv")), all(file.exists(file.path(s6_tbl, s6_sync_files))))
Sys.unsetenv("PLANTMATICS_STEP06_CACHE_DIR")
# Step 06 Dual-Stream Spatial IBD Null Gate (pure IBD cline collapses to K=1; discrete barrier passes; 1-vs-4 bit-exact)
if (!exists("gate_admixture_k_against_spatial_ibd_r", mode = "function")) source("scripts/analysis/step06_dual_stream_utils.R")
set.seed(202612L)
m_ibd <- 16L
lat_ibd <- seq(33.0, 40.5, length.out = m_ibd); lon_ibd <- seq(-83.0, -76.5, length.out = m_ibd)
d_geo_ibd <- packera_haversine_km(lat_ibd, lon_ibd, pairwise = TRUE, earth_radius_km = 6371.0088); diag(d_geo_ibd) <- 0.0
p_ibd_df <- data.frame(genetic_sample_id = sprintf("S%02d", seq_len(m_ibd)), replicate_pair_id = sprintf("S%02d", seq_len(m_ibd)), decimalLatitude = lat_ibd, decimalLongitude = lon_ibd, stringsAsFactors = FALSE)
cl_ibd <- c(rep(1L, 8L), rep(2L, 8L))
q_ibd <- cbind(Anc1 = ifelse(cl_ibd == 1L, 0.9, 0.1), Anc2 = ifelse(cl_ibd == 2L, 0.9, 0.1)); rownames(q_ibd) <- p_ibd_df$genetic_sample_id
noise_m <- matrix(rnorm(m_ibd * m_ibd, 0, 0.01), m_ibd, m_ibd); noise_m <- 0.5 * (noise_m + t(noise_m)); diag(noise_m) <- 0.0
d_cline <- pmax(0.05 * log1p(d_geo_ibd) + noise_m, 0.0); diag(d_cline) <- 0.0
bar_m <- outer(cl_ibd, cl_ibd, "!=") * 1.0
d_barrier <- pmax(0.02 * log1p(d_geo_ibd) + 0.45 * bar_m + noise_m, 0.0); diag(d_barrier) <- 0.0
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
g_cline <- gate_admixture_k_against_spatial_ibd_r(p_ibd_df, d_cline, cl_ibd, q_ibd, 2L, n_perm = 99L, seed = 42L)
g_bar1 <- gate_admixture_k_against_spatial_ibd_r(p_ibd_df, d_barrier, cl_ibd, q_ibd, 2L, n_perm = 99L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
g_bar4 <- gate_admixture_k_against_spatial_ibd_r(p_ibd_df, d_barrier, cl_ibd, q_ibd, 2L, n_perm = 99L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
stopifnot(isTRUE(g_cline$collapsed_to_k1), g_cline$best_k == 1L, identical(g_cline$status, "Continuous_IBD_Cline"), !isTRUE(g_bar1$collapsed_to_k1), g_bar1$best_k == 2L, g_bar1$msr_ibd_p < 0.05, g_bar1$delta_aicc >= 2.0, identical(g_bar1$msr_ibd_p, g_bar4$msr_ibd_p), identical(g_bar1$delta_aicc, g_bar4$delta_aicc))
cat("STEP06_PIPELINE_ALL_OK\\n")
""",
                encoding="utf-8",
            )
            proc = run_warm_r_cmd(["Rscript", str(batch_r)], stage_key="step06", cwd=PROJECT_ROOT, env=env_pop, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"Batched Step 06 R verification failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
            self.assertIn("STEP06_PIPELINE_ALL_OK", proc.stdout)
            self.assertEqual(list(figs_dir.glob("*.pdf")), [])

            with sqlite3.connect(str(db_path)) as conn_chk:
                self.assertEqual(conn_chk.execute("PRAGMA user_version;").fetchone()[0], PLANTMATICS_SCHEMA_USER_VERSION)
                gs_row = conn_chk.execute("SELECT cytonuclear_discordant, public_plastome_match, public_its_match, waxy_lineage_match, exsiccatae_key, genbank_accession, coordinateUncertainty, is_centroid_or_inst_coord, coord_quarantine_reason, typified_basionym, concept_synonymy_status, is_open_or_hybrid_concept FROM genomic_samples WHERE genetic_sample_id = 'NCU00445952';").fetchone()
                self.assertEqual((gs_row[0], gs_row[1], gs_row[2], gs_row[3], gs_row[4], gs_row[5], float(gs_row[6]), gs_row[7], gs_row[8], gs_row[9], gs_row[10], gs_row[11]), (1, "Packera dubia", "Packera schweinitziana", "Packera schweinitziana", "fuller|101|2024-06-15", "OQ123456", 250.0, 1, "county_centroid", "Senecio robbinsii", "heterotypic_synonym", 1))
                n_hit = int(conn_chk.execute("SELECT COUNT(*) FROM genetic_lineage_assignments WHERE run_id = 'batch_cache_hit';").fetchone()[0])
                self.assertEqual(n_hit, 1)


if __name__ == "__main__":
    unittest.main()
