#!/usr/bin/env python3
"""Warm-R tests for Step 04 anchors, authority weights, Horn PA subspace, demes, MANOVA, and LODO/organ-block 1-vs-4 parity."""

from __future__ import annotations

import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db import upsert_rows_generic, upsert_vouchers_records
from scripts.tests._r_session import rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db


class TestStep04AnchorsSubspaceAndDemes(unittest.TestCase):
    """Batched warm-R tests for Step 04 anchors, authority concepts, subspace, demes, MANOVA, and MisID LODO 1-vs-4 parity."""

    @classmethod
    def setUpClass(cls) -> None:
        if not rscript_available():
            raise unittest.SkipTest("Rscript not installed or --fast mode active.")
        cls._tmp = tempfile.TemporaryDirectory(prefix="t_s04_anc_")
        cls.tmp_p = Path(cls._tmp.name)
        cls.db_p = cls.tmp_p / "concept_rdb.sqlite"
        conn = open_cloned_test_db(cls.db_p)
        try:
            run_id = "run_s04_concept_rdb"
            upsert_vouchers_records(conn, [{"catalogNumber": "RDB_01", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "typified_basionym": "", "verbatim_taxon_concept": "Packera cf. dubia", "concept_synonymy_status": "Open_Nomenclature", "identification_year": 2021, "is_open_or_hybrid_concept": 1}])
            upsert_rows_generic(conn, "plant_individuals", [{"catalogNumber": "RDB_01", "plant_individual_id": 1}], pk_cols=("catalogNumber", "plant_individual_id"))
            upsert_rows_generic(conn, "pipeline_runs", [{"run_id": run_id}], pk_cols=("run_id",))
            upsert_rows_generic(conn, "otu_morphometrics", [{"run_id": run_id, "catalogNumber": "RDB_01", "plant_individual_id": 1, "species_standardized": "Packera dubia", "determiner_tier": "Tier_3_Bronze", "EFA_PC1": 0.1, "EFA_PC2": 0.2}], pk_cols=("run_id", "catalogNumber", "plant_individual_id"))
        finally:
            conn.close()

        custom_yaml = cls.tmp_p / "auth_cfg.yaml"
        custom_yaml.write_text("thresholds:\n  authority_weights:\n    tier_0_type: 3.5\n    silver_max_pool_share: 0.35\n", encoding="utf-8")
        cls.json_out = cls.tmp_p / "s04_anc_res.json"
        r_script = cls.tmp_p / "run_s04_anc.R"
        r_script.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite) }})
            tmp_r <- "{cls.tmp_p.as_posix()}"

            # 1. EPA Level III spatial helper (offline + GeoJSON county_norm) + MANOVA collinearity + species-conditioned deme-RRPP MANOVA
            epa_vec <- infer_epa_level3_ecoregion(c(35.9132,34.2257,32.5404,31.6035,NA,NA,NA), c(-79.0558,-77.9447,-82.9037,-94.6555,NA,NA,NA), c("NC","NC","GA","TX","North Carolina","North Carolina","NC"), c("","","","","Orange County","Wake County",""))
            off_b <- .build_offline_epa_l3_sf_r()
            eco_gj <- file.path(tmp_r, "eco.geojson"); cnty_gj <- file.path(tmp_r, "cnty.geojson")
            sf::st_write(off_b$eco_sf, eco_gj, driver = "GeoJSON", quiet = TRUE, delete_dsn = TRUE)
            sf::st_write(off_b$cnty_sf[, c("county_key","state_name","county_norm","centroid_lon","centroid_lat")], cnty_gj, driver = "GeoJSON", quiet = TRUE, delete_dsn = TRUE)
            epa_disk_ok <- identical(infer_epa_level3_ecoregion(c(NA,NA), c(NA,NA), c("North Carolina","North Carolina"), c("Orange County","Wake County"), ecoregion_path = eco_gj, county_path = cnty_gj), c("Piedmont", NA_character_))

            set.seed(17)
            df_m1 <- data.frame(catalogNumber = sprintf("V%02d", 1:18), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", regional_group = c(rep("Piedmont", 10L), rep("Blue_Ridge", 2L), rep(NA_character_, 6L)), PC1 = c(rnorm(9, -3, 0.3), rnorm(9, 3, 0.3)), PC2 = c(rnorm(9, 1.5, 0.3), rnorm(9, -1.5, 0.3)), stringsAsFactors = FALSE)
            df_m1$PC3_collinear <- df_m1$PC1 + df_m1$PC2; df_m1$PC4_const <- 0.0
            gmm_m1 <- list(classification = c(rep(1L, 9L), rep(2L, 9L)))
            m_def <- run_multivariate_manova_audit(df_m1, c("PC1","PC2","PC3_collinear","PC4_const"), gmm_m1, output_group_csv = file.path(tmp_r, "mg.csv"), output_pairwise_csv = file.path(tmp_r, "mp.csv"))
            m_inc <- run_multivariate_manova_audit(df_m1, c("PC1","PC2","PC3_collinear","PC4_const"), gmm_m1, output_group_csv = file.path(tmp_r, "mg.csv"), output_pairwise_csv = file.path(tmp_r, "mp.csv"), include_gmm_clusters = TRUE)
            man1_ok <- nrow(m_def$group_table) == 0L && nrow(m_inc$group_table) == 1L && m_inc$group_table$n_features[1L] == 2L && is.na(m_inc$group_table$p_value[1L]) && m_inc$pairwise_table$hotelling_t2[1L] > 20.0 && all(is.na(m_inc$pairwise_table$p_value))

            set.seed(202612L)
            df_m2 <- data.frame(catalogNumber = sprintf("M_%02d", 1:36), species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 18L), regional_group = rep(c(rep("Blue_Ridge", 9L), rep("Piedmont", 9L)), 2L), determiner_tier = "Tier_1_Gold", authority_weight = 2.0, morph_tier_source = "Basal_Rosette", is_centroid_or_inst_coord = FALSE, is_type_specimen = FALSE, decimalLatitude = rep(c(seq(35.1, 35.9, length.out = 9L), seq(36.1, 36.9, length.out = 9L)), 2L), decimalLongitude = rep(c(seq(-82.9, -82.1, length.out = 9L), seq(-79.9, -79.1, length.out = 9L)), 2L), PC1 = rep(c(-2.0, 2.0), each = 18L) + rep(c(rep(-1.2, 9L), rep(1.2, 9L)), 2L) + rnorm(36L, 0, 0.25), PC2 = rnorm(36L, 0, 0.3), PC3 = rnorm(36L, 0, 0.3), stringsAsFactors = FALSE)
            man2 <- run_multivariate_manova_audit(df_m2, c("PC1","PC2","PC3"), include_gmm_clusters = FALSE)
            rg2 <- man2$group_table[man2$group_table$grouping_factor == "regional_group", , drop = FALSE]

            # 2. Relocated Step 01 R checks: YAML authority config, spatial_balance_weights centroid/Bronze, concept/type/SQLite roundtrip, Dawid-Skene, Tier_1b
            rm(list = ls(envir = .AUTH_WEIGHT_CFG_ENV), envir = .AUTH_WEIGHT_CFG_ENV)
            w_cfg <- .load_authority_weight_config("{custom_yaml.as_posix()}")
            rm(list = ls(envir = .AUTH_WEIGHT_CFG_ENV), envir = .AUTH_WEIGHT_CFG_ENV)
            df_spw <- data.frame(species_standardized = rep("Packera dubia", 5L), decimalLatitude = c(35.90,35.91,35.50,35.50,35.50), decimalLongitude = c(-79.05,-79.06,-93.80,-93.80,-93.80), is_centroid_or_inst_coord = c(FALSE,FALSE,FALSE,TRUE,FALSE), authority_weight = c(2.0,2.0,0.75,2.0,0.0), spatial_balance_weight = rep(1.0, 5L), stringsAsFactors = FALSE)
            spw <- compute_spatial_balance_weights(df_spw)

            set.seed(42L)
            X_toy <- rbind(cbind(rnorm(14L, 0, 0.04), rnorm(14L, 0, 0.04)), c(0.01,-0.01), c(8,8), c(0.05,0.05), c(0.02,-0.02), c(9.5,9.5), c(-9,8.5), c(4,4), c(4.03,3.98), c(3.97,4.02))
            colnames(X_toy) <- c("EFA_PC1", "EFA_PC2")
            df_con <- data.frame(catalogNumber = sprintf("R_%02d", 1:23), species_standardized = c(rep("Packera dubia", 18L), rep("Packera aurea", 5L)), determiner_tier = c(rep("Tier_1_Gold", 17L), "Tier_3_Bronze", "Tier_1_Gold", "Tier_2_Silver", "Tier_3_Bronze", "Tier_3_Bronze", "Tier_3_Bronze"), type_status = c(rep("", 14L), "Holotype", "Paratype", rep("", 7L)), concept_synonymy_status = c(rep("Accepted_Sensu_Stricto", 16L), "Heterotypic_Synonym", "Accepted_Sensu_Stricto", "Open_Nomenclature", "Hybrid_Formula", rep("Accepted_Sensu_Stricto", 3L)), is_open_or_hybrid_concept = c(rep(FALSE, 18L), TRUE, TRUE, rep(FALSE, 3L)), verbatim_taxon_concept = c(rep("Packera dubia", 16L), "Senecio alabamensis", "Packera dubia", "Packera cf. aurea", "Packera aurea × Packera dubia", "Packera ×memmingeri", "Packera aurea", "Packera aurea"), species_raw = c(rep("Packera dubia", 14L), "Senecio tomentosus", "Packera dubia", "Senecio alabamensis", "Packera dubia", "Packera cf. aurea", "Packera aurea x obovata", "Packera ×memmingeri", "Packera aurea", "Packera aurea"), typified_basionym = c(rep("", 14L), "Senecio tomentosus", "Packera dubia", rep("", 7L)), EFA_PC1 = X_toy[,1L], EFA_PC2 = X_toy[,2L], leaf_quality_weight = 1.0, stringsAsFactors = FALSE)
            t_con <- .standardize_determiner_tier_vec(df_con); tv_con <- .identify_type_specimen_vec(df_con)
            anc_con <- select_adaptive_reference_anchors(df_con, feature_matrix = X_toy, min_anchors_per_taxon = 5L)
            wa_con <- compute_empirical_bayes_authority_weights(df_con, mode = "active_passive", anchor_info = anc_con)
            wc_con <- compute_empirical_bayes_authority_weights(df_con, mode = "continuous_prior_posterior", anchor_info = anc_con)
            df_bas <- data.frame(catalogNumber = c("B1","B2","B3","B4"), species_standardized = "Packera dubia", type_status = c("Holotype", "Holotype of Senecio alabamensis Britton", "Isotype", "Syntype"), typified_basionym = c("Senecio tomentosus", "", "", ""), concept_synonymy_status = c("Homotypic_Synonym", "Heterotypic_Synonym", "Homotypic_Synonym", "Heterotypic_Synonym"), backbone_basionym_name = c("Cineraria dubia Willd.", "Senecio alabamensis Britton", "Senecio tomentosus Michx.", "Senecio anonymus Wood"), species_raw = c("Packera dubia", "Packera dubia", "Cineraria dubia", "Packera anonyma"), stringsAsFactors = FALSE)
            req_vs <- c("typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status", "identification_year", "is_open_or_hybrid_concept")
            df_db <- fetch_step04_morphometrics_from_db(run_id = Sys.getenv("RUN_ID"))
            con_ok <- (t_con[19L] == "Tier_3_Bronze" && t_con[20L] == "Tier_3_Bronze" && t_con[15L] == "Tier_1_Gold" && isTRUE(tv_con$is_name_bearing_type[15L]) && !isTRUE(tv_con$is_name_bearing_type[16L]) && !anc_con$active_mask[19L] && !anc_con$active_mask[20L] && anc_con$active_mask[15L] && !anc_con$active_mask[16L] && anc_con$active_mask[21L] && wa_con[19L] == 0 && wa_con[20L] == 0 && wc_con[19L] == 0 && wc_con[20L] == 0 && identical(.canonicalize_type_basionym_vec(df_bas)[1:2], c("Senecio tomentosus", "Senecio alabamensis")) && identical(.is_homotypic_sensu_stricto_basionym(c("cineraria dubia","senecio dubius","senecio tomentosus","packera tomentosa","Senecio alabamensis"), rep("Packera dubia", 5L)), c(TRUE,TRUE,TRUE,TRUE,FALSE)) && identical(.filter_homotypic_type_rows(df_bas, 1:4, "Packera dubia"), c(1L, 3L)) && all(req_vs %in% names(.dynamic_sqlite_table_specs_r("vouchers"))) && identical(coerce_sqlite_logical_cols(data.frame(is_open_or_hybrid_concept = c(1L, 0L)))$is_open_or_hybrid_concept, c(TRUE, FALSE)) && is.data.frame(df_db) && nrow(df_db) == 1L && all(req_vs %in% names(df_db)) && isTRUE(df_db$is_open_or_hybrid_concept[1L]))

            # Dawid-Skene EM + EB mode checks + Tier_1b_Author_Hypothesis + G=1:3 submode + heterotypic clustering_active_mask + K_full (>3 axes) CDA
            set.seed(20261030)
            df_eb <- data.frame(catalogNumber = sprintf("EB_%02d", 1:20), plant_individual_id = 1L, species_standardized = rep(c("Packera aurea", "Packera obovata"), each = 10L), determiner_tier = rep(c(rep("Tier_2_Silver", 8L), "Tier_1_Gold", "Tier_3_Bronze"), 2L), identifiedBy = rep(c(rep("Dr. Reliable Specialist", 4L), rep("Noisy Generalist", 4L), "T.M. Barkley", "Field Student"), 2L), is_promoted_bronze = FALSE, PC1 = c(rnorm(4,-3,0.15), rnorm(4,3,0.15), -3.1, -2.9, rnorm(4,3,0.15), rnorm(4,-3,0.15), 3.1, 2.9), PC2 = rnorm(20, 0, 0.15), vision_predicted_label = c(rep("Packera aurea",4), rep("Packera obovata",4), "Packera aurea", "Packera aurea", rep("Packera obovata",4), rep("Packera aurea",4), "Packera obovata", "Packera obovata"), c_error = c(rep(0.05,4), rep(0.92,4), 0.03, 0.10, rep(0.05,4), rep(0.92,4), 0.03, 0.10), stringsAsFactors = FALSE)
            w_ap <- compute_empirical_bayes_authority_weights(df_eb, mode = "active_passive"); w_cp <- compute_empirical_bayes_authority_weights(df_eb, mode = "continuous_prior_posterior")
            ds_ok <- (w_ap[10L] == 0 && w_ap[20L] == 0 && abs(mean(w_ap[w_ap > 0]) - 1.0) < 1e-5 && mean(w_ap[df_eb$identifiedBy == "Dr. Reliable Specialist"]) > mean(w_ap[df_eb$identifiedBy == "Noisy Generalist"]) && all(w_cp >= 0.5 - 1e-9 & w_cp <= 3.0 + 1e-9) && mean(w_cp[df_eb$identifiedBy == "Dr. Reliable Specialist"]) > mean(w_cp[df_eb$identifiedBy == "Noisy Generalist"]))

            df_t1b <- data.frame(catalogNumber = paste0("T1B_", 1:20), plant_individual_id = 0L, species_standardized = "Packera dubia", determiner_tier = c(rep("Tier_1_Gold", 16L), "Tier_2_Silver", "Tier_2_Silver", "Tier_1b_Author_Hypothesis", "Tier_1b_Author_Hypothesis"), stateProvince = c(rep("NC", 18L), "AL", "GA"), decimalLatitude = c(rep(35.91, 18L), 33.52, 32.84), decimalLongitude = c(rep(-79.05, 18L), -86.81, -83.63), morph_tier_source = "Basal_Rosette", PC1 = rnorm(20L, 0, 0.15), PC2 = rnorm(20L, 0, 0.15), stringsAsFactors = FALSE)
            anc_reg <- select_adaptive_reference_anchors(df_t1b, feature_matrix = as.matrix(df_t1b[, c("PC1","PC2")]), taxon_col = "species_standardized")
            w_reg <- compute_authority_precision_weights(df_t1b, active_mask = anc_reg$active_mask)
            t1b_ok <- all(.standardize_determiner_tier_vec(df_t1b)[19:20] == "Tier_1b_Author_Hypothesis") && !any(anc_reg$active_mask[17:18]) && all(anc_reg$active_mask[19:20]) && all(w_reg[17:18] == 0) && mean(w_reg[1:16]) > mean(w_reg[19:20]) && all(w_reg[19:20] > 0)

            set.seed(104); taxa5 <- paste0("Packera sp", LETTERS[1:5]); c5 <- rbind(c(-4,0,0,0), c(4,0,0,0), c(0,4,0,0), c(0,-2,3,-4.5), c(0,-2,3,4.5))
            df5 <- do.call(rbind, lapply(1:5, function(g) data.frame(catalogNumber = sprintf("G%d_%02d", g, 1:14), plant_individual_id = 1L, species_standardized = taxa5[g], determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", PC1 = c5[g,1]+rnorm(14,0,0.18), PC2 = c5[g,2]+rnorm(14,0,0.18), PC3 = c5[g,3]+rnorm(14,0,0.18), PC4 = c5[g,4]+rnorm(14,0,0.18), stringsAsFactors = FALSE)))
            anc5 <- select_adaptive_reference_anchors(df5, feature_matrix = as.matrix(df5[, paste0("PC",1:4)]), taxon_col = "species_standardized", mahal_q_gold_silver = 0.95)
            cda5 <- run_canonical_discriminant_analysis(df5, feature_cols = paste0("PC",1:4), target_taxa = taxa5)
            kfull_ok <- identical(as.logical(cda5$is_active), as.logical(anc5$active_mask)) && cda5$num_canonical_axes == 4L && mean(cda5$predicted_taxon[df5$species_standardized == "Packera spD"] == "Packera spD") >= 0.90 && mean(cda5$predicted_taxon[df5$species_standardized == "Packera spE"] == "Packera spE") >= 0.90

            # 3. Subspace (|r|<0.75 pruning, PC4 lobing rescue, broken-stick sort, deflated Horn PA, bimodal & heterotypic clustering masks, fast PERMANOVA)
            set.seed(123); s_v <- runif(60, 0.35, 0.95)
            df_sc <- data.frame(solidity_std = as.numeric(scale(s_v)), q25_solidity_std = as.numeric(scale(s_v + rnorm(60,0,0.02))), dissection_index_std = as.numeric(scale(1/sqrt(s_v) + rnorm(60,0,0.35))), within_rosette_efa_dispersion_std = as.numeric(scale(rnorm(60))))
            kept_sc <- prune_collinear_dissection_scalars(df_sc, character(0), names(df_sc), rep(TRUE, 60L), rep(c("SpA","SpB"), each = 30L), max_r = 0.75)
            tx_s <- rep(c("Packera anonyma","Packera dubia","Packera obovata"), each = 24L); lob_s <- ifelse(tx_s == "Packera anonyma", 1.8, -0.9) + rnorm(72, 0, 0.35)
            sel_lob <- select_morphometric_subspace(cbind(PC1 = rnorm(72,0,4), PC2 = rnorm(72,0,3), PC3 = rnorm(72,0,0.55), PC4 = 0.35*lob_s, PC5 = rnorm(72,0,0.25)), group_vec = tx_s, aux_df = data.frame(dissection_index = 1.6 + 0.4*lob_s, solidity = 0.75 - 0.12*lob_s))
            set.seed(404L); sel_bs <- .select_morphometric_subspace_core(cbind(PC1 = rnorm(60,0,0.10), PC2 = rnorm(60,0,0.12), PC3 = rnorm(60,0,4.0), PC4 = rnorm(60,0,0.05)), min_p = 2L)
            set.seed(202612L)
            sel_hier <- suppressMessages(select_morphometric_subspace(cbind(PC1=rnorm(60,0,9), PC2=rnorm(60,0,3.8), PC3=rnorm(60,0,2), PC4=rnorm(60,0,0.5), PC5=rnorm(60,0,0.5), PC6=rnorm(60,0,0.5), PC7=rnorm(60,0,0.5), PC8=rnorm(60,0,0.5)), min_p = 2L, allow_supervised_f = FALSE))
            X_pl <- cbind(matrix(rnorm(360,0,4), 60L, 6L), matrix(rnorm(120,0,0.03), 60L, 2L)); colnames(X_pl) <- paste0("PC", 1:8)
            sel_plat <- suppressMessages(select_morphometric_subspace(X_pl, min_p = 2L, allow_supervised_f = FALSE))

            set.seed(707L)
            df_mm <- rbind(data.frame(catalogNumber = paste0("MM_A_", 1:24), plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.89, PC1 = rnorm(24,-2.6,0.18), PC2 = rnorm(24,0.2,0.18), ECT_PC1 = rnorm(24,-2.2,0.18), ECT_PC2 = rnorm(24,0.1,0.18), stringsAsFactors = FALSE), data.frame(catalogNumber = paste0("MM_B_", 1:6), plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.88, PC1 = rnorm(6,3.4,0.18), PC2 = rnorm(6,-1.6,0.18), ECT_PC1 = rnorm(6,2.9,0.18), ECT_PC2 = rnorm(6,-1.2,0.18), stringsAsFactors = FALSE))
            anc_mm <- select_adaptive_reference_anchors(df_mm, feature_matrix = as.matrix(df_mm[, c("PC1","PC2","ECT_PC1","ECT_PC2")]), taxon_col = "species_standardized")
            df_het <- rbind(df_mm[1:10, , drop = FALSE], data.frame(catalogNumber = "NY00232445", plant_individual_id = 0L, species_standardized = "Packera aurea", determiner_tier = "Tier_1_Gold", morph_tier_source = "Basal_Rosette", solidity = 0.86, PC1 = 2.8, PC2 = -1.1, ECT_PC1 = 2.4, ECT_PC2 = -0.9, stringsAsFactors = FALSE))
            df_het$type_status <- c("Holotype of Packera aurea", rep("", 9L), "Holotype of Senecio alabamensis"); df_het$concept_synonymy_status <- c(rep("Sensu_Stricto", 10L), "Heterotypic_Synonym")
            anc_het <- select_adaptive_reference_anchors(df_het, feature_matrix = as.matrix(df_het[, c("PC1","PC2")]), taxon_col = "species_standardized")

            Xp <- matrix(rnorm(360), 90L, 4L); gp <- factor(rep(c("E1","E2","E3"), each = 30L)); Xp[31:60, 1] <- Xp[31:60, 1] + 1.4
            fp <- fast_euclidean_permanova_trace(Xp, gp, permutations = 49L, seed = 7L); vp <- vegan::adonis2(Xp ~ gp, permutations = 49L, method = "euclidean")

            # 4. Spatial gathering demes + deme-CV zero-imputation-leakage + LODO/organ-block 1-vs-4 parity & native GMM floor
            df_dm <- data.frame(catalogNumber = c("SH1","SH1","SH2","SH3","SH_ISO"), plant_individual_id = c(0L,1L,0L,0L,0L), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", authority_weight = 0.95, basal_leaf_count = c(2L,2L,4L,4L,3L), decimalLatitude = c(35.910,35.910,35.914,35.918,37.500), decimalLongitude = c(-79.050,-79.050,-79.054,-79.058,-81.200), PC1 = c(-2.6,-1.4,-2.05,-1.95,-2.1), PC2 = c(0.6,-0.4,0.12,0.08,0.1), stringsAsFactors = FALSE)
            dm_out <- assign_spatial_gathering_demes(df_dm, deme_radius_km = 10.0)
            deme_ok <- length(unique(dm_out$population_deme_id[1:4])) == 1L && dm_out$population_deme_id[5L] != dm_out$population_deme_id[1L] && all(dm_out$deme_n_specimens[1:4] == 4L) && max(abs(dm_out$PC1 - df_dm$PC1)) == 0.0

            set.seed(303L); y_cv <- rep(c(rep("Packera aurea", 4L), rep("Packera dubia", 4L)), 4L); coords_cv <- data.frame(catalogNumber = sprintf("CV_%02d", 1:32), cv_deme_id = rep(c("D1","D2","D3","D4"), each = 8L), stringsAsFactors = FALSE)
            X_cln <- cbind(PC1 = ifelse(y_cv == "Packera aurea", -2.5, 2.5) + rnorm(32,0,0.25), PC2 = rnorm(32,0,0.35), PC3 = rnorm(32,0,0.35), V_aux = rnorm(32,0,0.35))
            X_cln[c(2L,3L), c("PC2","PC3","V_aux")] <- NA_real_; X_cln[c(10L,11L), "PC3"] <- NA_real_; X_cand_cln <- cbind(X_cln, V_noise = rnorm(32,0,0.35)); X_cand_cln[2L, "V_noise"] <- NA_real_
            X_spk <- X_cln; X_spk[1L, c("PC2","PC3","V_aux")] <- 9e6; X_cand_spk <- X_cand_cln; X_cand_spk[1L, c("PC2","PC3","V_aux","V_noise")] <- 9e6; X_pc1_spk <- X_cln; X_pc1_spk[1L, "PC1"] <- 9e6
            acc_cln <- as.numeric(compute_weighted_shrinkage_cda_loocv(X_cln, y_cv, coords_df = coords_cv, X_cand = X_cand_cln, allow_supervised_f = TRUE, trim_fold_outliers = TRUE))
            acc_spk <- as.numeric(compute_weighted_shrinkage_cda_loocv(X_spk, y_cv, coords_df = coords_cv, X_cand = X_cand_spk, allow_supervised_f = TRUE, trim_fold_outliers = TRUE))
            acc_tr <- as.numeric(compute_weighted_shrinkage_cda_loocv(X_pc1_spk, y_cv, coords_df = coords_cv, allow_supervised_f = TRUE, trim_fold_outliers = TRUE))
            acc_ntr <- as.numeric(compute_weighted_shrinkage_cda_loocv(X_pc1_spk, y_cv, coords_df = coords_cv, allow_supervised_f = TRUE, trim_fold_outliers = FALSE))
            acc_uns <- as.numeric(compute_weighted_shrinkage_cda_loocv(X_cln, y_cv, coords_df = coords_cv, X_cand = X_cand_cln, allow_supervised_f = FALSE, trim_fold_outliers = TRUE))

            set.seed(42); n_sp <- 64L; n_tot <- n_sp * 2L + 2L
            sp_l <- c(rep("Packera aurea", n_sp), rep("Packera anonyma", n_sp), "Packera aurea", "Packera aurea")
            tier_l <- c(rep("Tier_1_Gold", 34L), rep("Tier_3_Bronze", 30L), rep("Tier_1_Gold", 34L), rep("Tier_3_Bronze", 30L), "Reassigned_Passive", "Tier_3_Bronze")
            X_l <- rbind(matrix(rnorm(n_sp * 8L, 0, 0.4), n_sp, 8L), matrix(rnorm(n_sp * 8L, 5, 0.4), n_sp, 8L), matrix(rnorm(16L, 5, 0.2), 2L, 8L))
            colnames(X_l) <- c("PC1","PC2","ECT_PC1","ECT_PC2","cauline_solidity_med","phyllary_tip_melanism_l","involucre_height_mm","log_centsize_mm")
            X_raw_l <- X_l; X_raw_l[n_tot, 3:8] <- NA_real_
            df_l <- data.frame(catalogNumber = paste0("CAT_", 1:n_tot), species_standardized = sp_l, determiner_tier = tier_l, is_reassigned_inbound = c(rep(FALSE, n_tot - 2L), TRUE, FALSE), is_type_specimen = FALSE, is_primary_duplicate = TRUE, spatial_balance_weight = 1.0, stringsAsFactors = FALSE)
            for (cn in colnames(X_l)) df_l[[cn]] <- X_raw_l[, cn]
            act_l <- select_adaptive_reference_anchors(df_l, feature_matrix = X_l, min_gold_pure = 10L)
            eb_wl <- max(compute_empirical_bayes_authority_weights(df_l, mode = "active_passive", anchor_info = act_l)[n_tot - 1L], compute_empirical_bayes_authority_weights(df_l, mode = "continuous_prior_posterior", anchor_info = act_l)[n_tot - 1L])
            ai_l <- which(act_l$active_mask); gl_l <- c("Packera anonyma", "Packera aurea"); ya_l <- sp_l[ai_l]; wa_l <- rep(1.0, length(ai_l))
            gm_l <- rbind(colMeans(X_l[ai_l[ya_l == gl_l[1L]], , drop = FALSE]), colMeans(X_l[ai_l[ya_l == gl_l[2L]], , drop = FALSE])); rownames(gm_l) <- gl_l; colnames(gm_l) <- colnames(X_l)
            tgt_l <- ifelse(seq_len(n_tot) >= (n_tot - 1L), "Packera anonyma", sp_l)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
            l1 <- compute_observed_subset_lodo_d2_r(X_l, X_raw_l, ai_l, ya_l, wa_l, gl_l, gm_l, diag(0.25, 8L), sp_l, paste0("D_", seq_along(ai_l)), setNames(c(34, 34), gl_l))
            b1 <- compute_organ_block_concordance_r(df_l, ai_l, ya_l, wa_l, gl_l, sp_l, tgt_l)
            Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
            l4 <- compute_observed_subset_lodo_d2_r(X_l, X_raw_l, ai_l, ya_l, wa_l, gl_l, gm_l, diag(0.25, 8L), sp_l, paste0("D_", seq_along(ai_l)), setNames(c(34, 34), gl_l))
            b4 <- compute_organ_block_concordance_r(df_l, ai_l, ya_l, wa_l, gl_l, sp_l, tgt_l)
            sub_fl <- data.frame(determiner_tier = c(rep("Tier_2_Silver", 13L), rep("Reassigned_Passive", 5L)), is_reassigned_inbound = c(rep(FALSE, 13L), rep(TRUE, 5L)), stringsAsFactors = FALSE)
            cl_in <- c(rep(1L, 12L), rep(2L, 6L)); X_fl <- rbind(matrix(rnorm(36L, 0, 0.3), 12L, 3L), matrix(rnorm(18L, 3, 0.3), 6L, 3L))
            fl_res <- enforce_native_gmm_cluster_floor_r(sub_fl, X_fl, cl_in, rep(0.05, 18L), cbind(ifelse(cl_in == 1L, 0.95, 0.05), ifelse(cl_in == 2L, 0.95, 0.05)), 2L, "VEE", min_native_n = 4L, min_native_frac = 0.50)

            res <- list(
              epa = ifelse(is.na(epa_vec), "NA", epa_vec), epa_disk_ok = epa_disk_ok, man1_ok = man1_ok,
              rg_cond = as.character(rg2$model_conditioning[1L]), rg_perm_p = as.numeric(rg2$perm_p[1L]), has_unbiased_d = "mahalanobis_d_unbiased" %in% names(man2$pairwise_table),
              cfg_ok = abs(w_cfg$tier_0_type - 3.5) < 1e-6 && abs(w_cfg$silver_max_pool_share - 0.35) < 1e-6,
              spw_ok = abs(spw[4L] - 1.0) < 1e-6 && abs(spw[5L] - 1.0) < 1e-6 && spw[3L] > spw[1L],
              con_ok = con_ok, ds_ok = ds_ok, t1b_ok = t1b_ok, kfull_ok = kfull_ok,
              prune_ok = !all(c("solidity_std","q25_solidity_std") %in% kept_sc) && ("within_rosette_efa_dispersion_std" %in% kept_sc),
              sel_lob_ok = ("PC4" %in% sel_lob) && (length(sel_lob) <= 8L), sel_bs_ok = ("PC3" %in% sel_bs),
              sel_hier = as.character(sel_hier), sel_plat = as.character(sel_plat),
              mm_ok = sum(anc_mm$active_mask[25:30]) >= 5L && !isTRUE(anc_het$active_mask[11L]) && isTRUE(anc_het$clustering_active_mask[11L]),
              perm_ok = abs(fp$R2 - vp$R2[1L]) < 1e-8 && abs(fp$F - vp$F[1L]) < 1e-8,
              deme_ok = deme_ok, cv_ok = all(c(acc_cln, acc_spk, acc_tr, acc_uns) >= 0.85) && acc_tr > acc_ntr,
              lodo = list(reass_in_anchor = act_l$active_mask[n_tot - 1L], reass_tier = act_l$anchor_tier_source[n_tot - 1L], reass_eb = eb_wl, inc_df = l1$self_df[n_tot], full_df = l1$self_df[1L], inc_blk = b1$n_observed_organ_blocks[n_tot], full_blk = b1$n_observed_organ_blocks[1L], lodo_eq = identical(l1$self_d2, l4$self_d2) && identical(l1$self_df, l4$self_df), blk_eq = identical(b1$n_concordant_organ_blocks, b4$n_concordant_organ_blocks), floor_m = fl_res$merged_any, floor_k = fl_res$best_k)
            )
            jsonlite::write_json(res, "{cls.json_out.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        env = {**os.environ, "PLANTMATICS_DB_PATH": str(cls.db_p), "PACKERA_DB_PATH": str(cls.db_p), "RUN_ID": "run_s04_concept_rdb"}
        proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step04", cwd=PROJECT_ROOT, env=env, skip_figures=True)
        if proc.returncode != 0 or not cls.json_out.exists():
            raise RuntimeError(f"Batched Step 04 anchors/subspace Warm-R failed:\n{proc.stderr}\n{proc.stdout}")
        cls.data = json.loads(cls.json_out.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()

    def test_epa_manova_authority_concepts_dawid_skene_and_k_full_cda(self) -> None:
        d = self.data
        self.assertEqual(d["epa"], ["Piedmont", "Middle_Atlantic_Coastal_Plain", "Southeastern_Plains", "South_Central_Plains", "Piedmont", "NA", "NA"])
        self.assertTrue(all(bool(d[k]) for k in ("epa_disk_ok", "man1_ok", "has_unbiased_d", "cfg_ok", "spw_ok", "con_ok", "ds_ok", "t1b_ok", "kfull_ok")))
        self.assertTrue(d["rg_cond"] == "conditioned_on_species" and float(d["rg_perm_p"]) < 0.05)

    def test_subspace_horn_pa_demes_and_lodo_organ_block_1vs4_parity(self) -> None:
        d, ld = self.data, self.data["lodo"]
        self.assertTrue(all(bool(d[k]) for k in ("prune_ok", "sel_lob_ok", "sel_bs_ok", "mm_ok", "perm_ok", "deme_ok", "cv_ok")))
        self.assertEqual((d["sel_hier"], d["sel_plat"]), (["PC1", "PC2", "PC3"], ["PC1", "PC2", "PC3", "PC4", "PC5", "PC6"]))
        self.assertTrue((not bool(ld["reass_in_anchor"])) and ld["reass_tier"] == "Reassigned_Passive" and abs(float(ld["reass_eb"])) < 1e-6)
        self.assertEqual((int(ld["inc_df"]), int(ld["full_df"]), int(ld["inc_blk"])), (2, 8, 1))
        self.assertTrue(int(ld["full_blk"]) >= 4 and bool(ld["lodo_eq"]) and bool(ld["blk_eq"]) and bool(ld["floor_m"]) and int(ld["floor_k"]) == 1)


if __name__ == "__main__":
    unittest.main()
