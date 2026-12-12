#!/usr/bin/env python3
"""Consolidated Step 05 Python + Warm-R tests for layer hygiene, MEM decoupling, type/basionym controls, circular phenology, and SQLite."""

from __future__ import annotations

import json
import math
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import persist_spatial_rf_predictions
from plantmatics.core.db.schema.db_schema import PLANTMATICS_SCHEMA_USER_VERSION
from plantmatics.ecology.layers import download_geochem_wetland_layers as dl_geochem
from plantmatics.ecology.layers.repair_environmental_cache import _classify_outcrop_row
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

RUN_PY, RUN_R = "run_s05_hyg_py", "run_s05_hyg_r"


def _seed_step05_db(tmp_p: Path) -> Path:
    db_path = tmp_p / "step05_hygiene.sqlite"
    conn = open_cloned_test_db(db_path)
    try:
        v_r, p_r, ph_r = [], [], []
        for idx in range(1, 9):
            cat = f"S05_{idx:02d}"
            lat, lon = round(32.0 + (idx - 1) * (10.0 / 7.0), 4), round(-84.0 + (idx - 1) * (8.0 / 7.0), 4)
            v_r.append((cat, "NCU", "Packera dubia", "Packera dubia", "Tier_1_Gold", "", "", "Accepted_Sensu_Stricto", lat, lon, 100.0, round(90.0 + 4.0 * (lat - 32.0), 1), 1, 0, 0))
            p_r.append((cat, 0)); ph_r.append((cat, 0, "Peak_Anthesis", 3, 5, 1))
        for cat, lat, lon, doy in (("PY_RT_01", 35.80, -79.10, 110.0), ("R_RT_01", 35.82, -79.12, 112.0)):
            v_r.append((cat, "NCU", "Packera dubia", "Packera dubia", "Tier_1_Gold", "Holotype", "Cineraria dubia", "Homotypic_Synonym", lat, lon, 120.0, doy, 1, 0, 0))
            p_r.append((cat, 0))
        with conn:
            conn.executemany("INSERT INTO pipeline_runs (run_id) VALUES (?);", [(RUN_PY,), (RUN_R,)])
            conn.executemany("INSERT INTO vouchers (catalogNumber,institutionCode,scientificName,species_standardized,determiner_tier,type_status,typified_basionym,concept_synonymy_status,decimalLatitude,decimalLongitude,coordinateUncertainty,doy,is_primary_duplicate,is_centroid_or_inst_coord,is_open_or_hybrid_concept) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?);", v_r)
            conn.executemany("INSERT INTO plant_individuals (catalogNumber,plant_individual_id) VALUES (?,?);", p_r)
            conn.executemany("INSERT INTO voucher_reproductive_phenology (catalogNumber,plant_individual_id,voucher_phenological_state,n_anthesis,total_capitula,is_verified_anthesis) VALUES (?,?,?,?,?,?);", ph_r)
            conn.executemany("INSERT INTO run_active_cohort (run_id,catalogNumber,plant_individual_id,species_standardized,determiner_tier,type_status,is_type_specimen,authority_weight,spatial_balance_weight) VALUES (?,?,?,?,?,?,?,?,?);", [(RUN_PY, "PY_RT_01", 0, "Packera dubia", "Tier_1_Gold", "Holotype", 1, 1.0, 1.0), (RUN_R, "R_RT_01", 0, "Packera dubia", "Tier_1_Gold", "Holotype", 1, 1.0, 1.0)])
            conn.executemany("INSERT INTO taxon_backbone_profiles (species_standardized,target_genus,basionym_name,homotypic_synonyms_json,heterotypic_synonyms_json,nwpl_indicator_code,nwpl_wetland_score) VALUES (?,'Packera',?,?,?,?,?);", [("Packera aurea", "Senecio aureus", '["Packera aurea"]', "[]", "FACW", 0.75), ("Packera serpenticola", "Packera serpenticola", "[]", '["Senecio smallii var. serpentinus"]', "FACU", 0.25), ("Packera anonyma", "Senecio anonymus", "[]", "[]", "UPL", 0.0)])
            conn.executemany("INSERT INTO environmental_cache (lat_lon_key,latitude,longitude,topo_twi_30m,soil_ca_mg_molar_ratio,soil_ultramafic_ni_cr_index,soil_carbonate_c_pct,is_nwi_wetland,nwi_wetland_system,nwi_wetland_dist_m) VALUES (?,?,?,?,?,?,?,?,?,?);", [("36.45000_-81.48000", 36.45, -81.48, 12.0, 4.2, 0.1, 2.8, 1, "PEM1A", 5.0), ("35.08000_-83.62000", 35.08, -83.62, 4.0, 0.05, 2.5, 0.02, 0, "UPL", 250.0), ("36.00000_-79.00000", 36.00, -79.00, 7.0, 2.6, 0.2, 1.9, 0, "UPL", 400.0)])
    finally:
        conn.close()
    return db_path


class TestStep05LayerHygiene(unittest.TestCase):
    """Consolidated Step 05 layer hygiene, MEM decoupling, basionym controls, circular phenology, and SQLite tests."""

    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="t_s05_hyg_")
        cls.tmp_p = Path(cls._tmp_dir.name)
        cls.db_path = _seed_step05_db(cls.tmp_p)
        cls.data: dict = {}
        cls.r_err: str | None = None
        if not rscript_available():
            return
        out_json = cls.tmp_p / "s05_hyg.json"
        r_file = cls.tmp_p / "run_s05_hyg.R"
        r_file.write_text(
            f"""
            suppressPackageStartupMessages({{ library(jsonlite); library(terra); library(DBI); library(RSQLite) }})
            if (!exists("parse_herbarium_habitat_text", mode = "function")) source("plantmatics/ecology/edaphic/step05_habitat_text_utils.R")
            if (!exists("evaluate_step07_hydro_edaphic_and_basionym_guards", mode = "function")) source("plantmatics/ecology/edaphic/edaphic_geochem_wetland_utils.R")
            tmp_r <- "{cls.tmp_p.as_posix()}"; db_p <- "{cls.db_path.as_posix()}"
            res <- list()

            # 1. DS-801 audit-only, 300m bedrock cap (80x80 @ ~45m/cell), 1000m microtopography/NWI gate + DEM HLI/TWI, POLARIS & hardpan ignore, smooth indices, & MEM decoupling
            set.seed(101L); sp1 <- rep(c("Packera serpenticola", "Packera aurea"), each = 10L)
            df_x <- compute_derived_habitat_predictors(data.frame(catalogNumber = sprintf("DS_%02d", 1:20), species_standardized = sp1, determiner_tier = "Tier_1_Gold", latitude = c(seq(35, 35.4, length.out = 10), seq(36, 36.4, length.out = 10)), longitude = c(seq(-83.8, -83.4, length.out = 10), seq(-81.6, -81.2, length.out = 10)), coordinateUncertaintyInMeters = 150, fine_soil_ph = c(rnorm(10, 6.4, 0.2), rnorm(10, 5.4, 0.2)), ilr_texture_1 = rnorm(20, 0.1, 0.3), ilr_texture_2 = rnorm(20, -0.1, 0.2), topo_slope_deg = rnorm(20, 8, 2), bio1_temp_mean = c(rnorm(10, 14, 0.4), rnorm(10, 12.2, 0.4)), bio12_precip_annual = rnorm(20, 1350, 45), soil_ca_mg_molar_ratio = c(rnorm(10, 0.12, 0.02), rnorm(10, 3.6, 0.3)), soil_ultramafic_ni_cr_index = c(rnorm(10, 2.5, 0.2), rnorm(10, 0.2, 0.05)), soil_carbonate_c_pct = c(rnorm(10, 0.04, 0.01), rnorm(10, 2.1, 0.2)), stringsAsFactors = FALSE))
            cds <- discover_candidate_eco_predictors(df_x, include_pheno = FALSE); srf_ds <- compute_spatial_rf_mems(df_x, c(cds, "ultramafic_calcareous_gradient"), n_trees = 40L)
            df_xi <- df_x; df_xi$species_standardized <- "Packera dubia"; rag_ds <- resolve_analysis_group(df_xi, intraspecific_mode = TRUE, primary_env_vars = c(cds, "ultramafic_calcareous_gradient"))

            bd1 <- file.path(tmp_r, "bd1"); bd2 <- file.path(tmp_r, "bd2"); dir.create(file.path(bd1, "solus_100m"), recursive = TRUE); dir.create(file.path(bd2, "solus_100m"), recursive = TRUE)
            rbd1 <- terra::rast(xmin = -80.02, xmax = -79.98, ymin = 35.98, ymax = 36.02, nrows = 80, ncols = 80, crs = "EPSG:4326"); terra::values(rbd1) <- 180.0; rbd2 <- rbd1
            rbd1[terra::cellFromXY(rbd1, cbind(-80.0010, 36.0))] <- 15.0; rbd1[terra::cellFromXY(rbd1, cbind(-80.0061, 36.0))] <- 10.0; rbd2[terra::cellFromXY(rbd2, cbind(-80.0061, 36.0))] <- 10.0
            terra::writeRaster(rbd1, file.path(bd1, "solus_100m", "anylithicdpt_cm_p.tif"), overwrite = TRUE); terra::writeRaster(rbd2, file.path(bd2, "solus_100m", "anylithicdpt_cm_p.tif"), overwrite = TRUE)
            dbdin <- data.frame(catalogNumber = "BD_01", latitude = 36.0, longitude = -80.0, coordinateUncertaintyInMeters = 900.0, stringsAsFactors = FALSE)
            bdo1 <- extract_uncertainty_buffered_predictors(dbdin, env_dir = bd1, demo = FALSE); bdo2 <- extract_uncertainty_buffered_predictors(dbdin, env_dir = bd2, demo = FALSE)

            mic_e <- file.path(tmp_r, "mic_e"); dir.create(file.path(mic_e, "dem_3dep_30m"), recursive = TRUE)
            rdem <- terra::rast(xmin = -80.04, xmax = -79.96, ymin = 35.96, ymax = 36.04, nrows = 100, ncols = 100, crs = "EPSG:4326"); xyd <- terra::xyFromCell(rdem, seq_len(terra::ncell(rdem)))
            terra::values(rdem) <- 200 + 35 * sin((xyd[, 1] + 80) * 60) + 25 * cos((xyd[, 2] - 36) * 60); terra::writeRaster(rdem, file.path(mic_e, "dem_3dep_30m", "t3d.tif"), overwrite = TRUE)
            dmic <- data.frame(catalogNumber = sprintf("MIC_%d", 1:5), latitude = c(35.98, 35.99, 36.00, 36.01, 36.02), longitude = c(-80.02, -80.01, -80.00, -79.99, -79.98), coordinateUncertaintyInMeters = c(120, 250, 800, 1500, NA_real_), soil_ph = seq(5.2, 6.0, by = 0.2), soil_sand = seq(40, 48, by = 2), soil_clay = seq(20, 28, by = 2), soil_silt = seq(40, 24, by = -4), is_nwi_wetland = 1L, nwi_wetland_system = "PEM1A", nwi_wetland_dist_m = c(5, 10, 8, 12, 15), stringsAsFactors = FALSE)
            dtd <- extract_micro_topography_3dep(dmic, env_dir = mic_e, demo = FALSE); dwsi <- enrich_geochem_wetland_predictors(dtd, env_dir = mic_e)
            ccsv <- file.path(mic_e, "fg_cache.csv"); dc1 <- load_and_update_fine_grain_cache(dmic, env_dir = mic_e, demo = FALSE, cache_path = ccsv)
            mc2 <- capture.output({{ dc2 <- load_and_update_fine_grain_cache(dmic, env_dir = mic_e, demo = FALSE, cache_path = ccsv) }}, type = "message")

            dem_e <- file.path(tmp_r, "dem_v"); dir.create(file.path(dem_e, "dem_3dep_30m"), recursive = TRUE)
            rd2 <- terra::rast(xmin = -79.2, xmax = -78.8, ymin = 35.4, ymax = 35.8, nrows = 80, ncols = 80, crs = "EPSG:4326"); xyd2 <- terra::xyFromCell(rd2, seq_len(terra::ncell(rd2)))
            terra::values(rd2) <- 200 + 1800 * abs(xyd2[, 1] + 79) + 400 * (xyd2[, 2] - 35.4); terra::writeRaster(rd2, file.path(dem_e, "dem_3dep_30m", "N35W080.tif"), overwrite = TRUE)
            dvo <- extract_micro_topography_3dep(data.frame(catalogNumber = c("VF", "WF", "EF"), latitude = 35.55, longitude = c(-79.00, -78.95, -79.05), stringsAsFactors = FALSE), env_dir = dem_e, demo = FALSE)

            pol_e <- file.path(tmp_r, "pol_e"); dir.create(file.path(pol_e, "polaris_30m"), recursive = TRUE); dir.create(file.path(pol_e, "solus_100m"), recursive = TRUE)
            rpl <- terra::rast(xmin = -80.04, xmax = -79.96, ymin = 35.96, ymax = 36.04, nrows = 30, ncols = 30, crs = "EPSG:4326"); terra::values(rpl) <- 8.4; rsl <- rpl; terra::values(rsl) <- 510.0
            rlt <- rpl; terra::values(rlt) <- 175.0; rpn <- rpl; terra::values(rpn) <- 22.0
            terra::writeRaster(rpl, file.path(pol_e, "polaris_30m", "ph_0_5.tif"), overwrite = TRUE); terra::writeRaster(rsl, file.path(pol_e, "solus_100m", "ph1to1h2o_0_cm_p.tif"), overwrite = TRUE)
            terra::writeRaster(rlt, file.path(pol_e, "solus_100m", "anylithicdpt_cm_p.tif"), overwrite = TRUE); terra::writeRaster(rpn, file.path(pol_e, "solus_100m", paste0("resdept_", "all_cm_p.tif")), overwrite = TRUE)
            po1 <- extract_polaris_and_solus_predictors(data.frame(catalogNumber = "P1", latitude = 36.0, longitude = -80.0, coordinateUncertaintyInMeters = 100.0, polaris_ph_30m = 8.4, stringsAsFactors = FALSE), env_dir = pol_e, demo = FALSE)
            pob <- extract_uncertainty_buffered_predictors(data.frame(catalogNumber = "P1", latitude = 36.0, longitude = -80.0, coordinateUncertaintyInMeters = 200.0, stringsAsFactors = FALSE), env_dir = pol_e, demo = FALSE)

            # Smooth LOI / WSI parity, SSURGO pcts, Natric non-bedrock, point-mass exemption, habitat text, coastal/Canadian cache, & MEM decoupling
            loi_e <- file.path(tmp_r, "loi_e"); dir.create(file.path(loi_e, "solus_100m"), recursive = TRUE)
            rle <- terra::rast(xmin = -82, xmax = -78, ymin = 34, ymax = 38, nrows = 32, ncols = 32, crs = "EPSG:4326"); xyl <- terra::xyFromCell(rle, seq_len(terra::ncell(rle)))
            rb1 <- rle; terra::values(rb1) <- 18 - 0.8 * (xyl[, 2] - 34); names(rb1) <- "bio1_temp_mean"; rb12 <- rle; terra::values(rb12) <- 1100 + 40 * (xyl[, 1] + 82); names(rb12) <- "bio12_precip_annual"
            rbdl <- rle; terra::values(rbdl) <- 20 + 40 * (xyl[, 1] + 82); names(rbdl) <- "anylithicdpt"; rcfl <- rle; terra::values(rcfl) <- 60 - 12 * (xyl[, 1] + 82); names(rcfl) <- "fragvol"
            terra::writeRaster(rb1, file.path(loi_e, "wc2.1_bio_1.tif"), overwrite = TRUE); terra::writeRaster(rb12, file.path(loi_e, "wc2.1_bio_12.tif"), overwrite = TRUE)
            terra::writeRaster(rbdl, file.path(loi_e, "solus_100m", "anylithicdpt_cm_p.tif"), overwrite = TRUE); terra::writeRaster(rcfl, file.path(loi_e, "solus_100m", "fragvol_5_cm_p.tif"), overwrite = TRUE)
            ptsl <- terra::vect(data.frame(longitude = seq(-81.5, -78.5, length.out = 8), latitude = seq(34.5, 37.5, length.out = 8)), geom = c("longitude", "latitude"), crs = "EPSG:4326")
            dloi <- compute_derived_habitat_predictors(data.frame(catalogNumber = paste0("L", 1:8), longitude = seq(-81.5, -78.5, length.out = 8), latitude = seq(34.5, 37.5, length.out = 8), coordinateUncertaintyInMeters = 120, fine_bedrock_depth_cm = as.numeric(terra::extract(rbdl, ptsl)[[2L]]), fine_cfvo_pct = as.numeric(terra::extract(rcfl, ptsl)[[2L]]), bio1_temp_mean = as.numeric(terra::extract(rb1, ptsl)[[2L]]), bio12_precip_annual = as.numeric(terra::extract(rb12, ptsl)[[2L]]), is_rock_outcrop = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE), is_nwi_wetland = c(1L, 1L, 0L, 0L, 1L, 0L, 0L, 0L), nwi_wetland_system = c("PEM1A", "PFO1A", "UPL", "UPL", "PSS1C", "UPL", "UPL", "UPL"), nwi_wetland_dist_m = c(0, 25, 300, 450, 10, 180, 500, 600), topo_twi_30m = c(11.5, 10, 5.2, 4.5, 10.8, 6, 4.8, 4), stringsAsFactors = FALSE))
            rloi <- as.numeric(terra::extract(.build_regional_sdm_raster_stack(dloi, env_dir = loi_e, kept_vars = c("bio1_temp_mean", "bio12_precip_annual", "lithic_outcrop_index"), demo = FALSE)[["lithic_outcrop_index"]], ptsl)[[2L]])
            eloi <- 0.80 * pmin(1, pmax(0, 1 - log1p(pmax(dloi$fine_bedrock_depth_cm, 0)) / log1p(200))) + 0.20 * (log1p(pmax(dloi$fine_cfvo_pct, 0)) / log1p(100))
            trng <- range(dloi$topo_twi_30m); ewsi <- 0.70 * ifelse(grepl("^(PEM|PFO|PSS)", dloi$nwi_wetland_system, ignore.case = TRUE), exp(-dloi$nwi_wetland_dist_m / 90), 0.45 * exp(-dloi$nwi_wetland_dist_m / 90)) + 0.30 * ((dloi$topo_twi_30m - trng[1]) / diff(trng))
            loi_fl <- compute_derived_habitat_predictors(data.frame(fine_bedrock_depth_cm = c(200, 200, 200), fine_cfvo_pct = c(35, 2, 4), ssurgo_rock_outcrop_pct = c(40, 0, 0), ssurgo_bedrock_depth_cm = c(200, 200, 200)), env_dir = file.path(tmp_r, "no_e"))$lithic_outcrop_index

            ss_t <- data.frame(gid = c(1L, 2L, 3L, 3L, 4L), mukey = c("101", "201", "301", "301", "99"), musym = c("RnC", "LoC", "WkB", "WkB", "Lf"), muname = c("Rion sandy loam", "Louisburg loamy sand", "Wake-Rock outcrop complex", "Wake-Rock outcrop complex", "Lafe-Bonn complex"), brockdepmin = c(160, 90, 18, 18, NA), aws050wta = c(6.5, 4.5, 2.2, 2.2, 6), cokey = c("1_1", "2_1", "3_1", "3_2", "99_1"), compname = c("Rion", "Louisburg", "Wake", "Rock outcrop", "Lafe"), comppct_r = c(85, 80, 65, 25, 65), compkind = c("Series", "Series", "Series", "Miscellaneous area", "Series"), majcompflag = "Yes", taxsuborder = c("Udults", "Udepts", "Udipsamments", NA, "Alfisols"), taxgreatgroup = c("Hapludults", "Dystrudepts", "Quartzipsamments", NA, "Natraqualfs"), hzdept_r = c(0, 0, 0, NA, 0), hzdepb_r = c(15, 15, 15, NA, 15), sandtotal_r = c(68, 74, 78, NA, 18), claytotal_r = c(14, 10, 7, NA, 22), ph1to1h2o_r = c(5.3, 5.1, 4.8, NA, 6.1), om_r = c(1.5, 1.4, 1.8, NA, 1.5), cec7_r = c(5.5, 4.8, 3.9, NA, 14), awc_r = c(0.11, 0.09, 0.05, NA, 0.1), resdept_r = c(NA, 90, 18, 0, 13), reskind = c("", "Paralithic bedrock", "Lithic bedrock", "Lithic bedrock", "Natric"), stringsAsFactors = FALSE)
            ass <- aggregate_ssurgo_tabular_to_points(data.frame(gid = 1:4, catalogNumber = c("R", "L", "W", "N"), latitude = 35.8, longitude = -79.1, stringsAsFactors = FALSE), ss_t)
            pmk <- screen_edaphic_point_mass_columns(cbind(fine_bedrock_depth_cm = c(rep(200, 86), seq(0, 45, length.out = 14)), lithic_outcrop_index = c(rep(0.01, 86), seq(0.65, 0.98, length.out = 14)), ssurgo_rock_outcrop_pct = c(rep(0, 86), seq(15, 85, length.out = 14)), nwi_wetland_dist_m = c(rep(0, 86), seq(50, 400, length.out = 14)), bio1_temp_mean = seq(10, 18, length.out = 100), dummy_flat = c(rep(5, 86), seq(6, 7, length.out = 14))), max_tie_frac = 0.25)
            df_ht <- data.frame(catalogNumber = paste0("H", 1:7), habitat = c("Granite flatrock outcrop depressions in thin soil", "Blackland calcareous prairie over chalk", "Coastal plain longleaf pine sandhills", "Serpentine barren ultramafic talus", "Sphagnum bog seepage fen margin", "Roadside ditch", "Roadside near Savannah, GA, Savannah National Wildlife Refuge"), locality = "", stringsAsFactors = FALSE)
            ht_c <- parse_herbarium_habitat_text(df_ht); df_ht$habitat_text_class <- ht_c; df_ht$bio1_temp_mean <- 12:18
            can_e <- file.path(tmp_r, "can_e"); dir.create(file.path(can_e, "dem_3dep_30m"), recursive = TRUE); dir.create(file.path(can_e, "solus_100m"), recursive = TRUE)
            terra::writeRaster(rlt, file.path(can_e, "dem_3dep_30m", "N35W080.tif"), overwrite = TRUE); terra::writeRaster(rlt, file.path(can_e, "solus_100m", "anylithicdpt_cm_p.tif"), overwrite = TRUE)
            ssc <- 0L; mss <- function(d_in, ...) {{ ssc <<- ssc + 1L; d_in$muname <- NA_character_; d_in$is_rock_outcrop <- FALSE; d_in$outcrop_class <- "Non-outcrop matrix"; d_in$fine_soil_ph <- NA_real_; d_in$ssurgo_ph <- NA_real_; d_in$ilr_texture_1 <- NA_real_; d_in$ilr_texture_2 <- NA_real_; d_in }}
            ccsv2 <- file.path(can_e, "can_cache.csv"); dcan <- data.frame(catalogNumber = c("COAST", "CAN"), latitude = c(34.2104, 46.5), longitude = c(-77.8868, -75.0), coordinateUncertaintyInMeters = 100, stringsAsFactors = FALSE)
            load_and_update_fine_grain_cache(dcan, env_dir = can_e, demo = FALSE, query_ssurgo_fn = mss, cache_path = ccsv2); sc1 <- ssc
            mcan <- capture.output({{ load_and_update_fine_grain_cache(dcan, env_dir = can_e, demo = FALSE, query_ssurgo_fn = mss, cache_path = ccsv2) }}, type = "message")

            set.seed(42L); sp_m <- rep(c("Packera dubia", "Packera anonyma"), each = 20L)
            df_ma <- data.frame(catalogNumber = sprintf("M_%02d", 1:40), species_standardized = sp_m, analysis_group = sp_m, determiner_tier = "Tier_1_Gold", spatial_balance_weight = 1, latitude = c(seq(34, 34.4, length.out = 20), seq(39, 39.4, length.out = 20)), longitude = c(seq(-81, -80.6, length.out = 20), seq(-80.9, -80.5, length.out = 20)), coordinateUncertaintyInMeters = 150, fine_soil_ph = rnorm(40, 5.8, 0.5), ilr_texture_1 = rnorm(40, 0, 0.6), bio1_temp_mean = rnorm(40, 14, 1), bio12_precip_annual = rnorm(40, 1250, 90), stringsAsFactors = FALSE)
            df_mb <- df_ma; df_mb$latitude[21:40] <- df_mb$latitude[21:40] + 8; df_mb$longitude[21:40] <- df_mb$longitude[21:40] + 6; df_mb$latitude[1:20] <- rev(df_mb$latitude[1:20]); df_mb$longitude[1:20] <- rev(df_mb$longitude[1:20])
            em <- c("fine_soil_ph", "ilr_texture_1", "bio1_temp_mean", "bio12_precip_annual"); srf_ma <- compute_spatial_rf_mems(df_ma, em, n_trees = 60L)
            f_fix <- as.integer(srf_ma$spatial_block_id[srf_ma$anchor_idx]); ocv <- getFromNamespace("cv_spatial", "blockCV")
            srf_mb <- tryCatch({{ utils::assignInNamespace("cv_spatial", function(...) list(folds_ids = f_fix), ns = "blockCV"); compute_spatial_rf_mems(df_mb, em, n_trees = 60L) }}, finally = utils::assignInNamespace("cv_spatial", ocv, ns = "blockCV"))
            ins <- ranger::importance(srf_ma$rf_nonspatial); er <- srf_ma$importance[srf_ma$importance$Predictor %in% names(ins), , drop = FALSE]
            res$layer <- list(
              ds_ok = sum(is.finite(df_x$ultramafic_calcareous_gradient)) == 20L && !("ultramafic_calcareous_gradient" %in% cds) && !("ultramafic_calcareous_gradient" %in% srf_ds$collinearity_screening$kept_vars) && !("ultramafic_calcareous_gradient" %in% srf_ds$importance$Predictor) && nrow(rag_ds) == 20L,
              bd_ok = identical(as.numeric(compute_uncertainty_buffer_radius(c(NA, 25, 250, 600, 3500))), c(250, 100, 250, 600, 1000)) && abs(bdo1$buffer_radius_m[1L] - 900) < 1e-6 && abs(bdo1$min_bedrock_depth_buffer_cm[1L] - 15) < 0.2 && abs(bdo2$min_bedrock_depth_buffer_cm[1L] - 180) < 0.2,
              mic_ok = identical(is.finite(dtd$topo_tpi_30m), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && identical(is.finite(dtd$topo_hli_30m), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && identical(is.finite(dtd$topo_twi_30m), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && identical(is.finite(dwsi$wetland_seepage_index), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && all(is.finite(dtd$elevation_m)) && all(is.finite(dtd$topo_slope_deg)) && all(is.finite(dtd$topo_tri_500m)) && identical(is.finite(dc1$topo_tpi_30m), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && identical(is.finite(dc2$topo_tpi_30m), c(TRUE, TRUE, TRUE, FALSE, FALSE)) && any(grepl("0 coordinates requiring refresh", mc2, fixed = TRUE)) && dvo$topo_twi_30m[1L] > dvo$topo_twi_30m[2L] && dvo$topo_tpi_30m[1L] < 0 && dvo$topo_hli_30m[2L] > dvo$topo_hli_30m[3L],
              pol_hp_ok = is.na(po1$polaris_ph_30m[1L]) && abs(po1$fine_soil_ph[1L] - 5.1) < 0.05 && abs(po1$fine_bedrock_depth_cm[1L] - 175) < 0.2 && abs(pob$min_bedrock_depth_buffer_cm[1L] - 175) < 0.2,
              idx_ok = identical(.safe_ssurgo_logical(c("1", "0", "TRUE", "FALSE", "true", NA)), c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)) && loi_fl[1L] >= 0.85 && loi_fl[2L] <= 0.10 && max(dloi$lithic_outcrop_index) <= 1 && max(abs(dloi$lithic_outcrop_index - eloi)) < 1e-3 && max(abs(dloi$lithic_outcrop_index - rloi), na.rm = TRUE) < 0.04 && max(abs(dloi$wetland_seepage_index - ewsi)) < 1e-3 && ass$ssurgo_rock_outcrop_pct[1L] == 0 && ass$ssurgo_rock_outcrop_pct[2L] == 0 && abs(ass$ssurgo_rock_outcrop_pct[3L] - 25) < 0.1 && abs(ass$ssurgo_lithic_series_pct[3L] - 65) < 0.1 && !isTRUE(ass$is_rock_outcrop[4L]) && is.na(ass$ssurgo_bedrock_depth_cm[4L]) && all(c("fine_bedrock_depth_cm", "lithic_outcrop_index", "ssurgo_rock_outcrop_pct", "nwi_wetland_dist_m") %in% pmk) && !("dummy_flat" %in% pmk) && identical(as.character(ht_c), c("Granitic_Flatrock", "Calcareous_Glade", "Coastal_Plain_Sand", "Serpentine_Ultramafic", "Wetland_Seep", "Unclassified", "Unclassified")) && !("habitat_text_class" %in% discover_candidate_eco_predictors(df_ht, include_pheno = FALSE, min_finite = 2L)) && sc1 == 1L && (ssc - sc1) == 0L && any(grepl("0 coordinates requiring refresh", mcan, fixed = TRUE)),
              mem_ok = identical(srf_ma$spatial_block_id, srf_mb$spatial_block_id) && max(abs(srf_ma$mems - srf_mb$mems)) > 1e-6 && identical(srf_ma$rf_predicted_taxon, srf_mb$rf_predicted_taxon) && max(abs(srf_ma$rf_predicted_prob - srf_mb$rf_predicted_prob)) == 0 && abs(srf_ma$OOB_Accuracy - srf_ma$NonSpatial_OOB_Accuracy) < 1e-12 && max(abs(er$MeanDecreaseAccuracy - as.numeric(ins[er$Predictor]))) < 1e-12 && srf_ma$Spatial_MEM_OOB_Accuracy > srf_ma$NonSpatial_OOB_Accuracy + 0.25
            )

            # 2. Concept/type/rooftop gates, POSIX .norm_name_tokens, basionym/heterotypic divergence, & hydro-edaphic/basionym DB guards
            el_d <- data.frame(catalogNumber = c("H", "C", "K18", "HY", "K60"), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", type_status = c("Holotype", "Holotype", "Holotype", "", ""), is_type_specimen = c(TRUE, TRUE, TRUE, FALSE, FALSE), concept_synonymy_status = c("Homotypic_Synonym", "Homotypic_Synonym", "Homotypic_Synonym", "Hybrid_Formula", "Accepted_Sensu_Stricto"), is_open_or_hybrid_concept = c(FALSE, FALSE, FALSE, TRUE, FALSE), is_centroid_or_inst_coord = c(FALSE, TRUE, FALSE, FALSE, FALSE), coordinateUncertaintyInMeters = c(150, 200, 18000, 150, 60000), latitude = c(35.5, 35.8, 35.7, 35.6, 35.4), longitude = c(-80.5, -79.5, -79.8, -80.1, -80.3), year = 2020L, stringsAsFactors = FALSE)
            elo <- is_fine_edaphic_type_or_anchor_eligible(el_d); fce <- flag_coordinate_uncertainty(el_d)
            elr <- data.frame(catalogNumber = "RF", species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", type_status = "Holotype", is_type_specimen = TRUE, coordinateUncertaintyInMeters = 100, latitude = 35.9108, longitude = -79.0505, decimalLatitude = 35.9108, decimalLongitude = -79.0505, locality = "Chapel Hill, NC", year = 2020L, stringsAsFactors = FALSE)
            rfe <- is_fine_edaphic_type_or_anchor_eligible(elr); rfq <- detect_r_centroid_or_inst_quarantine(elr, is_type_vec = TRUE, exempt_types = FALSE)

            set.seed(501L); spc <- rep(c("Packera aurea", "Packera dubia"), each = 12L); isdc <- spc == "Packera dubia"; ltc <- c(seq(35, 37.2, length.out = 12), seq(34.2, 36.4, length.out = 12)); lnc <- c(seq(-82.8, -80.6, length.out = 12), seq(-80.8, -78.6, length.out = 12))
            dfb <- data.frame(catalogNumber = c("AT", sprintf("A_%02d", 2:12), "DT", sprintf("D_%02d", 2:12)), plant_individual_id = 0L, species_standardized = spc, analysis_group = spc, determiner_tier = "Tier_1_Gold", type_status = ifelse(1:24 %in% c(1, 13), "Holotype", ""), is_type_specimen = 1:24 %in% c(1, 13), typified_basionym = ifelse(1:24 == 1, "Senecio aureus", ifelse(1:24 == 13, "Cineraria dubia", "")), concept_synonymy_status = ifelse(1:24 %in% c(1, 13), "Homotypic_Synonym", "Accepted_Sensu_Stricto"), is_open_or_hybrid_concept = FALSE, is_centroid_or_inst_coord = FALSE, coordinateUncertaintyInMeters = 150, latitude = ltc, longitude = lnc, decimalLatitude = ltc, decimalLongitude = lnc, locality = "Wild outcrop", year = 2020L, fine_soil_ph = ifelse(isdc, rnorm(24, 4.75, 0.14), rnorm(24, 6.2, 0.14)), fine_bedrock_depth_cm = ifelse(isdc, rnorm(24, 22, 3.5), rnorm(24, 155, 9)), bio1_temp_mean = ifelse(isdc, rnorm(24, 16.4, 0.3), rnorm(24, 12.1, 0.3)), bio12_precip_annual = ifelse(isdc, rnorm(24, 1180, 35), rnorm(24, 1390, 35)), doy = round(98 + 4 * (ltc - 34) + ifelse(isdc, -10, 10)), voucher_phenological_state = "Peak_Anthesis", n_anthesis = 8L, n_fruiting = 1L, total_capitula = 9L, is_verified_anthesis = TRUE, sgmc_lithology_class = ifelse(isdc, "Felsic_Granitic_Gneiss", "Unconsolidated_Sedimentary"), is_rock_outcrop = isdc, outcrop_class = ifelse(isdc, "Granitic flatrock", "Non-outcrop matrix"), stringsAsFactors = FALSE)
            evc <- c("fine_soil_ph", "fine_bedrock_depth_cm", "bio1_temp_mean", "bio12_precip_annual")
            exc <- dfb[c(14, 1, 13, 1), , drop = FALSE]; exc$catalogNumber <- c("HYB", "TC", "T15", "TR"); exc$type_status <- c("", "Holotype", "Isotype", "Holotype"); exc$is_type_specimen <- c(FALSE, TRUE, TRUE, TRUE); exc$concept_synonymy_status <- c("Hybrid_Formula", rep("Homotypic_Synonym", 3)); exc$is_open_or_hybrid_concept <- c(TRUE, FALSE, FALSE, FALSE); exc$is_centroid_or_inst_coord <- c(FALSE, TRUE, FALSE, TRUE); exc$coordinateUncertaintyInMeters <- c(150, 200, 15000, 100); exc$locality <- c("Road", "Orange Co", "Piedmont", "Chapel Hill, NC")
            dc_1 <- rbind(dfb, exc); dc_m <- dc_1; dc_m$fine_soil_ph[25] <- 9.8; dc_m$fine_bedrock_depth_cm[25] <- 1; dc_m$bio1_temp_mean[25] <- -12; dc_m$doy[25] <- 215
            rf1a <- compute_spatial_rf_mems(dc_1, evc, n_trees = 25L); rf1b <- compute_spatial_rf_mems(dc_m, evc, n_trees = 25L); ph1a <- compute_phenological_anomalies(dc_1, demo = FALSE); ph1b <- compute_phenological_anomalies(dc_m, demo = FALSE)
            hr <- dfb[13L, , drop = FALSE]; hr$catalogNumber <- "HET_D"; hr$typified_basionym <- "Senecio alabamensis"; hr$concept_synonymy_status <- "Heterotypic_Synonym"; hr$latitude <- 32.5; hr$longitude <- -87.5; hr$decimalLatitude <- 32.5; hr$decimalLongitude <- -87.5; hr$fine_soil_ph <- 8.4; hr$fine_bedrock_depth_cm <- 198; hr$bio1_temp_mean <- 21; hr$bio12_precip_annual <- 950; hr$sgmc_lithology_class <- "Unconsolidated_Sedimentary"; hr$is_rock_outcrop <- FALSE; hr$outcrop_class <- "Non-outcrop matrix"
            dh <- rbind(dfb, hr); tch <- compute_type_locality_ecological_control(dfb, primary_env_vars = evc, primary_edaph_vars = evc[1:2]); tce <- compute_type_locality_ecological_control(dh, primary_env_vars = evc, primary_edaph_vars = evc[1:2])
            dh$is_heterotypic_type_audit <- tce$is_heterotypic_type_audit; rfh <- compute_spatial_rf_mems(dh, evc, n_trees = 25L); csh <- execute_crossmodal_consensus(dh, rf_res = rfh, primary_env_vars = evc, primary_edaph_vars = evc[1:2], primary_clim_vars = evc[3:4])
            dnh <- dh[14:25, , drop = FALSE]; dnh$stateProvince <- c(rep("South Carolina", 11), "Alabama"); dnh$county <- c(rep("Lancaster", 4), rep("Colleton", 7), "Houston"); dnh$regional_group <- "Southeastern_Plains"; dnh$locus_classicus_text <- "Forty Acre Rock (Flat Rock), Lancaster County and Kershaw County, South Carolina"; dnh$latitude[1:4] <- 34.67; dnh$longitude[1:4] <- -80.53; dnh$decimalLatitude[1:4] <- 34.67; dnh$decimalLongitude[1:4] <- -80.53; dnh$latitude[5:11] <- 32.8; dnh$longitude[5:11] <- -80.78; dnh$decimalLatitude[5:11] <- 32.8; dnh$decimalLongitude[5:11] <- -80.78; dnh$fine_soil_ph[1:4] <- c(4.8, 4.9, 5, 4.9); dnh$fine_soil_ph[5:11] <- 6.4; dnh$fine_bedrock_depth_cm[1:4] <- c(22, 25, 19, 24); dnh$fine_bedrock_depth_cm[5:12] <- 198
            tnh <- compute_type_locality_ecological_control(dnh, primary_env_vars = evc, primary_edaph_vars = evc[1:2]); dnh$analysis_group <- c(rep("Ecotype_2_High", 4), rep("Ecotype_1_Low", 8)); tnhs <- compute_type_locality_ecological_control(dnh, primary_env_vars = evc, primary_edaph_vars = evc[1:2], intraspecific_mode = TRUE)

            con_g <- DBI::dbConnect(RSQLite::SQLite(), db_p)
            hg <- evaluate_step07_hydro_edaphic_and_basionym_guards(enrich_geochem_wetland_predictors(data.frame(catalogNumber = c("NCU-1", "NCU-2", "NCU-3"), species_standardized = c("Packera aurea", "Packera serpenticola", "Packera anonyma"), lat_lon_key = c("36.45000_-81.48000", "35.08000_-83.62000", "36.00000_-79.00000"), taxonomic_treatment_subtype = c("Taxon_Resurrection_Candidate", "Taxon_Resurrection_Candidate", "Concordant_Assignment"), resurrection_basionym = c("Senecio aureus", "Senecio smallii var. serpentinus", NA_character_), stringsAsFactors = FALSE), db_conn = con_g, env_dir = tmp_r), db_conn = con_g)
            DBI::dbDisconnect(con_g)
            res$type_bas <- list(
              gate_ok = identical(as.logical(elo$edaphic_ok), c(TRUE, FALSE, FALSE, TRUE, FALSE)) && identical(as.logical(elo$clim_ok), c(TRUE, FALSE, TRUE, TRUE, FALSE)) && identical(as.logical(fce$is_edaphic_eligible_coord[c(1, 2, 3, 5)]), c(TRUE, FALSE, FALSE, FALSE)) && !isTRUE(rfe$edaphic_ok[1]) && isTRUE(rfq$is_quarantined[1]) && rf1a$rf_prediction_source[25] == "Passive_Open_or_Hybrid_Concept" && all(rf1a$rf_prediction_source[26:28] == "Passive_Type_Uncertain_Coord") && max(abs(rf1a$oof_prob_matrix[1:24, ] - rf1b$oof_prob_matrix[1:24, ]), na.rm = TRUE) < 1e-12 && abs(ph1a$baseline$slope - ph1b$baseline$slope) < 1e-12 && "packera paupercula var. savannarum" %in% .norm_name_tokens("Packera paupercula var. savannarum (R.R.Kowal) Trock") && "packera streptanthifolia subsp. rubricaulis" %in% .norm_name_tokens("Packera streptanthifolia ssp. rubricaulis (Greene) Bain") && length(intersect(.norm_name_tokens("Packera ×memmingeri (Britton ex Small) Weakley"), .norm_name_tokens("Packera × memmingeri"))) >= 1L,
              bas_ok = max(abs(tch$type_edaphic_z_score[13:24] - tce$type_edaphic_z_score[13:24]), na.rm = TRUE) < 0.15 && tce$type_edaphic_z_score[13] < 0.50 && tce$type_edaphic_z_score[25] > 2.50 && tce$type_niche_status[25] == "Type_Synonymy_Candidate" && rfh$rf_prediction_source[25] == "Passive_Heterotypic_Type_Audit" && isTRUE(csh$multimodal_conflict_flag[25]) && csh$nearest_type_niche_basionym[13] == "Cineraria dubia" && csh$nearest_type_niche_basionym[25] == "Senecio alabamensis" && tnh$type_niche_profiles[["Packera dubia"]]$mu[["fine_soil_ph"]] < 5.3 && tnhs$type_niche_status[12] == "Type_Synonymy_Candidate" && !any(grepl("^Ecotype_", names(tnhs$basionym_niche_profiles))),
              hydro_ok = identical(as.character(hg$hydro_edaphic_niche_regime), c("Palustrine_Wetland_Fen", "Ultramafic_Serpentine_Barren", "Calcareous_Carbonate_Glade")) && hg$basionym_synonymy_type[1] == "Homotypic" && is.na(hg$resurrection_basionym[1]) && hg$basionym_synonymy_type[2] == "Heterotypic" && hg$resurrection_basionym[2] == "Senecio smallii var. serpentinus" && all(hg$wetland_fidelity_concordance >= 0 & hg$wetland_fidelity_concordance <= 1)
            )

            # 3. Circular von Mises Hopkins AICc, exact Hopkins' Law, weighted circular phenology, SQLite pheno/rooftop/fruiting/bimodality, & R SQLite roundtrip
            rvM <- function(n, mu = 0, k = 12) {{ tau <- 1 + sqrt(1 + 4 * k^2); rho <- (tau - sqrt(2 * tau)) / (2 * k); r <- (1 + rho^2) / (2 * rho); vapply(seq_len(n), function(.) {{ repeat {{ z <- cos(pi * runif(1)); f <- (1 + r * z) / (r + z); cv <- k * (r - f); u2 <- runif(1); if (cv * (2 - cv) - u2 > 0 || log(cv / u2) + 1 - cv >= 0) return(atan2(sin(mu + sign(runif(1) - 0.5) * acos(pmin(1, pmax(-1, f)))), cos(mu + sign(runif(1) - 0.5) * acos(pmin(1, pmax(-1, f)))))) }} }}, numeric(1)) }}
            set.seed(202611L); lh <- seq(30, 42, length.out = 45); lhc <- lh - mean(lh); ed <- rvM(45, 0, 12) * (365.25 / (2 * pi)); ed <- ed - coef(lm(ed ~ lhc))[2] * lhc; dh_a <- as.numeric(((round(364 + 1.8 * lhc + ed) - 1) %% 365) + 1); dh_a[11] <- 358; dh_a[43] <- 8
            df_ha <- data.frame(decimalLatitude = lh, doy = dh_a); sh_a <- select_circular_hopkins_baseline_model(df_ha); bh_a <- model_latitudinal_spring_baseline(df_ha)
            ps_r <- run_circular_multigroup_phase_test(c(wrap_rad(doy_to_rad(363) + rvM(24, 0, 12)), wrap_rad(doy_to_rad(363) + doy_to_rad(35) + rvM(24, 0, 12))), c(rep("Early", 24), rep("Late", 24)), B = 199L, seed = 202611L)
            thu <- (seq(0.05, 2 * pi - 0.15, length.out = 30) + rnorm(30, 0, 0.03)) %% (2 * pi); ru <- run_rayleigh_uniformity_test(thu); su <- select_circular_hopkins_baseline_model(data.frame(decimalLatitude = seq(30, 42, length.out = 30), doy = as.numeric(((round(thu * (365.25 / (2 * pi))) - 1) %% 365) + 1)))

            set.seed(77L); lh2 <- seq(34, 38, length.out = 24); loh2 <- rep(c(-83, -78), 12); eh2 <- c(rep(200, 22), 1200, 1400); yh2 <- rep(seq(1960, 2020, length.out = 6), 4)
            hp_ex <- compute_phenological_anomalies(data.frame(catalogNumber = paste0("HP_", 1:24), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", decimalLatitude = lh2, decimalLongitude = loh2, elevation_m = eh2, year = yh2, doy = round(115 + 4 * (lh2 - 34) - 0.8 * (loh2 - median(loh2)) + (4 / 121.92) * (eh2 - median(eh2)) - 0.1 * (yh2 - median(yh2))), reproductiveCondition = "fl", voucher_phenological_state = "anthesis", total_capitula = 5, n_anthesis = 4, stringsAsFactors = FALSE), demo = FALSE)

            Sys.setenv(PLANTMATICS_DB_PATH = db_p, RUN_ID = "{RUN_R}")
            ph_sq <- fetch_step02_phenology_from_sqlite(sprintf("S05_%02d", 1:8), vouchers_path = file.path(tmp_r, "none.csv"), demo = FALSE)
            ok_rsql <- persist_step05_to_sqlite(data.frame(catalogNumber = "R_RT_01", plant_individual_id = 0L, latitude = 35.82, longitude = -79.12, ecotype_regime = "Ecotype_1_Lithic_High", lithic_outcrop_index = 0.7425, summer_moisture_deficit_idx = 1.85, maritime_continentality_idx = 2.42, hopkins_adjusted_doy = 109.5, hopkins_adjusted_doy_resid = -6.25, nearest_type_niche_basionym = "Cineraria dubia", nearest_type_basionym_edaphic_z = 0.415, anthesis_dominance_weight = 0.875, allochronic_bimodality_delta_bic = 14.32, rf_prediction_source = "Spatial_Block_OOF_Anchor", rf_predicted_taxon = "Packera dubia", rf_predicted_prob = 0.93, stringsAsFactors = FALSE), vouchers_path = NULL, run_id = "{RUN_R}", demo = FALSE)
            Sys.unsetenv(c("PLANTMATICS_DB_PATH", "RUN_ID"))

            l8 <- seq(32, 42, length.out = 8); df_rf <- data.frame(catalogNumber = c(sprintf("S05_%02d", 1:8), "RF1", "RF2", "AUT_287"), plant_individual_id = 0L, species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, is_centroid_or_inst_coord = c(rep(FALSE, 8), TRUE, TRUE, FALSE), decimalLatitude = c(l8, 35.9108, 36.0014, 32), decimalLongitude = c(seq(-84, -76, length.out = 8), -79.0505, -78.9382, -84), doy = c(round(90 + 4 * (l8 - 32)), 128, 92, 287), voucher_phenological_state = "Peak_Anthesis", n_anthesis = 3L, total_capitula = 5L, stringsAsFactors = FALSE)
            ph_rf <- compute_phenological_anomalies(df_rf, demo = FALSE)
            cs_w <- compute_phenological_anomalies(data.frame(catalogNumber = sprintf("CW_%02d", 1:16), plant_individual_id = 0L, species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 8), determiner_tier = "Tier_1_Gold", is_type_specimen = FALSE, is_centroid_or_inst_coord = FALSE, decimalLatitude = 35, decimalLongitude = -80, doy = c(360, 361, 362, 364, 1, 2, 4, 6, 48, 50, 51, 52, 54, 55, 57, 58), voucher_phenological_state = "Peak_Anthesis", n_anthesis = 3L, total_capitula = 5L, stringsAsFactors = FALSE), demo = FALSE)$summary
            la12 <- seq(33, 37.5, length.out = 12)
            ph_fr <- compute_phenological_anomalies(data.frame(catalogNumber = c(sprintf("PK_%02d", 1:12), "FR1", "FR2", "ST1", "VG2"), species_standardized = "Packera dubia", determiner_tier = "Tier_1_Gold", decimalLatitude = c(la12, 35, 35.2, 34.8, 35.1), decimalLongitude = c(seq(-81.5, -78.5, length.out = 12), -80, -79.8, -80.2, -79.9), doy = c(round(95 + 4 * (la12 - 33)), 195, 198, 108, 112), n_anthesis = c(rep(8L, 12), 1L, 1L, 0L, 0L), n_fruiting = c(rep(1L, 12), 25L, 25L, 0L, 0L), total_capitula = c(rep(9L, 12), 26L, 26L, 0L, 0L), voucher_phenological_state = c(rep("Peak_Anthesis", 12), "anthesis", "anthesis", "sterile", "vegetative"), reproductiveCondition = c(rep("fl", 12), "fl; fr", "fl; fr", "", ""), stringsAsFactors = FALSE), demo = FALSE)
            set.seed(505L); bm <- test_allochronic_bimodality_von_mises(c(rnorm(20, -30, 4), rnorm(20, 30, 4))); um <- test_allochronic_bimodality_von_mises(rnorm(40, 0, 5), weights = rep(1, 40))
            res$pheno <- list(
              aicc_ok = sh_a$selected_model == "M2_Empirical_Lat" && bh_a$selected_model == "M2_Empirical_Lat" && sh_a$delta_aicc_vs_hopkins1918 < -4 && max(abs(bh_a$df$delta_doy), na.rm = TRUE) <= 182.625 && ps_r$perm_p < 0.01 && ru$p_value > 0.05 && su$rayleigh_p > 0.05 && abs(hp_ex$baseline$b_elev - (4 / 121.92)) < 1e-6 && abs(hp_ex$baseline$b_lon - (-0.80)) < 0.20 && hp_ex$baseline$b_year < -0.04 && all(abs(hp_ex$df$delta_doy[23:24]) < 3.0),
              circ_sql_ok = nrow(ph_sq) == 8L && all(ph_sq$voucher_phenological_state == "Peak_Anthesis") && ph_rf$baseline$n == 8L && !isTRUE(ph_rf$df$is_active_anthesis[11L]) && "Circular_Phase_Test" %in% cs_w$Analysis_Section && "Circular_Pairwise_PostHoc" %in% cs_w$Analysis_Section && !("Tukey_HSD_PostHoc" %in% cs_w$Analysis_Section) && cs_w$Circ_Perm_P[cs_w$Analysis_Section == "Circular_Phase_Test"][1L] < 0.01 && abs(cs_w$Mean_Delta_DOY[cs_w$Analysis_Section == "Circular_Pairwise_PostHoc"][1L]) >= 40 && abs(cs_w$Mean_Delta_DOY[cs_w$Analysis_Section == "Circular_Pairwise_PostHoc"][1L]) <= 65 && identical(as.logical(ph_fr$df$is_verified_anthesis[13:16]), rep(FALSE, 4L)) && all(ph_fr$df$anthesis_dominance_weight[13:14] < 0.15) && identical(as.character(ph_fr$df$anthesis_filter_status[15:16]), c("Excluded_Sterile", "Excluded_Sterile")) && bm$allochronic_bimodality_delta_bic > 0 && bm$ashman_d > 2 && um$allochronic_bimodality_delta_bic <= 2 && isTRUE(ok_rsql)
            )

            # 4. Multi-taxon MCD outlier quarantine + azonal rescue + type exemption + audit CSV + Zahn-MST disjunction
            df_q0 <- data.frame(catalogNumber = c("V1", "V2", "V3"), decimalLatitude = 35.9, decimalLongitude = c(-79, -79.1, -79.2), coordinateUncertaintyInMeters = c(100, 100, 5000), is_type_specimen = FALSE, stringsAsFactors = FALSE)
            fb_q <- flag_coordinate_uncertainty(df_q0); df_q1 <- df_q0; df_q1$is_centroid_or_inst_coord <- c(FALSE, TRUE, FALSE); fq_q <- flag_coordinate_uncertainty(df_q1)
            set.seed(20261115L); nd_q <- 30L; na_q <- 15L; nn_q <- nd_q + na_q; nt_q <- nn_q + 3L; ev_q <- c("bio01", "bio04", "bio12", "soil_ph_0_15", "soil_sand_0_15")
            df_oq <- data.frame(
              catalogNumber = c(paste0("DUB_", seq_len(nd_q)), paste0("ANO_", seq_len(na_q)), "DUB_EXT_ROADSIDE", "DUB_EXT_SERP", "DUB_EXT_TYPE"),
              plant_individual_id = 1L, species_standardized = c(rep("Packera dubia", nd_q), rep("Packera anonyma", na_q), rep("Packera dubia", 3L)),
              latitude = c(runif(nn_q, 34.8, 36.4), 35.3, 35.1, 35.7), longitude = c(runif(nn_q, -83.4, -79.2), -81.5, -83.6, -80.2),
              decimalLatitude = c(runif(nn_q, 34.8, 36.4), 35.3, 35.1, 35.7), decimalLongitude = c(runif(nn_q, -83.4, -79.2), -81.5, -83.6, -80.2),
              determiner_tier = "Tier_1_Gold", authority_tier = c(rep("Tier_1_Gold", nn_q + 2L), "Tier_0_Type"), authority_weight = c(rep(2.0, nn_q + 2L), 3.0),
              is_passive = FALSE, is_type_specimen = c(rep(FALSE, nn_q + 2L), TRUE), type_status = c(rep("", nn_q + 2L), "Holotype"),
              is_centroid_or_inst_coord = FALSE, coord_quarantine_reason = "", coordinateUncertaintyInMeters = 100.0, is_edaphic_eligible_coord = TRUE, edaphic_coord_weight = 1.0,
              is_azonal_lithology = c(rep(FALSE, nn_q), FALSE, TRUE, FALSE), sgmc_lithology_unit = c(rep("granite gneiss", nn_q), "granite gneiss", "ultramafic serpentine", "granite gneiss"),
              locality = c(rep("Piedmont upland forest", nn_q), "roadside", "Buck Creek serpentine barren outcrop", "Type locality"),
              habitat = c(rep("upland woodland", nn_q), "roadside", "Buck Creek serpentine barren outcrop", "granite woodland"), georef_qc_status = "valid",
              bio01 = c(rnorm(nd_q, 14, 1), rnorm(na_q, 13.5, 1), rep(22, 3L)), bio04 = c(rnorm(nd_q, 650, 40), rnorm(na_q, 640, 40), rep(970, 3L)),
              bio12 = c(rnorm(nd_q, 1250, 80), rnorm(na_q, 1280, 80), rep(1890, 3L)), soil_ph_0_15 = c(rnorm(nd_q, 5.6, 0.3), rnorm(na_q, 5.5, 0.3), rep(8.0, 3L)),
              soil_sand_0_15 = c(rnorm(nd_q, 45, 5), rnorm(na_q, 46, 5), rep(85, 3L)), stringsAsFactors = FALSE
            )
            srf_oq <- compute_spatial_rf_mems(df_oq, ev_q, n_trees = 40L)
            ir_q <- which(df_oq$catalogNumber == "DUB_EXT_ROADSIDE"); is_q <- which(df_oq$catalogNumber == "DUB_EXT_SERP"); it_q <- which(df_oq$catalogNumber == "DUB_EXT_TYPE")
            aud_csv <- file.path(tmp_r, "environmental_outlier_quarantine_audit.csv")
            write_env_outlier_quarantine_audit(df_oq, srf_oq, aud_csv, final_anchor_mask = seq_len(nrow(df_oq)) %in% srf_oq$anchor_idx)
            aud_df <- utils::read.csv(aud_csv, stringsAsFactors = FALSE)
            ar_r <- aud_df[aud_df$catalogNumber == "DUB_EXT_ROADSIDE", , drop = FALSE]; ar_s <- aud_df[aud_df$catalogNumber == "DUB_EXT_SERP", , drop = FALSE]
            df_ms <- data.frame(catalogNumber = sprintf("S_%02d", 1:35), species_standardized = "Packera schweinitziana", stateProvince = c(rep("Vermont", 30L), rep("North Carolina", 5L)), regional_group = c(rep("Northeastern Highlands", 30L), rep("Blue Ridge", 5L)), decimalLatitude = c(seq(43.8, 45.2, length.out = 30L), 36.10, 36.11, 36.09, 36.08, 36.12), decimalLongitude = c(seq(-73.0, -71.5, length.out = 30L), -82.11, -82.08, -82.09, -82.07, -82.10), stringsAsFactors = FALSE)
            df_mc <- data.frame(catalogNumber = sprintf("C_%02d", 1:30), species_standardized = "Packera aurea", stateProvince = "North Carolina", regional_group = "Piedmont", decimalLatitude = seq(33.0, 42.0, length.out = 30L), decimalLongitude = seq(-82.0, -75.0, length.out = 30L), stringsAsFactors = FALSE)
            ms_s <- compute_geographic_disjunction_audit(df_ms)$summary_df; ms_c <- compute_geographic_disjunction_audit(df_mc)$summary_df
            res$quar_mst <- list(
              mcd_quar_ok = identical(fb_q$is_edaphic_eligible_coord, c(TRUE, TRUE, FALSE)) && fb_q$edaphic_coord_weight[1] > 0 && fb_q$edaphic_coord_weight[3] == 0 && identical(fq_q$is_edaphic_eligible_coord, c(TRUE, FALSE, FALSE)) && fq_q$edaphic_coord_weight[2] == 0 && (ir_q %in% srf_oq$passive_idx) && !(ir_q %in% srf_oq$anchor_idx) && (is_q %in% srf_oq$anchor_idx) && (it_q %in% srf_oq$anchor_idx) && isTRUE(as.logical(srf_oq$env_mcd_outlier_flag[ir_q])) && isTRUE(as.logical(srf_oq$env_outlier_rescued_azonal[is_q])) && !isTRUE(as.logical(srf_oq$env_mcd_outlier_flag[is_q])) && !isTRUE(as.logical(srf_oq$env_mcd_outlier_flag[it_q])) && ncol(aud_df) == 10L && nrow(aud_df) >= 2L && isTRUE(as.logical(ar_r$env_mcd_outlier_flag[1])) && !isTRUE(as.logical(ar_r$env_outlier_rescued_azonal[1])) && !isTRUE(as.logical(ar_s$env_mcd_outlier_flag[1])) && isTRUE(as.logical(ar_s$env_outlier_rescued_azonal[1])),
              zahn_mst_ok = isTRUE(ms_s$Has_Major_Disjunction[1L]) && isTRUE(ms_s$Zahn_Inconsistent[1L]) && grepl("Blue_Ridge", as.character(ms_s$Disjunction_Sector[1L])) && !grepl("Trans_Mississippi", as.character(ms_s$Disjunction_Sector[1L])) && !isTRUE(ms_c$Has_Major_Disjunction[1L]) && identical(as.character(ms_c$Disjunction_Sector[1L]), "Continuous_Range")
            )
            if (!exists(".build_regional_sdm_raster_stack", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_sdm_engine_utils.R")
            if (!exists("run_nunes_pearson_biogeographic_null", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R")
            df_snap1 <- data.frame(longitude = c(-81.11, -80.12), latitude = c(35.11, 36.12), bio1_temp_mean = c(14.0, 15.0), bio12_precip_annual = c(1200, 1300))
            df_snap2 <- data.frame(longitude = c(-81.14, -80.10), latitude = c(35.14, 36.10), bio1_temp_mean = c(14.0, 15.0), bio12_precip_annual = c(1200, 1300))
            st1 <- .build_regional_sdm_raster_stack(df_snap1, tmp_r, c("bio1_temp_mean", "bio12_precip_annual"), ncols = 8L, nrows = 8L, demo = TRUE)
            st2 <- .build_regional_sdm_raster_stack(df_snap2, tmp_r, c("bio1_temp_mean", "bio12_precip_annual"), ncols = 8L, nrows = 8L, demo = TRUE)
            e1 <- as.numeric(as.vector(terra::ext(st1))); e2 <- as.numeric(as.vector(terra::ext(st2)))
            set.seed(11L); grp_np <- rep(c("C1", "C2"), 18L)
            X_np <- cbind(fine_soil_ph = ifelse(grp_np == "C1", rnorm(36L, 5.2, 0.2), rnorm(36L, 7.4, 0.2)), fine_soil_sand = ifelse(grp_np == "C1", rnorm(36L, 72, 4), rnorm(36L, 34, 4)))
            xy_np <- cbind(lon = seq(-82.5, -79.0, length.out = 36L), lat = seq(35.0, 36.4, length.out = 36L))
            np_a <- run_nunes_pearson_biogeographic_null(X_np, xy_np, grp_np, env_dir = NULL, pred_cols = colnames(X_np), B = 29L, seed = 42L)
            res$quar_mst$snap_np_ok <- isTRUE(all(abs((e1 * 4.0) - round(e1 * 4.0)) < 1e-9) && identical(e1, e2) && is.finite(np_a$p_nunes) && np_a$p_nunes < 0.15)

            # 5. Disk/log-DTB predictor labels, per-ecotype SDM eligibility & topotype/fallback promotion, Boyce CBI, & accessible-M BG subsetting
            if (!exists("format_predictor_labels", mode = "function")) source("plantmatics/figures/shared/pub_taxon_label_utils.R")
            if (!exists("resolve_per_ecotype_sdm_eligibility", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_ecotype_sdm_utils.R")
            if (!exists("subset_ecotype_accessible_bg", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_ecotype_sdm_utils.R")
            if (!exists("compute_continuous_boyce_index", mode = "function")) source("plantmatics/ecology/niche_and_sdm/step05_sdm_engine_utils.R")
            lbl_dsk <- format_predictor_labels(c("ssurgo_disk_lithic_prob", "ssurgo_disk_outcrop_prob", "log_dtb_abs_cm"))

            eco_grp <- c(rep("Ecotype_2_Felsic_Lithic_Upland", 14L), rep("Ecotype_3_Mafic_Outcrop", 11L))
            eco_unc <- c(200, 400, 800, 800, 1200, 1800, 250, 350, 500, 650, 800, 950, 3500, 5000, 250, 500, 300, 450, 700, 900, 1200, 1400, 1600, 1900, 4000)
            eco_tier <- c(rep("Tier_1_Gold", 3L), rep("Tier_2_Silver", 6L), rep("Tier_3_Bronze", 3L), "Tier_2_Silver", "Tier_3_Bronze", rep("Tier_1_Gold", 2L), rep(c("Tier_2_Silver", "Tier_3_Bronze"), each = 2L, times = 2L), "Tier_3_Bronze")
            eco_topo <- c(rep(FALSE, 3L), rep(TRUE, 3L), rep(FALSE, 19L))
            eco_w0 <- ifelse(seq_along(eco_grp) %in% c(1L:3L, 15L:16L), 1.0, 0.0)
            n_eco <- length(eco_grp)
            df_eco <- data.frame(
              catalogNumber = sprintf("ECO_%02d", seq_len(n_eco)), species_standardized = "Packera dubia", analysis_group = eco_grp,
              determiner_tier = eco_tier, authority_tier = eco_tier, is_locus_classicus_topotype = eco_topo, is_type_specimen = FALSE,
              coordinateUncertaintyInMeters = eco_unc, sdm_prior_weight_01 = eco_w0,
              longitude = seq(-80.7, -80.2, length.out = n_eco), latitude = seq(34.5, 35.1, length.out = n_eco),
              decimalLongitude = seq(-80.7, -80.2, length.out = n_eco), decimalLatitude = seq(34.5, 35.1, length.out = n_eco),
              stringsAsFactors = FALSE
            )
            eco_res <- resolve_per_ecotype_sdm_eligibility(
              df_eco, eco_grp, eco_w0 > 0.0, rep(TRUE, n_eco), rep(FALSE, n_eco),
              rep(FALSE, n_eco), rep(FALSE, n_eco), rep(FALSE, n_eco), eco_unc
            )
            w_eco <- as.numeric(eco_res$sdm_prior_weight_01)
            n_eco2 <- sum(eco_res$elig_mask & eco_res$grp_vec == "Ecotype_2_Felsic_Lithic_Upland", na.rm = TRUE)
            n_eco3 <- sum(eco_res$elig_mask & eco_res$grp_vec == "Ecotype_3_Mafic_Outcrop", na.rm = TRUE)

            set.seed(42L); s_bg_cbi <- stats::runif(2000L, 0.0, 1.0); s_pr_cbi <- stats::rbeta(35L, 4.0, 1.0)
            cbi_val <- compute_continuous_boyce_index(c(s_pr_cbi, s_bg_cbi), s_pr_cbi, n_bins = 20L)
            cbi_crv <- attr(cbi_val, "boyce_curve")

            g_near <- expand.grid(longitude = seq(-80.8, -80.2, length.out = 20L), latitude = seq(34.5, 35.1, length.out = 15L))
            g_far <- expand.grid(longitude = seq(-74.5, -72.5, length.out = 20L), latitude = seq(42.0, 44.0, length.out = 15L))
            bg_pool_t <- rbind(g_near, g_far); bg_pool_t$bio1_temp_mean <- seq(10.0, 18.0, length.out = nrow(bg_pool_t)); bg_pool_t$sdm_prior_weight_01 <- 1.0
            pres_eco_t <- data.frame(longitude = c(-80.7, -80.6, -80.5, -80.4, -80.3, -80.55, -80.45, -80.35), latitude = c(34.6, 34.9, 34.7, 35.0, 34.8, 34.65, 34.95, 34.75), bio1_temp_mean = seq(15.0, 16.5, length.out = 8L), sdm_prior_weight_01 = 1.0, stringsAsFactors = FALSE)
            bg_f <- subset_ecotype_accessible_bg(bg_pool_t, pres_eco_t, epa_m = NULL, is_ecotype = FALSE)
            bg_t <- subset_ecotype_accessible_bg(bg_pool_t, pres_eco_t, epa_m = NULL, is_ecotype = TRUE, min_bg = 100L, buffer_m = 200000.0)
            bg_fb <- subset_ecotype_accessible_bg(bg_pool_t, pres_eco_t, epa_m = NULL, is_ecotype = TRUE, min_bg = 500L, buffer_m = 200000.0)
            res$ecotype_sdm <- list(
              labels_ok = isTRUE(identical(as.character(lbl_dsk), c("SSURGO Disk Shallow-Lithic Probability (0-1)", "SSURGO Disk Rock-Outcrop Probability (0-1)", "Log Absolute Depth to Bedrock (250 m, ln cm)")) && !any(tolower(as.character(lbl_dsk)) == "ssurgo disk lithic prob")),
              elig_ok = isTRUE((n_eco2 == 6L) && all(eco_res$elig_mask[1L:6L]) && abs(w_eco[4L] - 0.90) < 1e-9 && all(abs(w_eco[5L:6L] - 0.65) < 1e-9) && (n_eco3 == 10L) && all(abs(w_eco[17L:20L] - 0.55) < 1e-9) && all(abs(w_eco[21L:24L] - 0.40) < 1e-9) && all(eco_res$grp_vec[eco_unc > 2000] == "Unknown")),
              boyce_ok = isTRUE(is.finite(as.numeric(cbi_val)) && (as.numeric(cbi_val) > 0.75) && is.data.frame(cbi_crv) && (nrow(cbi_crv) >= 6L)),
              bg_sub_ok = isTRUE(identical(bg_f, bg_pool_t) && is.data.frame(bg_t) && identical(nrow(bg_t), nrow(g_near)) && max(bg_t$latitude) < 40.0 && identical(bg_fb, bg_pool_t)),
              n_eco2 = as.integer(n_eco2), n_eco3 = as.integer(n_eco3), cbi_val = as.numeric(cbi_val), n_cbi_bins = if (is.data.frame(cbi_crv)) nrow(cbi_crv) else 0L, n_bg_t = if (is.data.frame(bg_t)) nrow(bg_t) else -1L
            )
            jsonlite::write_json(res, "{out_json.as_posix()}", auto_unbox = TRUE, na = "null", digits = 10)
            """,
            encoding="utf-8",
        )
        proc = run_warm_r_cmd(["Rscript", str(r_file)], stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True)
        if proc.returncode != 0 or not out_json.exists():
            cls.r_err = f"Batched Step 05 layer hygiene Warm-R failed:\n{proc.stderr}\n{proc.stdout}"
        else:
            cls.data = json.loads(out_json.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp_dir.cleanup()

    def test_python_ds801_10km_cap_outcrop_classifier_and_sqlite_roundtrip(self) -> None:
        sites = [{"latitude": 35.0, "longitude": -83.62, "ca_pct": 1.0, "mg_pct": 14.0, "ni_ppm": 1800.0, "cr_ppm": 2200.0, "c_inorg_pct": 0.02}]
        far, near = dl_geochem.compute_idw_soil_geochem(35.225, -83.62, sites), dl_geochem.compute_idw_soil_geochem(35.036, -83.62, sites)
        self.assertTrue(far["soil_ca_mg_molar_ratio"] is None and far["soil_ultramafic_ni_cr_index"] is None and near["soil_ca_mg_molar_ratio"] is not None and math.isfinite(float(near["soil_ca_mg_molar_ratio"])))
        self.assertEqual(_classify_outcrop_row(muname="Rock outcrop-Wake complex", taxsuborder="", taxgreatgroup="", sgmc_lith="Felsic_Granitic_Gneiss", ro_pct=42.0, ss_bed=0.0, ph=5.2, sand=65.0, cec=8.0), (1, "Granitic flatrock"))
        self.assertEqual(_classify_outcrop_row(muname="Lakeland sand", taxsuborder="Psamments", taxgreatgroup="Quartzipsamments", sgmc_lith="Unconsolidated_Coastal_Plain", ro_pct=0.0, ss_bed=200.0, ph=5.5, sand=92.0, cec=3.0), (0, "Non-outcrop matrix"))
        self.assertEqual(_classify_outcrop_row(muname="Urban land-Udorthents complex", taxsuborder="", taxgreatgroup="", sgmc_lith="Felsic_Granitic_Gneiss", ro_pct=0.0, ss_bed=10.0, ph=5.5, sand=60.0, cec=8.0), (0, "Non-outcrop matrix"))

        cols = ("ecotype_regime", "lithic_outcrop_index", "hopkins_adjusted_doy_resid", "nearest_type_niche_basionym", "anthesis_dominance_weight", "allochronic_bimodality_delta_bic", "nearest_type_basionym_edaphic_z")
        with sqlite3.connect(str(self.db_path)) as conn:
            self.assertEqual(int(conn.execute("PRAGMA user_version;").fetchone()[0]), PLANTMATICS_SCHEMA_USER_VERSION)
            self.assertEqual(persist_spatial_rf_predictions(conn, RUN_PY, [{"catalogNumber": "PY_RT_01", "plant_individual_id": 0, "latitude": 35.80, "longitude": -79.10, "ecotype_regime": "Ecotype_1_Lithic_High", "lithic_outcrop_index": 0.7425, "summer_moisture_deficit_idx": 1.85, "maritime_continentality_idx": 2.42, "hopkins_adjusted_doy": 109.5, "hopkins_adjusted_doy_resid": -6.25, "nearest_type_niche_basionym": "Cineraria dubia", "nearest_type_basionym_edaphic_z": 0.415, "anthesis_dominance_weight": 0.875, "allochronic_bimodality_delta_bic": 14.32, "rf_prediction_source": "Spatial_Block_OOF_Anchor", "rf_predicted_taxon": "Packera dubia", "rf_predicted_prob": 0.93}], demo=False), 1)
            q = f"SELECT {', '.join(cols)} FROM spatial_rf_predictions WHERE run_id=? AND catalogNumber=?;"
            for rid, cat in [(RUN_PY, "PY_RT_01")] + ([(RUN_R, "R_RT_01")] if rscript_available() else []):
                row = conn.execute(q, (rid, cat)).fetchone()
                self.assertIsNotNone(row); self.assertEqual((row[0], row[3]), ("Ecotype_1_Lithic_High", "Cineraria dubia"))
                for got, exp in zip((row[1], row[2], row[4], row[5], row[6]), (0.7425, -6.25, 0.875, 14.32, 0.415)):
                    self.assertAlmostEqual(float(got), exp, places=4)

    def test_warm_r_layer_hygiene_mem_decoupling_type_basionyms_and_circular_phenology(self) -> None:
        if not rscript_available():
            self.skipTest("Rscript not installed or --fast mode active.")
        self.assertIsNone(self.r_err, self.r_err)
        for grp, keys in (("layer", ("ds_ok", "bd_ok", "mic_ok", "pol_hp_ok", "idx_ok", "mem_ok")), ("type_bas", ("gate_ok", "bas_ok", "hydro_ok")), ("pheno", ("aicc_ok", "circ_sql_ok")), ("quar_mst", ("mcd_quar_ok", "zahn_mst_ok", "snap_np_ok")), ("ecotype_sdm", ("labels_ok", "elig_ok", "boyce_ok", "bg_sub_ok"))):
            for k in keys:
                self.assertTrue(bool(self.data[grp][k]), f"Failed {grp}.{k}: {self.data[grp]}")


if __name__ == "__main__":
    unittest.main()
