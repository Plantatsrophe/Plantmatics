# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_selective_dispatch.R
# Selective Step 05 execution driven by `selected_eco_analyses.json` so users
# run strictly the ecological analyses they chose across any imported layers.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L && !is.na(a[1L]) && nzchar(trimws(as.character(a[1L])))) a else b

.s05_sel_src <- function(rel_path) {
  if (exists("plantmatics_source_once", mode = "function")) return(plantmatics_source_once(rel_path, optional = TRUE))
  if (file.exists(rel_path)) { source(rel_path); return(invisible(TRUE)) }
  invisible(FALSE)
}

if (!exists("compute_iucn_range_metrics_r", mode = "function")) .s05_sel_src("plantmatics/ecology/niche_and_sdm/step05_iucn_range_metrics.R")
if (!exists("compute_allochronic_overlap_r", mode = "function")) .s05_sel_src("plantmatics/ecology/niche_and_sdm/step05_biotic_and_allochrony.R")
if (!exists("compute_climate_shift_summary_r", mode = "function")) .s05_sel_src("plantmatics/ecology/niche_and_sdm/step05_climate_shift_proj.R")
if (!exists("render_step05_adaptive_plate_png", mode = "function")) .s05_sel_src("plantmatics/figures/eco_geno_plates/step05_adaptive_figures.R")

load_step05_ecology_plan_r <- function(plan_path) {
  if (is.null(plan_path) || !nzchar(trimws(as.character(plan_path))) || !file.exists(plan_path)) return(NULL)
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  tryCatch(jsonlite::fromJSON(plan_path, simplifyVector = TRUE), error = function(e) NULL)
}

is_step05_analysis_enabled_r <- function(plan, analysis_id) {
  if (is.null(plan) || is.null(plan$selected_analyses)) return(TRUE)
  as.character(analysis_id) %in% as.character(plan$selected_analyses)
}

.s05_haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- 6371.0
  dlat <- (lat2 - lat1) * pi / 180.0
  dlon <- (lon2 - lon1) * pi / 180.0
  a <- sin(dlat / 2.0)^2 + cos(lat1 * pi / 180.0) * cos(lat2 * pi / 180.0) * sin(dlon / 2.0)^2
  2.0 * r * asin(pmin(1.0, sqrt(pmax(0.0, a))))
}

.s05_thin_occurrences <- function(occ_df, thin_km = 5.0) {
  if (!is.data.frame(occ_df) || nrow(occ_df) <= 1L || !is.finite(thin_km) || thin_km <= 0.0) return(occ_df)
  if (!all(c("decimalLatitude", "decimalLongitude") %in% names(occ_df))) return(occ_df)
  keep <- rep(FALSE, nrow(occ_df))
  sp_v <- if ("species_standardized" %in% names(occ_df)) as.character(occ_df$species_standardized) else rep("All", nrow(occ_df))
  for (sp in unique(sp_v)) {
    idx <- which(sp_v == sp)
    kept_idx <- integer(0)
    for (ii in idx) {
      la <- suppressWarnings(as.numeric(occ_df$decimalLatitude[ii]))
      lo <- suppressWarnings(as.numeric(occ_df$decimalLongitude[ii]))
      if (!is.finite(la) || !is.finite(lo)) next
      if (length(kept_idx) == 0L) {
        kept_idx <- c(kept_idx, ii)
      } else {
        dists <- .s05_haversine_km(la, lo, as.numeric(occ_df$decimalLatitude[kept_idx]), as.numeric(occ_df$decimalLongitude[kept_idx]))
        if (all(dists >= thin_km)) kept_idx <- c(kept_idx, ii)
      }
    }
    keep[kept_idx] <- TRUE
  }
  occ_df[keep, , drop = FALSE]
}

.s05_extract_custom_rasters <- function(occ_df, manifest) {
  if (!is.data.frame(occ_df) || nrow(occ_df) == 0L || !requireNamespace("terra", quietly = TRUE)) return(occ_df)
  lyrs <- manifest$custom_layers
  if (!is.data.frame(lyrs) || nrow(lyrs) == 0L) return(occ_df)
  if (!all(c("decimalLongitude", "decimalLatitude") %in% names(occ_df))) return(occ_df)
  pts <- cbind(as.numeric(occ_df$decimalLongitude), as.numeric(occ_df$decimalLatitude))
  for (i in seq_len(nrow(lyrs))) {
    fam <- as.character(lyrs$family[i])
    fp <- as.character(lyrs$path[i])
    ov <- suppressWarnings(as.numeric(lyrs$overlap_pct[i]))
    if (!(fam %in% c("raster")) || !file.exists(fp) || (is.finite(ov) && ov <= 0.0)) next
    vals <- tryCatch({
      r <- terra::rast(fp)
      ev <- terra::extract(r, pts)
      if (is.data.frame(ev) && ncol(ev) >= 1L) as.numeric(ev[[ncol(ev)]]) else NULL
    }, error = function(e) NULL)
    if (!is.null(vals) && length(vals) == nrow(occ_df)) {
      cname <- paste0("custom_", gsub("[^A-Za-z0-9_]+", "_", tools::file_path_sans_ext(basename(fp))))
      occ_df[[cname]] <- vals
    }
  }
  occ_df
}

run_step05_selective_pipeline_r <- function(plan_path, opts, stage_dir = "") {
  plan <- load_step05_ecology_plan_r(plan_path)
  if (is.null(plan)) stop(sprintf("Could not load ecology plan JSON: %s", plan_path))
  sel <- as.character(plan$selected_analyses)
  params <- if (is.list(plan$parameters)) plan$parameters else list()

  rep_dir <- dirname(opts$output_summary %||% "outputs/reports/multimodal_spatial_rf_summary.csv")
  tbl_dir <- dirname(opts$output_flags %||% "data/tables/multimodal_conflict_flags.csv")
  fig_dir <- dirname(opts$output_plot %||% "outputs/figures/fig05a_ecological_niche_and_rf_importance.png")
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  st_dir <- if (nzchar(trimws(as.character(stage_dir)))) stage_dir else dirname(plan_path)
  occ_csv <- file.path(st_dir, "staged_occurrences.csv")
  soil_csv <- file.path(st_dir, "staged_lab_soils.csv")
  micro_csv <- file.path(st_dir, "staged_microclimate.csv")
  comm_csv <- file.path(st_dir, "staged_community_matrix.csv")
  ph_csv <- file.path(st_dir, "staged_phenology_pollinators.csv")
  lyr_json <- file.path(st_dir, "eco_layers_manifest.json")

  occ_df <- if (file.exists(occ_csv)) utils::read.csv(occ_csv, stringsAsFactors = FALSE)
            else if (!is.null(opts$vouchers) && file.exists(opts$vouchers)) utils::read.csv(opts$vouchers, stringsAsFactors = FALSE)
            else data.frame()
  if (nrow(occ_df) > 0L && !("species_standardized" %in% names(occ_df))) {
    occ_df$species_standardized <- if ("scientificName" %in% names(occ_df)) as.character(occ_df$scientificName) else "Target Taxon"
  }
  soil_df <- if (file.exists(soil_csv)) utils::read.csv(soil_csv, stringsAsFactors = FALSE) else data.frame()
  micro_df <- if (file.exists(micro_csv)) utils::read.csv(micro_csv, stringsAsFactors = FALSE) else data.frame()
  comm_df <- if (file.exists(comm_csv)) utils::read.csv(comm_csv, stringsAsFactors = FALSE) else data.frame()
  ph_df <- if (file.exists(ph_csv)) utils::read.csv(ph_csv, stringsAsFactors = FALSE) else data.frame()
  manifest <- if (file.exists(lyr_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(lyr_json, simplifyVector = TRUE), error = function(e) list()) else list()

  all_known <- c(
    "coord_hygiene_and_thinning", "bauplan_rhizosphere_extract", "collinearity_and_vif_screen",
    "niche_pca_env_ordination", "schoener_d_nunes_pearson", "nd_hypervolume_overlap",
    "edaphic_substrate_contingency", "spatial_rf_block_cv", "potts_mrf_ecotype_discovery",
    "allopatry_barrier_mst_audit", "type_locality_niche_control", "ensemble_sdm_boyce",
    "sdm_response_and_mess", "climate_shift_paleo_proj", "circular_phenology_all_biome",
    "allochronic_isolation_overlap", "community_biotic_indval", "iucn_eoo_aoo_metrics",
    "ibe_partial_rda_mantel", "step07_ecology_export_plates"
  )
  executed <- character(0)
  artifacts <- list()

  # 1. Coordinate hygiene & spatial thinning
  if (is_step05_analysis_enabled_r(plan, "coord_hygiene_and_thinning") && nrow(occ_df) >= 3L) {
    hp <- if (is.list(params$coord_hygiene_and_thinning)) params$coord_hygiene_and_thinning else list()
    thin_km <- suppressWarnings(as.numeric(hp$spatial_thin_km %||% 0.0))
    if (is.finite(thin_km) && thin_km > 0.0) {
      th <- .s05_thin_occurrences(occ_df, thin_km = thin_km)
      if (nrow(th) >= 3L) occ_df <- th
    }
    executed <- c(executed, "coord_hygiene_and_thinning")
  }
  artifacts$occ_df <- occ_df

  # 2. Custom raster extraction + rhizosphere domain summary
  if (is_step05_analysis_enabled_r(plan, "bauplan_rhizosphere_extract") && nrow(occ_df) >= 3L) {
    occ_df <- .s05_extract_custom_rasters(occ_df, manifest)
    artifacts$occ_df <- occ_df
    executed <- c(executed, "bauplan_rhizosphere_extract")
  }

  # Build environmental predictor matrix from custom rasters, coordinates, or lab soils
  env_cols <- grep("^(custom_|bio|soil_|lab_|micro_|elevation)", names(occ_df), value = TRUE)
  if (length(env_cols) < 2L && all(c("decimalLatitude", "decimalLongitude") %in% names(occ_df))) {
    occ_df$geo_lat_proxy <- suppressWarnings(as.numeric(occ_df$decimalLatitude))
    occ_df$geo_lon_proxy <- suppressWarnings(as.numeric(occ_df$decimalLongitude))
    env_cols <- unique(c(env_cols, "geo_lat_proxy", "geo_lon_proxy"))
  }

  # 3. Collinearity screen
  if (is_step05_analysis_enabled_r(plan, "collinearity_and_vif_screen") && length(env_cols) >= 2L && nrow(occ_df) >= 4L) {
    cp <- if (is.list(params$collinearity_and_vif_screen)) params$collinearity_and_vif_screen else list()
    max_r <- suppressWarnings(as.numeric(cp$max_abs_r %||% 0.70))
    kept <- character(0)
    for (ec in env_cols) {
      v <- suppressWarnings(as.numeric(occ_df[[ec]]))
      if (sum(is.finite(v)) < 4L || stats::sd(v, na.rm = TRUE) <= 0.0) next
      if (length(kept) == 0L) { kept <- c(kept, ec); next }
      cors <- vapply(kept, function(kc) abs(stats::cor(v, suppressWarnings(as.numeric(occ_df[[kc]])), use = "complete.obs")), numeric(1))
      if (all(!is.finite(cors) | cors <= max_r)) kept <- c(kept, ec)
    }
    if (length(kept) >= 2L) env_cols <- kept
    executed <- c(executed, "collinearity_and_vif_screen")
  }

  # 4. Niche PCA-env ordination
  if (is_step05_analysis_enabled_r(plan, "niche_pca_env_ordination") && nrow(occ_df) >= 4L && length(env_cols) >= 2L) {
    emat <- as.matrix(occ_df[, env_cols, drop = FALSE]); storage.mode(emat) <- "numeric"
    for (j in seq_len(ncol(emat))) {
      v <- emat[, j]; m_v <- stats::median(v, na.rm = TRUE)
      v[!is.finite(v)] <- if (is.finite(m_v)) m_v else 0.0; emat[, j] <- v
    }
    ok_c <- apply(emat, 2L, stats::sd) > 0.0
    if (sum(ok_c) >= 2L) {
      pc <- stats::prcomp(emat[, ok_c, drop = FALSE], center = TRUE, scale. = TRUE)
      pca_df <- data.frame(
        record_id = if ("record_id" %in% names(occ_df)) as.character(occ_df$record_id) else sprintf("REC_%04d", seq_len(nrow(occ_df))),
        species_standardized = as.character(occ_df$species_standardized),
        Eco_PC1 = round(pc$x[, 1L], 4),
        Eco_PC2 = if (ncol(pc$x) >= 2L) round(pc$x[, 2L], 4) else 0.0,
        stringsAsFactors = FALSE
      )
      utils::write.csv(pca_df, file.path(rep_dir, "niche_pca_env_scores.csv"), row.names = FALSE)
      artifacts$pca_df <- pca_df
      executed <- c(executed, "niche_pca_env_ordination")
    }
  }

  # 5. Pairwise Schoener's D on Eco_PC1
  if (is_step05_analysis_enabled_r(plan, "schoener_d_nunes_pearson") && is.data.frame(artifacts$pca_df) && length(unique(artifacts$pca_df$species_standardized)) >= 2L) {
    pdf_e <- artifacts$pca_df; taxa <- sort(unique(pdf_e$species_standardized))
    gx <- seq(min(pdf_e$Eco_PC1) - 1.0, max(pdf_e$Eco_PC1) + 1.0, length.out = 128L)
    sd_rows <- list()
    for (i in seq_len(length(taxa) - 1L)) {
      for (j in (i + 1L):length(taxa)) {
        v1 <- pdf_e$Eco_PC1[pdf_e$species_standardized == taxa[i]]
        v2 <- pdf_e$Eco_PC1[pdf_e$species_standardized == taxa[j]]
        if (length(v1) < 2L || length(v2) < 2L) next
        d1 <- stats::density(v1, from = min(gx), to = max(gx), n = 128L)$y; d1 <- d1 / sum(d1)
        d2 <- stats::density(v2, from = min(gx), to = max(gx), n = 128L)$y; d2 <- d2 / sum(d2)
        sch_d <- round(max(0.0, min(1.0, 1.0 - 0.5 * sum(abs(d1 - d2)))), 4)
        sd_rows[[length(sd_rows) + 1L]] <- data.frame(
          Pair = paste(taxa[i], "vs", taxa[j]), Taxon1 = taxa[i], Taxon2 = taxa[j],
          Schoener_D = sch_d, stringsAsFactors = FALSE
        )
      }
    }
    if (length(sd_rows) > 0L) {
      sch_df <- do.call(rbind, sd_rows)
      utils::write.csv(sch_df, file.path(rep_dir, "schoener_niche_overlap.csv"), row.names = FALSE)
      artifacts$schoener_df <- sch_df
      executed <- c(executed, "schoener_d_nunes_pearson")
    }
  }

  # 6. In-situ lab soil chemistry PERMANOVA & serpentine audit
  if (is_step05_analysis_enabled_r(plan, "edaphic_substrate_contingency") && nrow(soil_df) >= 3L) {
    ep <- if (is.list(params$edaphic_substrate_contingency)) params$edaphic_substrate_contingency else list()
    s_res <- compute_lab_soil_chemistry_r(soil_df, n_perms = as.integer(ep$n_perms %||% 199L))
    if (nrow(s_res$summary_df) > 0L) utils::write.csv(s_res$summary_df, file.path(rep_dir, "lab_soil_chemistry_summary.csv"), row.names = FALSE)
    if (nrow(s_res$permanova_df) > 0L) utils::write.csv(s_res$permanova_df, file.path(rep_dir, "lab_soil_permanova.csv"), row.names = FALSE)
    artifacts$lab_soil_raw <- s_res$raw_df
    executed <- c(executed, "edaphic_substrate_contingency")
  }

  # 7. All-biome circular phenology & allochronic Delta-4 overlap
  if (is_step05_analysis_enabled_r(plan, "circular_phenology_all_biome") || is_step05_analysis_enabled_r(plan, "allochronic_isolation_overlap")) {
    doy_src <- if (nrow(ph_df) >= 4L && "doy" %in% names(ph_df)) ph_df else occ_df
    ap <- if (is.list(params$allochronic_isolation_overlap)) params$allochronic_isolation_overlap else list()
    al_res <- compute_allochronic_overlap_r(doy_src, bootstrap_reps = as.integer(ap$bootstrap_reps %||% 200L))
    if (nrow(al_res$taxon_df) > 0L) {
      utils::write.csv(al_res$taxon_df, file.path(rep_dir, "phenological_anomaly_summary.csv"), row.names = FALSE)
      artifacts$pheno_curve_df <- al_res$curve_df
      if (is_step05_analysis_enabled_r(plan, "circular_phenology_all_biome")) executed <- c(executed, "circular_phenology_all_biome")
    }
    if (nrow(al_res$pairwise_df) > 0L && is_step05_analysis_enabled_r(plan, "allochronic_isolation_overlap")) {
      utils::write.csv(al_res$pairwise_df, file.path(rep_dir, "allochronic_overlap_summary.csv"), row.names = FALSE)
      artifacts$allochrony_pw_df <- al_res$pairwise_df
      executed <- c(executed, "allochronic_isolation_overlap")
    }
  }

  # 8. Associate-species community NMDS / PERMANOVA / IndVal
  if (is_step05_analysis_enabled_r(plan, "community_biotic_indval") && nrow(comm_df) >= 4L) {
    cp <- if (is.list(params$community_biotic_indval)) params$community_biotic_indval else list()
    cm_res <- compute_community_biotic_indval_r(comm_df, dissimilarity = as.character(cp$dissimilarity %||% "bray"), n_perms = as.integer(cp$n_perms %||% 199L))
    if (nrow(cm_res$indval_df) > 0L) utils::write.csv(cm_res$indval_df, file.path(rep_dir, "community_biotic_indval_summary.csv"), row.names = FALSE)
    if (nrow(cm_res$permanova_df) > 0L) utils::write.csv(cm_res$permanova_df, file.path(rep_dir, "community_biotic_permanova.csv"), row.names = FALSE)
    artifacts$comm_ord_df <- cm_res$ordination_df
    executed <- c(executed, "community_biotic_indval")
  }

  # 9. IUCN Range Geometry (EOO, 2x2 km AOO & Criterion B)
  if (is_step05_analysis_enabled_r(plan, "iucn_eoo_aoo_metrics") && nrow(occ_df) >= 3L) {
    ip <- if (is.list(params$iucn_eoo_aoo_metrics)) params$iucn_eoo_aoo_metrics else list()
    iu_res <- compute_iucn_range_metrics_r(occ_df, aoo_grid_km = as.numeric(ip$aoo_grid_km %||% 2.0))
    if (nrow(iu_res$summary_df) > 0L) {
      utils::write.csv(iu_res$summary_df, file.path(rep_dir, "iucn_range_geometry_summary.csv"), row.names = FALSE)
      artifacts$iucn_df <- iu_res$summary_df
      artifacts$hull_df <- iu_res$hull_df
      executed <- c(executed, "iucn_eoo_aoo_metrics")
    }
  }

  # 10. Climate shift (CMIP6 / LGM) range projection
  if (is_step05_analysis_enabled_r(plan, "climate_shift_paleo_proj") && nrow(occ_df) >= 3L) {
    sp <- if (is.list(params$climate_shift_paleo_proj)) params$climate_shift_paleo_proj else list()
    en_sc <- if (!is.null(manifest$enabled_scenarios)) as.character(manifest$enabled_scenarios) else character(0)
    sh_df <- compute_climate_shift_summary_r(occ_df, enabled_scenarios = en_sc, dispersal_mode = as.character(sp$dispersal_mode %||% "contiguous"))
    if (nrow(sh_df) > 0L) {
      utils::write.csv(sh_df, file.path(rep_dir, "climate_shift_summary.csv"), row.names = FALSE)
      artifacts$shift_df <- sh_df
      executed <- c(executed, "climate_shift_paleo_proj")
    }
  }

  # 11. Step 07 Handoff & Dynamic Selected-Only 300-DPI PNG Plate
  if (nrow(occ_df) > 0L) {
    flags_df <- data.frame(
      catalogNumber = if ("catalogNumber" %in% names(occ_df)) as.character(occ_df$catalogNumber) else sprintf("REC_%04d", seq_len(nrow(occ_df))),
      species_standardized = as.character(occ_df$species_standardized),
      rf_predicted_taxon = as.character(occ_df$species_standardized),
      edaphic_z_score = NA_real_,
      stringsAsFactors = FALSE
    )
    utils::write.csv(flags_df, opts$output_flags %||% file.path(tbl_dir, "multimodal_conflict_flags.csv"), row.names = FALSE)
  }
  sum_out <- if (is.data.frame(artifacts$schoener_df) && nrow(artifacts$schoener_df) > 0L) artifacts$schoener_df else data.frame(Pair = character(0), Taxon1 = character(0), Taxon2 = character(0), Schoener_D = numeric(0), stringsAsFactors = FALSE)
  utils::write.csv(sum_out, opts$output_summary %||% file.path(rep_dir, "multimodal_spatial_rf_summary.csv"), row.names = FALSE)

  skip_f <- identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = "")), "1")
  plate_path <- file.path(fig_dir, "fig05_adaptive_selected_analyses.png")
  plate_ok <- FALSE
  if (!skip_f && is_step05_analysis_enabled_r(plan, "step07_ecology_export_plates")) {
    plate_ok <- isTRUE(render_step05_adaptive_plate_png(plate_path, executed, artifacts, focal_taxon = trimws(as.character(opts$focal_taxon %||% ""))))
  }
  if (is_step05_analysis_enabled_r(plan, "step07_ecology_export_plates")) executed <- unique(c(executed, "step07_ecology_export_plates"))

  summary_obj <- list(
    preset_id = as.character(plan$preset_id %||% "custom"),
    step07_eco_tier = as.character(plan$step07_eco_tier %||% "Full_Ecological_Stream"),
    executed_analyses = as.list(unique(executed)),
    skipped_analyses = as.list(setdiff(all_known, unique(executed))),
    n_occurrences = nrow(occ_df),
    n_lab_soils = nrow(soil_df),
    n_community_plots = nrow(comm_df),
    adaptive_plate_png = if (plate_ok) plate_path else ""
  )
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(summary_obj, file.path(rep_dir, "step05_selected_execution_summary.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  invisible(summary_obj)
}
