#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step05_dual_stream_orchestrator.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Dual-Stream Integrative Ecological Modeling Orchestrator:
#   - Stream A (Confirmatory): Tests strictly non-environmental biological
#     partitions (Step 06 genomic clades, scale-free biological allopatry
#     barriers, or blind Step 04 morphological mixtures) against the four-part
#     North American substrate stack via Nunes & Pearson (2017) Nulls.
#   - Stream B (Exploratory): Runs clustvarsel + Boundary-Aware Student-t
#     Potts-MRF + Nunes & Pearson Null on uncertainty-disk physical substrate
#     layers without climate, elevation, SGMC, or habitat-text leakage.
#   - Cross-Stream Reconciliation: Quantifies Stream A vs. Stream B ARI
#     and records biological corroboration status for Stage 6 gating.
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.s05_ds_source <- function(fname, sym) {
  if (exists(sym, mode = "function")) return(invisible(TRUE))
  for (p in c(file.path("scripts", "analysis", fname), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), fname))) {
    if (!is.na(p) && nzchar(p) && file.exists(p)) { source(p); return(invisible(TRUE)) }
  }
  invisible(FALSE)
}
.s05_ds_source("edaphic_uncertainty_disk_utils.R", "enrich_na_substrate_and_disk_features")
.s05_ds_source("step05_nunes_pearson_null.R", "run_nunes_pearson_biogeographic_null")
.s05_ds_source("step05_spatial_edaphic_mixture.R", "discover_spatial_edaphic_mixture")
.s05_ds_source("step05_famd_ecotype_utils.R", "discover_sector_stratified_ecotypes")

.ds_extract_substrate_matrix <- function(df) {
  d <- as.data.frame(df, stringsAsFactors = FALSE)
  if ("dtb_abs_cm_250m" %in% names(d) && !("log_dtb_abs_cm" %in% names(d))) {
    v <- suppressWarnings(as.numeric(d$dtb_abs_cm_250m)); d$log_dtb_abs_cm <- ifelse(is.finite(v) & v >= 0.0, log1p(v), NA_real_)
  }
  if ("sedimentary_thickness_m" %in% names(d) && !("log_sedimentary_thickness_m" %in% names(d))) {
    v <- suppressWarnings(as.numeric(d$sedimentary_thickness_m)); d$log_sedimentary_thickness_m <- ifelse(is.finite(v) & v >= 0.0, log1p(v), NA_real_)
  }
  if ("surficial_material_class" %in% names(d) && exists(".sm_encode_surficial_contrast", mode = "function")) {
    d$pm_surficial_unconsolidated <- .sm_encode_surficial_contrast(d$surficial_material_class)
  }
  if ("macrostrat_lith_class" %in% names(d) && exists(".sm_encode_macrostrat_contrast", mode = "function")) {
    d$pm_macrostrat_basement <- .sm_encode_macrostrat_contrast(d$macrostrat_lith_class)
  }
  wl <- if (exists("STREAM_B_SUBSTRATE_WHITELIST", inherits = TRUE)) get("STREAM_B_SUBSTRATE_WHITELIST", inherits = TRUE) else c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "lithic_outcrop_index", "fine_bedrock_depth_cm", "fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_sand", "fine_soil_cec", "wetland_seepage_index", "topo_tpi_100m", "topo_tpi_1000m", "topo_tri_500m")
  cand <- intersect(wl, names(d))
  if (length(cand) == 0L) return(NULL)
  n <- nrow(d)
  keep <- cand[vapply(cand, function(cc) {
    v <- suppressWarnings(as.numeric(d[[cc]])); f <- is.finite(v)
    sum(f) >= max(8L, as.integer(0.40 * n)) && is.finite(stats::sd(v[f])) && stats::sd(v[f]) > 1e-8
  }, logical(1))]
  if (length(keep) == 0L) return(NULL)
  M <- matrix(0.0, nrow = n, ncol = length(keep), dimnames = list(NULL, keep))
  for (cc in keep) {
    v <- suppressWarnings(as.numeric(d[[cc]]))
    md <- stats::median(v[is.finite(v)], na.rm = TRUE); if (!is.finite(md)) md <- 0.0
    v[!is.finite(v)] <- md; M[, cc] <- v
  }
  M
}

resolve_stream_a_bio_partitions <- function(df, env_dir = NULL, demo = FALSE, seed = 42L, min_group_n = 5L) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  empty_a <- list(
    bio_lineage = rep(NA_character_, n),
    bio_source = "None_Single_Biological_Group",
    k_bio = 1L, nunes_p = NA_real_, nunes_res = NULL
  )
  if (n < 12L) return(empty_a)

  bio_vec <- rep(NA_character_, n)
  bio_src <- "None_Single_Biological_Group"
  .valid_part <- function(v) {
    s <- trimws(ifelse(is.na(v), "", as.character(v)))
    s[tolower(s) %in% c("", "na", "nan", "none", "null", "unknown", "unassigned")] <- ""
    tb <- table(s[nzchar(s)])
    ok_g <- names(tb[tb >= as.integer(min_group_n)])
    if (length(ok_g) >= 2L) ifelse(s %in% ok_g, s, NA_character_) else NULL
  }

  # Priority 1: Step 06 genomic clades (non-environmental)
  for (gc in intersect(c("genetic_cluster", "coancestry_cluster", "genomic_clade"), names(df))) {
    vp <- .valid_part(df[[gc]])
    if (!is.null(vp)) { bio_vec <- paste0("Genomic_", vp); bio_vec[is.na(vp)] <- NA_character_; bio_src <- "Step06_Genomic_Clade"; break }
  }
  # Priority 2: Scale-free verified biological allopatry barrier (non-environmental)
  if (identical(bio_src, "None_Single_Biological_Group")) {
    sv <- if ("biogeographic_sector" %in% names(df)) trimws(ifelse(is.na(df$biogeographic_sector), "", as.character(df$biogeographic_sector))) else rep("", n)
    if (!any(nzchar(sv) & sv != "Continuous_Range") && exists("compute_geographic_disjunction_audit", mode = "function")) {
      da <- tryCatch(compute_geographic_disjunction_audit(df, env_dir = env_dir, demo = demo), error = function(e) NULL)
      if (!is.null(da) && length(da$sector_vec) == n) sv <- trimws(ifelse(is.na(da$sector_vec), "", as.character(da$sector_vec)))
    }
    disj <- unique(sv[nzchar(sv) & sv != "Continuous_Range"])
    if (length(disj) >= 1L) {
      sv_grp <- ifelse(sv %in% disj, sv, "Primary_Contiguous_Sector")
      vp <- .valid_part(sv_grp)
      if (!is.null(vp)) { bio_vec <- vp; bio_src <- "Biological_Allopatry_Barrier" }
    }
  }
  # Priority 3: Blind Step 04 morphological mixture (only when K >= 2 valid clusters exist)
  if (identical(bio_src, "None_Single_Biological_Group") && "gmm_cluster" %in% names(df)) {
    gm <- trimws(ifelse(is.na(df$gmm_cluster), "", as.character(df$gmm_cluster)))
    gm[gm %in% c("0", "NA", "")] <- ""
    vp <- .valid_part(gm)
    if (!is.null(vp)) { bio_vec <- paste0("Morph_K", vp); bio_vec[is.na(vp)] <- NA_character_; bio_src <- "Step04_Blind_Morphology" }
  }
  # Priority 4: Recognized infraspecific taxa (n >= 10 per variety/subspecies, voucher-intrinsic)
  if (identical(bio_src, "None_Single_Biological_Group") && "infraspecific_taxon" %in% names(df)) {
    iv <- trimws(ifelse(is.na(df$infraspecific_taxon), "", as.character(df$infraspecific_taxon)))
    iv[tolower(iv) %in% c("", "na", "nan", "none", "null", "unknown", "unassigned")] <- ""
    tb_iv <- table(iv[nzchar(iv)])
    ok_iv <- names(tb_iv[tb_iv >= max(10L, as.integer(min_group_n))])
    if (length(ok_iv) >= 2L) {
      bio_vec <- ifelse(iv %in% ok_iv, paste0("Infra_", gsub("[^A-Za-z0-9_]+", "_", iv)), NA_character_)
      bio_src <- "Recognized_Infraspecific_Taxon"
    }
  }
  if (identical(bio_src, "None_Single_Biological_Group")) return(empty_a)

  lat_v <- if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  X_sub <- .ds_extract_substrate_matrix(df)
  np_res <- NULL; np_p <- NA_real_
  if (!is.null(X_sub) && ncol(X_sub) >= 1L && exists("run_nunes_pearson_biogeographic_null", mode = "function")) {
    np_res <- tryCatch(
      run_nunes_pearson_biogeographic_null(
        X_mat = X_sub, coords_geo = cbind(lon_v, lat_v), group_vec = bio_vec,
        env_dir = env_dir, pred_cols = colnames(X_sub), mode = "confirmatory",
        is_allopatric_override = identical(bio_src, "Biological_Allopatry_Barrier"),
        B = 59L, seed = seed, deme_km = 10.0, allopatric_gap_km = 150.0, demo = demo
      ),
      error = function(e) NULL
    )
    if (is.list(np_res) && is.finite(np_res$p_nunes)) np_p <- as.numeric(np_res$p_nunes)
  }
  list(
    bio_lineage = bio_vec, bio_source = bio_src,
    k_bio = length(unique(stats::na.omit(bio_vec))),
    nunes_p = np_p, nunes_res = np_res
  )
}

run_step05_dual_stream_analysis <- function(
  df,
  macro_df = NULL,
  env_dir = "data/environmental",
  intraspecific_mode = FALSE,
  demo = FALSE,
  seed = 42L
) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  if (n == 0L) return(df)

  # Hydrate transboundary NA substrate stack and uncertainty-disk precision metadata
  if (exists("enrich_na_substrate_and_disk_features", mode = "function")) {
    df <- tryCatch(enrich_na_substrate_and_disk_features(df, env_dir = env_dir, demo = demo, allow_live_sda = FALSE), error = function(e) df)
  }
  work_df <- if (!is.null(macro_df) && is.data.frame(macro_df) && nrow(macro_df) == n) {
    md <- macro_df
    for (nc in setdiff(names(df), names(md))) md[[nc]] <- df[[nc]]
    if (exists("NA_SUBSTRATE_CACHE_COLS", inherits = TRUE)) {
      for (nc in intersect(get("NA_SUBSTRATE_CACHE_COLS", inherits = TRUE), names(df))) md[[nc]] <- df[[nc]]
    }
    md
  } else df

  # Stream A: Confirmatory Biogeographic Null on strictly non-environmental biological partitions
  sa <- resolve_stream_a_bio_partitions(work_df, env_dir = env_dir, demo = demo, seed = seed)
  df$stream_a_bio_lineage <- sa$bio_lineage
  df$stream_a_partition_source <- rep(sa$bio_source, n)
  df$stream_a_nunes_p <- rep(sa$nunes_p, n)

  is_intra <- isTRUE(intraspecific_mode) || (length(unique(stats::na.omit(df$species_standardized))) < 2L)
  if (!is_intra) {
    df$analysis_group <- as.character(df$species_standardized)
    df$ecotype_regime <- as.character(df$species_standardized)
    df$stream_b_ecotype_regime <- rep(NA_character_, n)
    df$stream_b_selected_vars <- rep(NA_character_, n)
    df$stream_b_potts_beta <- rep(NA_real_, n)
    df$stream_b_nunes_p <- rep(NA_real_, n)
    df$stream_ab_ari <- rep(NA_real_, n)
    df$ecotype_biological_gate_status <- rep("Interspecific_Cohort", n)
    attr(df, "is_post_selection_ecotype") <- FALSE
    return(df)
  }

  # Stream B: Exploratory clustvarsel + Boundary-Aware Student-t Potts-MRF + Nunes-Pearson Null
  base_vec <- trimws(as.character(stats::na.omit(df$species_standardized)))
  base_vec <- base_vec[nzchar(base_vec) & tolower(base_vec) != "packera sp. nov."]
  base_taxon <- if (length(base_vec) > 0L) names(sort(table(base_vec), decreasing = TRUE))[1L] else "Intraspecific_Lineage"

  sb <- tryCatch(discover_sector_stratified_ecotypes(work_df, macro_df = work_df, env_dir = env_dir, seed = seed), error = function(e) NULL)
  if (!is.null(sb) && isTRUE(sb$accepted) && sb$k_opt >= 2L) {
    lbls <- as.character(sb$labels); lbls[!nzchar(trimws(lbls))] <- NA_character_
    sel_str <- if (length(sb$selected_vars) > 0L) paste(sb$selected_vars, collapse = ";") else NA_character_
    b_val <- if (!is.null(sb$potts_beta) && is.finite(sb$potts_beta)) as.numeric(sb$potts_beta) else NA_real_
    np_val <- if (!is.null(sb$nunes_p) && is.finite(sb$nunes_p)) as.numeric(sb$nunes_p) else NA_real_
    ari_ab <- if (sa$k_bio >= 2L && exists("compute_adjusted_rand_index_r", mode = "function")) compute_adjusted_rand_index_r(sa$bio_lineage, lbls) else NA_real_

    df$analysis_group <- lbls
    df$ecotype_regime <- lbls
    df$stream_b_ecotype_regime <- lbls
    df$ecotype_assignment_tier <- if (!is.null(sb$assignment_tier) && length(sb$assignment_tier) == n) as.character(sb$assignment_tier) else ifelse(!is.na(lbls), "Fine_GPS_Core", NA_character_)
    df$stream_b_selected_vars <- rep(sel_str, n)
    df$stream_b_potts_beta <- rep(b_val, n)
    df$stream_b_nunes_p <- rep(np_val, n)
    df$stream_ab_ari <- rep(ari_ab, n)
    df$ecotype_biological_gate_status <- rep("Pending_Stage6_Organismal_Gate", n)
    if (!("biogeographic_sector" %in% names(df)) && !is.null(sb$sector_vec) && length(sb$sector_vec) == n) df$biogeographic_sector <- as.character(sb$sector_vec)
    attr(df, "is_post_selection_ecotype") <- TRUE
    attr(df, "ecotype_engine") <- "Clustvarsel_PottsMRF"
    attr(df, "famd_ecotype_metrics") <- sb$metrics
    message(sprintf(
      "[Dual-Stream Step 05] Stream A (%s, K=%d, p_Nunes=%s) | Stream B (Potts-MRF K=%d, beta=%s, p_Nunes=%s, vars=%s) | ARI=%s for '%s'.",
      sa$bio_source, sa$k_bio, ifelse(is.finite(sa$nunes_p), sprintf("%.4f", sa$nunes_p), "NA"),
      sb$k_opt, ifelse(is.finite(b_val), sprintf("%.3f", b_val), "NA"),
      ifelse(is.finite(np_val), sprintf("%.4f", np_val), "NA"),
      ifelse(is.na(sel_str), "none", sel_str),
      ifelse(is.finite(ari_ab), sprintf("%.3f", ari_ab), "NA"), base_taxon
    ))
    return(df)
  }

  # Unimodal Stream B fallback (K = 1)
  df$analysis_group <- rep(base_taxon, n)
  df$ecotype_regime <- rep(base_taxon, n)
  df$stream_b_ecotype_regime <- rep(base_taxon, n)
  df$stream_b_selected_vars <- rep(if (!is.null(sb) && length(sb$selected_vars) > 0L) paste(sb$selected_vars, collapse = ";") else NA_character_, n)
  df$stream_b_potts_beta <- rep(if (!is.null(sb) && !is.null(sb$potts_beta) && is.finite(sb$potts_beta)) as.numeric(sb$potts_beta) else NA_real_, n)
  df$stream_b_nunes_p <- rep(if (!is.null(sb) && !is.null(sb$nunes_p) && is.finite(sb$nunes_p)) as.numeric(sb$nunes_p) else NA_real_, n)
  df$stream_ab_ari <- rep(NA_real_, n)
  df$ecotype_biological_gate_status <- rep("Unimodal_Single_Regime", n)
  pw <- compute_uncertainty_disk_precision_weights(df, train_max_unc_m = 2500.0, passive_max_unc_m = 5000.0)
  df$ecotype_assignment_tier <- ifelse(pw$is_train_eligible, "Fine_GPS_Core", ifelse(pw$is_passive_eligible, "Coarse_Env_Projected", NA_character_))
  attr(df, "is_post_selection_ecotype") <- FALSE
  attr(df, "ecotype_engine") <- "Clustvarsel_PottsMRF"
  message(sprintf("[Dual-Stream Step 05] Retaining K=1 unimodal substrate regime for '%s' (%s).", base_taxon, if (!is.null(sb) && nzchar(sb$reason)) sb$reason else "Unimodal"))
  df
}
