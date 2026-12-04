#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step05_famd_ecotype_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Mixed-data FactoMineR::FAMD + ellipsoidal mclust GMM intraspecific ecotype
#   discovery permitting single-domain azonal (lithic/edaphic/topographic)
#   specialization, guarded by Delta-BIC/ICL elbow, Hennig 5D Bhattacharyya
#   overlap merging, Gower PERMANOVA, and 5-fold spatial-block OOF predictability.
# ==============================================================================

generate_descriptive_ecotype_label <- function(df_sub, k_idx = 1L) {
  med_num <- function(cn) { if (!(cn %in% names(df_sub))) return(NA_real_); v <- suppressWarnings(as.numeric(df_sub[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else stats::median(v) }
  mode_chr <- function(cn) { if (!(cn %in% names(df_sub))) return(""); v <- trimws(as.character(df_sub[[cn]])); v <- v[!is.na(v) & nzchar(v) & !(tolower(v) %in% c("unknown", "unknown_lithology", "na"))]; if (length(v) == 0L) "" else names(sort(table(v), decreasing = TRUE))[1L] }
  lith <- mode_chr("sgmc_lithology_class")
  lith_tok <- if (grepl("Ultramafic", lith)) "Ultramafic" else if (grepl("Mafic", lith)) "Mafic" else if (grepl("Carbonate", lith)) "Calcareous" else if (grepl("Felsic", lith)) "Felsic" else if (grepl("Siliciclastic", lith)) "Siliciclastic" else if (grepl("Unconsolidated", lith)) "Unconsolidated" else "Mixed"

  bd <- med_num("fine_bedrock_depth_cm"); ro <- med_num("ssurgo_rock_outcrop_pct")
  elev <- med_num("elevation_m"); sand <- med_num("fine_soil_sand"); silt <- med_num("soil_silt_pct")
  bio18 <- med_num("bio18_precip_warmest_qtr"); bio5 <- med_num("bio5_max_temp_warmest_month")
  bio6 <- med_num("bio6_min_temp_coldest_month"); lat_m <- med_num("decimalLatitude"); lon_m <- med_num("decimalLongitude")
  is_wet <- if ("is_nwi_wetland" %in% names(df_sub)) mean(!is.na(df_sub$is_nwi_wetland) & toupper(as.character(df_sub$is_nwi_wetland)) %in% c("TRUE", "T", "1", "1.0")) >= 0.45 else grepl("Palustrine|Riverine|Lacustrine|Estuarine", mode_chr("nwi_wetland_system"))
  is_silt_prairie <- is.finite(silt) && silt >= 45.0 && (!is.finite(bd) || bd >= 55.0)
  is_out <- !is_silt_prairie && ((is.finite(bd) && bd <= 60.0) || (is.finite(ro) && ro >= 15.0) ||
            ("is_rock_outcrop" %in% names(df_sub) && mean(!is.na(df_sub$is_rock_outcrop) & toupper(as.character(df_sub$is_rock_outcrop)) %in% c("TRUE", "T", "1", "1.0")) >= 0.35))

  sub_tok <- if (is_out && is.finite(elev) && elev >= 120.0) "Lithic_Upland"
  else if (is_out) "Lithic_Outcrop"
  else if (is_silt_prairie) if ((is.finite(lon_m) && lon_m <= -87.0) || (is.finite(bio5) && bio5 >= 32.5 && is.finite(bio18) && bio18 <= 345.0)) "Silty_Prairie_Plains" else "Silty_Loam_Upland"
  else if (is_wet) {
    if ((is.finite(silt) && silt >= 35.0) || (is.finite(lon_m) && lon_m <= -87.0)) "Warm_Prairie_Loam_Basin"
    else if ((is.finite(lat_m) && lat_m >= 34.5) || (is.finite(bio6) && bio6 <= 1.5)) if (is.finite(sand) && sand >= 55.0) "MidAtlantic_Coastal_Sand" else "MidAtlantic_Coastal_Basin"
    else if (is.finite(lon_m) && lon_m <= -85.5) "Gulf_Coastal_Sand_Basin"
    else if ((is.finite(sand) && sand >= 55.0) || (is.finite(lat_m) && lat_m <= 33.8)) "Southern_Deep_Sand_Basin"
    else "Wetland_Basin"
  } else if (is.finite(sand) && sand >= 55.0 && is.finite(elev) && elev <= 75.0) {
    if ((is.finite(lat_m) && lat_m >= 34.5) || (is.finite(bio6) && bio6 <= 1.5)) "MidAtlantic_Coastal_Sand"
    else if (is.finite(lon_m) && lon_m <= -85.5) "Gulf_Coastal_Sand" else "SE_Atlantic_Deep_Sand"
  } else if (is.finite(silt) && silt >= 34.0 && (!is.finite(bio18) || bio18 <= 335.0)) "Subhumid_Silty_Plains"
  else if (is.finite(bio5) && bio5 >= 33.0 && is.finite(bio18) && bio18 <= 310.0) "Warm_Subhumid_Plains"
  else if (is.finite(elev) && elev >= 220.0) "Montane_Upland"
  else if (is.finite(sand) && sand >= 60.0) "Deep_Sand"
  else "Mesic_Matrix"
  sprintf("Ecotype_%d_%s_%s", as.integer(k_idx), lith_tok, sub_tok)
}

.spatial_block_oof_ecotype_bal_acc <- function(X_df, coords_mat, cl_vec, n_folds = 5L, seed = 42L) {
  cl_f <- factor(cl_vec); lvls <- levels(cl_f); K <- length(lvls)
  if (K < 2L || nrow(X_df) < 16L || !requireNamespace("ranger", quietly = TRUE)) return(NA_real_)
  lon <- as.numeric(coords_mat[, 1L]); lat <- as.numeric(coords_mat[, 2L])
  span <- max(diff(range(lon, na.rm = TRUE)), diff(range(lat, na.rm = TRUE)), 0.5)
  bdeg <- max(0.25, min(1.0, span / 8.0))
  blk <- paste0(floor((lon - min(lon, na.rm = TRUE)) / bdeg), "_", floor((lat - min(lat, na.rm = TRUE)) / bdeg))
  rng_exec <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
  folds <- rng_exec(seed, {
    u_blk <- unique(blk)
    blk_dom <- vapply(u_blk, function(b) names(sort(table(cl_vec[blk == b]), decreasing = TRUE))[1L], character(1))
    blk_fold <- stats::setNames(integer(length(u_blk)), u_blk)
    for (lv in unique(blk_dom)) { bl <- sample(u_blk[blk_dom == lv]); blk_fold[bl] <- ((seq_along(bl) - 1L) %% as.integer(n_folds)) + 1L }
    f_out <- as.integer(blk_fold[blk])
    # Within-range spatial sub-blocking when a narrow azonal/coastal cluster sits inside < 2 macro-blocks
    for (lv in lvls) {
      ii <- which(as.character(cl_f) == lv)
      if (length(ii) >= 2L && length(unique(f_out[ii])) < 2L) {
        sb <- paste0(floor(lon[ii] / 0.10), "_", floor(lat[ii] / 0.10)); u_sb <- sample(unique(sb))
        if (length(u_sb) >= 2L) f_out[ii] <- ((match(sb, u_sb) - 1L) %% as.integer(n_folds)) + 1L
        else f_out[ii] <- ((seq_along(ii) - 1L) %% as.integer(n_folds)) + 1L
      }
    }
    f_out
  })
  preds <- factor(rep(NA_character_, nrow(X_df)), levels = lvls)
  n_th <- if (exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(58L, 58L) else 1L
  dat <- X_df; dat$.eco_y <- cl_f
  for (f in sort(unique(folds))) {
    tr <- which(folds != f); te <- which(folds == f)
    if (length(tr) < 10L || length(te) < 1L || length(unique(cl_f[tr])) < 2L) next
    dtr <- dat[tr, , drop = FALSE]; dtr$.eco_y <- droplevels(dtr$.eco_y)
    wt <- 1.0 / sqrt(pmax(1.0, as.numeric(table(dtr$.eco_y)))); names(wt) <- levels(dtr$.eco_y)
    fit <- tryCatch(ranger::ranger(.eco_y ~ ., data = dtr, num.trees = 250L, class.weights = wt, num.threads = n_th, seed = as.integer(seed + f)), error = function(e) NULL)
    if (!is.null(fit)) preds[te] <- factor(as.character(stats::predict(fit, data = dat[te, , drop = FALSE])$predictions), levels = lvls)
  }
  ok <- !is.na(preds)
  if (sum(ok) < 10L) return(NA_real_)
  recs <- vapply(lvls, function(lv) { ii <- which(ok & cl_f == lv); if (length(ii) == 0L) NA_real_ else mean(preds[ii] == lv) }, numeric(1))
  mean(recs[is.finite(recs)])
}

.azonal_fidelity_frac <- function(df_sub) {
  n <- nrow(df_sub); if (n == 0L) return(0.0)
  flag <- rep(FALSE, n)
  if ("is_rock_outcrop" %in% names(df_sub)) flag <- flag | (!is.na(df_sub$is_rock_outcrop) & toupper(as.character(df_sub$is_rock_outcrop)) %in% c("TRUE", "T", "1", "1.0"))
  if ("is_azonal_lithology" %in% names(df_sub)) flag <- flag | (!is.na(df_sub$is_azonal_lithology) & toupper(as.character(df_sub$is_azonal_lithology)) %in% c("TRUE", "T", "1", "1.0"))
  if ("ssurgo_rock_outcrop_pct" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$ssurgo_rock_outcrop_pct)); flag <- flag | (is.finite(v) & v >= 15.0) }
  if ("fine_bedrock_depth_cm" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$fine_bedrock_depth_cm)); flag <- flag | (is.finite(v) & v <= 50.0) }
  if ("sgmc_lithology_class" %in% names(df_sub)) flag <- flag | (as.character(df_sub$sgmc_lithology_class) %in% c("Ultramafic_Serpentine", "Mafic_Igneous_Metamorphic", "Carbonate_Calcareous", "Felsic_Granitic_Gneiss"))
  mean(flag)
}

discover_famd_gmm_ecotypes <- function(
  df,
  num_cols = NULL,
  cat_cols = c("sgmc_lithology_class"),
  max_k = 6L,
  min_n_default = 12L,
  min_n_azonal = 8L,
  bc_merge_thresh = 0.25,
  min_permanova_r2 = 0.12,
  min_oof_bal_acc = 0.70,
  seed = 42L
) {
  n <- nrow(df)
  fail_ret <- function(reason) list(accepted = FALSE, k_opt = 1L, labels = rep(NA_character_, n), reason = reason, metrics = list())
  if (n < 28L || !requireNamespace("mclust", quietly = TRUE)) return(fail_ret("Insufficient_N_or_mclust"))

  lat_v <- if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  is_nov_famd <- rep(FALSE, n)
  if ("concept_synonymy_status" %in% names(df)) is_nov_famd <- is_nov_famd | (!is.na(df$concept_synonymy_status) & trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query")
  if ("species_standardized" %in% names(df)) is_nov_famd <- is_nov_famd | (!is.na(df$species_standardized) & grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE))
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & !is_nov_famd
  if ("is_centroid_or_inst_coord" %in% names(df)) geo_ok <- geo_ok & !(toupper(as.character(df$is_centroid_or_inst_coord)) %in% c("TRUE", "T", "1"))
  if ("is_confident_label_noise" %in% names(df)) geo_ok <- geo_ok & !(toupper(as.character(df$is_confident_label_noise)) %in% c("TRUE", "T", "1"))
  if ("is_edaphic_eligible_coord" %in% names(df)) {
    ed_ok <- !is.na(df$is_edaphic_eligible_coord) & (toupper(as.character(df$is_edaphic_eligible_coord)) %in% c("TRUE", "T", "1"))
    if (sum(geo_ok & ed_ok) >= 40L) geo_ok <- geo_ok & ed_ok
    else if ("is_training_eligible_coord" %in% names(df)) { tr_ok <- is.na(df$is_training_eligible_coord) | (toupper(as.character(df$is_training_eligible_coord)) %in% c("TRUE", "T", "1")); if (sum(geo_ok & tr_ok) >= 24L) geo_ok <- geo_ok & tr_ok }
  } else if ("is_training_eligible_coord" %in% names(df)) {
    tr_ok <- is.na(df$is_training_eligible_coord) | (toupper(as.character(df$is_training_eligible_coord)) %in% c("TRUE", "T", "1"))
    if (sum(geo_ok & tr_ok) >= 24L) geo_ok <- geo_ok & tr_ok
  }
  idx_geo <- which(geo_ok)
  if (length(idx_geo) < 24L) return(fail_ret("Insufficient_Georeferenced_Anchors"))

  default_nums <- c(
    "bio1_temp_mean", "bio5_max_temp_warmest_month", "bio6_min_temp_coldest_month",
    "bio12_precip_annual", "bio15_precip_seasonality", "bio18_precip_warmest_qtr",
    "summer_moisture_deficit_idx", "maritime_continentality_idx",
    "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "soil_silt_pct", "fine_soil_cec",
    "fine_cfvo_pct", "fine_bedrock_depth_cm", "lithic_outcrop_index",
    "ssurgo_aws_0_50cm", "elevation_m", "topo_slope_deg", "topo_tri_500m", "wetland_seepage_index"
  )
  cand_num <- unique(intersect(if (is.null(num_cols) || length(num_cols) == 0L) default_nums else c(num_cols, default_nums), names(df)))
  sub_g <- df[idx_geo, , drop = FALSE]
  keep_num <- cand_num[vapply(cand_num, function(cc) {
    v <- suppressWarnings(as.numeric(sub_g[[cc]])); f <- is.finite(v)
    sum(f) >= max(10L, as.integer(0.50 * nrow(sub_g))) && is.finite(stats::sd(v[f])) && stats::sd(v[f]) > 1e-8
  }, logical(1))]
  if (length(keep_num) < 3L) return(fail_ret("Insufficient_Numeric_Predictors"))

  # Build mixed data frame (continuous + categorical lithology/outcrop/wetland)
  X_mix <- data.frame(row.names = seq_len(nrow(sub_g)))
  for (cc in keep_num) {
    v <- suppressWarnings(as.numeric(sub_g[[cc]])); med <- stats::median(v[is.finite(v)], na.rm = TRUE)
    v[!is.finite(v)] <- if (is.finite(med)) med else 0.0; X_mix[[cc]] <- v
  }
  keep_cat <- character(0)
  for (cc in intersect(cat_cols, names(sub_g))) {
    if (identical(cc, "is_rock_outcrop")) {
      bv <- !is.na(sub_g[[cc]]) & toupper(as.character(sub_g[[cc]])) %in% c("TRUE", "T", "1", "1.0")
      fc <- ifelse(bv, "Outcrop_Lithic", "Matrix_Soil")
    } else {
      fc <- trimws(as.character(sub_g[[cc]]))
      fc[is.na(fc) | !nzchar(fc) | tolower(fc) %in% c("na", "unknown_lithology")] <- if (identical(cc, "nwi_wetland_system")) "Upland" else "Unknown"
      # Collapse ultra-rare factor levels (< 4 obs) to "Other" to stabilize FAMD
      tb_c <- table(fc); rare_l <- names(tb_c[tb_c < 4L]); if (length(rare_l) > 0L) fc[fc %in% rare_l] <- "Other"
    }
    if (length(unique(fc)) >= 2L && sum(table(fc) >= 4L) >= 2L) { X_mix[[cc]] <- factor(fc); keep_cat <- c(keep_cat, cc) }
  }

  if (exists(".build_mixed_famd_or_pca_coords", mode = "function")) {
    m_res <- .build_mixed_famd_or_pca_coords(
      X_mix, keep_num, keep_cat, min_dims = 3L, max_dims = 6L,
      var_target = 65.0, famd_max_ncp = 6L, pca_max_dims = 5L
    )
    ord_coords <- m_res$coords; n_dims <- m_res$n_dims; var_nd <- m_res$var_nd
  } else {
    ord_coords <- NULL; var_nd <- NA_real_; n_dims <- 5L
    if (length(keep_cat) >= 1L && requireNamespace("FactoMineR", quietly = TRUE)) {
      famd_fit <- tryCatch(FactoMineR::FAMD(X_mix, ncp = min(6L, ncol(X_mix)), graph = FALSE), error = function(e) NULL)
      if (!is.null(famd_fit) && is.matrix(famd_fit$ind$coord)) {
        cum_v <- as.numeric(famd_fit$eig[, 3L]); hit_65 <- which(cum_v >= 65.0)
        n_dims <- max(3L, min(6L, if (length(hit_65) > 0L) hit_65[1L] else 5L, ncol(famd_fit$ind$coord)))
        ord_coords <- famd_fit$ind$coord[, seq_len(n_dims), drop = FALSE]; var_nd <- round(cum_v[min(n_dims, length(cum_v))], 2)
      }
    }
    if (is.null(ord_coords)) {
      pca <- stats::prcomp(X_mix[, keep_num, drop = FALSE], center = TRUE, scale. = TRUE)
      n_dims <- max(3L, min(5L, ncol(pca$x))); ord_coords <- pca$x[, seq_len(n_dims), drop = FALSE]
      var_nd <- round(100.0 * sum(pca$sdev[seq_len(n_dims)]^2) / max(1e-9, sum(pca$sdev^2)), 2)
    }
  }

  # Fit ellipsoidal mclust GMM over G = 1..max_k with parsimonious Delta-ICL elbow
  suppressPackageStartupMessages(library(mclust))
  k_cap <- min(as.integer(max_k), max(2L, as.integer(floor(nrow(sub_g) / 14L))))
  rng_exec <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
  fits <- rng_exec(seed, lapply(seq_len(k_cap), function(g) tryCatch({
    bic_g <- mclust::mclustBIC(ord_coords, G = g, prior = mclust::priorControl(), verbose = FALSE)
    mclust::Mclust(ord_coords, x = bic_g, verbose = FALSE)
  }, error = function(e) NULL)))
  bics <- vapply(fits, function(f) if (!is.null(f) && is.finite(f$bic)) as.numeric(f$bic) else -Inf, numeric(1))
  icls <- vapply(fits, function(f) {
    if (is.null(f) || !is.finite(f$bic)) return(-Inf)
    v_icl <- tryCatch(as.numeric(mclust::icl(f))[1L], error = function(e) NA_real_)
    if (is.finite(v_icl)) return(v_icl)
    if (!is.null(f$z) && is.matrix(f$z)) return(as.numeric(f$bic) + 2.0 * sum(f$z * log(pmax(f$z, 1e-300))))
    as.numeric(f$bic)
  }, numeric(1))
  if (!is.finite(bics[1L]) || max(bics[-1L], na.rm = TRUE) < (bics[1L] + 20.0) || max(icls[-1L], na.rm = TRUE) < (icls[1L] + 10.0)) {
    return(fail_ret("Unimodal_BIC_ICL_Gate"))
  }

  best_icl <- max(icls[-1L], na.rm = TRUE)
  tot_gain <- max(1e-6, best_icl - icls[1L])
  g_sel <- which.max(icls[-1L]) + 1L
  if (k_cap >= 3L) {
    # Check remaining cumulative ICL gain (immune to non-monotonic single-step covariance dips)
    for (g in 2L:(k_cap - 1L)) {
      if (!is.finite(icls[g]) || (icls[g] - icls[1L]) < 10.0) next
      if (((best_icl - icls[g]) / tot_gain) < 0.08 || (best_icl - icls[g]) < 15.0) { g_sel <- g; break }
    }
  }
  cl_cur <- as.integer(fits[[g_sel]]$classification)

  # Gower dissimilarity for non-parametric PERMANOVA & Hennig overlap merging
  gd_mat <- if (requireNamespace("cluster", quietly = TRUE)) as.matrix(cluster::daisy(X_mix, metric = "gower")) else as.matrix(stats::dist(ord_coords))
  min_sz_std <- max(as.integer(min_n_default), as.integer(floor(0.04 * nrow(sub_g))))

  # Iteratively merge undersized or heavily overlapping clusters (5D BC > 0.35 or pairwise Gower R^2 < 0.08)
  repeat {
    u_cl <- sort(unique(cl_cur))
    if (length(u_cl) < 2L) break
    merged_any <- FALSE
    # 1. Check undersized clusters (preserving rare azonal specialists down to n >= min_n_azonal)
    cnts <- vapply(u_cl, function(c0) sum(cl_cur == c0), integer(1))
    az_f <- vapply(u_cl, function(c0) .azonal_fidelity_frac(sub_g[cl_cur == c0, , drop = FALSE]), numeric(1))
    too_small <- which((cnts < as.integer(min_n_azonal)) | ((cnts < min_sz_std) & (az_f < 0.70)))
    if (length(too_small) > 0L) {
      sm_c <- u_cl[too_small[which.min(cnts[too_small])]]
      others <- setdiff(u_cl, sm_c)
      dists_o <- vapply(others, function(oc) mean(gd_mat[cl_cur == sm_c, cl_cur == oc, drop = FALSE]), numeric(1))
      cl_cur[cl_cur == sm_c] <- others[which.min(dists_o)]
      merged_any <- TRUE
    } else if (exists("compute_nd_hypervolume_overlap", mode = "function")) {
      # 2. Check pairwise 5D Bhattacharyya overlap & pairwise Gower separation
      worst_bc <- -1.0; merge_pair <- NULL
      for (a in seq_len(length(u_cl) - 1L)) for (b in seq(a + 1L, length(u_cl))) {
        i1 <- which(cl_cur == u_cl[a]); i2 <- which(cl_cur == u_cl[b])
        bc_ab <- compute_nd_hypervolume_overlap(ord_coords[i1, , drop = FALSE], ord_coords[i2, , drop = FALSE], n_mc = 400L, seed = seed)$BC_nd
        if (is.finite(bc_ab) && bc_ab > as.numeric(bc_merge_thresh) && bc_ab > worst_bc) {
          worst_bc <- bc_ab; merge_pair <- c(u_cl[a], u_cl[b])
        }
      }
      if (is.null(merge_pair) && length(u_cl) >= 2L) {
        sufs <- vapply(u_cl, function(c0) sub("^Ecotype_[0-9]+_", "", generate_descriptive_ecotype_label(sub_g[cl_cur == c0, , drop = FALSE], 1L)), character(1))
        best_gd <- 0.28
        for (a in seq_len(length(u_cl) - 1L)) for (b in seq(a + 1L, length(u_cl))) if (sufs[a] == sufs[b]) {
          gd_ab <- mean(gd_mat[cl_cur == u_cl[a], cl_cur == u_cl[b], drop = FALSE])
          if (is.finite(gd_ab) && gd_ab < best_gd) { best_gd <- gd_ab; merge_pair <- c(u_cl[a], u_cl[b]) }
        }
      }
      if (!is.null(merge_pair)) { cl_cur[cl_cur == merge_pair[2L]] <- merge_pair[1L]; merged_any <- TRUE }
    }
    if (!merged_any) break
  }

  u_fin <- sort(unique(cl_cur))
  if (length(u_fin) < 2L) return(fail_ret("Collapsed_After_Overlap_Merge"))
  cl_clean <- match(cl_cur, u_fin)
  K_fin <- length(u_fin)

  # Gate 2: Global Gower PERMANOVA (single-domain edaphic/lithologic divergence fully eligible!)
  perm_r2 <- NA_real_; perm_p <- NA_real_
  if (requireNamespace("vegan", quietly = TRUE)) {
    ad <- rng_exec(seed, tryCatch(vegan::adonis2(stats::as.dist(gd_mat) ~ factor(cl_clean), permutations = 499L), error = function(e) NULL))
    if (!is.null(ad)) { perm_r2 <- as.numeric(ad$R2[1L]); perm_p <- as.numeric(ad$`Pr(>F)`[1L]) }
  }
  if (!is.finite(perm_r2) || perm_r2 < as.numeric(min_permanova_r2) || !is.finite(perm_p) || perm_p > 0.01) {
    return(fail_ret(sprintf("Failed_Gower_PERMANOVA_R2=%.3f_p=%.4f", ifelse(is.finite(perm_r2), perm_r2, 0), ifelse(is.finite(perm_p), perm_p, 1))))
  }

  # Gate 3: 5-fold Spatial-Block OOF Ecotype Predictability (fail-closed on NA)
  oof_bal <- .spatial_block_oof_ecotype_bal_acc(X_mix, cbind(lon_v[idx_geo], lat_v[idx_geo]), cl_clean, n_folds = 5L, seed = seed)
  if (!is.finite(oof_bal) || oof_bal < as.numeric(min_oof_bal_acc)) {
    return(fail_ret(sprintf("Failed_Spatial_OOF_BalAcc=%s", ifelse(is.finite(oof_bal), sprintf("%.3f", oof_bal), "NA"))))
  }

  # Generate unique descriptive genus-general regime names
  raw_lbls <- vapply(seq_len(K_fin), function(k) generate_descriptive_ecotype_label(sub_g[cl_clean == k, , drop = FALSE], k), character(1))
  if (any(duplicated(raw_lbls))) raw_lbls <- make.unique(raw_lbls, sep = "_v")

  out_lbls <- rep(NA_character_, n)
  out_lbls[idx_geo] <- raw_lbls[cl_clean]

  # Abstain coarse (> 1000 m) and edaphically ineligible pins from micro-edaphic ecotypes (retain NA_character_)
  rem_ok <- is.finite(lat_v) & is.finite(lon_v) & !is_nov_famd
  if ("is_edaphic_eligible_coord" %in% names(df)) rem_ok <- rem_ok & !is.na(df$is_edaphic_eligible_coord) & (toupper(as.character(df$is_edaphic_eligible_coord)) %in% c("TRUE", "T", "1"))
  else if ("coordinateUncertaintyInMeters" %in% names(df)) { u_rem <- suppressWarnings(as.numeric(df$coordinateUncertaintyInMeters)); rem_ok <- rem_ok & (is.na(u_rem) | u_rem <= 1000.0) }
  rem_geo <- setdiff(which(rem_ok), idx_geo)
  if (length(rem_geo) > 0L) {
    X_anc_num <- as.matrix(X_mix[, keep_num, drop = FALSE])
    mu_a <- colMeans(X_anc_num, na.rm = TRUE); sd_a <- apply(X_anc_num, 2L, stats::sd, na.rm = TRUE); sd_a[!is.finite(sd_a) | sd_a < 1e-8] <- 1.0
    X_anc_z <- scale(X_anc_num, center = mu_a, scale = sd_a)
    c_mat <- do.call(rbind, lapply(seq_len(K_fin), function(k) colMeans(X_anc_z[cl_clean == k, , drop = FALSE])))
    X_rem_mat <- do.call(cbind, lapply(keep_num, function(cc) suppressWarnings(as.numeric(df[[cc]][rem_geo]))))
    fin_frac <- rowMeans(is.finite(X_rem_mat))
    ok_rem <- which(fin_frac >= 0.50)
    if (length(ok_rem) > 0L) {
      X_rem_imp <- X_rem_mat[ok_rem, , drop = FALSE]
      for (cj in seq_along(keep_num)) { na_j <- !is.finite(X_rem_imp[, cj]); if (any(na_j)) X_rem_imp[na_j, cj] <- stats::median(X_mix[[keep_num[cj]]], na.rm = TRUE) }
      X_rem_z <- scale(X_rem_imp, center = mu_a, scale = sd_a)
      cat_modes <- lapply(keep_cat, function(cc) vapply(seq_len(K_fin), function(k) names(sort(table(as.character(X_mix[[cc]][cl_clean == k])), decreasing = TRUE))[1L], character(1)))
      for (rj in seq_along(ok_rem)) {
        ri <- rem_geo[ok_rem[rj]]; dd <- apply(c_mat, 1L, function(mu) mean((X_rem_z[rj, ] - mu)^2))
        for (ci in seq_along(keep_cat)) {
          cc <- keep_cat[ci]
          rv <- if (identical(cc, "is_rock_outcrop")) ifelse(!is.na(df[[cc]][ri]) & toupper(as.character(df[[cc]][ri])) %in% c("TRUE", "T", "1", "1.0"), "Outcrop_Lithic", "Matrix_Soil") else trimws(as.character(df[[cc]][ri]))
          if (!is.na(rv) && nzchar(rv) && !(tolower(rv) %in% c("na", "unknown", "unknown_lithology"))) dd <- dd + 0.35 * as.numeric(cat_modes[[ci]] != rv)
        }
        out_lbls[ri] <- raw_lbls[which.min(dd)]
      }
    }
  }

  list(
    accepted = TRUE, k_opt = K_fin, labels = out_lbls, reason = "Accepted_FAMD_GMM_PERMANOVA_SpatialOOF",
    famd_coords = ord_coords, famd_idx = idx_geo,
    metrics = list(
      n_dims = n_dims, var_nd_pct = var_nd,
      delta_bic = round(bics[g_sel] - bics[1L], 2),
      delta_icl = round(icls[g_sel] - icls[1L], 2),
      permanova_r2 = round(perm_r2, 4), permanova_p = round(perm_p, 4),
      spatial_oof_bal_acc = round(if (is.finite(oof_bal)) oof_bal else NA_real_, 4),
      cat_predictors = keep_cat, num_predictors = keep_num
    )
  )
}
