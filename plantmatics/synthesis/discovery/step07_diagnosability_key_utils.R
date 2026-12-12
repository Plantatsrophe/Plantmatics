if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: plantmatics/synthesis/discovery/step07_diagnosability_key_utils.R
# Pure POSIX ERE statistical helpers for Stage 6 Candidate Lineage Diagnosability,
# Mondrian Conformal Spatially Blocked Shrinkage CDA, Pairwise Niche Equivalence,
# Non-Clinal Step-Shift Testing, Dichotomous Key Ranking, and 300-DPI PNG Plates.

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
.nz_s06d <- function(x) clean_nonempty_chr_r(x)

.clean_regime_lbl <- function(reg_tok, is_ss = FALSE) {
  if (length(reg_tok) == 0L) return(character(0))
  u <- unique(as.character(reg_tok))
  s <- gsub("^Ecotype_[0-9]+_", "", u)
  s <- gsub("lithic_outcrop_index", "Lithic_Outcrop", s, ignore.case = TRUE)
  s <- gsub("wetland_seepage_index", "Wetland_Seepage", s, ignore.case = TRUE)
  s <- gsub("fine_soil_sand", "Soil_Sand", s, ignore.case = TRUE)
  s <- gsub("fine_soil_ph", "Soil_pH", s, ignore.case = TRUE)
  s <- gsub("fine_bedrock_depth_cm", "Bedrock_Depth", s, ignore.case = TRUE)
  s <- gsub("topo_slope_deg", "Topo_Slope", s, ignore.case = TRUE)
  s <- gsub("summer_moisture_deficit_idx", "Moisture_Deficit", s, ignore.case = TRUE)
  s <- gsub("maritime_continentality_idx", "Continentality", s, ignore.case = TRUE)
  ur <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^A-Za-z0-9_]+", "_", s)))
  res <- ur[match(as.character(reg_tok), u)]; is_ss_v <- rep_len(as.logical(is_ss), length(res))
  ifelse(!is.na(is_ss_v) & is_ss_v & !grepl("^Sensu_Stricto_", res), paste0("Sensu_Stricto_", res), res)
}

hydrate_ecotypes_from_stage4 <- function(df, s4_mc_path) {
  eco_cur <- if ("ecotype_regime" %in% names(df)) .nz_s06d(df$ecotype_regime) else rep("", nrow(df))
  if (any(grepl("^Ecotype_", eco_cur)) || !file.exists(s4_mc_path)) return(df)
  s4 <- tryCatch(utils::read.csv(s4_mc_path, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(s4) == 0L || !("ecotype_regime" %in% names(s4))) return(df)
  s4_eco <- .nz_s06d(s4$ecotype_regime)
  regs <- sort(unique(s4_eco[grepl("^Ecotype_", s4_eco)]))
  if (length(regs) < 2L) return(df)
  s4_map <- stats::setNames(s4_eco[grepl("^Ecotype_", s4_eco)], as.character(s4$catalogNumber[grepl("^Ecotype_", s4_eco)]))
  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))
  has_ll <- is.finite(lat_v) & is.finite(lon_v)
  new_eco <- ifelse(as.character(df$catalogNumber) %in% names(s4_map), s4_map[as.character(df$catalogNumber)], "")
  f_cols <- intersect(c("topo_slope_deg", "lithic_outcrop_index", "fine_bedrock_depth_cm", "fine_soil_sand", "fine_soil_ph", "wetland_seepage_index", "bio12_precip_annual"), intersect(names(df), names(s4)))
  if (length(f_cols) >= 2L && any(has_ll & !nzchar(new_eco))) {
    is_e4 <- grepl("^Ecotype_", s4_eco)
    M4_all <- as.matrix(sapply(f_cols, function(cl) suppressWarnings(as.numeric(s4[[cl]]))))
    keep_fc <- vapply(seq_len(ncol(M4_all)), function(j) mean(is.finite(M4_all[is_e4, j])) >= 0.50, logical(1L))
    f_cols <- f_cols[keep_fc]; M4 <- M4_all[, keep_fc, drop = FALSE]
    ok4 <- is_e4 & (ncol(M4) >= 2L) & (rowMeans(is.finite(M4)) >= 0.50)
    if (length(f_cols) >= 2L && sum(ok4) >= 8L) {
      M4o <- M4[ok4, , drop = FALSE]; med4 <- apply(M4o, 2L, function(v) stats::median(v[is.finite(v)]))
      med4[!is.finite(med4)] <- 0.0
      for (j in seq_len(ncol(M4o))) M4o[!is.finite(M4o[, j]), j] <- med4[j]
      m_c <- colMeans(M4o); s_c <- apply(M4o, 2L, stats::sd); s_c[!is.finite(s_c) | s_c < 1e-6] <- 1.0
      M4s <- scale(M4o, center = m_c, scale = s_c); regs_ok <- regs[regs %in% unique(s4_eco[ok4])]
      meds <- do.call(rbind, lapply(regs_ok, function(rg) apply(M4s[s4_eco[ok4] == rg, , drop = FALSE], 2L, stats::median)))
      rownames(meds) <- regs_ok
      M3 <- as.matrix(sapply(f_cols, function(cl) suppressWarnings(as.numeric(df[[cl]]))))
      fill_idx <- which(has_ll & !nzchar(new_eco) & (rowMeans(is.finite(M3)) >= 0.50))
      if (length(fill_idx) > 0L && length(regs_ok) >= 2L) {
        M3f <- M3[fill_idx, , drop = FALSE]; for (j in seq_len(ncol(M3f))) M3f[!is.finite(M3f[, j]), j] <- med4[j]
        M3s <- scale(M3f, center = m_c, scale = s_c)
        d_mat <- sapply(regs_ok, function(rg) rowSums(sweep(M3s, 2L, meds[rg, ], "-")^2))
        if (is.null(dim(d_mat))) d_mat <- matrix(d_mat, nrow = 1L)
        new_eco[fill_idx] <- regs_ok[max.col(-d_mat, ties.method = "first")]
      }
    }
  }
  df$ecotype_regime <- ifelse(nzchar(new_eco), new_eco, df$ecotype_regime)
  # Anchor sensu stricto ecotype strictly from Step 05 type-locality control or verified homotypic type specimens
  ss_cur <- if ("sensu_stricto_ecotype_regime" %in% names(df)) .nz_s06d(df$sensu_stricto_ecotype_regime) else character(0)
  if (!any(nzchar(ss_cur)) && "is_type_specimen" %in% names(df)) {
    is_t <- !is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)
    cs_v <- if ("concept_synonymy_status" %in% names(df)) tolower(.nz_s06d(df$concept_synonymy_status)) else rep("", nrow(df))
    hom_t <- is_t & !grepl("heterotypic|infraspecific", cs_v) & nzchar(new_eco)
    if (any(hom_t)) df$sensu_stricto_ecotype_regime <- names(sort(table(new_eco[hom_t]), decreasing = TRUE))[1L]
  }
  df
}

.resolve_locus_classicus_mask_s06d <- function(df, lc_csv = "data/taxonomy/curated_locus_classicus.csv") {
  n <- nrow(df); if (n == 0L) return(list(mask = logical(0), wants_lithic = FALSE))
  is_t <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n)
  cs_v <- if ("concept_synonymy_status" %in% names(df)) tolower(.nz_s06d(df$concept_synonymy_status)) else rep("", n)
  sp_v <- if ("species_standardized" %in% names(df)) tolower(.nz_s06d(df$species_standardized)) else rep("", n)
  tb_v <- if ("typified_basionym" %in% names(df)) tolower(.nz_s06d(df$typified_basionym)) else rep("", n)
  ep_sp <- substr(sub("^[^[:space:]]+[[:space:]]+([^[:space:]]+).*$", "\\1", sp_v), 1L, 5L)
  ep_tb <- substr(ifelse(grepl("[[:space:]](var|subsp|ssp|f)[.]?[[:space:]]+[a-z][a-z-]+", tb_v), sub("^.*[[:space:]](var|subsp|ssp|f)[.]?[[:space:]]+([a-z][a-z-]+).*$", "\\2", tb_v), sub("^[^[:space:]]+[[:space:]]+([^[:space:]]+).*$", "\\1", tb_v)), 1L, 5L)
  het_tb <- (cs_v == "infraspecific_taxon" & (!nzchar(ep_tb) | ep_tb != ep_sp)) | (nzchar(tb_v) & (cs_v != "homotypic_synonym") & nzchar(ep_sp) & nzchar(ep_tb) & (ep_tb != ep_sp))
  hom_t <- is_t & !grepl("heterotypic", cs_v) & !het_tb
  u_sp <- unique(sp_v[nzchar(sp_v) & sp_v != "packera sp. nov."]); wants_lithic <- FALSE; lc_hit <- rep(FALSE, n)
  if (length(u_sp) >= 1L && file.exists(lc_csv)) {
    lc_df <- tryCatch(utils::read.csv(lc_csv, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(lc_df) > 0L && all(c("species_standardized", "locus_classicus_text") %in% names(lc_df))) {
      m_lc <- which(tolower(.nz_s06d(lc_df$species_standardized)) %in% u_sp)
      if (length(m_lc) > 0L) {
        lc_txt <- tolower(paste(lc_df$locus_classicus_text[m_lc], if ("topotype_note" %in% names(lc_df)) lc_df$topotype_note[m_lc] else "", collapse = " "))
        wants_lithic <- grepl("flatrock|granit|rock|outcrop|serpentin|limestone|glade|barren|cliff", lc_txt)
        cty_m <- regmatches(lc_txt, gregexpr("[a-z]+([[:space:]]+[a-z]+)?[[:space:]]+count(y|ies)", lc_txt))[[1L]]
        cty_toks <- unique(trimws(gsub("[[:space:]]+(and[[:space:]]+)?count(y|ies)$", "", gsub("^(.*[[:space:]])?and[[:space:]]+", "", cty_m))))
        if (grepl("lancaster[[:space:]]+and[[:space:]]+kershaw", lc_txt)) cty_toks <- unique(c(cty_toks, "lancaster", "kershaw"))
        d_cty <- tolower(gsub("[[:space:]]+county$", "", if ("county" %in% names(df)) .nz_s06d(df$county) else rep("", n)))
        d_loc <- tolower(if ("locality" %in% names(df)) .nz_s06d(df$locality) else rep("", n))
        lith_v <- if ("lithic_outcrop_index" %in% names(df)) suppressWarnings(as.numeric(df$lithic_outcrop_index)) else rep(NA_real_, n)
        ro_v <- if ("is_rock_outcrop" %in% names(df)) (!is.na(df$is_rock_outcrop) & as.logical(df$is_rock_outcrop)) else rep(FALSE, n)
        for (ct in cty_toks[nzchar(cty_toks)]) lc_hit <- lc_hit | (d_cty == ct) | grepl(ct, d_loc, fixed = TRUE)
        if (wants_lithic && any(lc_hit & (ro_v | (is.finite(lith_v) & lith_v >= 0.35)))) lc_hit <- lc_hit & (ro_v | (is.finite(lith_v) & lith_v >= 0.35))
      }
    }
  }
  list(mask = hom_t | lc_hit, wants_lithic = wants_lithic)
}

assign_stage06_candidate_lineages <- function(df, min_n = 5L) {
  n <- nrow(df)
  if (n == 0L) return(list(lineage = character(0), ss_lineage = "", valid_lineages = character(0), n_lineages = 0L))
  sub_v <- if ("taxonomic_treatment_subtype" %in% names(df)) .nz_s06d(df$taxonomic_treatment_subtype) else rep("", n)
  sec_v <- if ("biogeographic_sector" %in% names(df)) .nz_s06d(df$biogeographic_sector) else rep("", n)
  eco_v <- if ("ecotype_regime" %in% names(df)) .nz_s06d(df$ecotype_regime) else rep("", n)
  if (!any(grepl("^Ecotype_", eco_v)) && ("stream_b_ecotype_regime" %in% names(df))) {
    sb_v <- .nz_s06d(df$stream_b_ecotype_regime)
    if (any(grepl("^Ecotype_", sb_v))) eco_v <- sb_v
  }
  ss_v <- if ("sensu_stricto_ecotype_regime" %in% names(df)) .nz_s06d(df$sensu_stricto_ecotype_regime) else rep("", n)
  gmm_v <- if ("gmm_cluster" %in% names(df)) .nz_s06d(df$gmm_cluster) else rep("", n)
  coanc_v <- if ("coancestry_cluster" %in% names(df)) .nz_s06d(df$coancestry_cluster) else if ("genetic_cluster" %in% names(df)) .nz_s06d(df$genetic_cluster) else rep("", n)
  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  has_any_disj <- any(nzchar(sec_v) & sec_v != "Continuous_Range"); has_any_eco <- any(grepl("^Ecotype_", eco_v))
  lc_info <- .resolve_locus_classicus_mask_s06d(df); lc_mask <- lc_info$mask

  ss_tok <- ""
  if (any(lc_mask & grepl("^Ecotype_", eco_v))) ss_tok <- names(sort(table(eco_v[lc_mask & grepl("^Ecotype_", eco_v)]), decreasing = TRUE))[1L]
  else if (length(nz_ss <- ss_v[nzchar(ss_v)]) > 0L) ss_tok <- names(sort(table(nz_ss), decreasing = TRUE))[1L]

  lin <- rep(NA_character_, n)
  if (has_any_disj && !has_any_eco) lin[is.finite(lat_v)] <- "Sensu_Stricto_Primary_Range_Core"
  if (any(m_eco <- grepl("^Ecotype_", eco_v))) lin[m_eco] <- .clean_regime_lbl(eco_v[m_eco], is_ss = nzchar(ss_tok) & (eco_v[m_eco] == ss_tok))
  if (!has_any_eco && !has_any_disj) {
    gmm_num <- suppressWarnings(as.integer(gmm_v))
    gmm_tab <- table(gmm_num[is.finite(gmm_num) & gmm_num >= 1L])
    gmm_bf <- if ("gmm_bayes_factor" %in% names(df)) suppressWarnings(max(as.numeric(df$gmm_bayes_factor), na.rm = TRUE)) else NA_real_
    if (sum(gmm_tab >= min_n) >= 2L && (!is.finite(gmm_bf) || gmm_bf >= 6.0)) {
      ok_g <- is.finite(gmm_num) & (gmm_num %in% as.integer(names(gmm_tab[gmm_tab >= min_n]))) & is.na(lin)
      lin[ok_g] <- paste0("Morphotype_K", gmm_num[ok_g])
    } else if (any(nzchar(coanc_v))) {
      co_clean <- ifelse(grepl("^Geno_Cluster_", coanc_v), coanc_v, ifelse(grepl("^[0-9]+$", coanc_v), paste0("Geno_Cluster_", coanc_v), ""))
      co_tab <- table(co_clean[nzchar(co_clean)])
      if (sum(co_tab >= min_n) >= 2L) {
        ok_c <- (co_clean %in% names(co_tab[co_tab >= min_n])) & is.na(lin)
        lin[ok_c] <- co_clean[ok_c]
      }
    }
  }
  prot_ss <- lc_mask | (has_any_eco & !is.na(lin) & grepl("^Sensu_Stricto_", lin) & (!nzchar(sec_v) | sec_v == "Continuous_Range"))
  u_secs <- unique(sec_v[nzchar(sec_v) & (sec_v != "Continuous_Range")])
  for (sc in u_secs) {
    m_sc <- (sec_v == sc) & !prot_ss; n_sc <- sum(m_sc); if (n_sc < min_n) next
    existing_lbls <- unique(stats::na.omit(lin[m_sc])); max_mut_ov <- 0.0; n_excl <- 0L
    for (el in existing_lbls) {
      n_el <- sum(!is.na(lin) & (lin == el)); n_int <- sum(m_sc & !is.na(lin) & (lin == el))
      if (n_el >= min_n && (n_int / max(1L, n_el)) >= 0.90) n_excl <- n_excl + 1L
      ov_el <- n_int / max(1L, max(n_sc, n_el)); if (ov_el > max_mut_ov) max_mut_ov <- ov_el
    }
    if (n_excl < 2L && max_mut_ov < 0.85) lin[m_sc] <- sc
  }
  m_cry <- (sub_v == "Putative_Cryptic_Species") & nzchar(gmm_v) & !lc_mask; lin[m_cry] <- paste0("Cryptic_Morphotype_K", gmm_v[m_cry])
  cs_v <- if ("concept_synonymy_status" %in% names(df)) .nz_s06d(df$concept_synonymy_status) else rep("", n)
  sp_v <- if ("species_standardized" %in% names(df)) tolower(.nz_s06d(df$species_standardized)) else rep("", n)
  m_nov <- (cs_v == "Putative_Novel_Query") | (sp_v == "packera sp. nov.")
  if (any(m_nov)) lin[m_nov] <- "Putative_Novel_Query"
  tab_l <- table(lin[!is.na(lin)]); valid_l <- names(tab_l[tab_l >= min_n])
  lin[!(lin %in% valid_l)] <- NA_character_
  ss_lin <- if (nzchar(ss_tok)) .clean_regime_lbl(ss_tok, is_ss = TRUE) else ""
  if (!nzchar(ss_lin) || !(ss_lin %in% valid_l)) {
    ss_pref <- valid_l[grepl("^Sensu_Stricto_", valid_l)]
    pool_ss <- if (length(non_nov <- setdiff(valid_l, "Putative_Novel_Query")) >= 1L) non_nov else valid_l
    if (length(ss_pref) >= 1L) ss_lin <- ss_pref[1L]
    else if (length(pool_ss) >= 1L) {
      tez_v <- if ("type_edaphic_z_score" %in% names(df)) suppressWarnings(as.numeric(df$type_edaphic_z_score)) else rep(NA_real_, n)
      lith_v <- if ("lithic_outcrop_index" %in% names(df)) suppressWarnings(as.numeric(df$lithic_outcrop_index)) else rep(NA_real_, n)
      sc_ss <- vapply(pool_ss, function(gl) {
        ig <- which(!is.na(lin) & lin == gl)
        100.0 * sum(lc_mask[ig]) - (if (any(is.finite(tez_v[ig]))) stats::median(tez_v[ig], na.rm = TRUE) else 0.0) +
          (if (lc_info$wants_lithic && any(is.finite(lith_v[ig]))) 5.0 * stats::median(lith_v[ig], na.rm = TRUE) else 0.0)
      }, numeric(1L))
      ss_lin <- pool_ss[order(-sc_ss, pool_ss)[1L]]
    } else ss_lin <- ""
  }
  list(lineage = lin, ss_lineage = ss_lin, valid_lineages = sort(valid_l), n_lineages = length(valid_l))
}

select_stage06_morph_features <- function(df, lineage_vec = NULL) {
  pc_cols <- utils::head(grep("^PC[0-9]+$", names(df), value = TRUE), 6L)
  ect_cols <- intersect(c("ECT_PC1", "ECT_PC2", "ECT_PC3", "ect_lobe_complexity"), names(df))
  sparse_organ_cols <- c("log1p_capitulum_count", "phyllary_tip_melanism_l", "corymb_peduncle_spacing_mm", "root_spread_ar", "stolon_bridge_score", "vest_wool_whiteness_idx", "vest_white_wool_frac", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast", "abaxial_cie_l_sheet_delta")
  arch_cols <- intersect(c("aspect_ratio", "solidity", "dissection_index", "basal_cordate_index", "terminal_lobe_area_frac", "margin_serration_index", "margin_tooth_acuteness", "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm", "auriculate_clasping_score", "heteroblasty_ect_distance", "base_angle_deg", "apex_angle_deg", "lamina_curvature", "petiole_to_blade_ratio", sparse_organ_cols), names(df))
  cand <- unique(c(pc_cols, ect_cols, arch_cols)); hi_cov_cols <- c("auriculate_clasping_score", "heteroblasty_ect_distance")
  use_mask <- if (!is.null(lineage_vec) && sum(!is.na(lineage_vec)) >= 12L) !is.na(lineage_vec) else rep(TRUE, nrow(df))
  denom <- max(1L, sum(use_mask)); keep <- character(0)
  for (cl in cand) {
    fin <- suppressWarnings(as.numeric(df[[cl]][use_mask])); fin <- fin[is.finite(fin)]
    req_cov <- if (cl %in% hi_cov_cols) 0.90 else if (cl %in% sparse_organ_cols) 0.25 else 0.55
    if (length(fin) >= 12L && stats::sd(fin) > 1e-6 && (length(fin) / denom) >= req_cov) keep <- c(keep, cl)
  }
  keep
}

.fit_shrinkage_lda_equal_prior <- function(X_tr, y_tr) {
  classes <- sort(unique(y_tr)); G <- length(classes); p <- ncol(X_tr); N <- nrow(X_tr)
  mu_mat <- matrix(0.0, nrow = G, ncol = p, dimnames = list(classes, colnames(X_tr))); S_W <- matrix(0.0, nrow = p, ncol = p)
  for (g in classes) {
    Xg <- X_tr[which(y_tr == g), , drop = FALSE]; mu_g <- colMeans(Xg); mu_mat[g, ] <- mu_g
    S_W <- S_W + crossprod(sweep(Xg, 2L, mu_g, "-"))
  }
  S_W <- S_W / max(1.0, N - G); lam <- min(0.55, max(0.08, p / max(1.0, N - G)))
  d_diag <- diag(S_W); d_diag[!is.finite(d_diag) | d_diag < 1e-6] <- 1.0
  Sigma <- (1.0 - lam) * S_W + lam * diag(d_diag, nrow = p)
  list(classes = classes, mu = mu_mat, Sigma_inv = tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma)))
}

.predict_shrinkage_lda <- function(model, X_te) {
  G <- length(model$classes); n <- nrow(X_te); log_p <- matrix(0.0, nrow = n, ncol = G, dimnames = list(NULL, model$classes))
  for (k in seq_len(G)) {
    diff_k <- sweep(X_te, 2L, model$mu[model$classes[k], ], "-")
    log_p[, k] <- -0.5 * pmax(0.0, rowSums((diff_k %*% model$Sigma_inv) * diff_k))
  }
  P <- exp(sweep(log_p, 1L, apply(log_p, 1L, max), "-")); P <- sweep(P, 1L, pmax(1e-12, rowSums(P)), "/")
  list(pred = model$classes[max.col(P, ties.method = "first")], prob = P, max_prob = apply(P, 1L, max))
}

run_candidate_lineage_oof_cda <- function(df, lineage_vec, morph_cols = NULL, seed = 42L) {
  n <- nrow(df); valid_lin <- sort(unique(stats::na.omit(lineage_vec))); G <- length(valid_lin)
  if (is.null(morph_cols)) morph_cols <- select_stage06_morph_features(df, lineage_vec = lineage_vec)
  morph_cols <- intersect(morph_cols, names(df))
  if (G < 2L || length(morph_cols) < 2L) {
    return(list(available = FALSE, global_oof_acc = NA_real_, recall_by_lin = stats::setNames(rep(NA_real_, G), valid_lin),
                oof_pred = rep(NA_character_, n), oof_prob = rep(NA_real_, n), cv1 = rep(NA_real_, n), cv2 = rep(NA_real_, n), pair_df = data.frame()))
  }
  tier_v <- if ("determiner_tier" %in% names(df)) .nz_s06d(df$determiner_tier) else rep("Tier_2_Silver", n)
  is_type_v <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n)
  is_basal_v <- if ("morph_tier_source" %in% names(df)) !(.nz_s06d(df$morph_tier_source) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, n)
  is_co_bad <- if ("is_contour_outlier" %in% names(df)) (!is.na(df$is_contour_outlier) & as.logical(df$is_contour_outlier) & !is_type_v) else rep(FALSE, n)
  train_mask <- !is.na(lineage_vec) & is_basal_v & !is_co_bad & (tier_v %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_2_Silver") | is_type_v)
  for (g in valid_lin) if (sum(train_mask & lineage_vec == g, na.rm = TRUE) < 8L) train_mask[!is.na(lineage_vec) & lineage_vec == g & is_basal_v & !is_co_bad] <- TRUE
  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  st_v <- if ("stateProvince" %in% names(df)) .nz_s06d(df$stateProvince) else rep("UNK", n)
  inst_v <- if ("institutionCode" %in% names(df)) .nz_s06d(df$institutionCode) else rep("INST", n)
  blk_v <- ifelse(is.finite(lat_v) & is.finite(lon_v), paste0("GEO_", round(lat_v / 0.225), "_", round(lon_v / 0.275)), paste0("ADM_", st_v, "_", inst_v))

  tr_idx <- which(train_mask); set.seed(seed); K_folds <- 5L; fold_assign <- integer(length(tr_idx)); single_deme_lin <- character(0)
  for (g in valid_lin) {
    loc_g <- which(lineage_vec[tr_idx] == g); blks_g <- unique(blk_v[tr_idx[loc_g]])
    if (length(blks_g) >= 2L) {
      blk_f <- stats::setNames(((seq_along(blks_g) - 1L) %% min(K_folds, length(blks_g))) + 1L, sample(blks_g))
      fold_assign[loc_g] <- blk_f[blk_v[tr_idx[loc_g]]]
    } else {
      single_deme_lin <- c(single_deme_lin, g); fold_assign[loc_g] <- 0L
    }
  }
  phot_cols <- intersect(c("blade_cie_l_median", "blade_cie_a_median", "blade_cie_b_median", "phyllary_tip_melanism_l", "abaxial_cie_l_sheet_delta"), morph_cols)
  center_phot_fold <- function(X_tr_m, inst_tr, X_te_m, inst_te) {
    if (length(phot_cols) == 0L || !any(nzchar(inst_tr))) return(list(tr = X_tr_m, te = X_te_m))
    for (pc in intersect(phot_cols, colnames(X_tr_m))) {
      vt <- X_tr_m[, pc]; ok <- is.finite(vt) & nzchar(inst_tr); if (sum(ok) < 20L) next
      gm <- stats::median(vt[ok]); tb <- table(inst_tr[ok])
      for (ic in names(tb[tb >= 8L])) {
        sh <- (as.numeric(tb[[ic]]) / (as.numeric(tb[[ic]]) + 10.0)) * (stats::median(vt[ok & inst_tr == ic]) - gm)
        X_tr_m[inst_tr == ic, pc] <- X_tr_m[inst_tr == ic, pc] - sh; X_te_m[inst_te == ic, pc] <- X_te_m[inst_te == ic, pc] - sh
      }
    }
    list(tr = X_tr_m, te = X_te_m)
  }

  X_unimp <- as.matrix(df[, morph_cols, drop = FALSE]); storage.mode(X_unimp) <- "double"
  oof_pred_tr <- rep(NA_character_, length(tr_idx)); oof_prob_tr <- rep(NA_real_, length(tr_idx))
  oof_mat_tr <- matrix(NA_real_, nrow = length(tr_idx), ncol = G, dimnames = list(NULL, valid_lin))
  for (f in sort(unique(fold_assign[fold_assign >= 1L]))) {
    in_te <- which(fold_assign == f); in_tr <- which(fold_assign != f)
    if (length(in_tr) < G + 2L || length(unique(lineage_vec[tr_idx[in_tr]])) < G) next
    f_cols <- intersect(morph_cols, select_stage06_morph_features(df[tr_idx[in_tr], , drop = FALSE], lineage_vec = lineage_vec[tr_idx[in_tr]]))
    if (length(f_cols) < 2L) f_cols <- morph_cols
    cp_f <- center_phot_fold(X_unimp[tr_idx[in_tr], f_cols, drop = FALSE], inst_v[tr_idx[in_tr]], X_unimp[tr_idx[in_te], f_cols, drop = FALSE], inst_v[tr_idx[in_te]])
    X_f_tr <- cp_f$tr; X_f_te <- cp_f$te
    for (j in seq_len(ncol(X_f_tr))) {
      mj <- stats::median(X_f_tr[is.finite(X_f_tr[, j]), j]); if (!is.finite(mj)) mj <- 0.0
      X_f_tr[!is.finite(X_f_tr[, j]), j] <- mj; X_f_te[!is.finite(X_f_te[, j]), j] <- mj
    }
    m_f <- colMeans(X_f_tr); s_f <- apply(X_f_tr, 2L, stats::sd); s_f[!is.finite(s_f) | s_f < 1e-6] <- 1.0
    mdl_f <- .fit_shrinkage_lda_equal_prior(scale(X_f_tr, center = m_f, scale = s_f), lineage_vec[tr_idx[in_tr]])
    pr_f <- .predict_shrinkage_lda(mdl_f, scale(X_f_te, center = m_f, scale = s_f))
    oof_pred_tr[in_te] <- pr_f$pred; oof_prob_tr[in_te] <- pr_f$max_prob; oof_mat_tr[in_te, colnames(pr_f$prob)] <- pr_f$prob
  }

  cap_raw_tr <- if ("capitula_count" %in% names(df)) suppressWarnings(as.numeric(df$capitula_count[tr_idx])) else if ("total_capitula" %in% names(df)) suppressWarnings(as.numeric(df$total_capitula[tr_idx])) else rep(NA_real_, length(tr_idx))
  repro_mc <- intersect(c("log1p_capitulum_count"), colnames(X_unimp))
  has_repro_tr <- (is.finite(cap_raw_tr) & cap_raw_tr >= 1.0) | (if (length(repro_mc) > 0L) rowSums(is.finite(X_unimp[tr_idx, repro_mc, drop = FALSE])) >= 1L else rep(FALSE, length(tr_idx)))
  repro_recall <- stats::setNames(vapply(valid_lin, function(g) {
    ig <- which(lineage_vec[tr_idx] == g & has_repro_tr & !is.na(oof_pred_tr))
    if (!(g %in% single_deme_lin) && length(ig) >= 4L) mean(oof_pred_tr[ig] == g) else NA_real_
  }, numeric(1L)), valid_lin)
  repro_oof_acc <- if (all(is.finite(repro_recall))) mean(repro_recall) else NA_real_

  recall_by_lin <- stats::setNames(rep(NA_real_, G), valid_lin)
  for (g in setdiff(valid_lin, single_deme_lin)) {
    ig <- which(lineage_vec[tr_idx] == g & !is.na(oof_pred_tr))
    if (length(ig) > 0L) recall_by_lin[g] <- mean(oof_pred_tr[ig] == g)
  }
  global_oof_acc <- if (length(single_deme_lin) == 0L && any(is.finite(recall_by_lin))) mean(recall_by_lin, na.rm = TRUE) else NA_real_
  cp_all <- center_phot_fold(X_unimp[tr_idx, , drop = FALSE], inst_v[tr_idx], X_unimp, inst_v); X_raw <- cp_all$te
  for (j in seq_len(ncol(X_raw))) {
    mj <- stats::median(cp_all$tr[is.finite(cp_all$tr[, j]), j]); if (!is.finite(mj)) mj <- 0.0
    X_raw[!is.finite(X_raw[, j]), j] <- mj
  }

  # Full model for canonical axes and ungeoreferenced / Bronze projection
  m_all <- colMeans(X_raw[tr_idx, , drop = FALSE])
  s_all <- apply(X_raw[tr_idx, , drop = FALSE], 2L, stats::sd); s_all[!is.finite(s_all) | s_all < 1e-6] <- 1.0
  X_all_s <- scale(X_raw, center = m_all, scale = s_all)
  mdl_full <- .fit_shrinkage_lda_equal_prior(X_all_s[tr_idx, , drop = FALSE], lineage_vec[tr_idx])
  pr_all <- .predict_shrinkage_lda(mdl_full, X_all_s)
  prob_mat_full <- pr_all$prob; prob_mat_full[tr_idx, colnames(oof_mat_tr)] <- ifelse(is.finite(oof_mat_tr), oof_mat_tr, prob_mat_full[tr_idx, colnames(oof_mat_tr)])
  prob_mat_full[!is_basal_v, ] <- NA_real_
  oof_pred_full <- pr_all$pred; oof_prob_full <- pr_all$max_prob
  oof_pred_full[tr_idx] <- oof_pred_tr; oof_prob_full[tr_idx] <- oof_prob_tr
  oof_pred_full[!is_basal_v] <- NA_character_; oof_prob_full[!is_basal_v] <- NA_real_

  # Canonical variates CV1, CV2 from between-group scatter in whitened space
  B_cov <- stats::cov(mdl_full$mu); eig_c <- tryCatch(eigen(mdl_full$Sigma_inv %*% B_cov), error = function(e) NULL)
  cv1 <- rep(NA_real_, n); cv2 <- rep(NA_real_, n)
  if (!is.null(eig_c)) {
    V_re <- Re(eig_c$vectors); cv1 <- as.numeric(X_all_s %*% V_re[, 1L]); cv1[!is_basal_v | is_co_bad] <- NA_real_
    cv2 <- if (ncol(V_re) >= 2L && G >= 3L) as.numeric(X_all_s %*% V_re[, 2L]) else as.numeric(X_all_s[, 1L]); cv2[!is_basal_v | is_co_bad] <- NA_real_
  }

  # Out-of-fold Mondrian conformal singleton separation & regime-aware pairwise tests
  if (!exists("evaluate_stage06_pairwise_conformal_cline_r", mode = "function") && file.exists("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")) {
    source("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")
  }
  pw_bundle <- evaluate_stage06_pairwise_conformal_cline_r(df, tr_idx, lineage_vec, valid_lin, oof_mat_tr, mdl_full, X_all_s, lat_v, lon_v, blk_v, seed = seed)
  list(available = TRUE, global_oof_acc = global_oof_acc, recall_by_lin = recall_by_lin,
       global_conformal_singleton_rate = pw_bundle$conf_res$global_singleton_rate,
       conformal_singleton_by_lin = pw_bundle$conf_res$singleton_by_class,
       global_conformal_singleton_rate_a20 = pw_bundle$conf_res_a20$global_singleton_rate,
       conformal_singleton_by_lin_a20 = pw_bundle$conf_res_a20$singleton_by_class,
       repro_oof_acc = repro_oof_acc, repro_recall_by_lin = repro_recall,
       oof_pred = oof_pred_full, oof_prob = oof_prob_full, oof_prob_mat = prob_mat_full, cv1 = cv1, cv2 = cv2,
       pair_df = pw_bundle$pair_df)
}
evaluate_stage06_oof_cda <- run_candidate_lineage_oof_cda

.schoener_d_2d <- function(M, g_vec, ga, gb, bins = 64L) {
  in_p <- !is.na(g_vec) & (g_vec %in% c(ga, gb)) & (rowSums(is.finite(M)) > 0L)
  if (sum(in_p & g_vec == ga) < 4L || sum(in_p & g_vec == gb) < 4L || ncol(M) == 0L) return(NA_real_)
  Mp <- M[in_p, , drop = FALSE]
  kf <- vapply(seq_len(ncol(Mp)), function(j) mean(is.finite(Mp[, j])) >= 0.50 && isTRUE(stats::sd(Mp[, j], na.rm = TRUE) > 1e-8), logical(1L))
  if (!any(kf)) kf <- vapply(seq_len(ncol(Mp)), function(j) mean(is.finite(Mp[, j])) >= 0.50, logical(1L))
  if (!any(kf)) return(NA_real_)
  M_sub <- M[, kf, drop = FALSE]; ok <- in_p & (rowMeans(is.finite(M_sub)) >= 0.50)
  if (sum(ok & g_vec == ga) < 4L || sum(ok & g_vec == gb) < 4L) return(NA_real_)
  M_ok <- M_sub[ok, , drop = FALSE]
  for (j in seq_len(ncol(M_ok))) { mj <- stats::median(M_ok[is.finite(M_ok[, j]), j]); M_ok[!is.finite(M_ok[, j]), j] <- if (is.finite(mj)) mj else 0.0 }
  Ms <- scale(M_ok); Ms[!is.finite(Ms)] <- 0.0; g_ok <- g_vec[ok]
  pc <- tryCatch(stats::prcomp(Ms, rank. = 2L)$x, error = function(e) Ms[, seq_len(min(2L, ncol(Ms))), drop = FALSE])
  .safe_bw <- function(v, span_ref) {
    h <- suppressWarnings(tryCatch(MASS::bandwidth.nrd(v), error = function(e) NA_real_))
    if (is.finite(h) && h > 1e-6) h else if (is.finite(sv <- stats::sd(v, na.rm = TRUE)) && sv > 1e-6) max(1e-3, 1.06 * sv * length(v)^(-0.2)) else max(1e-3, 0.05 * max(span_ref, 1.0))
  }
  if (ncol(pc) == 1L) {
    r1 <- range(pc[, 1L]); pad1 <- max(0.25, 0.15 * diff(r1))
    da <- stats::density(pc[g_ok == ga, 1L], bw = .safe_bw(pc[g_ok == ga, 1L], diff(r1)), from = r1[1L] - pad1, to = r1[2L] + pad1, n = bins)$y
    db <- stats::density(pc[g_ok == gb, 1L], bw = .safe_bw(pc[g_ok == gb, 1L], diff(r1)), from = r1[1L] - pad1, to = r1[2L] + pad1, n = bins)$y
    pa1 <- pmax(0.0, da) / max(1e-12, sum(pmax(0.0, da))); pb1 <- pmax(0.0, db) / max(1e-12, sum(pmax(0.0, db)))
    return(round(1.0 - 0.5 * sum(abs(pa1 - pb1)), 4))
  }
  r1 <- range(pc[, 1L]); r2 <- range(pc[, 2L]); pad1 <- max(0.25, 0.15 * diff(r1)); pad2 <- max(0.25, 0.15 * diff(r2))
  lims <- c(r1[1L] - pad1, r1[2L] + pad1, r2[1L] - pad2, r2[2L] + pad2)
  ha <- c(.safe_bw(pc[g_ok == ga, 1L], diff(r1)), .safe_bw(pc[g_ok == ga, 2L], diff(r2)))
  hb <- c(.safe_bw(pc[g_ok == gb, 1L], diff(r1)), .safe_bw(pc[g_ok == gb, 2L], diff(r2)))
  ka <- MASS::kde2d(pc[g_ok == ga, 1L], pc[g_ok == ga, 2L], h = ha, n = bins, lims = lims)$z
  kb <- MASS::kde2d(pc[g_ok == gb, 1L], pc[g_ok == gb, 2L], h = hb, n = bins, lims = lims)$z
  p_a <- as.numeric(ka) / max(1e-12, sum(ka)); p_b <- as.numeric(kb) / max(1e-12, sum(kb))
  round(1.0 - 0.5 * sum(abs(p_a - p_b)), 4)
}

augment_pairwise_niche_and_pheno <- function(df, lineage_vec, pair_df) {
  if (nrow(pair_df) == 0L) return(pair_df)
  clim_cols <- grep("^bio[0-9]+($|_)", names(df), value = TRUE)
  edaph_cols <- intersect(c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "lithic_outcrop_index", "dtb_abs_cm_250m", "sedimentary_thickness_m", "fine_bedrock_depth_cm", "topo_tpi_100m", "topo_tpi_1000m", "topo_tri_500m", "fine_soil_sand", "fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "wetland_seepage_index", "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"), names(df))
  M_clim <- if (length(clim_cols) >= 2L) as.matrix(sapply(clim_cols, function(cl) suppressWarnings(as.numeric(df[[cl]])))) else NULL
  M_edaph <- if (length(edaph_cols) >= 2L) as.matrix(sapply(edaph_cols, function(cl) suppressWarnings(as.numeric(df[[cl]])))) else NULL
  ed_flag <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, nrow(df))
  cent_m <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & toupper(trimws(as.character(df$is_centroid_or_inst_coord))) %in% c("1", "1.0", "TRUE", "T", "YES")) else rep(FALSE, nrow(df))
  unc_col <- if ("coordinateUncertaintyInMeters" %in% names(df)) "coordinateUncertaintyInMeters" else if ("coordinateUncertainty" %in% names(df)) "coordinateUncertainty" else ""
  ed_ok <- if (nzchar(unc_col)) {
    uv <- suppressWarnings(as.numeric(df[[unc_col]]))
    ok_d <- !cent_m & is.finite(uv) & (uv > 0.0) & (uv <= 2500.0)
    if (any(ok_d)) ok_d | (ed_flag & !cent_m) else (ed_flag & !cent_m)
  } else (ed_flag & !cent_m)
  hop_v <- if ("hopkins_adjusted_doy" %in% names(df)) suppressWarnings(as.numeric(df$hopkins_adjusted_doy)) else rep(NA_real_, nrow(df))
  anth_v <- if ("is_active_anthesis" %in% names(df)) (!is.na(df$is_active_anthesis) & as.logical(df$is_active_anthesis)) else rep(TRUE, nrow(df))
  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))
  dm_all <- if (exists("build_15km_deme_ids_s07", mode = "function")) build_15km_deme_ids_s07(df) else paste0("R_", seq_len(nrow(df)))
  focal_sp_p <- if ("species_standardized" %in% names(df)) { sp <- .nz_s06d(df$species_standardized); sp <- sp[nzchar(sp)]; if (length(sp) > 0L) names(sort(table(sp), decreasing = TRUE))[1L] else "" } else ""
  tg_p <- if (exists("load_congeneric_target_group_vouchers_r", mode = "function")) tryCatch(load_congeneric_target_group_vouchers_r(), error = function(e) NULL) else NULL
  bg_p_path <- file.path("data", ".pipeline_cache", "env_bg_quadrature", "na_bg_quadrature_v3.rds")
  bg_p <- if (file.exists(bg_p_path)) tryCatch(readRDS(bg_p_path), error = function(e) NULL) else NULL

  lin_ed <- ifelse(ed_ok, lineage_vec, NA_character_)
  eval_p <- function(i) {
    ga <- pair_df$lineage_a[i]; gb <- pair_df$lineage_b[i]
    dc <- if (!is.null(M_clim)) .schoener_d_2d(M_clim, lineage_vec, ga, gb) else NA_real_
    de <- if (!is.null(M_edaph)) .schoener_d_2d(M_edaph, lin_ed, ga, gb) else NA_real_
    iha <- which(!is.na(lineage_vec) & lineage_vec == ga & anth_v & is.finite(hop_v))
    ihb <- which(!is.na(lineage_vec) & lineage_vec == gb & anth_v & is.finite(hop_v))
    ha <- hop_v[iha]; hb <- hop_v[ihb]
    dd <- if (length(ha) >= 3L && length(hb) >= 3L) {
      tha <- atan2(mean(sin(2 * pi * ha / 365.25)), mean(cos(2 * pi * ha / 365.25)))
      thb <- atan2(mean(sin(2 * pi * hb / 365.25)), mean(cos(2 * pi * hb / 365.25)))
      round(abs(atan2(sin(tha - thb), cos(tha - thb))) * 365.25 / (2 * pi), 1)
    } else NA_real_
    pp <- if (length(ha) >= 3L && length(hb) >= 3L && exists("deme_blocked_perm_test_2group_r", mode = "function")) {
      deme_blocked_perm_test_2group_r(c(ha, hb), c(rep(0L, length(ha)), rep(1L, length(hb))), dm_all[c(iha, ihb)], is_circular = TRUE, n_perm = 199L, seed = 42L + i)
    } else NA_real_
    ia <- which(!is.na(lineage_vec) & lineage_vec == ga & is.finite(lat_v) & is.finite(lon_v))
    ib <- which(!is.na(lineage_vec) & lineage_vec == gb & is.finite(lat_v) & is.finite(lon_v))
    al <- if (length(ia) >= 1L && length(ib) >= 1L && exists("evaluate_pair_allopatry_for_stage06_r", mode = "function")) {
      evaluate_pair_allopatry_for_stage06_r(lat_v[ia], lon_v[ia], lat_v[ib], lon_v[ib], focal_taxon = focal_sp_p, tg_vouchers = tg_p, bg_quad = bg_p, env_a = df[ia, , drop = FALSE], env_b = df[ib, , drop = FALSE])
    } else list(gk = NA_real_, bt = "Unresolved_Contact", tg_n = 0L, tg_p = NA_real_, tr_p = NA_real_, is_ver = FALSE)
    list(dc = dc, de = de, dd = dd, pp = pp, gk = al$gk, bt = al$bt, tg_n = al$tg_n, tg_p = al$tg_p, tr_p = al$tr_p, is_ver = al$is_ver)
  }
  nw_p <- if (nrow(pair_df) >= 2L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, nrow(pair_df)) else 1L
  pr_l <- if (nw_p > 1L) plantmatics_par_lapply(seq_len(nrow(pair_df)), eval_p, mc.cores = nw_p) else lapply(seq_len(nrow(pair_df)), eval_p)
  pair_df$d_clim <- vapply(pr_l, `[[`, numeric(1L), "dc"); pair_df$d_edaph <- vapply(pr_l, `[[`, numeric(1L), "de")
  pair_df$delta_hopkins_doy_days <- vapply(pr_l, `[[`, numeric(1L), "dd"); pair_df$pheno_deme_perm_p <- round(vapply(pr_l, `[[`, numeric(1L), "pp"), 4)
  pair_df$min_interlineage_gap_km <- vapply(pr_l, `[[`, numeric(1L), "gk"); pair_df$contact_or_barrier_mode <- vapply(pr_l, `[[`, character(1L), "bt")
  pair_df$allopatry_target_group_n <- vapply(pr_l, `[[`, integer(1L), "tg_n"); pair_df$allopatry_target_group_p <- vapply(pr_l, `[[`, numeric(1L), "tg_p")
  pair_df$allopatry_suitability_trough_p <- vapply(pr_l, `[[`, numeric(1L), "tr_p"); pair_df$is_verified_biological_allopatry <- vapply(pr_l, `[[`, logical(1L), "is_ver"); pair_df
}

build_dichotomous_key_table <- function(df, lineage_vec) {
  valid_lin <- sort(unique(stats::na.omit(lineage_vec))); if (length(valid_lin) < 2L) return(data.frame())
  if (!("capitula_count" %in% names(df)) && ("total_capitula" %in% names(df))) df$capitula_count <- df$total_capitula
  is_cal <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm) & as.logical(df$is_calibrated_mm)) else rep(FALSE, nrow(df))
  is_bas_k <- if ("morph_tier_source" %in% names(df)) !(.nz_s06d(df$morph_tier_source) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
  non_bas_tr <- c("involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "plant_height_cm", "auriculate_clasping_score", "heteroblasty_ect_distance", "capitula_count", "phyllary_tip_melanism_l", "root_spread_ar", "stolon_bridge_score")
  mm_traits <- c("blade_length_mm", "blade_width_mm", "petiole_length_mm", "involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "plant_height_cm")
  ratio_traits <- c("aspect_ratio", "petiole_to_blade_ratio", "solidity", "dissection_index", "basal_cordate_index", "terminal_lobe_area_frac", "base_angle_deg", "apex_angle_deg", "margin_serration_index", "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm", "auriculate_clasping_score", "heteroblasty_ect_distance", "capitula_count", "phyllary_tip_melanism_l", "root_spread_ar", "stolon_bridge_score", "vest_wool_whiteness_idx", "vest_white_wool_frac", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast", "abaxial_cie_l_sheet_delta")
  cand_t <- intersect(c(mm_traits, ratio_traits), names(df)); rows_k <- list()
  for (tr in cand_t) {
    v <- suppressWarnings(as.numeric(df[[tr]])); if (!(tr %in% non_bas_tr)) v[!is_bas_k] <- NA_real_
    if (tr %in% mm_traits) v[!is_cal] <- NA_real_
    if (identical(tr, "capitula_count")) v[!is.finite(v) | v < 1.0] <- NA_real_
    ok <- !is.na(lineage_vec) & is.finite(v)
    cnt_by_g <- table(factor(lineage_vec[ok], levels = valid_lin))
    min_g_n <- min(as.integer(cnt_by_g))
    if (min_g_n < 4L) next
    kw <- tryCatch(stats::kruskal.test(v[ok] ~ factor(lineage_vec[ok])), error = function(e) NULL)
    if (is.null(kw)) next
    N_ok <- sum(ok); G_ok <- length(valid_lin)
    eta_h <- max(0.0, (as.numeric(kw$statistic) - G_ok + 1.0) / max(1.0, N_ok - G_ok))
    q25_v <- numeric(G_ok); q75_v <- numeric(G_ok); summ_parts <- character(G_ok)
    for (k in seq_along(valid_lin)) {
      vg <- v[ok & lineage_vec == valid_lin[k]]
      qs <- as.numeric(stats::quantile(vg, c(0.25, 0.50, 0.75), na.rm = TRUE))
      q25_v[k] <- qs[1L]; q75_v[k] <- qs[3L]
      summ_parts[k] <- sprintf("%s: %.2f [%.2f to %.2f] (n=%d)", valid_lin[k], qs[2L], qs[1L], qs[3L], length(vg))
    }
    req_iqr_n <- if (nrow(df) >= 50L) 10L else 4L; non_ov_pairs <- character(0)
    if (min_g_n >= req_iqr_n) for (a in seq_len(G_ok - 1L)) for (b in (a + 1L):G_ok) if (q25_v[a] > q75_v[b] || q25_v[b] > q75_v[a]) non_ov_pairs <- c(non_ov_pairs, paste0(valid_lin[a], "||", valid_lin[b]))
    rows_k[[length(rows_k) + 1L]] <- data.frame(
      trait_name = tr, is_physical_mm = (tr %in% mm_traits), n_measured = N_ok, min_group_n = min_g_n,
      kw_statistic = round(as.numeric(kw$statistic), 2), kw_p_value = as.numeric(kw$p.value),
      eta_sq = round(eta_h, 4), has_non_overlapping_iqr = (length(non_ov_pairs) > 0L),
      non_overlapping_pairs = paste(non_ov_pairs, collapse = ";"),
      lineage_iqr_summary = paste(summ_parts, collapse = " | "), stringsAsFactors = FALSE
    )
  }
  if (length(rows_k) == 0L) return(data.frame())
  kdf <- do.call(rbind, rows_k)
  kdf$kw_q_value <- signif(stats::p.adjust(kdf$kw_p_value, method = "BH"), 4)
  kdf$kw_p_value <- signif(kdf$kw_p_value, 4)
  kdf[order(-as.integer(kdf$has_non_overlapping_iqr), -kdf$eta_sq), , drop = FALSE]
}

