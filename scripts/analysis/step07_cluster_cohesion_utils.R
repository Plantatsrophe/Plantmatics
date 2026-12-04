if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.norm_collector_surname <- function(cv) {
  cv_chr <- as.character(cv); if (length(cv_chr) == 0L) return(character(0))
  u <- unique(cv_chr)
  u_res <- vapply(u, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    x <- tolower(trimws(s))
    x <- gsub("(^|[^a-z0-9_])(et[[:space:]]+al\\.?|jr\\.?|sr\\.?|ii|iii|iv|dr\\.?|prof\\.?)($|[^a-z0-9_])", " ", x)
    x <- strsplit(x, "([[:space:]]*[;&][[:space:]]*|[[:space:]]+(and|with)([[:space:]]+|$))")[[1L]][1L]
    if (grepl(",", x, fixed = TRUE)) {
      sur <- trimws(strsplit(x, ",", fixed = TRUE)[[1L]][1L])
    } else {
      toks <- strsplit(gsub("[^a-z[:space:]-]+", " ", x), "[[:space:]]+")[[1L]]; toks <- toks[nchar(toks) >= 2L]
      sur <- if (length(toks) > 0L) toks[length(toks)] else ""
    }
    gsub("[^a-z-]", "", sur)
  }, character(1), USE.NAMES = FALSE)
  u_res[match(cv_chr, u)]
}

.make_step07_idx_hash <- function(idx_v, key_v) {
  e <- new.env(hash = TRUE, parent = emptyenv()); ok <- !is.na(key_v) & nzchar(key_v)
  if (any(ok)) list2env(split(idx_v[ok], substr(key_v[ok], 1L, 250L)), envir = e)
  e
}

.query_ll_grid_10km <- function(lat_i, lon_i, grid_env, n_tot) {
  if (is.null(grid_env)) return(seq_len(n_tot))
  if (abs(lon_i) > 179.0) return(seq_len(n_tot))
  gy_i <- as.integer(floor(lat_i * 10.0)); gx_i <- as.integer(floor(lon_i * 10.0))
  rx <- max(1L, as.integer(ceiling((10.0 / (111.0 * max(0.05, cos((abs(lat_i) + 0.1) * pi / 180.0)))) / 0.1)))
  out <- integer(0)
  for (dy in -1L:1L) for (dx in seq.int(-rx, rx)) {
    hit <- get0(paste0(gy_i + dy, ":", gx_i + dx), envir = grid_env, inherits = FALSE)
    if (length(hit) > 0L) out <- c(out, hit)
  }
  out
}

.county_eval_for_taxon_ctx <- function(row_i, ctx, bg_ctx) {
  sc_i <- bg_ctx$state_cnty_geo[row_i]; st_i <- bg_ctx$state_vec_geo[row_i]; cty_i <- bg_ctx$cnty_raw_geo[row_i]
  exact_cnty <- nzchar(sc_i) && (ctx %in% names(bg_ctx$usda_counties_by_tx)) && (sc_i %in% bg_ctx$usda_counties_by_tx[[ctx]])
  n_st_cnty <- if (nzchar(st_i) && (ctx %in% names(bg_ctx$usda_state_county_counts_by_tx)) && (st_i %in% names(bg_ctx$usda_state_county_counts_by_tx[[ctx]]))) {
    as.integer(bg_ctx$usda_state_county_counts_by_tx[[ctx]][[st_i]])
  } else 0L
  list(exact_county = exact_cnty, absent_comprehensive_county = nzchar(st_i) && nzchar(cty_i) && !exact_cnty && (n_st_cnty >= 5L))
}

.eval_deme_peer_votes_ctx <- function(row_i, given_sp, cl_ctx, bg_ctx, mv) {
  sur_i <- cl_ctx$coll_surname_all[row_i]; dm_i <- cl_ctx$spatial_deme_vec[row_i]; exs_i <- if (!is.null(cl_ctx$exs_clean_all)) cl_ctx$exs_clean_all[row_i] else ""
  sc_i <- bg_ctx$state_cnty_geo[row_i]; lat_i <- bg_ctx$lat_vec_geo[row_i]; lon_i <- bg_ctx$lon_vec_geo[row_i]; cat_i <- mv$cat_sheet_vec[row_i]
  has_ll_i <- is.finite(lat_i) && is.finite(lon_i); same_coll_sp <- character(0); same_deme_sp <- character(0)
  cp <- cl_ctx$clean_peer_df
  if (!is.null(cp) && nrow(cp) > 0L) {
    cand_c <- integer(0)
    if (has_ll_i) {
      b_idx <- .query_ll_grid_10km(lat_i, lon_i, cl_ctx$cp_ll_grid, nrow(cp))
      b_idx <- b_idx[is.finite(cp$lat[b_idx]) & is.finite(cp$lon[b_idx]) & (cp$cat[b_idx] != cat_i) & (cp$sp[b_idx] != given_sp)]
      if (length(b_idx) > 0L) { dkm_p <- .haversine_km_step07(lat_i, lon_i, cp$lat[b_idx], cp$lon[b_idx]); cand_c <- c(cand_c, b_idx[is.finite(dkm_p) & dkm_p <= 10.0]) }
    }
    if (!grepl("^SHEET_", dm_i) && nzchar(dm_i) && !is.null(cl_ctx$cp_deme_hash)) cand_c <- c(cand_c, get0(substr(dm_i, 1L, 250L), envir = cl_ctx$cp_deme_hash, inherits = FALSE, ifnotfound = integer(0)))
    if (nzchar(exs_i) && !is.null(cl_ctx$cp_exs_hash)) cand_c <- c(cand_c, get0(substr(exs_i, 1L, 250L), envir = cl_ctx$cp_exs_hash, inherits = FALSE, ifnotfound = integer(0)))
    if (!has_ll_i && nzchar(sc_i) && !is.null(cl_ctx$cp_sc_hash)) cand_c <- c(cand_c, get0(substr(sc_i, 1L, 250L), envir = cl_ctx$cp_sc_hash, inherits = FALSE, ifnotfound = integer(0)))
    if (length(cand_c) > 0L) {
      cand_c <- unique(cand_c); cand_c <- cand_c[(cp$cat[cand_c] != cat_i) & (cp$sp[cand_c] != given_sp)]
      if (length(cand_c) > 0L) {
        same_deme_sp <- c(same_deme_sp, unique(cp$sp[cand_c]))
        if (nzchar(sur_i) && any(sc_hit <- (cp$surname[cand_c] == sur_i))) same_coll_sp <- c(same_coll_sp, unique(cp$sp[cand_c[sc_hit]]))
      }
    }
  }
  n_all <- length(mv$cat_sheet_vec)
  peer_j <- if (has_ll_i) {
    ok_ll <- .query_ll_grid_10km(lat_i, lon_i, cl_ctx$all_ll_grid, n_all)
    ok_ll <- ok_ll[(ok_ll != row_i) & (mv$cat_sheet_vec[ok_ll] != cat_i) & is.finite(bg_ctx$lat_vec_geo[ok_ll]) & is.finite(bg_ctx$lon_vec_geo[ok_ll])]
    if (length(ok_ll) > 0L) { dkm_j <- .haversine_km_step07(lat_i, lon_i, bg_ctx$lat_vec_geo[ok_ll], bg_ctx$lon_vec_geo[ok_ll]); ok_ll[is.finite(dkm_j) & dkm_j <= 10.0] } else integer(0)
  } else if (nzchar(sc_i) && !is.null(cl_ctx$all_sc_hash)) {
    ok_sc <- get0(substr(sc_i, 1L, 250L), envir = cl_ctx$all_sc_hash, inherits = FALSE, ifnotfound = integer(0))
    ok_sc[(ok_sc != row_i) & (mv$cat_sheet_vec[ok_sc] != cat_i)]
  } else if (nzchar(sc_i)) which((seq_len(n_all) != row_i) & (mv$cat_sheet_vec != cat_i) & (bg_ctx$state_cnty_geo == sc_i)) else integer(0)
  for (pj in peer_j) {
    rf_pj <- mv$rf_pred_dv[pj]; cd_pj <- mv$cda_pred_dv[pj]
    cand_pj <- unique(stats::na.omit(c(
      if (.is_valid_packera_taxon_step07(rf_pj, bg_ctx$active_taxa) && rf_pj != given_sp) rf_pj else NA_character_,
      if (.is_valid_packera_taxon_step07(cd_pj, bg_ctx$active_taxa) && cd_pj != given_sp && isTRUE(.eval_taxon_geo_plausibility_ctx(pj, cd_pj, bg_ctx, mv$is_intra)$plausible)) cd_pj else NA_character_
    )))
    for (cpj in cand_pj) {
      same_deme_sp <- c(same_deme_sp, cpj)
      if (nzchar(sur_i) && cl_ctx$coll_surname_all[pj] == sur_i) same_coll_sp <- c(same_coll_sp, cpj)
    }
  }
  list(same_coll = unique(same_coll_sp), same_deme = unique(same_deme_sp))
}

.score_sympatric_cand_ctx <- function(row_i, ctx, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec,
                                      edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob, min_cong_tx_i, nt_m_i, nt_e_i, te_z_i,
                                      geno_is_taxon, geno_sp_i, geno_prob_i, bg_ctx, mv, morph_allopatric_or_weak_self = FALSE, peer_votes = NULL) {
  gw <- .eval_taxon_geo_plausibility_ctx(row_i, ctx, bg_ctx, mv$is_intra)$weight
  ce <- .county_eval_for_taxon_ctx(row_i, ctx, bg_ctx)
  cnty_mult <- if (ce$absent_comprehensive_county) 0.25 else 1.0; cnty_bonus <- if (ce$exact_county) 0.14 else 0.0
  ms <- if (!is.null(morph_sp) && morph_sp == ctx && is.finite(cda_prob)) cda_prob
  else if (!is.null(cda_sec_taxon) && cda_sec_taxon == ctx && is.finite(cda_sec)) cda_sec
  else if (!is.null(bg_ctx$morph_X) && !is.null(bg_ctx$morph_centroids) && !is.null(bg_ctx$morph_S_inv) && (ctx %in% rownames(bg_ctx$morph_centroids))) {
    xi <- bg_ctx$morph_X[row_i, ]; bm <- if (given_sp %in% rownames(bg_ctx$morph_centroids)) bg_ctx$morph_centroids[given_sp, ] else colMeans(bg_ctx$morph_centroids)
    xi[!is.finite(xi)] <- bm[!is.finite(xi)]; dv <- xi - bg_ctx$morph_centroids[ctx, ]; exp(-0.25 * max(0.0, as.numeric(t(dv) %*% bg_ctx$morph_S_inv %*% dv)))
  } else 0.15
  es <- if ((rf_is_taxon && rf_sp == ctx) || (edaph_is_taxon && edaph_sp == ctx)) { if (is.finite(rf_prob)) (if (morph_allopatric_or_weak_self) 0.55 else 0.35) * rf_prob else 0.20 } else 0.0
  ts <- (if ((!is.na(min_cong_tx_i) && min_cong_tx_i == ctx) || (!is.na(nt_m_i) && nt_m_i == ctx)) 0.20 else 0.0) +
        (if (!is.na(nt_e_i) && nt_e_i == ctx && is.finite(te_z_i) && te_z_i > 2.0) 0.15 else 0.0)
  gs <- if (geno_is_taxon && !is.na(geno_sp_i) && geno_sp_i == ctx && is.finite(geno_prob_i)) 0.85 * geno_prob_i else 0.0
  ps <- if (!is.null(peer_votes) && (ctx %in% peer_votes$same_coll)) 0.20 else if (!is.null(peer_votes) && (ctx %in% peer_votes$same_deme)) 0.10 else 0.0
  gw * cnty_mult * (0.65 * ms + es + ts + gs + cnty_bonus + ps)
}

.rank_sympatric_congeners_ctx <- function(row_i, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec,
                                          edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob, min_cong_tx_i, nt_m_i, nt_e_i, te_z_i,
                                          geno_is_taxon, geno_sp_i, geno_prob_i, cl_ctx, bg_ctx, mv, morph_allopatric_or_weak_self = FALSE) {
  cand_pool <- unique(stats::na.omit(c(
    if (geno_is_taxon && !is.na(geno_sp_i) && geno_sp_i != given_sp) geno_sp_i else NA_character_,
    if (rf_is_taxon && rf_sp != given_sp) rf_sp else NA_character_, if (edaph_is_taxon && edaph_sp != given_sp) edaph_sp else NA_character_,
    if (!is.na(nt_e_i) && nt_e_i != given_sp) nt_e_i else NA_character_, if (!is.null(morph_sp) && morph_sp != given_sp) morph_sp else NA_character_,
    if (!is.null(cda_sec_taxon) && cda_sec_taxon != given_sp) cda_sec_taxon else NA_character_,
    if (!is.na(min_cong_tx_i) && min_cong_tx_i != given_sp) min_cong_tx_i else NA_character_,
    if (!is.na(nt_m_i) && nt_m_i != given_sp) nt_m_i else NA_character_, setdiff(bg_ctx$active_taxa, given_sp)
  )))
  cand_pool <- cand_pool[vapply(cand_pool, .is_valid_packera_taxon_step07, logical(1), active_taxa = bg_ctx$active_taxa) & (cand_pool != given_sp)]
  plaus_cands <- cand_pool[vapply(cand_pool, function(ctx) isTRUE(.eval_taxon_geo_plausibility_ctx(row_i, ctx, bg_ctx, mv$is_intra)$plausible), logical(1))]
  if (length(plaus_cands) == 0L && nzchar(bg_ctx$state_cnty_geo[row_i])) {
    chits <- names(bg_ctx$usda_counties_by_tx)[vapply(names(bg_ctx$usda_counties_by_tx), function(ctx) ctx != given_sp && .is_valid_packera_taxon_step07(ctx, bg_ctx$active_taxa) && (bg_ctx$state_cnty_geo[row_i] %in% bg_ctx$usda_counties_by_tx[[ctx]]), logical(1))]
    plaus_cands <- chits[vapply(chits, function(ctx) isTRUE(.eval_taxon_geo_plausibility_ctx(row_i, ctx, bg_ctx, mv$is_intra)$plausible), logical(1))]
  }
  if (length(plaus_cands) == 0L) return(list(best = NULL, max_score = -Inf, peer_votes = NULL))
  pv <- .eval_deme_peer_votes_ctx(row_i, given_sp, cl_ctx, bg_ctx, mv)
  scores <- vapply(plaus_cands, function(ctx) {
    .score_sympatric_cand_ctx(row_i, ctx, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec, edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob,
                              min_cong_tx_i, nt_m_i, nt_e_i, te_z_i, geno_is_taxon, geno_sp_i, geno_prob_i, bg_ctx, mv, morph_allopatric_or_weak_self, pv)
  }, numeric(1))
  list(best = plaus_cands[which.max(scores)], max_score = max(scores), peer_votes = pv)
}

.build_het_type_status_lookup <- function(df_all) {
  if (is.null(df_all) || !all(c("concept_synonymy_status", "typified_basionym") %in% names(df_all))) return(character(0))
  tp_b <- if ("is_type_specimen" %in% names(df_all)) .step07_safe_bool(df_all$is_type_specimen) else rep(TRUE, nrow(df_all))
  ok <- which(!is.na(df_all$typified_basionym) & nzchar(trimws(as.character(df_all$typified_basionym))) & !is.na(df_all$concept_synonymy_status))
  if (length(ok) == 0L) return(character(0))
  ok <- ok[order(!tp_b[ok])]
  tp_sp <- if ("species_standardized" %in% names(df_all)) as.character(df_all$species_standardized[ok]) else rep("", length(ok))
  tp_k <- paste(tolower(trimws(as.character(df_all$typified_basionym[ok]))), tolower(trimws(tp_sp)), sep = "||"); keep <- !duplicated(tp_k)
  stats::setNames(as.character(df_all$concept_synonymy_status[ok][keep]), tp_k[keep])
}

.is_het_bas_cand <- function(bas_v, sp_v, df_all, rows_idx, het_type_keys = NULL) {
  m <- length(bas_v); out <- rep(FALSE, m)
  ok <- !is.na(bas_v) & nzchar(trimws(bas_v)) & !grepl("^(Ecotype|Morphotype|Cluster|Geno_Cluster|Subcluster|Complex)_[0-9]+", trimws(bas_v), ignore.case = TRUE)
  if (!any(ok)) return(out)
  if (!exists(".is_homotypic_sensu_stricto_basionym", mode = "function")) { out[ok] <- TRUE; return(out) }
  keep_cols <- intersect(c("backbone_basionym_name", "concept_synonymy_status", "typified_basionym"), names(df_all))
  df_sub <- df_all[rows_idx[ok], keep_cols, drop = FALSE]
  if ("concept_synonymy_status" %in% names(df_sub)) {
    if (is.null(het_type_keys)) het_type_keys <- .build_het_type_status_lookup(df_all)
    cs_sub <- rep(NA_character_, nrow(df_sub))
    if (length(het_type_keys) > 0L) {
      qr_k <- paste(tolower(trimws(bas_v[ok])), tolower(trimws(sp_v[ok])), sep = "||")
      hm <- match(qr_k, names(het_type_keys)); hit <- !is.na(hm)
      if (any(hit)) cs_sub[hit] <- unname(het_type_keys[hm[hit]])
    }
    df_sub$concept_synonymy_status <- cs_sub
  }
  out[ok] <- !.step07_safe_bool(.is_homotypic_sensu_stricto_basionym(trimws(bas_v[ok]), sp_v[ok], df = df_sub))
  out
}

.compute_step07_sympatric_gold_bf_ctx <- function(df, bg_ctx, mv, is_intra, sp_clean_vec) {
  n <- nrow(df); sym_tx <- rep(NA_character_, n); sym_bf <- rep(NA_real_, n); sym_pp <- rep(NA_real_, n)
  sym_d2 <- rep(NA_real_, n); sym_df <- rep(mv$p_type_morph, n); sym_in95 <- logical(n); act_tx <- bg_ctx$active_taxa
  if (isTRUE(is_intra) || length(act_tx) < 2L) return(list(sym_best_tx = sym_tx, sym_bf_vec = sym_bf, sym_pair_p = sym_pp, sym_gold_d2 = sym_d2, sym_gold_df = sym_df, sym_in_gold_95 = sym_in95))
  has_mx <- !is.null(bg_ctx$morph_X) && !is.null(bg_ctx$morph_centroids) && !is.null(bg_ctx$morph_S_inv) && (ncol(bg_ctx$morph_X) >= 2L)
  pd_m <- if (has_mx) ncol(bg_ctx$morph_X) else mv$p_type_morph
  ref_n_map <- stats::setNames(vapply(act_tx, function(tx) max(1.0, as.numeric(length(bg_ctx$syntopy_pool_by_tx[[tx]]$cats))), numeric(1)), act_tx)
  for (tx in act_tx) if (tx %in% names(mv$med_doy)) ref_n_map[[tx]] <- max(1.0, as.numeric(sum(sp_clean_vec == tx & mv$anchor_all & !mv$noise_all, na.rm = TRUE)))
  has_gp_mat <- !is.null(bg_ctx$geo_plaus_mat) && identical(isTRUE(is_intra), bg_ctx$geo_is_intra) && all(act_tx %in% colnames(bg_ctx$geo_plaus_mat))

  for (i in seq_len(n)) {
    g_sp <- sp_clean_vec[i]; if (is.na(g_sp) || !(g_sp %in% act_tx)) next
    oth_all <- setdiff(act_tx, g_sp)
    plaus_c <- if (has_gp_mat) oth_all[bg_ctx$geo_plaus_mat[i, oth_all]] else oth_all[vapply(oth_all, function(ctx) isTRUE(.eval_taxon_geo_plausibility_ctx(i, ctx, bg_ctx, is_intra)$plausible), logical(1))]
    if (length(plaus_c) == 0L) next
    s04_tx <- if (!is.null(mv$cda_sym_tx_dv) && !is.na(mv$cda_sym_tx_dv[i]) && nzchar(trimws(mv$cda_sym_tx_dv[i]))) trimws(mv$cda_sym_tx_dv[i]) else NA_character_
    s04_ok <- !is.na(s04_tx) && (s04_tx %in% plaus_c) && is.finite(mv$cda_sym_bf_dv[i]) && is.finite(mv$cong_gold_d2_dv[i])
    df_s04 <- if (is.finite(mv$self_df_raw[i]) && mv$self_df_raw[i] >= 1.0) as.integer(round(mv$self_df_raw[i])) else pd_m
    if (s04_ok) {
      sym_tx[i] <- s04_tx; sym_bf[i] <- mv$cda_sym_bf_dv[i]; sym_pp[i] <- mv$cda_sym_p_dv[i]; sym_d2[i] <- mv$cong_gold_d2_dv[i]; sym_df[i] <- df_s04
    } else if (has_mx && (g_sp %in% rownames(bg_ctx$morph_centroids)) && all(is.finite(bg_ctx$morph_X[i, ]))) {
      xi <- bg_ctx$morph_X[i, ]; mu_g <- bg_ctx$morph_centroids[g_sp, ]; n_g <- ref_n_map[[g_sp]]
      if (isTRUE(mv$anchor_all[i]) && n_g >= 3.0) { mu_g <- (n_g * mu_g - xi) / max(1.0, n_g - 1.0); n_g <- max(1.0, n_g - 1.0) }
      dv_g <- xi - mu_g; d2_g <- max(0.0, as.numeric(t(dv_g) %*% bg_ctx$morph_S_inv %*% dv_g)) / (1.0 + 1.0 / max(1.0, n_g))
      valid_pl <- intersect(plaus_c, rownames(bg_ctx$morph_centroids))
      if (length(valid_pl) > 0L) {
        d2_pl <- vapply(valid_pl, function(ctx) { dvc <- xi - bg_ctx$morph_centroids[ctx, ]; max(0.0, as.numeric(t(dvc) %*% bg_ctx$morph_S_inv %*% dvc)) / (1.0 + 1.0 / max(1.0, ref_n_map[[ctx]])) }, numeric(1))
        bi <- which.min(d2_pl); mx_tx <- valid_pl[bi]; mx_d2 <- d2_pl[bi]; mx_bf <- exp(max(-12.0, min(9.21034, 0.5 * (d2_g - mx_d2))))
        if (!is.na(mv$cda_pred_dv[i]) && mv$cda_pred_dv[i] == g_sp) mx_bf <- min(mx_bf, 1.0)
        if (is.finite(mv$cda_given_p_dv[i]) && mv$cda_given_p_dv[i] > 0.0) mx_bf <- min(mx_bf, (1.0 - mv$cda_given_p_dv[i]) / max(mv$cda_given_p_dv[i], 1e-6))
        sym_tx[i] <- mx_tx; sym_bf[i] <- round(mx_bf, 3); sym_pp[i] <- round(mx_bf / (1.0 + mx_bf), 4); sym_d2[i] <- round(mx_d2, 4); sym_df[i] <- pd_m
      }
    }
    if (!is.na(sym_tx[i]) && is.finite(sym_d2[i]) && is.finite(sym_df[i])) sym_in95[i] <- sym_d2[i] <= stats::qchisq(0.95, df = max(1L, sym_df[i]))
  }
  list(sym_best_tx = sym_tx, sym_bf_vec = sym_bf, sym_pair_p = sym_pp, sym_gold_d2 = sym_d2, sym_gold_df = sym_df, sym_in_gold_95 = sym_in95)
}

.build_step07_cluster_cohesion_context <- function(df, bg_ctx, mv, gmm_two_delta_bic, is_intra) {
  n <- nrow(df); nms <- names(df)
  sp_clean_vec <- ifelse(!is.na(mv$sp_all_vec) & nzchar(mv$sp_all_vec), mv$sp_all_vec, "Unknown")
  g_cl_all <- ifelse(!is.na(mv$gmm_cl_dv), mv$gmm_cl_dv, 1L)
  t1_pure_all <- (is.na(mv$m_tier_src_dv) | !nzchar(mv$m_tier_src_dv) | mv$m_tier_src_dv == "Basal_Rosette") & (is.na(mv$n_t1_dv) | mv$n_t1_dv >= 1L)
  edaph_z_all <- ifelse(is.finite(mv$edaph_z_vec), mv$edaph_z_vec, mv$te_z_dv)
  ed_sp_all <- ifelse(!is.na(mv$edaph_sp_dv) & nzchar(mv$edaph_sp_dv), mv$edaph_sp_dv, ifelse(!is.na(mv$rf_pred_dv) & nzchar(mv$rf_pred_dv), mv$rf_pred_dv, sp_clean_vec))
  d_edaph_all <- ifelse(!is.na(mv$d_ed1_dv), mv$d_ed1_dv, ifelse(!is.na(mv$d_ed2_dv), mv$d_ed2_dv, ifelse(!is.na(mv$d_ed3_dv), mv$d_ed3_dv,
    if (is_intra) ifelse(is.finite(edaph_z_all), exp(-0.5 * (edaph_z_all / 1.8)^2), 0.75) else ifelse(ed_sp_all != sp_clean_vec & is.finite(edaph_z_all) & edaph_z_all > 2.0, 0.22, 0.75))))
  ddoy_all <- ifelse(is.finite(mv$ddoy1_dv), mv$ddoy1_dv, ifelse(is.finite(mv$ddoy2_dv), mv$ddoy2_dv, NA_real_))
  bf_all <- ifelse(is.finite(mv$bf1_dv), mv$bf1_dv, ifelse(is.finite(mv$bf2_dv), mv$bf2_dv, gmm_two_delta_bic))
  rec_by_v <- .chr_col(df, "recordedBy", n, NA_character_); rec_num_v <- .chr_col(df, "recordNumber", n, NA_character_)
  exs_key_v <- .chr_col(df, "exsiccatae_key", n, NA_character_); yr_v <- .chr_col(df, "year", n, NA_character_)
  if (all(is.na(yr_v)) && "eventDate" %in% nms) yr_v <- substr(as.character(df$eventDate), 1L, 4L)
  lat_v_cl <- bg_ctx$lat_vec_geo; lon_v_cl <- bg_ctx$lon_vec_geo
  inst_v <- .chr_col(df, "institutionCode", n, NA_character_); deme_id_v <- .chr_col(df, "population_deme_id", n, NA_character_)
  if (all(is.na(deme_id_v))) deme_id_v <- .chr_col(df, "cv_deme_id", n, NA_character_)
  azonal_flag_all <- rep(FALSE, n)
  for (az_c in intersect(c("is_azonal_lithology", "is_rock_outcrop", "substrate_specialist_flag"), nms)) { az_b <- suppressWarnings(as.logical(df[[az_c]])); azonal_flag_all <- azonal_flag_all | (!is.na(az_b) & az_b) }
  if ("matches_type_lithology" %in% nms) { mtl <- suppressWarnings(as.logical(df$matches_type_lithology)); azonal_flag_all <- azonal_flag_all | (!is.na(mtl) & !mtl) }

  spatial_deme_vec <- ifelse(!is.na(deme_id_v) & nzchar(trimws(deme_id_v)), trimws(deme_id_v), "")
  miss_dm <- which(!nzchar(spatial_deme_vec))
  if (length(miss_dm) > 0L) {
    ok_dm <- miss_dm[is.finite(lat_v_cl[miss_dm]) & is.finite(lon_v_cl[miss_dm])]
    if (length(ok_dm) >= 1L) {
      la_ok <- lat_v_cl[ok_dm]; lo_ok <- lon_v_cl[ok_dm]
      gy_ok <- as.integer(floor(la_ok / 0.15)); gx_ok <- as.integer(floor(lo_ok / 0.25))
      dm_cls <- list(); dm_grid <- new.env(hash = TRUE, parent = emptyenv())
      for (ii in seq_along(ok_dm)) {
        placed <- FALSE; la_i <- la_ok[ii]; lo_i <- lo_ok[ii]; gy_i <- gy_ok[ii]; gx_i <- gx_ok[ii]
        cands <- if (abs(lo_i) > 179.0) seq_along(dm_cls) else {
          rx <- max(1L, as.integer(ceiling((10.0 / (111.0 * max(0.05, cos((abs(la_i) + 0.1) * pi / 180.0)))) / 0.25))); cs <- integer(0)
          for (dy in -1L:1L) for (dx in seq.int(-rx, rx)) { hit <- get0(paste0(gy_i + dy, ":", gx_i + dx), envir = dm_grid, inherits = FALSE); if (length(hit) > 0L) cs <- c(cs, hit) }
          if (length(cs) > 1L) sort.int(unique(cs)) else cs
        }
        for (cid in cands) {
          mem <- dm_cls[[cid]]; dkm <- .haversine_km_step07(la_i, lo_i, la_ok[mem], lo_ok[mem])
          if (all(is.finite(dkm) & dkm <= 10.0)) { dm_cls[[cid]] <- c(mem, ii); placed <- TRUE; break }
        }
        if (!placed) {
          nc <- length(dm_cls) + 1L; dm_cls[[nc]] <- ii; gk0 <- paste0(gy_i, ":", gx_i)
          assign(gk0, c(get0(gk0, envir = dm_grid, inherits = FALSE, ifnotfound = integer(0)), nc), envir = dm_grid)
        }
      }
      for (cid in seq_along(dm_cls)) spatial_deme_vec[ok_dm[dm_cls[[cid]]]] <- sprintf("S06_DEME_%04d", cid)
    }
    sm <- which(!nzchar(spatial_deme_vec))
    if (length(sm) > 0L) spatial_deme_vec[sm] <- ifelse(nzchar(bg_ctx$state_cnty_geo[sm]), paste0("CNTY_", bg_ctx$state_cnty_geo[sm]), paste0("SHEET_", mv$cat_sheet_vec[sm]))
  }
  coll_surname_all <- .norm_collector_surname(rec_by_v)
  rn_clean <- tolower(gsub("[^a-z0-9]+", "", ifelse(is.na(rec_num_v), "", rec_num_v))); rn_clean[rn_clean %in% c("sn", "na", "none", "unknown", "0")] <- ""
  exs_clean <- tolower(trimws(ifelse(is.na(exs_key_v), "", exs_key_v))); exs_clean[exs_clean %in% c("na", "none", "unknown", "null")] <- ""

  idx_cp <- which(mv$anchor_all & !mv$mo_all & !mv$noise_all & !mv$ext_non_type_all & !mv$open_hyb_dv & nzchar(sp_clean_vec) & (sp_clean_vec != "Unknown"))
  df_cp <- if (length(idx_cp) > 0L) data.frame(sp = sp_clean_vec[idx_cp], surname = coll_surname_all[idx_cp], deme_id = spatial_deme_vec[idx_cp], exs_key = exs_clean[idx_cp],
    state_cnty = bg_ctx$state_cnty_geo[idx_cp], lat = bg_ctx$lat_vec_geo[idx_cp], lon = bg_ctx$lon_vec_geo[idx_cp], cat = mv$cat_sheet_vec[idx_cp], stringsAsFactors = FALSE) else NULL
  db_cp <- NULL
  if (!is.null(bg_ctx$db_syntopy_rows) && nrow(bg_ctx$db_syntopy_rows) > 0L) {
    dbr <- bg_ctx$db_syntopy_rows; tx_cp <- .resolve_db_syntopy_taxa(dbr); kp <- !is.na(tx_cp) & nzchar(tx_cp) & (tx_cp != "Unknown")
    if (any(kp)) {
      is_cdb <- if (exists(".is_step07_centroid_coord", mode = "function")) .is_step07_centroid_coord(dbr[kp, , drop = FALSE]) else rep(FALSE, sum(kp))
      st_cp <- .norm_state_step07(dbr$stateProvince[kp]); cn_cp <- .norm_county_step07(dbr$county[kp])
      la_cp <- suppressWarnings(as.numeric(dbr$decimalLatitude[kp])); lo_cp <- suppressWarnings(as.numeric(dbr$decimalLongitude[kp]))
      la_cp[is_cdb] <- NA_real_; lo_cp[is_cdb] <- NA_real_
      exs_db <- if ("exsiccatae_key" %in% names(dbr)) { ex_r <- tolower(trimws(ifelse(is.na(dbr$exsiccatae_key[kp]), "", as.character(dbr$exsiccatae_key[kp])))); ex_r[ex_r %in% c("na", "none", "unknown", "null")] <- ""; ex_r } else rep("", sum(kp))
      db_cp <- data.frame(sp = tx_cp[kp], surname = if ("recordedBy" %in% names(dbr)) .norm_collector_surname(dbr$recordedBy[kp]) else rep("", sum(kp)),
        deme_id = rep("", sum(kp)), exs_key = exs_db, state_cnty = ifelse(nzchar(st_cp) & nzchar(cn_cp), paste(st_cp, cn_cp, sep = "||"), ""),
        lat = la_cp, lon = lo_cp, cat = as.character(dbr$catalogNumber[kp]), stringsAsFactors = FALSE)
    }
  }
  res_cp <- if (!is.null(df_cp) && !is.null(db_cp)) rbind(df_cp, db_cp) else if (!is.null(df_cp)) df_cp else db_cp
  clean_peer_df <- if (!is.null(res_cp) && nrow(res_cp) > 0L) res_cp else NULL
  cp_ll_grid <- NULL; cp_deme_hash <- NULL; cp_exs_hash <- NULL; cp_sc_hash <- NULL
  if (!is.null(clean_peer_df)) {
    ok_cpl <- which(is.finite(clean_peer_df$lat) & is.finite(clean_peer_df$lon))
    cp_ll_grid <- .make_step07_idx_hash(ok_cpl, paste0(as.integer(floor(clean_peer_df$lat[ok_cpl] * 10.0)), ":", as.integer(floor(clean_peer_df$lon[ok_cpl] * 10.0))))
    ok_cpd <- which(nzchar(clean_peer_df$deme_id) & !grepl("^SHEET_", clean_peer_df$deme_id))
    cp_deme_hash <- .make_step07_idx_hash(ok_cpd, clean_peer_df$deme_id[ok_cpd])
    cp_exs_hash <- .make_step07_idx_hash(seq_len(nrow(clean_peer_df)), clean_peer_df$exs_key)
    cp_sc_hash <- .make_step07_idx_hash(seq_len(nrow(clean_peer_df)), clean_peer_df$state_cnty)
  }
  ok_all_ll <- which(is.finite(lat_v_cl) & is.finite(lon_v_cl))
  all_ll_grid <- .make_step07_idx_hash(ok_all_ll, paste0(as.integer(floor(lat_v_cl[ok_all_ll] * 10.0)), ":", as.integer(floor(lon_v_cl[ok_all_ll] * 10.0))))
  all_sc_hash <- .make_step07_idx_hash(seq_len(n), bg_ctx$state_cnty_geo)
  het_type_keys <- .build_het_type_status_lookup(df)

  gathering_event_key_all <- ifelse(nzchar(exs_clean), paste0("EXS::", exs_clean),
    ifelse(nzchar(coll_surname_all) & nzchar(rn_clean), paste0("COLLNUM::", coll_surname_all, "::", rn_clean),
           paste0("EVT::", ifelse(nzchar(coll_surname_all), coll_surname_all, "unk_coll"), "::", ifelse(!is.na(yr_v) & nzchar(trimws(yr_v)), trimws(yr_v), "unk_yr"), "::", spatial_deme_vec)))

  cryptic_cluster_pass_map <- list(); cryptic_non_clinal_map <- list(); clinal_r2_map <- list(); cluster_resurrect_bas_map <- list()
  u_sc <- unique(data.frame(sp = sp_clean_vec, cl = g_cl_all, stringsAsFactors = FALSE))
  for (ri in seq_len(nrow(u_sc))) {
    sp_k <- u_sc$sp[ri]; cl_k <- u_sc$cl[ri]; if (is.na(cl_k) || cl_k <= 1L) next
    mk <- paste(sp_k, cl_k, sep = "||"); idx_cl <- which(sp_clean_vec == sp_k & g_cl_all == cl_k & t1_pure_all & !mv$open_hyb_dv)
    if (length(idx_cl) == 0L) { cryptic_cluster_pass_map[[mk]] <- FALSE; cryptic_non_clinal_map[[mk]] <- FALSE; next }
    has_cc <- any(!is.na(rec_by_v) & nzchar(trimws(rec_by_v))) || any(nzchar(exs_clean))
    pass_events <- if (n < 50L && !has_cc) length(idx_cl) >= 1L else {
      u_co <- unique(coll_surname_all[idx_cl][nzchar(coll_surname_all[idx_cl])]); u_in <- unique(tolower(trimws(inst_v[idx_cl][!is.na(inst_v[idx_cl]) & nzchar(trimws(inst_v[idx_cl]))])))
      req_dm <- if (length(unique(spatial_deme_vec[sp_clean_vec == sp_k & t1_pure_all & !mv$open_hyb_dv])) >= 3L) 3L else max(1L, length(unique(spatial_deme_vec[sp_clean_vec == sp_k & t1_pure_all & !mv$open_hyb_dv])))
      (length(unique(gathering_event_key_all[idx_cl])) >= 5L) && (length(unique(spatial_deme_vec[idx_cl])) >= req_dm) && (if ((length(u_co) > 0L) || (length(u_in) > 0L)) (length(u_co) >= 2L || length(u_in) >= 2L) else TRUE)
    }
    fin_c <- idx_cl[is.finite(mv$min_cong_d2_dv[idx_cl])]
    pass_osr_d2 <- if (length(fin_c) > 0L) stats::median(mv$min_cong_d2_dv[fin_c] - mv$osr_chisq95_vec[fin_c], na.rm = TRUE) > 0.0 else (!is_intra || !nzchar(env_plantmatics_or_packera("PLANTMATICS_DB_PATH", "PACKERA_DB_PATH")))
    fin_p <- idx_cl[is.finite(mv$osr_p_dv[idx_cl]) & is.finite(mv$min_cong_d2_dv[idx_cl])]
    pass_osr <- isTRUE(pass_osr_d2 && (if (length(fin_p) > 0L) (stats::median(mv$osr_p_dv[fin_p], na.rm = TRUE) < 0.05) else TRUE))
    cy_cl <- mv$cyto_barrier_pass_v[idx_cl]; gn_cl <- mv$geno_gdi_cryptic_support_v[idx_cl]
    ed_div_cl <- (is.finite(d_edaph_all[idx_cl]) & d_edaph_all[idx_cl] < 0.30) | (is.finite(edaph_z_all[idx_cl]) & edaph_z_all[idx_cl] > 2.5)
    bm_cl_v <- mv$allo_bimod_dbic_dv[idx_cl]; ph_bm_ok_cl <- !is.finite(bm_cl_v) | (bm_cl_v > 2.0)
    raw_ph_cl <- mv$is_anth_dv[idx_cl] & is.finite(ddoy_all[idx_cl]) & (abs(ddoy_all[idx_cl]) >= mv$tau_cryptic_vec[idx_cl])
    ph_div_cl <- raw_ph_cl & (ph_bm_ok_cl | ed_div_cl | cy_cl | gn_cl)
    div_v <- ed_div_cl | ph_div_cl | cy_cl | gn_cl
    ev_m <- is.finite(edaph_z_all[idx_cl]) | !is.na(mv$d_ed1_dv[idx_cl]) | !is.na(mv$d_ed2_dv[idx_cl]) | !is.na(mv$d_ed3_dv[idx_cl]) | (mv$is_anth_dv[idx_cl] & is.finite(ddoy_all[idx_cl])) | cy_cl | gn_cl
    div_f <- if (any(ev_m)) mean(div_v[ev_m], na.rm = TRUE) else mean(div_v, na.rm = TRUE); bf_m <- stats::median(bf_all[idx_cl], na.rm = TRUE)
    pass_div <- is.finite(div_f) && (div_f >= 0.50) && is.finite(bf_m) && (bf_m >= (if (n < 50L) 6.0 else 10.0))

    non_clinal_ok <- TRUE; r2_cl <- NA_real_; idx_core <- which(sp_clean_vec == sp_k & g_cl_all == 1L & t1_pure_all & !mv$open_hyb_dv)
    if (length(idx_cl) >= 5L && length(idx_core) >= 5L) {
      ll_cl <- idx_cl[is.finite(lat_v_cl[idx_cl]) & is.finite(lon_v_cl[idx_cl])]; ll_co <- idx_core[is.finite(lat_v_cl[idx_core]) & is.finite(lon_v_cl[idx_core])]
      min_km <- if (length(ll_cl) >= 3L && length(ll_co) >= 3L) min(vapply(ll_cl, function(ic1) min(.haversine_km_step07(lat_v_cl[ic1], lon_v_cl[ic1], lat_v_cl[ll_co], lon_v_cl[ll_co])), numeric(1))) else Inf
      parap <- (is.finite(min_km) && min_km <= 50.0) || any(nzchar(bg_ctx$state_cnty_geo[idx_cl]) & (bg_ctx$state_cnty_geo[idx_cl] %in% bg_ctx$state_cnty_geo[idx_core]))
      anth_cl <- idx_cl[mv$is_anth_dv[idx_cl] & is.finite(ddoy_all[idx_cl])]
      bm_anth_cl <- mv$allo_bimod_dbic_dv[anth_cl]
      bm_anth_ok <- if (any(is.finite(bm_anth_cl))) (stats::median(bm_anth_cl[is.finite(bm_anth_cl)], na.rm = TRUE) > 2.0) else TRUE
      allo_j <- bm_anth_ok && (length(anth_cl) >= 3L) && (stats::median(abs(ddoy_all[anth_cl]), na.rm = TRUE) >= stats::median(mv$tau_cryptic_vec[anth_cl], na.rm = TRUE))
      if (!parap && !allo_j && !(mean(azonal_flag_all[idx_cl], na.rm = TRUE) >= 0.50) && length(ll_cl) >= 4L && length(ll_co) >= 4L) {
        comb <- c(ll_co, ll_cl)
        Xc <- if (!is.null(bg_ctx$morph_X)) bg_ctx$morph_X[comb, , drop = FALSE] else if (length(bg_ctx$morph_coord_cols) >= 1L) as.matrix(df[comb, bg_ctx$morph_coord_cols, drop = FALSE]) else NULL
        if (!is.null(Xc) && ncol(Xc) >= 1L && sum(ccm <- stats::complete.cases(Xc)) >= 8L) {
          Xo <- Xc[ccm, , drop = FALSE]; ro <- comb[ccm]; is_ok <- ro %in% idx_cl
          if (sum(is_ok) >= 3L && sum(!is_ok) >= 3L) {
            mu0 <- colMeans(Xo[!is_ok, , drop = FALSE]); dv <- colMeans(Xo[is_ok, , drop = FALSE]) - mu0; Sc <- stats::cov(Xo) + diag(1e-3, ncol(Xo))
            Sic <- tryCatch(solve(Sc), error = function(e) diag(1.0 / pmax(diag(Sc), 1e-3), ncol(Xo))); proj_c <- as.numeric(sweep(Xo, 2L, mu0, "-") %*% as.numeric(Sic %*% dv))
            if (stats::sd(proj_c) > 1e-8) {
              fit_cl <- tryCatch(stats::lm(proj_c ~ as.numeric(scale(lat_v_cl[ro])) + as.numeric(scale(lon_v_cl[ro]))), error = function(e) NULL)
              r2_cl <- if (!is.null(fit_cl)) summary(fit_cl)$r.squared else NA_real_
              has_gap <- as.numeric(stats::quantile(proj_c[is_ok], 0.10, names = FALSE)) > (as.numeric(stats::quantile(proj_c[!is_ok], 0.90, names = FALSE)) + 0.50 * stats::sd(proj_c[!is_ok]))
              if (is.finite(r2_cl) && ((r2_cl >= 0.60 && !has_gap) || r2_cl >= 0.72)) non_clinal_ok <- FALSE
            }
          }
        }
      }
    }
    bm_cl <- trimws(ifelse(is.na(mv$nt_bas_dv[idx_cl]), "", mv$nt_bas_dv[idx_cl]))
    d2m_cl <- ifelse(is.finite(mv$bas_d2_dv[idx_cl]), mv$bas_d2_dv[idx_cl], mv$tm_d2_dv[idx_cl])
    hm_m <- .is_het_bas_cand(bm_cl, rep(sp_k, length(idx_cl)), df, idx_cl, het_type_keys) & (!is.finite(d2m_cl) | (d2m_cl <= mv$type_morph_chisq95))
    bn_cl <- trimws(ifelse(is.na(mv$nt_niche_bas_dv[idx_cl]), "", mv$nt_niche_bas_dv[idx_cl]))
    zn_cl <- mv$nt_niche_bas_z_dv[idx_cl]
    hm_n <- .is_het_bas_cand(bn_cl, rep(sp_k, length(idx_cl)), df, idx_cl, het_type_keys) & is.finite(zn_cl) & (zn_cl <= 2.5)
    cand_bs <- unique(c(bm_cl[hm_m], bn_cl[hm_n]))
    if (length(cand_bs) > 0L) {
      b_sc <- vapply(cand_bs, function(bn) {
        im <- hm_m & (tolower(bm_cl) == tolower(bn)); inn_b <- hm_n & (tolower(bn_cl) == tolower(bn))
        if ((sum(im | inn_b) / length(idx_cl)) < 0.50) return(-1.0)
        2.0 * sum(im & inn_b) + 1.05 * sum(im) + sum(inn_b)
      }, numeric(1))
      if (max(b_sc) > 0.0) cluster_resurrect_bas_map[[mk]] <- cand_bs[which.max(b_sc)]
    }
    cryptic_non_clinal_map[[mk]] <- isTRUE(non_clinal_ok); clinal_r2_map[[mk]] <- r2_cl; cryptic_cluster_pass_map[[mk]] <- isTRUE(pass_events && pass_osr && pass_div && non_clinal_ok)
  }

  .hotelling_p <- function(idx_a, idx_b) {
    Xm <- if (!is.null(bg_ctx$morph_X)) bg_ctx$morph_X else if (length(bg_ctx$morph_coord_cols) >= 1L) as.matrix(df[, bg_ctx$morph_coord_cols, drop = FALSE]) else NULL
    if (is.null(Xm) || ncol(Xm) < 1L) return(1.0)
    ia <- idx_a[stats::complete.cases(Xm[idx_a, , drop = FALSE])]; ib <- idx_b[stats::complete.cases(Xm[idx_b, , drop = FALSE])]
    na <- length(ia); nb <- length(ib); pm <- min(ncol(Xm), max(1L, na + nb - 3L))
    if (na < 3L || nb < 3L || pm < 1L) return(1.0)
    Xa <- Xm[ia, seq_len(pm), drop = FALSE]; Xb <- Xm[ib, seq_len(pm), drop = FALSE]
    Sp <- ((na - 1.0) * stats::cov(Xa) + (nb - 1.0) * stats::cov(Xb)) / max(1.0, na + nb - 2.0)
    Sr <- 0.85 * Sp + 0.15 * diag(max(mean(diag(as.matrix(Sp))), 1e-4), pm, pm)
    dv <- colMeans(Xa) - colMeans(Xb)
    t2 <- (na * nb / (na + nb)) * sum(dv * tryCatch(solve(Sr, dv), error = function(e) rep(0.0, pm)))
    df2 <- max(1.0, na + nb - pm - 1.0); f_st <- t2 * df2 / max(1.0, pm * (na + nb - 2.0))
    if (is.finite(f_st) && f_st > 0.0) stats::pf(f_st, df1 = pm, df2 = df2, lower.tail = FALSE) else 1.0
  }

  .morph_contrast_pass <- function(idx_a, idx_b) {
    if (exists("evaluate_step07_contrast_morph_diagnosability", mode = "function")) isTRUE(evaluate_step07_contrast_morph_diagnosability(df, bg_ctx, idx_a, idx_b, spatial_deme_vec)$pass) else (.hotelling_p(idx_a, idx_b) < 0.05)
  }

  sec_eco_cohesion_map <- list(); sec_eco_basionym_map <- list(); disjunct_sector_pass_map <- list()
  ungeoref_morph_regime_aff <- rep(NA_character_, n); ungeoref_morph_regime_prob <- rep(NA_real_, n)
  has_cc_g <- any(!is.na(rec_by_v) & nzchar(trimws(rec_by_v))) || any(nzchar(exs_clean))
  for (sp_k in unique(sp_clean_vec[sp_clean_vec != "Unknown"])) {
    er_rows <- which(sp_clean_vec == sp_k & grepl("^Ecotype_[0-9]+_", mv$eco_reg_dv))
    if (length(unique(mv$eco_reg_dv[er_rows])) >= 2L) {
      ss_rows <- er_rows[!mv$is_sec_eco_regime_dv[er_rows] & t1_pure_all[er_rows] & !mv$open_hyb_dv[er_rows]]
      gcl_ss <- mv$geno_gcl_dv[ss_rows]; gcl_ss <- gcl_ss[grepl("^Geno_Cluster_", gcl_ss)]
      mod_g_ss <- if (length(gcl_ss) > 0L) names(sort(table(gcl_ss), decreasing = TRUE))[1L] else ""
      for (rg_nm in unique(mv$eco_reg_dv[er_rows[mv$is_sec_eco_regime_dv[er_rows]]])) {
        rk <- paste(sp_k, rg_nm, sep = "||")
        idx_rg <- er_rows[mv$eco_reg_dv[er_rows] == rg_nm & t1_pure_all[er_rows] & !mv$open_hyb_dv[er_rows]]
        if (length(idx_rg) == 0L) { sec_eco_cohesion_map[[rk]] <- FALSE; next }
        ev_ok <- if (n < 50L) length(idx_rg) >= 3L else (length(unique(gathering_event_key_all[idx_rg])) >= 5L && length(unique(spatial_deme_vec[idx_rg])) >= min(3L, max(1L, length(unique(spatial_deme_vec[er_rows])))))
        d_m <- stats::median(d_edaph_all[idx_rg], na.rm = TRUE); sz_m <- stats::median(ifelse(is.finite(mv$ss_edaph_z_dv[idx_rg]), mv$ss_edaph_z_dv[idx_rg], edaph_z_all[idx_rg]), na.rm = TRUE)
        cv_v <- mv$srf_cv_acc_dv[idx_rg]; cv_ok <- !any(is.finite(cv_v)) || (stats::median(cv_v[is.finite(cv_v)], na.rm = TRUE) >= 0.70)
        sig_eco <- cv_ok && ((is.finite(d_m) && d_m < 0.35) || (is.finite(sz_m) && sz_m > 2.0))
        het_tp_rg <- er_rows[mv$eco_reg_dv[er_rows] == rg_nm & mv$is_type_dv[er_rows] & (mv$is_het_audit_dv[er_rows] | (!is.na(mv$conc_syn_dv[er_rows]) & mv$conc_syn_dv[er_rows] == "Heterotypic_Synonym"))]
        if (length(het_tp_rg) > 0L) {
          tb_rg <- trimws(ifelse(is.na(mv$typ_bas_dv[het_tp_rg]), "", mv$typ_bas_dv[het_tp_rg])); tb_rg <- tb_rg[nzchar(tb_rg)]
          if (length(tb_rg) > 0L) sec_eco_basionym_map[[rk]] <- names(sort(table(tb_rg), decreasing = TRUE))[1L]
        }
        sig_m <- .morph_contrast_pass(ss_rows, idx_rg) || (length(het_tp_rg) > 0L)
        gcl_rg <- mv$geno_gcl_dv[idx_rg]; gcl_rg <- gcl_rg[grepl("^Geno_Cluster_", gcl_rg)]
        mod_g_rg <- if (length(gcl_rg) > 0L) names(sort(table(gcl_rg), decreasing = TRUE))[1L] else ""
        anth_rg <- idx_rg[mv$is_anth_dv[idx_rg] & is.finite(ddoy_all[idx_rg])]
        sig_gp <- (nzchar(mod_g_ss) && nzchar(mod_g_rg) && mod_g_ss != mod_g_rg) || (length(anth_rg) >= 3L && stats::median(abs(ddoy_all[anth_rg]), na.rm = TRUE) >= stats::median(mv$tau_ecotype_vec[anth_rg], na.rm = TRUE))
        sec_eco_cohesion_map[[rk]] <- isTRUE(ev_ok && sig_eco && (sig_m || sig_gp))
      }
      Xm_u <- bg_ctx$morph_X; ug_rows <- which(sp_clean_vec == sp_k & !nzchar(mv$eco_reg_dv) & !nzchar(mv$bio_sec_dv))
      if (!is.null(Xm_u) && ncol(Xm_u) >= 1L && length(ug_rows) > 0L && length(ss_rows) >= 4L) {
        rg_u <- sort(unique(mv$eco_reg_dv[er_rows])); c_ok <- er_rows[stats::complete.cases(Xm_u[er_rows, , drop = FALSE])]
        if (length(c_ok) >= 8L && length(rg_u) >= 2L) {
          pm_u <- min(ncol(Xm_u), 8L); Xtr <- Xm_u[c_ok, seq_len(pm_u), drop = FALSE]; mus_u <- lapply(rg_u, function(rn) colMeans(Xtr[mv$eco_reg_dv[c_ok] == rn, , drop = FALSE]))
          Sw_u <- stats::cov(Xtr); Sr_u <- 0.80 * Sw_u + 0.20 * diag(max(mean(diag(as.matrix(Sw_u))), 1e-4), pm_u, pm_u); Si_u <- tryCatch(solve(Sr_u), error = function(e) diag(1.0, pm_u, pm_u))
          for (ui in ug_rows[stats::complete.cases(Xm_u[ug_rows, seq_len(pm_u), drop = FALSE])]) {
            d2_u <- vapply(seq_along(rg_u), function(ki) { dv <- Xm_u[ui, seq_len(pm_u)] - mus_u[[ki]]; max(0.0, sum(dv * as.numeric(Si_u %*% dv))) }, numeric(1))
            pr_u <- exp(-0.5 * (d2_u - min(d2_u))); pr_u <- pr_u / max(sum(pr_u), 1e-12); bk <- which.max(pr_u)[1L]
            ungeoref_morph_regime_aff[ui] <- rg_u[bk]; ungeoref_morph_regime_prob[ui] <- round(pr_u[bk], 4)
          }
        }
      }
    }
    for (sn in unique(mv$bio_sec_dv[sp_clean_vec == sp_k & (mv$bio_sec_dv %in% c("Trans_Mississippi_Disjunct", "Allopatric_Disjunct_Sector"))])) {
      dk <- paste(sp_k, sn, sep = "||"); idx_dj <- which(sp_clean_vec == sp_k & mv$bio_sec_dv == sn & t1_pure_all & !mv$open_hyb_dv)
      idx_mn <- which(sp_clean_vec == sp_k & mv$bio_sec_dv != sn & is.finite(lat_v_cl) & t1_pure_all & !mv$open_hyb_dv)
      if (length(idx_dj) == 0L || length(idx_mn) == 0L) { disjunct_sector_pass_map[[dk]] <- FALSE; next }
      gap_ok <- any(is.finite(mv$disj_gap_dv[idx_dj]) & mv$disj_gap_dv[idx_dj] >= 250.0)
      ev_dj <- if (n < 50L && !has_cc_g) length(idx_dj) >= 3L else (length(unique(gathering_event_key_all[idx_dj])) >= 5L && length(unique(spatial_deme_vec[idx_dj])) >= min(3L, max(1L, length(unique(spatial_deme_vec[c(idx_dj, idx_mn)])))))
      g_dj <- mv$geno_gcl_dv[idx_dj]; g_dj <- g_dj[grepl("^Geno_Cluster_", g_dj)]; g_mn <- mv$geno_gcl_dv[idx_mn]; g_mn <- g_mn[grepl("^Geno_Cluster_", g_mn)]
      sig_gd <- (length(g_dj) > 0L && length(g_mn) > 0L && length(intersect(unique(g_dj), unique(g_mn))) == 0L); cz_dj <- mv$clim_z_dv[idx_dj]
      disjunct_sector_pass_map[[dk]] <- isTRUE(gap_ok && ev_dj && (sig_gd || .morph_contrast_pass(idx_mn, idx_dj) || (any(is.finite(cz_dj)) && stats::median(cz_dj[is.finite(cz_dj)], na.rm = TRUE) > 1.5)))
    }
  }
  sym_bf_ctx <- .compute_step07_sympatric_gold_bf_ctx(df, bg_ctx, mv, is_intra, sp_clean_vec)
  list(sp_clean_vec = sp_clean_vec, g_cl_all = g_cl_all, t1_pure_all = t1_pure_all, edaph_z_all = edaph_z_all, ed_sp_all = ed_sp_all, d_edaph_all = d_edaph_all,
       ddoy_all = ddoy_all, bf_all = bf_all, spatial_deme_vec = spatial_deme_vec, coll_surname_all = coll_surname_all, exs_clean_all = exs_clean, clean_peer_df = clean_peer_df,
       cp_ll_grid = cp_ll_grid, cp_deme_hash = cp_deme_hash, cp_exs_hash = cp_exs_hash, cp_sc_hash = cp_sc_hash, all_ll_grid = all_ll_grid, all_sc_hash = all_sc_hash,
       het_type_keys = het_type_keys, azonal_flag_all = azonal_flag_all, cryptic_cluster_pass_map = cryptic_cluster_pass_map, cryptic_non_clinal_map = cryptic_non_clinal_map,
       clinal_r2_map = clinal_r2_map, cluster_resurrect_bas_map = cluster_resurrect_bas_map, sec_eco_cohesion_map = sec_eco_cohesion_map, sec_eco_basionym_map = sec_eco_basionym_map,
       disjunct_sector_pass_map = disjunct_sector_pass_map, ungeoref_morph_regime_aff = ungeoref_morph_regime_aff, ungeoref_morph_regime_prob = ungeoref_morph_regime_prob,
       sym_best_tx = sym_bf_ctx$sym_best_tx, sym_bf_vec = sym_bf_ctx$sym_bf_vec, sym_pair_p = sym_bf_ctx$sym_pair_p,
       sym_gold_d2 = sym_bf_ctx$sym_gold_d2, sym_gold_df = sym_bf_ctx$sym_gold_df, sym_in_gold_95 = sym_bf_ctx$sym_in_gold_95)
}
