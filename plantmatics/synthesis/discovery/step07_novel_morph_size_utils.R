if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_novel_morph_size_utils.R
# Step 07 Novel Taxa Morphology & Physical Size Divergence Helpers:
#   - Basal-rosette priority filtering across multi-ramet entities
#   - Escofier-Pages 3-block (Outline/ECT + Margin/Arch + Calibrated Size)
#     shrinkage Mahalanobis distance, signed size Z vs. sister, & intermediacy.
# Pure POSIX ERE compliant.
# ==============================================================================

filter_novel_entity_primary_morph_rows_r <- function(df, ent_rows) {
  if (length(ent_rows) <= 1L || !("morph_tier_source" %in% names(df))) return(ent_rows)
  mts <- tolower(trimws(as.character(df$morph_tier_source[ent_rows])))
  bas_ok <- is.na(mts) | !nzchar(mts) | !(mts %in% c("cauline_only_fallback", "transitional_passive"))
  if (any(bas_ok)) ent_rows[bas_ok] else ent_rows
}

.is_novel_row_calibrated_mm_r <- function(df) {
  n <- nrow(df)
  if (n == 0L) return(logical(0))
  cal_ok <- if ("is_calibrated_mm" %in% names(df)) {
    rc <- df$is_calibrated_mm
    if (is.logical(rc)) !is.na(rc) & rc else if (is.numeric(rc)) !is.na(rc) & is.finite(rc) & rc != 0 else tolower(trimws(as.character(rc))) %in% c("1", "1.0", "true", "t", "yes")
  } else rep(TRUE, n)
  if ("scale_source" %in% names(df)) {
    ss <- tolower(trimws(as.character(df$scale_source))); ss[is.na(ss)] <- ""
    cal_ok <- cal_ok & !(ss %in% c("mp_estimated", "predicted_from_megapixels", "tick_lattice_unboxed", "uncalibrated"))
  }
  as.logical(cal_ok)
}

.build_morph_cov_bundle_r <- function(X_s, ref_idx, sp_r) {
  p <- ncol(X_s); X_ref <- X_s[ref_idx, , drop = FALSE]
  sp_means <- lapply(split(seq_len(nrow(X_ref)), sp_r), function(ii) {
    vapply(seq_len(p), function(j) { v <- X_ref[ii, j]; vf <- v[is.finite(v)]; if (length(vf) > 0L) mean(vf) else stats::median(X_ref[, j], na.rm = TRUE) }, numeric(1L))
  })
  res_l <- lapply(names(sp_means), function(sn) {
    ii <- which(sp_r == sn); if (length(ii) < 2L) return(NULL)
    rm <- sweep(X_ref[ii, , drop = FALSE], 2L, sp_means[[sn]], "-"); rm[!is.finite(rm)] <- 0.0; rm
  })
  R_m <- do.call(rbind, Filter(Negate(is.null), res_l))
  S_w <- if (!is.null(R_m) && nrow(R_m) >= 5L) (0.75 * stats::cov(R_m) + 0.25 * diag(pmax(diag(stats::cov(R_m)), 1e-3), p)) else diag(1.0, p)
  S_inv <- tryCatch(solve(S_w), error = function(e) diag(1.0 / pmax(diag(S_w), 1e-3), p))
  list(X_s = X_s, sp_means = sp_means, S_inv = S_inv, p = p)
}

precompute_block_balanced_morph_ref_r <- function(df, ref_idx) {
  if (length(ref_idx) < 6L || nrow(df) == 0L) return(NULL)
  n <- nrow(df); cal_ok <- .is_novel_row_calibrated_mm_r(df)
  mts_all <- if ("morph_tier_source" %in% names(df)) tolower(trimws(as.character(df$morph_tier_source))) else rep("", n)
  ref_bas <- ref_idx[is.na(mts_all[ref_idx]) | !(mts_all[ref_idx] %in% c("cauline_only_fallback", "transitional_passive"))]
  if (length(ref_bas) >= 6L) ref_idx <- ref_bas

  bl_raw <- if ("blade_length_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_length_mm)) else rep(NA_real_, n)
  bl_raw[!cal_ok | !is.finite(bl_raw) | bl_raw <= 0] <- NA_real_
  area_v <- if ("area_mm2" %in% names(df)) suppressWarnings(as.numeric(df$area_mm2)) else rep(NA_real_, n)
  area_v[!cal_ok | !is.finite(area_v) | area_v <= 1e-3] <- NA_real_
  lcs_v <- if ("log_centsize_mm" %in% names(df)) suppressWarnings(as.numeric(df$log_centsize_mm)) else rep(NA_real_, n)
  lcs_v[!cal_ok | !is.finite(lcs_v)] <- NA_real_
  sz_probe <- ifelse(is.finite(area_v), 0.5 * log10(area_v), ifelse(is.finite(lcs_v), lcs_v, ifelse(is.finite(bl_raw), log10(bl_raw), NA_real_)))
  sp_all <- trimws(as.character(df$species_standardized)); sp_r <- sp_all[ref_idx]
  sp_cnt <- table(sp_r)
  sz_stats <- lapply(split(sz_probe[ref_idx], sp_r), function(v) {
    vf <- v[is.finite(v)]
    if (length(vf) >= 3L) c(med = stats::median(vf), sd = stats::sd(vf)) else c(med = NA_real_, sd = NA_real_)
  })

  b1_cols <- intersect(c(paste0("PC", 1:5), paste0("ECT_PC", 1:3)), names(df))
  b2_cols <- intersect(c("solidity", "dissection_index", "aspect_ratio", "basal_cordate_index",
                         "margin_serration_index", "sinus_indentation_ratio", "petiole_to_blade_ratio"), names(df))
  sz_mat_l <- list()
  pull_log_sz <- function(nm, cn_vec) {
    hc <- intersect(cn_vec, names(df)); if (length(hc) == 0L) return()
    v <- suppressWarnings(as.numeric(df[[hc[1L]]])); v[!cal_ok] <- NA_real_
    if (!grepl("^log", hc[1L])) { v[!is.finite(v) | v <= 1e-4] <- NA_real_; v <- log10(v) }
    sz_mat_l[[nm]] <<- v
  }
  pull_log_sz("sz_cs", c("log_centsize_mm", "area_mm2")); pull_log_sz("sz_bl", c("blade_length_mm"))
  pull_log_sz("sz_bw", c("blade_width_mm")); pull_log_sz("sz_tl", c("total_basal_leaf_length_mm"))
  pull_log_sz("sz_rs", c("rosette_span_mm")); pull_log_sz("sz_ph", c("plant_height_cm"))

  prep_ref_blk <- function(M_raw, wt = 1.0) {
    if (is.null(M_raw) || ncol(M_raw) == 0L) return(NULL)
    storage.mode(M_raw) <- "double"
    rc <- which(colSums(is.finite(M_raw[ref_idx, , drop = FALSE])) >= 5L); if (length(rc) == 0L) return(NULL)
    M <- M_raw[, rc, drop = FALSE]
    mu <- apply(M[ref_idx, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
    sdv <- apply(M[ref_idx, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
    kv <- which(is.finite(sdv) & sdv > 1e-6); if (length(kv) == 0L) return(NULL)
    Z <- sweep(sweep(M[, kv, drop = FALSE], 2L, mu[kv], "-"), 2L, sdv[kv], "/")
    Z_r <- Z[ref_idx, , drop = FALSE]; Z_r[!is.finite(Z_r)] <- 0.0
    s1 <- tryCatch(svd(Z_r / sqrt(max(1.0, nrow(Z_r) - 1.0)), nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
    if (!is.finite(s1) || s1 <= 1e-6) s1 <- 1.0
    list(Z = Z, Z_full = (Z / s1) * wt, wt = wt)
  }

  blks <- Filter(Negate(is.null), list(
    if (length(b1_cols) > 0L) prep_ref_blk(as.matrix(df[, b1_cols, drop = FALSE]), 1.0) else NULL,
    if (length(b2_cols) > 0L) prep_ref_blk(as.matrix(df[, b2_cols, drop = FALSE]), 1.0) else NULL,
    if (length(sz_mat_l) > 0L) prep_ref_blk(do.call(cbind, sz_mat_l), 1.15) else NULL
  ))
  full_b <- if (length(blks) > 0L) {
    X_all <- do.call(cbind, lapply(blks, `[[`, "Z_full"))
    if (ncol(X_all) >= 2L) .build_morph_cov_bundle_r(X_all, ref_idx, sp_r) else NULL
  } else NULL
  list(ref_idx = ref_idx, sp_r = sp_r, sp_cnt = sp_cnt, bl_raw = bl_raw, sz_probe = sz_probe,
       sz_stats = sz_stats, blks = blks, full_b = full_b)
}

eval_block_balanced_novel_morph_r <- function(df, ref_idx, ent_rows, sister_taxon, sym_congeners, ref_pre = NULL) {
  fb <- list(morph_D_vs_sister = NA_real_, size_z_vs_sister = NA_real_, basal_blade_length_mm_med = NA_real_,
             sympatric_morph_intermediate = FALSE, sym_parent_pair = "")
  ent_use <- filter_novel_entity_primary_morph_rows_r(df, ent_rows)
  if (length(ent_use) == 0L || length(ref_idx) < 6L) return(fb)
  rp <- if (!is.null(ref_pre) && is.list(ref_pre) && !is.null(ref_pre$ref_idx)) ref_pre else precompute_block_balanced_morph_ref_r(df, ref_idx)
  if (is.null(rp)) return(fb)

  bl_ent <- rp$bl_raw[ent_use]; bl_ent <- bl_ent[is.finite(bl_ent)]
  bl_med <- if (length(bl_ent) > 0L) round(stats::median(bl_ent), 2) else NA_real_

  sz_z <- NA_real_
  if (nzchar(sister_taxon) && (sister_taxon %in% names(rp$sz_stats)) && any(is.finite(rp$sz_probe[ent_use]))) {
    st <- rp$sz_stats[[sister_taxon]]
    if (is.finite(st[["sd"]]) && st[["sd"]] > 1e-4) {
      sz_z <- round((stats::median(rp$sz_probe[ent_use], na.rm = TRUE) - st[["med"]]) / st[["sd"]], 3)
    }
  }
  if (length(rp$blks) == 0L) return(modifyList(fb, list(size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med)))

  all_obs <- !is.null(rp$full_b) && all(vapply(rp$blks, function(bk) all(colSums(is.finite(bk$Z[ent_use, , drop = FALSE])) >= 1L), logical(1L)))
  if (all_obs) {
    bun <- rp$full_b
    ent_vec <- apply(bun$X_s[ent_use, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  } else {
    blk_list <- Filter(Negate(is.null), lapply(rp$blks, function(bk) {
      obs_c <- which(colSums(is.finite(bk$Z[ent_use, , drop = FALSE])) >= 1L)
      if (length(obs_c) == 0L) return(NULL)
      if (length(obs_c) == ncol(bk$Z)) return(bk$Z_full)
      Z_sub <- bk$Z[, obs_c, drop = FALSE]; Z_r <- Z_sub[rp$ref_idx, , drop = FALSE]; Z_r[!is.finite(Z_r)] <- 0.0
      s1 <- tryCatch(svd(Z_r / sqrt(max(1.0, nrow(Z_r) - 1.0)), nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
      if (!is.finite(s1) || s1 <= 1e-6) s1 <- 1.0
      (Z_sub / s1) * bk$wt
    }))
    if (length(blk_list) == 0L) return(modifyList(fb, list(size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med)))
    X_s <- do.call(cbind, blk_list)
    ent_vec <- apply(X_s[ent_use, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
    ok_c <- which(is.finite(ent_vec))
    if (length(ok_c) < 2L) return(modifyList(fb, list(size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med)))
    bun <- .build_morph_cov_bundle_r(X_s[, ok_c, drop = FALSE], rp$ref_idx, rp$sp_r); ent_vec <- ent_vec[ok_c]
  }
  sp_means <- bun$sp_means; S_inv <- bun$S_inv; p <- bun$p; sp_cnt <- rp$sp_cnt

  morph_D <- NA_real_
  if (nzchar(sister_taxon) && (sister_taxon %in% names(sp_means)) && (sister_taxon %in% names(sp_cnt)) && isTRUE(as.integer(sp_cnt[[sister_taxon]]) >= 3L)) {
    dv <- ent_vec - sp_means[[sister_taxon]]
    morph_D <- round(sqrt(max(0.0, as.numeric(t(dv) %*% S_inv %*% dv)) / sqrt(p)), 3)
  }

  sym_inter <- FALSE; sym_pair <- ""
  sym_sp <- unique(trimws(unlist(strsplit(paste(sym_congeners, collapse = ";"), ";", fixed = TRUE))))
  sym_sp <- sym_sp[vapply(sym_sp, function(s) nzchar(s) && (s %in% names(sp_means)) && (s %in% names(sp_cnt)) && isTRUE(as.integer(sp_cnt[[s]]) >= 3L), logical(1L))]
  if (length(sym_sp) >= 2L) {
    for (a in seq_len(length(sym_sp) - 1L)) for (b in seq(a + 1L, length(sym_sp))) {
      m1 <- sp_means[[sym_sp[a]]]; m2 <- sp_means[[sym_sp[b]]]
      ab <- m2 - m1; den <- as.numeric(t(ab) %*% S_inv %*% ab)
      if (den <= 1.0) next
      t_proj <- as.numeric(t(ent_vec - m1) %*% S_inv %*% ab) / den
      if (is.finite(t_proj) && t_proj >= 0.20 && t_proj <= 0.80) {
        orth <- (ent_vec - m1) - t_proj * ab
        d_orth <- sqrt(max(0.0, as.numeric(t(orth) %*% S_inv %*% orth)) / p)
        if (is.finite(d_orth) && d_orth <= 1.35) { sym_inter <- TRUE; sym_pair <- paste(sym_sp[a], sym_sp[b], sep = " x "); break }
      }
    }
  }
  list(morph_D_vs_sister = morph_D, size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med,
       sympatric_morph_intermediate = sym_inter, sym_parent_pair = sym_pair)
}

eval_secondary_organ_novel_morph_r <- function(df, ref_idx, ent_rows, sister_taxon = "") {
  fb <- list(has_secondary_morph = FALSE, sec_status = "MISSING", sec_nearest_taxon = "",
             sec_min_d2 = NA_real_, sec_osr_p = NA_real_, sec_morph_D_vs_sister = NA_real_, sec_n_features = 0L)
  if (length(ent_rows) == 0L || length(ref_idx) < 6L || nrow(df) == 0L) return(fb)
  cal_ok <- .is_novel_row_calibrated_mm_r(df)
  raw_cols <- intersect(c(
    "cauline_dissection_index", "cauline_solidity", "cauline_aspect_ratio", "cauline_lobe_count",
    "Cauline_ECT_PC1", "Cauline_ECT_PC2", "cauline_area_mm2", "cauline_length_mm",
    "vest_peak_wool_frac", "vest_peak_whiteness_idx", "vest_peak_cie_l_delta",
    "vest_white_wool_frac", "vest_whiteness_idx", "axil_wool_gabor_aniso", "vest_floccose_index",
    "involucre_height_mm", "involucre_width_mm", "phyllary_melanism_index",
    "corymb_branch_angle_deg", "corymb_head_count", "capitulum_count"
  ), names(df))
  if (length(raw_cols) < 2L) return(fb)
  cal_only <- c("cauline_area_mm2", "cauline_length_mm", "involucre_height_mm", "involucre_width_mm")
  mat_l <- list()
  for (cc in raw_cols) {
    v <- suppressWarnings(as.numeric(df[[cc]]))
    if (cc %in% cal_only) {
      v[!cal_ok | !is.finite(v) | v <= 1e-4] <- NA_real_
      v <- log10(v)
    }
    if (any(is.finite(v[ent_rows])) && sum(is.finite(v[ref_idx])) >= 5L) mat_l[[cc]] <- v
  }
  if (length(mat_l) < 2L) return(fb)
  M <- do.call(cbind, mat_l); storage.mode(M) <- "double"
  mu <- apply(M[ref_idx, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  sdv <- apply(M[ref_idx, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
  kv <- which(is.finite(sdv) & sdv > 1e-6)
  if (length(kv) < 2L) return(fb)
  Z <- sweep(sweep(M[, kv, drop = FALSE], 2L, mu[kv], "-"), 2L, sdv[kv], "/")
  ent_vec <- apply(Z[ent_rows, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  ok_c <- which(is.finite(ent_vec))
  if (length(ok_c) < 2L) return(fb)
  Z <- Z[, ok_c, drop = FALSE]; ent_vec <- ent_vec[ok_c]; p_sec <- length(ok_c)
  sp_r <- trimws(as.character(df$species_standardized[ref_idx]))
  sp_cnt <- table(sp_r)
  bun <- .build_morph_cov_bundle_r(Z, ref_idx, sp_r)
  el_sp <- names(bun$sp_means)[vapply(names(bun$sp_means), function(s) (s %in% names(sp_cnt)) && isTRUE(as.integer(sp_cnt[[s]]) >= 3L), logical(1L))]
  if (length(el_sp) == 0L) return(fb)
  d2_by_sp <- vapply(el_sp, function(sn) {
    dv <- ent_vec - bun$sp_means[[sn]]
    max(0.0, as.numeric(t(dv) %*% bun$S_inv %*% dv))
  }, numeric(1L))
  b_i <- which.min(d2_by_sp); near_sp <- el_sp[b_i]; min_d2 <- unname(d2_by_sp[b_i])
  ref_d2 <- vapply(seq_along(ref_idx), function(ri) {
    sn <- sp_r[ri]; if (!(sn %in% names(bun$sp_means))) return(NA_real_)
    rv <- Z[ref_idx[ri], ]; rv[!is.finite(rv)] <- bun$sp_means[[sn]][!is.finite(rv)]
    dv <- rv - bun$sp_means[[sn]]; max(0.0, as.numeric(t(dv) %*% bun$S_inv %*% dv))
  }, numeric(1L))
  ref_d2 <- ref_d2[is.finite(ref_d2)]
  p_conf <- if (length(ref_d2) >= 5L) (sum(ref_d2 >= min_d2) + 1.0) / (length(ref_d2) + 1.0) else (1.0 - stats::pchisq(min_d2, df = p_sec))
  p_chi <- 1.0 - stats::pchisq(min_d2, df = p_sec)
  osr_p <- min(p_conf, p_chi)
  tgt_sp <- if (nzchar(sister_taxon) && (sister_taxon %in% el_sp)) sister_taxon else near_sp
  d2_sis <- d2_by_sp[[tgt_sp]]
  morph_D <- round(sqrt(max(0.0, d2_sis) / sqrt(p_sec)), 3)
  sec_st <- if ((is.finite(osr_p) && osr_p < 0.05 && morph_D >= 1.45) || (min_d2 > stats::qchisq(0.95, df = p_sec) && morph_D >= 1.60)) "DIVERGENT" else if ((is.finite(osr_p) && osr_p < 0.15) || morph_D >= 1.05) "PARTIAL" else "NESTED"
  list(has_secondary_morph = TRUE, sec_status = sec_st, sec_nearest_taxon = near_sp,
       sec_min_d2 = round(min_d2, 3), sec_osr_p = round(osr_p, 5), sec_morph_D_vs_sister = morph_D, sec_n_features = as.integer(p_sec))
}

precompute_stage6b_variety_ref_r <- function(df, ref_idx, stage6b_varieties_df = NULL, complex_peers_df = NULL, ref_pre = NULL) {
  complex_map <- list()
  if (!is.null(complex_peers_df) && is.data.frame(complex_peers_df) && nrow(complex_peers_df) > 0L &&
      all(c("species_standardized", "consensus_complex_id") %in% names(complex_peers_df))) {
    c_sp <- trimws(as.character(complex_peers_df$species_standardized))
    c_id <- trimws(as.character(complex_peers_df$consensus_complex_id))
    c_sil <- if ("silhouette_width" %in% names(complex_peers_df)) suppressWarnings(as.numeric(complex_peers_df$silhouette_width)) else rep(NA_real_, nrow(complex_peers_df))
    keep_c <- nzchar(c_sp) & nzchar(c_id) & !(is.finite(c_sil) & c_sil < 0.0)
    if (any(keep_c)) {
      by_cid <- split(c_sp[keep_c], c_id[keep_c])
      for (cid in names(by_cid)) {
        peers <- sort(unique(by_cid[[cid]]))
        for (sp_k in peers) complex_map[[sp_k]] <- peers
      }
    }
  }
  varieties <- list()
  if (!is.null(stage6b_varieties_df) && is.data.frame(stage6b_varieties_df) && nrow(stage6b_varieties_df) > 0L && length(ref_idx) >= 3L) {
    vdf <- stage6b_varieties_df
    v_nm_col <- intersect(c("historical_taxon", "infraspecific_taxon", "variety_name", "taxon_name"), names(vdf))[1L]
    p_sp_col <- intersect(c("parent_species", "species_standardized", "focal_taxon"), names(vdf))[1L]
    st_col <- intersect(c("audit_verdict", "resurrection_verdict", "status", "verdict"), names(vdf))[1L]
    if (!is.na(v_nm_col)) {
      v_nm <- trimws(as.character(vdf[[v_nm_col]]))
      p_sp <- if (!is.na(p_sp_col)) trimws(as.character(vdf[[p_sp_col]])) else rep("", nrow(vdf))
      ok_st <- rep(TRUE, nrow(vdf))
      if (!is.na(st_col)) {
        st_v <- tolower(trimws(as.character(vdf[[st_col]])))
        rej <- grepl("synonym|reject|unsupported|lump|artifact|insufficient", st_v)
        acc <- grepl("confirm|retain|resurrect|support|valid|accept|distinct|variety|subspecies", st_v)
        ok_st <- (!rej) & (acc | !nzchar(st_v))
      }
      keep_v <- nzchar(v_nm) & ok_st
      if (any(keep_v)) {
        vsub <- vdf[keep_v, , drop = FALSE]; v_nm <- v_nm[keep_v]; p_sp <- p_sp[keep_v]
        cat_ref <- toupper(trimws(as.character(df$catalogNumber[ref_idx])))
        sp_ref <- trimws(as.character(df$species_standardized[ref_idx]))
        inf_ref <- if ("infraspecific_taxon" %in% names(df)) trimws(as.character(df$infraspecific_taxon[ref_idx])) else rep("", length(ref_idx))
        raw_ref <- if ("species_raw" %in% names(df)) tolower(trimws(as.character(df$species_raw[ref_idx]))) else rep("", length(ref_idx))
        ed_cols <- intersect(c("fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "elevation_m", "soil_ca_mg_molar_ratio"), names(df))
        X_full <- if (!is.null(ref_pre) && !is.null(ref_pre$full_b)) ref_pre$full_b$X_s else NULL
        S_inv_g <- if (!is.null(ref_pre) && !is.null(ref_pre$full_b)) ref_pre$full_b$S_inv else NULL
        for (vn in sort(unique(v_nm))) {
          ri_v <- which(v_nm == vn)
          par_sp <- p_sp[ri_v[1L]]
          m_rows <- integer(0)
          if ("catalogNumber" %in% names(vsub)) {
            vcats <- toupper(trimws(as.character(vsub$catalogNumber[ri_v])))
            vcats <- vcats[nzchar(vcats)]
            if (length(vcats) > 0L) m_rows <- ref_idx[cat_ref %in% vcats]
          }
          if (length(m_rows) < 3L) {
            vn_lo <- tolower(vn)
            ep_tok <- sub("^.*(var\\.|subsp\\.)[[:space:]]*", "", vn_lo)
            hit_r <- which((tolower(inf_ref) == vn_lo) | (nzchar(ep_tok) & grepl(ep_tok, raw_ref, fixed = TRUE) & (!nzchar(par_sp) | sp_ref == par_sp)))
            if (length(hit_r) > 0L) m_rows <- unique(c(m_rows, ref_idx[hit_r]))
          }
          if (length(m_rows) < 3L) next
          if (!nzchar(par_sp)) {
            sp_tab <- table(trimws(as.character(df$species_standardized[m_rows])))
            par_sp <- if (length(sp_tab) > 0L) names(sort(sp_tab, decreasing = TRUE))[1L] else ""
          }
          mu_m <- if (!is.null(X_full)) apply(X_full[m_rows, , drop = FALSE], 2L, stats::median, na.rm = TRUE) else NULL
          ed_meds <- if (length(ed_cols) >= 2L) vapply(ed_cols, function(cc) stats::median(suppressWarnings(as.numeric(df[[cc]][m_rows])), na.rm = TRUE), numeric(1L)) else numeric(0)
          ed_mads <- if (length(ed_cols) >= 2L) vapply(ed_cols, function(cc) {
            vt <- suppressWarnings(as.numeric(df[[cc]][m_rows])); vt <- vt[is.finite(vt)]
            sc <- if (length(vt) >= 3L) stats::mad(vt, constant = 1.4826) else NA_real_
            if (!is.finite(sc) || sc < 1e-6) sc <- if (length(vt) >= 3L) stats::sd(vt) else NA_real_
            sc
          }, numeric(1L)) else numeric(0)
          varieties[[vn]] <- list(variety_name = vn, parent_species = par_sp, rows = m_rows, mu_m = mu_m, S_inv = S_inv_g, ed_cols = ed_cols, ed_meds = ed_meds, ed_mads = ed_mads)
        }
      }
    }
  }
  list(complex_map = complex_map, varieties = varieties)
}

eval_two_tier_stage6b_variety_match_r <- function(df, ref_idx, ent_rows, sister_taxon, cps_agg = NA_character_, ref_pre = NULL, var_pre = NULL) {
  out <- list(local_complex_conformal_set = NA_character_, matched_confirmed_variety = "",
              matched_variety_morph_D = NA_real_, matched_variety_edaphic_z = NA_real_)
  if (is.null(var_pre) || !is.list(var_pre)) return(out)
  peers <- if (nzchar(sister_taxon) && (sister_taxon %in% names(var_pre$complex_map))) var_pre$complex_map[[sister_taxon]] else if (nzchar(sister_taxon)) c(sister_taxon) else character(0)
  cps_v <- if (!is.na(cps_agg) && nzchar(cps_agg) && cps_agg != "NONE") trimws(unlist(strsplit(cps_agg, ";", fixed = TRUE))) else character(0)
  if (length(peers) > 0L) {
    loc_hit <- intersect(cps_v, peers)
    if (length(loc_hit) > 0L) {
      out$local_complex_conformal_set <- paste(sort(unique(loc_hit)), collapse = ";")
    } else if (!is.null(ref_pre) && !is.null(ref_pre$full_b) && length(ent_rows) > 0L) {
      ent_use <- filter_novel_entity_primary_morph_rows_r(df, ent_rows)
      bun <- ref_pre$full_b
      ev <- apply(bun$X_s[ent_use, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
      if (all(is.finite(ev))) {
        p_ok <- peers[peers %in% names(bun$sp_means)]
        in_set <- p_ok[vapply(p_ok, function(sn) {
          dv <- ev - bun$sp_means[[sn]]
          as.numeric(t(dv) %*% bun$S_inv %*% dv) <= stats::qchisq(0.95, df = bun$p)
        }, logical(1L))]
        out$local_complex_conformal_set <- if (length(in_set) > 0L) paste(sort(unique(in_set)), collapse = ";") else "NONE"
      }
    }
  }
  if (length(var_pre$varieties) == 0L || length(ent_rows) == 0L || is.null(ref_pre) || is.null(ref_pre$full_b)) return(out)
  ent_use <- filter_novel_entity_primary_morph_rows_r(df, ent_rows)
  bun <- ref_pre$full_b
  ev <- apply(bun$X_s[ent_use, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  if (!any(is.finite(ev))) return(out)
  scope_sp <- unique(c(sister_taxon, peers))
  cand_vars <- Filter(function(vv) !nzchar(vv$parent_species) || (length(scope_sp) == 0L) || (vv$parent_species %in% scope_sp), var_pre$varieties)
  if (length(cand_vars) == 0L) return(out)
  best_d <- Inf; best_vn <- ""; best_ez <- NA_real_
  for (vv in cand_vars) {
    if (is.null(vv$mu_m) || is.null(vv$S_inv)) next
    ok_j <- which(is.finite(ev) & is.finite(vv$mu_m))
    if (length(ok_j) < 2L) next
    dv <- ev[ok_j] - vv$mu_m[ok_j]
    S_sub <- vv$S_inv[ok_j, ok_j, drop = FALSE]
    d2_v <- max(0.0, as.numeric(t(dv) %*% S_sub %*% dv))
    m_D <- sqrt(d2_v / sqrt(length(ok_j)))
    p_v <- 1.0 - stats::pchisq(d2_v, df = length(ok_j))
    ez_v <- NA_real_
    if (length(vv$ed_cols) >= 2L) {
      zs <- numeric(0)
      for (k in seq_along(vv$ed_cols)) {
        cc <- vv$ed_cols[k]; vq <- suppressWarnings(as.numeric(df[[cc]][ent_rows])); vq <- vq[is.finite(vq)]
        if (length(vq) == 0L || !is.finite(vv$ed_meds[k]) || !is.finite(vv$ed_mads[k]) || vv$ed_mads[k] < 1e-6) next
        zs <- c(zs, min(8.0, abs(stats::median(vq) - vv$ed_meds[k]) / vv$ed_mads[k]))
      }
      if (length(zs) >= 2L) ez_v <- round(sqrt(mean(zs^2)), 3)
    }
    if (is.finite(m_D) && m_D <= 1.25 && (!is.finite(p_v) || p_v >= 0.05) && (!is.finite(ez_v) || ez_v <= 2.0)) {
      if (m_D < best_d) { best_d <- m_D; best_vn <- vv$variety_name; best_ez <- ez_v }
    }
  }
  if (nzchar(best_vn)) {
    out$matched_confirmed_variety <- best_vn
    out$matched_variety_morph_D <- round(best_d, 3)
    out$matched_variety_edaphic_z <- best_ez
  }
  out
}
