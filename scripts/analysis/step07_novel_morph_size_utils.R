if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step07_novel_morph_size_utils.R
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

eval_block_balanced_novel_morph_r <- function(df, ref_idx, ent_rows, sister_taxon, sym_congeners) {
  fb <- list(morph_D_vs_sister = NA_real_, size_z_vs_sister = NA_real_, basal_blade_length_mm_med = NA_real_,
             sympatric_morph_intermediate = FALSE, sym_parent_pair = "")
  ent_use <- filter_novel_entity_primary_morph_rows_r(df, ent_rows)
  if (length(ent_use) == 0L || length(ref_idx) < 6L) return(fb)

  n <- nrow(df)
  cal_ok <- .is_novel_row_calibrated_mm_r(df)
  mts_all <- if ("morph_tier_source" %in% names(df)) tolower(trimws(as.character(df$morph_tier_source))) else rep("", n)
  ref_bas <- ref_idx[is.na(mts_all[ref_idx]) | !(mts_all[ref_idx] %in% c("cauline_only_fallback", "transitional_passive"))]
  if (length(ref_bas) >= 6L) ref_idx <- ref_bas

  bl_raw <- if ("blade_length_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_length_mm)) else rep(NA_real_, n)
  bl_raw[!cal_ok | !is.finite(bl_raw) | bl_raw <= 0] <- NA_real_
  bl_ent <- bl_raw[ent_use]; bl_ent <- bl_ent[is.finite(bl_ent)]
  bl_med <- if (length(bl_ent) > 0L) round(stats::median(bl_ent), 2) else NA_real_

  # Signed univariate log10 leaf-size Z-score vs sister_taxon
  sz_z <- NA_real_
  area_v <- if ("area_mm2" %in% names(df)) suppressWarnings(as.numeric(df$area_mm2)) else rep(NA_real_, n)
  area_v[!cal_ok | !is.finite(area_v) | area_v <= 1e-3] <- NA_real_
  lcs_v <- if ("log_centsize_mm" %in% names(df)) suppressWarnings(as.numeric(df$log_centsize_mm)) else rep(NA_real_, n)
  lcs_v[!cal_ok | !is.finite(lcs_v)] <- NA_real_
  sz_probe <- ifelse(is.finite(area_v), 0.5 * log10(area_v), ifelse(is.finite(lcs_v), lcs_v, ifelse(is.finite(bl_raw), log10(bl_raw), NA_real_)))
  if (nzchar(sister_taxon) && any(is.finite(sz_probe[ent_use]))) {
    sp_chr <- trimws(as.character(df$species_standardized))
    sis_r <- ref_idx[sp_chr[ref_idx] == sister_taxon & is.finite(sz_probe[ref_idx])]
    if (length(sis_r) >= 3L) {
      s_sis <- stats::sd(sz_probe[sis_r], na.rm = TRUE)
      if (is.finite(s_sis) && s_sis > 1e-4) {
        sz_z <- round((stats::median(sz_probe[ent_use], na.rm = TRUE) - stats::median(sz_probe[sis_r], na.rm = TRUE)) / s_sis, 3)
      }
    }
  }

  # Assemble 3 balanced feature blocks (Outline/ECT, Margin/Arch, Calibrated Physical Size)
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
  pull_log_sz("sz_cs", c("log_centsize_mm", "area_mm2"))
  pull_log_sz("sz_bl", c("blade_length_mm"))
  pull_log_sz("sz_bw", c("blade_width_mm"))
  pull_log_sz("sz_tl", c("total_basal_leaf_length_mm"))
  pull_log_sz("sz_rs", c("rosette_span_mm"))
  pull_log_sz("sz_ph", c("plant_height_cm"))

  prep_blk <- function(M_raw, wt = 1.0) {
    if (is.null(M_raw) || ncol(M_raw) == 0L) return(NULL)
    storage.mode(M_raw) <- "double"
    obs_c <- which(colSums(is.finite(M_raw[ent_use, , drop = FALSE])) >= 1L & colSums(is.finite(M_raw[ref_idx, , drop = FALSE])) >= 5L)
    if (length(obs_c) == 0L) return(NULL)
    M <- M_raw[, obs_c, drop = FALSE]
    mu <- apply(M[ref_idx, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
    sdv <- apply(M[ref_idx, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
    kv <- which(is.finite(sdv) & sdv > 1e-6)
    if (length(kv) == 0L) return(NULL)
    Z <- sweep(sweep(M[, kv, drop = FALSE], 2L, mu[kv], "-"), 2L, sdv[kv], "/")
    Z_r <- Z[ref_idx, , drop = FALSE]; Z_r[!is.finite(Z_r)] <- 0.0
    s1 <- tryCatch(svd(Z_r / sqrt(max(1.0, nrow(Z_r) - 1.0)), nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
    if (!is.finite(s1) || s1 <= 1e-6) s1 <- 1.0
    (Z / s1) * wt
  }

  Z1 <- if (length(b1_cols) > 0L) prep_blk(as.matrix(df[, b1_cols, drop = FALSE]), 1.0) else NULL
  Z2 <- if (length(b2_cols) > 0L) prep_blk(as.matrix(df[, b2_cols, drop = FALSE]), 1.0) else NULL
  Z3 <- if (length(sz_mat_l) > 0L) prep_blk(do.call(cbind, sz_mat_l), 1.15) else NULL
  blk_list <- Filter(Negate(is.null), list(Z1, Z2, Z3))
  if (length(blk_list) == 0L) return(modifyList(fb, list(size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med)))

  X_s <- do.call(cbind, blk_list)
  ent_vec <- apply(X_s[ent_use, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  ok_c <- which(is.finite(ent_vec))
  if (length(ok_c) < 2L) return(modifyList(fb, list(size_z_vs_sister = sz_z, basal_blade_length_mm_med = bl_med)))
  X_s <- X_s[, ok_c, drop = FALSE]; ent_vec <- ent_vec[ok_c]; p <- length(ok_c)
  sp_r <- trimws(as.character(df$species_standardized[ref_idx]))
  X_ref <- X_s[ref_idx, , drop = FALSE]
  # Compute per-species reference centroids over observed (calibrated) entries without global median bias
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

  morph_D <- NA_real_
  if (nzchar(sister_taxon) && (sister_taxon %in% names(sp_means)) && sum(sp_r == sister_taxon) >= 3L) {
    dv <- ent_vec - sp_means[[sister_taxon]]
    morph_D <- round(sqrt(max(0.0, as.numeric(t(dv) %*% S_inv %*% dv)) / sqrt(p)), 3)
  }

  sym_inter <- FALSE; sym_pair <- ""
  sym_sp <- unique(trimws(unlist(strsplit(paste(sym_congeners, collapse = ";"), ";", fixed = TRUE))))
  sym_sp <- sym_sp[nzchar(sym_sp) & (sym_sp %in% names(sp_means)) & vapply(sym_sp, function(s) sum(sp_r == s) >= 3L, logical(1L))]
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
