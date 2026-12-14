if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_followup_cda_utils.R
# Morphological feature selection, multi-class shrinkage CDA with rival-congener
# competition, exsiccatae duplicate matching, protected type detection, and
# Stage 6B post-verdict determination scoring shared by Phase C3 and Stage 6B.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("compute_scale_free_spatial_eco_gate_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")) {
  source("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")
}

.REC_MORPHO_BLOCKS <- list(
  Basal_Outline_Topology = c(
    "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4",
    "aspect_ratio", "basal_cordate_index", "solidity", "margin_serration_index",
    "petiole_to_blade_ratio", "log_centsize_mm", "sinus_indentation_ratio", "lateral_lobe_count",
    "circularity", "blade_length_mm", "blade_width_mm"
  ),
  Vestiture_Photometry = c(
    "coral_vestiture_score", "vest_white_wool_frac", "vest_wool_whiteness_idx",
    "basal_to_cauline_wool_delta", "vest_gabor_fine"
  ),
  Vegetative_Habit = c("stolon_bridge_score", "root_spread_ar", "plant_height_cm", "petiole_length_mm", "plant_height_mm"),
  Capitulum_Corymb = c("log1p_capitulum_count", "corymb_flatness_ratio", "involucre_height_mm", "phyllary_tip_melanism_l", "corymb_span_mm"),
  Cauline_Ontogeny = c("dissection_index", "auriculate_clasping_score", "heteroblasty_ect_distance", "ontogeny_solidity_slope", "ontogeny_ar_slope")
)

.REC_SCALAR_ORGAN_COLS <- c(
  "PC1", "PC2", "PC3", "PC4", "PC5",
  "blade_length_mm", "blade_width_mm", "aspect_ratio", "solidity", "circularity",
  "basal_cordate_index", "margin_serration_index", "petiole_to_blade_ratio",
  "sinus_indentation_ratio", "lateral_lobe_count", "coral_vestiture_score",
  "vest_white_wool_frac", "vest_wool_whiteness_idx", "stolon_bridge_score",
  "root_spread_ar", "plant_height_cm", "log1p_capitulum_count",
  "involucre_height_mm", "corymb_flatness_ratio", "phyllary_tip_melanism_l"
)

.rec_collapse_by_gathering <- function(vals, gkeys) {
  ok <- is.finite(vals)
  if (!any(ok)) return(numeric(0))
  vf <- vals[ok]; gf <- gkeys[ok]
  u_g <- unique(gf)
  if (length(u_g) == length(vf)) return(vf)
  vapply(u_g, function(gk) stats::median(vf[gf == gk]), numeric(1L))
}

.rec_score_scalar_organ_fallback_cda <- function(
  df_all, idx_par, idx_anc, cand_pool, miss_loc,
  X_ref_mask, sp_v, rival_var_groups, rival_sp_idx_list, is_low_n = FALSE
) {
  n_m <- length(miss_loc)
  empty_fb <- list(
    used = rep(FALSE, n_m), prob = rep(NA_real_, n_m), bf = rep(NA_real_, n_m),
    d2_target = rep(NA_real_, n_m), d2_best_rival = rep(NA_real_, n_m),
    q_core = NA_real_, q_rev = NA_real_, q_core_vec = rep(NA_real_, n_m), q_rev_vec = rep(NA_real_, n_m),
    n_traits = rep(0L, n_m), feat_cols = character(0)
  )
  if (n_m == 0L || length(idx_anc) < 1L || length(idx_par) < 4L) return(empty_fb)
  avail_s <- intersect(.REC_SCALAR_ORGAN_COLS, names(df_all))
  if (length(avail_s) < 2L) return(empty_fb)
  X_sc_all <- .rec_build_X(df_all, avail_s)
  dup_a <- .rec_dup_keys(df_all)[idx_anc]
  cat_a <- .rec_chr(df_all, c("catalogNumber"), nrow(df_all))[idx_anc]
  gkey_a <- ifelse(nzchar(dup_a), dup_a, cat_a)
  n0 <- length(idx_par); n_g1 <- max(1L, length(unique(gkey_a)))
  eff_s <- numeric(0)
  for (j in seq_along(avail_s)) {
    v0 <- X_sc_all[idx_par, j]; v0 <- v0[is.finite(v0)]
    g1 <- .rec_collapse_by_gathering(X_sc_all[idx_anc, j], gkey_a)
    min_g1 <- if (n_g1 <= 2L) 1L else max(2L, ceiling(0.45 * n_g1))
    if (length(v0) < max(4L, ceiling(0.30 * n0)) || length(g1) < min_g1) next
    sc0 <- max(1.4826 * stats::mad(v0, constant = 1.0), stats::sd(v0), 0.0, na.rm = TRUE)
    if (!is.finite(sc0) || sc0 <= 1e-6) next
    d_r <- abs(stats::median(g1) - stats::median(v0)) / sc0
    if (is.finite(d_r)) eff_s[avail_s[j]] <- d_r
  }
  min_obs_req <- if (is_low_n) 2L else 3L
  if (length(eff_s) < min_obs_req) return(empty_fb)
  ord_s <- sort(eff_s, decreasing = TRUE)
  pool_cols <- names(ord_s)[seq_len(min(12L, length(ord_s)))]
  max_p_s <- if (is_low_n) 4L else 6L
  X_p <- X_sc_all[, pool_cols, drop = FALSE]
  cand_m_idx <- cand_pool[miss_loc]
  obs_mat <- is.finite(X_p[cand_m_idx, , drop = FALSE])
  n_fin_m <- rowSums(obs_mat)
  empty_fb$n_traits <- as.integer(n_fin_m)
  sigs <- apply(obs_mat, 1L, function(r) paste(which(r)[seq_len(min(sum(r), max_p_s))], collapse = ","))
  idx_tr <- c(idx_par, idx_anc); y_tr <- c(rep(0L, length(idx_par)), rep(1L, length(idx_anc)))
  sp_ref_pool <- sp_v[X_ref_mask]
  for (sg in unique(sigs[n_fin_m >= min_obs_req])) {
    pos_j <- as.integer(strsplit(sg, ",", fixed = TRUE)[[1L]])
    if (length(pos_j) < min_obs_req) next
    sel_s <- pool_cols[pos_j]
    ok_g <- which(sigs == sg)
    X_s <- X_p[, sel_s, drop = FALSE]
    riv_list <- list()
    for (rn in names(rival_var_groups)) riv_list[[rn]] <- X_s[rival_var_groups[[rn]], , drop = FALSE]
    for (rn in names(rival_sp_idx_list)) riv_list[[rn]] <- X_s[rival_sp_idx_list[[rn]], , drop = FALSE]
    mdl_s <- .rec_fit_shrinkage_cda(X_s[idx_tr, , drop = FALSE], y_tr, X_pool_ref = X_s[X_ref_mask, , drop = FALSE], sp_pool_ref = sp_ref_pool, rival_X_list = riv_list)
    pr_s <- .rec_pred_shrinkage_cda(mdl_s, X_s[cand_m_idx[ok_g], , drop = FALSE])
    p_dim <- length(sel_s)
    qc_p <- as.numeric(stats::qchisq(0.75, df = p_dim))
    qr_p <- as.numeric(stats::qchisq(0.90, df = p_dim))
    empty_fb$used[ok_g] <- TRUE
    empty_fb$prob[ok_g] <- pr_s$prob
    empty_fb$bf[ok_g] <- pr_s$bf
    empty_fb$d2_target[ok_g] <- pr_s$d2_target
    empty_fb$d2_best_rival[ok_g] <- pr_s$d2_best_rival
    empty_fb$q_core_vec[ok_g] <- qc_p
    empty_fb$q_rev_vec[ok_g] <- qr_p
    if (is.finite(empty_fb$q_core)) next
    empty_fb$q_core <- qc_p; empty_fb$q_rev <- qr_p; empty_fb$feat_cols <- sel_s
  }
  empty_fb
}

isTRUE_vec <- function(x) { !is.na(x) & as.logical(x) }

.rec_select_features <- function(df, idx_par, idx_anc, is_low_n = FALSE) {
  base_c <- unique(unlist(.REC_MORPHO_BLOCKS, use.names = FALSE))
  micro_c <- grep("^micro_", names(df), value = TRUE)
  all_c <- intersect(unique(c(base_c, micro_c)), names(df))
  if ("plant_height_cm" %in% all_c && "plant_height_mm" %in% all_c) all_c <- setdiff(all_c, "plant_height_mm")
  is_cal <- .rec_bool(df, "is_calibrated_mm", nrow(df))
  mm_c <- grep("_(mm|cm)$", all_c, value = TRUE)
  dup_a <- .rec_dup_keys(df)[idx_anc]
  cat_a <- .rec_chr(df, c("catalogNumber"), nrow(df))[idx_anc]
  gkey_a <- ifelse(nzchar(dup_a), dup_a, cat_a)
  n0 <- max(1L, length(idx_par)); n_g1 <- max(1L, length(unique(gkey_a)))
  max_p <- if (is_low_n) 2L else max(3L, min(8L, floor(n_g1 / 2L)))
  min_d <- if (is_low_n) 0.80 else 0.40
  eff_v <- numeric(0); cov0_v <- numeric(0)
  for (cl in all_c) {
    v_all <- suppressWarnings(as.numeric(df[[cl]]))
    if (cl %in% mm_c) v_all[!is_cal] <- NA_real_
    v0 <- v_all[idx_par]; v0 <- v0[is.finite(v0)]
    g1 <- .rec_collapse_by_gathering(v_all[idx_anc], gkey_a)
    min_g1 <- if (n_g1 == 1L) 1L else max(2L, ceiling(0.50 * n_g1))
    if (length(v0) < max(4L, ceiling(0.35 * n0)) || length(g1) < min_g1) next
    sc0 <- max(1.4826 * stats::mad(v0, constant = 1.0), stats::sd(v0), 0.0, na.rm = TRUE)
    if (!is.finite(sc0) || sc0 <= 1e-6) next
    d_rob <- abs(stats::median(g1) - stats::median(v0)) / sc0
    if (is.finite(d_rob)) { eff_v[cl] <- d_rob; cov0_v[cl] <- length(v0) / n0 }
  }
  if (length(eff_v) == 0L) return(character(0))
  # For low-N anchors, prefer broadly measured foliar morphology (>=50% parent coverage) before photometry
  if (is_low_n) {
    broad <- names(eff_v)[cov0_v >= 0.50]
    use_e <- if (length(broad) >= 2L) eff_v[broad] else eff_v
    fol_nm <- intersect(c(.REC_MORPHO_BLOCKS$Basal_Outline_Topology, .REC_MORPHO_BLOCKS$Vegetative_Habit), names(use_e))
    ord_b <- sort(use_e, decreasing = TRUE)
    pick_l <- if (length(fol_nm) >= 1L) unique(c(names(sort(use_e[fol_nm], decreasing = TRUE))[1L], names(ord_b))) else names(ord_b)
    return(pick_l[seq_len(min(length(pick_l), 2L))])
  }
  ord <- sort(eff_v, decreasing = TRUE)
  # Round-robin across organ blocks: take #1 best trait per block (ranked by effect size) before any #2 trait
  blk_top1 <- numeric(0); blk_top2 <- numeric(0)
  for (blk_cols in .REC_MORPHO_BLOCKS) {
    bc <- intersect(blk_cols, names(eff_v))
    if (length(bc) == 0L) next
    bs <- sort(eff_v[bc], decreasing = TRUE); bs <- bs[bs >= min_d]
    if (length(bs) >= 1L) blk_top1[names(bs)[1L]] <- bs[1L]
    if (length(bs) >= 2L) blk_top2[names(bs)[2L]] <- bs[2L]
  }
  chosen <- unique(c(names(sort(blk_top1, decreasing = TRUE)), names(sort(blk_top2, decreasing = TRUE))))
  pick <- unique(c(chosen, setdiff(names(ord[ord >= min_d]), chosen)))
  if (length(pick) < 2L) pick <- names(ord)
  pick[seq_len(min(length(pick), max_p))]
}

.rec_build_X <- function(df, cols) {
  is_cal <- .rec_bool(df, "is_calibrated_mm", nrow(df))
  mm_c <- grep("_(mm|cm)$", cols, value = TRUE)
  X <- matrix(NA_real_, nrow = nrow(df), ncol = length(cols), dimnames = list(NULL, cols))
  for (j in seq_along(cols)) {
    v <- suppressWarnings(as.numeric(df[[cols[j]]]))
    if (cols[j] %in% mm_c) v[!is_cal] <- NA_real_
    X[, j] <- v
  }
  X
}

.rec_std_X <- function(X, meds, sds) {
  Z <- X
  for (j in seq_len(ncol(Z))) {
    bad <- !is.finite(Z[, j])
    if (any(bad)) Z[bad, j] <- meds[j]
    Z[, j] <- (Z[, j] - meds[j]) / sds[j]
  }
  Z
}

.rec_fit_shrinkage_cda <- function(X_tr, y_tr, X_pool_ref = NULL, sp_pool_ref = NULL, rival_X_list = list()) {
  p <- ncol(X_tr); meds <- numeric(p); sds <- numeric(p)
  for (j in seq_len(p)) {
    vj <- X_tr[, j]; ok <- is.finite(vj)
    meds[j] <- if (any(ok)) stats::median(vj[ok]) else 0.0
    sj <- if (sum(ok) >= 2L) stats::sd(vj[ok]) else 1.0
    sds[j] <- if (is.finite(sj) && sj > 1e-6) sj else 1.0
  }
  Z <- .rec_std_X(X_tr, meds, sds)
  i0 <- which(y_tr == 0L); i1 <- which(y_tr == 1L)
  n0 <- length(i0); n1 <- length(i1)
  Z0 <- Z[i0, , drop = FALSE]; Z1 <- Z[i1, , drop = FALSE]
  m1 <- colMeans(Z1)
  m0_med <- apply(Z0, 2L, stats::median)
  sc0 <- pmax(apply(Z0, 2L, function(v) 1.4826 * stats::mad(v, constant = 1.0)), 0.15)
  d0_rob <- rowMeans((sweep(Z0, 2L, m0_med, "-") / rep(sc0, each = n0))^2)
  d1_rob <- rowMeans((sweep(Z0, 2L, m1, "-") / rep(sc0, each = n0))^2)
  u0 <- pmin(1.0, sqrt(pmax(0.0, d0_rob)) / 3.5)
  w0 <- ifelse(d1_rob < d0_rob, 0.0, (1.0 - u0^2)^2)
  if (sum(w0 > 0.05) < max(3L, p + 1L)) w0 <- ifelse(d1_rob < d0_rob, 0.01, 1.0 / (1.0 + d0_rob^2))
  if (sum(w0) <= 1e-6) w0 <- rep(1.0, n0)
  w0 <- w0 / sum(w0)
  m0 <- as.numeric(crossprod(w0, Z0))
  Z0c <- sweep(Z0, 2L, m0, "-")
  S0 <- if (n0 >= 2L) crossprod(Z0c * sqrt(w0)) / max(0.25, 1.0 - sum(w0^2)) else diag(1.0, p)
  S1 <- if (n1 >= 2L) stats::cov(Z1) else S0
  if (n1 < 8L && !is.null(X_pool_ref) && nrow(X_pool_ref) >= 10L) {
    Zr <- .rec_std_X(X_pool_ref, meds, sds)
    S_ref <- S0
    if (!is.null(sp_pool_ref) && length(sp_pool_ref) == nrow(Zr)) {
      sp_u <- unique(sp_pool_ref[nzchar(sp_pool_ref)])
      zc_list <- list()
      for (sg in sp_u) {
        gi <- which(sp_pool_ref == sg)
        if (length(gi) >= 4L) {
          Zg <- Zr[gi, , drop = FALSE]
          mg <- apply(Zg, 2L, stats::median)
          scg <- pmax(apply(Zg, 2L, function(v) 1.4826 * stats::mad(v, constant = 1.0)), 0.15)
          in_core <- rowMeans((sweep(Zg, 2L, mg, "-") / rep(scg, each = nrow(Zg)))^2) <= 9.0
          if (sum(in_core) >= 4L) {
            Zgc <- Zg[in_core, , drop = FALSE]
            zc_list[[length(zc_list) + 1L]] <- sweep(Zgc, 2L, colMeans(Zgc), "-")
          }
        }
      }
      if (length(zc_list) >= 1L) {
        Zc_all <- do.call(rbind, zc_list)
        denom <- max(1.0, as.numeric(nrow(Zc_all) - length(zc_list)))
        S_ref <- crossprod(Zc_all) / denom
      }
    }
    w_a <- max(0.0, min(0.65, (n1 - 1.0) / 8.0))
    Sp <- (1.0 - w_a) * (0.80 * S0 + 0.20 * S_ref) + w_a * S1
  } else {
    Sp <- 0.5 * (S0 + S1)
  }
  Sp[!is.finite(Sp)] <- 0.0
  lam <- min(0.70, max(0.15, as.numeric(p) / max(4.0, as.numeric(n0 + n1 - 2L))))
  d_sp <- diag(Sp); d_sp[!is.finite(d_sp) | d_sp < 1e-5] <- 1.0
  Sigma <- (1.0 - lam) * Sp + lam * diag(d_sp, nrow = p)
  Sigma_inv <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))

  rival_means <- list()
  for (rn in names(rival_X_list)) {
    Xr <- rival_X_list[[rn]]
    if (is.matrix(Xr) && nrow(Xr) >= 3L && ncol(Xr) == p) {
      rival_means[[rn]] <- colMeans(.rec_std_X(Xr, meds, sds))
    }
  }
  pi1 <- max(0.30, min(0.40, (as.numeric(n1) + 1.0) / (as.numeric(n0 + n1) + 2.0)))
  list(
    meds = meds, sds = sds, m0 = m0, m1 = m1, rival_means = rival_means,
    Sigma_inv = Sigma_inv, pi1 = pi1, p = p, n0 = n0, n1 = n1
  )
}

.rec_pred_shrinkage_cda <- function(mdl, X_te) {
  Z <- .rec_std_X(X_te, mdl$meds, mdl$sds)
  d0 <- sweep(Z, 2L, mdl$m0, "-"); d1 <- sweep(Z, 2L, mdl$m1, "-")
  d2_0 <- pmax(0.0, rowSums((d0 %*% mdl$Sigma_inv) * d0))
  d2_1 <- pmax(0.0, rowSums((d1 %*% mdl$Sigma_inv) * d1))
  d2_riv <- d2_0
  riv_nm <- rep("Parent_sensu_stricto", nrow(Z))
  if (length(mdl$rival_means) > 0L) {
    for (rn in names(mdl$rival_means)) {
      dr <- sweep(Z, 2L, mdl$rival_means[[rn]], "-")
      d2_r <- pmax(0.0, rowSums((dr %*% mdl$Sigma_inv) * dr))
      beat <- is.finite(d2_r) & (d2_r < d2_riv)
      if (any(beat)) { d2_riv[beat] <- d2_r[beat]; riv_nm[beat] <- rn }
    }
  }
  log_lr <- pmax(-25.0, pmin(25.0, 0.5 * (d2_riv - d2_1)))
  log_prior <- log(mdl$pi1 / max(1e-6, 1.0 - mdl$pi1))
  logit_v <- pmax(-25.0, pmin(25.0, log_lr + log_prior))
  prob1 <- 1.0 / (1.0 + exp(-logit_v))
  bf10 <- pmin(9999.0, exp(log_lr))
  list(prob = prob1, bf = bf10, score = logit_v, d2_parent = d2_0, d2_best_rival = d2_riv, best_rival = riv_nm, d2_target = d2_1)
}

.rec_deme_blocks <- function(df, idx) {
  lat <- .rec_num(df, c("decimalLatitude", "latitude"), nrow(df))[idx]
  lon <- .rec_num(df, c("decimalLongitude", "longitude"), nrow(df))[idx]
  exs <- .rec_chr(df, c("exsiccatae_key", "catalogNumber"), nrow(df))[idx]
  ok <- is.finite(lat) & is.finite(lon)
  blk <- paste0("EXS_", exs)
  if (any(ok)) blk[ok] <- sprintf("G_%d_%d", round(lat[ok] / 0.14), round(lon[ok] / 0.14))
  blk
}

.rec_dup_keys <- function(df) {
  n <- nrow(df)
  cat_v <- tolower(.rec_chr(df, c("catalogNumber"), n))
  exs <- tolower(.rec_chr(df, c("exsiccatae_key"), n))
  exs[exs == cat_v | !nzchar(exs)] <- ""
  rb <- gsub("[^a-z]+", "", tolower(.rec_chr(df, c("recordedBy"), n)))
  rn <- gsub("[^a-z0-9]+", "", tolower(.rec_chr(df, c("recordNumber"), n)))
  rb[rb %in% c("scoll", "unknown", "anonymous", "na")] <- ""
  rn[rn %in% c("sn", "none", "unknown", "na")] <- ""
  cr <- ifelse(nzchar(rb) & nzchar(rn), paste0("cr:", rb, ":", rn), "")
  ifelse(nzchar(exs), paste0("exs:", exs), cr)
}

.rec_is_protected_type <- function(df) {
  n <- nrow(df)
  is_t <- .rec_bool(df, "is_type_specimen", n)
  ts <- tolower(.rec_chr(df, c("type_status"), n))
  is_t <- is_t | grepl("holotype|isotype|lectotype|neotype|syntype|epitype|type", ts)
  tier <- .rec_chr(df, c("determiner_tier"), n)
  is_t <- is_t | (tier == "Tier_0_Type")
  st <- .rec_chr(df, c("concept_synonymy_status"), n)
  is_t & !(st %in% c("Putative_Novel_Query", "Novel_Query"))
}

score_stage6b_postverdict_determinations_r <- function(
  df, pu_part, idx_tr, y_tr, oof_d2, pr_all, oof_prob,
  focal_taxon, target_name, verdict, concept_row, n_feats = 4L
) {
  n <- nrow(df)
  cat_v <- .rec_chr(df, c("catalogNumber"), n)
  pid_v <- if ("plant_individual_id" %in% names(df)) suppressWarnings(as.integer(df$plant_individual_id)) else rep(0L, n)
  pid_v[is.na(pid_v)] <- 0L
  prot_t <- .rec_is_protected_type(df)
  excl_cats <- unique(c(cat_v[pu_part$idx_cand], pu_part$hom_type_cats, pu_part$post_pub_aut_cats))
  cand_pool <- which(!(cat_v %in% excl_cats) & !prot_t)
  if (length(cand_pool) == 0L) return(data.frame())

  prob_eff <- as.numeric(pr_all$prob_cand); d2_eff <- as.numeric(pr_all$d2_cand)
  if (!is.null(oof_prob) && length(oof_prob) == length(idx_tr)) {
    ok_oof <- is.finite(oof_prob); prob_eff[idx_tr[ok_oof]] <- oof_prob[ok_oof]
  }
  if (!is.null(oof_d2) && length(oof_d2) == length(idx_tr)) {
    ok_d2 <- is.finite(oof_d2); d2_eff[idx_tr[ok_d2]] <- oof_d2[ok_d2]
  }
  chi85 <- stats::qchisq(0.85, df = max(2L, as.integer(n_feats)))
  q_oof <- stats::quantile(oof_d2[y_tr == 1L & is.finite(oof_d2)], probs = 0.85, na.rm = TRUE, names = FALSE)
  q_core <- if (is.finite(q_oof)) min(q_oof, chi85) else chi85
  p_c <- prob_eff[cand_pool]; d2_c <- d2_eff[cand_pool]
  sp_gate <- compute_scale_free_spatial_eco_gate_r(
    df, pu_part$idx_cand, cand_pool,
    proto_regs = .rec_parse_set(if ("protologue_ecoregions" %in% names(concept_row)) concept_row$protologue_ecoregions[1L] else ""),
    morph_hit_mask = is.finite(p_c) & (p_c >= 0.80)
  )
  bf_c <- if ("d2_ss" %in% names(pr_all) && length(pr_all$d2_ss) == n) {
    d2_s_c <- as.numeric(pr_all$d2_ss)[cand_pool]
    pmin(9999.0, exp(pmax(-25.0, pmin(25.0, 0.5 * (d2_s_c - d2_c)))))
  } else {
    pmin(9999.0, p_c / pmax(1e-6, 1.0 - p_c))
  }
  in_geo_hi <- (sp_gate$spatial_status == "Within_Scale_Free_Envelope") & isTRUE_vec(sp_gate$eco_strict_ok) & (p_c >= 0.88) & (bf_c >= 20.0)
  in_cty_hi <- (sp_gate$spatial_status == "Ungeoreferenced_Anchor_County") & (p_c >= 0.90) & (bf_c >= 50.0)
  hit_loc <- which(is.finite(p_c) & is.finite(d2_c) & (d2_c <= q_core) & (in_geo_hi | in_cty_hi))
  if (length(hit_loc) == 0L) return(data.frame())
  hit_i <- cand_pool[hit_loc]

  keep_h <- vapply(seq_along(hit_i), function(hi) {
    sibs <- which(cat_v == cat_v[hit_i[hi]] & pid_v != pid_v[hit_i[hi]])
    !(length(sibs) > 0L && any(is.finite(prob_eff[sibs]) & prob_eff[sibs] < 0.50))
  }, logical(1L))
  hit_i <- hit_i[keep_h]; hit_loc <- hit_loc[keep_h]
  if (length(hit_i) == 0L) return(data.frame())

  data.frame(
    catalogNumber = cat_v[hit_i], plant_individual_id = pid_v[hit_i],
    institutionCode = .rec_chr(df, c("institutionCode"), n)[hit_i],
    parent_species = rep(as.character(focal_taxon), length(hit_i)),
    recommended_infraspecific_taxon = rep(as.character(target_name), length(hit_i)),
    taxonomic_verdict = rep(as.character(verdict), length(hit_i)),
    posterior_prob = round(prob_eff[hit_i], 4), bf_target_vs_given = round(bf_c[hit_loc], 3),
    conformal_mahal_d2 = round(d2_eff[hit_i], 3), conformal_threshold_90 = round(q_core, 3),
    spatial_gate_status = sp_gate$spatial_status[hit_loc],
    stateProvince = .rec_chr(df, c("stateProvince"), n)[hit_i],
    county = .rec_chr(df, c("county"), n)[hit_i], stringsAsFactors = FALSE
  )
}

.rec_hidden_congener_veto_r <- function(df, idx_anc, idx_par, cand_pool, rival_sp_idx_list) {
  out <- rep(FALSE, length(cand_pool))
  if (length(cand_pool) == 0L || length(rival_sp_idx_list) == 0L || length(idx_anc) == 0L || length(idx_par) < 4L) return(out)
  cols <- intersect(c("PC1", "PC2", "PC3", "PC4", "PC5", "aspect_ratio", "solidity", "basal_cordate_index", "blade_length_mm", "blade_width_mm", "petiole_to_blade_ratio", "plant_height_cm", "stolon_bridge_score"), names(df))
  if (length(cols) < 2L) return(out)
  M <- sapply(cols, function(cl) suppressWarnings(as.numeric(df[[cl]])))
  if (is.null(dim(M))) M <- matrix(M, nrow = nrow(df), dimnames = list(NULL, cols))
  med_p <- apply(M[idx_par, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  sc_p <- apply(M[idx_par, , drop = FALSE], 2L, function(v) { vf <- v[is.finite(v)]; if (length(vf) < 3L) NA_real_ else max(1.4826 * stats::mad(vf, constant = 1.0), stats::sd(vf), 1e-4) })
  ok_c <- which(is.finite(med_p) & is.finite(sc_p) & sc_p > 1e-6)
  if (length(ok_c) < 2L) return(out)
  Z <- sweep(sweep(M[, ok_c, drop = FALSE], 2L, med_p[ok_c], "-"), 2L, sc_p[ok_c], "/")
  mu_a <- apply(Z[idx_anc, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  mu_r_list <- lapply(rival_sp_idx_list, function(rix) apply(Z[rix, , drop = FALSE], 2L, stats::median, na.rm = TRUE))
  for (k in seq_along(cand_pool)) {
    zv <- Z[cand_pool[k], ]; ok_a <- is.finite(zv) & is.finite(mu_a); if (sum(ok_a) < 2L) next
    da <- mean((zv[ok_a] - mu_a[ok_a])^2); dp <- mean(zv[ok_a]^2)
    for (mr in mu_r_list) {
      ok_r <- ok_a & is.finite(mr)
      if (sum(ok_r) >= 2L && mean((zv[ok_r] - mr[ok_r])^2) < 0.70 * min(da, dp)) { out[k] <- TRUE; break }
    }
  }
  out
}
