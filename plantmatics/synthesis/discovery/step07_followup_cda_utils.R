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
    "blade_cie_l_q85_sheet_delta", "vest_white_wool_frac", "vest_wool_whiteness_idx",
    "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta", "vest_gabor_fine"
  ),
  Vegetative_Habit = c("stolon_bridge_score", "root_spread_ar", "plant_height_cm", "petiole_length_mm", "plant_height_mm"),
  Capitulum_Corymb = c("log1p_capitulum_count", "corymb_flatness_ratio", "involucre_height_mm", "phyllary_tip_melanism_l", "corymb_span_mm"),
  Cauline_Ontogeny = c("dissection_index", "auriculate_clasping_score", "heteroblasty_ect_distance", "ontogeny_solidity_slope", "ontogeny_ar_slope")
)

isTRUE_vec <- function(x) { !is.na(x) & as.logical(x) }

.rec_select_features <- function(df, idx_par, idx_anc, is_low_n = FALSE) {
  base_c <- unique(unlist(.REC_MORPHO_BLOCKS, use.names = FALSE))
  micro_c <- grep("^micro_", names(df), value = TRUE)
  all_c <- intersect(unique(c(base_c, micro_c)), names(df))
  if ("plant_height_cm" %in% all_c && "plant_height_mm" %in% all_c) all_c <- setdiff(all_c, "plant_height_mm")
  is_cal <- .rec_bool(df, "is_calibrated_mm", nrow(df))
  mm_c <- grep("_(mm|cm)$", all_c, value = TRUE)
  n0 <- max(1L, length(idx_par)); n1 <- max(1L, length(idx_anc))
  max_p <- if (is_low_n) 2L else max(2L, min(8L, floor(n1 / 3L)))
  min_d <- if (is_low_n) 0.80 else 0.40
  eff_v <- numeric(0)
  for (cl in all_c) {
    v_all <- suppressWarnings(as.numeric(df[[cl]]))
    if (cl %in% mm_c) v_all[!is_cal] <- NA_real_
    v0 <- v_all[idx_par]; v0 <- v0[is.finite(v0)]
    v1 <- v_all[idx_anc]; v1 <- v1[is.finite(v1)]
    min_v1 <- if (n1 == 1L) 1L else max(2L, ceiling(0.50 * n1))
    if (length(v0) < max(4L, ceiling(0.35 * n0)) || length(v1) < min_v1) next
    sc0 <- max(1.4826 * stats::mad(v0, constant = 1.0), stats::sd(v0), 0.0, na.rm = TRUE)
    if (!is.finite(sc0) || sc0 <= 1e-6) next
    d_rob <- abs(stats::median(v1) - stats::median(v0)) / sc0
    if (is.finite(d_rob)) eff_v[cl] <- d_rob
  }
  if (length(eff_v) == 0L) return(character(0))
  ord <- sort(eff_v, decreasing = TRUE)
  if (is_low_n) return(names(ord)[seq_len(min(length(ord), 2L))])
  chosen <- character(0)
  for (blk_cols in .REC_MORPHO_BLOCKS) {
    bc <- intersect(blk_cols, names(eff_v))
    if (length(bc) == 0L) next
    bs <- sort(eff_v[bc], decreasing = TRUE)
    bs <- bs[bs >= min_d]
    if (length(bs) > 0L) chosen <- unique(c(chosen, names(bs)[seq_len(min(length(bs), 2L))]))
  }
  rem <- setdiff(names(ord[ord >= min_d]), chosen)
  pick <- unique(c(chosen, rem))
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
