if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_adaptive_anchors.R
# Adaptive reference anchor selection and out-of-fold confident learning pruning
# ==============================================================================

select_adaptive_reference_anchors <- function(
  df,
  feature_matrix = NULL,
  taxon_col = "species_standardized",
  min_anchors_per_taxon = 5L,
  min_gold_pure = 15L,
  mahal_q_gold_silver = 0.95,
  mahal_q_bronze_promo = 0.80
) {
  if (is.null(df) || nrow(df) == 0L) {
    return(list(
      active_mask = logical(0),
      clustering_active_mask = logical(0),
      is_type_anchor = logical(0),
      is_gold_anchor = logical(0),
      is_silver_anchor = logical(0),
      is_promoted_bronze = logical(0),
      is_confident_label_noise = logical(0),
      anchor_tier_source = character(0),
      anchor_student_t_weight = numeric(0)
    ))
  }

  n <- nrow(df)
  min_anc <- max(1L, as.integer(min_anchors_per_taxon))
  min_gold_p <- max(min_anc, as.integer(min_gold_pure))
  type_info <- .identify_type_specimen_vec(df)
  type_rank <- type_info$type_rank
  det_tier <- .standardize_determiner_tier_vec(df)
  taxa_vec <- .resolve_authority_taxon_vec(df, taxon_col = taxon_col)
  is_t1_pure <- .identify_tier1_pure_mask(df)
  if (sum(is_t1_pure) == 0L) is_t1_pure <- rep(TRUE, n)

  feat_prep <- .prepare_anchor_feature_matrix(df, feature_matrix = feature_matrix, max_p = NULL, group_vec = taxa_vec)
  X_use <- if (!is.null(feat_prep)) feat_prep$X else NULL
  has_feat <- if (!is.null(feat_prep)) feat_prep$has_feat else rep(TRUE, n)
  valid_pool <- is_t1_pure & has_feat

  extralimital_raw <- is_extralimital_or_conflicted_non_type(df)
  if (exists("detect_species_adaptive_spatial_outliers", mode = "function")) {
    so_res <- tryCatch(detect_species_adaptive_spatial_outliers(df, taxon_col = taxon_col, is_type_vec = (type_rank >= 1L)), error = function(e) NULL)
    if (!is.null(so_res) && length(so_res$spatial_outlier_anchor_quarantine) == n) {
      extralimital_raw <- extralimital_raw | as.logical(so_res$spatial_outlier_anchor_quarantine)
    }
  }
  extralimital_mask <- rep(FALSE, n)
  if (any(extralimital_raw)) {
    for (tx_chk in unique(taxa_vec[!is.na(taxa_vec) & nzchar(taxa_vec)])) {
      if (sum(valid_pool & (taxa_vec == tx_chk) & !extralimital_raw) >= 2L) {
        extralimital_mask[(taxa_vec == tx_chk) & extralimital_raw] <- TRUE
      }
    }
  }
  is_open_hyb_non_type <- .identify_open_or_hybrid_concept_mask(df) & !(type_rank >= 1L)
  .anc_cache_key <- NULL
  if (n >= 12L && requireNamespace("digest", quietly = TRUE)) {
    if (!exists(".step04_anchor_cache_env", envir = .GlobalEnv, inherits = FALSE)) {
      assign(".step04_anchor_cache_env", new.env(parent = emptyenv()), envir = .GlobalEnv)
    }
    .anc_ce <- get(".step04_anchor_cache_env", envir = .GlobalEnv, inherits = FALSE)
    .anc_cache_key <- tryCatch(digest::digest(list(
      n, taxa_vec, det_tier, type_rank, is_t1_pure, X_use, extralimital_mask, is_open_hyb_non_type,
      min_anc, min_gold_p, mahal_q_gold_silver, mahal_q_bronze_promo,
      df[["concept_synonymy_status"]], df[["reassigned_from_taxon"]], df[["triage_status"]]
    ), algo = "xxhash64"), error = function(e) NULL)
    if (!is.null(.anc_cache_key) && exists(.anc_cache_key, envir = .anc_ce, inherits = FALSE)) {
      return(get(.anc_cache_key, envir = .anc_ce, inherits = FALSE))
    }
  }
  is_het_syn_non_type <- .is_heterotypic_synonym_mask(df) & !(type_rank >= 1L)
  is_reass_passive <- .is_reassigned_passive_mask(df) & !(type_rank >= 1L)
  anchor_pool <- valid_pool & !extralimital_mask & !is_open_hyb_non_type & !is_reass_passive

  is_type_valid <- (type_rank >= 1L) & valid_pool
  is_nb_type_valid <- as.logical(type_info$is_name_bearing_type) & valid_pool
  is_nb_type_valid[is.na(is_nb_type_valid)] <- FALSE
  is_gold <- (((det_tier == "Tier_1_Gold") & anchor_pool) | (type_rank >= 1L & valid_pool))
  is_silver <- (det_tier %in% c("Tier_2_Silver", "Tier_1b_Author_Hypothesis")) & !is_gold & anchor_pool
  is_gs <- is_gold | is_silver
  is_promoted_bronze <- rep(FALSE, n)

  S_pool <- if (!is.null(X_use) && sum(valid_pool) >= 4L) {
    .estimate_pooled_within_cov(X_use, taxa_vec, det_tier, valid_pool, df = df)
  } else {
    NULL
  }
  S_pool_inv <- if (!is.null(S_pool)) {
    tryCatch(solve(S_pool), error = function(e) diag(1.0 / pmax(diag(S_pool), 1e-6), ncol(S_pool)))
  } else {
    NULL
  }

  q25_v <- if ("q25_solidity" %in% names(df)) suppressWarnings(as.numeric(df$q25_solidity)) else rep(NA_real_, n)
  sol_v <- if ("solidity" %in% names(df)) suppressWarnings(as.numeric(df$solidity)) else rep(NA_real_, n)
  dlf_v <- if ("dissected_leaf_fraction" %in% names(df)) suppressWarnings(as.numeric(df$dissected_leaf_fraction)) else rep(NA_real_, n)
  dis_b <- if ("is_dissected" %in% names(df)) (!is.na(df$is_dissected) & as.logical(df$is_dissected)) else rep(FALSE, n)
  eff_sol <- ifelse(is.finite(q25_v), q25_v, sol_v)
  is_dis_mode <- (is.finite(eff_sol) & eff_sol < 0.72) | (is.finite(dlf_v) & dlf_v >= 0.50) | (!is.finite(eff_sol) & dis_b)
  lqw_col <- if ("leaf_quality_weight" %in% names(df)) suppressWarnings(as.numeric(df$leaf_quality_weight)) else NULL

  unique_taxa <- unique(taxa_vec[valid_pool])
  par_taxa <- length(unique_taxa) >= 2L && n >= 80L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")
  eval_one_taxon <- function(tx) {
    .eval_taxon_anchor_pruning_and_promo(
      tx = tx, df = df, X_use = X_use, S_pool = S_pool, S_pool_inv = S_pool_inv,
      type_info = type_info, is_gs = is_gs, taxa_vec = taxa_vec,
      is_type_valid = is_type_valid, is_nb_type_valid = is_nb_type_valid,
      is_het_syn_non_type = is_het_syn_non_type, is_gold = is_gold,
      is_silver = is_silver, is_dis_mode = is_dis_mode, eff_sol = eff_sol,
      par_taxa = par_taxa, mahal_q_gold_silver = mahal_q_gold_silver,
      mahal_q_bronze_promo = mahal_q_bronze_promo, min_anc = min_anc,
      min_gold_pure = min_gold_p,
      anchor_pool = anchor_pool, det_tier = det_tier, lqw_col = lqw_col
    )
  }

  tx_results <- if (isTRUE(par_taxa)) {
    plantmatics_par_lapply(unique_taxa, eval_one_taxon, mc.cores = resolve_plantmatics_workers(64L, length(unique_taxa)), mc.preschedule = FALSE)
  } else {
    lapply(unique_taxa, eval_one_taxon)
  }
  all_pruned <- unlist(lapply(tx_results, `[[`, "pruned"), use.names = FALSE)
  all_pruned_het_type <- unlist(lapply(tx_results, `[[`, "pruned_het_type"), use.names = FALSE)
  all_het_non_ss <- unlist(lapply(tx_results, `[[`, "het_non_ss"), use.names = FALSE)
  all_promo <- unlist(lapply(tx_results, `[[`, "promo"), use.names = FALSE)
  all_silver_passive <- unlist(lapply(tx_results, `[[`, "silver_passive"), use.names = FALSE)
  anchor_st_w <- rep(1.0, n)
  for (tr_i in tx_results) {
    if (!is.null(tr_i$idx_gs) && length(tr_i$idx_gs) > 0L && length(tr_i$st_weights) == length(tr_i$idx_gs)) {
      anchor_st_w[tr_i$idx_gs] <- pmax(0.05, pmin(1.0, as.numeric(tr_i$st_weights)))
    }
  }
  if (length(all_silver_passive) > 0L) {
    is_gs[all_silver_passive] <- FALSE
    is_silver[all_silver_passive] <- FALSE
  }
  passive_het_type_mask <- rep(FALSE, n)
  if (length(all_pruned_het_type) > 0L || length(all_het_non_ss) > 0L) {
    het_all_dem <- unique(c(all_pruned_het_type, all_het_non_ss))
    passive_het_type_mask[het_all_dem] <- TRUE
    all_pruned <- unique(c(all_pruned, het_all_dem))
  }
  if (length(all_pruned) > 0L) {
    all_pruned <- setdiff(all_pruned, setdiff(which(is_nb_type_valid), which(passive_het_type_mask)))
    if (length(all_pruned) > 0L) {
      is_gs[all_pruned] <- FALSE
      is_gold[all_pruned] <- FALSE
      is_silver[all_pruned] <- FALSE
    }
  }
  if (length(all_promo) > 0L) {
    is_promoted_bronze[all_promo] <- TRUE
  }

  active_mask <- is_gs | is_promoted_bronze

  # Step 3: Confident Learning Out-of-Fold Anchor Pruning (Northcutt et al. 2021)
  is_confident_label_noise <- rep(FALSE, n)
  bad_cl_tx <- c("", "Unknown", "Unassigned_Packera", "NA")
  cl_act_idx <- which(active_mask & !is.na(taxa_vec) & !(taxa_vec %in% bad_cl_tx))
  taxa_levels <- sort(unique(taxa_vec[cl_act_idx]))
  if (length(taxa_levels) >= 2L && !is.null(X_use) && ncol(X_use) >= 1L) {
    K_cl <- length(taxa_levels)
    p_cl <- min(ncol(X_use), max(1L, floor(length(cl_act_idx) / 3L)), 10L)
    X_cl <- X_use[, seq_len(p_cl), drop = FALSE]
    idx_by_tx <- lapply(taxa_levels, function(tx_k) which(active_mask & (taxa_vec == tx_k)))
    names(idx_by_tx) <- taxa_levels
    if (sum(vapply(idx_by_tx, length, integer(1L)) >= 2L) >= 2L) {
      S_cl <- if (!is.null(S_pool)) {
        S_pool[seq_len(p_cl), seq_len(p_cl), drop = FALSE]
      } else {
        stats::cov(X_cl[cl_act_idx, , drop = FALSE]) + diag(1e-4, nrow = p_cl, ncol = p_cl)
      }
      S_cl <- 0.75 * S_cl + 0.25 * diag(pmax(diag(S_cl), 1e-4), nrow = p_cl, ncol = p_cl)
      S_cl_inv <- tryCatch(solve(S_cl), error = function(e) diag(1.0 / pmax(diag(S_cl), 1e-4), nrow = p_cl, ncol = p_cl))
      y_cl_idx <- match(taxa_vec[cl_act_idx], taxa_levels)
      prep_tx_cl <- function(k) {
        ik <- idx_by_tx[[k]]
        if (length(ik) == 0L) return(list(mu = numeric(p_cl), pos = integer(0), d2_self = numeric(0)))
        gold_ik_strict <- ik[is_gold[ik] & !is_het_syn_non_type[ik]]
        gold_ik <- if (length(gold_ik_strict) >= 3L) gold_ik_strict else ik[is_gold[ik]]
        ref_ik <- if (length(gold_ik) >= 3L) gold_ik else ik
        mk_ref <- length(ref_ik)
        can_sub <- (mk_ref >= 4L) || identical(ref_ik, ik)
        if (mk_ref >= 5L && mk_ref <= 600L) {
          X_rk <- X_cl[ref_ik, , drop = FALSE]
          G_k <- X_rk %*% S_cl_inv %*% t(X_rk); dg_k <- diag(G_k)
          d2_k <- pmax(outer(dg_k, dg_k, "+") - 2.0 * G_k, 0.0)
          D_k <- matrix(sqrt(d2_k), nrow = mk_ref, ncol = mk_ref); rd_k <- rowSums(D_k, na.rm = TRUE)
          kc0 <- max(2L, ceiling(0.60 * mk_ref))
          mu_k <- as.numeric(colMeans(X_rk[order(rd_k)[seq_len(min(mk_ref, kc0))], , drop = FALSE]))
        } else {
          X_rk <- NULL; D_k <- NULL; rd_k <- NULL
          mu_k <- .compute_robust_taxon_medoid(X_cl[ref_ik, , drop = FALSE], S_inv = S_cl_inv)
        }
        pos_k <- which(y_cl_idx == k)
        if (length(pos_k) == 0L) return(list(mu = mu_k, pos = integer(0), d2_self = numeric(0)))
        d2_self <- numeric(length(pos_k))
        for (jj in seq_along(pos_k)) {
          r_i <- cl_act_idx[pos_k[jj]]
          if (length(ik) < 3L || !(r_i %in% ref_ik)) {
            mu_l <- mu_k
          } else if (can_sub && mk_ref >= 6L && mk_ref <= 600L) {
            p_i <- match(r_i, ref_ik); m_l <- mk_ref - 1L
            rd_l <- rd_k[-p_i] - D_k[-p_i, p_i]; kc_l <- max(2L, ceiling(0.60 * m_l))
            mu_l <- as.numeric(colMeans(X_rk[-p_i, , drop = FALSE][order(rd_l)[seq_len(min(m_l, kc_l))], , drop = FALSE]))
          } else {
            ik_loo <- setdiff(ik, r_i)
            gold_ls <- ik_loo[is_gold[ik_loo] & !is_het_syn_non_type[ik_loo]]
            gold_l <- if (length(gold_ls) >= 3L) gold_ls else ik_loo[is_gold[ik_loo]]
            ref_loo <- if (length(gold_l) >= 3L) gold_l else ik_loo
            mu_l <- .compute_robust_taxon_medoid(X_cl[ref_loo, , drop = FALSE], S_inv = S_cl_inv)
          }
          dv <- mu_l - X_cl[r_i, ]
          d2_self[jj] <- sum(as.numeric(dv %*% S_cl_inv) * dv)
        }
        list(mu = mu_k, pos = pos_k, d2_self = d2_self)
      }
      cl_par <- K_cl >= 2L && length(cl_act_idx) >= 80L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")
      cl_tx_res <- if (isTRUE(cl_par)) {
        plantmatics_par_lapply(seq_len(K_cl), prep_tx_cl, mc.cores = resolve_plantmatics_workers(64L, K_cl), mc.preschedule = FALSE)
      } else {
        lapply(seq_len(K_cl), prep_tx_cl)
      }
      mu_cl_mat <- do.call(rbind, lapply(cl_tx_res, `[[`, "mu"))
      rownames(mu_cl_mat) <- taxa_levels
      XC_act <- X_cl[cl_act_idx, , drop = FALSE]
      D2_cl <- matrix(0.0, nrow = length(cl_act_idx), ncol = K_cl)
      for (k in seq_len(K_cl)) {
        dk <- sweep(XC_act, 2L, mu_cl_mat[k, ], "-")
        D2_cl[, k] <- rowSums((dk %*% S_cl_inv) * dk)
        pk_s <- cl_tx_res[[k]]$pos
        if (length(pk_s) > 0L) D2_cl[pk_s, k] <- cl_tx_res[[k]]$d2_self
      }
      LL_cl <- -0.5 * D2_cl / max(1.0, 0.5 * p_cl)
      ll_max <- LL_cl[cbind(seq_len(nrow(LL_cl)), max.col(LL_cl, ties.method = "first"))]
      E_cl <- exp(LL_cl - ll_max)
      P_cl <- E_cl / pmax(rowSums(E_cl, na.rm = TRUE), 1e-12)
      colnames(P_cl) <- taxa_levels
      t_j <- numeric(K_cl)
      for (k in seq_len(K_cl)) {
        m_k <- which(y_cl_idx == k)
        t_j[k] <- if (length(m_k) > 0L) mean(P_cl[m_k, k], na.rm = TRUE) else 0.5
      }
      for (k in seq_len(K_cl)) {
        m_k <- which(y_cl_idx == k)
        if (length(m_k) <= 3L) next
        cand_ii <- integer(0)
        for (ii in m_k) {
          r_i <- cl_act_idx[ii]
          if (is_nb_type_valid[r_i]) next
          p_self <- P_cl[ii, k]
          oth_k <- setdiff(seq_len(K_cl), k)
          best_oth <- oth_k[which.max(P_cl[ii, oth_k])]
          p_oth <- P_cl[ii, best_oth]
          if (is.finite(p_self) && is.finite(p_oth) &&
              (p_self < 0.45 * t_j[k]) && (p_oth >= max(0.55, t_j[best_oth]))) {
            cand_ii <- c(cand_ii, ii)
          }
        }
        if (length(cand_ii) > 0L) {
          max_drop_k <- max(0L, length(m_k) - 3L)
          if (max_drop_k > 0L) {
            ord_drop <- cand_ii[order(P_cl[cand_ii, k], decreasing = FALSE)]
            drop_rows <- cl_act_idx[ord_drop[seq_len(min(length(ord_drop), max_drop_k))]]
            is_confident_label_noise[drop_rows] <- TRUE
          }
        }
      }
      if (any(is_confident_label_noise)) {
        active_mask[is_confident_label_noise] <- FALSE
        is_gold[is_confident_label_noise] <- FALSE
        is_silver[is_confident_label_noise] <- FALSE
        is_promoted_bronze[is_confident_label_noise] <- FALSE
      }
    }
  }

  if (any(extralimital_mask)) {
    active_mask[extralimital_mask] <- FALSE
    is_gold[extralimital_mask] <- FALSE
    is_silver[extralimital_mask] <- FALSE
    is_promoted_bronze[extralimital_mask] <- FALSE
  }
  if (any(is_open_hyb_non_type | is_reass_passive)) {
    drop_pas <- is_open_hyb_non_type | is_reass_passive
    active_mask[drop_pas] <- FALSE; is_gold[drop_pas] <- FALSE; is_silver[drop_pas] <- FALSE; is_promoted_bronze[drop_pas] <- FALSE
  }

  anchor_tier_source <- ifelse(
    is_reass_passive, "Reassigned_Passive",
    ifelse(
      is_confident_label_noise, "Passive_Confident_Noise_Demoted",
      ifelse(
        passive_het_type_mask, "Passive_Heterotypic_Type_Audit",
        ifelse(
          extralimital_mask, "Passive_Extralimital_Audit",
          ifelse(
            is_open_hyb_non_type, "Passive_Open_or_Hybrid_Concept",
            ifelse(
              is_type_valid & active_mask, "Tier_0_Type_Anchor",
              ifelse(
                is_gold, "Tier_1_Gold_Anchor",
                ifelse(
                  is_silver & (det_tier == "Tier_1b_Author_Hypothesis"), "Tier_1b_Author_Hypothesis_Anchor",
                  ifelse(
                    is_silver, "Tier_2_Silver_Anchor",
                    ifelse(is_promoted_bronze, "Tier_3_Bronze_Promoted", "Passive_Projected")
                  )
                )
              )
            )
          )
        )
      )
    )
  )

  clustering_active_mask <- as.logical(active_mask | (passive_het_type_mask & valid_pool & !extralimital_mask & !is_open_hyb_non_type & !is_reass_passive))
  res_out <- list(
    active_mask = as.logical(active_mask),
    clustering_active_mask = clustering_active_mask,
    is_type_anchor = as.logical(is_type_valid & active_mask),
    is_gold_anchor = as.logical(is_gold),
    is_silver_anchor = as.logical(is_silver),
    is_promoted_bronze = as.logical(is_promoted_bronze),
    is_confident_label_noise = as.logical(is_confident_label_noise),
    anchor_tier_source = as.character(anchor_tier_source),
    anchor_student_t_weight = as.numeric(anchor_st_w)
  )
  if (!is.null(.anc_cache_key) && exists(".step04_anchor_cache_env", envir = .GlobalEnv, inherits = FALSE)) {
    .anc_ce <- get(".step04_anchor_cache_env", envir = .GlobalEnv, inherits = FALSE)
    if (length(ls(envir = .anc_ce, all.names = TRUE)) >= 32L) rm(list = ls(envir = .anc_ce, all.names = TRUE), envir = .anc_ce)
    assign(.anc_cache_key, res_out, envir = .anc_ce)
  }
  res_out
}
