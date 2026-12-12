if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_anchor_pool_helpers.R
# Per-taxon Mahalanobis anchor pruning and adaptive Bronze promotion helper
# ==============================================================================

.eval_taxon_anchor_pruning_and_promo <- function(
  tx, df, X_use, S_pool, S_pool_inv, type_info,
  is_gs, taxa_vec, is_type_valid, is_nb_type_valid, is_het_syn_non_type,
  is_gold, is_silver, is_dis_mode, eff_sol, par_taxa,
  mahal_q_gold_silver, mahal_q_bronze_promo, min_anc,
  anchor_pool, det_tier, lqw_col, min_gold_pure = 15L
) {
  pruned_out <- integer(0)
  pruned_het_type_out <- integer(0)
  promo_out <- integer(0)
  idx_gs <- which(is_gs & (taxa_vec == tx))
  idx_gs_clean <- idx_gs
  st_weights_local <- rep(1.0, length(idx_gs))
  gs_type_local <- is_type_valid[idx_gs]
  gs_nb_type_local <- is_nb_type_valid[idx_gs]
  gs_paratype_local <- gs_type_local & !gs_nb_type_local
  gs_bas_local <- .canonicalize_type_basionym_vec(df[idx_gs, , drop = FALSE], rep(tx, length(idx_gs)))
  gs_homo_type_local <- gs_type_local & .is_homotypic_sensu_stricto_basionym(
    gs_bas_local, rep(tx, length(idx_gs)), df = df[idx_gs, , drop = FALSE]
  )
  gs_acc_infra_type_local <- gs_type_local & !gs_homo_type_local & .is_accepted_packera_infraspecific_type(
    gs_bas_local, rep(tx, length(idx_gs)), df = df[idx_gs, , drop = FALSE]
  )
  gs_het_type_local <- gs_type_local & !gs_homo_type_local & !gs_acc_infra_type_local
  # Restrict type-medoid shrinkage strictly to homotypic sensu stricto types so heterotypic types never pull a species' baseline.
  gs_anchor_type_local <- if (any(gs_nb_type_local & gs_homo_type_local)) {
    gs_nb_type_local & gs_homo_type_local
  } else {
    gs_homo_type_local
  }
  gs_het_local <- is_het_syn_non_type[idx_gs]
  gs_gold_local <- is_gold[idx_gs]
  gs_silver_local <- is_silver[idx_gs]
  n_gold_k <- sum(gs_gold_local)
  dis_gold_n <- sum(is_dis_mode[idx_gs[gs_gold_local]], na.rm = TRUE)
  dis_gold_frac <- if (n_gold_k > 0L) (dis_gold_n / n_gold_k) else if (length(idx_gs) > 0L) mean(is_dis_mode[idx_gs], na.rm = TRUE) else 0.0
  if (!is.finite(dis_gold_frac)) dis_gold_frac <- 0.0
  gold_sol_pool <- if (n_gold_k > 0L) eff_sol[idx_gs[gs_gold_local]] else eff_sol[idx_gs]
  dis_Mode_pool <- if (n_gold_k > 0L) is_dis_mode[idx_gs[gs_gold_local]] else is_dis_mode[idx_gs]
  ent_sol_vals <- gold_sol_pool[!dis_Mode_pool & is.finite(gold_sol_pool)]
  dis_sol_vals <- gold_sol_pool[dis_Mode_pool & is.finite(gold_sol_pool)]
  ent_med_sol <- if (length(ent_sol_vals) > 0L) stats::median(ent_sol_vals, na.rm = TRUE) else NA_real_
  dis_med_sol <- if (length(dis_sol_vals) > 0L) stats::median(dis_sol_vals, na.rm = TRUE) else NA_real_
  has_bimodal_dis_cluster <- (dis_gold_n >= 5L) && is.finite(dis_med_sol) &&
    ((dis_med_sol <= 0.65) || (is.finite(ent_med_sol) && ((ent_med_sol - dis_med_sol) >= 0.18)))
  min_dis_gold_frac <- if (has_bimodal_dis_cluster) 0.15 else 0.25
  allow_dis_split <- isTRUE(if (n_gold_k > 0L) (dis_gold_frac >= min_dis_gold_frac) else (dis_gold_frac >= 0.30))
  idx_type_k <- idx_gs[gs_anchor_type_local]
  n_type_k <- length(idx_type_k)
  n_eff_type_k <- if (n_type_k > 0L) .count_effective_type_gatherings(df, idx_type_k) else 0.0
  gamma_k <- if (n_type_k > 0L) .compute_type_shrinkage_gamma(n_eff_type_k, length(idx_gs)) else 0.0

  # Step 1: Within-taxon robust MCD / medoid Mahalanobis pruning of Gold + Silver (chi-sq_0.95, p)
  # Silver pool cap applies when Type+Gold >= 5 (distinct from pure-Gold anchor floor >= 15, min_gold_pure):
  # estimate initial reference scatter on Gold+Type first and screen Silver rows at min(mahal_q_gold_silver, 0.90).
  if (!is.null(X_use) && length(idx_gs) >= 5L) {
    p_use <- min(ncol(X_use), length(idx_gs) - 2L)
    if (p_use >= 1L) {
      X_gs_raw <- X_use[idx_gs, seq_len(p_use), drop = FALSE]
      v_ok <- apply(X_gs_raw, 2, stats::var, na.rm = TRUE) > 1e-10
      if (any(v_ok)) {
        col_sub <- which(v_ok)
        X_gs <- X_gs_raw[, col_sub, drop = FALSE]
        p_eff <- ncol(X_gs)
        df_gs <- df[idx_gs, , drop = FALSE]
        mm_split <- if (exists("split_bimodal_anchor_pools", mode = "function")) {
          split_bimodal_anchor_pools(df_sub = df_gs, X_sub = X_gs, is_dis_sub = is_dis_mode[idx_gs], allow_dis_fallback = allow_dis_split)
        } else list(is_multimodal = FALSE, n_modes = 1L, modes = list(seq_len(nrow(X_gs))))
        modes_list <- if (length(mm_split$modes) >= 1L) mm_split$modes else list(seq_len(nrow(X_gs)))
        n_modes_k <- length(modes_list)

        extreme_type_local <- rep(FALSE, nrow(X_gs))
        if (any(gs_anchor_type_local) && sum(!gs_anchor_type_local) >= 5L) {
          type_pos <- which(gs_anchor_type_local)
          d2_tp_min <- rep(Inf, length(type_pos))
          for (pm0 in modes_list) {
            nt_strict <- pm0[gs_gold_local[pm0] & !gs_type_local[pm0] & !gs_het_local[pm0]]
            nt_m <- if (length(nt_strict) >= 4L) nt_strict else pm0[!gs_anchor_type_local[pm0]]
            if (length(nt_m) < 3L) next
            X_nt <- X_gs[nt_m, , drop = FALSE]
            mu_nt <- .compute_robust_taxon_medoid(X_nt)
            cov_nt <- stats::cov(X_nt); cov_nt[!is.finite(cov_nt)] <- 0.0
            reg_nt <- max(1e-4, 0.05 * max(mean(diag(cov_nt), na.rm = TRUE), 1e-4))
            d2_m0 <- tryCatch(stats::mahalanobis(X_gs[type_pos, , drop = FALSE], center = mu_nt, cov = cov_nt + diag(reg_nt, p_eff)), error = function(e) rep(0.0, length(type_pos)))
            d2_tp_min <- pmin(d2_tp_min, ifelse(is.finite(d2_m0), d2_m0, Inf))
          }
          if (any(is.finite(d2_tp_min))) extreme_type_local[type_pos] <- is.finite(d2_tp_min) & (d2_tp_min > stats::qchisq(0.99, df = p_eff))
        }
        non_ext_type_pos <- which(gs_anchor_type_local & !extreme_type_local)
        if (n_type_k > 0L && length(non_ext_type_pos) == 0L && sum(!gs_anchor_type_local) >= 5L) {
          mu_type_gs <- NULL; gamma_k <- 0.0
        } else if (length(non_ext_type_pos) > 0L) {
          mu_type_gs <- .compute_robust_taxon_medoid(X_gs[non_ext_type_pos, , drop = FALSE])
        } else {
          mu_type_gs <- NULL
        }
        S_sub_pool <- if (!is.null(S_pool)) S_pool[col_sub, col_sub, drop = FALSE] else (stats::cov(X_gs) + diag(1e-4, nrow = p_eff, ncol = p_eff))

        # Evaluate FastMCD + Student-t scatter on each legitimate within-taxon sub-mode (G = 1..3)
        # and measure outlier D^2 relative to the NEAREST legitimate sub-mode so cryptic 15-20% sub-lineages are never purged.
        d2_mode_mat <- matrix(Inf, nrow = nrow(X_gs), ncol = n_modes_k)
        w_mode_mat <- matrix(0.05, nrow = nrow(X_gs), ncol = n_modes_k)
        mode_has_gold <- logical(n_modes_k)
        for (mi in seq_len(n_modes_k)) {
          pos_m <- modes_list[[mi]]
          pos_m_gold_strict <- pos_m[gs_gold_local[pos_m] & !extreme_type_local[pos_m] & !gs_het_local[pos_m] & !gs_het_type_local[pos_m]]
          pos_m_gold <- if (length(pos_m_gold_strict) >= 3L) pos_m_gold_strict else pos_m[gs_gold_local[pos_m] & !extreme_type_local[pos_m]]
          mode_has_gold[mi] <- length(pos_m_gold) >= 3L
          use_gold_m <- length(pos_m_gold) >= min_anc
          pos_m_fit <- if (use_gold_m) pos_m_gold else pos_m[!extreme_type_local[pos_m]]
          if (length(pos_m_fit) < 3L) pos_m_fit <- pos_m
          Xm_fit <- X_gs[pos_m_fit, , drop = FALSE]
          mcd_m <- if (exists(".fit_fast_mcd_cov", mode = "function") && nrow(Xm_fit) >= max(12L, p_eff + 2L)) .fit_fast_mcd_cov(Xm_fit, allow_parallel = !isTRUE(par_taxa)) else NULL
          st_m <- if (exists("fit_student_t_loc_scatter_r", mode = "function") && nrow(Xm_fit) >= max(5L, p_eff + 2L)) fit_student_t_loc_scatter_r(Xm_fit, nu = 5.0) else NULL
          cent_raw_m <- if (mode_has_gold[mi]) {
            if (!is.null(st_m) && use_gold_m) st_m$center else if (!is.null(mcd_m) && use_gold_m) as.numeric(mcd_m$center) else .compute_robust_taxon_medoid(X_gs[pos_m_gold, , drop = FALSE])
          } else if (!is.null(st_m)) st_m$center else if (!is.null(mcd_m)) as.numeric(mcd_m$center) else .compute_robust_taxon_medoid(Xm_fit)
          cent_m <- cent_raw_m
          cov_shift_m <- matrix(0.0, nrow = p_eff, ncol = p_eff)
          sub_types <- pos_m[gs_anchor_type_local[pos_m] & !extreme_type_local[pos_m]]
          if (!is.null(mu_type_gs) && gamma_k > 0.0 && (n_modes_k == 1L || length(sub_types) > 0L)) {
            mu_sub <- if (length(sub_types) > 0L) .compute_robust_taxon_medoid(X_gs[sub_types, , drop = FALSE]) else mu_type_gs
            cent_m <- (1.0 - gamma_k) * cent_raw_m + gamma_k * mu_sub
            d_mu_m <- cent_m - cent_raw_m
            cov_shift_m <- tcrossprod(d_mu_m) + diag(sum(d_mu_m^2) / max(1.0, p_eff), nrow = p_eff, ncol = p_eff)
          }
          cov_m <- (if (!is.null(st_m)) {
            sc_st <- if (!is.null(st_m$scale_mat)) st_m$scale_mat else st_m$cov
            if (!is.null(mcd_m) && !is.null(mcd_m$cov)) 0.65 * sc_st + 0.35 * as.matrix(mcd_m$cov) + diag(1e-5, p_eff) else sc_st + diag(1e-5, p_eff)
          } else if (!is.null(mcd_m) && !is.null(mcd_m$cov)) {
            0.75 * as.matrix(mcd_m$cov) + 0.25 * S_sub_pool + diag(1e-5, p_eff)
          } else if (nrow(Xm_fit) >= (p_eff + 3L)) {
            0.70 * stats::cov(Xm_fit) + 0.30 * S_sub_pool + diag(1e-4, p_eff)
          } else {
            0.50 * stats::cov(Xm_fit) + 0.50 * S_sub_pool + diag(1e-4, p_eff)
          }) + cov_shift_m
          wt_all_m <- if (exists("compute_student_t_anchor_weights_r", mode = "function")) {
            compute_student_t_anchor_weights_r(X_gs, cent_m, cov_m, nu = 5.0, extreme_p = 0.001)
          } else {
            d2_tmp <- tryCatch(stats::mahalanobis(X_gs, center = cent_m, cov = cov_m), error = function(e) rep(0.0, nrow(X_gs)))
            list(d2 = d2_tmp, weights = pmin(1.0, (5.0 + p_eff) / (5.0 + d2_tmp)))
          }
          d2_mode_mat[, mi] <- ifelse(is.finite(wt_all_m$d2), wt_all_m$d2, Inf)
          w_mode_mat[, mi] <- ifelse(is.finite(wt_all_m$weights), wt_all_m$weights, 0.05)
        }
        best_mi <- max.col(-d2_mode_mat, ties.method = "first")
        lin_best <- cbind(seq_len(nrow(X_gs)), best_mi)
        d2_gs <- d2_mode_mat[lin_best]
        st_weights_local <- w_mode_mat[lin_best]
        has_gold_near <- mode_has_gold[best_mi] | (sum(gs_gold_local & !extreme_type_local) >= 3L)
        q_thr_gs <- ifelse(
          gs_silver_local & has_gold_near & !gs_paratype_local,
          as.numeric(p_eff) * stats::qf(0.99, df1 = p_eff, df2 = 5.0),
          as.numeric(p_eff) * stats::qf(0.999, df1 = p_eff, df2 = 5.0)
        )
        drop_gs <- is.finite(d2_gs) & (d2_gs > q_thr_gs)
        if (n_modes_k >= 2L) {
          for (pm_chk in modes_list) {
            if (sum(!drop_gs[pm_chk]) < 2L) drop_gs[pm_chk[order(d2_gs[pm_chk])[seq_len(min(2L, length(pm_chk)))]]] <- FALSE
          }
        }
        # Nomenclatural type pruning immunity: preserve homotypic name-bearing/non-paratype types unconditionally;
        # allow pruning strongly divergent heterotypic types (> chi-sq_0.995) when >= 5 sensu stricto anchors exist.
        is_explicit_paratype_local <- grepl("paratype", type_info$type_status_clean[idx_gs], ignore.case = TRUE)
        is_homo_type_immune <- (gs_homo_type_local | gs_acc_infra_type_local) & !is_explicit_paratype_local
        if (any(is_homo_type_immune)) {
          drop_gs[is_homo_type_immune] <- FALSE
        }
        if (any(gs_het_type_local)) {
          n_ss_core <- sum((gs_gold_local & !gs_het_local & !gs_het_type_local) | gs_homo_type_local)
          het_prune <- gs_het_type_local & (n_ss_core >= 5L) & is.finite(d2_gs) & (d2_gs > stats::qchisq(0.995, df = p_eff))
          drop_gs[gs_het_type_local] <- het_prune[gs_het_type_local]
        }
        if (any(drop_gs) && sum(!drop_gs) >= 3L) {
          pruned_out <- idx_gs[drop_gs]
          pruned_het_type_out <- idx_gs[drop_gs & gs_het_type_local]
          idx_gs_clean <- idx_gs[!drop_gs]
        }
      }
    }
  }

  # Step 2: Regional Silver Retention when N_Gold_clean >= min_gold_pure & Fallback Promotion
  # Retain Tier_2_Silver / Tier_1b_Author_Hypothesis vouchers in 50 km cells / states lacking Tier_1_Gold coverage.
  n_gold_clean <- sum(is_gold[idx_gs_clean])
  silver_passive_out <- integer(0)
  if (n_gold_clean >= max(min_anc, as.integer(min_gold_pure)) && any(is_silver[idx_gs_clean])) {
    uncov_reg <- if (exists(".compute_regional_gold_uncovered_mask", mode = "function")) {
      .compute_regional_gold_uncovered_mask(df, idx_gs_clean, is_gold[idx_gs_clean], cell_km = 50.0)
    } else rep(FALSE, length(idx_gs_clean))
    silver_passive_out <- idx_gs_clean[is_silver[idx_gs_clean] & !uncov_reg]
  }
  if (length(silver_passive_out) > 0L) idx_gs_clean <- setdiff(idx_gs_clean, silver_passive_out)
  n_gs <- length(idx_gs_clean)
  n_tx_pool <- sum(anchor_pool & (taxa_vec == tx))
  eff_min_anc <- if (n_gs == 0L) {
    min(min_anc, n_tx_pool)
  } else if (n_gs < 2L) {
    min(2L, n_tx_pool)
  } else if (n_tx_pool >= min_anc) {
    base_anc <- min(min_anc, as.integer(floor(0.5 * n_tx_pool)))
    if (n_gold_clean == 0L) max(base_anc, min(n_gs + 3L, as.integer(floor(0.6 * n_tx_pool)))) else base_anc
  } else {
    n_gs
  }
  if (tx != "Unassigned_Packera" && n_gs < eff_min_anc) {
    idx_br <- which((det_tier == "Tier_3_Bronze") & anchor_pool & (taxa_vec == tx))
    n_needed <- eff_min_anc - n_gs
    if (length(idx_br) > 0L && n_needed > 0L) {
      if (is.null(X_use) || ncol(X_use) == 0L) {
        ord_q <- if (!is.null(lqw_col)) {
          order(lqw_col[idx_br], decreasing = TRUE, na.last = TRUE)
        } else {
          seq_along(idx_br)
        }
        promo_out <- idx_br[ord_q[seq_len(min(length(idx_br), n_needed))]]
      } else {
        p_eff <- ncol(X_use)
        ref_ids <- if (n_gs >= 1L) idx_gs_clean else idx_br
        X_ref <- X_use[ref_ids, , drop = FALSE]
        medoid_tx <- .compute_robust_taxon_medoid(X_ref, S_inv = S_pool_inv)
        if (n_type_k > 0L && gamma_k > 0.0) {
          mu_type_tx <- .compute_robust_taxon_medoid(X_use[idx_gs[gs_anchor_type_local], , drop = FALSE], S_inv = S_pool_inv)
          medoid_tx <- (1.0 - gamma_k) * medoid_tx + gamma_k * mu_type_tx
        }
        base_cov_tx <- if (n_gs >= (p_eff + 3L)) {
          0.75 * stats::cov(X_use[idx_gs_clean, , drop = FALSE]) + 0.25 * S_pool + diag(1e-5, nrow = p_eff, ncol = p_eff)
        } else if (!is.null(S_pool)) {
          S_pool
        } else {
          diag(pmax(apply(X_use, 2, stats::var, na.rm = TRUE), 1e-4), nrow = p_eff, ncol = p_eff)
        }
        pred_scale <- 1.0 + (1.0 / max(1.0, nrow(X_ref)))
        cov_tx <- pred_scale * base_cov_tx
        d2_br <- tryCatch(
          stats::mahalanobis(X_use[idx_br, , drop = FALSE], center = medoid_tx, cov = cov_tx),
          error = function(e) rowSums(sweep(X_use[idx_br, , drop = FALSE], 2, medoid_tx, "-")^2)
        )
        mm_ref <- if (exists("split_bimodal_anchor_pools", mode = "function")) {
          split_bimodal_anchor_pools(df_sub = df[ref_ids, , drop = FALSE], X_sub = X_ref, is_dis_sub = is_dis_mode[ref_ids], allow_dis_fallback = allow_dis_split)
        } else list(is_multimodal = FALSE, modes = list(seq_len(nrow(X_ref))))
        if (isTRUE(mm_ref$is_multimodal) && length(mm_ref$modes) >= 2L) {
          for (pm_r in mm_ref$modes) if (length(pm_r) >= 2L) {
            med_r <- .compute_robust_taxon_medoid(X_ref[pm_r, , drop = FALSE], S_inv = S_pool_inv)
            d2_r <- tryCatch(stats::mahalanobis(X_use[idx_br, , drop = FALSE], center = med_r, cov = cov_tx), error = function(e) d2_br)
            d2_br <- pmin(d2_br, d2_r, na.rm = TRUE)
          }
        }
        ord_br <- order(d2_br, na.last = NA)
        ne_pool_raw <- if (!is.null(S_pool)) suppressWarnings(as.numeric(attr(S_pool, "n_eff"))) else NA_real_
        ne_pool <- if (length(ne_pool_raw) == 1L && is.finite(ne_pool_raw)) ne_pool_raw else NA_real_
        ne_cov <- if (n_gs >= (p_eff + 3L)) as.numeric(nrow(X_ref)) else if (is.finite(ne_pool) && ne_pool > (p_eff + 2.0)) max(as.numeric(nrow(X_ref)), ne_pool) else as.numeric(nrow(X_ref))
        # Chew (1966) / Hotelling T^2 finite-sample prediction ellipsoid (pred_scale = (n_m + 1)/n_m already applied in cov_tx)
        chew_scaled_thr <- function(q_v) {
          ne_u <- if (is.finite(ne_cov) && ne_cov > (p_eff + 2.0)) ne_cov else (p_eff + 2.0)
          nu_d <- max(1.0, ne_u - p_eff)
          if (exists(".chew_hotelling_pred_d2_cutoff_r", mode = "function")) {
            .chew_hotelling_pred_d2_cutoff_r(q_v, p_eff, ne_u) / ((ne_u + 1.0) / ne_u)
          } else {
            ((ne_u - 1.0) * p_eff / nu_d) * stats::qf(q_v, df1 = p_eff, df2 = nu_d)
          }
        }
        q80_thr <- chew_scaled_thr(mahal_q_bronze_promo)
        elig_ord <- ord_br[d2_br[ord_br] <= q80_thr]
        promo_ids <- idx_br[elig_ord[seq_len(min(length(elig_ord), n_needed))]]

        # Minimum-viability safeguard for 0/1-anchor rare taxa: allow up to 2 total anchors within Chew/Hotelling 95% ellipsoid
        min_viable <- min(2L, eff_min_anc)
        if ((n_gs + length(promo_ids)) < min_viable && length(ord_br) > length(promo_ids)) {
          q95_thr <- chew_scaled_thr(0.95)
          rem_ord <- setdiff(ord_br[d2_br[ord_br] <= q95_thr], elig_ord)
          if (length(rem_ord) > 0L) {
            n_extra <- min(length(rem_ord), min_viable - (n_gs + length(promo_ids)))
            promo_ids <- c(promo_ids, idx_br[rem_ord[seq_len(n_extra)]])
          }
        }
        if (length(promo_ids) > 0L) promo_out <- promo_ids
      }
    }
  }
  het_non_ss_out <- if (any(gs_het_type_local) && sum((gs_gold_local & !gs_het_local & !gs_het_type_local) | gs_homo_type_local) >= 3L) idx_gs[gs_het_type_local] else integer(0)
  list(pruned = pruned_out, pruned_het_type = pruned_het_type_out, het_non_ss = het_non_ss_out, promo = promo_out, silver_passive = silver_passive_out, idx_gs = idx_gs, st_weights = st_weights_local)
}
