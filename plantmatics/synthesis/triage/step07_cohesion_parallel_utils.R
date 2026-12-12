if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/triage/step07_cohesion_parallel_utils.R
# Chunk-parallel sympatric Gold Bayes Factor evaluator and flattened parallel
# morphometric contrast dispatcher for Step 07 cluster cohesion.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.compute_step07_sympatric_gold_bf_ctx <- function(df, bg_ctx, mv, is_intra, sp_clean_vec) {
  n <- nrow(df); sym_tx <- rep(NA_character_, n); sym_bf <- rep(NA_real_, n); sym_pp <- rep(NA_real_, n)
  sym_d2 <- rep(NA_real_, n); sym_df <- rep(mv$p_type_morph, n); sym_in95 <- logical(n); act_tx <- bg_ctx$active_taxa
  if (isTRUE(is_intra) || length(act_tx) < 2L) {
    return(list(sym_best_tx = sym_tx, sym_bf_vec = sym_bf, sym_pair_p = sym_pp, sym_gold_d2 = sym_d2, sym_gold_df = sym_df, sym_in_gold_95 = sym_in95))
  }
  has_mx <- !is.null(bg_ctx$morph_X) && !is.null(bg_ctx$morph_centroids) && !is.null(bg_ctx$morph_S_inv) && (ncol(bg_ctx$morph_X) >= 2L)
  pd_m <- if (has_mx) ncol(bg_ctx$morph_X) else mv$p_type_morph
  ref_n_map <- stats::setNames(vapply(act_tx, function(tx) max(1.0, as.numeric(length(bg_ctx$syntopy_pool_by_tx[[tx]]$cats))), numeric(1)), act_tx)
  for (tx in act_tx) if (tx %in% names(mv$med_doy)) ref_n_map[[tx]] <- max(1.0, as.numeric(sum(sp_clean_vec == tx & mv$anchor_all & !mv$noise_all, na.rm = TRUE)))
  has_gp_mat <- !is.null(bg_ctx$geo_plaus_mat) && identical(isTRUE(is_intra), bg_ctx$geo_is_intra) && all(act_tx %in% colnames(bg_ctx$geo_plaus_mat))

  eval_chunk <- function(idx_c) {
    nc <- length(idx_c)
    tx_c <- rep(NA_character_, nc); bf_c <- rep(NA_real_, nc); pp_c <- rep(NA_real_, nc)
    d2_c <- rep(NA_real_, nc); df_c <- rep(mv$p_type_morph, nc); in95_c <- logical(nc)
    for (ki in seq_len(nc)) {
      i <- idx_c[ki]
      g_sp <- sp_clean_vec[i]; if (is.na(g_sp) || !(g_sp %in% act_tx)) next
      oth_all <- setdiff(act_tx, g_sp)
      plaus_c <- if (has_gp_mat) oth_all[bg_ctx$geo_plaus_mat[i, oth_all]] else oth_all[vapply(oth_all, function(ctx) isTRUE(.eval_taxon_geo_plausibility_ctx(i, ctx, bg_ctx, is_intra)$plausible), logical(1))]
      if (length(plaus_c) == 0L) next
      s04_tx <- if (!is.null(mv$cda_sym_tx_dv) && !is.na(mv$cda_sym_tx_dv[i]) && nzchar(trimws(mv$cda_sym_tx_dv[i]))) trimws(mv$cda_sym_tx_dv[i]) else NA_character_
      s04_ok <- !is.na(s04_tx) && (s04_tx %in% plaus_c) && is.finite(mv$cda_sym_bf_dv[i]) && is.finite(mv$cong_gold_d2_dv[i])
      df_s04 <- if (is.finite(mv$self_df_raw[i]) && mv$self_df_raw[i] >= 1.0) as.integer(round(mv$self_df_raw[i])) else pd_m
      if (s04_ok) {
        tx_c[ki] <- s04_tx; bf_c[ki] <- mv$cda_sym_bf_dv[i]; pp_c[ki] <- mv$cda_sym_p_dv[i]; d2_c[ki] <- mv$cong_gold_d2_dv[i]; df_c[ki] <- df_s04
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
          tx_c[ki] <- mx_tx; bf_c[ki] <- round(mx_bf, 3); pp_c[ki] <- round(mx_bf / (1.0 + mx_bf), 4); d2_c[ki] <- round(mx_d2, 4); df_c[ki] <- pd_m
        }
      }
      if (!is.na(tx_c[ki]) && is.finite(d2_c[ki]) && is.finite(df_c[ki])) in95_c[ki] <- d2_c[ki] <= stats::qchisq(0.95, df = max(1L, df_c[ki]))
    }
    list(idx = idx_c, tx = tx_c, bf = bf_c, pp = pp_c, d2 = d2_c, df = df_c, in95 = in95_c)
  }

  nw_sym <- if (n >= 256L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n) else 1L
  chunks <- if (nw_sym > 1L) plantmatics_par_lapply(parallel::splitIndices(n, nw_sym), eval_chunk, mc.cores = nw_sym) else list(eval_chunk(seq_len(n)))
  for (ch in chunks) {
    sym_tx[ch$idx] <- ch$tx; sym_bf[ch$idx] <- ch$bf; sym_pp[ch$idx] <- ch$pp
    sym_d2[ch$idx] <- ch$d2; sym_df[ch$idx] <- ch$df; sym_in95[ch$idx] <- ch$in95
  }
  list(sym_best_tx = sym_tx, sym_bf_vec = sym_bf, sym_pair_p = sym_pp, sym_gold_d2 = sym_d2, sym_gold_df = sym_df, sym_in_gold_95 = sym_in95)
}

.eval_step07_ecotype_and_disjunct_contrasts_parallel <- function(
  df, bg_ctx, mv, sp_clean_vec, t1_pure_all, edaph_z_all, d_edaph_all, ddoy_all,
  spatial_deme_vec, gathering_event_key_all, lat_v_cl, has_cc_g, hotelling_fn
) {
  n <- nrow(df)
  sec_eco_cohesion_map <- list(); sec_eco_basionym_map <- list(); disjunct_sector_pass_map <- list()
  ungeoref_morph_regime_aff <- rep(NA_character_, n); ungeoref_morph_regime_prob <- rep(NA_real_, n)
  tasks <- list()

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
        gcl_rg <- mv$geno_gcl_dv[idx_rg]; gcl_rg <- gcl_rg[grepl("^Geno_Cluster_", gcl_rg)]
        mod_g_rg <- if (length(gcl_rg) > 0L) names(sort(table(gcl_rg), decreasing = TRUE))[1L] else ""
        anth_rg <- idx_rg[mv$is_anth_dv[idx_rg] & is.finite(ddoy_all[idx_rg])]
        sig_gp <- (nzchar(mod_g_ss) && nzchar(mod_g_rg) && mod_g_ss != mod_g_rg) || (length(anth_rg) >= 3L && stats::median(abs(ddoy_all[anth_rg]), na.rm = TRUE) >= stats::median(mv$tau_ecotype_vec[anth_rg], na.rm = TRUE))
        if (!isTRUE(ev_ok && sig_eco)) {
          sec_eco_cohesion_map[[rk]] <- FALSE
        } else if (length(het_tp_rg) > 0L || isTRUE(sig_gp)) {
          sec_eco_cohesion_map[[rk]] <- TRUE
        } else {
          tasks[[length(tasks) + 1L]] <- list(kind = "eco", key = rk, idx_a = ss_rows, idx_b = idx_rg)
        }
      }
      Xm_u <- bg_ctx$morph_X; ug_rows <- which(sp_clean_vec == sp_k & t1_pure_all & !nzchar(mv$eco_reg_dv) & !nzchar(mv$bio_sec_dv)); er_bas <- er_rows[t1_pure_all[er_rows]]
      if (!is.null(Xm_u) && ncol(Xm_u) >= 1L && length(ug_rows) > 0L && length(ss_rows) >= 4L) {
        rg_u <- sort(unique(mv$eco_reg_dv[er_bas])); c_ok <- er_bas[stats::complete.cases(Xm_u[er_bas, , drop = FALSE])]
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
      clim_ok <- any(is.finite(cz_dj)) && stats::median(cz_dj[is.finite(cz_dj)], na.rm = TRUE) > 1.5
      if (!isTRUE(gap_ok && ev_dj)) {
        disjunct_sector_pass_map[[dk]] <- FALSE
      } else if (isTRUE(sig_gd) || isTRUE(clim_ok)) {
        disjunct_sector_pass_map[[dk]] <- TRUE
      } else {
        tasks[[length(tasks) + 1L]] <- list(kind = "disj", key = dk, idx_a = idx_mn, idx_b = idx_dj)
      }
    }
  }

  if (length(tasks) > 0L) {
    eval_ct <- function(tk) {
      if (exists("evaluate_step07_contrast_morph_diagnosability", mode = "function")) {
        isTRUE(evaluate_step07_contrast_morph_diagnosability(df, bg_ctx, tk$idx_a, tk$idx_b, spatial_deme_vec, seed = 42L)$pass)
      } else {
        isTRUE(hotelling_fn(tk$idx_a, tk$idx_b) < 0.05)
      }
    }
    can_par_ct <- length(tasks) >= 2L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function") &&
      (!exists("evaluate_step07_contrast_morph_diagnosability", mode = "function") || !isTRUE(attr(evaluate_step07_contrast_morph_diagnosability, "is_mock")))
    nw_ct <- if (can_par_ct) resolve_plantmatics_workers(64L, length(tasks)) else 1L
    ct_pass <- if (nw_ct > 1L) unlist(plantmatics_par_lapply(tasks, eval_ct, mc.cores = nw_ct, mc.preschedule = FALSE), use.names = FALSE) else vapply(tasks, eval_ct, logical(1L))
    for (ti in seq_along(tasks)) {
      tk <- tasks[[ti]]
      if (identical(tk$kind, "eco")) sec_eco_cohesion_map[[tk$key]] <- isTRUE(ct_pass[ti]) else disjunct_sector_pass_map[[tk$key]] <- isTRUE(ct_pass[ti])
    }
  }

  list(
    sec_eco_cohesion_map = sec_eco_cohesion_map, sec_eco_basionym_map = sec_eco_basionym_map,
    disjunct_sector_pass_map = disjunct_sector_pass_map,
    ungeoref_morph_regime_aff = ungeoref_morph_regime_aff, ungeoref_morph_regime_prob = ungeoref_morph_regime_prob
  )
}
