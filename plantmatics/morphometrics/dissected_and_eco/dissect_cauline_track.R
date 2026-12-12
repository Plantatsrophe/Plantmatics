if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/dissected_and_eco/dissect_cauline_track.R
# Separate cauline OTU track aggregation and heteroblasty divergence metrics
# ==============================================================================

.caul_col_medians <- function(M) {
  if (exists(".col_medians_fast", mode = "function")) return(.col_medians_fast(M))
  nr <- nrow(M); nc <- ncol(M)
  if (nr == 0L || nc == 0L) rep(NA_real_, nc) else if (nr == 1L) as.numeric(M[1L, ]) else if (nr == 2L && !anyNA(M)) as.numeric(0.5 * (M[1L, ] + M[2L, ])) else if (nr == 3L && !anyNA(M)) {
    r1 <- M[1L, ]; r2 <- M[2L, ]; r3 <- M[3L, ]; as.numeric(r1 + r2 + r3 - pmin(r1, r2, r3) - pmax(r1, r2, r3))
  } else if (requireNamespace("matrixStats", quietly = TRUE)) as.numeric(matrixStats::colMedians(M, na.rm = TRUE)) else as.numeric(apply(M, 2L, stats::median, na.rm = TRUE))
}

.caul_med_v <- function(vec, idx, digits = 4L, pos_only = FALSE) {
  if (is.null(vec) || length(idx) == 0L) return(NA_real_)
  v <- vec[idx]; v <- if (pos_only) v[is.finite(v) & v > 0.0] else v[is.finite(v)]
  k <- length(v)
  if (k == 0L) NA_real_ else round(if (k == 1L) v[1L] else if (k == 2L) 0.5 * (v[1L] + v[2L]) else if (k == 3L) v[1L] + v[2L] + v[3L] - min(v) - max(v) else stats::median(v), digits)
}

compute_separate_cauline_otu_track <- function(efa_df, specimen_df, sym_names = NULL) {
  if (is.null(specimen_df) || nrow(specimen_df) == 0L) return(specimen_df)
  n_spec <- nrow(specimen_df)
  cauline_leaf_count <- integer(n_spec)
  cauline_solidity_med <- rep(NA_real_, n_spec)
  cauline_dissection_index_med <- rep(NA_real_, n_spec)
  cauline_aspect_ratio_med <- rep(NA_real_, n_spec)
  cauline_blade_length_mm <- rep(NA_real_, n_spec)
  basal_vs_cauline_length_ratio <- rep(NA_real_, n_spec)
  basal_vs_cauline_solidity_delta <- rep(NA_real_, n_spec)
  cauline_cie_l_q85_sheet_delta <- rep(NA_real_, n_spec)
  basal_to_cauline_wool_delta <- rep(NA_real_, n_spec)
  heteroblasty_efa_distance <- rep(NA_real_, n_spec)
  Cauline_PC1 <- rep(NA_real_, n_spec); Cauline_PC2 <- rep(NA_real_, n_spec); Cauline_PC3 <- rep(NA_real_, n_spec)
  ECT_PC1 <- rep(NA_real_, n_spec); ECT_PC2 <- rep(NA_real_, n_spec); ECT_PC3 <- rep(NA_real_, n_spec)
  Cauline_ECT_PC1 <- rep(NA_real_, n_spec); Cauline_ECT_PC2 <- rep(NA_real_, n_spec)
  ect_lobe_complexity <- rep(NA_real_, n_spec); cauline_ect_lobe_complexity <- rep(NA_real_, n_spec)
  heteroblasty_ect_distance <- rep(NA_real_, n_spec)

  if (!is.null(efa_df) && nrow(efa_df) > 0L) {
    n_leaf <- nrow(efa_df)
    if (is.null(sym_names) || length(sym_names) == 0L) sym_names <- grep("^[AD][0-9]+$", names(efa_df), value = TRUE)
    sym_names <- intersect(as.character(sym_names), names(efa_df))
    ect_sym_mat_attr <- attr(efa_df, "ect_sym_mat")
    ect_sym_vecs <- attr(efa_df, "ect_sym_vecs")
    pids_leaf <- if ("plant_individual_id" %in% names(efa_df)) ifelse(is.na(efa_df$plant_individual_id), 0L, as.integer(efa_df$plant_individual_id)) else rep(0L, n_leaf)
    pids_spec <- if ("plant_individual_id" %in% names(specimen_df)) ifelse(is.na(specimen_df$plant_individual_id), 0L, as.integer(specimen_df$plant_individual_id)) else rep(0L, n_spec)
    leaf_keys <- paste0(trimws(as.character(efa_df$catalogNumber)), "__", pids_leaf)
    spec_keys <- paste0(trimws(as.character(specimen_df$catalogNumber)), "__", pids_spec)
    idx_by_spec <- split(seq_len(n_leaf), leaf_keys)

    row_cal_mask <- function(df_sub) {
      if (is.null(df_sub) || nrow(df_sub) == 0L) return(logical(0))
      ok <- if ("is_calibrated_mm" %in% names(df_sub)) {
        v_c <- df_sub$is_calibrated_mm
        if (is.character(v_c) || is.factor(v_c)) (!is.na(v_c) & (toupper(trimws(as.character(v_c))) %in% c("1", "TRUE", "T", "YES"))) else (!is.na(v_c) & as.logical(v_c))
      } else rep(TRUE, nrow(df_sub))
      if ("scale_source" %in% names(df_sub)) {
        ss_v <- tolower(trimws(as.character(df_sub$scale_source))); ss_v[is.na(ss_v)] <- ""
        ok <- ok & !(ss_v %in% c("mp_estimated", "predicted_from_megapixels", "tick_lattice_unboxed", "uncalibrated"))
      }
      ok
    }
    leaf_cal_ok <- row_cal_mask(efa_df)
    spec_cal_ok <- row_cal_mask(specimen_df)

    is_type_all <- if ("is_type_specimen" %in% names(efa_df)) (!is.na(efa_df$is_type_specimen) & as.logical(efa_df$is_type_specimen)) else rep(FALSE, n_leaf)
    eqc_pass_all <- rep(TRUE, n_leaf)
    if ("efa_qc_pass" %in% names(efa_df)) {
      eqc_v <- tolower(trimws(as.character(efa_df$efa_qc_pass)))
      bad_eqc <- which(eqc_v %in% c("0", "0.0", "false", "f", "no"))
      if (length(bad_eqc) > 0L) {
        eqc_pass_all[bad_eqc] <- FALSE
        if ("qc_flag_reason" %in% names(efa_df)) {
          qfr_b <- toupper(trimws(as.character(efa_df$qc_flag_reason[bad_eqc]))); qfr_b[is.na(qfr_b)] <- ""
          u_qfr <- unique(qfr_b)
          u_ok <- vapply(u_qfr, function(s) {
            toks <- trimws(unlist(strsplit(s, "[;,]")))
            toks <- toks[nzchar(toks) & !(toks %in% c("PASS", "OK", "NONE", "NA"))]
            length(toks) > 0L && all(toks %in% c("MULTI_COMPONENT_PINNAE", "ENCLOSED_INTERLOBE_VOID"))
          }, logical(1L))
          eqc_pass_all[bad_eqc] <- u_ok[match(qfr_b, u_qfr)]
        }
      }
    }
    lz_raw_all <- if ("leaf_zone" %in% names(efa_df)) tolower(trimws(as.character(efa_df$leaf_zone))) else rep("basal", n_leaf)
    is_caul_all <- !is.na(lz_raw_all) & (lz_raw_all == "cauline")
    has_out_col <- "is_contour_outlier" %in% names(efa_df)
    out_all <- if (has_out_col) (!is.na(efa_df$is_contour_outlier) & as.logical(efa_df$is_contour_outlier)) else rep(FALSE, n_leaf)

    pull_l <- function(cn) if (cn %in% names(efa_df)) suppressWarnings(as.numeric(efa_df[[cn]])) else NULL
    ect1_l <- pull_l("ECT_PC1"); ect2_l <- pull_l("ECT_PC2"); ect3_l <- pull_l("ECT_PC3"); ectlc_l <- pull_l("ect_lobe_complexity")
    sol_l <- pull_l("solidity"); di_l <- pull_l("dissection_index"); ar_l <- pull_l("aspect_ratio")
    bl_l <- pull_l("blade_length_mm"); cs_l <- pull_l("centroid_size"); cs_px_l <- pull_l("centroid_size_px"); apx_l <- pull_l("area_px")
    lq85_l <- pull_l("blade_cie_l_q85_sheet_delta")
    ncomp_l <- if ("n_lamina_components" %in% names(efa_df)) suppressWarnings(as.integer(efa_df$n_lamina_components)) else NULL
    dis_l <- if ("is_dissected" %in% names(efa_df)) as.logical(efa_df$is_dissected) else NULL
    abax_l <- if ("is_abaxial_pressed_leaf" %in% names(efa_df)) (!is.na(efa_df$is_abaxial_pressed_leaf) & as.logical(efa_df$is_abaxial_pressed_leaf)) else rep(FALSE, n_leaf)

    sym_mat_all <- if (length(sym_names) >= 1L) { m <- as.matrix(efa_df[, sym_names, drop = FALSE]); storage.mode(m) <- "double"; m } else NULL
    sym_cc_all <- if (!is.null(sym_mat_all)) stats::complete.cases(sym_mat_all) else logical(n_leaf)

    has_ect_mat <- is.matrix(ect_sym_mat_attr) && nrow(ect_sym_mat_attr) == n_leaf && ncol(ect_sym_mat_attr) >= 1L
    has_ect_vecs <- has_ect_mat || (!is.null(ect_sym_vecs) && length(ect_sym_vecs) == n_leaf)
    ect_mat_all <- NULL; ect_ok_row <- logical(n_leaf)
    if (has_ect_mat) {
      ect_mat_all <- ect_sym_mat_attr
      ect_ok_row <- rowSums(is.finite(ect_mat_all)) > 0L
    } else if (has_ect_vecs) {
      nn_e <- which(!vapply(ect_sym_vecs, is.null, logical(1L)))
      if (length(nn_e) > 0L && length(unique(lengths(ect_sym_vecs[nn_e]))) == 1L) {
        ect_mat_all <- matrix(NA_real_, nrow = n_leaf, ncol = length(ect_sym_vecs[[nn_e[1L]]]))
        ect_mat_all[nn_e, ] <- do.call(rbind, ect_sym_vecs[nn_e])
        ect_ok_row[nn_e] <- TRUE
      }
    }
    has_ect_pcs <- !is.null(ect1_l) && !is.null(ect2_l) && !is.null(ect3_l)
    ect_dim_ref <- attr(efa_df, "ect_sym_dim")
    ect_dim_use <- if (!is.null(ect_dim_ref) && is.finite(ect_dim_ref) && ect_dim_ref >= 3L) as.numeric(ect_dim_ref) else 5792.0

    has_sp_blc <- "basal_leaf_count" %in% names(specimen_df); sp_blc <- if (has_sp_blc) as.integer(specimen_df$basal_leaf_count) else integer(n_spec)
    has_sp_lc <- "leaf_count" %in% names(specimen_df); sp_lc <- if (has_sp_lc) as.integer(specimen_df$leaf_count) else integer(n_spec)
    has_sp_mts <- "morph_tier_source" %in% names(specimen_df); sp_mts <- if (has_sp_mts) as.character(specimen_df$morph_tier_source) else character(n_spec)
    has_sp_sol <- "solidity" %in% names(specimen_df); sp_sol <- if (has_sp_sol) suppressWarnings(as.numeric(specimen_df$solidity)) else rep(NA_real_, n_spec)
    has_sp_q25 <- "q25_solidity" %in% names(specimen_df); sp_q25 <- if (has_sp_q25) suppressWarnings(as.numeric(specimen_df$q25_solidity)) else rep(NA_real_, n_spec)
    has_sp_di <- "dissection_index" %in% names(specimen_df); sp_di <- if (has_sp_di) suppressWarnings(as.numeric(specimen_df$dissection_index)) else rep(NA_real_, n_spec)
    has_sp_df <- "dissected_leaf_fraction" %in% names(specimen_df); sp_df <- if (has_sp_df) suppressWarnings(as.numeric(specimen_df$dissected_leaf_fraction)) else rep(NA_real_, n_spec)
    sp_bl_in <- if ("blade_length_mm" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$blade_length_mm)) else NULL
    sp_cs_in <- if ("centroid_size" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$centroid_size)) else NULL
    sp_lq_in <- if ("blade_cie_l_q85_sheet_delta" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$blade_cie_l_q85_sheet_delta)) else NULL

    eval_chunk <- function(s_idx) {
      ms <- length(s_idx)
      clc_s <- integer(ms); csol_s <- rep(NA_real_, ms); cdi_s <- rep(NA_real_, ms); car_s <- rep(NA_real_, ms)
      cbl_s <- rep(NA_real_, ms); bclr_s <- rep(NA_real_, ms); bcsd_s <- rep(NA_real_, ms)
      clq_s <- rep(NA_real_, ms); bcwd_s <- rep(NA_real_, ms); hefa_s <- rep(NA_real_, ms); hect_s <- rep(NA_real_, ms)
      ep1_s <- rep(NA_real_, ms); ep2_s <- rep(NA_real_, ms); ep3_s <- rep(NA_real_, ms)
      elc_s <- rep(NA_real_, ms); celc_s <- rep(NA_real_, ms)
      charm_s <- vector("list", ms); cect_s <- vector("list", ms)
      blc_u <- sp_blc[s_idx]; lc_u <- sp_lc[s_idx]; mts_u <- sp_mts[s_idx]
      sol_u <- sp_sol[s_idx]; q25_u <- sp_q25[s_idx]; di_u <- sp_di[s_idx]; df_u <- sp_df[s_idx]

      for (k in seq_len(ms)) {
        i <- s_idx[k]; r_idx <- idx_by_spec[[spec_keys[i]]]
        if (length(r_idx) == 0L) next
        keep_sub <- eqc_pass_all[r_idx]
        if (has_out_col) {
          ic <- is_caul_all[r_idx]; ok_o <- (!out_all[r_idx]) | is_type_all[r_idx]
          keep_sub[ic] <- keep_sub[ic] & ok_o[ic]
          if (any(ok_o[!ic])) keep_sub[!ic] <- keep_sub[!ic] & ok_o[!ic]
        }
        r_kept <- r_idx[keep_sub]
        is_c_k <- is_caul_all[r_kept]
        bas_idx <- r_kept[!is_c_k]; caul_idx <- r_kept[is_c_k]
        n_bas <- length(bas_idx); n_caul <- length(caul_idx)
        clc_s[k] <- n_caul; blc_u[k] <- n_bas; lc_u[k] <- n_bas + n_caul
        if (n_bas == 0L && n_caul >= 1L && has_sp_mts) mts_u[k] <- "Cauline_Only_Fallback"

        prim_idx <- if (n_bas >= 1L) bas_idx else caul_idx
        if (length(prim_idx) >= 1L) {
          ep1_s[k] <- .caul_med_v(ect1_l, prim_idx, 6L); ep2_s[k] <- .caul_med_v(ect2_l, prim_idx, 6L)
          ep3_s[k] <- .caul_med_v(ect3_l, prim_idx, 6L); elc_s[k] <- .caul_med_v(ectlc_l, prim_idx, 4L)
          if (!is.null(ncomp_l) && any(!is.na(ncomp_l[prim_idx]) & ncomp_l[prim_idx] > 1L)) {
            if (has_sp_sol) sol_u[k] <- .caul_med_v(sol_l, prim_idx, 4L)
            if (has_sp_q25 && !is.null(sol_l)) {
              sv_p <- sol_l[prim_idx]; sv_p <- sv_p[is.finite(sv_p)]
              if (length(sv_p) >= 1L) q25_u[k] <- round(as.numeric(stats::quantile(sv_p, probs = 0.25, names = FALSE)), 4)
            }
            if (has_sp_di) di_u[k] <- .caul_med_v(di_l, prim_idx, 4L)
            if (has_sp_df && !is.null(dis_l)) {
              dv_p <- dis_l[prim_idx]; dv_p <- dv_p[!is.na(dv_p)]
              if (length(dv_p) >= 1L) df_u[k] <- round(mean(dv_p), 4)
            }
          }
        }

        if (n_caul >= 1L) {
          csol_s[k] <- .caul_med_v(sol_l, caul_idx, 4L)
          cdi_s[k] <- .caul_med_v(di_l, caul_idx, 4L)
          car_s[k] <- .caul_med_v(ar_l, caul_idx, 4L)
          celc_s[k] <- .caul_med_v(ectlc_l, caul_idx, 4L)
          caul_cal <- caul_idx[leaf_cal_ok[caul_idx]]
          bas_cal <- if (n_bas >= 1L) bas_idx[leaf_cal_ok[bas_idx]] else integer(0)
          c_bl <- .caul_med_v(bl_l, caul_cal, 3L, TRUE)
          c_cs <- .caul_med_v(cs_l, caul_cal, 3L, TRUE)
          c_cs_px <- .caul_med_v(cs_px_l, caul_idx, 3L, TRUE)
          c_apx <- .caul_med_v(apx_l, caul_idx, 1L, TRUE)
          cbl_s[k] <- if (is.finite(c_bl)) c_bl else NA_real_

          if (n_bas >= 1L) {
            b_bl <- .caul_med_v(bl_l, bas_cal, 4L, TRUE)
            if (!is.finite(b_bl) && isTRUE(spec_cal_ok[i]) && !is.null(sp_bl_in) && is.finite(sp_bl_in[i]) && sp_bl_in[i] > 0.0) b_bl <- sp_bl_in[i]
            b_cs <- .caul_med_v(cs_l, bas_cal, 4L, TRUE)
            if (!is.finite(b_cs) && isTRUE(spec_cal_ok[i]) && !is.null(sp_cs_in) && is.finite(sp_cs_in[i]) && sp_cs_in[i] > 0.0) b_cs <- sp_cs_in[i]
            b_cs_px <- .caul_med_v(cs_px_l, bas_idx, 3L, TRUE); b_apx <- .caul_med_v(apx_l, bas_idx, 1L, TRUE)
            if (is.finite(b_bl) && is.finite(c_bl) && c_bl > 1e-6) bclr_s[k] <- round(b_bl / c_bl, 4) else
            if (is.finite(b_cs) && is.finite(c_cs) && c_cs > 1e-6) bclr_s[k] <- round(b_cs / c_cs, 4) else
            if (is.finite(b_cs_px) && is.finite(c_cs_px) && c_cs_px > 1e-6) bclr_s[k] <- round(b_cs_px / c_cs_px, 4) else
            if (is.finite(b_apx) && is.finite(c_apx) && c_apx > 1e-6) bclr_s[k] <- round(sqrt(b_apx / c_apx), 4)
            b_sol <- if (has_sp_sol) sol_u[k] else .caul_med_v(sol_l, bas_idx, 4L)
            if (is.finite(b_sol) && is.finite(csol_s[k])) bcsd_s[k] <- round(b_sol - csol_s[k], 4)
          }
          if (!is.null(lq85_l)) {
            c_ab <- abax_l[caul_idx]; c_adax <- if (any(!c_ab)) caul_idx[!c_ab] else caul_idx
            c_lq85 <- .caul_med_v(lq85_l, c_adax, 4L); if (!is.finite(c_lq85)) c_lq85 <- .caul_med_v(lq85_l, caul_idx, 4L)
            clq_s[k] <- c_lq85
            if (n_bas >= 1L) {
              b_lq85 <- if (!is.null(sp_lq_in)) sp_lq_in[i] else .caul_med_v(lq85_l, bas_idx, 4L)
              if (is.finite(c_lq85) && is.finite(b_lq85)) bcwd_s[k] <- round(c_lq85 - b_lq85, 4)
            }
          }

          if (!is.null(sym_mat_all) && any(sym_cc_all[caul_idx])) {
            caul_med_h <- .caul_col_medians(sym_mat_all[caul_idx, , drop = FALSE])
            caul_med_h[!is.finite(caul_med_h)] <- 0.0
            charm_s[[k]] <- caul_med_h
            if (n_bas >= 1L && any(sym_cc_all[bas_idx])) {
              bas_med_h <- .caul_col_medians(sym_mat_all[bas_idx, , drop = FALSE])
              bas_med_h[!is.finite(bas_med_h)] <- 0.0
              d_efa <- sqrt(sum((bas_med_h - caul_med_h)^2))
              if (is.finite(d_efa)) hefa_s[k] <- round(d_efa, 6)
            }
          }

          if (has_ect_vecs) {
            if (!is.null(ect_mat_all)) {
              c_ok <- caul_idx[ect_ok_row[caul_idx]]
              if (length(c_ok) >= 1L) {
                c_med_e <- .caul_col_medians(ect_mat_all[c_ok, , drop = FALSE]); c_med_e[!is.finite(c_med_e)] <- 0.0
                cect_s[[k]] <- c_med_e
                b_ok <- if (n_bas >= 1L) bas_idx[ect_ok_row[bas_idx]] else integer(0)
                if (length(b_ok) >= 1L) {
                  b_med_e <- .caul_col_medians(ect_mat_all[b_ok, , drop = FALSE]); b_med_e[!is.finite(b_med_e)] <- 0.0
                  d_ect <- sqrt(mean((b_med_e - c_med_e)^2))
                  if (is.finite(d_ect)) hect_s[k] <- round(d_ect, 6)
                }
              }
            } else {
              c_vecs <- Filter(Negate(is.null), ect_sym_vecs[caul_idx])
              if (length(c_vecs) >= 1L) {
                c_med_e <- .caul_col_medians(do.call(rbind, c_vecs)); c_med_e[!is.finite(c_med_e)] <- 0.0
                cect_s[[k]] <- c_med_e
                b_vecs <- if (n_bas >= 1L) Filter(Negate(is.null), ect_sym_vecs[bas_idx]) else list()
                if (length(b_vecs) >= 1L) {
                  b_med_e <- .caul_col_medians(do.call(rbind, b_vecs)); b_med_e[!is.finite(b_med_e)] <- 0.0
                  d_ect <- sqrt(mean((b_med_e - c_med_e)^2, na.rm = TRUE))
                  if (is.finite(d_ect)) hect_s[k] <- round(d_ect, 6)
                }
              }
            }
          } else if (has_ect_pcs) {
            c_epc <- c(.caul_med_v(ect1_l, caul_idx, 6L), .caul_med_v(ect2_l, caul_idx, 6L), .caul_med_v(ect3_l, caul_idx, 6L))
            c_epc[!is.finite(c_epc)] <- 0.0; cect_s[[k]] <- c_epc
            if (n_bas >= 1L) {
              b_epc <- c(.caul_med_v(ect1_l, bas_idx, 6L), .caul_med_v(ect2_l, bas_idx, 6L), .caul_med_v(ect3_l, bas_idx, 6L))
              b_epc[!is.finite(b_epc)] <- 0.0
              d_ect <- sqrt(sum((b_epc - c_epc)^2) / ect_dim_use)
              if (is.finite(d_ect)) hect_s[k] <- round(d_ect, 6)
            }
          }
        }
      }
      list(clc = clc_s, csol = csol_s, cdi = cdi_s, car = car_s, cbl = cbl_s, bclr = bclr_s, bcsd = bcsd_s,
           clq = clq_s, bcwd = bcwd_s, hefa = hefa_s, hect = hect_s, ep1 = ep1_s, ep2 = ep2_s, ep3 = ep3_s,
           elc = elc_s, celc = celc_s, charm = charm_s, cect = cect_s, blc = blc_u, lc = lc_u, mts = mts_u,
           sol = sol_u, q25 = q25_u, di = di_u, df = df_u)
    }

    n_w <- if (n_spec >= 64L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_spec / 64L)) else 1L
    if (n_w > 1L && exists("plantmatics_par_lapply", mode = "function")) {
      ch_res <- plantmatics_par_lapply(parallel::splitIndices(n_spec, min(n_spec, n_w)), eval_chunk, mc.cores = n_w)
      u_v <- function(nm) unlist(lapply(ch_res, `[[`, nm), use.names = FALSE)
      res_c <- list(clc = u_v("clc"), csol = u_v("csol"), cdi = u_v("cdi"), car = u_v("car"), cbl = u_v("cbl"),
        bclr = u_v("bclr"), bcsd = u_v("bcsd"), clq = u_v("clq"), bcwd = u_v("bcwd"), hefa = u_v("hefa"), hect = u_v("hect"),
        ep1 = u_v("ep1"), ep2 = u_v("ep2"), ep3 = u_v("ep3"), elc = u_v("elc"), celc = u_v("celc"),
        charm = unlist(lapply(ch_res, `[[`, "charm"), recursive = FALSE, use.names = FALSE),
        cect = unlist(lapply(ch_res, `[[`, "cect"), recursive = FALSE, use.names = FALSE),
        blc = u_v("blc"), lc = u_v("lc"), mts = u_v("mts"), sol = u_v("sol"), q25 = u_v("q25"), di = u_v("di"), df = u_v("df"))
    } else {
      res_c <- eval_chunk(seq_len(n_spec))
    }

    cauline_leaf_count <- res_c$clc; cauline_solidity_med <- res_c$csol
    cauline_dissection_index_med <- res_c$cdi; cauline_aspect_ratio_med <- res_c$car
    cauline_blade_length_mm <- res_c$cbl; basal_vs_cauline_length_ratio <- res_c$bclr
    basal_vs_cauline_solidity_delta <- res_c$bcsd; cauline_cie_l_q85_sheet_delta <- res_c$clq
    basal_to_cauline_wool_delta <- res_c$bcwd; heteroblasty_efa_distance <- res_c$hefa
    heteroblasty_ect_distance <- res_c$hect; ECT_PC1 <- res_c$ep1; ECT_PC2 <- res_c$ep2; ECT_PC3 <- res_c$ep3
    ect_lobe_complexity <- res_c$elc; cauline_ect_lobe_complexity <- res_c$celc
    caul_harm_list <- res_c$charm; caul_ect_list <- res_c$cect
    if (has_sp_blc) specimen_df$basal_leaf_count <- res_c$blc
    if (has_sp_lc) specimen_df$leaf_count <- res_c$lc
    if (has_sp_mts) {
      specimen_df$morph_tier_source <- res_c$mts
      typ_s <- if ("is_type_specimen" %in% names(specimen_df)) (!is.na(specimen_df$is_type_specimen) & as.logical(specimen_df$is_type_specimen)) else rep(FALSE, n_spec)
      cb_p <- !is.na(res_c$mts) & (res_c$mts %in% c("Cauline_Only_Fallback", "Transitional_Passive")) & !typ_s
      if (any(cb_p)) {
        if ("authority_weight" %in% names(specimen_df)) specimen_df$authority_weight[cb_p] <- 0.0
        if ("is_passive" %in% names(specimen_df)) specimen_df$is_passive[cb_p] <- TRUE
      }
    }
    if (has_sp_sol) specimen_df$solidity <- res_c$sol
    if (has_sp_q25) specimen_df$q25_solidity <- res_c$q25
    if (has_sp_di) specimen_df$dissection_index <- res_c$di
    if (has_sp_df) specimen_df$dissected_leaf_fraction <- res_c$df

    auth_spec_v <- if ("authority_weight" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$authority_weight)) else rep(1.0, n_spec)
    auth_spec_v[!is.finite(auth_spec_v) | auth_spec_v < 0.0] <- 0.0
    sb_spec_v <- if ("spatial_balance_weight" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$spatial_balance_weight)) else rep(1.0, n_spec)
    sb_spec_v[!is.finite(sb_spec_v) | sb_spec_v <= 0.0] <- 1.0
    eff_spec_v <- auth_spec_v * sb_spec_v

    caul_spec_idx <- which(cauline_leaf_count >= 1L & !vapply(caul_harm_list, is.null, logical(1)))
    if (length(caul_spec_idx) >= 1L && length(sym_names) >= 1L) {
      M_caul <- do.call(rbind, caul_harm_list[caul_spec_idx]); storage.mode(M_caul) <- "double"
      ref_c_pos <- which(auth_spec_v[caul_spec_idx] > 0.0)
      if (length(ref_c_pos) < 3L) ref_c_pos <- seq_len(nrow(M_caul))
      for (jc in seq_len(ncol(M_caul))) {
        bad_c <- !is.finite(M_caul[, jc])
        if (any(bad_c)) {
          ok_r <- intersect(ref_c_pos, which(!bad_c))
          M_caul[bad_c, jc] <- if (length(ok_r) > 0L) stats::median(M_caul[ok_r, jc], na.rm = TRUE) else if (any(!bad_c)) stats::median(M_caul[!bad_c, jc], na.rm = TRUE) else 0.0
        }
      }
      c_scores <- NULL
      if (length(ref_c_pos) >= 3L) {
        M_ref_c <- M_caul[ref_c_pos, , drop = FALSE]
        c_vars <- colSums(sweep(M_ref_c, 2L, colMeans(M_ref_c), "-")^2) / max(1L, nrow(M_ref_c) - 1L)
        act_c <- which(is.finite(c_vars) & c_vars > 1e-12)
        if (length(act_c) >= 1L) {
          w_c <- eff_spec_v[caul_spec_idx[ref_c_pos]]
          w_pos <- w_c[is.finite(w_c) & w_c > 0.0]
          if (length(w_pos) < 2L || sum((w_pos / sum(w_pos))^2) >= 1.0 - 1e-8) w_c <- rep(1.0, length(ref_c_pos))
          wt_c <- stats::cov.wt(M_ref_c[, act_c, drop = FALSE], wt = w_c, center = TRUE)
          if (all(is.finite(wt_c$cov))) {
            eig_c <- eigen(wt_c$cov, symmetric = TRUE)
            c_scores <- sweep(M_caul[, act_c, drop = FALSE], 2L, wt_c$center, "-") %*% eig_c$vectors
          }
        }
      }
      if (is.null(c_scores)) {
        all_sym_m <- sym_mat_all; all_sym_m[!is.finite(all_sym_m)] <- 0.0
        auth_leaf_v <- if ("authority_weight" %in% names(efa_df)) suppressWarnings(as.numeric(efa_df$authority_weight)) else rep(1.0, n_leaf)
        ref_l_pos <- which(is.finite(auth_leaf_v) & auth_leaf_v > 0.0)
        if (length(ref_l_pos) < 2L) ref_l_pos <- seq_len(nrow(all_sym_m))
        if (length(ref_l_pos) >= 2L) {
          M_rl <- all_sym_m[ref_l_pos, , drop = FALSE]
          c_vars <- colSums(sweep(M_rl, 2L, colMeans(M_rl), "-")^2) / max(1L, nrow(M_rl) - 1L)
          act_c <- which(is.finite(c_vars) & c_vars > 1e-12)
          if (length(act_c) >= 1L) {
            mu_all <- colMeans(M_rl[, act_c, drop = FALSE])
            eig_all <- eigen(stats::cov(M_rl[, act_c, drop = FALSE]), symmetric = TRUE)
            c_scores <- sweep(M_caul[, act_c, drop = FALSE], 2L, mu_all, "-") %*% eig_all$vectors
          }
        }
      }
      if (!is.null(c_scores) && nrow(c_scores) == length(caul_spec_idx)) {
        if (ncol(c_scores) >= 1L) {
          pc1_c <- as.numeric(c_scores[, 1L]); di_c <- cauline_dissection_index_med[caul_spec_idx]
          ok_sc <- is.finite(pc1_c) & is.finite(di_c)
          if (sum(ok_sc) >= 2L && stats::sd(pc1_c[ok_sc]) > 1e-10 && stats::sd(di_c[ok_sc]) > 1e-10) {
            r_sc <- suppressWarnings(stats::cor(pc1_c[ok_sc], di_c[ok_sc]))
            if (is.finite(r_sc) && r_sc < 0.0) c_scores[, 1L] <- -c_scores[, 1L]
          }
        }
        Cauline_PC1[caul_spec_idx] <- if (ncol(c_scores) >= 1L) round(c_scores[, 1L], 6) else 0.0
        Cauline_PC2[caul_spec_idx] <- if (ncol(c_scores) >= 2L) round(c_scores[, 2L], 6) else 0.0
        Cauline_PC3[caul_spec_idx] <- if (ncol(c_scores) >= 3L) round(c_scores[, 3L], 6) else 0.0
      }
    }

    caul_ect_idx <- which(cauline_leaf_count >= 1L & !vapply(caul_ect_list, is.null, logical(1)))
    if (length(caul_ect_idx) >= 1L) {
      M_cect <- do.call(rbind, caul_ect_list[caul_ect_idx]); storage.mode(M_cect) <- "double"; M_cect[!is.finite(M_cect)] <- 0.0
      ce_scores <- NULL
      ref_ce_pos <- which(auth_spec_v[caul_ect_idx] > 0.0)
      if (length(ref_ce_pos) < 2L) ref_ce_pos <- seq_len(nrow(M_cect))
      if (length(ref_ce_pos) >= 2L) {
        M_ref_ce <- M_cect[ref_ce_pos, , drop = FALSE]
        ce_vars <- colSums(sweep(M_ref_ce, 2L, colMeans(M_ref_ce), "-")^2) / max(1L, nrow(M_ref_ce) - 1L)
        act_ce <- which(is.finite(ce_vars) & ce_vars > 1e-12)
        if (length(act_ce) >= 1L) {
          w_ce <- eff_spec_v[caul_ect_idx[ref_ce_pos]]
          if (sum(w_ce, na.rm = TRUE) <= 1e-12) w_ce <- rep(1.0, length(ref_ce_pos))
          w_ce_n <- w_ce / sum(w_ce)
          mu_ce <- as.numeric(crossprod(w_ce_n, M_ref_ce[, act_ce, drop = FALSE]))
          X_ce_ref <- sweep(M_ref_ce[, act_ce, drop = FALSE], 2L, mu_ce, "-")
          Z_ce_ref <- sweep(X_ce_ref, 1L, sqrt(w_ce_n), "*")
          svd_ce <- if (exists(".fast_truncated_right_svd_r", mode = "function")) .fast_truncated_right_svd_r(Z_ce_ref, k_req = min(2L, nrow(Z_ce_ref), ncol(Z_ce_ref))) else tryCatch(svd(Z_ce_ref, nu = 0L, nv = min(2L, nrow(Z_ce_ref), ncol(Z_ce_ref))), error = function(e) NULL)
          if (!is.null(svd_ce) && !is.null(svd_ce$v) && ncol(svd_ce$v) >= 1L) {
            ce_scores <- sweep(M_cect[, act_ce, drop = FALSE], 2L, mu_ce, "-") %*% svd_ce$v
            denom_ce <- max(1e-8, 1.0 - sum(w_ce_n^2))
            ev_ce <- (svd_ce$d^2) / denom_ce; tot_ce <- sum(colSums(Z_ce_ref^2, na.rm = TRUE)) / denom_ce
            attr(specimen_df, "ect_cauline_var_exp") <- round(ev_ce / max(tot_ce, 1e-12) * 100.0, 2)
          }
        }
      }
      if (!is.null(ce_scores) && nrow(ce_scores) == length(caul_ect_idx)) {
        if (ncol(ce_scores) >= 1L) {
          epc1_c <- as.numeric(ce_scores[, 1L]); elc_c <- cauline_ect_lobe_complexity[caul_ect_idx]
          ok_ce <- is.finite(epc1_c) & is.finite(elc_c)
          if (sum(ok_ce) >= 2L && stats::sd(epc1_c[ok_ce]) > 1e-10 && stats::sd(elc_c[ok_ce]) > 1e-10) {
            r_ce <- suppressWarnings(stats::cor(epc1_c[ok_ce], elc_c[ok_ce]))
            if (is.finite(r_ce) && r_ce < 0.0) ce_scores[, 1L] <- -ce_scores[, 1L]
          }
        }
        Cauline_ECT_PC1[caul_ect_idx] <- if (ncol(ce_scores) >= 1L) round(ce_scores[, 1L], 6) else 0.0
        Cauline_ECT_PC2[caul_ect_idx] <- if (ncol(ce_scores) >= 2L) round(ce_scores[, 2L], 6) else 0.0
      } else {
        Cauline_ECT_PC1[caul_ect_idx] <- 0.0; Cauline_ECT_PC2[caul_ect_idx] <- 0.0
      }
    }
  }

  specimen_df$cauline_leaf_count <- as.integer(cauline_leaf_count)
  specimen_df$cauline_solidity_med <- as.numeric(cauline_solidity_med)
  specimen_df$cauline_dissection_index_med <- as.numeric(cauline_dissection_index_med)
  specimen_df$cauline_aspect_ratio_med <- as.numeric(cauline_aspect_ratio_med)
  specimen_df$cauline_blade_length_mm <- as.numeric(cauline_blade_length_mm)
  specimen_df$basal_vs_cauline_length_ratio <- as.numeric(basal_vs_cauline_length_ratio)
  specimen_df$basal_vs_cauline_solidity_delta <- as.numeric(basal_vs_cauline_solidity_delta)
  specimen_df$cauline_cie_l_q85_sheet_delta <- as.numeric(cauline_cie_l_q85_sheet_delta)
  specimen_df$basal_to_cauline_wool_delta <- as.numeric(basal_to_cauline_wool_delta)
  specimen_df$heteroblasty_efa_distance <- as.numeric(heteroblasty_efa_distance)
  specimen_df$Cauline_PC1 <- as.numeric(Cauline_PC1)
  specimen_df$Cauline_PC2 <- as.numeric(Cauline_PC2)
  specimen_df$Cauline_PC3 <- as.numeric(Cauline_PC3)
  if (!isTRUE(attr(specimen_df, "ect_otu_projected"))) {
    specimen_df$ECT_PC1 <- as.numeric(ECT_PC1); specimen_df$ECT_PC2 <- as.numeric(ECT_PC2)
    specimen_df$ECT_PC3 <- as.numeric(ECT_PC3); specimen_df$ect_lobe_complexity <- as.numeric(ect_lobe_complexity)
  }
  specimen_df$Cauline_ECT_PC1 <- as.numeric(Cauline_ECT_PC1)
  specimen_df$Cauline_ECT_PC2 <- as.numeric(Cauline_ECT_PC2)
  specimen_df$cauline_ect_lobe_complexity <- as.numeric(cauline_ect_lobe_complexity)
  specimen_df$heteroblasty_ect_distance <- as.numeric(heteroblasty_ect_distance)
  if (is.null(attr(specimen_df, "ect_basal_var_exp"))) attr(specimen_df, "ect_basal_var_exp") <- attr(efa_df, "ect_basal_var_exp")
  specimen_df
}
