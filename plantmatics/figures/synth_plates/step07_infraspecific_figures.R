if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_infraspecific_figures.R
# 4-Panel 300-DPI PNG Historical Infraspecific & Heterotypic Resurrection Plate
# (`Figure_Infraspecific_Resurrection_<Focal_Taxon>.png`):
#   Panel A: OOF PU Discriminant Density (Autonym vs Lead Evaluated Variety)
#   Panel B: Centroid-Quarantined EPSG:5070 Albers Map of All Evaluated Varieties
#   Panel C: Multi-Organ Standardized Effect Sizes (Robust Z Median + IQR)
#   Panel D: 5-Stream Wettstein Resurrection Scorecard & Taxonomic Verdicts
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.open_theme_s06b <- function(base_size = 10.4) {
  theme_plantmatics_pub(base_size = base_size) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55))
}

.clean_infra_short_s06b <- function(canon_nm, rec_nm, focal_taxon) {
  raw_s <- trimws(as.character(canon_nm))
  if (!nzchar(raw_s) || is.na(raw_s)) raw_s <- trimws(as.character(rec_nm))
  raw_s <- sub("[[:space:]]+\\(.*$", "", raw_s)
  raw_s <- sub("[[:space:]]+[A-Z][A-Za-z.-]*(\\.[[:space:]]*[A-Z][A-Za-z.-]*)*$", "", raw_s)
  foc_toks <- strsplit(trimws(as.character(focal_taxon)), "[[:space:]]+")[[1L]]
  if (length(foc_toks) >= 2L) raw_s <- sub(sprintf("^%s[[:space:]]+%s[[:space:]]+", foc_toks[1L], foc_toks[2L]), "", raw_s, ignore.case = TRUE)
  trimws(raw_s)
}

.infra_icn_plotmath_str_s06b <- function(short_nm, suffix = "", bold = FALSE) {
  esc_s <- function(x) gsub('"', '\\"', gsub("\\\\", "\\\\\\\\", as.character(x), fixed = TRUE), fixed = TRUE)
  w_it <- function(x) sprintf('%s("%s")', if (isTRUE(bold)) "bolditalic" else "italic", esc_s(x))
  w_rm <- function(x) if (isTRUE(bold)) sprintf('bold("%s")', esc_s(x)) else sprintf('"%s"', esc_s(x))
  s <- trimws(as.character(short_nm)); suf <- as.character(suffix)
  if (grepl("^(var\\.|subsp\\.|ssp\\.|f\\.)[[:space:]]+[a-z-]+", s)) {
    rk <- sub("[[:space:]]+.*$", "", s); rest <- sub("^(var\\.|subsp\\.|ssp\\.|f\\.)[[:space:]]+", "", s)
    ep <- sub("[[:space:]]+.*$", "", rest); tail_s <- if (grepl("[[:space:]]", rest)) sub("^[a-z-]+", "", rest) else ""
    parts <- c(w_rm(paste0(rk, " ")), w_it(ep), if (nzchar(tail_s)) w_rm(tail_s), if (nzchar(suf)) w_rm(suf))
    return(sprintf("paste(%s)", paste(parts, collapse = ", ")))
  }
  if (!grepl("^(Unassigned|Unknown|Other|Sympatric|Typical)", s, ignore.case = TRUE) &&
      grepl("^[A-Z][a-z.]*[[:space:]]+[a-z-]+", s) && exists(".icn_taxon_plotmath_str", mode = "function")) {
    base_pm <- .icn_taxon_plotmath_str(s, bold_all = isTRUE(bold))
    return(if (nzchar(suf)) sprintf("paste(%s, %s)", base_pm, w_rm(suf)) else base_pm)
  }
  w_rm(paste0(s, suf))
}

.infra_parse_expr_vec_s06b <- function(pm_strs, fallback_strs) {
  as.expression(lapply(seq_along(pm_strs), function(i) tryCatch(parse(text = pm_strs[i])[[1L]], error = function(e) fallback_strs[i])))
}

.build_s06b_palette_ctx <- function(sub_a, focal_taxon, has_unassigned = TRUE) {
  foc_toks <- strsplit(trimws(as.character(focal_taxon)), "[[:space:]]+")[[1L]]
  sp_ep <- if (length(foc_toks) >= 2L) foc_toks[2L] else "typica"
  aut_key <- sprintf("var. %s (typical)", sp_ep)
  aut_pm <- .infra_icn_plotmath_str_s06b(sprintf("var. %s", sp_ep), suffix = " (typical)", bold = FALSE)
  c_can <- if ("canonical_concept" %in% names(sub_a)) as.character(sub_a$canonical_concept) else rep("", nrow(sub_a))
  c_rec <- as.character(sub_a$recommended_packera_var_name)
  var_shorts <- make.unique(vapply(seq_len(nrow(sub_a)), function(i) .clean_infra_short_s06b(c_can[i], c_rec[i], focal_taxon), character(1)), sep = " #")
  var_cols_pool <- c("#D55E00", "#009E73", "#CC79A7", "#E69F00", "#332288", "#44AA99", "#882255", "#56B4E9")
  var_shps_pool <- c(2L, 0L, 5L, 6L, 12L, 9L, 10L, 13L)
  keys <- c(aut_key, var_shorts)
  cols <- c("#0072B2", var_cols_pool[seq_len(length(var_shorts))])
  shps <- c(1L, var_shps_pool[seq_len(length(var_shorts))])
  pms <- c(aut_pm, vapply(var_shorts, function(vs) .infra_icn_plotmath_str_s06b(vs, "", FALSE), character(1)))
  unass_key <- if (nrow(sub_a) == 1L) "Unassigned sympatric (map p \u2265 0.90)" else "Unassigned sympatric"
  if (isTRUE(has_unassigned)) {
    keys <- c(keys, unass_key)
    cols <- c(cols, if (nrow(sub_a) == 1L) "#009E73" else "#64748B")
    shps <- c(shps, if (nrow(sub_a) == 1L) 0L else 3L)
    pms <- c(pms, .infra_icn_plotmath_str_s06b(unass_key, "", FALSE))
  }
  names(cols) <- keys; names(shps) <- keys
  exprs <- .infra_parse_expr_vec_s06b(pms, keys); names(exprs) <- keys
  list(aut_key = aut_key, lead_key = var_shorts[1L], var_keys = var_shorts, unass_key = unass_key, levels = keys, colors = cols, shapes = shps, exprs = exprs, sp_ep = sp_ep)
}

render_infraspecific_resurrection_png <- function(df, audit_df, res_list, key_all, focal_taxon, out_png) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function") || nrow(audit_df) == 0L) return(invisible(NULL))
  eval_idx <- which(is.finite(audit_df$min_group_oof_recall))
  if (length(eval_idx) == 0L) return(invisible(NULL))

  sp_vs <- c("Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species")
  var_vs <- c("Retain_Recognized_Variety", "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety")
  pend_vs <- c("Retain_Recognized_Variety_Pending_Evidence")
  .pick_conf_s06b <- function(tbl, idx, is_sp) {
    c20 <- if (!is_sp && "conformal_singleton_sep_rate_a20" %in% names(tbl)) suppressWarnings(as.numeric(tbl$conformal_singleton_sep_rate_a20[idx])) else NA_real_
    c10 <- if ("conformal_singleton_sep_rate" %in% names(tbl)) suppressWarnings(as.numeric(tbl$conformal_singleton_sep_rate[idx])) else NA_real_
    if (is.finite(c20)) list(val = c20, alpha_lbl = "\u03b1=0.20") else if (is.finite(c10)) list(val = c10, alpha_lbl = "\u03b1=0.10") else list(val = NA_real_, alpha_lbl = "")
  }
  v_rk <- ifelse(audit_df$taxonomic_verdict[eval_idx] %in% sp_vs, 4L,
                 ifelse(audit_df$taxonomic_verdict[eval_idx] %in% var_vs, 3L,
                        ifelse(audit_df$taxonomic_verdict[eval_idx] %in% pend_vs, 2L, 1L)))
  m_tie <- vapply(eval_idx, function(ii) {
    pk <- .pick_conf_s06b(audit_df, ii, as.character(audit_df$taxonomic_verdict[ii]) %in% sp_vs)
    if (is.finite(pk$val)) pk$val else as.numeric(audit_df$min_group_oof_recall[ii])
  }, numeric(1))
  eval_ord <- eval_idx[order(-v_rk, -m_tie, -audit_df$min_group_oof_recall[eval_idx], -audit_df$n_cand_anchors[eval_idx])]
  sub_a <- utils::head(audit_df[eval_ord, , drop = FALSE], 8L)

  lead_i <- eval_ord[1L]; lead_cid <- as.character(audit_df$concept_id[lead_i])
  lead_pd <- res_list[[lead_cid]]$plot_data; lead_lbl <- as.character(audit_df$recommended_packera_var_name[lead_i])
  has_usym_any <- !is.null(lead_pd) && length(lead_pd$idx_usym) > 0L && any(is.finite(lead_pd$scores[lead_pd$idx_usym]))
  pctx <- .build_s06b_palette_ctx(sub_a, focal_taxon, has_unassigned = has_usym_any)
  nonneg_y_breaks <- function(lim) { b <- pretty(lim); b[b >= 0] }

  # Panel A: OOF PU Discriminant Density (Autonym vs Lead Variety + Unassigned Rug)
  p1 <- NULL
  if (!is.null(lead_pd)) {
    cat_v <- if ("catalogNumber" %in% names(df)) as.character(df$catalogNumber) else rep("", nrow(df))
    idx_plot <- c(lead_pd$idx_ss, lead_pd$idx_cand, lead_pd$idx_usym)
    grp_plot <- c(rep(pctx$aut_key, length(lead_pd$idx_ss)), rep(pctx$lead_key, length(lead_pd$idx_cand)), rep(pctx$unass_key, length(lead_pd$idx_usym)))
    sc_plot <- lead_pd$scores[idx_plot]; is_typ_p <- cat_v[idx_plot] %in% c(lead_pd$cand_type_cats, lead_pd$hom_type_cats)
    ok_a <- is.finite(sc_plot)
    if (sum(ok_a) >= 8L) {
      lvls_a <- intersect(c(pctx$aut_key, pctx$lead_key, pctx$unass_key), unique(grp_plot[ok_a]))
      dfa <- data.frame(score = pmax(-8.0, pmin(8.0, sc_plot[ok_a])), group = factor(grp_plot[ok_a], levels = lvls_a), rug_slot = match(grp_plot[ok_a], lvls_a), is_type = is_typ_p[ok_a], stringsAsFactors = FALSE)
      dfa_dens <- dfa[dfa$group != pctx$unass_key, , drop = FALSE]
      med_ss <- stats::median(dfa_dens$score[dfa_dens$group == pctx$aut_key], na.rm = TRUE)
      med_cd <- stats::median(dfa_dens$score[dfa_dens$group == pctx$lead_key], na.rm = TRUE)
      lead_pk <- .pick_conf_s06b(audit_df, lead_i, as.character(audit_df$taxonomic_verdict[lead_i]) %in% sp_vs)
      lead_conf <- lead_pk$val
      verd_short <- switch(
        as.character(audit_df$taxonomic_verdict[lead_i]),
        Elevate_to_Distinct_Species = "Elevate to Species",
        Resurrect_as_Distinct_Species = "Resurrect as Species",
        Retain_Recognized_Variety = "Retain Recognized Variety",
        Retain_Recognized_Variety_Pending_Evidence = "Retain Variety (Pending Evidence)",
        Resurrect_as_Valid_Variety = "Resurrect as Variety",
        Recognize_Valid_Variety = "Valid Variety",
        Reduce_to_Synonymy = "Reduce to Synonymy",
        Retain_in_Synonymy = "Retain in Synonymy",
        Data_Deficient_Maintain_Current_Status = "Data Deficient (Maintain Status)",
        "Data Deficient"
      )
      stat_sfx <- if (is.finite(lead_conf)) sprintf(" | Conformal (%s) = %.1f%% | OOF = %.1f%% (%s)", lead_pk$alpha_lbl, 100.0 * lead_conf, 100.0 * audit_df$min_group_oof_recall[lead_i], verd_short) else sprintf(" | Min OOF Recall = %.1f%% (%s)", 100.0 * audit_df$min_group_oof_recall[lead_i], verd_short)
      sub_a_pm <- sprintf('paste("Lead: ", %s)', .infra_icn_plotmath_str_s06b(pctx$lead_key, suffix = stat_sfx, bold = FALSE))
      sub_a_expr <- tryCatch(parse(text = sub_a_pm)[[1L]], error = function(e) paste0("Lead: ", pctx$lead_key, stat_sfx))

      p1 <- ggplot2::ggplot(dfa, ggplot2::aes(x = .data$score, color = .data$group, fill = .data$group)) +
        ggplot2::geom_hline(yintercept = 0.0, color = "#CBD5E1", linewidth = 0.45) +
        ggplot2::geom_vline(xintercept = 0.0, linetype = "dashed", color = "#475569", linewidth = 0.55) +
        ggplot2::geom_density(data = dfa_dens, alpha = 0.16, linewidth = 0.92, show.legend = FALSE) +
        ggplot2::geom_point(ggplot2::aes(y = -0.022 - 0.024 * .data$rug_slot, shape = .data$group), size = 1.85, stroke = 0.72, alpha = 0.78, fill = NA, show.legend = FALSE, position = ggplot2::position_jitter(height = 0.006, width = 0.0, seed = 42L)) +
        ggplot2::scale_color_manual(values = pctx$colors, guide = "none") + ggplot2::scale_fill_manual(values = pctx$colors, guide = "none") + ggplot2::scale_shape_manual(values = pctx$shapes, guide = "none") +
        ggplot2::scale_y_continuous(breaks = nonneg_y_breaks) +
        ggplot2::labs(title = "A. Out-of-Fold PU Discriminant Density", subtitle = sub_a_expr, x = "Out-of-Fold Multi-Organ Log-Odds Score (0 = Equal-Prior Boundary)", y = "Kernel Density") +
        .open_theme_s06b(base_size = 10.4)
      if (is.finite(med_ss)) p1 <- p1 + ggplot2::geom_vline(xintercept = med_ss, linetype = "dotted", color = pctx$colors[[pctx$aut_key]], linewidth = 0.72)
      if (is.finite(med_cd)) p1 <- p1 + ggplot2::geom_vline(xintercept = med_cd, linetype = "dotted", color = pctx$colors[[pctx$lead_key]], linewidth = 0.72)
      if (any(dfa$is_type)) {
        dft <- dfa[dfa$is_type, , drop = FALSE]
        p1 <- p1 +
          ggplot2::geom_point(data = dft, ggplot2::aes(y = -0.022 - 0.024 * .data$rug_slot), shape = 1L, size = 4.2, stroke = 1.0, inherit.aes = TRUE, show.legend = FALSE) +
          ggplot2::geom_point(data = dft, ggplot2::aes(y = -0.022 - 0.024 * .data$rug_slot), shape = 5L, size = 2.3, stroke = 0.9, inherit.aes = TRUE, show.legend = FALSE)
      }
    }
  }
  if (is.null(p1)) p1 <- empty_packera_panel_gg("A. Out-of-Fold PU Discriminant Density", "Insufficient discriminant score samples", base_size = 10.4)

  # Panel B: Projected EPSG:5070 Albers Map Across All Evaluated Varieties (+ Autonym)
  p2 <- NULL
  if (!is.null(lead_pd) && requireNamespace("sf", quietly = TRUE)) {
    lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
    lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))
    cent_q <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & as.integer(df$is_centroid_or_inst_coord) == 1L) else rep(FALSE, nrow(df))
    cat_v <- if ("catalogNumber" %in% names(df)) as.character(df$catalogNumber) else rep("", nrow(df))
    all_cand_idx <- integer(0); all_type_cats <- as.character(lead_pd$hom_type_cats); map_rows <- list()
    for (ri in seq_len(nrow(sub_a))) {
      pd_r <- res_list[[as.character(sub_a$concept_id[ri])]]$plot_data
      if (is.null(pd_r) || length(pd_r$idx_cand) == 0L) next
      all_cand_idx <- c(all_cand_idx, pd_r$idx_cand)
      all_type_cats <- c(all_type_cats, as.character(pd_r$cand_type_cats), as.character(pd_r$hom_type_cats))
      map_rows[[length(map_rows) + 1L]] <- data.frame(idx = pd_r$idx_cand, group = rep(pctx$var_keys[ri], length(pd_r$idx_cand)), stringsAsFactors = FALSE)
    }
    ss_clean <- setdiff(lead_pd$idx_ss, unique(all_cand_idx))
    if (length(ss_clean) > 0L) map_rows[[length(map_rows) + 1L]] <- data.frame(idx = ss_clean, group = rep(pctx$aut_key, length(ss_clean)), stringsAsFactors = FALSE)
    if (nrow(sub_a) == 1L && length(lead_pd$idx_usym) > 0L) {
      hi_u <- lead_pd$idx_usym[is.finite(lead_pd$prob_cand[lead_pd$idx_usym]) & lead_pd$prob_cand[lead_pd$idx_usym] >= 0.90]
      if (length(hi_u) > 0L) map_rows[[length(map_rows) + 1L]] <- data.frame(idx = hi_u, group = rep(pctx$unass_key, length(hi_u)), stringsAsFactors = FALSE)
    }
    if (length(map_rows) > 0L) {
      mr_df <- do.call(rbind, map_rows)
      mr_df <- mr_df[is.finite(lat_v[mr_df$idx]) & is.finite(lon_v[mr_df$idx]) & !cent_q[mr_df$idx], , drop = FALSE]
      if (nrow(mr_df) >= 5L && exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
        dfb <- data.frame(lon = lon_v[mr_df$idx], lat = lat_v[mr_df$idx], group = factor(mr_df$group, levels = pctx$levels), is_type = cat_v[mr_df$idx] %in% unique(all_type_cats), stringsAsFactors = FALSE)
        bm_ctx <- build_na_projected_basemap_gg(dfb$lon, dfb$lat, target_crs = 5070L, geographic_scope = "auto")
        pts_p <- project_lonlat_points_r(dfb, bm_ctx, lon_col = "lon", lat_col = "lat")
        p2 <- bm_ctx$plot; grp_chr <- as.character(pts_p$group); grp_tab <- table(grp_chr)
        draw_ord <- names(grp_tab)[order(-as.integer(grp_tab), names(grp_tab) == pctx$lead_key)]
        for (gm in draw_ord) {
          sg <- pts_p[grp_chr == gm, , drop = FALSE]; ng <- nrow(sg)
          if (ng > 1100L) sg <- sg[unique(round(seq(1L, ng, length.out = 1100L))), , drop = FALSE]
          if (ng > 200L) {
            is_au <- identical(gm, pctx$aut_key)
            p2 <- p2 + ggplot2::geom_point(data = sg, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$group, shape = .data$group), size = if (is_au) 1.6 else 1.85, stroke = if (is_au) 0.62 else 0.72, alpha = if (is_au) 0.34 else 0.56, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
          } else {
            is_ld <- identical(gm, pctx$lead_key)
            p2 <- p2 +
              ggplot2::geom_point(data = sg, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 16L, size = if (is_ld) 3.25 else 3.05, color = "white", alpha = 0.80, inherit.aes = FALSE, show.legend = FALSE) +
              ggplot2::geom_point(data = sg, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$group, shape = .data$group), size = if (is_ld) 2.35 else 2.20, stroke = if (is_ld) 0.96 else 0.90, alpha = 0.94, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
          }
        }
        if (any(pts_p$is_type)) {
          dft_m <- pts_p[pts_p$is_type, , drop = FALSE]
          p2 <- p2 +
            ggplot2::geom_point(data = dft_m, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$group), shape = 1L, size = 4.3, stroke = 1.05, inherit.aes = FALSE, show.legend = FALSE) +
            ggplot2::geom_point(data = dft_m, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$group), shape = 5L, size = 2.3, stroke = 0.95, inherit.aes = FALSE, show.legend = FALSE)
        }
        leg_stub <- data.frame(map_x = NA_real_, map_y = NA_real_, group = factor(pctx$levels, levels = pctx$levels))
        leg_nrow <- if (length(pctx$levels) > 4L) 2L else 1L
        sub_b_txt <- sprintf("EPSG:5070 Albers (%d evaluated %s + typical%s)", nrow(sub_a), if (nrow(sub_a) == 1L) "variety" else "varieties", if (any(pts_p$is_type)) "; Double-ring = Type vouchers" else "")
        p2 <- p2 +
          ggplot2::geom_point(data = leg_stub, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$group, shape = .data$group), na.rm = TRUE, inherit.aes = FALSE, show.legend = TRUE) +
          ggplot2::scale_color_manual(values = pctx$colors, limits = pctx$levels, labels = pctx$exprs, drop = FALSE, name = "Infraspecific Taxa") +
          ggplot2::scale_shape_manual(values = pctx$shapes, limits = pctx$levels, labels = pctx$exprs, drop = FALSE, name = "Infraspecific Taxa") +
          ggplot2::guides(color = ggplot2::guide_legend(nrow = leg_nrow, byrow = TRUE, title.position = "top", override.aes = list(size = 2.7, stroke = 0.95, alpha = 1.0)), shape = ggplot2::guide_legend(nrow = leg_nrow, byrow = TRUE, title.position = "top")) +
          theme_plantmatics_pub(base_size = 10.4) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), plot.title.position = "plot", plot.margin = ggplot2::margin(3, 12, 3, 4)) +
          ggplot2::labs(title = "B. Evaluated Variety Distribution", subtitle = sub_b_txt, x = NULL, y = NULL)
      }
    }
  }
  if (is.null(p2)) p2 <- empty_packera_panel_gg("B. Evaluated Variety Distribution", "Insufficient non-centroid coordinates for Albers projection.", base_size = 10.4)

  # Panel C: Multi-Organ Standardized Effect Sizes on Lead Concept (Autonym vs Lead Variety)
  p3 <- NULL
  k_lead <- if (nrow(key_all) > 0L && "concept_id" %in% names(key_all)) key_all[key_all$concept_id == lead_cid, , drop = FALSE] else data.frame()
  if (!is.null(lead_pd) && nrow(k_lead) > 0L) {
    top_k <- utils::head(k_lead[k_lead$trait_name %in% names(df), , drop = FALSE], 6L); c_rows <- list()
    for (ri in seq_len(nrow(top_k))) {
      tr <- as.character(top_k$trait_name[ri]); vv <- suppressWarnings(as.numeric(df[[tr]]))
      idx_both <- c(lead_pd$idx_ss, lead_pd$idx_cand); ok_v <- is.finite(vv[idx_both]); if (sum(ok_v) < 6L) next
      med_all <- stats::median(vv[idx_both[ok_v]]); sc_all <- max(1.4826 * stats::mad(vv[idx_both[ok_v]], constant = 1.0), stats::sd(vv[idx_both[ok_v]]), 1e-6)
      star_s <- if (isTRUE(top_k$has_non_overlapping_iqr[ri])) " *" else ""
      lbl_t <- sprintf("%s (\u03b7\u00b2 = %.2f%s)", if (exists(".pretty_s06_axis_label", mode = "function")) .pretty_s06_axis_label(tr) else tr, top_k$eta_sq[ri], star_s)
      for (g_nm in c(pctx$aut_key, pctx$lead_key)) {
        ii <- if (identical(g_nm, pctx$aut_key)) lead_pd$idx_ss else lead_pd$idx_cand
        zv <- (vv[ii[is.finite(vv[ii])]] - med_all) / sc_all; if (length(zv) < 2L) next
        qs <- stats::quantile(zv, c(0.25, 0.50, 0.75), na.rm = TRUE)
        c_rows[[length(c_rows) + 1L]] <- data.frame(trait = lbl_t, group = g_nm, q25 = qs[1L], med = qs[2L], q75 = qs[3L], stringsAsFactors = FALSE)
      }
    }
    if (length(c_rows) > 0L) {
      dfc <- do.call(rbind, c_rows)
      dfc$trait <- factor(dfc$trait, levels = rev(unique(dfc$trait))); dfc$group <- factor(dfc$group, levels = c(pctx$aut_key, pctx$lead_key))
      p3 <- ggplot2::ggplot(dfc, ggplot2::aes(x = .data$med, y = .data$trait, color = .data$group, shape = .data$group)) +
        ggplot2::geom_vline(xintercept = 0.0, linetype = "dotted", color = "#64748B", linewidth = 0.52) +
        ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$q25, xmax = .data$q75), orientation = "y", width = 0.22, linewidth = 0.80, position = ggplot2::position_dodge(width = 0.45)) +
        ggplot2::geom_point(size = 2.5, stroke = 0.92, fill = NA, position = ggplot2::position_dodge(width = 0.45)) +
        ggplot2::scale_color_manual(values = pctx$colors, guide = "none") + ggplot2::scale_shape_manual(values = pctx$shapes, guide = "none") +
        ggplot2::labs(title = "C. Multi-Organ Diagnostic Key Characters", subtitle = "Lead contrast robust Z median & IQR (* = non-overlapping IQR)", x = "Standardized Trait Offset (Robust Z)", y = NULL) +
        .open_theme_s06b(base_size = 10.4)
    }
  }
  if (is.null(p3)) p3 <- empty_packera_panel_gg("C. Multi-Organ Diagnostic Key Characters", "Insufficient diagnostic trait contrasts", base_size = 10.4)

  # Panel D: Wettstein Resurrection Scorecard Across All Evaluated Historical Concepts
  sc_rows <- list(); y_keys <- character(nrow(sub_a)); y_pms <- character(nrow(sub_a))
  st_nms <- c("1. Conformal", "2. Niche 1-D", "3. Biogeo Sort", "4. Phenology", "5. Cyto / gdi")
  for (ri in seq_len(nrow(sub_a))) {
    v_str <- as.character(sub_a$taxonomic_verdict[ri]); is_pass <- v_str %in% c(sp_vs, var_vs, pend_vs)
    v_short <- switch(
      v_str,
      Elevate_to_Distinct_Species = "[ELEVATE SP.]",
      Resurrect_as_Distinct_Species = "[RESURRECT SP.]",
      Retain_Recognized_Variety = "[RETAIN VAR.]",
      Retain_Recognized_Variety_Pending_Evidence = "[RETAIN / PENDING]",
      Resurrect_as_Valid_Variety = "[RESURRECT VAR.]",
      Recognize_Valid_Variety = "[VALID VAR.]",
      Reduce_to_Synonymy = "[REDUCE TO SYN.]",
      Retain_in_Synonymy = "[RETAIN SYN.]",
      Data_Deficient_Maintain_Current_Status = "[DEFICIENT / KEEP]",
      "[DEFICIENT]"
    )
    sfx_d <- sprintf(" %s (n=%d)", v_short, as.integer(sub_a$n_cand_anchors[ri]))
    y_keys[ri] <- paste0(pctx$var_keys[ri], sfx_d); y_pms[ri] <- .infra_icn_plotmath_str_s06b(pctx$var_keys[ri], suffix = sfx_d, bold = is_pass)
    ed_sup <- if (is.finite(sub_a$d_edaph[ri])) max(0.0, min(1.0, 1.0 - sub_a$d_edaph[ri])) else NA_real_
    bg_sup <- if (is.finite(sub_a$ecoregion_sorting_purity[ri])) sub_a$ecoregion_sorting_purity[ri] else NA_real_
    ph_sup <- if (is.finite(sub_a$abs_delta_hopkins_doy[ri])) min(1.0, sub_a$abs_delta_hopkins_doy[ri] / 21.0) else NA_real_
    gn_sup <- if (isTRUE(sub_a$has_cytotype_barrier[ri])) 1.0 else if (is.finite(sub_a$median_coalescent_gdi[ri])) sub_a$median_coalescent_gdi[ri] else NA_real_
    pk_ri <- .pick_conf_s06b(sub_a, ri, v_str %in% sp_vs)
    m_sup <- if (is.finite(pk_ri$val)) pk_ri$val else sub_a$min_group_oof_recall[ri]
    vals <- c(m_sup, ed_sup, bg_sup, ph_sup, gn_sup)
    for (si in seq_along(st_nms)) {
      vv_s <- vals[si]; t_col <- if (!is.finite(vv_s)) "#64748B" else if (vv_s <= 0.50) "#FFFFFF" else "#0F172A"
      sc_rows[[length(sc_rows) + 1L]] <- data.frame(concept = y_keys[ri], stream = factor(st_nms[si], levels = st_nms), val = vv_s, txt = if (is.finite(vv_s)) sprintf("%.0f%%", 100.0 * vv_s) else "N/A", txt_col = t_col, stringsAsFactors = FALSE)
    }
  }
  dfd <- do.call(rbind, sc_rows); dfd$concept <- factor(dfd$concept, levels = rev(y_keys))
  y_expr_map <- .infra_parse_expr_vec_s06b(rev(y_pms), rev(y_keys)); names(y_expr_map) <- rev(y_keys)
  y_exp_pad <- if (nrow(sub_a) == 1L) c(1.15, 1.15) else if (nrow(sub_a) == 2L) c(0.65, 0.65) else c(0.08, 0.08)

  p4 <- ggplot2::ggplot(dfd, ggplot2::aes(x = .data$stream, y = .data$concept, fill = .data$val)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.75) +
    ggplot2::geom_text(ggplot2::aes(label = .data$txt, color = .data$txt_col), size = 3.15, fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_viridis_c(option = "cividis", limits = c(0.0, 1.0), breaks = c(0.0, 0.5, 1.0), labels = c("0%", "50%", "100%"), na.value = "#F1F5F9", name = "Support", guide = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = grid::unit(3.2, "cm"), barheight = grid::unit(0.32, "cm"))) +
    ggplot2::scale_y_discrete(labels = y_expr_map, expand = ggplot2::expansion(add = y_exp_pad)) + ggplot2::scale_x_discrete(expand = c(0.02, 0.02)) +
    ggplot2::labs(title = "D. Infraspecific & Basionym Audit Scorecard", subtitle = "Rank-stratified conformal (\u03b1=0.20 var / 0.10 sp) & non-clinal morph + eco/RI", x = NULL, y = NULL) +
    theme_plantmatics_pub(base_size = 10.4) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 18, hjust = 1, size = 9.1), axis.text.y = ggplot2::element_text(size = 9.0, color = "#0F172A"))

  if (requireNamespace("patchwork", quietly = TRUE)) {
    has_pw_free <- exists("free", envir = asNamespace("patchwork"), mode = "function")
    p1_u <- if (has_pw_free) patchwork::free(p1, type = "panel", side = "l") else p1
    p3_u <- if (has_pw_free) patchwork::free(p3, type = "label", side = "b") else p3
    hdr_inf <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Infraspecific & Historical Basionym Audit: ", lead_lbl, "", bold_all = TRUE) else paste0("Infraspecific & Historical Basionym Audit: ", lead_lbl)
    comb <- (p1_u + p2) / (p3_u + p4) + patchwork::plot_layout(guides = "collect", heights = c(1.06, 1.0)) +
      patchwork::plot_annotation(title = hdr_inf, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0))) &
      ggplot2::theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = grid::unit(0.45, "cm"), legend.title = ggplot2::element_text(face = "bold", size = 9.2), legend.text = ggplot2::element_text(size = 9.0))
    save_packera_png_300(comb, out_png, width = 14.8, height = 11.2, dpi = 300L)
  } else save_packera_png_300(p1, out_png, width = 7.5, height = 5.6, dpi = 300L)
  invisible(out_png)
}
