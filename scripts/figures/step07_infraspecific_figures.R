if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07_infraspecific_figures.R
# 4-Panel 300-DPI PNG Stage 6B Historical Infraspecific & Heterotypic Resurrection
# Publication Plate (`Figure_Infraspecific_Resurrection_<Focal_Taxon>.png`):
#   Panel A: OOF Discriminant Score Density (Sensu Stricto vs Candidate Anchors
#            vs Sympatric PU Query Projections; double-ringed Types)
#   Panel B: Centroid-Quarantined US + Canada EPSG:5070 Albers Map of Anchors,
#            Types, and High-Posterior PU Demes
#   Panel C: Multi-Organ Standardized Effect Sizes (Robust Z Median + IQR)
#   Panel D: 5-Stream Wettstein Resurrection Scorecard & Taxonomic Verdicts
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

render_infraspecific_resurrection_png <- function(df, audit_df, res_list, key_all, focal_taxon, out_png) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) return(invisible(NULL))
  if (nrow(audit_df) == 0L) return(invisible(NULL))

  eval_idx <- which(is.finite(audit_df$min_group_oof_recall))
  if (length(eval_idx) == 0L) return(invisible(NULL))

  # Select top evaluated concept (prioritizing Resurrect / Valid_Variety, then highest OOF recall)
  v_rk <- ifelse(audit_df$taxonomic_verdict[eval_idx] == "Resurrect_as_Distinct_Species", 3L,
                 ifelse(audit_df$taxonomic_verdict[eval_idx] == "Recognize_Valid_Variety", 2L, 1L))
  lead_i <- eval_idx[order(-v_rk, -audit_df$min_group_oof_recall[eval_idx])[1L]]
  lead_cid <- as.character(audit_df$concept_id[lead_i])
  lead_pd <- res_list[[lead_cid]]$plot_data
  lead_lbl <- as.character(audit_df$recommended_packera_var_name[lead_i])

  pal_grp <- c(
    "Sensu Stricto (P_ss)" = "#0072B2",
    "Candidate Anchor (P_cand)" = "#D55E00",
    "Sympatric PU Query (U_sym)" = "#009E73"
  )

  # Panel A: OOF Discriminant Logit Density + Double-Ringed Types
  p1 <- NULL
  if (!is.null(lead_pd)) {
    cat_v <- if ("catalogNumber" %in% names(df)) as.character(df$catalogNumber) else rep("", nrow(df))
    idx_plot <- c(lead_pd$idx_ss, lead_pd$idx_cand, lead_pd$idx_usym)
    grp_plot <- c(
      rep("Sensu Stricto (P_ss)", length(lead_pd$idx_ss)),
      rep("Candidate Anchor (P_cand)", length(lead_pd$idx_cand)),
      rep("Sympatric PU Query (U_sym)", length(lead_pd$idx_usym))
    )
    sc_plot <- lead_pd$scores[idx_plot]
    is_typ_p <- cat_v[idx_plot] %in% c(lead_pd$cand_type_cats, lead_pd$hom_type_cats)
    ok_a <- is.finite(sc_plot)
    if (sum(ok_a) >= 8L) {
      dfa <- data.frame(
        score = pmax(-8.0, pmin(8.0, sc_plot[ok_a])),
        group = factor(grp_plot[ok_a], levels = names(pal_grp)),
        is_type = is_typ_p[ok_a],
        stringsAsFactors = FALSE
      )
      p1 <- ggplot2::ggplot(dfa, ggplot2::aes(x = .data$score, color = .data$group, fill = .data$group)) +
        ggplot2::geom_vline(xintercept = 0.0, linetype = "dashed", color = "#555555", linewidth = 0.5) +
        ggplot2::geom_density(data = dfa[dfa$group != "Sympatric PU Query (U_sym)", , drop = FALSE], alpha = 0.16, linewidth = 0.85) +
        ggplot2::geom_point(
          ggplot2::aes(y = -0.02 - 0.025 * as.numeric(.data$group), shape = .data$group),
          size = 1.75, stroke = 0.7, alpha = 0.85,
          position = ggplot2::position_jitter(height = 0.007, width = 0.0, seed = 42L)
        ) +
        ggplot2::scale_color_manual(values = pal_grp, name = "PU Cohort Pool") +
        ggplot2::scale_fill_manual(values = pal_grp, name = "PU Cohort Pool") +
        ggplot2::scale_shape_manual(values = c("Sensu Stricto (P_ss)" = 1L, "Candidate Anchor (P_cand)" = 2L, "Sympatric PU Query (U_sym)" = 0L), name = "PU Cohort Pool") +
        ggplot2::labs(
          title = sprintf("A. PU Discriminant Axis: %s", lead_lbl),
          subtitle = sprintf("Min OOF Recall = %.1f%% | Verdict: %s", 100.0 * audit_df$min_group_oof_recall[lead_i], gsub("_", " ", audit_df$taxonomic_verdict[lead_i])),
          x = "Out-of-Fold Multi-Organ Log-Odds Score (0 = Equal-Prior Boundary)",
          y = "Kernel Density"
        ) +
        theme_packera_pub(base_size = 9.0)
      if (any(dfa$is_type)) {
        dft <- dfa[dfa$is_type, , drop = FALSE]
        p1 <- p1 +
          ggplot2::geom_point(data = dft, ggplot2::aes(y = -0.02 - 0.025 * as.numeric(.data$group)), shape = 1L, size = 4.2, stroke = 1.0, inherit.aes = TRUE, show.legend = FALSE) +
          ggplot2::geom_point(data = dft, ggplot2::aes(y = -0.02 - 0.025 * as.numeric(.data$group)), shape = 5L, size = 2.4, stroke = 0.9, inherit.aes = TRUE, show.legend = FALSE)
      }
    }
  }
  if (is.null(p1)) {
    p1 <- ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = "A. PU Discriminant Axis")
  }

  # Panel B: EPSG:5070 Albers Map of P_ss, P_cand, Double-Ringed Types, and High-Posterior PU Demes
  p2 <- NULL
  if (!is.null(lead_pd) && requireNamespace("sf", quietly = TRUE)) {
    lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
    lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))
    cent_q <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & as.integer(df$is_centroid_or_inst_coord) == 1L) else rep(FALSE, nrow(df))
    cat_v <- if ("catalogNumber" %in% names(df)) as.character(df$catalogNumber) else rep("", nrow(df))
    hi_u <- lead_pd$idx_usym[is.finite(lead_pd$prob_cand[lead_pd$idx_usym]) & lead_pd$prob_cand[lead_pd$idx_usym] >= 0.90]
    m_idx <- c(lead_pd$idx_ss, lead_pd$idx_cand, hi_u)
    m_role <- c(
      rep("Sensu Stricto (P_ss)", length(lead_pd$idx_ss)),
      rep("Candidate Anchor (P_cand)", length(lead_pd$idx_cand)),
      rep("Sympatric PU Query (U_sym)", length(hi_u))
    )
    ok_ll <- is.finite(lat_v[m_idx]) & is.finite(lon_v[m_idx]) & !cent_q[m_idx]
    if (sum(ok_ll) >= 5L) {
      dfb <- data.frame(
        lon = lon_v[m_idx[ok_ll]], lat = lat_v[m_idx[ok_ll]],
        group = factor(m_role[ok_ll], levels = names(pal_grp)),
        is_type = cat_v[m_idx[ok_ll]] %in% c(lead_pd$cand_type_cats, lead_pd$hom_type_cats),
        stringsAsFactors = FALSE
      )
      pts_sf <- sf::st_transform(sf::st_as_sf(dfb, coords = c("lon", "lat"), crs = 4326L), 5070L)
      xy <- sf::st_coordinates(pts_sf)
      dfb$X <- xy[, 1L]; dfb$Y <- xy[, 2L]
      xr <- range(dfb$X); yr <- range(dfb$Y)
      pad_x <- max(120000.0, 0.18 * diff(xr)); pad_y <- max(120000.0, 0.18 * diff(yr))
      bm <- if (exists("build_us_canada_basemap_layers", mode = "function")) {
        tryCatch(build_us_canada_basemap_layers(xlim_5070 = c(xr[1L] - pad_x, xr[2L] + pad_x), ylim_5070 = c(yr[1L] - pad_y, yr[2L] + pad_y)), error = function(e) list())
      } else list()
      p2 <- ggplot2::ggplot() +
        bm +
        ggplot2::geom_point(data = dfb, ggplot2::aes(x = .data$X, y = .data$Y, color = .data$group, shape = .data$group), size = 1.9, stroke = 0.75, alpha = 0.88) +
        ggplot2::scale_color_manual(values = pal_grp, guide = "none") +
        ggplot2::scale_shape_manual(values = c("Sensu Stricto (P_ss)" = 1L, "Candidate Anchor (P_cand)" = 2L, "Sympatric PU Query (U_sym)" = 0L), guide = "none") +
        ggplot2::coord_sf(crs = sf::st_crs(5070L), xlim = c(xr[1L] - pad_x, xr[2L] + pad_x), ylim = c(yr[1L] - pad_y, yr[2L] + pad_y), expand = FALSE) +
        ggplot2::labs(
          title = "B. Geographic Cohesion & High-Posterior PU Demes",
          subtitle = "EPSG:5070 Albers (centroid-quarantined; double-ring = Type)",
          x = NULL, y = NULL
        ) +
        theme_packera_pub(base_size = 9.0)
      if (any(dfb$is_type)) {
        dft_m <- dfb[dfb$is_type, , drop = FALSE]
        p2 <- p2 +
          ggplot2::geom_point(data = dft_m, ggplot2::aes(x = .data$X, y = .data$Y, color = .data$group), shape = 1L, size = 4.2, stroke = 1.0, show.legend = FALSE) +
          ggplot2::geom_point(data = dft_m, ggplot2::aes(x = .data$X, y = .data$Y, color = .data$group), shape = 5L, size = 2.3, stroke = 0.9, show.legend = FALSE)
      }
    }
  }
  if (is.null(p2)) {
    p2 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient non-centroid coordinates for Albers projection.", size = 3.1) +
      ggplot2::theme_void() + ggplot2::labs(title = "B. Geographic Cohesion & High-Posterior PU Demes")
  }

  # Panel C: Multi-Organ Standardized Effect Sizes on Lead Concept
  p3 <- NULL
  k_lead <- if (nrow(key_all) > 0L && "concept_id" %in% names(key_all)) key_all[key_all$concept_id == lead_cid, , drop = FALSE] else data.frame()
  if (!is.null(lead_pd) && nrow(k_lead) > 0L) {
    top_k <- utils::head(k_lead[k_lead$trait_name %in% names(df), , drop = FALSE], 6L)
    c_rows <- list()
    for (ri in seq_len(nrow(top_k))) {
      tr <- as.character(top_k$trait_name[ri])
      vv <- suppressWarnings(as.numeric(df[[tr]]))
      idx_both <- c(lead_pd$idx_ss, lead_pd$idx_cand)
      ok_v <- is.finite(vv[idx_both])
      if (sum(ok_v) < 6L) next
      med_all <- stats::median(vv[idx_both[ok_v]])
      sc_all <- max(1.4826 * stats::mad(vv[idx_both[ok_v]], constant = 1.0), stats::sd(vv[idx_both[ok_v]]), 1e-6)
      star_s <- if (isTRUE(top_k$has_non_overlapping_iqr[ri])) " *" else ""
      lbl_t <- sprintf("%s (eta2=%.2f%s)", if (exists(".pretty_s06_axis_label", mode = "function")) .pretty_s06_axis_label(tr) else tr, top_k$eta_sq[ri], star_s)
      for (g_nm in c("Sensu Stricto (P_ss)", "Candidate Anchor (P_cand)")) {
        ii <- if (g_nm == "Sensu Stricto (P_ss)") lead_pd$idx_ss else lead_pd$idx_cand
        zv <- (vv[ii[is.finite(vv[ii])]] - med_all) / sc_all
        if (length(zv) < 2L) next
        qs <- stats::quantile(zv, c(0.25, 0.50, 0.75), na.rm = TRUE)
        c_rows[[length(c_rows) + 1L]] <- data.frame(trait = lbl_t, group = g_nm, q25 = qs[1L], med = qs[2L], q75 = qs[3L], stringsAsFactors = FALSE)
      }
    }
    if (length(c_rows) > 0L) {
      dfc <- do.call(rbind, c_rows)
      dfc$trait <- factor(dfc$trait, levels = rev(unique(dfc$trait)))
      dfc$group <- factor(dfc$group, levels = c("Sensu Stricto (P_ss)", "Candidate Anchor (P_cand)"))
      p3 <- ggplot2::ggplot(dfc, ggplot2::aes(x = .data$med, y = .data$trait, color = .data$group, shape = .data$group)) +
        ggplot2::geom_vline(xintercept = 0.0, linetype = "dotted", color = "#888888", linewidth = 0.45) +
        ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$q25, xmax = .data$q75), height = 0.22, linewidth = 0.7, position = ggplot2::position_dodge(width = 0.45)) +
        ggplot2::geom_point(size = 2.3, stroke = 0.85, position = ggplot2::position_dodge(width = 0.45)) +
        ggplot2::scale_color_manual(values = pal_grp, guide = "none") +
        ggplot2::scale_shape_manual(values = c("Sensu Stricto (P_ss)" = 1L, "Candidate Anchor (P_cand)" = 2L), guide = "none") +
        ggplot2::labs(
          title = "C. Multi-Organ Diagnostic Key Characters",
          subtitle = "Robust Z median & IQR (* = non-overlapping 25th-75th IQR)",
          x = "Standardized Trait Offset (Robust Z)", y = NULL
        ) +
        theme_packera_pub(base_size = 9.0)
    }
  }
  if (is.null(p3)) {
    p3 <- ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = "C. Multi-Organ Diagnostic Key Characters")
  }

  # Panel D: Wettstein Resurrection Scorecard Across All Evaluated Historical Concepts
  sub_a <- audit_df[eval_idx, , drop = FALSE]
  sub_a <- sub_a[seq_len(min(8L, nrow(sub_a))), , drop = FALSE]
  sc_rows <- list()
  for (ri in seq_len(nrow(sub_a))) {
    c_short <- sub("^Packera[[:space:]]+[a-z-]+[[:space:]]+", "", as.character(sub_a$recommended_packera_var_name[ri]))
    v_short <- switch(
      as.character(sub_a$taxonomic_verdict[ri]),
      Resurrect_as_Distinct_Species = "[SPECIES]",
      Recognize_Valid_Variety = "[VALID VAR.]",
      Retain_in_Synonymy = "[SYNONYM]",
      "[DEFICIENT]"
    )
    y_lbl <- sprintf("%s %s (n=%d)", c_short, v_short, sub_a$n_cand_anchors[ri])
    ed_sup <- if (is.finite(sub_a$d_edaph[ri])) max(0.0, min(1.0, 1.0 - sub_a$d_edaph[ri])) else NA_real_
    bg_sup <- if (is.finite(sub_a$ecoregion_sorting_purity[ri])) sub_a$ecoregion_sorting_purity[ri] else NA_real_
    ph_sup <- if (is.finite(sub_a$abs_delta_hopkins_doy[ri])) min(1.0, sub_a$abs_delta_hopkins_doy[ri] / 21.0) else NA_real_
    gn_sup <- if (isTRUE(sub_a$has_cytotype_barrier[ri])) 1.0 else if (is.finite(sub_a$median_coalescent_gdi[ri])) sub_a$median_coalescent_gdi[ri] else NA_real_
    vals <- c(sub_a$min_group_oof_recall[ri], ed_sup, bg_sup, ph_sup, gn_sup)
    st_nms <- c("1. Morph OOF", "2. Niche 1-D", "3. Biogeo Sort", "4. Phenology", "5. Cyto/GDI")
    for (si in seq_along(st_nms)) {
      sc_rows[[length(sc_rows) + 1L]] <- data.frame(
        concept = y_lbl, stream = factor(st_nms[si], levels = st_nms),
        val = vals[si], txt = if (is.finite(vals[si])) sprintf("%.0f%%", 100.0 * vals[si]) else "NA",
        stringsAsFactors = FALSE
      )
    }
  }
  dfd <- do.call(rbind, sc_rows)
  dfd$concept <- factor(dfd$concept, levels = rev(unique(dfd$concept)))
  p4 <- ggplot2::ggplot(dfd, ggplot2::aes(x = .data$stream, y = .data$concept, fill = .data$val)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = .data$txt), size = 2.7, color = "#111111") +
    ggplot2::scale_fill_gradient2(low = "#D9E6F2", mid = "#E69F00", high = "#009E73", midpoint = 0.60, limits = c(0.0, 1.0), na.value = "#EEEEEE", name = "Support") +
    ggplot2::labs(
      title = sprintf("D. Historical Resurrection Scorecard (%s)", focal_taxon),
      subtitle = "75% morph gate + ecological/biogeographic cohesion + reproductive isolation",
      x = NULL, y = NULL
    ) +
    theme_packera_pub(base_size = 8.8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))

  if (requireNamespace("patchwork", quietly = TRUE)) {
    comb <- (p1 + p2) / (p3 + p4) + patchwork::plot_layout(guides = "collect") &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8.0))
    save_packera_png_300(comb, out_png, width = 13.8, height = 10.6, dpi = 300L)
  } else {
    save_packera_png_300(p1, out_png, width = 7.5, height = 5.6, dpi = 300L)
  }
  invisible(out_png)
}
