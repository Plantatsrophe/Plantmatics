if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists(".is_step07_centroid_coord", mode = "function")) {
  .is_step07_centroid_coord <- function(df) {
    n <- nrow(df); if (n == 0L) return(logical(0))
    if (!("is_centroid_or_inst_coord" %in% names(df))) return(rep(FALSE, n))
    raw_c <- df$is_centroid_or_inst_coord
    c_flag <- if (is.logical(raw_c)) !is.na(raw_c) & raw_c
    else if (is.numeric(raw_c) || is.integer(raw_c)) !is.na(raw_c) & (raw_c != 0)
    else tolower(trimws(as.character(raw_c))) %in% c("1", "true", "t", "yes", "y")
    is_t <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n)
    if (exists(".identify_type_specimen_vec", mode = "function")) {
      ti <- .identify_type_specimen_vec(df)
      if (!is.null(ti$is_type_specimen) && length(ti$is_type_specimen) == n) {
        it2 <- as.logical(ti$is_type_specimen); it2[is.na(it2)] <- FALSE; is_t <- is_t | it2
      }
    }
    c_flag & !is_t
  }
}

render_step07b_complex_network_png <- function(
  complexes_df,
  affinity_mat,
  out_complex_path = "outputs/figures/fig07b_taxon_complex_delimitation_network.png",
  min_affinity = 0.03,
  voucher_df = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (!is.null(out_complex_path) && nzchar(out_complex_path)) dirname(out_complex_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  cdf <- as.data.frame(complexes_df, stringsAsFactors = FALSE)
  W <- as.matrix(affinity_mat)
  is_deme_net <- FALSE
  if ((nrow(cdf) <= 1L || nrow(W) <= 1L) && !is.null(voucher_df) && is.data.frame(voucher_df) && nrow(voucher_df) >= 6L) {
    is_cent_v <- .is_step07_centroid_coord(voucher_df)
    vdf_d <- voucher_df[!is_cent_v, , drop = FALSE]
    if (nrow(vdf_d) >= 6L) {
      deme_v <- if ("population_deme_id" %in% names(vdf_d) && sum(!is.na(vdf_d$population_deme_id) & nzchar(as.character(vdf_d$population_deme_id))) >= 6L) {
        as.character(vdf_d$population_deme_id)
      } else if ("stateProvince" %in% names(vdf_d) && length(unique(stats::na.omit(as.character(vdf_d$stateProvince)))) >= 2L) {
        as.character(vdf_d$stateProvince)
      } else {
        lat_d <- suppressWarnings(as.numeric(if ("decimalLatitude" %in% names(vdf_d)) vdf_d$decimalLatitude else vdf_d$latitude))
        lon_d <- suppressWarnings(as.numeric(if ("decimalLongitude" %in% names(vdf_d)) vdf_d$decimalLongitude else vdf_d$longitude))
        ifelse(is.finite(lat_d) & is.finite(lon_d), sprintf("%.1f,%.1f", round(lat_d, 1), round(lon_d, 1)), NA_character_)
      }
      vdf_d$.deme_lbl <- trimws(deme_v)
      vdf_d <- vdf_d[!is.na(vdf_d$.deme_lbl) & nzchar(vdf_d$.deme_lbl) & vdf_d$.deme_lbl != "NA", , drop = FALSE]
      d_tab <- sort(table(vdf_d$.deme_lbl), decreasing = TRUE)
      top_demes <- names(d_tab[d_tab >= 2L])
      if (length(top_demes) < 3L) top_demes <- names(d_tab)
      top_demes <- utils::head(top_demes, 12L)
      m_cols <- intersect(c("PC1", "PC2", "PC3", "ECT_PC1", "ECT_PC2", "AR_inv", "solidity", "can1", "can2"), names(vdf_d))
      m_cols <- m_cols[vapply(m_cols, function(cl) sum(is.finite(suppressWarnings(as.numeric(vdf_d[[cl]])))) >= 4L, logical(1))]
      if (length(top_demes) >= 3L && length(m_cols) >= 1L) {
        vdf_d <- vdf_d[vdf_d$.deme_lbl %in% top_demes, , drop = FALSE]
        M_d <- do.call(cbind, lapply(m_cols, function(cl) {
          vv <- suppressWarnings(as.numeric(vdf_d[[cl]])); vv[!is.finite(vv)] <- stats::median(vv, na.rm = TRUE)
          s_v <- stats::sd(vv); if (!is.finite(s_v) || s_v <= 1e-6) s_v <- 1.0
          (vv - mean(vv)) / s_v
        }))
        cent_mat <- do.call(rbind, lapply(top_demes, function(dm) colMeans(M_d[vdf_d$.deme_lbl == dm, , drop = FALSE], na.rm = TRUE)))
        rownames(cent_mat) <- top_demes; D_m <- as.matrix(stats::dist(cent_mat))
        sig_m <- max(stats::median(D_m[upper.tri(D_m)], na.rm = TRUE), 0.5)
        lon_c <- suppressWarnings(as.numeric(if ("decimalLongitude" %in% names(vdf_d)) vdf_d$decimalLongitude else vdf_d$longitude))
        lat_c <- suppressWarnings(as.numeric(if ("decimalLatitude" %in% names(vdf_d)) vdf_d$decimalLatitude else vdf_d$latitude))
        geo_cent <- do.call(rbind, lapply(top_demes, function(dm) { idx_dm <- which(vdf_d$.deme_lbl == dm); c(stats::median(lon_c[idx_dm], na.rm = TRUE), stats::median(lat_c[idx_dm], na.rm = TRUE)) }))
        W_geo <- matrix(1.0, nrow = length(top_demes), ncol = length(top_demes))
        if (all(is.finite(geo_cent))) {
          D_km <- if (exists("packera_haversine_km", mode = "function")) packera_haversine_km(geo_cent[, 2L], geo_cent[, 1L], pairwise = TRUE, earth_radius_km = 6371.0088) else as.matrix(stats::dist(geo_cent)) * 111.0
          W_geo <- exp(-D_km / 600.0)
        }
        W <- exp(-(D_m^2) / (2.0 * sig_m^2)) * (0.5 + 0.5 * W_geo); dimnames(W) <- list(top_demes, top_demes)
        cdf <- data.frame(species_standardized = top_demes, consensus_complex_id = rep(1L, length(top_demes)), n_vouchers = as.integer(d_tab[top_demes]), silhouette_width = NA_real_, stringsAsFactors = FALSE)
        is_deme_net <- TRUE
      }
    }
  }
  if (nrow(cdf) == 0L || nrow(W) == 0L) return(invisible(""))
  taxa <- rownames(W); if (is.null(taxa)) taxa <- as.character(cdf$species_standardized)
  n_t <- length(taxa)

  w_vec <- pmin(1.0, pmax(0.0, ifelse(is.finite(suppressWarnings(as.numeric(W))), suppressWarnings(as.numeric(W)), 0.0)))
  W_num <- matrix(w_vec, nrow = n_t, ncol = n_t, dimnames = list(taxa, taxa)); diag(W_num) <- 0.0
  idx_m0 <- match(taxa, as.character(cdf$species_standardized))
  comp_raw0 <- if ("consensus_complex_id" %in% names(cdf)) as.character(cdf$consensus_complex_id[idx_m0]) else rep("1", n_t)
  comp_raw0[is.na(comp_raw0)] <- "1"

  ord_idx <- if (n_t >= 3L) {
    D_ward <- matrix(sqrt(pmax(1.0 - as.numeric(W_num), 0.0)), nrow = n_t, ncol = n_t, dimnames = list(taxa, taxa)); diag(D_ward) <- 0.0
    hc_ord <- tryCatch(stats::hclust(stats::as.dist(D_ward), method = "ward.D2")$order, error = function(e) seq_len(n_t))
    if (!is_deme_net && length(unique(comp_raw0)) >= 2L) order(comp_raw0, match(seq_len(n_t), hc_ord)) else hc_ord
  } else seq_len(n_t)
  taxa_ord <- taxa[ord_idx]; comp_ord <- comp_raw0[ord_idx]
  W_disp <- W_num; diag(W_disp) <- 1.0; W_ord <- W_disp[ord_idx, ord_idx, drop = FALSE]

  hm_grid <- expand.grid(Row = taxa_ord, Col = taxa_ord, stringsAsFactors = FALSE)
  hm_grid$Affinity <- pmin(1.0, pmax(0.0, as.vector(W_ord)))
  hm_grid$Row <- factor(hm_grid$Row, levels = rev(taxa_ord))
  hm_grid$Col <- factor(hm_grid$Col, levels = taxa_ord)

  sil_mean <- if ("silhouette_width" %in% names(cdf) && any(is.finite(suppressWarnings(as.numeric(cdf$silhouette_width))))) mean(suppressWarnings(as.numeric(cdf$silhouette_width)), na.rm = TRUE) else NA_real_
  n_comp <- length(unique(comp_raw0))

  p_heat <- ggplot2::ggplot(hm_grid, ggplot2::aes(x = .data$Col, y = .data$Row, fill = .data$Affinity)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.35) +
    ggplot2::scale_fill_viridis_c(option = "magma", limits = c(0, 1), name = expression("Affinity " * italic(W)[ij])) +
    ggplot2::scale_x_discrete(labels = if (is_deme_net) ggplot2::waiver() else icn_discrete_labeller(abbreviate_genus = TRUE)) +
    ggplot2::scale_y_discrete(labels = if (is_deme_net) ggplot2::waiver() else icn_discrete_labeller(abbreviate_genus = TRUE)) +
    theme_packera_pub(base_size = 10.8) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 40, hjust = 1)) +
    ggplot2::labs(
      title = sprintf("A. Multimodal Affinity Matrix (%d %s)", n_comp, if (n_comp == 1L) "Complex" else "Complexes"),
      subtitle = if (is_deme_net) "Spatial-deme morphometric + geographic affinity (unimodal K* = 1)" else if (is.finite(sil_mean)) sprintf("Cluster-ordered blocks (cyan boxes) | Mean silhouette = %.3f", sil_mean) else "Morphometric + Ecological KDE + Circular Hopkins affinity",
      x = NULL, y = NULL
    )
  if (!is_deme_net && n_comp >= 2L && n_t >= 3L) {
    rl <- rle(comp_ord); ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1L
    blk_df <- data.frame(xmin = starts - 0.5, xmax = ends + 0.5, ymin = (n_t - ends) + 0.5, ymax = (n_t - starts) + 1.5)
    p_heat <- p_heat + ggplot2::geom_rect(data = blk_df, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax), fill = NA, color = "#38BDF8", linewidth = 0.95, inherit.aes = FALSE)
  }
  if (n_t <= 14L) {
    hm_sub <- hm_grid[as.character(hm_grid$Row) != as.character(hm_grid$Col) & is.finite(hm_grid$Affinity) & hm_grid$Affinity >= min_affinity, , drop = FALSE]
    if (nrow(hm_sub) > 0L) {
      hm_sub$lbl <- sprintf("%.2f", hm_sub$Affinity)
      p_heat <- p_heat + ggplot2::geom_text(data = hm_sub, ggplot2::aes(x = .data$Col, y = .data$Row, label = .data$lbl), size = 2.85, color = ifelse(hm_sub$Affinity > 0.55, "#111827", "white"), inherit.aes = FALSE)
    }
  }

  comp_lbls <- paste0("Complex ", comp_raw0)
  n_vouch <- if ("n_vouchers" %in% names(cdf)) suppressWarnings(as.numeric(cdf$n_vouchers[idx_m0])) else rep(10.0, n_t)
  n_vouch[!is.finite(n_vouch) | n_vouch <= 0] <- 5.0

  # Structured dyad card when n_t == 2 (replaces degenerate flat 2-node MDS line!)
  if (n_t == 2L) {
    w12 <- W_num[1L, 2L]; same_c <- comp_raw0[1L] == comp_raw0[2L]
    dy_df <- data.frame(x = c(-0.55, 0.55), y = c(0.0, 0.0), tx = abbreviate_icn_taxon(taxa, abbreviate_genus = TRUE),
                        nv = sprintf("n = %d vouchers\n(%s)", as.integer(n_vouch), comp_lbls), stringsAsFactors = FALSE)
    dy_df$pm <- format_icn_repel_plotmath_vec(dy_df$tx, bold_latin = TRUE)
    p_dyad <- ggplot2::ggplot(dy_df, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_segment(ggplot2::aes(x = -0.45, xend = 0.45, y = 0, yend = 0), linewidth = 1.2 + 3.0 * w12, linetype = if (same_c) "solid" else "dashed", color = if (same_c) "#0072B2" else "#64748B") +
      ggplot2::annotate("label", x = 0.0, y = 0.12, label = sprintf("Pairwise Affinity W_12 = %.3f\n(%s)", w12, if (same_c) "Cohesive Single Complex" else "Distinct Lineages"), size = 3.4, fontface = "bold", fill = "#F8FAFC", color = "#0F172A") +
      ggplot2::geom_point(shape = 21L, size = 7.5, fill = "white", color = "#0072B2", stroke = 1.6) +
      ggplot2::geom_text(ggplot2::aes(y = -0.14, label = .data$pm), parse = TRUE, size = 3.8, color = "#0F172A") +
      ggplot2::geom_text(ggplot2::aes(y = -0.27, label = .data$nv), size = 3.1, color = "#475569") +
      ggplot2::coord_cartesian(xlim = c(-1.0, 1.0), ylim = c(-0.45, 0.35)) + theme_packera_pub(base_size = 10.8) +
      ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
      ggplot2::labs(title = "B. Pairwise Multimodal Taxon Dyad Summary", subtitle = "Direct affinity bridge (2-taxon cohort; MDS ordination requires \u2265 3 nodes)", x = NULL, y = NULL)
    cyto_sub_2 <- .build_cytology_fig_subtitle(if (!is.null(voucher_df) && is.data.frame(voucher_df) && nrow(voucher_df) > 0L) voucher_df else cdf)
    plate_2 <- (p_heat | p_dyad) + patchwork::plot_layout(widths = c(1.05, 1.0)) +
      patchwork::plot_annotation(title = "Step 07: Unsupervised Quantitative Taxon-Complex Delimitation", subtitle = if (nzchar(cyto_sub_2)) cyto_sub_2 else NULL, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.2, color = "#374151")))
    return(save_packera_png_300(plate_2, file.path(fdir, "fig07b_taxon_complex_delimitation_network.png"), width = 14.2, height = 6.8, also_copy_to = out_complex_path))
  }

  coords <- matrix(0.0, nrow = n_t, ncol = 2L)
  if (n_t >= 3L) {
    D_net <- matrix(sqrt(pmax(1.0 - as.numeric(W_num), 0.04)), nrow = n_t, ncol = n_t); diag(D_net) <- 0.0
    mds_fit <- tryCatch(suppressWarnings(stats::cmdscale(stats::as.dist(D_net), k = 2L)), error = function(e) NULL)
    if (!is.null(mds_fit) && is.matrix(mds_fit) && ncol(mds_fit) == 2L && all(is.finite(mds_fit)) && stats::sd(mds_fit[, 1L]) > 1e-6 && stats::sd(mds_fit[, 2L]) > 1e-6) coords <- mds_fit else {
      ang <- seq(0, 2 * pi, length.out = n_t + 1L)[seq_len(n_t)]; coords <- cbind(cos(ang), sin(ang))
    }
  }
  log_nv <- log10(n_vouch + 1.0)
  pt_sz <- if (max(log_nv) > min(log_nv) + 1e-6) 3.8 + 2.8 * (log_nv - min(log_nv)) / (max(log_nv) - min(log_nv)) else rep(4.6, n_t)
  node_df <- data.frame(taxon = taxa, lbl = if (is_deme_net) paste0(taxa, " (n=", n_vouch, ")") else abbreviate_icn_taxon(taxa, abbreviate_genus = TRUE), complex = if (is_deme_net) rep("Single Species (K* = 1)", n_t) else comp_lbls, n_vouchers = n_vouch, pt_sz = pt_sz, x = as.numeric(coords[, 1L]), y = as.numeric(coords[, 2L]), stringsAsFactors = FALSE)

  edge_df <- data.frame()
  if (n_t >= 3L) {
    ut <- which(upper.tri(W_num) & is.finite(W_num) & (W_num >= min_affinity), arr.ind = TRUE)
    if (nrow(ut) > 0L) {
      ut <- ut[order(ut[, 1L], ut[, 2L]), , drop = FALSE]; ii <- ut[, 1L]; jj <- ut[, 2L]; wij <- W_num[ut]
      edge_df <- data.frame(x = node_df$x[ii], y = node_df$y[ii], xend = node_df$x[jj], yend = node_df$y[jj], wij = wij, lw = 0.60 + 2.1 * pmin(1.0, pmax(0.0, wij)), edge_kind = ifelse(node_df$complex[ii] == node_df$complex[jj], "intra", "inter"), stringsAsFactors = FALSE)
      edge_df <- edge_df[edge_df$edge_kind == "intra" | edge_df$wij >= max(min_affinity, 0.10), , drop = FALSE]
    }
  }

  pal_comp <- get_combinatorial_palette_r(sort(unique(node_df$complex))); shp_comp <- get_combinatorial_hollow_shapes_r(sort(unique(node_df$complex)))
  build_net_panel <- function(use_repel = TRUE) {
    pn <- ggplot2::ggplot(node_df, ggplot2::aes(x = .data$x, y = .data$y))
    if (nrow(edge_df) > 0L) {
      for (es in list(list(d = edge_df[edge_df$edge_kind == "inter", , drop = FALSE], lty = "dotted", col = "#CBD5E1", alp = 0.28), list(d = edge_df[edge_df$edge_kind == "intra", , drop = FALSE], lty = "solid", col = "#475569", alp = 0.60))) {
        if (nrow(es$d) > 0L) pn <- pn + ggplot2::geom_segment(data = es$d, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), linewidth = es$d$lw, linetype = es$lty, color = es$col, alpha = es$alp, show.legend = FALSE, inherit.aes = FALSE)
      }
    }
    pn <- pn + ggplot2::geom_point(ggplot2::aes(color = .data$complex, shape = .data$complex), size = node_df$pt_sz, stroke = 1.3) +
      ggplot2::scale_color_manual(values = pal_comp, name = "Delimited Complex") + ggplot2::scale_shape_manual(values = shp_comp, name = "Delimited Complex") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.22)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.22)) +
      theme_packera_pub(base_size = 10.8) + ggplot2::labs(title = sprintf("B. Multimodal Taxon-Complex Network (W_ij \u2265 %.2f)", min_affinity), subtitle = "Solid edges connect intra-complex members; node size ~ log10(N)", x = "Multimodal MDS Axis 1", y = "Multimodal MDS Axis 2")
    if (exists("apply_high_richness_legend_gg", mode = "function")) pn <- apply_high_richness_legend_gg(pn, length(unique(node_df$complex)))
    add_centroid_repel_labels_gg(pn, node_df, "x", "y", "lbl", color_col = "complex", size = 3.15, allow_ggrepel = use_repel)
  }

  dyn_w_06b <- if (n_t > 15L) max(14.6, 11.2 + 0.18 * n_t) else 14.6
  dyn_h_06b <- max(7.0, 4.6 + 0.25 * n_t)
  canon_07b <- file.path(fdir, "fig07b_taxon_complex_delimitation_network.png")
  cyto_sub_07b <- .build_cytology_fig_subtitle(if (!is.null(voucher_df) && is.data.frame(voucher_df) && nrow(voucher_df) > 0L) voucher_df else cdf)
  anno_07b <- patchwork::plot_annotation(title = "Step 07: Unsupervised Quantitative Taxon-Complex Delimitation", subtitle = if (nzchar(cyto_sub_07b)) cyto_sub_07b else NULL, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.2, color = "#374151")))
  plate_06b <- (p_heat | build_net_panel(TRUE)) + patchwork::plot_layout(widths = c(1.08, 1.0)) + anno_07b
  save_packera_png_300(plate_06b, canon_07b, width = dyn_w_06b, height = dyn_h_06b, also_copy_to = out_complex_path)
}
