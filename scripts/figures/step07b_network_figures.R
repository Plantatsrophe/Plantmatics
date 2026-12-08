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

.prim_mst_edges_07b <- function(W_num) {
  n <- nrow(W_num); if (n < 2L) return(matrix(integer(0), ncol = 2L))
  in_t <- rep(FALSE, n); in_t[1L] <- TRUE; out <- matrix(0L, nrow = n - 1L, ncol = 2L)
  for (step in seq_len(n - 1L)) {
    best_w <- -Inf; bi <- 1L; bj <- 2L
    for (i in which(in_t)) {
      for (j in which(!in_t)) {
        if (W_num[i, j] > best_w) { best_w <- W_num[i, j]; bi <- i; bj <- j }
      }
    }
    in_t[bj] <- TRUE; out[step, ] <- c(min(bi, bj), max(bi, bj))
  }
  out
}

.wrap_nonlatin_07b <- function(x, width = 20L) {
  vapply(as.character(x), function(s) paste(strwrap(gsub("_", " ", trimws(s)), width = as.integer(width)), collapse = "\n"), character(1), USE.NAMES = FALSE)
}

.resolve_focal_sp_07b <- function(voucher_df) {
  if (is.null(voucher_df) || !is.data.frame(voucher_df) || !("species_standardized" %in% names(voucher_df))) return("")
  sp <- unique(trimws(stats::na.omit(as.character(voucher_df$species_standardized))))
  sp <- sp[nzchar(sp) & !grepl("^(Unknown|Packera[[:space:]]+sp\\.?([[:space:]]+nov\\.?)?)$", sp, ignore.case = TRUE)]
  if (length(sp) == 1L) sp[1L] else ""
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

  comp_num0 <- suppressWarnings(as.integer(comp_raw0))
  comp_rank0 <- ifelse(is.finite(comp_num0), comp_num0, match(comp_raw0, unique(comp_raw0)))
  ord_idx <- if (n_t >= 3L) {
    D_ward <- matrix(sqrt(pmax(1.0 - as.numeric(W_num), 0.0)), nrow = n_t, ncol = n_t, dimnames = list(taxa, taxa)); diag(D_ward) <- 0.0
    hc_ord <- tryCatch(stats::hclust(stats::as.dist(D_ward), method = "ward.D2")$order, error = function(e) seq_len(n_t))
    if (!is_deme_net && length(unique(comp_raw0)) >= 2L) order(comp_rank0, match(seq_len(n_t), hc_ord)) else hc_ord
  } else seq_len(n_t)
  taxa_ord <- taxa[ord_idx]; comp_ord <- comp_raw0[ord_idx]
  W_disp <- W_num; diag(W_disp) <- 1.0; W_ord <- W_disp[ord_idx, ord_idx, drop = FALSE]

  u_c_ids <- unique(comp_ord)
  comp_lvls <- paste0("Complex ", u_c_ids)
  pal_comp <- get_combinatorial_palette_r(comp_lvls, preserve_order = TRUE)
  shp_comp <- get_combinatorial_hollow_shapes_r(comp_lvls, preserve_order = TRUE)

  hm_grid <- expand.grid(Row = taxa_ord, Col = taxa_ord, stringsAsFactors = FALSE)
  hm_grid$Affinity <- pmin(1.0, pmax(0.0, as.vector(W_ord)))
  hm_grid$Row <- factor(hm_grid$Row, levels = rev(taxa_ord))
  hm_grid$Col <- factor(hm_grid$Col, levels = taxa_ord)

  sil_mean <- if ("silhouette_width" %in% names(cdf) && any(is.finite(suppressWarnings(as.numeric(cdf$silhouette_width))))) mean(suppressWarnings(as.numeric(cdf$silhouette_width)), na.rm = TRUE) else NA_real_
  n_comp <- length(unique(comp_raw0))
  is_nonlatin_t <- !is_deme_net && any(grepl("^(Ecotype|Morphotype|Complex|Cluster)", taxa))
  hm_lab_fn <- if (is_deme_net) ggplot2::waiver() else if (is_nonlatin_t) function(x) .wrap_nonlatin_07b(x, width = 20L) else icn_discrete_labeller(abbreviate_genus = TRUE)
  heat_sub <- if (is_deme_net) {
    "Spatial-deme morphometric + geographic affinity (unimodal K* = 1)"
  } else if (n_comp == 1L && n_t == 2L) {
    sprintf("Single cohesive complex (pairwise affinity W = %.2f; K* = 1)", W_num[1L, 2L])
  } else if (n_comp >= 2L && is.finite(sil_mean)) {
    sprintf("Cluster-ordered blocks (colored by complex) | Mean silhouette = %.3f", sil_mean)
  } else {
    "Morphometric + Ecological KDE + Circular Hopkins affinity"
  }

  p_heat <- ggplot2::ggplot(hm_grid, ggplot2::aes(x = .data$Col, y = .data$Row, fill = .data$Affinity)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.35) +
    ggplot2::scale_fill_viridis_c(option = "magma", limits = c(0, 1), name = expression("Affinity " * italic(W)[ij])) +
    ggplot2::scale_x_discrete(labels = hm_lab_fn) + ggplot2::scale_y_discrete(labels = hm_lab_fn) +
    ggplot2::coord_fixed(ratio = 1.0) +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = if (is_nonlatin_t) 24 else 40, hjust = 1)) +
    ggplot2::labs(title = sprintf("A. Multimodal Affinity Matrix (%d %s)", n_comp, if (n_comp == 1L) "Complex" else "Complexes"), subtitle = heat_sub, x = NULL, y = NULL)

  if (!is_deme_net && n_comp >= 2L && n_t >= 3L) {
    rl <- rle(comp_ord); ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1L
    blk_df <- data.frame(xmin = starts - 0.5, xmax = ends + 0.5, ymin = (n_t - ends) + 0.5, ymax = (n_t - starts) + 1.5,
                         cx = starts, cy = n_t - starts + 1.0, tag = paste0("C", rl$values), col = unname(pal_comp[paste0("Complex ", rl$values)]), stringsAsFactors = FALSE)
    p_heat <- p_heat +
      ggplot2::geom_rect(data = blk_df, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax), fill = NA, color = "#FFFFFF", linewidth = 1.65, inherit.aes = FALSE) +
      ggplot2::geom_rect(data = blk_df, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax), fill = NA, color = blk_df$col, linewidth = 0.95, inherit.aes = FALSE) +
      ggplot2::geom_text(data = blk_df, ggplot2::aes(x = .data$cx, y = .data$cy, label = .data$tag), fontface = "bold", size = if (n_t > 14L) 2.55 else 2.85, color = "#0F172A", inherit.aes = FALSE)
  }
  if (n_t <= 14L) {
    hm_sub <- hm_grid[as.character(hm_grid$Row) != as.character(hm_grid$Col) & is.finite(hm_grid$Affinity), , drop = FALSE]
    if (nrow(hm_sub) > 0L) {
      hm_sub$lbl <- sprintf("%.2f", hm_sub$Affinity)
      p_heat <- p_heat + ggplot2::geom_text(data = hm_sub, ggplot2::aes(x = .data$Col, y = .data$Row, label = .data$lbl), size = 2.85, color = ifelse(hm_sub$Affinity > 0.55, "#111827", "white"), inherit.aes = FALSE)
    }
  }

  comp_lbls <- paste0("Complex ", comp_raw0)
  n_vouch <- if ("n_vouchers" %in% names(cdf)) suppressWarnings(as.numeric(cdf$n_vouchers[idx_m0])) else rep(10.0, n_t)
  n_vouch[!is.finite(n_vouch) | n_vouch <= 0] <- 5.0
  foc_sp <- .resolve_focal_sp_07b(voucher_df)
  use_icn_t <- exists("format_icn_title_expr", mode = "function")
  cyto_sub_07b <- if (exists(".build_cytology_fig_subtitle", mode = "function")) .build_cytology_fig_subtitle(if (!is.null(voucher_df) && is.data.frame(voucher_df) && nrow(voucher_df) > 0L) voucher_df else cdf) else ""

  if (n_t == 2L) {
    w12 <- W_num[1L, 2L]; same_c <- comp_raw0[1L] == comp_raw0[2L]
    sz_dy <- 6.0 + 4.5 * (log10(n_vouch + 1.0) / max(1.0, max(log10(n_vouch + 1.0))))
    dy_df <- data.frame(x = c(-0.56, 0.56), y = c(0.02, 0.02), sz = sz_dy,
                        lbl = if (is_nonlatin_t) .wrap_nonlatin_07b(taxa, width = 20L) else abbreviate_icn_taxon(taxa, abbreviate_genus = TRUE),
                        nv = sprintf("n = %d vouchers\n(%s)", as.integer(n_vouch), comp_lbls), stringsAsFactors = FALSE)
    dy_df$pm <- if (is_nonlatin_t) dy_df$lbl else format_icn_repel_plotmath_vec(dy_df$lbl, bold_latin = TRUE)
    p_dyad <- ggplot2::ggplot(dy_df, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::annotate("segment", x = -0.44, xend = 0.44, y = 0.02, yend = 0.02, linewidth = 1.4 + 3.2 * w12, linetype = if (same_c) "solid" else "dashed", color = if (same_c) "#0072B2" else "#64748B") +
      ggplot2::annotate("label", x = 0.0, y = 0.21, label = paste(deparse(bquote(bold("Pairwise Affinity " * italic(W)[12] == .(sprintf("%.3f", w12))))), collapse = ""), parse = TRUE, size = 3.55, fill = "#F8FAFC", color = "#0F172A", linewidth = 0.35) +
      ggplot2::annotate("text", x = 0.0, y = 0.11, label = if (same_c) "(Cohesive Single Complex)" else "(Distinct Lineages)", size = 3.1, fontface = "italic", color = "#475569") +
      ggplot2::geom_point(shape = 21L, size = dy_df$sz, fill = "white", color = "#0072B2", stroke = 1.65) +
      ggplot2::geom_text(ggplot2::aes(y = -0.17, label = .data$pm), parse = !is_nonlatin_t, fontface = if (is_nonlatin_t) "bold" else "plain", size = 3.35, lineheight = 0.95, color = "#0F172A") +
      ggplot2::geom_text(ggplot2::aes(y = -0.37, label = .data$nv), size = 3.0, lineheight = 0.95, color = "#475569") +
      ggplot2::coord_cartesian(xlim = c(-1.12, 1.12), ylim = c(-0.52, 0.36), clip = "off") + theme_packera_pub(base_size = 10.6) +
      ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
      ggplot2::labs(title = "B. Pairwise Multimodal Taxon Dyad Summary", subtitle = "Direct affinity bridge (2-group cohort; MDS requires \u2265 3 nodes)", x = NULL, y = NULL)
    dy_kind <- if (all(grepl("^Ecotype", taxa))) "Ecotype" else if (all(grepl("^Morphotype", taxa))) "Morphotype" else "Taxon"
    dy_ttl <- if (nzchar(foc_sp) && is_nonlatin_t && use_icn_t) format_icn_title_expr(sprintf("Intraspecific %s Affinity: ", dy_kind), foc_sp, "", bold_all = TRUE) else "Unsupervised Quantitative Taxon-Complex Delimitation"
    plate_2 <- (p_heat | p_dyad) + patchwork::plot_layout(widths = c(1.0, 1.05)) +
      patchwork::plot_annotation(title = dy_ttl, subtitle = if (nzchar(cyto_sub_07b)) cyto_sub_07b else NULL, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#374151")))
    return(save_packera_png_300(plate_2, file.path(fdir, "fig07b_taxon_complex_delimitation_network.png"), width = 14.2, height = 6.6, also_copy_to = out_complex_path))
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
  node_df <- data.frame(taxon = taxa, lbl = if (is_deme_net) paste0(taxa, " (n=", n_vouch, ")") else abbreviate_icn_taxon(taxa, abbreviate_genus = TRUE),
                        complex = factor(if (is_deme_net) rep("Single Species (K* = 1)", n_t) else comp_lbls, levels = if (is_deme_net) "Single Species (K* = 1)" else comp_lvls),
                        n_vouchers = n_vouch, pt_sz = pt_sz, x = as.numeric(coords[, 1L]), y = as.numeric(coords[, 2L]), stringsAsFactors = FALSE)

  edge_df <- data.frame(); deme_cut <- min_affinity
  if (n_t >= 3L) {
    ut <- which(upper.tri(W_num) & is.finite(W_num) & (W_num >= min_affinity), arr.ind = TRUE)
    if (nrow(ut) > 0L) {
      ut <- ut[order(ut[, 1L], ut[, 2L]), , drop = FALSE]; ii <- ut[, 1L]; jj <- ut[, 2L]; wij <- W_num[ut]
      edge_df <- data.frame(i = ii, j = jj, x = node_df$x[ii], y = node_df$y[ii], xend = node_df$x[jj], yend = node_df$y[jj], wij = wij,
                            lw = 0.55 + 2.1 * (pmin(1.0, pmax(0.0, wij))^1.5), edge_kind = ifelse(as.character(node_df$complex[ii]) == as.character(node_df$complex[jj]), "intra", "inter"), stringsAsFactors = FALSE)
      if (is_deme_net) {
        mst_ij <- .prim_mst_edges_07b(W_num)
        mst_k <- paste(mst_ij[, 1L], mst_ij[, 2L], sep = "_")
        deme_cut <- max(0.45, as.numeric(stats::quantile(wij, probs = 0.72, na.rm = TRUE)))
        is_mst <- paste(edge_df$i, edge_df$j, sep = "_") %in% mst_k
        edge_df$edge_kind <- ifelse(edge_df$wij >= deme_cut, "strong", ifelse(is_mst, "mst", "drop"))
        edge_df <- edge_df[edge_df$edge_kind != "drop", , drop = FALSE]
      } else {
        edge_df <- edge_df[edge_df$edge_kind == "intra" | edge_df$wij >= max(min_affinity, 0.35), , drop = FALSE]
      }
    }
  }

  pal_use <- if (is_deme_net) c("Single Species (K* = 1)" = "#0072B2") else pal_comp
  shp_use <- if (is_deme_net) c("Single Species (K* = 1)" = 1L) else shp_comp
  net_ttl <- if (is_deme_net) bquote(bold("B. Spatial-Deme Affinity Backbone (" * italic(W)[ij] >= .(sprintf("%.2f", deme_cut)) * " + MST)")) else bquote(bold("B. Multimodal Taxon-Complex Network (" * italic(W)[ij] >= .(sprintf("%.2f", min_affinity)) * ")"))
  net_sub <- if (is_deme_net) "Solid = strong ties, dashed = MST bridges | Node size ~ log10(n)" else "Solid = intra-complex ties, hairline = inter-complex (>= 0.35); node size ~ log10(n)"

  pn <- ggplot2::ggplot(node_df, ggplot2::aes(x = .data$x, y = .data$y))
  if (nrow(edge_df) > 0L) {
    specs_e <- if (is_deme_net) list(list(k = "mst", lty = "dashed", col = "#94A3B8", alp = 0.45, lw_m = 0.65), list(k = "strong", lty = "solid", col = "#334155", alp = 0.68, lw_m = 1.0)) else list(list(k = "inter", lty = "dashed", col = "#94A3B8", alp = 0.22, lw_m = 0.30), list(k = "intra", lty = "solid", col = "#475569", alp = 0.68, lw_m = 1.0))
    for (es in specs_e) {
      ed <- edge_df[edge_df$edge_kind == es$k, , drop = FALSE]
      if (nrow(ed) > 0L) pn <- pn + ggplot2::geom_segment(data = ed, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), linewidth = if (es$k == "inter") 0.32 else ed$lw * es$lw_m, linetype = es$lty, color = es$col, alpha = es$alp, show.legend = FALSE, inherit.aes = FALSE)
    }
  }
  pn <- pn + ggplot2::geom_point(ggplot2::aes(color = .data$complex, shape = .data$complex), size = node_df$pt_sz, stroke = 1.35) +
    ggplot2::scale_color_manual(values = pal_use, name = "Delimited Complex") + ggplot2::scale_shape_manual(values = shp_use, name = "Delimited Complex") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = if (is_deme_net) c(0.28, 0.42) else 0.24)) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = if (is_deme_net) 0.28 else 0.24)) +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55), legend.position = if (is_deme_net) "none" else "right") +
    ggplot2::labs(title = net_ttl, subtitle = net_sub, x = "Multimodal MDS Axis 1", y = "Multimodal MDS Axis 2")
  if (!is_deme_net && exists("apply_high_richness_legend_gg", mode = "function")) pn <- apply_high_richness_legend_gg(pn, length(unique(node_df$complex)))
  if (is_deme_net && requireNamespace("ggrepel", quietly = TRUE)) {
    pn <- pn + ggrepel::geom_label_repel(data = node_df, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl), size = 2.95, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.92), label.size = 0.28, label.padding = grid::unit(0.15, "lines"), box.padding = 0.62, point.padding = 0.38, min.segment.length = 0, force = 8.5, force_pull = 0.25, max.iter = 10000L, max.overlaps = Inf, segment.color = "#64748B", segment.size = 0.35, seed = 42L, inherit.aes = FALSE)
  } else {
    pn <- add_centroid_repel_labels_gg(pn, node_df, "x", "y", "lbl", color_col = NULL, size = 3.10, allow_ggrepel = TRUE)
  }

  dyn_w_06b <- if (n_t > 15L) max(14.8, 11.4 + 0.18 * n_t) else 14.4
  dyn_h_06b <- max(7.2, 4.8 + 0.24 * n_t)
  canon_07b <- file.path(fdir, "fig07b_taxon_complex_delimitation_network.png")
  main_ttl <- if (is_deme_net && nzchar(foc_sp) && use_icn_t) format_icn_title_expr("Intraspecific Spatial-Deme Affinity: ", foc_sp, " (K* = 1)", bold_all = TRUE) else "Unsupervised Quantitative Taxon-Complex Delimitation"
  anno_07b <- patchwork::plot_annotation(title = main_ttl, subtitle = if (nzchar(cyto_sub_07b)) cyto_sub_07b else NULL, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#374151")))
  plate_06b <- (p_heat | patchwork::free(pn, type = "label", side = "b")) + patchwork::plot_layout(widths = c(1.06, 1.04)) + anno_07b
  save_packera_png_300(plate_06b, canon_07b, width = dyn_w_06b, height = dyn_h_06b, also_copy_to = out_complex_path)
}
