if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07_novel_taxa_figures.R
# 300-DPI PNG-only 4-Panel Publication Plate for Independent Putative Novel Taxa
# Evaluation (`Figure_Novel_Taxa_Consensus_Evaluation.png`):
#   Panel A: Genus Morphospace (jointly repelled congener + novel entity labels)
#   Panel B: Regional Zoomed EPSG:5070 Albers Map + Continental Locator Inset
#   Panel C: 4-Stream Consensus Evidence Grid + Taxonomic Rank Call
#   Panel D: Phylogenomic Divergence (shaded gdi zones; non-numeric pill for n=1)
# Pure POSIX ERE compliant; zero double-ring Type confusion on sp. nov.
# ==============================================================================

if (!exists("theme_packera_pub", mode = "function") || !exists("save_packera_png_300", mode = "function")) {
  for (.tp_n in c("scripts/figures/theme_packera_pub.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "theme_packera_pub.R"))) {
    if (!is.na(.tp_n) && nzchar(.tp_n) && file.exists(.tp_n)) { source(.tp_n); break }
  }
}

.NOVEL_STREAM_PALETTE <- c("DIVERGENT" = "#6D28D9", "PARTIAL" = "#D97706", "NESTED" = "#2563EB", "HYBRID" = "#DC2626", "MISSING" = "#E5E7EB")

.NOVEL_RANK_SHORT <- c(
  "Recommended_New_Species" = "New Species", "Candidate_New_Species_Pending_DNA" = "Sp. (Pending DNA)",
  "Candidate_Allopolyploid_Species" = "Allopolyploid Sp.", "Recommended_Hybrid_or_Allopolyploid" = "Hybrid",
  "Putative_Triploid_Clone_or_Hybrid" = "Triploid Clone", "Recommended_Infraspecific_Variety" = "Variety (var. nov.)",
  "Conspecific_Synonym" = "Conspecific", "Indeterminate_Pending_Sampling" = "Indeterminate",
  "Provisional_Single_Stream_Pending_Evidence" = "Provisional (UCS)"
)

.NOVEL_RANK_PALETTE <- c(
  "New Species" = "#5B21B6", "Sp. (Pending DNA)" = "#7C3AED", "Allopolyploid Sp." = "#9D174D",
  "Hybrid" = "#DC2626", "Triploid Clone" = "#BE123C", "Variety (var. nov.)" = "#0F766E",
  "Conspecific" = "#1D4ED8", "Indeterminate" = "#475569", "Provisional (UCS)" = "#B45309"
)

.pick_morph_axes_nov <- function(df) {
  num_c <- function(cn) if (cn %in% names(df)) suppressWarnings(as.numeric(df[[cn]])) else rep(NA_real_, nrow(df))
  pairs <- list(
    list(x = "can1", y = "can2", xl = "Canonical Variate 1 (Can1)", yl = "Canonical Variate 2 (Can2)"),
    list(x = "PC1", y = "PC2", xl = "Morphometric EFA PC1", yl = "Morphometric EFA PC2"),
    list(x = "ECT_PC1", y = "ECT_PC2", xl = "Topological ECT PC1", yl = "Topological ECT PC2")
  )
  for (pr in pairs) {
    xv <- num_c(pr$x); yv <- num_c(pr$y)
    if (sum(is.finite(xv) & is.finite(yv)) >= 10L && isTRUE(stats::sd(xv, na.rm = TRUE) > 1e-6) && isTRUE(stats::sd(yv, na.rm = TRUE) > 1e-6)) {
      return(list(x_col = pr$x, y_col = pr$y, mx = xv, my = yv, xl = pr$xl, yl = pr$yl))
    }
  }
  list(x_col = "", y_col = "", mx = rep(NA_real_, nrow(df)), my = rep(NA_real_, nrow(df)), xl = "Morphospace Axis 1", yl = "Morphospace Axis 2")
}

.build_novel_panel_a_morph <- function(ref_df, nov_v_df, ent_df) {
  if (is.null(ref_df) || nrow(ref_df) < 5L) return(empty_packera_panel_gg("A. Candidate Morphospace vs. Congeners", "Insufficient reference morphometrics"))
  ax_r <- .pick_morph_axes_nov(ref_df)
  ref_df$mx <- ax_r$mx; ref_df$my <- ax_r$my
  ref_ok <- ref_df[is.finite(ref_df$mx) & is.finite(ref_df$my), , drop = FALSE]
  if (nrow(ref_ok) < 5L) return(empty_packera_panel_gg("A. Candidate Morphospace vs. Congeners", "No finite morphospace coordinates"))
  focus_sp <- unique(c(as.character(ent_df$target_parent_or_sister), as.character(ent_df$morph_nearest_taxon), as.character(ent_df$reference_hint)))
  focus_sp <- unique(unlist(strsplit(focus_sp[!is.na(focus_sp) & nzchar(focus_sp)], " x ", fixed = TRUE)))
  focus_sp <- intersect(focus_sp, unique(as.character(ref_ok$species_standardized)))
  if (length(focus_sp) < 2L) focus_sp <- utils::head(names(sort(table(ref_ok$species_standardized), decreasing = TRUE)), 6L) else if (length(focus_sp) > 8L) focus_sp <- utils::head(focus_sp, 8L)

  nov_v_df$mx <- if (nzchar(ax_r$x_col) && (ax_r$x_col %in% names(nov_v_df))) suppressWarnings(as.numeric(nov_v_df[[ax_r$x_col]])) else rep(NA_real_, nrow(nov_v_df))
  nov_v_df$my <- if (nzchar(ax_r$y_col) && (ax_r$y_col %in% names(nov_v_df))) suppressWarnings(as.numeric(nov_v_df[[ax_r$y_col]])) else rep(NA_real_, nrow(nov_v_df))
  nov_ok <- nov_v_df[is.finite(nov_v_df$mx) & is.finite(nov_v_df$my), , drop = FALSE]
  nov_cent <- if (nrow(nov_ok) > 0L) {
    do.call(rbind, lapply(split(nov_ok, nov_ok$novel_entity_id), function(dd) {
      if (nrow(dd) > 1L && ("morph_tier_source" %in% names(dd))) {
        mts_d <- tolower(trimws(as.character(dd$morph_tier_source)))
        bas_d <- is.na(mts_d) | !nzchar(mts_d) | !(mts_d %in% c("cauline_only_fallback", "transitional_passive"))
        if (any(bas_d)) dd <- dd[bas_d, , drop = FALSE]
      }
      data.frame(novel_entity_id = dd$novel_entity_id[1L], mx = stats::median(dd$mx, na.rm = TRUE), my = stats::median(dd$my, na.rm = TRUE), rank_short = unname(.NOVEL_RANK_SHORT[as.character(dd$recommended_rank[1L])]), stringsAsFactors = FALSE)
    }))
  } else data.frame()
  if (nrow(nov_cent) > 0L) nov_cent$rank_short[is.na(nov_cent$rank_short)] <- "Provisional (UCS)"

  n_miss_m <- sum(ent_df$stream_morphology == "MISSING", na.rm = TRUE)
  pal_sp <- get_combinatorial_palette_r(focus_sp)
  ref_foc <- ref_ok[ref_ok$species_standardized %in% focus_sp, , drop = FALSE]
  cent_sp <- do.call(rbind, lapply(focus_sp, function(tx) {
    dd <- ref_foc[ref_foc$species_standardized == tx, , drop = FALSE]
    if (nrow(dd) == 0L) return(NULL)
    data.frame(grp_key = tx, mx = stats::median(dd$mx, na.rm = TRUE), my = stats::median(dd$my, na.rm = TRUE), lbl = abbreviate_icn_taxon(tx, abbreviate_genus = TRUE), stringsAsFactors = FALSE)
  }))

  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4)
  if (nrow(ref_ok) >= 20L) p <- p + ggplot2::stat_density_2d(data = ref_ok, ggplot2::aes(x = .data$mx, y = .data$my), color = "#E2E8F0", linewidth = 0.32, bins = 6L, alpha = 0.75)
  for (tx in focus_sp) {
    dd <- ref_foc[ref_foc$species_standardized == tx, , drop = FALSE]
    if (nrow(dd) >= 8L && stats::sd(dd$mx) > 1e-6 && stats::sd(dd$my) > 1e-6) p <- p + ggplot2::stat_ellipse(data = dd, ggplot2::aes(x = .data$mx, y = .data$my), level = 0.50, type = "norm", color = pal_sp[[tx]], linewidth = 0.80, alpha = 0.85)
  }
  if (!is.null(cent_sp) && nrow(cent_sp) > 0L) {
    p <- p + ggplot2::geom_point(data = cent_sp, ggplot2::aes(x = .data$mx, y = .data$my, color = .data$grp_key), shape = 16L, size = 2.2, alpha = 0.85, show.legend = FALSE)
  }
  if (nrow(nov_cent) > 0L) {
    p <- p +
      ggplot2::geom_point(data = nov_cent, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$rank_short), shape = 23L, size = 3.9, stroke = 0.95, color = "#111827") +
      ggplot2::scale_fill_manual(values = .NOVEL_RANK_PALETTE, name = "Candidate Rank")
  }
  # Single joint ggrepel call so congener centroids and novel entity labels mutually repel!
  joint_lbl <- rbind(
    if (!is.null(cent_sp) && nrow(cent_sp) > 0L) cent_sp[, c("grp_key", "mx", "my", "lbl"), drop = FALSE] else data.frame(),
    if (nrow(nov_cent) > 0L) data.frame(grp_key = nov_cent$novel_entity_id, mx = nov_cent$mx, my = nov_cent$my, lbl = nov_cent$novel_entity_id, stringsAsFactors = FALSE) else data.frame()
  )
  joint_pal <- c(pal_sp, stats::setNames(rep("#111827", nrow(nov_cent)), nov_cent$novel_entity_id))
  if (nrow(joint_lbl) > 0L) {
    p <- p + ggplot2::scale_color_manual(values = joint_pal, guide = "none")
    p <- add_centroid_repel_labels_gg(p, joint_lbl, "mx", "my", "lbl", color_col = "grp_key", size = 2.95)
  }
  sub_a <- sprintf("50%% core ellipses of nearest described congeners | Diamonds = novel entities (%d missing morphology)", as.integer(n_miss_m))
  p + theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.4, face = "bold"), legend.text = ggplot2::element_text(size = 9.0)) +
    ggplot2::labs(title = "A. Candidate Novel Taxa vs. Congener Morphospace", subtitle = sub_a, x = ax_r$xl, y = ax_r$yl)
}

.build_novel_panel_b_map <- function(ref_df, ent_df) {
  lon_c <- if ("decimalLongitude" %in% names(ref_df)) "decimalLongitude" else "longitude"
  lat_c <- if ("decimalLatitude" %in% names(ref_df)) "decimalLatitude" else "latitude"
  ent_ok <- ent_df[is.finite(ent_df$decimalLatitude) & is.finite(ent_df$decimalLongitude), , drop = FALSE]
  if (nrow(ent_ok) == 0L) return(empty_packera_panel_gg("B. Candidate Entity Distribution", "No georeferenced candidate entities"))

  sis_taxa <- unique(unlist(strsplit(as.character(ent_ok$target_parent_or_sister), " x ", fixed = TRUE)))
  ref_map <- if (all(c(lon_c, lat_c) %in% names(ref_df))) {
    rf <- filter_map_occurrences_r(ref_df, lon_col = lon_c, lat_col = lat_c)$clean_df
    if (length(sis_taxa) > 0L) rf[rf$species_standardized %in% sis_taxa, , drop = FALSE] else rf
  } else data.frame()

  cand_lon_r <- range(ent_ok$decimalLongitude, na.rm = TRUE); cand_lat_r <- range(ent_ok$decimalLatitude, na.rm = TRUE)
  pad_lon <- max(3.2, 0.45 * diff(cand_lon_r)); pad_lat <- max(2.4, 0.45 * diff(cand_lat_r))
  vp_lon <- c(max(-105.0, cand_lon_r[1L] - pad_lon), min(-66.0, cand_lon_r[2L] + pad_lon))
  vp_lat <- c(max(25.0, cand_lat_r[1L] - pad_lat), min(49.0, cand_lat_r[2L] + pad_lat))
  m_ctx <- build_na_projected_basemap_gg(vp_lon, vp_lat)
  pm <- m_ctx$plot
  if (nrow(ref_map) > 0L) {
    rlon <- suppressWarnings(as.numeric(ref_map[[lon_c]])); rlat <- suppressWarnings(as.numeric(ref_map[[lat_c]]))
    in_vp <- is.finite(rlon) & is.finite(rlat) & rlon >= (vp_lon[1L] - 2.0) & rlon <= (vp_lon[2L] + 2.0) & rlat >= (vp_lat[1L] - 2.0) & rlat <= (vp_lat[2L] + 2.0)
    ref_vp <- ref_map[in_vp, , drop = FALSE]
    if (nrow(ref_vp) > 0L) {
      r_proj <- project_lonlat_points_r(ref_vp, m_ctx, lon_col = lon_c, lat_col = lat_c)
      if (nrow(r_proj) > 1200L) r_proj <- r_proj[unique(round(seq(1L, nrow(r_proj), length.out = 1200L))), , drop = FALSE]
      pm <- pm + ggplot2::geom_point(data = r_proj, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 16L, size = 1.1, alpha = 0.26, color = "#64748B", inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  e_proj <- project_lonlat_points_r(ent_ok, m_ctx, lon_col = "decimalLongitude", lat_col = "decimalLatitude")
  e_proj$rank_short <- unname(.NOVEL_RANK_SHORT[as.character(e_proj$recommended_rank)])
  e_proj$rank_short[is.na(e_proj$rank_short)] <- "Provisional (UCS)"
  sym_m <- !is.na(e_proj$sympatric_context_flag) & as.logical(e_proj$sympatric_context_flag)
  e_proj$map_lbl <- ifelse(sym_m, paste0(e_proj$novel_entity_id, "*"), e_proj$novel_entity_id)

  pm <- pm +
    ggplot2::geom_point(data = e_proj, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$rank_short), shape = 23L, size = 3.8, stroke = 0.90, color = "#111827", inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = .NOVEL_RANK_PALETTE)
  pm <- add_centroid_repel_labels_gg(pm, e_proj, "map_x", "map_y", "map_lbl", size = 2.95)
  p_out <- pm + ggplot2::labs(title = "B. Regional Candidate Localities & Sister Ranges", subtitle = "EPSG:5070 Albers | Grey = sister congeners | * syntopic \u2264 5 km")
  if (isTRUE(m_ctx$projected) && !is.null(m_ctx$bbox_proj) && exists("attach_continental_locator_inset_gg", mode = "function")) {
    p_out <- attach_continental_locator_inset_gg(p_out, m_ctx$bbox_proj)
  }
  p_out
}

.format_parent_tile_label <- function(rank_chr, target_chr) {
  abbr_tx <- function(s) {
    s <- trimws(as.character(s))
    if (is.na(s) || !nzchar(s) || s == "Unresolved_Congener") return("Unresolved")
    if (grepl(" x ", s, fixed = TRUE)) {
      pts <- strsplit(s, " x ", fixed = TRUE)[[1L]]
      return(paste(vapply(pts, function(z) abbreviate_icn_taxon(trimws(z), abbreviate_genus = TRUE), character(1L)), collapse = " \u00d7 "))
    }
    abbreviate_icn_taxon(s, abbreviate_genus = TRUE)
  }
  vapply(seq_along(rank_chr), function(i) {
    rk <- as.character(rank_chr[i]); tg <- abbr_tx(target_chr[i])
    if (identical(rk, "Recommended_Infraspecific_Variety")) return(sprintf("%s\nvar. nov.", tg))
    if (identical(rk, "Recommended_Hybrid_or_Allopolyploid")) return(sprintf("Hybrid:\n%s", tg))
    if (identical(rk, "Candidate_Allopolyploid_Species")) return(sprintf("Allopolyploid:\n%s", tg))
    if (identical(rk, "Recommended_New_Species")) return(sprintf("New Species\n(sis: %s)", tg))
    if (identical(rk, "Candidate_New_Species_Pending_DNA")) return(sprintf("Cand. New Sp.\n(cf. %s)", tg))
    if (identical(rk, "Putative_Triploid_Clone_or_Hybrid")) return(sprintf("Triploid Clone\n(cf. %s)", tg))
    if (identical(rk, "Conspecific_Synonym")) return(sprintf("Conspecific:\n%s", tg))
    if (identical(rk, "Indeterminate_Pending_Sampling")) return(sprintf("Indeterminate\n(cf. %s)", tg))
    sprintf("Provisional\n(cf. %s)", tg)
  }, character(1L))
}

.build_novel_panel_c_grid <- function(ent_df) {
  if (is.null(ent_df) || nrow(ent_df) == 0L) return(empty_packera_panel_gg("C. 4-Stream Evidence Consensus Grid", "No candidate entities"))
  ent_df$row_lbl <- sprintf("%s (n=%d; %s)", ent_df$novel_entity_id, as.integer(ent_df$n_vouchers), as.character(ent_df$consensus_fraction))
  row_order <- rev(ent_df$row_lbl)
  col_specs <- list(c("1. Morph", "stream_morphology"), c("2. Eco", "stream_ecology"), c("3. Pheno", "stream_phenology"), c("4. Geno", "stream_phylogenomics"))
  tiles <- do.call(rbind, lapply(seq_along(col_specs), function(ci) {
    cs <- col_specs[[ci]]; vals <- as.character(ent_df[[cs[2L]]]); vals[is.na(vals) | !nzchar(vals)] <- "MISSING"
    short_txt <- ifelse(vals == "MISSING", "MISS", ifelse(vals == "DIVERGENT", "DIV", ifelse(vals == "HYBRID", "HYB", substr(vals, 1L, 4L))))
    data.frame(row_lbl = ent_df$row_lbl, x_pos = as.numeric(ci), tile_w = 0.94, status = vals, txt = short_txt, txt_sz = 2.85, stringsAsFactors = FALSE)
  }))
  r_short <- unname(.NOVEL_RANK_SHORT[as.character(ent_df$recommended_rank)]); r_short[is.na(r_short)] <- "Provisional (UCS)"
  rec_txt <- .format_parent_tile_label(ent_df$recommended_rank, ent_df$target_parent_or_sister)
  rank_tiles <- data.frame(row_lbl = ent_df$row_lbl, x_pos = 5.65, tile_w = 2.15, status = r_short, txt = rec_txt, txt_sz = 2.65, stringsAsFactors = FALSE)
  all_t <- rbind(tiles, rank_tiles); all_t$row_lbl <- factor(all_t$row_lbl, levels = row_order)
  pal_all <- c(.NOVEL_STREAM_PALETTE, .NOVEL_RANK_PALETTE)
  txt_col <- ifelse(all_t$status == "MISSING", "#4B5563", "white")

  ggplot2::ggplot(all_t, ggplot2::aes(x = .data$x_pos, y = .data$row_lbl, fill = .data$status)) +
    ggplot2::geom_tile(ggplot2::aes(width = .data$tile_w), height = 0.90, color = "white", linewidth = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = .data$txt, size = .data$txt_sz), color = txt_col, fontface = "bold", lineheight = 0.92, show.legend = FALSE) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(breaks = c(1, 2, 3, 4, 5.65), labels = c("1. Morph", "2. Eco", "3. Pheno", "4. Geno", "5. Taxonomic Call & Parent/Sister"), expand = ggplot2::expansion(mult = c(0.02, 0.03))) +
    ggplot2::scale_fill_manual(values = pal_all, breaks = names(.NOVEL_STREAM_PALETTE), name = "Stream Verdict") +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 14, hjust = 0.9), legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.4, face = "bold"), legend.text = ggplot2::element_text(size = 9.0)) +
    ggplot2::labs(title = "C. Dynamic-Denominator 4-Stream Consensus & Parent/Sister Call", subtitle = "Scores divide strictly by evaluable streams (grey MISS != NESTED); Col 5 names parent or hybrid cross", x = NULL, y = NULL)
}

.build_novel_panel_d_geno <- function(ent_df) {
  if (is.null(ent_df) || nrow(ent_df) == 0L) return(empty_packera_panel_gg("D. Phylogenomic & Cytotype Diagnostics", "No candidate entities"))
  d <- ent_df
  g_dir <- suppressWarnings(as.numeric(d$coalescent_gdi))
  g_prx <- suppressWarnings(as.numeric(d$sister_theta_gdi_proxy))
  g_dxy <- if ("geno_d_xy" %in% names(d)) suppressWarnings(as.numeric(d$geno_d_xy)) else rep(NA_real_, nrow(d))
  has_seq <- as.character(d$stream_phylogenomics) != "MISSING"
  d$plot_gdi <- ifelse(is.finite(g_dir), g_dir, g_prx)
  d$gdi_kind <- ifelse(is.finite(g_dir), "BPP / MSC gdi (n \u2265 2)", ifelse(is.finite(g_prx), "Sister-\u03b8 proxy (n = 1)", ifelse(has_seq, "Sequenced (n = 1; pending n \u2265 2)", "Unsequenced")))
  d$entity_f <- factor(d$novel_entity_id, levels = rev(d$novel_entity_id))
  q12_s <- ifelse(is.finite(suppressWarnings(as.numeric(d$interspecific_ancestry_q12))), sprintf("Q12=%.2f", as.numeric(d$interspecific_ancestry_q12)), "Q12=NA")
  dxy_s <- ifelse(is.finite(g_dxy), sprintf("dxy=%.4f", g_dxy), "")
  gsis_s <- ifelse(!is.na(d$geno_sister_taxon) & nzchar(as.character(d$geno_sister_taxon)), paste0("vs ", abbreviate_icn_taxon(as.character(d$geno_sister_taxon), abbreviate_genus = TRUE)), "")
  cy_s <- ifelse(!is.na(d$entity_cytotype) & nzchar(as.character(d$entity_cytotype)), sprintf("%s vs %s", d$entity_cytotype, ifelse(!is.na(d$sister_cytotype) & nzchar(as.character(d$sister_cytotype)), d$sister_cytotype, "?")), ifelse(!is.na(d$sister_cytotype) & nzchar(as.character(d$sister_cytotype)), sprintf("Cyto NA [ref %s]", d$sister_cytotype), "Cyto NA"))

  # Never draw a misleading 0.04 bar inside the conspecific < 0.20 zone when gdi is uncomputed!
  fin_d <- d[is.finite(d$plot_gdi), , drop = FALSE]
  pend_d <- d[!is.finite(d$plot_gdi), , drop = FALSE]
  if (nrow(fin_d) > 0L) fin_d$anno <- sprintf("%.2f %s (%s | %s)", fin_d$plot_gdi, gsis_s[is.finite(d$plot_gdi)], q12_s[is.finite(d$plot_gdi)], cy_s[is.finite(d$plot_gdi)])
  if (nrow(pend_d) > 0L) {
    idx_p <- which(!is.finite(d$plot_gdi))
    pend_d$anno <- ifelse(!has_seq[idx_p], sprintf("Unsequenced | %s", cy_s[idx_p]),
      sprintf("Pending n \u2265 2 %s (%s%s%s | %s)", gsis_s[idx_p], dxy_s[idx_p], ifelse(nzchar(dxy_s[idx_p]), ", ", ""), q12_s[idx_p], cy_s[idx_p]))
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$entity_f)) +
    ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.32) +
    ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.42) +
    ggplot2::annotate("rect", xmin = 0.70, xmax = 1.05, ymin = -Inf, ymax = Inf, fill = "#DCFCE7", alpha = 0.32) +
    ggplot2::geom_vline(xintercept = 0.20, linetype = "dashed", color = "#DC2626", linewidth = 0.55) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#059669", linewidth = 0.60)
  if (nrow(fin_d) > 0L) {
    p <- p +
      ggplot2::geom_col(data = fin_d, ggplot2::aes(x = .data$plot_gdi, fill = .data$gdi_kind), width = 0.56, color = "#111827", linewidth = 0.3) +
      ggplot2::geom_text(data = fin_d, ggplot2::aes(x = .data$plot_gdi + 0.025, label = .data$anno), hjust = 0, size = 2.75, color = "#111827")
  }
  if (nrow(pend_d) > 0L) {
    p <- p + ggplot2::geom_label(data = pend_d, ggplot2::aes(x = 0.02, label = .data$anno, fill = .data$gdi_kind), hjust = 0, size = 2.65, color = "#111827", alpha = 0.22, label.size = 0.35)
  }
  p + ggplot2::scale_x_continuous(limits = c(0, 1.82), breaks = c(0, 0.20, 0.50, 0.70, 1.0)) +
    ggplot2::scale_fill_manual(values = c("BPP / MSC gdi (n \u2265 2)" = "#6D28D9", "Sister-\u03b8 proxy (n = 1)" = "#0D9488", "Sequenced (n = 1; pending n \u2265 2)" = "#F59E0B", "Unsequenced" = "#CBD5E1"), name = "Divergence Metric") +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(size = 9.2, face = "bold"), legend.text = ggplot2::element_text(size = 8.8)) +
    ggplot2::labs(title = "D. Phylogenomic Divergence (gdi) & Cytotype Contrast", subtitle = "Shaded zones: < 0.20 Conspecific | 0.20 to 0.70 Ambiguous | > 0.70 Distinct Lineage", x = "Genealogical Divergence Index (gdi or Sister-\u03b8 Proxy)", y = NULL)
}

render_novel_taxa_consensus_plate_png <- function(ref_df, nov_v_df, ent_df, out_png = "Figure_Novel_Taxa_Consensus_Evaluation.png") {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  if (is.null(ent_df) || !is.data.frame(ent_df) || nrow(ent_df) == 0L) return(invisible(""))
  pA <- .build_novel_panel_a_morph(ref_df, nov_v_df, ent_df)
  pB <- .build_novel_panel_b_map(ref_df, ent_df)
  pC <- .build_novel_panel_c_grid(ent_df)
  pD <- .build_novel_panel_d_geno(ent_df)

  has_pw_free <- exists("free", envir = asNamespace("patchwork"), mode = "function")
  pA_u <- if (has_pw_free) patchwork::free(pA, type = "label", side = "l") else pA
  n_ent <- nrow(ent_df); n_v <- sum(as.integer(ent_df$n_vouchers), na.rm = TRUE)
  hdr_t <- bquote(bold("Independent Putative Novel Taxa Evaluation (" ~ italic("Packera") ~ "sp. nov.;" ~ .(sprintf("N = %d Entities, %d Vouchers)", n_ent, n_v))))
  top_row <- (pA_u | pB) + patchwork::plot_layout(widths = c(1.32, 1.0))
  bot_row <- (pC | pD) + patchwork::plot_layout(widths = c(1.25, 1.0))
  plate <- (top_row / bot_row) +
    patchwork::plot_layout(heights = c(1.12, max(0.95, 0.55 + 0.08 * n_ent))) +
    patchwork::plot_annotation(
      title = hdr_t,
      subtitle = "Evaluated independently against purified Eastern NA congeners | Candidate vouchers are NOT published nomenclatural types (zero double-rings)",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.2, color = "#374151"))
    )
  save_packera_png_300(plate, out_png, width = 15.4, height = max(11.0, 7.8 + 0.38 * n_ent))
}
