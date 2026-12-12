if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07a_montage_utils.R
# Per-species / per-morphotype faceted morphospace (Panel A), 50% core contours
# + centroid badges, projected EPSG:5070 geographic split & montage maps with
# US + Canada + Great Lakes basemap (Panel B), and shared 5-stage call legend.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

PLANTMATICS_TREATMENT_FILLED_SHAPES <- c(
  "Confirmed_Species" = 21L, "Confirmed_Type_Control" = 23L, "Subspecies_Ecotype" = 24L,
  "Ecophenotypic_Plasticity" = 22L, "Hybrid_Introgressant" = 23L, "Putative_Cryptic_Species" = 25L,
  "Type_Synonymy_Candidate" = 24L, "Misidentification_Reassign" = 25L,
  "Misidentification_Exclude_Ambiguous" = 25L, "Unsequenced_Intergrade_Quarantine" = 23L,
  "Mixed_Herbarium_Mount_Quarantine" = 22L, "Inbound_Reassignment_Rejected" = 25L,
  "Candidate_Novel_Species_CCS" = 23L, "Unconfirmed_Candidate_Species_UCS" = 22L,
  "Recommended_New_Species" = 23L, "Recommended_Infraspecific_Variety" = 24L,
  "Conspecific_Morphological_Match" = 21L
)

.fmt_montage_taxon_strip_07a <- function(tx_vec, counts_map = NULL, as_plotmath = FALSE) {
  u <- unique(as.character(tx_vec))
  out <- vapply(u, function(s) {
    sh <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(s, abbreviate_genus = TRUE) else gsub("_", " ", s)
    cnt_s <- if (!is.null(counts_map) && s %in% names(counts_map)) sprintf(" (n=%d)", as.integer(counts_map[[s]])) else ""
    if (isTRUE(as_plotmath) && exists("format_icn_repel_plotmath_vec", mode = "function")) {
      base_pm <- format_icn_repel_plotmath_vec(sh, bold_latin = TRUE)
      if (nzchar(cnt_s)) sprintf("paste(%s, '%s')", base_pm, cnt_s) else base_pm
    } else {
      paste0(sh, cnt_s)
    }
  }, character(1), USE.NAMES = FALSE)
  out[match(as.character(tx_vec), u)]
}

.select_montage_taxa_07a <- function(df, active_taxa, min_n = 5L, max_taxa = 20L, min_groups = 3L) {
  tx_c <- active_taxa[!(active_taxa %in% c("Unknown", "Unassigned", "Packera sp", "Packera sp."))]
  if (length(tx_c) == 0L) return(character(0))
  tab_t <- table(factor(df$plot_group[df$plot_group %in% tx_c], levels = tx_c))
  tab_t <- tab_t[tab_t > 0L]
  keep <- names(tab_t)[as.integer(tab_t) >= as.integer(min_n)]
  if (length(keep) < as.integer(min_groups)) keep <- names(tab_t)
  if (length(keep) > as.integer(max_taxa)) keep <- names(utils::head(sort(tab_t[keep], decreasing = TRUE), as.integer(max_taxa)))
  is_spn <- grepl("sp\\.[[:space:]]*nov", keep, ignore.case = TRUE)
  c(sort(keep[!is_spn]), sort(keep[is_spn]))
}
.montage_ncol_07a <- function(n_tx, ncol_max = 5L) {
  if (n_tx >= 11L && n_tx <= 15L) min(as.integer(ncol_max), 5L) else if (n_tx == 16L) 4L else min(as.integer(ncol_max), max(3L, ceiling(sqrt(n_tx))))
}

build_step07a_shared_call_legend_gg <- function(call_levels, show_type_note = TRUE) {
  lvls <- intersect(names(PLANTMATICS_TREATMENT_PALETTE), unique(as.character(call_levels)))
  if (length(lvls) == 0L || !exists("extract_shared_legend_gg", mode = "function")) return(NULL)
  d_leg <- data.frame(x = seq_along(lvls), y = 1.0, call = factor(lvls, levels = lvls), stringsAsFactors = FALSE)
  nr <- if (length(lvls) > 4L) 2L else 1L
  t_hdr <- if (isTRUE(show_type_note)) "5-Stage Call (filled = non-confirmed; double-ring = Type; amber + = DNA)" else "5-Stage Call"
  p0 <- ggplot2::ggplot(d_leg, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$call, shape = .data$call)) +
    ggplot2::geom_point(size = 3.1, color = "#1E293B", stroke = 0.50) +
    ggplot2::scale_fill_manual(values = PLANTMATICS_TREATMENT_PALETTE[lvls], labels = function(x) gsub("_", " ", x), name = t_hdr) +
    ggplot2::scale_shape_manual(values = PLANTMATICS_TREATMENT_FILLED_SHAPES[lvls], labels = function(x) gsub("_", " ", x), name = t_hdr) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(nrow = nr, byrow = TRUE, title.position = "top", title.hjust = 0.5, override.aes = list(size = 3.2, alpha = 1.0, color = "#1E293B", stroke = 0.50)),
      shape = ggplot2::guide_legend(nrow = nr, byrow = TRUE, title.position = "top", title.hjust = 0.5)
    ) +
    theme_plantmatics_pub(base_size = 10.2) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold", size = 9.6), legend.text = ggplot2::element_text(size = 9.0, margin = ggplot2::margin(r = 10)), legend.key.spacing.x = grid::unit(8, "pt"))
  extract_shared_legend_gg(p0, position = "bottom")
}

.overlay_faceted_types_07a <- function(p, d_all, x_col, y_col, show_uncertain = FALSE, sz_scale = 1.0) {
  if (is.null(d_all) || nrow(d_all) == 0L || !all(c(x_col, y_col, "taxon_strip") %in% names(d_all)) || !exists("classify_type_plot_tier_r", mode = "function")) return(p)
  tiers <- classify_type_plot_tier_r(d_all)
  xv <- suppressWarnings(as.numeric(d_all[[x_col]])); yv <- suppressWarnings(as.numeric(d_all[[y_col]]))
  ok <- is.finite(xv) & is.finite(yv) & (tiers != "None")
  if (!any(ok)) return(p)
  td <- data.frame(tx = xv[ok], ty = yv[ok], tier = tiers[ok], taxon_strip = d_all$taxon_strip[ok], stringsAsFactors = FALSE)
  specs <- list(
    list(tr = "Confirmed_Type_Control", s1 = 23L, z1 = 2.8 * sz_scale, c1 = "#332288", s2 = 5L, z2 = 1.45 * sz_scale, c2 = "#111827"),
    list(tr = "Type_Synonymy_Candidate", s1 = 24L, z1 = 2.7 * sz_scale, c1 = "#882255", s2 = 2L, z2 = 1.35 * sz_scale, c2 = "#882255")
  )
  if (isTRUE(show_uncertain)) specs[[length(specs) + 1L]] <- list(tr = "Passive_Type_Uncertain_Coord", s1 = 1L, z1 = 2.8 * sz_scale, c1 = "#64748B", s2 = 5L, z2 = 1.4 * sz_scale, c2 = "#64748B")
  for (sp in specs) {
    sd_t <- td[td$tier == sp$tr, , drop = FALSE]
    if (nrow(sd_t) > 0L) {
      p <- p +
        ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data$tx, y = .data$ty), shape = sp$s1, fill = NA, size = sp$z1, stroke = 0.90, color = sp$c1, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data$tx, y = .data$ty), shape = sp$s2, size = sp$z2, stroke = 0.70, color = sp$c2, inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  p
}

overlay_step07a_group_contours_gg <- function(p, sub_m, active_taxa) {
  if (is.null(sub_m) || nrow(sub_m) < 4L || length(active_taxa) < 2L) return(p)
  dm <- sub_m[sub_m$plot_group %in% active_taxa & is.finite(sub_m$mx) & is.finite(sub_m$my), , drop = FALSE]
  if (all(grepl("^Morphotype_K[0-9]+$", active_taxa)) && ("gmm_cluster" %in% names(dm))) {
    gc_num <- suppressWarnings(as.numeric(dm$gmm_cluster))
    if (any(is.finite(gc_num)) && length(unique(dm$plot_group[is.finite(gc_num)])) >= 2L) dm <- dm[is.finite(gc_num), , drop = FALSE]
  }
  if (nrow(dm) < 4L) return(p)
  has_fb <- ".is_ect_fb" %in% names(dm)
  c_rows <- list()
  for (idx in seq_along(active_taxa)) {
    g <- active_taxa[idx]
    sg_all <- dm[dm$plot_group == g, , drop = FALSE]
    sg <- if (has_fb && sum(!sg_all$.is_ect_fb) >= 6L) sg_all[!sg_all$.is_ect_fb, , drop = FALSE] else sg_all
    if (nrow(sg) >= 6L && exists("safe_has_2d_cov_r", mode = "function") && safe_has_2d_cov_r(sg$mx, sg$my, min_n = 6L)) {
      lt_g <- c("solid", "22", "42", "12")[((idx - 1L) %% 4L) + 1L]
      p <- p +
        ggplot2::stat_ellipse(data = sg, ggplot2::aes(x = .data$mx, y = .data$my), level = 0.50, color = "white", linewidth = 1.4, alpha = 0.72, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::stat_ellipse(data = sg, ggplot2::aes(x = .data$mx, y = .data$my), level = 0.50, color = "#1E293B", linetype = lt_g, linewidth = 0.78, alpha = 0.90, inherit.aes = FALSE, show.legend = FALSE)
    }
    if (nrow(sg) >= 2L) {
      lbl_g <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(g, abbreviate_genus = TRUE) else gsub("_", " ", g)
      c_rows[[length(c_rows) + 1L]] <- data.frame(cx = stats::median(sg$mx), cy = stats::median(sg$my), lbl = lbl_g, stringsAsFactors = FALSE)
    }
  }
  if (length(c_rows) == 0L) return(p)
  cdf <- do.call(rbind, c_rows)
  type_obs <- if (exists("extract_type_obstacles_df", mode = "function")) extract_type_obstacles_df(sub_m, "mx", "my") else NULL
  add_centroid_repel_labels_gg(p, cdf, "cx", "cy", "lbl", size = 3.05, obstacle_df = type_obs)
}

build_step07a_morph_montage_gg <- function(sub_m, active_taxa, x_lbl, y_lbl, ncol_max = 5L) {
  keep_tx <- .select_montage_taxa_07a(sub_m, active_taxa, min_n = 5L, max_taxa = 20L, min_groups = 3L)
  if (length(keep_tx) < 3L) return(NULL)
  dm <- sub_m[sub_m$plot_group %in% keep_tx, , drop = FALSE]
  if (nrow(dm) < 10L) return(NULL)
  cnt_m <- table(dm$plot_group)
  is_nonlatin <- any(grepl("^(Morphotype|Ecotype|Complex|Cluster|Deme)", keep_tx))
  dm$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(dm$plot_group, cnt_m, as_plotmath = !is_nonlatin), levels = .fmt_montage_taxon_strip_07a(keep_tx, cnt_m, as_plotmath = !is_nonlatin))
  ncol_use <- .montage_ncol_07a(length(keep_tx), ncol_max = ncol_max)
  n_rows <- as.integer(ceiling(length(keep_tx) / ncol_use))
  bg_genus <- data.frame(mx = dm$mx, my = dm$my)
  if (nrow(bg_genus) > 2200L) bg_genus <- bg_genus[unique(round(seq(1L, nrow(bg_genus), length.out = 2200L))), , drop = FALSE]
  is_conf <- as.character(dm$treatment_call) == "Confirmed_Species"
  dm_conf <- do.call(rbind, lapply(split(dm[is_conf, , drop = FALSE], dm$taxon_strip[is_conf]), function(dd) {
    if (nrow(dd) > 450L) dd[unique(round(seq(1L, nrow(dd), length.out = 450L))), , drop = FALSE] else dd
  }))
  dm_nonconf <- dm[!is_conf, , drop = FALSE]
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.35)
  if (nrow(bg_genus) >= 25L && stats::sd(bg_genus$mx) > 1e-8 && stats::sd(bg_genus$my) > 1e-8) {
    p <- p + ggplot2::stat_density_2d(data = bg_genus, ggplot2::aes(x = .data$mx, y = .data$my), color = "#CBD5E1", linewidth = 0.25, bins = 5L, alpha = 0.65, inherit.aes = FALSE)
  }
  if (!is.null(dm_conf) && nrow(dm_conf) > 0L) p <- p + ggplot2::geom_point(data = dm_conf, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.05, stroke = 0.22, alpha = 0.28, color = "#1E3A5F", inherit.aes = FALSE, show.legend = FALSE)
  if (nrow(dm_nonconf) > 0L) p <- p + ggplot2::geom_point(data = dm_nonconf, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.65, stroke = 0.34, alpha = 0.90, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
  p <- .overlay_faceted_types_07a(p, dm, "mx", "my", show_uncertain = FALSE, sz_scale = 0.72)
  xlims_m <- robust_quantile_limits_r(dm$mx, probs = c(0.01, 0.99), pad_frac = 0.08)
  ylims_m <- robust_quantile_limits_r(dm$my, probs = c(0.01, 0.99), pad_frac = 0.08)
  if (!is.null(xlims_m) && !is.null(ylims_m)) p <- p + ggplot2::coord_cartesian(xlim = xlims_m, ylim = ylims_m)
  p_out <- p +
    ggplot2::facet_wrap(~ taxon_strip, ncol = ncol_use, labeller = if (!is_nonlatin) ggplot2::label_parsed else ggplot2::label_wrap_gen(width = 30L)) +
    ggplot2::scale_fill_manual(values = PLANTMATICS_TREATMENT_PALETTE, drop = FALSE) +
    ggplot2::scale_shape_manual(values = PLANTMATICS_TREATMENT_FILLED_SHAPES, drop = FALSE) +
    theme_plantmatics_pub(base_size = 10.2) +
    ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(face = "bold", size = 8.8, margin = ggplot2::margin(2, 2, 2, 2)), panel.spacing = grid::unit(0.45, "lines")) +
    ggplot2::labs(title = sprintf("A. Per-Species Integrative Morphospace Montage (%d Qualifying Species)", length(keep_tx)), subtitle = "Grey contours = full genus reference envelope | Filled colored symbols = all non-confirmed 5-stage calls + Types", x = x_lbl, y = y_lbl)
  list(plot = p_out, n_rows = n_rows, n_taxa = length(keep_tx))
}

build_step07a_map_montage_gg <- function(pts_g, pts_unc, m_ctx, active_taxa, map_sub = "", ncol_max = 5L, min_groups = 3L, inline_duo = FALSE) {
  cm_cols <- intersect(names(pts_g), names(pts_unc))
  all_p <- if (nrow(pts_g) > 0L && nrow(pts_unc) > 0L) rbind(pts_g[, cm_cols, drop = FALSE], pts_unc[, cm_cols, drop = FALSE]) else if (nrow(pts_g) > 0L) pts_g else pts_unc
  if (nrow(all_p) < (if (isTRUE(inline_duo)) 2L else 6L) || !("plot_group" %in% names(all_p))) return(NULL)
  keep_tx <- .select_montage_taxa_07a(all_p, active_taxa, min_n = if (isTRUE(inline_duo)) 1L else 3L, max_taxa = 20L, min_groups = min_groups)
  if (length(keep_tx) < as.integer(min_groups)) return(NULL)
  pg <- pts_g[pts_g$plot_group %in% keep_tx, , drop = FALSE]; pu <- pts_unc[pts_unc$plot_group %in% keep_tx, , drop = FALSE]
  if (all(grepl("^Morphotype_K[0-9]+$", keep_tx)) && ("gmm_cluster" %in% names(pg))) {
    gc_n <- suppressWarnings(as.numeric(pg$gmm_cluster))
    tp_k <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(pg) != "None" else rep(FALSE, nrow(pg))
    if (any(is.finite(gc_n)) && length(unique(pg$plot_group[is.finite(gc_n) | tp_k])) >= as.integer(min_groups)) pg <- pg[is.finite(gc_n) | tp_k, , drop = FALSE]
  }
  cnt_g <- table(factor(pg$plot_group, levels = keep_tx))
  is_nonlatin <- any(grepl("^(Morphotype|Ecotype|Complex|Cluster|Deme)", keep_tx))
  strip_lvls <- .fmt_montage_taxon_strip_07a(keep_tx, cnt_g, as_plotmath = !is_nonlatin)
  if (nrow(pg) > 0L) pg$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(pg$plot_group, cnt_g, as_plotmath = !is_nonlatin), levels = strip_lvls)
  if (nrow(pu) > 0L) pu$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(pu$plot_group, cnt_g, as_plotmath = !is_nonlatin), levels = strip_lvls)
  ncol_use <- if (isTRUE(inline_duo)) min(2L, length(keep_tx)) else .montage_ncol_07a(length(keep_tx), ncol_max = ncol_max)
  n_rows <- as.integer(ceiling(length(keep_tx) / ncol_use))

  sf_pair <- if (isTRUE(m_ctx$projected) && exists(".get_cached_na_sf", mode = "function")) .get_cached_na_sf(m_ctx$crs) else if (isTRUE(m_ctx$projected) && exists("load_canonical_na_sf", mode = "function")) load_canonical_na_sf(m_ctx$crs) else list(land = NULL, states = NULL)
  adm_sf <- if (!is.null(sf_pair$admin1)) sf_pair$admin1 else sf_pair$states
  pm <- ggplot2::ggplot()
  lw_b <- if (isTRUE(inline_duo)) 0.24 else 0.18
  if (isTRUE(m_ctx$projected) && !is.null(adm_sf)) {
    crp_m <- function(s) {
      if (is.null(s) || is.null(m_ctx$bbox_proj)) return(s)
      px <- 0.12 * as.numeric(m_ctx$bbox_proj["xmax"] - m_ctx$bbox_proj["xmin"]); py <- 0.12 * as.numeric(m_ctx$bbox_proj["ymax"] - m_ctx$bbox_proj["ymin"])
      cbb <- c(xmin = as.numeric(m_ctx$bbox_proj["xmin"]) - px, ymin = as.numeric(m_ctx$bbox_proj["ymin"]) - py, xmax = as.numeric(m_ctx$bbox_proj["xmax"]) + px, ymax = as.numeric(m_ctx$bbox_proj["ymax"]) + py)
      tol_m <- if (isTRUE(inline_duo)) 2500 else 6500
      tryCatch({ g <- suppressWarnings(sf::st_simplify(sf::st_crop(s, cbb), preserveTopology = FALSE, dTolerance = tol_m)); g[!sf::st_is_empty(g), , drop = FALSE] }, error = function(e) tryCatch(suppressWarnings(sf::st_crop(s, cbb)), error = function(e2) s))
    }
    adm_c <- crp_m(adm_sf); lk_c <- crp_m(sf_pair$lakes); ld_c <- crp_m(sf_pair$land)
    if (!is.null(adm_c) && length(sf::st_geometry(adm_c)) > 0L) pm <- pm + ggplot2::geom_sf(data = adm_c, fill = "#FAFAF8", color = "#CBD5E1", linewidth = lw_b, inherit.aes = FALSE)
    if (!is.null(lk_c) && length(sf::st_geometry(lk_c)) > 0L) pm <- pm + ggplot2::geom_sf(data = lk_c, fill = "#EEF4F8", color = "#94A3B8", linewidth = lw_b * 0.85, inherit.aes = FALSE)
    if (!is.null(ld_c) && length(sf::st_geometry(ld_c)) > 0L) pm <- pm + ggplot2::geom_sf(data = ld_c, fill = NA, color = "#94A3B8", linewidth = lw_b, inherit.aes = FALSE)
  }
  if (nrow(pts_g) > 0L) {
    gh_idx <- if (nrow(pts_g) > 1800L) unique(round(seq(1L, nrow(pts_g), length.out = 1800L))) else seq_len(nrow(pts_g))
    gh_df <- data.frame(gx = pts_g$map_x[gh_idx], gy = pts_g$map_y[gh_idx])
    pm <- pm + ggplot2::geom_point(data = gh_df, ggplot2::aes(x = .data$gx, y = .data$gy), shape = 16L, size = if (isTRUE(inline_duo)) 0.95 else 0.70, alpha = if (isTRUE(inline_duo)) 0.19 else 0.14, color = "#94A3B8", inherit.aes = FALSE, show.legend = FALSE)
  }
  if (nrow(pg) > 0L) {
    is_c <- as.character(pg$treatment_call) == "Confirmed_Species"
    cap_c <- if (isTRUE(inline_duo)) 900L else 400L
    pg_c <- do.call(rbind, lapply(split(pg[is_c, , drop = FALSE], pg$taxon_strip[is_c]), function(dd) if (nrow(dd) > cap_c) dd[unique(round(seq(1L, nrow(dd), length.out = cap_c))), , drop = FALSE] else dd))
    pg_nc <- pg[!is_c, , drop = FALSE]
    if (!is.null(pg_c) && nrow(pg_c) > 0L) pm <- pm + ggplot2::geom_point(data = pg_c, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = if (isTRUE(inline_duo)) 1.35 else 1.15, stroke = 0.24, alpha = 0.34, color = "#1E3A5F", inherit.aes = FALSE, show.legend = FALSE)
    if (nrow(pg_nc) > 0L) pm <- pm + ggplot2::geom_point(data = pg_nc, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = if (isTRUE(inline_duo)) 2.15 else 1.65, stroke = 0.38, alpha = 0.92, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
    g_tiers <- c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Conditional_Deme_Hull")
    c_tiers <- c("C1_Direct_Cytovoucher", "C2_Exsiccatae_Cytoduplicate")
    gl_v <- if ("geno_linkage_tier" %in% names(pg)) trimws(as.character(pg$geno_linkage_tier)) else rep("", nrow(pg))
    gp_v <- if ("genomic_propagation_tier" %in% names(pg)) trimws(as.character(pg$genomic_propagation_tier)) else rep("", nrow(pg))
    cy_v <- if ("cytology_linkage_tier" %in% names(pg)) trimws(as.character(pg$cytology_linkage_tier)) else rep("", nrow(pg))
    g_pts <- pg[(!is.na(gl_v) & gl_v %in% g_tiers) | (!is.na(gp_v) & gp_v %in% g_tiers), , drop = FALSE]
    c_pts <- pg[!is.na(cy_v) & cy_v %in% c_tiers, , drop = FALSE]
    if (nrow(g_pts) > 0L) pm <- pm + ggplot2::geom_point(data = g_pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 3L, size = 2.1, stroke = 0.70, color = "#B45309", inherit.aes = FALSE, show.legend = FALSE)
    if (nrow(c_pts) > 0L) pm <- pm + ggplot2::geom_point(data = c_pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 5L, fill = NA, size = 3.1, stroke = 0.65, color = "#1E293B", inherit.aes = FALSE, show.legend = FALSE)
  }
  cm2 <- intersect(names(pg), names(pu))
  pt_t <- if (nrow(pg) > 0L && nrow(pu) > 0L) rbind(pg[, cm2, drop = FALSE], pu[, cm2, drop = FALSE]) else if (nrow(pu) > 0L) pu else pg
  pm <- .overlay_faceted_types_07a(pm, pt_t, "map_x", "map_y", show_uncertain = TRUE, sz_scale = if (isTRUE(inline_duo)) 0.96 else 0.72)
  if (isTRUE(m_ctx$projected) && !is.null(m_ctx$bbox_proj)) {
    bb <- m_ctx$bbox_proj; sx <- as.numeric(bb["xmax"] - bb["xmin"]); sy <- as.numeric(bb["ymax"] - bb["ymin"])
    if (is.finite(sx) && is.finite(sy) && sx > 0 && sy > 0) {
      km_o <- c(25, 50, 100, 200, 250, 500, 1000); b_km <- km_o[which.min(abs(km_o * 1000 - 0.22 * sx))]
      f_last <- factor(strip_lvls[length(strip_lvls)], levels = strip_lvls)
      sb_d <- data.frame(x0 = as.numeric(bb["xmax"]) - 0.08 * sx - b_km * 1000.0, x1 = as.numeric(bb["xmax"]) - 0.08 * sx, y0 = as.numeric(bb["ymin"]) + 0.08 * sy, nx = as.numeric(bb["xmax"]) - 0.08 * sx, ny0 = as.numeric(bb["ymin"]) + 0.165 * sy, ny1 = as.numeric(bb["ymin"]) + 0.245 * sy, lbl = paste0(b_km, " km"), taxon_strip = f_last)
      bg_w <- grDevices::adjustcolor("#FFFFFF", alpha.f = 0.85)
      pm <- pm +
        ggplot2::geom_segment(data = sb_d, ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y0, yend = .data$y0), linewidth = 1.9, color = bg_w, inherit.aes = FALSE) +
        ggplot2::geom_segment(data = sb_d, ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y0, yend = .data$y0), linewidth = 0.85, color = "#1F2937", inherit.aes = FALSE) +
        ggplot2::geom_label(data = sb_d, ggplot2::aes(x = 0.5 * (.data$x0 + .data$x1), y = .data$y0 + 0.048 * sy, label = .data$lbl), size = 2.45, color = "#1F2937", fill = bg_w, linewidth = 0, label.padding = grid::unit(0.08, "lines"), inherit.aes = FALSE) +
        ggplot2::geom_segment(data = sb_d, ggplot2::aes(x = .data$nx, xend = .data$nx, y = .data$ny0, yend = .data$ny1), linewidth = 0.75, color = "#1F2937", arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "open"), inherit.aes = FALSE) +
        ggplot2::geom_label(data = sb_d, ggplot2::aes(x = .data$nx, y = .data$ny1 + 0.038 * sy, label = "N"), fontface = "bold", size = 2.5, color = "#1F2937", fill = bg_w, linewidth = 0, label.padding = grid::unit(0.08, "lines"), inherit.aes = FALSE)
    }
  }
  pm <- if (isTRUE(m_ctx$projected) && !is.null(m_ctx$bbox_proj)) {
    pm + ggplot2::coord_sf(crs = m_ctx$crs, xlim = c(as.numeric(m_ctx$bbox_proj["xmin"]), as.numeric(m_ctx$bbox_proj["xmax"])), ylim = c(as.numeric(m_ctx$bbox_proj["ymin"]), as.numeric(m_ctx$bbox_proj["ymax"])), expand = FALSE)
  } else pm + ggplot2::coord_fixed(ratio = 1.25, xlim = m_ctx$xlim, ylim = m_ctx$ylim, expand = FALSE)
  ax_txt <- if (isTRUE(inline_duo)) ggplot2::element_text(size = 8.0, color = "#475569") else ggplot2::element_blank()
  ax_tck <- if (isTRUE(inline_duo)) ggplot2::element_line(color = "#9CA3AF", linewidth = 0.3) else ggplot2::element_blank()
  m_ttl <- if (isTRUE(inline_duo)) "B. Split Geographic Distribution, Anomalies & Type Localities" else sprintf("B. Per-Species Geographic Distribution, Non-Confirmed Calls & Type Localities (%d Species)", length(keep_tx))
  p_out <- pm +
    ggplot2::facet_wrap(~ taxon_strip, ncol = ncol_use, labeller = if (!is_nonlatin) ggplot2::label_parsed else ggplot2::label_wrap_gen(width = 30L)) +
    ggplot2::scale_fill_manual(values = PLANTMATICS_TREATMENT_PALETTE, drop = FALSE) +
    ggplot2::scale_shape_manual(values = PLANTMATICS_TREATMENT_FILLED_SHAPES, drop = FALSE) +
    theme_plantmatics_pub(base_size = if (isTRUE(inline_duo)) 10.6 else 10.2) +
    ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), panel.grid.major = ggplot2::element_line(color = "#CBD5E1", linewidth = 0.20, linetype = "dotted"), axis.text = ax_txt, axis.ticks = ax_tck, strip.text = ggplot2::element_text(face = "bold", size = if (isTRUE(inline_duo)) 9.6 else 8.8, margin = ggplot2::margin(2.5, 3, 2.5, 3)), panel.spacing = grid::unit(if (isTRUE(inline_duo)) 0.55 else 0.45, "lines"), legend.position = "none") +
    ggplot2::labs(title = m_ttl, subtitle = map_sub, x = NULL, y = NULL)
  list(plot = p_out, n_rows = n_rows, n_taxa = length(keep_tx))
}
