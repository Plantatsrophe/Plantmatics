if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07a_montage_utils.R
# Per-species faceted morphospace (Panel A) and projected EPSG:5070 geographic
# distribution & triage (Panel B) montages + shared 5-stage call legend strip
# for Step 07 fig07a. Non-confirmed calls (Subspecies_Ecotype,
# Ecophenotypic_Plasticity, Hybrid_Introgressant, Putative_Cryptic_Species,
# Type_Synonymy_Candidate, Misidentification_Reassign, Confirmed_Type_Control)
# render vividly colored/filled above subtle Confirmed_Species background points.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

PACKERA_TREATMENT_FILLED_SHAPES <- c(
  "Confirmed_Species" = 21L, "Confirmed_Type_Control" = 23L, "Subspecies_Ecotype" = 24L,
  "Ecophenotypic_Plasticity" = 22L, "Hybrid_Introgressant" = 23L, "Putative_Cryptic_Species" = 25L,
  "Type_Synonymy_Candidate" = 24L, "Misidentification_Reassign" = 25L,
  "Candidate_Novel_Species_CCS" = 23L, "Unconfirmed_Candidate_Species_UCS" = 22L,
  "Recommended_New_Species" = 23L, "Recommended_Infraspecific_Variety" = 24L,
  "Conspecific_Morphological_Match" = 21L
)

.fmt_montage_taxon_strip_07a <- function(tx_vec, counts_map = NULL) {
  u <- unique(as.character(tx_vec))
  out <- vapply(u, function(s) {
    sh <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(s, abbreviate_genus = TRUE) else gsub("_", " ", s)
    if (!is.null(counts_map) && s %in% names(counts_map)) sprintf("%s (n=%d)", sh, as.integer(counts_map[[s]])) else sh
  }, character(1), USE.NAMES = FALSE)
  out[match(as.character(tx_vec), u)]
}

.select_montage_taxa_07a <- function(df, active_taxa, min_n = 5L, max_taxa = 20L) {
  tx_c <- active_taxa[!(active_taxa %in% c("Unknown", "Unassigned", "Packera sp", "Packera sp.", "Packera sp. nov."))]
  if (length(tx_c) == 0L) return(character(0))
  tab_t <- table(df$plot_group[df$plot_group %in% tx_c])
  keep <- names(tab_t)[as.integer(tab_t) >= as.integer(min_n)]
  if (length(keep) < 3L) keep <- names(tab_t)
  if (length(keep) > as.integer(max_taxa)) {
    keep <- names(utils::head(sort(tab_t[keep], decreasing = TRUE), as.integer(max_taxa)))
  }
  sort(keep)
}

build_step07a_shared_call_legend_gg <- function(call_levels, show_type_note = TRUE) {
  lvls <- intersect(names(PACKERA_TREATMENT_PALETTE), unique(as.character(call_levels)))
  if (length(lvls) == 0L || !exists("extract_shared_legend_gg", mode = "function")) return(NULL)
  d_leg <- data.frame(x = seq_along(lvls), y = 1.0, call = factor(lvls, levels = lvls), stringsAsFactors = FALSE)
  nr <- if (length(lvls) > 4L) 2L else 1L
  t_hdr <- if (isTRUE(show_type_note)) "5-Stage Call (filled = non-confirmed; double-ring = Type; amber + = DNA)" else "5-Stage Call"
  p0 <- ggplot2::ggplot(d_leg, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$call, shape = .data$call)) +
    ggplot2::geom_point(size = 2.8, color = "#1E293B", stroke = 0.45) +
    ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE[lvls], labels = function(x) gsub("_", " ", x), name = t_hdr) +
    ggplot2::scale_shape_manual(values = PACKERA_TREATMENT_FILLED_SHAPES[lvls], labels = function(x) gsub("_", " ", x), name = t_hdr) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(nrow = nr, byrow = TRUE, title.position = "top", title.hjust = 0.5, override.aes = list(size = 2.9, alpha = 1.0, color = "#1E293B", stroke = 0.45)),
      shape = ggplot2::guide_legend(nrow = nr, byrow = TRUE, title.position = "top", title.hjust = 0.5)
    ) +
    theme_packera_pub(base_size = 8.8) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold", size = 8.4), legend.text = ggplot2::element_text(size = 8.0))
  extract_shared_legend_gg(p0, position = "bottom")
}

.overlay_faceted_types_07a <- function(p, d_all, x_col, y_col, show_uncertain = FALSE) {
  if (is.null(d_all) || nrow(d_all) == 0L || !all(c(x_col, y_col, "taxon_strip") %in% names(d_all))) return(p)
  if (!exists("classify_type_plot_tier_r", mode = "function")) return(p)
  tiers <- classify_type_plot_tier_r(d_all)
  xv <- suppressWarnings(as.numeric(d_all[[x_col]]))
  yv <- suppressWarnings(as.numeric(d_all[[y_col]]))
  ok <- is.finite(xv) & is.finite(yv) & (tiers != "None")
  if (!any(ok)) return(p)
  td <- data.frame(tx = xv[ok], ty = yv[ok], tier = tiers[ok], taxon_strip = d_all$taxon_strip[ok], stringsAsFactors = FALSE)
  specs <- list(
    list(tr = "Confirmed_Type_Control", s1 = 23L, z1 = 2.6, c1 = "#332288", s2 = 5L, z2 = 1.35, c2 = "#111827"),
    list(tr = "Type_Synonymy_Candidate", s1 = 24L, z1 = 2.5, c1 = "#882255", s2 = 2L, z2 = 1.25, c2 = "#882255")
  )
  if (isTRUE(show_uncertain)) {
    specs[[length(specs) + 1L]] <- list(tr = "Passive_Type_Uncertain_Coord", s1 = 1L, z1 = 2.6, c1 = "#64748B", s2 = 5L, z2 = 1.3, c2 = "#64748B")
  }
  for (sp in specs) {
    sd_t <- td[td$tier == sp$tr, , drop = FALSE]
    if (nrow(sd_t) > 0L) {
      p <- p +
        ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data$tx, y = .data$ty), shape = sp$s1, fill = NA, size = sp$z1, stroke = 0.85, color = sp$c1, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::geom_point(data = sd_t, ggplot2::aes(x = .data$tx, y = .data$ty), shape = sp$s2, size = sp$z2, stroke = 0.65, color = sp$c2, inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  p
}

build_step07a_morph_montage_gg <- function(sub_m, active_taxa, x_lbl, y_lbl, ncol_max = 5L) {
  keep_tx <- .select_montage_taxa_07a(sub_m, active_taxa, min_n = 5L, max_taxa = 20L)
  if (length(keep_tx) < 3L) return(NULL)
  dm <- sub_m[sub_m$plot_group %in% keep_tx, , drop = FALSE]
  if (nrow(dm) < 10L) return(NULL)

  cnt_m <- table(dm$plot_group)
  dm$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(dm$plot_group, cnt_m), levels = .fmt_montage_taxon_strip_07a(keep_tx, cnt_m))
  ncol_use <- min(as.integer(ncol_max), max(3L, ceiling(sqrt(length(keep_tx)))))
  n_rows <- as.integer(ceiling(length(keep_tx) / ncol_use))

  bg_genus <- data.frame(mx = dm$mx, my = dm$my)
  if (nrow(bg_genus) > 4000L) bg_genus <- bg_genus[unique(round(seq(1L, nrow(bg_genus), length.out = 4000L))), , drop = FALSE]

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
  if (!is.null(dm_conf) && nrow(dm_conf) > 0L) {
    p <- p + ggplot2::geom_point(data = dm_conf, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.0, stroke = 0.20, alpha = 0.26, color = "#1E3A5F", inherit.aes = FALSE, show.legend = FALSE)
  }
  if (nrow(dm_nonconf) > 0L) {
    p <- p + ggplot2::geom_point(data = dm_nonconf, ggplot2::aes(x = .data$mx, y = .data$my, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.55, stroke = 0.32, alpha = 0.90, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
  }
  p <- .overlay_faceted_types_07a(p, dm, "mx", "my", show_uncertain = FALSE)
  xlims_m <- robust_quantile_limits_r(dm$mx, probs = c(0.01, 0.99), pad_frac = 0.08)
  ylims_m <- robust_quantile_limits_r(dm$my, probs = c(0.01, 0.99), pad_frac = 0.08)
  if (!is.null(xlims_m) && !is.null(ylims_m)) p <- p + ggplot2::coord_cartesian(xlim = xlims_m, ylim = ylims_m)

  p_out <- p +
    ggplot2::facet_wrap(~ taxon_strip, ncol = ncol_use, labeller = ggplot2::label_wrap_gen(width = 30L)) +
    ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, drop = FALSE) +
    ggplot2::scale_shape_manual(values = PACKERA_TREATMENT_FILLED_SHAPES, drop = FALSE) +
    theme_packera_pub(base_size = 8.8) +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_text(face = "bold.italic", size = 7.4, margin = ggplot2::margin(2, 2, 2, 2)),
      panel.spacing = grid::unit(0.45, "lines")
    ) +
    ggplot2::labs(
      title = sprintf("A. Per-Species Integrative Morphospace Montage (%d Qualifying Species)", length(keep_tx)),
      subtitle = "Grey contours = full genus reference envelope | Filled colored symbols = all non-confirmed 5-stage calls + Types",
      x = x_lbl, y = y_lbl
    )
  list(plot = p_out, n_rows = n_rows, n_taxa = length(keep_tx))
}

build_step07a_map_montage_gg <- function(pts_g, pts_unc, m_ctx, active_taxa, map_sub = "", ncol_max = 5L) {
  cm_cols <- intersect(names(pts_g), names(pts_unc))
  all_p <- if (nrow(pts_g) > 0L && nrow(pts_unc) > 0L) rbind(pts_g[, cm_cols, drop = FALSE], pts_unc[, cm_cols, drop = FALSE]) else if (nrow(pts_g) > 0L) pts_g else pts_unc
  if (nrow(all_p) < 6L || !("plot_group" %in% names(all_p))) return(NULL)
  keep_tx <- .select_montage_taxa_07a(all_p, active_taxa, min_n = 3L, max_taxa = 20L)
  if (length(keep_tx) < 3L) return(NULL)

  pg <- pts_g[pts_g$plot_group %in% keep_tx, , drop = FALSE]
  pu <- pts_unc[pts_unc$plot_group %in% keep_tx, , drop = FALSE]
  cnt_g <- table(pg$plot_group)
  strip_lvls <- .fmt_montage_taxon_strip_07a(keep_tx, cnt_g)
  if (nrow(pg) > 0L) pg$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(pg$plot_group, cnt_g), levels = strip_lvls)
  if (nrow(pu) > 0L) pu$taxon_strip <- factor(.fmt_montage_taxon_strip_07a(pu$plot_group, cnt_g), levels = strip_lvls)
  ncol_use <- min(as.integer(ncol_max), max(3L, ceiling(sqrt(length(keep_tx)))))
  n_rows <- as.integer(ceiling(length(keep_tx) / ncol_use))

  sf_pair <- if (isTRUE(m_ctx$projected) && exists(".get_cached_na_sf", mode = "function")) .get_cached_na_sf(m_ctx$crs) else list(land = NULL, states = NULL)
  pm <- ggplot2::ggplot()
  if (isTRUE(m_ctx$projected) && !is.null(sf_pair$states)) {
    if (!is.null(sf_pair$land)) pm <- pm + ggplot2::geom_sf(data = sf_pair$land, fill = "#FAFAFA", color = "#CBD5E1", linewidth = 0.18, inherit.aes = FALSE)
    pm <- pm + ggplot2::geom_sf(data = sf_pair$states, fill = "#FAFAFA", color = "#CBD5E1", linewidth = 0.16, inherit.aes = FALSE)
  } else if (requireNamespace("maps", quietly = TRUE)) {
    st_d <- tryCatch(ggplot2::map_data("state"), error = function(e) NULL)
    if (!is.null(st_d)) pm <- pm + ggplot2::geom_polygon(data = st_d, ggplot2::aes(x = .data$long, y = .data$lat, group = .data$group), fill = "#FAFAFA", color = "#CBD5E1", linewidth = 0.16)
  }

  if (nrow(pg) > 0L) {
    is_c <- as.character(pg$treatment_call) == "Confirmed_Species"
    pg_c <- do.call(rbind, lapply(split(pg[is_c, , drop = FALSE], pg$taxon_strip[is_c]), function(dd) {
      if (nrow(dd) > 400L) dd[unique(round(seq(1L, nrow(dd), length.out = 400L))), , drop = FALSE] else dd
    }))
    pg_nc <- pg[!is_c, , drop = FALSE]
    if (!is.null(pg_c) && nrow(pg_c) > 0L) {
      pm <- pm + ggplot2::geom_point(data = pg_c, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.05, stroke = 0.20, alpha = 0.30, color = "#1E3A5F", inherit.aes = FALSE, show.legend = FALSE)
    }
    if (nrow(pg_nc) > 0L) {
      # Layer Subspecies/Plasticity first, then rare Hybrids/Cryptics/Misids on very top — ALL vividly filled!
      rare_t <- c("Hybrid_Introgressant", "Putative_Cryptic_Species", "Type_Synonymy_Candidate", "Misidentification_Reassign", "Confirmed_Type_Control", "Candidate_Novel_Species_CCS", "Unconfirmed_Candidate_Species_UCS", "Recommended_New_Species", "Recommended_Infraspecific_Variety")
      pg_sub <- pg_nc[!(as.character(pg_nc$treatment_call) %in% rare_t), , drop = FALSE]
      pg_top <- pg_nc[as.character(pg_nc$treatment_call) %in% rare_t, , drop = FALSE]
      if (nrow(pg_sub) > 0L) {
        pm <- pm + ggplot2::geom_point(data = pg_sub, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.50, stroke = 0.30, alpha = 0.88, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
      }
      if (nrow(pg_top) > 0L) {
        pm <- pm + ggplot2::geom_point(data = pg_top, ggplot2::aes(x = .data$map_x, y = .data$map_y, fill = .data$treatment_call, shape = .data$treatment_call), size = 1.75, stroke = 0.38, alpha = 0.94, color = "#111827", inherit.aes = FALSE, show.legend = FALSE)
      }
    }
    g_tiers <- c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Conditional_Deme_Hull")
    gl_v <- if ("geno_linkage_tier" %in% names(pg)) trimws(as.character(pg$geno_linkage_tier)) else rep("", nrow(pg))
    gp_v <- if ("genomic_propagation_tier" %in% names(pg)) trimws(as.character(pg$genomic_propagation_tier)) else rep("", nrow(pg))
    g_pts <- pg[(!is.na(gl_v) & gl_v %in% g_tiers) | (!is.na(gp_v) & gp_v %in% g_tiers), , drop = FALSE]
    if (nrow(g_pts) > 0L) pm <- pm + ggplot2::geom_point(data = g_pts, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 3L, size = 1.9, stroke = 0.65, color = "#B45309", inherit.aes = FALSE, show.legend = FALSE)
  }
  cm2 <- intersect(names(pg), names(pu))
  pt_t <- if (nrow(pg) > 0L && nrow(pu) > 0L) rbind(pg[, cm2, drop = FALSE], pu[, cm2, drop = FALSE]) else if (nrow(pu) > 0L) pu else pg
  pm <- .overlay_faceted_types_07a(pm, pt_t, "map_x", "map_y", show_uncertain = TRUE)

  if (isTRUE(m_ctx$projected) && !is.null(m_ctx$bbox_proj)) {
    pm <- pm + ggplot2::coord_sf(
      crs = m_ctx$crs,
      xlim = c(as.numeric(m_ctx$bbox_proj["xmin"]), as.numeric(m_ctx$bbox_proj["xmax"])),
      ylim = c(as.numeric(m_ctx$bbox_proj["ymin"]), as.numeric(m_ctx$bbox_proj["ymax"])),
      expand = FALSE
    )
  } else {
    pm <- pm + ggplot2::coord_fixed(ratio = 1.25, xlim = m_ctx$xlim, ylim = m_ctx$ylim, expand = FALSE)
  }

  p_out <- pm +
    ggplot2::facet_wrap(~ taxon_strip, ncol = ncol_use, labeller = ggplot2::label_wrap_gen(width = 30L)) +
    ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, drop = FALSE) +
    ggplot2::scale_shape_manual(values = PACKERA_TREATMENT_FILLED_SHAPES, drop = FALSE) +
    theme_packera_pub(base_size = 8.8) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA),
      panel.grid.major = ggplot2::element_line(color = "#CBD5E1", linewidth = 0.20, linetype = "dotted"),
      axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold.italic", size = 7.4, margin = ggplot2::margin(2, 2, 2, 2)),
      panel.spacing = grid::unit(0.45, "lines"),
      legend.position = "none"
    ) +
    ggplot2::labs(
      title = sprintf("B. Per-Species Geographic Distribution, Non-Confirmed Calls & Type Localities (%d Species)", length(keep_tx)),
      subtitle = map_sub, x = NULL, y = NULL
    )
  list(plot = p_out, n_rows = n_rows, n_taxa = length(keep_tx))
}
