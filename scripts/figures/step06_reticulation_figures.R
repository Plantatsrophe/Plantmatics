# ==============================================================================
# Module: scripts/figures/step06_reticulation_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# 300-DPI PNG-only publication figure suite for Step 06 Reticulation,
# Coalescent gdi, Quartet Concordance, Phenotypic Affinity & Landscape Migration.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s06r_env <- environment()
if (!exists(".__PLANTMATICS_STEP06_RETIC_FIGS_LOADED__", envir = .s06r_env, inherits = FALSE) ||
    !exists("render_fig06b_reticulation_gdi_png", envir = .s06r_env, mode = "function", inherits = FALSE)) {

.theme_open_06b <- function(base_size = 10.6) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45), panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.fixed_tx_styles_06b <- function(tx_vec) {
  u <- sort(unique(as.character(tx_vec[!is.na(tx_vec) & nzchar(trimws(as.character(tx_vec)))])))
  sp <- u[grepl("^Packera[[:space:]]", u)]
  oth <- setdiff(u, sp)
  pal_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp) else get_combinatorial_palette_r(sp)
  shp_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp) else get_combinatorial_hollow_shapes_r(sp)
  pal_o <- if (length(oth) > 0L) stats::setNames(rep("#475569", length(oth)), oth) else character(0)
  shp_o <- if (length(oth) > 0L) stats::setNames(rep(1L, length(oth)), oth) else integer(0)
  list(pal = c(pal_sp, pal_o), shp = c(shp_sp, shp_o))
}

.gdi_sem_styles_06b <- function(cls_vec) {
  u <- sort(unique(as.character(cls_vec[!is.na(cls_vec) & nzchar(cls_vec)])))
  pal <- stats::setNames(character(length(u)), u)
  shp <- stats::setNames(integer(length(u)), u)
  for (cl in u) {
    lc <- tolower(cl)
    if (grepl("conspecific|lump", lc)) { pal[cl] <- "#D55E00"; shp[cl] <- 0L }
    else if (grepl("distinct|divergent|species", lc)) { pal[cl] <- "#009E73"; shp[cl] <- 5L }
    else if (grepl("ambiguous|incomplete|uncertain", lc)) { pal[cl] <- "#0072B2"; shp[cl] <- 1L }
    else { pal[cl] <- "#64748B"; shp[cl] <- 2L }
  }
  list(pal = pal, shp = shp)
}

.fmt_gdi_taxon_lab_06b <- function(vals) {
  vc <- gsub("^(Packera_sp_nov_|Packera[[:space:]]+sp\\.[[:space:]]*nov\\._)", "P. sp. nov. (", as.character(vals))
  vc <- ifelse(grepl("^P\\. sp\\. nov\\. \\(", vc), paste0(vc, ")"), abbreviate_icn_taxon(vc, abbreviate_genus = TRUE))
  as.expression(lapply(vc, function(s) format_icn_title_expr("", s, "", bold_all = FALSE)))
}

.humanize_bf_method_06b <- function(raw_s) {
  s <- tolower(trimws(as.character(raw_s)))
  if (grepl("bic_coalescent_mixture", s)) return("BIC Coalescent Mixture")
  if (grepl("bpp", s)) return("BPP MSC Bayes Factor")
  tools::toTitleCase(gsub("_", " ", s))
}

.render_gdi_panel_06b <- function(gdi_df, title_txt, empty_msg = "MSC gdi gated: single-tip backbone (n = 1/taxon)", diag_lines = NULL) {
  has_fin <- is.data.frame(gdi_df) && nrow(gdi_df) > 0L && ("coalescent_gdi" %in% names(gdi_df)) && any(is.finite(gdi_df$coalescent_gdi))
  if (!has_fin) {
    body_txt <- paste(c(empty_msg, diag_lines), collapse = "\n")
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("rect", xmin = 0.04, xmax = 0.96, ymin = 0.14, ymax = 0.86, fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.45) +
        ggplot2::annotate("text", x = 0.50, y = 0.50, label = body_txt, size = 3.25, color = "#334155", lineheight = 1.38) +
        ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
        ggplot2::labs(title = title_txt, subtitle = "MSC gdi requires >= 2 haplotypes/taxon to separate theta vs. tau", x = NULL, y = NULL) +
        theme_packera_pub(base_size = 10.6) +
        ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
                       plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.8, color = "#475569"))
    )
  }
  n_excl <- sum(!is.finite(gdi_df$coalescent_gdi))
  gd <- gdi_df[is.finite(gdi_df$coalescent_gdi), , drop = FALSE]
  gd$taxon <- factor(gd$taxon, levels = gd$taxon[order(gd$coalescent_gdi)])
  gd$cls_clean <- gsub("_", " ", as.character(gd$gdi_classification))
  st_g <- .gdi_sem_styles_06b(gd$cls_clean)
  bf_v <- if ("bf_method" %in% names(gd)) unique(stats::na.omit(trimws(as.character(gd$bf_method)))) else character(0)
  bf_v <- bf_v[nzchar(bf_v)]
  bf_tag <- if (length(bf_v) > 0L) .humanize_bf_method_06b(bf_v[1L]) else "MSC"
  ex_tag <- if (n_excl > 0L) sprintf("; %d single-sample lineages excluded", as.integer(n_excl)) else ""
  gdi_sub <- sprintf("%s (< 0.20 Conspecific | 0.20 to 0.70 Ambiguous | > 0.70 Distinct%s)", bf_tag, ex_tag)
  has_n <- "n_samples" %in% names(gd) && any(is.finite(suppressWarnings(as.numeric(gd$n_samples))))
  gd$val_lbl <- vapply(seq_len(nrow(gd)), function(i) {
    lo <- suppressWarnings(as.numeric(gd$gdi_ci_low[i])); hi <- suppressWarnings(as.numeric(gd$gdi_ci_high[i]))
    ns <- if (has_n) suppressWarnings(as.integer(gd$n_samples[i])) else NA_integer_
    ci_s <- if (is.finite(lo) && is.finite(hi)) sprintf(" [%.2f, %.2f]", lo, hi) else ""
    n_s <- if (is.finite(ns) && ns > 0L) sprintf(" (n = %d)", ns) else ""
    sprintf("%.2f%s%s", gd$coalescent_gdi[i], ci_s, n_s)
  }, character(1))
  y_pad <- if (nrow(gd) <= 3L) 0.72 else 0.48
  ggplot2::ggplot(gd, ggplot2::aes(x = .data$coalescent_gdi, y = .data$taxon, color = .data$cls_clean, shape = .data$cls_clean)) +
    ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEF2F2", alpha = 0.65) +
    ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#F8FAFC", alpha = 0.75) +
    ggplot2::annotate("rect", xmin = 0.70, xmax = 1.02, ymin = -Inf, ymax = Inf, fill = "#ECFDF5", alpha = 0.65) +
    ggplot2::geom_vline(xintercept = 0.20, linetype = "dashed", color = "#D55E00", linewidth = 0.60) +
    ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#009E73", linewidth = 0.60) +
    ggplot2::annotate("text", x = 0.10, y = Inf, label = "Conspecific", vjust = 1.45, size = 2.65, fontface = "bold", color = "#B45309") +
    ggplot2::annotate("text", x = 0.45, y = Inf, label = "Ambiguous Zone", vjust = 1.45, size = 2.65, fontface = "bold", color = "#475569") +
    ggplot2::annotate("text", x = 0.86, y = Inf, label = "Distinct Lineage", vjust = 1.45, size = 2.65, fontface = "bold", color = "#047857") +
    ggplot2::geom_segment(ggplot2::aes(x = .data$gdi_ci_low, xend = .data$gdi_ci_high, y = .data$taxon, yend = .data$taxon), linewidth = 1.05) +
    ggplot2::geom_point(shape = 16L, size = 4.2, color = "white", alpha = 0.90) +
    ggplot2::geom_point(size = 3.3, stroke = 1.30, fill = NA) +
    ggplot2::geom_label(ggplot2::aes(label = .data$val_lbl), vjust = -0.58, size = 2.80, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.88), linewidth = 0, label.padding = grid::unit(0.08, "lines"), show.legend = FALSE) +
    ggplot2::scale_color_manual(values = st_g$pal, name = "MSC Gate") +
    ggplot2::scale_shape_manual(values = st_g$shp, name = "MSC Gate") +
    ggplot2::scale_y_discrete(labels = .fmt_gdi_taxon_lab_06b, expand = ggplot2::expansion(add = c(y_pad, y_pad + 0.18))) +
    ggplot2::scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, by = 0.20), expand = c(0.01, 0.01)) +
    ggplot2::labs(title = title_txt, subtitle = gdi_sub, x = "Genealogical Divergence Index (gdi \u00b1 95% CI)", y = NULL) +
    .theme_open_06b(base_size = 10.6) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9.4), legend.position = "bottom")
}

.tier_phytop_gg <- function(conc_df, title_txt, focal_tx = "") {
  if (!is.data.frame(conc_df) || !all(c("public_phytop_ils_index", "public_phytop_ih_index") %in% names(conc_df))) {
    return(.tier_empty(title_txt, "PhyTop ILS/IH conflict tables not staged"))
  }
  ils <- suppressWarnings(as.numeric(conc_df$public_phytop_ils_index)); ih <- suppressWarnings(as.numeric(conc_df$public_phytop_ih_index))
  ok <- is.finite(ils) & is.finite(ih)
  if (!any(ok)) return(.tier_empty(title_txt, "No finite PhyTop ILS/IH indices matched"))
  df <- data.frame(taxon = as.character(conc_df$taxon[ok]), ils = ils[ok], ih = ih[ok], stringsAsFactors = FALSE)
  df$lbl <- abbreviate_icn_taxon(df$taxon, abbreviate_genus = TRUE)
  df$is_foc <- nzchar(focal_tx) & tolower(trimws(df$taxon)) == tolower(trimws(focal_tx))
  st <- .fixed_tx_styles_06b(df$taxon)
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  y_max <- max(0.24, max(df$ih, na.rm = TRUE) * 1.15)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$ils, y = .data$ih)) +
    ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed", color = "#94A3B8", linewidth = 0.50) +
    ggplot2::annotate("text", x = min(df$ils, na.rm = TRUE), y = 0.055, label = "IH = 0.05 introgression threshold", hjust = 0, vjust = 0, size = 2.55, color = "#64748B") +
    ggplot2::geom_point(shape = 16L, size = ifelse(df$is_foc, 5.2, 3.8), color = "white", alpha = 0.90) +
    ggplot2::geom_point(ggplot2::aes(color = .data$taxon, shape = .data$taxon), size = ifelse(df$is_foc, 4.1, 3.0), fill = NA, stroke = ifelse(df$is_foc, 1.55, 1.15)) +
    ggplot2::scale_color_manual(values = st$pal, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::scale_shape_manual(values = st$shp, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.10, 0.12))) +
    ggplot2::scale_y_continuous(limits = c(-0.015, y_max), expand = c(0.02, 0.02)) +
    ggplot2::labs(title = title_txt, subtitle = sprintf("Moore-Pollard & Mandel (2024) Hyb-Seq conflict (n = %d taxa; median ILS = %.2f)", nrow(df), stats::median(df$ils)), x = "PhyTop ILS Index", y = "PhyTop Introgression Index (IH)") +
    .theme_open_06b(base_size = 10.4) + ggplot2::theme(legend.position = "right") +
    ggplot2::guides(color = ggplot2::guide_legend(ncol = 1L, override.aes = list(size = 2.7)))
  lbl_sub <- df[df$is_foc | df$ih >= 0.045 | df$ils <= 0.79, , drop = FALSE]
  if (nrow(lbl_sub) > 0L && requireNamespace("ggrepel", quietly = TRUE)) {
    lbl_sub$expr <- format_icn_repel_plotmath_vec(ifelse(lbl_sub$is_foc, paste0(lbl_sub$lbl, " [FOCAL]"), lbl_sub$lbl), bold_all = FALSE)
    p <- p + ggrepel::geom_label_repel(data = lbl_sub, ggplot2::aes(x = .data$ils, y = .data$ih, label = .data$expr), parse = TRUE, size = 2.65, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.88), linewidth = 0.18, label.padding = grid::unit(0.10, "lines"), box.padding = 0.38, point.padding = 0.30, segment.color = "#64748B", segment.size = 0.40, max.overlaps = Inf, seed = 42L, show.legend = FALSE, inherit.aes = FALSE)
  }
  p
}

.abbr_quartet_split_06b <- function(split_str, fallback_id) {
  raw <- if (!is.na(split_str) && nzchar(trimws(split_str))) trimws(split_str) else trimws(fallback_id)
  abbr_tok <- function(s) {
    s <- trimws(gsub("_", " ", s))
    if (grepl("^Packera[[:space:]]+", s)) {
      ep <- sub("^Packera[[:space:]]+", "", s)
      return(paste0("P. ", substr(ep, 1L, min(4L, nchar(ep))), "."))
    }
    if (grepl("^[A-Z][a-z]+[[:space:]]+[a-z]+", s)) {
      pts <- strsplit(s, "[[:space:]]+")[[1L]]
      return(paste0(substr(pts[1L], 1L, 1L), ". ", substr(pts[2L], 1L, min(4L, nchar(pts[2L]))), "."))
    }
    substr(s, 1L, 12L)
  }
  if (grepl("\\|", raw)) {
    sides <- strsplit(raw, "\\|")[[1L]]
    fmt_s <- function(sd) paste(vapply(strsplit(sd, ",")[[1L]], abbr_tok, character(1)), collapse = " + ")
    return(paste(fmt_s(sides[1L]), "|", fmt_s(sides[2L])))
  }
  paste(vapply(strsplit(raw, ";")[[1L]], abbr_tok, character(1)), collapse = " / ")
}

.tier_quartet_gg <- function(svdq_df, focal_tx = "") {
  if (!is.data.frame(svdq_df) || nrow(svdq_df) == 0L || !("quartet_support" %in% names(svdq_df))) {
    return(.tier_empty("B. Quartet Topology Support", "Fewer than 4 taxa for quartet scoring"))
  }
  sd <- svdq_df[is.finite(suppressWarnings(as.numeric(svdq_df$quartet_support))), , drop = FALSE]
  if (nrow(sd) == 0L) return(.tier_empty("B. Quartet Topology Support", "No finite quartet support values"))
  sd$q_val <- as.numeric(sd$quartet_support)
  is_qcf <- "n_gene_trees" %in% names(sd)
  has_foc <- nzchar(focal_tx) && any(grepl(focal_tx, sd$quartet_id, fixed = TRUE))
  if (has_foc) {
    sd_f <- sd[grepl(focal_tx, sd$quartet_id, fixed = TRUE), , drop = FALSE]
    if (nrow(sd_f) >= 6L) sd <- sd_f
  }
  sd <- sd[order(-sd$q_val, sd$quartet_id), , drop = FALSE]
  sd <- utils::head(sd, 15L)
  bs_v <- if ("best_split" %in% names(sd)) as.character(sd$best_split) else rep("", nrow(sd))
  sd$short_q <- make.unique(vapply(seq_len(nrow(sd)), function(i) .abbr_quartet_split_06b(bs_v[i], sd$quartet_id[i]), character(1)), sep = " #")
  sd$short_q <- factor(sd$short_q, levels = rev(sd$short_q))
  sd$str_cls <- ifelse(sd$q_val >= 0.45, "Strong", "Moderate")
  x_hi <- max(0.64, max(sd$q_val, na.rm = TRUE) + 0.08)
  ttl <- if (is_qcf) "B. Hyb-Seq Gene-Tree Quartet Concordance (qCF1)" else "B. SVDquartets Topology Support"
  sub_t <- if (is_qcf) sprintf("Top %d %squartets (median %d gene trees; dashed = 1/3 random resolution)", nrow(sd), if (has_foc) "focal " else "", as.integer(stats::median(as.numeric(sd$n_gene_trees), na.rm = TRUE))) else sprintf("Top %d quartets (dashed = 1/3 random resolution)", nrow(sd))
  ggplot2::ggplot(sd, ggplot2::aes(x = .data$q_val, y = .data$short_q)) +
    ggplot2::geom_segment(ggplot2::aes(x = 1 / 3, xend = .data$q_val, y = .data$short_q, yend = .data$short_q, color = .data$str_cls), linewidth = 0.90, show.legend = FALSE) +
    ggplot2::geom_vline(xintercept = 1 / 3, linetype = "dashed", color = "#64748B", linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(color = .data$str_cls), shape = 21L, fill = "white", size = 3.0, stroke = 1.20, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$q_val)), hjust = -0.35, size = 2.65, fontface = "bold", color = "#0F172A") +
    ggplot2::annotate("text", x = 1 / 3 + 0.008, y = Inf, label = "Random (1/3)", hjust = 0, vjust = 1.35, size = 2.55, color = "#64748B") +
    ggplot2::scale_color_manual(values = c("Strong" = "#0072B2", "Moderate" = "#64748B")) +
    ggplot2::scale_x_continuous(limits = c(0.30, x_hi), breaks = seq(0.35, 0.95, by = 0.10), expand = c(0.01, 0.01)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.55, 1.35))) +
    ggplot2::labs(title = ttl, subtitle = sub_t, x = if (is_qcf) "Major Quartet Concordance Factor (qCF1)" else "Quartet Support", y = "Winning Bipartition") +
    .theme_open_06b(base_size = 10.4) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.0, face = "italic"))
}

.tier_morph_eco_gg <- function(me_df, title_txt, focal_tx = "") {
  if (!is.data.frame(me_df) || nrow(me_df) == 0L || !all(c("taxon", "morph_dist", "eco_dist") %in% names(me_df))) {
    return(.tier_empty(title_txt, "Step 04/05 morphometric & edaphic tables not staged for this run"))
  }
  d <- me_df[is.finite(me_df$morph_dist) & is.finite(me_df$eco_dist), , drop = FALSE]
  if (nrow(d) == 0L) return(.tier_empty(title_txt, "Zero finite morphometric/edaphic centroid distances"))
  st <- .fixed_tx_styles_06b(d$taxon)
  d$lbl <- abbreviate_icn_taxon(d$taxon, abbreviate_genus = TRUE)
  d$expr <- format_icn_repel_plotmath_vec(d$lbl, bold_all = FALSE)
  mx <- stats::median(d$morph_dist, na.rm = TRUE); my <- stats::median(d$eco_dist, na.rm = TRUE)
  sub_t <- if (nzchar(focal_tx)) sprintf("Standardized centroid distance from %s (lower-left = closest morphological & edaphic neighbors)", focal_tx) else "Standardized centroid distance from focal taxon"
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$morph_dist, y = .data$eco_dist)) +
    ggplot2::geom_vline(xintercept = mx, linetype = "dotted", color = "#94A3B8", linewidth = 0.50) +
    ggplot2::geom_hline(yintercept = my, linetype = "dotted", color = "#94A3B8", linewidth = 0.50) +
    ggplot2::geom_point(shape = 16L, size = 4.2, color = "white", alpha = 0.90) +
    ggplot2::geom_point(ggplot2::aes(color = .data$taxon, shape = .data$taxon), size = 3.2, fill = NA, stroke = 1.25) +
    ggplot2::scale_color_manual(values = st$pal, guide = "none") + ggplot2::scale_shape_manual(values = st$shp, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.12, 0.14))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.12, 0.14))) +
    ggplot2::labs(title = title_txt, subtitle = sub_t, x = "Morphometric Centroid Distance (Step 04 SD units)", y = "Edaphic & Climatic Niche Distance (Step 05 SD units)") +
    .theme_open_06b(base_size = 10.4)
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_label_repel(data = d, ggplot2::aes(x = .data$morph_dist, y = .data$eco_dist, label = .data$expr), parse = TRUE, size = 2.65, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.88), linewidth = 0.18, label.padding = grid::unit(0.10, "lines"), box.padding = 0.36, point.padding = 0.30, segment.color = "#64748B", segment.size = 0.40, max.overlaps = Inf, seed = 42L, show.legend = FALSE, inherit.aes = FALSE)
  }
  p
}

render_fig06b_reticulation_gdi_png <- function(out_png, tri_df, fbranch_df, gdi_df, feems_edges_df, mmrr_summary_df, organellar_placement_df = NULL, focal_taxon = "", intraspecific_mode = FALSE, coanc_df = NULL) {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PACKERA_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))

  lab_icn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  use_coanc <- isTRUE(intraspecific_mode) && !is.null(coanc_df) && is.data.frame(coanc_df) && nrow(coanc_df) >= 2L && ncol(coanc_df) >= 4L
  if (use_coanc) {
    ord_c <- order(as.character(coanc_df$coancestry_cluster), as.character(coanc_df$genetic_sample_id))
    co_s <- coanc_df[ord_c, , drop = FALSE]; id_c <- as.character(co_s$genetic_sample_id)
    mat_cols <- intersect(id_c, colnames(co_s))
    mat_c <- as.matrix(co_s[, mat_cols, drop = FALSE]); storage.mode(mat_c) <- "double"
    c_long <- expand.grid(s1 = id_c, s2 = mat_cols, stringsAsFactors = FALSE); c_long$val <- as.numeric(mat_c)
    c_long$val[c_long$s1 == c_long$s2] <- NA_real_
    c_long$s1 <- factor(c_long$s1, levels = id_c); c_long$s2 <- factor(c_long$s2, levels = mat_cols)
    cl_rle <- rle(as.character(co_s$coancestry_cluster)); cl_div <- utils::head(cumsum(cl_rle$lengths), -1L) + 0.5
    p_tri <- ggplot2::ggplot(c_long, ggplot2::aes(x = .data$s2, y = .data$s1, fill = .data$val)) +
      ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.30) +
      ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#0072B2", na.value = "#E2E8F0", name = "Co-ancestry") +
      ggplot2::labs(title = "A. Intraspecific Deme Co-ancestry Matrix (RADpainter)", subtitle = "Self-diagonal masked (gray); lines mark co-ancestry cluster boundaries", x = "Donor Sample", y = "Recipient Sample") +
      theme_packera_pub(base_size = 10.4) +
      ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 8.0), axis.text.y = ggplot2::element_text(size = 8.0),
                     plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
    if (length(cl_div) > 0L) p_tri <- p_tri + ggplot2::geom_hline(yintercept = cl_div, color = "#334155", linewidth = 0.45) + ggplot2::geom_vline(xintercept = cl_div, color = "#334155", linewidth = 0.45)
  } else {
    tri_bound <- data.frame(h = c(0.0, 0.5, 1.0, 0.0), q12 = c(0.0, 1.0, 0.0, 0.0))
    tri_ok <- if (is.data.frame(tri_df) && all(c("hybrid_index_h", "interspecific_ancestry_q12") %in% names(tri_df))) tri_df[is.finite(tri_df$hybrid_index_h) & is.finite(tri_df$interspecific_ancestry_q12), , drop = FALSE] else data.frame()
    lm_pts <- data.frame(h = c(0.5, 0.5, 0.25, 0.75), q12 = c(1.0, 0.5, 0.5, 0.5))
    p2_lbl <- if (nrow(tri_ok) > 0L && sum(tri_ok$hybrid_index_h >= 0.85, na.rm = TRUE) == 0L) "Pure P2 (n = 0 seq.)" else "Pure P2"
    lm_txt <- data.frame(h = c(0.0, 1.0, 0.5, 0.5, 0.215, 0.785), q12 = c(-0.055, -0.055, 1.055, 0.552, 0.51, 0.51),
                         lbl = c("Pure P1", p2_lbl, "F1 (0.5, 1.0)", "F2 (0.5, 0.5)", "BC1-P1", "BC1-P2"),
                         hj = c(0.15, 0.85, 0.5, 0.5, 1.0, 0.0), stringsAsFactors = FALSE)
    p_tri <- ggplot2::ggplot() +
      ggplot2::geom_path(data = tri_bound, ggplot2::aes(x = .data$h, y = .data$q12), linetype = "dashed", color = "#64748B", linewidth = 0.70) +
      ggplot2::geom_point(data = lm_pts, ggplot2::aes(x = .data$h, y = .data$q12), shape = 3L, size = 2.1, color = "#64748B", stroke = 0.85) +
      ggplot2::geom_text(data = lm_txt, ggplot2::aes(x = .data$h, y = .data$q12, label = .data$lbl, hjust = .data$hj), size = 2.55, color = "#64748B") +
      ggplot2::labs(title = "A. Interspecific Ancestry Triangle (h vs. Q12)", subtitle = "Permanent monograph taxon markers; crosshairs mark theoretical F1/F2/BC1", x = "Hybrid Index (h)", y = "Interspecific Ancestry (Q12)") +
      ggplot2::coord_cartesian(xlim = c(-0.06, 1.06), ylim = c(-0.09, 1.09), clip = "off") + .theme_open_06b(base_size = 10.6)
    if (nrow(tri_ok) > 0L) {
      has_sp <- ("species_standardized" %in% names(tri_ok)) && any(!is.na(tri_ok$species_standardized) & nzchar(trimws(as.character(tri_ok$species_standardized))))
      if (has_sp) {
        tri_ok$grp_col <- trimws(as.character(tri_ok$species_standardized))
        st_tr <- .fixed_tx_styles_06b(tri_ok$grp_col)
        p_tri <- p_tri +
          ggplot2::geom_point(data = tri_ok, ggplot2::aes(x = .data$hybrid_index_h, y = .data$interspecific_ancestry_q12), shape = 16L, size = 4.1, color = "white", alpha = 0.88) +
          ggplot2::geom_point(data = tri_ok, ggplot2::aes(x = .data$hybrid_index_h, y = .data$interspecific_ancestry_q12, color = .data$grp_col, shape = .data$grp_col), size = 3.2, stroke = 1.25, fill = NA) +
          ggplot2::scale_color_manual(values = st_tr$pal, labels = lab_icn, name = "Taxon (Fixed Key)") +
          ggplot2::scale_shape_manual(values = st_tr$shp, labels = lab_icn, name = "Taxon (Fixed Key)")
      } else {
        tri_ok$cls_clean <- gsub("_", " ", as.character(tri_ok$hybrid_generation_class))
        p_tri <- p_tri +
          ggplot2::geom_point(data = tri_ok, ggplot2::aes(x = .data$hybrid_index_h, y = .data$interspecific_ancestry_q12, color = .data$cls_clean, shape = .data$cls_clean), size = 3.1, stroke = 1.15, fill = NA) +
          ggplot2::scale_color_manual(values = get_combinatorial_palette_r(sort(unique(tri_ok$cls_clean))), name = "Hybrid Class") +
          ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(sort(unique(tri_ok$cls_clean))), name = "Hybrid Class")
      }
      if ("hybrid_generation_class" %in% names(tri_ok)) {
        cls_sp <- split(tri_ok, gsub("_", " ", as.character(tri_ok$hybrid_generation_class)))
        ann_cl <- do.call(rbind, lapply(names(cls_sp), function(cn) {
          g <- cls_sp[[cn]]
          data.frame(x = stats::median(g$hybrid_index_h), y = max(g$interspecific_ancestry_q12) + 0.088, lbl = sprintf("%s\n(n = %d)", gsub("NonHybrid", "Non-Hybrid", cn), nrow(g)), stringsAsFactors = FALSE)
        }))
        p_tri <- p_tri + ggplot2::geom_label(data = ann_cl, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl), size = 2.45, color = "#1E293B", fill = grDevices::adjustcolor("white", alpha.f = 0.85), linewidth = 0.20, label.padding = grid::unit(0.12, "lines"), lineheight = 0.95, inherit.aes = FALSE)
      }
    }
  }

  pol_vals <- if (!is.null(fbranch_df) && "polarization_source" %in% names(fbranch_df)) { v <- gsub("_", " ", as.character(fbranch_df$polarization_source)); unique(v[!is.na(v) & nzchar(v)]) } else character(0)
  p_fb <- if (!is.null(fbranch_df) && nrow(fbranch_df) > 0L) {
    fb_d <- fbranch_df
    zv <- if ("jackknife_z" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$jackknife_z)) else if ("z_score" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$z_score)) else if ("Z_score" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$Z_score)) else rep(NA_real_, nrow(fb_d))
    pv <- if ("p_value" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$p_value)) else if ("f_branch_p" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$f_branch_p)) else rep(NA_real_, nrow(fb_d))
    fb_v <- suppressWarnings(as.numeric(fb_d$f_branch_fb))
    fb_d$z_val <- zv; fb_d$fb_val <- fb_v; fb_d$is_sig <- (is.finite(zv) & zv >= 3.0) | (is.finite(pv) & pv < 0.01)
    agg_fb <- stats::aggregate(fb_val ~ donor_taxon + recipient_taxon, data = fb_d, FUN = function(v) max(c(0.0, v), na.rm = TRUE))
    agg_z <- stats::aggregate(z_val ~ donor_taxon + recipient_taxon, data = fb_d, FUN = function(v) if (any(is.finite(v))) max(v, na.rm = TRUE) else NA_real_)
    agg_s <- stats::aggregate(is_sig ~ donor_taxon + recipient_taxon, data = fb_d, FUN = any)
    fb_m <- merge(merge(agg_fb, agg_z, by = c("donor_taxon", "recipient_taxon"), all.x = TRUE), agg_s, by = c("donor_taxon", "recipient_taxon"), all.x = TRUE)
    don_u <- sort(unique(as.character(fb_m$donor_taxon))); rec_u <- sort(unique(as.character(fb_m$recipient_taxon)))
    grid_fb <- expand.grid(donor_taxon = don_u, recipient_taxon = rec_u, stringsAsFactors = FALSE)
    fb_p <- merge(grid_fb, fb_m, by = c("donor_taxon", "recipient_taxon"), all.x = TRUE)
    fb_p$is_diag <- fb_p$donor_taxon == fb_p$recipient_taxon
    fb_p$cell_lbl <- ifelse(fb_p$is_diag, "\u2014", ifelse(!is.na(fb_p$fb_val) & fb_p$fb_val >= 0.005, paste0(sprintf("%.2f", fb_p$fb_val), ifelse(!is.na(fb_p$is_sig) & fb_p$is_sig, "*", "")), ""))
    fb_p$txt_col <- ifelse(fb_p$is_diag, "#94A3B8", ifelse(!is.na(fb_p$fb_val) & fb_p$fb_val >= 0.40, "white", "#0F172A"))
    max_fb <- max(c(0.0, fb_p$fb_val), na.rm = TRUE); max_z <- if (any(is.finite(fb_p$z_val))) max(fb_p$z_val[which.max(fb_p$fb_val)], na.rm = TRUE) else NA_real_
    n_sig <- sum(!is.na(fb_p$is_sig) & fb_p$is_sig & !is.na(fb_p$fb_val) & fb_p$fb_val > 0)
    pol_s <- if (length(pol_vals) > 0L) pol_vals[1L] else "Dsuite Dtrios"
    fb_sub <- if (is.finite(max_z) && max_fb > 0.005) sprintf("%s | Max f_b = %.2f (Z = %.2f; %d/%d pairs >= Z=3)", pol_s, max_fb, max_z, as.integer(n_sig), sum(!is.na(fb_p$fb_val))) else sprintf("%s | Zero excess introgression (0/%d pairs >= Z=3)", pol_s, sum(!is.na(fb_p$fb_val)))
    ggplot2::ggplot(fb_p, ggplot2::aes(x = .data$donor_taxon, y = .data$recipient_taxon, fill = .data$fb_val)) +
      ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.50) +
      ggplot2::geom_text(ggplot2::aes(label = .data$cell_lbl), size = 3.0, fontface = ifelse(fb_p$is_diag, "plain", "bold"), color = fb_p$txt_col) +
      ggplot2::scale_fill_gradientn(colors = c("#F8FAFC", "#FDE68A", "#EA580C", "#7C2D12"), values = c(0, 0.15, 0.55, 1.0), limits = c(0, 1), na.value = "#E2E8F0", name = expression(italic(f)[b])) +
      ggplot2::scale_x_discrete(labels = .fmt_gdi_taxon_lab_06b) + ggplot2::scale_y_discrete(labels = .fmt_gdi_taxon_lab_06b) +
      ggplot2::labs(title = "B. Tree-Guided Introgression (Dsuite f-branch)", subtitle = fb_sub, x = "Candidate Donor (P3)", y = "Recipient Branch") +
      theme_packera_pub(base_size = 10.4) +
      ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 32, hjust = 1, size = 8.4), axis.text.y = ggplot2::element_text(size = 8.4),
                     plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
  } else empty_packera_panel_gg("B. Tree-Guided Introgression (f-branch)", "Fewer than 4 lineages for f-branch ABBA/BABA", void_theme = TRUE, text_size = 3.6, text_color = "#111827")

  p_gdi <- .render_gdi_panel_06b(gdi_df, "C. Invariant-Site Coalescent Delimitation (gdi)", empty_msg = "Coalescent gdi metrics unavailable")

  mm_sub <- if (!is.null(mmrr_summary_df) && nrow(mmrr_summary_df) > 0L && is.finite(mmrr_summary_df$mmrr_beta_ibd[1L])) {
    if (is.finite(mmrr_summary_df$mmrr_beta_ibe[1L])) {
      sprintf("MLPE/MSR: \u03b2_IBD = %.2f (%s) | \u03b2_IBE = %.2f (%s)", mmrr_summary_df$mmrr_beta_ibd[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibd[1L]), mmrr_summary_df$mmrr_beta_ibe[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibe[1L]))
    } else sprintf("MLPE (IBD-only): \u03b2_IBD = %.2f (%s)", mmrr_summary_df$mmrr_beta_ibd[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibd[1L]))
  } else "Insufficient georeferenced samples for MLPE / MSR"
  fe_use <- feems_edges_df
  if (!is.null(fe_use) && nrow(fe_use) > 0L && exists("filter_map_occurrences_r", mode = "function")) {
    fe_a <- filter_map_occurrences_r(fe_use, lon_col = "lon_a", lat_col = "lat_a")$clean_df
    fe_use <- if (nrow(fe_a) > 0L) filter_map_occurrences_r(fe_a, lon_col = "lon_b", lat_col = "lat_b")$clean_df else fe_a
  }
  mig_col <- if (!is.null(fe_use) && "laplacian_ibd_resid_migration" %in% names(fe_use)) "laplacian_ibd_resid_migration" else if (!is.null(fe_use) && "feems_log_migration" %in% names(fe_use)) "feems_log_migration" else ""
  p_feems <- if (!is.null(fe_use) && nrow(fe_use) > 0L && nzchar(mig_col)) {
    pts <- unique(rbind(data.frame(lon = fe_use$lon_a, lat = fe_use$lat_a), data.frame(lon = fe_use$lon_b, lat = fe_use$lat_b)))
    fe_use$mig_plot_val <- suppressWarnings(as.numeric(fe_use[[mig_col]]))
    m_lim <- max(0.25, max(abs(fe_use$mig_plot_val), na.rm = TRUE))
    feems_plot <- NULL
    if (exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
      map_ctx <- build_na_projected_basemap_gg(pts$lon, pts$lat, target_crs = 5070L)
      pts_p <- project_lonlat_points_r(pts, map_ctx, lon_col = "lon", lat_col = "lat")
      ea_p <- project_lonlat_points_r(fe_use, map_ctx, lon_col = "lon_a", lat_col = "lat_a")
      eb_p <- project_lonlat_points_r(fe_use, map_ctx, lon_col = "lon_b", lat_col = "lat_b")
      if (nrow(ea_p) == nrow(fe_use) && nrow(eb_p) == nrow(fe_use)) {
        seg_p <- data.frame(x = ea_p$map_x, y = ea_p$map_y, xend = eb_p$map_x, yend = eb_p$map_y, mig_plot_val = fe_use$mig_plot_val)
        feems_plot <- map_ctx$plot +
          ggplot2::geom_segment(data = seg_p, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), color = "white", linewidth = 2.0, alpha = 0.72, inherit.aes = FALSE) +
          ggplot2::geom_segment(data = seg_p, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend, color = .data$mig_plot_val), linewidth = 1.25, inherit.aes = FALSE) +
          ggplot2::geom_point(data = pts_p, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 21L, size = 3.0, stroke = 1.15, fill = "white", color = "#0F172A", inherit.aes = FALSE) +
          ggplot2::scale_color_gradient2(low = "#D55E00", mid = "#CBD5E1", high = "#0072B2", midpoint = 0.0, limits = c(-m_lim, m_lim), name = "IBD Resid.\n(+Corridor / -Barrier)") +
          ggplot2::labs(title = "D. Laplacian IBD-Residual Migration & MLPE/MSR", subtitle = mm_sub) +
          theme_packera_pub(base_size = 10.4) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
      }
    }
    if (is.null(feems_plot)) {
      feems_plot <- ggplot2::ggplot() +
        ggplot2::geom_segment(data = fe_use, ggplot2::aes(x = .data$lon_a, y = .data$lat_a, xend = .data$lon_b, yend = .data$lat_b, color = .data$mig_plot_val), linewidth = 1.25) +
        ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$lon, y = .data$lat), shape = 21L, size = 2.9, stroke = 1.1, fill = "white", color = "#0F172A") +
        ggplot2::scale_color_gradient2(low = "#D55E00", mid = "#CBD5E1", high = "#0072B2", midpoint = 0.0, limits = c(-m_lim, m_lim), name = "IBD Resid.") +
        ggplot2::labs(title = "D. Laplacian IBD-Residual Migration & MLPE/MSR", subtitle = mm_sub, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)") + .theme_open_06b(base_size = 10.4)
    }
    feems_plot
  } else empty_packera_panel_gg("D. Landscape Genomics (MLPE / MSR)", mm_sub, void_theme = TRUE, text_size = 3.6, text_color = "#111827")

  ann_sub <- if (!is.null(organellar_placement_df) && nrow(organellar_placement_df) > 0L && ("locus" %in% names(organellar_placement_df))) {
    ltab <- table(as.character(organellar_placement_df$locus))
    sprintf("GenBank/BOLD 11-mer locus placement: n = %d (%s)", nrow(organellar_placement_df), paste(sprintf("%s = %d", names(ltab), as.integer(ltab)), collapse = ", "))
  } else NULL
  ft_6b <- trimws(as.character(focal_taxon))
  t6b_expr <- if (nzchar(ft_6b) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("[Tier 1 - NextRAD] ", ft_6b, if (isTRUE(intraspecific_mode)) ": Co-ancestry, Coalescent gdi & Migration" else ": Reticulation, Coalescent gdi & Migration", bold_all = TRUE)
  } else if (nzchar(ft_6b)) paste0("[Tier 1 - NextRAD] ", ft_6b, ": Reticulation, Coalescent gdi & Migration") else "Reticulation Dynamics, Coalescent gdi & Landscape Migration [Tier 1 - NextRAD]"
  p_a_out <- if (!use_coanc && exists("free", envir = asNamespace("patchwork"))) patchwork::free(p_tri, type = "label", side = "l") else p_tri
  combo <- (p_a_out | p_fb) / (p_gdi | p_feems) +
    patchwork::plot_annotation(title = t6b_expr, subtitle = ann_sub, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 9.8, color = "#475569")))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  save_packera_png_300(combo, out_png, width = 15.2, height = 11.0, dpi = 300L)
  invisible(out_png)
}

assign(".__PLANTMATICS_STEP06_RETIC_FIGS_LOADED__", TRUE, envir = .s06r_env)
}
