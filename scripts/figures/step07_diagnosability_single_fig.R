if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07_diagnosability_single_fig.R
# Single-Lineage (Uniform_Single_Species, G = 1) 4-Panel 300-DPI PNG Stage 6
# Cohesion & Species Profile Plate:
#   Panel A: Intraspecific Morphospace Cohesion (PC1 vs PC2, 75% ellipse, authority/type)
#   Panel B: Characteristic Ecological & Edaphic Envelope (ultramafic/azonal-aware)
#   Panel C: Core Herbarium Diagnostic Trait Profile (normalized median/IQR + physical values)
#   Panel D: Adaptive Genomic & Cytological Support across Tiers 1 to 4
# ==============================================================================

.select_single_lineage_eco_axes <- function(df) {
  n_tot <- nrow(df)
  if (n_tot < 4L) return(character(0))
  ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, n_tot)
  ed_pat <- "soil|bedrock|lithic|wetland|ilr_|topo_|elev|ultramafic|carbonate"

  has_fin <- function(cl) {
    if (!(cl %in% names(df))) return(0L)
    v <- suppressWarnings(as.numeric(df[[cl]]))
    m <- if (grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    vv <- v[m & is.finite(v)]
    if (length(vv) < 5L) return(0L)
    length(vv)
  }

  # Ultramafic / serpentine endemic check (low Ca:Mg + elevated Ni/Cr)
  if (has_fin("soil_ca_mg_molar_ratio") >= 8L && has_fin("soil_ultramafic_ni_cr_index") >= 8L) {
    ca_mg <- suppressWarnings(as.numeric(df$soil_ca_mg_molar_ratio[ed_ok]))
    ni_cr <- suppressWarnings(as.numeric(df$soil_ultramafic_ni_cr_index[ed_ok]))
    ok_u <- is.finite(ca_mg) & is.finite(ni_cr)
    if (sum(ok_u) >= 8L && stats::median(ca_mg[ok_u]) <= 1.0 && stats::median(ni_cr[ok_u]) >= 3.7 &&
        stats::sd(ca_mg[ok_u]) > 1e-6 && stats::sd(ni_cr[ok_u]) > 1e-6) {
      return(c("soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"))
    }
  }

  cands <- intersect(c(
    "fine_soil_ph", "lithic_outcrop_index", "fine_soil_sand",
    "bio5_max_temp_warmest_month", "bio12_precip_annual", "bio5_max_temp_warmest",
    "maritime_continentality_idx", "elevation_m", "fine_soil_clay", "wetland_seepage_index"
  ), names(df))

  valid_c <- character(0)
  for (cl in cands) {
    v <- suppressWarnings(as.numeric(df[[cl]]))
    m <- if (grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    vv <- v[m & is.finite(v)]
    if (length(vv) >= 6L && stats::sd(vv) > 1e-6) valid_c <- c(valid_c, cl)
  }
  if (length(valid_c) < 2L) return(valid_c)

  # Pick first non-collinear pair prioritizing distinct ecological domains
  ax1 <- valid_c[1L]
  v1 <- suppressWarnings(as.numeric(df[[ax1]]))
  for (cl in valid_c[-1L]) {
    v2 <- suppressWarnings(as.numeric(df[[cl]]))
    ok <- is.finite(v1) & is.finite(v2)
    if (sum(ok) < 6L) next
    r_val <- suppressWarnings(stats::cor(v1[ok], v2[ok], method = "spearman"))
    if (!is.finite(r_val) || abs(r_val) <= 0.75) return(c(ax1, cl))
  }
  valid_c[1:2]
}

render_single_lineage_cohesion_png <- function(df, focal_taxon, out_png, src_dir = "") {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) return(invisible(NULL))
  n_tot <- nrow(df)
  if (n_tot < 3L) return(invisible(NULL))

  tier_v <- if ("determiner_tier" %in% names(df)) trimws(as.character(df$determiner_tier)) else rep("Tier_2_Silver", n_tot)
  is_type_v <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n_tot)
  n_types <- sum(is_type_v, na.rm = TRUE)
  auth_grp <- ifelse(is_type_v, "Type Control",
              ifelse(tier_v == "Tier_1_Gold", "Tier 1 Gold",
              ifelse(tier_v == "Tier_2_Silver", "Tier 2 Silver", "Tier 3 Bronze")))
  auth_lvls <- intersect(c("Type Control", "Tier 1 Gold", "Tier 2 Silver", "Tier 3 Bronze"), unique(auth_grp))
  auth_pal <- c("Type Control" = "#D55E00", "Tier 1 Gold" = "#0072B2", "Tier 2 Silver" = "#009E73", "Tier 3 Bronze" = "#666666")[auth_lvls]
  auth_shp <- c("Type Control" = 5L, "Tier 1 Gold" = 0L, "Tier 2 Silver" = 2L, "Tier 3 Bronze" = 1L)[auth_lvls]

  # Panel A: Intraspecific Morphospace Cohesion (PC1 vs PC2, fallback ECT_PC1 vs PC1)
  p1 <- NULL
  m_pairs <- list(c("PC1", "PC2"), c("ECT_PC1", "PC1"), c("blade_length_mm", "blade_width_mm"), c("aspect_ratio", "dissection_index"))
  for (mp in m_pairs) {
    if (!all(mp %in% names(df))) next
    xv <- suppressWarnings(as.numeric(df[[mp[1L]]])); yv <- suppressWarnings(as.numeric(df[[mp[2L]]]))
    ok_a <- is.finite(xv) & is.finite(yv)
    if (sum(ok_a) >= 4L && stats::sd(xv[ok_a]) > 1e-6 && stats::sd(yv[ok_a]) > 1e-6) {
      df_a <- data.frame(mx = xv[ok_a], my = yv[ok_a], auth = factor(auth_grp[ok_a], levels = auth_lvls))
      p1 <- ggplot2::ggplot(df_a, ggplot2::aes(x = .data$mx, y = .data$my, color = .data$auth, shape = .data$auth)) +
        ggplot2::geom_point(size = 2.1, stroke = 0.85, alpha = 0.88) +
        ggplot2::scale_color_manual(values = auth_pal, name = "Voucher Authority") +
        ggplot2::scale_shape_manual(values = auth_shp, name = "Voucher Authority") +
        ggplot2::labs(
          title = sprintf("A. Intraspecific Morphospace Cohesion (%s)", focal_taxon),
          subtitle = sprintf("Uniform single species (G=1; n=%d OTUs, %d types) | 75%% cohesion ellipse", n_tot, n_types),
          x = .pretty_s06_axis_label(mp[1L]), y = .pretty_s06_axis_label(mp[2L])
        ) +
        theme_packera_pub(base_size = 9.0)
      if (nrow(df_a) >= 8L) {
        p1 <- p1 + ggplot2::stat_ellipse(ggplot2::aes(group = 1), color = "#0072B2", level = 0.75, linewidth = 0.65, linetype = "dashed", inherit.aes = TRUE)
      }
      break
    }
  }
  if (is.null(p1)) {
    p1 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = sprintf("Uniform Single Species (G = 1; n = %d OTUs)\nInsufficient bivariate morphometric coverage.", n_tot), size = 3.2) +
      ggplot2::theme_void() + ggplot2::labs(title = sprintf("A. Intraspecific Morphospace Cohesion (%s)", focal_taxon))
  }

  # Panel B: Characteristic Ecological & Edaphic Envelope
  p2 <- NULL
  eco_ax <- .select_single_lineage_eco_axes(df)
  if (length(eco_ax) >= 2L) {
    ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, n_tot)
    ed_pat <- "soil|bedrock|lithic|wetland|ilr_|topo_|elev|ultramafic|carbonate"
    m1 <- if (grepl(ed_pat, eco_ax[1L], ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    m2 <- if (grepl(ed_pat, eco_ax[2L], ignore.case = TRUE)) ed_ok else rep(TRUE, n_tot)
    xv <- suppressWarnings(as.numeric(df[[eco_ax[1L]]])); yv <- suppressWarnings(as.numeric(df[[eco_ax[2L]]]))
    ok_b <- m1 & m2 & is.finite(xv) & is.finite(yv)
    if (sum(ok_b) >= 5L) {
      df_b <- data.frame(ex = xv[ok_b], ey = yv[ok_b], auth = factor(auth_grp[ok_b], levels = auth_lvls))
      mx <- stats::median(df_b$ex); my <- stats::median(df_b$ey)
      sub_b <- paste(strwrap(sprintf("Species niche envelope (n=%d): %s (med=%.2f) vs. %s (med=%.2f)",
        nrow(df_b), .pretty_s06_axis_label(eco_ax[1L]), mx, .pretty_s06_axis_label(eco_ax[2L]), my), width = 56L), collapse = "\n")
      p2 <- ggplot2::ggplot(df_b, ggplot2::aes(x = .data$ex, y = .data$ey, color = .data$auth, shape = .data$auth)) +
        ggplot2::geom_vline(xintercept = mx, linetype = "dotted", color = "#777777", linewidth = 0.45) +
        ggplot2::geom_hline(yintercept = my, linetype = "dotted", color = "#777777", linewidth = 0.45) +
        ggplot2::geom_point(size = 2.1, stroke = 0.85, alpha = 0.88) +
        ggplot2::scale_color_manual(values = auth_pal, guide = "none") +
        ggplot2::scale_shape_manual(values = auth_shp, guide = "none") +
        ggplot2::labs(
          title = "B. Characteristic Ecological & Edaphic Envelope",
          subtitle = sub_b,
          x = .pretty_s06_axis_label(eco_ax[1L]), y = .pretty_s06_axis_label(eco_ax[2L])
        ) +
        theme_packera_pub(base_size = 9.0)
    }
  }
  if (is.null(p2)) {
    p2 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient finite georeferenced ecological coverage\nfor bivariate niche envelope panel.", size = 3.2) +
      ggplot2::theme_void() + ggplot2::labs(title = "B. Characteristic Ecological & Edaphic Envelope")
  }

  # Panel C: Core Herbarium Diagnostic Trait Profile (normalized quantiles + physical median [IQR])
  p3 <- NULL
  trait_pool <- intersect(c(
    "blade_length_mm", "blade_width_mm", "aspect_ratio", "dissection_index",
    "petiole_to_blade_ratio", "margin_serration_index", "basal_cordate_index",
    "terminal_lobe_area_frac", "involucre_height_mm", "petiole_length_mm"
  ), names(df))
  t_rows <- list()
  for (tr in trait_pool) {
    vv <- suppressWarnings(as.numeric(df[[tr]]))
    vv <- vv[is.finite(vv)]
    if (length(vv) < 4L || stats::sd(vv) <= 1e-6) next
    qs <- as.numeric(stats::quantile(vv, c(0.10, 0.25, 0.50, 0.75, 0.90), na.rm = TRUE))
    rng <- max(1e-6, qs[5L] - qs[1L])
    fmt_v <- function(x) if (abs(x) >= 10) sprintf("%.1f", x) else if (abs(x) >= 0.1) sprintf("%.2f", x) else sprintf("%.3f", x)
    lbl_val <- sprintf("%s [%s to %s]", fmt_v(qs[3L]), fmt_v(qs[2L]), fmt_v(qs[4L]))
    t_rows[[length(t_rows) + 1L]] <- data.frame(
      trait = .pretty_s06_axis_label(tr), n_obs = length(vv),
      p10 = 0.0, p25 = (qs[2L] - qs[1L]) / rng, p50 = (qs[3L] - qs[1L]) / rng,
      p75 = (qs[4L] - qs[1L]) / rng, p90 = 1.0, lbl = lbl_val, stringsAsFactors = FALSE
    )
    if (length(t_rows) >= 6L) break
  }
  if (length(t_rows) >= 1L) {
    df_c <- do.call(rbind, t_rows)
    df_c$trait <- factor(df_c$trait, levels = rev(df_c$trait))
    p3 <- ggplot2::ggplot(df_c, ggplot2::aes(y = .data$trait)) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$p10, xend = .data$p90, yend = .data$trait), color = "#999999", linewidth = 0.5) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$p25, xend = .data$p75, yend = .data$trait), color = "#0072B2", linewidth = 2.4, alpha = 0.45) +
      ggplot2::geom_point(ggplot2::aes(x = .data$p50), shape = 1L, size = 2.6, stroke = 0.95, color = "#0072B2") +
      ggplot2::geom_text(ggplot2::aes(x = 1.04, label = .data$lbl), hjust = 0, size = 2.7, color = "#222222") +
      ggplot2::scale_x_continuous(limits = c(-0.04, 1.62), breaks = c(0.0, 0.5, 1.0), labels = c("P10", "Mid", "P90")) +
      ggplot2::labs(
        title = "C. Core Herbarium Diagnostic Trait Profile",
        subtitle = "Relative P10 to P90 whisker, IQR bar, and physical median [Q25 to Q75]",
        x = "Within-Species Relative Range (P10 to P90)", y = NULL
      ) +
      theme_packera_pub(base_size = 9.0)
  } else {
    p3 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient herbarium trait measurements\nfor diagnostic profile panel.", size = 3.2) +
      ggplot2::theme_void() + ggplot2::labs(title = "C. Core Herbarium Diagnostic Trait Profile")
  }

  # Panel D: Adaptive Genomic & Cytological Support across Tiers 1 to 4
  p4 <- .build_panel_d_genomic_cytology(df, rep(focal_taxon, n_tot), c(focal_taxon), c("#0072B2"), focal_taxon, src_dir = src_dir)

  comb <- if (requireNamespace("patchwork", quietly = TRUE)) {
    ((p1 | p2) / (p3 | p4)) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
  } else {
    p1
  }
  save_packera_png_300(comb, out_png, width = 12.6, height = 9.6)
}
