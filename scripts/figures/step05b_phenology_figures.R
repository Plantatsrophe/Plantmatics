if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Module: scripts/figures/step05b_phenology_figures.R
# Step 05 Plate 05B (`fig05b_hopkins_circular_phenology.png`):
# Observed Anthesis DOY vs. Latitude (Hopkins baseline + calendar month ticks),
# borderless Hopkins-Adjusted Polar Anthesis Clock, and unified 10th-90th / IQR /
# median Delta-DOY residual strips using locked monograph or EPA ecoregion keys.
# Pure POSIX ERE; strictly 300-DPI PNG-only.

.theme_open_05b <- function(base_size = 10.8) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45), panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.resolve_05b_groups_and_styles <- function(sub_p) {
  sp_raw <- resolve_plot_group_labels(sub_p)
  sp_u <- sort(unique(sp_raw[!is.na(sp_raw) & nzchar(sp_raw) & sp_raw != "Unknown"]))
  is_focal <- length(sp_u) <= 1L
  focal_sp <- if (length(sp_u) == 1L) sp_u[1L] else ""
  if (!is_focal) {
    pal <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_u) else get_combinatorial_palette_r(sp_u)
    shp <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_u) else get_combinatorial_hollow_shapes_r(sp_u)
    return(list(group_vec = sp_raw, active = sp_u, pal = pal, shp = shp, is_focal = FALSE, focal_sp = "", leg_title = "Taxon (Fixed Monograph Key)", is_sp_grp = TRUE))
  }
  for (ecol in c("ecotype_regime", "analysis_group")) {
    if (ecol %in% names(sub_p)) {
      ev <- trimws(as.character(sub_p[[ecol]]))
      eu <- sort(unique(ev[!is.na(ev) & nzchar(ev) & grepl("^(Ecotype|Morphotype)_", ev)]))
      if (length(eu) >= 2L) {
        pal_e <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(eu) else get_combinatorial_palette_r(eu)
        shp_e <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(eu) else get_combinatorial_hollow_shapes_r(eu)
        return(list(group_vec = ifelse(ev %in% eu, ev, ""), active = eu, pal = pal_e, shp = shp_e, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Ecotype / Morphotype", is_sp_grp = FALSE))
      }
    }
  }
  if ("regional_group" %in% names(sub_p)) {
    rv <- trimws(as.character(sub_p$regional_group))
    ok_r <- !is.na(rv) & nzchar(rv) & !(tolower(rv) %in% c("na", "nan", "none", "unknown", "unassigned"))
    if (sum(ok_r) >= 10L) {
      rtab <- sort(table(rv[ok_r]), decreasing = TRUE)
      min_r <- if (sum(rtab >= 5L) >= 2L) 5L else 3L
      top_r <- sort(utils::head(names(rtab)[rtab >= min_r], 8L))
      if (length(top_r) >= 2L) {
        pal_r <- if (exists("get_cvd_group_palette_r", mode = "function")) get_cvd_group_palette_r(top_r) else get_combinatorial_palette_r(top_r)
        shp_r <- if (exists("get_cvd_group_shapes_r", mode = "function")) get_cvd_group_shapes_r(top_r) else get_combinatorial_hollow_shapes_r(top_r)
        return(list(group_vec = ifelse(rv %in% top_r, rv, ""), active = top_r, pal = pal_r, shp = shp_r, is_focal = TRUE, focal_sp = focal_sp, leg_title = "EPA Level III Ecoregion", is_sp_grp = FALSE))
      }
    }
  }
  act_fb <- if (length(sp_u) > 0L) sp_u else unique(sp_raw)
  pal_fb <- if (exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(act_fb) else get_combinatorial_palette_r(act_fb)
  shp_fb <- if (exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(act_fb) else get_combinatorial_hollow_shapes_r(act_fb)
  list(group_vec = sp_raw, active = act_fb, pal = pal_fb, shp = shp_fb, is_focal = TRUE, focal_sp = focal_sp, leg_title = "Focal Taxon", is_sp_grp = TRUE)
}

.add_repel_05b <- function(p, cent_df, pal_map, is_species = TRUE) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(cent_df$lbl, bold_all = FALSE) else gsub("_", " ", cent_df$lbl)
  rep_df <- data.frame(rx = cent_df$cx, ry = cent_df$cy, rlbl = lbl_clean, rcol = as.character(pal_map[cent_df$group]), stringsAsFactors = FALSE)
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = 3.00, parse = use_pm,
      label.size = 0.25, label.padding = grid::unit(0.14, "lines"),
      box.padding = 0.36, point.padding = 0.22, force = 2.6, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.doy_month_axis_05b <- function(doy_vals) {
  m_doy <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)
  m_nm <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  rng <- range(doy_vals[is.finite(doy_vals)], na.rm = TRUE)
  if (!all(is.finite(rng))) return(list(breaks = c(91, 121, 152, 182, 213), labels = c("Apr (91)", "May (121)", "Jun (152)", "Jul (182)", "Aug (213)")))
  keep <- which(m_doy >= (rng[1L] - 20) & m_doy <= (rng[2L] + 20))
  if (length(keep) < 3L) keep <- which(m_doy >= (rng[1L] - 45) & m_doy <= (rng[2L] + 45))
  if (length(keep) > 8L) keep <- keep[seq(1L, length(keep), by = 2L)]
  list(breaks = m_doy[keep], labels = sprintf("%s (%d)", m_nm[keep], as.integer(m_doy[keep])))
}

.pick_scalar_05b <- function(obj, keys) {
  if (!is.list(obj)) return(NA_real_)
  hit <- names(obj)[tolower(names(obj)) %in% tolower(keys)]
  if (length(hit) > 0L) { vv <- suppressWarnings(as.numeric(obj[[hit[1L]]])); vv <- vv[is.finite(vv)]; if (length(vv) > 0L) return(vv[1L]) }
  NA_real_
}

.build_panel_c_resid_05b <- function(sub_grp, active_present, pal_map, shp_map, is_sp_grp, pheno_summary, is_focal) {
  sub_r <- sub_grp[is.finite(sub_grp$ddoy) & sub_grp$plot_group_05b %in% active_present, , drop = FALSE]
  if (nrow(sub_r) == 0L) return(empty_packera_panel_gg("C. Circular Phenological Residuals", "No finite Hopkins residual values"))
  sum_df <- do.call(rbind, lapply(active_present, function(g) {
    v <- sub_r$ddoy[sub_r$plot_group_05b == g]; v <- v[is.finite(v)]
    if (length(v) == 0L) return(NULL)
    qs <- as.numeric(stats::quantile(v, probs = c(0.10, 0.25, 0.50, 0.75, 0.90), na.rm = TRUE, names = FALSE))
    data.frame(group = g, n = length(v), q10 = qs[1L], q25 = qs[2L], med = qs[3L], q75 = qs[4L], q90 = qs[5L], stringsAsFactors = FALSE)
  }))
  if (is.null(sum_df) || nrow(sum_df) == 0L) return(empty_packera_panel_gg("C. Circular Phenological Residuals", "Insufficient group residuals"))
  sum_df <- sum_df[order(sum_df$med, decreasing = FALSE), , drop = FALSE]
  ord_g <- sum_df$group
  sum_df$group_f <- factor(sum_df$group, levels = ord_g); sub_r$group_f <- factor(sub_r$plot_group_05b, levels = ord_g)
  show_pts <- isTRUE(nrow(sub_r) <= 400L)
  pts_df <- if (show_pts) sub_r else sub_r[sub_r$plot_group_05b %in% sum_df$group[sum_df$n <= 15L], , drop = FALSE]

  stat_str <- ""
  cf_val <- .pick_scalar_05b(pheno_summary, c("Circ_Watson_F", "circ_watson_f"))
  cp_val <- .pick_scalar_05b(pheno_summary, c("Circ_Perm_P", "circ_perm_p"))
  if (!isTRUE(is_focal) && is.finite(cf_val) && is.finite(cp_val)) {
    p_txt <- if (exists("format_p_val_exact", mode = "function")) format_p_val_exact(cp_val) else sprintf("P = %.4f", cp_val)
    stat_str <- sprintf(" | Circular phase F = %.1f (%s)", cf_val, p_txt)
  } else if (length(unique(sub_r$plot_group_05b)) >= 2L) {
    kt <- tryCatch(stats::kruskal.test(sub_r$ddoy ~ factor(sub_r$plot_group_05b)), error = function(e) NULL)
    if (!is.null(kt) && is.finite(kt$p.value)) {
      p_txt <- if (exists("format_p_val_exact", mode = "function")) format_p_val_exact(kt$p.value) else sprintf("P = %.4f", kt$p.value)
      stat_str <- sprintf(" | Regional Kruskal-Wallis %s", p_txt)
    }
  }
  ax_fn <- if (is_sp_grp && exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = (length(ord_g) > 5L)) else function(x) gsub("_", " ", as.character(x))
  x_lo <- min(-26, stats::quantile(sub_r$ddoy, 0.01, na.rm = TRUE) - 4, min(sum_df$q10, na.rm = TRUE) - 4)
  x_hi <- max(26, stats::quantile(sub_r$ddoy, 0.99, na.rm = TRUE) + 4, max(sum_df$q90, na.rm = TRUE) + 4)
  ann_y <- nrow(sum_df) + 0.80

  p <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = -Inf, xmax = -21, ymin = -Inf, ymax = Inf, fill = "#FFF7ED", alpha = 0.65) +
    ggplot2::annotate("rect", xmin = 21, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#FFF7ED", alpha = 0.65) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#64748B", linewidth = 0.62) +
    ggplot2::geom_vline(xintercept = c(-21, 21), linetype = "dashed", color = "#D55E00", linewidth = 0.62) +
    ggplot2::annotate("text", x = -21, y = ann_y, label = "-21 d (early allochronic)", hjust = 1.05, vjust = 0.3, size = 2.85, color = "#C2410C", fontface = "italic") +
    ggplot2::annotate("label", x = 0, y = ann_y, label = "0 d baseline", hjust = 0.5, vjust = 0.3, size = 2.80, color = "#475569", fill = "white", linewidth = 0, label.padding = grid::unit(0.10, "lines")) +
    ggplot2::annotate("text", x = 21, y = ann_y, label = "+21 d (late allochronic)", hjust = -0.05, vjust = 0.3, size = 2.85, color = "#C2410C", fontface = "italic")

  if (nrow(pts_df) > 0L) {
    p <- p + ggplot2::geom_point(
      data = pts_df, ggplot2::aes(x = .data$ddoy, y = .data$group_f, color = .data$plot_group_05b, shape = .data$plot_group_05b),
      position = ggplot2::position_jitter(height = 0.14, width = 0, seed = 42L),
      size = if (show_pts) 1.75 else 1.65, stroke = 0.65, alpha = if (show_pts) 0.46 else 0.58, fill = NA, show.legend = FALSE, na.rm = TRUE
    )
  }
  p +
    ggplot2::geom_segment(data = sum_df, ggplot2::aes(x = .data$q10, xend = .data$q90, y = .data$group_f, yend = .data$group_f), color = "#94A3B8", linewidth = 0.90, lineend = "round", show.legend = FALSE) +
    ggplot2::geom_segment(data = sum_df, ggplot2::aes(x = .data$q25, xend = .data$q75, y = .data$group_f, yend = .data$group_f, color = .data$group), linewidth = 3.6, lineend = "round", show.legend = FALSE) +
    ggplot2::geom_point(data = sum_df, ggplot2::aes(x = .data$med, y = .data$group_f), shape = 16L, size = 3.8, color = "white", show.legend = FALSE) +
    ggplot2::geom_point(data = sum_df, ggplot2::aes(x = .data$med, y = .data$group_f, color = .data$group, shape = .data$group), size = 2.9, stroke = 1.25, fill = NA, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = pal_map, guide = "none") + ggplot2::scale_shape_manual(values = shp_map, guide = "none") +
    ggplot2::scale_y_discrete(limits = ord_g, labels = ax_fn, expand = ggplot2::expansion(add = c(0.65, 1.25))) +
    ggplot2::coord_cartesian(xlim = c(x_lo, x_hi), clip = "off") + .theme_open_05b(base_size = 10.6) +
    ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(size = 9.4), plot.margin = ggplot2::margin(4, 12, 4, 6)) +
    ggplot2::labs(title = expression(bold("C. Circular Phenological Residuals (" * Delta * "DOY)")),
                  subtitle = paste0("Median, IQR (thick bar) & 10th to 90th percentile interval relative to Hopkins latitude expectation", stat_str),
                  x = expression("Hopkins-Adjusted Anthesis Residual " * Delta * "DOY (days)"), y = NULL)
}

render_step05b_phenology_plate_png <- function(
  df, baseline_info = NULL, out_pheno_path = "outputs/figures/fig05b_hopkins_circular_phenology.png",
  pheno_summary = NULL, bimod_info = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  fdir <- if (!is.null(out_pheno_path) && nzchar(out_pheno_path)) dirname(out_pheno_path) else "outputs/figures"
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  vdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(vdf) == 0L) return(invisible(""))

  vdf$doy_num <- suppressWarnings(as.numeric(vdf$doy))
  vdf$lat_num <- if ("decimalLatitude" %in% names(vdf)) suppressWarnings(as.numeric(vdf$decimalLatitude)) else suppressWarnings(as.numeric(vdf$latitude))
  vdf$hop_doy <- if ("hopkins_adjusted_doy" %in% names(vdf)) suppressWarnings(as.numeric(vdf$hopkins_adjusted_doy)) else vdf$doy_num
  vdf$ddoy <- rep(NA_real_, nrow(vdf))
  for (.dc in c("hopkins_adjusted_doy_resid", "delta_doy_resid", "delta_doy")) {
    if (.dc %in% names(vdf)) { dv <- suppressWarnings(as.numeric(vdf[[.dc]])); md <- !is.finite(vdf$ddoy) & is.finite(dv); if (any(md)) vdf$ddoy[md] <- dv[md] }
  }

  is_anth <- if ("anthesis_filter_status" %in% names(vdf)) {
    afs_l <- tolower(trimws(as.character(vdf$anthesis_filter_status)))
    grepl("^(verified|retained|pass|active)|anthesis", afs_l) & !grepl("unverified|excluded|sterile|fruiting|senescent", afs_l)
  } else if ("is_verified_anthesis" %in% names(vdf)) .step05_fig_bool01(vdf$is_verified_anthesis, nrow(vdf)) else rep(TRUE, nrow(vdf))
  is_late_ex <- rep(FALSE, nrow(vdf))
  for (.sc in intersect(c("anthesis_filter_status", "phenophase_status"), names(vdf))) {
    is_late_ex <- is_late_ex | (!is.na(vdf[[.sc]]) & grepl("Late_Fruiting_Senescent_Excluded|Unverified_Blank_Phenophase", trimws(as.character(vdf[[.sc]]))))
  }
  ok_adw <- if ("anthesis_dominance_weight" %in% names(vdf)) { adw_v <- suppressWarnings(as.numeric(vdf$anthesis_dominance_weight)); is.na(adw_v) | (adw_v >= 0.20) } else rep(TRUE, nrow(vdf))
  ok_doy <- is.finite(vdf$doy_num) & vdf$doy_num >= 1 & vdf$doy_num <= 366
  sub_p <- vdf[is_anth & !is_late_ex & ok_adw & ok_doy, , drop = FALSE]
  if (nrow(sub_p) == 0L) sub_p <- vdf[!is_late_ex & ok_adw & ok_doy, , drop = FALSE]
  if (nrow(sub_p) == 0L) return(invisible(""))
  n_total_anth <- nrow(sub_p)

  grp_info <- .resolve_05b_groups_and_styles(sub_p)
  sub_p$plot_group_05b <- grp_info$group_vec
  active_groups <- grp_info$active; pal_map <- grp_info$pal; shp_map <- grp_info$shp
  is_sp_grp <- isTRUE(grp_info$is_sp_grp)
  sub_grp <- sub_p[sub_p$plot_group_05b %in% active_groups, , drop = FALSE]
  if (nrow(sub_grp) == 0L) sub_grp <- sub_p
  cnt_map <- table(sub_grp$plot_group_05b)
  active_present <- active_groups[active_groups %in% names(cnt_map)]
  if (length(active_present) == 0L) active_present <- active_groups
  lbl_exprs <- if (is_sp_grp) format_icn_label_vec(active_present, abbreviate_genus = (length(active_present) > 5L), counts_map = cnt_map) else {
    stats::setNames(vapply(active_present, function(g) sprintf("%s (n=%d)", gsub("_", " ", g), as.integer(cnt_map[[g]])), character(1)), active_present)
  }

  sub_lat <- sub_grp[is.finite(sub_grp$lat_num) & sub_grp$lat_num >= 15.0 & sub_grp$lat_num <= 72.0, , drop = FALSE]
  ref_lat <- if (nrow(sub_lat) >= 2L) mean(sub_p$lat_num[is.finite(sub_p$lat_num)], na.rm = TRUE) else NA_real_
  b_lat <- .pick_scalar_05b(baseline_info, c("slope", "slope_lat"))
  b_yr <- .pick_scalar_05b(baseline_info, c("slope_year", "b_year"))
  sel_mod <- if (is.list(baseline_info) && !is.null(baseline_info$selected_model) && nzchar(trimws(as.character(baseline_info$selected_model)[1L]))) trimws(as.character(baseline_info$selected_model)[1L]) else ""
  n_inb_05b <- sum(.is_inbound_reassigned_05(sub_grp))
  n_str <- if (isTRUE(grp_info$is_focal) && !is_sp_grp && nrow(sub_grp) < n_total_anth) sprintf("Verified anthesis N = %s (%d ecoregions; %s total)", format(nrow(sub_grp), big.mark = ","), length(active_present), format(n_total_anth, big.mark = ",")) else sprintf("Verified anthesis N = %s", format(nrow(sub_grp), big.mark = ","))
  hop_sub <- paste(c(n_str, if (n_inb_05b > 0L) sprintf("[+%d inbound]", n_inb_05b) else NULL, if (nzchar(sel_mod)) gsub("_", " ", sel_mod) else NULL,
                     if (is.finite(b_lat)) sprintf("Slope = %+.2f d/\u00b0N", b_lat) else NULL, if (is.finite(b_yr)) sprintf("Secular = %+.3f d/yr", b_yr) else NULL), collapse = " | ")

  ord_key_05b <- NULL
  p_lat <- if (nrow(sub_lat) >= 2L) {
    ad_l <- add_adaptive_2d_layer_gg(ggplot2::ggplot(), sub_lat, "lat_num", "doy_num", "plot_group_05b", pal_map[active_present], shp_map[active_present], lbl_exprs, contour_level = 0.50, show_small_ellipses = FALSE, pad_frac = 0.10, overlay_types = TRUE, show_uncertain_coord = FALSE, repel_centroids = FALSE)
    if (!isTRUE(ad_l$is_high_n) && nrow(ad_l$centroids) >= 2L) {
      ad_l$plot <- ad_l$plot + ggplot2::geom_point(data = ad_l$centroids, ggplot2::aes(x = .data$cx, y = .data$cy), shape = 16L, size = 4.2, color = "white", alpha = 0.92, inherit.aes = FALSE, show.legend = FALSE) +
        ggplot2::geom_point(data = ad_l$centroids, ggplot2::aes(x = .data$cx, y = .data$cy, color = .data$group, shape = .data$group), size = 3.2, stroke = 1.25, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
    }
    ord_key_05b <- if (exists("build_ordination_symbol_key_gg", mode = "function")) build_ordination_symbol_key_gg(sub_lat, is_high_n = ad_l$is_high_n, show_uncertain_coord = FALSE) else NULL
    y_ax <- .doy_month_axis_05b(sub_lat$doy_num)
    p_l <- ad_l$plot +
      ggplot2::geom_smooth(data = sub_lat, mapping = ggplot2::aes(x = .data$lat_num, y = .data$doy_num), method = "lm", formula = y ~ x, color = "#111827", fill = "#94A3B8", linetype = "dashed", linewidth = 0.90, alpha = 0.16, inherit.aes = FALSE) +
      ggplot2::scale_y_continuous(breaks = y_ax$breaks, labels = y_ax$labels)
    .add_repel_05b(p_l, ad_l$centroids, pal_map[active_present], is_species = is_sp_grp) +
      .theme_open_05b(base_size = 10.8) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(4, 8, 4, 6)) +
      ggplot2::labs(title = "A. Observed Anthesis Date vs. Latitude (Hopkins Baseline)", subtitle = hop_sub, x = "Latitude (\u00b0N, North American Range)", y = "Observed Anthesis Date (DOY)")
  } else ggplot2::ggplot() + .theme_open_05b(base_size = 10.8) + ggplot2::labs(title = "A. Anthesis DOY vs. Latitude", subtitle = "Insufficient georeferenced latitudes")

  sub_grp$hop_clean <- ifelse(is.finite(sub_grp$hop_doy), ((sub_grp$hop_doy - 1.0) %% 365.25) + 1.0, sub_grp$doy_num)
  sub_polar <- sub_grp[is.finite(sub_grp$hop_clean) & sub_grp$hop_clean >= 1.0 & sub_grp$hop_clean <= 366.25, , drop = FALSE]
  sub_polar$plot_group <- sub_polar$plot_group_05b
  w_circ_mean_doy <- .pick_scalar_05b(baseline_info, c("anthesis_weighted_circ_mean_doy", "weighted_circ_mean_doy"))
  delta_bic <- NA_real_; ashman_d <- NA_real_
  for (.src in list(bimod_info, pheno_summary, baseline_info, vdf)) {
    if (!is.finite(delta_bic)) delta_bic <- .pick_scalar_05b(.src, c("allochronic_bimodality_delta_bic", "Allochronic_Bimodality_Delta_BIC"))
    if (!is.finite(ashman_d)) ashman_d <- .pick_scalar_05b(.src, c("ashman_d", "Ashman_D", "Allochronic_Ashman_D"))
  }
  p_polar <- build_true_polar_anthesis_clock_05b(sub_polar, active_present, pal_map[active_present], shp_map[active_present], w_circ_mean_doy = w_circ_mean_doy, delta_bic = delta_bic, ashman_d = ashman_d, ref_lat = ref_lat, is_species = is_sp_grp)

  if (!any(is.finite(sub_grp$ddoy))) sub_grp$ddoy <- sub_grp$hop_clean - stats::median(sub_grp$hop_clean, na.rm = TRUE)
  p_resid <- .build_panel_c_resid_05b(sub_grp, active_present, pal_map[active_present], shp_map[active_present], is_sp_grp, pheno_summary, isTRUE(grp_info$is_focal))

  leg_cols <- if (is_sp_grp) 4L else 3L
  n_leg_rows <- max(1L, as.integer(ceiling(length(active_present) / leg_cols)))
  leg_05b <- if (exists("build_shared_taxon_legend_gg", mode = "function")) {
    build_shared_taxon_legend_gg(active_present, pal_map[active_present], shp_map = shp_map[active_present], counts_map = cnt_map, title = grp_info$leg_title, direction = "horizontal", nrow = n_leg_rows, abbreviate_genus = (is_sp_grp && length(active_present) > 5L))
  } else NULL
  mid_05b <- if (!is.null(leg_05b) && !is.null(ord_key_05b)) (leg_05b / ord_key_05b) + patchwork::plot_layout(heights = c(max(0.84, 0.30 * n_leg_rows), 0.28)) else if (!is.null(leg_05b)) leg_05b else ord_key_05b
  leg_h_05b <- 0.22 + 0.085 * n_leg_rows
  c_rel_h <- max(0.72, min(1.18, 0.42 + 0.048 * length(active_present)))
  dyn_h_05b <- max(10.4, 6.8 + 0.27 * length(active_present) + 0.24 * max(0L, n_leg_rows - 2L))
  main_ttl <- if (isTRUE(grp_info$is_focal) && nzchar(grp_info$focal_sp) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("", grp_info$focal_sp, ": Circular Anthesis Phenology & Regional Bioclimatic Cline", bold_all = TRUE)
  } else "Circular Anthesis Phenology & Hopkins Bioclimatic Isolation"

  top_row <- (p_lat | p_polar) + patchwork::plot_layout(widths = c(1.62, 1.00))
  plate_05b <- (if (!is.null(mid_05b)) {
    (top_row / mid_05b / p_resid) + patchwork::plot_layout(heights = c(1.10, leg_h_05b, c_rel_h))
  } else (top_row / p_resid) + patchwork::plot_layout(heights = c(1.15, c_rel_h))) +
    patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A")))
  save_packera_png_300(plate_05b, file.path(fdir, "fig05b_hopkins_circular_phenology.png"), width = 14.4, height = dyn_h_05b, also_copy_to = out_pheno_path)
}
