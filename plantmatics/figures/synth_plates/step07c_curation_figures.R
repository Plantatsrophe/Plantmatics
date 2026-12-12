if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07c_curation_figures.R
# Step 07 Plate 07C (`fig07c_herbarium_curation_and_type_concordance.png`):
#   1. Panel A: Directed Herbarium Misidentification Flows / Cohort Curation Summary.
#   2. Panel B: Nomenclatural Type Concordance Profile (full untruncated barcodes).
#   3. Panel C: Top-15 Herbarium Institution (`institutionCode`) Triage Scorecard.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.s07c_bool <- function(v, n) {
  if (is.null(v) || length(v) == 0L) return(rep(FALSE, n))
  if (is.logical(v)) return(!is.na(v) & v)
  tolower(trimws(as.character(v))) %in% c("true", "1", "t", "yes")
}

.open_theme_07c <- function(base_size = 10.6) {
  theme_plantmatics_pub(base_size = base_size) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55))
}

.int_breaks_07c <- function(lim) { b <- unique(round(pretty(lim))); b[b >= 0] }

.fmt_type_barcode_expr_07c <- function(sp_vec, cat_vec, pid_vec = NULL) {
  n <- length(sp_vec); cat_clean <- trimws(as.character(cat_vec))
  dup_cat <- duplicated(cat_clean) | duplicated(cat_clean, fromLast = TRUE)
  pid_n <- if (!is.null(pid_vec)) suppressWarnings(as.integer(pid_vec)) else rep(1L, n)
  pid_n[!is.finite(pid_n) | pid_n < 1L] <- 1L
  tag_vec <- ifelse(dup_cat, sprintf("%s, Ind %d", cat_clean, pid_n), cat_clean)
  if (any(duplicated(tag_vec))) {
    for (u in unique(tag_vec[duplicated(tag_vec)])) { ii <- which(tag_vec == u); tag_vec[ii] <- sprintf("%s #%d", u, seq_along(ii)) }
  }
  out <- vector("expression", n)
  for (i in seq_len(n)) out[[i]] <- format_icn_title_expr("", abbreviate_icn_taxon(sp_vec[i], abbreviate_genus = TRUE), sprintf(" [%s]", tag_vec[i]), bold_all = FALSE)
  list(keys = paste0(sp_vec, "::", tag_vec), exprs = out)
}

render_step07c_curation_type_audit_png <- function(
  df,
  figures_dir = "outputs/figures",
  focal_taxon = "",
  output_path = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  out_png <- if (!is.null(output_path) && nzchar(output_path)) output_path else file.path(figures_dir, "fig07c_herbarium_curation_and_type_concordance.png")
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  tdf <- as.data.frame(df, stringsAsFactors = FALSE); if (nrow(tdf) == 0L) return(invisible(""))
  n <- nrow(tdf)

  sub_call <- if ("taxonomic_treatment_subtype" %in% names(tdf)) as.character(tdf$taxonomic_treatment_subtype) else if ("taxonomic_status_call" %in% names(tdf)) as.character(tdf$taxonomic_status_call) else rep("Confirmed_Species", n)
  sub_call[is.na(sub_call) | !nzchar(trimws(sub_call)) | !(sub_call %in% names(PLANTMATICS_TREATMENT_PALETTE))] <- "Confirmed_Species"
  tdf$treatment_call <- factor(sub_call, levels = names(PLANTMATICS_TREATMENT_PALETTE))

  # Panel A: Directed Misidentification Flows (or Cohort Curation Summary when 0 flagged)
  is_mis <- if ("taxonomic_treatment_subtype" %in% names(tdf)) (sub_call == "Misidentification_Reassign") else ((sub_call == "Misidentification_Reassign") | .s07c_bool(tdf$misidentification_flag, n))
  pred_c <- intersect(c("recommended_determination", "hgb_predicted_taxon", "cda_sympatric_best_taxon", "cda_predicted_taxon"), names(tdf))[1L]
  src_sp <- if ("species_standardized" %in% names(tdf)) trimws(as.character(tdf$species_standardized)) else rep("Unknown", n)
  dst_sp <- if (!is.na(pred_c)) trimws(as.character(tdf[[pred_c]])) else rep("", n)
  ok_flow <- is_mis & !is.na(src_sp) & nzchar(src_sp) & !is.na(dst_sp) & nzchar(dst_sp) & (src_sp != dst_sp) & (src_sp != "Unknown") & (dst_sp != "Unknown") & !grepl("var\\.[[:space:]]*(ecotype|morphotype)", dst_sp, ignore.case = TRUE)

  p_flow <- if (sum(ok_flow) >= 2L) {
    fmt_s <- function(v) if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(v, abbreviate_genus = TRUE) else v
    ftab <- sort(table(paste0(fmt_s(src_sp[ok_flow]), " \u2192 ", fmt_s(dst_sp[ok_flow]))), decreasing = TRUE)
    top_f <- utils::head(ftab, 16L)
    bar_f <- data.frame(pair = factor(names(top_f), levels = rev(names(top_f))), cnt = as.integer(top_f), pct = 100.0 * as.integer(top_f) / sum(ok_flow), stringsAsFactors = FALSE)
    ggplot2::ggplot(bar_f, ggplot2::aes(x = .data$cnt, y = .data$pair)) +
      ggplot2::geom_col(fill = "#D55E00", alpha = 0.88, color = "white", linewidth = 0.35, width = if (nrow(bar_f) <= 3L) 0.42 else 0.68) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%d (%.1f%%)", .data$cnt, .data$pct)), hjust = -0.10, size = 2.9, fontface = "bold", color = "#1F2937") +
      ggplot2::scale_x_continuous(breaks = .int_breaks_07c, expand = ggplot2::expansion(mult = c(0, 0.32))) +
      .open_theme_07c(base_size = 10.6) + ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 9.0)) +
      ggplot2::labs(title = "A. Top Directed Herbarium Misidentification Flows", subtitle = sprintf("Total flagged label reassignments = %d / %d (%.1f%%)", sum(ok_flow), n, 100.0 * sum(ok_flow) / max(1L, n)), x = "Reassigned Voucher Count (n)", y = "Herbarium Label \u2192 Pipeline Prediction")
  } else {
    ct <- sort(table(as.character(tdf$treatment_call)), decreasing = TRUE)
    ct_df <- data.frame(call = names(ct), lbl = gsub("_", " ", names(ct)), cnt = as.integer(ct), pct = 100.0 * as.integer(ct) / max(1L, n), stringsAsFactors = FALSE)
    ct_df$lbl <- factor(ct_df$lbl, levels = rev(ct_df$lbl))
    ggplot2::ggplot(ct_df, ggplot2::aes(x = .data$cnt, y = .data$lbl, fill = .data$call)) +
      ggplot2::geom_col(width = if (nrow(ct_df) <= 3L) 0.48 else 0.64, color = "white", linewidth = 0.35, show.legend = FALSE) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%d (%.1f%%)", .data$cnt, .data$pct)), hjust = -0.10, size = 3.05, fontface = "bold", color = "#0F172A") +
      ggplot2::scale_fill_manual(values = PLANTMATICS_TREATMENT_PALETTE) +
      ggplot2::scale_x_continuous(breaks = .int_breaks_07c, expand = ggplot2::expansion(mult = c(0, 0.32))) +
      .open_theme_07c(base_size = 10.6) +
      ggplot2::labs(title = "A. Cohort Curation Summary (0 Misidentifications)", subtitle = sprintf("Zero directed cross-species misidentifications flagged (n = %d sheets)", n), x = "Evaluated Voucher Count (n)", y = NULL)
  }

  # Panel B: Nomenclatural Type Concordance Profile (full untruncated barcodes + monograph shapes)
  t_tier <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(tdf) else ifelse(.s07c_bool(tdf$is_type_specimen, n), "Confirmed_Type_Control", "None")
  is_tp <- t_tier != "None"
  d2_col <- intersect(c("type_morph_mahal_d2", "self_morph_mahal_d2", "min_congener_mahal_d2"), names(tdf))[1L]
  p_types <- if (any(is_tp) && !is.na(d2_col)) {
    tp_df <- tdf[is_tp, , drop = FALSE]; tp_df$.tier <- t_tier[is_tp]
    d2_v <- suppressWarnings(as.numeric(tp_df[[d2_col]]))
    df_v <- if ("self_morph_df" %in% names(tp_df)) suppressWarnings(as.numeric(tp_df$self_morph_df)) else rep(6.0, nrow(tp_df))
    df_v[!is.finite(df_v) | df_v < 1.0] <- 6.0; chi95 <- stats::qchisq(0.95, df = df_v)
    tp_df$.norm_d2 <- ifelse(is.finite(d2_v), d2_v / pmax(chi95, 1e-6), NA_real_)
    tp_ok <- tp_df[is.finite(tp_df$.norm_d2), , drop = FALSE]
    if (nrow(tp_ok) > 0L) {
      tp_ok <- tp_ok[order(tp_ok$.norm_d2, decreasing = TRUE), , drop = FALSE]
      dedup_k <- paste0(if ("species_standardized" %in% names(tp_ok)) tp_ok$species_standardized else "", "::", if ("catalogNumber" %in% names(tp_ok)) tp_ok$catalogNumber else seq_len(nrow(tp_ok)), "::", if ("plant_individual_id" %in% names(tp_ok)) tp_ok$plant_individual_id else 1L)
      tp_ok <- utils::head(tp_ok[!duplicated(dedup_k), , drop = FALSE], 22L)
      cat_s <- if ("catalogNumber" %in% names(tp_ok)) as.character(tp_ok$catalogNumber) else paste0("Type_", seq_len(nrow(tp_ok)))
      sp_s <- if ("species_standardized" %in% names(tp_ok)) as.character(tp_ok$species_standardized) else rep("Packera", nrow(tp_ok))
      fmt_b <- .fmt_type_barcode_expr_07c(sp_s, cat_s, if ("plant_individual_id" %in% names(tp_ok)) tp_ok$plant_individual_id else NULL)
      tp_ok$.lbl <- factor(fmt_b$keys, levels = rev(fmt_b$keys)); lbl_lkp <- stats::setNames(fmt_b$exprs, fmt_b$keys)
      t_pal <- c("Confirmed_Type_Control" = "#332288", "Type_Synonymy_Candidate" = "#882255", "Passive_Type_Uncertain_Coord" = "#64748B")
      t_shp <- c("Confirmed_Type_Control" = 23L, "Type_Synonymy_Candidate" = 24L, "Passive_Type_Uncertain_Coord" = 21L)
      xmax_t <- max(1.18, max(tp_ok$.norm_d2, na.rm = TRUE) * 1.18)
      ggplot2::ggplot(tp_ok, ggplot2::aes(x = .data$.norm_d2, y = .data$.lbl, color = .data$.tier, shape = .data$.tier)) +
        ggplot2::annotate("rect", xmin = 0, xmax = 1.0, ymin = -Inf, ymax = Inf, fill = "#CCFBF1", alpha = 0.25) +
        ggplot2::geom_vline(xintercept = 1.0, linetype = "dashed", color = "#D55E00", linewidth = 0.72) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$.norm_d2, yend = .data$.lbl), linewidth = 0.95, alpha = 0.88, show.legend = FALSE) +
        ggplot2::geom_point(fill = "white", size = 2.85, stroke = 1.2) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$.norm_d2)), nudge_x = 0.032 * xmax_t, hjust = 0, size = 2.65, fontface = "bold", color = "#0F172A", show.legend = FALSE) +
        ggplot2::scale_color_manual(values = t_pal, labels = function(x) gsub("_", " ", x), name = NULL) +
        ggplot2::scale_shape_manual(values = t_shp, labels = function(x) gsub("_", " ", x), name = NULL) +
        ggplot2::scale_x_continuous(limits = c(0, xmax_t), expand = c(0, 0)) +
        ggplot2::scale_y_discrete(labels = function(k) lbl_lkp[as.character(k)]) +
        .open_theme_07c(base_size = 10.6) + ggplot2::theme(legend.position = "bottom", axis.text.y = ggplot2::element_text(size = 8.6)) +
        ggplot2::labs(title = sprintf("B. Nomenclatural Type Concordance Profile (n = %d %s)", nrow(tp_ok), ifelse(nrow(tp_ok) == 1L, "Type", "Types")), subtitle = "Shaded teal \u2264 1.0 = inside 95% species envelope | > 1.0 = divergent", x = expression("Normalized Type Distance (" * D^2 / chi[0.95]^2 * ")"), y = NULL)
    } else {
      ggplot2::ggplot() + ggplot2::annotate("text", x = 0.5, y = 0.5, label = sprintf("%d Type specimen%s present;\nmorphometric D\u00b2 uncomputed", sum(is_tp), ifelse(sum(is_tp) == 1L, "", "s")), color = "#6B7280", size = 3.5) +
        theme_plantmatics_pub(base_size = 10.6) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank()) +
        ggplot2::labs(title = "B. Nomenclatural Type Concordance Profile", x = NULL, y = NULL)
    }
  } else {
    ggplot2::ggplot() + ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No georeferenced/scored Type\nspecimens in active cohort", color = "#6B7280", size = 3.6) +
      theme_plantmatics_pub(base_size = 10.6) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(title = "B. Nomenclatural Type Concordance Profile", x = NULL, y = NULL)
  }

  # Panel C: Top-15 Herbarium Institution Triage Scorecard
  p_inst <- if ("institutionCode" %in% names(tdf)) {
    ic <- trimws(as.character(tdf$institutionCode))
    ok_i <- !is.na(ic) & nzchar(ic) & !(tolower(ic) %in% c("na", "nan", "none", "unknown"))
    if (sum(ok_i) >= 4L) {
      it_df <- data.frame(inst = ic[ok_i], call = tdf$treatment_call[ok_i], stringsAsFactors = FALSE)
      top_i <- names(utils::head(sort(table(it_df$inst), decreasing = TRUE), 15L))
      it_sub <- it_df[it_df$inst %in% top_i, , drop = FALSE]; cnt_i <- table(it_sub$inst)
      tab_i <- as.data.frame(table(inst = it_sub$inst, call = it_sub$call), stringsAsFactors = FALSE)
      tab_i <- tab_i[tab_i$Freq > 0, , drop = FALSE]; tab_i$call <- factor(tab_i$call, levels = names(PLANTMATICS_TREATMENT_PALETTE))
      ord_i <- rev(names(sort(cnt_i, decreasing = TRUE)))
      tab_i$inst_lbl <- factor(sprintf("%s (n=%d)", tab_i$inst, as.integer(cnt_i[tab_i$inst])), levels = sprintf("%s (n=%d)", ord_i, as.integer(cnt_i[ord_i])))
      light_c <- c("Ecophenotypic_Plasticity", "Hybrid_Introgressant", "Putative_Cryptic_Species", "Unconfirmed_Candidate_Species_UCS")
      bl_i <- do.call(rbind, lapply(split(tab_i, tab_i$inst_lbl), function(dd) {
        dd <- dd[order(as.integer(dd$call)), , drop = FALSE]; tot <- sum(dd$Freq)
        dd$prop <- dd$Freq / max(1, tot); dd$xmid <- cumsum(dd$prop) - 0.5 * dd$prop
        dd$txt <- ifelse(dd$prop >= 0.12, sprintf("%.0f%%", 100 * dd$prop), "")
        dd$tcol <- ifelse(as.character(dd$call) %in% light_c, "#0F172A", "#FFFFFF"); dd
      }))
      bl_i <- bl_i[nzchar(bl_i$txt), , drop = FALSE]
      n_leg_r <- if (length(unique(tab_i$call)) <= 4L) 1L else 2L
      pc <- ggplot2::ggplot(tab_i, ggplot2::aes(x = .data$Freq, y = .data$inst_lbl, fill = .data$call)) +
        ggplot2::geom_col(position = ggplot2::position_fill(reverse = TRUE), color = "white", linewidth = 0.25, width = 0.68) +
        ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
        ggplot2::scale_fill_manual(values = PLANTMATICS_TREATMENT_PALETTE, labels = function(x) gsub("_", " ", x), name = "5-Stage Call", drop = TRUE) +
        .open_theme_07c(base_size = 10.6) + ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9.2)) +
        ggplot2::guides(fill = ggplot2::guide_legend(nrow = n_leg_r)) +
        ggplot2::labs(title = sprintf("C. Herbarium Collection Curation Scorecard (Top %d Institutions)", length(top_i)), subtitle = "Relative proportions of 5-stage integrative calls per herbarium (labels shown for shares \u2265 12%)", x = "Share of Evaluated Sheets (%)", y = NULL)
      if (nrow(bl_i) > 0L) pc <- pc + ggplot2::geom_text(data = bl_i, ggplot2::aes(x = .data$xmid, y = .data$inst_lbl, label = .data$txt), color = bl_i$tcol, fontface = "bold", size = 2.55, inherit.aes = FALSE)
      pc
    } else ggplot2::ggplot() + .open_theme_07c(base_size = 10.6) + ggplot2::labs(title = "C. Herbarium Curation Scorecard", subtitle = "Insufficient institutionCode metadata")
  } else ggplot2::ggplot() + .open_theme_07c(base_size = 10.6) + ggplot2::labs(title = "C. Herbarium Curation Scorecard", subtitle = "institutionCode column unavailable")

  n_inb_c <- sum(.s07c_bool(tdf$is_reassigned_inbound, n) | (if ("determiner_tier" %in% names(tdf)) trimws(as.character(tdf$determiner_tier)) == "Reassigned_Passive" else rep(FALSE, n)))
  sub_07c <- if (n_inb_c > 0L) sprintf("[+%d inbound reassigned]", n_inb_c) else NULL
  ft_c <- trimws(as.character(focal_taxon))
  hdr_07c <- if (nzchar(ft_c) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Herbarium Curation, Misidentification Flows & Type Audit (", ft_c, ")", bold_all = TRUE) else if (nzchar(ft_c)) sprintf("Herbarium Curation, Misidentification Flows & Type Audit (%s)", ft_c) else "Herbarium Curation, Misidentification Flows & Nomenclatural Type Audit"
  plate_07c <- ((patchwork::free(p_flow, type = "label", side = "l") | p_types) / p_inst) + patchwork::plot_layout(heights = c(1.12, 0.98)) +
    patchwork::plot_annotation(title = hdr_07c, subtitle = sub_07c, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#0E7490")))
  save_packera_png_300(plate_07c, out_png, width = 15.0, height = 11.2)
}
