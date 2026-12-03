if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07c_curation_figures.R
# Step 07 Plate 07C (`fig07c_herbarium_curation_and_type_concordance.png`):
#   1. Panel A: Directed Herbarium Misidentification Flow Matrix / Top Error Pairs
#      (Curated Label -> Reassigned Congener).
#   2. Panel B: Nomenclatural Type Concordance Profile (Holotypes/Isotypes vs.
#      Heterotypic Synonyms normalized against 95% chi2 taxon morphospace bound).
#   3. Panel C: Top-15 Herbarium Institution (`institutionCode`) Triage Scorecard.
# Adapts seamlessly between genus-wide and focal single-species runs.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.s07c_bool <- function(v, n) {
  if (is.null(v) || length(v) == 0L) return(rep(FALSE, n))
  if (is.logical(v)) return(!is.na(v) & v)
  tolower(trimws(as.character(v))) %in% c("true", "1", "t", "yes")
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

  tdf <- as.data.frame(df, stringsAsFactors = FALSE)
  if (nrow(tdf) == 0L) return(invisible(""))
  n <- nrow(tdf)

  sub_call <- if ("taxonomic_treatment_subtype" %in% names(tdf)) as.character(tdf$taxonomic_treatment_subtype) else if ("taxonomic_status_call" %in% names(tdf)) as.character(tdf$taxonomic_status_call) else rep("Confirmed_Species", n)
  sub_call[is.na(sub_call) | !nzchar(trimws(sub_call)) | !(sub_call %in% names(PACKERA_TREATMENT_PALETTE))] <- "Confirmed_Species"
  tdf$treatment_call <- factor(sub_call, levels = names(PACKERA_TREATMENT_PALETTE))

  # Panel A: Directed Misidentification Flows (Label -> Reassigned Target)
  is_mis <- (sub_call == "Misidentification_Reassign") | .s07c_bool(tdf$misidentification_flag, n)
  pred_c <- intersect(c("hgb_predicted_taxon", "cda_sympatric_best_taxon", "cda_predicted_taxon"), names(tdf))[1L]
  src_sp <- if ("species_standardized" %in% names(tdf)) trimws(as.character(tdf$species_standardized)) else rep("Unknown", n)
  dst_sp <- if (!is.na(pred_c)) trimws(as.character(tdf[[pred_c]])) else rep("", n)
  ok_flow <- is_mis & !is.na(src_sp) & nzchar(src_sp) & !is.na(dst_sp) & nzchar(dst_sp) & (src_sp != dst_sp) & (src_sp != "Unknown") & (dst_sp != "Unknown")

  p_flow <- if (sum(ok_flow) >= 2L) {
    fmt_s <- function(v) if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(v, abbreviate_genus = TRUE) else v
    fl_df <- data.frame(pair = paste0(fmt_s(src_sp[ok_flow]), " -> ", fmt_s(dst_sp[ok_flow])), stringsAsFactors = FALSE)
    ftab <- sort(table(fl_df$pair), decreasing = TRUE)
    top_f <- utils::head(ftab, 16L)
    bar_f <- data.frame(pair = factor(names(top_f), levels = rev(names(top_f))), cnt = as.integer(top_f), stringsAsFactors = FALSE)
    bar_f$pct <- 100.0 * bar_f$cnt / sum(ok_flow)
    ggplot2::ggplot(bar_f, ggplot2::aes(x = .data$cnt, y = .data$pair)) +
      ggplot2::geom_col(fill = "#D55E00", alpha = 0.86, color = "white", linewidth = 0.35, width = 0.68) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%d (%.1f%%)", .data$cnt, .data$pct)), hjust = -0.10, size = 2.55, color = "#1F2937") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.28))) +
      theme_packera_pub(base_size = 9.0) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 7.7)) +
      ggplot2::labs(
        title = "A. Top Directed Herbarium Misidentification Flows",
        subtitle = sprintf("Total flagged label reassignments = %d / %d (%.1f%%)", sum(ok_flow), n, 100.0 * sum(ok_flow) / max(1L, n)),
        x = "Reassigned Voucher Count (n)", y = "Herbarium Label -> Pipeline Prediction"
      )
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = sprintf("Zero directed cross-species\nmisidentifications flagged (n = %d)", n), color = "#009E73", size = 3.3, fontface = "bold") +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      theme_packera_pub(base_size = 9.0) +
      ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank()) +
      ggplot2::labs(title = "A. Directed Herbarium Misidentification Flows", subtitle = "Curated identifications fully concordant in cohort", x = NULL, y = NULL)
  }

  # Panel B: Nomenclatural Type Concordance Profile (normalized D^2 / chi^2_0.95)
  t_tier <- if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(tdf) else ifelse(.s07c_bool(tdf$is_type_specimen, n), "Confirmed_Type_Control", "None")
  is_tp <- t_tier != "None"
  d2_col <- intersect(c("type_morph_mahal_d2", "self_morph_mahal_d2", "min_congener_mahal_d2"), names(tdf))[1L]
  p_types <- if (any(is_tp) && !is.na(d2_col)) {
    tp_df <- tdf[is_tp, , drop = FALSE]
    tp_df$.tier <- t_tier[is_tp]
    d2_v <- suppressWarnings(as.numeric(tp_df[[d2_col]]))
    df_v <- if ("self_morph_df" %in% names(tp_df)) suppressWarnings(as.numeric(tp_df$self_morph_df)) else rep(6.0, nrow(tp_df))
    df_v[!is.finite(df_v) | df_v < 1.0] <- 6.0
    chi95 <- stats::qchisq(0.95, df = df_v)
    tp_df$.norm_d2 <- ifelse(is.finite(d2_v), d2_v / pmax(chi95, 1e-6), NA_real_)
    tp_ok <- tp_df[is.finite(tp_df$.norm_d2), , drop = FALSE]
    if (nrow(tp_ok) > 0L) {
      tp_ok <- tp_ok[order(tp_ok$.norm_d2, decreasing = TRUE), , drop = FALSE]
      tp_ok <- utils::head(tp_ok, 22L)
      cat_s <- if ("catalogNumber" %in% names(tp_ok)) as.character(tp_ok$catalogNumber) else paste0("Type_", seq_len(nrow(tp_ok)))
      sp_s <- if ("species_standardized" %in% names(tp_ok) && exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(tp_ok$species_standardized, abbreviate_genus = TRUE) else as.character(tp_ok$species_standardized)
      tp_ok$.lbl <- paste0(sp_s, " [", substr(cat_s, 1L, 14L), "]")
      tp_ok$.lbl <- make.unique(tp_ok$.lbl)
      tp_ok$.lbl <- factor(tp_ok$.lbl, levels = rev(tp_ok$.lbl))
      t_pal <- c("Confirmed_Type_Control" = "#332288", "Type_Synonymy_Candidate" = "#882255", "Passive_Type_Uncertain_Coord" = "#64748B")
      ggplot2::ggplot(tp_ok, ggplot2::aes(x = .data$.norm_d2, y = .data$.lbl, color = .data$.tier)) +
        ggplot2::geom_vline(xintercept = 1.0, linetype = "dashed", color = "#D55E00", linewidth = 0.65) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$.norm_d2, yend = .data$.lbl), linewidth = 0.9, alpha = 0.85) +
        ggplot2::geom_point(shape = 23L, fill = "white", size = 2.6, stroke = 1.15) +
        ggplot2::scale_color_manual(values = t_pal, labels = function(x) gsub("_", " ", x), name = NULL) +
        theme_packera_pub(base_size = 8.9) + ggplot2::theme(legend.position = "bottom", axis.text.y = ggplot2::element_text(size = 7.2)) +
        ggplot2::labs(
          title = sprintf("B. Nomenclatural Type Concordance Profile (n = %d Types)", sum(is_tp)),
          subtitle = "Ratio = D^2 / chi^2_0.95 (<= 1.0 falls inside species 95% envelope; > 1.0 flags divergence)",
          x = expression("Normalized Type Distance (" * D^2 / chi[0.95]^2 * ")"), y = NULL
        )
    } else ggplot2::ggplot() + theme_packera_pub(base_size = 9.0) + ggplot2::labs(title = "B. Nomenclatural Type Concordance", subtitle = sprintf("%d types present; morphometric D^2 uncomputed", sum(is_tp)))
  } else {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No georeferenced/scored Type\nspecimens in active cohort", color = "#6B7280", size = 3.2) +
      theme_packera_pub(base_size = 9.0) + ggplot2::labs(title = "B. Nomenclatural Type Concordance Profile", x = NULL, y = NULL)
  }

  # Panel C: Top-15 Herbarium Institution Triage Scorecard
  p_inst <- if ("institutionCode" %in% names(tdf)) {
    ic <- trimws(as.character(tdf$institutionCode))
    ok_i <- !is.na(ic) & nzchar(ic) & !(tolower(ic) %in% c("na", "nan", "none", "unknown"))
    if (sum(ok_i) >= 4L) {
      it_df <- data.frame(inst = ic[ok_i], call = tdf$treatment_call[ok_i], stringsAsFactors = FALSE)
      top_i <- names(utils::head(sort(table(it_df$inst), decreasing = TRUE), 15L))
      it_sub <- it_df[it_df$inst %in% top_i, , drop = FALSE]
      cnt_i <- table(it_sub$inst)
      tab_i <- as.data.frame(table(inst = it_sub$inst, call = it_sub$call), stringsAsFactors = FALSE)
      tab_i <- tab_i[tab_i$Freq > 0, , drop = FALSE]
      tab_i$call <- factor(tab_i$call, levels = names(PACKERA_TREATMENT_PALETTE))
      ord_i <- rev(names(sort(cnt_i, decreasing = TRUE)))
      tab_i$inst_lbl <- factor(sprintf("%s (n=%d)", tab_i$inst, as.integer(cnt_i[tab_i$inst])), levels = sprintf("%s (n=%d)", ord_i, as.integer(cnt_i[ord_i])))
      ggplot2::ggplot(tab_i, ggplot2::aes(x = .data$Freq, y = .data$inst_lbl, fill = .data$call)) +
        ggplot2::geom_col(position = ggplot2::position_fill(reverse = TRUE), color = "white", linewidth = 0.25, width = 0.68) +
        ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
        ggplot2::scale_fill_manual(values = PACKERA_TREATMENT_PALETTE, labels = function(x) gsub("_", " ", x), name = "5-Stage Call", drop = TRUE) +
        theme_packera_pub(base_size = 9.0) +
        ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7.6)) +
        ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2L)) +
        ggplot2::labs(
          title = sprintf("C. Herbarium Collection Curation Scorecard (Top %d Institutions)", length(top_i)),
          subtitle = "Relative proportions of Confirmed, Misidentified, Hybrid & Substructure calls per herbarium",
          x = "Share of Evaluated Sheets (%)", y = NULL
        )
    } else ggplot2::ggplot() + theme_packera_pub(base_size = 9.0) + ggplot2::labs(title = "C. Herbarium Curation Scorecard", subtitle = "Insufficient institutionCode metadata")
  } else {
    ggplot2::ggplot() + theme_packera_pub(base_size = 9.0) + ggplot2::labs(title = "C. Herbarium Curation Scorecard", subtitle = "institutionCode column unavailable")
  }

  ft_c <- trimws(as.character(focal_taxon))
  hdr_07c <- if (nzchar(ft_c)) sprintf("Step 07: Herbarium Curation, Misidentification Flows & Type Audit (%s)", ft_c) else "Step 07: Herbarium Curation, Misidentification Flows & Nomenclatural Type Audit"
  plate_07c <- ((p_flow | p_types) / p_inst) + patchwork::plot_layout(heights = c(1.15, 0.95)) +
    patchwork::plot_annotation(title = hdr_07c, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12.2)))
  save_packera_png_300(plate_07c, out_png, width = 14.4, height = 10.6)
}
