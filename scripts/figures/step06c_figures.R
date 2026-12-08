# ==============================================================================
# Module: scripts/figures/step06c_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# 300-DPI PNG-only 4-panel Step 06 audit plate (`fig06c_cytonuclear_paralog_cytotype_audit.png`)
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

for (.p6c in c("theme_packera_pub.R", "step06_tree_tanglegram_utils.R")) {
  for (.d6c in c("scripts/figures", "../figures", dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))))) {
    if (!is.na(.d6c) && nzchar(.d6c) && file.exists(file.path(.d6c, .p6c))) { source(file.path(.d6c, .p6c)); break }
  }
}

.clean_str_06c <- function(v) {
  x <- trimws(as.character(v))
  x[is.na(x) | !nzchar(x) | tolower(x) %in% c("na", "nan", "null", "none", "unknown", "unassigned")] <- NA_character_
  x
}

.empty_panel_06c <- function(title_txt, msg_txt, sub_txt = NULL) {
  if (exists("empty_packera_panel_gg", mode = "function")) return(empty_packera_panel_gg(title = title_txt, msg = msg_txt, subtitle = sub_txt, base_size = 10.8, text_size = 3.6, text_color = "#334155"))
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg_txt, size = 3.6, color = "#334155") + ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) + theme_packera_pub(base_size = 10.8) + ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) + ggplot2::labs(title = title_txt, subtitle = sub_txt, x = NULL, y = NULL)
}

.asinh_d_06c <- function(x) asinh(x / 4.0)
.asinh_ll_06c <- function(x) asinh(x / 5.0)

.theme_open_06c <- function(base_size = 10.6) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45), panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.fixed_styles_06c <- function(tx_vec) {
  u <- sort(unique(as.character(tx_vec[!is.na(tx_vec) & nzchar(trimws(as.character(tx_vec)))])))
  sp <- u[grepl("^Packera[[:space:]]", u)]; oth <- setdiff(u, sp)
  pal_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp) else get_combinatorial_palette_r(sp)
  shp_sp <- if (length(sp) > 0L && exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp) else get_combinatorial_hollow_shapes_r(sp)
  pal_o <- if (length(oth) > 0L) stats::setNames(rep("#475569", length(oth)), oth) else character(0)
  shp_o <- if (length(oth) > 0L) stats::setNames(rep(1L, length(oth)), oth) else integer(0)
  list(pal = c(pal_sp, pal_o), shp = c(shp_sp, shp_o))
}

.build_panel06c_hdplot_gg <- function(parsed_dir) {
  t_a <- "A. HDplot Paralog Screening & ParaLoss-1272 Locus Weights"
  hd_path <- if (!is.null(parsed_dir) && nzchar(parsed_dir)) file.path(parsed_dir, "hdplot_locus_diagnostics.tsv") else ""
  if (!nzchar(hd_path) || !file.exists(hd_path)) {
    return(.empty_panel_06c(t_a, "HDplot diagnostics (hdplot_locus_diagnostics.tsv) not staged", "Run 06_ingest_genetic_data.py from VCF/GDS to populate per-locus H_obs & D"))
  }
  hd_df <- tryCatch(utils::read.delim(hd_path, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(hd_df) == 0L || !all(c("H_obs", "D_read_ratio") %in% names(hd_df))) {
    return(.empty_panel_06c(t_a, "HDplot diagnostics contain zero H_obs / D_read_ratio rows"))
  }
  lw_path <- file.path(parsed_dir, "locus_weights.tsv")
  if (file.exists(lw_path) && ("locus_id" %in% names(hd_df))) {
    lw_df <- tryCatch(utils::read.delim(lw_path, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(lw_df) > 0L && ("locus_id" %in% names(lw_df))) {
      m_lw <- match(as.character(hd_df$locus_id), as.character(lw_df$locus_id)); ok_lw <- !is.na(m_lw)
      if ("locus_paralogy_weight" %in% names(lw_df)) hd_df$locus_paralogy_weight[ok_lw] <- lw_df$locus_paralogy_weight[m_lw[ok_lw]]
      if ("is_paraloss1272_single_copy" %in% names(lw_df)) hd_df$is_paraloss1272_single_copy[ok_lw] <- lw_df$is_paraloss1272_single_copy[m_lw[ok_lw]]
    }
  }
  h_v <- suppressWarnings(as.numeric(hd_df$H_obs)); d_v <- suppressWarnings(as.numeric(hd_df$D_read_ratio))
  keep_v <- if ("hdplot_keep" %in% names(hd_df)) suppressWarnings(as.integer(hd_df$hdplot_keep)) else rep(1L, nrow(hd_df))
  pl_v <- if ("is_paraloss1272_single_copy" %in% names(hd_df)) suppressWarnings(as.integer(hd_df$is_paraloss1272_single_copy)) else rep(0L, nrow(hd_df))
  wt_v <- if ("locus_paralogy_weight" %in% names(hd_df)) suppressWarnings(as.numeric(hd_df$locus_paralogy_weight)) else rep(1.0, nrow(hd_df))
  fin <- is.finite(h_v) & is.finite(d_v)
  if (!any(fin)) return(.empty_panel_06c(t_a, "No finite H_obs / D_read_ratio locus records"))
  keep_v[is.na(keep_v)] <- 1L; pl_v[is.na(pl_v)] <- 0L
  is_pl <- (keep_v == 1L) & (pl_v == 1L | (is.finite(wt_v) & wt_v >= 1.25))
  cls_lvls <- c("ParaLoss-1272 Ortholog (w=1.5)", "Retained RAD Locus (w=1.0)", "Filtered Paralog / Sparse")
  cls_v <- ifelse(is_pl, cls_lvls[1L], ifelse(keep_v == 1L, cls_lvls[2L], cls_lvls[3L]))
  n_pl <- sum(fin & is_pl); n_ret <- sum(fin & keep_v == 1L); n_filt <- sum(fin & keep_v != 1L)

  d_fin <- d_v[fin]; use_asinh <- max(abs(d_fin), na.rm = TRUE) > 25.0
  p_df <- data.frame(
    H_obs = pmin(1.0, pmax(0.0, h_v[fin])),
    D_plot = if (use_asinh) .asinh_d_06c(d_fin) else d_fin,
    locus_class = factor(cls_v[fin], levels = cls_lvls), stringsAsFactors = FALSE
  )
  if (nrow(p_df) > 25000L) {
    set.seed(42L)
    p_df <- p_df[sort(unique(c(which(p_df$locus_class == cls_lvls[1L]), sample(which(p_df$locus_class != cls_lvls[1L]), min(20000L, sum(p_df$locus_class != cls_lvls[1L])))))), , drop = FALSE]
  }
  p_df <- p_df[order(match(as.character(p_df$locus_class), rev(cls_lvls))), , drop = FALSE]
  pal_hd <- stats::setNames(c("#0072B2", "#009E73", "#D55E00"), cls_lvls)
  shp_hd <- stats::setNames(c(1L, 2L, 6L), cls_lvls)
  alp_hd <- stats::setNames(c(0.92, 0.48, 0.26), cls_lvls)
  sz_hd <- stats::setNames(c(2.15, 1.55, 1.35), cls_lvls)
  sub_hd <- sprintf("Retained = %d / %d (ParaLoss w=1.5: %d on top; Filtered: %d)%s", n_ret, sum(fin), n_pl, n_filt, if (use_asinh) " | Signed asinh(D/4) scale" else "")
  y_thr <- if (use_asinh) .asinh_d_06c(c(-4.0, 4.0)) else c(-4.0, 4.0)
  raw_brks <- c(-200, -50, -15, -4, 0, 4, 15, 50, 200)
  p_hd <- ggplot2::ggplot(p_df, ggplot2::aes(x = .data$H_obs, y = .data$D_plot, color = .data$locus_class, shape = .data$locus_class, alpha = .data$locus_class, size = .data$locus_class)) +
    ggplot2::geom_vline(xintercept = 0.60, linetype = "dashed", color = "#475569", linewidth = 0.50) +
    ggplot2::geom_vline(xintercept = 0.65, linetype = "dotted", color = "#0072B2", linewidth = 0.60) +
    ggplot2::geom_hline(yintercept = y_thr, linetype = "dashed", color = "#475569", linewidth = 0.50) +
    ggplot2::annotate("text", x = 0.585, y = Inf, label = "2x (0.60)", hjust = 1.05, vjust = 1.25, size = 2.75, color = "#475569") +
    ggplot2::annotate("text", x = 0.665, y = Inf, label = "Polyploid (0.65)", hjust = -0.05, vjust = 1.25, size = 2.75, color = "#0072B2") +
    ggplot2::geom_point(stroke = 0.78, fill = NA) +
    ggplot2::scale_color_manual(values = pal_hd, name = "Locus Tier", drop = FALSE) +
    ggplot2::scale_shape_manual(values = shp_hd, name = "Locus Tier", drop = FALSE) +
    ggplot2::scale_alpha_manual(values = alp_hd, guide = "none") +
    ggplot2::scale_size_manual(values = sz_hd, guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    .theme_open_06c(base_size = 10.6) +
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8.8)) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 2L, override.aes = list(alpha = 0.95, size = 2.6)))
  if (use_asinh) {
    keep_b <- raw_brks[raw_brks >= min(d_fin) * 1.15 & raw_brks <= max(d_fin) * 1.15]
    keep_b <- sort(unique(c(-4, 0, 4, keep_b)))
    p_hd <- p_hd + ggplot2::scale_y_continuous(breaks = .asinh_d_06c(keep_b), labels = as.character(keep_b)) +
      ggplot2::labs(title = t_a, subtitle = sub_hd, x = "Observed Heterozygosity (H_obs)", y = "Allele Read-Ratio Deviation D (signed asinh)")
  } else {
    p_hd <- p_hd + ggplot2::labs(title = t_a, subtitle = sub_hd, x = "Observed Heterozygosity (H_obs)", y = "Allele Read-Ratio Deviation (D)")
  }
  p_hd
}

.find_cytonuclear_csv_06c <- function(parsed_dir, out_dir) {
  env_g <- trimws(Sys.getenv("PLANTMATICS_GENOMICS_DIR", unset = Sys.getenv("PACKERA_GENOMICS_DIR", unset = "data/genomics")))
  cands <- c(
    file.path(parsed_dir, "cytonuclear_discordance.csv"),
    file.path(out_dir, "cytonuclear_discordance.csv"),
    file.path(env_g, "public_organellar_and_loci", "cytonuclear_discordance.csv"),
    file.path(env_g, "cytonuclear_discordance.csv")
  )
  mf_path <- if (!is.null(parsed_dir) && nzchar(parsed_dir)) file.path(parsed_dir, "genomic_manifest.json") else ""
  if (nzchar(mf_path) && file.exists(mf_path) && requireNamespace("jsonlite", quietly = TRUE)) {
    mf <- tryCatch(jsonlite::fromJSON(mf_path), error = function(e) list())
    org_f <- as.character(unlist(mf$organellar_files))
    cands <- c(cands, org_f[basename(org_f) == "cytonuclear_discordance.csv"])
    if (!is.null(mf$genomics_dir) && nzchar(as.character(mf$genomics_dir))) {
      gd <- as.character(mf$genomics_dir)
      cands <- c(cands, file.path(gd, "public_organellar_and_loci", "cytonuclear_discordance.csv"), file.path(gd, "cytonuclear_discordance.csv"))
    }
  }
  hit0 <- cands[!is.na(cands) & nzchar(cands) & file.exists(cands)]
  if (length(hit0) > 0L) return(hit0[1L])
  if (nzchar(env_g) && dir.exists(env_g)) {
    sub_hit <- list.files(env_g, pattern = "^cytonuclear_discordance\\.csv$", recursive = TRUE, full.names = TRUE)
    if (length(sub_hit) > 0L) return(sub_hit[1L])
  }
  ""
}

.build_panel06c_cytonuclear_gg <- function(parsed_dir, out_dir, full_audit_df, organellar_placement_df) {
  t_b <- "B. Nuclear vs. Plastome Cophylogeny Tanglegram (ITS & waxy Badges)"
  df <- if (is.data.frame(full_audit_df) && nrow(full_audit_df) > 0L) full_audit_df else data.frame()
  if (nrow(df) == 0L || !("genetic_sample_id" %in% names(df))) return(.empty_panel_06c(t_b, "No passing genomic sample table supplied"))
  if (exists("resolve_replicate_taxon_06a", mode = "function")) df <- resolve_replicate_taxon_06a(df)
  sids <- as.character(df$genetic_sample_id)
  pick_col <- function(nm_a, nm_b = NULL) {
    va <- if (nm_a %in% names(df)) .clean_str_06c(df[[nm_a]]) else rep(NA_character_, nrow(df))
    if (!is.null(nm_b) && (nm_b %in% names(df))) { vb <- .clean_str_06c(df[[nm_b]]); va[is.na(va)] <- vb[is.na(va)] }
    va
  }
  nuc <- pick_col("display_taxon", "geno_predicted_taxon")
  nuc[is.na(nuc)] <- pick_col("species_standardized")[is.na(nuc)]
  cp <- pick_col("public_plastome_match", "plastid_clade")
  its <- pick_col("public_its_match", "its_ribotype")
  waxy <- pick_col("waxy_lineage_match")
  disc <- if ("cytonuclear_discordant" %in% names(df)) suppressWarnings(as.integer(df$cytonuclear_discordant)) else rep(0L, nrow(df))
  disc[is.na(disc)] <- 0L

  cy_path <- .find_cytonuclear_csv_06c(parsed_dir, out_dir)
  if (nzchar(cy_path)) {
    cy_df <- tryCatch(utils::read.csv(cy_path, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(cy_df) > 0L && ("genetic_sample_id" %in% names(cy_df))) {
      mc <- match(sids, as.character(cy_df$genetic_sample_id)); hit <- !is.na(mc)
      for (pr in list(c("public_plastome_match", "cp"), c("plastid_clade", "cp"), c("public_its_match", "its"), c("its_ribotype", "its"), c("waxy_lineage_match", "waxy"))) {
        if (pr[1L] %in% names(cy_df)) {
          v <- .clean_str_06c(cy_df[[pr[1L]]][mc])
          if (pr[2L] == "cp") cp[hit & is.na(cp)] <- v[hit & is.na(cp)]
          if (pr[2L] == "its") its[hit & is.na(its)] <- v[hit & is.na(its)]
          if (pr[2L] == "waxy") waxy[hit & is.na(waxy)] <- v[hit & is.na(waxy)]
        }
      }
      if ("cytonuclear_discordant" %in% names(cy_df)) { dv <- suppressWarnings(as.integer(cy_df$cytonuclear_discordant[mc])); disc[hit & !is.na(dv) & dv == 1L] <- 1L }
    }
  }
  if (is.data.frame(organellar_placement_df) && nrow(organellar_placement_df) > 0L && all(c("genetic_sample_id", "locus", "best_match_taxon") %in% names(organellar_placement_df))) {
    pl_use <- organellar_placement_df
    if ("containment_gate_pass" %in% names(pl_use)) pl_use <- pl_use[!is.na(pl_use$containment_gate_pass) & as.integer(pl_use$containment_gate_pass) == 1L, , drop = FALSE]
    for (spec in list(c("plastid", "cp"), c("its", "its"), c("waxy", "waxy"))) {
      sub_p <- pl_use[tolower(trimws(pl_use$locus)) == spec[1L], , drop = FALSE]
      if (nrow(sub_p) > 0L) {
        mp <- match(sids, as.character(sub_p$genetic_sample_id)); okp <- !is.na(mp); vals <- .clean_str_06c(sub_p$best_match_taxon[mp])
        if (spec[2L] == "cp") cp[okp & is.na(cp)] <- vals[okp & is.na(cp)]
        if (spec[2L] == "its") its[okp & is.na(its)] <- vals[okp & is.na(its)]
        if (spec[2L] == "waxy") waxy[okp & is.na(waxy)] <- vals[okp & is.na(waxy)]
      }
    }
  }
  p_tang <- if (exists("build_cytonuclear_tanglegram_06c", mode = "function")) build_cytonuclear_tanglegram_06c(sids, nuc, cp, its, waxy, disc, t_b) else NULL
  if (!is.null(p_tang)) return(p_tang)
  .empty_panel_06c(t_b, "No skimmed plastome, nrITS, or nuclear waxy placements detected", "Stage skimmed FASTA references or cytonuclear_discordance.csv in cohort")
}

.build_panel06c_phytop_gg <- function(out_dir, pub_concordance_df) {
  t_c <- "C. Public Backbone PhyTop Conflict (ILS vs. Introgression)"
  cdf <- if (is.data.frame(pub_concordance_df) && nrow(pub_concordance_df) > 0L) pub_concordance_df else {
    cp <- if (!is.null(out_dir) && nzchar(out_dir)) file.path(out_dir, "public_backbone_concordance.csv") else ""
    if (nzchar(cp) && file.exists(cp)) tryCatch(utils::read.csv(cp, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
  }
  if (nrow(cdf) == 0L || !all(c("public_phytop_ils_index", "public_phytop_ih_index") %in% names(cdf))) {
    return(.empty_panel_06c(t_c, "< 2 taxa matched public PhyTop conflict nodes", "Stage public_packera_* Dryad PhyTop metrics to populate ILS vs. IH coordinates"))
  }
  ils_v <- suppressWarnings(as.numeric(cdf$public_phytop_ils_index)); ih_v <- suppressWarnings(as.numeric(cdf$public_phytop_ih_index))
  tx_col <- intersect(c("taxon", "normalized_taxon", "species_standardized"), names(cdf))[1L]
  tx_v <- if (!is.na(tx_col)) .clean_str_06c(cdf[[tx_col]]) else rep("Unknown", nrow(cdf))
  fin <- is.finite(ils_v) & is.finite(ih_v) & !is.na(tx_v)
  if (sum(fin) < 2L) return(.empty_panel_06c(t_c, sprintf("Only %d taxon matched public PhyTop conflict nodes (< 2 required)", sum(fin)), "Download public Packera backbone PhyTop tables for multi-taxon conflict overlay"))

  pt_df <- stats::aggregate(cbind(ils, ih) ~ taxon, data = data.frame(taxon = tx_v[fin], ils = ils_v[fin], ih = ih_v[fin], stringsAsFactors = FALSE), FUN = mean)
  pt_df$lbl <- abbreviate_icn_taxon(pt_df$taxon, abbreviate_genus = TRUE)
  pt_df$expr <- if (exists("format_icn_repel_plotmath_vec", mode = "function")) format_icn_repel_plotmath_vec(pt_df$lbl, bold_all = FALSE) else sprintf("'%s'", gsub("'", "", pt_df$lbl))
  st_c <- .fixed_styles_06c(pt_df$taxon)
  p_c <- ggplot2::ggplot(pt_df, ggplot2::aes(x = .data$ils, y = .data$ih)) +
    ggplot2::geom_point(shape = 16L, size = 4.5, color = "white", alpha = 0.90) +
    ggplot2::geom_point(ggplot2::aes(color = .data$taxon, shape = .data$taxon), size = 3.5, stroke = 1.30, fill = NA) +
    ggplot2::scale_color_manual(values = st_c$pal) + ggplot2::scale_shape_manual(values = st_c$shp) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.16, 0.20))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.14, 0.18))) +
    ggplot2::labs(title = t_c, subtitle = sprintf("Moore-Pollard & Mandel (2024) backbone conflict across n = %d taxa", nrow(pt_df)), x = "PhyTop ILS Concordance Index", y = "PhyTop Introgression Index (IH)") +
    .theme_open_06c(base_size = 10.6) + ggplot2::theme(legend.position = "none")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p_c <- p_c + ggrepel::geom_label_repel(data = pt_df, ggplot2::aes(x = .data$ils, y = .data$ih, label = .data$expr), parse = TRUE, size = 2.95, color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90), linewidth = 0.20, label.padding = grid::unit(0.12, "lines"), box.padding = 0.45, point.padding = 0.35, segment.color = "#64748B", segment.size = 0.40, max.overlaps = Inf, seed = 42L, show.legend = FALSE, inherit.aes = FALSE)
  }
  p_c
}

.build_panel06c_cytotype_gg <- function(full_audit_df, db_path) {
  t_d <- "D. Cytotype Inference (nQuire \u0394LogL & CCDB/ICNA Priors)"
  df <- if (is.data.frame(full_audit_df) && nrow(full_audit_df) > 0L) full_audit_df else data.frame()
  if (nrow(df) == 0L) return(.empty_panel_06c(t_d, "No sample rows supplied"))
  if (exists("resolve_replicate_taxon_06a", mode = "function")) df <- resolve_replicate_taxon_06a(df)
  tx_d <- if ("display_taxon" %in% names(df)) .clean_str_06c(df$display_taxon) else if ("species_standardized" %in% names(df)) .clean_str_06c(df$species_standardized) else rep(NA_character_, nrow(df))
  tx_d[is.na(tx_d)] <- "Unassigned"
  pl_col <- if ("geno_ploidy_level" %in% names(df)) df$geno_ploidy_level else if ("ploidy_level" %in% names(df)) df$ploidy_level else rep(NA_real_, nrow(df))
  pl_num <- suppressWarnings(as.integer(sub("x$", "", tolower(trimws(as.character(pl_col))))))
  cy_raw <- if ("inferred_cytotype" %in% names(df)) .clean_str_06c(df$inferred_cytotype) else rep(NA_character_, nrow(df))
  cy_raw[is.na(cy_raw) & is.finite(pl_num) & pl_num >= 2L] <- paste0(pl_num[is.na(cy_raw) & is.finite(pl_num) & pl_num >= 2L], "x")
  dlogl <- if ("nquire_delta_logl" %in% names(df)) suppressWarnings(as.numeric(df$nquire_delta_logl)) else rep(NA_real_, nrow(df))
  ohet <- if ("observed_het" %in% names(df)) suppressWarnings(as.numeric(df$observed_het)) else rep(NA_real_, nrow(df))
  use_dlogl <- any(is.finite(dlogl)); y_v <- if (use_dlogl) dlogl else ohet; ok <- is.finite(y_v) & !is.na(cy_raw)
  if (!any(ok)) return(.empty_panel_06c(t_d, "No finite nQuire \u0394LogL or observed heterozygosity cytotype calls"))

  prior_sub <- "Empirical Bayes allele-balance screen"
  if (!is.null(db_path) && nzchar(db_path) && db_path != ":memory:" && file.exists(db_path) && requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    con <- if (exists("connect_packera_db", mode = "function")) tryCatch(connect_packera_db(db_path = db_path, read_only = TRUE, demo = FALSE), error = function(e) NULL) else NULL
    if (!is.null(con)) {
      on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
      if (isTRUE("taxon_cytology_summary" %in% DBI::dbListTables(con))) {
        cs <- tryCatch(DBI::dbGetQuery(con, "SELECT species_standardized, reported_cytotypes, modal_sporophytic_2n FROM taxon_cytology_summary"), error = function(e) data.frame())
        cs_hit <- cs[cs$species_standardized %in% unique(tx_d[ok]), , drop = FALSE]
        if (nrow(cs_hit) > 0L) {
          m2n <- sort(unique(stats::na.omit(suppressWarnings(as.integer(cs_hit$modal_sporophytic_2n)))))
          prior_sub <- sprintf("CCDB/ICNA SQLite priors active (%d taxa%s)", nrow(cs_hit), if (length(m2n) > 0L) sprintf("; modal 2n = %s", paste(m2n, collapse = ", ")) else "")
        }
      }
    }
  }
  cy_std <- c("2x", "3x", "4x", "5x", "6x", "8x")
  cy_lvls <- c(intersect(cy_std, unique(cy_raw[ok])), setdiff(sort(unique(cy_raw[ok])), cy_std))
  c_df <- data.frame(taxon = tx_d[ok], cyto_f = factor(cy_raw[ok], levels = cy_lvls), y_raw = y_v[ok], stringsAsFactors = FALSE)
  use_asinh_d <- use_dlogl && max(abs(c_df$y_raw), na.rm = TRUE) > 40.0
  c_df$y_val <- if (use_asinh_d) .asinh_ll_06c(c_df$y_raw) else c_df$y_raw
  n_by_cy <- table(c_df$cyto_f)
  cy_x_labs <- setNames(sprintf("%s\n(n = %d)", names(n_by_cy), as.integer(n_by_cy)), names(n_by_cy))
  med_df <- stats::aggregate(y_val ~ cyto_f, data = c_df, FUN = stats::median); med_df$x_num <- as.numeric(med_df$cyto_f)
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()
  st_d <- .fixed_styles_06c(c_df$taxon)

  p_d <- ggplot2::ggplot(c_df, ggplot2::aes(x = .data$cyto_f, y = .data$y_val, color = .data$taxon, shape = .data$taxon))
  if (use_dlogl) {
    yt_lo <- if (use_asinh_d) .asinh_ll_06c(-4.0) else -4.0
    yt_hi <- if (use_asinh_d) .asinh_ll_06c(4.0) else 4.0
    p_d <- p_d +
      ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = yt_lo, ymax = yt_hi, alpha = 0.12, fill = "#94A3B8") +
      ggplot2::geom_hline(yintercept = c(yt_lo, yt_hi), linetype = "dashed", color = "#475569", linewidth = 0.55) +
      ggplot2::annotate("text", x = Inf, y = yt_lo, label = "\u2264 -4 (2x barrier)", hjust = 1.04, vjust = 1.35, size = 2.65, color = "#475569") +
      ggplot2::annotate("text", x = Inf, y = yt_hi, label = "\u2265 +4 (3x+ barrier)", hjust = 1.04, vjust = -0.45, size = 2.65, color = "#475569")
  }
  p_d <- p_d +
    ggplot2::geom_segment(data = med_df, ggplot2::aes(x = .data$x_num - 0.24, xend = .data$x_num + 0.24, y = .data$y_val, yend = .data$y_val), inherit.aes = FALSE, color = "#1E293B", linewidth = 0.90) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42L), size = 3.2, stroke = 1.25, fill = NA) +
    ggplot2::scale_color_manual(values = st_d$pal, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::scale_shape_manual(values = st_d$shp, labels = lab_fn, name = "Taxon (Fixed Key)") +
    ggplot2::scale_x_discrete(labels = cy_x_labs) +
    .theme_open_06c(base_size = 10.6) + ggplot2::theme(legend.position = "right")
  if (use_asinh_d) {
    ll_brks <- sort(unique(c(-10, -4, 0, 4, 15, 50, 200)))
    ll_brks <- ll_brks[ll_brks >= min(c_df$y_raw, -10) * 1.15 & ll_brks <= max(c_df$y_raw, 200) * 1.15]
    p_d <- p_d + ggplot2::scale_y_continuous(breaks = .asinh_ll_06c(ll_brks), labels = as.character(ll_brks), expand = ggplot2::expansion(mult = c(0.10, 0.12))) +
      ggplot2::labs(title = t_d, subtitle = paste0(prior_sub, " | Signed asinh(\u0394LogL/5) scale"), x = "Inferred Cytotype", y = "nQuire \u0394 Log-Likelihood (signed asinh)")
  } else {
    p_d <- p_d + ggplot2::labs(title = t_d, subtitle = prior_sub, x = "Inferred Cytotype", y = if (use_dlogl) "nQuire \u0394 Log-Likelihood" else "Observed Heterozygosity (H_obs)")
  }
  if (exists("apply_high_richness_legend_gg", mode = "function")) p_d <- apply_high_richness_legend_gg(p_d, length(unique(c_df$taxon)))
  p_d
}

render_fig06c_cytonuclear_paralog_cytotype_png <- function(
  out_png, parsed_dir, out_dir, full_audit_df, pub_concordance_df = NULL, organellar_placement_df = NULL, db_path = NULL
) {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PACKERA_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  p_c <- .build_panel06c_phytop_gg(out_dir, pub_concordance_df)
  p_d <- .build_panel06c_cytotype_gg(full_audit_df, db_path)
  leg_cd <- if (exists("extract_shared_legend_gg", mode = "function")) extract_shared_legend_gg(p_d, position = "right") else NULL
  bot_cd <- if (!is.null(leg_cd)) ((p_c + ggplot2::theme(legend.position = "none")) | leg_cd | (p_d + ggplot2::theme(legend.position = "none"))) + patchwork::plot_layout(widths = c(1.0, 0.34, 1.0)) else (p_c | p_d)
  combo <- (.build_panel06c_hdplot_gg(parsed_dir) | .build_panel06c_cytonuclear_gg(parsed_dir, out_dir, full_audit_df, organellar_placement_df)) / bot_cd +
    patchwork::plot_annotation(
      title = "[Tier 1 - NextRAD] Cytonuclear Tanglegram, Paralog Filtering & Cytotype Audit",
      subtitle = sprintf("Audit across n = %d genomic samples | HDplot / ParaLoss-1272, cpDNA/ITS/waxy tanglegram, PhyTop & nQuire/CCDB", if (is.data.frame(full_audit_df)) nrow(full_audit_df) else 0L),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 9.8, color = "#475569"))
    )
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  save_packera_png_300(combo, out_png, width = 15.4, height = 11.2, dpi = 300L)
  invisible(out_png)
}
