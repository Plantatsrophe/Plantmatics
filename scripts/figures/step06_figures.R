# ==============================================================================
# Module: scripts/figures/step06_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# 300-DPI PNG-only publication figure suite for Standalone Step 06 Phylogenomics:
#   - fig06a_genomic_pcoa_tree_concordance.png (PCoA + ML Tree + Admixture + Congruence)
#   - fig06b_reticulation_gdi_landscape.png ((h, Q12) + f-branch + gdi + MLPE/MSR)
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
for (.s06_f in c("step06_tree_tanglegram_utils.R", "step06_reticulation_figures.R")) {
  for (.s06_u in c(file.path("scripts/figures", .s06_f), file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), .s06_f))) {
    if (!is.na(.s06_u) && nzchar(.s06_u) && file.exists(.s06_u)) { source(.s06_u); break }
  }
}

.s06f_env <- environment()
if (!exists(".__PLANTMATICS_STEP06_FIGS_LOADED__", envir = .s06f_env, inherits = FALSE) ||
    !exists("render_fig06a_genomic_pcoa_tree_png", envir = .s06f_env, mode = "function", inherits = FALSE)) {

.theme_open_06a <- function(base_size = 10.6) {
  theme_packera_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45), panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size - 1.8, color = "#475569", lineheight = 1.14, margin = ggplot2::margin(b = 5))
  )
}

.resolve_06a_pal_shp <- function(taxa_vec) {
  tx_u <- sort(unique(as.character(taxa_vec[!is.na(taxa_vec) & nzchar(taxa_vec)])))
  sp_only <- setdiff(tx_u, c("Other", "Unknown", "Unlinked", "Open-Set Novel Lineage", "Morphotype K1"))
  pal <- if (length(sp_only) > 0L && exists("get_fixed_taxon_palette_r", mode = "function")) get_fixed_taxon_palette_r(sp_only) else get_combinatorial_palette_r(sp_only)
  shp <- if (length(sp_only) > 0L && exists("get_fixed_taxon_shapes_r", mode = "function")) get_fixed_taxon_shapes_r(sp_only) else get_combinatorial_hollow_shapes_r(sp_only)
  extras_p <- c("Open-Set Novel Lineage" = "#7C3AED", "Morphotype K1" = "#0E7490", "Unlinked" = "#E2E8F0", "Other" = "#64748B", "Unknown" = "#94A3B8")
  extras_s <- c("Open-Set Novel Lineage" = 5L, "Morphotype K1" = 1L, "Unlinked" = 1L, "Other" = 1L, "Unknown" = 1L)
  list(pal = c(pal, extras_p[setdiff(names(extras_p), names(pal))]), shp = c(shp, extras_s[setdiff(names(extras_s), names(shp))]))
}

.infer_outgroup_taxon_06a <- function(tip_id) {
  s <- toupper(trimws(as.character(tip_id)))
  if (grepl("^PACSER", s)) return("Packera serpenticola")
  if (grepl("^PACAUR", s)) return("Packera aurea")
  if (grepl("^PACTOM|^PACDUB", s)) return("Packera dubia")
  if (grepl("^PACSCH", s)) return("Packera schweinitziana")
  if (grepl("^PACANO", s)) return("Packera anonyma")
  if (grepl("^PACOBO", s)) return("Packera obovata")
  if (grepl("^PACPAU", s)) return("Packera paupercula")
  if (grepl("^PACMIL", s)) return("Packera millefolium")
  "Other"
}

.hex_is_dark_06a <- function(hex_vec) {
  vapply(as.character(hex_vec), function(h) {
    if (is.na(h) || !grepl("^#[0-9A-Fa-f]{6}$", h)) return(FALSE)
    rgb_v <- grDevices::col2rgb(h)[, 1L] / 255.0
    (0.2126 * rgb_v[1L] + 0.7152 * rgb_v[2L] + 0.0722 * rgb_v[3L]) < 0.54
  }, logical(1), USE.NAMES = FALSE)
}

.format_tree_tip_expr <- function(sample_id, taxon_name) {
  tx <- ifelse(is.na(taxon_name) | !nzchar(taxon_name), "", as.character(taxon_name))
  if (exists("promote_display_nothospecies_r", mode = "function")) tx <- promote_display_nothospecies_r(tx)
  sid <- gsub("'", "", as.character(sample_id))
  if (!nzchar(tx) || tx == "Unknown") return(paste0("'", sid, "'"))
  if (grepl("sp\\.[[:space:]]*nov", tx, ignore.case = TRUE)) {
    rest <- trimws(sub("^Packera[[:space:]]+", "", tx))
    return(sprintf("paste(italic('P.'), ' %s [', '%s', ']')", gsub("'", "", rest), sid))
  }
  if (grepl("^Packera[[:space:]]+\u00d7[[:space:]]*", tx)) {
    ep <- gsub("'", "", sub("^Packera[[:space:]]+\u00d7[[:space:]]*", "", tx))
    return(sprintf("paste(italic('P.'), ' \u00d7', italic('%s'), ' [', '%s', ']')", ep, sid))
  }
  short_tx <- sub("^Packera[[:space:]]+", "P. ", tx)
  sprintf("paste(italic('%s'), ' [', '%s', ']')", gsub("'", "", short_tx), sid)
}

.midpoint_root_phylo_safe <- function(tr) {
  if (is.null(tr) || length(tr$tip.label) < 3L) return(tr)
  if (requireNamespace("phangorn", quietly = TRUE)) {
    res <- tryCatch(phangorn::midpoint(tr), error = function(e) NULL)
    if (!is.null(res) && inherits(res, "phylo")) return(res)
  }
  if (!requireNamespace("ape", quietly = TRUE) || isTRUE(ape::is.rooted(tr)) || is.null(tr$edge.length)) return(tr)
  tryCatch({
    n_t <- length(tr$tip.label); dmat <- ape::cophenetic.phylo(tr)
    ij <- arrayInd(which.max(dmat), dim(dmat))
    i_tip <- match(rownames(dmat)[ij[1L]], tr$tip.label); j_tip <- match(colnames(dmat)[ij[2L]], tr$tip.label)
    if (!is.finite(i_tip) || !is.finite(j_tip) || i_tip == j_tip) return(tr)
    half_d <- 0.5 * dmat[ij[1L], ij[2L]]; np <- ape::nodepath(tr, from = i_tip, to = j_tip)
    if (!is.finite(half_d) || half_d <= 0.0 || length(np) < 2L) return(tr)
    cum <- 0.0; split_edge <- NA_integer_
    for (k in seq_len(length(np) - 1L)) {
      a <- np[k]; b <- np[k + 1L]
      e_row <- which((tr$edge[, 1L] == a & tr$edge[, 2L] == b) | (tr$edge[, 1L] == b & tr$edge[, 2L] == a))
      if (length(e_row) < 1L) next
      el <- max(0.0, tr$edge.length[e_row[1L]])
      if (cum + el >= half_d) { split_edge <- e_row[1L]; break }
      cum <- cum + el
    }
    if (is.na(split_edge)) return(tr)
    ch_node <- tr$edge[split_edge, 2L]
    if (ch_node <= n_t) ape::root(tr, outgroup = ch_node, resolve.root = TRUE) else ape::root(tr, node = ch_node, resolve.root = TRUE)
  }, error = function(e) tr)
}

.build_phylo_panel_gg <- function(tr, plot_df, pal_vec, sh_vec) {
  if (is.null(tr) || length(tr$tip.label) < 3L || !requireNamespace("ape", quietly = TRUE)) {
    return(
      ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, color = .data$display_taxon, shape = .data$display_taxon)) +
        ggplot2::geom_point(size = 3.0, fill = NA, stroke = 1.0) +
        ggplot2::labs(title = "B. Phylogeny Not Supplied (PCoA Mirror)", x = "PCo1", y = "PCo2") +
        theme_packera_pub(base_size = 10.8) + ggplot2::theme(legend.position = "none")
    )
  }
  tr_work <- tr
  tr_work$tip.label <- gsub("_sorted$", "", trimws(tr_work$tip.label))
  if (exists("ensure_phylip_bootstrap_support_06a", mode = "function")) tr_work <- ensure_phylip_bootstrap_support_06a(tr_work, n_boot = 200L)
  tr_work <- .midpoint_root_phylo_safe(tr_work)
  tr_u <- ape::ladderize(tr_work, right = FALSE)
  n_tips <- length(tr_u$tip.label); tot_n <- n_tips + tr_u$Nnode
  ord <- ape::reorder.phylo(tr_u, order = "cladewise")
  depth_x <- if (!is.null(tr_u$edge.length)) ape::node.depth.edgelength(tr_u) else {
    dx <- numeric(tot_n); for (e_i in seq_len(nrow(ord$edge))) dx[ord$edge[e_i, 2L]] <- dx[ord$edge[e_i, 1L]] + 1.0; dx
  }
  y_pos <- numeric(tot_n); y_pos[ord$edge[ord$edge[, 2L] <= n_tips, 2L]] <- seq_len(n_tips)
  post_ord <- ape::reorder.phylo(tr_u, order = "postorder"); post_parents <- unique(post_ord$edge[, 1L])
  for (nd in post_parents) y_pos[nd] <- mean(y_pos[post_ord$edge[post_ord$edge[, 1L] == nd, 2L]])

  h_segs <- data.frame(x = depth_x[ord$edge[, 1L]], xend = depth_x[ord$edge[, 2L]], y = y_pos[ord$edge[, 2L]], yend = y_pos[ord$edge[, 2L]], stringsAsFactors = FALSE)
  v_segs <- do.call(rbind, lapply(post_parents, function(nd) {
    chs <- post_ord$edge[post_ord$edge[, 1L] == nd, 2L]
    data.frame(x = depth_x[nd], xend = depth_x[nd], y = min(y_pos[chs]), yend = max(y_pos[chs]), stringsAsFactors = FALSE)
  }))

  sp_lkp <- stats::setNames(plot_df$display_taxon, plot_df$genetic_sample_id)
  stem_lkp <- stats::setNames(plot_df$display_taxon, sub("[MP]$", "", plot_df$genetic_sample_id))
  in_cohort <- (tr_u$tip.label %in% names(sp_lkp)) | (sub("[MP]$", "", tr_u$tip.label) %in% names(stem_lkp))
  tip_tx <- ifelse(tr_u$tip.label %in% names(sp_lkp), sp_lkp[tr_u$tip.label],
            ifelse(sub("[MP]$", "", tr_u$tip.label) %in% names(stem_lkp), stem_lkp[sub("[MP]$", "", tr_u$tip.label)],
                   vapply(tr_u$tip.label, .infer_outgroup_taxon_06a, character(1))))
  tip_df <- data.frame(tip = tr_u$tip.label, x = depth_x[seq_len(n_tips)], y = y_pos[seq_len(n_tips)], display_taxon = tip_tx, in_cohort = in_cohort, stringsAsFactors = FALSE)
  tip_df$expr_lbl <- vapply(seq_len(nrow(tip_df)), function(k) .format_tree_tip_expr(tip_df$tip[k], tip_df$display_taxon[k]), character(1))
  tip_df$color_key <- ifelse(tip_df$in_cohort, tip_df$display_taxon, "Other")
  st_all <- .resolve_06a_pal_shp(unique(c(names(pal_vec), tip_df$color_key)))
  max_x <- max(c(tip_df$x, 1e-4), na.rm = TRUE)
  tip_sz <- if (n_tips > 28L) 2.55 else 2.95

  p_phylo <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = h_segs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_segment(data = v_segs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_point(data = tip_df, ggplot2::aes(x = .data$x, y = .data$y), shape = 16L, size = 3.2, color = "white", alpha = 0.90) +
    ggplot2::geom_point(data = tip_df, ggplot2::aes(x = .data$x, y = .data$y, color = .data$color_key, shape = .data$color_key), size = 2.6, fill = NA, stroke = 1.05) +
    ggplot2::geom_text(data = tip_df, ggplot2::aes(x = .data$x + 0.025 * max_x, y = .data$y, label = .data$expr_lbl), parse = TRUE, hjust = 0, size = tip_sz, color = ifelse(tip_df$in_cohort, "#0F172A", "#64748B")) +
    ggplot2::scale_color_manual(values = st_all$pal) + ggplot2::scale_shape_manual(values = st_all$shp) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.58))) +
    ggplot2::scale_y_continuous(limits = c(-0.2, n_tips + 0.6), expand = c(0.02, 0.02)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "B. Maximum-Likelihood Phylogeny (Bootstrap Support & Scale Bar)",
                  subtitle = "Filled black nodes >= 95% BS | Slate nodes 70 to 94% BS (B = 200)", x = NULL, y = NULL) +
    .theme_open_06a(base_size = 10.6) + ggplot2::theme(legend.position = "none")
  if (exists("add_phylo_support_and_scalebar_gg", mode = "function")) {
    p_phylo <- add_phylo_support_and_scalebar_gg(p_phylo, tr_u, depth_x, y_pos, n_tips, tot_n, max_x, show_support = TRUE, unit_lbl = "subst./site")
  }
  p_phylo
}

.build_concordance_panel_gg <- function(plot_df, concordance_df, db_path, run_id) {
  linked <- plot_df[!is.na(plot_df$catalogNumber) & nzchar(plot_df$catalogNumber), , drop = FALSE]
  rows <- list()
  if (nrow(linked) > 0L) {
    morph_map <- NULL; rf_map <- NULL
    if (!is.null(db_path) && nzchar(db_path) && file.exists(db_path) && exists("db_table_exists_safe", mode = "function")) {
      conn <- if (exists("connect_packera_db", mode = "function")) tryCatch(connect_packera_db(db_path = db_path, read_only = TRUE), error = function(e) NULL) else NULL
      if (!is.null(conn)) {
        on.exit(tryCatch(if (exists("disconnect_packera_db", mode = "function")) disconnect_packera_db(conn) else DBI::dbDisconnect(conn), error = function(e) NULL), add = TRUE)
        q_cats <- paste(vapply(unique(linked$catalogNumber), function(s) as.character(DBI::dbQuoteString(conn, s)), character(1)), collapse = ", ")
        if (db_table_exists_safe(conn, "otu_morphometrics")) morph_map <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT catalogNumber, cda_predicted_taxon FROM otu_morphometrics WHERE run_id = %s AND catalogNumber IN (%s) GROUP BY catalogNumber;", as.character(DBI::dbQuoteString(conn, run_id)), q_cats)), error = function(e) NULL)
        if (db_table_exists_safe(conn, "spatial_rf_predictions")) rf_map <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT catalogNumber, edaphic_best_fit_taxon, rf_predicted_taxon FROM spatial_rf_predictions WHERE run_id = %s AND catalogNumber IN (%s) GROUP BY catalogNumber;", as.character(DBI::dbQuoteString(conn, run_id)), q_cats)), error = function(e) NULL)
      }
    }
    for (k in seq_len(nrow(linked))) {
      cat_k <- linked$catalogNumber[k]; sid_k <- linked$genetic_sample_id[k]
      m_tx <- if (!is.null(morph_map) && cat_k %in% morph_map$catalogNumber) morph_map$cda_predicted_taxon[match(cat_k, morph_map$catalogNumber)] else NA_character_
      e_tx <- if (!is.null(rf_map) && cat_k %in% rf_map$catalogNumber) {
        rr <- rf_map[match(cat_k, rf_map$catalogNumber), , drop = FALSE]
        ifelse(!is.na(rr$edaphic_best_fit_taxon) & nzchar(rr$edaphic_best_fit_taxon), rr$edaphic_best_fit_taxon, rr$rf_predicted_taxon)
      } else NA_character_
      rows[[length(rows) + 1L]] <- data.frame(sample = sid_k, stream = factor(c("Herbarium ID", "Morphology", "Ecological Niche", "Nuclear DNA"), levels = c("Herbarium ID", "Morphology", "Ecological Niche", "Nuclear DNA")), taxon = c(linked$display_taxon[k], m_tx, e_tx, linked$geno_predicted_taxon[k]), stringsAsFactors = FALSE)
    }
  } else {
    for (k in seq_len(nrow(plot_df))) {
      rows[[length(rows) + 1L]] <- data.frame(sample = plot_df$genetic_sample_id[k], stream = factor(c("Field Label", "Nuclear DNA"), levels = c("Field Label", "Nuclear DNA")), taxon = c(plot_df$display_taxon[k], plot_df$geno_predicted_taxon[k]), stringsAsFactors = FALSE)
    }
  }
  tile_df <- dplyr::bind_rows(rows)
  tile_df$taxon <- ifelse(is.na(tile_df$taxon) | !nzchar(tile_df$taxon), "Unlinked", gsub("^Open_Set_Novel_Lineage$", "Open-Set Novel Lineage", tile_df$taxon))
  ord_s <- plot_df$genetic_sample_id[order(plot_df$display_taxon, plot_df$genetic_sample_id)]
  samp_lvls <- rev(unique(c(intersect(ord_s, unique(tile_df$sample)), setdiff(unique(tile_df$sample), ord_s))))
  tile_df$sample <- factor(tile_df$sample, levels = samp_lvls)
  st_d <- .resolve_06a_pal_shp(unique(tile_df$taxon))
  t_pal <- st_d$pal
  tile_df$cell_lbl <- vapply(tile_df$taxon, function(tx) {
    if (identical(tx, "Unlinked")) return("\u2014")
    if (identical(tx, "Open-Set Novel Lineage")) return("Novel")
    if (identical(tx, "Morphotype K1")) return("Morph K1")
    sh <- if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(tx, abbreviate_genus = TRUE) else tx
    if (nchar(sh) > 20L) paste0(substr(sh, 1L, 18L), ".") else sh
  }, character(1))
  tile_df$cell_expr <- ifelse(tile_df$cell_lbl == "\u2014", "'\u2014'",
    if (exists("format_icn_repel_plotmath_vec", mode = "function")) format_icn_repel_plotmath_vec(tile_df$cell_lbl, bold_all = FALSE) else sprintf("'%s'", gsub("'", "", tile_df$cell_lbl)))
  tile_df$txt_col <- ifelse(.hex_is_dark_06a(unname(t_pal[tile_df$taxon])), "white", "#0F172A")
  fin_conc <- concordance_df[is.finite(concordance_df$mantel_r), , drop = FALSE]
  mantel_sub <- if (nrow(fin_conc) > 0L) paste(vapply(seq_len(nrow(fin_conc)), function(i) sprintf("%s: r = %.2f (%s)", gsub("_", " ", fin_conc$comparison[i]), fin_conc$mantel_r[i], format_pub_pvalue_r(fin_conc$mantel_p[i])), character(1)), collapse = " | ") else "Strict upstream independence preserved"
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()

  ggplot2::ggplot(tile_df, ggplot2::aes(x = .data$stream, y = .data$sample, fill = .data$taxon)) +
    ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.50) +
    ggplot2::geom_text(ggplot2::aes(label = .data$cell_expr), parse = TRUE, color = tile_df$txt_col, size = 2.55) +
    ggplot2::scale_fill_manual(values = t_pal, labels = lab_fn, name = "Stream Call (Fixed Key)") +
    ggplot2::labs(title = "D. Voucher Cross-Modal Agreement (Post-Hoc)", subtitle = mantel_sub, x = "Independent Modality", y = "Linked Sample (Grouped by Taxon)") +
    theme_packera_pub(base_size = 10.4) +
    ggplot2::theme(panel.border = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 18, hjust = 1, size = 9.0), axis.text.y = ggplot2::element_text(size = 8.2),
                   plot.title = ggplot2::element_text(face = "bold", size = 11.1, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 8.6, color = "#475569"))
}

format_step06_tier1_annotation <- function(focal_taxon = "", intraspecific_mode = FALSE, n_focal = 0L, n_total = 0L) {
  ft <- trimws(as.character(focal_taxon))
  if (nzchar(ft) && isTRUE(intraspecific_mode)) {
    list(title = "[Tier 1 - NextRAD] Intraspecific Lineage Structure", subtitle = sprintf("Focal taxon: %s (n_focal = %d / n_total = %d; polarizing sister excluded from ordination)", ft, as.integer(n_focal), as.integer(n_total)))
  } else if (nzchar(ft)) {
    list(title = "[Tier 1 - NextRAD] Complex Dosage Phylogenomics", subtitle = sprintf("Focal complex: %s (n_focal = %d / n_total = %d; strict upstream independence)", ft, as.integer(n_focal), as.integer(n_total)))
  } else {
    list(title = "Independent Nuclear & Polyploid-Dosage Phylogenomics [Tier 1 - NextRAD]", subtitle = sprintf("QC-passing genomic cohort (n = %d; strict upstream independence preserved)", as.integer(n_total)))
  }
}

render_fig06a_genomic_pcoa_tree_png <- function(out_png, pass_df, assign_df, q_mat, pco_eig_pct, tr, concordance_df, db_path, run_id, focal_taxon = "", intraspecific_mode = FALSE) {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PACKERA_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))

  join_cols <- c("genetic_sample_id", setdiff(names(assign_df), names(pass_df)))
  plot_df <- dplyr::left_join(pass_df, assign_df[, join_cols, drop = FALSE], by = "genetic_sample_id")
  plot_df <- if (exists("resolve_replicate_taxon_06a", mode = "function")) resolve_replicate_taxon_06a(plot_df) else {
    plot_df$display_taxon <- ifelse(!is.na(plot_df$species_standardized) & nzchar(plot_df$species_standardized), plot_df$species_standardized, "Unknown"); plot_df
  }
  tx_levels <- sort(unique(c(plot_df$display_taxon, "Other")))
  st_06a <- .resolve_06a_pal_shp(tx_levels)
  pal_vec <- st_06a$pal; sh_vec <- st_06a$shp
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()

  has_rep <- !is.na(plot_df$replicate_pair_id) & nzchar(trimws(as.character(plot_df$replicate_pair_id)))
  rep_sp <- if (any(has_rep)) Filter(function(g) nrow(g) == 2L, split(plot_df[has_rep, , drop = FALSE], plot_df$replicate_pair_id[has_rep])) else list()
  rep_segs <- if (length(rep_sp) > 0L) do.call(rbind, lapply(rep_sp, function(g) data.frame(x = g$PCo1[1L], y = g$PCo2[1L], xend = g$PCo1[2L], yend = g$PCo2[2L]))) else data.frame(x = numeric(0), y = numeric(0), xend = numeric(0), yend = numeric(0))
  pair_key <- ifelse(!is.na(plot_df$replicate_pair_id) & nzchar(plot_df$replicate_pair_id), plot_df$replicate_pair_id, plot_df$genetic_sample_id)
  plot_df$rep_label <- ifelse(!duplicated(pair_key), plot_df$genetic_sample_id, "")

  type_df <- if ("type_status" %in% names(plot_df)) {
    ts_low <- tolower(trimws(as.character(plot_df$type_status)))
    plot_df[!is.na(ts_low) & nzchar(ts_low) & !(ts_low %in% c("none", "na", "null", "false", "0", "not_a_type")), , drop = FALSE]
  } else plot_df[0L, , drop = FALSE]

  p_a <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2)) +
    ggplot2::geom_segment(data = rep_segs, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), linetype = "dashed", color = "#64748B", linewidth = 0.55, inherit.aes = FALSE) +
    ggplot2::geom_point(shape = 16L, size = 4.1, color = "white", alpha = 0.90) +
    ggplot2::geom_point(ggplot2::aes(color = .data$display_taxon, shape = .data$display_taxon), size = 3.2, fill = NA, stroke = 1.25) +
    ggplot2::scale_color_manual(values = pal_vec, labels = lab_fn, name = "Taxon (Fixed Key)", breaks = sort(unique(plot_df$display_taxon))) +
    ggplot2::scale_shape_manual(values = sh_vec, labels = lab_fn, name = "Taxon (Fixed Key)", breaks = sort(unique(plot_df$display_taxon))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.14, 0.14))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.14, 0.14))) +
    ggplot2::labs(title = "A. Polyploid-Dosage Genomic PCoA (M/P Pairs Dashed)", subtitle = "Permanent monograph taxon shapes & colors", x = sprintf("PCo1 (%0.1f%%)", pco_eig_pct[1L]), y = sprintf("PCo2 (%0.1f%%)", pco_eig_pct[min(2L, length(pco_eig_pct))])) +
    .theme_open_06a(base_size = 10.6) + ggplot2::theme(legend.position = "right")

  if (nrow(type_df) > 0L) {
    p_a <- p_a +
      ggplot2::geom_point(data = type_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2), shape = 23L, size = 5.5, stroke = 1.2, color = "#0F172A", fill = NA, inherit.aes = FALSE, show.legend = FALSE) +
      ggplot2::geom_point(data = type_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, color = .data$display_taxon), shape = 5L, size = 3.9, stroke = 1.1, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
  }
  rep_df <- plot_df[nzchar(plot_df$rep_label), , drop = FALSE]
  if (nrow(rep_df) > 0L && requireNamespace("ggrepel", quietly = TRUE)) {
    rep_df$seg_c <- as.character(pal_vec[rep_df$display_taxon]); rep_df$seg_c[is.na(rep_df$seg_c)] <- "#475569"
    p_a <- p_a + ggrepel::geom_label_repel(data = rep_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, label = .data$rep_label), color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90), segment.color = rep_df$seg_c, segment.size = 0.45, size = 2.75, label.size = 0.22, label.padding = grid::unit(0.12, "lines"), box.padding = 0.48, point.padding = 0.34, min.segment.length = 0.08, force = 5.0, max.overlaps = Inf, seed = 42L, show.legend = FALSE, inherit.aes = FALSE)
  }
  if (exists("apply_high_richness_legend_gg", mode = "function")) p_a <- apply_high_richness_legend_gg(p_a, length(unique(plot_df$display_taxon)))
  p_b <- .build_phylo_panel_gg(tr, plot_df, pal_vec, sh_vec)

  k_anc <- ncol(q_mat)
  k_eff <- sum(apply(q_mat, 2L, function(v) max(c(0.0, suppressWarnings(as.numeric(v))), na.rm = TRUE)) > 0.01)
  anc_names <- sprintf("Ancestral Cluster K%d", seq_len(k_anc))
  q_df_long <- do.call(rbind, lapply(seq_len(nrow(q_mat)), function(i) {
    data.frame(genetic_sample_id = rownames(q_mat)[i], ancestry_cluster = factor(anc_names, levels = anc_names), q_prop = as.numeric(q_mat[i, ]), stringsAsFactors = FALSE)
  }))
  ord_df <- plot_df[order(plot_df$display_taxon, plot_df$genetic_sample_id), , drop = FALSE]
  ord_ids <- ord_df$genetic_sample_id
  q_df_long$genetic_sample_id <- factor(q_df_long$genetic_sample_id, levels = ord_ids)
  q_df_long <- q_df_long[!is.na(q_df_long$genetic_sample_id) & is.finite(q_df_long$q_prop), , drop = FALSE]
  k_pal <- stats::setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#332288", "#882255", "#44AA99", "#999933")[seq_len(min(10L, max(1L, k_anc)))], anc_names[seq_len(min(10L, max(1L, k_anc)))])
  if (k_anc > 10L) k_pal <- get_combinatorial_palette_r(anc_names)
  grp_rle <- rle(ord_df$display_taxon)
  ends_g <- cumsum(grp_rle$lengths); starts_g <- c(1L, utils::head(ends_g, -1L) + 1L)
  div_x <- utils::head(ends_g, -1L) + 0.5
  hdr_g <- data.frame(xmid = 0.5 * (starts_g + ends_g), n_g = grp_rle$lengths,
                      lbl = if (exists("abbreviate_icn_taxon", mode = "function")) abbreviate_icn_taxon(grp_rle$values, abbreviate_genus = TRUE) else grp_rle$values, stringsAsFactors = FALSE)
  hdr_g$y_txt <- ifelse(hdr_g$n_g <= 1L, 1.095, 1.028)
  hdr_g$x_txt <- ifelse(hdr_g$n_g <= 1L & hdr_g$xmid <= 1.2, 1.35, hdr_g$xmid)
  hdr_g$expr <- if (exists("format_icn_repel_plotmath_vec", mode = "function")) format_icn_repel_plotmath_vec(hdr_g$lbl, bold_all = FALSE) else sprintf("'%s'", gsub("'", "", hdr_g$lbl))
  tick_g <- hdr_g[hdr_g$n_g <= 1L, , drop = FALSE]
  dense_x <- nrow(plot_df) > 40L
  c_ttl <- if (k_eff < k_anc) sprintf("C. Unsupervised Genomic Ancestry (sNMF, K = %d; K_eff = %d unimodal)", k_anc, max(1L, k_eff)) else sprintf("C. Unsupervised Genomic Ancestry Proportions (sNMF, K = %d)", k_anc)
  p_c <- ggplot2::ggplot(q_df_long, ggplot2::aes(x = .data$genetic_sample_id, y = .data$q_prop, fill = .data$ancestry_cluster)) +
    ggplot2::geom_col(color = "#FFFFFF", linewidth = 0.20, width = 0.92, na.rm = TRUE) +
    ggplot2::geom_text(data = hdr_g, ggplot2::aes(x = .data$x_txt, y = .data$y_txt, label = .data$expr), parse = TRUE, inherit.aes = FALSE, size = 2.75, color = "#0F172A", vjust = 0) +
    ggplot2::scale_fill_manual(values = k_pal, name = sprintf("sNMF (K = %d)", k_anc)) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.25), expand = ggplot2::expansion(mult = c(0.0, 0.16))) +
    ggplot2::coord_cartesian(ylim = c(0, 1.16), clip = "off") +
    ggplot2::labs(title = c_ttl, subtitle = "Samples grouped by curated taxon (vertical dividers mark species boundaries)", x = "QC-Passing Samples (Grouped by Taxon)", y = "Ancestry Proportion (q)") +
    .theme_open_06a(base_size = 10.4) +
    ggplot2::theme(axis.text.x = if (dense_x) ggplot2::element_blank() else ggplot2::element_text(angle = 55, hjust = 1, size = 8.0),
                   axis.ticks.x = if (dense_x) ggplot2::element_blank() else ggplot2::element_line(), legend.position = "right")
  if (length(div_x) > 0L) p_c <- p_c + ggplot2::geom_segment(data = data.frame(x = div_x), ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = 1.015), inherit.aes = FALSE, color = "#0F172A", linewidth = 0.60)
  if (nrow(tick_g) > 0L) p_c <- p_c + ggplot2::geom_segment(data = tick_g, ggplot2::aes(x = .data$xmid, xend = .data$xmid, y = 1.012, yend = 1.080), inherit.aes = FALSE, color = "#64748B", linewidth = 0.45)
  p_d <- .build_concordance_panel_gg(plot_df, concordance_df, db_path, run_id)

  ft_6a <- trimws(as.character(focal_taxon))
  n_foc <- if (nzchar(ft_6a)) sum(plot_df$display_taxon == ft_6a, na.rm = TRUE) else 0L
  ann_t1 <- format_step06_tier1_annotation(focal_taxon = ft_6a, intraspecific_mode = intraspecific_mode, n_focal = n_foc, n_total = nrow(plot_df))
  t6a_expr <- if (nzchar(ft_6a) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("[Tier 1 - NextRAD] ", ft_6a, if (isTRUE(intraspecific_mode)) ": Intraspecific Lineage Structure" else ": Complex Dosage Phylogenomics", bold_all = TRUE)
  } else ann_t1$title
  combo <- (p_a | p_b) / (p_c | p_d) +
    patchwork::plot_annotation(title = t6a_expr, subtitle = ann_t1$subtitle,
                               theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.0, color = "#0F172A"), plot.subtitle = ggplot2::element_text(size = 10.0, color = "#475569")))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  save_packera_png_300(combo, out_png, width = 15.2, height = 11.4, dpi = 300L)
  invisible(out_png)
}

assign(".__PLANTMATICS_STEP06_FIGS_LOADED__", TRUE, envir = .s06f_env)
}
