# ==============================================================================
# Module: scripts/figures/step06_figures.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# 300-DPI PNG-only publication figure suite for Standalone Step 06 Phylogenomics:
#   - fig06a_genomic_pcoa_tree_concordance.png (PCoA + ML Tree + Admixture + Congruence)
#   - fig06b_reticulation_gdi_landscape.png ((h, Q12) + f-branch + gdi + MLPE/MSR)
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
for (.s06_u in c("scripts/figures/step06_tree_tanglegram_utils.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step06_tree_tanglegram_utils.R"))) {
  if (!is.na(.s06_u) && nzchar(.s06_u) && file.exists(.s06_u)) { source(.s06_u); break }
}

.s06f_env <- environment()
if (!exists(".__PLANTMATICS_STEP06_FIGS_LOADED__", envir = .s06f_env, inherits = FALSE) ||
    !exists("render_fig06a_genomic_pcoa_tree_png", envir = .s06f_env, mode = "function", inherits = FALSE)) {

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
  tip_tx <- ifelse(tr_u$tip.label %in% names(sp_lkp), sp_lkp[tr_u$tip.label],
            ifelse(sub("[MP]$", "", tr_u$tip.label) %in% names(stem_lkp), stem_lkp[sub("[MP]$", "", tr_u$tip.label)], "Other"))
  tip_df <- data.frame(tip = tr_u$tip.label, x = depth_x[seq_len(n_tips)], y = y_pos[seq_len(n_tips)], display_taxon = tip_tx, stringsAsFactors = FALSE)
  tip_df$expr_lbl <- vapply(seq_len(nrow(tip_df)), function(k) .format_tree_tip_expr(tip_df$tip[k], tip_df$display_taxon[k]), character(1))
  max_x <- max(c(tip_df$x, 1e-4), na.rm = TRUE)
  tip_sz <- if (n_tips > 28L) 2.55 else 2.95

  p_phylo <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = h_segs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_segment(data = v_segs, ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend), color = "#334155", linewidth = 0.50) +
    ggplot2::geom_point(data = tip_df, ggplot2::aes(x = .data$x, y = .data$y, color = .data$display_taxon, shape = .data$display_taxon), size = 2.6, fill = NA, stroke = 0.95) +
    ggplot2::geom_text(data = tip_df, ggplot2::aes(x = .data$x + 0.025 * max_x, y = .data$y, label = .data$expr_lbl), parse = TRUE, hjust = 0, size = tip_sz, color = "#0f172a") +
    ggplot2::scale_color_manual(values = pal_vec) + ggplot2::scale_shape_manual(values = sh_vec) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.58))) +
    ggplot2::scale_y_continuous(limits = c(-0.2, n_tips + 0.6), expand = c(0.02, 0.02)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = "B. Maximum-Likelihood Phylogeny (Bootstrap Support & Scale Bar)",
                  subtitle = "Filled black nodes \u2265 95% BS | Slate nodes 70 to 94% BS (B = 200)", x = NULL, y = NULL) +
    theme_packera_pub(base_size = 10.8) + ggplot2::theme(legend.position = "none")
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
  t_levels <- sort(unique(tile_df$taxon))
  t_pal <- c(get_combinatorial_palette_r(setdiff(t_levels, c("Unlinked", "Open-Set Novel Lineage"))), "Open-Set Novel Lineage" = "#7C3AED", "Unlinked" = "#E2E8F0")
  fin_conc <- concordance_df[is.finite(concordance_df$mantel_r), , drop = FALSE]
  mantel_sub <- if (nrow(fin_conc) > 0L) paste(vapply(seq_len(nrow(fin_conc)), function(i) sprintf("%s: r = %.2f (%s)", gsub("_", " ", fin_conc$comparison[i]), fin_conc$mantel_r[i], format_pub_pvalue_r(fin_conc$mantel_p[i])), character(1)), collapse = " | ") else "Strict upstream independence preserved"
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()

  ggplot2::ggplot(tile_df, ggplot2::aes(x = .data$stream, y = .data$sample, fill = .data$taxon)) +
    ggplot2::geom_tile(color = "#ffffff", linewidth = 0.45) +
    ggplot2::scale_fill_manual(values = t_pal, labels = lab_fn, name = "Stream Call") +
    ggplot2::labs(title = "D. Voucher Cross-Modal Agreement (Post-Hoc)", subtitle = mantel_sub, x = "Independent Modality", y = "Linked Sample") +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1), axis.text.y = ggplot2::element_text(size = 8.4))
}

format_step06_tier1_annotation <- function(focal_taxon = "", intraspecific_mode = FALSE, n_focal = 0L, n_total = 0L) {
  ft <- trimws(as.character(focal_taxon))
  if (nzchar(ft) && isTRUE(intraspecific_mode)) {
    list(title = "Step 06 [Tier 1 - NextRAD]: Intraspecific Lineage Structure", subtitle = sprintf("Focal taxon: %s (n_focal = %d / n_total = %d; polarizing sister excluded from ordination)", ft, as.integer(n_focal), as.integer(n_total)))
  } else if (nzchar(ft)) {
    list(title = "Step 06 [Tier 1 - NextRAD]: Complex Dosage Phylogenomics", subtitle = sprintf("Focal complex: %s (n_focal = %d / n_total = %d; strict upstream independence)", ft, as.integer(n_focal), as.integer(n_total)))
  } else {
    list(title = "Step 06: Independent Nuclear & Polyploid-Dosage Phylogenomics", subtitle = sprintf("QC-passing genomic cohort (n = %d; strict upstream independence preserved)", as.integer(n_total)))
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
  pal_vec <- get_combinatorial_palette_r(tx_levels); sh_vec <- get_combinatorial_hollow_shapes_r(tx_levels)
  lab_fn <- if (exists("icn_discrete_labeller", mode = "function")) icn_discrete_labeller(abbreviate_genus = TRUE) else ggplot2::waiver()

  rep_segs <- plot_df %>%
    dplyr::filter(!is.na(.data$replicate_pair_id), nzchar(.data$replicate_pair_id)) %>%
    dplyr::group_by(.data$replicate_pair_id) %>% dplyr::filter(dplyr::n() == 2L) %>%
    dplyr::summarise(x = .data$PCo1[1L], y = .data$PCo2[1L], xend = .data$PCo1[2L], yend = .data$PCo2[2L], .groups = "drop")
  pair_key <- ifelse(!is.na(plot_df$replicate_pair_id) & nzchar(plot_df$replicate_pair_id), plot_df$replicate_pair_id, plot_df$genetic_sample_id)
  plot_df$rep_label <- ifelse(!duplicated(pair_key), plot_df$genetic_sample_id, "")

  type_df <- if ("type_status" %in% names(plot_df)) {
    ts_low <- tolower(trimws(as.character(plot_df$type_status)))
    plot_df[!is.na(ts_low) & nzchar(ts_low) & !(ts_low %in% c("none", "na", "null", "false", "0", "not_a_type")), , drop = FALSE]
  } else plot_df[0L, , drop = FALSE]

  p_a <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2)) +
    ggplot2::geom_segment(data = rep_segs, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend), linetype = "dashed", color = "#64748b", linewidth = 0.50, inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(color = .data$display_taxon, shape = .data$display_taxon), size = 3.2, fill = NA, stroke = 1.1) +
    ggplot2::scale_color_manual(values = pal_vec, labels = lab_fn, name = "Taxon", breaks = sort(unique(plot_df$display_taxon))) +
    ggplot2::scale_shape_manual(values = sh_vec, labels = lab_fn, name = "Taxon", breaks = sort(unique(plot_df$display_taxon))) +
    ggplot2::labs(title = "A. Polyploid-Dosage Genomic PCoA (M/P Pairs Dashed)", x = sprintf("PCo1 (%0.1f%%)", pco_eig_pct[1L]), y = sprintf("PCo2 (%0.1f%%)", pco_eig_pct[min(2L, length(pco_eig_pct))])) +
    theme_packera_pub(base_size = 10.8) + ggplot2::theme(legend.position = "right")

  if (nrow(type_df) > 0L) {
    p_a <- p_a +
      ggplot2::geom_point(data = type_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2), shape = 23L, size = 5.5, stroke = 1.2, color = "#0f172a", fill = NA, inherit.aes = FALSE, show.legend = FALSE) +
      ggplot2::geom_point(data = type_df, ggplot2::aes(x = .data$PCo1, y = .data$PCo2, color = .data$display_taxon), shape = 5L, size = 3.9, stroke = 1.1, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
  }
  rep_df <- plot_df[nzchar(plot_df$rep_label), , drop = FALSE]
  if (nrow(rep_df) > 0L && requireNamespace("ggrepel", quietly = TRUE)) {
    p_a <- p_a + ggrepel::geom_text_repel(data = rep_df, ggplot2::aes(label = .data$rep_label, color = .data$display_taxon), size = 2.85, box.padding = 0.36, point.padding = 0.24, min.segment.length = 0.15, force = 4.0, max.overlaps = if (nrow(rep_df) > 25L) 18L else Inf, seed = 42, show.legend = FALSE)
  }
  if (exists("apply_high_richness_legend_gg", mode = "function")) p_a <- apply_high_richness_legend_gg(p_a, length(unique(plot_df$display_taxon)))
  p_b <- .build_phylo_panel_gg(tr, plot_df, pal_vec, sh_vec)

  # Panel C: Unsupervised Ancestral Clusters K1..Kk with Taxon Group Dividers
  k_anc <- ncol(q_mat)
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
  div_x <- utils::head(cumsum(grp_rle$lengths), -1L) + 0.5
  dense_x <- nrow(plot_df) > 40L
  p_c <- ggplot2::ggplot(q_df_long, ggplot2::aes(x = .data$genetic_sample_id, y = .data$q_prop, fill = .data$ancestry_cluster)) +
    ggplot2::geom_col(color = "#ffffff", linewidth = 0.18, width = 0.92, na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = k_pal, name = sprintf("sNMF (K = %d)", k_anc)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.0, 0.03))) +
    ggplot2::labs(title = sprintf("C. Unsupervised Genomic Ancestry Proportions (sNMF, K = %d)", k_anc),
                  subtitle = "Samples grouped by curated taxon (vertical dividers mark species boundaries)",
                  x = "QC-Passing Samples (Grouped by Taxon)", y = "Ancestry Proportion (q)") +
    theme_packera_pub(base_size = 10.6) +
    ggplot2::theme(axis.text.x = if (dense_x) ggplot2::element_blank() else ggplot2::element_text(angle = 55, hjust = 1, size = 8.2),
                   axis.ticks.x = if (dense_x) ggplot2::element_blank() else ggplot2::element_line(), legend.position = "right")
  if (length(div_x) > 0L) p_c <- p_c + ggplot2::geom_vline(xintercept = div_x, color = "#0F172A", linewidth = 0.55)
  p_d <- .build_concordance_panel_gg(plot_df, concordance_df, db_path, run_id)

  ft_6a <- trimws(as.character(focal_taxon))
  n_foc <- if (nzchar(ft_6a)) sum(plot_df$display_taxon == ft_6a, na.rm = TRUE) else 0L
  ann_t1 <- format_step06_tier1_annotation(focal_taxon = ft_6a, intraspecific_mode = intraspecific_mode, n_focal = n_foc, n_total = nrow(plot_df))
  t6a_expr <- if (nzchar(ft_6a) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr("Step 06 [Tier 1 - NextRAD]: ", ft_6a, if (isTRUE(intraspecific_mode)) " Intraspecific Lineage Structure" else " Complex Dosage Phylogenomics", bold_all = TRUE)
  } else ann_t1$title
  combo <- (p_a | p_b) / (p_c | p_d) +
    patchwork::plot_annotation(title = t6a_expr, subtitle = ann_t1$subtitle,
                               theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.4, color = "#475569")))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  save_packera_png_300(combo, out_png, width = 15.2, height = 11.4, dpi = 300L)
  invisible(out_png)
}

render_fig06b_reticulation_gdi_png <- function(out_png, tri_df, fbranch_df, gdi_df, feems_edges_df, mmrr_summary_df, organellar_placement_df = NULL, focal_taxon = "", intraspecific_mode = FALSE, coanc_df = NULL) {
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else (identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""), "1") || identical(Sys.getenv("PACKERA_SKIP_FIGURES", unset = ""), "1"))) return(invisible(""))
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))

  tri_bound <- data.frame(h = c(0.0, 0.5, 1.0, 0.0), q12 = c(0.0, 1.0, 0.0, 0.0))
  tri_ok <- tri_df[is.finite(tri_df$hybrid_index_h) & is.finite(tri_df$interspecific_ancestry_q12), , drop = FALSE]
  use_coanc <- isTRUE(intraspecific_mode) && !is.null(coanc_df) && is.data.frame(coanc_df) && nrow(coanc_df) >= 2L && ncol(coanc_df) >= 4L
  if (use_coanc) {
    id_c <- as.character(coanc_df$genetic_sample_id); mat_c <- as.matrix(coanc_df[, -(1:2), drop = FALSE])
    c_long <- expand.grid(s1 = id_c, s2 = colnames(mat_c), stringsAsFactors = FALSE); c_long$val <- as.numeric(mat_c)
    p_tri <- ggplot2::ggplot(c_long, ggplot2::aes(x = .data$s2, y = .data$s1, fill = .data$val)) +
      ggplot2::geom_tile(color = "#FFFFFF", linewidth = 0.25) +
      ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#0072B2", name = "Co-ancestry") +
      ggplot2::labs(title = "A. Intraspecific Deme Co-ancestry Matrix (RADpainter)", x = "Donor Sample", y = "Recipient Sample") +
      theme_packera_pub(base_size = 10.6) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 8.0), axis.text.y = ggplot2::element_text(size = 8.0))
  } else {
    p_tri <- ggplot2::ggplot() +
      ggplot2::geom_path(data = tri_bound, ggplot2::aes(x = .data$h, y = .data$q12), linetype = "dashed", color = "#4B5563", linewidth = 0.75) +
      ggplot2::labs(title = "A. Interspecific Ancestry Triangle (h vs. Q12)", x = "Hybrid Index (h)", y = "Interspecific Ancestry (Q12)") +
      ggplot2::coord_cartesian(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.05)) +
      theme_packera_pub(base_size = 10.8) + ggplot2::theme(legend.title = ggplot2::element_blank())
    if (nrow(tri_ok) > 0L) {
      tri_ok$cls_clean <- gsub("_", " ", as.character(tri_ok$hybrid_generation_class))
      cls_lev <- sort(unique(tri_ok$cls_clean))
      p_tri <- p_tri +
        ggplot2::geom_point(data = tri_ok, ggplot2::aes(x = .data$hybrid_index_h, y = .data$interspecific_ancestry_q12, color = .data$cls_clean, shape = .data$cls_clean), size = 3.1, stroke = 1.15, fill = NA) +
        ggplot2::scale_color_manual(values = get_combinatorial_palette_r(cls_lev)) + ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(cls_lev))
    }
  }

  gdi_lab <- function(vals) {
    vc <- gsub("^(Packera_sp_nov_|Packera[[:space:]]+sp\\.[[:space:]]*nov\\._)", "P. sp. nov. (", as.character(vals))
    vc <- ifelse(grepl("^P\\. sp\\. nov\\. \\(", vc), paste0(vc, ")"), abbreviate_icn_taxon(vc, abbreviate_genus = TRUE))
    as.expression(lapply(vc, function(s) format_icn_title_expr("", s, "", bold_all = FALSE)))
  }
  pol_vals <- if (!is.null(fbranch_df) && "polarization_source" %in% names(fbranch_df)) { v <- gsub("_", " ", as.character(fbranch_df$polarization_source)); unique(v[!is.na(v) & nzchar(v)]) } else character(0)
  fb_sub <- if (length(pol_vals) > 0L) sprintf("Polarization: %s (* = Z \u2265 3 or P < 0.01)", pol_vals[1L]) else "Dsuite excess allele sharing (* = Z \u2265 3 or P < 0.01)"
  p_fb <- if (!is.null(fbranch_df) && nrow(fbranch_df) > 0L) {
    fb_d <- fbranch_df
    zv <- if ("z_score" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$z_score)) else if ("Z_score" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$Z_score)) else rep(NA_real_, nrow(fb_d))
    pv <- if ("p_value" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$p_value)) else if ("f_branch_p" %in% names(fb_d)) suppressWarnings(as.numeric(fb_d$f_branch_p)) else rep(NA_real_, nrow(fb_d))
    is_sig_fb <- (is.finite(zv) & zv >= 3.0) | (is.finite(pv) & pv < 0.01)
    fb_d$sig_lbl <- ifelse(is_sig_fb, "*", "")
    ggplot2::ggplot(fb_d, ggplot2::aes(x = .data$donor_taxon, y = .data$recipient_taxon, fill = .data$f_branch_fb)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.35) +
      ggplot2::geom_text(ggplot2::aes(label = .data$sig_lbl), size = 4.2, fontface = "bold", color = ifelse(fb_d$f_branch_fb > 0.45, "white", "#111827")) +
      ggplot2::scale_fill_gradient(low = "#F8FAFC", high = "#B91C1C", limits = c(0, 1), name = expression(italic(f)[b])) +
      ggplot2::scale_x_discrete(labels = gdi_lab) + ggplot2::scale_y_discrete(labels = gdi_lab) +
      ggplot2::labs(title = "B. Tree-Guided Introgression (Dsuite f-branch)", subtitle = fb_sub, x = "Candidate Donor (P3)", y = "Recipient Branch") +
      theme_packera_pub(base_size = 10.6) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 8.6), axis.text.y = ggplot2::element_text(size = 8.6))
  } else empty_packera_panel_gg("B. Tree-Guided Introgression (f-branch)", "Fewer than 4 lineages for f-branch ABBA/BABA", void_theme = TRUE, text_size = 3.6, text_color = "#111827")
  p_gdi <- if (!is.null(gdi_df) && nrow(gdi_df) > 0L && any(is.finite(gdi_df$coalescent_gdi))) {
    gd <- gdi_df[is.finite(gdi_df$coalescent_gdi), , drop = FALSE]
    gd$taxon <- factor(gd$taxon, levels = gd$taxon[order(gd$coalescent_gdi)])
    gd$cls_clean <- gsub("_", " ", as.character(gd$gdi_classification))
    cls_gdi <- sort(unique(gd$cls_clean))
    bf_v <- if ("bf_method" %in% names(gd)) gsub("_", " ", unique(stats::na.omit(trimws(as.character(gd$bf_method))))) else character(0)
    bf_v <- bf_v[nzchar(bf_v)]
    gdi_sub <- if (length(bf_v) > 0L) sprintf("Conspecific < 0.20 | Ambiguous 0.20 to 0.70 | Distinct > 0.70 (%s)", bf_v[1L]) else "Conspecific < 0.20 | Ambiguous 0.20 to 0.70 | Distinct Lineage > 0.70"
    ggplot2::ggplot(gd, ggplot2::aes(x = .data$coalescent_gdi, y = .data$taxon, color = .data$cls_clean, shape = .data$cls_clean)) +
      ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.36) +
      ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#F1F5F9", alpha = 0.45) +
      ggplot2::annotate("rect", xmin = 0.70, xmax = 1.02, ymin = -Inf, ymax = Inf, fill = "#DCFCE7", alpha = 0.36) +
      ggplot2::geom_vline(xintercept = 0.20, linetype = "dashed", color = "#DC2626", linewidth = 0.65) +
      ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#059669", linewidth = 0.65) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$gdi_ci_low, xend = .data$gdi_ci_high, y = .data$taxon, yend = .data$taxon), linewidth = 0.85) +
      ggplot2::geom_point(size = 3.2, stroke = 1.15, fill = NA) +
      ggplot2::scale_color_manual(values = get_combinatorial_palette_r(cls_gdi), name = "MSC Gate") +
      ggplot2::scale_shape_manual(values = get_combinatorial_hollow_shapes_r(cls_gdi), name = "MSC Gate") +
      ggplot2::scale_y_discrete(labels = gdi_lab) + ggplot2::scale_x_continuous(limits = c(0, 1.02), expand = c(0.01, 0.01)) +
      ggplot2::labs(title = "C. Invariant-Site Coalescent Delimitation (gdi)", subtitle = gdi_sub, x = "Genealogical Divergence Index (gdi \u00b1 95% CI)", y = NULL) +
      theme_packera_pub(base_size = 10.6) + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9.2))
  } else empty_packera_panel_gg("C. Coalescent Delimitation (gdi)", "Coalescent gdi metrics unavailable", void_theme = TRUE, text_size = 3.6, text_color = "#111827")

  mm_sub <- if (!is.null(mmrr_summary_df) && nrow(mmrr_summary_df) > 0L && is.finite(mmrr_summary_df$mmrr_beta_ibd[1L])) {
    if (is.finite(mmrr_summary_df$mmrr_beta_ibe[1L])) {
      sprintf("MLPE/MSR: \u03b2_IBD = %.2f (%s), \u03b2_IBE = %.2f (%s)", mmrr_summary_df$mmrr_beta_ibd[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibd[1L]), mmrr_summary_df$mmrr_beta_ibe[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibe[1L]))
    } else sprintf("MLPE (IBD-only): \u03b2_IBD = %.2f (%s)", mmrr_summary_df$mmrr_beta_ibd[1L], format_pub_pvalue_r(mmrr_summary_df$mmrr_p_ibd[1L]))
  } else "Insufficient georeferenced samples for MLPE / MSR"
  fe_use <- feems_edges_df
  if (!is.null(fe_use) && nrow(fe_use) > 0L && exists("filter_map_occurrences_r", mode = "function")) {
    fe_a <- filter_map_occurrences_r(fe_use, lon_col = "lon_a", lat_col = "lat_a")$clean_df
    fe_use <- if (nrow(fe_a) > 0L) filter_map_occurrences_r(fe_a, lon_col = "lon_b", lat_col = "lat_b")$clean_df else fe_a
  }
  mig_col <- if (!is.null(fe_use) && "laplacian_ibd_resid_migration" %in% names(fe_use)) "laplacian_ibd_resid_migration" else ""
  p_feems <- if (!is.null(fe_use) && nrow(fe_use) > 0L && nzchar(mig_col)) {
    pts <- unique(rbind(data.frame(lon = fe_use$lon_a, lat = fe_use$lat_a), data.frame(lon = fe_use$lon_b, lat = fe_use$lat_b)))
    fe_use$mig_plot_val <- suppressWarnings(as.numeric(fe_use[[mig_col]]))
    feems_plot <- NULL
    if (exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
      map_ctx <- build_na_projected_basemap_gg(pts$lon, pts$lat, target_crs = 5070L)
      pts_p <- project_lonlat_points_r(pts, map_ctx, lon_col = "lon", lat_col = "lat")
      ea_p <- project_lonlat_points_r(fe_use, map_ctx, lon_col = "lon_a", lat_col = "lat_a")
      eb_p <- project_lonlat_points_r(fe_use, map_ctx, lon_col = "lon_b", lat_col = "lat_b")
      if (nrow(ea_p) == nrow(fe_use) && nrow(eb_p) == nrow(fe_use)) {
        seg_p <- data.frame(x = ea_p$map_x, y = ea_p$map_y, xend = eb_p$map_x, yend = eb_p$map_y, mig_plot_val = fe_use$mig_plot_val)
        feems_plot <- map_ctx$plot +
          ggplot2::geom_segment(data = seg_p, ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend, color = .data$mig_plot_val), linewidth = 1.1, inherit.aes = FALSE) +
          ggplot2::geom_point(data = pts_p, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 1L, size = 3.0, stroke = 1.15, fill = NA, color = "#111827", inherit.aes = FALSE) +
          ggplot2::scale_color_gradient2(low = "#B91C1C", mid = "#E5E7EB", high = "#1D4ED8", midpoint = 0.0, name = "IBD Resid.") +
          ggplot2::labs(title = "D. Laplacian IBD-Residual Migration & MLPE/MSR", subtitle = mm_sub) +
          theme_packera_pub(base_size = 10.6) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA))
      }
    }
    if (is.null(feems_plot)) {
      feems_plot <- ggplot2::ggplot() +
        ggplot2::geom_segment(data = fe_use, ggplot2::aes(x = .data$lon_a, y = .data$lat_a, xend = .data$lon_b, yend = .data$lat_b, color = .data$mig_plot_val), linewidth = 1.1) +
        ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$lon, y = .data$lat), shape = 1L, size = 2.8, stroke = 1.1, fill = NA, color = "#111827") +
        ggplot2::scale_color_gradient2(low = "#B91C1C", mid = "#E5E7EB", high = "#1D4ED8", midpoint = 0.0, name = "IBD Resid.") +
        ggplot2::labs(title = "D. Laplacian IBD-Residual Migration & MLPE/MSR", subtitle = mm_sub, x = "Longitude (\u00b0E)", y = "Latitude (\u00b0N)") + theme_packera_pub(base_size = 10.6)
    }
    feems_plot
  } else empty_packera_panel_gg("D. Landscape Genomics (MLPE / MSR)", mm_sub, void_theme = TRUE, text_size = 3.6, text_color = "#111827")

  ann_sub <- if (!is.null(organellar_placement_df) && nrow(organellar_placement_df) > 0L && ("locus" %in% names(organellar_placement_df))) {
    ltab <- table(as.character(organellar_placement_df$locus))
    sprintf("GenBank/BOLD 11-mer locus placement: n = %d (%s)", nrow(organellar_placement_df), paste(sprintf("%s = %d", names(ltab), as.integer(ltab)), collapse = ", "))
  } else NULL
  ft_6b <- trimws(as.character(focal_taxon))
  t6b_expr <- if (nzchar(ft_6b) && exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Step 06 [Tier 1 - NextRAD]: ", ft_6b, " Reticulation, gdi & Landscape Migration", bold_all = TRUE)
    else if (nzchar(ft_6b)) paste0(format_step06_tier1_annotation(focal_taxon = ft_6b, intraspecific_mode = intraspecific_mode, n_total = nrow(tri_df))$title, " (Reticulation & gdi)")
    else "Step 06: Reticulation Dynamics, Coalescent gdi & Landscape Migration"
  combo <- (p_tri | p_fb) / (p_gdi | p_feems) +
    patchwork::plot_annotation(title = t6b_expr, subtitle = ann_sub, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4), plot.subtitle = ggplot2::element_text(size = 10.2, color = "#475569")))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  save_packera_png_300(combo, out_png, width = 15.2, height = 10.8, dpi = 300L)
  invisible(out_png)
}
assign(".__PLANTMATICS_STEP06_FIGS_LOADED__", TRUE, envir = .s06f_env)
}
