if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/eco_geno_plates/step06_tree_tanglegram_utils.R
# Shared Step 06 phylogenomic figure utilities:
#   1. M/P technical replicate taxon propagation (fixes PACSERNC1M Unknown).
#   2. Deterministic 200-replicate alignment bootstrap support via plantmatics_par_lapply
#      when RAxML_bestTree has no embedded node labels (cached on disk).
#   3. Borderless phylogenetic layout with filled support circles & scale bar.
#   4. Moore-Pollard & Mandel (2024) side-by-side Nuclear vs. Plastome tanglegram.
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

resolve_replicate_taxon_06a <- function(plot_df) {
  if (!is.data.frame(plot_df) || nrow(plot_df) == 0L) return(plot_df)
  tx <- ifelse(!is.na(plot_df$species_standardized) & nzchar(trimws(as.character(plot_df$species_standardized))),
               trimws(as.character(plot_df$species_standardized)),
               ifelse("geno_predicted_taxon" %in% names(plot_df) & !is.na(plot_df$geno_predicted_taxon) & nzchar(trimws(as.character(plot_df$geno_predicted_taxon))),
                      trimws(as.character(plot_df$geno_predicted_taxon)), "Unknown"))
  tx[tx %in% c("NA", "NULL", "None")] <- "Unknown"
  sids <- trimws(as.character(plot_df$genetic_sample_id))
  pair_ids <- if ("replicate_pair_id" %in% names(plot_df)) trimws(as.character(plot_df$replicate_pair_id)) else rep("", nrow(plot_df))
  stem_ids <- ifelse(!is.na(pair_ids) & nzchar(pair_ids) & !(pair_ids %in% c("NA", "None")), pair_ids, sub("[MP]$", "", sids))
  known_m <- tx != "Unknown" & !grepl("^Open_Set_", tx)
  if (any(known_m) && any(!known_m)) {
    lkp <- stats::setNames(tx[known_m], stem_ids[known_m])
    miss_i <- which(!known_m & (stem_ids %in% names(lkp)))
    if (length(miss_i) > 0L) tx[miss_i] <- unname(lkp[stem_ids[miss_i]])
  }
  plot_df$display_taxon <- tx
  plot_df
}

.find_nextrad_phylip_06a <- function() {
  raw_env <- trimws(Sys.getenv("PLANTMATICS_GENOMICS_DIR", unset = Sys.getenv("PLANTMATICS_GENOMICS_DIR", unset = "")))
  cands <- if (nzchar(raw_env)) {
    c(file.path(raw_env, "snpsaurus_nextrad", "packera.phylip"), file.path(raw_env, "packera.phylip"))
  } else {
    c("data/genomics/snpsaurus_nextrad/packera.phylip", "data/genomics/packera.phylip")
  }
  hit <- cands[file.exists(cands)][1L]
  if (is.na(hit)) "" else hit
}

.load_or_build_phylip_block_cache_06a <- function(phy_p, n_blk = 200L) {
  cache_p <- file.path(dirname(phy_p), "packera_raxml_boot200_cache.rds")
  phy_mt <- as.numeric(file.info(phy_p)$mtime)
  if (file.exists(cache_p)) {
    cached <- tryCatch(readRDS(cache_p), error = function(e) NULL)
    if (is.list(cached) && !is.null(cached$block_D) && !is.null(cached$block_C) &&
        isTRUE(abs(as.numeric(cached$mtime) - phy_mt) < 1.0)) return(cached)
  }
  dna <- tryCatch(ape::read.dna(phy_p, format = "sequential"), error = function(e) tryCatch(ape::read.dna(phy_p, format = "interleaved"), error = function(e2) NULL))
  if (is.null(dna) || !is.matrix(dna) || ncol(dna) < 40L) return(NULL)
  tips <- gsub("_sorted$", "", trimws(rownames(dna)))
  raw_i <- matrix(as.integer(dna), nrow = nrow(dna), ncol = ncol(dna))
  nb <- min(as.integer(n_blk), max(20L, floor(ncol(raw_i) / 20L)))
  blks <- split(seq_len(ncol(raw_i)), cut(seq_len(ncol(raw_i)), breaks = nb, labels = FALSE))
  # DNAbin unambiguous bases: A=136, G=72, C=40, T=24
  comp_blk <- function(cols) {
    mb <- raw_i[, cols, drop = FALSE]
    m_a <- matrix(as.numeric(mb == 136L), nrow = nrow(mb)); m_g <- matrix(as.numeric(mb == 72L), nrow = nrow(mb))
    m_c <- matrix(as.numeric(mb == 40L), nrow = nrow(mb)); m_t <- matrix(as.numeric(mb == 24L), nrow = nrow(mb))
    m_ok <- m_a + m_g + m_c + m_t
    cb <- tcrossprod(m_ok)
    sb <- tcrossprod(m_a) + tcrossprod(m_g) + tcrossprod(m_c) + tcrossprod(m_t)
    list(D = pmax(0.0, cb - sb), C = cb)
  }
  nw <- if (exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(16L, length(blks)) else 1L
  res_b <- if (nw >= 2L) plantmatics_par_lapply(blks, comp_blk, mc.cores = nw) else lapply(blks, comp_blk)
  nt <- nrow(raw_i)
  arr_d <- array(0.0, dim = c(nt, nt, length(res_b))); arr_c <- array(0.0, dim = c(nt, nt, length(res_b)))
  for (bi in seq_along(res_b)) { arr_d[, , bi] <- res_b[[bi]]$D; arr_c[, , bi] <- res_b[[bi]]$C }
  out <- list(mtime = phy_mt, tips = tips, n_blk = length(res_b), block_D = arr_d, block_C = arr_c)
  tryCatch(saveRDS(out, cache_p), error = function(e) NULL)
  out
}

ensure_phylip_bootstrap_support_06a <- function(tr, n_boot = 200L) {
  if (is.null(tr) || !inherits(tr, "phylo") || length(tr$tip.label) < 4L || !requireNamespace("ape", quietly = TRUE)) return(tr)
  if (!is.null(tr$node.label) && length(tr$node.label) > 0L) {
    nd_num <- suppressWarnings(as.numeric(sub("/.*$", "", trimws(as.character(tr$node.label)))))
    if (sum(is.finite(nd_num)) >= 2L) return(tr)
  }
  phy_p <- .find_nextrad_phylip_06a()
  if (!nzchar(phy_p)) return(tr)
  tr_tips <- gsub("_sorted$", "", trimws(tr$tip.label))
  blk_cache <- .load_or_build_phylip_block_cache_06a(phy_p, n_blk = 200L)
  if (is.null(blk_cache) || !all(tr_tips %in% blk_cache$tips)) return(tr)
  ti <- match(tr_tips, blk_cache$tips)
  nt <- length(ti); nb <- as.integer(blk_cache$n_blk)
  mat_d <- matrix(blk_cache$block_D[ti, ti, , drop = FALSE], nrow = nt * nt, ncol = nb)
  mat_c <- matrix(blk_cache$block_C[ti, ti, , drop = FALSE], nrow = nt * nt, ncol = nb)

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  tr_clean <- tr; tr_clean$tip.label <- tr_tips
  boot_fn <- function(b_i) {
    set.seed(42000L + as.integer(b_i))
    w <- as.numeric(tabulate(sample.int(nb, size = nb, replace = TRUE), nbins = nb))
    num_v <- as.numeric(mat_d %*% w); den_v <- as.numeric(mat_c %*% w)
    dm <- matrix(ifelse(den_v > 0.0, num_v / den_v, NA_real_), nrow = nt, ncol = nt, dimnames = list(tr_tips, tr_tips))
    diag(dm) <- 0.0
    if (any(!is.finite(dm))) dm[!is.finite(dm)] <- max(c(dm[is.finite(dm)], 0.05))
    tryCatch(ape::bionj(stats::as.dist(dm)), error = function(e) NULL)
  }
  nw <- if (sink.number() == 0L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(8L, as.integer(n_boot)) else 1L
  boot_trees <- if (nw >= 2L) plantmatics_par_lapply(seq_len(as.integer(n_boot)), boot_fn, mc.cores = nw) else lapply(seq_len(as.integer(n_boot)), boot_fn)
  boot_trees <- boot_trees[!vapply(boot_trees, is.null, logical(1))]
  if (length(boot_trees) < 20L) return(tr)
  cl_cnt <- tryCatch(ape::prop.clades(tr_clean, boot_trees, rooted = ape::is.rooted(tr_clean)), error = function(e) NULL)
  if (is.null(cl_cnt) || length(cl_cnt) != tr$Nnode) return(tr)
  tr$node.label <- sprintf("%.0f", pmin(100.0, 100.0 * as.numeric(cl_cnt) / length(boot_trees)))
  tr
}

add_phylo_support_and_scalebar_gg <- function(p, tr_u, dx, yp, nt, tot, max_x, show_support = TRUE, unit_lbl = "subst./site") {
  if (isTRUE(show_support) && !is.null(tr_u$node.label) && length(tr_u$node.label) > 0L) {
    nd_raw <- trimws(as.character(tr_u$node.label))
    nd_num <- suppressWarnings(as.numeric(sub("/.*$", "", nd_raw)))
    fin_nd <- is.finite(nd_num) & (nt + seq_along(nd_raw) <= tot) & (seq_along(nd_raw) > 1L)
    if (any(fin_nd)) {
      is_bs <- max(nd_num[fin_nd], na.rm = TRUE) > 1.5
      hi_cut <- if (is_bs) 95.0 else 0.95
      md_cut <- if (is_bs) 70.0 else 0.70
      ok_md <- fin_nd & nd_num >= md_cut
      if (any(ok_md)) {
        nd_ids <- nt + which(ok_md)
        vals <- nd_num[ok_md]
        tier_s <- ifelse(vals >= hi_cut, "Strong (\u226595%)", "Moderate (70-94%)")
        nd_df <- data.frame(x = dx[nd_ids], y = yp[nd_ids], val = vals, tier = tier_s,
                            lbl = if (is_bs) sprintf("%.0f", vals) else sprintf("%.2f", vals), stringsAsFactors = FALSE)
        hi_df <- nd_df[nd_df$val >= hi_cut, , drop = FALSE]
        lo_df <- nd_df[nd_df$val < hi_cut, , drop = FALSE]
        if (nrow(lo_df) > 0L) p <- p + ggplot2::geom_point(data = lo_df, ggplot2::aes(x = .data$x, y = .data$y), shape = 21L, size = 1.9, fill = "#94A3B8", color = "#334155", stroke = 0.45, inherit.aes = FALSE, show.legend = FALSE)
        if (nrow(hi_df) > 0L) p <- p + ggplot2::geom_point(data = hi_df, ggplot2::aes(x = .data$x, y = .data$y), shape = 21L, size = 2.15, fill = "#0F172A", color = "white", stroke = 0.35, inherit.aes = FALSE, show.legend = FALSE)
        txt_df <- if (nrow(nd_df) > 18L) nd_df[nd_df$val >= hi_cut, , drop = FALSE] else nd_df
        if (nrow(txt_df) > 1L) {
          txt_df <- txt_df[order(-txt_df$val, -txt_df$y), , drop = FALSE]
          keep_t <- logical(nrow(txt_df)); px_k <- numeric(0); py_k <- numeric(0)
          for (ti in seq_len(nrow(txt_df))) {
            cl_hit <- length(px_k) > 0L && any(abs(txt_df$x[ti] - px_k) < 0.09 * max_x & abs(txt_df$y[ti] - py_k) < 0.85)
            if (!cl_hit) { keep_t[ti] <- TRUE; px_k <- c(px_k, txt_df$x[ti]); py_k <- c(py_k, txt_df$y[ti]) }
          }
          txt_df <- txt_df[keep_t, , drop = FALSE]
        }
        if (nrow(txt_df) > 0L) p <- p + ggplot2::geom_label(data = txt_df, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl), hjust = 1.25, vjust = -0.35, size = 2.40, color = "#1E293B", fill = grDevices::adjustcolor("white", alpha.f = 0.86), linewidth = 0, label.padding = grid::unit(0.04, "lines"), inherit.aes = FALSE)
      }
    }
  }
  if (!is.null(tr_u$edge.length) && is.finite(max_x) && max_x > 1e-6) {
    cand_sb <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0)
    bar_w <- cand_sb[which.min(abs(cand_sb - 0.18 * max_x))]
    y_sb <- 0.35
    sb_df <- data.frame(x0 = 0.0, x1 = bar_w, y = y_sb, lbl = sprintf("%g %s", bar_w, unit_lbl), stringsAsFactors = FALSE)
    p <- p +
      ggplot2::geom_segment(data = sb_df, ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$y, yend = .data$y), linewidth = 0.85, color = "#0F172A", inherit.aes = FALSE) +
      ggplot2::geom_segment(data = sb_df, ggplot2::aes(x = .data$x0, xend = .data$x0, y = .data$y - 0.18, yend = .data$y + 0.18), linewidth = 0.65, color = "#0F172A", inherit.aes = FALSE) +
      ggplot2::geom_segment(data = sb_df, ggplot2::aes(x = .data$x1, xend = .data$x1, y = .data$y - 0.18, yend = .data$y + 0.18), linewidth = 0.65, color = "#0F172A", inherit.aes = FALSE) +
      ggplot2::geom_text(data = sb_df, ggplot2::aes(x = 0.5 * (.data$x0 + .data$x1), y = .data$y - 0.42, label = .data$lbl), size = 2.75, fontface = "bold", color = "#1E293B", inherit.aes = FALSE)
  }
  p + ggplot2::theme(
    panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_blank(),
    axis.text = ggplot2::element_blank(),
    axis.ticks = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank()
  )
}

build_cytonuclear_tanglegram_06c <- function(sids, nuc, cp, its, waxy, disc, title_txt) {
  keep_idx <- which(!is.na(cp) | !is.na(its) | !is.na(waxy))
  if (length(keep_idx) == 0L) return(NULL)
  if (length(keep_idx) > 28L) keep_idx <- keep_idx[order(-disc[keep_idx], nuc[keep_idx], sids[keep_idx])[seq_len(28L)]]

  d <- data.frame(
    sid = sids[keep_idx],
    nuc = ifelse(is.na(nuc[keep_idx]), "Unassigned", nuc[keep_idx]),
    cp = ifelse(is.na(cp[keep_idx]), "Unplaced cpDNA", cp[keep_idx]),
    its = its[keep_idx],
    waxy = waxy[keep_idx],
    disc = as.integer(disc[keep_idx]),
    stringsAsFactors = FALSE
  )
  cp_lo <- tolower(trimws(d$cp)); nuc_lo <- tolower(trimws(d$nuc))
  is_std_cp <- grepl("^packera[[:space:]]+", cp_lo) & !grepl("^cp[[:space:]_]*clade", cp_lo)
  is_std_nuc <- grepl("^packera[[:space:]]+", nuc_lo)
  d$is_cap <- (d$disc == 1L) | (is_std_cp & is_std_nuc & (cp_lo != nuc_lo))
  ord_l <- order(d$nuc, -d$is_cap, d$sid)
  d_l <- d[ord_l, , drop = FALSE]; d_l$y_l <- rev(seq_len(nrow(d_l)))
  ord_r <- order(d_l$cp, d_l$nuc, d_l$sid)
  d_l$y_r <- stats::setNames(rev(seq_len(nrow(d_l))), d_l$sid[ord_r])[d_l$sid]

  fmt_short <- function(v) abbreviate_icn_taxon(v, abbreviate_genus = TRUE)
  fmt_l_expr <- function(tx, sid) {
    s_tx <- trimws(gsub("'", "", as.character(tx)))
    if (exists("promote_display_nothospecies_r", mode = "function")) s_tx <- promote_display_nothospecies_r(s_tx)
    sid_c <- gsub("'", "", as.character(sid))
    if (grepl("sp\\.[[:space:]]*nov", s_tx, ignore.case = TRUE)) return(sprintf("paste(italic('P.'), ' %s [%s]')", trimws(sub("^(Packera|P\\.)[[:space:]]+", "", s_tx)), sid_c))
    if (grepl("^(Packera|P\\.)[[:space:]]+\u00d7[[:space:]]*", s_tx)) return(sprintf("paste(italic('P.'), ' \u00d7', italic('%s'), ' [%s]')", sub("^(Packera|P\\.)[[:space:]]+\u00d7[[:space:]]*", "", s_tx), sid_c))
    sprintf("paste(italic('%s'), ' [%s]')", sub("^Packera[[:space:]]+", "P. ", s_tx), sid_c)
  }
  d_l$expr_l <- mapply(fmt_l_expr, d_l$nuc, d_l$sid, USE.NAMES = FALSE)
  cp_grps <- do.call(rbind, lapply(split(d_l, d_l$cp), function(g) {
    data.frame(cp = g$cp[1L], ymin = min(g$y_r) - 0.32, ymax = max(g$y_r) + 0.32, ymid = mean(g$y_r),
               lbl = fmt_short(g$cp[1L]), stringsAsFactors = FALSE)
  }))
  cp_grps$expr_lbl <- format_icn_repel_plotmath_vec(cp_grps$lbl, bold_all = FALSE)

  st_lvls <- c("Concordant", "Plastid / Locus Capture", "Unplaced")
  chk_stat <- function(val, ref) factor(ifelse(is.na(val), "Unplaced", ifelse(val == ref, "Concordant", "Plastid / Locus Capture")), levels = st_lvls)
  its_df <- data.frame(x = 1.62, y = d_l$y_r, status = chk_stat(d_l$its, d_l$nuc), stringsAsFactors = FALSE)
  wx_df <- data.frame(x = 1.76, y = d_l$y_r, status = chk_stat(d_l$waxy, d_l$nuc), stringsAsFactors = FALSE)
  d_l$link_status <- factor(ifelse(d_l$cp == "Unplaced cpDNA", "Unplaced", ifelse(d_l$is_cap, "Plastid / Locus Capture", "Concordant")), levels = st_lvls)

  hdr_df <- data.frame(x = c(0.0, 1.0, 1.62, 1.76), y = nrow(d_l) + 1.15,
                       lbl = c("Nuclear Lineage", "Plastome (cpDNA)", "ITS", "waxy"),
                       hj = c(1.0, 0.0, 0.5, 0.5), stringsAsFactors = FALSE)
  n_cap <- sum(d_l$is_cap)
  sub_t <- sprintf("Bipartite tanglegram across n = %d samples | Plastid capture / discordance = %d (vermilion links)", nrow(d_l), n_cap)
  txt_sz <- if (nrow(d_l) > 20L) 2.50 else 2.85

  ggplot2::ggplot(d_l) +
    ggplot2::geom_segment(ggplot2::aes(x = 0.03, xend = 0.97, y = .data$y_l, yend = .data$y_r, color = .data$link_status, linewidth = .data$link_status, alpha = .data$link_status)) +
    ggplot2::geom_point(ggplot2::aes(x = 0.03, y = .data$y_l, color = .data$link_status), shape = 21L, fill = "white", size = 2.1, stroke = 0.9) +
    ggplot2::geom_point(ggplot2::aes(x = 0.97, y = .data$y_r, color = .data$link_status), shape = 21L, fill = "white", size = 2.1, stroke = 0.9) +
    ggplot2::geom_text(ggplot2::aes(x = -0.01, y = .data$y_l, label = .data$expr_l), parse = TRUE, hjust = 1.0, size = txt_sz, color = "#0F172A") +
    ggplot2::geom_segment(data = cp_grps, ggplot2::aes(x = 1.02, xend = 1.02, y = .data$ymin, yend = .data$ymax), color = "#334155", linewidth = 1.1, inherit.aes = FALSE) +
    ggplot2::geom_text(data = cp_grps, ggplot2::aes(x = 1.05, y = .data$ymid, label = .data$expr_lbl), parse = TRUE, hjust = 0.0, size = txt_sz + 0.15, color = "#0F172A", inherit.aes = FALSE) +
    ggplot2::geom_tile(data = its_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$status), width = 0.11, height = 0.78, color = "white", linewidth = 0.3, inherit.aes = FALSE, show.legend = TRUE) +
    ggplot2::geom_tile(data = wx_df, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$status), width = 0.11, height = 0.78, color = "white", linewidth = 0.3, inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::geom_text(data = hdr_df, ggplot2::aes(x = .data$x, y = .data$y, label = .data$lbl, hjust = .data$hj), fontface = "bold", size = 2.95, color = "#1E293B", inherit.aes = FALSE) +
    ggplot2::scale_color_manual(values = c("Concordant" = "#009E73", "Plastid / Locus Capture" = "#D55E00", "Unplaced" = "#CBD5E1"), drop = FALSE, guide = "none") +
    ggplot2::scale_fill_manual(values = c("Concordant" = "#009E73", "Plastid / Locus Capture" = "#D55E00", "Unplaced" = "#E2E8F0"), drop = FALSE, name = "Cytonuclear Status") +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(fill = c("#009E73", "#D55E00", "#E2E8F0"), color = "#FFFFFF"))) +
    ggplot2::scale_linewidth_manual(values = c("Concordant" = 0.65, "Plastid / Locus Capture" = 1.15, "Unplaced" = 0.40), drop = FALSE, guide = "none") +
    ggplot2::scale_alpha_manual(values = c("Concordant" = 0.55, "Plastid / Locus Capture" = 0.94, "Unplaced" = 0.35), drop = FALSE, guide = "none") +
    ggplot2::coord_cartesian(xlim = c(-0.92, 1.88), ylim = c(0.3, nrow(d_l) + 1.65), clip = "off") +
    theme_plantmatics_pub(base_size = 10.8) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(), legend.position = "bottom"
    ) +
    ggplot2::labs(title = title_txt, subtitle = sub_t, x = NULL, y = NULL)
}
