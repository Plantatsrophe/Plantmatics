# ==============================================================================
# Module: scripts/analysis/step06_public_backbone.R
# Project: Plantmatics
# Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)
# Purpose: Public Packera nuclear species-tree backbone (MO, ASTRAL-Pro, wASTRAL),
#   PhyTop ILS/IH reticulation tables, and gated 11-mer organellar placement.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.src_step06_bb_dep <- function(fname) {
  cands <- c(file.path("scripts/analysis", fname), fname, file.path(dirname(as.character(c(
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
    unlist(lapply(sys.frames(), function(fr) fr$ofile))
  ))), fname))
  for (p in cands) if (!is.na(p) && nzchar(p) && file.exists(p)) { source(p); return(invisible(TRUE)) }
  invisible(FALSE)
}
if (!exists("screen_public_tree_rogue_tips", mode = "function") || !exists(".screen_public_backbone_trees_bundle", mode = "function") || !exists(".normalize_public_packera_taxon", mode = "function")) .src_step06_bb_dep("step06_rogue_sequence_qc.R")
if (!exists(".match_skimmed_organellar_11mers", mode = "function")) .src_step06_bb_dep("step06_organellar_containment.R")

.write_csv_safe <- function(df, path) {
  if (exists("write_packera_csv_atomic", mode = "function")) return(write_packera_csv_atomic(df, path, use_dt = FALSE, na = ""))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("readr", quietly = TRUE)) readr::write_csv(df, path) else utils::write.csv(df, path, row.names = FALSE)
}

.read_delim_safe <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  is_tsv <- grepl("\\.(tsv|txt)$", path, ignore.case = TRUE)
  tryCatch({
    if (requireNamespace("readr", quietly = TRUE)) {
      if (is_tsv) readr::read_tsv(path, show_col_types = FALSE) else readr::read_csv(path, show_col_types = FALSE)
    } else utils::read.delim(path, sep = if (is_tsv) "\t" else ",", stringsAsFactors = FALSE, check.names = FALSE)
  }, error = function(e) NULL)
}

.read_clean_public_tree <- function(tre_path) {
  if (!nzchar(tre_path) || !file.exists(tre_path) || !requireNamespace("ape", quietly = TRUE)) return(NULL)
  if (exists(".read_nexus_phylo_qc", mode = "function")) {
    nx_tr <- .read_nexus_phylo_qc(tre_path)
    if (!is.null(nx_tr)) return(nx_tr)
  }
  tr <- tryCatch(ape::read.tree(tre_path), error = function(e) NULL)
  if (is.null(tr) || inherits(tr, "multiPhylo") || length(tr$tip.label) < 3L) return(NULL)
  norm_lbls <- .normalize_public_packera_taxon(tr$tip.label)
  keep_idx <- which(nzchar(norm_lbls) & !duplicated(norm_lbls))
  if (length(keep_idx) < 3L) return(NULL)
  if (length(keep_idx) < length(tr$tip.label)) {
    tmp_lbls <- paste0("__PK_TIP_", seq_along(tr$tip.label), "__")
    tr$tip.label <- tmp_lbls
    tr <- ape::drop.tip(tr, tmp_lbls[-keep_idx])
    tr$tip.label <- norm_lbls[keep_idx][match(tr$tip.label, tmp_lbls[keep_idx])]
  } else {
    tr$tip.label <- norm_lbls
  }
  if (is.null(tr$edge.length)) tr$edge.length <- rep(1.0, nrow(tr$edge))
  tr$edge.length[!is.finite(tr$edge.length) | tr$edge.length < 0] <- 0.0
  storage.mode(tr$edge) <- "integer"
  if (exists(".is_valid_phylo_qc", mode = "function") && !.is_valid_phylo_qc(tr)) return(NULL)
  tr
}

.find_geno_file <- function(dirs, fname) {
  for (d in dirs) {
    if (is.null(d) || !nzchar(d) || !dir.exists(d)) next
    p <- file.path(d, fname)
    if (file.exists(p)) return(p)
    cand <- sort(list.files(d, full.names = TRUE, recursive = TRUE))
    hits <- cand[tolower(basename(cand)) == tolower(fname)]
    if (length(hits) > 0L) return(hits[1L])
  }
  ""
}

load_public_packera_backbone <- function(raw_geno_dir) {
  empty_trees <- list(MO = NULL, ASTRALPro = NULL, wASTRAL = NULL, plastome111 = NULL)
  if (is.null(raw_geno_dir) || !nzchar(raw_geno_dir) || !dir.exists(raw_geno_dir)) {
    return(list(has_backbone = FALSE, trees = empty_trees, reltime_trees = list(),
                phytop_tables = list(), tree_files_found = character(0), tree_rogue_audit_df = .empty_rogue_audit_df()))
  }
  all_gf <- sort(list.files(raw_geno_dir, full.names = TRUE, recursive = TRUE))
  pub_f <- all_gf[grepl("^public_packera_", basename(all_gf), ignore.case = TRUE)]
  bb_sig <- if (length(pub_f) > 0L) {
    fi <- file.info(pub_f)
    paste(c(normalizePath(raw_geno_dir, winslash = "/", mustWork = FALSE), sprintf("%s:%s:%s", basename(pub_f), fi$size, as.integer(fi$mtime))), collapse = "|")
  } else normalizePath(raw_geno_dir, winslash = "/", mustWork = FALSE)
  if (!exists(".public_backbone_rds_cache", envir = .GlobalEnv, inherits = FALSE)) {
    assign(".public_backbone_rds_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
  }
  bb_mc <- get(".public_backbone_rds_cache", envir = .GlobalEnv, inherits = FALSE)
  bb_hit <- get0(bb_sig, envir = bb_mc, inherits = FALSE)
  if (!is.null(bb_hit)) return(bb_hit)
  bb_rds <- ""
  if (length(pub_f) > 0L && requireNamespace("digest", quietly = TRUE) && exists(".step06_resolve_cache_subdir", mode = "function")) {
    c_sub <- .step06_resolve_cache_subdir("genomics_supermatrix", raw_geno_dir = raw_geno_dir, demo = FALSE)
    if (!is.null(c_sub)) {
      bb_rds <- file.path(c_sub, paste0("public_backbone_", substr(digest::digest(bb_sig, algo = "sha256", serialize = FALSE), 1L, 20L), ".rds"))
      if (file.exists(bb_rds)) {
        disk_hit <- tryCatch(readRDS(bb_rds), error = function(e) NULL)
        if (is.list(disk_hit) && !is.null(disk_hit$trees)) { assign(bb_sig, disk_hit, envir = bb_mc); return(disk_hit) }
      }
    }
  }
  tree_map <- c(
    MO = "public_packera_MO_Astral_lpp.tre",
    ASTRALPro = "public_packera_ASTRALPro_Astral_lpp.tre",
    wASTRAL = "public_packera_wASTRAL_Astral_lpp.tre",
    plastome111 = "public_packera_111mapping_plastomes.tre"
  )
  trees <- empty_trees
  found_files <- character(0)
  for (nm in names(tree_map)) {
    p <- .find_geno_file(raw_geno_dir, tree_map[[nm]])
    if (nzchar(p) && file.exists(p)) {
      found_files <- c(found_files, stats::setNames(p, nm))
      trees[[nm]] <- .read_clean_public_tree(p)
    }
  }
  pt_files <- all_gf[grepl("^public_packera_PhyTop_.*\\.(tsv|csv)$", basename(all_gf), ignore.case = TRUE)]
  phytop_tables <- list()
  for (pf in pt_files) {
    df_pt <- .read_delim_safe(pf)
    if (!is.null(df_pt) && nrow(df_pt) > 0L) {
      df_res <- as.data.frame(df_pt, stringsAsFactors = FALSE)
      tre_p <- sub("\\.(tsv|csv)$", ".tre", pf, ignore.case = TRUE)
      if (file.exists(tre_p) && requireNamespace("ape", quietly = TRUE)) {
        pt_tr <- tryCatch(ape::read.tree(tre_p), error = function(e) NULL)
        if (inherits(pt_tr, "multiPhylo") && length(pt_tr) > 0L) pt_tr <- pt_tr[[1L]]
        if (!is.null(pt_tr)) attr(df_res, "phytop_tree") <- pt_tr
      }
      phytop_tables[[basename(pf)]] <- df_res
    }
  }
  qc <- .screen_public_backbone_trees_bundle(trees, found_files, phytop_tables, all_gf, .read_clean_public_tree)
  has_bb <- any(vapply(qc$trees, function(x) !is.null(x), logical(1L)))
  out_bb <- list(has_backbone = isTRUE(has_bb), trees = qc$trees, reltime_trees = qc$reltime_trees,
                 phytop_tables = qc$phytop_tables, tree_files_found = unname(found_files), tree_rogue_audit_df = qc$audit_df)
  assign(bb_sig, out_bb, envir = bb_mc)
  if (nzchar(bb_rds) && isTRUE(has_bb)) {
    dir.create(dirname(bb_rds), recursive = TRUE, showWarnings = FALSE)
    tp <- sprintf("%s.%d.tmp", bb_rds, Sys.getpid())
    tryCatch({ saveRDS(out_bb, tp, compress = FALSE); file.rename(tp, bb_rds) }, error = function(e) tryCatch(unlink(tp), error = function(e2) NULL))
  }
  out_bb
}

select_backbone_guided_outgroup <- function(uniq_taxa, p_dist, backbone = NULL) {
  if (is.null(backbone) || is.null(backbone$trees) || length(uniq_taxa) < 4L || !requireNamespace("ape", quietly = TRUE)) {
    return(NULL)
  }
  ref_tr <- backbone$trees$MO
  if (is.null(ref_tr)) ref_tr <- backbone$trees$ASTRALPro
  if (is.null(ref_tr)) ref_tr <- backbone$trees$wASTRAL
  if (is.null(ref_tr)) return(NULL)
  norm_u <- .normalize_public_packera_taxon(uniq_taxa)
  norm_to_orig <- character(0)
  for (idx in seq_along(uniq_taxa)) {
    nk <- norm_u[idx]
    if (nzchar(nk) && (!nk %in% names(norm_to_orig) || identical(uniq_taxa[idx], nk))) {
      norm_to_orig[[nk]] <- uniq_taxa[idx]
    }
  }
  ov <- intersect(names(norm_to_orig), ref_tr$tip.label)
  if (length(ov) < 3L) return(NULL)
  pruned <- tryCatch(ape::keep.tip(ref_tr, ov), error = function(e) NULL)
  if (is.null(pruned) || length(pruned$tip.label) < 3L) return(NULL)
  if (is.null(pruned$edge.length)) pruned$edge.length <- rep(1.0, nrow(pruned$edge))
  b_coph <- ape::cophenetic.phylo(pruned)
  m_dist <- rowMeans(b_coph, na.rm = TRUE)
  max_d <- max(m_dist, na.rm = TRUE)
  cands <- names(m_dist)[abs(m_dist - max_d) <= 1e-9]
  if (length(cands) > 1L && any(cands != "Packera dubia")) cands <- cands[cands != "Packera dubia"]
  outgroup <- cands[1L]
  lad <- ape::reorder.phylo(ape::ladderize(pruned), order = "cladewise")
  tip_ord <- lad$tip.label[lad$edge[lad$edge[, 2L] <= length(lad$tip.label), 2L]]
  base_ord <- setdiff(tip_ord, outgroup)
  outgroup <- unname(norm_to_orig[outgroup])
  base_ord <- unname(norm_to_orig[base_ord])
  extra <- setdiff(setdiff(uniq_taxa, outgroup), base_ord)
  for (ex in extra) {
    if (length(base_ord) == 0L) { base_ord <- c(base_ord, ex); next }
    d_vec <- if (ex %in% rownames(p_dist) && all(base_ord %in% colnames(p_dist))) p_dist[ex, base_ord] else rep(1, length(base_ord))
    base_ord <- append(base_ord, ex, after = which.min(d_vec))
  }
  list(outgroup = outgroup, tree_order = base_ord, source = "public_nuclear_backbone")
}

.nearest_and_neighbors <- function(tr, norm_tx, k = 3L, coph = NULL) {
  if (is.null(tr) || !(norm_tx %in% tr$tip.label) || !requireNamespace("ape", quietly = TRUE)) return(list(present = FALSE, sister = NA_character_, neigh = character(0)))
  if (is.null(coph)) coph <- ape::cophenetic.phylo(tr)
  others <- setdiff(colnames(coph), norm_tx)
  if (length(others) == 0L) return(list(present = TRUE, sister = NA_character_, neigh = character(0)))
  d <- sort(coph[norm_tx, others], na.last = TRUE)
  list(present = TRUE, sister = names(d)[1L], neigh = head(names(d), min(k, length(d))))
}

.match_phytop_taxon_metrics <- function(norm_tx, phytop_tables) {
  if (length(phytop_tables) == 0L || !nzchar(norm_tx)) return(list(ils = NA_real_, ih = NA_real_))
  ils_vals <- numeric(0); ih_vals <- numeric(0)
  for (df in phytop_tables) {
    cn <- names(df); lc <- tolower(cn)
    t_col <- cn[lc %in% c("taxon", "node", "branch", "clade", "species", "lineage", "tip")][1L]
    i_col <- cn[lc %in% c("ils", "ils_index", "ils_score", "phytop_ils")][1L]
    h_col <- cn[lc %in% c("ih", "ih_index", "introgression", "introgression_index", "phytop_ih")][1L]
    if (is.na(t_col) || (is.na(i_col) && is.na(h_col))) next
    keys <- as.character(df[[t_col]])
    hits <- which(vapply(keys, function(kv) {
      if (is.na(kv) || !nzchar(trimws(kv))) return(FALSE)
      toks <- trimws(unlist(strsplit(kv, "[;,+/|]")))
      any(.normalize_public_packera_taxon(toks) == norm_tx)
    }, logical(1L)))
    if (length(hits) == 0L) {
      pt_tr <- attr(df, "phytop_tree")
      if (!is.null(pt_tr) && length(pt_tr$tip.label) >= 3L && length(pt_tr$node.label) > 0L) {
        n_tips <- length(pt_tr$tip.label)
        norm_tips <- .normalize_public_packera_taxon(pt_tr$tip.label)
        tip_idx <- which(norm_tips == norm_tx)
        if (length(tip_idx) > 0L) {
          exact_mask <- grepl(sprintf("^%s$", gsub(" ", "_", norm_tx)),
                              sub("_[0-9]+", "_", pt_tr$tip.label[tip_idx]), ignore.case = TRUE)
          if (any(exact_mask)) tip_idx <- tip_idx[exact_mask]
          matched_labels <- character(0)
          for (ti in tip_idx) {
            cur <- ti
            for (step in seq_len(length(pt_tr$node.label))) {
              par <- pt_tr$edge[pt_tr$edge[, 2L] == cur, 1L]
              if (length(par) == 0L) break
              par <- par[1L]
              lbl <- if (par > n_tips) as.character(pt_tr$node.label[par - n_tips]) else ""
              if (nzchar(lbl) && lbl %in% keys) {
                matched_labels <- c(matched_labels, lbl)
                break
              }
              cur <- par
            }
          }
          if (length(matched_labels) > 0L) hits <- which(keys %in% unique(matched_labels))
        }
      }
    }
    if (length(hits) > 0L) {
      if (!is.na(i_col)) { v <- suppressWarnings(as.numeric(df[[i_col]][hits])); ils_vals <- c(ils_vals, v[is.finite(v)]) }
      if (!is.na(h_col)) { v <- suppressWarnings(as.numeric(df[[h_col]][hits])); ih_vals <- c(ih_vals, v[is.finite(v)]) }
    }
  }
  list(
    ils = if (length(ils_vals) > 0L) round(mean(ils_vals), 5) else NA_real_,
    ih = if (length(ih_vals) > 0L) round(mean(ih_vals), 5) else NA_real_
  )
}

.canonical_backbone_pair_str <- function(prefix, tx_a, tx_b) {
  if (is.na(tx_a) || !nzchar(trimws(tx_a)) || is.na(tx_b) || !nzchar(trimws(tx_b))) return(NA_character_)
  pair <- sort(c(trimws(as.character(tx_a)), trimws(as.character(tx_b))))
  sprintf("%s:%s+%s", prefix, pair[1L], pair[2L])
}

.build_patristic_matrix_df <- function(uniq_tx, ref_tr, coph_mat, placement_df = NULL) {
  if (is.null(ref_tr) || is.null(coph_mat) || !is.matrix(coph_mat) || nrow(coph_mat) < 2L) return(data.frame())
  all_tx <- unique(trimws(as.character(uniq_tx)))
  all_tx <- all_tx[nzchar(all_tx)]
  if (length(all_tx) < 2L) return(data.frame())
  norm_map <- stats::setNames(.normalize_public_packera_taxon(all_tx), all_tx)
  # Expand matrix with placed unrepresented taxa (additive branch from nearest sister)
  c_ext <- coph_mat
  if (is.data.frame(placement_df) && nrow(placement_df) > 0L && all(c("taxon_or_query", "nearest_backbone_sister") %in% names(placement_df))) {
    for (ri in seq_len(nrow(placement_df))) {
      tq <- .normalize_public_packera_taxon(placement_df$taxon_or_query[ri])
      sis <- .normalize_public_packera_taxon(placement_df$nearest_backbone_sister[ri])
      d_add <- suppressWarnings(as.numeric(placement_df$nearest_genetic_dist[ri]))
      if (!is.finite(d_add) || d_add < 0.0) d_add <- 0.02
      if (nzchar(tq) && nzchar(sis) && !(tq %in% rownames(c_ext)) && (sis %in% rownames(c_ext))) {
        v_row <- c_ext[sis, ] + d_add
        c_ext <- rbind(c_ext, v_row)
        c_ext <- cbind(c_ext, c(v_row, 0.0))
        rownames(c_ext)[nrow(c_ext)] <- tq
        colnames(c_ext)[ncol(c_ext)] <- tq
      }
    }
  }
  keep_orig <- all_tx[norm_map[all_tx] %in% rownames(c_ext)]
  if (length(keep_orig) < 2L) return(data.frame())
  nk <- unname(norm_map[keep_orig])
  sub_m <- c_ext[nk, nk, drop = FALSE]
  dimnames(sub_m) <- list(keep_orig, keep_orig)
  sub_m <- 0.5 * (sub_m + t(sub_m)); diag(sub_m) <- 0.0
  out_df <- cbind(data.frame(taxon = keep_orig, stringsAsFactors = FALSE), as.data.frame(round(sub_m, 6), check.names = FALSE))
  rownames(out_df) <- NULL
  out_df
}

evaluate_public_backbone_and_organellar <- function(pass_df, raw_geno_dir, out_dir, extra_taxa = character(0), parsed_dir = "") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  bb <- load_public_packera_backbone(raw_geno_dir)
  n <- nrow(pass_df)
  sp_col <- intersect(c("species_standardized", "taxon", "taxon_name"), names(pass_df))[1L]
  sp_raw <- if (n > 0L && !is.na(sp_col)) as.character(pass_df[[sp_col]]) else rep(NA_character_, n)
  ex_clean <- as.character(extra_taxa[!is.na(extra_taxa) & nzchar(trimws(as.character(extra_taxa)))])
  uniq_tx <- unique(c(sp_raw[!is.na(sp_raw) & nzchar(trimws(sp_raw))], ex_clean))
  uniq_tx <- uniq_tx[tolower(trimws(uniq_tx)) != "packera sp. nov."]

  bb_place_df <- data.frame()
  for (p_dir in unique(Filter(function(d) !is.null(d) && nzchar(d) && dir.exists(d), c(out_dir, parsed_dir, raw_geno_dir)))) {
    p_cand <- file.path(p_dir, "public_backbone_placement.csv")
    if (file.exists(p_cand)) {
      bb_place_df <- tryCatch(utils::read.csv(p_cand, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (nrow(bb_place_df) > 0L) break
    }
  }

  .floor_astral_tips <- function(tr) {
    if (is.null(tr) || is.null(tr$edge.length) || is.null(tr$edge) || length(tr$tip.label) < 2L) return(tr)
    is_tip_e <- tr$edge[, 2L] <= length(tr$tip.label)
    z_tip <- is_tip_e & (!is.finite(tr$edge.length) | tr$edge.length <= 1e-8)
    if (any(z_tip)) {
      int_pos <- tr$edge.length[!is_tip_e & is.finite(tr$edge.length) & tr$edge.length > 1e-8]
      fl <- if (length(int_pos) > 0L) max(0.05, 0.5 * stats::median(int_pos)) else 0.25
      tr$edge.length[z_tip] <- fl
    }
    tr
  }
  mo_tr <- .floor_astral_tips(bb$trees$MO); ap_tr <- .floor_astral_tips(bb$trees$ASTRALPro)
  has_ape <- requireNamespace("ape", quietly = TRUE)
  shared_tips <- if (has_ape && !is.null(mo_tr) && !is.null(ap_tr)) intersect(mo_tr$tip.label, ap_tr$tip.label) else character(0)
  mo_sh <- if (has_ape && length(shared_tips) >= 4L) .floor_astral_tips(ape::keep.tip(mo_tr, shared_tips)) else NULL
  ap_sh <- if (has_ape && length(shared_tips) >= 4L) .floor_astral_tips(ape::keep.tip(ap_tr, shared_tips)) else NULL
  coph_mo <- if (has_ape && !is.null(mo_tr)) ape::cophenetic.phylo(mo_tr) else NULL
  coph_ap <- if (has_ape && !is.null(ap_tr)) ape::cophenetic.phylo(ap_tr) else NULL
  coph_ms <- if (has_ape && !is.null(mo_sh)) ape::cophenetic.phylo(mo_sh) else NULL
  coph_as <- if (has_ape && !is.null(ap_sh)) ape::cophenetic.phylo(ap_sh) else NULL

  conc_rows <- lapply(uniq_tx, function(tx) {
    ntx <- .normalize_public_packera_taxon(tx)
    m_info <- .nearest_and_neighbors(mo_tr, ntx, k = 3L, coph = coph_mo)
    a_info <- .nearest_and_neighbors(ap_tr, ntx, k = 3L, coph = coph_ap)
    jacc <- NA_real_; conc_flag <- NA
    if (!is.null(mo_sh) && !is.null(ap_sh) && (ntx %in% shared_tips)) {
      nm <- .nearest_and_neighbors(mo_sh, ntx, k = 3L, coph = coph_ms)$neigh
      na <- .nearest_and_neighbors(ap_sh, ntx, k = 3L, coph = coph_as)$neigh
      if (length(union(nm, na)) > 0L) {
        jacc <- round(length(intersect(nm, na)) / length(union(nm, na)), 4)
        conc_flag <- isTRUE(jacc >= 0.5)
      }
    }
    pt <- .match_phytop_taxon_metrics(ntx, bb$phytop_tables)
    clade_str <- if (isTRUE(m_info$present) && !is.na(m_info$sister)) {
      .canonical_backbone_pair_str("MO", ntx, m_info$sister)
    } else if (isTRUE(a_info$present) && !is.na(a_info$sister)) {
      .canonical_backbone_pair_str("ASTRALPro", ntx, a_info$sister)
    } else NA_character_
    mo_sis_out <- m_info$sister
    if (is.na(clade_str) && nrow(bb_place_df) > 0L && "taxon_or_query" %in% names(bb_place_df)) {
      phit <- which(tolower(.normalize_public_packera_taxon(bb_place_df$taxon_or_query)) == tolower(ntx))
      if (length(phit) > 0L) {
        ps <- as.character(bb_place_df$nearest_backbone_sister[phit[1L]])
        if (!is.na(ps) && nzchar(trimws(ps))) {
          mo_sis_out <- ps
          clade_str <- .canonical_backbone_pair_str("Placed", ntx, ps)
        }
      }
    }
    data.frame(
      taxon = tx, normalized_taxon = ntx,
      in_mo_backbone = isTRUE(m_info$present), in_astralpro_backbone = isTRUE(a_info$present),
      public_backbone_clade = clade_str, mo_nearest_sister = mo_sis_out,
      astralpro_nearest_sister = a_info$sister, mo_astralpro_jaccard = jacc,
      mo_astralpro_concordant = conc_flag,
      public_phytop_ils_index = pt$ils, public_phytop_ih_index = pt$ih,
      stringsAsFactors = FALSE
    )
  })
  conc_df <- if (length(conc_rows) > 0L) do.call(rbind, conc_rows) else data.frame(
    taxon = character(0), normalized_taxon = character(0), in_mo_backbone = logical(0),
    in_astralpro_backbone = logical(0), public_backbone_clade = character(0),
    mo_nearest_sister = character(0), astralpro_nearest_sister = character(0),
    mo_astralpro_jaccard = numeric(0), mo_astralpro_concordant = logical(0),
    public_phytop_ils_index = numeric(0), public_phytop_ih_index = numeric(0),
    stringsAsFactors = FALSE
  )
  .write_csv_safe(conc_df, file.path(out_dir, "public_backbone_concordance.csv"))

  ref_tr_pat <- if (!is.null(mo_tr)) mo_tr else if (!is.null(ap_tr)) ap_tr else bb$trees$wASTRAL
  coph_pat <- if (!is.null(mo_tr)) coph_mo else if (!is.null(ap_tr)) coph_ap else if (has_ape && !is.null(ref_tr_pat)) ape::cophenetic.phylo(ref_tr_pat) else NULL
  pat_df <- .build_patristic_matrix_df(uniq_tx, ref_tr_pat, coph_pat, placement_df = bb_place_df)
  if (nrow(pat_df) >= 2L) .write_csv_safe(pat_df, file.path(out_dir, "public_backbone_patristic_matrix.csv"))

  org_res <- .match_skimmed_organellar_11mers(raw_geno_dir, pass_df, min_containment = 0.80, min_shared_11mers = 80L, out_dir = out_dir)
  place_df <- org_res$placement_df
  .write_csv_safe(place_df, file.path(out_dir, "public_organellar_placement.csv"))
  rogue_audit_df <- .write_public_genbank_rogue_audit(
    bb$tree_rogue_audit_df, org_res$fasta_rogue_audit,
    file.path(out_dir, "public_genbank_rogue_audit.csv")
  )

  idx_tx <- match(sp_raw, conc_df$taxon)
  list(
    public_backbone_clade = if (n > 0L) conc_df$public_backbone_clade[idx_tx] else character(0),
    public_phytop_ils_index = if (n > 0L) conc_df$public_phytop_ils_index[idx_tx] else numeric(0),
    public_phytop_ih_index = if (n > 0L) conc_df$public_phytop_ih_index[idx_tx] else numeric(0),
    public_plastome_match = if (n > 0L) org_res$public_plastome_match else character(0),
    public_its_match = if (n > 0L) org_res$public_its_match else character(0),
    waxy_lineage_match = if (n > 0L) org_res$waxy_lineage_match else character(0),
    combined_its_waxy_concordant = if (n > 0L) org_res$combined_its_waxy_concordant else logical(0),
    backbone = bb, concordance_df = conc_df, patristic_matrix_df = pat_df,
    backbone_placement_df = bb_place_df, placement_df = place_df, rogue_audit_df = rogue_audit_df
  )
}
