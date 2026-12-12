# ==============================================================================
# Module: plantmatics/genomics/coalescent/step06_quartet_backbone_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Description:
#   Honest Dryad Hyb-Seq gene-tree quartet concordance factor (qCF), PhyTop
#   ILS/IH asymmetry, normalized quartet score, and ASTRAL-Pro3 species-tree
#   inference for Step 06 Tier 2 phylogenomics (zero synthetic DNA sequences).
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

is_genuine_dna_fasta_r <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)) || !file.exists(path)) return(FALSE)
  lns <- tryCatch(readLines(path, n = 400L, warn = FALSE), error = function(e) character(0))
  lns <- trimws(lns[nzchar(trimws(lns))])
  if (length(lns) < 2L || !startsWith(lns[1L], ">")) return(FALSE)
  hdrs <- grep("^>", lns)
  if (length(hdrs) < 3L) return(FALSE)
  n_good <- 0L
  ends <- c(hdrs[-1L] - 1L, length(lns))
  for (i in seq_along(hdrs)) {
    if (hdrs[i] + 1L > ends[i]) next
    sq <- gsub("[^ACGTacgt]", "", paste(lns[(hdrs[i] + 1L):ends[i]], collapse = ""))
    if (nchar(sq) >= 50L) n_good <- n_good + 1L
  }
  n_good >= 3L
}

.norm_gt_tip_taxon <- function(raw_labels) {
  if (exists(".normalize_public_packera_taxon", mode = "function")) {
    return(.normalize_public_packera_taxon(raw_labels))
  }
  x <- gsub("_+", " ", trimws(as.character(raw_labels)))
  x <- sub("^Packera[[:space:]]+[0-9]+", "Packera ", x)
  trimws(x)
}

load_dryad_gene_trees <- function(raw_geno_dir, max_trees = 803L) {
  out <- list(trees = list(), source_file = "", n_trees = 0L)
  if (is.null(raw_geno_dir) || !nzchar(raw_geno_dir) || !dir.exists(raw_geno_dir) || !requireNamespace("ape", quietly = TRUE)) {
    return(out)
  }
  cand_names <- c(
    "public_packera_MO_concat_best.fasta",
    "public_packera_1to1_concat_best.fasta",
    "public_packera_MO_genetrees.tre",
    "public_packera_1to1_genetrees.tre"
  )
  all_f <- sort(list.files(raw_geno_dir, full.names = TRUE, recursive = TRUE))
  base_low <- tolower(basename(all_f))
  chosen <- ""
  for (cn in cand_names) {
    hits <- all_f[base_low == tolower(cn)]
    if (length(hits) > 0L && !is_genuine_dna_fasta_r(hits[1L])) {
      l1 <- tryCatch(trimws(readLines(hits[1L], n = 1L, warn = FALSE)), error = function(e) "")
      if (length(l1) == 1L && startsWith(l1, "(") && grepl(";", l1, fixed = TRUE)) {
        chosen <- hits[1L]
        break
      }
    }
  }
  if (!nzchar(chosen)) return(out)
  fi_c <- file.info(chosen)
  gt_sig <- sprintf("%s|%s|%s|%d", normalizePath(chosen, winslash = "/", mustWork = FALSE), fi_c$size, as.integer(fi_c$mtime), as.integer(max_trees))
  if (!exists(".step06_dryad_trees_mem_cache", envir = .GlobalEnv, inherits = FALSE)) {
    assign(".step06_dryad_trees_mem_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
  }
  gt_mc <- get(".step06_dryad_trees_mem_cache", envir = .GlobalEnv, inherits = FALSE)
  gt_hit <- get0(gt_sig, envir = gt_mc, inherits = FALSE)
  if (!is.null(gt_hit)) return(gt_hit)
  gt_rds <- ""
  if (requireNamespace("digest", quietly = TRUE) && exists(".step06_resolve_cache_subdir", mode = "function")) {
    c_sub <- .step06_resolve_cache_subdir("genomics_supermatrix", raw_geno_dir = raw_geno_dir, demo = FALSE)
    if (!is.null(c_sub)) {
      gt_rds <- file.path(c_sub, paste0("dryad_genetrees_", substr(digest::digest(gt_sig, algo = "sha256", serialize = FALSE), 1L, 20L), ".rds"))
      if (file.exists(gt_rds)) {
        d_hit <- tryCatch(readRDS(gt_rds), error = function(e) NULL)
        if (is.list(d_hit) && is.list(d_hit$trees)) { assign(gt_sig, d_hit, envir = gt_mc); return(d_hit) }
      }
    }
  }
  lns <- tryCatch(readLines(chosen, warn = FALSE), error = function(e) character(0))
  lns <- trimws(lns[nzchar(trimws(lns))])
  lns <- lns[startsWith(lns, "(") & grepl(";", lns, fixed = TRUE)]
  if (length(lns) == 0L) return(out)
  if (length(lns) > as.integer(max_trees)) lns <- lns[seq_len(as.integer(max_trees))]

  parse_one <- function(txt) {
    tr <- tryCatch(ape::read.tree(text = txt), error = function(e) NULL)
    if (is.null(tr) || !inherits(tr, "phylo") || length(tr$tip.label) < 4L) return(NULL)
    tr$tip.label <- .norm_gt_tip_taxon(tr$tip.label)
    if (is.null(tr$edge.length)) tr$edge.length <- rep(1.0, nrow(tr$edge))
    tr$edge.length[!is.finite(tr$edge.length) | tr$edge.length < 0.0] <- 0.0
    tr
  }
  nw <- if (length(lns) >= 32L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) {
    resolve_plantmatics_workers(64L, length(lns))
  } else 1L
  tr_list <- Filter(Negate(is.null), if (nw > 1L) plantmatics_par_lapply(lns, parse_one, mc.cores = nw) else lapply(lns, parse_one))
  res_gt <- list(trees = tr_list, source_file = basename(chosen), n_trees = length(tr_list))
  assign(gt_sig, res_gt, envir = gt_mc)
  if (nzchar(gt_rds) && length(tr_list) > 0L) {
    dir.create(dirname(gt_rds), recursive = TRUE, showWarnings = FALSE)
    tp <- sprintf("%s.%d.tmp", gt_rds, Sys.getpid())
    tryCatch({ saveRDS(res_gt, tp, compress = FALSE); file.rename(tp, gt_rds) }, error = function(e) tryCatch(unlink(tp), error = function(e2) NULL))
  }
  res_gt
}

.eval_single_quartet_across_trees <- function(t4, tree_list) {
  c1 <- 0L; c2 <- 0L; c3 <- 0L; n_unres <- 0L
  for (tr in tree_list) {
    m <- match(t4, tr$tip.label)
    if (any(is.na(m))) next
    sub_tr <- tryCatch(ape::keep.tip(tr, m), error = function(e) NULL)
    if (is.null(sub_tr) || length(sub_tr$tip.label) != 4L) next
    dm <- tryCatch(ape::cophenetic.phylo(sub_tr), error = function(e) NULL)
    if (is.null(dm) || nrow(dm) != 4L) next
    ord <- match(t4, rownames(dm))
    if (any(is.na(ord))) next
    dm <- dm[ord, ord, drop = FALSE]
    s1 <- dm[1L, 2L] + dm[3L, 4L]
    s2 <- dm[1L, 3L] + dm[2L, 4L]
    s3 <- dm[1L, 4L] + dm[2L, 3L]
    ss <- c(s1, s2, s3)
    if (!all(is.finite(ss))) next
    o <- order(ss)
    if ((ss[o[2L]] - ss[o[1L]]) <= 1e-7) {
      n_unres <- n_unres + 1L
    } else if (o[1L] == 1L) {
      c1 <- c1 + 1L
    } else if (o[1L] == 2L) {
      c2 <- c2 + 1L
    } else {
      c3 <- c3 + 1L
    }
  }
  n_res <- c1 + c2 + c3
  if (n_res < 3L) return(NULL)
  cnts <- c(c1, c2, c3)
  cf <- cnts / n_res
  ord_c <- order(cnts, decreasing = TRUE)
  splits <- c(
    paste0(t4[1L], ",", t4[2L], "|", t4[3L], ",", t4[4L]),
    paste0(t4[1L], ",", t4[3L], "|", t4[2L], ",", t4[4L]),
    paste0(t4[1L], ",", t4[4L], "|", t4[2L], ",", t4[3L])
  )
  n_min <- cnts[ord_c[2L]] + cnts[ord_c[3L]]
  p_asym <- if (n_min >= 4L) {
    tryCatch(stats::binom.test(cnts[ord_c[2L]], n_min, p = 0.5)$p.value, error = function(e) 1.0)
  } else 1.0
  q1 <- cf[ord_c[1L]]; q2 <- cf[ord_c[2L]]; q3 <- cf[ord_c[3L]]
  ils_est <- min(1.0, max(0.0, 3.0 * q3))
  ih_est <- if (is.finite(p_asym) && p_asym < 0.05) max(0.0, q2 - q3) else 0.0
  data.frame(
    quartet_id = paste(t4, collapse = ";"),
    best_split = splits[ord_c[1L]],
    quartet_support = round(q1, 4),
    cf_12_34 = round(cf[1L], 4),
    cf_13_24 = round(cf[2L], 4),
    cf_14_23 = round(cf[3L], 4),
    n_gene_trees = as.integer(n_res),
    n_unresolved_trees = as.integer(n_unres),
    quartet_p_value = signif(p_asym, 4),
    phytop_ils_est = round(ils_est, 4),
    phytop_ih_est = round(ih_est, 4),
    stringsAsFactors = FALSE
  )
}

compute_genetree_quartet_concordance <- function(tree_list, active_taxa, max_quartets = 60L) {
  empty_df <- data.frame(
    quartet_id = character(0), best_split = character(0), quartet_support = numeric(0),
    cf_12_34 = numeric(0), cf_13_24 = numeric(0), cf_14_23 = numeric(0),
    n_gene_trees = integer(0), n_unresolved_trees = integer(0), quartet_p_value = numeric(0),
    phytop_ils_est = numeric(0), phytop_ih_est = numeric(0), stringsAsFactors = FALSE
  )
  if (length(tree_list) < 3L || !requireNamespace("ape", quietly = TRUE)) {
    return(list(qcf_df = empty_df, norm_quartet_score = NA_real_, taxon_phytop_df = data.frame()))
  }
  all_tips <- unique(unlist(lapply(tree_list, function(tr) tr$tip.label)))
  use_taxa <- unique(active_taxa[active_taxa %in% all_tips])
  if (length(use_taxa) < 4L) {
    tip_freq <- sort(table(unlist(lapply(tree_list, function(tr) unique(tr$tip.label)))), decreasing = TRUE)
    add_tx <- setdiff(names(tip_freq), use_taxa)
    use_taxa <- c(use_taxa, utils::head(add_tx, max(0L, 4L - length(use_taxa))))
  }
  if (length(use_taxa) < 4L) {
    return(list(qcf_df = empty_df, norm_quartet_score = NA_real_, taxon_phytop_df = data.frame()))
  }
  if (length(use_taxa) > 10L) use_taxa <- use_taxa[seq_len(10L)]
  q_combs <- utils::combn(sort(use_taxa), 4L, simplify = FALSE)
  if (length(q_combs) > as.integer(max_quartets)) {
    idx <- unique(round(seq(1L, length(q_combs), length.out = as.integer(max_quartets))))
    q_combs <- q_combs[idx]
  }
  # Pre-prune each tree once to use_taxa (deduplicating multi-copy tips cleanly) for O(1) quartet sweeps
  prune_q <- function(tr) {
    keep_i <- which(tr$tip.label %in% use_taxa)
    keep_i <- keep_i[!duplicated(tr$tip.label[keep_i])]
    if (length(keep_i) < 4L) return(NULL)
    tryCatch(ape::keep.tip(tr, keep_i), error = function(e) NULL)
  }
  nw_pt <- if (length(tree_list) >= 32L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(tree_list)) else 1L
  pruned_trees <- Filter(Negate(is.null), if (nw_pt > 1L) plantmatics_par_lapply(tree_list, prune_q, mc.cores = nw_pt) else lapply(tree_list, prune_q))
  if (length(pruned_trees) < 3L) {
    return(list(qcf_df = empty_df, norm_quartet_score = NA_real_, taxon_phytop_df = data.frame()))
  }
  nw <- if (length(q_combs) >= 4L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) {
    resolve_plantmatics_workers(64L, length(q_combs))
  } else 1L
  rows <- Filter(Negate(is.null), if (nw > 1L) {
    plantmatics_par_lapply(q_combs, function(t4) .eval_single_quartet_across_trees(t4, pruned_trees), mc.cores = nw)
  } else {
    lapply(q_combs, function(t4) .eval_single_quartet_across_trees(t4, pruned_trees))
  })
  qcf_df <- if (length(rows) > 0L) do.call(rbind, rows) else empty_df
  nqs <- if (nrow(qcf_df) > 0L) round(mean(qcf_df$quartet_support, na.rm = TRUE), 4) else NA_real_

  tx_rows <- lapply(use_taxa, function(tx) {
    hit <- vapply(strsplit(as.character(qcf_df$quartet_id), ";", fixed = TRUE), function(toks) tx %in% toks, logical(1L))
    if (!any(hit)) return(NULL)
    data.frame(
      taxon = tx,
      mean_qcf = round(mean(qcf_df$quartet_support[hit], na.rm = TRUE), 4),
      est_phytop_ils = round(stats::median(qcf_df$phytop_ils_est[hit], na.rm = TRUE), 4),
      est_phytop_ih = round(max(qcf_df$phytop_ih_est[hit], na.rm = TRUE), 4),
      n_quartets = as.integer(sum(hit)),
      stringsAsFactors = FALSE
    )
  })
  tx_df <- do.call(rbind, Filter(Negate(is.null), tx_rows))
  if (is.null(tx_df)) tx_df <- data.frame()
  list(qcf_df = qcf_df, norm_quartet_score = nqs, taxon_phytop_df = tx_df)
}

infer_astral_pro3_species_tree <- function(tree_list, active_taxa) {
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_ASTRAL", unset = "")), "1")) return(NULL)
  if (length(tree_list) < 10L || !requireNamespace("ape", quietly = TRUE)) return(NULL)
  bin_p <- if (exists("resolve_bio_binary_r", mode = "function")) {
    resolve_bio_binary_r("astral-pro3", c("astral-pro", "wastral", "astral"))
  } else unname(Sys.which("astral-pro3"))
  if (!nzchar(bin_p)) return(NULL)
  all_tips <- unique(unlist(lapply(tree_list, function(tr) tr$tip.label)))
  use_taxa <- unique(active_taxa[active_taxa %in% all_tips])
  if (length(use_taxa) < 4L) return(NULL)

  prune_ap <- function(tr) {
    keep_i <- which(tr$tip.label %in% use_taxa)
    if (length(keep_i) < 4L) return(NULL)
    st <- tryCatch(ape::keep.tip(tr, keep_i), error = function(e) NULL)
    if (is.null(st)) return(NULL)
    st$tip.label <- gsub("[[:space:]]+", "_", st$tip.label)
    st
  }
  nw_ap <- if (length(tree_list) >= 32L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(tree_list)) else 1L
  pruned <- Filter(Negate(is.null), if (nw_ap > 1L) plantmatics_par_lapply(tree_list, prune_ap, mc.cores = nw_ap) else lapply(tree_list, prune_ap))
  if (length(pruned) < 10L) return(NULL)
  td <- tempfile("pm_astral_")
  dir.create(td, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  gt_f <- file.path(td, "gene_trees.nwk")
  sp_f <- file.path(td, "species_tree.nwk")
  ape::write.tree(pruned, file = gt_f)
  n_thr_ap <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L) else 4L
  rc <- tryCatch(
    suppressWarnings(system2(bin_p, c("-i", gt_f, "-o", sp_f, "-t", as.character(n_thr_ap)), stdout = FALSE, stderr = FALSE)),
    error = function(e) 1L
  )
  if (!identical(as.integer(rc), 0L) || !file.exists(sp_f) || file.info(sp_f)$size < 5L) return(NULL)
  sp_tr <- tryCatch(ape::read.tree(sp_f), error = function(e) NULL)
  if (is.null(sp_tr) || !inherits(sp_tr, "phylo")) return(NULL)
  sp_tr$tip.label <- gsub("_+", " ", sp_tr$tip.label)
  sp_tr
}
