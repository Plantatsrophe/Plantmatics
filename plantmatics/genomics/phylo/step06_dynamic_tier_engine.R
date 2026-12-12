# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_dynamic_tier_engine.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Dynamic Step 06 engine for Tiers 2 (Hyb-Seq), 3 (Multi-Locus), and 4 (Cytology Gap).
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("compute_genetree_quartet_concordance", mode = "function")) {
  if (exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/genomics/coalescent/step06_quartet_backbone_utils.R", "compute_genetree_quartet_concordance")
  } else if (file.exists("plantmatics/genomics/coalescent/step06_quartet_backbone_utils.R")) {
    source("plantmatics/genomics/coalescent/step06_quartet_backbone_utils.R")
  }
}
if (!exists("build_genomic_sampling_gap_recommendations", mode = "function")) {
  if (exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/genomics/phylo/step06_sampling_gap_utils.R", "build_genomic_sampling_gap_recommendations")
  } else if (file.exists("plantmatics/genomics/phylo/step06_sampling_gap_utils.R")) {
    source("plantmatics/genomics/phylo/step06_sampling_gap_utils.R")
  }
}

if (!exists("%||%", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
if (!exists(".resolve_first_nonempty", mode = "function")) .resolve_first_nonempty <- function(a, b) if (!is.null(a) && length(a) > 0L && !is.na(a[1L]) && nzchar(trimws(as.character(a[1L])))) as.character(a[1L]) else as.character(b[1L])

.empty_gdi_df_tier <- function(gdi_src = "nextrad_msc") {
  df <- data.frame(
    taxon = character(0), nearest_sister_taxon = character(0), n_samples = integer(0), n_loci_blocks = integer(0),
    theta_lineage = numeric(0), theta_sister = numeric(0), d_xy = numeric(0), tau_net = numeric(0),
    coalescent_gdi = numeric(0), gdi_taxon = numeric(0), gdi_sister = numeric(0), gdi_min = numeric(0),
    theta_ratio_min = numeric(0), gdi_ci_low = numeric(0), gdi_ci_high = numeric(0), gdi_classification = character(0),
    bpp_introgression_bf = numeric(0), substitution_model = character(0), bf_method = character(0), gdi_source = character(0), stringsAsFactors = FALSE
  )
  attr(df, "gdi_source_reason") <- as.character(gdi_src)
  df
}

.align_metrics_df_tier <- function(active_tier, focal_tx, n_tot, n_pass, n_ref, n_qry, n_loci, n_focal, gap_ratio, mono_status, gap_flag) {
  data.frame(
    n_samples_total = as.integer(n_tot), n_samples_pass = as.integer(n_pass),
    n_reference_anchors = as.integer(n_ref), n_novel_queries = as.integer(n_qry), n_loci_retained = as.integer(n_loci),
    optimal_k_pam = NA_integer_, pam_silhouette = NA_real_, selected_k_cross_entropy = NA_real_,
    selected_shrinkage_lambda = NA_real_, loro_cv_accuracy = NA_real_, loro_cv_kappa = NA_real_,
    loro_cv_logloss = NA_real_, mean_replicate_concordance = NA_real_,
    active_genomic_tier = as.character(active_tier), focal_taxon_scoped = as.character(focal_tx),
    n_focal_samples = as.integer(n_focal), barcode_gap_ratio = as.numeric(gap_ratio),
    focal_monophyly_status = as.character(mono_status), sampling_gap_flag = as.integer(gap_flag),
    stringsAsFactors = FALSE
  )
}

.query_cytology_and_morph_sqlite <- function(db_path, run_id) {
  out <- list(summary = data.frame(), records = data.frame(), morph = data.frame())
  if (!nzchar(db_path) || db_path == ":memory:" || !file.exists(db_path) || !requireNamespace("DBI", quietly = TRUE) || !requireNamespace("RSQLite", quietly = TRUE)) return(out)
  con <- if (exists("connect_packera_db", mode = "function")) tryCatch(connect_packera_db(db_path = db_path, read_only = TRUE, demo = FALSE), error = function(e) NULL) else NULL
  if (is.null(con)) return(out)
  on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
  tbls <- tryCatch(DBI::dbListTables(con), error = function(e) character(0))
  if ("taxon_cytology_summary" %in% tbls) out$summary <- tryCatch(DBI::dbGetQuery(con, "SELECT * FROM taxon_cytology_summary"), error = function(e) data.frame())
  if ("cytological_records" %in% tbls) {
    cr <- tryCatch(DBI::dbGetQuery(con, "SELECT * FROM cytological_records"), error = function(e) data.frame())
    if (nrow(cr) > 0L) {
      if (!("cytology_linkage_tier" %in% names(cr)) && ("linkage_tier" %in% names(cr))) cr$cytology_linkage_tier <- cr$linkage_tier
      if (!("ploidy_level" %in% names(cr)) && ("voucher_ploidy_level" %in% names(cr))) cr$ploidy_level <- cr$voucher_ploidy_level
    }
    out$records <- cr
  }
  if ("otu_morphometrics" %in% tbls) {
    out$morph <- tryCatch(DBI::dbGetQuery(con, "SELECT catalogNumber, blade_cie_a_delta, PC1, PC2 FROM otu_morphometrics WHERE run_id = ?", params = list(run_id)), error = function(e) data.frame())
    if (nrow(out$morph) == 0L) out$morph <- tryCatch(DBI::dbGetQuery(con, "SELECT catalogNumber, blade_cie_a_delta, PC1, PC2 FROM otu_morphometrics"), error = function(e) data.frame())
  }
  out
}

.prune_tree_to_taxa <- function(tr, target_taxa, min_tips = 4L) {
  if (is.null(tr) || !inherits(tr, "phylo") || !requireNamespace("ape", quietly = TRUE)) return(NULL)
  avail <- tr$tip.label
  norm_avail <- if (exists(".normalize_public_packera_taxon", mode = "function")) .normalize_public_packera_taxon(avail) else trimws(gsub("_", " ", avail))
  tr_w <- tr; tr_w$tip.label <- norm_avail
  keep <- unique(norm_avail[tolower(norm_avail) %in% tolower(target_taxa)])
  if (length(keep) < min_tips && length(norm_avail) >= min_tips) {
    coph <- tryCatch(ape::cophenetic.phylo(tr_w), error = function(e) NULL)
    if (!is.null(coph) && length(keep) > 0L) {
      seed_t <- intersect(keep, rownames(coph))
      if (length(seed_t) > 0L) {
        d_vec <- apply(coph[seed_t, setdiff(colnames(coph), keep), drop = FALSE], 2L, min, na.rm = TRUE)
        keep <- unique(c(keep, names(sort(d_vec))[seq_len(min(length(d_vec), min_tips - length(keep)))]))
      }
    }
    if (length(keep) < min_tips) keep <- unique(c(keep, utils::head(setdiff(norm_avail, keep), min_tips - length(keep))))
  }
  if (length(keep) < 3L) return(NULL)
  tryCatch(ape::keep.tip(tr_w, intersect(keep, tr_w$tip.label)), error = function(e) NULL)
}

.compute_rf_norm <- function(tr1, tr2) {
  if (is.null(tr1) || is.null(tr2) || !requireNamespace("ape", quietly = TRUE)) return(NA_real_)
  sh <- intersect(tr1$tip.label, tr2$tip.label)
  if (length(sh) < 4L) return(NA_real_)
  t1 <- tryCatch(ape::unroot(ape::keep.tip(tr1, sh)), error = function(e) NULL)
  t2 <- tryCatch(ape::unroot(ape::keep.tip(tr2, sh)), error = function(e) NULL)
  if (is.null(t1) || is.null(t2)) return(NA_real_)
  rf_raw <- tryCatch(as.numeric(ape::dist.topo(t1, t2, method = "PH85")), error = function(e) NA_real_)
  denom <- 2.0 * (length(sh) - 3.0)
  if (is.finite(rf_raw) && denom > 0) round(min(1.0, max(0.0, rf_raw / denom)), 4) else NA_real_
}

.dna_dist_and_pcoa <- function(fa_path, tip_taxa_map = NULL) {
  if (!nzchar(fa_path) || !file.exists(fa_path) || !requireNamespace("ape", quietly = TRUE)) return(list(pco = data.frame(), dmat = NULL, comp = data.frame()))
  dna_fast <- tryCatch(ape::read.dna(fa_path, format = "fasta", as.matrix = TRUE), error = function(e) NULL)
  if (!is.null(dna_fast) && is.matrix(dna_fast) && nrow(dna_fast) >= 3L && ncol(dna_fast) >= 20L) {
    hdrs <- rownames(dna_fast)
    raw_m <- unclass(dna_fast)
    acgt_b <- as.raw(c(0x88, 0x48, 0x28, 0x18))
    is_acgt <- matrix(raw_m %in% acgt_b, nrow = nrow(raw_m), ncol = ncol(raw_m))
    comp <- data.frame(
      tip = hdrs, taxon = if (exists(".normalize_public_packera_taxon", mode = "function")) .normalize_public_packera_taxon(hdrs) else hdrs,
      site_completeness = rowMeans(is_acgt),
      informative_density = vapply(seq_len(nrow(raw_m)), function(ri) length(unique(raw_m[ri, ])) / 4.0, numeric(1L)),
      stringsAsFactors = FALSE
    )
    d_mat <- tryCatch(as.matrix(ape::dist.dna(dna_fast, model = "K80", pairwise.deletion = TRUE)), error = function(e) NULL)
    if (is.null(d_mat) || any(!is.finite(d_mat))) d_mat <- tryCatch(as.matrix(ape::dist.dna(dna_fast, model = "raw", pairwise.deletion = TRUE)), error = function(e) NULL)
    if (!is.null(d_mat)) {
      d_mat[!is.finite(d_mat)] <- 0.25; diag(d_mat) <- 0.0
      pco_df <- data.frame()
      if (nrow(d_mat) >= 3L && sum(d_mat > 0, na.rm = TRUE) > 0L) {
        fit <- tryCatch(stats::cmdscale(stats::as.dist(d_mat), k = 2L, eig = TRUE), error = function(e) NULL)
        if (!is.null(fit) && ncol(fit$points) >= 1L) {
          ep <- pmax(0.0, fit$eig); pct <- if (sum(ep) > 0) 100.0 * ep / sum(ep) else c(50.0, 50.0)
          pco_df <- data.frame(id = hdrs, taxon = comp$taxon, PCo1 = fit$points[, 1L], PCo2 = if (ncol(fit$points) >= 2L) fit$points[, 2L] else 0.0, eig1 = pct[1L], eig2 = pct[min(2L, length(pct))], stringsAsFactors = FALSE)
        }
      }
      return(list(pco = pco_df, dmat = d_mat, comp = comp, dna_bin = dna_fast, taxon = comp$taxon))
    }
  }
  fdf <- .read_fasta_named(fa_path)
  if (nrow(fdf) < 3L) return(list(pco = data.frame(), dmat = NULL, comp = data.frame()))
  lens <- nchar(fdf$seq); w <- min(lens)
  if (w < 20L) return(list(pco = data.frame(), dmat = NULL, comp = data.frame()))
  seqs <- substr(toupper(fdf$seq), 1L, w)
  comp <- data.frame(
    tip = fdf$header, taxon = if (exists(".normalize_public_packera_taxon", mode = "function")) .normalize_public_packera_taxon(fdf$header) else fdf$header,
    site_completeness = vapply(seqs, function(s) mean(strsplit(s, "", fixed = TRUE)[[1L]] %in% c("A", "C", "G", "T")), numeric(1)),
    informative_density = vapply(seqs, function(s) length(unique(strsplit(s, "", fixed = TRUE)[[1L]])) / 4.0, numeric(1)),
    stringsAsFactors = FALSE
  )
  ch_mat <- do.call(rbind, strsplit(tolower(seqs), "", fixed = TRUE))
  rownames(ch_mat) <- fdf$header
  d_mat <- tryCatch(as.matrix(ape::dist.dna(ape::as.DNAbin(ch_mat), model = "K80", pairwise.deletion = TRUE)), error = function(e) NULL)
  if (is.null(d_mat) || any(!is.finite(d_mat))) {
    n <- nrow(ch_mat); d_mat <- matrix(0.0, n, n, dimnames = list(fdf$header, fdf$header))
    for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
      ok <- ch_mat[i, ] %in% c("a", "c", "g", "t") & ch_mat[j, ] %in% c("a", "c", "g", "t")
      d_v <- if (any(ok)) mean(ch_mat[i, ok] != ch_mat[j, ok]) else 0.25
      d_mat[i, j] <- d_mat[j, i] <- d_v
    }
  }
  pco_df <- data.frame()
  if (nrow(d_mat) >= 3L && sum(d_mat > 0, na.rm = TRUE) > 0L) {
    fit <- tryCatch(stats::cmdscale(stats::as.dist(d_mat), k = 2L, eig = TRUE), error = function(e) NULL)
    if (!is.null(fit) && ncol(fit$points) >= 1L) {
      ep <- pmax(0.0, fit$eig); pct <- if (sum(ep) > 0) 100.0 * ep / sum(ep) else c(50.0, 50.0)
      pco_df <- data.frame(
        id = fdf$header, taxon = comp$taxon, PCo1 = fit$points[, 1L],
        PCo2 = if (ncol(fit$points) >= 2L) fit$points[, 2L] else 0.0,
        eig1 = pct[1L], eig2 = pct[min(2L, length(pct))], stringsAsFactors = FALSE
      )
    }
  }
  list(pco = pco_df, dmat = d_mat, comp = comp, dna_bin = ape::as.DNAbin(ch_mat), taxon = comp$taxon)
}

.build_bionj_boot <- function(dna_obj) {
  if (is.null(dna_obj$dmat) || nrow(dna_obj$dmat) < 3L || !requireNamespace("ape", quietly = TRUE)) return(NULL)
  tr <- tryCatch(ape::bionj(stats::as.dist(dna_obj$dmat)), error = function(e) NULL)
  if (is.null(tr)) tr <- tryCatch(ape::nj(stats::as.dist(dna_obj$dmat)), error = function(e) NULL)
  if (is.null(tr)) return(NULL)
  tr$edge.length[!is.finite(tr$edge.length) | tr$edge.length < 0] <- 0.0
  db <- dna_obj$dna_bin; ns_b <- if (!is.null(db) && is.matrix(db)) ncol(db) else 0L
  bp <- if (ns_b >= 4L) tryCatch({
    im <- matrix(sample.int(ns_b, 200L * ns_b, replace = TRUE), nrow = ns_b, ncol = 200L)
    nw_b <- if (exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, 200L) else 1L
    eb <- function(b) tryCatch(ape::bionj(ape::dist.dna(db[, im[, b], drop = FALSE], model = "K80", pairwise.deletion = TRUE)), error = function(e) NULL)
    bs_t <- Filter(function(x) inherits(x, "phylo"), if (nw_b > 1L) plantmatics_par_lapply(seq_len(200L), eb, mc.cores = nw_b) else lapply(seq_len(200L), eb))
    if (length(bs_t) >= 10L) ape::prop.clades(tr, bs_t, rooted = ape::is.rooted(tr)) else NULL
  }, error = function(e) NULL) else NULL
  if (!is.null(bp) && length(bp) == tr$Nnode) tr$node.label <- as.character(round(100.0 * bp / 200.0))
  tr$tip.label <- dna_obj$taxon
  tr
}

.canonicalize_assign_df <- function(df) {
  str_cols <- c("genetic_sample_id", "catalogNumber", "population_id", "geno_predicted_taxon", "genetic_cluster", "q_admixture_json",
                "geno_parent_1", "geno_parent_2", "nearest_tree_sister_taxon", "hybrid_generation_class", "coancestry_cluster",
                "f_branch_donor_taxon", "public_backbone_clade", "linkage_tier", "geno_linkage_tier", "marker_platform",
                "species_standardized", "public_plastome_match", "public_its_match", "waxy_lineage_match",
                "typified_basionym", "concept_synonymy_status")
  num_cols <- c("geno_posterior_prob", "geno_margin", "q_max", "patristic_dist_to_dubia", "replicate_pair_concordance",
                "hybrid_index_h", "interspecific_ancestry_q12", "geno_nearest_ref_dist", "f_branch_max", "snaq_gamma_minor", "coalescent_gdi",
                "bpp_introgression_bf", "mmrr_beta_ibd", "mmrr_beta_ibe", "mmrr_p_ibe", "public_phytop_ils_index", "public_phytop_ih_index")
  int_cols <- c("is_geno_admixed", "geno_quality_pass", "is_putative_novel_or_hybrid_query", "geno_coancestry_exclusive", "geno_open_set_rejected")
  if (!is.data.frame(df) || nrow(df) == 0L) {
    empty <- as.data.frame(stats::setNames(c(lapply(str_cols, function(x) character(0)), lapply(num_cols, function(x) numeric(0)), lapply(int_cols, function(x) integer(0))), c(str_cols, num_cols, int_cols)), stringsAsFactors = FALSE)
    return(empty)
  }
  for (c in str_cols) if (!(c %in% names(df))) df[[c]] <- NA_character_
  for (c in num_cols) if (!(c %in% names(df))) df[[c]] <- NA_real_
  for (c in int_cols) if (!(c %in% names(df))) df[[c]] <- NA_integer_
  if (!("geno_linkage_tier" %in% names(df)) || all(is.na(df$geno_linkage_tier))) df$geno_linkage_tier <- df$linkage_tier
  df
}

.sync_tier_outputs <- function(out_dir, tables_dir, files_map) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(files_map)) readr::write_csv(files_map[[nm]], file.path(out_dir, nm), na = "")
  if (nzchar(tables_dir) && normalizePath(tables_dir, mustWork = FALSE) != normalizePath(out_dir, mustWork = FALSE)) {
    dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
    for (nm in names(files_map)) readr::write_csv(files_map[[nm]], file.path(tables_dir, nm), na = "")
  }
}

run_step06_dynamic_public_tier <- function(tier_manifest, opts, raw_geno_dir, parsed_dir, out_dir, tables_dir, fig_dir, eff_db_ro) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  fig_only <- isTRUE(opts$figures_only)
  tm_src <- file.path(parsed_dir, "genomic_tier_manifest.json")
  if (!fig_only && file.exists(tm_src)) file.copy(tm_src, file.path(out_dir, "genomic_tier_manifest.json"), overwrite = TRUE)

  active_tier <- as.character(tier_manifest$active_genomic_tier)[1L]
  focal_std <- if (!is.null(tier_manifest$focal_taxon)) trimws(as.character(tier_manifest$focal_taxon)[1L]) else ""
  intra_mode <- isTRUE(tier_manifest$intraspecific_mode)
  active_taxa <- unique(c(focal_std, unlist(tier_manifest$complex_neighbors), unlist(tier_manifest$polarizing_sister_taxon), unlist(tier_manifest$outgroup_taxon)))
  active_taxa <- active_taxa[!is.na(active_taxa) & nzchar(trimws(active_taxa))]

  samples_csv <- file.path(parsed_dir, "parsed_genomic_samples.csv")
  samples_df <- if (file.exists(samples_csv) && file.info(samples_csv)$size > 2L) tryCatch(utils::read.csv(samples_csv, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
  skip_f6t_pre <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""))), "1")
  t_ckey <- if (!fig_only && !isTRUE(opts$demo) && exists("compute_step06_phylo_cache_key_r", mode = "function")) {
    la_f <- unlist(tier_manifest$locus_alignments, use.names = FALSE)
    compute_step06_phylo_cache_key_r(samples_df, parsed_dir = parsed_dir, raw_geno_dir = raw_geno_dir, active_tier = active_tier, focal_taxon = focal_std, intraspecific_mode = intra_mode, extra_taxa = active_taxa, extra_files = c(as.character(la_f), sort(list.files(parsed_dir, pattern = "^public_locus_alignment_.*\\.fasta$", full.names = TRUE))))
  } else NULL
  if (isTRUE(skip_f6t_pre) && !is.null(t_ckey) && exists("try_restore_step06_phylo_cache_r", mode = "function")) {
    tc_hit <- try_restore_step06_phylo_cache_r(t_ckey, out_dir = out_dir, tables_dir = tables_dir, raw_geno_dir = raw_geno_dir, run_id = opts[["run-id"]], db_path = eff_db_ro, vouchers_csv = if (!is.null(opts$vouchers)) opts$vouchers else "", focal_taxon = focal_std, run_v_taxa = active_taxa, demo = isTRUE(opts$demo))
    if (!is.null(tc_hit) && isTRUE(tc_hit$hit)) return(invisible(tc_hit$assign_df))
  }
  sql_ctx <- .query_cytology_and_morph_sqlite(eff_db_ro, opts[["run-id"]])
  pub_eval <- if (fig_only && file.exists(file.path(out_dir, "public_backbone_concordance.csv"))) {
    list(
      backbone = load_public_packera_backbone(raw_geno_dir),
      concordance_df = utils::read.csv(file.path(out_dir, "public_backbone_concordance.csv"), stringsAsFactors = FALSE),
      placement_df = if (file.exists(file.path(out_dir, "public_organellar_placement.csv"))) utils::read.csv(file.path(out_dir, "public_organellar_placement.csv"), stringsAsFactors = FALSE) else data.frame(),
      rogue_audit_df = if (file.exists(file.path(out_dir, "public_genbank_rogue_audit.csv"))) utils::read.csv(file.path(out_dir, "public_genbank_rogue_audit.csv"), stringsAsFactors = FALSE) else data.frame()
    )
  } else evaluate_public_backbone_and_organellar(samples_df, raw_geno_dir, out_dir, extra_taxa = active_taxa, parsed_dir = parsed_dir)
  bb <- pub_eval$backbone

  fig_a <- .resolve_first_nonempty(opts[["figure-a"]], file.path(fig_dir, "fig06a_genomic_pcoa_tree_concordance.png"))
  fig_b <- .resolve_first_nonempty(opts[["figure-b"]], file.path(fig_dir, "fig06b_reticulation_gdi_landscape.png"))
  fig_c <- .resolve_first_nonempty(opts[["figure-c"]], file.path(fig_dir, "fig06c_cytonuclear_paralog_cytotype_audit.png"))

  gdi_df <- .empty_gdi_df_tier()
  svdq_df <- data.frame(quartet_id = character(0), best_split = character(0), quartet_support = numeric(0), stringsAsFactors = FALSE)
  model_sel_df <- data.frame()
  gap_ratio <- NA_real_; mono_status <- NA_character_; gap_flag <- 0L
  payload <- list(
    focal_taxon = focal_std, intraspecific_mode = intra_mode, active_taxa = active_taxa,
    concordance_df = pub_eval$concordance_df, placement_df = pub_eval$placement_df, rogue_audit_df = pub_eval$rogue_audit_df,
    cyto_summary_df = sql_ctx$summary, cyto_records_df = sql_ctx$records, parsed_dir = parsed_dir, out_dir = out_dir
  )

  assign_df <- .canonicalize_assign_df(samples_df)
  if (nrow(assign_df) > 0L && nrow(pub_eval$concordance_df) > 0L) {
    mc <- match(assign_df$species_standardized, pub_eval$concordance_df$taxon)
    ok_c <- !is.na(mc)
    assign_df$public_backbone_clade[ok_c] <- pub_eval$concordance_df$public_backbone_clade[mc[ok_c]]
    assign_df$public_phytop_ils_index[ok_c] <- pub_eval$concordance_df$public_phytop_ils_index[mc[ok_c]]
    assign_df$public_phytop_ih_index[ok_c] <- pub_eval$concordance_df$public_phytop_ih_index[mc[ok_c]]
  }
  if (nrow(assign_df) > 0L && ("sparse_nextrad_pred_taxon" %in% names(assign_df))) {
    sp_nx <- which(!is.na(assign_df$role_in_run) & assign_df$role_in_run == "sparse_nextrad_g1")
    if (length(sp_nx) > 0L) {
      assign_df$geno_predicted_taxon[sp_nx] <- as.character(assign_df$sparse_nextrad_pred_taxon[sp_nx])
      assign_df$geno_posterior_prob[sp_nx] <- suppressWarnings(as.numeric(assign_df$sparse_nextrad_prob[sp_nx]))
      has_cat_sp <- !is.na(assign_df$catalogNumber[sp_nx]) & nzchar(trimws(as.character(assign_df$catalogNumber[sp_nx])))
      if (any(has_cat_sp)) {
        assign_df$linkage_tier[sp_nx[has_cat_sp]] <- "G1_Direct_Voucher"
        assign_df$geno_linkage_tier[sp_nx[has_cat_sp]] <- "G1_Direct_Voucher"
      }
      if (any(!has_cat_sp)) {
        assign_df$geno_linkage_tier[sp_nx[!has_cat_sp]] <- assign_df$linkage_tier[sp_nx[!has_cat_sp]]
      }
    }
  }

  py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
  coal_py <- "plantmatics/genomics/coalescent/step06_coalescent_delimitation.py"

  if (identical(active_tier, "Tier_2_Public_HybSeq")) {
    sm_fa <- if (!is.null(tier_manifest$locus_alignments$hybseq_supermatrix)) as.character(tier_manifest$locus_alignments$hybseq_supermatrix) else file.path(parsed_dir, "hybseq_scoped_supermatrix.fasta")
    has_real_sm <- exists("is_genuine_dna_fasta_r", mode = "function") && is_genuine_dna_fasta_r(sm_fa)
    sm_min_n <- 0L
    if (has_real_sm) {
      dna_chk <- .dna_dist_and_pcoa(sm_fa)
      tx_cnts <- if (length(dna_chk$taxon) > 0L) table(dna_chk$taxon[nzchar(dna_chk$taxon)]) else integer(0)
      sm_min_n <- if (sum(tx_cnts >= 3L) >= 2L) 3L else 0L
    } else dna_chk <- list(pco = data.frame(), dmat = NULL, comp = data.frame())
    if (!fig_only && has_real_sm && sm_min_n >= 3L && nzchar(py_bin) && file.exists(coal_py)) {
      tryCatch(system2(py_bin, c(shQuote(coal_py), "--genomics-dir", shQuote(raw_geno_dir), "--out-dir", shQuote(out_dir), "--parsed-samples", shQuote(samples_csv), "--alignment-file", shQuote(sm_fa), "--gdi-source", "hybseq_supermatrix_msc", "--n-boot", "100"), stdout = TRUE, stderr = TRUE), error = function(e) NULL)
    }
    if (has_real_sm && sm_min_n >= 3L && file.exists(file.path(out_dir, "coalescent_gdi_delimitation.csv"))) {
      gdi_df <- utils::read.csv(file.path(out_dir, "coalescent_gdi_delimitation.csv"), stringsAsFactors = FALSE)
      if (nrow(gdi_df) > 0L && exists(".normalize_public_packera_taxon", mode = "function")) {
        gdi_df$taxon <- .normalize_public_packera_taxon(gdi_df$taxon)
        if ("nearest_sister_taxon" %in% names(gdi_df)) gdi_df$nearest_sister_taxon <- .normalize_public_packera_taxon(gdi_df$nearest_sister_taxon)
      }
      if (!("gdi_source" %in% names(gdi_df)) && nrow(gdi_df) > 0L) gdi_df$gdi_source <- "hybseq_supermatrix_msc"
    } else {
      gdi_df <- .empty_gdi_df_tier(if (has_real_sm) "hybseq_insufficient_replicates_lt3" else "hybseq_tree_only_no_dna_supermatrix")
    }
    if (has_real_sm && file.exists(file.path(out_dir, "svdquartets_support.csv"))) svdq_df <- utils::read.csv(file.path(out_dir, "svdquartets_support.csv"), stringsAsFactors = FALSE)
    dna_o <- dna_chk
    tr_ap3 <- NULL
    qcf_cached <- file.path(out_dir, "quartet_concordance_factors_hybseq.csv")
    if (fig_only && file.exists(qcf_cached)) {
      qcf_df_ro <- utils::read.csv(qcf_cached, stringsAsFactors = FALSE)
      payload$hybseq_qcf_df <- qcf_df_ro
      if (nrow(svdq_df) == 0L) svdq_df <- qcf_df_ro
    } else {
      gt_info <- if (exists("load_dryad_gene_trees", mode = "function")) load_dryad_gene_trees(raw_geno_dir) else list(trees = list(), n_trees = 0L)
      if (gt_info$n_trees >= 3L && exists("compute_genetree_quartet_concordance", mode = "function")) {
        qcf_res <- compute_genetree_quartet_concordance(gt_info$trees, active_taxa)
        if (nrow(qcf_res$qcf_df) > 0L) {
          if (!fig_only) readr::write_csv(qcf_res$qcf_df, qcf_cached, na = "")
          if (nrow(svdq_df) == 0L) svdq_df <- qcf_res$qcf_df
        }
        payload$norm_quartet_score <- qcf_res$norm_quartet_score
        payload$hybseq_qcf_df <- qcf_res$qcf_df
        if (!fig_only && exists("infer_astral_pro3_species_tree", mode = "function")) tr_ap3 <- infer_astral_pro3_species_tree(gt_info$trees, active_taxa)
        payload$astral_pro3_tree <- tr_ap3
      }
    }
    tr_nuc <- .prune_tree_to_taxa(tr_ap3 %||% bb$trees$MO %||% bb$trees$ASTRALPro %||% bb$trees$wASTRAL, active_taxa)
    tr_pl <- .prune_tree_to_taxa(bb$trees$plastome111, active_taxa)
    tr_rt <- if (length(bb$reltime_trees) > 0L) .prune_tree_to_taxa(bb$reltime_trees[[1L]], active_taxa) else NULL
    if (nrow(assign_df) > 0L) {
      hyb_i <- which(assign_df$marker_platform == "HybSeq_TargetCapture")
      if (length(hyb_i) > 0L) {
        assign_df$geno_predicted_taxon[hyb_i] <- NA_character_
        assign_df$geno_posterior_prob[hyb_i] <- NA_real_
        assign_df$linkage_tier[hyb_i] <- ifelse(is.na(assign_df$catalogNumber[hyb_i]) | !nzchar(trimws(assign_df$catalogNumber[hyb_i])), "G4_Ungeoreferenced_Tip", "G3_Public_HybSeq_NonMutating")
        assign_df$geno_linkage_tier[hyb_i] <- assign_df$linkage_tier[hyb_i]
        assign_df$geno_quality_pass[hyb_i] <- 1L
      }
      g1_keep_t2 <- assign_df[assign_df$linkage_tier %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy") & !(assign_df$marker_platform %in% c("HybSeq_TargetCapture", "Sanger_Barcode")), , drop = FALSE]
      persist_fn <- if (exists("persist_step06_to_sqlite", mode = "function")) persist_step06_to_sqlite else if (exists("persist_step06_genomics_to_sqlite", mode = "function")) persist_step06_genomics_to_sqlite else NULL
      if (!isTRUE(opts$demo) && nrow(g1_keep_t2) > 0L && !is.null(persist_fn)) {
        tryCatch(persist_fn(g1_keep_t2, run_id = opts[["run-id"]], db_path = if (nzchar(eff_db_ro)) eff_db_ro else NULL, demo = FALSE), error = function(e) NULL)
      }
    }
    payload$tree_primary <- tr_nuc; payload$tree_secondary <- tr_pl; payload$reltime_tree <- tr_rt
    payload$rf_norm <- .compute_rf_norm(tr_nuc, tr_pl); payload$pco_df <- dna_o$pco; payload$completeness_df <- dna_o$comp
    payload$gdi_df <- gdi_df; payload$svdq_df <- svdq_df
  } else if (identical(active_tier, "Tier_3_Public_MultiLocus")) {
    loc_files <- sort(list.files(parsed_dir, pattern = "^public_locus_alignment_.*\\.fasta$", full.names = TRUE))
    trees_loc <- list(); b_rows <- list(); dxy_rows <- list(); mono_rows <- list(); pco_all <- data.frame(); mod_rows <- list()
    eval_loc <- function(li) {
      lf <- loc_files[li]; set.seed(202611L + as.integer(li))
      loc_nm <- sub("^public_locus_alignment_(.*)\\.fasta$", "\\1", basename(lf))
      dna_o <- .dna_dist_and_pcoa(lf); tr_b <- .build_bionj_boot(dna_o)
      bl <- list(); dl <- list(); ml <- list(); ms <- NA_character_
      if (!is.null(dna_o$dmat)) {
        txs <- dna_o$taxon; ut <- sort(unique(txs)); dm <- dna_o$dmat
        for (tx in ut) {
          i_tx <- which(txs == tx); o_tx <- which(txs != tx)
          i_pi <- if (length(i_tx) >= 2L) max(dm[i_tx, i_tx][upper.tri(dm[i_tx, i_tx])], na.rm = TRUE) else 0.0
          min_d <- if (length(o_tx) > 0L) min(dm[i_tx, o_tx], na.rm = TRUE) else NA_real_
          excl <- if (length(i_tx) >= 2L && !is.null(tr_b) && isTRUE(tryCatch(ape::is.monophyletic(tr_b, tips = which(tr_b$tip.label == tx)), error = function(e) FALSE))) 1.0 else 0.0
          m_st <- if (length(i_tx) < 2L) "Singleton_Tip" else if (excl == 1.0) "Monophyletic" else if (is.finite(min_d) && min_d <= 1e-6) "Polyphyletic_Shared_Haplotype" else "Paraphyletic_Nested"
          if (nzchar(focal_std) && tolower(tx) == tolower(focal_std)) ms <- m_st
          bl[[length(bl) + 1L]] <- data.frame(locus = loc_nm, taxon = tx, intra_pi = i_pi, min_inter_dxy = min_d, barcode_gap_ratio = if (is.finite(min_d)) min_d / max(1e-4, i_pi) else NA_real_, n_seqs = length(i_tx), exclusivity_rate = excl, stringsAsFactors = FALSE)
          ml[[length(ml) + 1L]] <- data.frame(sample_or_acc = tx, locus = loc_nm, taxon = tx, monophyly_status = m_st, covered = 1L, stringsAsFactors = FALSE)
        }
        for (a in ut) for (b in ut) if (a <= b) dl[[length(dl) + 1L]] <- data.frame(taxon_a = a, taxon_b = b, mean_dxy = mean(dm[txs == a, txs == b], na.rm = TRUE), locus = loc_nm, stringsAsFactors = FALSE)
      }
      list(loc_nm = loc_nm, tr = tr_b, pco = dna_o$pco, b = bl, d = dl, m = ml, ms = ms, has_dna = !is.null(dna_o$dmat) && is.matrix(dna_o$dmat) && nrow(dna_o$dmat) >= 3L)
    }
    nw_l <- if (length(loc_files) > 6L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(loc_files)) else 1L
    loc_outs <- if (nw_l > 1L) plantmatics_par_lapply(seq_along(loc_files), eval_loc, mc.cores = nw_l) else lapply(seq_along(loc_files), eval_loc)
    for (lo in loc_outs) {
      trees_loc[[lo$loc_nm]] <- lo$tr; if (nrow(pco_all) == 0L && nrow(lo$pco) > 0L) pco_all <- lo$pco
      if (!is.na(lo$ms)) mono_status <- lo$ms; b_rows <- c(b_rows, lo$b); dxy_rows <- c(dxy_rows, lo$d); mono_rows <- c(mono_rows, lo$m)
    }
    barcode_df <- if (length(b_rows) > 0L) do.call(rbind, b_rows) else data.frame()
    if (nrow(barcode_df) > 0L && nzchar(focal_std) && any(tolower(barcode_df$taxon) == tolower(focal_std))) {
      fb <- barcode_df[tolower(barcode_df$taxon) == tolower(focal_std), , drop = FALSE]
      gap_ratio <- round(stats::median(fb$barcode_gap_ratio, na.rm = TRUE), 4)
    }
    gdi_df <- .empty_gdi_df_tier("retired_sanger_barcodes_tier3")
    if (nrow(assign_df) > 0L) {
      sb_i <- which(assign_df$marker_platform == "Sanger_Barcode")
      if (length(sb_i) > 0L) {
        assign_df$geno_predicted_taxon[sb_i] <- NA_character_; assign_df$geno_posterior_prob[sb_i] <- NA_real_
        assign_df$linkage_tier[sb_i] <- ifelse(is.na(assign_df$catalogNumber[sb_i]) | !nzchar(assign_df$catalogNumber[sb_i]), "G4_Ungeoreferenced_Tip", "G3_Public_Sanger_NonMutating")
        assign_df$geno_linkage_tier[sb_i] <- assign_df$linkage_tier[sb_i]
        pl_loc <- ifelse(!is.na(assign_df$public_its_match[sb_i]), "its",
                         ifelse(!is.na(assign_df$public_plastome_match[sb_i]), "plastid",
                                ifelse(!is.na(assign_df$waxy_lineage_match[sb_i]), "waxy", "barcode")))
        pl_new <- data.frame(
          genetic_sample_id = assign_df$genetic_sample_id[sb_i], locus = pl_loc,
          best_match_taxon = assign_df$species_standardized[sb_i], best_ref_header = assign_df$genetic_sample_id[sb_i],
          ref_source_file = "public_sanger_direct_accession", ref_panel_tier = "sanger_direct",
          n_shared_11mers = NA_integer_, kmer_containment = NA_real_, kmer_jaccard = NA_real_,
          homologous_identity = NA_real_, homologous_overlap_bp = NA_integer_,
          focal_in_ref_panel = 1L, delta_over_conspecific = NA_real_,
          containment_gate_pass = 1L, stringsAsFactors = FALSE
        )
        for (mc_p in setdiff(names(pl_new), names(pub_eval$placement_df))) pub_eval$placement_df[[mc_p]] <- pl_new[[mc_p]][0L]
        for (mc_p in setdiff(names(pub_eval$placement_df), names(pl_new))) pl_new[[mc_p]] <- pub_eval$placement_df[[mc_p]][0L]
        pub_eval$placement_df <- unique(rbind(pub_eval$placement_df, pl_new[, names(pub_eval$placement_df), drop = FALSE]))
        if (!fig_only) readr::write_csv(pub_eval$placement_df, file.path(out_dir, "public_organellar_placement.csv"), na = "")
      }
      g1_keep <- assign_df[assign_df$linkage_tier %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy") & !(assign_df$marker_platform %in% c("HybSeq_TargetCapture", "Sanger_Barcode")), , drop = FALSE]
      persist_fn3 <- if (exists("persist_step06_to_sqlite", mode = "function")) persist_step06_to_sqlite else if (exists("persist_step06_genomics_to_sqlite", mode = "function")) persist_step06_genomics_to_sqlite else NULL
      if (!isTRUE(opts$demo) && nrow(g1_keep) > 0L && !is.null(persist_fn3)) {
        tryCatch(persist_fn3(g1_keep, run_id = opts[["run-id"]], db_path = if (nzchar(eff_db_ro)) eff_db_ro else NULL, demo = FALSE), error = function(e) NULL)
      }
    }
    if (file.exists(file.path(out_dir, "substitution_model_selection.csv"))) model_sel_df <- utils::read.csv(file.path(out_dir, "substitution_model_selection.csv"), stringsAsFactors = FALSE)
    payload$pco_df <- pco_all; payload$tree_primary <- trees_loc[["its_ets"]] %||% (if (length(trees_loc) > 0L) trees_loc[[1L]] else NULL)
    payload$tree_secondary <- trees_loc[["plastomes_and_cpdna"]] %||% trees_loc[["waxy_nuclear"]] %||% trees_loc[["bold_barcodes"]]
    payload$barcode_df <- barcode_df; payload$dxy_df <- if (length(dxy_rows) > 0L) do.call(rbind, dxy_rows) else data.frame()
    payload$monophyly_df <- if (length(mono_rows) > 0L) do.call(rbind, mono_rows) else data.frame()
    payload$model_sel_df <- model_sel_df; payload$placement_df <- pub_eval$placement_df
    v_df <- if (!is.null(opts$vouchers) && nzchar(opts$vouchers) && file.exists(opts$vouchers)) tryCatch(utils::read.csv(opts$vouchers, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
    if (nrow(v_df) > 0L && all(c("decimalLatitude", "decimalLongitude") %in% names(v_df))) payload$geo_df <- data.frame(taxon = v_df$species_standardized, decimalLatitude = v_df$decimalLatitude, decimalLongitude = v_df$decimalLongitude, stringsAsFactors = FALSE)
  } else {
    gap_flag <- 1L
    v_df <- if (!is.null(opts$vouchers) && nzchar(opts$vouchers) && file.exists(opts$vouchers)) tryCatch(utils::read.csv(opts$vouchers, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
    payload$tree_primary <- .prune_tree_to_taxa(bb$trees$MO %||% bb$trees$ASTRALPro, active_taxa)
    payload$tree_secondary <- .prune_tree_to_taxa(bb$trees$plastome111, active_taxa)
    payload$coverage_matrix_df <- expand.grid(taxon = active_taxa, modality = c("Morph", "Eco_RF", "Cytology_2n", "Public_DNA", "NextRAD"), stringsAsFactors = FALSE)
    v_sp_ok <- if (nrow(v_df) > 0L && "species_standardized" %in% names(v_df)) unique(as.character(v_df$species_standardized)) else character(0)
    geo_sp_ok <- if (nrow(v_df) > 0L && all(c("species_standardized", "decimalLatitude", "decimalLongitude") %in% names(v_df))) {
      unique(as.character(v_df$species_standardized[is.finite(suppressWarnings(as.numeric(v_df$decimalLatitude))) & is.finite(suppressWarnings(as.numeric(v_df$decimalLongitude)))]))
    } else character(0)
    pub_sp_ok <- if (nrow(pub_eval$concordance_df) > 0L && "taxon" %in% names(pub_eval$concordance_df)) {
      cdf_p <- pub_eval$concordance_df; in_m <- if ("in_mo_backbone" %in% names(cdf_p)) as.logical(cdf_p$in_mo_backbone) else rep(TRUE, nrow(cdf_p)); in_a <- if ("in_astralpro_backbone" %in% names(cdf_p)) as.logical(cdf_p$in_astralpro_backbone) else rep(FALSE, nrow(cdf_p))
      unique(as.character(cdf_p$taxon[(!is.na(in_m) & in_m) | (!is.na(in_a) & in_a)]))
    } else character(0)
    nx_sp_ok <- if (nrow(assign_df) > 0L && "marker_platform" %in% names(assign_df)) unique(as.character(assign_df$species_standardized[assign_df$marker_platform %in% c("nextRAD", "ddRAD", "PacBio_HiFi")])) else character(0)
    payload$coverage_matrix_df$present_frac <- mapply(function(tx, md) {
      if (md == "Cytology_2n") as.numeric(tx %in% sql_ctx$summary$species_standardized)
      else if (md == "Morph") as.numeric(tx %in% v_sp_ok)
      else if (md == "Eco_RF") as.numeric(tx %in% geo_sp_ok)
      else if (md == "Public_DNA") as.numeric(tx %in% pub_sp_ok)
      else as.numeric(tx %in% nx_sp_ok)
    }, payload$coverage_matrix_df$taxon, payload$coverage_matrix_df$modality)
    if (exists("build_tier4_morph_eco_affinity_df", mode = "function")) payload$morph_eco_dist_df <- build_tier4_morph_eco_affinity_df(.resolve_first_nonempty(opts[["tables-dir"]], if (nzchar(tables_dir)) tables_dir else if (!is.null(opts$vouchers) && nzchar(opts$vouchers)) dirname(opts$vouchers) else ""), focal_std, active_taxa)
    if (exists("build_tier4_cyto_geo_df", mode = "function")) payload$cyto_geo_df <- build_tier4_cyto_geo_df(v_df, sql_ctx$summary, active_taxa)
  }

  v_gap_df <- if (!is.null(opts$vouchers) && nzchar(opts$vouchers) && file.exists(opts$vouchers)) tryCatch(utils::read.csv(opts$vouchers, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
  bs_cats <- if (!is.null(tier_manifest$biosample_linked_vouchers)) as.character(unlist(tier_manifest$biosample_linked_vouchers)) else character(0)
  gap_recs <- if (exists("build_genomic_sampling_gap_recommendations", mode = "function")) {
    build_genomic_sampling_gap_recommendations(v_gap_df, assign_df = assign_df, sql_morph_df = sql_ctx$morph, focal_std = focal_std, active_taxa = active_taxa, biosample_cats = bs_cats)
  } else data.frame()
  payload$gap_recs_df <- gap_recs

  n_foc <- if (nzchar(focal_std) && nrow(assign_df) > 0L) sum(tolower(assign_df$species_standardized) == tolower(focal_std), na.rm = TRUE) else nrow(assign_df)
  metrics_df <- .align_metrics_df_tier(active_tier, focal_std, nrow(samples_df), sum(assign_df$geno_quality_pass == 1L, na.rm = TRUE), sum(assign_df$geno_quality_pass == 1L, na.rm = TRUE), 0L, 0L, n_foc, gap_ratio, mono_status, gap_flag)
  clade_df <- data.frame(species_standardized = character(0), n_tips = integer(0), mean_intra_patristic = numeric(0), min_inter_patristic = numeric(0), nearest_sister_taxon = character(0), is_monophyletic = logical(0), stringsAsFactors = FALSE)
  sync_map <- list(
    "genomic_assignments.csv" = assign_df, "genomic_model_metrics.csv" = metrics_df, "coalescent_gdi_delimitation.csv" = gdi_df,
    "genomic_clade_cohesion_summary.csv" = clade_df, "public_backbone_concordance.csv" = pub_eval$concordance_df,
    "public_organellar_placement.csv" = pub_eval$placement_df, "public_genbank_rogue_audit.csv" = pub_eval$rogue_audit_df,
    "genomic_sampling_gap_recommendations.csv" = gap_recs
  )
  if (is.data.frame(pub_eval$patristic_matrix_df) && nrow(pub_eval$patristic_matrix_df) >= 2L) sync_map[["public_backbone_patristic_matrix.csv"]] <- pub_eval$patristic_matrix_df
  if (!fig_only) {
    .sync_tier_outputs(out_dir, tables_dir, sync_map)
    if (!is.null(t_ckey) && exists("save_step06_phylo_cache_r", mode = "function")) {
      g1_persist_c <- if (nrow(assign_df) > 0L) assign_df[assign_df$linkage_tier %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy") & !(assign_df$marker_platform %in% c("HybSeq_TargetCapture", "Sanger_Barcode")), , drop = FALSE] else NULL
      save_step06_phylo_cache_r(t_ckey, out_dir = out_dir, persist_df = g1_persist_c, raw_geno_dir = raw_geno_dir, demo = isTRUE(opts$demo))
    }
  }
  skip_f6t <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""))), "1")
  if (!skip_f6t && exists("render_step06_tier_plates_png", mode = "function")) {
    render_step06_tier_plates_png(active_tier, fig_a, fig_b, fig_c, payload, db_path = eff_db_ro, run_id = opts[["run-id"]])
  }
  invisible(assign_df)
}
