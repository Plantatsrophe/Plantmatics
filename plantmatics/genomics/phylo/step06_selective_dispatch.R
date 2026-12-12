# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_selective_dispatch.R
# Selective Step 06 execution driven by `selected_analyses.json` so users run
# strictly the genetic analyses they chose across any imported marker format.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L && !is.na(a[1L]) && nzchar(trimws(as.character(a[1L])))) a else b

.s06_sel_src <- function(rel_path) {
  if (exists("plantmatics_source_once", mode = "function")) return(plantmatics_source_once(rel_path, optional = TRUE))
  if (file.exists(rel_path)) { source(rel_path); return(invisible(TRUE)) }
  invisible(FALSE)
}

if (!exists("compute_popgen_diversity_and_fst_r", mode = "function")) .s06_sel_src("plantmatics/genomics/phylo/step06_popgen_diversity_fst.R")
if (!exists("load_or_compute_marker_distance_r", mode = "function")) .s06_sel_src("plantmatics/genomics/phylo/step06_ssr_aflp_distance_utils.R")
if (!exists("run_single_locus_barcode_delim_r", mode = "function")) .s06_sel_src("plantmatics/genomics/phylo/step06_single_locus_delimitation.R")
if (!exists("render_step06_adaptive_plate_png", mode = "function")) .s06_sel_src("plantmatics/figures/eco_geno_plates/step06_adaptive_figures.R")

load_step06_genomics_plan_r <- function(plan_path) {
  if (is.null(plan_path) || !nzchar(trimws(as.character(plan_path))) || !file.exists(plan_path)) return(NULL)
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  tryCatch(jsonlite::fromJSON(plan_path, simplifyVector = TRUE), error = function(e) NULL)
}

is_step06_analysis_enabled_r <- function(plan, analysis_id) {
  if (is.null(plan) || is.null(plan$selected_analyses)) return(TRUE)
  as.character(analysis_id) %in% as.character(plan$selected_analyses)
}

run_step06_selective_pipeline_r <- function(plan_path, opts, parsed_dir, out_dir, tables_dir, fig_dir, eff_db_in) {
  plan <- load_step06_genomics_plan_r(plan_path)
  if (is.null(plan)) stop(sprintf("Could not load genomics plan JSON: %s", plan_path))
  sel <- as.character(plan$selected_analyses)
  params <- if (is.list(plan$parameters)) plan$parameters else list()

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (nzchar(tables_dir)) dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

  samples_csv <- file.path(parsed_dir, "parsed_genomic_samples.csv")
  dosage_tsv <- file.path(parsed_dir, "allele_dosage_matrix.tsv")
  aln_manifest <- file.path(parsed_dir, "alignments_manifest.json")
  pre_q_tsv <- file.path(parsed_dir, "precomputed_admixture_q.tsv")
  profile_json <- file.path(parsed_dir, "genetic_dataset_profile.json")
  prof <- if (file.exists(profile_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(profile_json, simplifyVector = TRUE), error = function(e) list()) else list()
  marker_type <- if (!is.null(prof$marker_types) && length(prof$marker_types) > 0L) as.character(prof$marker_types[1L]) else "snp"

  samples_df <- if (file.exists(samples_csv)) utils::read.csv(samples_csv, stringsAsFactors = FALSE) else data.frame()
  pass_df <- if (nrow(samples_df) > 0L && "geno_quality_pass" %in% names(samples_df)) {
    samples_df[!is.na(samples_df$geno_quality_pass) & as.integer(samples_df$geno_quality_pass) == 1L, , drop = FALSE]
  } else samples_df

  dos_mat <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  if (file.exists(dosage_tsv) && nrow(pass_df) > 0L) {
    ddf <- utils::read.delim(dosage_tsv, check.names = FALSE, stringsAsFactors = FALSE)
    ddf$genetic_sample_id <- as.character(ddf$genetic_sample_id)
    common <- intersect(as.character(pass_df$genetic_sample_id), ddf$genetic_sample_id)
    if (length(common) >= 2L) {
      pass_df <- pass_df[match(common, pass_df$genetic_sample_id), , drop = FALSE]
      dos_mat <- as.matrix(ddf[match(common, ddf$genetic_sample_id), setdiff(names(ddf), "genetic_sample_id"), drop = FALSE])
      storage.mode(dos_mat) <- "numeric"
      rownames(dos_mat) <- common
    }
  }

  executed <- character(0)
  skipped <- setdiff(c(
    "qc_missing_and_maf", "ld_thinning_contig", "distance_pcoa_pam", "popgen_diversity_fst",
    "admixture_k_ibd_gate", "loro_shrinkage_dapc_osr", "finerad_coancestry",
    "single_locus_barcode_delim", "hybrid_triangle_h_q12", "evolutionary_mode_engine",
    "landscape_mmrr_feems", "step07_congruence_export"
  ), sel)
  artifacts <- list()

  # 1. QC / Missingness & MAF filtering
  if (is_step06_analysis_enabled_r(plan, "qc_missing_and_maf") && ncol(dos_mat) > 0L) {
    qc_p <- if (is.list(params$qc_missing_and_maf)) params$qc_missing_and_maf else list()
    max_miss <- as.numeric(qc_p$max_missing_rate %||% 0.40)
    min_maf <- as.numeric(qc_p$min_maf %||% 0.0)
    l_miss <- colMeans(!is.finite(dos_mat))
    l_af <- colMeans(dos_mat, na.rm = TRUE)
    l_maf <- pmin(l_af, 1.0 - l_af)
    keep_l <- which((l_miss <= max_miss) & (is.finite(l_maf) & l_maf >= min_maf))
    if (length(keep_l) >= 2L) dos_mat <- dos_mat[, keep_l, drop = FALSE]
    executed <- c(executed, "qc_missing_and_maf")
  }

  # 2. LD thinning (1 SNP per contig)
  if (is_step06_analysis_enabled_r(plan, "ld_thinning_contig") && ncol(dos_mat) >= 10L && exists("thin_dosage_one_snp_per_contig", mode = "function")) {
    ld_res <- thin_dosage_one_snp_per_contig(dos_mat)
    dos_mat <- ld_res$dos_mat
    executed <- c(executed, "ld_thinning_contig")
  }

  # 3. Distance Matrix, PCoA & PAM
  d_mat <- NULL
  pco_df <- data.frame()
  if (is_step06_analysis_enabled_r(plan, "distance_pcoa_pam") && nrow(pass_df) >= 3L) {
    if (nrow(dos_mat) == 0L) {
      dos_stub <- matrix(0.0, nrow = nrow(pass_df), ncol = 0L, dimnames = list(as.character(pass_df$genetic_sample_id), character(0)))
      d_res <- load_or_compute_marker_distance_r(dos_stub, parsed_dir = parsed_dir, marker_type = marker_type)
    } else {
      d_res <- load_or_compute_marker_distance_r(dos_mat, parsed_dir = parsed_dir, marker_type = marker_type)
    }
    d_mat <- d_res$dist
    if (!is.null(d_mat) && nrow(d_mat) >= 3L && sum(d_mat > 0, na.rm = TRUE) > 0L) {
      k_pco <- min(5L, max(2L, nrow(d_mat) - 1L))
      fit <- stats::cmdscale(stats::as.dist(d_mat), k = k_pco, eig = TRUE)
      pts <- if (is.matrix(fit$points)) fit$points else matrix(0.0, nrow = nrow(d_mat), ncol = 2L)
      pco_df <- data.frame(
        genetic_sample_id = rownames(d_mat),
        species_standardized = as.character(pass_df$species_standardized[match(rownames(d_mat), pass_df$genetic_sample_id)]),
        PCo1 = pts[, 1L],
        PCo2 = if (ncol(pts) >= 2L) pts[, 2L] else 0.0,
        distance_metric = d_res$metric,
        stringsAsFactors = FALSE
      )
      utils::write.csv(pco_df, file.path(out_dir, "genomic_pcoa_coordinates.csv"), row.names = FALSE)
      artifacts$pcoa_df <- pco_df
    }
    executed <- c(executed, "distance_pcoa_pam")
  }

  # 4. Population Diversity, Hudson FST & AMOVA
  if (is_step06_analysis_enabled_r(plan, "popgen_diversity_fst") && ncol(dos_mat) >= 2L && nrow(pass_df) >= 4L) {
    pg_p <- if (is.list(params$popgen_diversity_fst)) params$popgen_diversity_fst else list()
    n_perm <- as.integer(pg_p$n_amova_perms %||% 199L)
    pg_res <- compute_popgen_diversity_and_fst_r(pass_df, dos_mat, n_amova_perms = n_perm)
    if (nrow(pg_res$diversity_df) > 0L) utils::write.csv(pg_res$diversity_df, file.path(out_dir, "popgen_diversity_summary.csv"), row.names = FALSE)
    if (nrow(pg_res$pairwise_fst_df) > 0L) utils::write.csv(pg_res$pairwise_fst_df, file.path(out_dir, "pairwise_hudson_fst.csv"), row.names = FALSE)
    if (nrow(pg_res$amova_df) > 0L) utils::write.csv(pg_res$amova_df, file.path(out_dir, "amova_summary.csv"), row.names = FALSE)
    artifacts$pairwise_fst_df <- pg_res$pairwise_fst_df
    executed <- c(executed, "popgen_diversity_fst")
  }

  # 5. Admixture K (or imported .Q matrix)
  q_mat <- NULL
  if (is_step06_analysis_enabled_r(plan, "admixture_k_ibd_gate")) {
    if (file.exists(pre_q_tsv)) {
      qdf <- utils::read.delim(pre_q_tsv, check.names = FALSE, stringsAsFactors = FALSE)
      if (nrow(qdf) >= 2L && ncol(qdf) >= 3L) {
        q_mat <- as.matrix(qdf[, -1L, drop = FALSE]); storage.mode(q_mat) <- "numeric"
        rownames(q_mat) <- as.character(qdf[[1L]])
      }
    } else if (ncol(dos_mat) >= 2L && nrow(dos_mat) >= 4L && exists("select_admixture_k_cross_entropy", mode = "function")) {
      adm_p <- if (is.list(params$admixture_k_ibd_gate)) params$admixture_k_ibd_gate else list()
      k_cap <- min(as.integer(adm_p$k_max %||% 6L), max(2L, nrow(dos_mat) - 1L))
      ce <- select_admixture_k_cross_entropy(dos_mat, d_mat = d_mat, k_max = k_cap, n_folds = 5L, seed = 202612L)
      q_mat <- ce$Q_opt
      rownames(q_mat) <- rownames(dos_mat)
      utils::write.csv(ce$table_df, file.path(out_dir, "admixture_k_model_selection.csv"), row.names = FALSE)
    }
    if (!is.null(q_mat)) {
      artifacts$q_mat <- q_mat
      executed <- c(executed, "admixture_k_ibd_gate")
    }
  }

  # 6. Single-Locus DNA Barcode Gap & ASAP Partitioning
  if (is_step06_analysis_enabled_r(plan, "single_locus_barcode_delim") && file.exists(aln_manifest)) {
    bg_p <- if (is.list(params$single_locus_barcode_delim)) params$single_locus_barcode_delim else list()
    bg_res <- run_single_locus_barcode_delim_r(aln_manifest, pass_df, model = as.character(bg_p$distance_model %||% "K80"))
    if (nrow(bg_res$locus_summary_df) > 0L) utils::write.csv(bg_res$locus_summary_df, file.path(out_dir, "barcode_gap_locus_summary.csv"), row.names = FALSE)
    if (nrow(bg_res$taxon_gap_df) > 0L) utils::write.csv(bg_res$taxon_gap_df, file.path(out_dir, "barcode_gap_taxon_summary.csv"), row.names = FALSE)
    if (nrow(bg_res$asap_clusters_df) > 0L) utils::write.csv(bg_res$asap_clusters_df, file.path(out_dir, "asap_distance_partitions.csv"), row.names = FALSE)
    artifacts$taxon_gap_df <- bg_res$taxon_gap_df
    executed <- c(executed, "single_locus_barcode_delim")
  }

  # 7. Evolutionary Mode Engine
  if (is_step06_analysis_enabled_r(plan, "evolutionary_mode_engine") && ncol(dos_mat) >= 4L && exists("dispatch_step06_evolutionary_mode_r", mode = "function")) {
    ev_p <- if (is.list(params$evolutionary_mode_engine)) params$evolutionary_mode_engine else list()
    dispatch_step06_evolutionary_mode_r(pass_df, dos_mat, mode = as.character(ev_p$evolutionary_mode %||% "auto"), bauplan_id = Sys.getenv("PLANTMATICS_BAUPLAN_ID", unset = ""), out_dir = out_dir)
    executed <- c(executed, "evolutionary_mode_engine")
  }

  # 8. Step 07 Assignments & Dynamic Selected-Only 300-DPI PNG Plate
  assign_df <- data.frame(
    genetic_sample_id = as.character(pass_df$genetic_sample_id),
    catalogNumber = if ("catalogNumber" %in% names(pass_df)) as.character(pass_df$catalogNumber) else NA_character_,
    population_id = if ("population_id" %in% names(pass_df)) as.character(pass_df$population_id) else as.character(pass_df$species_standardized),
    species_standardized = as.character(pass_df$species_standardized),
    geno_predicted_taxon = as.character(pass_df$species_standardized),
    geno_posterior_prob = NA_real_,
    geno_margin = NA_real_,
    genetic_cluster = if (!is.null(q_mat)) sprintf("Geno_Cluster_%d", max.col(q_mat, ties.method = "first")) else "Geno_Cluster_1",
    q_max = if (!is.null(q_mat)) round(apply(q_mat, 1L, max), 4) else NA_real_,
    stringsAsFactors = FALSE
  )
  utils::write.csv(assign_df, file.path(out_dir, "genomic_assignments.csv"), row.names = FALSE)
  if (nzchar(tables_dir) && normalizePath(tables_dir, mustWork = FALSE) != normalizePath(out_dir, mustWork = FALSE)) {
    utils::write.csv(assign_df, file.path(tables_dir, "genomic_assignments.csv"), row.names = FALSE)
  }

  skip_f <- identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = "")), "1")
  plate_path <- file.path(fig_dir, "fig06_adaptive_selected_analyses.png")
  plate_ok <- FALSE
  if (!skip_f && is_step06_analysis_enabled_r(plan, "step07_congruence_export")) {
    plate_ok <- isTRUE(render_step06_adaptive_plate_png(plate_path, executed, artifacts, focal_taxon = trimws(as.character(opts[["focal-taxon"]] %||% ""))))
  }
  executed <- unique(c(executed, if (is_step06_analysis_enabled_r(plan, "step07_congruence_export")) "step07_congruence_export" else character(0)))

  summary_obj <- list(
    preset_id = as.character(plan$preset_id %||% "custom"),
    step07_genomic_tier = as.character(plan$step07_genomic_tier %||% "Tier_3_Public_MultiLocus"),
    executed_analyses = as.list(executed),
    skipped_analyses = as.list(setdiff(skipped, executed)),
    n_samples = nrow(pass_df),
    n_loci = ncol(dos_mat),
    adaptive_plate_png = if (plate_ok) plate_path else ""
  )
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(summary_obj, file.path(out_dir, "step06_selected_execution_summary.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  invisible(assign_df)
}
