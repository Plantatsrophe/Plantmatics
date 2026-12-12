# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_phylo_cache_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Content-addressed SHA-256 memoization for Step 06 phylogenomics under
# `data/.pipeline_cache/step06_phylo/<sha256>/` (re-links active `run_id` into
# SQLite and refreshes run-scoped sampling-gap tables on cache hit). Pure POSIX ERE.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.step06_resolve_cache_subdir <- function(sub_name = "step06_phylo", raw_geno_dir = "data/genomics", demo = FALSE) {
  if (isTRUE(demo)) return(NULL)
  if (identical(trimws(Sys.getenv("PLANTMATICS_DISABLE_STEP06_CACHE", unset = "")), "1")) return(NULL)
  ovr <- trimws(Sys.getenv("PLANTMATICS_STEP06_CACHE_DIR", unset = ""))
  if (nzchar(ovr)) return(file.path(ovr, sub_name))
  if (is.null(raw_geno_dir) || !nzchar(trimws(as.character(raw_geno_dir)))) return(NULL)
  g_norm <- tryCatch(normalizePath(raw_geno_dir, winslash = "/", mustWork = FALSE), error = function(e) "")
  d_norm <- tryCatch(normalizePath("data", winslash = "/", mustWork = FALSE), error = function(e) "")
  if (!nzchar(g_norm) || !nzchar(d_norm) || !startsWith(g_norm, paste0(d_norm, "/"))) return(NULL)
  file.path(d_norm, ".pipeline_cache", sub_name)
}

.step06_file_sha256_fast <- function(p) {
  if (is.null(p) || !nzchar(p) || !file.exists(p)) return("MISSING")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(tryCatch(digest::digest(file = p, algo = "sha256"), error = function(e) {
      fi <- file.info(p); sprintf("%s:%s", fi$size, as.integer(fi$mtime))
    }))
  }
  fi <- file.info(p); sprintf("%s:%s", fi$size, as.integer(fi$mtime))
}

.step06_dir_asset_sig <- function(raw_geno_dir) {
  if (is.null(raw_geno_dir) || !nzchar(raw_geno_dir) || !dir.exists(raw_geno_dir)) return("NO_DIR")
  fs <- sort(list.files(raw_geno_dir, pattern = "\\.(tre|nwk|tree|treefile|tsv|csv|fasta|fa)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE))
  if (length(fs) == 0L) return("EMPTY_DIR")
  fi <- file.info(fs)
  paste(sprintf("%s:%s:%s", basename(fs), fi$size, as.integer(fi$mtime)), collapse = "|")
}

compute_step06_phylo_cache_key_r <- function(
  samples_df, dosage_tsv = "", parsed_dir = "", raw_geno_dir = "data/genomics",
  active_tier = "Tier_1_NextRAD_PopGen", focal_taxon = "", intraspecific_mode = FALSE,
  extra_taxa = character(0), extra_files = character(0), boot_cap = ""
) {
  if (!requireNamespace("digest", quietly = TRUE)) return(NULL)
  s_sig <- if (is.data.frame(samples_df) && nrow(samples_df) > 0L) {
    kc <- intersect(c("genetic_sample_id", "catalogNumber", "species_standardized", "geno_quality_pass", "role_in_run", "inferred_cytotype", "is_putative_novel_or_hybrid_query", "replicate_pair_id", "population_id", "decimalLatitude", "decimalLongitude"), names(samples_df))
    s_sub <- samples_df[, kc, drop = FALSE]
    if ("genetic_sample_id" %in% names(s_sub)) s_sub <- s_sub[order(as.character(s_sub$genetic_sample_id)), , drop = FALSE]
    digest::digest(s_sub, algo = "sha256")
  } else "NO_SAMPLES"
  wt_tsv <- if (nzchar(parsed_dir)) file.path(parsed_dir, "locus_weights.tsv") else ""
  tm_json <- if (nzchar(parsed_dir)) file.path(parsed_dir, "genomic_tier_manifest.json") else ""
  code_files <- c(
    "plantmatics/genomics/phylo/06_genomic_phylogenomics.R",
    "plantmatics/genomics/phylo/step06_spatial_landscape_genomics.R",
    "plantmatics/genomics/phylo/step06_sensitivity_and_regen_utils.R"
  )
  f_sigs <- vapply(unique(c(dosage_tsv, wt_tsv, tm_json, code_files, as.character(extra_files))), .step06_file_sha256_fast, character(1L))
  tx_sig <- paste(sort(unique(trimws(as.character(extra_taxa[!is.na(extra_taxa) & nzchar(trimws(as.character(extra_taxa)))])))), collapse = ",")
  raw_k <- paste(
    "step06_phylo_v2", as.character(active_tier), trimws(as.character(focal_taxon)),
    as.character(isTRUE(intraspecific_mode)), trimws(as.character(boot_cap)),
    s_sig, paste(f_sigs, collapse = ";"), tx_sig, .step06_dir_asset_sig(raw_geno_dir),
    sep = "||"
  )
  digest::digest(raw_k, algo = "sha256", serialize = FALSE)
}

try_restore_step06_phylo_cache_r <- function(
  cache_key, out_dir, tables_dir = "", raw_geno_dir = "data/genomics",
  run_id = "canonical", db_path = "", vouchers_csv = "", focal_taxon = "",
  run_v_taxa = character(0), demo = FALSE, parsed_dir = ""
) {
  if (is.null(cache_key) || !nzchar(cache_key) || isTRUE(demo)) return(NULL)
  croot <- .step06_resolve_cache_subdir("step06_phylo", raw_geno_dir = raw_geno_dir, demo = demo)
  if (is.null(croot)) return(NULL)
  cdir <- file.path(croot, cache_key)
  done_mark <- file.path(cdir, ".cache_complete")
  if (!file.exists(done_mark)) return(NULL)
  files_c <- list.files(cdir, full.names = TRUE, recursive = FALSE, all.files = FALSE)
  files_c <- files_c[file.info(files_c)$isdir == FALSE & basename(files_c) != ".cache_complete"]
  if (length(files_c) == 0L || !file.exists(file.path(cdir, "genomic_assignments.csv"))) return(NULL)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (fp in files_c) file.copy(fp, file.path(out_dir, basename(fp)), overwrite = TRUE)

  assign_df <- tryCatch(utils::read.csv(file.path(out_dir, "genomic_assignments.csv"), stringsAsFactors = FALSE), error = function(e) data.frame())
  # Re-link active run_id rows into SQLite genomic_lineage_assignments
  p_rds <- file.path(cdir, "persist_df.rds")
  persist_df <- if (file.exists(p_rds)) tryCatch(readRDS(p_rds), error = function(e) NULL) else NULL
  persist_fn <- if (exists("persist_step06_to_sqlite", mode = "function")) persist_step06_to_sqlite else if (exists("persist_step06_genomics_to_sqlite", mode = "function")) persist_step06_genomics_to_sqlite else NULL
  if (is.data.frame(persist_df) && nrow(persist_df) > 0L && !is.null(persist_fn)) {
    tryCatch(persist_fn(persist_df, run_id = run_id, db_path = if (nzchar(db_path)) db_path else NULL, demo = FALSE),
             error = function(e) warning("[Step 06 Cache] SQLite persistence warning: ", e$message))
  }

  # Refresh run-scoped sampling gap recommendations for the active voucher cohort
  if (nzchar(vouchers_csv) && file.exists(vouchers_csv) && exists("build_genomic_sampling_gap_recommendations", mode = "function")) {
    v_df <- tryCatch(utils::read.csv(vouchers_csv, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(v_df) > 0L) {
      gap_df <- tryCatch(build_genomic_sampling_gap_recommendations(v_df, assign_df = assign_df, focal_std = focal_taxon, active_taxa = run_v_taxa), error = function(e) data.frame())
      if (is.data.frame(gap_df) && nrow(gap_df) > 0L) readr::write_csv(gap_df, file.path(out_dir, "genomic_sampling_gap_recommendations.csv"), na = "")
    }
  }

  if (!is.null(parsed_dir) && nzchar(parsed_dir)) {
    q_aff_src <- file.path(parsed_dir, "query_paraloss1272_nuclear_affinity.csv")
    q_aff_dst <- file.path(out_dir, "query_paraloss1272_nuclear_affinity.csv")
    if (file.exists(q_aff_src) && normalizePath(q_aff_src, mustWork = FALSE) != normalizePath(q_aff_dst, mustWork = FALSE)) {
      file.copy(q_aff_src, q_aff_dst, overwrite = TRUE)
    }
  }

  # Sync canonical tables into tables_dir if distinct from out_dir
  if (nzchar(tables_dir) && normalizePath(tables_dir, mustWork = FALSE) != normalizePath(out_dir, mustWork = FALSE)) {
    dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
    sync_names <- c(
      "genomic_assignments.csv", "genomic_clade_cohesion_summary.csv", "genomic_model_metrics.csv",
      "admixture_k_model_selection.csv", "genomic_multimodal_congruence_summary.csv",
      "coalescent_gdi_delimitation.csv", "public_backbone_concordance.csv", "public_organellar_placement.csv",
      "public_genbank_rogue_audit.csv", "public_backbone_patristic_matrix.csv", "public_backbone_placement.csv",
      "genomic_sampling_gap_recommendations.csv", "landscape_mmrr_feems_summary.csv",
      "mmrr_model_selection.csv", "ploidy_prior_sensitivity_audit.csv",
      "query_paraloss1272_nuclear_affinity.csv"
    )
    for (nm in sync_names) {
      sp <- file.path(out_dir, nm)
      if (file.exists(sp)) file.copy(sp, file.path(tables_dir, nm), overwrite = TRUE)
    }
  }
  message(sprintf("[Step 06 Cache] Restored cached phylogenomics bundle (%s, %d files) -> %s", substr(cache_key, 1L, 12L), length(files_c), out_dir))
  list(hit = TRUE, assign_df = assign_df)
}

save_step06_phylo_cache_r <- function(
  cache_key, out_dir, persist_df = NULL, raw_geno_dir = "data/genomics", demo = FALSE
) {
  if (is.null(cache_key) || !nzchar(cache_key) || isTRUE(demo)) return(invisible(FALSE))
  croot <- .step06_resolve_cache_subdir("step06_phylo", raw_geno_dir = raw_geno_dir, demo = demo)
  if (is.null(croot)) return(invisible(FALSE))
  cdir <- file.path(croot, cache_key)
  if (file.exists(file.path(cdir, ".cache_complete"))) return(invisible(TRUE))
  stage_dir <- sprintf("%s.%d.tmp", cdir, Sys.getpid())
  dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({
    src_files <- list.files(out_dir, full.names = TRUE, recursive = FALSE, all.files = FALSE)
    src_files <- src_files[file.info(src_files)$isdir == FALSE & !grepl("\\.(png|pdf|tmp)$", basename(src_files), ignore.case = TRUE)]
    for (fp in src_files) file.copy(fp, file.path(stage_dir, basename(fp)), overwrite = TRUE)
    if (is.data.frame(persist_df) && nrow(persist_df) > 0L) saveRDS(persist_df, file.path(stage_dir, "persist_df.rds"), compress = FALSE)
    writeLines("ok", file.path(stage_dir, ".cache_complete"))
    if (!dir.exists(cdir)) {
      if (!file.rename(stage_dir, cdir)) {
        dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
        for (fp in list.files(stage_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE)) file.copy(fp, file.path(cdir, basename(fp)), overwrite = TRUE)
        unlink(stage_dir, recursive = TRUE)
      }
    } else unlink(stage_dir, recursive = TRUE)
    TRUE
  }, error = function(e) {
    tryCatch(unlink(stage_dir, recursive = TRUE), error = function(e2) NULL)
    FALSE
  })
  invisible(ok)
}
