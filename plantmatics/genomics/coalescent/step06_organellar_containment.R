# ==============================================================================
# Module: plantmatics/genomics/coalescent/step06_organellar_containment.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Purpose: Quality-gated skimmed plastome / nrITS / nuclear waxy 11-mer matching
#   and containment-gate screening for Step 06 public organellar placement.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("screen_public_fasta_outliers", mode = "function") || !exists(".empty_rogue_audit_df", mode = "function")) {
  .oc_srcs <- c(
    "plantmatics/genomics/phylo/step06_rogue_sequence_qc.R",
    "step06_rogue_sequence_qc.R",
    file.path(dirname(as.character(c(
      sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
      unlist(lapply(sys.frames(), function(fr) fr$ofile))
    ))), "step06_rogue_sequence_qc.R")
  )
  for (.oc_p in .oc_srcs) if (!is.na(.oc_p) && nzchar(.oc_p) && file.exists(.oc_p)) { source(.oc_p); break }
}
if (!exists("score_organellar_homologous_pool_r", mode = "function")) {
  .oh_srcs <- c(
    "plantmatics/genomics/phylo/step06_organellar_homology_utils.R",
    "step06_organellar_homology_utils.R",
    file.path(dirname(as.character(c(
      sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
      unlist(lapply(sys.frames(), function(fr) fr$ofile))
    ))), "step06_organellar_homology_utils.R")
  )
  for (.oh_p in .oh_srcs) if (!is.na(.oh_p) && nzchar(.oh_p) && file.exists(.oh_p)) { source(.oh_p); break }
}

.find_organellar_file <- function(dirs, fname) {
  if (exists(".find_geno_file", mode = "function")) return(.find_geno_file(dirs, fname))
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

.norm_organellar_taxon <- function(raw) {
  if (exists(".normalize_public_packera_taxon", mode = "function")) return(.normalize_public_packera_taxon(raw))
  if (exists(".norm_taxon_qc", mode = "function")) return(.norm_taxon_qc(raw))
  trimws(gsub("_+", " ", ifelse(is.na(raw), "", as.character(raw))))
}

.read_fasta_named <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(data.frame(header = character(0), seq = character(0), stringsAsFactors = FALSE))
  lns <- readLines(path, warn = FALSE)
  hdr_idx <- grep("^>", lns)
  if (length(hdr_idx) == 0L) return(data.frame(header = character(0), seq = character(0), stringsAsFactors = FALSE))
  ends <- c(hdr_idx[-1L] - 1L, length(lns))
  hdrs <- sub("^>", "", trimws(lns[hdr_idx]))
  seqs <- vapply(seq_along(hdr_idx), function(i) {
    if (hdr_idx[i] + 1L > ends[i]) return("")
    gsub("[^A-Z]", "", toupper(paste(lns[(hdr_idx[i] + 1L):ends[i]], collapse = "")))
  }, character(1L))
  keep <- nzchar(hdrs) & nchar(seqs) >= 11L
  data.frame(header = hdrs[keep], seq = seqs[keep], stringsAsFactors = FALSE)
}

.kmers_11 <- function(s) {
  n <- nchar(s)
  if (is.na(n) || n < 11L) return(character(0))
  st <- seq_len(n - 10L)
  k <- substring(s, st, st + 10L)
  unique(k[!grepl("[^ACGT]", k)])
}

.revcomp_seq <- function(s) {
  ch <- rev(strsplit(s, "", fixed = TRUE)[[1L]])
  chartr("ACGTU", "TGCAA", paste(ch, collapse = ""))
}

.empty_organellar_placement_df <- function() {
  if (exists(".empty_organellar_placement_df_v2", mode = "function")) return(.empty_organellar_placement_df_v2())
  data.frame(
    genetic_sample_id = character(0), locus = character(0), best_match_taxon = character(0),
    best_ref_header = character(0), ref_source_file = character(0), n_shared_11mers = integer(0),
    kmer_containment = numeric(0), kmer_jaccard = numeric(0), containment_gate_pass = integer(0),
    stringsAsFactors = FALSE
  )
}

.match_skimmed_organellar_11mers <- function(
  geno_dir,
  sample_df,
  min_containment = 0.80,
  min_shared_11mers = 80L,
  out_dir = ""
) {
  sample_ids <- if (is.data.frame(sample_df)) {
    if ("genetic_sample_id" %in% names(sample_df)) as.character(sample_df$genetic_sample_id) else character(0)
  } else if (is.character(sample_df)) {
    as.character(sample_df)
  } else character(0)
  sample_sp_map <- character(0)
  if (is.data.frame(sample_df) && all(c("genetic_sample_id", "species_standardized") %in% names(sample_df)) && nrow(sample_df) > 0L) {
    sample_sp_map <- stats::setNames(as.character(sample_df$species_standardized), as.character(sample_df$genetic_sample_id))
  }
  n_s <- length(sample_ids)
  search_dirs <- unique(Filter(
    function(d) !is.null(d) && nzchar(d) && dir.exists(d),
    c(geno_dir, out_dir, if (nzchar(out_dir)) dirname(out_dir) else "", if (nzchar(out_dir)) file.path(dirname(out_dir), "genomics") else "")
  ))
  locus_specs <- list(
    list(locus = "plastid", qfiles = c("skimmed_plastid_aligned.fasta", "skimmed_plastid_consensus.fasta"), min_ref_taxa = 1L,
         refs = c("public_packera_111mapping_plastomes.fasta", "public_packera_18complete_plastomes.fasta", "public_packera_plastomes_and_cpdna.fasta")),
    list(locus = "its", qfiles = c("skimmed_its_aligned.fasta", "skimmed_its_consensus.fasta"), min_ref_taxa = 1L,
         refs = c("public_packera_its_ets.fasta", "public_packera_bold_barcodes.fasta", "bain_jansen_sequences.fasta")),
    list(locus = "waxy", qfiles = c("skimmed_waxy_aligned.fasta", "skimmed_waxy_consensus.fasta"), min_ref_taxa = 10L,
         refs = c("public_packera_waxy_nuclear.fasta"))
  )
  rows <- list(); audit_list <- list()
  min_c <- as.numeric(min_containment); min_sh <- as.integer(min_shared_11mers)
  use_par <- exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")
  if (!exists(".org11_ref_mem_cache", envir = .GlobalEnv, inherits = FALSE)) {
    assign(".org11_ref_mem_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
  }
  org_mc <- get(".org11_ref_mem_cache", envir = .GlobalEnv, inherits = FALSE)
  c_dir_base <- if (exists(".step06_resolve_cache_subdir", mode = "function")) {
    .step06_resolve_cache_subdir("genomics_supermatrix", raw_geno_dir = geno_dir, demo = FALSE)
  } else NULL
  if (is.null(c_dir_base)) c_dir_base <- file.path(dirname(tempdir()), "plantmatics_org11_cache")
  for (sp in locus_specs) {
    # Locate reference files + compute lightweight metadata signature BEFORE reading 20+ MB FASTAs
    ref_paths <- character(0); ref_names <- character(0); ref_sig <- character(0)
    for (rf in sp$refs) {
      rp <- .find_organellar_file(search_dirs, rf)
      if (nzchar(rp) && file.exists(rp)) {
        fi <- file.info(rp)
        ref_paths <- c(ref_paths, rp); ref_names <- c(ref_names, rf)
        ref_sig <- c(ref_sig, sprintf("%s:%s:%s", normalizePath(rp, mustWork = FALSE), fi$size, as.integer(fi$mtime)))
      }
    }
    if (length(ref_paths) == 0L) next
    qp <- ""
    for (qf_cand in sp$qfiles) { qp <- .find_organellar_file(search_dirs, qf_cand); if (nzchar(qp)) break }
    qdf <- .read_fasta_named(qp)
    q_sids <- if (nrow(qdf) > 0L) sub("\\|.*$", "", sub("[[:space:]].*$", "", qdf$header)) else character(0)
    has_q_overlap <- (nrow(qdf) > 0L) && (n_s == 0L || any(q_sids %in% sample_ids))
    r_hash <- if (requireNamespace("digest", quietly = TRUE)) digest::digest(paste(ref_sig, collapse = "|"), algo = "md5") else ""
    c_rds <- if (nzchar(r_hash)) file.path(c_dir_base, sprintf("org11_%s_%s.rds", sp$locus, r_hash)) else ""
    aud_rds <- if (nzchar(r_hash)) file.path(c_dir_base, sprintf("org11_%s_%s.audit.rds", sp$locus, r_hash)) else ""

    # Short-circuit when zero queried samples overlap skimmed FASTAs and cached rogue audit already exists
    if (!has_q_overlap && nzchar(aud_rds) && file.exists(aud_rds)) {
      a_hit <- get0(aud_rds, envir = org_mc, inherits = FALSE)
      if (is.null(a_hit)) { a_hit <- tryCatch(readRDS(aud_rds), error = function(e) NULL); if (!is.null(a_hit)) assign(aud_rds, a_hit, envir = org_mc) }
      if (is.data.frame(a_hit) && nrow(a_hit) > 0L) audit_list[[length(audit_list) + 1L]] <- a_hit
      next
    }

    qc_fa <- if (nzchar(c_rds)) get0(c_rds, envir = org_mc, inherits = FALSE) else NULL
    if (is.null(qc_fa) && nzchar(c_rds) && file.exists(c_rds)) {
      qc_fa <- tryCatch(readRDS(c_rds), error = function(e) NULL)
      if (!is.null(qc_fa)) assign(c_rds, qc_fa, envir = org_mc)
    }
    if (is.null(qc_fa) || !is.list(qc_fa) || is.null(qc_fa$clean_kmers)) {
      ref_list <- list()
      for (ri_f in seq_along(ref_paths)) {
        rdf <- .read_fasta_named(ref_paths[ri_f])
        if (nrow(rdf) > 0L) {
          rdf$taxon <- .norm_organellar_taxon(rdf$header)
          rdf <- rdf[!is.na(rdf$taxon) & nzchar(rdf$taxon), , drop = FALSE]
          if (nrow(rdf) > 0L) { rdf$ref_source <- ref_names[ri_f]; ref_list[[length(ref_list) + 1L]] <- rdf }
        }
      }
      if (length(ref_list) == 0L) next
      refs <- do.call(rbind, ref_list)
      if (length(unique(refs$taxon)) < as.integer(sp$min_ref_taxa)) next
      nw_r <- if (use_par && nrow(refs) >= 32L) resolve_plantmatics_workers(64L, nrow(refs)) else 1L
      r_km <- if (nw_r > 1L) plantmatics_par_lapply(refs$seq, .kmers_11, mc.cores = nw_r) else lapply(refs$seq, .kmers_11)
      qc_fa <- screen_public_fasta_outliers(refs, sp$locus, kmers_list = r_km)
      if (nzchar(c_rds) && nrow(refs) >= 16L) {
        dir.create(c_dir_base, recursive = TRUE, showWarnings = FALSE)
        tryCatch({ tp <- sprintf("%s.%d.tmp", c_rds, Sys.getpid()); saveRDS(qc_fa, tp, compress = FALSE); file.rename(tp, c_rds) }, error = function(e) NULL)
        tryCatch({ ta <- sprintf("%s.%d.tmp", aud_rds, Sys.getpid()); saveRDS(if (is.data.frame(qc_fa$audit_df)) qc_fa$audit_df else .empty_rogue_audit_df(), ta, compress = FALSE); file.rename(ta, aud_rds) }, error = function(e) NULL)
        assign(c_rds, qc_fa, envir = org_mc)
      }
    }
    if (!is.null(qc_fa$audit_df) && nrow(qc_fa$audit_df) > 0L) audit_list[[length(audit_list) + 1L]] <- qc_fa$audit_df
    refs <- qc_fa$clean_refs; r_km <- qc_fa$clean_kmers
    if (!has_q_overlap || length(unique(refs$taxon)) < as.integer(sp$min_ref_taxa) || nrow(refs) == 0L) next
    q_res <- score_organellar_homologous_pool_r(qdf, refs, r_km, sp$locus, sample_ids, sample_sp_map, min_c = min_c, min_sh = min_sh, use_par = use_par)
    if (length(q_res) > 0L) rows <- c(rows, q_res)
  }
  res_df <- if (length(rows) > 0L) do.call(rbind, rows) else .empty_organellar_placement_df()
  fasta_audit <- if (length(audit_list) > 0L) do.call(rbind, audit_list) else .empty_rogue_audit_df()
  attr(res_df, "fasta_rogue_audit") <- fasta_audit
  extract_gated <- function(loc) {
    out <- rep(NA_character_, n_s); c_v <- rep(NA_real_, n_s)
    sub <- res_df[res_df$locus == loc & res_df$containment_gate_pass == 1L, , drop = FALSE]
    if (nrow(sub) > 0L && n_s > 0L) {
      m <- match(sample_ids, sub$genetic_sample_id); ok <- !is.na(m)
      out[ok] <- sub$best_match_taxon[m[ok]]; c_v[ok] <- sub$kmer_containment[m[ok]]
    }
    list(match = out, cont = c_v)
  }
  cp_r <- extract_gated("plastid"); its_r <- extract_gated("its"); wx_r <- extract_gated("waxy")
  comb_ok <- !is.na(its_r$match) & !is.na(wx_r$match) & (tolower(its_r$match) == tolower(wx_r$match)) &
    is.finite(its_r$cont) & is.finite(wx_r$cont) & (0.5 * (its_r$cont + wx_r$cont) >= 0.85)
  list(
    placement_df = res_df, public_plastome_match = cp_r$match, public_its_match = its_r$match,
    waxy_lineage_match = wx_r$match, combined_its_waxy_concordant = comb_ok, fasta_rogue_audit = fasta_audit
  )
}
