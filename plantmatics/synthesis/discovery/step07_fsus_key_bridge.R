# Pure POSIX ERE bridge connecting Step 07 R revision and Stage 06A/06B
# workflows to the Weakley FSUS dichotomous key and taxon-account engine.

.resolve_fsus_python_bin <- function() {
  for (p in c(file.path(getwd(), ".venv", "bin", "python"), Sys.which("python3"), Sys.which("python"))) {
    if (!is.na(p) && nzchar(p) && file.exists(p)) return(p)
  }
  ""
}

.fmt_fsus_r_interval <- function(vals, digits = 0L, unit_str = "") {
  v <- vals[is.finite(vals) & vals >= 0]
  if (length(v) == 0L) return("")
  fmt1 <- function(x) if (digits <= 0L) as.character(as.integer(round(x))) else sprintf("%.*f", digits, x)
  u_sfx <- if (nzchar(unit_str) && !(unit_str %in% c("x", "%"))) paste0(" ", unit_str) else unit_str
  if (length(v) <= 2L) {
    lo_s <- fmt1(min(v)); hi_s <- fmt1(max(v))
    return(paste0(if (lo_s == hi_s) lo_s else paste0(lo_s, "-", hi_s), u_sfx))
  }
  qs <- stats::quantile(v, probs = c(0.10, 0.25, 0.75, 0.90), na.rm = TRUE, names = FALSE)
  s10 <- fmt1(qs[1L]); s25 <- fmt1(qs[2L]); s75 <- fmt1(qs[3L]); s90 <- fmt1(qs[4L])
  core <- if (s25 == s75) s25 else paste0(s25, "-", s75)
  if (length(v) >= 8L) {
    pre <- if (s10 != s25 && qs[1L] < qs[2L]) paste0("(", s10, "-)") else ""
    suf <- if (s90 != s75 && qs[4L] > qs[3L]) paste0("(-", s90, ")") else ""
    return(paste0(pre, core, suf, u_sfx))
  }
  paste0(core, u_sfx)
}

.format_fsus_r_terminal <- function(tx_name, audit_df = NULL) {
  clean <- gsub("[[:space:]]+", " ", trimws(as.character(tx_name)))
  toks <- strsplit(clean, " ")[[1L]]
  if (length(toks) >= 4L && toks[3L] %in% c("var.", "subsp.")) {
    return(sprintf("***%s. %s*** %s ***%s***", substr(toks[1L], 1L, 1L), toks[2L], toks[3L], toks[4L]))
  }
  if (length(toks) >= 2L && toks[1L] == "Packera") return(sprintf("***P. %s***", toks[2L]))
  sprintf("***%s***", clean)
}

.fallback_fsus_varietal_key_r <- function(df, grp_vec, taxa_ord, audit_df, focal_taxon) {
  field_specs <- list(
    list(col = "blade_length_mm", lbl = "basal leaf blades", unit = "mm long", dig = 0L, min_v = 1.0),
    list(col = "blade_width_mm", lbl = "basal leaf blades", unit = "mm wide", dig = 0L, min_v = 1.0),
    list(col = "aspect_ratio", lbl = "basal leaf blades", unit = "x as long as wide", dig = 1L, min_v = 0.2),
    list(col = "petiole_length_mm", lbl = "basal petioles", unit = "mm long", dig = 0L, min_v = 1.0),
    list(col = "plant_height_cm", lbl = "flowering stems", unit = "cm tall", dig = 0L, min_v = 4.0),
    list(col = "capitula_count", lbl = "heads", unit = "per corymb", dig = 0L, min_v = 1.0)
  )
  cal_ok <- if ("is_calibrated_mm" %in% names(df)) {
    tolower(trimws(as.character(df$is_calibrated_mm))) %in% c("1", "true", "t", "yes")
  } else rep(TRUE, nrow(df))

  extract_vals <- function(taxa_set, sp) {
    if (!(sp$col %in% names(df))) return(numeric(0))
    m <- !is.na(grp_vec) & (grp_vec %in% taxa_set)
    use_m <- if (grepl("_(mm|cm)$", sp$col)) (m & cal_ok) else m
    vv <- suppressWarnings(as.numeric(df[[sp$col]]))
    vv[use_m & is.finite(vv) & vv >= sp$min_v]
  }

  build_pair_leads <- function(left_tx, right_tx) {
    scores <- vapply(field_specs, function(sp) {
      lv <- extract_vals(left_tx, sp); rv <- extract_vals(right_tx, sp)
      if (length(lv) < 2L || length(rv) < 2L) return(0.0)
      ql <- stats::quantile(lv, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
      qr <- stats::quantile(rv, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
      spr <- max(1e-6, (ql[3L] - ql[1L]) + (qr[3L] - qr[1L]))
      abs(ql[2L] - qr[2L]) / spr
    }, numeric(1))
    ord_i <- order(-scores)
    cl_l <- character(0); cl_r <- character(0)
    for (idx in ord_i) {
      if (length(cl_l) >= 3L) break
      sp <- field_specs[[idx]]
      lv <- extract_vals(left_tx, sp); rv <- extract_vals(right_tx, sp)
      if (length(lv) < 2L || length(rv) < 2L) next
      il <- .fmt_fsus_r_interval(lv, digits = sp$dig, unit_str = "")
      ir <- .fmt_fsus_r_interval(rv, digits = sp$dig, unit_str = "")
      if (nzchar(il) && nzchar(ir) && il != ir) {
        cl_l <- c(cl_l, sprintf("%s %s %s", sp$lbl, il, sp$unit))
        cl_r <- c(cl_r, sprintf("%s %s %s", sp$lbl, ir, sp$unit))
      }
    }
    if (length(cl_l) == 0L) {
      cl_l <- "Basal and cauline foliar dimensions within typical range"
      cl_r <- "Basal and cauline foliar dimensions diverging from typical range"
    }
    txt_l <- paste(cl_l, collapse = "; "); substr(txt_l, 1L, 1L) <- toupper(substr(txt_l, 1L, 1L))
    txt_r <- paste(cl_r, collapse = "; "); substr(txt_r, 1L, 1L) <- toupper(substr(txt_r, 1L, 1L))
    list(left = txt_l, right = txt_r)
  }

  lines <- c(sprintf("### Key to the Varieties of *%s* (FSUS Format)", focal_taxon), "")
  emit_rec <- function(rem, depth, k_env) {
    k_env$k <- k_env$k + 1L
    k_cur <- k_env$k
    ind <- paste(rep("&emsp;", depth), collapse = "")
    t1 <- rem[1L]
    rest <- rem[-1L]
    pr <- build_pair_leads(t1, rest)
    lines <<- c(lines, sprintf("%s%d. %s ... %s  ", ind, k_cur, pr$left, .format_fsus_r_terminal(t1, audit_df)))
    if (length(rest) == 1L) {
      lines <<- c(lines, sprintf("%s%d. %s ... %s  ", ind, k_cur, pr$right, .format_fsus_r_terminal(rest[1L], audit_df)))
    } else {
      lines <<- c(lines, sprintf("%s%d. %s.  ", ind, k_cur, pr$right))
      emit_rec(rest, depth + 1L, k_env)
    }
  }
  k_box <- new.env(parent = emptyenv()); k_box$k <- 0L
  emit_rec(taxa_ord, 0L, k_box)
  paste(lines, collapse = "\n")
}

build_validated_varietal_dichotomous_key_md_fsus <- function(df, audit_df, res_list, focal_taxon, det_df = NULL) {
  if (is.null(audit_df) || nrow(audit_df) == 0L) return("")
  val_idx <- which(audit_df$taxonomic_verdict %in% c(
    "Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species",
    "Retain_Recognized_Variety", "Retain_Recognized_Variety_Pending_Evidence",
    "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety"
  ))
  if (length(val_idx) == 0L) return("")

  p_parts <- strsplit(trimws(focal_taxon), "[[:space:]]+")[[1L]]
  p_ep <- if (length(p_parts) >= 2L) p_parts[2L] else "typica"
  aut_lbl <- sprintf("%s var. %s", focal_taxon, p_ep)
  grp_vec <- rep(NA_character_, nrow(df))
  cand_rows_acc <- list()
  for (bi in val_idx) {
    cid_b <- as.character(audit_df$concept_id[bi])
    pd_b <- res_list[[cid_b]]$plot_data
    c_lbl <- as.character(audit_df$canonical_concept[bi])
    if (!nzchar(c_lbl)) c_lbl <- as.character(audit_df$recommended_packera_var_name[bi])
    if (!is.null(pd_b)) {
      if (any(is.na(grp_vec[pd_b$idx_ss]))) grp_vec[pd_b$idx_ss[is.na(grp_vec[pd_b$idx_ss])]] <- aut_lbl
      grp_vec[pd_b$idx_cand] <- as.character(audit_df$recommended_packera_var_name[bi])
      if (length(pd_b$idx_cand) > 0L && "catalogNumber" %in% names(df)) {
        pid_c <- if ("plant_individual_id" %in% names(df)) as.character(df$plant_individual_id[pd_b$idx_cand]) else rep("0", length(pd_b$idx_cand))
        cand_rows_acc[[length(cand_rows_acc) + 1L]] <- data.frame(
          catalogNumber = as.character(df$catalogNumber[pd_b$idx_cand]),
          plant_individual_id = pid_c,
          recommended_infraspecific_taxon = c_lbl,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  taxa_ord <- c(aut_lbl, unique(as.character(audit_df$recommended_packera_var_name[val_idx])))
  taxa_ord <- taxa_ord[taxa_ord %in% unique(stats::na.omit(grp_vec))]
  if (length(taxa_ord) < 2L) return("")

  skip_fsus_py <- identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FSUS_SUBPROCESS", unset = "")), "1")
  py_bin <- if (skip_fsus_py) "" else .resolve_fsus_python_bin()
  if (nzchar(py_bin) && file.exists("plantmatics/publication/keys/fsus_key_formatter.py")) {
    td <- tempfile("fsus_s6b_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    in_csv <- file.path(td, "input.csv"); au_csv <- file.path(td, "audit.csv")
    dt_csv <- file.path(td, "det.csv"); out_md <- file.path(td, "key.md")
    df_sub <- df
    if (!("species_standardized" %in% names(df_sub))) df_sub$species_standardized <- focal_taxon
    utils::write.csv(df_sub, in_csv, row.names = FALSE, na = "")
    utils::write.csv(audit_df, au_csv, row.names = FALSE, na = "")
    det_merged <- if (length(cand_rows_acc) > 0L) do.call(rbind, cand_rows_acc) else data.frame()
    if (!is.null(det_df) && nrow(det_df) > 0L && all(c("catalogNumber", "recommended_infraspecific_taxon") %in% names(det_df))) {
      pid_d <- if ("plant_individual_id" %in% names(det_df)) as.character(det_df$plant_individual_id) else rep("0", nrow(det_df))
      det_merged <- rbind(det_merged, data.frame(
        catalogNumber = as.character(det_df$catalogNumber),
        plant_individual_id = pid_d,
        recommended_infraspecific_taxon = as.character(det_df$recommended_infraspecific_taxon),
        stringsAsFactors = FALSE
      ))
    }
    if (nrow(det_merged) > 0L) utils::write.csv(det_merged, dt_csv, row.names = FALSE, na = "")
    nw <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(4L, 4L) else 1L
    args_py <- c("-m", "plantmatics.publication.keys.fsus_key_formatter", "--mode", "stage6b",
                 "--input-csv", shQuote(in_csv), "--audit-csv", shQuote(au_csv), "--out-md", shQuote(out_md),
                 "--focal-taxon", shQuote(focal_taxon), "-j", as.character(nw))
    if (file.exists(dt_csv)) args_py <- c(args_py, "--det-csv", shQuote(dt_csv))
    rc <- tryCatch(system2(py_bin, args = args_py, stdout = FALSE, stderr = FALSE), error = function(e) 1L)
    if (identical(as.integer(rc), 0L) && file.exists(out_md)) {
      md_lines <- readLines(out_md, warn = FALSE, encoding = "UTF-8")
      md_txt <- trimws(paste(md_lines, collapse = "\n"))
      if (nzchar(md_txt)) return(md_txt)
    }
  }
  .fallback_fsus_varietal_key_r(df, grp_vec, taxa_ord, audit_df, focal_taxon)
}

maybe_write_stage6a_fsus_key_r <- function(tq_df, diag_df, focal_taxon, out_reports) {
  key_p <- file.path(out_reports, "varietal_dichotomous_key.md")
  if (file.exists(key_p) && file.info(key_p)$size > 10L) return(invisible(key_p))
  if (is.null(diag_df) || nrow(diag_df) < 2L) return(invisible(""))
  keep <- diag_df$recommended_rank %in% c("Formal_Subspecies_or_Variety", "Distinct_Species_Candidate") |
    (("passes_conformal_diagnosability" %in% names(diag_df)) & toupper(as.character(diag_df$passes_conformal_diagnosability)) == "TRUE")
  if (sum(keep, na.rm = TRUE) < 2L) return(invisible(""))
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FSUS_SUBPROCESS", unset = "")), "1")) return(invisible(""))
  py_bin <- .resolve_fsus_python_bin()
  if (!nzchar(py_bin) || !file.exists("plantmatics/publication/keys/fsus_key_formatter.py")) return(invisible(""))
  td <- tempfile("fsus_s6a_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  in_csv <- file.path(td, "tq.csv"); dg_csv <- file.path(td, "diag.csv")
  utils::write.csv(tq_df, in_csv, row.names = FALSE, na = "")
  utils::write.csv(diag_df, dg_csv, row.names = FALSE, na = "")
  dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)
  kt_csv <- file.path(out_reports, "dichotomous_key_character_table.csv")
  args_py <- c(
    "-m", "plantmatics.publication.keys.fsus_key_formatter", "--mode", "stage6b",
    "--input-csv", shQuote(in_csv), "--diag-csv", shQuote(dg_csv),
    "--out-md", shQuote(key_p), "--focal-taxon", shQuote(focal_taxon), "-j", "1"
  )
  if (file.exists(kt_csv)) args_py <- c(args_py, "--key-table-csv", shQuote(kt_csv))
  tryCatch(system2(py_bin, args = args_py, stdout = FALSE, stderr = FALSE), error = function(e) NULL)
  invisible(key_p)
}

build_step07_revision_fsus_key_lines <- function(df, opts = NULL) {
  if (is.null(df) || nrow(df) < 2L || !("species_standardized" %in% names(df))) return(character(0))
  sp_v <- trimws(as.character(df$species_standardized))
  sp_u <- unique(sp_v[!is.na(sp_v) & nzchar(sp_v) & grepl("^Packera", sp_v) & !grepl("sp\\. nov\\.", sp_v, ignore.case = TRUE)])
  if (length(sp_u) < 2L) return(character(0))
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FSUS_SUBPROCESS", unset = "")), "1")) return(character(0))
  py_bin <- .resolve_fsus_python_bin()
  if (!nzchar(py_bin) || !file.exists("plantmatics/publication/keys/fsus_key_formatter.py")) return(character(0))
  td <- tempfile("fsus_s07_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  in_csv <- file.path(td, "tq.csv"); out_md <- file.path(td, "FSUS_Dichotomous_Key.md")
  utils::write.csv(df, in_csv, row.names = FALSE, na = "")
  nw <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(4L, length(sp_u)) else 1L
  rc <- tryCatch(system2(py_bin, args = c(
    "-m", "plantmatics.publication.keys.fsus_key_formatter", "--mode", "step07",
    "--input-csv", shQuote(in_csv), "--out-md", shQuote(out_md), "-j", as.character(nw)
  ), stdout = FALSE, stderr = FALSE), error = function(e) 1L)
  if (!identical(as.integer(rc), 0L) || !file.exists(out_md)) return(character(0))
  lines <- readLines(out_md, warn = FALSE, encoding = "UTF-8")
  if (length(lines) > 0L && !is.null(opts) && !is.null(opts$output_report) && nzchar(opts$output_report)) {
    out_dir <- dirname(opts$output_report)
    for (ext in c(".md", ".txt", ".tsv")) {
      src_f <- file.path(td, paste0("FSUS_Dichotomous_Key", ext))
      if (file.exists(src_f)) {
        tryCatch(file.copy(src_f, file.path(out_dir, paste0("FSUS_Dichotomous_Key", ext)), overwrite = TRUE), error = function(e) NULL)
      }
    }
  }
  lines
}
