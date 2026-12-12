if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_bench_micro_mfa_utils.R
# Layer B Dissecting-Scope Micro-Organ + Layer C Tabular Bench-Measurement CSV
# Fusion into Step 04 Escofier-Pages Multi-Block MFA (`Micro_Organ` and
# `Bench_Anatomy` blocks with unit-inertia 1/sigma_1 block parity).
# Pure POSIX ERE compliant; RSQLite synchronous = NULL.
# ==============================================================================

.sanitize_s04_trait_id <- function(x) {
  out <- tolower(gsub("[^A-Za-z0-9]+", "_", trimws(as.character(x))))
  out <- gsub("^_+|_+$", "", out)
  ifelse(grepl("^[0-9]", out), paste0("t_", out), ifelse(nzchar(out), out, "trait"))
}

.pivot_long_tabular_traits_r <- function(long_df, prefix_default = "bench_") {
  if (is.null(long_df) || !is.data.frame(long_df) || nrow(long_df) == 0L) return(NULL)
  if (!all(c("catalogNumber", "trait_name", "trait_value") %in% names(long_df))) return(NULL)
  pid_v <- if ("plant_individual_id" %in% names(long_df)) {
    p <- suppressWarnings(as.integer(long_df$plant_individual_id)); p[is.na(p)] <- 0L; p
  } else rep(0L, nrow(long_df))
  cat_v <- trimws(as.character(long_df$catalogNumber))
  tn_raw <- trimws(as.character(long_df$trait_name))
  tv_v <- suppressWarnings(as.numeric(long_df$trait_value))
  blk_v <- if ("mfa_block_name" %in% names(long_df)) trimws(as.character(long_df$mfa_block_name)) else rep("Bench_Anatomy", nrow(long_df))
  ok <- nzchar(cat_v) & nzchar(tn_raw) & is.finite(tv_v)
  if (!any(ok)) return(NULL)
  cat_v <- cat_v[ok]; pid_v <- pid_v[ok]; tn_raw <- tn_raw[ok]; tv_v <- tv_v[ok]; blk_v <- blk_v[ok]
  tn_clean <- .sanitize_s04_trait_id(tn_raw)
  col_nm <- ifelse(
    grepl("^(micro_|bench_)", tn_clean),
    tn_clean,
    ifelse(tolower(blk_v) == "micro_organ", paste0("micro_", tn_clean), paste0(prefix_default, tn_clean))
  )
  keys <- paste0(cat_v, "__", pid_v)
  u_keys <- sort(unique(keys))
  u_cols <- sort(unique(col_nm))
  first_idx <- match(u_keys, keys)
  wide <- data.frame(
    catalogNumber = cat_v[first_idx],
    plant_individual_id = pid_v[first_idx],
    stringsAsFactors = FALSE
  )
  for (cn in u_cols) wide[[cn]] <- NA_real_
  row_i <- match(keys, u_keys)
  for (cn in u_cols) {
    sel <- which(col_nm == cn)
    if (length(sel) == 0L) next
    sp_vals <- split(tv_v[sel], row_i[sel])
    for (rk in names(sp_vals)) {
      wide[[cn]][as.integer(rk)] <- stats::median(sp_vals[[rk]], na.rm = TRUE)
    }
  }
  wide
}

load_micro_and_bench_wide_r <- function(db_path = "", bench_csv = "") {
  frames <- list()
  if (is.character(db_path) && length(db_path) == 1L && nzchar(trimws(db_path)) && file.exists(db_path) &&
      requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    con <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), db_path, synchronous = NULL), error = function(e) NULL)
    if (!is.null(con)) {
      on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
      tbls <- tryCatch(DBI::dbListTables(con), error = function(e) character(0))
      if ("tabular_organ_measurements" %in% tbls) {
        q_df <- tryCatch(DBI::dbGetQuery(
          con,
          "SELECT catalogNumber, plant_individual_id, trait_name, trait_value, mfa_block_name FROM tabular_organ_measurements WHERE qc_status = 'PASS';"
        ), error = function(e) NULL)
        pw <- .pivot_long_tabular_traits_r(q_df)
        if (!is.null(pw) && nrow(pw) > 0L) frames[[length(frames) + 1L]] <- pw
      }
      if ("micro_organ_images" %in% tbls && requireNamespace("jsonlite", quietly = TRUE)) {
        m_df <- tryCatch(DBI::dbGetQuery(
          con,
          "SELECT catalogNumber, plant_individual_id, organ_class, extracted_traits_json FROM micro_organ_images WHERE qc_status = 'PASS' AND extracted_traits_json IS NOT NULL;"
        ), error = function(e) NULL)
        if (is.data.frame(m_df) && nrow(m_df) > 0L) {
          l_rows <- list()
          for (i in seq_len(nrow(m_df))) {
            js <- tryCatch(jsonlite::fromJSON(as.character(m_df$extracted_traits_json[i]), simplifyVector = TRUE), error = function(e) NULL)
            if (!is.list(js) || length(js) == 0L) next
            org <- .sanitize_s04_trait_id(m_df$organ_class[i])
            for (kn in names(js)) {
              vv <- js[[kn]]
              if (length(vv) != 1L || is.list(vv) || is.logical(vv) || grepl("_px$", kn)) next
              num_v <- suppressWarnings(as.numeric(vv))
              if (!is.finite(num_v)) next
              l_rows[[length(l_rows) + 1L]] <- data.frame(
                catalogNumber = as.character(m_df$catalogNumber[i]),
                plant_individual_id = as.integer(if (is.na(m_df$plant_individual_id[i])) 0L else m_df$plant_individual_id[i]),
                trait_name = paste0("micro_", org, "_", .sanitize_s04_trait_id(kn)),
                trait_value = num_v,
                mfa_block_name = "Micro_Organ",
                stringsAsFactors = FALSE
              )
            }
          }
          if (length(l_rows) > 0L) {
            mw <- .pivot_long_tabular_traits_r(do.call(rbind, l_rows), prefix_default = "micro_")
            if (!is.null(mw) && nrow(mw) > 0L) frames[[length(frames) + 1L]] <- mw
          }
        }
      }
    }
  }

  if (is.character(bench_csv) && length(bench_csv) == 1L && nzchar(trimws(bench_csv)) && file.exists(bench_csv)) {
    b_raw <- tryCatch(utils::read.csv(bench_csv, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (is.data.frame(b_raw) && nrow(b_raw) > 0L && "catalogNumber" %in% names(b_raw)) {
      if (all(c("trait_name", "trait_value") %in% names(b_raw))) {
        bw <- .pivot_long_tabular_traits_r(b_raw)
        if (!is.null(bw) && nrow(bw) > 0L) frames[[length(frames) + 1L]] <- bw
      } else {
        pid_b <- if ("plant_individual_id" %in% names(b_raw)) {
          p <- suppressWarnings(as.integer(b_raw$plant_individual_id)); p[is.na(p)] <- 0L; p
        } else rep(0L, nrow(b_raw))
        bw <- data.frame(catalogNumber = trimws(as.character(b_raw$catalogNumber)), plant_individual_id = pid_b, stringsAsFactors = FALSE)
        id_skip <- c("catalogNumber", "plant_individual_id", "species_standardized", "scientificName", "institutionCode", "notes")
        for (cn in setdiff(names(b_raw), id_skip)) {
          nv <- suppressWarnings(as.numeric(b_raw[[cn]]))
          if (any(is.finite(nv))) {
            sn <- .sanitize_s04_trait_id(cn)
            out_nm <- if (grepl("^(micro_|bench_)", sn)) sn else paste0("bench_", sn)
            bw[[out_nm]] <- nv
          }
        }
        if (ncol(bw) > 2L) frames[[length(frames) + 1L]] <- bw
      }
    }
  }

  if (length(frames) == 0L) return(NULL)
  merged <- frames[[1L]]
  if (length(frames) > 1L) {
    for (k in 2:length(frames)) {
      cur <- frames[[k]]
      mk <- paste0(merged$catalogNumber, "__", merged$plant_individual_id)
      ck <- paste0(cur$catalogNumber, "__", cur$plant_individual_id)
      all_k <- sort(unique(c(mk, ck)))
      m_idx <- match(all_k, mk); c_idx <- match(all_k, ck)
      cat_out <- ifelse(!is.na(m_idx), merged$catalogNumber[m_idx], cur$catalogNumber[c_idx])
      pid_out <- ifelse(!is.na(m_idx), merged$plant_individual_id[m_idx], cur$plant_individual_id[c_idx])
      nxt <- data.frame(catalogNumber = cat_out, plant_individual_id = pid_out, stringsAsFactors = FALSE)
      val_cols <- setdiff(unique(c(names(merged), names(cur))), c("catalogNumber", "plant_individual_id"))
      for (vc in val_cols) {
        vm <- if (vc %in% names(merged)) merged[[vc]][m_idx] else rep(NA_real_, length(all_k))
        v2 <- if (vc %in% names(cur)) cur[[vc]][c_idx] else rep(NA_real_, length(all_k))
        nxt[[vc]] <- ifelse(is.finite(vm), vm, v2)
      }
      merged <- nxt
    }
  }
  merged
}

merge_micro_and_bench_blocks_step04_r <- function(closed_df, ref_idx = NULL, db_path = "", bench_csv = "", min_cov = 0.60) {
  if (is.null(closed_df) || !is.data.frame(closed_df) || nrow(closed_df) == 0L || !("catalogNumber" %in% names(closed_df))) {
    return(list(df = closed_df, micro_std_cols = character(0), bench_std_cols = character(0)))
  }
  wide <- load_micro_and_bench_wide_r(db_path = db_path, bench_csv = bench_csv)
  if (is.null(wide) || nrow(wide) == 0L || ncol(wide) <= 2L) {
    return(list(df = closed_df, micro_std_cols = character(0), bench_std_cols = character(0)))
  }
  n <- nrow(closed_df)
  if (is.null(ref_idx) || length(ref_idx) < 3L) ref_idx <- seq_len(n)
  df_pid <- if ("plant_individual_id" %in% names(closed_df)) {
    p <- suppressWarnings(as.integer(closed_df$plant_individual_id)); p[is.na(p)] <- 0L; p
  } else rep(0L, n)
  key_df <- paste0(trimws(as.character(closed_df$catalogNumber)), "__", df_pid)
  key_w <- paste0(trimws(as.character(wide$catalogNumber)), "__", wide$plant_individual_id)
  idx_pid <- match(key_df, key_w)
  idx_cat <- match(trimws(as.character(closed_df$catalogNumber)), trimws(as.character(wide$catalogNumber)))
  raw_cols <- setdiff(names(wide), c("catalogNumber", "plant_individual_id"))

  micro_std <- character(0)
  bench_std <- character(0)
  for (rc in raw_cols) {
    v_pid <- suppressWarnings(as.numeric(wide[[rc]][idx_pid]))
    v_cat <- suppressWarnings(as.numeric(wide[[rc]][idx_cat]))
    v_join <- ifelse(is.finite(v_pid), v_pid, v_cat)
    closed_df[[rc]] <- v_join
    vf <- which(is.finite(v_join))
    vr <- intersect(vf, ref_idx)
    if (length(vr) < 3L) vr <- vf
    cov_ref <- mean(is.finite(v_join[ref_idx]))
    if (length(vr) < 3L || cov_ref < as.numeric(min_cov)) next
    sd_v <- stats::sd(v_join[vr])
    if (!is.finite(sd_v) || sd_v <= 1e-6) next
    sc_nm <- paste0(rc, "_std")
    out_v <- rep(NA_real_, n)
    out_v[vf] <- round((v_join[vf] - mean(v_join[vr])) / sd_v, 5)
    closed_df[[sc_nm]] <- out_v
    if (grepl("^micro_", rc)) micro_std <- c(micro_std, sc_nm) else bench_std <- c(bench_std, sc_nm)
  }
  list(df = closed_df, micro_std_cols = micro_std, bench_std_cols = bench_std)
}

compute_escofier_pages_mfa_projection_r <- function(df, mfa_blocks, ref_mask = NULL, n_pcs = 6L) {
  if (!is.data.frame(df) || nrow(df) < 4L || !is.list(mfa_blocks) || length(mfa_blocks) == 0L) return(NULL)
  n <- nrow(df)
  ref_i <- if (!is.null(ref_mask) && length(ref_mask) == n && sum(as.logical(ref_mask), na.rm = TRUE) >= 4L) which(as.logical(ref_mask)) else seq_len(n)
  scaled_blocks <- list()
  block_sigma1 <- numeric(0)
  block_inertia <- numeric(0)
  used_cols <- character(0)

  for (bnm in names(mfa_blocks)) {
    bcols <- intersect(as.character(mfa_blocks[[bnm]]), names(df))
    if (length(bcols) == 0L) next
    Xb <- as.matrix(df[, bcols, drop = FALSE]); storage.mode(Xb) <- "double"
    keep_c <- logical(ncol(Xb))
    for (j in seq_len(ncol(Xb))) {
      rv <- Xb[ref_i, j]; rv <- rv[is.finite(rv)]
      if (length(rv) >= 3L && isTRUE(stats::sd(rv) > 1e-6)) {
        mu_j <- mean(rv); sd_j <- stats::sd(rv)
        Xb[, j] <- (Xb[, j] - mu_j) / sd_j
        Xb[!is.finite(Xb[, j]), j] <- 0.0
        keep_c[j] <- TRUE
      }
    }
    if (!any(keep_c)) next
    Xb <- Xb[, keep_c, drop = FALSE]
    Z_ref <- Xb[ref_i, , drop = FALSE] / sqrt(max(1.0, length(ref_i) - 1.0))
    s1 <- tryCatch(svd(Z_ref, nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
    if (!is.finite(s1) || s1 <= 1e-8) s1 <- 1.0
    Xb_scaled <- Xb / s1
    s1_post <- tryCatch(svd(Xb_scaled[ref_i, , drop = FALSE] / sqrt(max(1.0, length(ref_i) - 1.0)), nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
    scaled_blocks[[bnm]] <- Xb_scaled
    block_sigma1[[bnm]] <- s1
    block_inertia[[bnm]] <- s1_post^2
    used_cols <- c(used_cols, colnames(Xb))
  }
  if (length(scaled_blocks) == 0L) return(NULL)
  X_cat <- do.call(cbind, scaled_blocks)
  sv <- svd(X_cat[ref_i, , drop = FALSE])
  k_out <- max(1L, min(as.integer(n_pcs), ncol(X_cat), length(ref_i) - 1L))
  scores <- X_cat %*% sv$v[, seq_len(k_out), drop = FALSE]
  colnames(scores) <- paste0("MFA_PC", seq_len(k_out))
  list(
    X_mfa = scores,
    used_cols = unique(used_cols),
    block_sigma1 = block_sigma1,
    block_first_eigenvalue = block_inertia,
    active_blocks = names(scaled_blocks)
  )
}
