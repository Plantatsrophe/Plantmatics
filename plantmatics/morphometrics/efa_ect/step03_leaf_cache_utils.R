# Step 03 Persistent Tier-A Leaf EFA & ECT Cache (data/.pipeline_cache/leaf_efa_ect/)
# Pure POSIX ERE; atomic PID-suffixed disk writes + Warm-R in-memory index memoization.
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists(".tier_a_efa_ect_mem_cache", envir = .GlobalEnv, inherits = FALSE)) {
  assign(".tier_a_efa_ect_mem_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
}

.step03_resolve_leaf_cache_dir <- function(contours_dir = NULL) {
  if (identical(trimws(Sys.getenv("PLANTMATICS_DISABLE_STEP03_CACHE", unset = "")), "1")) return(NULL)
  if (identical(trimws(Sys.getenv("PLANTMATICS_DEMO_MODE", unset = "")), "1") ||
      identical(trimws(Sys.getenv("PLANTMATICS_DEMO_MODE", unset = "")), "1")) return(NULL)
  ovr <- trimws(Sys.getenv("PLANTMATICS_STEP03_CACHE_DIR", unset = ""))
  if (nzchar(ovr)) return(ovr)
  if (is.null(contours_dir) || !nzchar(trimws(as.character(contours_dir)))) return(NULL)
  c_norm <- tryCatch(normalizePath(contours_dir, winslash = "/", mustWork = FALSE), error = function(e) "")
  d_norm <- tryCatch(normalizePath("data", winslash = "/", mustWork = FALSE), error = function(e) "")
  if (!nzchar(c_norm) || !nzchar(d_norm) || !startsWith(c_norm, paste0(d_norm, "/"))) return(NULL)
  file.path(d_norm, ".pipeline_cache", "leaf_efa_ect")
}

.step03_leaf_fingerprints_r <- function(coo_list, fac_df) {
  n <- length(coo_list)
  if (n == 0L) return(character(0))
  sids <- if (!is.null(names(coo_list)) && length(names(coo_list)) == n) as.character(names(coo_list)) else as.character(fac_df$shape_id)
  ncc <- if ("n_lamina_components" %in% names(fac_df)) suppressWarnings(as.integer(fac_df$n_lamina_components)) else rep(1L, n)
  ncc[is.na(ncc)] <- 1L
  evf <- if ("enclosed_void_frac" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$enclosed_void_frac)) else rep(0.0, n)
  evf[!is.finite(evf)] <- 0.0
  mup <- if ("mask_is_upright" %in% names(fac_df)) as.integer(!is.na(fac_df$mask_is_upright) & as.logical(fac_df$mask_is_upright)) else rep(0L, n)
  geom_sig <- vapply(seq_len(n), function(i) {
    co <- coo_list[[i]]
    if (is.null(co) || !is.matrix(co) || nrow(co) < 3L) return("0_0_0_0")
    nr <- nrow(co)
    sprintf("%d_%.3f_%.3f_%.3f", nr, co[1L, 1L], co[nr, 2L], sum(co[, 1L]^2 + co[, 2L]^2))
  }, character(1L))
  paste(sids, geom_sig, ncc, sprintf("%.4f", evf), mup, sep = "|")
}

.step03_atomic_save_rds <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- sprintf("%s.%d.tmp", path, Sys.getpid())
  ok <- tryCatch({ saveRDS(obj, tmp, compress = FALSE); file.rename(tmp, path) }, error = function(e) { tryCatch(unlink(tmp), error = function(e2) NULL); FALSE })
  invisible(isTRUE(ok))
}

.step03_load_cached_rds <- function(path, mem_key) {
  if (!file.exists(path)) return(NULL)
  mt <- as.character(file.info(path)$mtime)
  sz <- as.character(file.info(path)$size)
  sig <- paste0(mt, "_", sz)
  mc <- get(".tier_a_efa_ect_mem_cache", envir = .GlobalEnv, inherits = FALSE)
  hit <- get0(mem_key, envir = mc, inherits = FALSE)
  if (!is.null(hit) && identical(hit$sig, sig)) return(hit$obj)
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.null(obj)) assign(mem_key, list(sig = sig, obj = obj), envir = mc)
  obj
}

step03_cached_efa_lookup_r <- function(coo_list, fac_df, h_opt, non_jordan_mask, contours_dir, compute_missing_fn, unwind_phase = TRUE) {
  n <- length(coo_list)
  h_int <- as.integer(h_opt)
  h_cols <- as.vector(outer(c("A", "B", "C", "D"), seq_len(h_int), function(x, y) paste0(x, y)))
  cdir <- .step03_resolve_leaf_cache_dir(contours_dir)
  if (is.null(cdir) || n == 0L) return(compute_missing_fn(seq_len(n)))

  fps <- .step03_leaf_fingerprints_r(coo_list, fac_df)
  tag <- if (isTRUE(unwind_phase)) sprintf("efa_h%d", h_int) else sprintf("efa_h%d_raw", h_int)
  rds_p <- file.path(cdir, sprintf("%s_v1.rds", tag))
  cached <- .step03_load_cached_rds(rds_p, tag)
  out_mat <- matrix(NA_real_, nrow = n, ncol = length(h_cols), dimnames = list(names(coo_list), h_cols))
  hit_m <- rep(FALSE, n)

  if (is.list(cached) && is.character(cached$fps) && is.matrix(cached$mat) && identical(colnames(cached$mat), h_cols)) {
    mi <- match(fps, cached$fps)
    ok_i <- which(!is.na(mi))
    if (length(ok_i) > 0L) {
      out_mat[ok_i, ] <- cached$mat[mi[ok_i], , drop = FALSE]
      hit_m[ok_i] <- TRUE
    }
  }
  miss_idx <- which(!hit_m)
  if (length(miss_idx) > 0L) {
    new_m <- compute_missing_fn(miss_idx)
    if (is.matrix(new_m) && nrow(new_m) == length(miss_idx) && ncol(new_m) == length(h_cols)) {
      out_mat[miss_idx, ] <- new_m
      all_fps <- c(if (is.list(cached) && is.character(cached$fps)) cached$fps else character(0), fps[miss_idx])
      all_mat <- rbind(if (is.list(cached) && is.matrix(cached$mat) && identical(colnames(cached$mat), h_cols)) cached$mat else matrix(numeric(0), 0L, length(h_cols), dimnames = list(NULL, h_cols)), new_m)
      keep_u <- !duplicated(all_fps, fromLast = TRUE)
      store <- list(fps = all_fps[keep_u], mat = all_mat[keep_u, , drop = FALSE])
      .step03_atomic_save_rds(store, rds_p)
      mc <- get(".tier_a_efa_ect_mem_cache", envir = .GlobalEnv, inherits = FALSE)
      assign(tag, list(sig = paste0(as.character(file.info(rds_p)$mtime), "_", as.character(file.info(rds_p)$size)), obj = store), envir = mc)
    }
  }
  if (any(non_jordan_mask)) out_mat[which(non_jordan_mask), ] <- NA_real_
  attr(out_mat, "efa_phase_unwound") <- isTRUE(unwind_phase)
  message(sprintf("[Step 03 EFA Cache] Hits: %d / %d leaves (computed %d, H=%d%s).", sum(hit_m), n, length(miss_idx), h_int, if (isTRUE(unwind_phase)) "" else " raw"))
  out_mat
}

step03_run_cached_efa_r <- function(coo_list, fac_df, h_opt, non_jordan_mask, contours_dir, pure_efa_fn, unwind_phase = TRUE) {
  h_int <- as.integer(h_opt)
  h_cols <- as.vector(outer(c("A", "B", "C", "D"), seq_len(h_int), function(x, y) paste0(x, y)))
  step03_cached_efa_lookup_r(coo_list, fac_df, h_int, non_jordan_mask, contours_dir, function(m_idx) {
    sub_c <- coo_list[m_idx]; sub_f <- fac_df[m_idx, , drop = FALSE]
    hm <- if (requireNamespace("Momocs", quietly = TRUE) && length(sub_c) >= 32L && exists("run_parallel_momocs_efa", mode = "function") && exists("resolve_plantmatics_workers", mode = "function") && resolve_plantmatics_workers(64L) > 1L) {
      pe <- tryCatch(run_parallel_momocs_efa(sub_c, sub_f, h_int, function(...) h_int), error = function(e) NULL); if (!is.null(pe$harm_mat)) pe$harm_mat else NULL
    } else NULL
    if (is.null(hm)) {
      hl <- if (length(sub_c) >= 32L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(sub_c, function(c) pure_efa_fn(c, nb_h = h_int, norm = FALSE, start = FALSE), mc.cores = resolve_plantmatics_workers(64L, length(sub_c))) else lapply(sub_c, function(c) pure_efa_fn(c, nb_h = h_int, norm = FALSE, start = FALSE))
      hm <- do.call(rbind, hl); colnames(hm) <- h_cols
    }
    if (all(h_cols %in% colnames(hm))) hm <- hm[, h_cols, drop = FALSE] else colnames(hm) <- h_cols
    if (isTRUE(unwind_phase) && exists("optimize_upright_efa_phase_r", mode = "function")) hm <- optimize_upright_efa_phase_r(hm)$coe
    hm
  }, unwind_phase = unwind_phase)
}

step03_cached_ect_extract_r <- function(coo_list, fac_df, masks_dir, contours_dir, num_thresh = 32L, num_dirs = 360L) {
  n <- nrow(fac_df)
  cdir <- .step03_resolve_leaf_cache_dir(contours_dir)
  if (is.null(cdir) || n == 0L) {
    return(extract_step03_leaf_ect_vectors(coo_list, fac_df, masks_dir = masks_dir, num_thresh = num_thresh, num_dirs = num_dirs))
  }
  m_dim <- as.integer(as.integer(num_thresh) * (floor(as.integer(num_dirs) / 2L) + 1L))
  fps <- .step03_leaf_fingerprints_r(coo_list, fac_df)
  idx_p <- file.path(cdir, sprintf("ect_%dx%d_v1_index.rds", as.integer(num_thresh), as.integer(num_dirs)))
  bin_p <- file.path(cdir, sprintf("ect_%dx%d_v1.f32", as.integer(num_thresh), as.integer(num_dirs)))

  idx_obj <- .step03_load_cached_rds(idx_p, sprintf("ect_idx_%dx%d", as.integer(num_thresh), as.integer(num_dirs)))
  has_bin <- !is.null(idx_obj) && is.list(idx_obj) && identical(as.integer(idx_obj$m_dim), m_dim) && file.exists(bin_p) &&
    isTRUE(file.info(bin_p)$size == as.numeric(length(idx_obj$fps)) * as.numeric(m_dim) * 4.0)

  ect_mat <- matrix(NA_real_, nrow = n, ncol = m_dim)
  comp <- rep(NA_real_, n); lsym <- rep(NA_real_, n); basym <- rep(NA_real_, n); val <- rep(FALSE, n)
  hit_m <- rep(FALSE, n)

  if (isTRUE(has_bin)) {
    mi <- match(fps, idx_obj$fps)
    ok_i <- which(!is.na(mi))
    if (length(ok_i) > 0L) {
      rec_ids <- mi[ok_i]
      comp[ok_i] <- idx_obj$comp[rec_ids]; lsym[ok_i] <- idx_obj$lsym[rec_ids]
      basym[ok_i] <- idx_obj$basym[rec_ids]; val[ok_i] <- idx_obj$val[rec_ids]
      v_ok <- ok_i[val[ok_i]]
      if (length(v_ok) > 0L) {
        r_v <- mi[v_ok]; ord_r <- order(r_v); r_s <- r_v[ord_r]; v_s <- v_ok[ord_r]
        con <- file(bin_p, open = "rb"); on.exit(tryCatch(close(con), error = function(e) NULL), add = TRUE)
        row_bytes <- as.numeric(m_dim) * 4.0
        # Coalesce contiguous record runs to minimize seek syscalls
        runs_start <- c(1L, which(diff(r_s) != 1L) + 1L)
        runs_end <- c(runs_start[-1L] - 1L, length(r_s))
        for (ri in seq_along(runs_start)) {
          a <- runs_start[ri]; b <- runs_end[ri]; cnt <- b - a + 1L
          seek(con, where = as.numeric(r_s[a] - 1L) * row_bytes, origin = "start", rw = "read")
          raw_v <- readBin(con, what = "numeric", n = cnt * m_dim, size = 4L, endian = "little")
          ect_mat[v_s[a:b], ] <- matrix(raw_v, nrow = cnt, ncol = m_dim, byrow = TRUE)
        }
      }
      hit_m[ok_i] <- TRUE
    }
  }

  miss_idx <- which(!hit_m)
  if (length(miss_idx) > 0L) {
    sub_ext <- extract_step03_leaf_ect_vectors(coo_list[miss_idx], fac_df[miss_idx, , drop = FALSE], masks_dir = masks_dir, num_thresh = num_thresh, num_dirs = num_dirs)
    if (is.matrix(sub_ext$ect_mat) && ncol(sub_ext$ect_mat) == m_dim) {
      ect_mat[miss_idx, ] <- sub_ext$ect_mat
      comp[miss_idx] <- sub_ext$complexity; lsym[miss_idx] <- sub_ext$lobe_sym
      basym[miss_idx] <- sub_ext$bilateral_asym; val[miss_idx] <- sub_ext$valid
      tryCatch({
        dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
        old_n <- if (isTRUE(has_bin)) length(idx_obj$fps) else 0L
        new_fps <- fps[miss_idx]; keep_u <- !duplicated(new_fps)
        add_i <- miss_idx[keep_u]; n_add <- length(add_i)
        bin_tmp <- sprintf("%s.%d.tmp", bin_p, Sys.getpid())
        if (isTRUE(has_bin) && old_n > 0L) file.copy(bin_p, bin_tmp, overwrite = TRUE)
        con_w <- file(bin_tmp, open = if (isTRUE(has_bin) && old_n > 0L) "r+b" else "wb")
        on.exit(tryCatch(close(con_w), error = function(e) NULL), add = TRUE)
        if (isTRUE(has_bin) && old_n > 0L) seek(con_w, where = 0, origin = "end", rw = "write")
        add_mat <- ect_mat[add_i, , drop = FALSE]; add_mat[!is.finite(add_mat)] <- 0.0
        writeBin(as.numeric(t(add_mat)), con_w, size = 4L, endian = "little")
        close(con_w)
        if (file.rename(bin_tmp, bin_p)) {
          new_idx <- list(
            m_dim = m_dim,
            fps = c(if (isTRUE(has_bin)) idx_obj$fps else character(0), fps[add_i]),
            comp = c(if (isTRUE(has_bin)) idx_obj$comp else numeric(0), comp[add_i]),
            lsym = c(if (isTRUE(has_bin)) idx_obj$lsym else numeric(0), lsym[add_i]),
            basym = c(if (isTRUE(has_bin)) idx_obj$basym else numeric(0), basym[add_i]),
            val = c(if (isTRUE(has_bin)) idx_obj$val else logical(0), val[add_i])
          )
          .step03_atomic_save_rds(new_idx, idx_p)
        }
      }, error = function(e) NULL)
    } else return(extract_step03_leaf_ect_vectors(coo_list, fac_df, masks_dir = masks_dir, num_thresh = num_thresh, num_dirs = num_dirs))
  }

  rn <- if ("shape_id" %in% names(fac_df)) as.character(fac_df$shape_id) else rownames(fac_df)
  if (!is.null(rn) && length(rn) == n) rownames(ect_mat) <- rn
  message(sprintf("[Step 03 ECT Cache] Hits: %d / %d leaves (computed %d).", sum(hit_m), n, length(miss_idx)))
  list(ect_mat = ect_mat, complexity = comp, lobe_sym = lsym, bilateral_asym = basym, valid = val, ect_sym_mats = list(), sym_vecs = NULL, ect_sym_dim = m_dim)
}
