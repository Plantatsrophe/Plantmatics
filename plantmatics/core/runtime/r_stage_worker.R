#!/usr/bin/env Rscript
# ==============================================================================
# Module: plantmatics/core/runtime/r_stage_worker.R
# Persistent Warm-R worker loop for `plantmatics/core/runtime/r_stage_daemon.py`.
# Supports zero-temp-file pipe-framed RPC (`__PIPE_RPC__`) with legacy file-spec
# fallback, O(1) incremental global state reset, read-only static cache retention,
# and bounded periodic heap release. Pure POSIX ERE compliant.
# ==============================================================================

local({
  options(rgl.useNULL = TRUE)
  Sys.setenv(PLANTMATICS_WARM_R_WORKER = "1", GDAL_NUM_THREADS = "1")
  boot_wd <- getwd()
  preload_script <- Sys.getenv("PLANTMATICS_PRELOAD_R_SCRIPT", unset = "")
  extra_preloads <- Sys.getenv("PLANTMATICS_EXTRA_PRELOAD_R_SCRIPTS", unset = "")
  Sys.unsetenv("PLANTMATICS_PRELOAD_R_SCRIPT")
  Sys.unsetenv("PLANTMATICS_EXTRA_PRELOAD_R_SCRIPTS")

  preload_vec <- c(
    preload_script,
    if (nzchar(extra_preloads)) strsplit(extra_preloads, ";", fixed = TRUE)[[1L]] else character(0)
  )
  preload_vec <- preload_vec[nzchar(trimws(preload_vec))]

  for (ps_i in preload_vec) {
    boot_err <- NULL
    tryCatch(
      suppressMessages(source(ps_i, local = .GlobalEnv)),
      error = function(e) { boot_err <<- conditionMessage(e) }
    )
    if (!is.null(boot_err)) {
      cat("<<<PLANTMATICS_BOOT_ERROR>>>:", ps_i, ": ", boot_err, "\n", sep = "")
      flush(stdout())
      quit(save = "no", status = 2L)
    }
  }

  while (grDevices::dev.cur() > 1L) {
    tryCatch(grDevices::dev.off(), error = function(e) break)
  }
  if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
  if (requireNamespace("terra", quietly = TRUE)) {
    tryCatch(terra::terraOptions(progress = 0), error = function(e) NULL)
  }

  preserved_cache_envs <- c(
    ".barve_m_epa_cache",
    ".na_basemap_cache_env",
    ".run_scoped_master_sql_cache",
    ".tier_a_efa_ect_mem_cache",
    ".public_backbone_rds_cache",
    ".env_bg_quadrature_mem_cache",
    ".step06_dryad_trees_mem_cache",
    ".sgmc_sf_cache",
    ".na_sub_sf_cache",
    ".org11_ref_mem_cache",
    ".plantmatics_psock_pool_env",
    ".pm_source_cache_env",
    ".step04_anchor_cache_env"
  )

  boot_snapshot <- as.list.environment(.GlobalEnv, all.names = TRUE)
  boot_names <- names(boot_snapshot)
  boot_non_preserved <- setdiff(boot_names, preserved_cache_envs)
  boot_is_fn <- vapply(boot_non_preserved, function(nm) is.function(boot_snapshot[[nm]]), logical(1))
  boot_val_names <- boot_non_preserved[!boot_is_fn]
  boot_fn_names <- boot_non_preserved[boot_is_fn]
  boot_rng_kind <- RNGkind()
  boot_has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  rpc_counter <- 0L

  restore_worker_state <- function(force_full_fn_check = FALSE) {
    rpc_counter <<- rpc_counter + 1L
    while (grDevices::dev.cur() > 1L) {
      tryCatch(grDevices::dev.off(), error = function(e) break)
    }
    if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
    if (!identical(getwd(), boot_wd)) tryCatch(setwd(boot_wd), error = function(e) NULL)
    tryCatch(do.call(RNGkind, as.list(boot_rng_kind)), error = function(e) NULL)

    cur_names <- ls(envir = .GlobalEnv, all.names = TRUE)
    extra_names <- setdiff(cur_names, c(boot_names, preserved_cache_envs))
    if (length(extra_names) > 0L) {
      rm(list = extra_names, envir = .GlobalEnv)
    }
    for (nm in boot_val_names) {
      if (!exists(nm, envir = .GlobalEnv, inherits = FALSE) ||
          !identical(get(nm, envir = .GlobalEnv, inherits = FALSE), boot_snapshot[[nm]])) {
        assign(nm, boot_snapshot[[nm]], envir = .GlobalEnv)
      }
    }
    if (isTRUE(force_full_fn_check)) {
      for (nm in boot_fn_names) {
        if (!exists(nm, envir = .GlobalEnv, inherits = FALSE) ||
            !identical(get(nm, envir = .GlobalEnv, inherits = FALSE), boot_snapshot[[nm]])) {
          assign(nm, boot_snapshot[[nm]], envir = .GlobalEnv)
        }
      }
    } else {
      for (nm in c("q", "quit", "commandArgs")) {
        if (nm %in% boot_names) {
          assign(nm, boot_snapshot[[nm]], envir = .GlobalEnv)
        } else if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) {
          rm(list = nm, envir = .GlobalEnv)
        }
      }
    }
    if (!boot_has_seed && exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    if (exists(".packera_taxon_syn_env", envir = .GlobalEnv, inherits = FALSE)) {
      syn_e <- get(".packera_taxon_syn_env", envir = .GlobalEnv, inherits = FALSE)
      if (is.environment(syn_e)) {
        syn_e$db_sig <- ""
        syn_e$syn_map <- character(0)
        syn_e$py_memo <- character(0)
      }
    }
    if (exists(".AUTH_WEIGHT_CFG_ENV", envir = .GlobalEnv, inherits = FALSE)) {
      aw_e <- get(".AUTH_WEIGHT_CFG_ENV", envir = .GlobalEnv, inherits = FALSE)
      if (is.environment(aw_e)) {
        rm(list = ls(envir = aw_e, all.names = TRUE), envir = aw_e)
      }
    }
    if (requireNamespace("terra", quietly = TRUE)) {
      tryCatch(terra::tmpFiles(current = TRUE, orphan = FALSE, old = FALSE, remove = TRUE), error = function(e) NULL)
    }
    if (length(extra_names) >= 12L || (rpc_counter %% 4L == 0L)) {
      invisible(gc(FALSE))
    }
  }

  cat("<<<PLANTMATICS_BOOT_READY>>>\n")
  flush(stdout())

  con_in <- file("stdin", open = "r")
  on.exit({
    if (exists("close_plantmatics_psock_pool", envir = .GlobalEnv, mode = "function")) {
      tryCatch(get("close_plantmatics_psock_pool", envir = .GlobalEnv)(), error = function(e) NULL)
    }
    tryCatch(close(con_in), error = function(e) NULL)
  }, add = TRUE)

  repeat {
    spec_line <- readLines(con_in, n = 1L, warn = FALSE)
    if (length(spec_line) == 0L) break
    spec_line <- trimws(spec_line)
    if (!nzchar(spec_line)) next
    if (identical(spec_line, "__QUIT__")) break

    is_pipe_rpc <- identical(spec_line, "__PIPE_RPC__")
    out_file <- ""
    err_file <- ""
    status_file <- ""
    if (is_pipe_rpc) {
      hdr <- readLines(con_in, n = 6L, warn = FALSE)
      if (length(hdr) < 6L) break
      mode <- hdr[1L]
      entry_fn <- hdr[2L]
      req_cwd <- hdr[3L]
      script_path <- hdr[4L]
      done_token <- hdr[5L]
      n_args <- suppressWarnings(as.integer(hdr[6L]))
      if (is.na(n_args) || n_args < 0L) n_args <- 0L
      cli_args <- if (n_args > 0L) readLines(con_in, n = n_args, warn = FALSE) else character(0)
      n_env_ln <- readLines(con_in, n = 1L, warn = FALSE)
      n_env <- suppressWarnings(as.integer(n_env_ln[1L]))
      if (is.na(n_env) || n_env < 0L) n_env <- 0L
      env_raw <- if (n_env > 0L) readLines(con_in, n = n_env, warn = FALSE) else character(0)
      eq_pos <- regexpr("=", env_raw, fixed = TRUE)
      valid_e <- eq_pos > 1L
      env_keys <- ifelse(valid_e, substr(env_raw, 1L, eq_pos - 1L), "")
      env_vals <- ifelse(valid_e, substr(env_raw, eq_pos + 1L, nchar(env_raw)), "__UNSET__")
      keep_e <- nzchar(env_keys)
      env_keys <- env_keys[keep_e]
      env_vals <- env_vals[keep_e]
    } else {
      hdr <- readLines(spec_line, warn = FALSE, encoding = "UTF-8")
      mode <- hdr[1L]
      entry_fn <- hdr[2L]
      req_cwd <- hdr[3L]
      script_path <- hdr[4L]
      args_file <- hdr[5L]
      env_keys_file <- hdr[6L]
      env_vals_file <- hdr[7L]
      out_file <- hdr[8L]
      err_file <- hdr[9L]
      status_file <- hdr[10L]
      done_token <- hdr[11L]
      cli_args <- if (nzchar(args_file) && file.exists(args_file)) readLines(args_file, warn = FALSE, encoding = "UTF-8") else character(0)
      env_keys <- if (nzchar(env_keys_file) && file.exists(env_keys_file)) readLines(env_keys_file, warn = FALSE, encoding = "UTF-8") else character(0)
      env_vals <- if (nzchar(env_vals_file) && file.exists(env_vals_file)) readLines(env_vals_file, warn = FALSE, encoding = "UTF-8") else character(0)
    }

    prev_env <- stats::setNames(vector("list", length(env_keys)), env_keys)
    for (idx in seq_along(env_keys)) {
      k <- env_keys[idx]
      cur_v <- Sys.getenv(k, unset = NA_character_)
      prev_env[[k]] <- cur_v
      v <- if (idx <= length(env_vals)) env_vals[idx] else "__UNSET__"
      if (identical(v, "__UNSET__")) {
        if (!is.na(cur_v)) Sys.unsetenv(k)
      } else if (!identical(cur_v, v)) {
        do.call(Sys.setenv, stats::setNames(list(v), k))
      }
    }

    err_chunks <- character(0)
    out_captured <- character(0)
    job_rc <- 0L
    .warm_r_quit <- function(save = "default", status = 0L, runLast = TRUE) {
      cond <- structure(
        list(message = paste0("quit(", status, ")"), status = suppressWarnings(as.integer(status))),
        class = c("plantmatics_warm_r_quit", "condition")
      )
      signalCondition(cond)
      stop(cond)
    }
    assign("q", .warm_r_quit, envir = .GlobalEnv)
    assign("quit", .warm_r_quit, envir = .GlobalEnv)
    run_body <- function() {
      if (nzchar(req_cwd) && !identical(getwd(), req_cwd)) setwd(req_cwd)
      if (identical(mode, "cli")) {
        fn_obj <- get(entry_fn, envir = .GlobalEnv, mode = "function")
        if (entry_fn %in% c("main", "main_stage06_diagnosability", "main_regen", "main_orphan_swarm_discovery", "main_orphan_swarm_figures", "main_delimited_range_maps")) {
          fn_obj(cli_args)
        } else {
          opts_obj <- parse_args_robust(cli_args)
          fn_obj(opts_obj)
        }
      } else {
        assign("commandArgs", function(trailingOnly = FALSE) {
          if (isTRUE(trailingOnly)) cli_args else base::commandArgs(FALSE)
        }, envir = .GlobalEnv)
        exprs <- parse(file = script_path, encoding = "UTF-8")
        if (length(exprs) > 0L) {
          eval(as.call(c(quote(`{`), as.list(exprs))), envir = .GlobalEnv)
        }
      }
      invisible(NULL)
    }

    tryCatch(
      withCallingHandlers(
        {
          if (is_pipe_rpc) {
            out_captured <- utils::capture.output(run_body())
          } else {
            utils::capture.output(run_body(), file = out_file)
          }
        },
        message = function(m) {
          if (sink.number(type = "message") == 2L) {
            err_chunks <<- c(err_chunks, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        },
        warning = function(w) {
          if (sink.number(type = "message") == 2L) {
            err_chunks <<- c(err_chunks, paste0("Warning message: ", conditionMessage(w), "\n"))
            invokeRestart("muffleWarning")
          }
        }
      ),
      plantmatics_warm_r_quit = function(e) {
        st_v <- suppressWarnings(as.integer(e$status))
        job_rc <<- if (length(st_v) == 1L && is.finite(st_v)) st_v else 0L
      },
      error = function(e) {
        job_rc <<- 1L
        err_chunks <<- c(err_chunks, paste0("Error: ", conditionMessage(e), "\n"))
      }
    )

    for (k in names(prev_env)) {
      pv <- prev_env[[k]]
      cur_v <- Sys.getenv(k, unset = NA_character_)
      if (is.na(pv)) {
        if (!is.na(cur_v)) Sys.unsetenv(k)
      } else if (!identical(cur_v, pv)) {
        do.call(Sys.setenv, stats::setNames(list(pv), k))
      }
    }
    restore_worker_state(force_full_fn_check = !identical(mode, "cli"))

    if (is_pipe_rpc) {
      jid <- sub("^<<<PLANTMATICS_RPC_DONE_([^>]+)>>>$", "\\1", done_token)
      cat(sprintf("<<<PLANTMATICS_RPC_META_%s>>>:%d\n", jid, as.integer(job_rc)))
      if (length(out_captured) > 0L) {
        cat(sprintf("<<<PLANTMATICS_RPC_OUT_%s>>>\n", jid))
        cat(paste(out_captured, collapse = "\n"), "\n", sep = "")
      }
      if (length(err_chunks) > 0L) {
        cat(sprintf("<<<PLANTMATICS_RPC_ERR_%s>>>\n", jid))
        err_txt <- paste(err_chunks, collapse = "")
        cat(err_txt, if (!grepl("\n$", err_txt)) "\n" else "", sep = "")
      }
      cat(done_token, "\n", sep = "")
    } else {
      writeLines(paste(err_chunks, collapse = ""), con = err_file, sep = "")
      writeLines(as.character(as.integer(job_rc)), con = status_file)
      cat(done_token, "\n", sep = "")
    }
    flush(stdout())
  }
})
