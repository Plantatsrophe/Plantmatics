#!/usr/bin/env Rscript
# ==============================================================================
# Module: plantmatics/core/runtime/r_stage_worker.R
# Persistent Warm-R worker loop for `plantmatics/core/runtime/r_stage_daemon.py`.
# Preloads one stage's package and helper graph once at boot, executes isolated
# jobs with deterministic RNG/env cleanup, preserves read-only static caches,
# and releases terra temp files and heap memory between jobs. Pure POSIX ERE.
# ==============================================================================

local({
  options(rgl.useNULL = TRUE)
  Sys.setenv(PLANTMATICS_WARM_R_WORKER = "1")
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
    ".pm_source_cache_env"
  )

  boot_snapshot <- as.list.environment(.GlobalEnv, all.names = TRUE)
  boot_names <- names(boot_snapshot)
  boot_rng_kind <- RNGkind()
  boot_has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  restore_worker_state <- function() {
    while (grDevices::dev.cur() > 1L) {
      tryCatch(grDevices::dev.off(), error = function(e) break)
    }
    if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
    tryCatch(setwd(boot_wd), error = function(e) NULL)
    tryCatch(do.call(RNGkind, as.list(boot_rng_kind)), error = function(e) NULL)

    cur_names <- ls(envir = .GlobalEnv, all.names = TRUE)
    extra_names <- setdiff(cur_names, c(boot_names, preserved_cache_envs))
    if (length(extra_names) > 0L) {
      rm(list = extra_names, envir = .GlobalEnv)
    }
    for (nm in setdiff(boot_names, preserved_cache_envs)) {
      if (!exists(nm, envir = .GlobalEnv, inherits = FALSE) ||
          !identical(get(nm, envir = .GlobalEnv, inherits = FALSE), boot_snapshot[[nm]])) {
        assign(nm, boot_snapshot[[nm]], envir = .GlobalEnv)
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
    invisible(gc(FALSE))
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

    cli_args <- if (nzchar(args_file) && file.exists(args_file)) {
      readLines(args_file, warn = FALSE, encoding = "UTF-8")
    } else {
      character(0)
    }
    env_keys <- if (nzchar(env_keys_file) && file.exists(env_keys_file)) {
      readLines(env_keys_file, warn = FALSE, encoding = "UTF-8")
    } else {
      character(0)
    }
    env_vals <- if (nzchar(env_vals_file) && file.exists(env_vals_file)) {
      readLines(env_vals_file, warn = FALSE, encoding = "UTF-8")
    } else {
      character(0)
    }

    prev_env <- stats::setNames(vector("list", length(env_keys)), env_keys)
    for (idx in seq_along(env_keys)) {
      k <- env_keys[idx]
      prev_env[[k]] <- Sys.getenv(k, unset = NA_character_)
      v <- if (idx <= length(env_vals)) env_vals[idx] else "__UNSET__"
      if (identical(v, "__UNSET__")) {
        Sys.unsetenv(k)
      } else {
        do.call(Sys.setenv, stats::setNames(list(v), k))
      }
    }

    err_chunks <- character(0)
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
    tryCatch(
      withCallingHandlers(
        utils::capture.output({
          if (nzchar(req_cwd)) setwd(req_cwd)
          if (identical(mode, "cli")) {
            fn_obj <- get(entry_fn, envir = .GlobalEnv, mode = "function")
            if (entry_fn %in% c("main", "main_stage06_diagnosability", "main_regen", "main_orphan_swarm_discovery", "main_orphan_swarm_figures")) {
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
        }, file = out_file),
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
      if (is.na(pv)) {
        Sys.unsetenv(k)
      } else {
        do.call(Sys.setenv, stats::setNames(list(pv), k))
      }
    }
    restore_worker_state()

    writeLines(paste(err_chunks, collapse = ""), con = err_file, sep = "")
    writeLines(as.character(as.integer(job_rc)), con = status_file)
    cat(done_token, "\n", sep = "")
    flush(stdout())
  }
})
