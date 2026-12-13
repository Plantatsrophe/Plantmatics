if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/core/r_bridge/db_r_env_parallel.R
# Schema constants, cross-OS parallel helpers (POSIX fork + Windows PSOCK),
# SQLite pragmas, and column registries. Pure POSIX ERE compliant.
# ==============================================================================

PLANTMATICS_V1_SCHEMA_USER_VERSION <- 20261127L
PLANTMATICS_SCHEMA_USER_VERSION <- 20270101L

env_plantmatics_get <- function(p_key, k_key = NULL, unset = "") {
  v <- Sys.getenv(p_key, unset = "")
  if (nzchar(trimws(v))) {
    return(v)
  }
  unset
}

resolve_plantmatics_workers <- function(max_workers = 64L, n_tasks = NULL) {
  if (identical(Sys.getenv("PLANTMATICS_IN_FORK_WORKER", unset = ""), "1")) {
    return(1L)
  }
  req_backend <- tolower(trimws(Sys.getenv("PLANTMATICS_R_PARALLEL_BACKEND", unset = "")))
  if (identical(req_backend, "serial") || !requireNamespace("parallel", quietly = TRUE)) {
    return(1L)
  }
  r_env_w <- suppressWarnings(as.integer(trimws(env_plantmatics_get("PLANTMATICS_R_MAX_WORKERS"))))
  env_w <- if (!is.na(r_env_w) && r_env_w >= 1L) r_env_w else suppressWarnings(as.integer(trimws(env_plantmatics_get("PLANTMATICS_MAX_WORKERS"))))
  max_w_cap <- if (!is.null(max_workers) && length(max_workers) == 1L && is.finite(max_workers) && as.integer(max_workers) >= 1L) as.integer(max_workers) else NA_integer_
  if (is.na(env_w) || env_w < 1L) {
    det_log <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 1L)
    det_phys <- tryCatch(parallel::detectCores(logical = FALSE), error = function(e) NA_integer_)
    base_cores <- if (!is.na(det_log) && det_log >= 1L) {
      as.integer(det_log)
    } else if (!is.na(det_phys) && det_phys >= 1L) {
      as.integer(det_phys)
    } else {
      1L
    }
    slurm_c <- suppressWarnings(as.integer(trimws(Sys.getenv("SLURM_CPUS_PER_TASK", unset = ""))))
    if (!is.na(slurm_c) && slurm_c >= 1L) {
      base_cores <- min(base_cores, slurm_c)
    }
    env_w <- if (!is.na(max_w_cap)) min(max_w_cap, base_cores) else base_cores
  } else {
    env_w <- if (!is.na(max_w_cap)) min(max_w_cap, as.integer(env_w)) else as.integer(env_w)
  }
  if (identical(.Platform$OS.type, "windows") && env_w > 1L) {
    max_ram_gb <- suppressWarnings(as.numeric(trimws(Sys.getenv("PLANTMATICS_MAX_MEMORY_GB", unset = ""))))
    if (!is.na(max_ram_gb) && is.finite(max_ram_gb) && max_ram_gb > 0) {
      psock_cap <- max(1L, as.integer(floor(max_ram_gb / 1.5)))
      env_w <- min(env_w, psock_cap)
    }
  }
  if (!is.null(n_tasks) && length(n_tasks) == 1L && is.finite(n_tasks)) {
    env_w <- min(env_w, max(1L, as.integer(n_tasks)))
  }
  max(1L, as.integer(env_w))
}


if (!exists(".plantmatics_psock_pool_env", envir = .GlobalEnv, inherits = FALSE)) {
  .plantmatics_psock_pool_env <- new.env(parent = emptyenv())
  .plantmatics_psock_pool_env$cl <- NULL
  .plantmatics_psock_pool_env$size <- 0L
  .plantmatics_psock_pool_env$loaded_pkgs <- character(0)
  reg.finalizer(.plantmatics_psock_pool_env, function(e) {
    if (!is.null(e$cl)) {
      tryCatch(parallel::stopCluster(e$cl), error = function(err) NULL)
      e$cl <- NULL
      e$size <- 0L
      e$loaded_pkgs <- character(0)
    }
  }, onexit = TRUE)
}

close_plantmatics_psock_pool <- function() {
  if (exists(".plantmatics_psock_pool_env", envir = .GlobalEnv, inherits = FALSE)) {
    pe <- get(".plantmatics_psock_pool_env", envir = .GlobalEnv, inherits = FALSE)
    if (is.environment(pe) && !is.null(pe$cl)) {
      tryCatch(parallel::stopCluster(pe$cl), error = function(e) NULL)
      pe$cl <- NULL
      pe$size <- 0L
      pe$loaded_pkgs <- character(0)
    }
  }
  invisible(NULL)
}

.is_psock_serializable_obj <- function(obj) {
  if (typeof(obj) == "externalptr") {
    return(FALSE)
  }
  !inherits(obj, c("DBIConnection", "SQLiteConnection", "SpatRaster", "SpatVector", "externalptr", "connection"))
}

.collect_psock_globals_r <- function(fun_obj, visited = character(0), depth = 0L) {
  if (!is.function(fun_obj) || depth > 2L || !requireNamespace("codetools", quietly = TRUE)) {
    return(list())
  }
  g_names <- tryCatch(codetools::findGlobals(fun_obj, merge = TRUE), error = function(e) character(0))
  g_names <- setdiff(g_names, c(visited, ".plantmatics_psock_pool_env"))
  out <- list()
  for (nm in g_names) {
    if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) {
      val <- get(nm, envir = .GlobalEnv, inherits = FALSE)
      if (.is_psock_serializable_obj(val)) {
        out[[nm]] <- val
        if (is.function(val)) {
          sub_out <- .collect_psock_globals_r(val, visited = c(visited, nm, names(out)), depth = depth + 1L)
          for (snm in names(sub_out)) {
            if (is.null(out[[snm]])) out[[snm]] <- sub_out[[snm]]
          }
        }
      }
    }
  }
  out
}

.get_or_init_psock_cluster <- function(n_workers) {
  pe <- get(".plantmatics_psock_pool_env", envir = .GlobalEnv, inherits = FALSE)
  if (!is.null(pe$cl) && identical(as.integer(pe$size), as.integer(n_workers))) {
    alive <- tryCatch(length(parallel::clusterCall(pe$cl, function() 1L)) == n_workers, error = function(e) FALSE)
    if (isTRUE(alive)) {
      return(pe$cl)
    }
  }
  close_plantmatics_psock_pool()
  cl <- parallel::makePSOCKcluster(as.integer(n_workers))
  wd_now <- getwd()
  parallel::clusterCall(cl, function(wd_target) {
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1",
      RCPP_PARALLEL_NUM_THREADS = "1",
      PLANTMATICS_IN_FORK_WORKER = "1"
    )
    tryCatch(setwd(wd_target), error = function(e) NULL)
    if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
    TRUE
  }, wd_now)
  pe$cl <- cl
  pe$size <- as.integer(n_workers)
  cl
}

.run_plantmatics_psock_lapply <- function(X, FUN, eff_cores, mc.preschedule = TRUE) {
  cl <- tryCatch(.get_or_init_psock_cluster(eff_cores), error = function(e) NULL)
  if (is.null(cl)) {
    return(lapply(X, FUN))
  }
  pe <- get(".plantmatics_psock_pool_env", envir = .GlobalEnv, inherits = FALSE)
  pkgs <- setdiff(rev(.packages()), "base")
  prev_pkgs <- if (is.character(pe$loaded_pkgs)) pe$loaded_pkgs else character(0)
  new_pkgs <- setdiff(pkgs, prev_pkgs)
  g_bundle <- .collect_psock_globals_r(FUN)
  wd_now <- getwd()
  parent_rng_kind <- RNGkind()
  parallel::clusterCall(cl, function(pkg_vec, globals_list, wd_target, rng_vec) {
    if (!identical(getwd(), wd_target)) tryCatch(setwd(wd_target), error = function(e) NULL)
    tryCatch(do.call(RNGkind, as.list(rng_vec)), error = function(e) NULL)
    for (pk in pkg_vec) {
      suppressPackageStartupMessages(tryCatch(library(pk, character.only = TRUE), error = function(e) NULL))
    }
    if (length(globals_list) > 0L) {
      list2env(globals_list, envir = .GlobalEnv)
    }
    TRUE
  }, new_pkgs, g_bundle, wd_now, parent_rng_kind)
  if (length(new_pkgs) > 0L) {
    pe$loaded_pkgs <- unique(c(prev_pkgs, new_pkgs))
  }
  safe_fn <- function(item) try(FUN(item), silent = TRUE)
  res <- tryCatch(
    if (isTRUE(mc.preschedule)) parallel::parLapply(cl, X, safe_fn) else parallel::parLapplyLB(cl, X, safe_fn),
    error = function(e) NULL
  )
  if (is.null(res)) {
    return(lapply(X, FUN))
  }
  bad_idx <- which(vapply(res, function(el) inherits(el, "try-error"), logical(1)))
  if (length(bad_idx) > 0L) {
    res[bad_idx] <- lapply(X[bad_idx], FUN)
  }
  res
}

plantmatics_par_lapply <- function(X, FUN, mc.cores = 1L, mc.preschedule = TRUE) {
  if (identical(Sys.getenv("PLANTMATICS_IN_FORK_WORKER", unset = ""), "1")) {
    return(lapply(X, FUN))
  }
  req_backend <- tolower(trimws(Sys.getenv("PLANTMATICS_R_PARALLEL_BACKEND", unset = "")))
  n_x <- length(X)
  eff_cores <- max(1L, min(as.integer(mc.cores), max(1L, n_x)))
  if (eff_cores <= 1L || n_x <= 1L || identical(req_backend, "serial") || !requireNamespace("parallel", quietly = TRUE)) {
    return(lapply(X, FUN))
  }
  if (identical(req_backend, "psock") || !identical(.Platform$OS.type, "unix")) {
    return(.run_plantmatics_psock_lapply(X, FUN, eff_cores = eff_cores, mc.preschedule = mc.preschedule))
  }
  guard_vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS", "PLANTMATICS_IN_FORK_WORKER")
  prev_vals <- Sys.getenv(guard_vars, unset = NA_character_)
  restore_env <- function() {
    for (vn in guard_vars) {
      pv <- prev_vals[[vn]]
      if (is.na(pv)) {
        Sys.unsetenv(vn)
      } else {
        do.call(Sys.setenv, stats::setNames(list(pv), vn))
      }
    }
  }
  on.exit(restore_env(), add = TRUE)
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    RCPP_PARALLEL_NUM_THREADS = "1",
    PLANTMATICS_IN_FORK_WORKER = "1"
  )
  res <- parallel::mclapply(X, FUN, mc.cores = eff_cores, mc.preschedule = mc.preschedule)
  restore_env()
  bad_idx <- which(vapply(res, function(el) inherits(el, "try-error"), logical(1)))
  if (length(bad_idx) > 0L) {
    res[bad_idx] <- lapply(X[bad_idx], FUN)
  }
  res
}


.get_sqlite_user_version_r <- function(conn) {
  if (is.null(conn)) {
    return(0L)
  }
  uv <- tryCatch(DBI::dbGetQuery(conn, "PRAGMA user_version;"), error = function(e) NULL)
  if (is.null(uv) || nrow(uv) == 0L || ncol(uv) == 0L) {
    return(0L)
  }
  val <- suppressWarnings(as.integer(uv[[1]][1]))
  if (is.na(val)) 0L else val
}

.apply_packera_sqlite_pragmas_r <- function(conn, read_only = FALSE) {
  if (is.null(conn)) {
    return(invisible(NULL))
  }
  max_ram_gb <- suppressWarnings(as.numeric(trimws(Sys.getenv("PLANTMATICS_MAX_MEMORY_GB", unset = ""))))
  cache_kib <- if (!is.na(max_ram_gb) && is.finite(max_ram_gb) && max_ram_gb <= 10.0) {
    32768L
  } else if (!is.na(max_ram_gb) && is.finite(max_ram_gb) && max_ram_gb <= 24.0) {
    65536L
  } else if (!is.na(max_ram_gb) && is.finite(max_ram_gb) && max_ram_gb <= 48.0) {
    131072L
  } else {
    262144L
  }
  mmap_bytes <- if (cache_kib <= 32768L) {
    268435456
  } else if (cache_kib <= 65536L) {
    536870912
  } else if (cache_kib <= 131072L) {
    1073741824
  } else {
    2147483648
  }
  tryCatch(
    {
      DBI::dbExecute(conn, "PRAGMA busy_timeout = 30000;")
      DBI::dbExecute(conn, "PRAGMA foreign_keys = ON;")
      DBI::dbExecute(conn, sprintf("PRAGMA cache_size = -%d;", cache_kib))
      DBI::dbExecute(conn, "PRAGMA temp_store = MEMORY;")
      tryCatch(DBI::dbExecute(conn, sprintf("PRAGMA mmap_size = %.0f;", mmap_bytes)), error = function(e) NULL)
      if (!isTRUE(read_only)) {
        DBI::dbExecute(conn, "PRAGMA journal_mode = WAL;")
        DBI::dbExecute(conn, "PRAGMA synchronous = NORMAL;")
        tryCatch(DBI::dbExecute(conn, "PRAGMA wal_autocheckpoint = 4000;"), error = function(e) NULL)
      }
    },
    error = function(e) NULL
  )
  invisible(NULL)
}

PLANTMATICS_DB_LOGICAL_COLS <- c(
  "is_primary_duplicate", "is_calibrated_mm", "is_bent_stem",
  "is_dissected", "lm3_gates_pass", "is_crop_clipped", "bilateral_lobe_symmetry", "efa_qc_pass", "mask_is_upright", "is_verified_anthesis",
  "is_rock_outcrop", "is_azonal_lithology", "high_coord_uncertainty_flag",
  "is_training_eligible_coord", "is_clim_eligible_coord", "is_edaphic_eligible_coord", "azonal_lithology_presence_buffer",
  "is_promoted_bronze", "is_passive",
  "is_contour_outlier", "morphometric_outlier_flag", "misidentification_flag",
  "substrate_specialist_flag", "multimodal_conflict_flag",
  "is_completed_voucher", "is_type_specimen", "has_empirical_type_anchor",
  "is_typical_morphotype", "matches_type_lithology",
  "is_confident_label_noise", "cryptic_cluster_cohesion_pass",
  "cryptic_non_clinal_pass", "hybrid_zone_cohesion_pass",
  "geno_quality_pass", "is_putative_novel_or_hybrid_query", "is_geno_admixed", "cytonuclear_discordant",
  "is_multi_cytotype_taxon", "cytotype_reproductive_barrier_pass",
  "is_nwi_wetland", "is_hybrid_taxon", "is_native", "is_exotic", "is_historical_or_extirpated",
  "is_centroid_or_inst_coord", "is_open_or_hybrid_concept", "is_abaxial_pressed_leaf", "env_mcd_outlier_flag",
  "ect_qc_pass", "exsiccatae_taxonomic_conflict", "has_dysploid_series", "has_odd_polyploid_or_apomixis",
  "integrative_congruence", "is_aneuploid_or_odd_ploid", "is_approximate", "is_marginal_range_extension",
  "is_sensitive_locality", "is_state_only", "portal_metadata_lag_flag", "rare_taxon_lr_alert", "tier0_abstention_flag"
)

PLANTMATICS_DB_HARMONIC_COLS <- as.vector(vapply(1:24, function(i) paste0(c("A", "B", "C", "D"), i), character(4)))
PLANTMATICS_DB_SYM_HARMONIC_COLS <- as.vector(vapply(1:24, function(i) paste0(c("A", "D"), i), character(2)))
PLANTMATICS_DB_PC_COLS <- paste0("PC", 1:15)
PLANTMATICS_DB_WC_BIO_COLS <- c(
  "bio1_temp_mean", "bio2_mean_diurnal_range", "bio3_isothermality", "bio4_temp_seasonality",
  "bio5_max_temp_warmest_month", "bio6_min_temp_coldest_month", "bio7_temp_annual_range",
  "bio8_mean_temp_wettest_qtr", "bio9_mean_temp_driest_qtr", "bio10_mean_temp_warmest_qtr",
  "bio11_mean_temp_coldest_qtr", "bio12_precip_annual", "bio13_precip_wettest_month",
  "bio14_precip_driest_month", "bio15_precip_seasonality", "bio16_precip_wettest_qtr",
  "bio17_precip_driest_qtr", "bio18_precip_warmest_qtr", "bio19_precip_coldest_qtr"
)

.normalize_semicolon_col_r <- function(v) {
  if (is.null(v)) {
    return(NULL)
  }
  if (is.list(v)) {
    return(vapply(v, function(el) {
      if (is.null(el) || length(el) == 0L) {
        return(NA_character_)
      }
      toks <- trimws(as.character(unlist(el)))
      toks <- toks[!is.na(toks) & nzchar(toks)]
      if (length(toks) == 0L) NA_character_ else paste(toks, collapse = ";")
    }, character(1)))
  }
  as.character(v)
}
