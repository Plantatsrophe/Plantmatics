if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/core/db_r_env_parallel.R
# Schema constants, env/fork-safe parallel helpers, SQLite pragmas, and column registries.
# ==============================================================================

PLANTMATICS_SCHEMA_USER_VERSION <- 20261127L
PACKERA_SCHEMA_USER_VERSION <- PLANTMATICS_SCHEMA_USER_VERSION

env_plantmatics_or_packera <- function(p_key, k_key = NULL, unset = "") {
  if (is.null(k_key) || !nzchar(k_key)) {
    k_key <- sub("^PLANTMATICS_", "PACKERA_", p_key)
  }
  v <- Sys.getenv(p_key, unset = "")
  if (nzchar(trimws(v))) {
    return(v)
  }
  v2 <- Sys.getenv(k_key, unset = "")
  if (nzchar(trimws(v2))) {
    return(v2)
  }
  unset
}

resolve_packera_workers <- function(max_workers = 64L, n_tasks = NULL) {
  if (identical(Sys.getenv("PLANTMATICS_IN_FORK_WORKER", unset = ""), "1")) {
    return(1L)
  }
  if (!identical(.Platform$OS.type, "unix") || !requireNamespace("parallel", quietly = TRUE)) {
    return(1L)
  }
  env_w <- suppressWarnings(as.integer(trimws(env_plantmatics_or_packera("PLANTMATICS_MAX_WORKERS", "PACKERA_MAX_WORKERS"))))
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
    env_w <- if (!is.na(max_w_cap)) min(max_w_cap, base_cores) else base_cores
  } else {
    env_w <- if (!is.na(max_w_cap)) min(max_w_cap, as.integer(env_w)) else as.integer(env_w)
  }
  if (!is.null(n_tasks) && length(n_tasks) == 1L && is.finite(n_tasks)) {
    env_w <- min(env_w, max(1L, as.integer(n_tasks)))
  }
  max(1L, as.integer(env_w))
}

packera_mclapply <- function(X, FUN, mc.cores = 1L, mc.preschedule = TRUE) {
  if (identical(Sys.getenv("PLANTMATICS_IN_FORK_WORKER", unset = ""), "1")) {
    return(lapply(X, FUN))
  }
  n_x <- length(X)
  eff_cores <- max(1L, min(as.integer(mc.cores), max(1L, n_x)))
  if (eff_cores <= 1L || n_x <= 1L || !identical(.Platform$OS.type, "unix") || !requireNamespace("parallel", quietly = TRUE)) {
    return(lapply(X, FUN))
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
  tryCatch(
    {
      DBI::dbExecute(conn, "PRAGMA busy_timeout = 30000;")
      DBI::dbExecute(conn, "PRAGMA foreign_keys = ON;")
      DBI::dbExecute(conn, "PRAGMA cache_size = -262144;")
      DBI::dbExecute(conn, "PRAGMA temp_store = MEMORY;")
      tryCatch(DBI::dbExecute(conn, "PRAGMA mmap_size = 2147483648;"), error = function(e) NULL)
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

PACKERA_DB_LOGICAL_COLS <- c(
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

PACKERA_DB_HARMONIC_COLS <- as.vector(vapply(
  1:24,
  function(i) paste0(c("A", "B", "C", "D"), i),
  character(4)
))
PACKERA_DB_SYM_HARMONIC_COLS <- as.vector(vapply(
  1:24,
  function(i) paste0(c("A", "D"), i),
  character(2)
))
PACKERA_DB_PC_COLS <- paste0("PC", 1:15)
PACKERA_DB_WC_BIO_COLS <- c(
  "bio1_temp_mean",
  "bio2_mean_diurnal_range",
  "bio3_isothermality",
  "bio4_temp_seasonality",
  "bio5_max_temp_warmest_month",
  "bio6_min_temp_coldest_month",
  "bio7_temp_annual_range",
  "bio8_mean_temp_wettest_qtr",
  "bio9_mean_temp_driest_qtr",
  "bio10_mean_temp_warmest_qtr",
  "bio11_mean_temp_coldest_qtr",
  "bio12_precip_annual",
  "bio13_precip_wettest_month",
  "bio14_precip_driest_month",
  "bio15_precip_seasonality",
  "bio16_precip_wettest_qtr",
  "bio17_precip_driest_qtr",
  "bio18_precip_warmest_qtr",
  "bio19_precip_coldest_qtr"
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
