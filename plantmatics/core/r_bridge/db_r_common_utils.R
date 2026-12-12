# ==============================================================================
# Module: plantmatics/core/r_bridge/db_r_common_utils.R
# Project: Plantmatics / Packera Species Delimitation & Morphometrics Pipeline
# Affiliation: University of North Carolina at Chapel Hill Herbarium (NCU)
#
# Description:
#   Shared base-R DRY utilities auto-sourced first by `plantmatics/core/r_bridge/db_utils.R`:
#   boolean vector coercion, vectorized/pairwise Haversine geodesics, atomic CSV
#   serialization, skip-figures env probing, RNG seed restoration, idempotent
#   CWD-safe sourcing, and regularized Cohen's kappa calculation. All regexes use
#   pure POSIX Extended Regular Expressions.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

coerce_bool_vec_r <- function(x, accept_y = FALSE, n = NULL) {
  nn <- if (!is.null(n)) as.integer(n[1L]) else length(x)
  if (is.null(x) || length(x) == 0L) {
    return(rep(FALSE, max(0L, nn)))
  }
  out <- if (is.logical(x)) {
    !is.na(x) & x
  } else if (is.numeric(x) || is.integer(x)) {
    !is.na(x) & is.finite(x) & (x != 0)
  } else {
    toks <- if (isTRUE(accept_y)) c("true", "1", "t", "yes", "y") else c("true", "1", "t", "yes")
    tolower(trimws(as.character(x))) %in% toks
  }
  if (!is.null(n) && length(out) != nn) {
    if (length(out) == 1L) rep(out, nn) else rep(FALSE, nn)
  } else {
    out
  }
}

packera_haversine_km <- function(
    lat1, lon1, lat2 = NULL, lon2 = NULL, pairwise = FALSE, earth_radius_km = 6371.0088
) {
  rad <- pi / 180.0
  r_km <- as.numeric(earth_radius_km[1L])
  if (isTRUE(pairwise)) {
    if (is.null(lat2) || is.null(lon2)) {
      lat2 <- lat1
      lon2 <- lon1
    }
    n1 <- length(lat1)
    n2 <- length(lat2)
    if (n1 == 0L || n2 == 0L) {
      return(matrix(numeric(0), nrow = n1, ncol = n2))
    }
    p1 <- as.numeric(lat1) * rad
    l1 <- as.numeric(lon1) * rad
    p2 <- as.numeric(lat2) * rad
    l2 <- as.numeric(lon2) * rad
    dlat <- outer(p1, p2, "-")
    dlon <- outer(l1, l2, "-")
    a_m <- sin(dlat * 0.5)^2 + outer(cos(p1), cos(p2), "*") * (sin(dlon * 0.5)^2)
    d_v <- 2.0 * r_km * asin(pmin(1.0, sqrt(pmax(0.0, as.vector(a_m)))))
    return(matrix(d_v, nrow = n1, ncol = n2))
  }
  if (is.null(lat2) || is.null(lon2)) {
    stop("packera_haversine_km(): provide lat2 and lon2 when pairwise = FALSE.")
  }
  p1 <- as.numeric(lat1) * rad
  l1 <- as.numeric(lon1) * rad
  p2 <- as.numeric(lat2) * rad
  l2 <- as.numeric(lon2) * rad
  dlat <- p2 - p1
  dlon <- l2 - l1
  a_v <- sin(dlat * 0.5)^2 + cos(p1) * cos(p2) * (sin(dlon * 0.5)^2)
  2.0 * r_km * asin(pmin(1.0, sqrt(pmax(0.0, a_v))))
}

write_packera_csv_atomic <- function(df, path, use_dt = TRUE, na = "", row.names = FALSE) {
  target_dir <- dirname(path)
  if (!dir.exists(target_dir)) {
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  }
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  if (isTRUE(use_dt) && requireNamespace("data.table", quietly = TRUE)) {
    data.table::fwrite(df, file = tmp, na = na, quote = "auto", logical01 = FALSE)
  } else {
    utils::write.csv(df, file = tmp, row.names = row.names, na = na)
  }
  ok <- suppressWarnings(file.rename(tmp, path))
  if (!isTRUE(ok) && file.exists(tmp)) {
    file.copy(tmp, path, overwrite = TRUE)
    unlink(tmp)
  }
  invisible(path)
}

is_packera_skip_figures <- function() {
  identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = "")), "1")
}

with_preserved_rng_seed_r <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had_seed && !is.null(old_seed)) {
      tryCatch(assign(".Random.seed", old_seed, envir = .GlobalEnv), error = function(e) NULL)
    } else if (!had_seed && exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      tryCatch(rm(".Random.seed", envir = .GlobalEnv), error = function(e) NULL)
    }
  }, add = TRUE)
  if (!is.null(seed) && length(seed) >= 1L && !is.na(seed[1L])) {
    set.seed(as.integer(seed[1L]))
  }
  force(expr)
}

plantmatics_source_once <- function(
    rel_from_root, guard_syms = character(0), self_dirs = NULL,
    local_env = .GlobalEnv, optional = FALSE
) {
  if (exists("pm_source", mode = "function")) {
    return(pm_source(rel_from_root, guard_syms = guard_syms, self_dirs = self_dirs, local_env = local_env, optional = optional))
  }
  if (length(guard_syms) > 0L && all(vapply(guard_syms, function(s) {
    exists(s, envir = local_env, inherits = TRUE)
  }, logical(1)))) {
    return(invisible(TRUE))
  }
  rel_clean <- sub("^\\./", "", as.character(rel_from_root[1L]))
  ofiles <- unlist(lapply(sys.frames(), function(fr) fr$ofile))
  cmd_f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  seed_dirs <- unique(c(
    as.character(self_dirs),
    if (length(ofiles) > 0L) dirname(as.character(ofiles)) else character(0),
    if (length(cmd_f) > 0L) dirname(cmd_f) else character(0),
    getwd()
  ))
  seed_dirs <- seed_dirs[!is.na(seed_dirs) & nzchar(seed_dirs)]
  root_cands <- unique(unlist(lapply(seed_dirs, function(d) {
    c(d, normalizePath(file.path(d, ".."), winslash = "/", mustWork = FALSE),
      normalizePath(file.path(d, "../.."), winslash = "/", mustWork = FALSE),
      normalizePath(file.path(d, "../../.."), winslash = "/", mustWork = FALSE),
      normalizePath(file.path(d, "../../../.."), winslash = "/", mustWork = FALSE))
  })))
  cands <- unique(c(
    rel_clean,
    file.path(root_cands, rel_clean),
    file.path(seed_dirs, basename(rel_clean))
  ))
  hit <- cands[file.exists(cands)][1L]
  if (!is.na(hit) && nzchar(hit)) {
    source(hit, local = local_env)
    return(invisible(TRUE))
  }
  if (!isTRUE(optional)) {
    warning(sprintf("plantmatics_source_once(): unable to locate '%s'.", rel_clean))
  }
  invisible(FALSE)
}

compute_cohens_kappa_core <- function(
    y_true, y_pred, min_n = 4L, drop_unknown = FALSE,
    clamp = c(0.05, 0.99), default_val = NA_real_, digits = NULL
) {
  yt <- trimws(as.character(y_true))
  yp <- trimws(as.character(y_pred))
  ok <- !is.na(yt) & nzchar(yt) & !is.na(yp) & nzchar(yp)
  if (isTRUE(drop_unknown)) {
    ok <- ok & yt != "Unknown" & yp != "Unknown"
  }
  if (sum(ok) < as.integer(min_n)) {
    return(default_val)
  }
  yt <- yt[ok]
  yp <- yp[ok]
  lvls <- sort(unique(c(yt, yp)))
  if (length(lvls) < 2L) {
    return(default_val)
  }
  cm <- table(factor(yt, levels = lvls), factor(yp, levels = lvls))
  n_tot <- sum(cm)
  if (n_tot <= 0L) {
    return(default_val)
  }
  po <- sum(diag(cm)) / n_tot
  pe <- sum(rowSums(cm) * colSums(cm)) / (n_tot * n_tot)
  raw_k <- if (pe >= 1.0 - 1e-12) default_val else (po - pe) / (1.0 - pe)
  if (!is.finite(raw_k)) {
    return(default_val)
  }
  out <- if (length(clamp) == 2L && all(is.finite(clamp))) {
    max(clamp[1L], min(clamp[2L], raw_k))
  } else {
    raw_k
  }
  if (!is.null(digits) && is.finite(digits)) round(out, as.integer(digits)) else out
}

resolve_bio_binary_r <- function(name, aliases = character(0)) {
  cands <- unique(c(as.character(name), as.character(aliases)))
  cands <- cands[!is.na(cands) & nzchar(trimws(cands))]
  if (length(cands) == 0L) return("")
  env_d <- trimws(Sys.getenv("PLANTMATICS_BIO_BIN_DIR", unset = ""))
  bio_dirs <- unique(c(
    if (nzchar(env_d)) path.expand(env_d) else character(0),
    path.expand("~/.local/share/plantmatics_bio/bin")
  ))
  for (cn in cands) {
    for (bd in bio_dirs) {
      fp <- file.path(bd, cn)
      if (file.exists(fp) && file.access(fp, mode = 1L) == 0L) return(fp)
    }
    wh <- unname(Sys.which(cn))
    if (nzchar(wh)) return(wh)
  }
  ""
}

resolve_target_genus_r <- function(default = "Packera") {
  g <- trimws(Sys.getenv("PLANTMATICS_TARGET_GENUS", unset = ""))
  if (nzchar(g)) return(g)
  cfg_p <- trimws(Sys.getenv("PLANTMATICS_CONFIG_PATH", unset = "config/config.yaml"))
  if (nzchar(cfg_p) && file.exists(cfg_p)) {
    ln <- grep("^[[:space:]]*target_genus[[:space:]]*:", readLines(cfg_p, warn = FALSE), value = TRUE)
    if (length(ln) > 0L) {
      v <- trimws(gsub("[\"']", "", sub("#.*$", "", sub("^[^:]*:", "", ln[1L]))))
      if (nzchar(v)) return(v)
    }
  }
  default
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L || (length(a) == 1L && is.atomic(a) && is.na(a))) b else a
clean_nonempty_chr_r <- function(x) { if (is.null(x)) return(character(0)); s <- trimws(as.character(x)); s[is.na(s) | toupper(s) %in% c("", "NA", "NAN", "NONE", "NULL")] <- ""; s }
.resolve_self_dir <- function(default_rel, probe_file) {
  cand_d <- unique(c(rev(dirname(as.character(unlist(lapply(sys.frames(), function(fr) fr$ofile))))), dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), default_rel))
  for (d in cand_d[!is.na(cand_d) & nzchar(cand_d)]) if (file.exists(file.path(d, probe_file))) return(d)
  default_rel
}
