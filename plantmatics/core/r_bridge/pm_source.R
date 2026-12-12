if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: pm_source.R
# Centralized CWD-safe R module path resolver backed by `r_module_manifest.txt`.
# Ensures every R stage, Warm-R worker, and unit test resolves nested modules
# identically across Linux, macOS, and Windows. Pure POSIX ERE compliant.
# ==============================================================================

if (!exists(".pm_source_cache_env", envir = .GlobalEnv, inherits = FALSE)) {
  .pm_source_cache_env <- new.env(parent = emptyenv())
  .pm_source_cache_env$root <- ""
  .pm_source_cache_env$manifest_mtime <- -1.0
  .pm_source_cache_env$by_base <- character(0)
  .pm_source_cache_env$by_rel <- character(0)
}

pm_project_root <- function(self_dirs = NULL) {
  env_root <- trimws(Sys.getenv("PLANTMATICS_ROOT", unset = ""))
  if (nzchar(env_root) && dir.exists(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = FALSE))
  }
  ofiles <- unlist(lapply(sys.frames(), function(fr) fr$ofile))
  cmd_f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  seeds <- unique(c(
    as.character(self_dirs),
    if (length(ofiles) > 0L) dirname(as.character(ofiles)) else character(0),
    if (length(cmd_f) > 0L) dirname(cmd_f) else character(0),
    getwd()
  ))
  seeds <- seeds[!is.na(seeds) & nzchar(seeds)]
  for (sd in seeds) {
    cur <- normalizePath(sd, winslash = "/", mustWork = FALSE)
    for (hop in 0:5) {
      if (file.exists(file.path(cur, "pyproject.toml")) ||
          file.exists(file.path(cur, "main.py")) ||
          file.exists(file.path(cur, "config", "config.yaml"))) {
        return(cur)
      }
      nxt <- dirname(cur)
      if (identical(nxt, cur)) break
      cur <- nxt
    }
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

.pm_load_manifest <- function(root_dir) {
  ce <- get(".pm_source_cache_env", envir = .GlobalEnv, inherits = FALSE)
  cands <- c(
    file.path(root_dir, "plantmatics", "core", "r_bridge", "r_module_manifest.txt"),
    file.path(root_dir, "plantmatics", "core", "r_bridge", "r_module_manifest.txt")
  )
  mf <- cands[file.exists(cands)][1L]
  if (is.na(mf) || !nzchar(mf)) return(invisible(NULL))
  mt <- as.numeric(file.info(mf)$mtime)
  if (identical(ce$root, root_dir) && identical(ce$manifest_mtime, mt) && length(ce$by_base) > 0L) {
    return(invisible(NULL))
  }
  lns <- readLines(mf, warn = FALSE, encoding = "UTF-8")
  lns <- lns[nzchar(trimws(lns)) & !grepl("^#", lns)]
  by_b <- character(0)
  by_r <- character(0)
  for (ln in lns) {
    pts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
    if (length(pts) >= 2L && nzchar(pts[1L]) && nzchar(pts[2L])) {
      by_b[pts[1L]] <- pts[2L]
      by_r[pts[2L]] <- pts[2L]
    }
  }
  ce$root <- root_dir
  ce$manifest_mtime <- mt
  ce$by_base <- by_b
  ce$by_rel <- by_r
  invisible(NULL)
}

pm_resolve_r_path <- function(key_or_rel, self_dirs = NULL) {
  rel_clean <- sub("^\\./", "", gsub("\\\\", "/", trimws(as.character(key_or_rel[1L]))))
  if (!nzchar(rel_clean)) return("")
  if (file.exists(rel_clean)) return(rel_clean)
  root_dir <- pm_project_root(self_dirs = self_dirs)
  direct <- file.path(root_dir, rel_clean)
  if (file.exists(direct)) return(direct)
  .pm_load_manifest(root_dir)
  ce <- get(".pm_source_cache_env", envir = .GlobalEnv, inherits = FALSE)
  bn <- basename(rel_clean)
  if (bn %in% names(ce$by_base)) {
    mapped <- file.path(root_dir, ce$by_base[[bn]])
    if (file.exists(mapped)) return(mapped)
  }
  for (sd in unique(c(as.character(self_dirs), getwd()))) {
    if (!is.na(sd) && nzchar(sd)) {
      sib <- file.path(sd, bn)
      if (file.exists(sib)) return(sib)
    }
  }
  ""
}

pm_source <- function(key_or_rel, guard_syms = character(0), self_dirs = NULL, local_env = .GlobalEnv, optional = FALSE) {
  if (length(guard_syms) > 0L && all(vapply(guard_syms, function(s) {
    exists(s, envir = local_env, inherits = TRUE)
  }, logical(1)))) {
    return(invisible(TRUE))
  }
  hit <- pm_resolve_r_path(key_or_rel, self_dirs = self_dirs)
  if (nzchar(hit)) {
    source(hit, local = local_env)
    return(invisible(TRUE))
  }
  if (!isTRUE(optional)) {
    warning(sprintf("pm_source(): unable to locate '%s'.", as.character(key_or_rel[1L])))
  }
  invisible(FALSE)
}
