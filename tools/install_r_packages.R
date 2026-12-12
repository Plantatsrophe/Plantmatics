#!/usr/bin/env Rscript
# ==============================================================================
# Script: install_r_packages.R
# Project: Plantmatics (UNC-Chapel Hill Herbarium, NCU)
# Description:
#   Reproducible installer and version verifier for the R (>= 4.3) statistical,
#   morphometric, spatial, phylogenomic, and publication figure stack used across
#   Steps 03 through 07. Validated on R 4.5.2; pure POSIX ERE compliant.
#
# Usage:
#   Rscript install_r_packages.R                  # Install missing CRAN + GitHub pkgs
#   Rscript install_r_packages.R --check-only     # Audit installed vs. tested versions
#   Rscript install_r_packages.R --required-only  # Install core required packages only
#   Rscript install_r_packages.R --with-bioc      # Also install optional Bioconductor LEA
# ==============================================================================

PLANTMATICS_TESTED_R_VERSION <- "4.5.2"

REQUIRED_CRAN_PKGS <- c(
  "remotes", "mclust", "terra", "sf", "DBI", "RSQLite",
  "jsonlite", "tidyverse", "optparse", "patchwork", "MASS"
)

OPTIONAL_CRAN_PKGS <- c(
  "RRPP", "vegan", "cluster", "ranger", "FactoMineR", "glmnet",
  "ape", "phangorn", "igraph", "clustvarsel", "geodata", "soilDB",
  "adespatial", "blockCV", "spatialRF", "data.table", "matrixStats", "yaml",
  "updog", "polyRAD", "vcfR", "ggrepel", "ragg", "digest", "RSpectra",
  "fastmatch", "geometry", "maps", "png", "httr", "randomForest", "FNN"
)

REQUIRED_GITHUB_PKGS <- c(Momocs = "MomX/Momocs")
OPTIONAL_GITHUB_PKGS <- c(triangulaR = "omys-omics/triangulaR")
OPTIONAL_BIOC_PKGS <- c("LEA")

# Tested package versions validated on R 4.5.2 (2026-12-10 monograph benchmark)
PLANTMATICS_TESTED_R_VERSIONS <- c(
  Momocs = "1.5.0", mclust = "6.1.3", terra = "1.8-93", sf = "1.0-24",
  DBI = "1.3.0", RSQLite = "2.4.6", jsonlite = "2.0.0", tidyverse = "2.0.0",
  optparse = "1.8.2", patchwork = "1.3.2", MASS = "7.3-65", remotes = "2.5.0",
  RRPP = "2.2.0", vegan = "2.7-6", cluster = "2.1.8.2", ranger = "0.18.0",
  FactoMineR = "2.13", glmnet = "4.1-10", ape = "5.8-1", phangorn = "2.12.1",
  igraph = "2.1.4", clustvarsel = "2.3.5", geodata = "0.6-9", soilDB = "2.9.2",
  adespatial = "0.3-30", blockCV = "4.0-1", spatialRF = "1.1.5",
  data.table = "1.18.6.1", matrixStats = "1.5.0", yaml = "2.3.12",
  updog = "2.1.7", polyRAD = "2.0.1", vcfR = "1.16.0", triangulaR = "0.0.1",
  ggrepel = "0.9.7", ragg = "1.5.2", digest = "0.6.39", RSpectra = "0.16-2",
  fastmatch = "1.1-8", geometry = "0.5.2", maps = "3.4.3", png = "0.1-8",
  httr = "1.4.8", randomForest = "4.7-1.2", FNN = "1.1.4.1"
)

.resolve_install_ncpus <- function() {
  raw <- trimws(Sys.getenv("PLANTMATICS_MAX_WORKERS", unset = Sys.getenv("PLANTMATICS_MAX_WORKERS", unset = "")))
  w <- suppressWarnings(as.integer(raw))
  if (is.finite(w) && w >= 1L) return(min(w, 16L))
  nc <- suppressWarnings(parallel::detectCores(logical = TRUE))
  if (is.finite(nc) && nc >= 1L) min(as.integer(nc), 8L) else 2L
}

.parse_cli_flags <- function(args) {
  out <- list(
    check_only = any(args == "--check-only"),
    required_only = any(args == "--required-only"),
    with_bioc = any(args == "--with-bioc"),
    repos = "https://cloud.r-project.org",
    ncpus = .resolve_install_ncpus()
  )
  for (i in seq_along(args)) {
    if (args[i] == "--repos" && i < length(args)) out$repos <- args[i + 1L]
    if (args[i] == "--ncpus" && i < length(args)) {
      nv <- suppressWarnings(as.integer(args[i + 1L]))
      if (is.finite(nv) && nv >= 1L) out$ncpus <- nv
    }
  }
  out
}

.print_manifest_status <- function(all_pkgs) {
  ip <- utils::installed.packages()
  cat(sprintf("Active R version: %s (tested reference: %s)\n", as.character(getRversion()), PLANTMATICS_TESTED_R_VERSION))
  missing_req <- character(0)
  missing_opt <- character(0)
  req_set <- c(REQUIRED_CRAN_PKGS, names(REQUIRED_GITHUB_PKGS))
  for (pkg in all_pkgs) {
    tested <- if (pkg %in% names(PLANTMATICS_TESTED_R_VERSIONS)) PLANTMATICS_TESTED_R_VERSIONS[[pkg]] else "optional"
    if (pkg %in% rownames(ip)) {
      cat(sprintf("  [OK]   %-16s installed=%-10s tested=%s\n", pkg, ip[pkg, "Version"], tested))
    } else {
      tag <- if (pkg %in% req_set) "[MISS]" else "[OPT] "
      cat(sprintf("  %s %-16s installed=MISSING    tested=%s\n", tag, pkg, tested))
      if (pkg %in% req_set) missing_req <- c(missing_req, pkg) else missing_opt <- c(missing_opt, pkg)
    }
  }
  list(missing_req = missing_req, missing_opt = missing_opt)
}

main <- function() {
  opts <- .parse_cli_flags(commandArgs(trailingOnly = TRUE))
  cran_targets <- if (isTRUE(opts$required_only)) REQUIRED_CRAN_PKGS else c(REQUIRED_CRAN_PKGS, OPTIONAL_CRAN_PKGS)
  gh_targets <- if (isTRUE(opts$required_only)) REQUIRED_GITHUB_PKGS else c(REQUIRED_GITHUB_PKGS, OPTIONAL_GITHUB_PKGS)
  all_pkgs <- unique(c(cran_targets, names(gh_targets), if (isTRUE(opts$with_bioc)) OPTIONAL_BIOC_PKGS else character(0)))

  if (isTRUE(opts$check_only)) {
    st <- .print_manifest_status(all_pkgs)
    if (length(st$missing_req) > 0L) {
      cat(sprintf("Missing required R package(s): %s\n", paste(st$missing_req, collapse = ", ")))
      quit(status = 1L)
    }
    quit(status = 0L)
  }

  need_cran <- cran_targets[!vapply(cran_targets, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(need_cran) > 0L) {
    cat(sprintf("Installing %d CRAN package(s) using %d CPU(s)...\n", length(need_cran), opts$ncpus))
    utils::install.packages(need_cran, repos = opts$repos, Ncpus = opts$ncpus)
  }

  for (pkg in names(gh_targets)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat(sprintf("Installing GitHub package %s (%s)...\n", pkg, gh_targets[[pkg]]))
      remotes::install_github(gh_targets[[pkg]], upgrade = "never")
    }
  }

  if (isTRUE(opts$with_bioc)) {
    need_bioc <- OPTIONAL_BIOC_PKGS[!vapply(OPTIONAL_BIOC_PKGS, requireNamespace, logical(1L), quietly = TRUE)]
    if (length(need_bioc) > 0L) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        utils::install.packages("BiocManager", repos = opts$repos, Ncpus = opts$ncpus)
      }
      BiocManager::install(need_bioc, ask = FALSE, update = FALSE)
    }
  }

  st <- .print_manifest_status(all_pkgs)
  if (length(st$missing_req) > 0L) {
    stop(sprintf("Installation incomplete; missing required R package(s): %s", paste(st$missing_req, collapse = ", ")))
  }
  cat("Plantmatics R environment verification passed.\n")
}

if (sys.nframe() == 0L) main()
