if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/shared/taxon_palette_r.R
# Fixed colorblind-safe (Okabe-Ito + Paul Tol) species color and hollow-shape
# registry loader backed by `plantmatics/figures/shared/taxon_palette_registry.json`.
# Bit-exact parity with `plantmatics/figures/shared/taxon_palette_py.py`. Pure POSIX ERE.
# ==============================================================================

.TAXON_PALETTE_REG_ENV <- new.env(parent = emptyenv())

.resolve_taxon_registry_json_r <- function() {
  cands <- c(
    "plantmatics/figures/shared/taxon_palette_registry.json",
    file.path(getwd(), "plantmatics", "figures", "shared", "taxon_palette_registry.json")
  )
  if (exists(".fig_self_dir", inherits = TRUE)) {
    cands <- c(file.path(get(".fig_self_dir", inherits = TRUE), "taxon_palette_registry.json"), cands)
  }
  for (p in unique(cands)) {
    if (!is.na(p) && nzchar(p) && file.exists(p)) return(p)
  }
  ""
}

.load_taxon_palette_registry_r <- function() {
  if (exists("reg", envir = .TAXON_PALETTE_REG_ENV, inherits = FALSE)) {
    return(get("reg", envir = .TAXON_PALETTE_REG_ENV, inherits = FALSE))
  }
  reg_p <- .resolve_taxon_registry_json_r()
  reg <- NULL
  if (nzchar(reg_p) && requireNamespace("jsonlite", quietly = TRUE)) {
    reg <- tryCatch(jsonlite::fromJSON(reg_p, simplifyVector = FALSE), error = function(e) NULL)
  }
  if (is.null(reg)) {
    reg <- list(
      fallback_cvd_colors = as.list(c(
        "#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9",
        "#332288", "#882255", "#117733", "#44AA99", "#88CCEE", "#AA4499",
        "#999933", "#661100", "#364B9A", "#EE3377", "#525252", "#DDCC77",
        "#6699CC", "#B75B2B"
      )),
      hollow_shapes = list(list(r = 1L), list(r = 2L), list(r = 5L), list(r = 0L), list(r = 6L)),
      aliases = list(),
      taxa = list()
    )
  }
  assign("reg", reg, envir = .TAXON_PALETTE_REG_ENV)
  reg
}

.normalize_taxon_key_r <- function(raw_name, reg) {
  s <- gsub("[[:space:]]+", " ", trimws(as.character(raw_name)[1L]))
  if (is.na(s) || !nzchar(s)) return("Unassigned_Packera")
  s <- sub("^([A-Z][a-z]+) [\u00d7x] ([a-z][a-z-]+)", "\\1 \u00d7\\2", s)
  if (!is.null(reg$aliases) && s %in% names(reg$aliases)) {
    return(as.character(reg$aliases[[s]])[1L])
  }
  s
}

.portable_taxon_hash_r <- function(key_lower) {
  bytes <- as.numeric(charToRaw(enc2utf8(as.character(key_lower)[1L])))
  h <- 0.0
  for (b in bytes) {
    h <- (h * 31.0 + b) %% 2147483647.0
  }
  as.integer(h)
}

get_fixed_taxon_style_r <- function(taxon_name) {
  reg <- .load_taxon_palette_registry_r()
  key <- .normalize_taxon_key_r(taxon_name, reg)
  if (!is.null(reg$taxa) && key %in% names(reg$taxa)) {
    ent <- reg$taxa[[key]]
    return(list(color = as.character(ent$color)[1L], shape = as.integer(ent$r_shape)[1L]))
  }
  cols <- unlist(reg$fallback_cvd_colors, use.names = FALSE)
  shps <- vapply(reg$hollow_shapes, function(x) as.integer(x$r)[1L], integer(1))
  h <- .portable_taxon_hash_r(tolower(key))
  n_c <- length(cols); n_s <- length(shps)
  c_idx <- (h %% n_c) + 1L
  s_idx <- ((h %/% n_c) %% n_s) + 1L
  list(color = as.character(cols[c_idx]), shape = as.integer(shps[s_idx]))
}

get_fixed_taxon_palette_r <- function(groups_vec) {
  lvls <- unique(as.character(stats::na.omit(groups_vec)))
  lvls <- lvls[nzchar(trimws(lvls))]
  if (length(lvls) == 0L) return(character(0))
  cols <- vapply(lvls, function(g) get_fixed_taxon_style_r(g)$color, character(1), USE.NAMES = FALSE)
  stats::setNames(cols, lvls)
}

get_fixed_taxon_shapes_r <- function(groups_vec) {
  lvls <- unique(as.character(stats::na.omit(groups_vec)))
  lvls <- lvls[nzchar(trimws(lvls))]
  if (length(lvls) == 0L) return(integer(0))
  shps <- vapply(lvls, function(g) get_fixed_taxon_style_r(g)$shape, integer(1), USE.NAMES = FALSE)
  stats::setNames(shps, lvls)
}

.PLANTMATICS_CVD_GROUP_8 <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#332288", "#882255")
.PLANTMATICS_CVD_SHAPES_5 <- c(1L, 2L, 5L, 0L, 6L)

get_cvd_group_palette_r <- function(groups_vec, preserve_order = FALSE) {
  lvls <- unique(as.character(stats::na.omit(groups_vec)))
  lvls <- lvls[nzchar(trimws(lvls))]
  if (!isTRUE(preserve_order)) lvls <- sort(lvls)
  if (length(lvls) == 0L) return(character(0))
  is_sp <- any(grepl("^Packera[[:space:]]", lvls))
  if (is_sp) return(get_fixed_taxon_palette_r(lvls))
  n_c <- length(.PLANTMATICS_CVD_GROUP_8)
  stats::setNames(.PLANTMATICS_CVD_GROUP_8[((seq_along(lvls) - 1L) %% n_c) + 1L], lvls)
}

get_cvd_group_shapes_r <- function(groups_vec, preserve_order = FALSE) {
  lvls <- unique(as.character(stats::na.omit(groups_vec)))
  lvls <- lvls[nzchar(trimws(lvls))]
  if (!isTRUE(preserve_order)) lvls <- sort(lvls)
  if (length(lvls) == 0L) return(integer(0))
  is_sp <- any(grepl("^Packera[[:space:]]", lvls))
  if (is_sp) return(get_fixed_taxon_shapes_r(lvls))
  n_s <- length(.PLANTMATICS_CVD_SHAPES_5)
  stats::setNames(.PLANTMATICS_CVD_SHAPES_5[((seq_along(lvls) - 1L) %% n_s) + 1L], lvls)
}
