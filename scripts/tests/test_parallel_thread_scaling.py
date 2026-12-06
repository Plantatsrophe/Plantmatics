#!/usr/bin/env python3
"""Unit and warm-R parity suite for multi-stage thread scaling (--threads / PLANTMATICS_MAX_WORKERS)."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.tests._r_session import run_warm_r_cmd

SKIP_R_REASON = "Skipping warm-R thread-scaling parity tests under fast audit or missing Rscript."
SKIP_R_COND = (
    os.environ.get("PLANTMATICS_FAST_AUDIT") == "1"
    or os.environ.get("PACKERA_FAST_AUDIT") == "1"
    or shutil.which("Rscript") is None
)


_WARM_R_PARITY_SCRIPT = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
tmp_root <- args[2L]
Sys.setenv(PLANTMATICS_SKIP_FIGURES = "1", PACKERA_SKIP_FIGURES = "1")

for (f in c(
  "scripts/core/db_utils.R",
  "scripts/morphometrics/fourier_parallel_utils.R",
  "scripts/morphometrics/step03_config_scale_utils.R",
  "scripts/morphometrics/step03_ect_traits_utils.R",
  "scripts/morphometrics/dissected_leaf_utils.R",
  "scripts/morphometrics/authority_weighting_utils.R",
  "scripts/morphometrics/gmm_icl_bootstrap_utils.R",
  "scripts/analysis/step05_circular_hopkins_models.R",
  "scripts/analysis/step05_config_geo_utils.R",
  "scripts/analysis/05_multimodal_spatial_rf.R",
  "scripts/analysis/step05_sdm_maxent.R",
  "scripts/analysis/step06_model_selection.R"
)) {
  source(f)
}

res <- list()

# 1. Worker cap lift to 58 and nested fork guard inside packera_mclapply
Sys.setenv(PLANTMATICS_MAX_WORKERS = "58", PACKERA_MAX_WORKERS = "58")
Sys.unsetenv("PLANTMATICS_IN_FORK_WORKER")
w58 <- resolve_packera_workers(64L)
in_fork_vals <- unlist(packera_mclapply(1:4, function(i) resolve_packera_workers(64L), mc.cores = 2L))
w58_after <- resolve_packera_workers(64L)
res$workers <- list(w58 = w58, in_fork_vals = as.integer(in_fork_vals), w58_after = w58_after)

# 2. Circular phenology permutation + pairwise summary bit parity (1 vs 8 workers)
set.seed(11L)
act_tx <- c("Packera aurea", "Packera dubia", "Packera anonyma")
th_vec <- c(stats::rnorm(12L, 1.8, 0.18), stats::rnorm(12L, 2.7, 0.18), stats::rnorm(12L, 2.2, 0.18))
grp_vec <- rep(act_tx, each = 12L)
df_ph <- data.frame(
  catalogNumber = sprintf("PH_%02d", seq_along(th_vec)),
  species_standardized = grp_vec,
  is_active = TRUE,
  hopkins_adjusted_doy = round(th_vec * 365.25 / (2.0 * pi), 3),
  delta_doy = round((th_vec - mean(th_vec)) * 365.25 / (2.0 * pi), 3),
  authority_weight = 2.0,
  spatial_balance_weight = 1.0,
  stringsAsFactors = FALSE
)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
c1 <- run_circular_multigroup_phase_test(th_vec, grp_vec, B = 199L, seed = 42L)
s1 <- summarize_weighted_circular_phenology(df_ph, act_tx, c1, B = 199L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "8", PACKERA_MAX_WORKERS = "8")
c8 <- run_circular_multigroup_phase_test(th_vec, grp_vec, B = 199L, seed = 42L)
s8 <- summarize_weighted_circular_phenology(df_ph, act_tx, c8, B = 199L, seed = 42L)
res$circ <- list(
  wf_diff = abs(c1$watson_f - c8$watson_f),
  pp_diff = abs(c1$perm_p - c8$perm_p),
  sum_identical = identical(s1, s8)
)

# 3. Step 03 EFA parallel & Step 04 ICL + bootstrap LRT parity (1 vs 4 workers)
t_grid <- seq(0, 2 * pi, length.out = 65L)[-65L]
coo_list <- lapply(seq_len(28L), function(idx) {
  rx <- if (idx <= 14L) 20 + (idx %% 3L) else 12 + (idx %% 3L)
  ry <- if (idx <= 14L) 10 else 22
  cbind(x = -rx * sin(t_grid), y = ry * cos(t_grid))
})
names(coo_list) <- sprintf("LEAF_%02d", seq_len(28L))
fac_df <- data.frame(shape_id = names(coo_list), is_calibrated_mm = TRUE, stringsAsFactors = FALSE)
cal_stub <- function(obj, nb_h = 8L) 8L
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
ef1 <- run_parallel_momocs_efa(coo_list, fac_df, nb_h = 8L, calibrate_fn = cal_stub)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
ef4 <- run_parallel_momocs_efa(coo_list, fac_df, nb_h = 8L, calibrate_fn = cal_stub)
res$efa_max_diff <- max(abs(ef1$harm_mat - ef4$harm_mat))

set.seed(42L)
X_gmm <- rbind(matrix(rnorm(30L * 3L, -2.0, 0.7), ncol = 3L), matrix(rnorm(30L * 3L, 2.0, 0.7), ncol = 3L))
bt <- data.frame(K = 1:3, BIC = c(-500, -450, -470))
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
icl1 <- compute_gmm_icl_profile(X_gmm, bt, seed = 42L)
lrt1 <- run_gmm_pair_bootstrap_lrt(X_gmm, g_null = 1L, g_alt = 2L, B = 29L, seed = 42L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
icl4 <- compute_gmm_icl_profile(X_gmm, bt, seed = 42L)
lrt4 <- run_gmm_pair_bootstrap_lrt(X_gmm, g_null = 1L, g_alt = 2L, B = 29L, seed = 42L)
res$gmm <- list(icl_diff = max(abs(icl1$ICL - icl4$ICL)), lrt_diff = abs(lrt1$lrt_stat - lrt4$lrt_stat), p_diff = abs(lrt1$p_value - lrt4$p_value))

# 4. Step 05 SDM CV + terra raster projection safety across fork (1 vs 4 workers)
if (requireNamespace("terra", quietly = TRUE)) {
  set.seed(77L)
  n_s <- 36L
  df_sdm <- data.frame(
    species_standardized = rep(c("Packera aurea", "Packera dubia"), each = n_s / 2L),
    longitude = c(runif(n_s / 2L, -83, -78), runif(n_s / 2L, -81, -76)),
    latitude = c(runif(n_s / 2L, 35, 39), runif(n_s / 2L, 33, 37)),
    bio1_mean_temp = c(rnorm(n_s / 2L, 12, 1), rnorm(n_s / 2L, 16, 1)),
    bio12_annual_precip = c(rnorm(n_s / 2L, 1200, 50), rnorm(n_s / 2L, 1400, 50)),
    authority_weight = 2.0,
    sdm_prior_weight_01 = 1.0,
    coord_uncertainty_m = 50.0,
    determiner_tier = "Tier_1_Gold",
    stringsAsFactors = FALSE
  )
  r1 <- terra::rast(nrows = 12L, ncols = 12L, xmin = -84, xmax = -75, ymin = 32, ymax = 40, vals = seq(10, 18, length.out = 144L))
  r2 <- terra::rast(nrows = 12L, ncols = 12L, xmin = -84, xmax = -75, ymin = 32, ymax = 40, vals = seq(1100, 1500, length.out = 144L))
  r_stk <- c(r1, r2); names(r_stk) <- c("bio1_mean_temp", "bio12_annual_precip")
  .build_regional_sdm_raster_stack <<- function(...) r_stk
  .ensure_step05_fig_modules <<- function() invisible(NULL)
  render_step05c_sdm_suitability_png <<- function(...) invisible(NULL)
  kv <- c("bio1_mean_temp", "bio12_annual_precip")
  srf_stub <- list(collinearity_screening = list(kept_vars = kv), importance = data.frame(Predictor = kv, MeanDecreaseAccuracy = c(0.5, 0.4)), spatial_autocorr_range_km = 55.0)
  Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
  m1 <- fit_and_project_maxent_sdm_maps(df_sdm, srf_res = srf_stub, env_dir = tmp_root, out_dir = file.path(tmp_root, "sdm1"), kept_vars = kv, focal_taxon = "Packera aurea", demo = FALSE)
  Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
  m4 <- fit_and_project_maxent_sdm_maps(df_sdm, srf_res = srf_stub, env_dir = tmp_root, out_dir = file.path(tmp_root, "sdm4"), kept_vars = kv, focal_taxon = "Packera aurea", demo = FALSE)
  v1 <- as.numeric(terra::values(m1$focal$rast_ens))
  v4 <- as.numeric(terra::values(m4$focal$rast_ens))
  res$sdm <- list(
    n_rows = nrow(m1$performance),
    auc_diff = max(abs(m1$performance$AUC_Block_Ensemble - m4$performance$AUC_Block_Ensemble)),
    rast_fin = all(is.finite(v1)) && all(is.finite(v4)),
    rast_max_diff = max(abs(v1 - v4))
  )
}

# 5. Step 05 PCA-env ecospat parity, 1-vs-4 worker bit-parity & speed
set.seed(77L); nw <- 60L
sp_w <- rep(c("Packera aurea", "Packera dubia", "Packera anonyma", "Packera obovata"), each = 15L)
df_w <- data.frame(
  catalogNumber = sprintf("WN_%03d", seq_len(nw)), species_standardized = sp_w, analysis_group = sp_w,
  determiner_tier = "Tier_1_Gold", coordinateUncertaintyInMeters = 100.0,
  latitude = rep(c(35.5, 34.8, 36.2, 37.0), each = 15L) + rnorm(nw, 0, 0.4),
  longitude = rep(c(-82.5, -79.2, -80.4, -78.1), each = 15L) + rnorm(nw, 0, 0.4),
  bio1_temp_mean = rnorm(nw, 14.0, 1.5), bio12_precip_annual = rnorm(nw, 1250, 90),
  fine_soil_ph = rnorm(nw, 5.8, 0.5), fine_soil_cec = rnorm(nw, 11.0, 2.0), topo_slope_deg = rnorm(nw, 9.0, 3.0),
  stringsAsFactors = FALSE
)
ev_w <- c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_soil_cec", "topo_slope_deg")
prep_p <- .prepare_partition_scores_glob(as.matrix(df_w[, ev_w]), coords_occ = as.matrix(df_w[, c("longitude", "latitude")]))
i1 <- which(df_w$species_standardized == "Packera aurea"); i2 <- which(df_w$species_standardized == "Packera dubia")
gf <- .run_fast_pca_env_pair_overlap(.build_fast_pca_env_taxon_grid(prep_p, i1, 100L), .build_fast_pca_env_taxon_grid(prep_p, i2, 100L), 0L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1"); set.seed(77L)
w1 <- run_warren_niche_identity_tests(df_w, ev_w, n_perm = 100L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4"); set.seed(77L)
t0 <- proc.time()[3L]; w4 <- run_warren_niche_identity_tests(df_w, ev_w, n_perm = 100L); dt_w <- as.numeric(proc.time()[3L] - t0)
loaded_adehabitat_by_step05 <- isNamespaceLoaded("adehabitatMA")
sc_all <- if (!is.null(prep_p$scores_M_all)) prep_p$scores_M_all else prep_p$scores_glob
suppressPackageStartupMessages(suppressMessages({
  ze1 <- ecospat::ecospat.grid.clim.dyn(sc_all, .resolve_lineage_accessible_glob1(prep_p, i1), prep_p$scores_glob[i1, ], R = 100)
  ze2 <- ecospat::ecospat.grid.clim.dyn(sc_all, .resolve_lineage_accessible_glob1(prep_p, i2), prep_p$scores_glob[i2, ], R = 100)
  ov_e <- ecospat::ecospat.niche.overlap(ze1, ze2, cor = TRUE)
}))
res$warren <- list(
  eco_d_diff = abs(gf$D_emp - as.numeric(ov_e$D)), eco_i_diff = abs(gf$I_emp - as.numeric(ov_e$I)),
  sum_identical = identical(w1$summary, w4$summary), perm_max_diff = max(abs(w1$permutations$D_null - w4$permutations$D_null)),
  elapsed_s = dt_w, loaded_adehabitat_by_step05 = loaded_adehabitat_by_step05
)

# 6. Step 03 ontogeny BLUP, Step 04 grid-hash deme + shrinkage CDA CV, and Step 06 pml bootstrap parity
set.seed(101L)
n_ot <- 108L
cat_ot <- sprintf("OT_%03d", seq_len(n_ot))
lf_df <- data.frame(
  catalogNumber = rep(cat_ot, each = 2L), plant_individual_id = 0L,
  leaf_zone = rep(c("basal", "cauline"), times = n_ot), leaf_zone_confidence = rep(c(0.90, 0.75), times = n_ot),
  solidity = stats::runif(2L * n_ot, 0.65, 0.95), aspect_ratio = stats::runif(2L * n_ot, 1.3, 2.8),
  dissection_index = stats::runif(2L * n_ot, 1.1, 1.8), A1 = stats::rnorm(2L * n_ot, -0.4, 0.05), D1 = stats::rnorm(2L * n_ot, 0.2, 0.04),
  efa_qc_pass = TRUE, is_contour_outlier = FALSE, determiner_tier = "Tier_1_Gold", stringsAsFactors = FALSE
)
sp_ot <- data.frame(
  catalogNumber = cat_ot, plant_individual_id = 0L, morph_tier_source = "Basal_Rosette",
  solidity = 0.8, aspect_ratio = 2.0, dissection_index = 1.3, A1 = -0.4, D1 = 0.2, stringsAsFactors = FALSE
)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
ont1 <- fit_apply_step03_ontogenetic_reaction_norms(lf_df, sp_ot, c("A1", "D1"))
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
ont4 <- fit_apply_step03_ontogenetic_reaction_norms(lf_df, sp_ot, c("A1", "D1"))

coords_cv <- data.frame(
  catalogNumber = sprintf("CV_%03d", seq_len(48L)), exsiccatae_key = "",
  decimalLatitude = rep(seq(34.0, 36.2, length.out = 12L), each = 4L) + rep(c(0.0, 0.01, 0.20, 0.21), 12L),
  decimalLongitude = rep(seq(-82.0, -78.5, length.out = 12L), each = 4L), stringsAsFactors = FALSE
)
dm_f <- build_taxon_blind_gathering_deme_folds(coords_cv, n_obs = 48L, deme_radius_km = 10.0)
X_cv <- cbind(PC1 = c(rnorm(24L, -1.5, 0.5), rnorm(24L, 1.5, 0.5)), PC2 = rnorm(48L, 0.0, 0.6), solidity_std = rnorm(48L))
y_cv <- factor(rep(c("Packera aurea", "Packera dubia"), each = 24L))
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1")
cv1 <- compute_weighted_shrinkage_cda_loocv(X_cv, y_cv, rep(1.0, 48L), coords_df = coords_cv, X_cand = X_cv)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4")
cv4 <- compute_weighted_shrinkage_cda_loocv(X_cv, y_cv, rep(1.0, 48L), coords_df = coords_cv, X_cand = X_cv)

boot_diff <- 0.0
if (requireNamespace("ape", quietly = TRUE) && requireNamespace("phangorn", quietly = TRUE)) {
  s0 <- rep(c("a", "c", "g", "t"), 30L)
  s1 <- s0; s1[c(1L, 9L, 17L, 25L, 33L, 41L)] <- "t"
  s2 <- s1; s2[c(5L, 13L)] <- "g"
  s3 <- s0; s3[c(2L, 10L, 18L, 26L, 34L, 42L)] <- "g"
  s4 <- s3; s4[c(6L, 14L)] <- "a"
  dna_b <- ape::as.DNAbin(rbind(T1 = s1, T2 = s2, T3 = s3, T4 = s4, T5 = s0))
  tr_b <- ape::nj(ape::dist.dna(dna_b, model = "raw"))
  Sys.setenv(PLANTMATICS_MAX_WORKERS = "1", PACKERA_MAX_WORKERS = "1"); set.seed(99L)
  b1 <- .fit_dna_model_and_boot(dna_b, tr_b)
  Sys.setenv(PLANTMATICS_MAX_WORKERS = "4", PACKERA_MAX_WORKERS = "4"); set.seed(99L)
  b4 <- .fit_dna_model_and_boot(dna_b, tr_b)
  boot_diff <- abs(as.numeric(b1$boot) - as.numeric(b4$boot))
}
res$morph_geno <- list(
  ont_identical = identical(ont1, ont4),
  n_demes = length(unique(dm_f)),
  cv_diff = abs(cv1 - cv4),
  boot_diff = boot_diff
)

jsonlite::write_json(res, out_json, auto_unbox = TRUE, digits = 12)
"""


class TestParallelThreadScaling(unittest.TestCase):
    """Verify --threads / PLANTMATICS_MAX_WORKERS scales safely across stages with deterministic results."""

    @classmethod
    def setUpClass(cls) -> None:
        cls._r_res: dict = {}
        if SKIP_R_COND:
            return
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="par_scale_")
        tmp_p = Path(cls._tmp_dir.name)
        r_path, out_json = tmp_p / "run_par_parity.R", tmp_p / "res.json"
        r_path.write_text(_WARM_R_PARITY_SCRIPT, encoding="utf-8")
        proc = run_warm_r_cmd(
            ["Rscript", str(r_path), str(out_json), str(tmp_p)],
            stage_key="step05", cwd=PROJECT_ROOT, skip_figures=True,
        )
        if proc.returncode != 0 or not out_json.exists():
            raise RuntimeError(f"Batched R thread-scaling test failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
        cls._r_stderr = proc.stderr
        cls._r_res = json.loads(out_json.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(cls, "_tmp_dir"):
            cls._tmp_dir.cleanup()

    def test_python_resolve_max_workers_and_fork_guard(self) -> None:
        from scripts.core.config import resolve_max_workers
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "58", "PACKERA_MAX_WORKERS": "58"}, clear=False):
            os.environ.pop("PLANTMATICS_IN_FORK_WORKER", None)
            self.assertEqual(resolve_max_workers(), 58)
            self.assertEqual(resolve_max_workers(cap=32), 32)
            with mock.patch.dict(os.environ, {"PLANTMATICS_IN_FORK_WORKER": "1"}, clear=False):
                self.assertEqual(resolve_max_workers(), 1)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "", "PACKERA_MAX_WORKERS": "44"}, clear=False):
            os.environ.pop("PLANTMATICS_IN_FORK_WORKER", None)
            self.assertEqual(resolve_max_workers(), 44)

    def test_eastern_na_monograph_species_jobs_parallel_dispatch(self) -> None:
        from scripts.pipeline.resolve_eastern_na_packera import build_parser, main as monograph_main
        args = build_parser().parse_args(["--dry-run", "-j", "58", "--species-jobs", "2"])
        self.assertEqual((args.threads, args.species_jobs), (58, 2))
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve(); (ws / "run_pipeline.sh").write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
            db_p = ws / "data" / "plantmatics.sqlite"
            calls = []
            def _rec_run(cmd, *a, **kw):
                calls.append((list(cmd), kw.get("env")))
                return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="000000\n", stderr="")
            with mock.patch("scripts.pipeline.resolve_eastern_na_packera.discover_qualifying_eastern_species", return_value=[("Packera aurea", 20), ("Packera dubia", 20)]), \
                 mock.patch("subprocess.run", side_effect=_rec_run):
                rc = monograph_main(["--skip-harvest", "--skip-discovery", "-j", "58", "--species-jobs", "2", "--db", str(db_p)], workspace_root=ws)
            self.assertEqual(rc, 0)
            sp_calls = [c for c in calls if any("Packera_aurea" in x or "Packera_dubia" in x for x in c[0])]
            self.assertEqual(len(sp_calls), 10)
            for cmd, env_d in sp_calls:
                self.assertIsNotNone(env_d)
                self.assertEqual(env_d.get("PLANTMATICS_NO_LATEST_SYMLINK"), "1")
                if "--threads" in cmd:
                    self.assertEqual(cmd[cmd.index("--threads") + 1], "29")

    def test_coalescent_models_and_svdquartets_bit_exact_across_workers(self) -> None:
        from scripts.analysis.step06_coalescent_alignment_utils import compute_svdquartets_support
        from scripts.analysis.step06_coalescent_models import compute_model_corrected_divergence_blocks
        rng = np.random.default_rng(7)
        a1 = rng.integers(0, 4, size=(6, 160), dtype=np.int32)
        a2 = a1.copy()
        blks = [(i * 10, (i + 1) * 10) for i in range(16)]
        sids = [f"S{i}" for i in range(6)]
        taxa = ["TaxA", "TaxA", "TaxB", "TaxC", "TaxD", "TaxE"]
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "1", "PACKERA_MAX_WORKERS": "1"}):
            r1 = compute_model_corrected_divergence_blocks(a1, a2, blks)
            q1 = compute_svdquartets_support(a1, a2, taxa, sids, n_boot=25, seed=42)
        with mock.patch.dict(os.environ, {"PLANTMATICS_MAX_WORKERS": "8", "PACKERA_MAX_WORKERS": "8"}):
            r8 = compute_model_corrected_divergence_blocks(a1, a2, blks)
            q8 = compute_svdquartets_support(a1, a2, taxa, sids, n_boot=25, seed=42)
        for arr1, arr8 in zip(r1, r8):
            np.testing.assert_array_equal(arr1, arr8)
        self.assertTrue(q1.equals(q8))

    @unittest.skipIf(SKIP_R_COND, SKIP_R_REASON)
    def test_r_worker_cap_fork_guard_and_stage_parity(self) -> None:
        wk = self._r_res["workers"]
        self.assertEqual((int(wk["w58"]), int(wk["w58_after"])), (58, 58))
        self.assertEqual(wk["in_fork_vals"], [1, 1, 1, 1])
        cr = self._r_res["circ"]
        self.assertLessEqual(float(cr["wf_diff"]), 1e-12)
        self.assertLessEqual(float(cr["pp_diff"]), 1e-12)
        self.assertTrue(bool(cr["sum_identical"]))
        self.assertLessEqual(float(self._r_res["efa_max_diff"]), 1e-12)
        gm = self._r_res["gmm"]
        self.assertLessEqual(float(gm["icl_diff"]), 1e-12)
        self.assertLessEqual(float(gm["lrt_diff"]), 1e-12)
        self.assertLessEqual(float(gm["p_diff"]), 1e-12)
        if "sdm" in self._r_res:
            sdm = self._r_res["sdm"]
            self.assertEqual(int(sdm["n_rows"]), 2)
            self.assertLessEqual(float(sdm["auc_diff"]), 1e-12)
            self.assertTrue(bool(sdm["rast_fin"]))
            self.assertLessEqual(float(sdm["rast_max_diff"]), 1e-12)
        self.assertNotIn("adehabitatMA", self._r_stderr)
        wn = self._r_res["warren"]
        self.assertFalse(bool(wn["loaded_adehabitat_by_step05"]))
        self.assertLess(float(wn["eco_d_diff"]), 1e-3)
        self.assertLess(float(wn["eco_i_diff"]), 1e-3)
        self.assertTrue(bool(wn["sum_identical"]))
        self.assertEqual(float(wn["perm_max_diff"]), 0.0)
        self.assertLess(float(wn["elapsed_s"]), 5.0)
        self.assertNotIn("pmlPar", self._r_stderr)
        mg = self._r_res["morph_geno"]
        self.assertTrue(bool(mg["ont_identical"]))
        self.assertEqual(int(mg["n_demes"]), 24)
        self.assertLessEqual(float(mg["cv_diff"]), 1e-12)
        self.assertLessEqual(float(mg["boot_diff"]), 1e-12)

    def test_ds801_ckdtree_idw_matches_exact_haversine(self) -> None:
        from scripts.data_prep.download_geochem_wetland_layers import compute_idw_soil_geochem
        from scripts.data_prep.geochem_ds801_utils import compute_idw_soil_geochem_batch
        rng = np.random.default_rng(19)
        sites = [
            {"lat": float(34.0 + rng.uniform(-0.2, 0.2)), "lon": float(-80.0 + rng.uniform(-0.2, 0.2)),
             "ca_pct": float(rng.uniform(0.1, 3.0)), "mg_pct": float(rng.uniform(0.1, 1.5)),
             "ni_ppm": float(rng.uniform(5.0, 90.0)), "cr_ppm": float(rng.uniform(10.0, 120.0)),
             "c_carb_pct": float(rng.uniform(0.0, 2.0))}
            for _ in range(90)
        ]
        pts = {f"P{i}": (34.0 + 0.02 * i, -80.0 - 0.02 * i) for i in range(12)}
        batch_out = compute_idw_soil_geochem_batch(pts, sites)
        for key, (la, lo) in pts.items():
            s_row = compute_idw_soil_geochem(la, lo, list(sites))
            for k in ("soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct"):
                if s_row[k] is None:
                    self.assertIsNone(batch_out[key][k])
                else:
                    self.assertAlmostEqual(float(batch_out[key][k]), float(s_row[k]), places=6)

    def test_regenerate_run_figures_1_vs_n_worker_parity(self) -> None:
        from types import SimpleNamespace
        from scripts.figures.regenerate_run_figures import regenerate_all_figures
        with tempfile.TemporaryDirectory() as td:
            pdir = Path(td) / "runs" / "mock_monograph"
            for slug in ("Packera_aurea", "Packera_dubia", "Packera_obovata"):
                for st in ("02_complex_triage", "03_intraspecific_clean", "06_lineage_diagnosability"):
                    tdir = pdir / slug / st / "data" / "tables"
                    tdir.mkdir(parents=True, exist_ok=True)
                    (tdir / "triage_queue.csv").write_text("catalogNumber\nNCU1\n", encoding="utf-8")
                    if st != "06_lineage_diagnosability":
                        (tdir / "curated_vouchers.csv").write_text("catalogNumber\nNCU1\n", encoding="utf-8")
            calls_1, calls_4 = [], []
            def _mk_runner(sink):
                def _fn(cmd, **kwargs):
                    sink.append(tuple(cmd))
                    return SimpleNamespace(returncode=0, stdout="", stderr="")
                return _fn
            r1 = regenerate_all_figures(parent_dir=pdir, threads=1, stage_jobs=1, workspace_root=Path(td), subprocess_fn=_mk_runner(calls_1))
            r4 = regenerate_all_figures(parent_dir=pdir, threads=4, stage_jobs=3, workspace_root=Path(td), subprocess_fn=_mk_runner(calls_4))
            self.assertEqual(r1["stages"], r4["stages"])
            self.assertEqual(r1["stage06_diag"], r4["stage06_diag"])
            def _norm_j(cmd):
                out, i = [], 0
                while i < len(cmd):
                    if cmd[i] == "-j" and i + 1 < len(cmd):
                        out.extend(["-j", "N"]); i += 2
                    else:
                        out.append(cmd[i]); i += 1
                return tuple(out)
            self.assertEqual([_norm_j(c) for c in calls_1], [_norm_j(c) for c in calls_4])


if __name__ == "__main__":
    unittest.main()
