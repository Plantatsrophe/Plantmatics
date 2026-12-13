#!/usr/bin/env python3
"""Phase 2 Plantmatics cross-clade vascular-plant generalization verification suite."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

import cv2
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config.bauplan_registry import (
    CANONICAL_BAUPLAN_IDS, infer_rhizosphere_depth_profile, list_bauplan_profiles, resolve_bauplan_profile,
)
from plantmatics.core.db.store.db import fetch_tabular_organ_measurements, get_db_connection, upsert_custom_organ_model
from plantmatics.harvest.authority.step01_authority_bootstrap import (
    apply_universal_authority_roster, bootstrap_genus_authority_roster, export_authority_roster_json,
)
from plantmatics.ecology.layers.env_global_cog_stac import (
    build_vsicurl_window_plan, stage_custom_user_env_layers, stream_vsicurl_window_batch,
)
from plantmatics.genomics.download.step06_universal_bait_kits import discover_universal_molecular_cohort, select_recommended_bait_kits
from plantmatics.harvest.authority.taxonomic_backbone_universal import resolve_backbone_source_priority, synthesize_universal_taxonomic_backbone
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db
from plantmatics.vision.sidecars.reproductive_phenophase_sidecar import (
    STATE_FERTILE_SPORULATING, STATE_MATURE_CONE, VOUCHER_ANTHESIS,
    classify_voucher_reproductive_phenophase, score_reproductive_phenophase_batch,
)
from plantmatics.vision.sidecars.step02_micro_organ_pipeline import (
    calibrate_pixels_per_mm_from_caliper, ingest_tabular_bench_measurements_csv, process_micro_organ_batch,
)


def _make_crop(bgr_fill: tuple[int, int, int], spot_bgr: tuple[int, int, int] | None = None) -> np.ndarray:
    rgb = np.full((64, 64, 3), (242, 239, 230), dtype=np.uint8)
    cv2.circle(rgb, (32, 32), 20, (bgr_fill[2], bgr_fill[1], bgr_fill[0]), -1)
    if spot_bgr is not None:
        for cx in (22, 32, 42):
            for cy in (24, 36):
                cv2.circle(rgb, (cx, cy), 4, (spot_bgr[2], spot_bgr[1], spot_bgr[0]), -1)
    return rgb


def _write_perigynium_png(path: Path, body_rx: int, body_ry: int, beak_len: int) -> None:
    img = np.full((240, 240, 3), 245, dtype=np.uint8)
    cv2.ellipse(img, (100, 120), (body_rx, body_ry), 0, 0, 360, (60, 85, 55), -1)
    pts = np.array([
        [100 + body_rx - 8, 110], [100 + body_rx + beak_len, 118],
        [100 + body_rx + beak_len, 122], [100 + body_rx - 8, 130],
    ], dtype=np.int32)
    cv2.fillPoly(img, [pts], (60, 85, 55))
    cv2.imwrite(str(path), img)


class TestPhase2VascularGeneralization(unittest.TestCase):
    """Cross-clade verification across Packera and all five priority validation clades."""

    def test_eight_bauplans_sqlite_seed_and_multi_clade_phenophase_1_vs_n(self) -> None:
        profiles = list_bauplan_profiles()
        self.assertEqual(tuple(p.bauplan_id for p in profiles[:12]), CANONICAL_BAUPLAN_IDS)
        self.assertEqual(resolve_bauplan_profile(target_genus="Packera").bauplan_id, "herb_rosette_cauline")
        self.assertEqual(resolve_bauplan_profile(target_genus="Opuntia").bauplan_id, "succulent_stem_cladode")
        self.assertEqual(resolve_bauplan_profile(target_genus="Potamogeton").bauplan_id, "aquatic_macrophyte")

        quercus = resolve_bauplan_profile(target_genus="Quercus")
        self.assertEqual(quercus.bauplan_id, "woody_simple_branch")
        self.assertTrue(quercus.vision_routing.allow_cut_branch_sheets)
        self.assertEqual(quercus.rhizosphere_depth_profile.depth_max_cm, 200)

        asplenium = resolve_bauplan_profile(target_genus="Asplenium")
        self.assertEqual(asplenium.bauplan_id, "lycophyte_monilophyte_frond")
        self.assertEqual(asplenium.repro_phenophase_modality, "fern_sori_sporangia")

        carex = resolve_bauplan_profile(target_genus="Carex")
        self.assertEqual(carex.bauplan_id, "graminoid_cyperoid_culm")
        self.assertIn("perigynium", carex.micro_organ_targets)

        self.assertTrue(resolve_bauplan_profile(target_genus="Astragalus").vision_routing.treat_leaflet_as_leaf_whole)
        self.assertFalse(resolve_bauplan_profile(target_genus="Pinus").vision_routing.use_closed_efa_primary)

        with tempfile.TemporaryDirectory() as tmp:
            conn = open_cloned_test_db(Path(tmp) / "p2_bauplan.sqlite")
            try:
                self.assertGreaterEqual(int(conn.execute("SELECT COUNT(*) FROM bauplan_profiles;").fetchone()[0]), 8)
                mid = upsert_custom_organ_model(conn, {
                    "model_id": "carex_perigynium_v1", "bauplan_id": "graminoid_cyperoid_culm",
                    "organ_class": "perigynium", "onnx_path": "models/custom/carex_perigynium.onnx",
                    "n_training_annotations": 85, "gate1_icc_pass": True, "gate2_batch_eta2_pass": True,
                    "gate3_perturb_ccc_pass": True, "gate4_gold_control_pass": False,
                })
                self.assertEqual(conn.execute("SELECT audit_verdict FROM custom_organ_models WHERE model_id = ?;", (mid,)).fetchone()[0], "QUARANTINED")
            finally:
                conn.close()

        fern_crop = _make_crop((40, 110, 45), spot_bgr=(30, 55, 115))
        fern_res = classify_voucher_reproductive_phenophase("NCU_ASP_01", [{"crop_rgb": fern_crop}], target_genus="Asplenium")
        self.assertEqual(fern_res["voucher_phenological_state"], STATE_FERTILE_SPORULATING)
        self.assertTrue(fern_res["is_active_reproductive_phenophase"])

        flower_crop = _make_crop((20, 185, 235))
        self.assertEqual(classify_voucher_reproductive_phenophase("NCU_QUE_01", [{"crop_rgb": flower_crop}], target_genus="Quercus")["voucher_phenological_state"], VOUCHER_ANTHESIS)
        self.assertEqual(classify_voucher_reproductive_phenophase("NCU_PIN_01", [{"crop_rgb": _make_crop((38, 52, 74))}], target_genus="Pinus")["voucher_phenological_state"], STATE_MATURE_CONE)

        batch_items = [
            {"catalogNumber": f"V_{i}", "organ_crops": [{"crop_rgb": fern_crop if i % 2 == 0 else flower_crop}],
             "target_genus": "Asplenium" if i % 2 == 0 else "Quercus"}
            for i in range(6)
        ]
        self.assertEqual(
            score_reproductive_phenophase_batch(batch_items, max_workers=1),
            score_reproductive_phenophase_batch(batch_items, max_workers=4),
        )

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_micro_organ_extractor_caliper_and_bench_csv_mfa_parity_r(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            db_p = tdir / "carex_micro.sqlite"
            open_cloned_test_db(db_p).close()
            self.assertAlmostEqual(calibrate_pixels_per_mm_from_caliper((10.0, 20.0), (110.0, 20.0), 2.5), 40.0, places=5)

            items = []
            bench_rows = ["catalogNumber,plant_individual_id," + ",".join(f"anat_t{k}" for k in range(1, 13))]
            rng = np.random.default_rng(42)
            for idx in range(12):
                cat = f"NCU_CAREX_{idx:02d}"
                img_p = tdir / f"{cat}.png"
                is_sp2 = idx >= 6
                _write_perigynium_png(img_p, 42 if is_sp2 else 28, 22 if is_sp2 else 18, 45 if is_sp2 else 15)
                items.append({
                    "catalogNumber": cat, "plant_individual_id": 0, "micro_image_id": "PERIG_01",
                    "organ_class": "perigynium", "bauplan_id": "graminoid_cyperoid_culm",
                    "image_path": str(img_p), "caliper_points": ((0.0, 0.0), (40.0, 0.0), 1.0),
                })
                shift = 2.4 if is_sp2 else 0.0
                bench_rows.append(f"{cat},0," + ",".join(f"{shift + float(rng.normal(0.0, 0.35)):.4f}" for _ in range(12)))

            r1 = process_micro_organ_batch(items, max_workers=1)
            r4 = process_micro_organ_batch(items, db_path=db_p, max_workers=4)
            self.assertEqual(r1, r4)
            self.assertTrue(all(rec["qc_status"] == "PASS" for rec in r4))
            self.assertGreater(r4[10]["extracted_traits_json"]["length_mm"], r4[1]["extracted_traits_json"]["length_mm"])

            bench_csv = tdir / "carex_bench.csv"
            bench_csv.write_text("\n".join(bench_rows) + "\n", encoding="utf-8")
            ing = ingest_tabular_bench_measurements_csv(bench_csv, db_path=db_p, curator_orcid="0000-0002-1825-0097")
            self.assertEqual((ing["n_specimens"], len(ing["trait_names"])), (12, 12))

            conn2 = get_db_connection(db_p)
            try:
                self.assertEqual(len(fetch_tabular_organ_measurements(conn2, mfa_block_name="Bench_Anatomy")), 144)
            finally:
                conn2.close()

            r_code = (
                f'source({json.dumps(str(PROJECT_ROOT / "plantmatics/morphometrics/gmm_cda/step04_bench_micro_mfa_utils.R"))}); '
                'set.seed(42L); '
                'df <- data.frame(catalogNumber = sprintf("NCU_CAREX_%02d", 0:11), plant_individual_id = rep(0L, 12L), '
                'PC1 = c(rnorm(6, -1.5, 0.2), rnorm(6, 1.5, 0.2)), PC2 = rnorm(12, 0, 0.4), PC3 = rnorm(12, 0, 0.3), stringsAsFactors = FALSE); '
                f'mb <- merge_micro_and_bench_blocks_step04_r(df, ref_idx = seq_len(12L), db_path = {json.dumps(str(db_p))}); '
                'stopifnot(nrow(mb$df) == 12L, length(mb$micro_std_cols) >= 4L, length(mb$bench_std_cols) == 12L); '
                'blocks <- list(Outline = c("PC1", "PC2", "PC3"), Micro_Organ = mb$micro_std_cols, Bench_Anatomy = mb$bench_std_cols); '
                'mfa <- compute_escofier_pages_mfa_projection_r(mb$df, blocks, ref_mask = rep(TRUE, 12L), n_pcs = 4L); '
                'stopifnot(all(c("Outline", "Micro_Organ", "Bench_Anatomy") %in% mfa$active_blocks), all(abs(mfa$block_first_eigenvalue - 1.0) < 1e-3)); '
                'cat("MFA_PARITY_OK\\n")'
            )
            res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step05")
            self.assertEqual(res.returncode, 0, res.stdout)
            self.assertIn("MFA_PARITY_OK", res.stdout)

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_global_vsicurl_cog_planner_soil_depths_user_geotiff_and_auto_crs_r(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            euc_plan = build_vsicurl_window_plan([(-35.2, 149.1), (-33.8, 151.2)], target_genus="Eucalyptus", workspace_root=tdir)
            self.assertEqual((euc_plan["rhizosphere_regime"], euc_plan["depth_max_cm"]), ("deep_woody_0_200cm", 200))
            self.assertIn("100-200cm", euc_plan["soilgrids_horizons"])
            self.assertTrue(any(p["pack_id"] == "Australasia-Pack" for p in euc_plan["recommended_regional_packs"]))

            sol_plan = build_vsicurl_window_plan([(-13.5, -71.9), (-0.2, -78.5)], target_genus="Solanum", workspace_root=tdir)
            self.assertTrue(any(p["pack_id"] == "Andean-Neotropics-Pack" for p in sol_plan["recommended_regional_packs"]))
            self.assertEqual(infer_rhizosphere_depth_profile(target_genus="Asplenium").depth_max_cm, 15)

            def _mock_fetch(_uri: str, dest: Path, _bbox: list[float]) -> bool:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(b"MOCK_COG_WINDOW_" * 30)
                return True

            small_plan = build_vsicurl_window_plan(
                [(-35.2, 149.1), (-33.8, 151.2)], target_genus="Asplenium",
                include_climate=False, include_soil=True, include_terrain=True, workspace_root=tdir,
            )
            st_res = stream_vsicurl_window_batch(small_plan, fetch_window_fn=_mock_fetch, max_workers=4)
            self.assertEqual((st_res["n_failed"], st_res["n_ready"]), (0, st_res["n_total"]))

            dummy_tif = tdir / "drone_moisture.tif"
            dummy_tif.write_bytes(b"II*\x00" + b"\x00" * 300)
            stg = stage_custom_user_env_layers([dummy_tif], dest_dir=tdir / "staged_layers")
            self.assertEqual((stg["n_staged"], stg["layers"][0]["predictor_name"]), (1, "custom_drone_moisture"))

            r_code = (
                f'source({json.dumps(str(PROJECT_ROOT / "plantmatics/ecology/edaphic/step05_global_soil_depth_and_crs_utils.R"))}); '
                'h_list <- list("0-5cm" = c(5.0, 6.0), "5-15cm" = c(5.0, 6.0), "15-30cm" = c(6.0, 6.5), '
                '"30-60cm" = c(6.5, 7.0), "60-100cm" = c(7.0, 7.5), "100-200cm" = c(8.0, 8.0)); '
                'v_herb <- integrate_bauplan_soil_horizons_r(h_list, bauplan_id = "herb_rosette_cauline"); '
                'v_woody <- integrate_bauplan_soil_horizons_r(h_list, bauplan_id = "woody_simple_branch"); '
                'stopifnot(abs(v_herb[1L] - 5.0) < 1e-6, v_woody[1L] > 7.0); '
                'c_na <- resolve_global_equal_area_crs_r(c(-82.5, -79.0), c(35.5, 36.2)); '
                'c_au <- resolve_global_equal_area_crs_r(c(148.5, 151.2), c(-35.2, -33.8)); '
                'c_gl <- resolve_global_equal_area_crs_r(c(-75.0, 20.0, 145.0), c(-12.0, -25.0, -32.0)); '
                'stopifnot(identical(c_na$epsg, 5070L), c_au$crs_type == "regional_laea", grepl("[+]proj=laea", c_au$proj4), '
                'c_gl$crs_type == "global_equal_earth", grepl("[+]proj=eqearth", c_gl$proj4)); '
                'if (requireNamespace("terra", quietly = TRUE)) { '
                'r1 <- terra::rast(nrows = 20, ncols = 20, xmin = 145, xmax = 155, ymin = -40, ymax = -30, crs = "EPSG:4326"); '
                'terra::values(r1) <- seq_len(terra::ncell(r1)); r2 <- r1 * 2.0 + 5.0; '
                'r3 <- terra::rast(r1); set.seed(7L); terra::values(r3) <- rnorm(terra::ncell(r3), 10, 3); '
                f'p1 <- file.path({json.dumps(str(tdir))}, "u_grad_a.tif"); p2 <- file.path({json.dumps(str(tdir))}, "u_grad_b.tif"); p3 <- file.path({json.dumps(str(tdir))}, "u_indep.tif"); '
                'terra::writeRaster(r1, p1, overwrite = TRUE); terra::writeRaster(r2, p2, overwrite = TRUE); terra::writeRaster(r3, p3, overwrite = TRUE); '
                'pts_df <- data.frame(decimalLongitude = seq(146, 154, length.out = 16), decimalLatitude = seq(-39, -31, length.out = 16)); '
                'ext <- extract_custom_user_geotiffs_r(pts_df, c(p1, p2, p3), max_abs_r = 0.70, max_vif = 5.0); '
                'stopifnot(length(ext$added_cols) == 3L, "custom_u_grad_b" %in% ext$dropped_cols, "custom_u_indep" %in% ext$kept_cols) }; '
                'cat("GLOBAL_ENV_CRS_OK\\n")'
            )
            res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step05")
            self.assertEqual(res.returncode, 0, res.stdout)
            self.assertIn("GLOBAL_ENV_CRS_OK", res.stdout)

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_austral_unwrapped_and_tropical_bimodal_circular_phenology_r(self) -> None:
        r_code = (
            f'source({json.dumps(str(PROJECT_ROOT / "plantmatics/ecology/niche_and_sdm/step05_circular_hopkins_models.R"))}); '
            'set.seed(101L); n_au <- 30L; lat_au <- seq(-38.0, -28.0, length.out = n_au); '
            'doy_au <- ((350.0 + 3.0 * (abs(lat_au) - 33.0) + rnorm(n_au, 0, 4.0) - 1.0) %% 365.25) + 1.0; '
            'df_au <- data.frame(decimalLatitude = lat_au, decimalLongitude = rep(149.0, n_au), doy = doy_au, stringsAsFactors = FALSE); '
            'stopifnot(classify_phenology_biome_regime_r(df_au) == "south_temperate_austral"); '
            'fit_au <- select_all_biome_circular_phenology_r(df_au, allow_bimodal = FALSE); '
            'stopifnot(isTRUE(fit_au$hemisphere_unwrapped)); '
            'pred_rad <- fit_au$predict_doy_rad(df_au); obs_rad <- doy_to_rad(doy_au); '
            'err_days <- abs(atan2(sin(obs_rad - pred_rad), cos(obs_rad - pred_rad))) * (365.25 / (2.0 * pi)); '
            'stopifnot(median(err_days) < 12.0); '
            'df_tr <- data.frame(decimalLatitude = runif(40L, -14.0, 4.0), decimalLongitude = runif(40L, -78.0, -71.0), '
            'doy = c(rnorm(20L, 75.0, 8.0), rnorm(20L, 255.0, 8.0)), bio15_precip_seasonality = rep(65.0, 40L), stringsAsFactors = FALSE); '
            'stopifnot(classify_phenology_biome_regime_r(df_tr) == "tropical_bimodal_monsoon"); '
            'fit_tr <- select_all_biome_circular_phenology_r(df_tr, allow_bimodal = TRUE); '
            'stopifnot(fit_tr$selected_model == "M6_Bimodal_Tropical_Mixture", isTRUE(fit_tr$bimodal_fit$is_bimodal_supported), '
            'fit_tr$bimodal_fit$peak_separation_days >= 140.0); '
            'cat("ALL_BIOME_PHENO_OK\\n")'
        )
        res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step05")
        self.assertEqual(res.returncode, 0, res.stdout)
        self.assertIn("ALL_BIOME_PHENO_OK", res.stdout)

    def test_universal_backbones_authority_bootstrap_and_bait_kits(self) -> None:
        self.assertEqual(resolve_backbone_source_priority(target_genus="Asplenium")[0], "world_ferns")
        self.assertEqual(resolve_backbone_source_priority(target_genus="Solanum", region_hint="Andean")[0], "wcvp_powo")

        def _mock_http(url: str) -> object:
            if "dataset/314774" in url:
                return {"result": [{"usage": {"name": {"scientificName": "Asplenium ebenoides", "authorship": "R.R.Scott"}, "status": "accepted"}, "distribution": [{"tdwgCode": "NCA", "status": "native"}]}]}
            if "dataset/2232" in url:
                return {"result": [
                    {"usage": {"name": {"scientificName": "Solanum tuberosum", "authorship": "L."}, "status": "accepted"}, "distribution": [{"tdwgCode": "PER", "status": "native"}]},
                    {"usage": {"name": {"scientificName": "Solanum andigenum", "authorship": "Juz."}, "status": "heterotypic synonym", "accepted": {"name": {"scientificName": "Solanum tuberosum"}}}},
                ]}
            if "tropicos.org" in url:
                return [{"ScientificName": "Solanum tuberosum", "AcceptedName": "Solanum tuberosum", "Author": "L.", "DisplayDate": "1753", "tdwg": ["BOL"]}]
            if "ipni.org" in url:
                return {"results": [{"authors": "Nixon & Muller"}, {"authors": "Nixon"}, {"authors": "Knapp"}]}
            if "bionomia.net" in url:
                return [{"fullname": "Kevin C. Nixon", "orcid": "0000-0001-1111-2222", "identified_count": 420}] if "nixon" in url.lower() else []
            if "treeoflife.kew.org" in url:
                return {"results": [
                    {"sample_id": "PAFTOL_001", "species": "Quercus alba", "genes_recovered": 342, "voucher": "K0001"},
                    {"sample_id": "PAFTOL_002", "species": "Quercus rubra", "genes_recovered": 339, "voucher": "K0002"},
                ]}
            if "ebi.ac.uk/ena/taxonomy" in url:
                return [{"taxId": "3511"}]
            if "ebi.ac.uk/ena/portal" in url:
                return "study_accession\trun_accession\tsample_accession\tscientific_name\tlibrary_name\tspecimen_voucher\tfastq_ftp\tfastq_bytes\nPRJNA1\tSRR1\tSAMN1\tAsplenium platyneuron\tGoFlag451_lib\tNCU1\t\t100\n"
            return {}

        self.assertIn("world_ferns", synthesize_universal_taxonomic_backbone("Asplenium", http_get_fn=_mock_http, max_workers=2)["contributing_sources"])
        sol_bb = synthesize_universal_taxonomic_backbone("Solanum", region_hint="Andean", http_get_fn=_mock_http, tropicos_api_key="K", max_workers=2)
        self.assertEqual(json.loads(sol_bb["profiles"][0]["tdwg_native_codes_json"]), ["BOL", "PER"])

        roster = bootstrap_genus_authority_roster(
            "Quercus",
            corpus_records=[
                {"identifiedBy": "A. Manos", "institutionCode": "DUKE", "type_status": "HOLOTYPE"},
                {"identifiedBy": "A. Manos", "institutionCode": "NCU", "type_status": "ISOTYPE"},
                {"identifiedBy": "B. Fuller", "institutionCode": "NCU", "type_status": ""},
            ],
            active_user_name="Brandon Fuller", active_user_orcid="0000-0009-9999-8888",
            http_get_fn=_mock_http, max_workers=2,
        )
        scored = apply_universal_authority_roster([
            {"catalogNumber": "Q1", "identifiedBy": "Kevin Nixon", "type_status": ""},
            {"catalogNumber": "Q2", "identifiedBy": "Brandon Fuller", "type_status": ""},
            {"catalogNumber": "Q3", "identifiedBy": "Unknown Student", "type_status": ""},
        ], roster)
        self.assertEqual([r["determiner_tier"] for r in scored], ["Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_3_Bronze"])
        self.assertAlmostEqual(scored[1]["authority_prior_weight"], 0.75)

        # Period-glued IPNI initials, multi-determiner splitting, affiliation stripping, and Bionomia disambiguation
        def _mock_ipni_bio(url: str) -> object:
            if "ipni.org" in url:
                return {"results": [
                    {"authors": "(Greenm.) Trock & T.M.Barkley"},
                    {"authors": "Trock & T.M.Barkley"},
                    {"authors": "(Wood) W.A.Weber & Á.Löve"},
                    {"authors": "(Britton) W.A.Weber & Á.Löve"},
                ]}
            if "bionomia.net" in url:
                if "barkley" in url.lower():
                    return {
                        "dataFeedElement": [
                            {"item": {"fullname": "Fred Alexander Barkley", "family": "Barkley", "given": "Fred Alexander", "wikidata": "Q4078297"}},
                            {"item": {"fullname": "Theodore Mitchell Barkley", "family": "Barkley", "given": "Theodore Mitchell", "wikidata": "Q6145742", "other_names": ["T.M.Barkley"], "has_occurrences": True}},
                        ]
                    }
                if "mahoney" in url.lower():
                    return [{"fullname": "Kris Mahoney", "family": "Mahoney", "given": "Kris", "orcid": "0000-0001-5312-0223"}]
            return []

        p_roster = bootstrap_genus_authority_roster(
            "Packera",
            corpus_records=[
                {"identifiedBy": "Trock, Debra - Botanical Research Institute of Texas", "institutionCode": "BRIT", "type_status": "", "species_standardized": "Packera dubia"},
                {"identifiedBy": "Debra Trock", "institutionCode": "NCU", "type_status": "", "species_standardized": "Packera aurea"},
                {"identifiedBy": "Debra Trock", "institutionCode": "NY", "type_status": "", "species_standardized": "Packera obovata"},
                {"identifiedBy": "T.M. Barkley 2002", "institutionCode": "KSC", "type_status": "ISOTYPE", "species_standardized": "Packera dubia"},
                *[
                    {"identifiedBy": "Alison Mahoney & Sarah Soderholm", "institutionCode": f"H{i % 2}", "type_status": "", "species_standardized": f"Packera sp{i % 4}"}
                    for i in range(6)
                ],
                {"identifiedBy": "McKenzie Mahoney, Alison", "institutionCode": "NCU", "type_status": "", "species_standardized": "Packera aurea"},
            ],
            active_user_name="Brandon Fuller", active_user_orcid="0000-0009-9999-8888",
            http_get_fn=_mock_ipni_bio, max_workers=2,
        )
        p_by_sn = {e["surname"]: e for e in p_roster["entries"]}
        self.assertEqual(p_by_sn["trock"]["tier"], "Tier_1_Gold")
        self.assertEqual(p_by_sn["trock"]["display_name"], "Debra Trock")
        self.assertEqual(p_by_sn["barkley"]["display_name"], "Theodore Mitchell Barkley")
        self.assertEqual(p_by_sn["barkley"]["orcid"], "Q6145742")
        self.assertEqual(p_by_sn["weber"]["tier"], "Tier_1_Gold")
        self.assertEqual(p_by_sn["love"]["tier"], "Tier_1_Gold")
        self.assertEqual(p_by_sn["mahoney"]["tier"], "Tier_2_Silver")
        self.assertEqual(p_by_sn["mahoney"]["corpus_determinations"], 7)
        self.assertIsNone(p_by_sn["mahoney"]["orcid"])
        self.assertEqual(p_by_sn["soderholm"]["tier"], "Tier_2_Silver")
        self.assertEqual(p_by_sn["fuller"]["orcid"], "0000-0009-9999-8888")

        with tempfile.TemporaryDirectory() as tmp:
            self.assertTrue(export_authority_roster_json(roster, Path(tmp) / "roster.json").is_file())
            self.assertEqual(select_recommended_bait_kits(target_genus="Asplenium")[0]["kit_id"], "GoFlag_451")
            self.assertEqual(select_recommended_bait_kits(target_genus="Quercus")[0]["kit_id"], "Angiosperms353")
            q_coh = discover_universal_molecular_cohort("Quercus", http_get_fn=_mock_http, output_manifest_path=Path(tmp) / "q.json")
            self.assertEqual((q_coh["primary_bait_kit"], q_coh["kew_angiosperms353_count"], q_coh["active_molecular_tier"]), ("Angiosperms353", 2, "Tier_2_Public_BaitKit_HybSeq"))
            self.assertEqual(discover_universal_molecular_cohort("Carex", http_get_fn=lambda _u: {})["active_molecular_tier"], "Tier_4_Zero_DNA_Fallback")

    @unittest.skipUnless(rscript_available(), "Fast audit active or Rscript unavailable")
    def test_four_evolutionary_delimitation_modes_r(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            r_code = (
                f'source({json.dumps(str(PROJECT_ROOT / "plantmatics/genomics/coalescent/step06_evolutionary_modes.R"))}); '
                'n_loc <- 24L; '
                'dos_asp <- rbind(matrix(0.0, 4L, n_loc), matrix(1.0, 4L, n_loc), matrix(0.5, 4L, n_loc)); rownames(dos_asp) <- paste0("A", 1:12); '
                'df_asp <- data.frame(genetic_sample_id = rownames(dos_asp), species_standardized = rep(c("Asplenium platyneuron", "Asplenium rhizophyllum", "Asplenium ebenoides"), each = 4L), inferred_ploidy = c(rep(2, 8L), rep(4, 4L)), stringsAsFactors = FALSE); '
                f'res_asp <- dispatch_step06_evolutionary_mode_r(df_asp, dos_asp, mode = "auto", bauplan_id = "lycophyte_monilophyte_frond", out_dir = {json.dumps(str(Path(tmp) / "asp"))}); '
                'ar <- res_asp$verdicts_df[res_asp$verdicts_df$taxon == "Asplenium ebenoides", , drop = FALSE]; '
                'stopifnot(res_asp$active_mode == "allopolyploid_subgenome_reticulation", ar$evolutionary_verdict == "Allopolyploid_Derivative_Species", ar$progenitor_1 == "Asplenium platyneuron", ar$progenitor_2 == "Asplenium rhizophyllum"); '
                'c_a <- rep(c(0.5, 0.5, 0.0, 1.0), length.out = n_loc); c_b <- rep(c(0.0, 1.0, 0.5, 0.5), length.out = n_loc); '
                'dos_rub <- rbind(matrix(rep(c_a, each = 4L), nrow = 4L), matrix(rep(c_b, each = 3L), nrow = 3L)); rownames(dos_rub) <- paste0("R", 1:7); '
                'df_rub <- data.frame(genetic_sample_id = rownames(dos_rub), species_standardized = c(rep("Rubus microsp_A", 4L), rep("Rubus sport_B", 3L)), inferred_ploidy = rep(3, 7L), decimalLatitude = c(35.0, 35.8, 36.4, 37.0, 35.500, 35.501, 35.502), decimalLongitude = c(-79.0, -79.2, -79.5, -79.8, -79.100, -79.101, -79.102), stringsAsFactors = FALSE); '
                'res_rub <- dispatch_step06_evolutionary_mode_r(df_rub, dos_rub, mode = "auto"); '
                'stopifnot(res_rub$active_mode == "apomictic_clonal_microspecies", "Stabilized_Apomictic_Microspecies" %in% res_rub$verdicts_df$evolutionary_verdict, "Local_Clonal_Sport" %in% res_rub$verdicts_df$evolutionary_verdict); '
                'dos_q <- rbind(matrix(0.05, 4L, n_loc), matrix(0.35, 2L, n_loc), matrix(0.95, 4L, n_loc), matrix(0.65, 2L, n_loc)); rownames(dos_q) <- paste0("Q", 1:12); '
                'df_q <- data.frame(genetic_sample_id = rownames(dos_q), species_standardized = rep(c("Quercus alba", "Quercus stellata"), each = 6L), inferred_ploidy = rep(2, 12L), decimalLatitude = c(35.0, 35.1, 35.2, 35.3, 36.00, 36.02, 37.5, 37.6, 37.7, 37.8, 36.03, 36.04), decimalLongitude = c(-82.0, -82.1, -82.2, -82.3, -80.00, -80.01, -78.0, -78.1, -78.2, -78.3, -80.02, -80.03), stringsAsFactors = FALSE); '
                'pk <- "Quercus alba__vs__Quercus stellata"; '
                'res_q <- dispatch_step06_evolutionary_mode_r(df_q, dos_q, mode = "auto", bauplan_id = "woody_simple_branch", fbranch_max = 0.14, morph_dist_by_pair = setNames(3.2, pk), niche_overlap_by_pair = setNames(0.22, pk), fbranch_by_pair = setNames(0.14, pk)); '
                'stopifnot(res_q$active_mode == "homoploid_syngameon", res_q$verdicts_df$evolutionary_verdict[1L] == "Syngameon_Cohesive_Species"); '
                'set.seed(11L); dos_pac <- matrix(sample(c(0.0, 0.5, 1.0), 8L * n_loc, replace = TRUE, prob = c(0.4, 0.2, 0.4)), 8L, n_loc); rownames(dos_pac) <- paste0("P", 1:8); '
                'df_pac <- data.frame(genetic_sample_id = rownames(dos_pac), species_standardized = rep(c("Packera aurea", "Packera dubia"), each = 4L), inferred_ploidy = rep(2, 8L), stringsAsFactors = FALSE); '
                'stopifnot(dispatch_step06_evolutionary_mode_r(df_pac, dos_pac, mode = "auto", bauplan_id = "herb_rosette_cauline")$active_mode == "bifurcating_sexual_msc"); '
                'cat("FOUR_EVO_MODES_OK\\n")'
            )
            res = run_warm_r_cmd(["Rscript", "-e", r_code], stage_key="step05")
            self.assertEqual(res.returncode, 0, res.stdout)
            self.assertIn("FOUR_EVO_MODES_OK", res.stdout)


if __name__ == "__main__":
    unittest.main()
