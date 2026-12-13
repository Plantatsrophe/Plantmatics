#!/usr/bin/env python3
"""Warm-R & SQLite verification suite for DNA-free fragmented outcrop archipelago and riparian corridor Stage 9 discovery."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest
from typing import Any, Dict, List, Sequence

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.pipeline.recruit_and_map_delimited_taxa import run_followup_recruitment_and_mapping
from scripts.pipeline.step07_followup_corpus_utils import hydrate_master_from_sqlite
from scripts.tests._r_session import figures_enabled, rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db


def _build_fragmented_specialist_fixture() -> Dict[str, Any]:
    """Synthetic cohort testing DNA-free tight-dome outcrops, parallel riparian scour corridors, and zero label trust."""
    rng = np.random.default_rng(7711)
    rows: List[Dict[str, Any]] = []

    def _mk(
        cat: str, sp: str, pc1: float, pc2: float, ar: float, lat: Any, lon: Any,
        tier: str = "Tier_2_Silver", inst: str = "NCU", l4: str = "45a", lith: str = "Alluvial_Matrix",
        azonal: bool = False, is_ro: bool = False, ro_prob: float = 0.0, dtb: float = 180.0, ph: float = 6.2,
        bio1: float = 14.8, elev: float = 220.0, st: str = "North Carolina", cty: str = "Rowan",
        exs: str = "", nwi_sys: str = "", nwi_dist: float = 900.0, hydric_p: float = 0.02,
        twi: float = 5.2, tpi100: float = 4.0, surf: str = "Residuum", loc_txt: str = "",
    ) -> Dict[str, Any]:
        return {
            "catalogNumber": cat, "plant_individual_id": 0, "institutionCode": inst,
            "species_standardized": sp, "determiner_tier": tier, "is_type_specimen": False,
            "type_status": "", "concept_synonymy_status": "Accepted",
            "PC1": round(pc1, 4), "PC2": round(pc2, 4), "aspect_ratio": round(ar, 4),
            "solidity": round(0.84 if pc1 < 2.0 else 0.50, 4), "is_calibrated_mm": True,
            "decimalLatitude": lat, "decimalLongitude": lon, "is_centroid_or_inst_coord": False,
            "is_sensitive_locality": False, "epa_l4_code": l4, "sgmc_lithology_class": lith,
            "is_azonal_lithology": azonal, "is_rock_outcrop": is_ro,
            "ssurgo_disk_outcrop_prob": ro_prob, "dtb_abs_cm_250m": dtb, "fine_soil_ph": ph,
            "nwi_wetland_system": nwi_sys, "nwi_wetland_dist_m": nwi_dist,
            "ssurgo_disk_hydric_prob": hydric_p, "topo_twi_30m": twi, "topo_tpi_100m": tpi100,
            "surficial_material_class": surf, "locality": loc_txt,
            "elevation_m": elev, "bio1_temp_mean": bio1, "stateProvince": st, "county": cty,
            "exsiccatae_key": exs or f"EXS_{cat}", "recordedBy": f"Coll_{cat}", "recordNumber": cat,
            "taxonomic_treatment_subtype": "Confirmed_Conspecific",
        }

    # Upland parent sensu stricto background (Packera paupercula)
    for i in range(28):
        rows.append(_mk(
            f"PAR_UP_{i:02d}", "Packera paupercula",
            float(rng.normal(0.0, 0.35)), float(rng.normal(0.0, 0.35)), float(rng.normal(1.25, 0.12)),
            35.5 + 0.08 * (i % 6), -80.4 - 0.08 * (i // 6),
            l4="45c" if i < 14 else "68a", lith="Alluvial_Matrix", azonal=False,
            is_ro=False, ro_prob=0.0, dtb=185.0 + float(rng.normal(0, 12)),
            ph=6.3 + float(rng.normal(0, 0.25)), bio1=14.6 + float(rng.normal(0, 0.7)),
            elev=250.0 + float(rng.normal(0, 30)), nwi_dist=850.0 + float(rng.normal(0, 80)),
            hydric_p=0.02, twi=5.0 + float(rng.normal(0, 0.6)), tpi100=6.5 + float(rng.normal(0, 2.0)),
            cty="Iredell",
        ))

    # --- Concept 1: Tight-Dome Outcrop Archipelago (4 anchors within ~2.5 km on ONE dome in EPA L4 45c) ---
    dome_pts = [(35.600, -80.400), (35.610, -80.405), (35.615, -80.392), (35.604, -80.388)]
    dome_cats = [f"OUT_ANC_{i}" for i in range(4)]
    for i, (la, lo) in enumerate(dome_pts):
        rows.append(_mk(
            dome_cats[i], "Packera sp. nov.", 6.1 + 0.08 * i, 5.1 - 0.06 * i, 2.95 + 0.03 * i,
            la, lo, l4="45c", lith="Granitic_Felsic", azonal=True, is_ro=True,
            ro_prob=0.45 + 0.03 * i, dtb=15.0 + 2.0 * i, ph=4.9 + 0.05 * i,
            bio1=14.5 + 0.1 * i, elev=270.0 + 5.0 * i, cty="Rowan",
            exs=f"DOME_GATH_{i}",
        ))

    # Separate granitic flatrock dome 48 km away inside occupied L4 45c (zero DNA, misleading upland label text)
    rows.append(_mk(
        "OUT_L4_DOME_48KM", "Packera paupercula", 6.18, 5.05, 2.98, 35.22, -80.66,
        inst="NCU", l4="45c", lith="Granitic_Felsic", azonal=True, is_ro=True,
        ro_prob=0.42, dtb=18.0, ph=4.95, bio1=14.6, elev=265.0, cty="Stanly",
        loc_txt="deep moist alluvial woods",
    ))
    # Solitary granitic flatrock sheet 95 km away in adjacent Piedmont L4 45f (same L3 45, zero DNA)
    rows.append(_mk(
        "OUT_L3_SINGLE_95KM", "Packera paupercula", 6.15, 5.02, 2.96, 35.85, -78.65,
        inst="DUKE", l4="45f", lith="Granitic_Felsic", azonal=True, is_ro=True,
        ro_prob=0.38, dtb=20.0, ph=4.92, bio1=14.8, elev=255.0, cty="Wake",
    ))
    # Deep-soil saprolite off-outcrop plant ONLY 1 km away on same SGMC Granitic_Felsic polygon (misleading label claims rock outcrop!)
    rows.append(_mk(
        "OUT_SAPROLITE_1KM", "Packera paupercula", 6.16, 5.04, 2.97, 35.608, -80.408,
        inst="NCU", l4="45c", lith="Granitic_Felsic", azonal=True, is_ro=False,
        ro_prob=0.0, dtb=195.0, ph=6.3, bio1=14.5, elev=270.0, cty="Rowan",
        loc_txt="granite flatrock rock outcrop",
    ))
    # Distant wrong-province outcrop (Ozarks L4 39a, L3 39, warm climate) -> must be rejected
    rows.append(_mk(
        "OUT_DISTANT_L3_BAD", "Packera paupercula", 6.14, 5.03, 2.95, 34.45, -93.80,
        inst="MO", l4="39a", lith="Granitic_Felsic", azonal=True, is_ro=True,
        ro_prob=0.44, dtb=16.0, ph=4.9, bio1=21.8, elev=240.0, st="Arkansas", cty="Polk",
    ))
    # Ungeoreferenced anchor-county sheet -> must be capped at Manual Review for azonal specialist
    rows.append(_mk(
        "OUT_UNGEOREF_CTY", "Packera paupercula", 6.17, 5.06, 2.98, np.nan, np.nan,
        inst="NCU", l4="", lith="", azonal=False, is_ro=False, ro_prob=np.nan, dtb=np.nan,
        ph=np.nan, bio1=np.nan, elev=np.nan, cty="Rowan",
    ))
    # Ungeoreferenced exact duplicate gathering of anchor OUT_ANC_0 -> allowed High Confidence
    rows.append(_mk(
        "OUT_UNGEOREF_DUP", "Packera paupercula", 6.16, 5.04, 2.97, np.nan, np.nan,
        inst="GH", l4="", lith="", azonal=False, is_ro=False, ro_prob=np.nan, dtb=np.nan,
        ph=np.nan, bio1=np.nan, elev=np.nan, cty="Rowan", exs="DOME_GATH_0",
    ))
    # Pre-discovery Tier_1_Gold autonym sheet on flatrock -> High Confidence for unpublished novelty
    rows.append(_mk(
        "OUT_PRE_DISC_AUT", "Packera paupercula", 6.17, 5.03, 2.97, 35.607, -80.398,
        tier="Tier_1_Gold", inst="GH", l4="45c", lith="Granitic_Felsic", azonal=True,
        is_ro=True, ro_prob=0.46, dtb=16.0, ph=4.9, bio1=14.5, elev=270.0, cty="Rowan",
    ))
    # Homotypic parent type on flatrock -> always excluded
    rows.append(_mk(
        "OUT_HOMOTYPIC_PAR", "Packera paupercula", 6.17, 5.03, 2.97, 35.606, -80.397,
        tier="Tier_1_Gold", inst="GH", l4="45c", lith="Granitic_Felsic", azonal=True,
        is_ro=True, ro_prob=0.46, dtb=16.0, ph=4.9, bio1=14.5, elev=270.0, cty="Rowan",
    ))

    # --- Concept 2: Riparian River-Scour Specialist (4 anchors on River A in L4 68a, Carbonate_Calcareous) ---
    rip_pts = [(36.700, -84.500), (36.712, -84.504), (36.720, -84.496), (36.706, -84.490)]
    rip_cats = [f"RIP_ANC_{i}" for i in range(4)]
    for i, (la, lo) in enumerate(rip_pts):
        rows.append(_mk(
            rip_cats[i], "Packera sp. nov.", -6.2 + 0.08 * i, -5.2 + 0.06 * i, 0.52 + 0.02 * i,
            la, lo, l4="68a", lith="Carbonate_Calcareous", azonal=False, is_ro=False,
            ro_prob=0.05, dtb=90.0, ph=6.6, bio1=13.2 + 0.1 * i, elev=280.0 + 5.0 * i,
            st="Kentucky", cty="McCreary", nwi_sys="R3UB", nwi_dist=25.0 + 5.0 * i,
            hydric_p=0.45, twi=12.2 + 0.2 * i, tpi100=-11.5 - 0.5 * i, surf="Alluvial_Fluvial",
        ))

    # Downstream reach 45 km away in L4 68a crossing bedrock onto Siliciclastic_Shale -> High Confidence!
    rows.append(_mk(
        "RIP_DOWNSTREAM_SHALE", "Packera paupercula", -6.15, -5.15, 0.53, 36.35, -84.62,
        inst="TENN", l4="68a", lith="Siliciclastic_Shale", azonal=False, is_ro=False,
        ro_prob=0.04, dtb=85.0, ph=6.4, bio1=13.3, elev=275.0, st="Tennessee", cty="Scott",
        nwi_sys="R3UB", nwi_dist=40.0, hydric_p=0.42, twi=11.9, tpi100=-9.5, surf="Alluvial_Fluvial",
    ))
    # Parallel river cobble bar 38 km across a ridge inside L4 68a on Sandstone_Quartzite -> High Confidence!
    rows.append(_mk(
        "RIP_PARALLEL_RIVER", "Packera paupercula", -6.18, -5.18, 0.52, 36.68, -84.08,
        inst="KY", l4="68a", lith="Sandstone_Quartzite", azonal=False, is_ro=False,
        ro_prob=0.06, dtb=88.0, ph=6.3, bio1=13.2, elev=285.0, st="Kentucky", cty="Whitley",
        nwi_sys="R2UB", nwi_dist=55.0, hydric_p=0.38, twi=11.6, tpi100=-8.8, surf="Alluvial_Fluvial",
    ))
    # Solitary river shoal 85 km away in adjacent L4 68c (same L3 68) -> Manual Review!
    rows.append(_mk(
        "RIP_SOLITARY_L3", "Packera paupercula", -6.16, -5.16, 0.53, 35.95, -84.85,
        inst="TENN", l4="68c", lith="Sandstone_Quartzite", azonal=False, is_ro=False,
        ro_prob=0.05, dtb=90.0, ph=6.4, bio1=13.5, elev=270.0, st="Tennessee", cty="Morgan",
        nwi_sys="R3UB", nwi_dist=60.0, hydric_p=0.40, twi=11.5, tpi100=-10.2, surf="Alluvial_Fluvial",
    ))
    # Dry upland ridgetop ONLY 600 m above River A (even with misleading cobble-bar label!) -> REJECTED!
    rows.append(_mk(
        "RIP_DRY_RIDGE_600M", "Packera paupercula", -6.17, -5.17, 0.52, 36.705, -84.504,
        inst="KY", l4="68a", lith="Carbonate_Calcareous", azonal=False, is_ro=False,
        ro_prob=0.0, dtb=175.0, ph=6.6, bio1=13.2, elev=330.0, st="Kentucky", cty="McCreary",
        nwi_sys="", nwi_dist=880.0, hydric_p=0.01, twi=4.1, tpi100=18.0, surf="Residuum",
        loc_txt="river cobble bar shoals",
    ))

    rival_vhc_df = pd.DataFrame([
        {"catalogNumber": "OUT_PRE_DISC_AUT", "concept_id": "", "parent_species": "Packera paupercula", "assignment_role": "Autonym_Control", "authority_tier": "Tier_1_Gold", "is_recognized_rival": True},
        {"catalogNumber": "OUT_HOMOTYPIC_PAR", "concept_id": "", "parent_species": "Packera paupercula", "assignment_role": "Homotypic_Parent_Type", "authority_tier": "Tier_0_Type", "is_recognized_rival": True},
    ])
    concepts = [
        {
            "concept_id": "nov_piedmont_dome", "source_stage": "Phase_C2_Novel",
            "target_taxon_label": "nov_piedmont_dome",
            "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_piedmont_dome]",
            "parent_species": "Packera paupercula", "taxonomic_verdict": "Recommended_New_Species",
            "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required",
            "anchor_catalog_numbers": ";".join(dome_cats), "type_catalog_numbers": "",
            "post_pub_autonym_catalog_numbers": "OUT_PRE_DISC_AUT", "entity_cytotype": "",
            "protologue_ecoregions": "45c", "complex_peer_species": "",
        },
        {
            "concept_id": "nov_cumberland_scour", "source_stage": "Phase_C2_Novel",
            "target_taxon_label": "nov_cumberland_scour",
            "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_cumberland_scour]",
            "parent_species": "Packera paupercula", "taxonomic_verdict": "Recommended_New_Species",
            "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required",
            "anchor_catalog_numbers": ";".join(rip_cats), "type_catalog_numbers": "",
            "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "",
            "protologue_ecoregions": "68a", "complex_peer_species": "",
        },
    ]
    return {"master_df": pd.DataFrame(rows), "concepts": concepts, "rival_vhc_df": rival_vhc_df}


class TestFragmentedOutcropAndRiparianDiscovery(unittest.TestCase):
    """Verify DNA-free GIS outcrop archipelago, parallel riparian corridor, zero label trust, and dual-layer maps."""

    def test_sqlite_hydrates_riparian_twi_tpi_and_outcrop_buffer_columns(self) -> None:
        with tempfile.TemporaryDirectory(prefix="fup_hyd_gis_") as td:
            db_p = Path(td) / "gis_hyd.sqlite"
            con = open_cloned_test_db(db_p)
            try:
                con.execute(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, decimalLatitude, decimalLongitude) "
                    "VALUES ('RIP_H1', 'Packera paupercula', 36.70000, -84.50000);"
                )
                con.execute(
                    "INSERT INTO environmental_cache (lat_lon_key, catalogNumber, epa_l4_code, is_rock_outcrop, "
                    "ssurgo_disk_hydric_prob, is_nwi_wetland, nwi_wetland_system, nwi_wetland_dist_m, "
                    "topo_twi_30m, topo_tpi_100m, surficial_material_class) "
                    "VALUES ('36.70000_-84.50000', 'RIP_H1', '68a', 0, 0.45, 1, 'R3UB', 30.0, 12.1, -11.0, 'Alluvial_Fluvial');"
                )
                con.commit()
            finally:
                con.close()
            out = hydrate_master_from_sqlite(
                pd.DataFrame([{"catalogNumber": "RIP_H1", "decimalLatitude": 36.70000, "decimalLongitude": -84.50000}]),
                db_p,
            )
            self.assertEqual(str(out.loc[0, "nwi_wetland_system"]), "R3UB")
            self.assertAlmostEqual(float(out.loc[0, "topo_tpi_100m"]), -11.0, places=2)
            self.assertAlmostEqual(float(out.loc[0, "topo_twi_30m"]), 12.1, places=2)
            self.assertAlmostEqual(float(out.loc[0, "ssurgo_disk_hydric_prob"]), 0.45, places=2)
            self.assertEqual(str(out.loc[0, "surficial_material_class"]), "Alluvial_Fluvial")

    @unittest.skipIf(not rscript_available(), "Warm-R disabled in --fast or Rscript unavailable")
    def test_dna_free_outcrop_archipelago_riparian_corridor_and_parity(self) -> None:
        fx = _build_fragmented_specialist_fixture()
        with tempfile.TemporaryDirectory(prefix="fup_frag_") as td:
            root = Path(td)
            src_run = root / "02_purified_genus"
            (src_run / "data" / "tables").mkdir(parents=True)
            fx["master_df"].to_csv(src_run / "data" / "tables" / "triage_queue.csv", index=False)

            def _warm_r_runner(script_p: Path, extra_args: Sequence[str], workers: int, allow_figs: bool = False) -> None:
                cmd_r = (
                    ["Rscript", "-e", "main_delimited_range_maps(commandArgs(trailingOnly = TRUE))", *extra_args]
                    if script_p.name == "step07_delimited_range_maps.R"
                    else ["Rscript", str(script_p), *extra_args]
                )
                res = run_warm_r_cmd(
                    cmd_r,
                    env={"PLANTMATICS_MAX_WORKERS": str(workers), "PACKERA_MAX_WORKERS": str(workers)},
                    stage_key="step07", skip_figures=not allow_figs,
                )
                self.assertEqual(res.returncode, 0, f"Warm-R failed ({script_p.name}):\n{res.stdout}\n{res.stderr}")

            out_w1, out_w4 = root / "out_w1", root / "out_w4"
            run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w1, workspace_root=PROJECT_ROOT,
                threads=1, skip_figures=not figures_enabled(), sync_tier_b_db=False,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_rival_vhc_df=fx["rival_vhc_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 1, allow_figs=figures_enabled()),
            )
            run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w4, workspace_root=PROJECT_ROOT,
                threads=4, skip_figures=True, sync_tier_b_db=False,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_rival_vhc_df=fx["rival_vhc_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 4, allow_figs=False),
            )

            q1 = pd.read_csv(out_w1 / "Delimited_Taxa_Annotation_Queue.csv")
            q4 = pd.read_csv(out_w4 / "Delimited_Taxa_Annotation_Queue.csv")
            pd.testing.assert_frame_equal(q1, q4, check_dtype=False)
            by_cat = {str(r["catalogNumber"]): r for r in q1.to_dict(orient="records")}

            # Outcrop archipelago assertions (all DNA-free!)
            self.assertEqual(by_cat["OUT_L4_DOME_48KM"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["OUT_L4_DOME_48KM"]["spatial_gate_status"], "Within_L4_Habitat_Archipelago")
            self.assertEqual(by_cat["OUT_L4_DOME_48KM"]["habitat_archetype"], "Azonal_Outcrop_Archipelago")
            self.assertEqual(by_cat["OUT_L3_SINGLE_95KM"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["OUT_L3_SINGLE_95KM"]["spatial_gate_status"], "Within_L3_Habitat_Stepping_Stone")
            self.assertNotIn("OUT_SAPROLITE_1KM", by_cat)
            self.assertNotIn("OUT_DISTANT_L3_BAD", by_cat)
            self.assertEqual(by_cat["OUT_UNGEOREF_CTY"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Azonal_Specialist_Ungeoreferenced_Review", by_cat["OUT_UNGEOREF_CTY"]["review_reason"])
            self.assertEqual(by_cat["OUT_UNGEOREF_DUP"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["OUT_PRE_DISC_AUT"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertNotIn("OUT_HOMOTYPIC_PAR", by_cat)

            # Riparian river-scour corridor assertions (parallel rivers + bedrock contact crossed, zero DNA!)
            self.assertEqual(by_cat["RIP_DOWNSTREAM_SHALE"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["RIP_DOWNSTREAM_SHALE"]["spatial_gate_status"], "Within_L4_Riparian_Corridor")
            self.assertEqual(by_cat["RIP_DOWNSTREAM_SHALE"]["habitat_archetype"], "Riparian_Hydro_Corridor")
            self.assertEqual(by_cat["RIP_PARALLEL_RIVER"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["RIP_SOLITARY_L3"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["RIP_SOLITARY_L3"]["spatial_gate_status"], "Within_L3_Habitat_Stepping_Stone")
            self.assertNotIn("RIP_DRY_RIDGE_600M", by_cat)

            # Verify habitat_archetype exported to IUCN summary CSV & GeoJSON + zero PDFs
            iucn_df = pd.read_csv(out_w1 / "Delimited_Taxa_Range_and_IUCN_Summary.csv")
            arch_by_cid = dict(zip(iucn_df["concept_id"], iucn_df["habitat_archetype"]))
            self.assertEqual(arch_by_cid["nov_piedmont_dome"], "Azonal_Outcrop_Archipelago")
            self.assertEqual(arch_by_cid["nov_cumberland_scour"], "Riparian_Hydro_Corridor")
            geo = json.loads((out_w1 / "Delimited_Taxa_Range_Features.geojson").read_text(encoding="utf-8"))
            hulls = [f["properties"] for f in geo["features"] if f["properties"].get("feature_kind") == "iucn_eoo_hull"]
            self.assertTrue(any(h.get("habitat_archetype") == "Riparian_Hydro_Corridor" for h in hulls))
            if figures_enabled():
                figs_d = out_w1 / "outputs" / "figures"
                self.assertTrue((figs_d / "Figure_Range_Map_nov_piedmont_dome.png").is_file())
                self.assertTrue((figs_d / "Figure_Range_Map_nov_cumberland_scour.png").is_file())
                self.assertEqual(list(out_w1.rglob("*.pdf")), [])


if __name__ == "__main__":
    unittest.main()
