#!/usr/bin/env python3
"""Unit tests for Step 01 genus-wide Packera discovery, residency filtering, WebP migration, and cross-stage CLI handoffs."""

import argparse
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd
from PIL import Image

from scripts.core.harvester import VoucherHarvester


def _occ(key: int, sci: str, st: str, lat, lon, cat: str, inst: str, **extra) -> dict:
    rec = {
        "key": key, "scientificName": sci, "stateProvince": st, "decimalLatitude": lat, "decimalLongitude": lon,
        "coordinateUncertaintyInMeters": 50.0, "year": 2020, "month": 5, "day": 10, "recordedBy": f"C{key}",
        "recordNumber": str(key), "media": [{"identifier": f"https://example.com/{cat}.jpg", "type": "StillImage", "format": "image/jpeg"}],
        "catalogNumber": cat, "institutionCode": inst,
    }
    rec.update(extra)
    return rec


class TestGenusWideHarvestAndResidency(unittest.TestCase):
    """Genus-wide discovery, explicit taxa restriction, residency filter, WebP migration, and CLI handoffs."""

    def test_genus_wide_packera_harvest_when_taxa_empty(self):
        import scripts.core.config as core_cfg
        import scripts.core.harvester as core_harv
        from scripts.core.harvester import discover_genus_packera_species_gbif

        self.assertEqual(core_cfg.DEFAULT_TARGET_TAXA, [])
        cfg = core_cfg.PipelineConfig.from_yaml()
        self.assertEqual((cfg.taxa.target_species, cfg.taxa.synonyms, cfg.taxa.outgroups), ([], {}, []))
        self.assertFalse(hasattr(core_harv, "EASTERN_NA_PACKERA_TAXA"))
        self.assertFalse(hasattr(core_harv, "EASTERN_NA_GBIF_QUERY_TAXA"))

        mock_species = MagicMock()
        mock_species.name_backbone.return_value = {"usageKey": 3109225, "canonicalName": "Packera", "rank": "GENUS", "matchType": "EXACT"}
        mock_species.name_lookup.return_value = {"results": [
            {"canonicalName": "Packera bolanderi", "rank": "SPECIES", "taxonomicStatus": "ACCEPTED"},
            {"canonicalName": "Packera cardamine", "rank": "SPECIES", "taxonomicStatus": "ACCEPTED"},
        ]}
        mock_species.name_usage.return_value = {"results": [
            {"canonicalName": "Packera franciscana", "rank": "SPECIES", "taxonomicStatus": "ACCEPTED"},
            {"canonicalName": "Senecio bolanderi", "rank": "SPECIES", "taxonomicStatus": "SYNONYM"},
            {"canonicalName": "Packera dubitabilis", "rank": "SPECIES", "taxonomicStatus": "DOUBTFUL"},
        ]}

        queried_names = []

        def _fake_occ_by_species(**kw):
            if "typeStatus" in kw:
                return {"results": [], "count": 0}
            sci = kw.get("scientificName")
            queried_names.append(sci)
            sci_ord = len(dict.fromkeys(queried_names))
            recs = [_occ(sci_ord * 10000 + i + 1, f"{sci} Auth.", "North Carolina", 35.80 + i * 0.05, -79.50 - i * 0.05,
                         f"CAT_{sci.replace(' ', '_').upper()}_{i}", "TEX", year=2021, day=14 + i) for i in range(3)]
            return {"results": recs, "count": len(recs)}

        with patch("scripts.core.harvester.species", mock_species), patch("scripts.core.harvester.occ.search", side_effect=_fake_occ_by_species):
            self.assertEqual(discover_genus_packera_species_gbif(), ["Packera bolanderi", "Packera cardamine", "Packera franciscana"])
            harvester = VoucherHarvester(taxa=[], max_records_per_taxon=5, expand_synonyms=False)
            self.assertEqual(harvester.taxa, ["Packera bolanderi", "Packera cardamine", "Packera franciscana"])
            df_genus = harvester.harvest()

        self.assertEqual(list(dict.fromkeys(queried_names)), ["Packera bolanderi", "Packera cardamine", "Packera franciscana"])
        self.assertEqual(len(df_genus), 9)
        self.assertTrue(all(str(p).endswith((".webp", ".jpg")) for p in df_genus["image_path"]))
        for unreq in ("Packera dubia", "Packera anonyma", "Packera paupercula", "Packera plattensis"):
            self.assertNotIn(unreq, queried_names)

        # Direct genus-level GBIF occurrence query (taxa=["Packera"]) filters indets and resolves Senecio synonyms
        mock_direct_sp = MagicMock()
        mock_direct_sp.name_backbone.side_effect = lambda **kw: (
            {"usageKey": 3109225, "canonicalName": "Packera", "matchType": "EXACT"} if kw.get("rank") == "genus"
            else ({"usageKey": 777111, "canonicalName": "Senecio cardamine", "species": "Packera cardamine", "accepted": "Packera cardamine (Greene) W.A.Weber & Á.Löve"}
                  if "cardamine" in str(kw.get("name", "")).lower() else {})
        )
        mock_direct_sp.name_usage.return_value = {"results": []}
        direct_calls = []

        def _fake_direct(**kw):
            direct_calls.append(dict(kw))
            return {"results": [
                _occ(9001, "Packera hartiana (A.Heller) W.A.Weber & Á.Löve", "Texas", 31.1, -95.1, "TEX_HART_01", "TEX"),
                _occ(9002, "Senecio cardamine Greene", "Texas", 31.3, -95.3, "TEX_CARD_02", "TEX"),
                _occ(9003, "Packera sp.", "Texas", 31.4, -95.4, "TEX_INDET_03", "TEX"),
            ], "count": 3}

        core_harv._DYNAMIC_SYNONYM_TO_CANONICAL.pop("senecio cardamine", None)
        core_harv._GBIF_SYNONYM_CACHE.pop("senecio cardamine", None)
        with patch("scripts.core.harvester.species", mock_direct_sp), patch("scripts.core.harvester.occ.search", side_effect=_fake_direct):
            df_direct = VoucherHarvester(taxa=["Packera"], max_records_per_taxon=10).harvest()
        self.assertEqual(direct_calls[0].get("taxonKey"), 3109225)
        self.assertEqual(set(df_direct["catalogNumber"]), {"TEX_HART_01", "TEX_CARD_02"})
        card_row = df_direct[df_direct["catalogNumber"] == "TEX_CARD_02"].iloc[0]
        self.assertEqual((card_row["scientificName"], card_row["species_raw"]), ("Packera cardamine", "Senecio cardamine Greene"))

        mock_direct_sp.name_lookup.return_value = {"results": []}
        direct_calls.clear()
        with patch("scripts.core.harvester.species", mock_direct_sp), patch("scripts.core.harvester.occ.search", side_effect=_fake_direct):
            harv_fb = VoucherHarvester(taxa=[], max_records_per_taxon=10)
            self.assertEqual(harv_fb.taxa, ["Packera"])
            df_fb = harv_fb.harvest()
        self.assertEqual((direct_calls[0].get("taxonKey"), set(df_fb["catalogNumber"])), (3109225, {"TEX_HART_01", "TEX_CARD_02"}))

        self.assertEqual(core_harv.standardize_packera_taxon("Packera ×memmingeri (Britton) Weakley"), "Packera memmingeri")
        self.assertEqual(core_harv.standardize_packera_taxon("Packera x memmingeri"), "Packera memmingeri")
        for bad in ("Packera x", "Packera ×", "Packera sp."):
            self.assertIsNone(core_harv.standardize_packera_taxon(bad))

    def test_explicit_taxa_harvests_strictly_requested_species(self):
        import main as root_main

        queried = []

        def _fake_occ(**kw):
            if "typeStatus" in kw:
                return {"results": [], "count": 0}
            sci = kw.get("scientificName")
            queried.append(sci)
            return {"results": [_occ(7101 if "aurea" in str(sci) else 7102, sci, "North Carolina", 35.91, -79.05,
                                     f"NCU_{sci.split()[-1].upper()}_01", "NCU", year=2022)], "count": 1}

        with patch("scripts.core.harvester.occ.search", side_effect=_fake_occ):
            harv = VoucherHarvester(taxa=["Packera aurea", "Packera obovata"], max_records_per_taxon=5, expand_synonyms=False)
            df = harv.harvest()
        self.assertEqual(list(dict.fromkeys(queried)), ["Packera aurea", "Packera obovata"])
        self.assertEqual(set(df["scientificName"]), {"Packera aurea", "Packera obovata"})
        for forbidden in ("Packera dubia", "Packera anonyma", "Packera paupercula", "Packera plattensis"):
            self.assertNotIn(forbidden, queried)

        cfg_default = root_main.PipelineConfig.from_yaml()
        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_csv = Path(tmp_d) / "curated_vouchers.csv"
            tmp_csv.write_text("catalogNumber,scientificName\nNCU1,Packera aurea\n", encoding="utf-8")
            base_ns = dict(run_id=None, out_dir=Path(tmp_d) / "raw", output_csv=tmp_csv, max_records=10, max_uncertainty=1000.0,
                           min_megapixels=8.0, min_file_size_kb=500.0, concurrency=4, download_images=False, force=False, verbose=False)
            with patch.object(root_main.subprocess, "run") as mock_sub:
                root_main.run_harvest(argparse.Namespace(taxa=None, **base_ns), cfg_default)
                cmd = mock_sub.call_args[0][0]
                self.assertTrue("--taxa" not in cmd and "--taxon" not in cmd)
            with patch.object(root_main.subprocess, "run") as mock_sub:
                root_main.run_harvest(argparse.Namespace(taxa=["Packera aurea", "Packera obovata"], **base_ns), cfg_default)
                cmd = mock_sub.call_args[0][0]
                tflag = "--taxa" if "--taxa" in cmd else "--taxon"
                self.assertEqual(cmd[cmd.index(tflag) + 1 : cmd.index(tflag) + 3], ["Packera aurea", "Packera obovata"])
                self.assertNotIn("Packera dubia", cmd)
            mp = root_main.build_parser()
            self.assertEqual(mp.parse_args(["harvest", "--taxon", "Packera aurea", "Packera obovata"]).taxa, ["Packera aurea", "Packera obovata"])
            self.assertIsNone(mp.parse_args(["run-all"]).taxa)

    def test_genus_wide_eastern_na_residency_filter_type_rescue_and_webp_migration(self):
        from scripts.core.harvester import migrate_existing_vouchers_to_webp, resolve_voucher_image_path

        mock_sp = MagicMock()
        mock_sp.name_backbone.return_value = {"usageKey": 3109225, "canonicalName": "Packera", "rank": "GENUS", "matchType": "EXACT"}
        mock_sp.name_lookup.return_value = {"results": [
            {"canonicalName": "Packera aurea", "rank": "SPECIES", "taxonomicStatus": "ACCEPTED"},
            {"canonicalName": "Packera bolanderi", "rank": "SPECIES", "taxonomicStatus": "ACCEPTED"},
        ]}
        mock_sp.name_usage.return_value = {"results": []}

        def _fake_res(**kw):
            sci, ctry = kw.get("scientificName"), kw.get("country")
            if kw.get("typeStatus") == "*":
                if sci == "Packera aurea":
                    return {"results": [_occ(88001, "Packera aurea (L.) Á.Löve & D.Löve", "Pennsylvania", None, None, "PH_AUREA_HOLOTYPE", "PH", typeStatus="Holotype", year=1814)], "count": 1}
                return {"results": [], "count": 0}
            if sci == "Packera aurea":
                if ctry == "CA":
                    return {"results": [_occ(8150, "Packera aurea", "Ontario", 44.2, -79.5, "CAN_AUREA_ON", "CAN")], "count": 1}
                recs = [_occ(8100 + i, "Packera aurea", "North Carolina", 35.8 + i * 0.1, -79.0 - i * 0.1, f"NCU_AUREA_{i}", "NCU") for i in range(2)]
                recs.append(_occ(8199, "Packera aurea", "Montana", 46.8, -110.5, "MONT_AUREA_WEST", "MONT", year=2019))
                return {"results": recs, "count": len(recs)}
            if ctry == "CA":
                return {"results": [], "count": 0}
            recs = [_occ(8200 + i, "Packera bolanderi", "Texas", 31.0 + i * 0.1, -97.0 - i * 0.1, f"TEX_BOLANDERI_{i}", "TEX") for i in range(2)]
            recs.append(_occ(8250, "Packera bolanderi", "Oregon", 44.0, -123.1, "OSC_BOLANDERI_OR", "OSC"))
            return {"results": recs, "count": len(recs)}

        with patch("scripts.core.harvester.species", mock_sp), patch("scripts.core.harvester.occ.search", side_effect=_fake_res):
            df = VoucherHarvester(taxa=[], max_records_per_taxon=10, expand_synonyms=False).harvest()
            self.assertEqual(set(df["species_standardized"]), {"Packera aurea"})
            self.assertIn("PH_AUREA_HOLOTYPE", set(df["catalogNumber"]))
            self.assertIn("CAN_AUREA_ON", set(df["catalogNumber"]))
            self.assertNotIn("MONT_AUREA_WEST", set(df["catalogNumber"]))
            df_full = VoucherHarvester(taxa=[], max_records_per_taxon=10, expand_synonyms=False, harvest_full_continental_range=True).harvest()
            self.assertIn("MONT_AUREA_WEST", set(df_full["catalogNumber"]))

        def _fake_dups(**kw):
            if "typeStatus" in kw:
                return {"results": [], "count": 0}
            return {"results": [
                _occ(9101, "Packera dubia", "North Carolina", 35.9, -79.0, "NCU_PRIMARY_777", "NCU", year=2021, month=5, day=1, recordedBy="J. B. Fuller", recordNumber="777"),
                _occ(9102, "Packera dubia", "North Carolina", 35.9, -79.0, "GA_SECONDARY_777", "GA", year=2021, month=5, day=1, recordedBy="J. Brandon Fuller", recordNumber="#777"),
            ], "count": 2}

        with patch("scripts.core.harvester.occ.search", side_effect=_fake_dups):
            df_dedup = VoucherHarvester(taxa=["Packera dubia"], max_records_per_taxon=10, expand_synonyms=False).harvest()
        self.assertEqual((len(df_dedup), df_dedup.iloc[0]["catalogNumber"], df_dedup.iloc[0]["image_path"]),
                         (1, "NCU_PRIMARY_777", "data/raw_vouchers/NCU_PRIMARY_777.webp"))

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_p = Path(tmp_d)
            raw_dir = tmp_p / "data" / "raw_vouchers"
            raw_dir.mkdir(parents=True, exist_ok=True)
            jpg_file = raw_dir / "NCU_LEGACY_001.jpg"
            Image.new("RGB", (120, 160), color=(90, 140, 100)).save(jpg_file, format="JPEG")
            csv_file = tmp_p / "curated_vouchers.csv"
            pd.DataFrame([{"catalogNumber": "NCU_LEGACY_001", "image_path": "data/raw_vouchers/NCU_LEGACY_001.jpg"}]).to_csv(csv_file, index=False)
            self.assertEqual(migrate_existing_vouchers_to_webp(raw_dir, curated_csv=csv_file), 1)
            self.assertFalse(jpg_file.exists())
            webp_file = raw_dir / "NCU_LEGACY_001.webp"
            self.assertTrue(webp_file.is_file() and webp_file.stat().st_size > 0)
            self.assertEqual(pd.read_csv(csv_file).iloc[0]["image_path"], "data/raw_vouchers/NCU_LEGACY_001.webp")
            self.assertEqual(resolve_voucher_image_path("data/raw_vouchers/NCU_LEGACY_001.jpg", workspace_dir=tmp_p), webp_file)

    def test_cross_stage_cli_table_handoffs_in_main_and_run_pipeline(self):
        import main as root_main

        def _arg(cmd, flag):
            self.assertIn(flag, cmd, f"Missing {flag!r} in {cmd}")
            return cmd[cmd.index(flag) + 1]

        with tempfile.TemporaryDirectory() as tmp_d:
            tmp_run = Path(tmp_d) / "run_handoff_audit"
            tables_dir, figures_dir, contours_dir, reports_dir = (
                tmp_run / "data" / "tables", tmp_run / "outputs" / "figures", tmp_run / "data" / "contours", tmp_run / "outputs" / "reports"
            )
            for d in (tables_dir, figures_dir, contours_dir):
                d.mkdir(parents=True, exist_ok=True)
            (contours_dir / "NCU001_leaf1.csv").write_text("x,y\n0,0\n1,1\n", encoding="utf-8")
            cfg_scoped = root_main.PipelineConfig.from_yaml().with_run_dir(tmp_run)
            parser = root_main.build_parser()

            with patch.dict(os.environ, {"PLANTMATICS_RUN_DIR": "", "PACKERA_RUN_DIR": ""}, clear=False), \
                 patch.object(root_main.shutil, "which", return_value="/usr/bin/Rscript"), \
                 patch.object(root_main, "verify_file_exists"), patch.object(root_main, "verify_dir_has_files"), \
                 patch.object(root_main.subprocess, "run") as m_morph:
                root_main.run_morphometrics(parser.parse_args(["morphometrics", "--focal-taxon", "Packera aurea", "--intraspecific-mode"]), cfg_scoped)
                self.assertEqual(m_morph.call_count, 2)
                c4 = m_morph.call_args_list[1][0][0]
            self.assertTrue(any("04_gmm_morphotools.R" in t for t in c4) and "--intraspecific-mode" in c4)
            self.assertEqual(_arg(c4, "--reproductive"), str(tables_dir / "voucher_reproductive_metrics.csv"))
            self.assertEqual(_arg(c4, "--allometry-report"), str(tables_dir / "allometry_permanova_summary.csv"))
            self.assertEqual(_arg(c4, "--allometry-pairwise"), str(tables_dir / "allometry_pairwise_slopes.csv"))
            self.assertEqual(_arg(c4, "--allometry-plot"), str(figures_dir / "fig04a_foliar_allometry_audit.png"))
            self.assertEqual(_arg(c4, "--output-batch-audit"), str(tables_dir / "batch_variance_audit.csv"))
            self.assertEqual(_arg(c4, "--focal-taxon"), "Packera aurea")

            with patch.dict(os.environ, {"PLANTMATICS_RUN_DIR": "", "PACKERA_RUN_DIR": ""}, clear=False), \
                 patch.object(root_main.shutil, "which", return_value="/usr/bin/Rscript"), \
                 patch.object(root_main, "verify_file_exists"), patch.object(root_main.subprocess, "run") as m_syn:
                root_main.run_synthesis(parser.parse_args(["synthesis", "--focal-taxon", "Packera aurea", "--intraspecific-mode"]), cfg_scoped)
                self.assertEqual(m_syn.call_count, 2)
                c5, c7 = m_syn.call_args_list[0][0][0], m_syn.call_args_list[1][0][0]
            self.assertTrue(any("05_multimodal_spatial_rf.R" in t for t in c5) and "--intraspecific-mode" in c5)
            self.assertEqual(_arg(c5, "--pheno-states"), str(tables_dir / "voucher_phenological_states.csv"))
            self.assertEqual(_arg(c5, "--ssurgo-table"), str(tables_dir / "ssurgo_edaphic_validation.csv"))
            self.assertEqual(_arg(c5, "--contingency-table"), str(reports_dir / "micro_edaphic_outcrop_contingency.csv"))
            self.assertEqual(_arg(c5, "--pheno-anomalies"), str(tables_dir / "phenological_anomalies.csv"))
            self.assertEqual(_arg(c5, "--pheno-summary"), str(reports_dir / "phenological_anomaly_summary.csv"))
            self.assertEqual(_arg(c5, "--pheno-plot"), str(figures_dir / "fig05b_hopkins_circular_phenology.png"))
            self.assertEqual(_arg(c5, "--focal-taxon"), "Packera aurea")

            self.assertTrue(any("07_triage_dashboard_synthesis.R" in t for t in c7) and "--intraspecific-mode" in c7)
            self.assertEqual(_arg(c7, "--harmonics"), str(tables_dir / "leaf_efa_harmonics.csv"))
            self.assertEqual(_arg(c7, "--output-queue"), str(tables_dir / "triage_queue.csv"))
            self.assertEqual(_arg(c7, "--output-html"), str(reports_dir / "Triage_Dashboard_Interactive.html"))
            self.assertEqual(_arg(c7, "--output-complexes"), str(reports_dir / "empirical_taxon_complexes.csv"))
            self.assertEqual(_arg(c7, "--output-affinity"), str(reports_dir / "pairwise_taxon_affinity_matrix.csv"))
            self.assertEqual(_arg(c7, "--output-neighbors"), str(reports_dir / "focal_auto_neighbors.txt"))
            self.assertEqual(_arg(c7, "--output-complex-plot"), str(figures_dir / "fig07b_taxon_complex_delimitation_network.png"))

        run_sh = Path(__file__).resolve().parents[2] / "run_pipeline.sh"
        sh_text = run_sh.read_text(encoding="utf-8")
        pos_s5, pos_s6, pos_s7 = sh_text.index("scripts/analysis/05_multimodal_spatial_rf.R"), sh_text.index("scripts/data_prep/06_ingest_genetic_data.py"), sh_text.index("scripts/analysis/07_triage_dashboard_synthesis.R")
        self.assertTrue(pos_s5 < pos_s6 < pos_s7)
        s7_blk = sh_text[pos_s7:]
        for tok in ('--multimodal-flags "${RUN_DIR}/data/tables/multimodal_conflict_flags.csv"', '--output-complexes "${RUN_DIR}/outputs/reports/empirical_taxon_complexes.csv"', '--output-complex-plot "${RUN_DIR}/outputs/figures/fig07b_taxon_complex_delimitation_network.png"'):
            self.assertIn(tok, s7_blk)
        proc = subprocess.run(["bash", "-n", str(run_sh)], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, f"bash -n run_pipeline.sh failed: {proc.stderr}")


if __name__ == "__main__":
    unittest.main()
