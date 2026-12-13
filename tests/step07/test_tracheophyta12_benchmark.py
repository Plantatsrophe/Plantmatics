"""Phase 6 Tracheophyta-12 empirical benchmark, 12-clade .pmplugin hub, and 1-vs-N determinism tests."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from plantmatics.core.config.bauplan_registry import CANONICAL_BAUPLAN_IDS
from plantmatics.gui_backend.sidecar_plugin_service import list_community_pmplugin_hub
from plantmatics.synthesis.adaptive.tracheophyta12_benchmark import (
    TRACHEOPHYTA12_COHORTS,
    run_tracheophyta12_benchmark,
)


class TestTracheophyta12Benchmark(unittest.TestCase):
    def test_hub_and_benchmark_cover_all_twelve_bauplans(self) -> None:
        hub = list_community_pmplugin_hub()
        self.assertGreaterEqual(len(hub), 12)
        hub_bauplans = {str(item["bauplan_id"]) for item in hub}
        self.assertEqual(set(CANONICAL_BAUPLAN_IDS), hub_bauplans & set(CANONICAL_BAUPLAN_IDS))
        for item in hub:
            self.assertTrue(item["four_gate_verified"])
            self.assertGreaterEqual(float(item["gate_scores"]["icc"]), 0.85)
            self.assertGreaterEqual(float(item["gate_scores"]["mean_iou"]), 0.80)
            self.assertGreaterEqual(float(item["gate_scores"]["oof_r"]), 0.80)
            self.assertLessEqual(float(item["gate_scores"]["scale_drift_pct"]), 5.0)

        bench_bauplans = [c["bauplan_id"] for c in TRACHEOPHYTA12_COHORTS]
        self.assertEqual(set(bench_bauplans), set(CANONICAL_BAUPLAN_IDS))
        self.assertEqual(len(bench_bauplans), 12)

    def test_tracheophyta12_all_gates_false_split_controls_and_artifacts(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_dir = Path(td) / "t12_out"
            rep_4 = run_tracheophyta12_benchmark(
                output_dir=out_dir,
                export_artifacts=True,
                max_workers=4,
            )
            rep_1 = run_tracheophyta12_benchmark(
                output_dir=None,
                export_artifacts=False,
                max_workers=1,
            )

            self.assertTrue(rep_4["all_clades_passed"])
            self.assertEqual(rep_4["n_clades"], 12)
            self.assertEqual(rep_4["n_passed"], 12)
            self.assertEqual(rep_4["false_split_count"], 0)
            self.assertEqual(rep_4["hub_bauplan_coverage"], 12)

            # Bit-exact 1-vs-N determinism across all deterministic scientific metrics
            for r1, r4 in zip(rep_1["results"], rep_4["results"]):
                self.assertEqual(r1["clade_id"], r4["clade_id"])
                self.assertEqual(r1["gate1_icc"], r4["gate1_icc"])
                self.assertEqual(r1["gate2_iou"], r4["gate2_iou"])
                self.assertEqual(r1["gate3_oof_r"], r4["gate3_oof_r"])
                self.assertEqual(r1["gate4_drift_pct"], r4["gate4_drift_pct"])
                self.assertEqual(r1["positive_rank"], r4["positive_rank"])
                self.assertEqual(r1["negative_rank"], r4["negative_rank"])
                self.assertTrue(r4["pmplugin_verified"])
                self.assertTrue(r4["rocrate_verified"])

            # Verify Carex holocentric dysploid bypass & non-CONUS COG routing
            by_id = {r["clade_id"]: r for r in rep_4["results"]}
            self.assertTrue(by_id["t12_05_carex_graminoid"]["holocentric_bypass"])
            self.assertEqual(by_id["t12_03_eucalyptus_woody"]["env_region"], "Global_COG")
            self.assertEqual(by_id["t12_01_packera_rosette"]["env_region"], "CONUS")

            # Verify report JSON, scorecard Markdown, 12 .pmplugin bundles, and 12 .plantmatics RO-Crates
            self.assertTrue((out_dir / "tracheophyta12_benchmark_report.json").is_file())
            self.assertTrue((out_dir / "tracheophyta12_scorecard.md").is_file())
            self.assertEqual(len(list((out_dir / "artifacts" / "pmplugins").glob("*.pmplugin"))), 12)
            self.assertEqual(len(list((out_dir / "artifacts" / "rocrates").glob("*.plantmatics"))), 12)
            parsed = json.loads((out_dir / "tracheophyta12_benchmark_report.json").read_text(encoding="utf-8"))
            self.assertTrue(parsed["all_clades_passed"])


if __name__ == "__main__":
    unittest.main()
