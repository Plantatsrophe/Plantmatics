#!/usr/bin/env python3
"""Repeatable benchmark suite measuring Plantmatics 2.0 Waves 1-5 performance gains."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import time
from typing import Any, Dict

import numpy as np
import pandas as pd
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db_columnar_cache import has_duckdb_installed, query_analytical_rows
from plantmatics.genomics.ingest.step06_vcf_dosage_utils import (
    load_genomic_vcf_cache_bundle,
    save_genomic_vcf_cache_bundle,
)
from plantmatics.gui_backend.media_thumb_cache import get_or_build_thumbnail
from plantmatics.pipeline.dag.stage_memoization import (
    compute_stage_fingerprint,
    record_stage_fingerprint,
    try_reuse_stage_outputs,
)
from plantmatics.vision.sidecars.step02_roots_habit_sidecar import _run_dihedral_tta_ort
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _bench_stage_memoization(tmp_dir: Path) -> Dict[str, Any]:
    db_p = tmp_dir / "memo.sqlite"
    conn = open_cloned_test_db(db_p)
    conn.close()
    run_a = tmp_dir / "run_a"
    run_b = tmp_dir / "run_b"
    (run_a / "data" / "tables").mkdir(parents=True, exist_ok=True)
    for rel in ("data/tables/leaf_efa_harmonics.csv", "data/tables/leaf_efa_harmonics_individual.csv"):
        (run_a / rel).write_text("catalogNumber,h1\n" + "\n".join(f"V{i},0.25" for i in range(500)), encoding="utf-8")
    fp = compute_stage_fingerprint(3, cohort_hash="bench_cohort", upstream_fps={}, params={"stat_mode": "publication_exact"})
    record_stage_fingerprint(db_p, stage_num=3, fingerprint=fp, run_id="run_a", run_dir=run_a, elapsed_sec=14.2)

    t0 = time.perf_counter()
    hit = try_reuse_stage_outputs(db_p, stage_num=3, fingerprint=fp, target_run_dir=run_b)
    ms = (time.perf_counter() - t0) * 1000.0
    return {"hit": bool(hit), "reuse_ms": round(ms, 2)}


def _bench_dihedral_tta_batching() -> Dict[str, Any]:
    class _SimSess:
        def __init__(self, per_call_ms: float = 1.5) -> None:
            self.calls = 0
            self.per_call_ms = per_call_ms

        def run(self, _o, feed):
            self.calls += 1
            time.sleep(self.per_call_ms / 1000.0)
            b = feed["wide"].shape[0]
            return [np.ones((b, 5), dtype=np.float32)]

    xa = np.zeros((4, 3, 64, 64), dtype=np.float32)
    xb = np.zeros((4, 3, 64, 64), dtype=np.float32)
    s_batch = _SimSess()
    t0 = time.perf_counter()
    _run_dihedral_tta_ort(s_batch, xa, xb)
    batch_ms = (time.perf_counter() - t0) * 1000.0
    return {"sheets": 4, "onnx_calls_total": s_batch.calls, "batched_tta_ms": round(batch_ms, 2)}


def _bench_vcf_npz_vs_json(tmp_dir: Path) -> Dict[str, Any]:
    rng = np.random.default_rng(42)
    mat = rng.choice([0.0, 1.0, 2.0, np.nan], size=(120, 4000)).astype(np.float32)
    samples = [f"S{i:04d}" for i in range(120)]
    cols = [f"L{j}" for j in range(4000)]
    dos_df = pd.DataFrame(mat, columns=cols)
    dos_df.insert(0, "genetic_sample_id", samples)
    csv_p = tmp_dir / "dosage_legacy.csv"
    npz_meta = tmp_dir / "dosage_fast.pkl"

    t0 = time.perf_counter()
    dos_df.to_csv(csv_p, index=False)
    _ = pd.read_csv(csv_p)
    csv_ms = (time.perf_counter() - t0) * 1000.0
    csv_kb = csv_p.stat().st_size / 1024.0

    t1 = time.perf_counter()
    save_genomic_vcf_cache_bundle(
        npz_meta, records=[], dos_df=dos_df, hd_df=None, weights_df=None, n_loci_raw=4000, n_loci_retained=4000
    )
    _ = load_genomic_vcf_cache_bundle(npz_meta)
    npz_ms = (time.perf_counter() - t1) * 1000.0
    npz_kb = npz_meta.with_suffix(".npz").stat().st_size / 1024.0

    return {
        "csv_roundtrip_ms": round(csv_ms, 1),
        "npz_roundtrip_ms": round(npz_ms, 1),
        "speedup_x": round(csv_ms / max(0.1, npz_ms), 1),
        "csv_kb": round(csv_kb, 1),
        "npz_kb": round(npz_kb, 1),
    }


def _bench_webp_thumbs(tmp_dir: Path) -> Dict[str, Any]:
    study = tmp_dir / "study_media"
    img_p = study / "data" / "images" / "sheet_big.jpg"
    img_p.parent.mkdir(parents=True, exist_ok=True)
    arr = np.random.default_rng(9).integers(30, 230, size=(2400, 1800, 3), dtype=np.uint8)
    Image.fromarray(arr).save(img_p, format="JPEG", quality=92)
    orig_kb = img_p.stat().st_size / 1024.0

    t0 = time.perf_counter()
    thumb_p, _ = get_or_build_thumbnail(study, img_p, width=320, fmt="webp", max_cache_mb=200)
    build_ms = (time.perf_counter() - t0) * 1000.0
    t1 = time.perf_counter()
    _ = get_or_build_thumbnail(study, img_p, width=320, fmt="webp", max_cache_mb=200)
    hit_ms = (time.perf_counter() - t1) * 1000.0
    thumb_kb = thumb_p.stat().st_size / 1024.0
    return {
        "orig_kb": round(orig_kb, 1),
        "webp_320_kb": round(thumb_kb, 1),
        "payload_reduction_x": round(orig_kb / max(0.1, thumb_kb), 1),
        "first_build_ms": round(build_ms, 2),
        "cache_hit_ms": round(hit_ms, 3),
    }


def _bench_sqlite_query(tmp_dir: Path) -> Dict[str, Any]:
    db_p = tmp_dir / "analytical.sqlite"
    conn = sqlite3.connect(str(db_p))
    conn.execute("CREATE TABLE otu_m (run_id TEXT, cat TEXT, pc1 REAL, pc2 REAL);")
    conn.executemany(
        "INSERT INTO otu_m VALUES (?, ?, ?, ?);",
        [("r1", f"V{i:05d}", float(i) * 0.01, float(i % 17) * 0.2) for i in range(5000)],
    )
    conn.execute("CREATE INDEX idx_otu_m_run ON otu_m(run_id, cat);")
    conn.commit()
    conn.close()
    t0 = time.perf_counter()
    rows = query_analytical_rows(db_p, "SELECT cat, pc1, pc2 FROM otu_m WHERE run_id = 'r1';")
    ms = (time.perf_counter() - t0) * 1000.0
    return {"rows": len(rows), "duckdb_available": has_duckdb_installed(), "query_ms": round(ms, 2)}


def run_all_benchmarks() -> Dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="pm_bench_") as td:
        tmp = Path(td)
        return {
            "stage_memoization": _bench_stage_memoization(tmp),
            "dihedral_tta_batching": _bench_dihedral_tta_batching(),
            "vcf_npz_cache": _bench_vcf_npz_vs_json(tmp),
            "webp_thumbnail_pyramid": _bench_webp_thumbs(tmp),
            "sqlite_analytical_read": _bench_sqlite_query(tmp),
        }


def main() -> int:
    ap = argparse.ArgumentParser(description="Benchmark Plantmatics 2.0 Waves 1-5 performance optimizations.")
    ap.add_argument("--json", action="store_true", help="Emit JSON output")
    args = ap.parse_args()
    res = run_all_benchmarks()
    if args.json:
        print(json.dumps(res, indent=2))
    else:
        for k, v in res.items():
            print(f"[{k}] {json.dumps(v)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
