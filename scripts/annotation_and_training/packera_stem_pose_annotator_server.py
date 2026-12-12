#!/usr/bin/env python3
"""
Lightweight local HTTP server for Priority 2 (Option A) Whole-Sheet Packera
Stem Polyline Pose annotation (`stem_intact`, `stem_cut`, 16 uniform arc-length
spine keypoints `stem_base -> apex_head`).

Persists both human control-vertex JSON (`labels_verified/<stem>.json`) and
training-ready Ultralytics YOLO26-pose labels (`labels_verified/<stem>.txt`)
atomically on every save.

Usage:
  .venv/bin/python scripts/annotation_and_training/packera_stem_pose_annotator_server.py \
      --pool-dir data/annotations/packera_stem_pose_batch1 --port 8769
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import os
import sys
import threading
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Tuple
from urllib.parse import unquote, urlparse

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.annotation_and_training.stage_packera_stem_pose_pool import (
    N_SPINE_KPTS,
    STEM_CLASSES,
    polyline_metrics_cm,
    resample_polyline_uniform,
)

HTML_PATH = Path(__file__).resolve().parent / "packera_stem_pose_annotator.html"
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_stem_pose_batch1"


def _compute_pose_bbox(kpts16: List[List[float]]) -> Tuple[float, float, float, float]:
    xs = [float(p[0]) for p in kpts16]
    ys = [float(p[1]) for p in kpts16]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    pad_x = max(0.022, 0.04 * (xmax - xmin))
    pad_y = max(0.018, 0.03 * (ymax - ymin))
    x1 = max(0.0, xmin - pad_x)
    y1 = max(0.0, ymin - pad_y)
    x2 = min(1.0, xmax + pad_x)
    y2 = min(1.0, ymax + pad_y)
    return round(x1, 6), round(y1, 6), round(x2, 6), round(y2, 6)


def _format_yolo_pose_lines(stems_enriched: List[Dict[str, Any]]) -> str:
    lines: List[str] = []
    for st in stems_enriched:
        kpts16 = st.get("kpts16") or []
        if len(kpts16) != N_SPINE_KPTS:
            continue
        x1, y1, x2, y2 = st["bbox"]
        bw, bh = max(0.004, x2 - x1), max(0.004, y2 - y1)
        cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        toks = [f"{int(st['cls'])}", f"{cx:.6f}", f"{cy:.6f}", f"{bw:.6f}", f"{bh:.6f}"]
        for kx, ky in kpts16:
            toks.extend([f"{float(kx):.6f}", f"{float(ky):.6f}", "2"])
        lines.append(" ".join(toks))
    return "\n".join(lines) + ("\n" if lines else "")


def _atomic_write(path: Path, text: str) -> None:
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


class StemPoseStore:
    """Thread-safe atomic file store for whole-sheet stem polylines + YOLO26-pose labels."""

    def __init__(self, pool_dir: Path) -> None:
        self.pool_dir = pool_dir.resolve()
        self.manifest_path = self.pool_dir / "manifest.json"
        self.img_dir = self.pool_dir / "images"
        self.draft_dir = self.pool_dir / "labels_draft"
        self.meta_dir = self.pool_dir / "labels_meta"
        self.ver_dir = self.pool_dir / "labels_verified"
        self.ver_dir.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self._sheet_by_stem = {s["stem"]: s for s in self._manifest.get("sheets", [])}
        self._sync_statuses()

    def _sync_statuses(self) -> None:
        for s in self._manifest.get("sheets", []):
            vp = self.ver_dir / f"{s['stem']}.json"
            if s.get("status") != "skipped" and vp.is_file():
                s["status"] = "verified"

    def _save_manifest_locked(self) -> None:
        _atomic_write(self.manifest_path, json.dumps(self._manifest, indent=2))

    def get_manifest(self) -> Dict[str, Any]:
        with self._lock:
            return json.loads(json.dumps(self._manifest))

    def get_image_bytes(self, stem: str) -> bytes | None:
        safe = Path(stem).name
        p = self.img_dir / f"{safe}.jpg"
        return p.read_bytes() if p.is_file() else None

    def get_sheet_data(self, stem: str) -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            info = self._sheet_by_stem.get(safe, {})
            ver_j = self.ver_dir / f"{safe}.json"
            dr_j = self.draft_dir / f"{safe}.json"
            meta_j = self.meta_dir / f"{safe}.json"
            meta = json.loads(meta_j.read_text(encoding="utf-8")) if meta_j.is_file() else {}
            if ver_j.is_file():
                rec = json.loads(ver_j.read_text(encoding="utf-8"))
                stems = list(rec.get("stems", []))
                src = "verified"
            elif dr_j.is_file():
                rec = json.loads(dr_j.read_text(encoding="utf-8"))
                stems = list(rec.get("stems", []))
                src = "auto_draft"
            else:
                stems = []
                src = "empty"
            return {
                "stem": safe,
                "status": info.get("status", "pending"),
                "source": src,
                "sheet_w_cm": info.get("sheet_w_cm"),
                "sheet_h_cm": info.get("sheet_h_cm"),
                "stems": stems,
                "ref_boxes": list(meta.get("ref_boxes", [])),
            }

    def save_stems(self, stem: str, raw_stems: List[Dict[str, Any]], status: str = "verified") -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            info = self._sheet_by_stem.get(safe)
            if info is None:
                raise ValueError(f"Unknown stem: {safe}")
            sw_cm, sh_cm = info.get("sheet_w_cm"), info.get("sheet_h_cm")
            enriched: List[Dict[str, Any]] = []
            cnt: Counter[int] = Counter()
            n_bent = 0
            for idx, st in enumerate(raw_stems, start=1):
                cid = 1 if int(st.get("cls", 0)) == 1 else 0
                pts_in = st.get("pts") or []
                clean_pts = [
                    [round(max(0.0, min(1.0, float(p[0]))), 6), round(max(0.0, min(1.0, float(p[1]))), 6)]
                    for p in pts_in
                    if isinstance(p, (list, tuple)) and len(p) >= 2
                ]
                if len(clean_pts) < 2:
                    continue
                kpts16 = resample_polyline_uniform(clean_pts, N_SPINE_KPTS)
                if len(kpts16) != N_SPINE_KPTS:
                    continue
                bbox = list(_compute_pose_bbox(kpts16))
                m = polyline_metrics_cm(clean_pts, sw_cm, sh_cm)
                if m["is_bent_stem"]:
                    n_bent += 1
                cnt[cid] += 1
                enriched.append({
                    "id": str(st.get("id") or f"s{idx}"),
                    "cls": cid,
                    "cls_name": STEM_CLASSES[cid],
                    "pts": clean_pts,
                    "kpts16": kpts16,
                    "bbox": bbox,
                    "source": "human",
                    **m,
                })

            payload_out = {
                "stem": safe,
                "species": info.get("species"),
                "catalogNumber": info.get("catalogNumber"),
                "status": status,
                "sheet_w_cm": sw_cm,
                "sheet_h_cm": sh_cm,
                "n_keypoints": N_SPINE_KPTS,
                "stems": enriched,
            }
            _atomic_write(self.ver_dir / f"{safe}.json", json.dumps(payload_out, indent=2))
            _atomic_write(self.ver_dir / f"{safe}.txt", _format_yolo_pose_lines(enriched))

            counts_d = {"intact": int(cnt[0]), "cut": int(cnt[1]), "bent": int(n_bent), "total": len(enriched)}
            info["status"] = status
            info["verified_counts"] = counts_d
            self._save_manifest_locked()
            return {"ok": True, "stem": safe, "status": status, "verified_counts": counts_d, "stems": enriched}

    def reset_to_draft(self, stem: str) -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            for ext in (".json", ".txt"):
                p = self.ver_dir / f"{safe}{ext}"
                if p.is_file():
                    p.unlink()
            info = self._sheet_by_stem.get(safe)
            if info is not None:
                info["status"] = "pending"
                info.pop("verified_counts", None)
                self._save_manifest_locked()
            dr_j = self.draft_dir / f"{safe}.json"
            stems = json.loads(dr_j.read_text(encoding="utf-8")).get("stems", []) if dr_j.is_file() else []
            return {"ok": True, "stem": safe, "status": "pending", "stems": stems}


def make_handler(store: StemPoseStore):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            return

        def _send_json(self, obj: Any, status: int = HTTPStatus.OK) -> None:
            raw = json.dumps(obj).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(raw)

        def do_GET(self) -> None:
            path = urlparse(self.path).path
            if path in ("/", "/index.html"):
                html = HTML_PATH.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(html)))
                self.send_header("Cache-Control", "no-store")
                self.end_headers()
                self.wfile.write(html)
                return
            if path == "/api/manifest":
                self._send_json(store.get_manifest())
                return
            if path.startswith("/api/image/"):
                stem = unquote(path[len("/api/image/"):])
                data = store.get_image_bytes(stem)
                if data is None:
                    self.send_error(HTTPStatus.NOT_FOUND, "Image not found")
                    return
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "image/jpeg")
                self.send_header("Content-Length", str(len(data)))
                self.send_header("Cache-Control", "max-age=3600")
                self.end_headers()
                self.wfile.write(data)
                return
            if path.startswith("/api/stems/"):
                stem = unquote(path[len("/api/stems/"):])
                self._send_json(store.get_sheet_data(stem))
                return
            self.send_error(HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:
            path = urlparse(self.path).path
            length = int(self.headers.get("Content-Length", "0") or 0)
            body = json.loads(self.rfile.read(length).decode("utf-8")) if length > 0 else {}
            try:
                if path.startswith("/api/stems/"):
                    stem = unquote(path[len("/api/stems/"):])
                    out = store.save_stems(stem, body.get("stems", []), status=str(body.get("status", "verified")))
                    self._send_json(out)
                    return
                if path.startswith("/api/reset/"):
                    stem = unquote(path[len("/api/reset/"):])
                    self._send_json(store.reset_to_draft(stem))
                    return
            except ValueError as exc:
                self._send_json({"ok": False, "error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            self.send_error(HTTPStatus.NOT_FOUND)

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Priority 2 Whole-Sheet Stem Polyline Pose annotator server.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8769)
    args = ap.parse_args()

    store = StemPoseStore(args.pool_dir)
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(store))
    print(f"Packera Stem Polyline Pose Annotator running at http://{args.host}:{args.port} (pool={args.pool_dir})", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
