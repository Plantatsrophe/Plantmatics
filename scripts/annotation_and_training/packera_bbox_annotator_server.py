#!/usr/bin/env python3
"""
Lightweight local HTTP server for click-based whole-sheet YOLO bounding-box annotation.

Usage:
  .venv/bin/python scripts/annotation_and_training/packera_bbox_annotator_server.py \
      --pool-dir data/annotations/packera_det_r4_batch1 --port 8765
"""

from __future__ import annotations

import argparse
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

HTML_PATH = Path(__file__).resolve().parent / "packera_bbox_annotator.html"
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_det_r4_batch1"


def _parse_yolo_file(path: Path) -> List[Dict[str, Any]]:
    boxes: List[Dict[str, Any]] = []
    if not path.is_file():
        return boxes
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) < 5:
            continue
        try:
            cid = int(float(parts[0]))
            cx, cy, bw, bh = (float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4]))
        except ValueError:
            continue
        x1 = max(0.0, min(1.0, cx - 0.5 * bw))
        y1 = max(0.0, min(1.0, cy - 0.5 * bh))
        x2 = max(0.0, min(1.0, cx + 0.5 * bw))
        y2 = max(0.0, min(1.0, cy + 0.5 * bh))
        if x2 - x1 >= 0.002 and y2 - y1 >= 0.002:
            boxes.append({"cls": cid, "x1": round(x1, 6), "y1": round(y1, 6), "x2": round(x2, 6), "y2": round(y2, 6)})
    return boxes


def _write_yolo_atomic(path: Path, boxes: List[Dict[str, Any]]) -> Tuple[int, int]:
    lines: List[str] = []
    lw_n, lp_n = 0, 0
    for b in boxes:
        cid = int(b["cls"])
        x1 = max(0.0, min(1.0, float(b["x1"])))
        y1 = max(0.0, min(1.0, float(b["y1"])))
        x2 = max(0.0, min(1.0, float(b["x2"])))
        y2 = max(0.0, min(1.0, float(b["y2"])))
        if x2 < x1:
            x1, x2 = x2, x1
        if y2 < y1:
            y1, y2 = y2, y1
        bw, bh = x2 - x1, y2 - y1
        if bw < 0.002 or bh < 0.002:
            continue
        cx, cy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
        lines.append(f"{cid} {cx:.6f} {cy:.6f} {bw:.6f} {bh:.6f}")
        if cid == 0:
            lw_n += 1
        elif cid == 1:
            lp_n += 1
    tmp = path.with_suffix(".tmp")
    tmp.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    os.replace(tmp, path)
    return lw_n, lp_n


class AnnotatorStore:
    """Thread-safe file store for manifest, images, initial Round 2 labels, and verified labels."""

    def __init__(self, pool_dir: Path) -> None:
        self.pool_dir = pool_dir.resolve()
        self.manifest_path = self.pool_dir / "manifest.json"
        self.img_dir = self.pool_dir / "images"
        self.r2_dir = self.pool_dir / "labels_r2_init"
        self.ver_dir = self.pool_dir / "labels_verified"
        self.ver_dir.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self._sync_statuses()

    def _sync_statuses(self) -> None:
        for s in self._manifest.get("sheets", []):
            stem = s["stem"]
            ver_p = self.ver_dir / f"{stem}.txt"
            if s.get("status") != "skipped" and ver_p.is_file():
                s["status"] = "verified"

    def _save_manifest_locked(self) -> None:
        tmp = self.manifest_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self._manifest, indent=2), encoding="utf-8")
        os.replace(tmp, self.manifest_path)

    def get_manifest(self) -> Dict[str, Any]:
        with self._lock:
            return json.loads(json.dumps(self._manifest))

    def get_image_bytes(self, stem: str) -> bytes | None:
        safe = Path(stem).name
        p = self.img_dir / f"{safe}.jpg"
        return p.read_bytes() if p.is_file() else None

    def get_labels(self, stem: str) -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            ver_p = self.ver_dir / f"{safe}.txt"
            r2_p = self.r2_dir / f"{safe}.txt"
            status = "pending"
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    status = s.get("status", "pending")
                    break
            src = ver_p if ver_p.is_file() else r2_p
            return {
                "stem": safe,
                "status": status,
                "source": "verified" if ver_p.is_file() else "r2_init",
                "boxes": _parse_yolo_file(src),
            }

    def save_labels(self, stem: str, boxes: List[Dict[str, Any]], status: str = "verified") -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            ver_p = self.ver_dir / f"{safe}.txt"
            lw_n, lp_n = _write_yolo_atomic(ver_p, boxes)
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    s["status"] = status
                    s["verified_lw"] = lw_n
                    s["verified_lp"] = lp_n
                    break
            self._save_manifest_locked()
            return {"ok": True, "stem": safe, "status": status, "verified_lw": lw_n, "verified_lp": lp_n}

    def reset_labels(self, stem: str) -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            ver_p = self.ver_dir / f"{safe}.txt"
            if ver_p.is_file():
                ver_p.unlink()
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    s["status"] = "pending"
                    s.pop("verified_lw", None)
                    s.pop("verified_lp", None)
                    break
            self._save_manifest_locked()
            return {"ok": True, "stem": safe, "boxes": _parse_yolo_file(self.r2_dir / f"{safe}.txt")}


def make_handler(store: AnnotatorStore) -> type[BaseHTTPRequestHandler]:
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            return

        def _send_json(self, obj: Any, code: int = 200) -> None:
            data = json.dumps(obj).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(data)

        def do_GET(self) -> None:
            path = urlparse(self.path).path
            if path in ("/", "/index.html"):
                body = HTML_PATH.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(body)))
                self.send_header("Cache-Control", "no-store")
                self.end_headers()
                self.wfile.write(body)
                return
            if path == "/api/manifest":
                self._send_json(store.get_manifest())
                return
            if path.startswith("/api/image/"):
                stem = unquote(path[len("/api/image/") :])
                img = store.get_image_bytes(stem)
                if img is None:
                    self._send_json({"error": "not found"}, 404)
                    return
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "image/jpeg")
                self.send_header("Content-Length", str(len(img)))
                self.send_header("Cache-Control", "max-age=3600")
                self.end_headers()
                self.wfile.write(img)
                return
            if path.startswith("/api/labels/"):
                stem = unquote(path[len("/api/labels/") :])
                self._send_json(store.get_labels(stem))
                return
            self._send_json({"error": "unknown endpoint"}, 404)

        def do_POST(self) -> None:
            path = urlparse(self.path).path
            length = int(self.headers.get("Content-Length", "0") or 0)
            payload = json.loads(self.rfile.read(length).decode("utf-8")) if length > 0 else {}
            if path.startswith("/api/labels/"):
                stem = unquote(path[len("/api/labels/") :])
                res = store.save_labels(stem, payload.get("boxes", []), status=str(payload.get("status", "verified")))
                self._send_json(res)
                return
            if path.startswith("/api/reset/"):
                stem = unquote(path[len("/api/reset/") :])
                self._send_json(store.reset_labels(stem))
                return
            self._send_json({"error": "unknown endpoint"}, 404)

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run local whole-sheet Packera YOLO click-annotator.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    args = ap.parse_args()
    store = AnnotatorStore(args.pool_dir)
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(store))
    print(f"Packera Click-Annotator ready at http://{args.host}:{args.port}/ (pool={args.pool_dir})", flush=True)
    srv.serve_forever()


if __name__ == "__main__":
    main()
