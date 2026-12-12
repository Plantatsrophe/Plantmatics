#!/usr/bin/env python3
"""
Lightweight local HTTP server for 5-point Packera Model B capitulum
involucre & ray-tip landmark annotation.

Usage:
  .venv/bin/python scripts/annotation_and_training/packera_floral_pose_annotator_server.py \
      --pool-dir data/annotations/packera_floral_model_b --port 8767
"""

from __future__ import annotations

import argparse
import json
import os
import threading
import time
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict
from urllib.parse import unquote, urlparse

PROJECT_ROOT = Path(__file__).resolve().parents[2]
HTML_PATH = Path(__file__).resolve().parent / "packera_floral_pose_annotator.html"
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_b"


class PoseAnnotatorStore:
    """Thread-safe atomic JSON persistence for Model B 5-point landmark annotations."""

    def __init__(self, pool_dir: Path) -> None:
        self.pool_dir = pool_dir.resolve()
        self.manifest_path = self.pool_dir / "manifest.json"
        self.ann_path = self.pool_dir / "annotations.json"
        self.crop_dir = self.pool_dir / "crops"
        self.ctx_dir = self.pool_dir / "crops_context"
        self._lock = threading.Lock()
        self.manifest: Dict[str, Any] = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self.valid_items = {it["item_id"] for it in self.manifest.get("items", [])}
        self.annotations: Dict[str, Dict[str, Any]] = (
            json.loads(self.ann_path.read_text(encoding="utf-8")) if self.ann_path.is_file() else {}
        )

    def _save_unlocked(self) -> None:
        tmp = self.ann_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(self.annotations, indent=2, sort_keys=True), encoding="utf-8")
        os.replace(tmp, self.ann_path)

    def get_state(self) -> Dict[str, Any]:
        with self._lock:
            return {
                "schema_version": self.manifest.get("schema_version"),
                "landmarks": self.manifest.get("landmarks", []),
                "items": self.manifest.get("items", []),
                "annotations": dict(self.annotations),
            }

    def save_annotation(self, item_id: str, payload: Dict[str, Any]) -> Dict[str, Any]:
        if item_id not in self.valid_items:
            raise ValueError(f"Unknown item_id: {item_id}")
        rec = {
            "skip": bool(payload.get("skip", False)),
            "points": payload.get("points", {}),
            "ts": round(time.time(), 2),
        }
        with self._lock:
            self.annotations[item_id] = rec
            self._save_unlocked()
            n_done = sum(1 for v in self.annotations.values() if v.get("skip") or len(v.get("points", {})) >= 5)
            return {"ok": True, "item_id": item_id, "n_done": n_done}

    def clear_annotation(self, item_id: str) -> Dict[str, Any]:
        with self._lock:
            self.annotations.pop(item_id, None)
            self._save_unlocked()
            return {"ok": True, "item_id": item_id}

    def resolve_image(self, kind: str, filename: str) -> Path:
        base = self.crop_dir if kind == "crop" else self.ctx_dir
        safe = Path(filename).name
        target = (base / safe).resolve()
        if target.parent != base.resolve() or not target.is_file():
            raise FileNotFoundError(safe)
        return target


def make_handler(store: PoseAnnotatorStore):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            return

        def _send_json(self, payload: Dict[str, Any], status: int = HTTPStatus.OK) -> None:
            raw = json.dumps(payload).encode("utf-8")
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
            if path == "/api/state":
                self._send_json(store.get_state())
                return
            if path.startswith("/img/crop/") or path.startswith("/img/context/"):
                parts = path.strip("/").split("/", 2)
                kind, fname = parts[1], unquote(parts[2])
                try:
                    img_p = store.resolve_image(kind, fname)
                except FileNotFoundError:
                    self.send_error(HTTPStatus.NOT_FOUND, "Not found")
                    return
                raw = img_p.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "image/jpeg")
                self.send_header("Content-Length", str(len(raw)))
                self.send_header("Cache-Control", "public, max-age=3600")
                self.end_headers()
                self.wfile.write(raw)
                return
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")

        def do_POST(self) -> None:
            path = urlparse(self.path).path
            n_bytes = int(self.headers.get("Content-Length", "0") or "0")
            body = json.loads(self.rfile.read(n_bytes).decode("utf-8")) if n_bytes > 0 else {}
            try:
                if path == "/api/save":
                    self._send_json(store.save_annotation(str(body["item_id"]), body))
                    return
                if path == "/api/clear":
                    self._send_json(store.clear_annotation(str(body["item_id"])))
                    return
            except (KeyError, ValueError) as exc:
                self._send_json({"ok": False, "error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run local Packera Floral Model B 5-point landmark annotator.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8767)
    args = ap.parse_args()
    store = PoseAnnotatorStore(args.pool_dir)
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(store))
    print(f"Packera Floral Model B Pose Annotator running at http://{args.host}:{args.port}/ ({len(store.valid_items)} heads)", flush=True)
    srv.serve_forever()


if __name__ == "__main__":
    main()
