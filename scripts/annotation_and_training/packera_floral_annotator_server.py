#!/usr/bin/env python3
"""
Lightweight local HTTP server for 1-keystroke Packera Model A capitulum
phenophase & viewing-angle annotation.

Usage:
  .venv/bin/python scripts/annotation_and_training/packera_floral_annotator_server.py \
      --pool-dir data/annotations/packera_floral_model_a --port 8766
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
HTML_PATH = Path(__file__).resolve().parent / "packera_floral_annotator.html"
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_floral_model_a"


class FloralAnnotatorStore:
    """Thread-safe atomic JSON persistence for Model A labels."""

    def __init__(self, pool_dir: Path) -> None:
        self.pool_dir = pool_dir.resolve()
        self.manifest_path = self.pool_dir / "manifest.json"
        self.labels_path = self.pool_dir / "labels.json"
        self.tight_dir = self.pool_dir / "crops_tight"
        self.ctx_dir = self.pool_dir / "crops_context"
        self._lock = threading.Lock()
        self.manifest: Dict[str, Any] = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self.valid_classes = {c["id"] for c in self.manifest.get("classes", [])}
        self.valid_items = {it["item_id"] for it in self.manifest.get("items", [])}
        if self.labels_path.is_file():
            self.labels: Dict[str, Dict[str, Any]] = json.loads(self.labels_path.read_text(encoding="utf-8"))
        else:
            self.labels = {}

    def _save_unlocked(self) -> None:
        tmp = self.labels_path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(self.labels, indent=2, sort_keys=True), encoding="utf-8")
        os.replace(tmp, self.labels_path)

    def get_state(self) -> Dict[str, Any]:
        with self._lock:
            return {
                "schema_version": self.manifest.get("schema_version"),
                "classes": self.manifest.get("classes", []),
                "items": self.manifest.get("items", []),
                "labels": dict(self.labels),
            }

    def set_label(self, item_id: str, label: str) -> Dict[str, Any]:
        if item_id not in self.valid_items:
            raise ValueError(f"Unknown item_id: {item_id}")
        if label not in self.valid_classes:
            raise ValueError(f"Unknown label: {label}")
        with self._lock:
            self.labels[item_id] = {"label": label, "ts": round(time.time(), 2)}
            self._save_unlocked()
            return {"ok": True, "item_id": item_id, "label": label, "n_labeled": len(self.labels)}

    def clear_label(self, item_id: str) -> Dict[str, Any]:
        with self._lock:
            self.labels.pop(item_id, None)
            self._save_unlocked()
            return {"ok": True, "item_id": item_id, "n_labeled": len(self.labels)}

    def resolve_image(self, kind: str, filename: str) -> Path:
        base = self.tight_dir if kind == "tight" else self.ctx_dir
        safe_name = Path(filename).name
        target = (base / safe_name).resolve()
        if target.parent != base.resolve() or not target.is_file():
            raise FileNotFoundError(safe_name)
        return target


def make_handler(store: FloralAnnotatorStore):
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
            if path.startswith("/img/tight/") or path.startswith("/img/context/"):
                parts = path.strip("/").split("/", 2)
                kind, fname = parts[1], unquote(parts[2])
                try:
                    img_path = store.resolve_image(kind, fname)
                except FileNotFoundError:
                    self.send_error(HTTPStatus.NOT_FOUND, "Image not found")
                    return
                raw = img_path.read_bytes()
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
                if path == "/api/label":
                    res = store.set_label(str(body["item_id"]), str(body["label"]))
                    self._send_json(res)
                    return
                if path == "/api/unlabel":
                    res = store.clear_label(str(body["item_id"]))
                    self._send_json(res)
                    return
            except (KeyError, ValueError) as exc:
                self._send_json({"ok": False, "error": str(exc)}, status=HTTPStatus.BAD_REQUEST)
                return
            self.send_error(HTTPStatus.NOT_FOUND, "Not found")

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run local Packera Floral Model A 1-keystroke annotator.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8766)
    args = ap.parse_args()
    store = FloralAnnotatorStore(args.pool_dir)
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(store))
    print(f"Packera Floral Model A Annotator running at http://{args.host}:{args.port}/ ({len(store.valid_items)} items, {len(store.labels)} labeled)", flush=True)
    srv.serve_forever()


if __name__ == "__main__":
    main()
