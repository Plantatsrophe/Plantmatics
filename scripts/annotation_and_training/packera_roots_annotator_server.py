#!/usr/bin/env python3
"""
Local HTTP Server for Priority 4 Model C Underground Habit Annotator
(`packera_roots_annotator_server.py`).

Serves `packera_roots_annotator.html` plus full-res underground habit crops,
crown close-up zooms, and full-sheet context thumbnails, persisting labels
atomically to `labels_verified/<item_id>.json`.
"""

from __future__ import annotations

import argparse
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import mimetypes
from pathlib import Path
import threading
import time
from typing import Any, Dict
from urllib.parse import urlparse

PROJECT_ROOT = Path(__file__).resolve().parents[2]
HTML_PATH = Path(__file__).resolve().parent / "packera_roots_annotator.html"
DEFAULT_POOL_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_roots_model_c_batch1"
VALID_HABITS = frozenset({"stoloniferous", "creeping_rhizome", "erect_caudex_fibrous", "annual_taproot", "cut_absent"})

_WRITE_LOCK = threading.Lock()


def _load_verified_map(pool_dir: Path) -> Dict[str, Dict[str, Any]]:
    vdir = pool_dir / "labels_verified"
    out: Dict[str, Dict[str, Any]] = {}
    if not vdir.is_dir():
        return out
    for fp in sorted(vdir.glob("*.json")):
        try:
            out[fp.stem] = json.loads(fp.read_text(encoding="utf-8"))
        except Exception:
            continue
    return out


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    tmp = path.with_suffix(f".{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def make_handler(pool_dir: Path):
    manifest_p = pool_dir / "manifest.json"
    if not manifest_p.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_p}")
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    items = list(manifest.get("items") or [])
    items_by_id = {str(it["item_id"]): it for it in items}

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

        def _send_file(self, path: Path, content_type: str | None = None) -> None:
            if not path.is_file():
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            data = path.read_bytes()
            ctype = content_type or mimetypes.guess_type(str(path))[0] or "application/octet-stream"
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "max-age=300" if ctype.startswith("image/") else "no-store")
            self.end_headers()
            self.wfile.write(data)

        def do_GET(self) -> None:
            route = urlparse(self.path).path
            if route in ("/", "/index.html"):
                self._send_file(HTML_PATH, "text/html; charset=utf-8")
                return
            if route == "/api/pool":
                self._send_json({
                    "batch": manifest.get("batch"),
                    "n_total": len(items),
                    "n_unique_institutions": manifest.get("n_unique_institutions", 0),
                    "items": items,
                    "verified": _load_verified_map(pool_dir),
                })
                return
            if route.startswith("/assets/"):
                rel = route[len("/assets/") :].lstrip("/")
                if ".." in Path(rel).parts:
                    self.send_error(HTTPStatus.FORBIDDEN)
                    return
                self._send_file(pool_dir / rel)
                return
            self.send_error(HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:
            if urlparse(self.path).path != "/api/save":
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            body = self.rfile.read(int(self.headers.get("Content-Length", "0")))
            try:
                req = json.loads(body.decode("utf-8"))
            except Exception:
                self._send_json({"ok": False, "error": "invalid json"}, HTTPStatus.BAD_REQUEST)
                return
            item_id = str(req.get("item_id") or "").strip()
            habit = str(req.get("habit") or "").strip()
            if item_id not in items_by_id or habit not in VALID_HABITS:
                self._send_json({"ok": False, "error": "invalid item_id or habit"}, HTTPStatus.BAD_REQUEST)
                return
            meta = items_by_id[item_id]
            out_rec = {
                "item_id": item_id,
                "catalogNumber": meta["catalogNumber"],
                "species": meta["species"],
                "institutionCode": meta["institutionCode"],
                "habit": habit,
                "saved_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            }
            with _WRITE_LOCK:
                vdir = pool_dir / "labels_verified"
                vdir.mkdir(parents=True, exist_ok=True)
                _atomic_write_json(vdir / f"{item_id}.json", out_rec)
            self._send_json({"ok": True, "record": out_rec})

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Priority 4 Model C underground habit annotator server.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL_DIR)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8771)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(args.pool_dir))
    print(f"Model C Underground Habit Annotator running at http://{args.host}:{args.port}/ (pool: {args.pool_dir})", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
