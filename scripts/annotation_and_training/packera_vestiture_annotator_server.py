#!/usr/bin/env python3
"""
Local HTTP Server for Priority 3 Model D Foliar Vestiture, Adaxial/Abaxial
Surface & Basal-Axil Wool Annotator (`packera_vestiture_annotator_server.py`).

Serves `packera_vestiture_annotator.html` plus full-res leaf/axil crops,
1:1 macro interior zooms, and full-sheet context thumbnails, persisting human
labels atomically to `labels_verified/<item_id>.json`.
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
HTML_PATH = Path(__file__).resolve().parent / "packera_vestiture_annotator.html"
DEFAULT_POOL_DIR = PROJECT_ROOT / "data" / "annotations" / "packera_vestiture_model_d_batch1"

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
            parsed = urlparse(self.path)
            route = parsed.path
            if route in ("/", "/index.html"):
                self._send_file(HTML_PATH, "text/html; charset=utf-8")
                return
            if route == "/api/pool":
                verified = _load_verified_map(pool_dir)
                self._send_json({
                    "batch": manifest.get("batch"),
                    "n_total": len(items),
                    "n_leaf_lamina": manifest.get("n_leaf_lamina", 0),
                    "n_basal_axil_crown": manifest.get("n_basal_axil_crown", 0),
                    "n_unique_institutions": manifest.get("n_unique_institutions", 0),
                    "items": items,
                    "verified": verified,
                })
                return
            if route == "/api/stats":
                verified = _load_verified_map(pool_dir)
                surf_c: Dict[str, int] = {}
                vest_c: Dict[str, int] = {}
                axil_c: Dict[str, int] = {}
                for rec in verified.values():
                    if rec.get("task_type") == "leaf_lamina":
                        s = str(rec.get("surface") or "unset")
                        v = str(rec.get("vestiture") if rec.get("vestiture") is not None else "unset")
                        surf_c[s] = surf_c.get(s, 0) + 1
                        vest_c[v] = vest_c.get(v, 0) + 1
                    else:
                        a = str(rec.get("axil_wool") or "unset")
                        axil_c[a] = axil_c.get(a, 0) + 1
                self._send_json({
                    "n_total": len(items),
                    "n_verified": len(verified),
                    "surface_counts": surf_c,
                    "vestiture_counts": vest_c,
                    "axil_counts": axil_c,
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
            parsed = urlparse(self.path)
            if parsed.path != "/api/save":
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            length = int(self.headers.get("Content-Length", "0"))
            body = self.rfile.read(length)
            try:
                req = json.loads(body.decode("utf-8"))
            except Exception:
                self._send_json({"ok": False, "error": "invalid json"}, HTTPStatus.BAD_REQUEST)
                return

            item_id = str(req.get("item_id") or "").strip()
            if item_id not in items_by_id:
                self._send_json({"ok": False, "error": f"unknown item_id: {item_id}"}, HTTPStatus.BAD_REQUEST)
                return
            meta = items_by_id[item_id]
            task_type = str(meta["task_type"])

            out_rec: Dict[str, Any] = {
                "item_id": item_id,
                "task_type": task_type,
                "catalogNumber": meta["catalogNumber"],
                "species": meta["species"],
                "institutionCode": meta["institutionCode"],
                "saved_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
                "notes": str(req.get("notes") or "").strip(),
            }
            if task_type == "leaf_lamina":
                surface = str(req.get("surface") or "").strip()
                vestiture = req.get("vestiture")
                if surface not in ("adaxial", "abaxial", "both_folded", "unusable"):
                    self._send_json({"ok": False, "error": "invalid surface"}, HTTPStatus.BAD_REQUEST)
                    return
                if surface == "unusable":
                    out_rec["surface"] = "unusable"
                    out_rec["vestiture"] = None
                else:
                    if vestiture not in (0, 1, 2, 3, "0", "1", "2", "3"):
                        self._send_json({"ok": False, "error": "invalid vestiture"}, HTTPStatus.BAD_REQUEST)
                        return
                    out_rec["surface"] = surface
                    out_rec["vestiture"] = int(vestiture)
            else:
                axil_wool = str(req.get("axil_wool") or "").strip()
                if axil_wool not in ("glabrous_axil", "sparse_axil_wool", "dense_woolly_tufts", "unusable"):
                    self._send_json({"ok": False, "error": "invalid axil_wool"}, HTTPStatus.BAD_REQUEST)
                    return
                out_rec["axil_wool"] = axil_wool

            with _WRITE_LOCK:
                vdir = pool_dir / "labels_verified"
                vdir.mkdir(parents=True, exist_ok=True)
                _atomic_write_json(vdir / f"{item_id}.json", out_rec)
            self._send_json({"ok": True, "record": out_rec})

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Priority 3 Model D vestiture & surface annotator server.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL_DIR)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8770)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(args.pool_dir))
    print(f"Model D Vestiture & Surface Annotator running at http://{args.host}:{args.port}/ (pool: {args.pool_dir})", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
