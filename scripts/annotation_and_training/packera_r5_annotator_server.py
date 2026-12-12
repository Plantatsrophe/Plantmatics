#!/usr/bin/env python3
"""
Lightweight local HTTP server for Round 5 all-class (`0..7`) whole-sheet
Packera `plant_detector` annotation with Model A v2 distilled pre-labels,
ghost-drop restore, and aerial-root flags.

Usage:
  .venv/bin/python scripts/annotation_and_training/packera_r5_annotator_server.py \
      --pool-dir data/annotations/packera_det_r5_batch1 --port 8768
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
from typing import Any, Dict, List
from urllib.parse import parse_qs, unquote, urlparse

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

HTML_PATH = Path(__file__).resolve().parent / "packera_r5_annotator.html"
DEFAULT_POOL = PROJECT_ROOT / "data" / "annotations" / "packera_det_r5_batch1"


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
        if (x2 - x1) >= 0.002 and (y2 - y1) >= 0.002:
            boxes.append({"cls": cid, "x1": round(x1, 6), "y1": round(y1, 6), "x2": round(x2, 6), "y2": round(y2, 6)})
    return boxes


def _write_yolo_atomic(path: Path, boxes: List[Dict[str, Any]]) -> Dict[str, int]:
    lines: List[str] = []
    cnt: Counter[int] = Counter()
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
        cnt[cid] += 1
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    os.replace(tmp, path)
    return {str(c): int(cnt[c]) for c in range(8)}


class R5AnnotatorStore:
    """Thread-safe atomic file store for Round 5 all-class whole-sheet labels."""

    def __init__(self, pool_dir: Path) -> None:
        self.pool_dir = pool_dir.resolve()
        self.manifest_path = self.pool_dir / "manifest.json"
        self.img_dir = self.pool_dir / "images"
        self.init_dir = self.pool_dir / "labels_r5_init"
        self.raw_dir = self.pool_dir / "labels_r4b_raw"
        self.meta_dir = self.pool_dir / "labels_r5_meta"
        self.ver_dir = self.pool_dir / "labels_verified"
        self.ver_dir.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        self._sync_statuses()

    def _sync_statuses(self) -> None:
        for s in self._manifest.get("sheets", []):
            ver_p = self.ver_dir / f"{s['stem']}.txt"
            if s.get("status") != "skipped" and ver_p.is_file():
                s["status"] = "verified"

    def _save_manifest_locked(self) -> None:
        tmp = self.manifest_path.with_name(f"{self.manifest_path.name}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps(self._manifest, indent=2), encoding="utf-8")
        os.replace(tmp, self.manifest_path)

    def _load_meta(self, safe_stem: str) -> Dict[str, Any]:
        mp = self.meta_dir / f"{safe_stem}.json"
        if mp.is_file():
            return json.loads(mp.read_text(encoding="utf-8"))
        return {}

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
            meta = self._load_meta(safe)
            status = "pending"
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    status = s.get("status", "pending")
                    break
            if ver_p.is_file():
                boxes = _parse_yolo_file(ver_p)
                src_tag = "verified"
            elif meta.get("init_boxes") is not None:
                boxes = list(meta["init_boxes"])
                src_tag = "r5_init"
            else:
                boxes = _parse_yolo_file(self.init_dir / f"{safe}.txt")
                src_tag = "r5_init"
            return {
                "stem": safe,
                "status": status,
                "source": src_tag,
                "boxes": boxes,
                "ghosts": list(meta.get("dropped_ghosts", [])),
                "distill_stats": dict(meta.get("distill_stats", {})),
            }

    def save_labels(self, stem: str, boxes: List[Dict[str, Any]], status: str = "verified") -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            ver_p = self.ver_dir / f"{safe}.txt"
            counts = _write_yolo_atomic(ver_p, boxes)
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    s["status"] = status
                    s["verified_counts"] = counts
                    break
            self._save_manifest_locked()
            return {"ok": True, "stem": safe, "status": status, "verified_counts": counts, "n_total": sum(counts.values())}

    def reset_labels(self, stem: str, mode: str = "init") -> Dict[str, Any]:
        safe = Path(stem).name
        with self._lock:
            ver_p = self.ver_dir / f"{safe}.txt"
            if ver_p.is_file():
                ver_p.unlink()
            for s in self._manifest.get("sheets", []):
                if s["stem"] == safe:
                    s["status"] = "pending"
                    s.pop("verified_counts", None)
                    break
            self._save_manifest_locked()
            meta = self._load_meta(safe)
            if mode == "raw":
                boxes = list(meta.get("raw_boxes", [])) or _parse_yolo_file(self.raw_dir / f"{safe}.txt")
            else:
                boxes = list(meta.get("init_boxes", [])) or _parse_yolo_file(self.init_dir / f"{safe}.txt")
            return {
                "ok": True,
                "stem": safe,
                "mode": mode,
                "boxes": boxes,
                "ghosts": list(meta.get("dropped_ghosts", [])),
            }


def make_handler(store: R5AnnotatorStore):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: Any) -> None:
            return

        def _send_json(self, obj: Any, status: int = HTTPStatus.OK) -> None:
            data = json.dumps(obj).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(data)

        def do_GET(self) -> None:
            parsed = urlparse(self.path)
            path = parsed.path
            if path in ("/", "/index.html"):
                html = HTML_PATH.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(html)))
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
            if path.startswith("/api/labels/"):
                stem = unquote(path[len("/api/labels/"):])
                self._send_json(store.get_labels(stem))
                return
            self.send_error(HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:
            parsed = urlparse(self.path)
            path = parsed.path
            qs = parse_qs(parsed.query)
            length = int(self.headers.get("Content-Length", "0") or 0)
            body = self.rfile.read(length) if length > 0 else b"{}"
            if path.startswith("/api/labels/"):
                stem = unquote(path[len("/api/labels/"):])
                payload = json.loads(body.decode("utf-8"))
                out = store.save_labels(stem, payload.get("boxes", []), status=str(payload.get("status", "verified")))
                self._send_json(out)
                return
            if path.startswith("/api/reset/"):
                stem = unquote(path[len("/api/reset/"):])
                mode = (qs.get("mode") or ["init"])[0]
                self._send_json(store.reset_labels(stem, mode=mode))
                return
            self.send_error(HTTPStatus.NOT_FOUND)

    return Handler


def main() -> None:
    ap = argparse.ArgumentParser(description="Run Round 5 all-class whole-sheet annotator server.")
    ap.add_argument("--pool-dir", type=Path, default=DEFAULT_POOL)
    ap.add_argument("--host", type=str, default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8768)
    args = ap.parse_args()

    store = R5AnnotatorStore(args.pool_dir)
    srv = ThreadingHTTPServer((args.host, args.port), make_handler(store))
    print(f"Packera R5 All-Class Annotator running at http://{args.host}:{args.port} (pool={args.pool_dir})", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
