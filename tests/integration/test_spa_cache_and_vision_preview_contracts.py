"""Regression contracts for zero-cache SPA HTML override serving and vision preview request schemas."""

from __future__ import annotations

import os
from pathlib import Path
import tempfile
import unittest

from fastapi.testclient import TestClient

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.routes_vision_preview import StudyVoucherVisionRequest


class TestSpaCacheAndVisionPreviewContracts(unittest.TestCase):
    def test_frontend_override_html_is_strictly_no_store_and_assets_are_immutable(self) -> None:
        with tempfile.TemporaryDirectory(prefix="pm_spa_cache_test_") as td:
            root = Path(td)
            fe_dir = root / "gui_dist"
            assets_dir = fe_dir / "assets"
            assets_dir.mkdir(parents=True, exist_ok=True)
            (fe_dir / "index.html").write_text(
                '<!doctype html><html><body><script type="module" src="/assets/index-NEW999.js"></script></body></html>\n',
                encoding="utf-8",
            )
            (assets_dir / "index-NEW999.js").write_text("console.log('v1.4.3');\n", encoding="utf-8")

            prev_fe = os.environ.get("PLANTMATICS_FRONTEND_OVERRIDE_DIR")
            os.environ["PLANTMATICS_FRONTEND_OVERRIDE_DIR"] = str(fe_dir)
            try:
                app = create_plantmatics_app(workspace_root=root, db_path=root / "plantmatics.sqlite")
                client = TestClient(app)

                r_root = client.get("/")
                self.assertEqual(r_root.status_code, 200)
                self.assertIn("index-NEW999.js", r_root.text)
                cc_root = r_root.headers.get("cache-control", "").lower()
                self.assertIn("no-store", cc_root)
                self.assertIn("no-cache", cc_root)
                self.assertIn("must-revalidate", cc_root)
                self.assertEqual(r_root.headers.get("pragma", "").lower(), "no-cache")
                self.assertEqual(r_root.headers.get("expires", ""), "0")
                self.assertNotIn("etag", r_root.headers)
                self.assertNotIn("last-modified", r_root.headers)

                # Even with conditional cache headers from an older WebView cache, HTML must never return 304
                r_cond = client.get(
                    "/index.html",
                    headers={
                        "If-None-Match": '"stale-etag-141"',
                        "If-Modified-Since": "Thu, 01 Jan 2099 00:00:00 GMT",
                    },
                )
                self.assertEqual(r_cond.status_code, 200)
                self.assertIn("no-store", r_cond.headers.get("cache-control", "").lower())

                # Content-hashed assets remain immutable-cached
                r_asset = client.get("/assets/index-NEW999.js")
                self.assertEqual(r_asset.status_code, 200)
                self.assertIn("immutable", r_asset.headers.get("cache-control", "").lower())
            finally:
                if prev_fe is None:
                    os.environ.pop("PLANTMATICS_FRONTEND_OVERRIDE_DIR", None)
                else:
                    os.environ["PLANTMATICS_FRONTEND_OVERRIDE_DIR"] = prev_fe

    def test_study_voucher_vision_request_accepts_camel_and_snake_catalog_number(self) -> None:
        camel = StudyVoucherVisionRequest(study_id="_sandbox_packera_flatrock", catalogNumber="NCU00377925")
        self.assertEqual(camel.catalogNumber, "NCU00377925")

        snake = StudyVoucherVisionRequest.model_validate(
            {"study_id": "_sandbox_packera_flatrock", "catalog_number": "NCU00377925"}
        )
        self.assertEqual(snake.catalogNumber, "NCU00377925")


if __name__ == "__main__":
    unittest.main()
