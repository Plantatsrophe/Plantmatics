#!/usr/bin/env python3
"""Clean-VM cold-boot smoke harness for Fast Core and Air-Gapped Offline Plantmatics installers."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, Optional, Sequence
import urllib.error
import urllib.request

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _find_free_loopback_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


def _http_json(
    url: str,
    *,
    method: str = "GET",
    payload: Optional[Dict[str, Any]] = None,
    timeout_s: float = 5.0,
) -> tuple[int, Dict[str, Any]]:
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"Content-Type": "application/json"} if payload is not None else {}
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        with opener.open(req, timeout=timeout_s) as resp:
            return int(resp.status), json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        raw = err.read().decode("utf-8", errors="replace")
        try:
            body = json.loads(raw)
        except Exception:
            body = {"detail": raw}
        return int(err.code), body


def _scrubbed_cold_boot_env(
    *,
    home_dir: Path,
    flavor: str,
    airgapped: bool,
    offline_bundle_dir: Optional[Path],
    python_exe: Path,
) -> Dict[str, str]:
    """Construct a clean-VM environment scrubbed of host Conda/Homebrew/user-site variables."""
    if os.name == "nt":
        py_root = python_exe.parent
        sys_root = os.environ.get("SYSTEMROOT", r"C:\Windows")
        path_parts = [
            str(py_root),
            str(py_root / "Library" / "mingw-w64" / "bin"),
            str(py_root / "Library" / "usr" / "bin"),
            str(py_root / "Library" / "bin"),
            str(py_root / "Scripts"),
            str(Path(sys_root) / "System32"),
            sys_root,
        ]
    else:
        path_parts = [str(python_exe.parent), "/usr/bin", "/bin"]

    env: Dict[str, str] = {
        "HOME": str(home_dir),
        "USERPROFILE": str(home_dir),
        "TMPDIR": str(home_dir),
        "TEMP": str(home_dir),
        "PATH": os.pathsep.join(path_parts),
        "NO_PROXY": "127.0.0.1,localhost",
        "no_proxy": "127.0.0.1,localhost",
        "PYTHONNOUSERSITE": "1",
        "PLANTMATICS_APP_FLAVOR": flavor,
        "PLANTMATICS_AIRGAPPED": "1" if airgapped else "0",
    }
    if os.name == "nt":
        for win_key in ("SYSTEMROOT", "WINDIR", "COMSPEC", "PATHEXT"):
            if win_key in os.environ:
                env[win_key] = os.environ[win_key]
    if offline_bundle_dir is not None:
        env["PLANTMATICS_OFFLINE_BUNDLE_DIR"] = str(offline_bundle_dir)
    return env


def run_cold_boot_smoke(
    *,
    flavor: str = "offline",
    airgapped: bool = True,
    offline_bundle_dir: Optional[Path] = None,
    app_root: Optional[Path] = None,
    python_exe: Optional[Path] = None,
    startup_timeout_s: float = 20.0,
) -> Dict[str, Any]:
    """Launch a fresh cold-boot FastAPI server in a scrubbed environment and verify all core contracts."""
    root = Path(app_root).resolve() if app_root is not None else PROJECT_ROOT.resolve()
    py = Path(os.path.abspath(python_exe)) if python_exe is not None else Path(os.path.abspath(sys.executable))
    resolved_offline = Path(offline_bundle_dir).resolve() if offline_bundle_dir is not None else None
    port = _find_free_loopback_port()
    base_url = f"http://127.0.0.1:{port}"
    checks: Dict[str, Any] = {}

    with tempfile.TemporaryDirectory(prefix="plantmatics_cold_boot_") as tmp:
        tmp_p = Path(tmp)
        db_path = tmp_p / "cold_boot_workspace.sqlite"
        env = _scrubbed_cold_boot_env(
            home_dir=tmp_p,
            flavor=flavor,
            airgapped=airgapped,
            offline_bundle_dir=resolved_offline,
            python_exe=py,
        )
        cmd = [
            str(py),
            "-u",
            str(root / "main.py"),
            "serve-gui",
            "--host",
            "127.0.0.1",
            "--port",
            str(port),
            "--db",
            str(db_path),
        ]
        proc = subprocess.Popen(
            cmd,
            cwd=str(root),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        try:
            deadline = time.monotonic() + startup_timeout_s
            health_body: Dict[str, Any] = {}
            while time.monotonic() < deadline:
                if proc.poll() is not None:
                    out = proc.stdout.read() if proc.stdout else ""
                    raise RuntimeError(f"Cold-boot server exited early ({proc.returncode}): {out}")
                try:
                    code, body = _http_json(f"{base_url}/api/v2/health", timeout_s=1.5)
                    if code == 200 and body.get("status") == "ok":
                        health_body = body
                        break
                except Exception:
                    time.sleep(0.2)
            else:
                raise TimeoutError(f"Cold-boot server did not become healthy on {base_url} within {startup_timeout_s}s.")
            checks["health"] = health_body

            code, inst = _http_json(f"{base_url}/api/v2/install/status")
            if code != 200:
                raise RuntimeError(f"/api/v2/install/status returned HTTP {code}: {inst}")
            if inst.get("default_profile") != "full":
                raise AssertionError(f"Expected default_profile='full', got {inst.get('default_profile')}")
            if int(inst.get("total_count", 0)) != 8:
                raise AssertionError(f"Expected 8 core/bauplan assets, got {inst.get('total_count')}")
            if flavor == "offline":
                if not inst.get("all_installed") or not inst.get("setup_completed"):
                    raise AssertionError(
                        f"Flavor B offline cold boot expected all 8 assets pre-installed; got "
                        f"installed={inst.get('installed_count')}/{inst.get('total_count')}"
                    )
            checks["install_status"] = {
                "app_flavor": inst.get("app_flavor"),
                "airgapped_mode": inst.get("airgapped_mode"),
                "installed_count": inst.get("installed_count"),
                "total_count": inst.get("total_count"),
                "all_installed": inst.get("all_installed"),
            }

            if flavor == "core" and airgapped and not inst.get("all_installed"):
                b_code, b_body = _http_json(
                    f"{base_url}/api/v2/install/start-batch", method="POST", payload={"profile": "full"}
                )
                if b_code != 503:
                    raise AssertionError(f"Air-gapped core download must fail closed with HTTP 503, got {b_code}: {b_body}")
                checks["airgap_egress_blocked"] = True

            r_code, reg = _http_json(f"{base_url}/api/v2/install/regional-packs")
            if r_code != 200 or len(reg.get("regional_data_packs", [])) < 3:
                raise AssertionError(f"Expected >= 3 regional data packs, got {r_code}: {reg}")
            checks["regional_packs_count"] = len(reg["regional_data_packs"])

            t_code, tuts = _http_json(f"{base_url}/api/v2/tutorials")
            if t_code != 200 or len(tuts.get("tutorials", [])) != 3:
                raise AssertionError(f"Expected 3 offline tutorials, got {t_code}: {tuts}")
            seed_code, seed_res = _http_json(
                f"{base_url}/api/v2/tutorials/packera_flatrock/seed-db", method="POST", payload={}
            )
            if seed_code != 200 or int(seed_res.get("seeded_vouchers", 0)) < 15:
                raise AssertionError(f"Cold-boot SQLite tutorial seeding failed: {seed_code} {seed_res}")
            checks["offline_tutorials_verified"] = 3
            checks["cold_boot_sqlite_seeded_vouchers"] = int(seed_res["seeded_vouchers"])

            p_code, plan = _http_json(
                f"{base_url}/api/v2/composer/plan",
                method="POST",
                payload={"modalities": ["harvest", "vision", "morphometrics", "ecology", "synthesis"], "target_genus": "Quercus"},
            )
            if p_code != 200 or not plan.get("formal_species_split_eligible"):
                raise AssertionError(f"Cold-boot Composer plan failed: {p_code} {plan}")
            checks["composer_bauplan"] = plan["resolved_bauplan"]["bauplan_id"]
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait(timeout=5)
            if proc.stdout is not None:
                proc.stdout.close()

    return {
        "passed": True,
        "flavor": flavor,
        "airgapped": airgapped,
        "checks": checks,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Clean-VM cold-boot smoke test for Plantmatics")
    parser.add_argument("--flavor", choices=["core", "offline"], default="offline")
    parser.add_argument("--airgapped", action="store_true", default=False)
    parser.add_argument("--offline-bundle-dir", type=Path, default=None)
    parser.add_argument("--app-root", type=Path, default=PROJECT_ROOT)
    parser.add_argument("--python-exe", type=Path, default=Path(sys.executable))
    parser.add_argument("--report-json", type=Path, default=None)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)
    report = run_cold_boot_smoke(
        flavor=args.flavor,
        airgapped=args.airgapped,
        offline_bundle_dir=args.offline_bundle_dir,
        app_root=args.app_root,
        python_exe=args.python_exe,
    )
    text = json.dumps(report, indent=2) + "\n"
    if args.report_json is not None:
        args.report_json.parent.mkdir(parents=True, exist_ok=True)
        tmp = args.report_json.parent / f"{args.report_json.name}.{os.getpid()}.tmp"
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, args.report_json)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
