"""Self-contained SHA-256 verified `.pmproj` Project Image packager and importer."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile
from typing import Any, Callable, Dict, List, Optional, Tuple
import zipfile

from plantmatics.core.config.version import PLANTMATICS_VERSION
from plantmatics.gui_backend.project_state_service import load_project_state, save_project_state

PMPROJ_SCHEMA = "plantmatics.pmproj.v1"
_MAX_UNCOMPRESSED_BYTES = 4 * 1024 * 1024 * 1024  # 4 GiB decompression safety ceiling
_SKIP_DIR_NAMES = frozenset({".thumb_cache", ".remote_media_cache", "__pycache__"})
_SKIP_FILE_SUFFIXES = frozenset({".pmproj", ".tmp", ".sqlite-wal", ".sqlite-shm", ".sqlite-journal"})
_SECRET_FILENAMES = frozenset({
    "credentials.vault.enc",
    "credentials.meta.json",
    ".vault_machine_seed",
    "users_registry.json",
    "trusted_sessions.json",
})
_STORED_EXTS = frozenset({".webp", ".jpg", ".jpeg", ".png", ".gz", ".zip", ".bz2", ".xz", ".tif", ".tiff"})


def _sha256_file(path: Path) -> Tuple[str, int]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
            size += len(chunk)
    return h.hexdigest(), size


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _snapshot_sqlite(src_db: Path, dst_db: Path) -> None:
    """Create a transactionally consistent SQLite snapshot safe under active WAL mode."""
    src_conn = sqlite3.connect(str(src_db))
    try:
        dst_conn = sqlite3.connect(str(dst_db))
        try:
            src_conn.backup(dst_conn)
            dst_conn.commit()
        finally:
            dst_conn.close()
    finally:
        src_conn.close()


def _iter_study_files(study_dir: Path) -> List[Tuple[Path, str]]:
    out: List[Tuple[Path, str]] = []
    root = study_dir.resolve()
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in _SKIP_DIR_NAMES)
        dp = Path(dirpath)
        for fn in sorted(filenames):
            if fn in _SECRET_FILENAMES or fn == "plantmatics.sqlite":
                continue
            fp = dp / fn
            if fp.is_symlink() or fp.suffix.lower() in _SKIP_FILE_SUFFIXES:
                continue
            rel = fp.relative_to(root).as_posix()
            out.append((fp, rel))
    return out


def export_pmproj_bundle(
    study_dir: Path,
    out_pmproj_path: Path,
    *,
    state_override: Optional[Dict[str, Any]] = None,
    creator_name: str = "",
    creator_orcid: str = "",
) -> Dict[str, Any]:
    """Bundle a complete ready-to-run study (SQLite snapshot, state, plans, inputs, scans) into `.pmproj`."""
    sdir = Path(study_dir).resolve()
    meta_p = sdir / "study.json"
    if not meta_p.is_file():
        raise FileNotFoundError(f"Study directory missing study.json: {sdir}")
    if state_override is not None:
        save_project_state(sdir, state_override)
    elif not (sdir / "project_state.json").is_file():
        save_project_state(sdir, load_project_state(sdir, resolve_paths=False))

    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    out_p = Path(out_pmproj_path).expanduser().resolve()
    if out_p.suffix.lower() != ".pmproj":
        out_p = out_p.with_suffix(".pmproj")
    out_p.parent.mkdir(parents=True, exist_ok=True)

    tmp_zip = out_p.parent / f".{out_p.name}.{os.getpid()}.tmp"
    manifest_entries: List[Dict[str, Any]] = []
    total_raw_bytes = 0

    with tempfile.TemporaryDirectory(prefix="pmproj_snap_") as snap_tmp:
        db_src = sdir / "plantmatics.sqlite"
        db_snap: Optional[Path] = None
        if db_src.is_file():
            db_snap = Path(snap_tmp) / "plantmatics.sqlite"
            _snapshot_sqlite(db_src, db_snap)

        try:
            with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=5) as zf:
                if db_snap is not None and db_snap.is_file():
                    sha, sz = _sha256_file(db_snap)
                    zf.write(db_snap, "plantmatics.sqlite", compress_type=zipfile.ZIP_DEFLATED)
                    manifest_entries.append({"path": "plantmatics.sqlite", "sha256": sha, "size_bytes": sz})
                    total_raw_bytes += sz

                for fp, rel in _iter_study_files(sdir):
                    sha, sz = _sha256_file(fp)
                    ctype = zipfile.ZIP_STORED if fp.suffix.lower() in _STORED_EXTS else zipfile.ZIP_DEFLATED
                    zf.write(fp, rel, compress_type=ctype)
                    manifest_entries.append({"path": rel, "sha256": sha, "size_bytes": sz})
                    total_raw_bytes += sz

                manifest_obj = {
                    "schema": PMPROJ_SCHEMA,
                    "app_version": PLANTMATICS_VERSION,
                    "created_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                    "study_name": str(meta.get("name") or sdir.name),
                    "target_genus": str(meta.get("target_genus") or ""),
                    "creator_name": str(creator_name or meta.get("determiner_name") or "").strip(),
                    "creator_orcid": str(creator_orcid or meta.get("determiner_orcid") or "").strip(),
                    "file_count": len(manifest_entries),
                    "total_raw_bytes": total_raw_bytes,
                    "files": manifest_entries,
                }
                zf.writestr(
                    "pmproj_manifest.json",
                    json.dumps(manifest_obj, indent=2, sort_keys=True) + "\n",
                    compress_type=zipfile.ZIP_DEFLATED,
                )
            os.replace(tmp_zip, out_p)
        except Exception:
            tmp_zip.unlink(missing_ok=True)
            raise

    archive_sha, archive_bytes = _sha256_file(out_p)
    return {
        "pmproj_path": str(out_p),
        "filename": out_p.name,
        "study_name": str(meta.get("name") or sdir.name),
        "file_count": len(manifest_entries),
        "archive_bytes": archive_bytes,
        "sha256": archive_sha,
    }


def _validate_zip_member(info: zipfile.ZipInfo) -> str:
    name = str(info.filename or "")
    if not name or name.startswith(("/", "\\")) or ".." in Path(name).parts:
        raise ValueError(f"Unsafe path inside .pmproj archive: {name!r}")
    is_symlink = ((info.external_attr >> 16) & 0o170000) == 0o120000
    if is_symlink:
        raise ValueError(f"Symlink entries are forbidden inside .pmproj archives: {name!r}")
    if Path(name).name in _SECRET_FILENAMES:
        raise ValueError(f"Secret/credential file is forbidden inside .pmproj archives: {name!r}")
    return name


def inspect_pmproj_bundle(pmproj_path: Path) -> Dict[str, Any]:
    """Verify `.pmproj` manifest structure, path safety, size bounds, and every file's SHA-256."""
    p = Path(pmproj_path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Project image not found: {p}")
    if not zipfile.is_zipfile(p):
        raise ValueError("Selected file is not a valid .pmproj archive.")

    with zipfile.ZipFile(p, "r") as zf:
        infos = zf.infolist()
        total_uncompressed = sum(max(0, int(i.file_size)) for i in infos)
        if total_uncompressed > _MAX_UNCOMPRESSED_BYTES:
            raise ValueError("Archive exceeds maximum uncompressed safety size (4 GiB).")
        member_names = set()
        for info in infos:
            member_names.add(_validate_zip_member(info))
        if "pmproj_manifest.json" not in member_names or "study.json" not in member_names:
            raise ValueError("Archive is missing required pmproj_manifest.json or study.json.")

        manifest = json.loads(zf.read("pmproj_manifest.json").decode("utf-8"))
        if manifest.get("schema") != PMPROJ_SCHEMA:
            raise ValueError(f"Unsupported .pmproj schema: {manifest.get('schema')!r}")

        files_meta = manifest.get("files")
        if not isinstance(files_meta, list) or not files_meta:
            raise ValueError("Manifest contains no verified file entries.")

        mismatches: List[str] = []
        for entry in files_meta:
            rel = str(entry.get("path") or "")
            exp_sha = str(entry.get("sha256") or "").lower()
            if rel not in member_names:
                mismatches.append(f"missing:{rel}")
                continue
            actual_sha = _sha256_bytes(zf.read(rel))
            if actual_sha != exp_sha:
                mismatches.append(f"sha256_mismatch:{rel}")

        return {
            "valid": len(mismatches) == 0,
            "mismatches": mismatches,
            "study_name": str(manifest.get("study_name") or p.stem),
            "target_genus": str(manifest.get("target_genus") or ""),
            "app_version": str(manifest.get("app_version") or ""),
            "created_at": str(manifest.get("created_at") or ""),
            "file_count": len(files_meta),
            "manifest": manifest,
        }


def _rebind_imported_sqlite_paths(db_file: Path, study_dir: Path) -> None:
    """Rewrite old absolute `.../scans/<rel>` image paths in SQLite to the imported study directory."""
    if not db_file.is_file():
        return
    conn = sqlite3.connect(str(db_file))
    try:
        for table, col in (("vouchers", "image_path"), ("micro_organ_images", "image_path")):
            try:
                rows = conn.execute(f"SELECT rowid, {col} FROM {table} WHERE {col} IS NOT NULL AND {col} != '';").fetchall()
            except sqlite3.OperationalError:
                continue
            for rowid, raw_val in rows:
                txt = str(raw_val or "").replace("\\", "/")
                for marker in ("/scans/", "/inputs/", "/outputs/"):
                    if marker in txt:
                        rel = marker.lstrip("/") + txt.split(marker, 1)[1]
                        cand = (study_dir / rel).resolve()
                        if cand.is_file() and cand.is_relative_to(study_dir.resolve()):
                            conn.execute(f"UPDATE {table} SET {col} = ? WHERE rowid = ?;", (str(cand), rowid))
                        break
        conn.commit()
    finally:
        conn.close()


def import_pmproj_bundle(
    pmproj_path: Path,
    studies_root: Path,
    *,
    allocate_slug_fn: Callable[[Path, str], str],
) -> Dict[str, Any]:
    """Verify and import a `.pmproj` project image into `studies_root`, ready to run immediately."""
    check = inspect_pmproj_bundle(pmproj_path)
    if not check["valid"]:
        raise ValueError(f"Project image failed SHA-256 verification: {', '.join(check['mismatches'][:4])}")

    sroot = Path(studies_root).resolve()
    sroot.mkdir(parents=True, exist_ok=True)
    slug = allocate_slug_fn(sroot, check["study_name"])
    dst_dir = (sroot / slug).resolve()
    dst_dir.mkdir(parents=True, exist_ok=False)

    with zipfile.ZipFile(pmproj_path, "r") as zf:
        for info in zf.infolist():
            rel = _validate_zip_member(info)
            if rel == "pmproj_manifest.json":
                continue
            target = (dst_dir / rel).resolve()
            if not target.is_relative_to(dst_dir):
                raise ValueError(f"Extracted path escapes study directory: {rel!r}")
            if info.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(zf.read(info))

    meta_p = dst_dir / "study.json"
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    meta["study_id"] = slug
    meta["study_dir"] = str(dst_dir)
    meta["exports_dir"] = str(dst_dir / "exports")
    meta["db_path"] = str(dst_dir / "plantmatics.sqlite")
    meta["updated_at"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (dst_dir / "exports").mkdir(parents=True, exist_ok=True)
    (dst_dir / "scans").mkdir(parents=True, exist_ok=True)
    meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    _rebind_imported_sqlite_paths(dst_dir / "plantmatics.sqlite", dst_dir)
    state = load_project_state(dst_dir, resolve_paths=True)
    return {
        "study": meta,
        "project_state": state,
        "verified_files": check["file_count"],
    }
