#!/usr/bin/env python3
"""Cached canonical SQLite template DB helper for fast hermetic unit tests."""

from __future__ import annotations

import atexit
import os
import shutil
import sqlite3
import tempfile
from pathlib import Path
from typing import Optional, Union

from plantmatics.core.db.store.db import get_db_connection

_TEMPLATE_STATE: dict[str, Optional[object]] = {"pid": None, "dir": None, "path": None}


def _cleanup_template_dir() -> None:
    tmp_dir = _TEMPLATE_STATE.get("dir")
    if tmp_dir is not None and hasattr(tmp_dir, "cleanup"):
        try:
            tmp_dir.cleanup()  # type: ignore[call-arg]
        except Exception:
            pass
    _TEMPLATE_STATE["pid"] = None
    _TEMPLATE_STATE["dir"] = None
    _TEMPLATE_STATE["path"] = None


atexit.register(_cleanup_template_dir)


def get_template_sqlite_path() -> Path:
    """Build and cache one canonical empty 20261127 SQLite DB per process."""
    cur_pid = os.getpid()
    cached_path = _TEMPLATE_STATE.get("path")
    if (
        _TEMPLATE_STATE.get("pid") == cur_pid
        and isinstance(cached_path, Path)
        and cached_path.is_file()
    ):
        return cached_path

    if _TEMPLATE_STATE.get("pid") not in (None, cur_pid):
        # Child process after fork: detach from parent's temp handle without deleting parent's dir.
        _TEMPLATE_STATE["pid"] = None
        _TEMPLATE_STATE["dir"] = None
        _TEMPLATE_STATE["path"] = None

    tmp_dir = tempfile.TemporaryDirectory(prefix=f"plantmatics_tpl_db_{cur_pid}_")
    tpl_path = Path(tmp_dir.name) / "template_plantmatics.sqlite"
    conn = get_db_connection(db_path=tpl_path, init_schema=True)
    try:
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE);")
        conn.execute("PRAGMA journal_mode = DELETE;")
        conn.commit()
    finally:
        conn.close()

    _TEMPLATE_STATE["pid"] = cur_pid
    _TEMPLATE_STATE["dir"] = tmp_dir
    _TEMPLATE_STATE["path"] = tpl_path
    return tpl_path


def clone_template_sqlite(dest_path: Union[str, Path]) -> Path:
    """Copy the cached canonical empty SQLite template to `dest_path` (~0.2 ms)."""
    dst = Path(dest_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("-wal", "-shm"):
        stale = Path(str(dst) + suffix)
        if stale.exists():
            stale.unlink(missing_ok=True)
    shutil.copy2(get_template_sqlite_path(), dst)
    return dst


def open_cloned_test_db(
    dest_path: Union[str, Path],
    *,
    read_only: bool = False,
) -> sqlite3.Connection:
    """Clone the cached schema template to `dest_path` and return an open WAL connection."""
    dst = clone_template_sqlite(dest_path)
    return get_db_connection(db_path=dst, init_schema=False, read_only=read_only)


__all__ = ["get_template_sqlite_path", "clone_template_sqlite", "open_cloned_test_db"]
