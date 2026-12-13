"""Optional zero-copy DuckDB + Parquet analytical pushdown layer over SQLite WAL.

Activates automatically when `duckdb` is installed without adding mandatory
dependencies to base desktop installers, falling back transparently to direct
`sqlite3` execution when absent.
"""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from plantmatics.core.db.store.db_conn_pragmas import get_db_connection, get_duckdb_connection
from plantmatics.core.db.store.db_purge_maintenance import resolve_pipeline_cache_root


def has_duckdb_installed() -> bool:
    """Return True when the optional `duckdb` package is importable."""
    return importlib.util.find_spec("duckdb") is not None


def export_sqlite_query_to_parquet(
    db_path: Path,
    sql_query: str,
    *,
    cache_key: str,
    workspace_root: Optional[Path] = None,
    min_rows: int = 500,
) -> Optional[Path]:
    """Export a high-N SQLite analytical table to atomic ZSTD Parquet inside `data/.pipeline_cache/tables/`."""
    if not has_duckdb_installed() or not Path(db_path).is_file():
        return None
    cache_root = resolve_pipeline_cache_root(workspace_root=workspace_root) if workspace_root else resolve_pipeline_cache_root()
    out_dir = cache_root / "tables"
    out_dir.mkdir(parents=True, exist_ok=True)
    safe_key = "".join(ch if (ch.isalnum() or ch in ("_", "-")) else "_" for ch in str(cache_key))
    dst = out_dir / f"{safe_key}.parquet"
    tmp = out_dir / f"{safe_key}.{os.getpid()}.tmp.parquet"

    dconn = None
    try:
        dconn = get_duckdb_connection(db_path=db_path, read_only=True)
        cnt_row = dconn.execute(f"SELECT COUNT(*) FROM ({sql_query}) AS _q;").fetchone()
        if not cnt_row or int(cnt_row[0] or 0) < int(min_rows):
            return None
        esc_tmp = str(tmp).replace("'", "''")
        dconn.execute(f"COPY ({sql_query}) TO '{esc_tmp}' (FORMAT PARQUET, COMPRESSION ZSTD);")
        if tmp.is_file() and tmp.stat().st_size > 0:
            os.replace(tmp, dst)
            return dst
        return None
    except Exception:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        return None
    finally:
        if dconn is not None:
            try:
                dconn.close()
            except Exception:
                pass


def query_analytical_rows(
    db_path: Path,
    sql_query: str,
    params: Sequence[Any] = (),
    *,
    prefer_duckdb: bool = True,
) -> List[Dict[str, Any]]:
    """Run an analytical read query via DuckDB (when installed) or direct read-only SQLite."""
    p = Path(db_path)
    if not p.is_file():
        return []
    if prefer_duckdb and has_duckdb_installed() and not params:
        dconn = None
        try:
            dconn = get_duckdb_connection(db_path=p, read_only=True)
            cur = dconn.execute(sql_query)
            cols = [d[0] for d in cur.description]
            return [dict(zip(cols, row)) for row in cur.fetchall()]
        except Exception:
            pass
        finally:
            if dconn is not None:
                try:
                    dconn.close()
                except Exception:
                    pass

    conn = get_db_connection(db_path=p, read_only=True)
    try:
        cur = conn.execute(sql_query, tuple(params))
        cols = [d[0] for d in cur.description]
        return [dict(zip(cols, row)) for row in cur.fetchall()]
    finally:
        conn.close()


__all__ = (
    "has_duckdb_installed",
    "export_sqlite_query_to_parquet",
    "query_analytical_rows",
)
