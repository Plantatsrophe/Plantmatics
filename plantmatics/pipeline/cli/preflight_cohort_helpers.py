"""Helper routines for Step 01-07 preflight cohort hydration, filtering, and SQLite sync."""

from __future__ import annotations

import math
import os
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd

from plantmatics.core.config.config import resolve_canonical_run_id, resolve_target_genus
from plantmatics.core.db.store.db import (
    PLANTMATICS_SCHEMA_USER_VERSION,
    _CSV_BOOL_VOUCHER_COLUMNS,
    _is_missing,
    _to_bool_int,
    ensure_pipeline_run,
    get_db_connection,
    load_taxon_synonyms,
    populate_run_active_cohort,
)
from plantmatics.harvest.intake.universal_taxon_standardizer import standardize_vascular_taxon
from plantmatics.harvest.curation.step01_novel_query_utils import NOVEL_CONCEPT_STATUS, NOVEL_SPECIES_LABEL
from plantmatics.harvest.authority.taxonomy_authority import reconcile_cross_taxon_exsiccatae_with_db


def resolve_preflight_taxon(sn: Any, sr: Any, ss: Any, cs: Any = "") -> Optional[str]:
    """Resolve standardized taxon for a preflight voucher row (preserving novel queries)."""
    if str(cs).strip() == NOVEL_CONCEPT_STATUS:
        return NOVEL_SPECIES_LABEL
    active_g = resolve_target_genus()
    allow_any = active_g.lower() != "packera"
    for cand in (sn, sr, ss):
        if pd.notna(cand) and str(cand).strip():
            c_txt = str(cand).strip()
            if c_txt.lower() == NOVEL_SPECIES_LABEL.lower():
                return NOVEL_SPECIES_LABEL
            std = standardize_vascular_taxon(c_txt, target_genus=active_g, allow_any_genus=allow_any)
            if std:
                return std
    return None


def norm_pid(val: Any) -> int:
    """Normalize `plant_individual_id` to an integer (defaulting missing values to `0`)."""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return 0
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "na", "null"):
        return 0
    try:
        return int(float(s))
    except (TypeError, ValueError):
        return 0


def write_df_atomic(df_obj: pd.DataFrame, target_path: Path, normalize_voucher_bools: bool = False) -> None:
    """Write a DataFrame to CSV atomically with a PID-suffixed temp file."""
    out_df = df_obj
    if normalize_voucher_bools and not df_obj.empty:
        bool_cols = [c for c in _CSV_BOOL_VOUCHER_COLUMNS if c in df_obj.columns]
        if bool_cols:
            out_df = df_obj.copy()
            for bc in bool_cols:
                vals = []
                for v in out_df[bc].tolist():
                    if _is_missing(v):
                        vals.append("")
                    else:
                        b = _to_bool_int(v)
                        vals.append(("True" if b else "False") if b is not None else v)
                out_df[bc] = vals
    tmp_p = target_path.with_suffix(f"{target_path.suffix}.{os.getpid()}.tmp")
    with open(tmp_p, "w", encoding="utf-8", newline="") as f:
        out_df.to_csv(f, index=False)
        f.flush()
        os.fsync(f.fileno())
    tmp_p.replace(target_path)


def hydrate_voucher_cols_from_db(conn: sqlite3.Connection, df: pd.DataFrame) -> pd.DataFrame:
    """Fill missing USDA, exsiccatae, and concept columns on `df` from SQLite `vouchers`."""
    if df.empty or "catalogNumber" not in df.columns:
        return df
    vcols = {r[1] for r in conn.execute("PRAGMA table_info(vouchers)").fetchall()}
    hyd_cols = [
        c for c in (
            "usda_symbol", "usda_county_status", "exsiccatae_key", "exsiccatae_taxonomic_conflict",
            "exsiccatae_gold_taxon", "concept_synonymy_status", "is_open_or_hybrid_concept",
        ) if c in vcols
    ]
    if not hyd_cols:
        return df
    rows_h = conn.execute("SELECT catalogNumber, " + ", ".join(hyd_cols) + " FROM vouchers").fetchall()
    hmap = {str(r[0]).strip(): dict(zip(hyd_cols, r[1:])) for r in rows_h if r[0] is not None}
    cats_df = df["catalogNumber"].astype(str).str.strip().tolist()
    for hc in hyd_cols:
        if hc not in df.columns:
            df[hc] = [hmap.get(c, {}).get(hc) for c in cats_df]
        else:
            new_vals = []
            for c, cv in zip(cats_df, df[hc].tolist()):
                is_empty = cv is None or (isinstance(cv, float) and math.isnan(cv)) or str(cv).strip() in ("", "None", "nan")
                hv = hmap.get(c, {}).get(hc)
                new_vals.append(hv if (is_empty and hv is not None and str(hv).strip() not in ("", "None", "nan")) else cv)
            df[hc] = new_vals
    return df


def load_g1_dna_catalogs(conn: Optional[sqlite3.Connection], df: pd.DataFrame) -> Tuple[Set[str], Set[str]]:
    """Collect G1 QC-passing DNA voucher catalog numbers plus their exsiccatae siblings."""
    g1_cats: Set[str] = set()
    if conn is not None:
        try:
            tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type=?", ("table",)).fetchall()}
            if "genomic_samples" in tbls:
                g1_cols = {r[1] for r in conn.execute("PRAGMA table_info(genomic_samples)").fetchall()}
                if {"catalogNumber", "linkage_tier", "geno_quality_pass"}.issubset(g1_cols):
                    q_g1 = (
                        "SELECT DISTINCT catalogNumber FROM genomic_samples "
                        "WHERE linkage_tier IN (?, ?) AND COALESCE(geno_quality_pass, 0) = 1 "
                        "AND TRIM(COALESCE(catalogNumber, ?)) != ?"
                    )
                    direct = {
                        str(r[0]).strip()
                        for r in conn.execute(q_g1, ("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "", "")).fetchall()
                        if r[0] is not None and str(r[0]).strip()
                    }
                    g1_cats.update(direct)
                    if direct and "vouchers" in tbls:
                        v_cols = {r[1] for r in conn.execute("PRAGMA table_info(vouchers)").fetchall()}
                        if {"catalogNumber", "exsiccatae_key"}.issubset(v_cols):
                            ph1 = ",".join("?" for _ in direct)
                            exs = {
                                str(r[0]).strip()
                                for r in conn.execute(
                                    f"SELECT DISTINCT exsiccatae_key FROM vouchers WHERE catalogNumber IN ({ph1}) AND TRIM(COALESCE(exsiccatae_key, ?)) != ?",
                                    tuple(sorted(direct)) + ("", ""),
                                ).fetchall()
                                if r[0] is not None and str(r[0]).strip()
                            }
                            if exs:
                                ph2 = ",".join("?" for _ in exs)
                                sibs = {
                                    str(r[0]).strip()
                                    for r in conn.execute(
                                        f"SELECT DISTINCT catalogNumber FROM vouchers WHERE exsiccatae_key IN ({ph2}) AND TRIM(COALESCE(catalogNumber, ?)) != ?",
                                        tuple(sorted(exs)) + ("", ""),
                                    ).fetchall()
                                    if r[0] is not None and str(r[0]).strip()
                                }
                                g1_cats.update(sibs)
        except Exception:
            pass
    g1_up = {c.upper() for c in g1_cats}
    if g1_up and "exsiccatae_key" in df.columns and "catalogNumber" in df.columns:
        df_cats = df["catalogNumber"].astype(str).str.strip()
        df_exs = df["exsiccatae_key"].fillna("").astype(str).str.strip()
        g1_exs_local = set(df_exs[df_cats.str.upper().isin(g1_up)]) - {""}
        if g1_exs_local:
            new_g1 = {c for c in df_cats[df_exs.isin(g1_exs_local)] if c}
            g1_cats.update(new_g1)
            g1_up.update(c.upper() for c in new_g1)
    return g1_cats, g1_up


def load_sqlite_usda_meta(conn: Optional[sqlite3.Connection]) -> Tuple[Dict[str, str], bool]:
    """Load taxon synonyms and check whether `usda_county_ranges` is populated."""
    if conn is None:
        return {}, False
    try:
        syn_map = load_taxon_synonyms(conn)
        u_cnt = conn.execute("SELECT COUNT(*) FROM sqlite_master WHERE type=? AND name=?", ("table", "usda_county_ranges")).fetchone()[0]
        has_usda = bool(conn.execute("SELECT 1 FROM usda_county_ranges LIMIT 1").fetchone()) if u_cnt else False
        return syn_map, has_usda
    except Exception:
        return {}, False


def compute_voucher_sync_updates(
    conn: sqlite3.Connection, df: pd.DataFrame
) -> Tuple[pd.DataFrame, List[str], List[Tuple[Any, ...]]]:
    """Reconcile cross-taxon exsiccatae against SQLite and collect changed voucher rows."""
    if df.empty:
        return df, [], []
    if "exsiccatae_key" in df.columns:
        df = reconcile_cross_taxon_exsiccatae_with_db(df, conn, standardize_fn=standardize_packera_taxon)
    v_cols = {r[1] for r in conn.execute("PRAGMA table_info(vouchers)").fetchall()}
    sync_cols = [c for c in ("usda_symbol", "usda_county_status", "exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon") if c in v_cols and c in df.columns]
    if not sync_cols or "catalogNumber" not in df.columns:
        return df, [], []
    cats_col = df["catalogNumber"].fillna("").astype(str).str.strip().tolist()
    inb_col = df["is_reassigned_inbound"].fillna("").astype(str).str.strip().str.lower().tolist() if "is_reassigned_inbound" in df.columns else [""] * len(df)
    cand_cats = sorted({c for c, fl in zip(cats_col, inb_col) if c and fl not in ("1", "true", "t", "yes")})
    cur_db_map: Dict[str, Tuple[Any, ...]] = {}
    for i0 in range(0, len(cand_cats), 900):
        ch = cand_cats[i0:i0 + 900]
        ph = ",".join("?" for _ in ch)
        for er in conn.execute(f"SELECT catalogNumber, {', '.join(sync_cols)} FROM vouchers WHERE catalogNumber IN ({ph})", ch).fetchall():
            cur_db_map[str(er[0]).strip()] = tuple(er[1:])
    col_lists = [df[sc].tolist() for sc in sync_cols]
    upd_rows: List[Tuple[Any, ...]] = []
    for idx, (cat_u, inb_u) in enumerate(zip(cats_col, inb_col)):
        if not cat_u or inb_u in ("1", "true", "t", "yes"):
            continue
        cur_t = cur_db_map.get(cat_u)
        if cur_t is None:
            continue
        vals_u: List[Any] = []
        changed = False
        for ci, sc in enumerate(sync_cols):
            v, old = col_lists[ci][idx], cur_t[ci]
            if sc == "exsiccatae_taxonomic_conflict":
                nv = 1 if (v is True or str(v).strip().lower() in ("true", "1", "t", "yes")) else 0
                ov = int(old) if old is not None else 0
                if max(ov, nv) != ov:
                    changed = True
                vals_u.append(nv)
            else:
                sv = "" if (v is None or (isinstance(v, float) and math.isnan(v))) else str(v).strip()
                sv = "" if sv in ("None", "nan") else sv
                osv = "" if old is None else str(old).strip()
                if sv and sv != osv:
                    changed = True
                vals_u.append(sv)
        if changed:
            vals_u.append(cat_u)
            upd_rows.append(tuple(vals_u))
    return df, sync_cols, upd_rows


def build_habitat_stratum_map(
    triage_files: Sequence[Path],
    *,
    ro_conn: Optional[sqlite3.Connection] = None,
    sibling_s3_dir: Optional[Path] = None,
) -> Dict[str, str]:
    """Read upstream Step 05 stream_b ecotypes and azonal outcrop/fen strata for patch-aware thinning."""
    hab_map: Dict[str, str] = {}
    cand_paths: List[Path] = []
    if sibling_s3_dir is not None:
        s3_mc = Path(sibling_s3_dir) / "data" / "tables" / "multimodal_conflict_flags.csv"
        if s3_mc.is_file() and s3_mc.stat().st_size > 0:
            cand_paths.append(s3_mc)
    for tf_h in triage_files:
        for fn_h in ("multimodal_conflict_flags.csv", "ssurgo_edaphic_validation.csv"):
            cand_h = tf_h.parent / fn_h
            if cand_h.is_file() and cand_h.stat().st_size > 0 and cand_h not in cand_paths:
                cand_paths.append(cand_h)
    for cand_h in cand_paths:
        try:
            hdf = pd.read_csv(cand_h, low_memory=False)
            if "catalogNumber" not in hdf.columns:
                continue
            hc_l = hdf["catalogNumber"].fillna("").astype(str).str.strip().tolist()
            sb_l = hdf["stream_b_ecotype_regime"].fillna("").astype(str).str.strip().tolist() if "stream_b_ecotype_regime" in hdf.columns else [""] * len(hdf)
            er_l = hdf["ecotype_regime"].fillna("").astype(str).str.strip().tolist() if "ecotype_regime" in hdf.columns else [""] * len(hdf)
            ro_l = hdf["is_rock_outcrop"].fillna("").astype(str).str.strip().str.lower().tolist() if "is_rock_outcrop" in hdf.columns else [""] * len(hdf)
            nw_l = hdf["is_nwi_wetland"].fillna("").astype(str).str.strip().str.lower().tolist() if "is_nwi_wetland" in hdf.columns else [""] * len(hdf)
            sg_l = hdf["sgmc_lithology_class"].fillna("").astype(str).str.strip().str.lower().tolist() if "sgmc_lithology_class" in hdf.columns else [""] * len(hdf)
            lo_l = hdf["lithic_outcrop_index"].tolist() if "lithic_outcrop_index" in hdf.columns else [None] * len(hdf)
            for hc, sb, er, ro, nw, sg, lo in zip(hc_l, sb_l, er_l, ro_l, nw_l, sg_l, lo_l):
                if not hc or hc in hab_map:
                    continue
                if sb.startswith("Ecotype_"):
                    hab_map[hc] = sb
                elif er.startswith("Ecotype_"):
                    hab_map[hc] = er
                elif ro in ("true", "1", "t", "yes") or any(tok in sg for tok in ("ultramafic", "serpentine", "carbonate", "shale")):
                    hab_map[hc] = "azonal_outcrop"
                elif nw in ("true", "1", "t", "yes"):
                    hab_map[hc] = "azonal_fen"
                elif lo is not None and pd.notna(lo):
                    hab_map[hc] = "azonal_outcrop" if float(lo) >= 0.45 else "zonal_matrix"
        except Exception:
            pass
    if ro_conn is not None:
        try:
            ec_cols = {r[1] for r in ro_conn.execute("PRAGMA table_info(environmental_cache);").fetchall()}
            sel_ec = [c for c in ("catalogNumber", "is_rock_outcrop", "is_azonal_lithology", "ssurgo_disk_outcrop_prob", "is_nwi_wetland", "sgmc_lithology_class") if c in ec_cols]
            if "catalogNumber" in sel_ec and len(sel_ec) > 1:
                for row_ec in ro_conn.execute(f"SELECT {', '.join(sel_ec)} FROM environmental_cache;").fetchall():
                    rd = dict(zip(sel_ec, row_ec))
                    hc = str(rd.get("catalogNumber") or "").strip()
                    if not hc or hc in hab_map:
                        continue
                    sg = str(rd.get("sgmc_lithology_class") or "").lower()
                    nw = str(rd.get("is_nwi_wetland") or "").strip().lower()
                    ro_flag = str(rd.get("is_rock_outcrop") or "").strip().lower()
                    az_flag = str(rd.get("is_azonal_lithology") or "").strip().lower()
                    rp = rd.get("ssurgo_disk_outcrop_prob")
                    if ro_flag in ("true", "1", "t", "yes") or az_flag in ("true", "1", "t", "yes") or any(tok in sg for tok in ("ultramafic", "serpentine", "carbonate", "shale")):
                        hab_map[hc] = "azonal_outcrop"
                    elif nw in ("true", "1", "t", "yes"):
                        hab_map[hc] = "azonal_fen"
                    elif rp is not None:
                        try:
                            hab_map[hc] = "azonal_outcrop" if float(rp) >= 0.45 else "zonal_matrix"
                        except (TypeError, ValueError):
                            pass
        except Exception:
            pass
    return hab_map


def link_cropped_capitula_patches(run_dir: Path, seed_data: Path, root_data: Path) -> None:
    """Create directory-level symlinks for reused Step 02 cropped capitula patches."""
    run_patches_root = run_dir / "data" / "cropped_patches"
    if run_patches_root.is_symlink():
        run_patches_root.unlink()
    run_patches_root.mkdir(parents=True, exist_ok=True)
    for sub in ("capitula",):
        seed_sub = seed_data / "cropped_patches" / sub
        root_sub = root_data / "cropped_patches" / sub
        src_sub = seed_sub if (seed_sub.is_dir() and any(seed_sub.iterdir())) else root_sub
        if not src_sub.exists():
            continue
        dst_sub = run_patches_root / sub
        if dst_sub.resolve() == src_sub.resolve() and not dst_sub.is_symlink():
            continue
        if dst_sub.is_symlink() or dst_sub.is_file():
            dst_sub.unlink()
            os.symlink(src_sub, dst_sub)
        elif not dst_sub.exists():
            os.symlink(src_sub, dst_sub)
        elif dst_sub.is_dir() and next(dst_sub.iterdir(), None) is None:
            dst_sub.rmdir()
            os.symlink(src_sub, dst_sub)


def commit_preflight_sqlite_state(
    *,
    target_db_path: str,
    root_data: Path,
    run_dir: Path,
    focal_raw: str,
    intraspecific_mode: bool,
    subset_df: pd.DataFrame,
    exclude_misidentified: bool,
    flagged_ramets: Set[Tuple[str, int]],
    sync_cols: Sequence[str],
    upd_rows: Sequence[Tuple[Any, ...]],
) -> None:
    """Apply voucher diff updates, register pipeline run, and populate `run_active_cohort` in one write transaction."""
    db_file = Path(target_db_path)
    need_init = not db_file.is_file()
    if not need_init:
        try:
            chk = get_db_connection(db_path=target_db_path, init_schema=False, read_only=True, workspace_root=root_data.parent)
            try:
                uv = chk.execute("PRAGMA user_version;").fetchone()[0]
                has_rac = bool(chk.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='run_active_cohort';").fetchone())
                need_init = (int(uv) != int(PLANTMATICS_SCHEMA_USER_VERSION)) or (not has_rac)
            finally:
                chk.close()
        except Exception:
            need_init = True

    run_id_val = resolve_canonical_run_id(run_dir=run_dir, explicit_run_id=os.environ.get("RUN_ID") or None, workspace_root=root_data.parent)
    conn = get_db_connection(db_path=target_db_path, init_schema=need_init, workspace_root=root_data.parent)
    try:
        if upd_rows and sync_cols:
            q2 = "'" * 2
            set_expr = ", ".join(
                f"{c} = COALESCE(NULLIF(?, {q2}), {c})" if c != "exsiccatae_taxonomic_conflict" else f"{c} = MAX(COALESCE({c}, 0), ?)"
                for c in sync_cols
            )
            conn.executemany(f"UPDATE vouchers SET {set_expr} WHERE catalogNumber = ?", upd_rows)
            conn.commit()
        active_g = resolve_target_genus()
        ensure_pipeline_run(
            conn, run_id=run_id_val, run_dir=run_dir,
            focal_taxon=standardize_vascular_taxon(focal_raw, target_genus=active_g, allow_any_genus=(active_g.lower() != "packera")) if focal_raw else None,
            intraspecific_mode=intraspecific_mode,
        )
        n_cohort = populate_run_active_cohort(conn, run_id=run_id_val, voucher_rows=subset_df.to_dict(orient="records"), clear_existing=True)
        if exclude_misidentified and flagged_ramets:
            del_params = [(run_id_val, c_d, int(p_d)) for (c_d, p_d) in sorted(flagged_ramets)]
            coh_tbls = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type=?", ("table",)).fetchall()}
            for tb in ("run_active_cohort", "leaf_efa_harmonics", "otu_morphometrics", "spatial_rf_predictions", "curation_triage"):
                if tb in coh_tbls:
                    tb_cols = {r[1] for r in conn.execute(f"PRAGMA table_info({tb})").fetchall()}
                    if {"run_id", "catalogNumber", "plant_individual_id"}.issubset(tb_cols):
                        conn.executemany(f"DELETE FROM {tb} WHERE run_id = ? AND catalogNumber = ? AND COALESCE(plant_individual_id, 0) = ?", del_params)
            conn.commit()
            n_cohort = conn.execute("SELECT COUNT(*) FROM run_active_cohort WHERE run_id = ?", (run_id_val,)).fetchone()[0]
        print(f"[Preflight: SQLite Cohort] Registered run_id={run_id_val!r} with {n_cohort} active (catalogNumber, plant_individual_id) rows.")
    finally:
        conn.close()
