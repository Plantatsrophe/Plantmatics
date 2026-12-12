"""Automated IUCN Red List Criterion B (EOO/AOO), NatureServe G-rank, and AES-256-GCM locality redaction."""

from __future__ import annotations

import base64
from collections import defaultdict
import json
import math
import os
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple, Union

from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives.kdf.pbkdf2 import PBKDF2HMAC
from shapely.geometry import MultiPoint

from plantmatics.core.runtime.io_utils import atomic_write_text

EARTH_RADIUS_KM = 6371.0088
_PBKDF2_ITERS = 200_000


def _project_laea_km(coords_lat_lon: Sequence[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Project `(lat, lon)` points into cohort-centered spherical Lambert Azimuthal Equal-Area (km)."""
    if not coords_lat_lon:
        return []
    lats = [p[0] for p in coords_lat_lon]
    lons = [p[1] for p in coords_lat_lon]
    lat0 = math.radians(sorted(lats)[len(lats) // 2])
    lon0 = math.radians(sorted(lons)[len(lons) // 2])
    sin_p0, cos_p0 = math.sin(lat0), math.cos(lat0)

    out: List[Tuple[float, float]] = []
    for la_deg, lo_deg in coords_lat_lon:
        p = math.radians(la_deg)
        l = math.radians(lo_deg)
        dl = l - lon0
        sin_p, cos_p = math.sin(p), math.cos(p)
        denom = 1.0 + sin_p0 * sin_p + cos_p0 * cos_p * math.cos(dl)
        k_p = math.sqrt(2.0 / max(denom, 1e-12))
        x = EARTH_RADIUS_KM * k_p * cos_p * math.sin(dl)
        y = EARTH_RADIUS_KM * k_p * (cos_p0 * sin_p - sin_p0 * cos_p * math.cos(dl))
        out.append((x, y))
    return out


def _compute_min_covering_aoo_km2(xy_km: Sequence[Tuple[float, float]], cell_km: float = 2.0) -> Tuple[float, int]:
    """Compute IUCN v16 minimum-covering `2 x 2 km` AOO across a 4x4 sub-grid origin shift."""
    if not xy_km:
        return 0.0, 0
    best_cells = len(xy_km) + 1
    shifts = (0.0, 0.25 * cell_km, 0.50 * cell_km, 0.75 * cell_km)
    for dx in shifts:
        for dy in shifts:
            cells = {
                (int(math.floor((x + dx) / cell_km)), int(math.floor((y + dy) / cell_km)))
                for x, y in xy_km
            }
            if len(cells) < best_cells:
                best_cells = len(cells)
    return round(float(best_cells) * (cell_km * cell_km), 2), int(best_cells)


def _classify_iucn_b_and_natureserve(eoo_km2: float, aoo_km2: float, n_points: int) -> Tuple[str, str]:
    if n_points == 0:
        return "DD", "GU"
    # Criterion B1 (EOO) and B2 (AOO) thresholds (IUCN v16)
    ranks_order = {"CR": 0, "EN": 1, "VU": 2, "NT": 3, "LC": 4}
    b1 = "LC"
    if n_points >= 3:
        if eoo_km2 < 100.0:
            b1 = "CR"
        elif eoo_km2 < 5000.0:
            b1 = "EN"
        elif eoo_km2 < 20000.0:
            b1 = "VU"
        elif eoo_km2 < 30000.0:
            b1 = "NT"
    b2 = "CR" if aoo_km2 < 10.0 else ("EN" if aoo_km2 < 500.0 else ("VU" if aoo_km2 < 2000.0 else ("NT" if aoo_km2 < 3000.0 else "LC")))
    cat = b1 if ranks_order[b1] <= ranks_order[b2] else b2

    if cat == "CR" or aoo_km2 <= 20.0:
        g_rank = "G1"
    elif cat == "EN" or aoo_km2 <= 100.0:
        g_rank = "G2"
    elif cat == "VU" or aoo_km2 <= 500.0:
        g_rank = "G3"
    elif cat == "NT" or aoo_km2 <= 2000.0:
        g_rank = "G4"
    else:
        g_rank = "G5"
    return cat, g_rank


def compute_iucn_criterion_b_metrics(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    taxon_col: str = "species_standardized",
    cell_km: float = 2.0,
) -> Dict[str, Dict[str, Any]]:
    """Compute post-purification IUCN Criterion B (`EOO`, `AOO`) and NatureServe G-ranks per taxon."""
    pts_by_tx: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    sens_by_tx: Dict[str, bool] = defaultdict(bool)

    for v in vouchers:
        tx = str(v.get(taxon_col) or v.get("scientificName") or "").strip()
        if not tx:
            continue
        if bool(v.get("is_sensitive_locality")):
            sens_by_tx[tx] = True
        if bool(v.get("is_centroid_or_inst_coord")):
            continue
        try:
            la = float(v.get("decimalLatitude"))  # type: ignore[arg-type]
            lo = float(v.get("decimalLongitude"))  # type: ignore[arg-type]
        except (TypeError, ValueError):
            continue
        if math.isfinite(la) and math.isfinite(lo) and -90.0 <= la <= 90.0 and -180.0 <= lo <= 180.0:
            if not (abs(la) < 1e-4 and abs(lo) < 1e-4):
                pts_by_tx[tx].append((la, lo))

    results: Dict[str, Dict[str, Any]] = {}
    for tx in sorted(set(pts_by_tx) | set(sens_by_tx)):
        uniq_pts = sorted({(round(la, 5), round(lo, 5)) for la, lo in pts_by_tx.get(tx, [])})
        xy = _project_laea_km(uniq_pts)
        eoo_km2 = round(float(MultiPoint(xy).convex_hull.area), 2) if len(xy) >= 3 else 0.0
        aoo_km2, n_cells = _compute_min_covering_aoo_km2(xy, cell_km=cell_km)
        cat, g_rank = _classify_iucn_b_and_natureserve(eoo_km2, aoo_km2, len(uniq_pts))
        req_redact = bool(sens_by_tx.get(tx, False) or cat in {"CR", "EN"} or g_rank in {"G1", "G2"})
        results[tx] = {
            "taxon": tx,
            "n_unique_localities": len(uniq_pts),
            "eoo_km2": eoo_km2,
            "aoo_km2": aoo_km2,
            "aoo_grid_cells": n_cells,
            "iucn_preliminary_category": cat,
            "natureserve_g_rank_est": g_rank,
            "requires_locality_redaction": req_redact,
        }
    return results


def _derive_aes256_key(passphrase: str, salt: bytes) -> bytes:
    if not passphrase or len(passphrase) < 8:
        raise ValueError("Locality vault passphrase must be at least 8 characters.")
    kdf = PBKDF2HMAC(algorithm=hashes.SHA256(), length=32, salt=salt, iterations=_PBKDF2_ITERS)
    return kdf.derive(passphrase.encode("utf-8"))


def encrypt_sensitive_localities_vault(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    passphrase: str,
    sensitive_taxa: Optional[Iterable[str]] = None,
    out_vault_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Encrypt exact coordinates of conservation-sensitive vouchers into an AES-256-GCM vault."""
    sens_set: Set[str] = {str(t).strip().lower() for t in (sensitive_taxa or ()) if str(t).strip()}
    secret_rows: List[Dict[str, Any]] = []
    for v in vouchers:
        tx = str(v.get("species_standardized") or v.get("scientificName") or "").strip()
        if bool(v.get("is_sensitive_locality")) or (sens_set and tx.lower() in sens_set):
            secret_rows.append({
                "catalogNumber": str(v.get("catalogNumber") or "").strip(),
                "species_standardized": tx,
                "decimalLatitude": v.get("decimalLatitude"),
                "decimalLongitude": v.get("decimalLongitude"),
                "coordinateUncertaintyInMeters": v.get("coordinateUncertaintyInMeters") or v.get("coordinateUncertainty"),
                "county": v.get("county"),
                "locality": v.get("locality") or v.get("verbatimLocality"),
            })

    salt = os.urandom(16)
    nonce = os.urandom(12)
    key = _derive_aes256_key(passphrase, salt)
    aad = b"plantmatics.iucn.locality_vault.v2"
    plaintext = json.dumps(secret_rows, sort_keys=True).encode("utf-8")
    ciphertext = AESGCM(key).encrypt(nonce, plaintext, aad)

    vault_obj = {
        "schema": "plantmatics.iucn.locality_vault.v2",
        "cipher": "AES-256-GCM",
        "kdf": f"PBKDF2-HMAC-SHA256-{_PBKDF2_ITERS}",
        "n_encrypted_records": len(secret_rows),
        "salt_b64": base64.b64encode(salt).decode("ascii"),
        "nonce_b64": base64.b64encode(nonce).decode("ascii"),
        "ciphertext_b64": base64.b64encode(ciphertext).decode("ascii"),
    }
    if out_vault_path is not None:
        atomic_write_text(Path(out_vault_path), json.dumps(vault_obj, indent=2, sort_keys=True))
    return vault_obj


def decrypt_sensitive_localities_vault(
    vault_obj_or_path: Union[Mapping[str, Any], str, Path],
    *,
    passphrase: str,
) -> List[Dict[str, Any]]:
    """Authenticate and decrypt an AES-256-GCM locality vault using the curator passphrase."""
    if isinstance(vault_obj_or_path, (str, Path)):
        vault = json.loads(Path(vault_obj_or_path).read_text(encoding="utf-8"))
    else:
        vault = dict(vault_obj_or_path)
    salt = base64.b64decode(str(vault["salt_b64"]))
    nonce = base64.b64decode(str(vault["nonce_b64"]))
    ct = base64.b64decode(str(vault["ciphertext_b64"]))
    key = _derive_aes256_key(passphrase, salt)
    try:
        pt = AESGCM(key).decrypt(nonce, ct, b"plantmatics.iucn.locality_vault.v2")
    except Exception as exc:
        raise ValueError("Locality vault decryption failed: invalid passphrase or tampered payload.") from exc
    return list(json.loads(pt.decode("utf-8")))


def redact_public_voucher_coordinates(
    vouchers: Sequence[Mapping[str, Any]],
    *,
    sensitive_taxa: Iterable[str] = (),
    grid_deg: float = 0.1,
) -> List[Dict[str, Any]]:
    """Fuzz sensitive voucher coordinates onto a coarse `0.1 deg` grid and strip fine locality text."""
    sens_set = {str(t).strip().lower() for t in sensitive_taxa if str(t).strip()}
    step = max(0.05, float(grid_deg))
    out: List[Dict[str, Any]] = []
    for v in vouchers:
        row = dict(v)
        tx = str(row.get("species_standardized") or row.get("scientificName") or "").strip().lower()
        if bool(row.get("is_sensitive_locality")) or (tx and tx in sens_set):
            for col in ("decimalLatitude", "decimalLongitude"):
                try:
                    val = float(row[col])
                    if math.isfinite(val):
                        row[col] = round(math.floor(val / step) * step + 0.5 * step, 3)
                except (KeyError, TypeError, ValueError):
                    pass
            try:
                old_unc = float(row.get("coordinateUncertaintyInMeters") or row.get("coordinateUncertainty") or 0.0)
            except (TypeError, ValueError):
                old_unc = 0.0
            eff_unc = max(old_unc, round(step * 111320.0, 1))
            row["coordinateUncertaintyInMeters"] = eff_unc
            if "coordinateUncertainty" in row:
                row["coordinateUncertainty"] = eff_unc
            for loc_col in ("locality", "verbatimLocality"):
                if loc_col in row:
                    row[loc_col] = "[REDACTED FOR CONSERVATION]"
            row["informationWithheld"] = (
                f"Exact coordinates encrypted in Plantmatics AES-256-GCM vault; fuzzed to {step:.2f} deg grid."
            )
            row["locality_redacted"] = True
        else:
            row["locality_redacted"] = False
        out.append(row)
    return out
