"""Canonical global digital herbarium portal catalog, smart routing, and live credential probes."""

from __future__ import annotations

import base64
from dataclasses import asdict, dataclass
import json
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
from urllib import parse as _uparse

from plantmatics.core.runtime.io_utils import default_http_get, to_text
from plantmatics.core.security.credential_vault import CredentialVault, get_default_vault
from plantmatics.harvest.spatial.geographic_scope_catalog import list_geographic_scope_catalog, resolve_geographic_scope_def

_PROBE_UA = "PlantmaticsHarvester/2.0 (Universal Botanical Voucher Engine)"


@dataclass(frozen=True)
class PortalDefinition:
    """Descriptor for a built-in global or regional digital herbarium portal."""

    portal_id: str
    name: str
    tier: str  # "keyless" | "optional_key"
    category: str  # "global_aggregator" | "regional_network" | "institutional" | "literature" | "dropin"
    regions: Tuple[str, ...]
    base_url: str
    description: str
    unlock_summary: str
    requires_api_key: bool = False
    credential_service_id: Optional[str] = None
    credential_fields: Tuple[str, ...] = ()
    signup_url: str = ""
    setup_steps: Tuple[str, ...] = ()
    default_enabled_global: bool = False
    supports_iiif: bool = False

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["regions"] = list(self.regions)
        d["credential_fields"] = list(self.credential_fields)
        d["setup_steps"] = list(self.setup_steps)
        return d


# Built-in sub-portals powered by the single keyless Symbiota REST API v2 adapter
SYMBIOTA_PORTAL_PRESETS: Tuple[Dict[str, str], ...] = (
    {"id": "sernec", "name": "SERNEC (Southeastern US)", "base_url": "https://sernecportal.org/portal", "region": "north_america"},
    {"id": "seinet", "name": "SEINet (Southwestern US & Mexico)", "base_url": "https://swbiodiversity.org/seinet", "region": "north_america"},
    {"id": "cch2", "name": "CCH2 (California Consortium)", "base_url": "https://www.cch2.org/portal", "region": "north_america"},
    {"id": "torch", "name": "TORCH (Texas & Oklahoma)", "base_url": "https://portal.torcherbaria.org/portal", "region": "north_america"},
    {"id": "midatlantic", "name": "Mid-Atlantic Herbaria", "base_url": "https://midatlanticherbaria.org/portal", "region": "north_america"},
    {"id": "midwest", "name": "Midwest Herbaria", "base_url": "https://midwestherbaria.org/portal", "region": "north_america"},
    {"id": "intermountain", "name": "Intermountain Biota", "base_url": "https://intermountainbiota.org/portal", "region": "north_america"},
    {"id": "pnw", "name": "Pacific Northwest Herbaria", "base_url": "https://www.pnwherbaria.org", "region": "north_america"},
    {"id": "pteridoportal", "name": "PteridoPortal (Global Ferns & Lycophytes)", "base_url": "https://www.pteridoportal.org/portal", "region": "global"},
    {"id": "neotrop", "name": "Neotropical Flora Portal", "base_url": "https://serv.biokic.asu.edu/neotrop/plantae", "region": "south_america"},
    {"id": "mexico_red", "name": "Red de Herbarios del Noroeste de México", "base_url": "https://herbanwmex.net/portal", "region": "central_america"},
    {"id": "caribbean", "name": "Caribbean Flora Portal", "base_url": "https://serv.biokic.asu.edu/caribbean", "region": "central_america"},
)

# Built-in national portals powered by the single keyless Living Atlases Biocache adapter
LIVING_ATLAS_PRESETS: Tuple[Dict[str, str], ...] = (
    {"id": "avh", "name": "AVH / ALA (Australia & New Zealand)", "base_url": "https://biocache-ws.ala.org.au/ws", "region": "oceania"},
    {"id": "nbn", "name": "NBN Atlas (United Kingdom)", "base_url": "https://records-ws.nbnatlas.org", "region": "europe"},
    {"id": "sbdi", "name": "SBDI (Sweden & Nordic)", "base_url": "https://records.biodiversitydata.se/ws", "region": "europe"},
    {"id": "gbif_es", "name": "GBIF.ES (Spain & Iberia)", "base_url": "https://registros-ws.gbif.es", "region": "europe"},
    {"id": "sibbr", "name": "SiBBr (Brazil Biodiversity)", "base_url": "https://ala-bie.sibbr.gov.br/biocache-service", "region": "south_america"},
    {"id": "argentina", "name": "Portal de Datos Biológicos (Argentina)", "base_url": "https://datos.sndb.mincyt.gob.ar/biocache-service", "region": "south_america"},
    {"id": "gbif_pt", "name": "GBIF Portugal", "base_url": "https://dados.gbif.pt/biocache-service", "region": "europe"},
    {"id": "openobs", "name": "OpenObs / INPN (France)", "base_url": "https://openobs.mnhn.fr/biocache-service", "region": "europe"},
)


PORTAL_CATALOG: Tuple[PortalDefinition, ...] = (
    # ---- Tier 1: 100% API-Key-Free Global & Regional Connectors ----
    PortalDefinition(
        portal_id="gbif",
        name="GBIF Occurrence Search",
        tier="keyless",
        category="global_aggregator",
        regions=("global",),
        base_url="https://api.gbif.org/v1/occurrence/search",
        description="Global umbrella indexing 1,200+ herbaria worldwide (K, P, NY, US, GH, E, G, BR, PRE, TI, SING, MEXU).",
        unlock_summary="Global baseline with typeStatus indexing and up to 100,000 records per query slice.",
        default_enabled_global=True,
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="idigbio",
        name="iDigBio Herbarium Media v2",
        tier="keyless",
        category="global_aggregator",
        regions=("global", "north_america", "central_america", "south_america"),
        base_url="https://api.idigbio.org/v2/search/records",
        description="Open US and international herbarium specimen and media index with direct full-resolution image URIs.",
        unlock_summary="Direct high-resolution media derivatives often fresher than aggregator mirrors.",
        default_enabled_global=True,
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="avh_ala",
        name="AVH / ALA & Living Atlases",
        tier="keyless",
        category="regional_network",
        regions=("oceania", "australia", "new_zealand", "pacific", "europe", "south_america"),
        base_url="https://biocache-ws.ala.org.au/ws/occurrences/search",
        description="Australasian Virtual Herbarium plus 8 pre-wired national Living Atlases (UK, Sweden, Spain, France, Brazil, Argentina).",
        unlock_summary="High-resolution Australasian, Pacific, and national herbarium holdings via open Biocache API.",
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="symbiota",
        name="Symbiota Portal Networks",
        tier="keyless",
        category="regional_network",
        regions=("north_america", "central_america", "south_america", "global"),
        base_url="https://sernecportal.org/portal/api/v2/occurrence",
        description="12 built-in regional Symbiota consortia (SERNEC, SEINet, CCH2, TORCH, PteridoPortal, Neotropics) plus custom URLs.",
        unlock_summary="Regional collections prior to GBIF sync, full determination histories, and native /orig/ scans.",
        supports_iiif=False,
    ),
    PortalDefinition(
        portal_id="naturalis",
        name="Naturalis BioPortal (L, WAG, U)",
        tier="keyless",
        category="institutional",
        regions=("europe", "asia", "malesia", "africa", "south_america"),
        base_url="https://api.biodiversitydata.nl/v2/specimen/query",
        description="National Herbarium of the Netherlands (Leiden, Wageningen, Utrecht, Amsterdam) under CC0.",
        unlock_summary="Unrivaled Malesia, Indonesia, Southeast Asia, Tropical Africa, and Suriname historical sheets.",
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="dissco",
        name="DiSSCo Digital Specimens",
        tier="keyless",
        category="regional_network",
        regions=("europe", "global"),
        base_url="https://disscover.dissco.eu/api/digital-specimen/v1/searchTermValue",
        description="Pan-European Distributed System of Scientific Collections (OpenDS standard across CETAF herbaria).",
        unlock_summary="Persistent Digital Specimen PIDs and harmonized European IIIF specimen records.",
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="jacq",
        name="JACQ Virtual Herbaria (WU, W, B)",
        tier="keyless",
        category="regional_network",
        regions=("europe", "mediterranean", "asia", "africa"),
        base_url="https://services.jacq.org/jacq-services/rest/objects/search",
        description="Central and Eastern European, Alpine, and Mediterranean herbaria with native IIIF image services.",
        unlock_summary="Direct access to Vienna (WU/W), Berlin (B), Graz (GZU), Jena (JE), and partner type collections.",
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="reflora_mnhn",
        name="Reflora (JBRJ) & MNHN/Recolnat IIIF",
        tier="keyless",
        category="institutional",
        regions=("south_america", "brazil", "africa", "madagascar", "oceania", "europe"),
        base_url="https://ipt.jbrj.gov.br/reflora",
        description="Open Brazilian Reflora IPT feeds and Paris (P) MNHN/RECOLNAT IIIF botanical collections.",
        unlock_summary="Critical Neotropical, Madagascan, Francophone African, and New Caledonian type sheets.",
        supports_iiif=True,
    ),
    PortalDefinition(
        portal_id="universal_dropin",
        name="Universal DwC-A, IIIF & Local Intake",
        tier="keyless",
        category="dropin",
        regions=("global",),
        base_url="local://dropin",
        description="Ingest any Darwin Core Archive (.zip), IIIF Manifest v2/v3 list, JSTOR citation bridge, or local herbarium scans.",
        unlock_summary="Connects literally any herbarium on Earth, including private exports and small regional portals.",
        default_enabled_global=True,
        supports_iiif=True,
    ),
    # ---- Tier 2: Optional Free API-Key / Account Portals (Opt-In) ----
    PortalDefinition(
        portal_id="specieslink",
        name="speciesLink / CRIA (Brazil & Neotropics)",
        tier="optional_key",
        category="regional_network",
        regions=("south_america", "brazil", "neotropics"),
        base_url="https://specieslink.net/ws/1.0/search",
        description="CRIA Brazil network covering 500+ Brazilian and South American herbarium collections.",
        unlock_summary="Unlocks 500+ South American herbaria and high-resolution CRIA sheet images not mirrored on GBIF.",
        requires_api_key=True,
        credential_service_id="specieslink",
        credential_fields=("api_key",),
        signup_url="https://specieslink.net/",
        setup_steps=(
            "Open specieslink.net and create a free personal account.",
            "Open your user profile and copy your personal Web Service API Key.",
            "Paste the key below and click Save & Test Connection.",
        ),
    ),
    PortalDefinition(
        portal_id="tropicos",
        name="Tropicos Web Services (MO Herbarium)",
        tier="optional_key",
        category="institutional",
        regions=("south_america", "central_america", "africa", "madagascar", "north_america"),
        base_url="https://services.tropicos.org/Name/Search",
        description="Missouri Botanical Garden specimens, Andean/Neotropical/Madagascan nomenclature, and images.",
        unlock_summary="Adds MO herbarium voucher metadata, Andes/Madagascar taxonomy, and specimen links.",
        requires_api_key=True,
        credential_service_id="tropicos",
        credential_fields=("api_key",),
        signup_url="https://services.tropicos.org/",
        setup_steps=(
            "Visit services.tropicos.org and open the free Request API Key form.",
            "Enter your name, email, and brief academic research description.",
            "Paste the emailed alphanumeric key below and click Save & Test Connection.",
        ),
    ),
    PortalDefinition(
        portal_id="bhl",
        name="Biodiversity Heritage Library (BHL v3)",
        tier="optional_key",
        category="literature",
        regions=("global",),
        base_url="https://www.biodiversitylibrary.org/api3",
        description="Historical taxonomic literature and original protologue links across 18th to 20th century floras.",
        unlock_summary="Automatically resolves original protologue URLs, publication years, and locus classicus citations.",
        requires_api_key=True,
        credential_service_id="bhl",
        credential_fields=("api_key",),
        signup_url="https://www.biodiversitylibrary.org/getapikey.aspx",
        setup_steps=(
            "Open the official BHL API key request page in your browser.",
            "Enter your contact name and email address to receive an instant key by email.",
            "Paste the UUID key below and click Save & Test Connection.",
        ),
    ),
    PortalDefinition(
        portal_id="gbif_downloads",
        name="GBIF Async Downloads & Official DOI",
        tier="optional_key",
        category="global_aggregator",
        regions=("global",),
        base_url="https://api.gbif.org/v1/occurrence/download/request",
        description="Optional free GBIF account upgrade for >100,000 vouchers and official citable GBIF download DOIs.",
        unlock_summary="Removes the 100k Search API offset cap and mints a citable 10.15468/dl.xxxx DOI for Publication Studio.",
        requires_api_key=True,
        credential_service_id="gbif_downloads",
        credential_fields=("username", "password", "email"),
        signup_url="https://www.gbif.org/user/profile",
        setup_steps=(
            "Sign in or create a free account at gbif.org (set a standard password if you log in with ORCID/Google).",
            "Enter your GBIF username (not email), password, and notification email below.",
            "Click Save & Test Connection to enable official DOI archive downloads.",
        ),
    ),
    PortalDefinition(
        portal_id="institutional_tokens",
        name="Restricted Institutional Tokens (Symbiota / ALA / CVH)",
        tier="optional_key",
        category="institutional",
        regions=("global", "north_america", "oceania", "asia"),
        base_url="https://tokens.ala.org.au",
        description="Optional curator access tokens for masked endangered localities (Symbiota/ALA) or IBCAS CVH China partners.",
        unlock_summary="Allows authorized curators to query sensitive conservation coordinates or partner-only portals.",
        requires_api_key=True,
        credential_service_id="symbiota_token",
        credential_fields=("token",),
        signup_url="https://tokens.ala.org.au",
        setup_steps=(
            "Obtain an authorized Bearer/JWT token from your Symbiota profile, tokens.ala.org.au, or IBCAS/CVH.",
            "Paste the token below (it stays encrypted in your local OS keychain/vault).",
            "Toggle this portal on only when you hold institutional authorization for restricted localities.",
        ),
    ),
)

_PORTAL_BY_ID: Dict[str, PortalDefinition] = {p.portal_id: p for p in PORTAL_CATALOG}

_SCOPE_REGION_TO_KEYLESS: Dict[str, Tuple[str, ...]] = {
    "global": ("gbif", "idigbio", "avh_ala", "symbiota", "naturalis", "dissco", "jacq", "reflora_mnhn"),
    "north_america": ("gbif", "idigbio", "symbiota"),
    "eastern_na": ("gbif", "idigbio", "symbiota"),
    "central_america": ("gbif", "idigbio", "symbiota"),
    "south_america": ("gbif", "idigbio", "symbiota", "reflora_mnhn", "naturalis"),
    "neotropics": ("gbif", "idigbio", "symbiota", "reflora_mnhn"),
    "europe": ("gbif", "idigbio", "dissco", "jacq", "naturalis", "avh_ala"),
    "africa": ("gbif", "idigbio", "naturalis", "reflora_mnhn", "jacq"),
    "asia": ("gbif", "idigbio", "naturalis", "jacq"),
    "malesia": ("gbif", "idigbio", "naturalis", "avh_ala"),
    "oceania": ("gbif", "idigbio", "avh_ala"),
    "australia": ("gbif", "idigbio", "avh_ala"),
}

_COUNTRY_TO_REGION: Dict[str, str] = {
    "US": "north_america", "CA": "north_america", "MX": "central_america", "CR": "central_america",
    "PA": "central_america", "GT": "central_america", "CU": "central_america", "PR": "central_america",
    "BR": "south_america", "CO": "south_america", "PE": "south_america", "EC": "south_america",
    "BO": "south_america", "AR": "south_america", "CL": "south_america", "VE": "south_america",
    "AU": "oceania", "NZ": "oceania", "PG": "oceania", "NC": "oceania", "FJ": "oceania",
    "GB": "europe", "FR": "europe", "DE": "europe", "AT": "europe", "CH": "europe", "NL": "europe",
    "ES": "europe", "IT": "europe", "SE": "europe", "NO": "europe", "BE": "europe", "PT": "europe",
    "ZA": "africa", "MG": "africa", "KE": "africa", "TZ": "africa", "CM": "africa", "MA": "africa",
    "ID": "malesia", "MY": "malesia", "PH": "malesia", "CN": "asia", "JP": "asia", "IN": "asia",
    "VN": "asia", "TH": "asia", "KR": "asia", "TW": "asia",
}

_TDWG_PREFIX_TO_REGION: Dict[str, str] = {
    "1": "europe", "2": "africa", "3": "asia", "4": "malesia", "5": "oceania",
    "6": "oceania", "7": "north_america", "8": "south_america", "9": "oceania",
    "AUS": "oceania", "NZ": "oceania", "BRA": "south_america", "CLM": "south_america",
    "PER": "south_america", "ECU": "south_america", "BOL": "south_america", "ARG": "south_america",
    "MEX": "central_america", "USA": "north_america", "CAN": "north_america", "ENA": "north_america",
    "EUR": "europe", "SAF": "africa", "MDG": "africa", "BOR": "malesia", "JAW": "malesia",
}


def get_portal_definition(portal_id: str) -> Optional[PortalDefinition]:
    return _PORTAL_BY_ID.get(str(portal_id or "").strip().lower())


def list_portals_with_status(vault: Optional[CredentialVault] = None) -> Dict[str, Any]:
    """Return full portal catalog enriched with safe masked credential status and custom portals."""
    v = vault or get_default_vault()
    portals_out: List[Dict[str, Any]] = []
    for p in PORTAL_CATALOG:
        row = p.to_dict()
        if p.requires_api_key and p.credential_service_id:
            st = v.get_status(p.credential_service_id)
            row["credential_status"] = st.to_dict()
            row["ready"] = bool(st.configured)
        else:
            row["credential_status"] = {
                "service_id": p.portal_id,
                "configured": True,
                "storage_source": "keyless_public",
                "masked_preview": "",
                "username_hint": "",
                "verified": True,
                "verified_at": None,
                "last_error": "",
            }
            row["ready"] = True
        portals_out.append(row)
    return {
        "portals": portals_out,
        "symbiota_presets": list(SYMBIOTA_PORTAL_PRESETS),
        "living_atlas_presets": list(LIVING_ATLAS_PRESETS),
        "custom_portals": [cp.to_dict() for cp in v.list_custom_portals()],
        "geographic_scopes": list_geographic_scope_catalog(),
    }


def resolve_smart_portals_for_scope(
    *,
    geographic_scope: str = "global",
    countries: Optional[Sequence[str]] = None,
    tdwg_regions: Optional[Sequence[str]] = None,
    target_genus: Optional[str] = None,
    bauplan_id: Optional[str] = None,
    vault: Optional[CredentialVault] = None,
) -> Dict[str, Any]:
    """Smart Auto-Routing: always select GBIF + iDigBio plus keyless portals matching the scope."""
    v = vault or get_default_vault()
    matched_regions: List[str] = []
    scope_def = resolve_geographic_scope_def(geographic_scope)
    scope_low = scope_def.portal_region if scope_def.scope_id != "global" else str(geographic_scope or "global").strip().lower()
    if scope_low in _SCOPE_REGION_TO_KEYLESS and scope_low != "global":
        matched_regions.append(scope_low)
    for c in countries or ():
        reg = _COUNTRY_TO_REGION.get(str(c).strip().upper())
        if reg and reg not in matched_regions:
            matched_regions.append(reg)
    for tr in tdwg_regions or ():
        t_up = str(tr).strip().upper()
        reg = _TDWG_PREFIX_TO_REGION.get(t_up) or _TDWG_PREFIX_TO_REGION.get(t_up[:3]) or _TDWG_PREFIX_TO_REGION.get(t_up[:1])
        if reg and reg not in matched_regions:
            matched_regions.append(reg)
    if not matched_regions:
        matched_regions = ["global"]

    selected: List[str] = ["gbif", "idigbio"]
    for reg in matched_regions:
        for pid in _SCOPE_REGION_TO_KEYLESS.get(reg, ()):
            if pid not in selected:
                selected.append(pid)

    # Auto-add optional keyed portals ONLY when already configured in the user's vault
    recommended_optional: List[Dict[str, str]] = []
    is_neotrop = any(r in {"south_america", "central_america", "neotropics", "brazil"} for r in matched_regions)
    is_africa = "africa" in matched_regions
    for opt_id, relevant, reason in (
        ("specieslink", is_neotrop, "Adds 500+ Brazilian and South American herbarium collections (free key)."),
        ("tropicos", is_neotrop or is_africa, "Adds Missouri Botanical Garden (MO) Neotropical/African specimens (free key)."),
        ("bhl", True, "Adds automated original protologue URLs and publication citations (free key)."),
    ):
        pdef = _PORTAL_BY_ID[opt_id]
        st = v.get_status(pdef.credential_service_id or opt_id)
        if st.configured and relevant and opt_id not in selected:
            selected.append(opt_id)
        elif (not st.configured) and relevant and opt_id in {"specieslink", "tropicos"}:
            recommended_optional.append({"portal_id": opt_id, "name": pdef.name, "reason": reason})

    # Include any enabled custom user portals matching region or marked global
    custom_ids = [
        cp.portal_id
        for cp in v.list_custom_portals()
        if cp.enabled and (cp.region_hint == "global" or cp.region_hint in matched_regions or "global" in matched_regions)
    ]

    symbiota_sub = ["pteridoportal"] if str(bauplan_id or "").lower() == "lycophyte_monilophyte_frond" else []
    if any(r in {"north_america", "eastern_na"} for r in matched_regions):
        symbiota_sub.extend(["sernec", "seinet", "cch2", "midatlantic"])
    elif any(r in {"south_america", "central_america", "neotropics"} for r in matched_regions):
        symbiota_sub.extend(["neotrop", "mexico_red"])
    else:
        symbiota_sub.extend(["sernec", "neotrop"])

    return {
        "matched_regions": matched_regions,
        "selected_portals": selected,
        "custom_portal_ids": custom_ids,
        "recommended_symbiota_portals": list(dict.fromkeys(symbiota_sub)),
        "recommended_optional_keys": recommended_optional,
        "target_genus": str(target_genus or "").strip(),
    }


def test_portal_credential(
    service_id: str,
    *,
    vault: Optional[CredentialVault] = None,
    http_get_fn: Optional[Callable[[str, Dict[str, str]], Tuple[int, str]]] = None,
    timeout: float = 12.0,
) -> Dict[str, Any]:
    """Perform a lightweight live probe verifying stored credentials for `service_id`."""
    v = vault or get_default_vault()
    sid = str(service_id or "").strip().lower()
    rec, _src = v.get_secret_record(sid)
    if not rec:
        return {"ok": False, "service_id": sid, "message": "No credential configured yet.", "status": v.get_status(sid).to_dict()}

    def _call(url: str, headers: Dict[str, str]) -> Tuple[int, str]:
        if http_get_fn is not None:
            return http_get_fn(url, headers)
        raw = default_http_get(url, timeout=timeout, user_agent=_PROBE_UA, headers=headers)
        return 200, to_text(raw)

    ok = False
    msg = ""
    try:
        if sid == "specieslink":
            key = rec.get("api_key") or rec.get("token") or ""
            url = f"https://specieslink.net/ws/1.0/search?limit=1&scientificname=Quercus&apikey={_uparse.quote(key)}"
            code, body = _call(url, {"Accept": "application/json"})
            ok = code == 200 and "invalid" not in body.lower() and "unauthorized" not in body.lower()
            msg = "Connected to speciesLink CRIA v1." if ok else "speciesLink rejected the API key."
        elif sid == "tropicos":
            key = rec.get("api_key") or rec.get("token") or ""
            url = f"https://services.tropicos.org/Name/Search?name=Quercus&type=exact&format=json&apikey={_uparse.quote(key)}"
            code, body = _call(url, {"Accept": "application/json"})
            parsed = json.loads(body) if body.strip().startswith(("[", "{")) else {}
            has_err = isinstance(parsed, list) and parsed and isinstance(parsed[0], dict) and "Error" in parsed[0]
            ok = code == 200 and not has_err
            msg = "Connected to Missouri Botanical Garden Tropicos API." if ok else "Tropicos returned an API key error."
        elif sid == "bhl":
            key = rec.get("api_key") or rec.get("token") or ""
            url = f"https://www.biodiversitylibrary.org/api3?op=NameSearch&name=Quercus&format=json&apikey={_uparse.quote(key)}"
            code, body = _call(url, {"Accept": "application/json"})
            parsed = json.loads(body) if body.strip().startswith("{") else {}
            ok = code == 200 and str(parsed.get("Status") or "").lower() == "ok"
            msg = "Connected to Biodiversity Heritage Library API v3." if ok else "BHL API v3 rejected the key."
        elif sid == "gbif_downloads":
            u, p = rec.get("username", ""), rec.get("password", "")
            tok = base64.b64encode(f"{u}:{p}".encode("utf-8")).decode("ascii")
            url = f"https://api.gbif.org/v1/occurrence/download/user/{_uparse.quote(u)}?limit=1"
            code, _body = _call(url, {"Accept": "application/json", "Authorization": f"Basic {tok}"})
            ok = code == 200
            msg = f"Verified GBIF Downloads account '{u}'." if ok else "GBIF rejected username/password (check standard password, not OAuth)."
        else:
            # Generic Bearer token sanity probe (format & non-empty check when no fixed endpoint)
            tok = rec.get("token") or rec.get("api_key") or ""
            ok = len(tok) >= 8
            msg = "Token saved and validated locally." if ok else "Token appears too short."
    except Exception as exc:
        ok = False
        msg = f"Connection check failed: {type(exc).__name__}"

    st = v.mark_verification(sid, verified=ok, error="" if ok else msg)
    return {"ok": ok, "service_id": sid, "message": msg, "status": st.to_dict()}
