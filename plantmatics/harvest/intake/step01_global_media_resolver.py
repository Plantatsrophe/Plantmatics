"""Global herbarium high-resolution image URL upgrader and IIIF v2/v3 fallback chain builder."""

from __future__ import annotations

import re
from typing import List, Sequence

_IIIF_SIZE_RE = re.compile(r"/full/(?:!?\d*,\d*|pct:\d+|max|full)/", re.IGNORECASE)


def optimize_global_herbarium_image_url(url: str) -> str:
    """Upgrade institutional herbarium URLs worldwide to full-resolution archival scans."""
    if not url or not isinstance(url, str):
        return ""
    opt = url.strip()
    low = opt.lower()

    # 1. NYBG Sweetgum HTTPS upgrade
    if low.startswith("http://sweetgum.nybg.org/"):
        opt = "https://" + opt[7:]

    # 2. Smithsonian NMNH: strip dimension clamps
    if "collections.nmnh.si.edu/media/" in low:
        opt = re.sub(r"[?&][hw]=\d+", "", opt)
        if "?" not in opt and "&" in opt:
            opt = opt.replace("&", "?", 1)

    # 3. Symbiota regional networks (SERNEC, SEINet, CCH2, TORCH, Neotropics, PteridoPortal)
    if any(k in low for k in ("symbiota", "sernec", "seinet", "cch2", "swbiodiversity", "torcherbaria", "pteridoportal", "biokic")):
        opt = re.sub(r"/(?:web|tn|thumbnails?)/", "/orig/", opt, flags=re.IGNORECASE)
        opt = re.sub(r"_(?:tn|web|sm)\.(jpe?g|png)", r"_lg.\1", opt, flags=re.IGNORECASE)

    # 4. iDigBio media derivative fullsize upgrade
    if "api.idigbio.org/v2/media/" in low and "size=" in low:
        opt = re.sub(r"size=(?:thumbnail|webview)", "size=fullsize", opt, flags=re.IGNORECASE)

    # 5. Atlas of Living Australia / AVH image service -> original proxy
    if "images.ala.org.au/image/" in low:
        opt = re.sub(r"/image/(?:thumbnail|proxyImageThumbnail(?:Large)?)/", "/image/proxyImage/", opt, flags=re.IGNORECASE)

    # 6. MNHN Paris / Sonnerat / Recolnat
    if "mediaphoto.mnhn.fr" in low:
        opt = re.sub(r"/media/\d+x\d+/", "/media/original/", opt, flags=re.IGNORECASE)

    # 7. Naturalis BioPortal (L, WAG, U, AMD)
    if "medialib.naturalis.nl" in low:
        opt = re.sub(r"/format/(?:medium|small|thumb)", "/format/large", opt, flags=re.IGNORECASE)

    # 8. Kew Herbarium / CloudFront / RBGE / Reflora / JACQ / Meise / Geneva IIIF endpoints
    if _IIIF_SIZE_RE.search(opt):
        if "/full/max/" not in low and "/full/full/" not in low:
            opt = _IIIF_SIZE_RE.sub("/full/max/", opt, count=1)

    # 9. speciesLink CRIA Brazil thumbnails -> large
    if "splink.org.br" in low and ("_t." in low or "/thumb/" in low):
        opt = opt.replace("/thumb/", "/large/").replace("_t.jpg", ".jpg")

    return opt


def build_candidate_image_urls(urls: Sequence[str]) -> List[str]:
    """Build an ordered, deduplicated fallback chain handling IIIF v3->v2 graceful downgrade."""
    out: List[str] = []
    seen: set[str] = set()

    def _add(u: str) -> None:
        clean = str(u or "").strip()
        if clean and clean.startswith(("http://", "https://")) and clean not in seen:
            seen.add(clean)
            out.append(clean)

    for raw in urls:
        if not raw or not isinstance(raw, str):
            continue
        upgraded = optimize_global_herbarium_image_url(raw)
        _add(upgraded)
        # If an IIIF v3 /full/max/ fails with HTTP 400 on a legacy v2 server, fall back cleanly
        if "/full/max/" in upgraded.lower():
            _add(re.sub(r"/full/max/", "/full/full/", upgraded, flags=re.IGNORECASE))
            _add(re.sub(r"/full/max/", "/full/!4000,4000/", upgraded, flags=re.IGNORECASE))
        if upgraded != raw.strip():
            _add(raw.strip())
    return out
